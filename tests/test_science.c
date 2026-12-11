#include "test_cases.h"
/* Standalone C science tests.
 * Assertions stay enabled even when the compiler defines NDEBUG. */
#include <classical.h>
#include <workflow/execution.h>
#include <float.h>
#include <workflow/ipc.h>
#include <perturbations.h>
#include <provenance.h>
#include <workflow/scheduling.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static unsigned checks = 0, failures = 0;
#define CHECK(x)                                                               \
  do {                                                                         \
    ++checks;                                                                  \
    if (!(x)) {                                                                \
      ++failures;                                                              \
      fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #x);             \
    }                                                                          \
  } while (0)

static int close_to(double a, double b, double rtol, double atol)
{
  return isfinite(a) && isfinite(b) && fabs(a - b) <= atol + rtol * fabs(b);
}
#define NEAR(a, b, r, t) CHECK(close_to((a), (b), (r), (t)))

static void constants_test(void)
{
  const accepted_constants_t p = accepted_constants;
  const lqc_study_t study = lqc_study_values;
  const double *factors = policy_constants.ranges.expansion_factors;
  const double *windows = policy_constants.ranges.vacuum_windows;
  const tolerance_t *tolerances = policy_constants.ranges.production_tolerances;
  CHECK(sizeof(real_t) == 8 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024);
  CHECK(sizeof(complex_t) == 2 * sizeof(double));
  CHECK(SECTOR_SCALAR == 1 && SECTOR_TENSOR == 0 && HISTORY_INSTANT == 0 &&
	HISTORY_MATTER == 1);
  CHECK(science_abi() == 2);
  CHECK(study.critical_density == 258.9784194846 &&
	study.potential_amplitude == 5.5010864361e-12);
  CHECK(study.potential_steepness == 2.0 && p.physical_pivot_mpc == 0.05);
  CHECK(study.reference_pivot_simulation == 0.0195938997090617);
  CHECK(p.reduced_planck_mass_gev == 2.435e18 &&
	p.cmb_temperature_kelvin == 2.7255);
  CHECK(p.boltzmann_gev_per_kelvin == 8.617333262e-14 &&
	p.entropy_degrees_today == 3.909);
  CHECK(p.relativistic_degrees_reheating == 106.75 &&
	p.entropy_degrees_reheating == 106.75);
  CHECK(p.hbar_c_gev_m == 1.973269804e-16 &&
	p.megaparsec_km == 3.085677581491367e19);
  CHECK(study.matter_reheating_temperature_gev == 1e9);
  const double expected[EXPANSION_COUNT] = {1., 2.,  3.,  4.5, 5.,
					    6., 7.5, 15., 25.};
  CHECK(memcmp(factors, expected, sizeof expected) == 0);
  CHECK(windows[0] == .5 && windows[1] == .75 && windows[2] == 1.0);
  CHECK(tolerances[0].background == 1e-10 && tolerances[0].mode == 1e-11 &&
	tolerances[1].background == 1e-12 && tolerances[1].mode == 1e-12);
}

static void background_equations_test(void)
{
  const double a = lqc_study_values.potential_amplitude,
	       critical = lqc_study_values.critical_density;
  CHECK(equation_squared_hyperbolic_secant(0.) == 1.0);
  CHECK(equation_squared_hyperbolic_secant(100.) > 0.0);
  CHECK(equation_t_model_potential(0.) == 0.0);
  CHECK(equation_potential_first_derivative(0.) == 0.0);
  NEAR(equation_potential_second_derivative(0.), 8.0 * a, 1e-15, 0.);
  NEAR(equation_t_model_potential(16.), a, 1e-15, 0.);
  for (int i = -5; i <= 5; ++i) {
    double phi = .2 * i, h = 1e-5;
    double first = (equation_t_model_potential(phi + h) -
		    equation_t_model_potential(phi - h)) /
		   (2 * h);
    double second = (equation_potential_first_derivative(phi + h) -
		     equation_potential_first_derivative(phi - h)) /
		    (2 * h);
    NEAR(first, equation_potential_first_derivative(phi), 1e-7, 1e-22);
    NEAR(second, equation_potential_second_derivative(phi), 1e-7, 1e-22);
  }
  double v = equation_bounce_velocity(16.),
	 rho = equation_energy_density(16., v);
  CHECK(v < 0.0);
  NEAR(rho, critical, 1e-15, 1e-12);
  NEAR(equation_friedmann_constraint(rho, 0.), 0., 0., 1e-14);
  NEAR(equation_friedmann_squared(rho), 0., 0., 1e-12);
  CHECK(equation_hubble_derivative(v, rho) > 0.0);
  CHECK(equation_gr_hubble_derivative(v) < 0.0);
  CHECK(equation_energy_density(0., 2.) == 2.);
  CHECK(equation_pressure(0., 2.) == 2.);
  CHECK(equation_gr_friedmann_squared(3.) == 1.);
  CHECK(equation_gr_hubble_derivative(2.) == -2.);
  CHECK(equation_regularized_hubble(3., .5) == .5);
  CHECK(equation_hubble_fraction_derivative(3., 2.) == 6. / critical);
  CHECK(equation_scalar_acceleration(0., 2., .5) == -3.);
  CHECK(equation_epsilon_hubble(2., -4.) == 1.);
}

static void thermal_test(void)
{
  double rho = equation_radiation_density(1e9, 106.75), out;
  NEAR(rho, pi * pi / 30. * 106.75 * 1e36, 2e-15, 0.);
  NEAR(equation_radiation_temperature(rho, 106.75), 1e9, 2e-15, 0.);
  CHECK(equation_reheating_efolds(8., 1., 0., &out) == STATUS_OK);
  NEAR(out, log(2.), 1e-15, 0.);
  CHECK(equation_reheating_efolds(1., 2., 0., &out) == STATUS_DOMAIN);
  CHECK(equation_reheating_efolds(1., 0., 0., &out) == STATUS_DOMAIN);
  CHECK(equation_reheating_efolds(1., 1., -1., &out) == STATUS_DOMAIN);
  CHECK(equation_reheating_efolds(1., 1., 0., NULL) == STATUS_DOMAIN);
  CHECK(equation_entropy_scale_ratio(1e9) > 0.);
  NEAR(equation_entropy_scale_ratio(2e9),
       .5 * equation_entropy_scale_ratio(1e9), 1e-15, 0.);
  CHECK(equation_physical_pivot_in_gev() > 0.);
  NEAR(equation_simulation_pivot(61., 1., 1e9),
       exp(1.) * equation_simulation_pivot(60., 1., 1e9), 1e-14, 0.);
  CHECK(equation_simulation_wavenumber(.05, .5) == .5);
}

static void perturbation_equations_test(void)
{
  const double f[4] = {1., 0., 0., 1.};
  double out[4];
  CHECK(equation_hybrid_tensor_mass(2., 3., 1.) == 0.);
  NEAR(equation_hybrid_scalar_potential(0., 1., .5, 1.),
       8. * lqc_study_values.potential_amplitude, 1e-15, 0.);
  CHECK(equation_hybrid_scalar_mass(2., 3., .5) == 5.);
  CHECK(equation_mode_frequency_squared(2., 3.) == 7.);
  CHECK(equation_canonical_mode_acceleration(2., 3.) == -6.);
  equation_canonical_mode_from_fundamentals(f, -2., 3., out);
  NEAR(out[0], 1. / sqrt(6.), 1e-15, 0.);
  NEAR(out[2], 2. / sqrt(6.), 1e-15, 0.);
  NEAR(out[3], -3. / sqrt(6.), 1e-15, 0.);
  CHECK(equation_wronskian_error(out[0], out[1], out[2], out[3]) < 1e-14);
  CHECK(equation_horizon_ratio(4., 2., 1.) == 2.);
  equation_rescaled_mode_state(2., 4., 8., 12., 2., 1., out);
  CHECK(out[0] == 1. && out[1] == 2. && out[2] == 1. && out[3] == 1.);
  NEAR(equation_rescaled_hybrid_mass(3., sqrt(2.), 0., 2.), 0., 0., 1e-15);
  equation_rescaled_mode_acceleration(1., 2., 3., 4., 1., 2., .5, out);
  CHECK(out[0] == -10.5 && out[1] == -17.);
  equation_curvature_perturbation(2., 4., 3., 2., out);
  CHECK(out[0] == 3. && out[1] == 6.);
  NEAR(equation_scalar_power(1., 1., 0.), 1. / (2. * pi * pi), 1e-15, 0.);
  NEAR(equation_tensor_power(1., 1., 0.), 4. / (pi * pi), 1e-15, 0.);
  CHECK(equation_gr_log_velocity_ratio_derivative(0., 1., 1., .5) == -2.5);
  NEAR(equation_gr_scalar_potential(0., 1., 1.),
       8. * lqc_study_values.potential_amplitude, 1e-15, 0.);
  equation_gr_curvature_acceleration(1., 2., 3., 4., 1., .5, 2., out);
  CHECK(out[0] == -13. && out[1] == -20.);
  NEAR(equation_adiabatic_frequency_ratio(0., 0., 1., 2.), sqrt(.5), 1e-15, 0.);
  equation_scaled_adiabatic_state(1., 0., 10., 0., out);
  CHECK(out[0] == 1. && out[1] == -1. && out[2] == -10.);
}

static void no_test(void)
{
  /* A unit oscillator has constant |u|^2 at C=0, D=1. */
  const size_t n = 129;
  double f[4 * 129], w[129], amplitude[129], summands[129], out[4];
  const double c[4] = {0., .37, -.7, 1.2}, d[4] = {1., 1.4, .8, 2.0};
  for (size_t i = 0; i < n; ++i) {
    const double t = .1 * (double)i;
    f[i] = cos(t);
    f[n + i] = -sin(t);
    f[2 * n + i] = sin(t);
    f[3 * n + i] = cos(t);
    w[i] = .1;
  }
  equation_no_amplitude_derivative(n, f, 0., 1., amplitude);
  for (size_t i = 0; i < n; ++i)
    CHECK(amplitude[i] == 0.);
  CHECK(vacuum_reduce(n, f, w, 0., 1.) == 0.);
  CHECK(vacuum_reduce_batch(n, f, w, 4, c, d, out) == 0);
  for (size_t i = 0; i < 4; ++i) {
    vacuum_summands(n, f, f + n, f + 2 * n, f + 3 * n, w, 1, 1, c[i], d[i],
		    summands);
    CHECK(out[i] == vacuum_reduce(n, f, w, c[i], d[i]));
    CHECK(out[i] == vacuum_sum(n, summands));
  }
  CHECK(vacuum_reduce_batch(n, f, w, 0, c, d, out) != 0);
  /* Transformed analytic basis, known nonzero C and nonunit D. */
  for (size_t i = 0; i < n; ++i) {
    double t = .1 * (double)i, root = sqrt(1.4);
    f[2 * n + i] = sin(t) / root;
    f[3 * n + i] = cos(t) / root;
    f[i] = root * cos(t) + .37 * f[2 * n + i];
    f[n + i] = -root * sin(t) + .37 * f[3 * n + i];
  }
  const double starts[8] = {0., 0., -.5, 0., .5, 0., .1, .1};
  double best[4];
  size_t evaluations, successes, passes, groups;
  CHECK(vacuum_minimize(n, f, w, 4, starts, best, &evaluations, &successes,
			&passes, &groups) == 0);
  NEAR(best[0], .37, 0., 1e-7);
  NEAR(best[3], 1.4, 0., 1e-7);
  CHECK(best[2] == vacuum_reduce(n, f, w, best[0], best[3]));
  CHECK(successes > 0 && passes <= groups && groups <= evaluations);
}

static void integration_test(void)
{
  const double rtol = 1e-10, field = 16.;
  const double initial[5] = {0., field, equation_bounce_velocity(field), 0.,
			     0.};
  const double atol[5] = {1e-12, 1e-12, 1e-18, 1e-12, 1e-12};
  double *records = NULL, event = NAN, out[5];
  size_t count = 0, rejected = 0, nfev = 0;
  int status = background_integrate(3, lqc_study_values.critical_density,
				    lqc_study_values.potential_amplitude,
				    lqc_study_values.potential_steepness, 0.,
				    100., rtol, INFINITY, .8, initial, atol,
				    &records, &count, &rejected, &nfev, &event);
  CHECK(status == 0 && records && count > 0 && nfev > 0 && isfinite(event));
  if (status || !records || !count || !isfinite(event)) {
    dop853_free(records);
    return;
  }
  for (size_t i = 0; i < count; ++i) {
    const double *r = records + i * 47;
    CHECK(r[1] > r[0]);
    if (i)
      CHECK(r[0] == records[(i - 1) * 47 + 1]);
  }
  records_sample(count, 5, records, 1, &event, out);
  NEAR(out[3], .8, 0., 1e-10);
  CHECK(fabs(equation_friedmann_constraint(
	    equation_energy_density(out[1], out[2]), out[3])) < 1e-8);
  /* DOP853 integrates the two real mode fundamentals on the bounce. */
  const double mode_initial[4] = {1., 0., 0., 1.};
  double *mode = NULL, mode_out[4];
  size_t mc = 0, mr = 0, mf = 0;
  status = dop853_integrate(
      count, 5, records, NULL, NULL, NULL, NULL, 0, SECTOR_SCALAR, .05,
      lqc_study_values.critical_density, lqc_study_values.potential_amplitude,
      lqc_study_values.potential_steepness, 0., event, rtol, 1e-13, .01,
      mode_initial, &mode, &mc, &mr, &mf);
  CHECK(status == 0 && mode && mc > 0 && mf > 0);
  if (!status && mode && mc) {
    records_sample(mc, 4, mode, 1, &event, mode_out);
    NEAR(mode_out[0] * mode_out[3] - mode_out[1] * mode_out[2], 1., 0., 1e-8);
  }
  dop853_free(mode);
  dop853_free(records);
}

static void background_driver_test(void)
{
  background_t bg;
  CHECK(background_abi() == 1);
  CHECK(background_build(16., 1e-10, 1, NULL, sizeof bg) == STATUS_INVALID);
  CHECK(background_build(16., 1e-10, 1, &bg, sizeof bg - 1) == STATUS_INVALID);
  CHECK(background_build(16., 1e-20, 1, &bg, sizeof bg) == STATUS_INVALID);
  background_release(&bg);
  for (size_t j = 0; j < TOLERANCE_COUNT; ++j) {
    double tol = policy_constants.ranges.production_tolerances[j].background;
    int status = background_build(16.04, tol, 1, &bg, sizeof bg);
    CHECK(status == 0);
    if (status)
      continue;
    const background_segment_t *parts[] = {&bg.bounce, &bg.preinflation,
					   &bg.inflation, &bg.late};
    for (size_t k = 0; k < 4; ++k) {
      const background_segment_t *p = parts[k];
      CHECK(p->records && p->count > 0 && p->nfev > 0);
      if (!p->records || !p->count)
	continue;
      const size_t width = 2 + 9 * p->dimension;
      CHECK(p->event_time > p->records[(p->count - 1) * width]);
      CHECK(p->event_time <= p->records[(p->count - 1) * width + 1]);
      for (size_t i = 0; i < p->count; ++i) {
	CHECK(p->records[i * width + 1] > p->records[i * width]);
	if (i)
	  CHECK(p->records[i * width] == p->records[(i - 1) * width + 1]);
      }
    }
    NEAR(bg.bounce.end_state[3], .8, 0., 1e-9);
    NEAR(bg.preinflation.end_state[0], 3., 0., 1e-9);
    NEAR(bg.late.end_state[0], bg.onset_efolds + .01, 0., 1e-9);
    CHECK(bg.constraint_error < 1e-8 && bg.end_efolds > bg.onset_efolds);
    double eta = NAN, y[4] = {NAN, NAN, NAN, NAN}, h[3] = {NAN, NAN, NAN},
	   thermal[3] = {NAN, NAN, NAN};
    CHECK(background_conformal(bg.late.count, bg.late.records,
			       bg.late.event_time, bg.onset_efolds, &eta) == 0);
    if (isfinite(eta))
      records_sample(bg.late.count, 4, bg.late.records, 1, &eta, y);
    NEAR(y[0], bg.onset_efolds, 0., 1e-10);
    CHECK(background_conformal(bg.late.count, bg.late.records,
			       bg.late.event_time, 100., &eta) == BG_ROOT);
    CHECK(background_expanding(bg.inflation.end_state[0],
			       bg.inflation.end_state[1], 0, h) == 0);
    NEAR(h[1], 1., 0., 1e-9);
    CHECK(background_thermal(&bg, HISTORY_INSTANT, thermal) == 0);
    CHECK(thermal[0] > 0. && thermal[1] == 0. && thermal[2] > 0.);
    CHECK(background_thermal(&bg, HISTORY_MATTER, thermal) == 0);
    CHECK(thermal[0] == lqc_study_values.matter_reheating_temperature_gev &&
	  thermal[1] > 0.);
    CHECK(background_thermal(&bg, 99, thermal) == STATUS_INVALID);
    background_release(&bg);
    CHECK(!bg.bounce.records && !bg.preinflation.records &&
	  !bg.inflation.records && !bg.late.records);
    background_release(&bg);
  }
  CHECK(background_build(16.04, 1e-10, 0, &bg, sizeof bg) == 0);
  CHECK(!bg.late.records && bg.inflation.records);
  background_release(&bg);
  for (int history = HISTORY_INSTANT; history <= HISTORY_MATTER; ++history) {
    for (size_t j = 0; j < TOLERANCE_COUNT; ++j) {
      for (size_t i = 0; i < EXPANSION_COUNT; ++i) {
	background_result_t r;
	const double factor = policy_constants.ranges.expansion_factors[i];
	const int status = background_calibrate(
	    history, factor,
	    policy_constants.ranges.production_tolerances[j].background, &r,
	    sizeof r);
	CHECK(status == 0);
	if (status)
	  continue;
	CHECK(r.bounce_field > 15.9 && r.bounce_field < 16.06);
	CHECK(r.bounce_velocity < 0. && r.end_efolds > r.onset_efolds);
	CHECK(r.pivot_remaining > 0. &&
	      r.pivot_remaining < r.end_efolds - r.onset_efolds);
	CHECK(r.pivot_hubble > 0. && r.end_density > 0. &&
	      r.onset_conformal > 0.);
	NEAR(r.simulation_pivot,
	     lqc_study_values.reference_pivot_simulation * factor, 1e-8, 0.);
	CHECK(fabs(r.pivot_residual) < 1e-8 && r.constraint_error < 1e-8);
	CHECK(history == HISTORY_INSTANT ? r.reheating_efolds == 0.
					 : r.reheating_efolds > 0.);
      }
    }
  }
  background_result_t r;
  CHECK(background_calibrate(99, 1., 1e-10, &r, sizeof r) == STATUS_INVALID);
  CHECK(background_calibrate(HISTORY_INSTANT, -1., 1e-10, &r, sizeof r) ==
	STATUS_INVALID);
  CHECK(background_calibrate(HISTORY_INSTANT, 1e100, 1e-10, &r, sizeof r) ==
	BG_ROOT);
}

static void mode_driver_test(void)
{
  CHECK(perturbation_abi() == 1);
  const double offsets[3] = {0., .125, 7.};
  double *grid = NULL;
  size_t n = 0;
  CHECK(mode_grid(10., 32, 8, 2, 1, offsets, &grid, &n) == 0);
  if (grid) {
    CHECK(n == 35 && grid[0] == 0. && grid[n - 1] == 10.);
    int found_a = 0, found_b = 0;
    for (size_t i = 0; i < n; ++i) {
      if (i)
	CHECK(grid[i] > grid[i - 1]);
      if (grid[i] == offsets[1])
	found_a = 1;
      if (grid[i] == offsets[2])
	found_b = 1;
    }
    CHECK(found_a && found_b);
    dop853_free(grid);
  }
  CHECK(mode_grid(10., 32, 8, 3, 1, offsets, &grid, &n) == STATUS_INVALID);
  CHECK(grid == NULL && n == 0);
  CHECK(mode_grid(10., 10000000u, 8, 1, 4, offsets, &grid, &n) == MODE_GRID);
  CHECK(grid == NULL && n == 0);
  perturbation_task_t task = {
      16.04039155949641,    1e-9,	   1e-8,
      1.959389970904881e-5, SECTOR_SCALAR, PROFILE_SMOKE};
  mode_diagnostics_t d;
  perturbation_result_t rows[MODE_ROWS];
  background_t bg;
  int status = background_build(task.field, task.background_tolerance, 1, &bg,
				sizeof bg);
  CHECK(status == 0);
  if (status)
    return;
  for (int sector = SECTOR_TENSOR; sector <= SECTOR_SCALAR; ++sector) {
    task.sector = sector;
    status = perturbation_on_background(&bg, &task, 1, rows, sizeof rows, &d,
					sizeof d);
    CHECK(status == 0);
    if (status)
      continue;
    CHECK(d.sampled_nodes > 0 && d.evaluations > 0 && d.objective_nodes > 0);
    CHECK(d.objective_grid_passes <= d.evaluations &&
	  d.objective_input_node_groups <= d.objective_nodes);
    CHECK(d.accepted > 0 && d.rhs_evaluations > 0 && d.total_conformal > 0.);
    uint64_t nodes = 0;
    for (size_t i = 0; i < MODE_ROWS; ++i) {
      const perturbation_result_t *r = rows + i;
      CHECK(r->window == policy_constants.ranges.vacuum_windows[i / 2] &&
	    r->level == (i % 2 ? 8 : 4));
      CHECK(r->vacuum_frequency > 0. && r->objective >= 0. &&
	    r->successes >= 1);
      CHECK(r->nodes > 1 && r->power > 0. && r->freeze_power > 0.);
      CHECK(r->wronskian < 1e-5 &&
	    fabs(r->freeze_power / r->power - 1.) < 1e-4);
      NEAR(r->final_efolds - r->initial_efolds, 2., 0., 1e-12);
      nodes += r->nodes;
    }
    CHECK(nodes == d.sampled_nodes);
    perturbation_result_t again[MODE_ROWS];
    mode_diagnostics_t d2;
    CHECK(perturbation_calculate(&task, sizeof task, 1, again, sizeof again,
				 &d2, sizeof d2) == 0);
    CHECK(d2.evaluations == d.evaluations &&
	  d2.objective_nodes == d.objective_nodes);
    for (size_t i = 0; i < MODE_ROWS; ++i) {
      CHECK(rows[i].power == again[i].power &&
	    rows[i].freeze_power == again[i].freeze_power);
      CHECK(rows[i].vacuum_real == again[i].vacuum_real &&
	    rows[i].vacuum_frequency == again[i].vacuum_frequency);
      CHECK(rows[i].objective == again[i].objective &&
	    rows[i].nodes == again[i].nodes);
    }
    status = perturbation_on_background(&bg, &task, 2, again, sizeof again, &d2,
					sizeof d2);
    CHECK(status == 0);
    if (!status)
      for (size_t i = 0; i < MODE_ROWS; ++i) {
	CHECK(again[i].nodes > rows[i].nodes);
	NEAR(again[i].power, rows[i].power, 1e-3, 0.);
      }
  }
  task.field += .01;
  CHECK(perturbation_on_background(&bg, &task, 1, rows, sizeof rows, &d,
				   sizeof d) == STATUS_INVALID);
  background_release(&bg);
  task.wavenumber = -1.;
  CHECK(perturbation_calculate(&task, sizeof task, 1, rows, sizeof rows, &d,
			       sizeof d) == STATUS_INVALID);
  CHECK(rows[0].nodes == 0 && d.evaluations == 0);
  CHECK(perturbation_calculate(&task, sizeof task - 1, 1, rows, sizeof rows, &d,
			       sizeof d) == STATUS_INVALID);
}

static void classical_driver_test(void)
{
  CHECK(classical_abi() == 1);
  classical_background_t bg;
  CHECK(classical_build(1e-16, &bg, sizeof bg) == STATUS_INVALID);
  CHECK(bg.segment.records == NULL);
  int status = classical_build(1e-12, &bg, sizeof bg);
  CHECK(status == 0);
  if (status)
    return;
  CHECK(bg.segment.dimension == 2 && bg.segment.count > 0);
  double state[3];
  CHECK(background_expanding(bg.segment.end_state[0], bg.segment.end_state[1],
			     1, state) == 0);
  NEAR(state[1], 1., 0., 1e-9);
  NEAR(bg.segment.event_time, 105.42928161021887, 0., 1e-8);
  for (size_t i = 0; i < bg.segment.count; ++i) {
    const double *r = bg.segment.records + 20 * i;
    CHECK(r[1] > r[0]);
    if (i)
      CHECK(r[0] == r[-19]);
  }
  const double pivot[2] = {54.740474645610234, 50.03418936650449};
  const double ratio[5] = {2e-6, 2e-4, .02, 1., 2000.};
  for (size_t h = 0; h < 2; ++h)
    for (size_t k = 0; k < 5; ++k)
      for (size_t depth = 0; depth < 3; ++depth) {
	gr_task_t task = {pivot[h], ratio[k], 100. * (double)(1u << depth),
			  1e-12, 1e-12};
	gr_result_t rows[LQC_GR_ROW_COUNT];
	gr_diagnostics_t d;
	status = classical_on_background(&bg, &task, sizeof task, rows,
					 sizeof rows, &d, sizeof d);
	CHECK(status == 0);
	if (status)
	  continue;
	CHECK(d.initial_efolds < d.crossing_efolds &&
	      d.crossing_efolds + 11. < d.end_efolds);
	CHECK(d.accepted > 0 && d.rhs_evaluations > 0);
	NEAR(d.initial_ratio, task.depth, 1e-9, 0.);
	NEAR(d.crossing_ratio, 1., 0., 1e-9);
	for (size_t j = 0; j < LQC_GR_ROW_COUNT; ++j) {
	  CHECK(rows[j].freeze_efolds == 7. + 2. * (double)j);
	  CHECK(rows[j].scalar_power > 0. && rows[j].tensor_power > 0.);
	  NEAR(rows[j].scalar_power, rows[2].scalar_power, 1e-4, 0.);
	  NEAR(rows[j].tensor_power, rows[2].tensor_power, 1e-4, 0.);
	}
	if (h == 0 && k == 3 && depth == 0) {
	  NEAR(rows[2].scalar_power, 2.1855212572745718e-9, 1e-7, 0.);
	  NEAR(rows[2].tensor_power, 3.711471485154771e-13, 1e-7, 0.);
	  gr_result_t again[LQC_GR_ROW_COUNT];
	  gr_diagnostics_t d2;
	  CHECK(classical_calculate(&task, sizeof task, again, sizeof again,
				    &d2, sizeof d2) == 0);
	  CHECK(memcmp(rows, again, sizeof rows) == 0 &&
		d.rhs_evaluations == d2.rhs_evaluations);
	}
      }
  gr_task_t bad = {54., 1., 100., 1e-10, 1e-12};
  gr_result_t rows[LQC_GR_ROW_COUNT];
  gr_diagnostics_t d;
  CHECK(classical_on_background(&bg, &bad, sizeof bad, rows, sizeof rows, &d,
				sizeof d) == STATUS_INVALID);
  CHECK(rows[0].scalar_power == 0. && d.accepted == 0);
  classical_release(&bg);
  classical_release(&bg);
  CHECK(bg.segment.records == NULL);
  bad.depth = 0.;
  CHECK(classical_calculate(&bad, sizeof bad, rows, sizeof rows, &d,
			    sizeof d) == STATUS_INVALID);
  CHECK(classical_calculate(&bad, sizeof bad - 1, rows, sizeof rows, &d,
			    sizeof d) == STATUS_INVALID);
  bad.depth = 100.;
  bad.pivot_remaining = 200.;
  CHECK(classical_calculate(&bad, sizeof bad, rows, sizeof rows, &d,
			    sizeof d) == GR_ROOT);
}

static int equal_mode_rows(const perturbation_result_t *a,
			   const perturbation_result_t *b)
{
  for (size_t i = 0; i < MODE_ROWS; ++i) {
    const perturbation_result_t *x = a + i, *y = b + i;
    if (x->window != y->window || x->level != y->level ||
	x->vacuum_real != y->vacuum_real ||
	x->vacuum_frequency != y->vacuum_frequency ||
	x->objective != y->objective || x->successes != y->successes ||
	x->nodes != y->nodes || x->power != y->power ||
	x->freeze_power != y->freeze_power || x->wronskian != y->wronskian ||
	x->initial_efolds != y->initial_efolds ||
	x->final_efolds != y->final_efolds)
      return 0;
  }
  return 1;
}

static void execution_test(void)
{
  CHECK(execution_abi() == 1);
  execution_t *ctx = NULL, *uncached = NULL;
  CHECK(execution_create(3, &ctx) == STATUS_INVALID && ctx == NULL);
  CHECK(execution_create(2, &ctx) == 0 && ctx != NULL);
  CHECK(execution_create(0, &uncached) == 0 && uncached != NULL);
  if (!ctx || !uncached)
    goto done;
  execution_task_t t = {0};
  execution_result_t r, baseline;
  t.task_id = UINT64_MAX;
  t.kind = TASK_BACKGROUND;
  t.grid_scale = 1;
  t.payload.background = (background_task_t){HISTORY_INSTANT, 5., 1e-12};
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0);
  CHECK(r.task_id == UINT64_MAX && r.kind == t.kind && r.row_count == 1 &&
	r.cache_state == CACHE_NONE);
  background_result_t calibration;
  CHECK(background_calibrate(HISTORY_INSTANT, 5., 1e-12, &calibration,
			     sizeof calibration) == 0);
  CHECK(memcmp(&calibration, &r.payload.background, sizeof calibration) == 0);
  t.kind = TASK_GR;
  t.task_id = 2;
  t.payload.gr =
      (gr_task_t){calibration.pivot_remaining, 1., 100., 1e-12, 1e-12};
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_MISS);
  CHECK(execution_run(uncached, &t, sizeof t, &baseline, sizeof baseline) ==
	    0 &&
	baseline.cache_state == CACHE_NONE);
  CHECK(memcmp(r.payload.gr.rows, baseline.payload.gr.rows,
	       sizeof r.payload.gr.rows) == 0);
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_HIT);
  CHECK(r.background_seconds == 0. && r.row_count == 3);
  t.payload.gr.background_tolerance = 1e-10;
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_MISS);
  t.payload.gr.background_tolerance = 1e-12;
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_HIT);
  t.payload.gr.background_tolerance = 1e-11;
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_EVICT);
  t.payload.gr.background_tolerance = 1e-12;
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_HIT);
  t.payload.gr.background_tolerance = 1e-10;
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_EVICT);
  t.kind = TASK_LQC;
  t.task_id = 3;
  t.payload.mode =
      (perturbation_task_t){16.04039155949641,	  1e-9,		 1e-8,
			    1.959389970904881e-5, SECTOR_SCALAR, PROFILE_SMOKE};
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_MISS);
  CHECK(execution_run(uncached, &t, sizeof t, &baseline, sizeof baseline) == 0);
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_HIT);
  CHECK(r.row_count == 6 && r.payload.mode.diag.background_seconds == 0.);
  CHECK(r.payload.mode.diag.evaluations ==
	baseline.payload.mode.diag.evaluations);
  CHECK(r.payload.mode.diag.objective_nodes ==
	baseline.payload.mode.diag.objective_nodes);
  CHECK(equal_mode_rows(r.payload.mode.rows, baseline.payload.mode.rows));
  t.payload.mode.sector = SECTOR_TENSOR;
  t.grid_scale = 2;
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_HIT);
  CHECK(execution_run(uncached, &t, sizeof t, &baseline, sizeof baseline) == 0);
  CHECK(equal_mode_rows(r.payload.mode.rows, baseline.payload.mode.rows));
  t.grid_scale = 1;
  t.payload.mode.field += .001;
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_MISS);
  t.payload.mode.field -= .001;
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_HIT);
  t.payload.mode.background_tolerance = 1e-10;
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_EVICT);
  t.payload.mode.wavenumber = -1.;
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == STATUS_INVALID &&
	r.row_count == 0 && r.status == STATUS_INVALID);
  CHECK(r.payload.mode.rows[0].nodes == 0);
  t.payload.mode.wavenumber = 1.959389970904881e-5;
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_HIT);
  execution_clear(ctx);
  execution_clear(ctx);
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == 0 &&
	r.cache_state == CACHE_MISS);
  CHECK(execution_run(ctx, &t, sizeof t - 1, &r, sizeof r) == STATUS_INVALID &&
	r.row_count == 0);
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r - 1) == STATUS_INVALID);
  CHECK(execution_run(NULL, &t, sizeof t, &r, sizeof r) == STATUS_INVALID &&
	r.row_count == 0);
  t.kind = 99;
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == STATUS_INVALID &&
	r.row_count == 0);
  t.kind = TASK_GR;
  t.payload.gr = (gr_task_t){200., 1., 100., 1e-12, 1e-12};
  CHECK(execution_run(ctx, &t, sizeof t, &r, sizeof r) == GR_ROOT &&
	r.row_count == 0);
  CHECK(r.payload.gr.rows[0].scalar_power == 0. &&
	r.payload.gr.diag.accepted == 0);
done:
  execution_destroy(&ctx);
  execution_destroy(&ctx);
  execution_destroy(&uncached);
  CHECK(ctx == NULL && uncached == NULL);
}

static void scheduling_test(void)
{
  schedule_item_t items[5] = {0};
  const double priority[5] = {10., 9.5, 9.3, 8., 7.};
  const double field[5] = {16.04, 16.05, 16.04, 16.06, 16.04};
  for (size_t i = 0; i < 5; ++i) {
    items[i].task.task_id = i + 1;
    items[i].task.kind = TASK_LQC;
    items[i].task.grid_scale = 1;
    items[i].task.payload.mode = (perturbation_task_t){
	field[i], 1e-12, 1e-12, .01, SECTOR_SCALAR, PROFILE_SMOKE};
    items[i].priority = priority[i];
  }
  scheduler_t *s = NULL;
  size_t index;
  int32_t expected;
  CHECK(scheduling_abi() == 1);
  CHECK(schedule_weight(&items[0].task, sizeof items[0].task, 2000.) > 0.);
  CHECK(isnan(schedule_weight(&items[0].task, sizeof items[0].task, -1.)));
  CHECK(scheduler_create(items, 5, sizeof *items, 1, 1, .9, &s) == 0);
  if (!s)
    return;
  CHECK(scheduler_take(s, 0, &index, &expected) == 1 && index == 0 &&
	expected == CACHE_MISS);
  CHECK(scheduler_take(s, 0, &index, &expected) == -1);
  CHECK(scheduler_complete(s, 0, 0, CACHE_MISS) == 0);
  CHECK(scheduler_take(s, 0, &index, &expected) == 1 && index == 2 &&
	expected == CACHE_HIT);
  CHECK(scheduler_complete(s, 0, 2, CACHE_HIT) == 0);
  CHECK(scheduler_take(s, 0, &index, &expected) == 1 && index == 1 &&
	expected == CACHE_MISS);
  CHECK(scheduler_complete(s, 0, 1, CACHE_MISS) == 0);
  CHECK(scheduler_take(s, 0, &index, &expected) == 1 && index == 3 &&
	expected == CACHE_EVICT);
  CHECK(scheduler_complete(s, 0, 3, CACHE_EVICT) == 0);
  CHECK(scheduler_take(s, 0, &index, &expected) == 1 && index == 4 &&
	expected == CACHE_EVICT);
  CHECK(scheduler_complete(s, 0, 4, CACHE_EVICT) == 0);
  CHECK(scheduler_take(s, 0, &index, &expected) == 0);
  scheduler_destroy(&s);
  scheduler_destroy(&s);
  CHECK(!s);
  CHECK(scheduler_create(items, 5, sizeof *items, 2, 0, 1., &s) == 0);
  if (!s)
    return;
  CHECK(scheduler_take(s, 0, &index, &expected) == 1 && index == 0 &&
	expected == CACHE_MISS);
  CHECK(scheduler_take(s, 1, &index, &expected) == 1 && index == 1 &&
	expected == CACHE_MISS);
  CHECK(scheduler_complete(s, 0, 0, CACHE_MISS) == 0);
  CHECK(scheduler_take(s, 0, &index, &expected) == 1 && index == 2 &&
	expected == CACHE_HIT);
  CHECK(scheduler_complete(s, 0, 2, CACHE_MISS) == STATUS_INVALID);
  CHECK(scheduler_take(s, 0, &index, &expected) == -1);
  scheduler_destroy(&s);
  items[1].task.task_id = items[0].task.task_id;
  CHECK(scheduler_create(items, 5, sizeof *items, 1, 1, .9, &s) ==
	    STATUS_INVALID &&
	!s);
  items[1].task.kind = TASK_GR;
  items[1].task.payload.gr = (gr_task_t){54.7, 1., 100., 1e-12, 1e-12};
  CHECK(scheduler_create(items, 5, sizeof *items, 1, 1, .9, &s) == 0);
  scheduler_destroy(&s);
  items[1].priority = NAN;
  CHECK(scheduler_create(items, 5, sizeof *items, 1, 1, .9, &s) ==
	    STATUS_INVALID &&
	!s);
  CHECK(scheduler_create(items, 5, sizeof *items - 1, 1, 1, .9, &s) ==
	STATUS_INVALID);
}

static void ipc_test(void)
{
  unsigned char frame[WORKFLOW_IPC_FRAME_BYTES],
      again[WORKFLOW_IPC_FRAME_BYTES];
  const char id[] =
      "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
  CHECK(ipc_hello(frame, id) == 0);
  CHECK(ipc_check_hello(frame, id) == 0);
  frame[4] ^= 1;
  CHECK(ipc_check_hello(frame, id) != 0);
  execution_task_t t = {0}, decoded;
  t.task_id = UINT64_MAX;
  t.kind = TASK_LQC;
  t.grid_scale = 4;
  t.payload.mode = (perturbation_task_t){16.04, 1e-12,	       1e-12,
					 .01,	SECTOR_SCALAR, PROFILE_SMOKE};
  CHECK(ipc_encode_task(frame, &t) == 0);
  CHECK(ipc_decode_task(frame, &decoded) == 0);
  CHECK(decoded.task_id == UINT64_MAX && decoded.grid_scale == 4);
  CHECK(ipc_encode_task(again, &decoded) == 0 &&
	!memcmp(frame, again, sizeof frame));
  frame[WORKFLOW_IPC_FRAME_BYTES - 1] = 1;
  CHECK(ipc_decode_task(frame, &decoded) != 0);
  frame[WORKFLOW_IPC_FRAME_BYTES - 1] = 0;
  frame[12] = 1;
  CHECK(ipc_decode_task(frame, &decoded) != 0);
  execution_result_t r = {0}, v;
  worker_meta_t m = {123, 1, 2, 3, 4., 5.}, n;
  r.task_id = UINT64_MAX;
  r.kind = TASK_LQC;
  r.row_count = MODE_ROWS;
  r.cache_state = CACHE_HIT;
  for (size_t j = 0; j < MODE_ROWS; ++j) {
    r.payload.mode.rows[j].nodes = UINT64_MAX - j;
    r.payload.mode.rows[j].vacuum_real = -0.;
    r.payload.mode.rows[j].power = 1e-9;
  }
  r.payload.mode.diag.evaluations = UINT64_MAX - 7;
  CHECK(ipc_encode_result(frame, &r, &m) == 0);
  CHECK(ipc_decode_result(frame, &v, &n) == 0);
  CHECK(v.task_id == UINT64_MAX && n.pid == 123 && n.end_clock == 5.);
  CHECK(v.payload.mode.rows[0].nodes == UINT64_MAX &&
	signbit(v.payload.mode.rows[0].vacuum_real));
  CHECK(v.payload.mode.diag.evaluations == UINT64_MAX - 7);
  CHECK(ipc_encode_result(again, &v, &n) == 0 &&
	!memcmp(frame, again, sizeof frame));
  frame[8] ^= 1;
  CHECK(ipc_decode_result(frame, &v, &n) != 0);
  r.status = 21;
  r.row_count = 0;
  CHECK(ipc_encode_result(frame, &r, &m) == 0);
  CHECK(ipc_decode_result(frame, &v, &n) == 0 && v.status == 21 &&
	v.row_count == 0);
}

static void provenance_test(void)
{
  unsigned char a[WORKFLOW_IPC_FRAME_BYTES], b[WORKFLOW_IPC_FRAME_BYTES];
  execution_task_t t = {0};
  execution_result_t r;
  execution_t *ctx = NULL;
  CHECK(provenance_abi() == 1 && ipc_abi() == IPC_ABI);
  t.task_id = 7;
  t.kind = TASK_BACKGROUND;
  t.grid_scale = 1;
  t.payload.background = (background_task_t){HISTORY_INSTANT, 5., 1e-10};
  CHECK(provenance_task(&t, sizeof t, a, sizeof a) == 0);
  CHECK(provenance_task(&t, sizeof t - 1, a, sizeof a) != 0);
  CHECK(provenance_task(&t, sizeof t, a, sizeof a - 1) != 0);
  t.task_id = 8;
  CHECK(provenance_task(&t, sizeof t, b, sizeof b) == 0);
  CHECK(memcmp(a, b, sizeof a) != 0);
  t.task_id = 7;
  t.payload.background.factor = NAN;
  CHECK(provenance_task(&t, sizeof t, b, sizeof b) != 0);
  t.payload.background.factor = 5.;
  CHECK(execution_create(0, &ctx) == 0);
  if (!ctx)
    return;
  int status = execution_run(ctx, &t, sizeof t, &r, sizeof r);
  CHECK(status == 0);
  if (!status) {
    CHECK(provenance_result(&t, sizeof t, &r, sizeof r, a, sizeof a) == 0);
    r.elapsed = 123.;
    r.cpu_seconds = 42.;
    r.payload.background.reheating_efolds = -0.;
    CHECK(provenance_result(&t, sizeof t, &r, sizeof r, b, sizeof b) == 0);
    CHECK(memcmp(a, b, sizeof a) == 0);
    r.payload.background.pivot_residual += 1e-12;
    CHECK(provenance_result(&t, sizeof t, &r, sizeof r, b, sizeof b) == 0);
    CHECK(memcmp(a, b, sizeof a) != 0);
    r.payload.background.pivot_residual = NAN;
    CHECK(provenance_result(&t, sizeof t, &r, sizeof r, b, sizeof b) != 0);
    r.payload.background.pivot_residual = 0.;
    r.task_id = 9;
    CHECK(provenance_result(&t, sizeof t, &r, sizeof r, b, sizeof b) != 0);
    r.task_id = 7;
    r.row_count = 0;
    CHECK(provenance_result(&t, sizeof t, &r, sizeof r, b, sizeof b) != 0);
  }
  execution_destroy(&ctx);
}

#define SCIENCE_CASE(name)                                                     \
  static int name(void)                                                        \
  {                                                                            \
    const unsigned previous_failures = failures;                               \
    name##_test();                                                             \
    return failures != previous_failures;                                      \
  }

SCIENCE_CASE(constants)
SCIENCE_CASE(background_equations)
SCIENCE_CASE(thermal)
SCIENCE_CASE(perturbation_equations)
SCIENCE_CASE(no)
SCIENCE_CASE(integration)
SCIENCE_CASE(background_driver)
SCIENCE_CASE(mode_driver)
SCIENCE_CASE(classical_driver)
SCIENCE_CASE(execution)
SCIENCE_CASE(scheduling)
SCIENCE_CASE(ipc)
SCIENCE_CASE(provenance)

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(constants),
      TEST_CASE(background_equations),
      TEST_CASE(thermal),
      TEST_CASE(perturbation_equations),
      TEST_CASE(no),
      TEST_CASE(integration),
      TEST_CASE(background_driver),
      TEST_CASE(mode_driver),
      TEST_CASE(classical_driver),
      TEST_CASE(execution),
      TEST_CASE(scheduling),
      TEST_CASE(ipc),
      TEST_CASE(provenance),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
