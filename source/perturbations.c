/* Complete hybrid-LQC mode lifecycle. All numerical allocations are local.
 * The solver uses strict FP64 grouping. */
#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif
#include <constants.h>
#include <float.h>
#include <perturbations.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif

static double wall_clock(void)
{
#ifdef _WIN32
  LARGE_INTEGER t, f;
  QueryPerformanceCounter(&t);
  QueryPerformanceFrequency(&f);
  return (double)t.QuadPart / (double)f.QuadPart;
#else
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
#endif
}

static double cpu_clock(void)
{
#ifdef _WIN32
  FILETIME c, e, k, u;
  if (!GetProcessTimes(GetCurrentProcess(), &c, &e, &k, &u))
    return 0.;
  ULARGE_INTEGER a, b;
  a.LowPart = k.dwLowDateTime;
  a.HighPart = k.dwHighDateTime;
  b.LowPart = u.dwLowDateTime;
  b.HighPart = u.dwHighDateTime;
  return (double)(a.QuadPart + b.QuadPart) * 1e-7;
#else
  return (double)clock() / CLOCKS_PER_SEC;
#endif
}

int perturbation_abi(void) { return PERTURBATION_ABI; }

static int finite_array(const double *x, size_t n)
{
  for (size_t i = 0; i < n; ++i)
    if (!isfinite(x[i]))
      return 0;
  return 1;
}

int mode_task_valid(const perturbation_task_t *t, int scale)
{
  return t && isfinite(t->field) && isfinite(t->background_tolerance) &&
	 t->background_tolerance >=
	     policy_constants.quality.min_tolerance_eps * DBL_EPSILON &&
	 isfinite(t->mode_tolerance) &&
	 t->mode_tolerance >=
	     policy_constants.quality.min_tolerance_eps * DBL_EPSILON &&
	 isfinite(t->wavenumber) && t->wavenumber > 0. &&
	 (t->sector == SECTOR_TENSOR || t->sector == SECTOR_SCALAR) &&
	 (t->profile == PROFILE_SMOKE || t->profile == PROFILE_PRODUCTION) &&
	 (scale == 1 || scale == 2 || scale == 4);
}

static int valid_segment(const background_segment_t *s, size_t dimension)
{
  return s->records && s->count &&
	 s->count <= policy_constants.solver.max_records &&
	 s->dimension == dimension && isfinite(s->event_time) &&
	 s->event_time > s->records[0] &&
	 s->event_time <= s->records[(s->count - 1) * (2 + 9 * dimension) + 1];
}

static int cmp_double(const void *a, const void *b)
{
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

int mode_grid(double end, size_t base, size_t early, int stride, int scale,
	      const double *offsets, double **grid, size_t *n)
{
  if (!grid || !n)
    return STATUS_INVALID;
  *grid = NULL;
  *n = 0;
  if (!(end > 0.) || !isfinite(end) || !offsets || !finite_array(offsets, 3) ||
      offsets[0] != 0. || offsets[1] < 0. || offsets[2] < offsets[1] || !base ||
      !early || (stride != 1 && stride != 2) ||
      (scale != 1 && scale != 2 && scale != 4) ||
      base > policy_constants.solver.max_mode_grid ||
      early > policy_constants.solver.max_mode_grid)
    return STATUS_INVALID;
  const size_t nf = base * 2 * (size_t)scale, ne = early * 2 * (size_t)scale;
  const size_t capacity = nf / (size_t)stride + ne / (size_t)stride + 5;
  if (capacity > policy_constants.solver.max_mode_grid)
    return MODE_GRID;
  double *g = malloc(capacity * sizeof *g);
  if (!g)
    return 5;
  const double e = fmin(policy_constants.solver.mode_early_duration, end),
	       df = end / (double)nf, de = e / (double)ne;
  size_t k = 0;
  /* Multiply by the step and assign the final endpoint explicitly. */
  for (size_t i = 0; i <= nf; i += (size_t)stride)
    g[k++] = i == nf ? end : (double)i * df;
  for (size_t i = 0; i <= ne; i += (size_t)stride)
    g[k++] = i == ne ? e : (double)i * de;
  for (size_t i = 0; i < 3; ++i)
    g[k++] = fmin(offsets[i], end);
  qsort(g, k, sizeof *g, cmp_double);
  size_t used = 1;
  for (size_t i = 1; i < k; ++i)
    if (g[i] > g[used - 1])
      g[used++] = g[i];
  if (used < 2 || g[0] != 0. || g[used - 1] != end) {
    free(g);
    return MODE_GRID;
  }
  *grid = g;
  *n = used;
  return 0;
}

static int omega_squared(const background_segment_t *s, int kind, int scalar,
			 double k, double time, double *out)
{
  double y[5], h[3];
  records_sample(s->count, s->dimension, s->records, 1, &time, y);
  const double rho = equation_energy_density(y[1], y[2]);
  double H;
  if (kind == 0)
    H = equation_regularized_hubble(rho, y[3]);
  else {
    int status = background_expanding(y[1], y[2], 0, h);
    if (status)
      return status;
    H = h[0];
  }
  const double a = exp(y[0]);
  double m = equation_hybrid_tensor_mass(a, rho, equation_pressure(y[1], y[2]));
  if (scalar)
    m = equation_hybrid_scalar_mass(
	a, m, equation_hybrid_scalar_potential(y[1], y[2], H, rho));
  *out = equation_mode_frequency_squared(k, m);
  return isfinite(*out) ? 0 : MODE_SAMPLE;
}

static int integrate_mode(const background_segment_t *bg, int kind,
			  const perturbation_task_t *t, double start,
			  double end, double atol, double maxstep,
			  const double *initial, mode_segment_t *mode,
			  mode_diagnostics_t *d)
{
  size_t rejected = 0, nfev = 0;
  const double wall = wall_clock(), cpu = cpu_clock();
  int status = dop853_integrate(
      bg->count, bg->dimension, bg->records, NULL, NULL, NULL, NULL, kind,
      t->sector, t->wavenumber, lqc_study_values.critical_density,
      lqc_study_values.potential_amplitude,
      lqc_study_values.potential_steepness, start, end, t->mode_tolerance, atol,
      maxstep, initial, &mode->records, &mode->count, &rejected, &nfev);
  d->integration_seconds += wall_clock() - wall;
  d->integration_cpu_seconds += cpu_clock() - cpu;
  d->accepted += mode->count;
  d->rejected += rejected;
  d->rhs_evaluations += nfev;
  return status;
}

static int inflation_state(const background_t *bg, double n, double *y,
			   double *h)
{
  records_sample(bg->inflation.count, 3, bg->inflation.records, 1, &n, y);
  return background_expanding(y[0], y[1], 0, h);
}

static int crossing(const background_t *bg, double k, double *out)
{
  double lo = bg->onset_efolds, hi = bg->end_efolds, y[3], h[3];
  int status = inflation_state(bg, lo, y, h);
  if (status)
    return status;
  if (k <= exp(lo) * h[0]) {
    *out = lo;
    return 0;
  }
  status = inflation_state(bg, hi, y, h);
  if (status)
    return status;
  if (k > exp(hi) * h[0])
    return MODE_HORIZON;
  for (size_t i = 0; i < policy_constants.solver.root_iterations; ++i) {
    double mid = lo + (hi - lo) * .5;
    if (mid == lo || mid == hi ||
	hi - lo <= policy_constants.solver.mode_root_width) {
      *out = mid;
      return 0;
    }
    status = inflation_state(bg, mid, y, h);
    if (status)
      return status;
    if (exp(mid) * h[0] < k)
      lo = mid;
    else
      hi = mid;
  }
  return MODE_HORIZON;
}

/* Prepare SoA directly; the minimizer consumes already-scaled fundamentals.
 * Each point is assigned to exactly one local clock, including boundaries. */
static int prepare(const mode_segment_t *s, const double *grid, size_t n,
		   double nu, double *f, double *w, mode_diagnostics_t *d)
{
  const double wall = wall_clock(), cpu = cpu_clock();
  const double root = sqrt(nu), inv = 1. / root;
  size_t seg = 0;
  for (size_t i = 0; i < n; ++i) {
    while (seg < 2 && grid[i] >= s[seg].offset + s[seg].duration)
      ++seg;
    double time = grid[i] - s[seg].offset, y[4];
    if (time < 0. ||
	time > s[seg].duration +
		   policy_constants.solver.mode_sample_time_tolerance)
      return MODE_SAMPLE;
    time = fmin(time, s[seg].duration);
    records_sample(s[seg].count, 4, s[seg].records, 1, &time, y);
    for (size_t j = 0; j < 4; ++j)
      f[j * n + i] = y[j] * (j < 2 ? inv : root);
    if (i == 0)
      w[i] = (grid[1] - grid[0]) / 2.;
    else if (i == n - 1)
      w[i] = (grid[i] - grid[i - 1]) / 2.;
    else
      w[i] = ((grid[i] - grid[i - 1]) + (grid[i + 1] - grid[i])) / 2.;
    if (!(w[i] > 0.) || !isfinite(w[i]))
      return MODE_GRID;
  }
  d->sampling_seconds += wall_clock() - wall;
  d->sampling_cpu_seconds += cpu_clock() - cpu;
  d->sampled_nodes += n;
  return finite_array(f, 4 * n) ? 0 : MODE_SAMPLE;
}

static int minimize(size_t n, const double *f, const double *w, double nu,
		    int warm, double *previous, double *best, size_t *successes,
		    mode_diagnostics_t *d)
{
  double starts[8];
  memcpy(starts, policy_constants.vacuum.starts, sizeof starts);
  if (warm) {
    starts[6] = previous[0] / nu;
    starts[7] = log(previous[1] / nu);
  }
  size_t evaluations = 0, passes = 0, groups = 0;
  const double wall = wall_clock(), cpu = cpu_clock();
  int status = vacuum_minimize(n, f, w, warm ? 4 : 3, starts, best,
			       &evaluations, successes, &passes, &groups);
  d->minimizer_seconds += wall_clock() - wall;
  d->minimizer_cpu_seconds += cpu_clock() - cpu;
  d->evaluations += evaluations;
  d->objective_nodes += (uint64_t)evaluations * n;
  d->objective_grid_passes += passes;
  d->objective_input_node_groups += (uint64_t)groups * n;
  if (n > d->max_grid_nodes)
    d->max_grid_nodes = n;
  if (status || !finite_array(best, 4) || !*successes || !(best[3] > 0.) ||
      best[2] < 0. || passes > groups || groups > evaluations)
    return MODE_VACUUM;
  previous[0] = best[0] * nu;
  previous[1] = best[3] * nu;
  return finite_array(previous, 2) && previous[1] > 0. ? 0 : MODE_VACUUM;
}

int perturbation_on_background(const background_t *bg,
			       const perturbation_task_t *t, int scale,
			       perturbation_result_t *rows, size_t rows_size,
			       mode_diagnostics_t *d, size_t diag_size)
{
  if (!rows || rows_size != MODE_ROWS * sizeof *rows || !d ||
      diag_size != sizeof *d)
    return STATUS_INVALID;
  memset(rows, 0, rows_size);
  memset(d, 0, sizeof *d);
  if (!mode_task_valid(t, scale) || !bg || !valid_segment(&bg->bounce, 5) ||
      !valid_segment(&bg->preinflation, 4) || !valid_segment(&bg->late, 4) ||
      !valid_segment(&bg->inflation, 3) || !isfinite(bg->constraint_error) ||
      bg->bounce.records[3] != t->field || bg->constraint_error < 0. ||
      bg->constraint_error >
	  fmax(policy_constants.quality.constraint_floor,
	       policy_constants.quality.constraint_tol_factor *
		   t->background_tolerance) ||
      !isfinite(bg->onset_efolds) || !isfinite(bg->end_efolds) ||
      bg->onset_efolds <= 4. || bg->end_efolds <= bg->onset_efolds)
    return STATUS_INVALID;
  int status = 0;
  const double onset = bg->onset_efolds,
	       match =
		   onset - policy_constants.solver.matching_efolds_before_onset,
	       k = t->wavenumber;
  double match_eta, onset_eta, initial[4] = {1., 0., 0., 1.}, match_f[4],
			       max_frequency = 0., nu2;
  double offsets[3], total = 0., cross, ev[2], y[3], h[3], match_h, match_a;
  double *grid = NULL, *data = NULL;
  mode_segment_t sol[3] = {{0}}, late = {0};
  perturbation_result_t result[MODE_ROWS] = {{0}};
  const background_segment_t *segments[3] = {&bg->bounce, &bg->preinflation,
					     &bg->late};
  d->background_constraint = bg->constraint_error;
  d->onset_efolds = onset;
  d->end_efolds = bg->end_efolds;
  status = background_conformal(bg->late.count, bg->late.records,
				bg->late.event_time, match, &match_eta);
  if (status)
    goto done;
  status = background_conformal(bg->late.count, bg->late.records,
				bg->late.event_time, onset, &onset_eta);
  if (status)
    goto done;
  const double duration[3] = {bg->bounce.event_time,
			      bg->preinflation.event_time, onset_eta};
  const double maxstep = fmin(t->profile == PROFILE_PRODUCTION
				  ? policy_constants.solver.mode_prod_step
				  : policy_constants.solver.mode_smoke_step,
			      policy_constants.solver.mode_phase_step / k);
  for (size_t i = 0; i < 3; ++i) {
    offsets[i] = total;
    sol[i].offset = total;
    sol[i].duration = duration[i];
    status = integrate_mode(segments[i], i ? 1 : 0, t, 0., duration[i],
			    t->mode_tolerance *
				policy_constants.solver.mode_atol_factor,
			    maxstep, initial, &sol[i], d);
    if (status)
      goto done;
    memcpy(initial, sol[i].records + (sol[i].count - 1) * 38 + 6,
	   sizeof initial);
    total += duration[i];
    const double step =
	duration[i] / (double)policy_constants.solver.frequency_intervals;
    for (size_t j = 0; j <= policy_constants.solver.frequency_intervals; ++j) {
      double omega2, point = j == policy_constants.solver.frequency_intervals
				 ? duration[i]
				 : (double)j * step;
      status =
	  omega_squared(segments[i], i ? 1 : 0, t->sector, k, point, &omega2);
      if (status)
	goto done;
      max_frequency = fmax(max_frequency, sqrt(fabs(omega2)));
    }
  }
  d->total_conformal = total;
  records_sample(sol[2].count, 4, sol[2].records, 1, &match_eta, match_f);
  status = omega_squared(segments[0], 0, t->sector, k, 0., &nu2);
  if (status)
    goto done;
  if (!(nu2 > 0.) || !finite_array(match_f, 4)) {
    status = MODE_SAMPLE;
    goto done;
  }
  const double nu = sqrt(nu2);
  status = crossing(bg, k, &cross);
  if (status)
    goto done;
  ev[0] = fmax(onset + policy_constants.solver.freeze_onset[0],
	       cross + policy_constants.solver.freeze_crossing[0]);
  ev[1] = fmax(onset + policy_constants.solver.freeze_onset[1],
	       cross + policy_constants.solver.freeze_crossing[1]);
  if (!(ev[1] < bg->end_efolds)) {
    status = MODE_FREEZE;
    goto done;
  }
  status = inflation_state(bg, match, y, h);
  if (status)
    goto done;
  match_h = h[0];
  match_a = exp(match);
  const int level0 = t->profile == PROFILE_PRODUCTION
			 ? policy_constants.solver.production_level
			 : policy_constants.solver.smoke_level;
  const size_t min_intervals =
      t->profile == PROFILE_PRODUCTION
	  ? policy_constants.solver.production_intervals
	  : policy_constants.solver.smoke_intervals;
  const size_t early = t->profile == PROFILE_PRODUCTION
			   ? policy_constants.solver.production_early
			   : policy_constants.solver.smoke_early;
  for (size_t i = 0; i < WINDOW_COUNT; ++i) {
    const double window = policy_constants.ranges.vacuum_windows[i],
		 end = window * total;
    const double required = ceil((double)level0 * end * max_frequency / pi);
    if (!isfinite(required) ||
	required > (double)policy_constants.solver.max_mode_grid) {
      status = MODE_GRID;
      goto done;
    }
    const size_t base = (size_t)fmax((double)min_intervals, required);
    double previous[2] = {0., 0.};
    for (int j = 0; j < 2; ++j) {
      size_t n = 0, successes = 0;
      double best[4], mode[4], rescaled[4], values[8], powers[2];
      status =
	  mode_grid(end, base, early, j ? 1 : 2, scale, offsets, &grid, &n);
      if (status)
	goto done;
      data = malloc(5 * n * sizeof *data);
      if (!data) {
	status = 5;
	goto done;
      }
      status = prepare(sol, grid, n, nu, data, data + 4 * n, d);
      if (status)
	goto done;
      status =
	  minimize(n, data, data + 4 * n, nu, j, previous, best, &successes, d);
      if (status)
	goto done;
      free(grid);
      grid = NULL;
      free(data);
      data = NULL;
      equation_canonical_mode_from_fundamentals(match_f, previous[0],
						previous[1], mode);
      equation_rescaled_mode_state(mode[0], mode[1], mode[2], mode[3], match_a,
				   match_h, rescaled);
      const double atol = fmax(hypot(rescaled[0], rescaled[1]),
			       hypot(rescaled[2], rescaled[3])) *
			  t->mode_tolerance *
			  policy_constants.solver.mode_atol_factor;
      status = integrate_mode(&bg->inflation, 2, t, match, ev[1], atol,
			      policy_constants.solver.mode_inflation_step,
			      rescaled, &late, d);
      if (status)
	goto done;
      records_sample(late.count, 4, late.records, 2, ev, values);
      dop853_free(late.records);
      late.records = NULL;
      late.count = 0;
      for (size_t l = 0; l < 2; ++l) {
	status = inflation_state(bg, ev[l], y, h);
	if (status)
	  goto done;
	const double *v = values + 4 * l;
	if (t->sector == SECTOR_SCALAR) {
	  double curv[2];
	  equation_curvature_perturbation(v[0], v[1], h[0], y[1], curv);
	  powers[l] = equation_scalar_power(k, curv[0], curv[1]);
	} else
	  powers[l] = equation_tensor_power(k, v[0], v[1]);
      }
      const double wr =
	  equation_wronskian_error(mode[0], mode[1], mode[2], mode[3]);
      if (!finite_array(powers, 2) || !(powers[0] > 0.) || !(powers[1] > 0.) ||
	  !isfinite(wr) ||
	  wr > (t->profile == PROFILE_PRODUCTION
		    ? policy_constants.quality.wronskian_production
		    : policy_constants.quality.wronskian_smoke) ||
	  fabs(powers[1] - powers[0]) / powers[0] >
	      (t->profile == PROFILE_PRODUCTION
		   ? policy_constants.quality.freeze_production
		   : policy_constants.quality.freeze_smoke)) {
	status = MODE_QUALITY;
	goto done;
      }
      perturbation_result_t row = {window,	level0 * (j + 1),
				   previous[0], previous[1],
				   best[2],	(int32_t)successes,
				   (uint64_t)n, powers[0],
				   powers[1],	wr,
				   ev[0],	ev[1]};
      result[2 * i + (size_t)j] = row;
    }
  }
  memcpy(rows, result, sizeof result);
done:
  free(grid);
  free(data);
  dop853_free(late.records);
  for (size_t i = 0; i < 3; ++i)
    dop853_free(sol[i].records);
  return status;
}

int perturbation_calculate(const perturbation_task_t *t, size_t task_size,
			   int scale, perturbation_result_t *rows,
			   size_t rows_size, mode_diagnostics_t *d,
			   size_t diag_size)
{
  if (!rows || rows_size != MODE_ROWS * sizeof *rows || !d ||
      diag_size != sizeof *d)
    return STATUS_INVALID;
  memset(rows, 0, rows_size);
  memset(d, 0, sizeof *d);
  if (task_size != sizeof *t || !mode_task_valid(t, scale))
    return STATUS_INVALID;
  background_t bg;
  const double wall = wall_clock(), cpu = cpu_clock();
  int status =
      background_build(t->field, t->background_tolerance, 1, &bg, sizeof bg);
  const double elapsed = wall_clock() - wall, used = cpu_clock() - cpu;
  if (status)
    return status;
  status =
      perturbation_on_background(&bg, t, scale, rows, rows_size, d, diag_size);
  d->background_seconds = elapsed;
  d->background_cpu_seconds = used;
  background_release(&bg);
  return status;
}
