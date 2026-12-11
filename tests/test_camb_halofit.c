#include "test_cases.h"
#include <camb/camb_halofit.h>
#include <camb/camb_hmcode.h>
#include <camb/camb_matter.h>
#include <constants.h>
#include <math.h>
static int halofit_reference(void)
{
  /* CAMB 1.6.6 THalofit%GetNonLinRatios for P(k/h)=40/(k/h)^2
	 * in (Mpc/h)^3. Compare the squared ratios, P_NL/P_L.
	 */
  static const double reference[][6] = {
      {1., .9984975187170168, 1.048712128663766, 4.562767400676059,
       8.843368959019251, 2.464487371892554},
      {1., .9984975184879240, 1.048598189141474, 4.512504087738503,
       18.75768585414095, 18.46320368531478},
      {1., .9984975172145368, 1.048716999389560, 4.598042325435229,
       12.76505343852888, 3.914474868815874},
      {1., .9672792426014787, .8850433928042950, 3.863692990968978,
       20.00668560989645, 10.33075204238621},
  };
  const double kh[] = {.001, .01, .1, 1., 10., 100.};
  camb_halofit_cosmology_t model = {.h = .7,
				    .omega_m0 = .3,
				    .omega_de0 = .69991461831174728,
				    .a = 1.,
				    .w = -1.};
  double k[6], power[6], nonlinear[6];
  camb_matter_power_t paired[6] = {{0}};
  camb_matter_amplitude_t growth[6];
  const size_t epoch = 0;
  late_point_t point = {.a = 1.};
  cmb_history_t history = {.count = 1, .background = &point};
  cmb_cosmology_t cmb = {.hubble = 70., .omega_b = .022, .omega_c = .125};
  camb_halofit_scale_t scale;

  for (size_t i = 0; i < 6; ++i) {
    k[i] = kh[i] * model.h;
    power[i] = 40. / (kh[i] * kh[i] * model.h * model.h * model.h);
  }
  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    model.version = (camb_halofit_version_t)(i + 1);
    if (camb_halofit(&model, k, power, 6, nonlinear, &scale) ||
	fabs(scale.k_nonlinear - .389566351934) > 1e-10 ||
	fabs(scale.effective_index + 2.) > 1e-7 || fabs(scale.curvature) > 1e-7)
      return 1;
    for (size_t j = 0; j < 6; ++j)
      if (fabs(nonlinear[j] / power[j] / reference[i][j] - 1.) > 1e-10)
	return 1;
  }

  history.summary.omega_lambda = model.omega_de0 * model.h * model.h;
  for (size_t i = 0; i < 6; ++i) {
    paired[i].total = power[i];
    paired[i].gr_total = power[i] * 1e-10;
  }
  if (camb_matter_lensing_growth(&cmb, &history, &epoch, 1, k, 6, paired,
				 CAMB_HALOFIT_TAKAHASHI, .965,
				 (camb_hmcode_feedback_t){0}, growth))
    return 1;
  for (size_t i = 0; i < 6; ++i)
    if (fabs(growth[i].lqc - sqrt(reference[3][i])) > 1e-10 ||
	growth[i].gr != 1.)
      return 1;
  /* Independent midpoint integration on 120,000 log-a cells. */
  camb_halofit_cosmology_t evolving = model;
  double w, equivalent_power[6];

  evolving.omega_de0 = .69991;
  evolving.wa = .4;
  if (camb_casarini_equivalent_w(&evolving, .00009, 1. / 1091., &w) ||
      fabs(w + .8766106895071517) > 2e-6 ||
      camb_halofit_casarini(&evolving, .00009, 1. / 1091., k, power, 6,
			    nonlinear, &scale))
    return 1;
  evolving.w = w;
  evolving.wa = 0.;
  if (camb_halofit(&evolving, k, power, 6, equivalent_power, &scale))
    return 1;
  for (size_t i = 0; i < 6; ++i) {
    if (nonlinear[i] != equivalent_power[i])
      return 1;
    power[i] *= 1e-10;
  }
  if (camb_halofit(&model, k, power, 6, nonlinear, &scale) ||
      scale.k_nonlinear != 0.)
    return 1;
  for (size_t i = 0; i < 6; ++i)
    if (nonlinear[i] != power[i])
      return 1;
  return 0;
}

static int hmcode_collapse(void)
{
  /* Mead (2017) fit at a=.5, plus its fitted Einstein-de Sitter limit. */
  camb_hmcode_collapse_t collapse;
  if (camb_hmcode_collapse(.5, .47, .48, .77, .01, &collapse) ||
      fabs(collapse.linear_threshold - 1.685027681093915) > 1e-12 ||
      fabs(collapse.virial_overdensity - 196.3699553203947) > 1e-10 ||
      camb_hmcode_collapse(.5, .5, .5, 1., 0., &collapse) ||
      fabs(collapse.linear_threshold - 1.686638846861129) > 1e-12 ||
      fabs(collapse.virial_overdensity - 177.65287921960845) > 1e-10 ||
      !camb_hmcode_collapse(.5, .5, .5, 0., 0., &collapse) ||
      fabs(collapse.linear_threshold - 1.686638846861129) > 1e-12)
    return 1;
  return 0;
}

static int hmcode_growth(void)
{
  /* Independent quadrature of the exact flat dust+Lambda growing mode. */
  camb_hmcode_growth_t growth_mode;
  camb_halofit_cosmology_t growth_model = {
      .omega_m0 = .3, .omega_de0 = .7, .a = 1., .w = -1.};
  if (camb_hmcode_growth(&growth_model, &growth_mode) ||
      fabs(growth_mode.growth - .7789810167685525) > 2e-8 ||
      fabs(growth_mode.accumulated_growth - .929512728613305) > 2e-8 ||
      fabs(growth_mode.omega_m - .3) > 1e-14)
    return 1;
  growth_model.omega_m0 = 1.;
  growth_model.omega_de0 = 0.;
  growth_model.a = .5;
  if (camb_hmcode_growth(&growth_model, &growth_mode) ||
      fabs(growth_mode.growth - .5) > 1e-9 ||
      fabs(growth_mode.accumulated_growth - .5) > 1e-9 ||
      growth_mode.omega_m != 1.)
    return 1;
  return 0;
}

static int hmcode_window(void)
{
  /* Independent analytic Si/Ci evaluation of the truncated NFW transform. */
  static const double halo_phase[] = {.001, 1., 25., 100., 1000., 10000.};
  static const double halo_window[] = {
      .9999999510173023,  .9523658946211437,	 .0342350300160272,
      .00250925297365769, 2.5672041407228843e-5, 2.677432916344416e-7};
  for (size_t i = 0; i < sizeof halo_phase / sizeof halo_phase[0]; ++i) {
    double window = camb_hmcode_nfw_window(halo_phase[i], 5.);
    if (!isfinite(window) || fabs(window / halo_window[i] - 1.) > 1e-9)
      return 1;
  }
  if (camb_hmcode_nfw_window(0., 5.) != 1. ||
      !isnan(camb_hmcode_nfw_window(1., 0.)) ||
      fabs(camb_hmcode_nfw_window(1., 1e-310) - 2. * (1. - cos(1.))) > 1e-13 ||
      fabs(camb_hmcode_mass_function(1.25) - .24518166975094413) > 1e-13)
    return 1;
  return 0;
}

static int hmcode_one_halo(void)
{
  /* Independent trapezoid on a fixed halo grid with analytic NFW windows. */
  static const camb_hmcode_halo_t halo[] = {
      {.5, 1e12, .2, 8.}, {1., 4e13, .65, 5.}, {1.7, 1e15, 1.8, 3.}};
  static const double one_halo[] = {9.864481179724427, 9.821864258740323,
				    9.821864258740323, 9.258424565869506,
				    9.258424565869506, 8.93783120154494};
  camb_hmcode_one_halo_t halo_model = {.mean_density = .3 * 2.775e11,
				       .bloating = .2,
				       .damping_k = .3,
				       .neutrino_fraction = .015,
				       .baryon_fraction = .16,
				       .redshift = .6,
				       .log_agn_temperature = 8.};
  for (size_t i = 0; i < sizeof one_halo / sizeof one_halo[0]; ++i) {
    halo_model.variant = (camb_hmcode_variant_t)i;
    double power = camb_hmcode_one_halo(&halo_model, halo, 3, .7);
    if (!isfinite(power) || fabs(power / one_halo[i] - 1.) > 1e-10 ||
	camb_hmcode_one_halo(&halo_model, halo, 3, 0.) != 0.)
      return 1;
  }
  return 0;
}

static int hmcode_two_halo(void)
{
  /* Independent evaluation of the two-halo damping and transition. */
  static const double halo_total[] = {
      .92, .884623538112916, .9275209472635875, .8984118215523244, .92, .92};
  const camb_hmcode_power_moments_t moments = {.sigma8 = .82,
					       .sigma8_cold = .79,
					       .displacement = 4.,
					       .displacement_100 = 1.5,
					       .effective_index = -2.};
  for (size_t i = 0; i < sizeof halo_total / sizeof halo_total[0]; ++i) {
    double total = camb_hmcode_halo_power((camb_hmcode_variant_t)i, &moments,
					  .15, .8, .08, .12);
    if (!isfinite(total) || fabs(total - halo_total[i]) > 1e-13)
      return 1;
  }
  if (camb_hmcode_halo_power(CAMB_HMCODE_2020, &moments, 0., .8, .08, .12) !=
	  0. ||
      camb_hmcode_halo_power(CAMB_HMCODE_2020, &moments, 10., .8, 1., .12) !=
	  .12)
    return 1;
  return 0;
}

static int hmcode_moments(void)
{
  /* Independent quadrature for P(k)=(1+k^2)^-2 in HMcode units. */
  enum { spectrum_count = 321 };
  double wave[spectrum_count], spectrum[spectrum_count], displacement;
  camb_hmcode_variance_t variance;
  for (size_t i = 0; i < spectrum_count; ++i) {
    wave[i] = exp(log(1e-5) + log(1e8) * i / (spectrum_count - 1));
    double shape = 1. + wave[i] * wave[i];
    spectrum[i] = 1. / (shape * shape);
  }
  camb_power_table_t *table =
      camb_log_power_table_create(wave, spectrum, spectrum_count);
  if (!table)
    return 1;
  int failure = camb_hmcode_variance(table, 2., &variance) ||
		fabs(variance.rms - .08199041161141774) > 2e-6 ||
		fabs(variance.effective_index + 1.4879241048459022) > 3e-5 ||
		camb_hmcode_displacement(table, 2., &displacement) ||
		fabs(displacement - .09813376647127692) > 2e-6 ||
		camb_hmcode_displacement(table, 0., &displacement) ||
		fabs(displacement - .11516471649044516) > 2e-6;
  camb_power_table_free(table);
  if (failure)
    return 1;

  /* P(k)=k^-2 gives sigma_v^2 = 1/(6*pi^2*k_min) above the mode floor. */
  const double k[] = {.1, .2, .4};
  const double pk[] = {100., 25., 6.25};
  const double minimum_k = .05;
  double expected = sqrt(1. / (6. * pi * pi * minimum_k));

  table = camb_hmcode_power_table_create(k, pk, 3, 2., minimum_k);
  if (!table)
    return 1;
  failure = camb_hmcode_displacement(table, 0., &displacement) ||
	    fabs(displacement / expected - 1.) > 1e-5;
  camb_power_table_free(table);
  return failure;
}

static int hmcode_halo_table(void)
{
  /* In EdS with P=k^-2, sigma^2=3/(10*pi*R) and g=a. */
  const double eds_k[] = {.01, 1., 100.};
  const double eds_power[] = {10000., 1., .0001};
  camb_hmcode_halo_t halo_grid[CAMB_HMCODE_HALO_GRID_COUNT];
  camb_power_table_t *table = camb_log_power_table_create(eds_k, eds_power, 3);
  const camb_halofit_cosmology_t growth_model = {
      .omega_m0 = 1., .a = 1., .w = -1.};
  int failure =
      !table || camb_hmcode_halo_table(&growth_model, CAMB_HMCODE_2020, table,
				       0., 0., 0., halo_grid);
  camb_power_table_free(table);
  if (failure)
    return 1;
  for (size_t i = 0; i < CAMB_HMCODE_HALO_GRID_COUNT; ++i) {
    double mass = pow(10., 18. * i / (CAMB_HMCODE_HALO_GRID_COUNT - 1));
    double radius = cbrt(mass * .75 / (pi * 2.775e11));
    double peak = 1.686638846861129 * sqrt(10. * pi * radius / 3.);
    double concentration = 5.196 * fmax(1., 1. / (peak * cbrt(.1)));
    if (fabs(halo_grid[i].mass / mass - 1.) > 1e-13 ||
	fabs(halo_grid[i].virial_radius / (radius / cbrt(18. * pi * pi)) - 1.) >
	    1e-13 ||
	fabs(halo_grid[i].peak_height / peak - 1.) > 1e-4 ||
	fabs(halo_grid[i].concentration / concentration - 1.) > 1e-4)
      return 1;
  }
  return 0;
}

static int hmcode_wiggles(void)
{
  /* Signed residual from independent Gaussian matrix smoothing. */
  double wiggle_k[CAMB_HMCODE_WIGGLE_GRID_COUNT],
      wiggle_power[CAMB_HMCODE_WIGGLE_GRID_COUNT];
  camb_hmcode_wiggles_t wiggles;
  static const size_t sample_nodes[] = {125, 220, 310, 420};
  static const double residual[] = {-.0001467365307149149, .008568901703406157,
				    -.0873879834029514, -.09089174081508533};
  for (size_t i = 0; i < CAMB_HMCODE_WIGGLE_GRID_COUNT; ++i) {
    double k = .005 * exp(log(1000.) * i / (CAMB_HMCODE_WIGGLE_GRID_COUNT - 1));
    double shape = 1. + (k / .14) * (k / .14);
    wiggle_k[i] = k;
    wiggle_power[i] = 1e5 * k * (1. + .08 * sin(90. * k)) / (shape * shape);
  }
  camb_power_table_t *table = camb_log_power_table_create(
      wiggle_k, wiggle_power, CAMB_HMCODE_WIGGLE_GRID_COUNT);
  int failure = !table || camb_hmcode_wiggles(table, .674, .315, .049, 2.7255,
					      .965, &wiggles);
  camb_power_table_free(table);
  if (failure)
    return 1;
  for (size_t i = 0; i < sizeof sample_nodes / sizeof sample_nodes[0]; ++i) {
    double value = camb_hmcode_wiggle_at(&wiggles, wiggle_k[sample_nodes[i]]);
    if (!isfinite(value) || fabs(value - residual[i]) > 1e-12)
      return 1;
  }
  if (camb_hmcode_wiggle_at(&wiggles, .005) != 0. ||
      camb_hmcode_wiggle_at(&wiggles, 5.) != 0. ||
      camb_hmcode_wiggle_at(&wiggles, 5.1) != 0.)
    return 1;
  return 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(halofit_reference), TEST_CASE(hmcode_collapse),
      TEST_CASE(hmcode_growth),	    TEST_CASE(hmcode_window),
      TEST_CASE(hmcode_one_halo),   TEST_CASE(hmcode_two_halo),
      TEST_CASE(hmcode_moments),    TEST_CASE(hmcode_halo_table),
      TEST_CASE(hmcode_wiggles),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
