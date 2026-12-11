#include <camb/camb_halofit.h>
#include <camb/camb_hmcode.h>
#include <camb/camb_matter.h>
#include <constants.h>
#include <helpers/real.h>
#include <helpers/test_cases.h>
static int halofit_reference(void) {
  /* CAMB 1.6.6 THalofit%GetNonLinRatios for P(k/h)=40/(k/h)^2
   * in (Mpc/h)^3. Compare the squared ratios, P_NL/P_L.
   */
  static const real_t reference[][6] = {
      {1., REAL_C(.9984975187170168), REAL_C(1.048712128663766), REAL_C(4.562767400676059), REAL_C(8.843368959019251),
       REAL_C(2.464487371892554)},
      {1., REAL_C(.9984975184879240), REAL_C(1.048598189141474), REAL_C(4.512504087738503), REAL_C(18.75768585414095),
       REAL_C(18.46320368531478)},
      {1., REAL_C(.9984975172145368), REAL_C(1.048716999389560), REAL_C(4.598042325435229), REAL_C(12.76505343852888),
       REAL_C(3.914474868815874)},
      {1., REAL_C(.9672792426014787), REAL_C(.8850433928042950), REAL_C(3.863692990968978), REAL_C(20.00668560989645),
       REAL_C(10.33075204238621)},
  };
  const real_t kh[] = {REAL_C(.001), REAL_C(.01), REAL_C(.1), 1., 10., 100.};
  camb_halofit_cosmology_t model = {
      .h = REAL_C(.7), .omega_m0 = REAL_C(.3), .omega_de0 = REAL_C(.69991461831174728), .a = 1., .w = -1.};
  real_t k[6], power[6], nonlinear[6];
  camb_matter_power_t paired[6] = {{0}};
  camb_matter_amplitude_t growth[6];
  const size_t epoch = 0;
  late_point_t point = {.a = 1.};
  cmb_history_t history = {.count = 1, .background = &point};
  cmb_cosmology_t cmb = {.hubble = 70., .omega_b = REAL_C(.022), .omega_c = .125};
  camb_halofit_scale_t scale;

  for (size_t i = 0; i < 6; ++i) {
    k[i] = kh[i] * model.h;
    power[i] = REAL_C(40.) / (kh[i] * kh[i] * model.h * model.h * model.h);
  }
  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    model.version = (camb_halofit_version_t)(i + 1);
    if (camb_halofit(&model, k, power, 6, nonlinear, &scale) ||
        real_fabs(scale.k_nonlinear - REAL_C(.389566351934)) > REAL_C(1e-10) ||
        real_fabs(scale.effective_index + 2.) > REAL_C(1e-7) || real_fabs(scale.curvature) > REAL_C(1e-7))
      return 1;
    for (size_t j = 0; j < 6; ++j)
      if (real_fabs(nonlinear[j] / power[j] / reference[i][j] - 1.) > REAL_C(1e-10)) return 1;
  }

  history.summary.omega_lambda = model.omega_de0 * model.h * model.h;
  for (size_t i = 0; i < 6; ++i) {
    paired[i].total = power[i];
    paired[i].gr_total = power[i] * REAL_C(1e-10);
  }
  if (camb_matter_lensing_growth(&cmb, &history, &epoch, 1, k, 6, paired, CAMB_HALOFIT_TAKAHASHI, REAL_C(.965),
                                 (camb_hmcode_feedback_t){0}, growth))
    return 1;
  for (size_t i = 0; i < 6; ++i)
    if (real_fabs(growth[i].lqc - real_sqrt(reference[3][i])) > REAL_C(1e-10) || growth[i].gr != 1.) return 1;
  /* Independent midpoint integration on 120,000 log-a cells. */
  camb_halofit_cosmology_t evolving = model;
  real_t w, equivalent_power[6];

  evolving.omega_de0 = REAL_C(.69991);
  evolving.wa = REAL_C(.4);
  if (camb_casarini_equivalent_w(&evolving, REAL_C(.00009), REAL_C(1.) / 1091., &w) ||
      real_fabs(w + REAL_C(.8766106895071517)) > REAL_C(2e-6) ||
      camb_halofit_casarini(&evolving, REAL_C(.00009), REAL_C(1.) / 1091., k, power, 6, nonlinear, &scale))
    return 1;
  evolving.w = w;
  evolving.wa = 0.;
  if (camb_halofit(&evolving, k, power, 6, equivalent_power, &scale)) return 1;
  for (size_t i = 0; i < 6; ++i) {
    if (nonlinear[i] != equivalent_power[i]) return 1;
    power[i] *= REAL_C(1e-10);
  }
  if (camb_halofit(&model, k, power, 6, nonlinear, &scale) || scale.k_nonlinear != 0.) return 1;
  for (size_t i = 0; i < 6; ++i)
    if (nonlinear[i] != power[i]) return 1;
  return 0;
}

static int hmcode_collapse(void) {
  /* Mead (2017) fit at a=.5, plus its fitted Einstein-de Sitter limit. */
  camb_hmcode_collapse_t collapse;
  if (camb_hmcode_collapse(.5, REAL_C(.47), REAL_C(.48), REAL_C(.77), REAL_C(.01), &collapse) ||
      real_fabs(collapse.linear_threshold - REAL_C(1.685027681093915)) > REAL_C(1e-12) ||
      real_fabs(collapse.virial_overdensity - REAL_C(196.3699553203947)) > REAL_C(1e-10) ||
      camb_hmcode_collapse(.5, .5, .5, 1., 0., &collapse) ||
      real_fabs(collapse.linear_threshold - REAL_C(1.686638846861129)) > REAL_C(1e-12) ||
      real_fabs(collapse.virial_overdensity - REAL_C(177.65287921960845)) > REAL_C(1e-10) ||
      !camb_hmcode_collapse(.5, .5, .5, 0., 0., &collapse) ||
      real_fabs(collapse.linear_threshold - REAL_C(1.686638846861129)) > REAL_C(1e-12))
    return 1;
  return 0;
}

static int hmcode_growth(void) {
  /* Independent quadrature of the exact flat dust+Lambda growing mode. */
  camb_hmcode_growth_t growth_mode;
  camb_halofit_cosmology_t growth_model = {.omega_m0 = REAL_C(.3), .omega_de0 = REAL_C(.7), .a = 1., .w = -1.};
  if (camb_hmcode_growth(&growth_model, &growth_mode) ||
      real_fabs(growth_mode.growth - REAL_C(.7789810167685525)) > REAL_C(2e-8) ||
      real_fabs(growth_mode.accumulated_growth - REAL_C(.929512728613305)) > REAL_C(2e-8) ||
      real_fabs(growth_mode.omega_m - REAL_C(.3)) > REAL_C(1e-14))
    return 1;
  growth_model.omega_m0 = 1.;
  growth_model.omega_de0 = 0.;
  growth_model.a = .5;
  if (camb_hmcode_growth(&growth_model, &growth_mode) || real_fabs(growth_mode.growth - .5) > REAL_C(1e-9) ||
      real_fabs(growth_mode.accumulated_growth - .5) > REAL_C(1e-9) || growth_mode.omega_m != 1.)
    return 1;
  return 0;
}

static int hmcode_window(void) {
  /* Independent analytic Si/Ci evaluation of the truncated NFW transform. */
  static const real_t halo_phase[] = {REAL_C(.001), 1., 25., 100., 1000., 10000.};
  static const real_t halo_window[] = {REAL_C(.9999999510173023),     REAL_C(.9523658946211437),
                                       REAL_C(.0342350300160272),     REAL_C(.00250925297365769),
                                       REAL_C(2.5672041407228843e-5), REAL_C(2.677432916344416e-7)};
  for (size_t i = 0; i < sizeof halo_phase / sizeof halo_phase[0]; ++i) {
    real_t window = camb_hmcode_nfw_window(halo_phase[i], 5.);
    if (!real_isfinite(window) || real_fabs(window / halo_window[i] - 1.) > REAL_C(1e-9)) return 1;
  }
  if (camb_hmcode_nfw_window(0., 5.) != 1. || !real_isnan(camb_hmcode_nfw_window(1., 0.)) ||
      real_fabs(camb_hmcode_nfw_window(1., REAL_C(1e-310)) - 2. * (1. - real_cos(1.))) > REAL_C(1e-13) ||
      real_fabs(camb_hmcode_mass_function(1.25) - REAL_C(.24518166975094413)) > REAL_C(1e-13))
    return 1;
  return 0;
}

static int hmcode_one_halo(void) {
  /* Independent trapezoid on a fixed halo grid with analytic NFW windows. */
  static const camb_hmcode_halo_t halo[] = {
      {.5, 1e12, REAL_C(.2), 8.}, {1., 4e13, REAL_C(.65), 5.}, {REAL_C(1.7), 1e15, REAL_C(1.8), 3.}};
  static const real_t one_halo[] = {REAL_C(9.864481179724427), REAL_C(9.821864258740323), REAL_C(9.821864258740323),
                                    REAL_C(9.258424565869506), REAL_C(9.258424565869506), REAL_C(8.93783120154494)};
  camb_hmcode_one_halo_t halo_model = {.mean_density = REAL_C(.3) * 2.775e11,
                                       .bloating = REAL_C(.2),
                                       .damping_k = REAL_C(.3),
                                       .neutrino_fraction = REAL_C(.015),
                                       .baryon_fraction = REAL_C(.16),
                                       .redshift = REAL_C(.6),
                                       .log_agn_temperature = 8.};
  for (size_t i = 0; i < sizeof one_halo / sizeof one_halo[0]; ++i) {
    halo_model.variant = (camb_hmcode_variant_t)i;
    real_t power = camb_hmcode_one_halo(&halo_model, halo, 3, REAL_C(.7));
    if (!real_isfinite(power) || real_fabs(power / one_halo[i] - 1.) > REAL_C(1e-10) ||
        camb_hmcode_one_halo(&halo_model, halo, 3, 0.) != 0.)
      return 1;
  }
  return 0;
}

static int hmcode_two_halo(void) {
  /* Independent evaluation of the two-halo damping and transition. */
  static const real_t halo_total[] = {
      REAL_C(.92), REAL_C(.884623538112916), REAL_C(.9275209472635875), REAL_C(.8984118215523244), REAL_C(.92),
      REAL_C(.92)};
  const camb_hmcode_power_moments_t moments = {.sigma8 = REAL_C(.82),
                                               .sigma8_cold = REAL_C(.79),
                                               .displacement = 4.,
                                               .displacement_100 = 1.5,
                                               .effective_index = -2.};
  for (size_t i = 0; i < sizeof halo_total / sizeof halo_total[0]; ++i) {
    real_t total =
        camb_hmcode_halo_power((camb_hmcode_variant_t)i, &moments, REAL_C(.15), REAL_C(.8), REAL_C(.08), REAL_C(.12));
    if (!real_isfinite(total) || real_fabs(total - halo_total[i]) > REAL_C(1e-13)) return 1;
  }
  if (camb_hmcode_halo_power(CAMB_HMCODE_2020, &moments, 0., REAL_C(.8), REAL_C(.08), REAL_C(.12)) != 0. ||
      camb_hmcode_halo_power(CAMB_HMCODE_2020, &moments, 10., REAL_C(.8), 1., REAL_C(.12)) != REAL_C(.12))
    return 1;
  return 0;
}

static int hmcode_moments(void) {
  /* Independent quadrature for P(k)=(1+k^2)^-2 in HMcode units. */
  enum { spectrum_count = 321 };
  real_t wave[spectrum_count], spectrum[spectrum_count], displacement;
  camb_hmcode_variance_t variance;
  for (size_t i = 0; i < spectrum_count; ++i) {
    wave[i] = real_exp(real_log(REAL_C(1e-5)) + real_log(1e8) * i / (spectrum_count - 1));
    real_t shape = 1. + wave[i] * wave[i];
    spectrum[i] = REAL_C(1.) / (shape * shape);
  }
  camb_power_table_t* table = camb_log_power_table_create(wave, spectrum, spectrum_count);
  if (!table) return 1;
  int failure = camb_hmcode_variance(table, 2., &variance) ||
                real_fabs(variance.rms - REAL_C(.08199041161141774)) > REAL_C(2e-6) ||
                real_fabs(variance.effective_index + REAL_C(1.4879241048459022)) > REAL_C(3e-5) ||
                camb_hmcode_displacement(table, 2., &displacement) ||
                real_fabs(displacement - REAL_C(.09813376647127692)) > REAL_C(2e-6) ||
                camb_hmcode_displacement(table, 0., &displacement) ||
                real_fabs(displacement - REAL_C(.11516471649044516)) > REAL_C(2e-6);
  camb_power_table_free(table);
  if (failure) return 1;

  /* P(k)=k^-2 gives sigma_v^2 = 1/(6*pi^2*k_min) above the mode floor. */
  const real_t k[] = {REAL_C(.1), REAL_C(.2), REAL_C(.4)};
  const real_t pk[] = {100., 25., 6.25};
  const real_t minimum_k = REAL_C(.05);
  real_t expected = real_sqrt(REAL_C(1.) / (6. * data.math.pi_squared * minimum_k));

  table = camb_hmcode_power_table_create(k, pk, 3, 2., minimum_k);
  if (!table) return 1;
  failure =
      camb_hmcode_displacement(table, 0., &displacement) || real_fabs(displacement / expected - 1.) > REAL_C(1e-5);
  camb_power_table_free(table);
  return failure;
}

static int hmcode_rebin(void) {
  /* P(k) = k^-2 in h/Mpc makes the interpolation and both continuations
   * exact. In Einstein-de Sitter g(a)=a. The expected cold/total ratios at
   * the two grid endpoints follow EH99 equations 11-14 with T=2.7 K. */
  const real_t k[] = {REAL_C(.01), 1., 10.}, pk[] = {10000., 1., REAL_C(.01)};
  const real_t minimum_k = REAL_C(.0001), temperature = REAL_C(2.7), tolerance = REAL_C(1e-10);
  const real_t low = REAL_C(.001), high = 100., extrapolated = 1000.;
  static const struct {
    unsigned species;
    real_t fraction, low_ratio, high_ratio;
  } cases[] = {{0, 0., 1., 1.},
               {1, REAL_C(.02), REAL_C(1.0000561341662835), REAL_C(1.0412125329616155)},
               {3, REAL_C(.02), REAL_C(1.000078622691917), REAL_C(1.041228460247664)}};
  camb_halofit_cosmology_t model = {.omega_m0 = 1., .h = REAL_C(.7), .a = .5, .w = -1.};
  camb_power_table_t* input = camb_log_power_table_create(k, pk, sizeof k / sizeof k[0]);
  int failure = !input;

  for (size_t i = 0; !failure && i < sizeof cases / sizeof cases[0]; ++i) {
    camb_power_table_t *total = NULL, *cold = NULL;
    real_t value, cold_low, cold_high;
    model.neutrino_fraction = cases[i].fraction;
    failure = camb_hmcode_rebin(&model, cases[i].species, temperature, input, minimum_k, &total, &cold) ||
              camb_power_table_value(total, .5 * minimum_k, &value) || value != 0. ||
              camb_power_table_value(total, minimum_k, &value) ||
              real_fabs(value * minimum_k * minimum_k - 1.) > tolerance ||
              camb_power_table_value(total, extrapolated, &value) ||
              real_fabs(value * extrapolated * extrapolated - 1.) > tolerance ||
              camb_power_table_value(cold, low, &cold_low) || camb_power_table_value(cold, high, &cold_high) ||
              real_fabs(cold_low * low * low - cases[i].low_ratio) > tolerance ||
              real_fabs(cold_high * high * high - cases[i].high_ratio) > tolerance ||
              !camb_hmcode_rebin(&model, cases[i].species, temperature, input, minimum_k, &total, &total);
    camb_power_table_free(total);
    camb_power_table_free(cold);
  }
  camb_power_table_free(input);
  return failure;
}

static int hmcode_halo_table(void) {
  /* In EdS with P=k^-2, sigma^2=3/(10*pi*R) and g=a. */
  const real_t eds_k[] = {REAL_C(.01), 1., 100.};
  const real_t eds_power[] = {10000., 1., REAL_C(.0001)};
  camb_hmcode_halo_t halo_grid[CAMB_HMCODE_HALO_GRID_COUNT];
  camb_power_table_t* table = camb_log_power_table_create(eds_k, eds_power, 3);
  const camb_halofit_cosmology_t growth_model = {.omega_m0 = 1., .a = 1., .w = -1.};
  int failure = !table || camb_hmcode_halo_table(&growth_model, CAMB_HMCODE_2020, table, 0., 0., 0., halo_grid);
  camb_power_table_free(table);
  if (failure) return 1;
  for (size_t i = 0; i < CAMB_HMCODE_HALO_GRID_COUNT; ++i) {
    real_t mass = real_pow(10., REAL_C(18.) * i / (CAMB_HMCODE_HALO_GRID_COUNT - 1));
    real_t radius = real_cbrt(mass * REAL_C(.75) / (data.math.pi * 2.775e11));
    real_t peak = REAL_C(1.686638846861129) * real_sqrt(10. * data.math.pi * radius / 3.);
    real_t concentration = REAL_C(5.196) * real_fmax(1., REAL_C(1.) / (peak * real_cbrt(REAL_C(.1))));
    if (real_fabs(halo_grid[i].mass / mass - 1.) > REAL_C(1e-13) ||
        real_fabs(halo_grid[i].virial_radius / (radius / real_cbrt(18. * data.math.pi_squared)) - 1.) > REAL_C(1e-13) ||
        real_fabs(halo_grid[i].peak_height / peak - 1.) > REAL_C(1e-4) ||
        real_fabs(halo_grid[i].concentration / concentration - 1.) > REAL_C(1e-4))
      return 1;
  }
  return 0;
}

static int hmcode_wiggles(void) {
  /* Signed residual from independent Gaussian matrix smoothing. */
  real_t wiggle_k[CAMB_HMCODE_WIGGLE_GRID_COUNT], wiggle_power[CAMB_HMCODE_WIGGLE_GRID_COUNT];
  camb_hmcode_wiggles_t wiggles;
  static const size_t sample_nodes[] = {125, 220, 310, 420};
  static const real_t residual[] = {-REAL_C(.0001467365307149149), REAL_C(.008568901703406157),
                                    -REAL_C(.0873879834029514), -REAL_C(.09089174081508533)};
  for (size_t i = 0; i < CAMB_HMCODE_WIGGLE_GRID_COUNT; ++i) {
    real_t k = REAL_C(.005) * real_exp(real_log(1000.) * i / (CAMB_HMCODE_WIGGLE_GRID_COUNT - 1));
    real_t shape = 1. + (k / REAL_C(.14)) * (k / REAL_C(.14));
    wiggle_k[i] = k;
    wiggle_power[i] = 1e5 * k * (1. + REAL_C(.08) * real_sin(90. * k)) / (shape * shape);
  }
  camb_power_table_t* table = camb_log_power_table_create(wiggle_k, wiggle_power, CAMB_HMCODE_WIGGLE_GRID_COUNT);
  int failure = !table || camb_hmcode_wiggles(table, REAL_C(.674), REAL_C(.315), REAL_C(.049), REAL_C(2.7255),
                                              REAL_C(.965), &wiggles);
  camb_power_table_free(table);
  if (failure) return 1;
  for (size_t i = 0; i < sizeof sample_nodes / sizeof sample_nodes[0]; ++i) {
    real_t value = camb_hmcode_wiggle_at(&wiggles, wiggle_k[sample_nodes[i]]);
    if (!real_isfinite(value) || real_fabs(value - residual[i]) > REAL_C(1e-12)) return 1;
  }
  if (camb_hmcode_wiggle_at(&wiggles, REAL_C(.005)) != 0. || camb_hmcode_wiggle_at(&wiggles, 5.) != 0. ||
      camb_hmcode_wiggle_at(&wiggles, REAL_C(5.1)) != 0.)
    return 1;
  return 0;
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {
      TEST_CASE(halofit_reference), TEST_CASE(hmcode_collapse), TEST_CASE(hmcode_growth),  TEST_CASE(hmcode_window),
      TEST_CASE(hmcode_one_halo),   TEST_CASE(hmcode_two_halo), TEST_CASE(hmcode_moments), TEST_CASE(hmcode_rebin),
      TEST_CASE(hmcode_halo_table), TEST_CASE(hmcode_wiggles),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
