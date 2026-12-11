#include <camb/camb_21cm.h>
#include <camb/camb_source_window.h>
#include <constants.h>
#include <helpers/real.h>
#include <helpers/test_camb_reference.h>
#include <helpers/test_cases.h>

static const camb_exp_reionization_t default_exponential = CAMB_EXP_REIONIZATION_DEFAULTS;

static int thin_lensing_window(void) {
  const camb_gaussian_window_t window = {1., REAL_C(.005), 1.};
  late_point_t axis[] = {
      {.a = .25, .eta = 1., .conformal_hubble = REAL_C(.3)},
      {.a = .5, .eta = 3., .conformal_hubble = REAL_C(.3)},
      {.a = .75, .eta = 5., .conformal_hubble = REAL_C(.3)},
      {.a = 1., .eta = 9., .conformal_hubble = REAL_C(.3)},
  };
  const camb_scalar_sample_t samples[4] = {[2].weyl = -.5};
  const cmb_history_t history = {.count = 4, .background = axis};
  real_t kernel[4], transfer;
  real_t j2_at_one = 2. * real_sin(1.) - 3. * real_cos(1.);

  if (camb_gaussian_lensing_kernel(&window, &history, kernel) || kernel[0] != 0. || kernel[3] != 0. ||
      real_fabs(kernel[1]) > REAL_C(1e-14) || real_fabs(kernel[2] - REAL_C(1.) / 12.) > REAL_C(1e-14) ||
      camb_window_lensing_transfer(&history, kernel, samples, 2, .25, &transfer) ||
      real_fabs(transfer - .25 * j2_at_one) > REAL_C(1e-14))
    return 1;
  return 0;
}

static int window_spectra(void) {
  const cmb_cosmology_t cosmology = camb_reference_cosmology(0., 0.);
  const camb_gaussian_window_t counts = {.5, REAL_C(.15), 1.5};
  const camb_gaussian_window_t lensing = {1., REAL_C(.2), 1.};
  const int ells[] = {4, 8};
  const real_t k[] = {REAL_C(.001), REAL_C(.0015), REAL_C(.002)};
  const transfer_power_t powers[] = {
      {.scalar = REAL_C(2e-9), .gr_scalar = REAL_C(1e-9)},
      {.scalar = REAL_C(2e-9), .gr_scalar = REAL_C(1e-9)},
      {.scalar = REAL_C(2e-9), .gr_scalar = REAL_C(1e-9)},
  };
  cmb_history_t history = {0};
  camb_window_spectrum_t out[2], corrected[2];
  const camb_count_terms_t corrections = {
      .redshift_distortion = 1,
      .magnification = 1,
      .count_slope = REAL_C(.2),
  };
  int rc = 1;

  if (cmb_history_build(&cosmology, 801, &history) ||
      camb_gaussian_window_spectra(&cosmology, &history, &counts, &lensing, NULL, ells, 2, k, powers, 3, 1., out) ||
      camb_gaussian_window_spectra_with_counts(&cosmology, &history, &counts, &lensing, &corrections, ells, 2, k,
                                               powers, 3, 1., corrected))
    goto out_free;
  for (size_t i = 0; i < 2; ++i) {
    camb_window_angular_power_t gr = out[i].gr, lqc = out[i].lqc;

    if (!(gr.counts_counts > 0.) || !(corrected[i].gr.counts_counts > 0.) ||
        corrected[i].gr.counts_counts == gr.counts_counts || corrected[i].gr.counts_potential == gr.counts_potential ||
        corrected[i].gr.potential_potential != gr.potential_potential || !(gr.potential_potential > 0.) ||
        gr.counts_potential == 0. || real_fabs(lqc.counts_counts / gr.counts_counts - 2.) > REAL_C(1e-13) ||
        real_fabs(lqc.potential_potential / gr.potential_potential - 2.) > REAL_C(1e-13) ||
        real_fabs(lqc.counts_potential / gr.counts_potential - 2.) > REAL_C(1e-13))
      goto out_free;
  }
  rc = 0;
out_free:
  cmb_history_release(&history);
  return rc;
}

static int time_delay_transfer(void) {
  const camb_gaussian_window_t window = {1., REAL_C(.2), 1.};
  late_point_t axis[] = {
      {.a = .5, .eta = 1., .conformal_hubble = REAL_C(.3)},
      {.a = .5, .eta = 2., .conformal_hubble = REAL_C(.3)},
      {.a = 1., .eta = 3., .conformal_hubble = REAL_C(.2)},
  };
  const camb_scalar_sample_t samples[3] = {[1].weyl = REAL_C(.3)};
  const cmb_history_t history = {.count = 3, .background = axis};
  real_t window_a, actual;
  if (camb_gaussian_window_a(&window, .5, 0, &window_a) ||
      camb_gaussian_counts_transfer(&window, &history, samples, NULL, CAMB_COUNT_TIME_DELAY, NULL, REAL_C(.2), 2, 1.,
                                    &actual))
    return 1;
  real_t kernel = .5 * .5 * REAL_C(.3) * window_a * (REAL_C(1.) / 2. + 1.);
  real_t expected = 2. * kernel * REAL_C(.3) * (2. * real_sin(1.) - 3. * real_cos(1.));
  return real_fabs(actual / expected - 1.) > REAL_C(1e-13);
}

static int isw_transfer(void) {
  const camb_gaussian_window_t window = {1., REAL_C(.2), 1.};
  late_point_t axis[] = {
      {.a = .5, .eta = 1., .conformal_hubble = REAL_C(.3)},
      {.a = .5, .eta = 2., .conformal_hubble = REAL_C(.3)},
      {.a = 1., .eta = 3., .conformal_hubble = REAL_C(.3)},
  };
  const camb_scalar_sample_t samples[3] = {[2].weyl = REAL_C(.3)};
  const cmb_history_t history = {.count = 3, .background = axis};
  real_t window_a, actual;
  if (camb_gaussian_window_a(&window, .5, 0, &window_a) ||
      camb_gaussian_counts_transfer(&window, &history, samples, NULL, CAMB_COUNT_ISW, NULL, REAL_C(.4), 2, 1., &actual))
    return 1;
  real_t expected = REAL_C(.3) * 2. * .5 * REAL_C(.3) * window_a * (2. * real_sin(1.) - 3. * real_cos(1.));
  if (real_fabs(actual / expected - 1.) > REAL_C(1e-13) ||
      camb_gaussian_counts_transfer(&window, &history, samples, NULL, CAMB_COUNT_POTENTIAL, NULL, REAL_C(.4), 2, 1.,
                                    &actual))
    return 1;
  expected = .5 * .5 * window_a * REAL_C(.3) * (2. * real_sin(1.) - 3. * real_cos(1.));
  return real_fabs(actual / expected - 1.) > REAL_C(1e-13);
}

static int doppler_transfer(void) {
  const camb_gaussian_window_t window = {1., REAL_C(.2), 1.};
  late_point_t axis[] = {
      {.a = .5, .eta = 1., .conformal_hubble = REAL_C(.3)},
      {.a = 1., .eta = 3., .conformal_hubble = REAL_C(.3)},
  };
  const camb_scalar_sample_t samples[2] = {[0].metric.shear = REAL_C(.2)};
  const cmb_history_t history = {.count = 2, .background = axis};
  real_t window_a, density, full, combined, isolated, empty;
  if (camb_gaussian_window_a(&window, .5, 0, &window_a) ||
      camb_gaussian_counts_density(&window, &history, samples, NULL, 2, .5, &density) ||
      camb_gaussian_counts_transfer(&window, &history, samples, NULL, CAMB_COUNT_DOPPLER, NULL, REAL_C(.2), 2, .5,
                                    &full) ||
      camb_gaussian_counts_transfer(&window, &history, samples, NULL, CAMB_COUNT_DOPPLER | CAMB_COUNT_RADIAL_VELOCITY,
                                    NULL, REAL_C(.2), 2, .5, &combined))
    return 1;
  if (camb_gaussian_counts_transfer(&window, &history, samples, NULL, CAMB_COUNT_DOPPLER | CAMB_COUNT_OMIT_DENSITY,
                                    NULL, REAL_C(.2), 2, .5, &isolated) ||
      camb_gaussian_counts_transfer(&window, &history, samples, NULL, CAMB_COUNT_OMIT_DENSITY, NULL, REAL_C(.2), 2, .5,
                                    &empty))
    return 1;
  real_t weight = .5 * REAL_C(.3) * window_a * (1. + REAL_C(1.) / (REAL_C(.3) * 2.));
  real_t expected = weight * REAL_C(.2) * (8. * real_cos(1.) - 5. * real_sin(1.));
  return combined != full || empty != 0. || real_fabs(isolated / expected - 1.) > REAL_C(1e-13) ||
         real_fabs((full - density) / expected - 1.) > REAL_C(1e-13);
}

/** Compare a matched finite k interval with raw CAMB transfer data. */
static int matches_camb_window_spectra(void) {
  enum { max_nodes = 129, table_nodes = 401 };
  const cmb_cosmology_t cosmology = camb_reference_cosmology(0., 0.);
  const camb_gaussian_window_t counts = {.5, REAL_C(.15), 1.5};
  const camb_gaussian_window_t lensing = {1., REAL_C(.2), 1.};
  const int low_ells[] = {2, 3, 4};
  const int wide_ells[] = {8, 12, 20};
  /* Integrate CAMB delta_p_l_k sources 4 and 5 over matching finite bands
   * Mpc^-1 at the same log-spaced nodes. Include ell(ell+1) times
   * source 6 when CAMB computes magnification.
   */
  const struct {
    camb_count_terms_t terms;
    real_t spectra[3][3];
    int wide_band, scale_dependent_bias;
  } cases[] = {
      {.terms = {0},
       .spectra =
           {
               {REAL_C(3.5114471468561615e-6), REAL_C(5.497050584285595e-10), REAL_C(4.2976655931319926e-8)},
               {REAL_C(1.3701330192950479e-6), REAL_C(7.568175194201378e-11), REAL_C(9.866681578387613e-9)},
               {REAL_C(3.386338347874104e-7), REAL_C(1.1386044939150047e-11), REAL_C(1.905216024619521e-9)},
           }},
      {.terms = {.redshift_distortion = 1},
       .spectra =
           {
               {REAL_C(4.95630705538247e-6), REAL_C(5.497050584285595e-10), REAL_C(5.086441040292553e-8)},
               {REAL_C(1.6450042892734905e-6), REAL_C(7.568175194201378e-11), REAL_C(1.0630004948368893e-8)},
               {REAL_C(3.088787710815635e-7), REAL_C(1.1386044939150047e-11), REAL_C(1.764725872585446e-9)},
           }},
      {.terms = {.redshift_distortion = 1,
                 .radial_velocity = 1,
                 .doppler = 1,
                 .time_delay = 1,
                 .isw = 1,
                 .potential = 1,
                 .magnification = 1,
                 .count_slope = REAL_C(.2)},
       .spectra =
           {
               {REAL_C(4.248835456202391e-6), REAL_C(5.497050584285595e-10), REAL_C(4.629306338995991e-8)},
               {REAL_C(1.267716639783551e-6), REAL_C(7.568175194201378e-11), REAL_C(9.081617517229433e-9)},
               {REAL_C(2.103917386326572e-7), REAL_C(1.1386044939150047e-11), REAL_C(1.4002702298220602e-9)},
           }},
      {.terms = {.redshift_distortion = 1,
                 .radial_velocity = 1,
                 .doppler = 1,
                 .time_delay = 1,
                 .isw = 1,
                 .potential = 1,
                 .magnification = 1,
                 .count_slope = REAL_C(.2)},
       .spectra =
           {
               {REAL_C(1.507095277039874e-5), REAL_C(2.7512036677399038e-11), REAL_C(1.515266526528178e-8)},
               {REAL_C(1.700406336091176e-5), REAL_C(5.093865285619705e-12), REAL_C(7.682906545093849e-9)},
               {REAL_C(1.7384751242935923e-5), REAL_C(4.592432670249061e-13), REAL_C(2.629844748381449e-9)},
           },
       .wide_band = 1},
      {.terms = {0},
       .spectra =
           {
               {REAL_C(5.842936827031628e-6), REAL_C(5.49705049153282e-10), REAL_C(5.545952244445701e-8)},
               {REAL_C(2.229943129269941e-6), REAL_C(7.568175190078108e-11), REAL_C(1.259624727877932e-8)},
               {REAL_C(5.418009582356155e-7), REAL_C(1.1386045360453898e-11), REAL_C(2.411354976079497e-9)},
           },
       .wide_band = 0,
       .scale_dependent_bias = 1},
  };
  real_t k[max_nodes];
  transfer_power_t power[max_nodes];
  camb_window_spectrum_t actual[3];
  cmb_history_t history = {0};
  int failed = 1;

  real_t z[table_nodes], count_selection[table_nodes], lens_selection[table_nodes], bias[table_nodes];
  CambSplinedWindow *count_table = NULL, *lens_table = NULL, *scale_table = NULL;
  for (size_t i = 0; i < table_nodes; ++i) {
    z[i] = REAL_C(.01) * i;
    bias[i] = counts.bias;
    if (camb_gaussian_window_z(&counts, z[i], &count_selection[i]) ||
        camb_gaussian_window_z(&lensing, z[i], &lens_selection[i]))
      goto out;
  }
  count_table = camb_splined_window_create(z, count_selection, bias, table_nodes, 0.);
  lens_table = camb_splined_window_create(z, lens_selection, NULL, table_nodes, 1.);
  enum { bias_redshifts = 101, bias_wavenumbers = 5 };
  const real_t bias_k[bias_wavenumbers] = {REAL_C(.0008), REAL_C(.0011), REAL_C(.0016), REAL_C(.0022), REAL_C(.003)};
  real_t bias_grid[bias_redshifts * bias_wavenumbers];
  for (size_t j = 0; j < bias_wavenumbers; ++j)
    for (size_t i = 0; i < bias_redshifts; ++i) {
      real_t redshift = REAL_C(.02) * i;
      bias_grid[i + bias_redshifts * j] =
          1.5 + REAL_C(.4) * real_sin(3. * redshift + 800. * bias_k[j]) + 400. * bias_k[j] * redshift;
    }
  for (size_t i = 0; i < bias_redshifts; ++i) {
    z[i] = REAL_C(.02) * i;
    if (camb_gaussian_window_z(&counts, z[i], &count_selection[i])) goto out;
  }
  scale_table =
      camb_splined_window_create_bias_grid(z, count_selection, bias_redshifts, bias_k, bias_wavenumbers, bias_grid);
  if (!count_table || !lens_table || !scale_table) goto out;
  if (camb_cmb_history_build_cpl(&cosmology, -1., 0., CMB_HISTORY_STANDARD_NODE_COUNT, CMB_HISTORY_MINIMUM_INITIAL_A,
                                 CMB_HISTORY_EARLY_PREFIX_COUNT, &history))
    goto out;
  for (size_t sample = 0; sample < sizeof cases / sizeof *cases; ++sample) {
    const int wide = cases[sample].wide_band;
    const int* ells = wide ? wide_ells : low_ells;
    const size_t nodes = wide ? max_nodes : 33;
    const real_t k_min = wide ? REAL_C(.002) : REAL_C(.001);
    const real_t span = wide ? 10. : 2.;
    for (size_t i = 0; i < nodes; ++i) {
      k[i] = k_min * real_pow(span, (real_t)i / (nodes - 1));
      real_t scalar = REAL_C(2.1e-9) * real_pow(k[i] / REAL_C(.05), -REAL_C(.035));
      power[i] = (transfer_power_t){.scalar = scalar, .gr_scalar = scalar};
    }
    camb_source_window_t count_window =
        wide ? (camb_source_window_t){.splined = count_table} : (camb_source_window_t){.gaussian = &counts};
    if (cases[sample].scale_dependent_bias) count_window = (camb_source_window_t){.splined = scale_table};
    camb_source_window_t lens_window =
        wide ? (camb_source_window_t){.splined = lens_table} : (camb_source_window_t){.gaussian = &lensing};
    if (camb_source_window_spectra(&cosmology, &history, count_window, lens_window, &cases[sample].terms, ells, 3, k,
                                   power, nodes, 1., actual))
      goto out;
    for (size_t i = 0; i < 3; ++i) {
      const real_t values[] = {actual[i].gr.counts_counts, actual[i].gr.potential_potential,
                               actual[i].gr.counts_potential};
      for (size_t j = 0; j < 3; ++j)
        if (real_fabs(values[j] / cases[sample].spectra[i][j] - 1.) > REAL_C(.004)) goto out;
    }
  }
  failed = 0;
out:
  camb_splined_window_free(scale_table);
  camb_splined_window_free(lens_table);
  camb_splined_window_free(count_table);
  cmb_history_release(&history);
  return failed;
}

static int splined_window(void) {
  const real_t z[] = {0., 1., 2.};
  const real_t selection[] = {0., 1., 0.};
  const real_t bias[] = {-1., 0., 1.};
  CambSplinedWindow* window = camb_splined_window_create(z, selection, bias, 3, 0.);
  real_t w, b;
  int failed = !window || camb_splined_window_z(window, .5, &w, &b) || real_fabs(w - .6875) > REAL_C(1e-14) ||
               real_fabs(b + .5) > REAL_C(1e-14) || camb_splined_window_a(window, .5, &w, &b) || w != 4. || b != 0. ||
               camb_splined_window_z(window, 3., &w, &b) || w != 0. || b != 0.;
  camb_splined_window_free(window);
  return failed;
}

/* Compare the two linear scans with independent exhaustive edge searches.
 * Each sample varies the peak position, ties and spacing of a short table. */
static int splined_scales(void) {
  enum { nodes = 19, profiles = 71 };
  real_t z[nodes], w[nodes];
  for (int model = 0; model < profiles; ++model) {
    size_t peak = 0;
    for (size_t j = 0; j < nodes; ++j) {
      z[j] = (j + 1.) * (j + 1.) / nodes;
      w[j] = (j * j + model * j + model) % 17;
      if (w[j] > w[peak]) peak = j;
    }
    const real_t limit = w[peak] / 15., half = w[peak] / 2.;
    size_t first = 0, last = nodes - 1;
    while (w[first] <= limit) ++first;
    while (w[last] <= limit) --last;
    real_t width = (z[last] - z[first]) / 3., start = 0.;
    for (size_t i = 0; i < nodes; ++i) {
      if (w[i] > half && !start) start = z[i];
      if (w[i] < half && start) {
        width = real_fmin(width, z[i] - start);
        start = 0.;
      }
      if (w[i] >= w[peak] * CAMB_SAMPLE_C(.45)) continue;
      for (size_t j = 0; j < nodes; ++j)
        if (w[j] >= w[i] + half) width = real_fmin(width, real_fabs(z[j] - z[i]) / CAMB_SAMPLE_C(.85));
    }
    CambSplinedWindow* table = camb_splined_window_create(z, w, NULL, nodes, 1.);
    camb_window_scales_t scales;
    int failed = camb_splined_window_scales(table, &scales) || scales.redshift != z[peak] ||
                 scales.amplitude != w[peak] || scales.low != z[first] || scales.high != z[last] ||
                 scales.sigma != width;
    camb_splined_window_free(table);
    if (failed) return 1;
  }
  const real_t axis[] = {0., 1., 2.}, single[] = {0., 1., 0.};
  CambSplinedWindow* table = camb_splined_window_create(axis, single, NULL, 3, 1.);
  camb_window_scales_t scales;
  int failed = camb_splined_window_scales(table, &scales) || scales.redshift != 1. || scales.low || scales.high != 1. ||
               scales.sigma != REAL_RATIO(1, 3) || !camb_splined_window_scales(table, NULL);
  camb_splined_window_free(table);
  return failed;
}

static int bias_grid(void) {
  const real_t z[] = {0., REAL_C(.3), REAL_C(.7), 1., 1.5};
  const real_t k[] = {REAL_C(.01), REAL_C(.02), REAL_C(.05), REAL_C(.12)};
  const real_t selection[] = {0., 1., 2., 1., 0.};
  real_t grid[20], bias;
  for (size_t j = 0; j < 4; ++j)
    for (size_t i = 0; i < 5; ++i) grid[i + 5 * j] = 1. + z[i] * z[i] + (2. + z[i]) * k[j];
  CambSplinedWindow* window = camb_splined_window_create_bias_grid(z, selection, 5, k, 4, grid);
  int failed = !window || camb_splined_window_bias(window, .5, REAL_C(.04), &bias) ||
               real_fabs(bias - REAL_C(1.35)) > REAL_C(1e-13) ||
               camb_splined_window_bias(window, .5, REAL_C(.20), &bias) || real_fabs(bias - 1.75) > REAL_C(1e-13) ||
               camb_splined_window_bias(window, 2., REAL_C(.04), &bias) || bias != 0.;
  camb_splined_window_free(window);
  return failed;
}

static int short_bias_grid(void) {
  const real_t z[] = {0., REAL_C(.6), 1.};
  const real_t k[] = {REAL_C(.01), REAL_C(.04), REAL_C(.1)};
  const real_t selection[] = {1., 2., 1.};
  for (size_t nz = 2; nz <= 3; ++nz)
    for (size_t nk = 2; nk <= 3; ++nk) {
      real_t values[9], bias;
      for (size_t j = 0; j < nk; ++j)
        for (size_t i = 0; i < nz; ++i)
          values[i + nz * j] = (1. + z[i] + (nz == 3 ? z[i] * z[i] : 0.)) * (1. + k[j] + (nk == 3 ? k[j] * k[j] : 0.));
      const real_t redshift = .25, wave = REAL_C(.025);
      real_t expected =
          (1. + redshift + (nz == 3 ? redshift * redshift : 0.)) * (1. + wave + (nk == 3 ? wave * wave : 0.));
      CambSplinedWindow* window = camb_splined_window_create_bias_grid(z, selection, nz, k, nk, values);
      int failed = !window || camb_splined_window_bias(window, redshift, wave, &bias) ||
                   real_fabs(bias - expected) > REAL_C(1e-13);
      camb_splined_window_free(window);
      if (failed) return 1;
    }
  return 0;
}

/** Check the two DarkAge21cm collision fits and limiting spin temperatures.
 * @return Zero for agreement with CAMB and the equilibrium limits.
 */
static int dark_age_rates(void) {
  const struct {
    real_t kelvin, hydrogen, electron, hydrogen_slope, electron_slope;
  } reference[] = {
      {1., REAL_C(1.3799998915829357e-19), REAL_C(2.3779786348604855e-16), 0., REAL_C(.540905)},
      {51., REAL_C(6.996296701036513e-17), REAL_C(1.644759112324614e-15), REAL_C(.9862070859752172),
       REAL_C(.488782655997245)},
      {100., REAL_C(1.1899999046580867e-16), REAL_C(2.277583139922604e-15), REAL_C(.638412050194908),
       REAL_C(.47590257412583)},
      {10000., REAL_C(7.869999106341254e-16), REAL_C(8.447640227844165e-15), 0., -REAL_C(.013257439578432173)}};
  const real_t tolerance = REAL_C(5.e-13);
  for (size_t j = 0; j < sizeof reference / sizeof *reference; ++j) {
    camb_21cm_collision_rates_t rates;
    if (camb_21cm_collision_rates(reference[j].kelvin, &rates) ||
        real_fabs(rates.hydrogen_rate / reference[j].hydrogen - 1.) > tolerance ||
        real_fabs(rates.electron_rate / reference[j].electron - 1.) > tolerance ||
        real_fabs(rates.hydrogen_log_slope - reference[j].hydrogen_slope) > tolerance ||
        real_fabs(rates.electron_log_slope - reference[j].electron_slope) > tolerance)
      return 1;
  }
  real_t spin;
  if (camb_21cm_spin_temperature(50., 100., 0., REAL_C(1e-16), 0., 0., &spin) || spin != 100. ||
      camb_21cm_spin_temperature(75., 75., 1e4, REAL_C(1e-16), 0., REAL_C(.001), &spin) ||
      real_fabs(spin - 75.) > REAL_C(1e-13) ||
      camb_21cm_spin_temperature(50., 100., 1e4, REAL_C(1e-16), 0., REAL_C(.001), &spin) ||
      !(spin > 50. && spin < 100.))
    return 1;
  return 0;
}

static int dark_age_source(void) {
  const camb_21cm_perturbations_t perturbation = {
      .density = REAL_C(.2),
      .radiation_temperature = REAL_C(.03),
      .matter_temperature = REAL_C(.05),
      .electron_fraction = -REAL_C(.1),
      .velocity = REAL_C(.015),
  };
  real_t equal, nearby, vacuum;
  if (camb_21cm_spin_source(100., 100., 100., 1e4, REAL_C(1e-16), REAL_C(.001), &perturbation, &equal) ||
      camb_21cm_spin_source(REAL_C(100.000001), 100., 100., 1e4, REAL_C(1e-16), REAL_C(.001), &perturbation, &nearby) ||
      camb_21cm_spin_source(100., 100., 100., 0., REAL_C(1e-16), REAL_C(.001), &perturbation, &vacuum))
    return 1;
  return !(equal > 0. && equal < REAL_C(.02)) || real_fabs(nearby - equal) > REAL_C(1e-9) || vacuum != 0.;
}

static int dark_age_background(void) {
  const cmb_cosmology_t cosmology = {.temperature = REAL_C(2.7255), .helium_y = REAL_C(.245)};
  late_point_t axis[] = {{.a = REAL_C(.025), .hubble = 9500.}};
  thermo_point_t thermal[] = {{.a = REAL_C(.025), .xe = REAL_C(.0002), .baryon_temperature = 35.}};
  const cmb_history_t history = {
      .count = 1,
      .background = axis,
      .thermo = thermal,
      .summary.hydrogen_density_factor_m3 = .25,
  };
  camb_21cm_background_t line;
  if (camb_21cm_background(&cosmology, &history, 0, &line) || !(line.optical_depth > 0.) ||
      !(line.brightness_millikelvin < 0.) || !(line.spin_kelvin > thermal[0].baryon_temperature))
    return 1;
  thermal[0].baryon_temperature = cosmology.temperature / axis[0].a;
  if (camb_21cm_background(&cosmology, &history, 0, &line) || real_fabs(line.brightness_millikelvin) > REAL_C(1e-12) ||
      !camb_21cm_background(&cosmology, &history, 1, &line))
    return 1;
  return 0;
}

static int dark_age_brightness_transfer(void) {
  camb_21cm_background_t background = {.spin_kelvin = 60., .optical_depth = REAL_C(.03)};
  const camb_21cm_perturbations_t delta = {
      .density = REAL_C(.2),
      .radiation_temperature = REAL_C(.03),
      .matter_temperature = REAL_C(.05),
  };
  const real_t a = REAL_C(.025), radiation = 100., spin_source = REAL_C(.01), velocity = REAL_C(.15);
  camb_21cm_brightness_transfer_t transfer;
  real_t depth = background.optical_depth;
  real_t tau_factor = depth / (real_exp(depth) - 1.);
  real_t window = (1. - real_exp(-depth)) * a * 1000.;
  real_t brightness = window * (background.spin_kelvin - radiation);
  real_t monopole = brightness * (delta.density + radiation * spin_source / (background.spin_kelvin - radiation) +
                                  (tau_factor - 1.) * (delta.density - spin_source - delta.radiation_temperature));
  if (camb_21cm_brightness_transfer(a, radiation, &background, &delta, spin_source, velocity, &transfer) ||
      real_fabs(transfer.monopole - monopole) > REAL_C(1e-12) ||
      real_fabs(transfer.velocity_gradient - brightness * tau_factor * velocity) > REAL_C(1e-12) ||
      real_fabs(transfer.matter_temperature - brightness * delta.matter_temperature) > REAL_C(1e-12))
    return 1;
  background.spin_kelvin = radiation;
  if (camb_21cm_brightness_transfer(a, radiation, &background, &delta, spin_source, velocity, &transfer) ||
      real_fabs(transfer.monopole - window * radiation * spin_source) > REAL_C(1e-12) ||
      transfer.velocity_gradient != 0. || transfer.matter_temperature != 0.)
    return 1;
  return 0;
}

static int dark_age_temperature_mode(void) {
  const cmb_cosmology_t cosmology = {.temperature = REAL_C(2.7255), .helium_y = REAL_C(.245)};
  late_point_t axis[] = {{.a = REAL_C(.025), .eta = 100.}, {.a = REAL_C(.026), .eta = 103.}};
  thermo_point_t thermal[] = {
      {.a = REAL_C(.025), .baryon_temperature = 35.},
      {.a = REAL_C(.026), .baryon_temperature = 34.},
  };
  camb_scalar_sample_t samples[] = {
      {.metric.expansion = REAL_C(.1), .matter.baryon_velocity = REAL_C(.2)},
      {.metric.expansion = REAL_C(.2), .matter.baryon_velocity = REAL_C(.4)},
  };
  const cmb_history_t history = {.count = 2, .background = axis, .thermo = thermal};
  real_t out[2], expected = REAL_C(.05) - 3. * (REAL_C(2.) / 3.) * REAL_C(.02) * REAL_C(.45);
  if (camb_21cm_evolve_matter_temperature(&cosmology, &history, samples, NULL, 0, REAL_C(.02), REAL_C(.05), out) ||
      out[0] != REAL_C(.05) || real_fabs(out[1] - expected) > REAL_C(1e-15))
    return 1;
  return 0;
}

static int dark_age_mode_transfer(void) {
  const cmb_cosmology_t cosmology = {.temperature = REAL_C(2.7255), .helium_y = REAL_C(.245)};
  late_point_t axis[] = {{.a = REAL_C(.025), .hubble = 9500., .conformal_hubble = REAL_C(.0008)}};
  thermo_point_t gas[] = {{.a = REAL_C(.025), .xe = REAL_C(.0002), .baryon_temperature = 35.}};
  const cmb_history_t history = {
      .count = 1,
      .background = axis,
      .thermo = gas,
      .summary.hydrogen_density_factor_m3 = .25,
  };
  const camb_scalar_sample_t sample = {
      .matter = {.baryon_contrast = REAL_C(.2), .baryon_velocity = REAL_C(.04)},
      .metric = {.expansion = REAL_C(.05), .shear = REAL_C(.06)},
      .photon = {REAL_C(.04)},
  };
  camb_21cm_background_t background;
  camb_21cm_brightness_transfer_t transfer;
  if (camb_21cm_background(&cosmology, &history, 0, &background) ||
      camb_21cm_mode_transfer(&cosmology, &history, 0, &sample, REAL_C(.01), REAL_C(.03), -REAL_C(.01), &transfer))
    return 1;
  real_t velocity = REAL_C(.01) * REAL_C(.10) / REAL_C(.0008);
  real_t factor = background.optical_depth / real_expm1(background.optical_depth);
  return !(transfer.monopole < 0.) ||
         real_fabs(transfer.velocity_gradient - background.brightness_millikelvin * factor * velocity) >
             REAL_C(1e-12) ||
         real_fabs(transfer.matter_temperature - background.brightness_millikelvin * REAL_C(.03)) > REAL_C(1e-12);
}

static int dark_age_projection(void) {
  const cmb_cosmology_t cosmology = {.temperature = REAL_C(2.7255), .helium_y = REAL_C(.245)};
  const camb_gaussian_window_t window = {39., REAL_C(.001), 0.};
  late_point_t axis[] = {
      {.a = REAL_C(.025), .eta = 100., .hubble = 9500., .conformal_hubble = REAL_C(.0008)},
      {.a = REAL_C(.026), .eta = 101., .hubble = 9400., .conformal_hubble = REAL_C(.0008)},
      {.a = 1., .eta = 200.},
  };
  thermo_point_t gas[] = {
      {.a = REAL_C(.025), .xe = REAL_C(.0002), .baryon_temperature = 35., .transmission = REAL_C(.8)},
      {.a = REAL_C(.026), .xe = REAL_C(.0002), .baryon_temperature = 34., .transmission = REAL_C(.8)},
      {.a = 1.},
  };
  const cmb_history_t history = {
      .count = 3,
      .background = axis,
      .thermo = gas,
      .summary.hydrogen_density_factor_m3 = .25,
  };
  const camb_scalar_sample_t modes[3] = {
      {.matter.baryon_contrast = REAL_C(.2), .metric.shear = REAL_C(.1)},
  };
  const real_t temperature[] = {REAL_C(.03), 0., 0.};
  real_t weight, actual;
  camb_21cm_brightness_transfer_t mode;
  camb_21cm_background_t background;
  if (camb_gaussian_window_a(&window, axis[0].a, 1, &weight) ||
      camb_21cm_mode_transfer(&cosmology, &history, 0, modes, REAL_C(.01), REAL_C(.03), 0., &mode) ||
      camb_21cm_project_gaussian(&cosmology, &history, &window, modes, temperature, NULL, 0, 1, 2, REAL_C(.01), 1,
                                 &actual))
    return 1;

  if (camb_21cm_background(&cosmology, &history, 0, &background)) return 1;
  real_t velocity = background.brightness_millikelvin * REAL_C(.01) * modes[0].metric.shear / axis[0].conformal_hubble;
  real_t j = 2. * real_sin(1.) - 3. * real_cos(1.);
  real_t j1 = real_sin(1.) - real_cos(1.);
  real_t j2_second = 11. * j - 2. * j1;
  real_t expected = .5 * axis[0].conformal_hubble * REAL_C(.8) * weight * (mode.monopole * j + velocity * j2_second);
  if (real_fabs(actual / expected - 1.) > REAL_C(1e-12) ||
      camb_21cm_project_gaussian(&cosmology, &history, &window, modes, temperature, NULL, 0, 1, 2, REAL_C(.01),
                                 CAMB_21CM_OMIT_BASIC | CAMB_21CM_VELOCITY_DISTORTION, &actual))
    return 1;
  expected = .5 * axis[0].conformal_hubble * REAL_C(.8) * weight * velocity * j2_second;
  return real_fabs(actual / expected - 1.) > REAL_C(1e-12);
}

static int dark_age_spectrum(void) {
  enum { wave_nodes = 33 };
  const cmb_cosmology_t cosmology = camb_reference_cosmology(0., 0.);
  const camb_gaussian_window_t window = {39., REAL_C(.001), 0.};
  const int ells[] = {2, 3, 4};
  /* CAMB raw mK transfers on the same k grid, integrated with
   * AccuracyBoost=3 and lAccuracyBoost=3. Each row enables one option.
   */
  const struct {
    unsigned terms;
    real_t tolerance;
    real_t cl[3];
  } cases[] = {
      {CAMB_21CM_OMIT_BASIC | CAMB_21CM_VELOCITY_DISTORTION,
       REAL_C(.02),
       {REAL_C(9.000216736470065e-9), REAL_C(7.967099949274262e-9), REAL_C(8.73528436791444e-9)}},
      {0, REAL_C(.01), {REAL_C(3.24785592291031e-8), REAL_C(3.103430570942446e-8), REAL_C(3.488983408713095e-8)}},
      {CAMB_21CM_EVOLVE_IONIZATION,
       REAL_C(.01),
       {REAL_C(3.2592430726579796e-8), REAL_C(3.114165208287005e-8), REAL_C(3.50116725965995e-8)}},
      {CAMB_21CM_PHOTON_DIPOLE,
       REAL_C(.01),
       {REAL_C(7.799122576892608e-8), REAL_C(7.149690997832447e-8), REAL_C(7.538381353009089e-8)}},
      {CAMB_21CM_PHOTON_QUADRUPOLE,
       REAL_C(.03),
       {REAL_C(7.924141201871383e-8), REAL_C(7.85775150873255e-8), REAL_C(8.142497176701145e-8)}},
  };
  real_t k[wave_nodes];
  transfer_power_t power[wave_nodes];
  cmb_history_t history = {0};
  camb_21cm_angular_power_t spectra[3];
  int failed = 1;
  for (size_t i = 0; i < wave_nodes; ++i) {
    k[i] = REAL_C(.001) * real_pow(2., (real_t)i / (wave_nodes - 1));
    real_t scalar = REAL_C(2.1e-9) * real_pow(k[i] / REAL_C(.05), -REAL_C(.035));
    power[i] = (transfer_power_t){.scalar = 2. * scalar, .gr_scalar = scalar};
  }
  if (camb_cmb_history_build_cpl(&cosmology, -1., 0., CMB_HISTORY_STANDARD_NODE_COUNT, CMB_HISTORY_MINIMUM_INITIAL_A,
                                 CMB_HISTORY_EARLY_PREFIX_COUNT, &history))
    goto out;
  size_t first = 0, last;
  while (first + 1 < history.count && history.background[first + 1].a < REAL_C(.017)) ++first;
  last = first;
  while (last + 1 < history.count && history.background[last].a < REAL_C(.033)) ++last;
  for (size_t sample = 0; sample < sizeof cases / sizeof *cases; ++sample) {
    if (camb_21cm_gaussian_spectra(&cosmology, &history, &window, first, last, ells, 3, k, power, wave_nodes, 1.,
                                   cases[sample].terms, spectra))
      goto out;
    for (size_t i = 0; i < 3; ++i)
      if (!(spectra[i].gr_cl_mk2 > 0.) ||
          real_fabs(spectra[i].gr_cl_mk2 / cases[sample].cl[i] - 1.) > cases[sample].tolerance ||
          real_fabs(spectra[i].lqc_cl_mk2 / spectra[i].gr_cl_mk2 - 2.) > REAL_C(1e-13))
        goto out;
  }
  camb_gaussian_window_t other = {42., REAL_C(.001), 0.};
  camb_21cm_angular_power_t auto_power, self, cross, transpose;
  unsigned terms = CAMB_21CM_FRACTIONAL_POWER;
  if (camb_21cm_gaussian_spectra(&cosmology, &history, &window, first, last, ells, 1, k, power, 3, 1., terms,
                                 &auto_power) ||
      camb_21cm_gaussian_cross_spectra(&cosmology, &history, &window, first, last, &window, first, last, ells, 1, k,
                                       power, 3, 1., terms, &self) ||
      camb_21cm_gaussian_cross_spectra(&cosmology, &history, &window, first, last, &other, first, last, ells, 1, k,
                                       power, 3, 1., terms, &cross) ||
      camb_21cm_gaussian_cross_spectra(&cosmology, &history, &other, first, last, &window, first, last, ells, 1, k,
                                       power, 3, 1., terms, &transpose))
    goto out;
  if (real_fabs(self.gr_cl_mk2 / auto_power.gr_cl_mk2 - 1.) > REAL_C(1e-14) ||
      real_fabs(self.gr_cl_fractional / auto_power.gr_cl_fractional - 1.) > REAL_C(1e-14) ||
      cross.gr_cl_mk2 == auto_power.gr_cl_mk2 ||
      real_fabs(cross.gr_cl_fractional / transpose.gr_cl_fractional - 1.) > REAL_C(1e-14))
    goto out;
  failed = 0;
out:
  cmb_history_release(&history);
  return failed;
}

static int dark_age_ionization(void) {
  const cmb_cosmology_t cosmology = {.helium_y = REAL_C(.245)};
  late_point_t axis[] = {{.a = REAL_C(.025), .hubble = 9500.}};
  thermo_point_t thermal[] = {{.a = REAL_C(.025), .xe = REAL_C(.0002), .baryon_temperature = 35.}};
  const cmb_history_t history = {
      .count = 1,
      .background = axis,
      .thermo = thermal,
      .summary.hydrogen_density_factor_m3 = .25,
  };
  const camb_21cm_perturbations_t delta = {.density = REAL_C(.2), .electron_fraction = REAL_C(.1)};
  real_t actual;
  if (camb_21cm_ionization_derivative(&cosmology, &history, 0, &delta, &actual)) return 1;
  real_t t = REAL_C(35.) / 1e4;
  real_t capture =
      1.125 * REAL_C(4.309e-19) * real_pow(t, -REAL_C(.6166)) / (1. + REAL_C(.6703) * real_pow(t, REAL_C(.53)));
  real_t density = .25 * REAL_C(.755) / real_pow(REAL_C(.025), 3.);
  real_t expected =
      -REAL_C(.025) * (REAL_C(3.0856775814913673e22) / 299792458.) * REAL_C(.0002) * density * capture * REAL_C(.3);
  return real_fabs(actual / expected - 1.) > REAL_C(1e-13);
}

static int dark_age_coupled_mode(void) {
  const cmb_cosmology_t cosmology = {.temperature = REAL_C(2.7255), .helium_y = REAL_C(.245)};
  late_point_t axis[] = {
      {.a = REAL_C(.025), .eta = 100., .hubble = 9500., .conformal_hubble = REAL_C(.0008)},
      {.a = REAL_C(.025), .eta = 101., .hubble = 9500., .conformal_hubble = REAL_C(.0008)},
  };
  thermo_point_t thermal[] = {
      {.a = REAL_C(.025), .xe = REAL_C(.0002), .baryon_temperature = 35.},
      {.a = REAL_C(.025), .xe = REAL_C(.0002), .baryon_temperature = 35.},
  };
  const cmb_history_t history = {
      .count = 2,
      .background = axis,
      .thermo = thermal,
      .summary.hydrogen_density_factor_m3 = .25,
  };
  const camb_scalar_sample_t samples[] = {
      {.matter.baryon_contrast = REAL_C(.2)},
      {.matter.baryon_contrast = REAL_C(.2)},
  };
  camb_21cm_thermal_mode_t result[2];
  if (camb_21cm_evolve_thermal_mode(&cosmology, &history, samples, 0, 1, REAL_C(.01), (camb_21cm_thermal_mode_t){0},
                                    result))
    return 1;
  return result[0].matter_temperature != 0. || result[0].electron_fraction != 0. ||
         !(result[1].electron_fraction < 0.) || !(result[1].matter_temperature < 0.);
}

static int dark_age_spin_evolution(void) {
  const cmb_cosmology_t cosmology = {.temperature = 2.5};
  late_point_t axis[] = {{.a = REAL_C(.025), .eta = 100.}, {.a = REAL_C(.025), .eta = 101.}};
  thermo_point_t thermal[] = {
      {.a = REAL_C(.025), .baryon_temperature = 35.},
      {.a = REAL_C(.025), .baryon_temperature = 35.},
  };
  const cmb_history_t history = {
      .count = 2,
      .background = axis,
      .thermo = thermal,
  };
  real_t spin[2];
  if (camb_21cm_evolve_spin_temperature(&cosmology, &history, 0, 1, 50., spin) || spin[0] != 50.) return 1;
  real_t line_temperature = (REAL_C(6.62607015e-34) / REAL_C(1.380649e-23)) * 1420.40575e6;
  real_t depth =
      4. * REAL_C(.025) * (REAL_C(3.0856775814913673e22) / 299792458.) * (REAL_C(2.869e-15) / line_temperature) * 100.;
  real_t expected = REAL_C(1.) / (REAL_C(.01) + (REAL_C(.02) - REAL_C(.01)) * real_exp(-depth));
  return real_fabs(spin[1] / expected - 1.) > REAL_C(1e-13);
}

static int dark_age_spin_perturbation(void) {
  const cmb_cosmology_t cosmology = {.temperature = 2.5};
  const real_t rapid_expansion = 5.e6, dark_age_expansion = 9000.;
  late_point_t axis[] = {{.a = REAL_C(.025), .eta = 100., .hubble = rapid_expansion},
                         {.a = REAL_C(.025), .eta = 101., .hubble = rapid_expansion}};
  thermo_point_t thermal[] = {
      {.a = REAL_C(.025), .baryon_temperature = 35.},
      {.a = REAL_C(.025), .baryon_temperature = 35.},
  };
  const cmb_history_t history = {
      .count = 2,
      .background = axis,
      .thermo = thermal,
  };
  const camb_scalar_sample_t samples[] = {{.photon = {REAL_C(.08)}}, {.photon = {REAL_C(.08)}}};
  const real_t matter[] = {0., 0.}, spin[] = {100., 100.};
  real_t out[2];
  if (camb_21cm_evolve_spin_perturbation(&cosmology, &history, samples, matter, spin, 0, 1, REAL_C(.05), out) ||
      out[0] != REAL_C(.05))
    return 1;
  real_t line_temperature = (REAL_C(6.62607015e-34) / REAL_C(1.380649e-23)) * 1420.40575e6;
  real_t depth =
      4. * REAL_C(.025) * (REAL_C(3.0856775814913673e22) / 299792458.) * (REAL_C(2.869e-15) / line_temperature) * 100.;
  real_t expected = REAL_C(.02) + (REAL_C(.05) - REAL_C(.02)) * real_exp(-depth);
  const real_t tolerance = REAL_C(1e-13);
  if (real_fabs(out[1] / expected - 1.) > tolerance) return 1;
  /* At the physical Hubble rate the limit changes the relaxation time
   * while the radiation-only equilibrium remains delta_gamma/4. */
  axis[0].hubble = axis[1].hubble = dark_age_expansion;
  if (camb_21cm_evolve_spin_perturbation(&cosmology, &history, samples, matter, spin, 0, 1, REAL_C(.05), out)) return 1;
  depth = CAMB_21CM_SPIN_MAX_HUBBLE_RATE * axis[0].a * dark_age_expansion / LIGHT_SPEED_KM_S;
  expected = REAL_C(.02) + (REAL_C(.05) - REAL_C(.02)) * real_exp(-depth);
  return real_fabs(out[1] / expected - 1.) > tolerance;
}

static int dark_age_hierarchy(void) {
  const camb_21cm_hierarchy_source_t source = {
      .brightness_window = 2.,
      .radiation_window = 3.,
      .velocity_window = -4.,
      .density = REAL_C(.2),
      .spin_source = REAL_C(.1),
      .baryon_velocity = REAL_C(.3),
      .expansion = REAL_C(.15),
      .shear = .25,
  };
  const real_t photon[] = {0., REAL_C(.2), REAL_C(.1), -REAL_C(.2)};
  const real_t zeros[] = {0., 0., 0., 0.};
  real_t intensity[4], polarization[2];
  if (camb_21cm_hierarchy_rhs(.5, 10., REAL_C(.2), 1.5, &source, photon, zeros, zeros, 4, intensity, polarization))
    return 1;
  const real_t expected[] = {REAL_C(.6), REAL_C(.15), -REAL_C(.075) + REAL_C(1.) / 15., REAL_C(.15)};
  for (size_t j = 0; j < 4; ++j)
    if (real_fabs(intensity[j] - expected[j]) > REAL_C(1e-14)) return 1;
  return polarization[0] != 0. || polarization[1] != 0.;
}

static int dark_age_hierarchy_evolution(void) {
  late_point_t axis[] = {{.eta = 100.}, {.eta = 101.}, {.eta = 102.}};
  thermo_point_t thermal[] = {
      {.opacity_mpc_inv = REAL_C(.2)},
      {.opacity_mpc_inv = REAL_C(.2)},
      {.opacity_mpc_inv = REAL_C(.2)},
  };
  const cmb_history_t history = {.count = 3, .background = axis, .thermo = thermal};
  const camb_21cm_hierarchy_source_t sources[3] = {
      {.radiation_window = 1.},
      {.radiation_window = 1.},
  };
  const real_t photon[3][4] = {{0., 0., -REAL_C(.4)}, {0., 0., -REAL_C(.4)}, {0., 0., -REAL_C(.4)}};
  camb_21cm_hierarchy_sample_t coarse[3], fine[3];
  if (camb_21cm_evolve_hierarchy(&history, sources, photon[0], 4, 0, 2, REAL_C(.01), 1.5, .5, coarse) ||
      camb_21cm_evolve_hierarchy(&history, sources, photon[0], 4, 0, 2, REAL_C(.01), 1.5, .25, fine))
    return 1;
  return coarse[0].intensity_quadrupole != 0. || coarse[0].polarization_quadrupole != 0. ||
         !(fine[2].intensity_quadrupole > 0.) || !(fine[2].polarization_quadrupole > fine[1].polarization_quadrupole) ||
         real_fabs(coarse[2].polarization_quadrupole / fine[2].polarization_quadrupole - 1.) > REAL_C(1e-4);
}

static int dark_age_reionization_e(void) {
  late_point_t axis[] = {{.eta = 100.}, {.eta = 101.}, {.eta = 102.}};
  thermo_point_t thermal[3] = {[1].visibility_mpc_inv = REAL_C(.2)};
  const cmb_history_t history = {.count = 3, .background = axis, .thermo = thermal};
  const camb_21cm_hierarchy_sample_t samples[3] = {
      {.intensity_quadrupole = NAN, .polarization_quadrupole = NAN},
      {.intensity_quadrupole = REAL_C(.4), .polarization_quadrupole = REAL_C(.1), .intensity_monopole = REAL_C(.3)},
  };
  real_t actual;
  if (camb_21cm_project_reionization_e(&history, samples, 1, 2, 1., &actual)) return 1;
  real_t j = 2. * real_sin(1.) - 3. * real_cos(1.);
  real_t expected =
      (REAL_C(15.) / 2.) * real_sqrt(24.) * REAL_C(.2) * (REAL_C(.1) * REAL_C(.4) + REAL_C(.6) * REAL_C(.1)) * j;
  if (real_fabs(actual / expected - 1.) > REAL_C(1e-13) ||
      camb_21cm_project_reionization_temperature(&history, samples, 1, 2, 1., &actual))
    return 1;
  real_t second = 11. * j - 2. * (real_sin(1.) - real_cos(1.));
  expected = REAL_C(.2) * (REAL_C(.3) * j + .25 * (j + 3. * second));
  return real_fabs(actual / expected - 1.) > REAL_C(1e-13);
}

static int dark_age_hierarchy_sources(void) {
  const cmb_cosmology_t cosmology = {.temperature = REAL_C(2.7255), .helium_y = REAL_C(.245)};
  late_point_t axis[3] = {
      {.a = REAL_C(.025), .eta = 100., .hubble = 9500., .conformal_hubble = REAL_C(.0008)},
      {.a = REAL_C(.026), .eta = 101., .hubble = 9000., .conformal_hubble = REAL_C(.00078)},
  };
  thermo_point_t thermal[3] = {
      {.a = REAL_C(.025), .xe = REAL_C(.0002), .baryon_temperature = 35.},
      {.a = REAL_C(.026), .xe = REAL_C(.0002), .baryon_temperature = 32.},
  };
  const cmb_history_t history = {
      .count = 3,
      .background = axis,
      .thermo = thermal,
      .summary.hydrogen_density_factor_m3 = .25,
  };
  const camb_gaussian_window_t window = {39., REAL_C(.001), 0.};
  const camb_scalar_sample_t samples[3] = {
      {.matter.baryon_contrast = REAL_C(.2)},
      [2] = {.metric.expansion = REAL_C(.3), .metric.shear = -REAL_C(.4)},
  };
  const real_t temperature[] = {REAL_C(.03), REAL_C(.04), 0.};
  camb_21cm_hierarchy_source_t source[3];
  camb_21cm_background_t line[2];
  real_t selection[2];
  if (camb_21cm_hierarchy_sources(&cosmology, &history, &window, samples, temperature, NULL, NULL, 0, 1, REAL_C(.01),
                                  source))
    return 1;
  for (size_t i = 0; i < 2; ++i)
    if (camb_21cm_background(&cosmology, &history, i, line + i) ||
        camb_gaussian_window_a(&window, axis[i].a, 1, selection + i))
      return 1;

  real_t brightness = line[0].brightness_millikelvin;
  real_t response = line[0].optical_depth / real_expm1(line[0].optical_depth);
  real_t tail = .5 * (axis[0].a * selection[0] + axis[1].a * selection[1]) *
                (line[1].brightness_millikelvin / axis[1].a - brightness / axis[0].a);
  return real_fabs(source[0].brightness_window / (axis[0].conformal_hubble * selection[0] * brightness) - 1.) >
             REAL_C(1e-14) ||
         real_fabs(source[0].velocity_window / (-response * selection[0] * brightness) - 1.) > REAL_C(1e-14) ||
         !(source[0].radiation_window > 0.) || source[0].density != REAL_C(.2) || real_fabs(tail) < REAL_C(1e-6) ||
         real_fabs(source[2].velocity_window / tail - 1.) > REAL_C(1e-14) || source[2].expansion != REAL_C(.3) ||
         source[2].shear != -REAL_C(.4) || source[2].brightness_window != 0. || source[2].radiation_window != 0.;
}

static int dark_age_polarized_spectra(void) {
  const cmb_cosmology_t cosmology = camb_reference_cosmology(REAL_C(.054), 0.);
  const camb_gaussian_window_t window = {39., REAL_C(.001), 0.};
  const int ell = 3;
  const real_t k[] = {REAL_C(.001), REAL_C(.0015), REAL_C(.002)};
  const transfer_power_t powers[] = {
      {.scalar = REAL_C(2e-9), .gr_scalar = REAL_C(1e-9)},
      {.scalar = REAL_C(2e-9), .gr_scalar = REAL_C(1e-9)},
      {.scalar = REAL_C(2e-9), .gr_scalar = REAL_C(1e-9)},
  };
  cmb_history_t history = {0};
  camb_21cm_angular_power_t row;
  int failed = 1;
  if (camb_cmb_history_build_cpl(&cosmology, -1., 0., 1001, REAL_C(1e-8), 160, &history)) goto out;
  size_t first = 0, last;
  while (first + 1 < history.count && history.background[first + 1].a < REAL_C(.017)) ++first;
  last = first;
  while (last + 1 < history.count && history.background[last].a < REAL_C(.033)) ++last;
  if (camb_21cm_gaussian_spectra(&cosmology, &history, &window, first, last, &ell, 1, k, powers, 3, 1.,
                                 CAMB_21CM_REIONIZATION_POLARIZATION | CAMB_21CM_FRACTIONAL_POWER, &row))
    goto out;
  if (!(row.gr_cl_mk2 > 0.) || !(row.gr_ee_mk2 > 0.) || row.gr_te_mk2 == 0. ||
      real_fabs(row.ee_mk2 / row.gr_ee_mk2 - 2.) > REAL_C(1e-13) ||
      real_fabs(row.te_mk2 / row.gr_te_mk2 - 2.) > REAL_C(1e-13) ||
      real_fabs(row.gr_ee_fractional / row.gr_ee_mk2 - row.gr_cl_fractional / row.gr_cl_mk2) > REAL_C(1e-13))
    goto out;
  failed = 0;
out:
  cmb_history_release(&history);
  return failed;
}

/** Compare a finite-band 21 cm spectrum with CAMB TExpReionization. */
static int exponential_21cm_reference(void) {
  const cmb_cosmology_t cosmology = camb_reference_cosmology(REAL_C(.054), 0.);
  const camb_gaussian_window_t window = {39., REAL_C(.001), 0.};
  const int ells[] = {2, 3, 4};
  /* Reference transfer grid has 96 nodes over [0.0008, 0.0022] Mpc^-1.
   * Interpolate onto the same 33 log-spaced nodes and integrate d ln k.
   * CAMB's 21 cm hierarchy offset was bounds-corrected in the test oracle.
   */
  const real_t reference[][3] = {
      {REAL_C(2.94485813056427e-8), REAL_C(1.12599497710286e-14), -REAL_C(1.14763130585434e-11)},
      {REAL_C(2.83044695867660e-8), REAL_C(2.43483498207565e-14), -REAL_C(2.24381019105853e-11)},
      {REAL_C(3.16431170890135e-8), REAL_C(5.36502443056421e-14), -REAL_C(3.58794984212992e-11)},
  };
  const real_t cdm_reference[][3] = {
      {REAL_C(4.59877670597721e-9), REAL_C(4.69819530183132e-16), REAL_C(2.34833572763407e-14)},
      {REAL_C(5.91595398655484e-9), REAL_C(2.37720558496078e-15), -REAL_C(1.92759047232608e-12)},
      {REAL_C(5.76407980238768e-9), REAL_C(1.20416891825767e-14), -REAL_C(4.29582609300601e-12)},
  };
  const camb_scalar_initial_condition_t cdm = {.mode = CAMB_CDM_ISOCURVATURE};
  enum { k_count = 33 };
  real_t k[k_count];
  transfer_power_t power[k_count];
  camb_21cm_angular_power_t rows[3];
  cmb_history_t history = {0};
  int failed = 1;

  for (size_t i = 0; i < k_count; ++i) {
    k[i] = REAL_C(.001) * real_exp(real_log(2.) * (real_t)i / (k_count - 1));
    real_t scalar = REAL_C(2.1e-9) * real_pow(k[i] / REAL_C(.05), -REAL_C(.035));
    power[i] = (transfer_power_t){.scalar = scalar, .gr_scalar = scalar};
  }
  if (camb_cmb_history_build_exponential(&cosmology, -1., 0., CMB_HISTORY_STANDARD_NODE_COUNT,
                                         CMB_HISTORY_MINIMUM_INITIAL_A, CMB_HISTORY_EARLY_PREFIX_COUNT,
                                         &default_exponential, &history))
    goto out;
  size_t first = 0, last;
  while (first + 1 < history.count && history.background[first + 1].a < REAL_C(.017)) ++first;
  last = first;
  while (last + 1 < history.count && history.background[last].a < REAL_C(.033)) ++last;
  if (camb_21cm_gaussian_spectra(&cosmology, &history, &window, first, last, ells, 3, k, power, k_count, 1.,
                                 CAMB_21CM_REIONIZATION_POLARIZATION, rows))
    goto out;
  for (size_t i = 0; i < 3; ++i)
    if (real_fabs(rows[i].gr_cl_mk2 / reference[i][0] - 1.) > REAL_C(.02) ||
        real_fabs(rows[i].gr_ee_mk2 / reference[i][1] - 1.) > REAL_C(.02) ||
        real_fabs(rows[i].gr_te_mk2 / reference[i][2] - 1.) > REAL_C(.02))
      goto out;
  if (camb_21cm_gaussian_spectra_initial(&cosmology, &history, &window, first, last, NULL, 0, 0, ells, 3, k, power,
                                         k_count, 1., CAMB_21CM_REIONIZATION_POLARIZATION, &cdm, rows))
    goto out;
  for (size_t i = 0; i < 3; ++i) {
    const real_t* expected = cdm_reference[i];
    /* Use the auto-power scale for TE near a cancellation. */
    if (real_fabs(rows[i].gr_cl_mk2 / expected[0] - 1.) > REAL_C(.02) ||
        real_fabs(rows[i].gr_ee_mk2 / expected[1] - 1.) > REAL_C(.02) ||
        real_fabs(rows[i].gr_te_mk2 - expected[2]) > REAL_C(.02) * real_sqrt(expected[0] * expected[1]))
      goto out;
  }
  failed = 0;
out:
  cmb_history_release(&history);
  return failed;
}

static int gaussian_counts(void) {
  const camb_gaussian_window_t window = {1., REAL_C(.2), 1.5};
  late_point_t axis[] = {
      {.a = .5, .eta = 1., .conformal_hubble = REAL_C(.3)},
      {.a = 1., .eta = 3., .conformal_hubble = REAL_C(.2)},
  };
  const camb_scalar_sample_t samples[2] = {
      {.matter.cdm_contrast = REAL_C(.6), .metric.shear = REAL_C(.2)},
  };
  const cmb_history_t history = {.count = 2, .background = axis};
  const real_t evolution[] = {REAL_C(.1), 0.};
  real_t peak, wing, line, actual;
  real_t expected = REAL_C(1.) / (window.sigma * real_sqrt(2. * real_acos(-1.)));

  if (camb_gaussian_window_z(&window, 1., &peak) || camb_gaussian_window_a(&window, .5, 0, &wing) ||
      camb_gaussian_window_a(&window, .5, 1, &line) || real_fabs(peak / expected - 1.) > REAL_C(1e-14) ||
      real_fabs(wing / (4. * peak) - 1.) > REAL_C(1e-14) || real_fabs(line / (.5 * peak) - 1.) > REAL_C(1e-14))
    return 1;
  /* Only the first sample contributes, with j_0(1) = sin(1). */
  expected = .5 * REAL_C(.3) * wing * real_sin(1.) * (1.5 * REAL_C(.6) + (REAL_C(.1) - REAL_C(.9)) * REAL_C(.2) / .5);
  if (camb_gaussian_counts_density(&window, &history, samples, evolution, 0, .5, &actual) ||
      real_fabs(actual / expected - 1.) > REAL_C(1e-14))
    return 1;
  camb_scalar_sample_t count_samples[2] = {
      [1] = {.metric.shear = REAL_C(.2)},
  };
  real_t local_selection, density;
  if (camb_gaussian_window_a(&window, 1., 0, &local_selection) ||
      camb_gaussian_counts_transfer(&window, &history, count_samples, NULL, 1, NULL, 0., 2, .5, &actual) ||
      real_fabs(actual / (.5 * local_selection * REAL_C(.2) * (REAL_C(2.) / 15.)) - 1.) > REAL_C(1e-12))
    return 1;

  const real_t kernel[] = {REAL_C(.1), 0.};
  count_samples[0].weyl = REAL_C(.3);
  if (camb_gaussian_counts_density(&window, &history, count_samples, NULL, 2, .5, &density) ||
      camb_gaussian_counts_transfer(&window, &history, count_samples, NULL, 0, kernel, 0., 2, .5, &actual) ||
      real_fabs(actual - density - 6. * REAL_C(.06) * (2. * real_sin(1.) - 3. * real_cos(1.))) > REAL_C(1e-14))
    return 1;
  count_samples[0].metric.shear = REAL_C(.2);
  if (camb_gaussian_counts_density(&window, &history, count_samples, NULL, 2, .5, &density) ||
      camb_gaussian_counts_transfer(&window, &history, count_samples, NULL, CAMB_COUNT_RADIAL_VELOCITY, NULL,
                                    REAL_C(.2), 2, .5, &actual) ||
      real_fabs(actual - density - .5 * wing * REAL_C(.2) * (8. * real_cos(1.) - 5. * real_sin(1.)) / 2.) >
          REAL_C(1e-14))
    return 1;
  return 0;
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {
      TEST_CASE(gaussian_counts),
      TEST_CASE(thin_lensing_window),
      TEST_CASE(window_spectra),
      TEST_CASE(time_delay_transfer),
      TEST_CASE(isw_transfer),
      TEST_CASE(doppler_transfer),
      TEST_CASE(matches_camb_window_spectra),
      TEST_CASE(splined_window),
      TEST_CASE(splined_scales),
      TEST_CASE(bias_grid),
      TEST_CASE(short_bias_grid),
      TEST_CASE(dark_age_rates),
      TEST_CASE(dark_age_source),
      TEST_CASE(dark_age_background),
      TEST_CASE(dark_age_brightness_transfer),
      TEST_CASE(dark_age_temperature_mode),
      TEST_CASE(dark_age_mode_transfer),
      TEST_CASE(dark_age_projection),
      TEST_CASE(dark_age_spectrum),
      TEST_CASE(dark_age_ionization),
      TEST_CASE(dark_age_coupled_mode),
      TEST_CASE(dark_age_spin_evolution),
      TEST_CASE(dark_age_spin_perturbation),
      TEST_CASE(dark_age_hierarchy),
      TEST_CASE(dark_age_hierarchy_evolution),
      TEST_CASE(dark_age_reionization_e),
      TEST_CASE(dark_age_hierarchy_sources),
      TEST_CASE(dark_age_polarized_spectra),
      TEST_CASE(exponential_21cm_reference),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
