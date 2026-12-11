/* Sampled dark-age emission and rescattering at a fixed observing frequency. */
#include <camb/camb_external_nonlinear.h>
#include <camb/camb_line_history.h>
#include <camb/camb_line_power.h>
#include <camb/camb_line_scattering.h>
#include <camb/camb_window_sources.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <helpers/test_camb_reference.h>
#include <helpers/test_cases.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/** Check both fitted free-streaming operators on one incident radiation state.
 * @return Zero for the expected octupole, complex poles and curvature cutoff.
 */
static int incident_moments(void) {
  const real_t y[] = {1., 2., 3., 4., 5., 6.};
  /* Two-mode fits in equations.f90 with kv = 1/2, opacity = 1/4 and K = 0. */
  const real_t expected[][6] = {
      {0., -REAL_RATIO(18, 7), -REAL_C(3.178741105), -REAL_C(2.282104135), -REAL_C(4.49266804), REAL_C(.86484566)},
      {0., -2., -REAL_C(2.902317405), -REAL_C(2.789567285), -REAL_C(4.770431105), REAL_C(.382637595)},
  };
  const real_t tolerance = 64. * REAL_EPSILON;
  real_t dot[6] = {0};
  for (int electric = 0; electric <= 1; ++electric) {
    if (camb_hierarchy_tail(2, electric, .5, 0., .25, y, 6, dot)) return 1;
    for (size_t i = 0; i < 6; ++i)
      if (real_fabs(dot[i] - expected[electric][i]) > tolerance) return 1;
  }
  if (!camb_hierarchy_tail(2, 0, .5, 0., .25, y, 5, dot) || !camb_hierarchy_tail(1, 0, .5, 0., .25, y, 6, dot))
    return 1;

  camb_hierarchy_tails_t flat = camb_hierarchy_tails(1., 0., 1., 0);
  camb_hierarchy_tails_t early = camb_hierarchy_tails(1., 0., 2., 1);
  camb_hierarchy_tails_t curved = camb_hierarchy_tails(400., -1., 1., 0);
  camb_hierarchy_tails_t short_wave = camb_hierarchy_tails(401., 1., 1., 0);
  return flat.temperature != 5 || flat.polarization != 3 || flat.neutrino != 3 || early.temperature != 7 ||
         early.polarization != 5 || early.neutrino != 7 || curved.temperature || curved.polarization ||
         curved.neutrino || short_wave.temperature != 5;
}

/** Read the quadrupole auto spectrum of one CAMB brightness window.
 * @param path Full-radiation CAMB covariance table in either output unit.
 * @return W1xW1 at ell two, or NaN on a malformed or absent control.
 */
static real_t band_quadrupole(const char* path) {
  enum { covariance_fields = 10, quadrupole = 2 };
  char header[128];
  FILE* file = fopen(path, "r");
  if (!file) return NAN;
  int ell;
  real_t value = NAN;
  int invalid = !fgets(header, sizeof header, file) || !strstr(header, "PxW1 W1xW1") || fscanf(file, "%d", &ell) != 1 ||
                ell != quadrupole;
  for (int field = 0; !invalid && field < covariance_fields; ++field) invalid = real_read(file, &value);
  fclose(file);
  return invalid || !(value > 0.) ? NAN : value;
}

/** Irradiate a single band with a pure photon quadrupole. Then isolate the
 * visibility and polarization terms using independent line moments.
 * @param history Shared thermal history.
 * @param lines Resolved weights and signed band mean in millikelvin.
 * @param eta Time of maximum selection in Mpc.
 * @param epoch Local gas and expansion at eta.
 * @return Zero for the expected source amplitudes and bounds checks.
 */
static int scattering(const cmb_history_t* history, const camb_line_grid_t* lines, real_t eta,
                      const camb_line_epoch_t* epoch) {
  enum { lmax = 4, photons = lmax + 1, offset = SCALAR_PHOTON + photons, state_size = offset + 2 * lmax };
  const real_t k = REAL_C(.004), quadrupole = 2., visibility = REAL_C(.25);
  /* Signed square root of the CAMB D_2 ratio for use_mK=T/F with
   * identical full radiation, z=39 and sigma=1.42040575 MHz. */
  const real_t band_mean =
      -real_sqrt(band_quadrupole(CAMB_LINE_BAND_INPUT) / band_quadrupole(CAMB_LINE_FRACTIONAL_INPUT));
  const real_t mean_tolerance = REAL_C(2.e-6);
  const real_t tolerance = 64. * REAL_EPSILON;
  real_t y[state_size] = {0}, dy[state_size] = {0};
  camb_scalar_metric_t metric = {0};
  camb_scalar_state_t state = {.history = history,
                               .lines = lines,
                               .photons = photons,
                               .state_size = state_size,
                               .line_offset = offset,
                               .line_lmax = lmax,
                               .line_closure = 2.,
                               .k = k};
  camb_line_mode_t mode = {
      .eta = eta, .hubble = epoch->hubble, .gas = &epoch->gas, .metric = &metric, .photon = y + SCALAR_PHOTON};
  camb_line_emission_t emission;
  if (!camb_line_emission_at(lines, eta, &emission) || !(emission.brightness < 0. && emission.radiation > 0.)) return 1;
  if (!(real_fabs(emission.normalization / band_mean - 1.) <= mean_tolerance)) {
    fprintf(stderr, "21 cm band mean %s mK, CAMB %s mK\n", REAL_TEXT(emission.normalization), REAL_TEXT(band_mean));
    return 1;
  }
  y[SCALAR_PHOTON + 2] = quadrupole;
  if (camb_line_scattering_rhs(&state, &mode, y, dy) || dy[offset] != 0. ||
      dy[offset + 2] != -quadrupole * emission.radiation / 4. || dy[state_size - 1] != 0.)
    return 1;

  /* Source extraction and time evolution share the same line monopole. */
  dy[offset + 2] = 0.;
  y[offset + 2] = quadrupole;
  y[offset + lmax + 1] = 1.;
  camb_time_sample_t sample = {.eta_mpc = eta, .visibility = visibility};
  real_t x = k * (history->background[history->count - 1].eta - eta);
  real_t electric =
      visibility * REAL_RATIO(15, 2) * (quadrupole / 10. + REAL_RATIO(3, 5)) / (x * x * emission.normalization);
  if (camb_line_scattering_output(&state, y, dy, &sample) ||
      real_fabs(sample.polarization_source / electric - 1.) > tolerance ||
      sample.line_scattering != visibility * quadrupole / 4.)
    return 1;
  state.no_photons = 1;
  if (!camb_line_scattering_rhs(&state, &mode, y, dy)) return 1;
  state.no_photons = 0;
  --state.state_size;
  return !camb_line_scattering_output(&state, y, dy, &sample) || !camb_line_scattering_rhs(&state, &mode, y, dy);
}

/** Compare Get21cm_dTs and Get21cm_source2 with the pinned CAMB library.
 * The driver is d(delta_Ts)/d eta at zero. Subtracting the derivative at
 * unity isolates the positive relaxation rate.
 * @param history Fiducial gas history with RECFAST spin temperatures.
 * @return Zero for agreement across the four gas states.
 */
static int spin_rates(const cmb_history_t* history) {
  enum { cases = 4, header_length = 128 };
  struct {
    real_t z, matter, electrons, spin, driver, rate, source;
  } reference[cases];
  char header[header_length], extra;
  FILE* file = fopen(CAMB_SPIN_INPUT, "r");
  if (!file) return 1;
  int invalid = !fgets(header, sizeof header, file) || !strstr(header, "driver_Mpc_inv rate_Mpc_inv");
  for (size_t i = 0; !invalid && i < cases; ++i)
    invalid = real_read(file, &reference[i].z) || real_read(file, &reference[i].matter) ||
              real_read(file, &reference[i].electrons) || real_read(file, &reference[i].spin) ||
              real_read(file, &reference[i].driver) || real_read(file, &reference[i].rate) ||
              real_read(file, &reference[i].source);
  invalid = invalid || fscanf(file, " %c", &extra) != EOF || ferror(file);
  fclose(file);
  if (invalid) return 1;
  const camb_21cm_perturbations_t delta = {.density = REAL_C(.05),
                                           .radiation_temperature = REAL_C(.005),
                                           .matter_temperature = REAL_C(.03),
                                           .electron_fraction = REAL_C(-.01),
                                           .velocity = REAL_C(-.02)};
  /* At z=50 collisional cooling cancels most of the radiative drive.
   * Compare the residual in inverse Mpc as it approaches zero. */
  const real_t spin_tolerance = REAL_C(1.e-7);
  const real_t tolerance = REAL_C(1.e-9), driver_floor = REAL_C(1.e-10);
  int failed = 0;
  for (size_t j = 0; j < sizeof reference / sizeof *reference; ++j) {
    real_t a = equation_scale_factor(reference[j].z);
    real_t eta = cmb_history_age_at(history, a);
    real_t computed_spin = camb_recfast_spin_at(history->recfast_opacity, a);
    real_t spin = reference[j].spin;
    if (!(real_fabs(computed_spin / spin - 1.) <= spin_tolerance)) {
      fprintf(stderr, "spin z=%s temperature=%s expected=%s\n", REAL_TEXT(reference[j].z), REAL_TEXT(computed_spin),
              REAL_TEXT(spin));
      failed = 1;
    }
    camb_gas_point_t gas;
    if (camb_gas_at(history, a, camb_window_expansion(history, eta).conformal_hubble, &gas)) return 1;
    gas.matter = reference[j].matter;
    gas.xe = reference[j].electrons;
    camb_spin_drive_t drive;
    real_t source;
    if (camb_21cm_spin_drive(&gas, spin, &delta, &drive) ||
        camb_21cm_spin_source(gas.matter, gas.radiation, spin, gas.density, gas.expansion, gas.xe, &delta, &source))
      return 1;
    real_t driver = drive.rate * drive.equilibrium;
    if (real_fabs(drive.rate / reference[j].rate - 1.) > tolerance ||
        real_fabs(driver - reference[j].driver) > driver_floor + tolerance * real_fabs(reference[j].driver) ||
        real_fabs(source / reference[j].source - 1.) > tolerance) {
      fprintf(stderr, "spin z=%s driver=%s rate=%s source=%s\n", REAL_TEXT(reference[j].z), REAL_TEXT(driver),
              REAL_TEXT(drive.rate), REAL_TEXT(source));
      failed = 1;
    }
  }
  return failed;
}

/** Compare a linear run requesting the emission epoch with one where only
 * nonlinear growth needs it. The outer transfer epochs have unit growth.
 * @param cosmology Reference gas and radiation model.
 * @param history Prepared thermal history with spin temperatures.
 * @param sampling One-band grid with a single brightness channel.
 * @return Zero for mode-dependent brightness growth and unchanged primary sources and raw transfers.
 */
static int growth_at_emission(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                              const camb_sampling_t* sampling) {
  enum { modes = 2, epochs = 3 };
  const real_t center = sampling->windows->support[0].field.selection.redshift;
  const real_t low = 20., high = 99., small_scale = 3., large_scale = 2.;
  const real_t z[epochs] = {low, center, high};
  const real_t ratios[epochs * modes] = {1., 1., large_scale, small_scale, 1., 1.};
  const real_t h = equation_reduced_hubble(cosmology->hubble);
  real_t k[modes] = {REAL_C(.002), REAL_C(.012)};
  const real_t kh[modes] = {k[0] / h, k[1] / h};
  camb_sampling_t grid = *sampling;
  grid.source_k = (camb_axis_t){.count = modes, .points = k};
  const real_t all[epochs] = {high, center, low}, outer[epochs - 1] = {high, low};
  camb_matter_transfer_t raw[epochs * modes], paired[(epochs - 1) * modes];
  const camb_transfer_output_t reference = {&grid.source_k, all, epochs, raw};
  const camb_transfer_output_t output = {&grid.source_k, outer, epochs - 1, paired};
  camb_external_nonlinear_t* ratio = camb_external_nonlinear_create(kh, modes, z, epochs, ratios);
  const camb_source_growth_t growth = {.external = ratio};
  camb_window_sources_t linear = {0}, nonlinear = {0};
  size_t count = modes * grid.time.count;
  camb_sampled_transfer_t* primary = malloc(2 * count * sizeof *primary);
  int failed = 1;
  if (!ratio || !primary || camb_window_sources_init(history, &grid, 0, &linear) ||
      camb_window_sources_init(history, &grid, 1, &nonlinear) || linear.channels != 1 || nonlinear.channels != 2 ||
      camb_scalar_window_sources(cosmology, history, &grid, NULL, 1, NULL, primary, &reference, &linear) ||
      camb_scalar_window_sources(cosmology, history, &grid, NULL, 1, &growth, primary + count, &output, &nonlinear))
    goto done;
  for (size_t i = 0; i < count; ++i) {
    const camb_sampled_transfer_t *a = primary + i, *b = a + count;
    if (a->temperature != b->temperature || a->electric != b->electric || a->phi != b->phi || b->phi != b->gr_phi)
      goto done;
  }
  for (size_t i = 0; i < modes; ++i) {
    if (!paired[i].has_21cm || !paired[modes + i].has_21cm || paired[i].line.monopole != raw[i].line.monopole ||
        paired[modes + i].line.monopole != raw[(epochs - 1) * modes + i].line.monopole)
      goto done;
    int signal = 0;
    for (size_t j = 0; j < linear.times; ++j) {
      size_t position = i * linear.times + j;
      real_t expected = linear.values[position] * ratios[modes + i];
      if (nonlinear.values[2 * position] != expected || nonlinear.values[2 * position + 1] != expected) goto done;
      signal |= expected != 0.;
    }
    if (!signal) goto done;
  }
  failed = 0;
done:
  camb_window_sources_release(&nonlinear);
  camb_window_sources_release(&linear);
  camb_external_nonlinear_free(ratio);
  free(primary);
  return failed;
}

/** Check the residual gas, interpolated emission and the time support.
 * @return Zero on agreement with the 21 cm RECFAST and hierarchy controls.
 */
static int emission_history(void) {
  enum { center = 39, lmax = 20, phase = 1200 };
  const real_t sigma_a = REAL_C(.001), optical_depth = REAL_C(.054), mass_ev = REAL_C(.06);
  const camb_redshift_window_t band = {.kind = CAMB_WINDOW_21CM, .selection = {center, sigma_a, 1.}};
  const camb_window_options_t options = {.items = &band,
                                         .count = 1,
                                         .line_terms = CAMB_21CM_REIONIZATION_POLARIZATION | CAMB_21CM_FRACTIONAL_POWER,
                                         .omit_remapping = 1};
  const camb_sampling_options_t sampling = {.accuracy = 1., .windows = &options};
  cmb_cosmology_t cosmology = camb_reference_cosmology(optical_depth, mass_ev);
  cosmology.do_21cm = 1;
  cosmology.line_terms = options.line_terms;
  cmb_history_t history = {0};
  camb_sampling_t grid = {0};
  camb_line_grid_t* lines = NULL;
  int failed = 1;
  if (camb_cmb_history_build_cpl(&cosmology, -1., 0., CMB_HISTORY_STANDARD_NODE_COUNT, CMB_HISTORY_MINIMUM_INITIAL_A,
                                 CMB_HISTORY_EARLY_PREFIX_COUNT, &history))
    goto done;
  real_t today = history.background[history.count - 1].eta;
  real_t eta = cmb_history_age_at(&history, equation_scale_factor(center));
  if (cmb_history_set_mode_range(&history, phase / today, 1.) ||
      camb_sampling_configure(&history, CAMB_SCALAR, lmax, phase, sampling, &grid))
    goto done;
  camb_line_epoch_t epoch;
  if (camb_line_history(&history, &eta, 1, 0, &epoch) ||
      !(epoch.line.brightness_millikelvin < 0. && epoch.line.optical_depth > 0.) ||
      !(epoch.gas.matter < epoch.line.spin_kelvin && epoch.line.spin_kelvin < epoch.gas.radiation))
    goto done;
  lines = camb_line_grid_create(&history, &grid);
  camb_line_emission_t emission;
  if (!lines || spin_rates(&history) || camb_line_emission_at(lines, grid.windows->support[0].start, &emission) ||
      camb_line_emission_at(lines, today, &emission) || scattering(&history, lines, eta, &epoch))
    goto done;
  if (growth_at_emission(&cosmology, &history, &grid)) {
    fprintf(stderr, "21 cm growth at the emission epoch is inconsistent with requested transfers\n");
    goto done;
  }
  failed = 0;
done:
  camb_line_grid_free(lines);
  camb_sampling_release(&grid);
  cmb_history_release(&history);
  return failed;
}

/** Compare exact linear forcing with its closed form at both ends of the stiffness range.
 * @return Zero for the thin, intermediate, and stiff limits and a radiative-only gas.
 */
static int spin_relaxation(void) {
  const real_t initial = REAL_C(.05), left = REAL_C(-.04), right = REAL_C(.02);
  const real_t depths[] = {REAL_C(1.e-10), REAL_C(.375), 1., 10., 5000.};
  const real_t tolerance = 64. * REAL_EPSILON;
  if (equation_linear_relaxation(initial, 0., left, right) != initial) return 1;
  for (size_t j = 0; j < sizeof depths / sizeof *depths; ++j) {
    real_t depth = depths[j];
    real_t exact = initial * real_exp(-depth) + left * equation_absorbed_fraction(depth) +
                   (right - left) * (1. - equation_absorbed_fraction(depth) / depth);
    if (real_fabs(equation_linear_relaxation(initial, depth, left, right) - exact) > tolerance) return 1;
  }
  /* With no collisions and Ts = Tgamma, spin relaxes to the incident photons. */
  camb_gas_point_t gas = {.matter = 35., .radiation = 100., .a = REAL_C(.025), .expansion = REAL_C(3.e-16)};
  camb_21cm_perturbations_t delta = {.radiation_temperature = right};
  camb_spin_drive_t drive;
  if (camb_21cm_spin_drive(&gas, gas.radiation, &delta, &drive) || !(drive.rate > 0.) ||
      real_fabs(drive.equilibrium - right) > tolerance)
    return 1;
  gas.xe = 2.;
  return !camb_21cm_spin_drive(&gas, gas.radiation, &delta, &drive);
}

/** Check the photon handoff, integration convergence, and independent evolution of spin.
 * @return Zero for converged gas modes and an unchanged baryon contrast when spin is passive.
 */
static int spin_evolution(void) {
  enum { early, late, repeat, epochs };
  const real_t redshifts[epochs] = {2200., 39., 39.};
  const camb_evolution_grid_t grid = {.axis = CAMB_TIME_REDSHIFT, .values = redshifts, .count = epochs};
  const real_t wave = REAL_C(.01), tolerance = REAL_C(2.e-5), refinement = REAL_C(.5);
  cmb_cosmology_t cosmology = camb_reference_cosmology(0., 0.);
  cosmology.evolve_delta_xe = cosmology.evolve_delta_ts = 1;
  cmb_history_t history = {0};
  camb_time_sample_t base[epochs], fine[epochs], passive[epochs];
  int failed = 1;
  if (camb_cmb_history_build_cpl(&cosmology, -1., 0., CMB_HISTORY_STANDARD_NODE_COUNT, CMB_HISTORY_MINIMUM_INITIAL_A,
                                 CMB_HISTORY_EARLY_PREFIX_COUNT, &history) ||
      cmb_history_set_mode_range(&history, wave, 1.) ||
      camb_scalar_evolution_samples(&cosmology, &history, wave, NULL, 1., &grid, base, NULL) ||
      camb_scalar_evolution_samples(&cosmology, &history, wave, NULL, refinement, &grid, fine, NULL))
    goto done;
  cosmology.evolve_delta_ts = 0;
  if (camb_scalar_evolution_samples(&cosmology, &history, wave, NULL, 1., &grid, passive, NULL)) goto done;
  real_t spin = base[late].delta_ts;
  failed = base[early].delta_ts != base[early].transfer.photon / 4. || base[early].delta_tm != base[early].delta_ts ||
           base[early].delta_xe == 0. || spin != base[repeat].delta_ts || !real_isfinite(spin) ||
           !(real_fabs(spin / fine[late].delta_ts - 1.) < tolerance) || passive[late].delta_ts != 0. ||
           !(real_fabs(base[late].transfer.baryon / passive[late].transfer.baryon - 1.) < tolerance);
  if (failed)
    fprintf(stderr, "spin perturbation at z=39, nominal %s, refined %s, initial %s, photon %s, passive %s\n",
            REAL_TEXT(spin), REAL_TEXT(fine[late].delta_ts), REAL_TEXT(base[early].delta_ts),
            REAL_TEXT(base[early].transfer.photon / 4.), REAL_TEXT(passive[late].delta_ts));
done:
  cmb_history_release(&history);
  return failed;
}

/** Integrate a constant-power quadrupole without the production Bessel
 * approximations or Romberg rule. Differentiate the elementary sine and
 * cosine form of j_2 twice and use composite Simpson quadrature in x.
 * @param lo Smallest radial phase.
 * @param hi Largest radial phase.
 * @param m Magnitude of the monopole transfer.
 * @param v Magnitude of the velocity-gradient transfer.
 * @return Integral of (m j_2 - v j_2'') squared against d(log x).
 */
static real_t quadrupole_integral(real_t lo, real_t hi, real_t m, real_t v) {
  enum { intervals = 256 };
  real_t sum = 0., step = (hi - lo) / intervals;
  for (int i = 0; i <= intervals; ++i) {
    real_t x = lo + i * step, x2 = x * x;
    real_t s = real_sin(x), c = real_cos(x);
    real_t j = ((3. - x2) * s - 3. * x * c) / (x * x2);
    real_t second = ((36. - 17. * x2 + x2 * x2) * s + (5. * x2 - 36.) * x * c) / (x * x2 * x2);
    real_t term = m * j - v * second;
    int weight = i == 0 || i == intervals ? 1 : i % 2 ? 4 : 2;
    sum += weight * term * term / x;
  }
  return step * sum / 3.;
}

/** Exercise the signed transfer convention, separate primordial solutions,
 * discrete order selection, attenuation and the exact zero signal.
 * @return Zero for a normalized quadrupole and unchanged selection under rescaling.
 */
static int sharp_spectrum(void) {
  real_t points[] = {REAL_C(.018), REAL_C(.021), REAL_C(.024), REAL_C(.03), REAL_C(.041)};
  enum { nodes = sizeof points / sizeof *points, orders = 2, quadrupole = 2 };
  const camb_axis_t axis = {.points = points, .count = nodes};
  const real_t m = 3., v = 2., amplitude = REAL_C(2.e-9), ratio = REAL_C(.25), tolerance = REAL_C(2.e-8);
  camb_line_shell_t shell = {.distance_mpc = 100., .transmission = REAL_C(.8), .accuracy = 1.};
  camb_matter_transfer_t row[nodes];
  transfer_power_t initial[nodes];
  camb_line_multipole_t output[nodes - 1];
  size_t count;
  for (size_t i = 0; i < nodes; ++i) {
    row[i] = (camb_matter_transfer_t){.has_21cm = 1, .line = {.monopole = -m, .velocity_gradient = v}};
    initial[i] = (transfer_power_t){.scalar = amplitude, .gr_scalar = ratio * amplitude};
  }
  if (camb_line_spectra(&shell, &axis, row, initial, output, &count) || count != orders ||
      output[0].ell != quadrupole || output[0].k != points[0] || output[1].ell != quadrupole + 1 ||
      output[1].k != points[3])
    return 1;
  real_t integral = quadrupole_integral(points[0] * shell.distance_mpc, points[nodes - 1] * shell.distance_mpc, m, v);
  real_t expected = 2. * quadrupole * (quadrupole + 1) * shell.transmission * shell.transmission * amplitude * integral;
  if (real_fabs(output[0].lqc / expected - 1.) > tolerance ||
      real_fabs(output[0].gr / (ratio * expected) - 1.) > tolerance)
    return 1;

  /* Removing attenuation scales power by exp(2 tau). A missing GR input
   * stays zero even when the LQC source is finite. */
  shell.transmission = 1.;
  for (size_t i = 0; i < nodes; ++i) initial[i].gr_scalar = 0.;
  expected = 2. * quadrupole * (quadrupole + 1) * amplitude * integral;
  if (camb_line_spectra(&shell, &axis, row, initial, output, &count) || count != orders ||
      real_fabs(output[0].lqc / expected - 1.) > tolerance || output[0].gr || output[1].gr)
    return 1;
  shell.transmission = 0.;
  if (camb_line_spectra(&shell, &axis, row, initial, output, &count) || count != orders || output[0].lqc ||
      output[1].lqc)
    return 1;
  shell.distance_mpc = 0.;
  return camb_line_spectra(&shell, &axis, row, initial, output, &count) || count;
}

/** Check column aliases and reject invalid grids, absent brightness transfers,
 * negative primordial power and nonphysical transmission.
 * @return Zero on the expected alias resolution and error paths.
 */
static int sharp_inputs(void) {
  real_t points[] = {REAL_C(.01), REAL_C(.03)};
  enum { nodes = sizeof points / sizeof *points };
  const camb_axis_t axis = {.points = points, .count = nodes};
  camb_line_shell_t shell = {.distance_mpc = 200., .transmission = 1., .accuracy = 1.};
  const camb_matter_transfer_t sample = {.photon = 1., .massless = 2., .massive = 3., .line = {-4., -5., -6.}};
  camb_matter_transfer_t rows[nodes] = {sample, sample};
  transfer_power_t initial[nodes] = {{0}};
  camb_line_multipole_t out[nodes - 1];
  size_t count = nodes;
  if (!camb_line_spectra(&shell, &axis, rows, initial, out, &count) || count) return 1;
  for (size_t i = 0; i < nodes; ++i) rows[i].has_21cm = 1;
  if (camb_transfer_field(&sample, CAMB_TRANSFER_PHOTON) != sample.photon ||
      camb_transfer_field(&sample, CAMB_TRANSFER_MASSLESS) != sample.massless ||
      camb_transfer_field(&sample, CAMB_TRANSFER_MASSIVE) != sample.massive ||
      camb_transfer_field(rows, CAMB_TRANSFER_PHOTON) != sample.line.monopole ||
      camb_transfer_field(rows, CAMB_TRANSFER_MASSLESS) != sample.line.velocity_gradient ||
      camb_transfer_field(rows, CAMB_TRANSFER_MASSIVE) != sample.line.matter_temperature)
    return 1;
  if (camb_line_spectra(&shell, &axis, rows, initial, out, &count) || count != 1 || out[0].gr || out[0].lqc) return 1;
  initial[1].scalar = -1.;
  if (!camb_line_spectra(&shell, &axis, rows, initial, out, &count) || count) return 1;
  initial[1].scalar = 0.;
  shell.transmission = 2.;
  if (!camb_line_spectra(&shell, &axis, rows, initial, out, &count) || count) return 1;
  shell.transmission = 1.;
  points[1] = points[0];
  return !camb_line_spectra(&shell, &axis, rows, initial, out, &count) || count;
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {TEST_CASE(incident_moments), TEST_CASE(emission_history), TEST_CASE(spin_relaxation),
                               TEST_CASE(spin_evolution),   TEST_CASE(sharp_spectrum),   TEST_CASE(sharp_inputs)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
