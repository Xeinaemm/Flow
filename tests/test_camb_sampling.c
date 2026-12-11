/* CAMB: linear variant of camb.ini, l_max_scalar=300,
 * k_eta_max_scalar=800 (effective 1200), all three accuracy boosts=1.
 * Transfer peaks and spectra are direct ClTransferData and Set*Cls
 * exports. The independent BJL vectors call the upstream radial routine. */
#include <camb/camb_angular_transfer.h>
#include <camb/camb_bessel.h>
#include <camb/camb_curved_projection.h>
#include <camb/camb_lensing.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <helpers/test_camb_reference.h>
#include <helpers/test_cases.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const cmb_cosmology_t reference_model = {.recfast = &camb_reference_recfast,
                                                .hubble = REAL_C(67.4),
                                                .omega_b = REAL_C(.0224),
                                                .omega_c = REAL_C(.12),
                                                .tau = REAL_C(.054),
                                                .sum_mnu = REAL_C(.06),
                                                .neff = REAL_C(3.046),
                                                .helium_y = REAL_C(.245),
                                                .temperature = REAL_C(2.7255),
                                                .accuracy = 1.};
enum {
  input_max = 300,
  output_max = 150,
  requested_phase = 800,
  effective_phase = 1200,
  expected_multipoles = 45,
  expected_sources = 130,
  expected_wavenumbers = 921,
  expected_times = 428,
  expected_bessel_samples = 414,
  expected_spectra = 17,
  header_capacity = 160,
  workers = 3
};

static int compare(real_t value, real_t target, real_t scale, real_t tolerance, int ell, const char* label) {
  real_t error = real_fabs(value - target) / scale;
  if (error <= tolerance) return 0;
  fprintf(stderr, "%s ell=%d actual=%s expected=%s normalized error=%s\n", label, ell, REAL_TEXT(value),
          REAL_TEXT(target), REAL_TEXT(error));
  return 1;
}

static int bessel_reference(void) {
  const real_t absolute_tolerance = REAL_C(5.e-13);
  FILE* file = fopen(CAMB_BJL_INPUT, "r");
  char header[header_capacity];
  int rc = 1;
  if (!file) return 1;
  if (!fgets(header, sizeof header, file) || !strstr(header, "ell x j_ell")) goto done;
  for (size_t i = 0; i < expected_bessel_samples; ++i) {
    int ell;
    real_t x, reference;
    if (fscanf(file, "%d", &ell) != 1 || real_read(file, &x) || real_read(file, &reference)) goto done;
    /* CAMB's upward binary64 recurrence loses precision at j_6(1).
     * Bound the discrepancy against that export and independently require
     * the 1/13!! alternating series value at working precision. */
    if (ell == 6 && x == 1.) {
      const real_t series_value = REAL_C(7.15693631008708557111663403500801402325593e-6);
      const real_t recurrence_error = REAL_C(6.30e-13);
      if (compare(camb_bessel_j(ell, x), series_value, series_value, 8. * REAL_EPSILON, ell, "regular expansion") ||
          compare(camb_bessel_j(ell, x), reference, 1., recurrence_error, ell, "BJL recurrence"))
        goto done;
      reference = series_value;
    }
    if (compare(camb_bessel_j(ell, x), reference, 1., absolute_tolerance, ell, "BJL") ||
        compare(camb_bessel_j(ell, -x), ell % 2 ? -reference : reference, 1., absolute_tolerance, ell, "parity"))
      goto done;
  }
  char trailing;
  rc = fscanf(file, " %c", &trailing) != EOF || ferror(file) || !real_isnan(camb_bessel_j(-1, 1.)) ||
       !real_isnan(camb_bessel_j(0, NAN)) || camb_bessel_j(0, 0.) != 1. || camb_bessel_j(1, 0.) != 0.;
done:
  fclose(file);
  return rc;
}

static int prepare(cmb_history_t* history, camb_sampling_t* grid) {
  const size_t count = CMB_HISTORY_STANDARD_NODE_COUNT;
  const size_t prefix = CMB_HISTORY_EARLY_PREFIX_COUNT;
  const real_t initial = CMB_HISTORY_MINIMUM_INITIAL_A;
  if (cmb_history_build_early(&reference_model, count, initial, prefix, history)) return 1;
  history->radiation = CAMB_RADIATION_CMB;
  real_t today = history->background[history->count - 1].eta;
  real_t accuracy = reference_model.accuracy;
  if (cmb_history_set_mode_range(history, effective_phase / today, accuracy) ||
      camb_scalar_sampling(history, input_max, requested_phase, accuracy, grid))
    return 1;
  if (grid->source_k.count != expected_sources || grid->integration_k.count != expected_wavenumbers ||
      grid->ell_count != expected_multipoles || grid->time.count != expected_times ||
      grid->maximum_phase != effective_phase) {
    fprintf(stderr, "Unexpected sampling: source=%zu modes=%zu orders=%zu times=%zu phase=%s\n", grid->source_k.count,
            grid->integration_k.count, grid->ell_count, grid->time.count, REAL_TEXT(grid->maximum_phase));
    return 1;
  }
  return 0;
}

/** Check all points and integration weights against the independent CAMB axes.
 * @return Zero for matching dimensions, coordinates and quadrature widths.
 */
static int reference_axes(void) {
  cmb_history_t history = {0};
  camb_sampling_t grid = {0};
  FILE* file = fopen(CAMB_SAMPLING_AXES_INPUT, "r");
  char header[header_capacity];
  int rc = 1;
  if (!file || !fgets(header, sizeof header, file) || !strstr(header, "axis index value") || prepare(&history, &grid))
    goto done;

  const struct {
    const char* name;
    size_t count;
    const real_t* data;
  } axes[] = {{"modes", grid.integration_k.count, grid.integration_k.points},
              {"weights", grid.integration_k.count, grid.integration_k.widths},
              {"time", grid.time.count, grid.time.points},
              {"source", grid.source_k.count, grid.source_k.points}};
  const real_t coordinate_tolerance = REAL_C(2.e-8);
  for (size_t j = 0; j < sizeof axes / sizeof *axes; ++j) {
    for (size_t i = 0; i < axes[j].count; ++i) {
      size_t index;
      char name[16];
      real_t reference;
      if (fscanf(file, "%15s %zu", name, &index) != 2 || strcmp(name, axes[j].name) || index != i ||
          real_read(file, &reference) || !(reference > 0.) ||
          compare(axes[j].data[i], reference, reference, coordinate_tolerance, (int)i, name))
        goto done;
    }
  }
  char trailing;
  rc = fscanf(file, " %c", &trailing) != EOF || ferror(file);
done:
  if (file) fclose(file);
  camb_sampling_release(&grid);
  cmb_history_release(&history);
  return rc;
}

static int compare_transfers(FILE* file, const camb_sampling_t* grid, const camb_sampled_transfer_t* transfer) {
  const real_t k_tolerance = REAL_C(2.e-8), peak_tolerance = REAL_C(3.e-5);
  char header[header_capacity];
  if (!fgets(header, sizeof header, file) || !strstr(header, "ell k_T T k_E E k_phi phi")) return 1;
  const camb_axis_t* axis = &grid->integration_k;
  enum { temperature, electric, phi, fields };
  for (size_t j = 0; j < grid->ell_count; ++j) {
    int ell;
    if (fscanf(file, "%d", &ell) != 1 || grid->ell[j] != ell) return 1;
    for (int field = 0; field < fields; ++field) {
      real_t k, ref;
      if (real_read(file, &k) || real_read(file, &ref)) return 1;
      size_t i = 0;
      while (i + 1 < axis->count && real_fabs(k - axis->points[i + 1]) < real_fabs(k - axis->points[i])) ++i;
      const camb_sampled_transfer_t* v = transfer + i * grid->ell_count + j;
      real_t actual = field == temperature ? v->temperature : field == electric ? v->electric : v->phi;
      if (compare(axis->points[i], k, k, k_tolerance, ell, "k") ||
          compare(actual, ref, real_fabs(ref), peak_tolerance, ell, "transfer") || v->gr_phi != v->phi)
        return 1;
    }
  }
  return 0;
}

static int compare_spectra(FILE* file, const angular_result_t* spectra, const camb_lensing_power_t* lensing,
                           const cmb_point_t* remapped) {
  const real_t tolerance = REAL_C(6.e-5);
  char header[header_capacity];
  if (!fgets(header, sizeof header, file) || !strstr(header, "ell TT EE TE PP PT PE lensed_TT")) return 1;
  enum { tt, ee, te, pp, pt, pe, ltt, lee, lbb, lte, fields };
  for (int j = 0; j < expected_spectra; ++j) {
    int ell;
    real_t ref[fields];
    if (fscanf(file, "%d", &ell) != 1 || ell < 2 || ell > output_max) return 1;
    for (int a = 0; a < fields; ++a)
      if (real_read(file, &ref[a])) return 1;
    const angular_result_t* r = spectra + ell - 2;
    const camb_lensing_power_t* p = lensing + ell - 2;
    const cmb_point_t* l = remapped + ell;
    real_t d = equation_cl_to_dl(ell), lens = equation_lens_potential_weight(ell);
    real_t cross = real_sqrt(lens * d);
    real_t microkelvin = equation_cmb_microkelvin(reference_model.temperature);
    real_t scale = d / (microkelvin * microkelvin);
    real_t actual[fields] = {d * r->lqc_cl.tt,
                             d * r->lqc_cl.ee,
                             d * r->lqc_cl.te,
                             lens * p->lqc_phi_phi,
                             cross * p->cross.lqc_phi_t,
                             cross * p->cross.lqc_phi_e,
                             scale * l->tt,
                             scale * l->ee,
                             scale * l->bb,
                             scale * l->te};
    real_t norm[fields] = {ref[tt],
                           ref[ee],
                           real_sqrt(ref[tt] * ref[ee]),
                           ref[pp],
                           real_sqrt(ref[pp] * ref[tt]),
                           real_sqrt(ref[pp] * ref[ee]),
                           ref[ltt],
                           ref[lee],
                           real_fabs(ref[lbb]),
                           real_sqrt(ref[ltt] * ref[lee])};
    const char* names[] = {"TT", "EE", "TE", "PP", "PT", "PE", "lensed TT", "lensed EE", "lensed BB", "lensed TE"};
    for (int a = 0; a < fields; ++a)
      if (compare(actual[a], ref[a], norm[a], tolerance, ell, names[a])) return 1;
    if (r->ell != ell || !real_isnan(r->grid_change) || !real_isnan(p->grid_change)) return 1;
  }
  char trailing;
  return fscanf(file, " %c", &trailing) != EOF || ferror(file);
}

static int scalar_reference(void) {
  const real_t scalar_pivot = REAL_C(.05), amplitude = REAL_C(2.1e-9), tilt = REAL_C(.965);
  cmb_history_t history = {0};
  camb_sampling_t grid = {0};
  angular_result_t spectra[input_max - 1];
  camb_lensing_power_t lens[input_max - 1];
  cmb_point_t lqc[output_max + 1], gr[output_max + 1];
  transfer_power_t power[expected_wavenumbers];
  camb_sampled_transfer_t *sources = NULL, *transfers = NULL;
  FILE* file = fopen(CAMB_SAMPLING_INPUT, "r");
  int rc = 1;
  if (!file || prepare(&history, &grid)) goto done;
  sources = malloc(grid.source_k.count * grid.time.count * sizeof *sources);
  transfers = malloc(grid.integration_k.count * grid.ell_count * sizeof *transfers);
  for (size_t i = 0; i < grid.integration_k.count; ++i) {
    real_t p = amplitude * real_pow(grid.integration_k.points[i] / scalar_pivot, tilt - 1.);
    power[i] = (transfer_power_t){.scalar = p, .gr_scalar = p};
  }
  if (!sources || !transfers || camb_scalar_source_table(&reference_model, &history, &grid, NULL, workers, sources) ||
      camb_sampled_transfers(&grid, sources, workers, transfers) || compare_transfers(file, &grid, transfers) ||
      camb_sampled_spectra(&grid, transfers, power, reference_model.temperature, spectra, lens) ||
      camb_scalar_remap(&reference_model, spectra, lens, input_max, output_max, 0, 1., lqc, gr,
                        (camb_scalar_run_t){.sampled_lensing = 1}) ||
      memcmp(lqc, gr, sizeof lqc) || compare_spectra(file, spectra, lens, lqc))
    goto done;
  /* Reusing the same transfers with an independent primordial model must
   * change every primary and potential channel before remapping. */
  const real_t ratio = 2., ratio_tolerance = REAL_C(2.e-12);
  for (size_t i = 0; i < grid.integration_k.count; ++i) power[i].gr_scalar *= ratio;
  if (camb_sampled_spectra(&grid, transfers, power, reference_model.temperature, spectra, lens)) goto done;
  for (size_t j = 0; j < grid.ell_count; ++j) {
    int ell = grid.ell[j];
    const angular_result_t* r = spectra + ell - 2;
    const camb_lensing_power_t* p = lens + ell - 2;
    if (compare(r->gr_dl.tt, ratio * r->lqc_dl.tt, r->lqc_dl.tt, ratio_tolerance, ell, "paired TT") ||
        compare(p->gr_phi_phi, ratio * p->lqc_phi_phi, p->lqc_phi_phi, ratio_tolerance, ell, "paired PP"))
      goto done;
  }
  /* Exercise two full blocks and a final single order. Spline fitting
   * must see the complete band, including intervals crossing both seams. */
  const size_t block_size = expected_multipoles / 2;
  angular_result_t* streamed = malloc(sizeof spectra);
  camb_lensing_power_t* potential = malloc(sizeof lens);
  int failed = !streamed || !potential ||
               camb_project_sampled_spectra(&grid, sources, power, reference_model.temperature, workers, block_size,
                                            streamed, potential);
  for (size_t j = 0; !failed && j < input_max - 1; ++j) {
    const angular_result_t *a = streamed + j, *b = spectra + j;
    failed = a->ell != b->ell || memcmp(&a->gr_cl, &b->gr_cl, sizeof a->gr_cl) ||
             memcmp(&a->lqc_cl, &b->lqc_cl, sizeof a->lqc_cl) || memcmp(&a->gr_dl, &b->gr_dl, sizeof a->gr_dl) ||
             memcmp(&a->lqc_dl, &b->lqc_dl, sizeof a->lqc_dl) || potential[j].gr_phi_phi != lens[j].gr_phi_phi ||
             potential[j].lqc_phi_phi != lens[j].lqc_phi_phi ||
             memcmp(&potential[j].cross, &lens[j].cross, sizeof lens[j].cross);
  }
  free(streamed);
  free(potential);
  if (failed) goto done;
  power[0].scalar = NAN;
  rc = !camb_sampled_spectra(&grid, transfers, power, reference_model.temperature, spectra, lens);
done:
  if (file) fclose(file);
  free(sources);
  free(transfers);
  camb_sampling_release(&grid);
  cmb_history_release(&history);
  return rc;
}

static int bispectrum_grid(void) {
  /* ClTransferData%q in the pinned CAMB bispectrum run. */
  const int report = 50;
  cmb_history_t history = {0};
  camb_sampling_t ordinary = {0}, dense = {0};
  camb_sampling_options_t options = {.accuracy = 1., .lensing_method = CAMB_LENS_FLAT_SKY, .bispectrum = 1};
  int failed = prepare(&history, &ordinary) ||
               camb_sampling_configure(&history, CAMB_SCALAR, input_max, effective_phase, options, &dense) ||
               !camb_sampling_has_lensing(&dense) || dense.integration_k.count != ordinary.integration_k.count ||
               dense.source_k.count != ordinary.source_k.count || dense.ell_count != input_max - 1 ||
               dense.time.count != ordinary.time.count || dense.bessel.count != ordinary.bessel.count ||
               camb_sampling_lensed_endpoint(&dense) != report ||
               camb_sampling_lensed_limit(input_max, options) != report;
  if (!failed)
    failed = memcmp(ordinary.integration_k.points, dense.integration_k.points,
                    dense.integration_k.count * sizeof *dense.integration_k.points) != 0;
  camb_sampling_release(&dense);
  /* GetBispectrum without DoLensing retains the dense grid but ends each
   * temperature and polarization source at the primary phase limit. */
  const real_t primary_cutoff = 500.;
  const real_t primordial_phase = 3060.;
  options.primordial = 1;
  const int primary_limit = 12;
  options.primary_only = 1;
  if (!failed)
    failed = camb_sampling_configure(&history, CAMB_SCALAR, primary_limit, effective_phase, options, &dense) ||
             camb_sampling_has_lensing(&dense) || dense.source_cutoff != primary_cutoff || dense.limber_phi_lmin ||
             dense.maximum_phase != primordial_phase || dense.integration_k.count <= ordinary.integration_k.count ||
             dense.time.count != ordinary.time.count || dense.ell_count != primary_limit - 1 ||
             !camb_source_grid_valid(&dense);
  dense.source_cutoff = NAN;
  if (camb_source_grid_valid(&dense)) failed = 1;
  camb_sampling_release(&dense);
  options.primary_only = 0;
  /* Check the high-q support at maximum accuracy. */
  const int large_limit = 3000;
  const real_t large_phase = CAMB_GRID_MAXIMUM_PHASE;
  options.accuracy = CAMB_MAX_BOOST;
  if (!failed)
    failed = camb_sampling_configure(&history, CAMB_SCALAR, large_limit, large_phase, options, &dense) ||
             dense.integration_k.count <= ordinary.integration_k.count ||
             dense.integration_k.count > CAMB_BISPECTRUM_MAX_NODES || dense.ell_count != large_limit - 1;
  camb_sampling_release(&dense);
  camb_sampling_release(&ordinary);
  cmb_history_release(&history);
  return failed;
}

/** Compare every radial mode, including all closed harmonics, with CAMB's matter grid.
 * @param profile Reference profile in the exported sampling table.
 * @param axis Physical wavenumbers in increasing order.
 * @param curvature Spatial curvature in inverse Mpc squared.
 * @return Zero for equal counts and agreement of all coordinates.
 */
static int matter_axis(const char* profile, const camb_axis_t* axis, real_t curvature) {
  const real_t tolerance = REAL_C(2.e-9);
  char header[header_capacity], name[24];
  FILE* file = fopen(CAMB_SAMPLING_MATTER_INPUT, "r");
  int failed = 1;
  size_t used = 0;
  if (!file || !fgets(header, sizeof header, file) || !strstr(header, "profile index q") || !camb_axis_valid(axis, 0))
    goto done;
  while (fscanf(file, "%23s", name) == 1) {
    size_t index;
    real_t reference, harmonic;
    if (fscanf(file, "%zu", &index) != 1 || real_read(file, &reference) || !(reference > 0.)) goto done;
    if (strcmp(name, profile)) continue;
    if (index != used || used >= axis->count) goto done;
    real_t q = equation_cmb_radial_mode(axis->points[used], curvature, 0, &harmonic);
    if (compare(q, reference, reference, tolerance, (int)index, name)) goto done;
    ++used;
  }
  failed = !feof(file) || ferror(file) || used != axis->count;
done:
  if (file) fclose(file);
  if (failed) fprintf(stderr, "%s matched %zu of %zu matter modes\n", profile, used, axis->count);
  return failed;
}

static int nonlinear_grid(void) {
  enum { last = 3000, phase = 18000 };
  const real_t target = 10.;
  cmb_cosmology_t model = reference_model;
  model.accuracy = 2.;
  cmb_history_t history = {0};
  camb_sampling_t grid = {0};
  camb_axis_t modes = {0};
  int rc = 1;
  real_t limit = target * CAMB_NONLINEAR_K_OVERSHOOT;
  if (cmb_history_build_early(&model, CMB_HISTORY_STANDARD_NODE_COUNT, CMB_HISTORY_MINIMUM_INITIAL_A,
                              CMB_HISTORY_EARLY_PREFIX_COUNT, &history) ||
      cmb_history_set_mode_range(&history, limit, model.accuracy) ||
      camb_scalar_sampling(&history, last, phase, model.accuracy, &grid) || matter_axis("source", &grid.source_k, 0.) ||
      camb_matter_sampling(&history, &grid.source_k, target, model.accuracy, 0, &modes) ||
      matter_axis("joint", &modes, 0.) || modes.count <= grid.source_k.count ||
      memcmp(modes.points, grid.source_k.points, grid.source_k.count * sizeof(real_t)))
    goto done;
  rc = 0;
done:
  camb_axis_release(&modes);
  camb_sampling_release(&grid);
  cmb_history_release(&history);
  return rc;
}

/** Check the actual projected orders and integration count for a named CAMB profile.
 * @param profile Name of the angular configuration.
 * @param grid Constructed scalar sampling.
 * @return Zero when the axes and nonzero lensed endpoint agree.
 */
static int angular_axis(const char* profile, const camb_sampling_t* grid) {
  FILE* file = fopen(CAMB_SAMPLING_ANGULAR_INPUT, "r");
  char header[header_capacity], name[24];
  int failed = 1;
  size_t used = 0;
  const int endpoint = camb_sampling_lensed_endpoint(grid);
  if (!file || !fgets(header, sizeof header, file) || !strstr(header, "profile index ell modes lensed_max")) goto done;
  while (fscanf(file, "%23s", name) == 1) {
    size_t index, modes;
    int order, last;
    if (fscanf(file, "%zu %d %zu %d", &index, &order, &modes, &last) != 4) goto done;
    if (strcmp(name, profile)) continue;
    if (index != used || index >= grid->ell_count || grid->ell[index] != order || grid->integration_k.count != modes ||
        last != endpoint)
      goto done;
    ++used;
  }
  failed = !feof(file) || ferror(file) || used != grid->ell_count;
done:
  if (file) fclose(file);
  if (failed)
    fprintf(stderr, "%s matched %zu of %zu orders, %zu integration modes, lensed through %d\n", profile, used,
            grid->ell_count, grid->integration_k.count, endpoint);
  return failed;
}

static int angular_sampling(void) {
  const struct {
    const char* profile;
    camb_sampling_options_t options;
  } cases[] = {{"fine", {.accuracy = 1., .sample_boost = 3.}},
               {"direct", {.accuracy = 1., .omit_cl_template = 1}},
               {"fast", {.accuracy = 1., .fast_reionization = 1, .fast_polarization = 1}},
               {"mixed", {.accuracy = 1., .tensor_phase = 500.}}};
  cmb_history_t history = {0};
  camb_sampling_t baseline = {0}, grid = {0};
  int failed = 1;
  if (prepare(&history, &baseline)) goto done;
  for (size_t j = 0; j < sizeof cases / sizeof *cases; ++j) {
    if (camb_sampling_configure(&history, CAMB_SCALAR, input_max, requested_phase, cases[j].options, &grid) ||
        angular_axis(cases[j].profile, &grid))
      goto done;
    if (cases[j].options.tensor_phase) {
      if (grid.maximum_phase != requested_phase) goto done;
    } else if (grid.time.count != baseline.time.count ||
               (cases[j].options.fast_reionization ? grid.source_k.count >= baseline.source_k.count
                                                   : grid.source_k.count != baseline.source_k.count))
      goto done;
    camb_sampling_release(&grid);
  }
  const camb_sampling_options_t dense = {.accuracy = 1., .sample_boost = CAMB_GRID_FULL_ELL_BOOST};
  if (camb_sampling_configure(&history, CAMB_SCALAR, input_max, requested_phase, dense, &grid) ||
      grid.ell_count != input_max - 1 || grid.integration_k.count != baseline.integration_k.count ||
      grid.time.count != baseline.time.count || grid.source_k.count != baseline.source_k.count)
    goto done;
  for (size_t i = 0; i < grid.ell_count; ++i)
    if (grid.ell[i] != (int)i + 2) goto done;
  camb_sampling_release(&grid);
  failed = !camb_sampling_configure(&history, CAMB_SCALAR, input_max, requested_phase,
                                    (camb_sampling_options_t){.accuracy = 1., .sample_boost = NAN}, &grid);
done:
  camb_sampling_release(&grid);
  camb_sampling_release(&baseline);
  cmb_history_release(&history);
  return failed;
}

/* With a short band the flat-sky endpoint is the last actual node below
 * the convolution boundary. It has no curved-sky interpolation floor. */
static int lensing_endpoint(void) {
  enum { short_limit = 300, short_end = 50, wide_limit = 800, wide_end = 550, sparse_end = 480 };
  camb_sampling_options_t options = {.accuracy = 1., .lensing_method = CAMB_LENS_FLAT_SKY};
  if (camb_sampling_lensed_limit(short_limit, options) != short_end ||
      camb_sampling_lensed_limit(wide_limit, options) != wide_end ||
      camb_sampling_lensed_limit(CAMB_LENS_ALTERNATE_MARGIN + 1, options))
    return 1;
  int orders[] = {2, 20, sparse_end, 580, 600, wide_limit};
  camb_sampling_t grid = {.ell = orders,
                          .ell_count = sizeof orders / sizeof *orders,
                          .lmax = wide_limit,
                          .mode = CAMB_SCALAR,
                          .lensing_method = CAMB_LENS_FLAT_SKY};
  if (camb_sampling_lensed_endpoint(&grid) != sparse_end) return 1;
  grid.lensing_method = CAMB_LENS_CURVED_SKY;
  if (camb_sampling_lensed_endpoint(&grid) != wide_limit - CAMB_LENS_MARGIN) return 1;
  options.lensing_method = grid.lensing_method = (camb_lensing_method_t)99;
  if (camb_sampling_lensed_limit(short_limit, options) || camb_sampling_lensed_endpoint(&grid)) return 1;
  grid.lensing_method = CAMB_LENS_DEFAULT;
  orders[2] = orders[1];
  return camb_sampling_lensed_endpoint(&grid) != 0;
}

/* Last CTransScal nodes, q counts and nonzero SetLensedScalCls limits
 * measured with CAMB at the upper end of its extrapolation table. */
static int damping_tail(void) {
  const struct {
    const char* profile;
    int limit, phase;
  } reference[] = {{"damping", 5500, 13500}, {"extended", 8000, 20000}};
  const camb_sampling_options_t options = {.accuracy = 1.};
  cmb_history_t history = {0};
  camb_sampling_t baseline = {0}, grid = {0};
  int failed = 1;
  if (prepare(&history, &baseline) || camb_sampling_lensed_limit(input_max, options) != output_max ||
      camb_sampling_lensed_limit(CAMB_LENS_CONVOLUTION_MARGIN, options) ||
      camb_sampling_lensed_limit(ANGULAR_GRID_MAX_ELL + 1, options))
    goto done;
  for (size_t j = 0; j < sizeof reference / sizeof *reference; ++j) {
    int limit = reference[j].limit;
    if (camb_sampling_configure(&history, CAMB_SCALAR, limit, reference[j].phase, options, &grid) ||
        angular_axis(reference[j].profile, &grid) ||
        camb_sampling_lensed_limit(limit, options) != camb_sampling_lensed_endpoint(&grid))
      goto done;
    camb_sampling_release(&grid);
  }
  failed = 0;
done:
  camb_sampling_release(&grid);
  camb_sampling_release(&baseline);
  cmb_history_release(&history);
  return failed;
}

static int transfer_grid(void) {
  const struct {
    const char* profile;
    int high_precision, nonadiabatic;
    unsigned per_log;
  } reference[] = {{"standard", 0, 0, 0}, {"precision", 1, 0, 0}, {"entropy", 0, 1, 0}, {"log", 1, 0, 8}};
  const real_t maximum = equation_reduced_hubble(reference_model.hubble);
  cmb_history_t history = {0};
  camb_sampling_t baseline = {0};
  camb_axis_t modes = {0};
  int failed = 1;
  if (prepare(&history, &baseline)) goto done;
  for (size_t i = 0; i < sizeof reference / sizeof *reference; ++i) {
    real_t limit = equation_transfer_thermal_limit(maximum, reference[i].per_log);
    history.nonadiabatic_transfer = reference[i].nonadiabatic;
    if (cmb_history_set_mode_range(&history, limit, 1.) ||
        camb_transfer_sampling(&history, NULL, maximum, 1., reference[i].high_precision, reference[i].per_log,
                               &modes) ||
        matter_axis(reference[i].profile, &modes, 0.))
      goto done;
    camb_axis_release(&modes);
  }
  failed = !camb_transfer_sampling(&history, NULL, maximum, 1., 1, ANGULAR_GRID_MAX_NODES, &modes);
done:
  camb_axis_release(&modes);
  camb_sampling_release(&baseline);
  cmb_history_release(&history);
  return failed;
}

static int curved_transfer_grid(void) {
  const struct {
    const char* profile;
    real_t omk;
    unsigned per_log;
  } reference[] = {{"open_log", REAL_C(.04), 6},
                   {"closed_log", -REAL_C(.04), 6},
                   {"open", REAL_C(.04), 0},
                   {"closed", -REAL_C(.04), 0}};
  const real_t maximum = REAL_C(.3) * equation_reduced_hubble(reference_model.hubble);
  const size_t count = CMB_HISTORY_STANDARD_NODE_COUNT;
  const size_t prefix = CMB_HISTORY_EARLY_PREFIX_COUNT;
  const real_t initial = CMB_HISTORY_MINIMUM_INITIAL_A;
  cmb_cosmology_t model = reference_model;
  model.tau = 0.;
  model.fast_polarization = 1;
  for (size_t j = 0; j < sizeof reference / sizeof *reference; ++j) {
    cmb_history_t history = {0};
    camb_axis_t modes = {0};
    unsigned density = reference[j].per_log;
    real_t limit = equation_transfer_thermal_limit(maximum, density);
    int failed = camb_cmb_history_build_curved_early(&model, reference[j].omk, -1., 0., count, initial, prefix, NULL,
                                                     &history) ||
                 cmb_history_set_mode_range(&history, limit, model.accuracy) ||
                 camb_transfer_sampling(&history, NULL, maximum, model.accuracy, 1, density, &modes);
    if (!failed) failed = matter_axis(reference[j].profile, &modes, history.spatial_curvature);
    camb_axis_release(&modes);
    cmb_history_release(&history);
    if (failed) return 1;
  }
  return 0;
}

/* For the lowest closed harmonic (nu=3, ell=2), Phi = sqrt(40)/15
 * times sin^2(chi). With a source sin^2(chi) cos^2(chi) the integral
 * from the observer to chi=pi/2 is R sqrt(40)/15 times pi/32.
 * Exercise both integration directions and the join of two time regions. */
static int closed_radial_integral(void) {
  enum { intervals = 1024, times = intervals + 1, modes = 3, orders = 3 };
  const real_t radius = 128., initial_time = radius / 8., step = radius * MATH_HALF_PI / intervals;
  const real_t amplitude = real_sqrt(40.) / 15., expected = radius * amplitude * MATH_PI / 32.;
  const real_t e_scale = -2., phi_scale = 3., gr_scale = -REAL_C(.5);
  const real_t tolerance = REAL_C(2e-8);
  real_t eta[times], widths[times], q[modes], dq[modes];
  int ell[orders] = {2, 3, 4};
  camb_sampled_transfer_t source[modes * times], result[modes * orders];
  camb_sampling_t grid = {.time = {.points = eta, .widths = widths, .count = times},
                          .source_k = {.points = q, .count = modes},
                          .integration_k = {.points = q, .widths = dq, .count = modes},
                          .spatial_curvature = 1. / (radius * radius),
                          .time_region_count = 2,
                          .time_region_end = {intervals / 2, intervals},
                          .ell = ell,
                          .ell_count = orders,
                          .lmax = ell[orders - 1],
                          .limber_phi_lmin = equation_cmb_limber_start(1.),
                          .accuracy = 1.,
                          .mode = CAMB_SCALAR};
  for (size_t t = 0; t < times; ++t) {
    eta[t] = initial_time + t * step;
    widths[t] = !t || t == intervals ? step / 2. : step;
    real_t chi = (intervals - t) * step / radius;
    real_t window = real_sin(2. * chi) / 2.;
    real_t signal = window * window;
    for (size_t i = 0; i < modes; ++i)
      source[i * times + t] = (camb_sampled_transfer_t){
          .temperature = signal, .electric = e_scale * signal, .phi = phi_scale * signal, .gr_phi = gr_scale * signal};
  }
  grid.transverse_distance = equation_transverse_distance(grid.spatial_curvature, eta[intervals]);
  for (size_t i = 0; i < modes; ++i) {
    q[i] = (CAMB_FIRST_CLOSED_MODE + i) / radius;
    dq[i] = 1. / radius;
  }
  if (camb_sampled_transfers(&grid, source, workers, result)) return 1;
  for (size_t i = 0; i < modes; ++i)
    for (size_t j = i + 1; j < orders; ++j) {
      const camb_sampled_transfer_t* absent = &result[i * orders + j];
      if (absent->temperature || absent->electric || absent->phi || absent->gr_phi) return 1;
    }
  const camb_sampled_transfer_t* lowest = &result[0];
  return compare(lowest->temperature, expected, expected, tolerance, ell[0], "closed T") ||
         compare(lowest->electric / e_scale, expected, expected, tolerance, ell[0], "closed E") ||
         compare(lowest->phi / phi_scale, expected, expected, tolerance, ell[0], "closed phi") ||
         compare(lowest->gr_phi / gr_scale, expected, expected, tolerance, ell[0], "closed GR phi");
}

/* At ell=2 and nu=3 the closed Limber source is at asin(5/6) and
 * the curvature factor in the measure is sqrt(5)/3. A linear source
 * is interpolated exactly. The open case changes both functions. */
static int curved_limber(void) {
  enum { times = 7, last = times - 1 };
  const real_t radius = 100., q = 3. / radius, tolerance = REAL_C(1e-30);
  const real_t offset = 2., slope = -REAL_C(.5);
  real_t eta[times] = {10., 30., 50., 70., 90., 110., 130.};
  int ell = 2;
  camb_sampled_transfer_t source[times] = {0}, second[times] = {0}, out;
  camb_sampling_t grid = {.time = {.points = eta, .count = times},
                          .time_region_count = 1,
                          .time_region_end = {last},
                          .ell = &ell,
                          .ell_count = 1,
                          .limber_phi_lmin = ell,
                          .accuracy = 1.,
                          .mode = CAMB_SCALAR};
  for (size_t t = 0; t < times; ++t) {
    source[t].phi = eta[t] / radius;
    source[t].gr_phi = offset + slope * source[t].phi;
  }
  for (int sign = -1; sign <= 1; sign += 2) {
    grid.spatial_curvature = sign / (radius * radius);
    grid.transverse_distance = equation_transverse_distance(grid.spatial_curvature, eta[last]);
    real_t angle = sign > 0 ? real_asin(REAL_RATIO(5, 6)) : real_asinh(REAL_RATIO(5, 6));
    real_t measure = real_sqrt(sign > 0 ? 5. : 13.) / 3.;
    real_t amplitude = real_sqrt(MATH_PI / (5. * measure)) / q;
    real_t position = eta[last] / radius - angle;
    if (camb_project_curved_mode(&grid, q, source, second, &out) ||
        compare(out.phi, amplitude * position, amplitude, tolerance, ell, "curved Limber phi") ||
        compare(out.gr_phi, amplitude * (offset + slope * position), amplitude, tolerance, ell, "curved Limber GR phi"))
      return 1;
  }
  return 0;
}

static int invalid_curved_modes(void) {
  enum { times = 5, orders = 2 };
  const real_t curvature = REAL_C(.0001), harmonic = REAL_C(.03), off_lattice = REAL_C(.035);
  int ell[orders] = {2, 3};
  real_t eta[times] = {20., 40., 60., 80., 100.};
  camb_sampled_transfer_t source[times] = {0}, second[times] = {0}, result[orders];
  camb_sampling_t grid = {.time = {.points = eta, .count = times},
                          .time_region_count = 2,
                          .time_region_end = {2, times - 1},
                          .ell = ell,
                          .ell_count = orders,
                          .limber_phi_lmin = equation_cmb_limber_start(1.),
                          .spatial_curvature = curvature,
                          .transverse_distance = equation_transverse_distance(curvature, eta[times - 1]),
                          .mode = CAMB_SCALAR,
                          .accuracy = 1.};
  if (camb_project_curved_mode(&grid, harmonic, source, second, result) ||
      !camb_project_curved_mode(&grid, off_lattice, source, second, result) ||
      !camb_project_curved_mode(&grid, REAL_MAX, source, second, result) ||
      !camb_project_curved_mode(&grid, harmonic, source, second, source))
    return 1;
  grid.time_region_end[1] = times;
  if (!camb_project_curved_mode(&grid, harmonic, source, second, result)) return 1;
  grid.time_region_end[1] = times - 1;
  grid.time_region_end[0] = grid.time_region_end[1];
  if (!camb_project_curved_mode(&grid, harmonic, source, second, result)) return 1;
  grid.time_region_end[0] = 2;
  ell[1] = ell[0];
  if (!camb_project_curved_mode(&grid, harmonic, source, second, result)) return 1;
  ell[1] = 3;
  eta[1] = eta[0];
  return !camb_project_curved_mode(&grid, harmonic, source, second, result);
}

static int invalid_inputs(void) {
  const real_t boost = 1.;
  real_t values[] = {1., 2.}, widths[] = {.5, .5};
  camb_axis_t axis = {.count = 2, .points = values, .widths = widths};
  if (!camb_axis_valid(&axis, 1) || camb_axis_valid(NULL, 0)) return 1;
  widths[1] = 0.;
  if (camb_axis_valid(&axis, 1) || !camb_axis_valid(&axis, 0)) return 1;
  values[1] = values[0];
  if (camb_axis_valid(&axis, 0) || camb_source_grid_valid(NULL)) return 1;
  cmb_history_t history = {0};
  camb_sampling_t grid = {0};
  camb_axis_t modes = {0};
  return !camb_scalar_sampling(&history, input_max, requested_phase, boost, &grid) ||
         !camb_matter_sampling(&history, &axis, boost, boost, 0, &modes) ||
         !camb_bessel_table(&grid, workers, values, widths) || !camb_sampled_transfers(&grid, NULL, workers, NULL) ||
         !camb_project_sampled_spectra(&grid, NULL, NULL, 0., workers, 0, NULL, NULL) ||
         !camb_lens_scalar_sampled(NULL, NULL, input_max, output_max, boost, 1, NULL);
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {
      TEST_CASE(bessel_reference),     TEST_CASE(reference_axes),         TEST_CASE(scalar_reference),
      TEST_CASE(nonlinear_grid),       TEST_CASE(bispectrum_grid),        TEST_CASE(angular_sampling),
      TEST_CASE(damping_tail),         TEST_CASE(lensing_endpoint),       TEST_CASE(transfer_grid),
      TEST_CASE(curved_transfer_grid), TEST_CASE(closed_radial_integral), TEST_CASE(curved_limber),
      TEST_CASE(invalid_curved_modes), TEST_CASE(invalid_inputs)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
