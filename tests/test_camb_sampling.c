/* CAMB 1.6.6: linear variant of camb166.ini, l_max_scalar=300,
 * k_eta_max_scalar=800 (effective 1200), all three accuracy boosts=1.
 * Transfer peaks and spectra are direct ClTransferData and Set*Cls
 * exports. The independent BJL vectors call the upstream radial routine. */
#include <camb/camb_angular_transfer.h>
#include <camb/camb_bessel.h>
#include <camb/camb_curved_projection.h>
#include <camb/camb_lensing.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <helpers/test_cases.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const cmb_cosmology_t reference_model = {.hubble = REAL_C(67.4),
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
  output_max = 200,
  requested_phase = 800,
  effective_phase = 1200,
  expected_multipoles = 43,
  expected_sources = 103,
  expected_wavenumbers = 707,
  expected_times = 557,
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
  const size_t count = data.cmb_history.standard_node_count;
  const size_t prefix = data.cmb_history.early_prefix_count;
  const real_t initial = data.cmb_history.minimum_initial_a;
  if (cmb_history_build_early(&reference_model, count, initial, prefix, history)) return 1;
  history->radiation = CAMB_RADIATION_CMB;
  real_t today = history->background[history->count - 1].eta;
  real_t accuracy = reference_model.accuracy;
  return cmb_history_set_mode_range(history, effective_phase / today, accuracy) ||
         camb_scalar_sampling(history, input_max, requested_phase, accuracy, grid) ||
         grid->source_k.count != expected_sources || grid->integration_k.count != expected_wavenumbers ||
         grid->ell_count != expected_multipoles || grid->time.count != expected_times ||
         grid->maximum_phase != effective_phase;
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

static int nonlinear_grid(void) {
  /* CAMBdata_MatterTransferData with the unmodified nonlinear camb166.ini. */
  static const struct {
    size_t index;
    real_t k;
  } points[] = {
      {0, REAL_C(3.5334550369099756E-06)}, {40, REAL_C(2.595268265380742E-05)}, {90, REAL_C(.0003138055461550538)},
      {120, REAL_C(.0014000631667099978)}, {240, REAL_C(.12919303481319191)},   {450, REAL_C(.5133039675091015)},
      {640, REAL_C(.9773334243295376)},    {653, REAL_C(1.272043813287591)},    {654, REAL_C(1.4324014958748805)},
      {660, REAL_C(3.8781716083309132)},   {666, REAL_C(10.49999952316284)}};
  enum { last = 3000, phase = 18000, source_count = 654, transfer_count = 667 };
  const real_t target = 10., k_tolerance = REAL_C(1.e-7);
  cmb_cosmology_t model = reference_model;
  model.accuracy = 2.;
  cmb_history_t history = {0};
  camb_sampling_t grid = {0};
  camb_axis_t modes = {0};
  int rc = 1;
  real_t limit = target * data.cmb_history.nonlinear_k_overshoot;
  if (cmb_history_build_early(&model, data.cmb_history.standard_node_count, data.cmb_history.minimum_initial_a,
                              data.cmb_history.early_prefix_count, &history) ||
      cmb_history_set_mode_range(&history, limit, model.accuracy) ||
      camb_scalar_sampling(&history, last, phase, model.accuracy, &grid) || grid.source_k.count != source_count ||
      camb_matter_sampling(&history, &grid.source_k, target, model.accuracy, 0, &modes) ||
      modes.count != transfer_count || memcmp(modes.points, grid.source_k.points, source_count * sizeof(real_t)))
    goto done;
  for (size_t j = 0; j < sizeof points / sizeof points[0]; ++j)
    if (compare(modes.points[points[j].index], points[j].k, points[j].k, k_tolerance, last, "matter k")) goto done;
  rc = 0;
done:
  camb_axis_release(&modes);
  camb_sampling_release(&grid);
  cmb_history_release(&history);
  return rc;
}

/* CTransScal multipole arrays from the pinned 300-mode runs. Sampling
 * changes the ell nodes independently of the source and integration grids. */
static int angular_sampling(void) {
  static const int fine[] = {2,  3,  4,  5,  6,   7,   8,   9,   10,  11,  12,  13,  14,  15,  16,  17,
                             18, 19, 20, 21, 22,  23,  24,  25,  26,  27,  28,  29,  30,  31,  32,  33,
                             34, 35, 36, 37, 40,  42,  44,  46,  48,  50,  52,  54,  56,  58,  60,  67,
                             74, 81, 89, 97, 114, 131, 148, 165, 182, 199, 216, 233, 250, 267, 284, 300};
  static const int direct[] = {2,  3,  4,  5,  6,  7,  8,   9,   10,  11,  12,  13,  14,  15, 17,
                               19, 21, 23, 25, 27, 29, 31,  33,  35,  37,  40,  45,  50,  55, 60,
                               65, 70, 75, 80, 85, 90, 110, 130, 150, 175, 200, 242, 284, 300};
  static const int sparse[] = {2,  3,  4,  5,  6,  7,  8,   9,   10,  12,  15,  20,  30,
                               40, 50, 60, 70, 80, 90, 110, 130, 150, 175, 200, 250, 300};
  const struct {
    camb_sampling_options_t options;
    const int* expected;
    size_t count;
  } cases[] = {
      {{.accuracy = 1., .sample_boost = 3.}, fine, sizeof fine / sizeof *fine},
      {{.accuracy = 1., .omit_cl_template = 1}, direct, sizeof direct / sizeof *direct},
      {{.accuracy = 1., .fast_reionization = 1, .fast_polarization = 1}, sparse, sizeof sparse / sizeof *sparse},
      {{.accuracy = 1., .sample_boost = data.camb_sampling.full_ell_boost}, NULL, input_max - 1}};
  cmb_history_t history = {0};
  camb_sampling_t baseline = {0}, grid = {0};
  int failed = 1;
  if (prepare(&history, &baseline)) goto done;
  for (size_t j = 0; j < sizeof cases / sizeof *cases; ++j) {
    if (camb_sampling_configure(&history, CAMB_SCALAR, input_max, requested_phase, cases[j].options, &grid) ||
        grid.ell_count != cases[j].count || grid.integration_k.count != baseline.integration_k.count ||
        grid.time.count != baseline.time.count ||
        (cases[j].options.fast_reionization ? grid.source_k.count >= baseline.source_k.count
                                            : grid.source_k.count != baseline.source_k.count))
      goto done;
    for (size_t i = 0; i < grid.ell_count; ++i)
      if (grid.ell[i] != (cases[j].expected ? cases[j].expected[i] : (int)i + 2)) goto done;
    camb_sampling_release(&grid);
  }
  /* With a companion tensor input its explicit phase of 500 takes
   * the place of the implicit cutoff at 1200. */
  const camb_sampling_options_t combined = {.accuracy = 1., .tensor_phase = 500.};
  const size_t mixed_wavenumbers = 488;
  if (camb_sampling_configure(&history, CAMB_SCALAR, input_max, requested_phase, combined, &grid) ||
      grid.maximum_phase != requested_phase || grid.integration_k.count != mixed_wavenumbers)
    goto done;
  camb_sampling_release(&grid);
  failed = !camb_sampling_configure(&history, CAMB_SCALAR, input_max, requested_phase,
                                    (camb_sampling_options_t){.accuracy = 1., .sample_boost = NAN}, &grid);
done:
  camb_sampling_release(&grid);
  camb_sampling_release(&baseline);
  cmb_history_release(&history);
  return failed;
}

/* Last CTransScal nodes, q counts and nonzero SetLensedScalCls limits
 * measured with CAMB 1.6.6 at the upper end of its extrapolation table. */
static int damping_tail(void) {
  static const int tail5500[] = {4900, 4950, 5000, 5400, 5500};
  static const int tail8000[] = {4900, 4950, 5000, 5400, 6000, 6900, 7900, 8000};
  const struct {
    int limit, phase, last_lensed;
    size_t multipoles, wavenumbers;
    const int* tail;
    size_t length;
  } reference[] = {{5500, 13500, 5400, 139, 5939, tail5500, sizeof tail5500 / sizeof *tail5500},
                   {8000, 20000, 7900, 142, 8608, tail8000, sizeof tail8000 / sizeof *tail8000}};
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
        grid.ell_count != reference[j].multipoles || grid.integration_k.count != reference[j].wavenumbers ||
        camb_sampling_lensed_limit(limit, options) != reference[j].last_lensed ||
        memcmp(grid.ell + grid.ell_count - reference[j].length, reference[j].tail,
               reference[j].length * sizeof *grid.ell)) {
      fprintf(stderr, "Damping tail at %d has %zu multipoles, %zu integration nodes\n", limit, grid.ell_count,
              grid.integration_k.count);
      goto done;
    }
    camb_sampling_release(&grid);
  }
  failed = 0;
done:
  camb_sampling_release(&grid);
  camb_sampling_release(&baseline);
  cmb_history_release(&history);
  return failed;
}

/* CAMBdata_MatterTransferData with transfer_kmax=1 h/Mpc. Check both
 * sides of the first logarithmic boundary, whose initial node counts
 * toward the density of the first region. */
static int transfer_grid(void) {
  static const struct {
    int high_precision;
    unsigned per_log;
    size_t count;
    real_t first, before, after, last;
  } reference[] = {
      {0, 0, 122, REAL_C(5.e-5), REAL_C(.002729907501657212), REAL_C(.0028698728522723103), REAL_C(.7076999678611756)},
      {1, 0, 181, REAL_C(5.e-5), REAL_C(.0007195958047574946), REAL_C(.0010042768461593834), REAL_C(.7076999678611756)},
      {1, 8, 92, REAL_C(8.00785821811145e-6), REAL_C(2.176761547916878e-5), REAL_C(2.466593980717361e-5),
       REAL_C(.6976154766008469)}};
  const real_t maximum = REAL_C(.674), tolerance = REAL_C(2.e-9);
  enum { before = 8, after = 9 };
  cmb_history_t history = {0};
  camb_sampling_t baseline = {0};
  camb_axis_t modes = {0};
  int failed = 1;
  if (prepare(&history, &baseline)) goto done;
  for (size_t i = 0; i < sizeof reference / sizeof *reference; ++i) {
    real_t limit = equation_transfer_thermal_limit(maximum, reference[i].per_log);
    if (cmb_history_set_mode_range(&history, limit, 1.) ||
        camb_transfer_sampling(&history, NULL, maximum, 1., reference[i].high_precision, reference[i].per_log,
                               &modes) ||
        modes.count != reference[i].count || real_fabs(modes.points[0] / reference[i].first - 1.) > tolerance ||
        real_fabs(modes.points[before] / reference[i].before - 1.) > tolerance ||
        real_fabs(modes.points[after] / reference[i].after - 1.) > tolerance ||
        real_fabs(modes.points[modes.count - 1] / reference[i].last - 1.) > tolerance)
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

/* CAMBdata_MatterTransferData exports radial q rather than k here. The
 * closed lattice starts at nu=3 and merges rounded duplicates. */
static int curved_transfer_grid(void) {
  const struct {
    real_t omk;
    unsigned per_log;
    size_t count;
    real_t first_q, last_q;
  } reference[] = {{REAL_C(.04), 6, 62, REAL_C(7.893722843074234e-6), REAL_C(.20540409920737213)},
                   {-REAL_C(.04), 6, 45, REAL_C(.0001348933200981327), REAL_C(.23071254180783962)},
                   {REAL_C(.04), 0, 160, REAL_C(5.e-5), REAL_C(.2087847177841401)},
                   {-REAL_C(.04), 0, 157, REAL_C(.0001348933200981327), REAL_C(.2087698950718767)}};
  const real_t maximum = REAL_C(.3) * equation_reduced_hubble(reference_model.hubble);
  const real_t tolerance = REAL_C(2.e-9);
  const size_t count = data.cmb_history.standard_node_count;
  const size_t prefix = data.cmb_history.early_prefix_count;
  const real_t initial = data.cmb_history.minimum_initial_a;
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
    if (failed || modes.count != reference[j].count) {
      fprintf(stderr,
              "Transfer grid omega_k=%s per_log=%u construction=%d modes=%zu "
              "expected=%zu\n",
              REAL_TEXT(reference[j].omk), density, failed, modes.count, reference[j].count);
      failed = 1;
    }
    real_t previous = 0.;
    for (size_t i = 0; !failed && i < modes.count; ++i) {
      real_t nu;
      real_t q = equation_cmb_radial_mode(modes.points[i], history.spatial_curvature, 0, &nu);
      failed = !(q > previous) || (!i && real_fabs(q / reference[j].first_q - 1.) > tolerance) ||
               (i == modes.count - 1 && real_fabs(q / reference[j].last_q - 1.) > tolerance);
      if (failed)
        fprintf(stderr,
                "Transfer grid omega_k=%s per_log=%u mode=%zu q=%s previous=%s "
                "expected=[%s,%s]\n",
                REAL_TEXT(reference[j].omk), density, i, REAL_TEXT(q), REAL_TEXT(previous),
                REAL_TEXT(reference[j].first_q), REAL_TEXT(reference[j].last_q));
      previous = q;
    }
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
  const real_t radius = 128., initial_time = radius / 8., step = radius * data.math.half_pi / intervals;
  const real_t amplitude = real_sqrt(40.) / 15., expected = radius * amplitude * data.math.pi / 32.;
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
    real_t amplitude = real_sqrt(data.math.pi / (5. * measure)) / q;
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
      TEST_CASE(bessel_reference),     TEST_CASE(scalar_reference),       TEST_CASE(nonlinear_grid),
      TEST_CASE(angular_sampling),     TEST_CASE(damping_tail),           TEST_CASE(transfer_grid),
      TEST_CASE(curved_transfer_grid), TEST_CASE(closed_radial_integral), TEST_CASE(curved_limber),
      TEST_CASE(invalid_curved_modes), TEST_CASE(invalid_inputs)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
