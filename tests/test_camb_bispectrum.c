#include <camb/camb_bispectrum.h>
#include <camb/camb_local_bispectrum.h>
#include <camb/camb_parallel.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <helpers/test_camb_lens_reference.h>
#include <helpers/test_cases.h>
#include <stdio.h>
#include <stdlib.h>

enum {
  last = 50,
  line_capacity = 512,
  order_count = 3,
  reference_rows = 158,
  base_two_rows = 144,
  full_even_rows = 5609,
  last_temperature_cross = 300,
  last_polarization_cross = 40
};

/* The CAMB export has D_ell for lensed T,E,B and the conventional
 * [ell(ell+1)]^(3/2)/(2 pi) factor on each potential cross-spectrum. */
static int read_legs(camb_bispectrum_leg_t* spectra) {
  enum { ell, tt, ee, bb, te, pp, tp, ep, columns };
  FILE* file = fopen(CAMB_BISPECTRUM_CLS, "r");
  if (!file) return 1;
  char line[line_capacity];
  int index = 2;
  if (!fgets(line, sizeof line, file)) {
    fclose(file);
    return 1;
  }
  while (fgets(line, sizeof line, file)) {
    real_t values[columns];
    int n = real_read_row(line, values, columns);
    if (!n) continue;
    if (n != columns || index > last || values[ell] != index) break;
    real_t scale = equation_dl_to_cl(index);
    real_t cube = (real_t)index * index * index;
    real_t cross = MATH_TWO_PI / (camb_lens_export_factor(index, 1) * cube);
    spectra[index] = (camb_bispectrum_leg_t){.tt = values[tt] * scale,
                                             .ee = values[ee] * scale,
                                             .te = values[te] * scale,
                                             .phi_t = values[tp] * cross,
                                             .phi_e = values[ep] * cross};
    ++index;
  }
  int complete = feof(file) && !ferror(file) && index == last + 1;
  fclose(file);
  return !complete;
}

static int read_triangle(FILE* file, camb_bispectrum_row_t* row) {
  char line[line_capacity];
  while (fgets(line, sizeof line, file)) {
    enum { capacity = order_count + CAMB_BISPECTRUM_ODD_CHANNELS };
    real_t values[capacity];
    int n = real_read_row(line, values, capacity);
    if (!n) continue;
    if (n != order_count + CAMB_BISPECTRUM_EVEN_CHANNELS && n != capacity) return 1;
    row->l1 = (int)values[0];
    row->l2 = (int)values[1];
    row->l3 = (int)values[2];
    row->count = n - order_count;
    row->parity = n == capacity ? CAMB_BISPECTRUM_ODD : CAMB_BISPECTRUM_EVEN;
    for (int i = 0; i < row->count; ++i) row->value[i] = values[i + order_count];
    return 0;
  }
  return 1;
}

static int compare_triangle(const camb_bispectrum_row_t* have, const camb_bispectrum_row_t* want) {
  if (have->l1 != want->l1 || have->l2 != want->l2 || have->l3 != want->l3 || have->count != want->count ||
      have->parity != want->parity)
    return 1;
  /* CAMB writes five significant digits. The maximum relative half-unit
   * occurs for a leading significand of one. */
  const real_t relative = REAL_C(5e-5), zero_floor = REAL_C(1e-30);
  for (int i = 0; i < have->count; ++i) {
    real_t err = real_fabs(have->value[i] - want->value[i]);
    if (!(err <= relative * real_fabs(want->value[i]) + zero_floor)) {
      fprintf(stderr, "Bispectrum (%d,%d,%d) column %d actual=%s expected=%s\n", have->l1, have->l2, have->l3, i,
              REAL_TEXT(have->value[i]), REAL_TEXT(want->value[i]));
      return 1;
    }
  }
  return 0;
}

static int lensing_reference(void) {
  camb_bispectrum_leg_t spectra[last + 1];
  if (read_legs(spectra)) return 1;
  FILE* file = fopen(CAMB_BISPECTRUM_DATA, "r");
  if (!file) return 1;
  camb_bispectrum_row_t want, have;
  int rows = 0;
  while (!read_triangle(file, &want)) {
    if (camb_lensing_triangle(spectra, last, want.l1, want.l2, want.l3, &have) || compare_triangle(&have, &want)) break;
    ++rows;
  }
  int complete = feof(file) && !ferror(file) && rows == reference_rows;
  fclose(file);
  return !complete;
}

struct stream_check {
  FILE* file;
  int count, stop, temperature_only;
};

static int compare_stream(void* context, const camb_bispectrum_row_t* row) {
  struct stream_check* check = context;
  if (check->file) {
    camb_bispectrum_row_t want;
    if (read_triangle(check->file, &want) || compare_triangle(row, &want)) return 1;
  }
  if (check->temperature_only && (row->count != 1 || row->parity != CAMB_BISPECTRUM_EVEN)) return 1;
  ++check->count;
  return check->count == check->stop;
}

static int lensing_slices(void) {
  camb_bispectrum_leg_t spectra[last + 1];
  if (read_legs(spectra)) return 1;
  struct stream_check check = {.file = fopen(CAMB_BISPECTRUM_DATA, "r")};
  if (!check.file) return 1;
  camb_bispectrum_options_t options = {
      .lensing = 1, .fields = 2, .base = 2, .ndelta = 3, .delta = {0, 1, 2}, .parity_odd = 1};
  camb_bispectrum_sink_t sink = {.write = compare_stream, .context = &check};
  int failed = camb_lensing_bispectrum(spectra, last, 1., &options, sink);
  fclose(check.file);
  if (failed || check.count != base_two_rows) return 1;
  check = (struct stream_check){.temperature_only = 1};
  options = (camb_bispectrum_options_t){.lensing = 1, .fields = 1};
  if (camb_lensing_bispectrum(spectra, last, 1., &options, sink) || check.count != full_even_rows) return 1;
  enum { abort_after = 17 };
  check = (struct stream_check){.stop = abort_after};
  return !camb_lensing_bispectrum(spectra, last, 1., &options, sink) || check.count != abort_after;
}

static int lensing_identities(void) {
  enum { upper = last_temperature_cross + 2, equilateral = 10, eee = CAMB_BISPECTRUM_EVEN_CHANNELS - 1 };
  camb_bispectrum_leg_t spectra[upper + 1] = {{0}};
  const camb_bispectrum_leg_t source = {.tt = 2., .ee = 3., .te = -1., .phi_t = 5., .phi_e = -2.};
  for (int l = 2; l <= upper; ++l) spectra[l] = source;
  camb_bispectrum_row_t row;
  /* Six identical TTT terms with half the Laplacian eigenvalue each. */
  if (camb_lensing_triangle(spectra, upper, equilateral, equilateral, equilateral, &row) ||
      row.value[0] != 3. * equation_ell_factor(equilateral) * source.tt * source.phi_t)
    return 1;
  for (int l = last_polarization_cross; l <= last_polarization_cross + 2; l += 2)
    if (camb_lensing_triangle(spectra, upper, l, l, l, &row) ||
        (row.value[eee] != 0.) != (l == last_polarization_cross))
      return 1;
  for (int l = last_temperature_cross; l <= upper; l += 2)
    if (camb_lensing_triangle(spectra, upper, l, l, l, &row) || (row.value[0] != 0.) != (l == last_temperature_cross))
      return 1;
  for (int l = 2; l <= upper; ++l) spectra[l].phi_t = spectra[l].phi_e = 0.;
  for (int l = equilateral; l <= equilateral + 1; ++l) {
    if (camb_lensing_triangle(spectra, upper, equilateral, equilateral, l, &row)) return 1;
    for (int i = 0; i < row.count; ++i)
      if (row.value[i] != 0.) return 1;
  }
  return 0;
}

static int lensing_invalid(void) {
  camb_bispectrum_leg_t spectra[last + 1] = {{0}};
  camb_bispectrum_row_t row;
  struct stream_check state = {0};
  camb_bispectrum_sink_t sink = {.write = compare_stream, .context = &state};
  camb_bispectrum_options_t valid = {.lensing = 1};
  if (!camb_lensing_triangle(NULL, last, 2, 2, 2, &row) || !camb_lensing_triangle(spectra, last, 2, 2, 2, NULL) ||
      !camb_lensing_triangle(spectra, last, 2, 2, 5, &row) || !camb_lensing_triangle(spectra, last, 2, 3, 2, &row) ||
      !camb_lensing_triangle(spectra, last, 2, last, last + 1, &row) ||
      !camb_lensing_bispectrum(spectra, last, 1., NULL, sink) ||
      !camb_lensing_bispectrum(spectra, last, 1., &valid, (camb_bispectrum_sink_t){0}) ||
      !camb_lensing_bispectrum(spectra, last, 0., &valid, sink))
    return 1;
  const camb_bispectrum_options_t invalid[] = {{0},
                                               {.lensing = 1, .fields = 3},
                                               {.lensing = 1, .fields = 1, .parity_odd = 1},
                                               {.lensing = 1, .base = 2},
                                               {.lensing = 1, .base = 2, .ndelta = CAMB_BISPECTRUM_MAX_DELTAS + 1},
                                               {.lensing = 1, .base = 2, .ndelta = 1, .delta = {1}},
                                               {.lensing = 1, .base = 2, .ndelta = 1, .delta = {4}},
                                               {.lensing = 1, .base = last, .ndelta = 1, .delta = {2}},
                                               {.lensing = 1, .base = 2, .ndelta = 2, .delta = {0, 0}}};
  for (size_t i = 0; i < sizeof invalid / sizeof *invalid; ++i)
    if (!camb_lensing_bispectrum(spectra, last, 1., invalid + i, sink)) return 1;
  spectra[last].phi_t = INFINITY;
  return !camb_lensing_bispectrum(spectra, last, 1., &valid, sink) || state.count;
}

/* A constant Bessel spline isolates radial quadrature and field normalization
 * from the independently tested line-of-sight transfer integration. */
enum { shells = 12, synthetic_max = 3 };
struct local_check {
  int next, triangles;
  real_t amplitude;
};

static int check_radial(void* context, real_t radius, real_t width, int ell, const camb_bispectrum_radial_t* sample) {
  struct local_check* check = context;
  const int orders = synthetic_max - 1;
  const real_t tolerance = REAL_C(1e-31);
  /* Two nodes k=1,2 with dk=1 and unit temperature transfer. */
  const real_t alpha = 10. / MATH_PI;
  const real_t beta = 6. * MATH_PI * CAMB_BISPECTRUM_POWER_SCALE * check->amplitude;
  const real_t spin = equation_spin_two_norm(ell);
  int failed = radius != 1 + check->next / orders || ell != 2 + check->next % orders || width != 1. ||
               real_fabs(sample->alpha_t / alpha - 1.) > tolerance ||
               real_fabs(sample->alpha_e / (spin * alpha) - 1.) > tolerance ||
               real_fabs(sample->beta_t / beta - 1.) > tolerance ||
               real_fabs(sample->beta_e / (spin * beta) - 1.) > tolerance;
  ++check->next;
  return failed;
}

static int check_local(void* context, const camb_bispectrum_row_t* row) {
  struct local_check* check = context;
  if (row->kind != CAMB_BISPECTRUM_LOCAL || row->parity != CAMB_BISPECTRUM_EVEN ||
      row->count != CAMB_BISPECTRUM_EVEN_CHANNELS || row->l1 != 2 || row->l2 != 2 + check->triangles ||
      row->l2 != row->l3)
    return 1;
  /* Sum of the first twelve squares, three cyclic contractions and
   * the unit-f_NL normalization. All primordial factors enter twice. */
  const real_t radius_sum = 650., local_scale = REAL_RATIO(6, 5);
  const real_t temperature = equation_cmb_microkelvin(CMB_DEFAULT_TEMPERATURE_K);
  const real_t alpha = 10. / MATH_PI, beta = 6. * MATH_PI * check->amplitude;
  const real_t ttt = 3. * local_scale * radius_sum * alpha * beta * beta * temperature * temperature * temperature;
  const real_t tolerance = REAL_C(2e-31);
  int channel = 0;
  for (int x = 0; x <= 1; ++x)
    for (int y = 0; y <= 1; ++y)
      for (int z = 0; z <= 1; ++z) {
        real_t signal = ttt;
        if (x) signal *= equation_spin_two_norm(row->l1);
        if (y) signal *= equation_spin_two_norm(row->l2);
        if (z) signal *= equation_spin_two_norm(row->l3);
        if (real_fabs(row->value[channel++] / signal - 1.) > tolerance) return 1;
      }
  ++check->triangles;
  return 0;
}

static int local_radial(void) {
  real_t k[] = {1., 2.}, width[] = {1., 1.}, time[] = {1., 2., 3.}, dt[] = {.5, 1., .5}, phase[] = {0., 24.};
  real_t bessel[] = {1., 1.}, second[] = {0., 0.};
  int ell[] = {2, synthetic_max};
  camb_sampling_t grid = {.mode = CAMB_SCALAR,
                          .accuracy = 1.,
                          .bispectrum = 1,
                          .recombination_step = 1.,
                          .lmax = synthetic_max,
                          .ell = ell,
                          .ell_count = 2,
                          .time = {3, time, dt},
                          .source_k = {2, k, NULL},
                          .integration_k = {2, k, width},
                          .bessel = {2, phase, NULL}};
  const transfer_power_t power[] = {{.scalar = 1., .gr_scalar = 2.}, {.scalar = 1., .gr_scalar = 2.}};
  const camb_sampled_transfer_t transfers[] = {{.temperature = 1., .electric = 1.},
                                               {.temperature = 1., .electric = 1.}};
  camb_bispectrum_options_t options = {.primordial = 1, .fields = 2, .export_alpha_beta = 1};
  camb_local_bispectrum_t* table = camb_local_bispectrum_create(&grid, power, synthetic_max, &options);
  if (!table) return 1;
  camb_sampling_t block = grid;
  block.ell_count = 1;
  struct local_check check = {.amplitude = 1.};
  camb_bispectrum_sink_t sink = {.context = &check, .write = check_local, .radial = check_radial};
  int failed = !camb_local_bispectrum_write(table, 0, sink);
  block.ell = ell + 1;
  failed |= !camb_local_bispectrum_block(table, &block, transfers, bessel, second, 1);
  block.ell = ell;
  atomic_int flag = 1;
  const atomic_int* previous = camb_bind_cancel_flag(&flag);
  failed |= !camb_local_bispectrum_block(table, &block, transfers, bessel, second, 1);
  camb_bind_cancel_flag(previous);
  for (int j = 0; j < 2 && !failed; ++j) {
    block.ell = ell + j;
    failed = camb_local_bispectrum_block(table, &block, transfers, bessel, second, j + 1);
  }
  for (int gr = 0; gr <= 1 && !failed; ++gr) {
    check = (struct local_check){.amplitude = gr ? 2. : 1.};
    failed = camb_local_bispectrum_write(table, gr, sink) || check.next != shells * (synthetic_max - 1) ||
             check.triangles != 2;
  }
  camb_local_bispectrum_free(table);
  grid.spatial_curvature = 1.;
  table = camb_local_bispectrum_create(&grid, power, synthetic_max, &options);
  failed |= table != NULL;
  camb_local_bispectrum_free(table);
  return failed;
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {TEST_CASE(lensing_reference), TEST_CASE(lensing_slices), TEST_CASE(lensing_identities),
                               TEST_CASE(lensing_invalid), TEST_CASE(local_radial)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
