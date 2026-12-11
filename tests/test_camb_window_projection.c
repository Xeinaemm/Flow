#include <camb/camb_window_projection.h>
#include <equations.h>
#include <helpers/test_cases.h>
#include <stdlib.h>

/* Two tracers turn on at different multipoles. Constant P(k) and kernels
 * give a closed trapezoid sum proportional to sum(chi * d_eta). */
enum {
  modes = 3,
  times = 4,
  orders = 4,
  tracers = 2,
  raw_sources = tracers + 1,
  channels = 2 * raw_sources,
  fields = CAMB_FIRST_WINDOW + tracers,
  pairs = fields * (fields + 1) / 2,
  phi_switch = 3,
  lens_switch = 4,
  count_switch = 5
};

static int agrees(real_t value, real_t expected) {
  const real_t tolerance = 64. * REAL_EPSILON;
  return real_isfinite(value) && real_fabs(value - expected) <= tolerance * real_fmax(1., real_fabs(expected));
}

static int check_pair(const camb_window_projection_t* projection, size_t gr, size_t j, real_t measure) {
  const camb_sampling_t* grid = projection->sources->grid;
  int ell = grid->ell[j];
  real_t angular = equation_ell_factor(ell);
  const real_t potential = gr ? 6. : 3., growth = gr ? 3. : 1.;
  const real_t field[fields] = {0., 0., potential * real_sqrt(angular * projection->amplitude),
                                growth * (1. + angular / 2.), growth * angular};
  const int onset[fields] = {0, 0, phi_switch, count_switch, lens_switch};
  real_t power = measure * (gr ? 2. : 1.) * MATH_TWO_PI_SQUARED / real_pow(ell + REAL_C(.5), 3.);
  real_t phi = ell >= phi_switch ? power * potential * potential : 0.;
  if (!agrees(projection->limber_phi[gr * orders + j], phi)) return 1;
  size_t pair = 0;
  for (size_t a = 0; a < fields; ++a) {
    for (size_t b = a; b < fields; ++b, ++pair) {
      real_t expected = 0.;
      if (ell >= onset[a] && ell >= onset[b]) expected = power * field[a] * field[b] * equation_cl_to_dl(ell);
      if (!agrees(projection->covariance[(gr * pairs + pair) * orders + j], expected)) return 1;
    }
  }
  return 0;
}

/* Check the independent CMB deflection convention at limber_phiphi = 0.
 * A one-order workspace must accept the last block and reject overflow. */
static int zero_threshold(void) {
  enum { one = 1, two = 2, fields_with_count = CAMB_FIRST_WINDOW + one };
  real_t k[two] = {1., 2.}, dk[two] = {.5, 1.};
  int ell[two] = {2, 3};
  camb_window_grid_t* windows = calloc(1, sizeof *windows + sizeof *windows->support);
  if (!windows) return 1;
  windows->count = windows->sources = one;
  windows->limber = 1;
  windows->support[0].field.kind = CAMB_WINDOW_COUNTS;
  windows->support[0].limber_ell = ell[1];
  camb_sampling_t grid = {.windows = windows,
                          .source_k = {.count = two, .points = k},
                          .integration_k = {.count = two, .points = k, .widths = dk},
                          .time.count = two,
                          .ell = ell,
                          .ell_count = two,
                          .lmax = ell[1]};
  real_t source[two * two] = {0};
  camb_window_sources_t table = {.grid = &grid, .channels = one, .times = two, .values = source};
  camb_sampled_transfer_t cmb[two];
  transfer_power_t power[two];
  camb_window_projection_t projection = {0};
  int failed = 1;
  if (camb_window_projection_init(&projection, &table, one, 1.)) goto done;
  for (size_t i = 0; i < two; ++i) {
    projection.transfer[i] = 1.;
    cmb[i] = (camb_sampled_transfer_t){.temperature = 1., .phi = 1., .gr_phi = 1.};
    power[i] = (transfer_power_t){.scalar = 1., .gr_scalar = 1.};
  }
  if (!camb_window_covariance_block(&projection, cmb, power, 0, two, 1) ||
      !camb_window_covariance_block(&projection, cmb, power, two, one, 1))
    goto done;
  for (size_t j = 0; j < two; ++j) {
    if (camb_window_covariance_block(&projection, cmb, power, j, one, 1)) goto done;
    size_t tt_phi = CAMB_FIELD_P, phi_phi = fields_with_count + (fields_with_count - 1);
    real_t normalization = MATH_FOUR_PI * equation_cl_to_dl(ell[j]) * real_sqrt(equation_ell_factor(ell[j]));
    if (!agrees(projection.covariance[tt_phi * two + j], normalization) || projection.covariance[phi_phi * two + j] ||
        !agrees(projection.covariance[(phi_phi + 1) * two + j], j ? 0. : normalization))
      goto done;
  }
  failed = 0;
done:
  camb_window_projection_release(&projection);
  free(windows);
  return failed;
}

static int limber_case(real_t amplitude) {
  real_t q[modes] = {.125, 1., 6.}, time[times] = {1., 2., 3., 4.}, dt[times] = {.5, 1., 1., .5};
  real_t lqc[modes] = {1., 1., 1.}, gr[modes] = {2., 2., 2.};
  int ell[orders] = {2, phi_switch, lens_switch, count_switch};
  camb_window_grid_t* windows = calloc(1, sizeof *windows + tracers * sizeof *windows->support);
  if (!windows) return 1;
  windows->count = tracers;
  windows->sources = raw_sources;
  windows->limber = 1;
  windows->support[0] = (camb_window_support_t){
      .field.kind = CAMB_WINDOW_COUNTS, .limber_ell = count_switch, .last_time = times - 2, .magnification = tracers};
  windows->support[1] =
      (camb_window_support_t){.field.kind = CAMB_WINDOW_LENSING, .limber_ell = lens_switch, .last_time = times - 2};
  camb_sampling_t grid = {.windows = windows,
                          .source_k = {.count = modes, .points = q},
                          .integration_k = {.count = modes, .points = q},
                          .time = {.count = times, .points = time, .widths = dt},
                          .ell = ell,
                          .ell_count = orders,
                          .lmax = ell[orders - 1],
                          .limber_phi_lmin = phi_switch,
                          .maximum_phase = q[modes - 1] * time[times - 1]};
  real_t source[modes * times * channels];
  camb_sampled_transfer_t cmb[modes * times], second[modes * times] = {0};
  for (size_t i = 0; i < modes * times; ++i) {
    cmb[i] = (camb_sampled_transfer_t){.phi = 3., .gr_phi = 6.};
    for (size_t model = 0; model <= 1; ++model) {
      real_t scale = model ? 3. : 1.;
      real_t* row = source + i * channels + model * raw_sources;
      row[0] = scale;
      row[1] = 2. * scale;
      row[tracers] = scale / 2.;
    }
  }
  camb_window_sources_t table = {.grid = &grid, .channels = channels, .times = times, .values = source};
  camb_power_table_t* scalar = camb_power_table_create(q, lqc, modes, 0);
  camb_power_table_t* gr_scalar = camb_power_table_create(q, gr, modes, 0);
  camb_window_request_t request = {.sources = &table, .scalar = scalar, .gr_scalar = gr_scalar, .amplitude = amplitude};
  camb_window_projection_t projection = {0};
  int failed = 1;
  windows->support[0].magnification = tracers - 1;
  if (!camb_window_projection_init(&projection, &table, orders, amplitude)) goto done;
  windows->support[0].magnification = tracers;
  if (!scalar || !gr_scalar || camb_window_projection_init(&projection, &table, orders, amplitude)) goto done;
  real_t work[2 * modes];
  for (size_t t = 0; t < times; ++t)
    if (camb_window_splines(&projection, t, work)) goto done;
  windows->support[0].last_time = times - 1;
  if (!camb_window_limber_spectra(&projection, &request, cmb, second, 2)) goto done;
  windows->support[0].last_time = times - 2;
  if (camb_window_limber_spectra(&projection, &request, cmb, second, 2)) goto done;
  const real_t measure = 3. * .5 + 2. + 1.;
  for (size_t model = 0; model <= 1; ++model)
    for (size_t j = 0; j < orders; ++j)
      if (check_pair(&projection, model, j, measure)) goto done;
  failed = 0;
done:
  camb_window_projection_release(&projection);
  camb_power_table_free(scalar);
  camb_power_table_free(gr_scalar);
  free(windows);
  return failed;
}

static int limber_pairs(void) {
  const real_t enhanced_lensing = 4.;
  return limber_case(enhanced_lensing) || limber_case(0.);
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {TEST_CASE(limber_pairs), TEST_CASE(zero_threshold)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
