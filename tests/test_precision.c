/* Numerical limits, decimal conversion and end-to-end arithmetic checks.
 * Decimal expectations were evaluated independently with integer series. */
#include <camb/camb_initial_power.h>
#include <camb/camb_integrator.h>
#include <camb/camb_spectra.h>
#include <cmb/cmb.h>
#include <constants.h>
#include <helpers/real_io.h>
#include <helpers/test_cases.h>

enum { default_ulps = 1 };

static int near(real_t actual, real_t expected) {
  if (real_fabs(actual - expected) <= default_ulps * REAL_EPSILON * real_fabs(expected)) return 1;
  fprintf(stderr, "Got %s, expected %s\n", REAL_TEXT(actual), REAL_TEXT(expected));
  return 0;
}

static int arithmetic(void) {
  const real_t root_two = REAL_C(1.41421356237309504880168872420969807857);
  const real_t log_two = REAL_C(0.693147180559945309417232121458176568076);
  const real_t euler = REAL_C(2.71828182845904523536028747135266249776);
  const real_t tiny = REAL_C(1.e-31);
  if (real_nextafter(1., 2.) - 1. != REAL_EPSILON || !near(real_sqrt(2.), root_two) || !near(real_exp(1.), euler) ||
      !near(real_log(2.), log_two) || !near(real_expm1(real_log1p(tiny)), tiny) || !near(real_pow(2., .5), root_two))
    return 1;
  if (!(1. + tiny > 1.) || real_sqrt(2.) == (real_t)(double)real_sqrt(2.) ||
      strcmp(REAL_TEXT(real_sqrt(2.)), "1.41421356237309504880168872420969798") ||
      strcmp(REAL_TEXT(real_log(2.)), "0.693147180559945309417232121458176575"))
    return 1;
  return 0;
}

static int constant_rate(const void* context, real_t x, const real_t* y, real_t* dy) {
  (void)x;
  (void)y;
  *dy = *(const real_t*)context;
  return 0;
}

static int integrator(void) {
  /* An exactly integrable RHS exercises DVERK's machine-dependent minimum
   * step. A binary64 step bound rejects this tolerance before taking a step. */
  const real_t tolerance = REAL_C(1.e-23);
  const real_t increment = REAL_C(2.e-31);
  const real_t target = REAL_C(.125);
  real_t y = 1., work[CAMB_DVERK_WORK_ROWS];
  camb_dverk_t solver = {0};
  real_t rate = increment / target;
  if (camb_dverk_advance(&solver, constant_rate, &rate, target, tolerance, 1, &y, work, CAMB_DVERK_WORK_ROWS)) return 1;
  return solver.x != target || !solver.accepted || y == 1. ||
         strcmp(REAL_TEXT(y), "1.0000000000000000000000000000002001");
}

static int physical_constants(void) {
  const real_t kelvin_gev = data.late.boltzmann_j_k / (data.late.electronvolt_j * 1.e9);
  const real_t hbar_c_gev_m =
      data.late.planck_j_s * data.late.light_km_s / (data.math.two_pi * data.late.electronvolt_j * 1.e6);
  const real_t astronomical_unit_m = 149597870700.;
  const real_t arcseconds_per_half_turn = 648000.;
  const real_t megaparsec_km = arcseconds_per_half_turn * astronomical_unit_m * 1000. / data.math.pi;
  const real_t i3 = 7. * data.math.pi_squared * data.math.pi_squared / 120.;
  if (!near(data.math.pi, real_acos(-1.)) || data.math.two_pi != 2. * data.math.pi ||
      data.math.four_pi != 4. * data.math.pi || data.math.eight_pi != 8. * data.math.pi ||
      data.math.half_pi != data.math.pi / 2. || data.math.quarter_pi != data.math.pi / 4. ||
      data.math.eighth_pi != data.math.pi / 8. || !near(data.math.sqrt_pi, real_sqrt(data.math.pi)) ||
      !near(data.math.sqrt_two_pi, real_sqrt(data.math.two_pi)) ||
      !near(data.math.sqrt_half_pi, real_sqrt(data.math.half_pi)) ||
      !near(data.math.pi_squared, data.math.pi * data.math.pi) ||
      !near(data.math.two_pi_squared, 2. * data.math.pi_squared) ||
      !near(data.math.twelve_pi_two_thirds, real_pow(12. * data.math.pi, REAL_C(2.) / 3.)) ||
      !near(data.math.ln_two_pi, real_log(data.math.two_pi)) || !near(data.math.ln_two, real_log(2.)) ||
      !near(data.math.sqrt_two, real_sqrt(2.)) || !near(data.math.sqrt_three, real_sqrt(3.)) ||
      !near(data.math.e, real_exp(1.)) ||
      !near(data.cosmology.neutrino_temp_ratio_cbrt,
            real_pow(data.cosmology.neutrino_temp_ratio_4_11, REAL_C(1.) / 3.)) ||
      !near(data.cosmology.neutrino_temp_ratio_four_thirds,
            real_pow(data.cosmology.neutrino_temp_ratio_4_11, REAL_C(4.) / 3.)) ||
      !near(data.late.hbar_j_s, data.late.planck_j_s / data.math.two_pi) ||
      !near(data.units.boltzmann_gev_per_kelvin, kelvin_gev) || !near(data.units.hbar_c_gev_m, hbar_c_gev_m) ||
      !near(data.units.megaparsec_km, megaparsec_km) ||
      !near(data.cosmology.neutrino_number_integral_i2, 1.5 * data.camb_neutrino.zeta3) ||
      !near(data.camb_neutrino.fermi_dirac_integral, i3) ||
      !near(data.camb_21cm.line_temperature_k,
            data.late.planck_j_s * data.camb_21cm.line_frequency_hz / data.late.boltzmann_j_k))
    return 1;
  /* In the combined P13 and P22 series the curvature term has the
   * same coefficient in all channels. The cross slope is their mean. */
  const camb_second_order_loop_coefficients_t* loop = data.camb_second_order;
  real_t slope[CAMB_LOOP_CHANNELS];
  for (int j = 0; j < CAMB_LOOP_CHANNELS; ++j) {
    if (!near(loop[j].series_scale * loop[j].series_curvature, REAL_C(.2))) return 1;
    slope[j] = loop[j].series_scale * loop[j].series_slope;
  }
  if (!near(slope[CAMB_LOOP_DENSITY], REAL_C(94.) / 105.) || !near(slope[CAMB_LOOP_VELOCITY], REAL_C(62.) / 105.) ||
      !near(slope[CAMB_LOOP_CROSS], (slope[CAMB_LOOP_DENSITY] + slope[CAMB_LOOP_VELOCITY]) / 2.))
    return 1;
  /* P13 for the cross spectrum averages the two auto kernels. Verify
   * the singular and logarithmic terms before numerical cancellation. */
  const camb_second_order_loop_coefficients_t* d = loop + CAMB_LOOP_DENSITY;
  const camb_second_order_loop_coefficients_t* v = loop + CAMB_LOOP_VELOCITY;
  const camb_second_order_loop_coefficients_t* x = loop + CAMB_LOOP_CROSS;
  if (!near(2. * x->inverse_square / x->denominator,
            d->inverse_square / d->denominator + v->inverse_square / v->denominator) ||
      !near(2. * x->log_constant / x->denominator, d->log_constant / d->denominator + v->log_constant / v->denominator))
    return 1;
  /* The 8-point Gauss-Legendre rule is exact through degree 15. */
  const int gauss_order = 2 * GAUSS_HALF_NODES;
  real_t power[GAUSS_HALF_NODES];
  for (size_t j = 0; j < GAUSS_HALF_NODES; ++j) power[j] = 1.;
  for (int degree = 0; degree < 2 * gauss_order; degree += 2) {
    real_t moment = 0.;
    for (size_t j = 0; j < GAUSS_HALF_NODES; ++j) {
      moment += data.quadrature.gauss_weights[j] * power[j];
      power[j] = (power[j] * data.quadrature.gauss_nodes[j]) * data.quadrature.gauss_nodes[j];
    }
    if (!near(moment, REAL_C(1.) / (degree + 1))) return 1;
  }
  return 0;
}

static int decimal_io(void) {
  const char* input = "1.23456789012345678901234567890119997e-40";
  char* end;
  real_t x = real_parse(input, &end);
  if (*end || x != REAL_C(1.23456789012345678901234567890119997e-40)) return 1;
  if (strcmp(REAL_TEXT(x), input) || !real_isfinite(real_parse("1e4000", &end)) || *end ||
      !(real_parse("1e-4000", &end) > 0.) || *end)
    return 1;
  if (!strcmp(REAL_TEXT(-REAL_MAX), "null") || !strcmp(REAL_TEXT(REAL_TRUE_MIN), "null") ||
      strcmp(REAL_TEXT(NAN), "null"))
    return 1;
  real_t fields[2];
  return real_read_row("1.2 -3e-4 # bias", fields, 2) != 2 || fields[0] != REAL_C(1.2) || fields[1] != -REAL_C(3.e-4) ||
         real_read_row("1.0x 3", fields, 2) != -1 || real_read_row("1 2 3", fields, 2) != -1 ||
         real_read_row("1 inf", fields, 2) != -1;
}

/** Both table readers must preserve all finite output, including signed
 * zero, the smallest subnormal and the transition to normal numbers. */
static int decimal_boundaries(void) {
  const real_t values[] = {0.,
                           -0.,
                           REAL_TRUE_MIN,
                           -REAL_TRUE_MIN,
                           real_nextafter(REAL_MIN, 0.),
                           REAL_MIN,
                           real_nextafter(REAL_MIN, 1.),
                           -REAL_MAX,
                           REAL_MAX};
  const char* invalid[] = {"1e-6000", "-1e-6000", "1e6000", "-1e6000", "nan", "inf"};
  FILE* stream = tmpfile();
  if (!stream) return 1;
  int failed = 0;
  for (size_t i = 0; i < sizeof values / sizeof *values; ++i) {
    const char* decimal = REAL_TEXT(values[i]);
    real_t parsed;
    if (fprintf(stream, "%s\n", decimal) < 0 || real_read_row(decimal, &parsed, 1) != 1 ||
        memcmp(&parsed, &values[i], sizeof parsed)) {
      fprintf(stderr, "Could not round-trip %s as a decimal row\n", decimal);
      failed = 1;
      break;
    }
  }
  for (size_t i = 0; i < sizeof invalid / sizeof *invalid; ++i) {
    real_t parsed;
    if (fprintf(stream, "%s\n", invalid[i]) < 0 || real_read_row(invalid[i], &parsed, 1) >= 0) failed = 1;
  }
  rewind(stream);
  for (size_t i = 0; !failed && i < sizeof values / sizeof *values; ++i) {
    real_t parsed;
    if (real_read(stream, &parsed) || memcmp(&parsed, &values[i], sizeof parsed)) failed = 1;
  }
  for (size_t i = 0; !failed && i < sizeof invalid / sizeof *invalid; ++i) {
    const real_t unchanged = 1.;
    real_t parsed = unchanged;
    if (!real_read(stream, &parsed) || parsed != unchanged) failed = 1;
  }
  fclose(stream);
  return failed;
}

static int replay_precision(void) {
  /* At REPORT_DIGITS == __FLT128_DECIMAL_DIG__ (36), decimal formatting is
   * lossless for finite binary128 values, so both inputs come back unchanged. */
  real_t up = REAL_C(1.234567890123456789012345678901279);
  real_t down = -REAL_C(1.234567890123456789012345678901221e-40);
  real_t invalid = INFINITY;
  if (real_round_for_output(&up) || up != REAL_C(1.234567890123456789012345678901279) || real_round_for_output(&down) ||
      down != -REAL_C(1.234567890123456789012345678901221e-40) || !real_round_for_output(&invalid) ||
      !real_isinf(invalid) || !real_round_for_output(NULL))
    return 1;
  real_t repeated = up;
  return real_round_for_output(&repeated) || repeated != up;
}

static int primordial_table(void) {
  /* The two archived wavenumbers coincide after rounding to binary64. */
  FILE* file = fopen(PRECISION_TABLE, "r");
  if (!file) return 1;
  cmb_primordial_t table = {0};
  int failed = cmb_primordial_read(file, &table);
  fclose(file);
  int bad = failed || table.node_count != 2 || table.rows[0].k != REAL_C(1.0000000000000000000000000000001) ||
            table.rows[1].k != REAL_C(1.0000000000000000000000000000002);
  cmb_primordial_release(&table);
  return bad;
}

static int spectrum(void) {
  /* A tilt of 1/2 at twice the pivot gives sqrt(2). A constant source
   * over one octave of k gives C_ell = 4 pi log(2) for unit power. */
  const camb_initial_power_law_t law = {.scalar_amplitude = 1.,
                                        .scalar_index = 1.5,
                                        .scalar_pivot = .5,
                                        .tensor_pivot = .5,
                                        .tensor_normalization = CAMB_TENSOR_AMPLITUDE};
  real_t scalar, tensor;
  if (camb_initial_power_law(&law, 1., &scalar, &tensor) || !near(scalar, real_sqrt(2.)) || tensor) return 1;
  const real_t k[] = {1., scalar, 2.};
  const transfer_power_t power[] = {
      {.scalar = 1., .gr_scalar = 1.}, {.scalar = 1., .gr_scalar = 1.}, {.scalar = 1., .gr_scalar = 1.}};
  const camb_mode_transfer_t transfer[] = {{.t = 1.}, {.t = 1.}, {.t = 1.}};
  camb_power_grid_t grid = {0};
  angular_result_t result;
  const int quadrupole = 2;
  const size_t count = sizeof k / sizeof *k;
  int failed =
      camb_scalar_power_grid(0., k, power, count, &grid) ||
      camb_integrate_spectra(&grid, quadrupole, data.units.cmb_temperature_kelvin, transfer, NULL, &result, NULL);
  camb_power_grid_release(&grid);
  if (failed || !near(result.gr_cl.tt, data.math.four_pi * real_log(2.))) return 1;
  if (strcmp(REAL_TEXT(result.gr_cl.tt), "8.71034436121440852200275559295045583")) return 1;
  return 0;
}

int main(int argc, char** argv) {
  static const test_case_t cases[] = {
      TEST_CASE(arithmetic),         TEST_CASE(integrator),       TEST_CASE(physical_constants), TEST_CASE(decimal_io),
      TEST_CASE(decimal_boundaries), TEST_CASE(replay_precision), TEST_CASE(primordial_table),   TEST_CASE(spectrum)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
