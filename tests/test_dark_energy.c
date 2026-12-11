/* Independent analytic checks of the equation of state and closure. */
#include <camb/camb_dark_energy.h>
#include <camb/camb_quintessence.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <helpers/test_cases.h>

static int near_value(real_t x, real_t expected) {
  const real_t tolerance = REAL_C(2.e-30);
  if (real_fabs(x - expected) <= tolerance * real_fmax(1., real_fabs(expected))) return 1;
  fprintf(stderr, "Got %s, expected %s\n", REAL_TEXT(x), REAL_TEXT(expected));
  return 0;
}

static int table_integral(void) {
  /* w = w0 + slope ln(a) has an exactly quadratic log density at knots. */
  const real_t w0 = -REAL_C(.8), slope = REAL_C(.04);
  const real_t a[] = {REAL_C(.1), REAL_C(.35), REAL_C(.5), REAL_C(.8), 1.};
  enum { knots = sizeof a / sizeof *a };
  real_t w[knots];
  for (size_t i = 0; i < knots; ++i) w[i] = w0 + slope * real_log(a[i]);
  camb_dark_energy_table_t* table = camb_dark_energy_table_create(a, w, knots);
  if (!table) return 1;
  int rc = 1;
  camb_dark_energy_options_t options = {.table = table, .sound_speed2 = .5};
  camb_dark_energy_t model;
  if (camb_dark_energy_select(&options, -1., 0., &model) || model.kind != CAMB_DE_FLUID ||
      !near_value(model.wa, -slope) || !near_value(model.w0, w0))
    goto done;
  for (size_t i = 0; i < knots; ++i) {
    real_t x = real_log(a[i]);
    real_t expected = real_exp(x * (1. - 3. * w0 - 1.5 * slope * x));
    if (!near_value(camb_dark_energy_density(&model, a[i]), expected)) goto done;
  }
  const real_t sample = REAL_C(.42);
  camb_dark_energy_state_t state = camb_dark_energy_state(&model, sample, 0.);
  if (!near_value(state.w, w0 + slope * real_log(sample)) || !near_value(state.derivative, slope) ||
      state.sound_speed2 != options.sound_speed2)
    goto done;
  /* Constant continuation to the radiation era. */
  real_t earlier = a[0] / 2.;
  state = camb_dark_energy_state(&model, earlier, 0.);
  real_t ratio = camb_dark_energy_density(&model, earlier) / camb_dark_energy_density(&model, a[0]);
  rc = state.w != w[0] || state.derivative != 0. || !near_value(ratio, real_pow(.5, 1. - 3. * w[0]));
done:
  camb_dark_energy_table_free(table);
  return rc;
}

static int closure(void) {
  const real_t w0 = -REAL_C(.9), wa = -REAL_C(.2);
  camb_dark_energy_t de;
  if (camb_dark_energy_select(NULL, -1., 0., &de) || de.kind != CAMB_DE_LAMBDA ||
      camb_dark_energy_select(NULL, w0, wa, &de) || de.kind != CAMB_DE_PPF)
    return 1;
  camb_dark_energy_options_t options = {.kind = CAMB_DE_FLUID, .sound_speed2 = 1.};
  if (!camb_dark_energy_select(&options, w0, wa, &de)) return 1;
  options.kind = CAMB_DE_PPF;
  options.sound_speed2 = .5;
  if (!camb_dark_energy_select(&options, w0, wa, &de)) return 1;
  options.kind = CAMB_DE_AUTO;
  options.sound_speed2 = 0.;
  if (camb_dark_energy_select(&options, w0, 0., &de) || de.kind != CAMB_DE_FLUID) return 1;
  const real_t a = REAL_C(.3), k = REAL_C(.05), expansion = REAL_C(.001);
  /* Above the quasi-static threshold Gamma must still relax to the same
   * nonzero value. The low-k branch retains its original growth rate. */
  const real_t source = REAL_C(.1), gamma = REAL_C(.002);
  const real_t low = 3., high = 100., cap = 31.;
  real_t stationary = source / ((1. + high) * (1. + high));
  if (!near_value(equation_ppf_gamma_dot(expansion, low, source, gamma),
                  expansion * (source / (1. + low) - (1. + low) * gamma)) ||
      !near_value(equation_ppf_gamma_dot(expansion, high, source, gamma), expansion * cap * (stationary - gamma)) ||
      equation_ppf_gamma_dot(expansion, high, source, stationary) != 0.)
    return 1;
  const real_t velocity = REAL_C(.03);
  camb_dark_energy_state_t state = camb_dark_energy_state(&de, a, k);
  real_t delta_dot, velocity_dot;
  camb_dark_energy_fluid_rhs(de.kind, &state, expansion, k, 0., 0., velocity, &delta_dot, &velocity_dot);
  return !near_value(velocity_dot, -expansion * velocity) ||
         !near_value(delta_dot, (1. + w0) * velocity * (9. * expansion * expansion * w0 / k - k));
}

static real_t scaled_test_density(const void* context, real_t a) {
  const real_t* density = context;
  return *density * (a * a) * (a * a);
}

static int axion_response(void) {
  const real_t omega_de = REAL_C(.31), omega_gamma = REAL_C(2.5e-5);
  const real_t other_at_zc = REAL_C(7.e9);
  const camb_dark_energy_background_t background = {omega_de, omega_gamma, scaled_test_density, &other_at_zc};
  camb_dark_energy_options_t options = {
      .kind = CAMB_DE_AXION, .axion = {.w_n = .5, .fraction = REAL_C(.05), .redshift = 3000., .angle = REAL_C(2.5)}};
  camb_dark_energy_t de;
  if (camb_dark_energy_init(&options, -1., 0., &background, &de) || de.kind != CAMB_DE_AXION ||
      !near_value(camb_dark_energy_density(&de, 1.), 1.))
    return 1;
  real_t ac = equation_scale_factor(options.axion.redshift);
  real_t large_k = REAL_C(1.e20);
  camb_dark_energy_state_t large = camb_dark_energy_state(&de, ac, large_k);
  camb_dark_energy_state_t small = camb_dark_energy_state(&de, ac, 0.);
  if (!near_value(small.sound_speed2, options.axion.w_n) || !near_value(large.sound_speed2, 1.) ||
      small.enthalpy != large.enthalpy)
    return 1;
  /* The normalized oscillating part is 1/2 of its initial plateau at ac.
   * In CAMB the constant term in the normalization includes all of omega_de. */
  real_t oscillating =
      omega_de * de.axion.fraction_today * (1. + de.axion.transition_power) / (2. * de.axion.transition_power);
  real_t fraction = oscillating / (other_at_zc + omega_de + oscillating);
  if (!near_value(fraction, options.axion.fraction)) return 1;
  /* Verify continuity and the momentum derivative without differencing w+1
   * near zero. The truncation error here scales as step squared. */
  const real_t step = REAL_C(1.e-10), tolerance = REAL_C(1.e-17);
  real_t before = ac * real_exp(-step), after = ac * real_exp(step);
  real_t dlogrho = real_log(camb_dark_energy_density(&de, after) / camb_dark_energy_density(&de, before)) / (2. * step);
  real_t dlogh =
      real_log(camb_dark_energy_state(&de, after, 0.).enthalpy / camb_dark_energy_state(&de, before, 0.).enthalpy) /
      (2. * step);
  if (!(real_fabs(dlogrho - (1. - 3. * small.w)) < tolerance && real_fabs(dlogh - small.derivative) < tolerance))
    return 1;
  options.axion.fraction = 0.;
  return camb_dark_energy_init(&options, -1., 0., &background, &de) || de.kind != CAMB_DE_LAMBDA;
}

static real_t radiation_density(const void* context, real_t a) {
  (void)a;
  return *(const real_t*)context;
}

static int stationary_field(void) {
  /* At theta_i = 0 the field sits at the minimum of the potential. The
   * only background stress is the explicit constant vacuum component. */
  const real_t omega_de = REAL_C(.31), radiation = REAL_C(4.e-5);
  const camb_dark_energy_background_t background = {omega_de, radiation, radiation_density, &radiation};
  const real_t powers[] = {1., 2.5, 3.};
  const real_t starts[] = {REAL_C(1.e-7), .75};
  const size_t samples = 64;
  camb_dark_energy_options_t options = {.kind = CAMB_DE_QUINTESSENCE, .quintessence = CAMB_QUINTESSENCE_DEFAULTS};
  camb_quintessence_options_t* q = &options.quintessence;
  q->angle = 0.;
  q->lambda_fraction = .75;
  q->points = samples;
  for (size_t i = 0; i < sizeof powers / sizeof *powers; ++i) {
    q->n = powers[i];
    for (size_t j = 0; j < sizeof starts / sizeof *starts; ++j) {
      q->initial_a = starts[j];
      camb_dark_energy_t model;
      if (camb_dark_energy_init(&options, -1., 0., &background, &model)) return 1;
      const real_t a = .5 * (1. + q->initial_a), a2 = a * a;
      const real_t am = a * q->m * REDUCED_PLANCK_MASS_MPC_INV;
      real_t mass2 = q->n == 1. ? am * am : 0.;
      camb_quintessence_sample_t early = camb_quintessence_at(model.field, .5 * q->initial_a);
      camb_quintessence_sample_t state = camb_quintessence_at(model.field, a);
      real_t today = camb_dark_energy_density(&model, 1.);
      camb_dark_energy_release(&model);
      if (early.density != 0. || state.phi != 0. || state.phi_dot != 0. || state.a2_gradient != 0. ||
          state.enthalpy != 0. || !near_value(state.a2_mass_squared, mass2) ||
          !near_value(state.density, a2 * a2 * q->lambda_fraction) || !near_value(today, q->lambda_fraction))
        return 1;
    }
  }
  return 0;
}

static int invalid_inputs(void) {
  const real_t valid_axis[] = {.25, .5, 1.};
  const real_t invalid[][3] = {{0., .5, 1.}, {.5, .5, 1.}, {.5, .25, 1.}, {.25, .5, .75}, {.25, NAN, 1.}};
  const real_t w[] = {-1., -.75, -.5};
  for (size_t i = 0; i < sizeof invalid / sizeof *invalid; ++i) {
    camb_dark_energy_table_t* table = camb_dark_energy_table_create(invalid[i], w, 3);
    if (table) {
      camb_dark_energy_table_free(table);
      return 1;
    }
  }
  const real_t invalid_w[] = {-1., INFINITY, -.5};
  camb_dark_energy_table_t* table = camb_dark_energy_table_create(valid_axis, invalid_w, 3);
  if (table) {
    camb_dark_energy_table_free(table);
    return 1;
  }
  camb_dark_energy_t de;
  camb_dark_energy_options_t options = {.kind = CAMB_DE_AXION,
                                        .axion = {.w_n = .5, .fraction = 1., .redshift = 3000., .angle = .5 * MATH_PI}};
  return !camb_dark_energy_select(&options, -1., 0., &de) || !camb_dark_energy_select(NULL, -.5, 1., &de) ||
         !camb_dark_energy_select(NULL, NAN, 0., &de);
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {TEST_CASE(table_integral), TEST_CASE(closure), TEST_CASE(axion_response),
                               TEST_CASE(stationary_field), TEST_CASE(invalid_inputs)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
