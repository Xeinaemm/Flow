/* DarkEnergyInterface, DarkEnergyFluid and DarkEnergyPPF in CAMB.
 * Copyright Antony Lewis and contributors. See LICENSE-CAMB. */
#include <camb/camb_dark_energy.h>
#include <camb/camb_quintessence.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/** Owned spline table of the equation of state and scaled dark energy density in log scale factor. */
struct camb_dark_energy_table {
  size_t count;
  int crosses;
  real_t wa;
  real_t *w, *curvature, *density, *density_curvature;
  real_t log_a[];
};

camb_dark_energy_table_t* camb_dark_energy_table_create(const real_t* a, const real_t* w, size_t count) {
  enum { columns = 5 };
  camb_dark_energy_table_t* table;
  if (!a || !w || count < 2 || count > (SIZE_MAX - sizeof *table) / columns / sizeof(real_t) ||
      !real_isfinite(a[count - 1]) || real_fabs(a[count - 1] - 1.) > CAMB_DARK_ENERGY_TABLE_END_TOLERANCE)
    return NULL;
  table = malloc(sizeof *table + columns * count * sizeof(real_t));
  if (!table) return NULL;
  table->count = count;
  real_t* x = table->log_a;
  table->w = x + count;
  table->curvature = table->w + count;
  table->density = table->curvature + count;
  table->density_curvature = table->density + count;

  int above = 0, below = 0;
  for (size_t i = 0; i < count; ++i) {
    if (!(a[i] > 0.) || !real_isfinite(a[i]) || !real_isfinite(w[i])) goto fail;
    x[i] = real_log(a[i]);
    table->w[i] = w[i];
    above |= w[i] > -1.;
    below |= w[i] < -1.;
  }
  table->crosses = above && below;
  real_t* curvature = table->curvature;
  if (camb_natural_spline(x, table->w, count, curvature)) goto fail;
  /* Integrate from today to retain accuracy near the normalization point.
   * The integrand for log(a^4 rho) is 1 - 3 w, in log a. */
  table->density[count - 1] = 0.;
  for (size_t j = count - 1; j > 0; --j) {
    size_t i = j - 1;
    real_t width = x[j] - x[i];
    real_t area = equation_spline_integral(width, w[i], w[j], curvature[i], curvature[j]);
    table->density[i] = table->density[j] + (3. * area - width);
  }
  if (camb_natural_spline(x, table->density, count, table->density_curvature)) goto fail;
  size_t last = count - 1;
  real_t width = x[last] - x[last - 1];
  table->wa = -equation_spline_derivative(width, -x[last - 1] / width, w[last - 1], w[last], curvature[last - 1],
                                          curvature[last]);
  if (real_isfinite(table->wa)) return table;
fail:
  free(table);
  return NULL;
}

void camb_dark_energy_table_free(camb_dark_energy_table_t* table) { free(table); }

camb_dark_energy_table_t* camb_dark_energy_table_read(FILE* stream) {
  if (!stream) return NULL;
  enum { initial_capacity = 64, fields = 2 };
  size_t capacity = initial_capacity, count = 0;
  real_t* axis = malloc(fields * capacity * sizeof *axis);
  char* line = malloc(CLI_FILE_READ_MAX + 1);
  camb_dark_energy_table_t* table = NULL;
  if (!axis || !line) goto done;
  for (;;) {
    int ch;
    size_t n = 0;
    while ((ch = fgetc(stream)) != EOF && ch != '\n') {
      if (!ch || n == CLI_FILE_READ_MAX) goto done;
      line[n++] = (char)ch;
    }
    line[n] = '\0';
    static const char bom[] = "\xef\xbb\xbf";
    size_t offset = !count && !strncmp(line, bom, sizeof bom - 1) ? sizeof bom - 1 : 0;
    real_t row[fields];
    int used = real_read_row(line + offset, row, fields);
    if (used) {
      if (used != fields) goto done;
      if (count == capacity) {
        if (capacity > SIZE_MAX / 2 / fields / sizeof *axis) goto done;
        real_t* larger = realloc(axis, 2 * fields * capacity * sizeof *axis);
        if (!larger) goto done;
        axis = larger;
        memmove(axis + 2 * capacity, axis + capacity, count * sizeof *axis);
        capacity *= 2;
      }
      axis[count] = row[0];
      axis[capacity + count] = row[1];
      ++count;
    }
    if (ch == EOF) break;
  }
  if (!ferror(stream)) table = camb_dark_energy_table_create(axis, axis + capacity, count);
done:
  free(axis);
  free(line);
  return table;
}

const char* camb_dark_energy_name(camb_dark_energy_kind_t kind) {
  switch (kind) {
    case CAMB_DE_AUTO:
      return "auto";
    case CAMB_DE_FLUID:
      return "fluid";
    case CAMB_DE_PPF:
      return "ppf";
    case CAMB_DE_AXION:
      return "axion";
    case CAMB_DE_QUINTESSENCE:
      return "quintessence";
    case CAMB_DE_LAMBDA:
      return "lambda";
  }
  return "unknown";
}

/** CAMB's radiation-era frequency estimate follows Eq. 30 in
 * arXiv:1806.10608. Cancel equal powers of (1-cos theta_i) before
 * evaluation to keep the small-displacement limit finite.
 * @param a_c Transition scale factor.
 * @param theta Initial field angle in radians.
 * @param n Potential index.
 * @param omega_gamma Present physical photon density Omega_gamma h².
 * @return Estimated oscillation frequency in inverse Mpc.
 */
static real_t axion_frequency(real_t a_c, real_t theta, real_t n, real_t omega_gamma) {
  const real_t onset_fraction = REAL_RATIO(7, 8);
  const real_t radiation_expansion = .5;
  real_t radiation = omega_gamma * (1. + NEUTRINO_STANDARD_NEFF * NEUTRINO_PHOTON_DENSITY_RATIO);
  real_t inverse_time = 2. * HUBBLE100_OVER_C_MPC_INV * real_sqrt(radiation) / (a_c * a_c);
  real_t normalization =
      real_sqrt((1. - onset_fraction) * (6. * radiation_expansion + 2.) * theta / (n * real_sin(theta)));
  real_t cycle = MATH_SQRT_PI * real_tgamma((n + 1.) / (2. * n)) / real_tgamma(1. + .5 / n);
  real_t tilt = .5 * (REAL_C(1.) / n - 1.);
  return inverse_time * normalization * cycle * real_pow(2., -(n * n + 1.) / (2. * n)) * real_pow(3., tilt) *
         real_pow(a_c, 3. - 6. / (n + 1.)) * real_pow(1. + real_pow(a_c, 6. * n / (n + 1.)), tilt);
}

/** Fix the present axion abundance, frequency and transition coefficients.
 * @param axion Axion field settings.
 * @param omega_de Present physical dark energy density.
 * @param omega_gamma Present physical photon density.
 * @param other_at_transition Non-dark-energy density at transition in critical units for h = 1.
 * @param model Selected model whose axion coefficients are updated.
 * @return Zero on success and nonzero on failure.
 */
static int init_axion(const camb_axion_options_t* axion, real_t omega_de, real_t omega_gamma,
                      real_t other_at_transition, camb_dark_energy_t* model) {
  if (!(omega_de > 0.) || !(omega_gamma > 0.) || !(other_at_transition > 0.)) return 1;
  real_t a_c = equation_scale_factor(axion->redshift);
  real_t exponent = 3. * (1. + axion->w_n);
  real_t transition = real_pow(a_c, exponent);
  real_t ratio = 2. * axion->fraction / (1. - axion->fraction);
  model->axion.fraction_today = ratio * (other_at_transition + omega_de) / omega_de * transition / (1. + transition);
  model->axion.w_n = axion->w_n;
  model->axion.exponent = exponent;
  model->axion.transition_power = transition;
  if (axion->w_n < CAMB_DARK_ENERGY_AXION_STIFF_LIMIT) {
    real_t n = real_round((1. + axion->w_n) / (1. - axion->w_n));
    model->axion.index = n;
    model->axion.frequency_mpc_inv = axion_frequency(a_c, axion->angle, n, omega_gamma);
  }
  return !(transition > 0.) || !real_isfinite(model->axion.fraction_today) ||
         !real_isfinite(model->axion.frequency_mpc_inv);
}

int camb_dark_energy_select(const camb_dark_energy_options_t* options, real_t w0, real_t wa, camb_dark_energy_t* out) {
  if (!out || !real_isfinite(w0) || !real_isfinite(wa)) return 1;
  camb_dark_energy_t model = {.w0 = w0, .wa = wa, .sound_speed2 = 1.};
  if (options) {
    model.kind = options->kind;
    model.table = options->table;
    model.sound_speed2 = options->sound_speed2;
  }
  if (model.kind == CAMB_DE_QUINTESSENCE) {
    if (model.table || !camb_quintessence_valid(&options->quintessence)) return 1;
    model.w0 = -1.;
    model.wa = 0.;
    model.sound_speed2 = 1.;
    *out = model;
    return 0;
  }
  if (model.kind == CAMB_DE_AXION) {
    const camb_axion_options_t* axion = &options->axion;
    if (model.table) return 1;
    if (!(axion->fraction >= 0. && axion->fraction < 1.) || !(axion->w_n >= 0. && axion->w_n <= 1.) ||
        !(axion->redshift > 0.) || !real_isfinite(axion->redshift) || !(axion->angle > 0. && axion->angle < MATH_PI))
      return 1;
    model.w0 = -1.;
    model.wa = 0.;
    if (axion->fraction == 0.) model.kind = CAMB_DE_LAMBDA;
    *out = model;
    return 0;
  }
  if (model.kind < CAMB_DE_AUTO || model.kind > CAMB_DE_PPF || !(model.sound_speed2 >= 0.) ||
      !real_isfinite(model.sound_speed2))
    return 1;
  int needs_ppf;
  if (model.table) {
    const camb_dark_energy_table_t* table = model.table;
    model.w0 = table->w[table->count - 1];
    model.wa = table->wa;
    needs_ppf = table->crosses;
  } else {
    if (!(w0 + wa <= 0.)) return 1;
    real_t threshold = CAMB_DARK_ENERGY_PPF_THRESHOLD;
    needs_ppf = wa != 0. && (w0 < threshold || w0 + wa < threshold);
  }
  if (model.kind == CAMB_DE_AUTO) model.kind = needs_ppf ? CAMB_DE_PPF : CAMB_DE_FLUID;
  if ((model.kind == CAMB_DE_FLUID && needs_ppf) || (model.kind == CAMB_DE_PPF && model.sound_speed2 != 1.)) return 1;
  if (!model.table && wa == 0. && real_fabs(1. + w0) < CAMB_DARK_ENERGY_MINIMUM_ENTHALPY) {
    model.kind = CAMB_DE_LAMBDA;
    model.w0 = -1.;
  }
  *out = model;
  return 0;
}

/** Limit the time step using the contribution of the equation of state to the expansion.
 * @param table Log-scale-factor spline and its integrated log density.
 * @param background Present dark energy density and remaining scaled density callback.
 * @return Tightest conformal step at any table knot in Mpc, or zero on an invalid expansion.
 */
static real_t table_step(const camb_dark_energy_table_t* table, const camb_dark_energy_background_t* background) {
  const real_t change = CAMB_DARK_ENERGY_TABLE_MAX_CHANGE;
  const real_t floor = CAMB_DARK_ENERGY_TABLE_CHANGE_FLOOR;
  real_t step = INFINITY;
  for (size_t i = 0; i < table->count; ++i) {
    real_t a = real_exp(table->log_a[i]);
    real_t dark = background->omega_de * real_exp(table->density[i]);
    real_t total = dark + background->other_scaled(background->context, a);
    if (!(total > 0.)) return 0.;
    real_t fraction = real_fabs(dark / total);
    real_t dlog_a = real_sqrt(change / real_fmax(fraction * real_fabs(table->curvature[i]), floor));
    if (!i) {
      /* Below the first knot CAMB holds w constant. Resolve the slope change there. */
      real_t width = table->log_a[1] - table->log_a[0];
      real_t slope =
          equation_spline_derivative(width, 0., table->w[0], table->w[1], table->curvature[0], table->curvature[1]);
      dlog_a = real_fmin(dlog_a, change / real_fmax(fraction * real_fabs(slope), floor));
    }
    real_t deta_da = (LIGHT_SPEED_KM_S / HUBBLE_100_KM_S_MPC) / real_sqrt(total);
    step = real_fmin(step, dlog_a * a * deta_da);
  }
  return step;
}

int camb_dark_energy_init(const camb_dark_energy_options_t* options, real_t w0, real_t wa,
                          const camb_dark_energy_background_t* background, camb_dark_energy_t* out) {
  camb_dark_energy_t model;
  if (!out || camb_dark_energy_select(options, w0, wa, &model)) return 1;
  if (model.table) {
    if (!background || !background->other_scaled) return 1;
    model.table_step_mpc = table_step(model.table, background);
    if (!(model.table_step_mpc > 0.)) return 1;
  } else if (model.kind == CAMB_DE_QUINTESSENCE) {
    model.field = camb_quintessence_create(&options->quintessence, background, &model.peak);
    if (!model.field) return 1;
  } else if (model.kind == CAMB_DE_AXION) {
    if (!background || !background->other_scaled) return 1;
    real_t ac = equation_scale_factor(options->axion.redshift), ac2 = ac * ac;
    real_t density = background->other_scaled(background->context, ac) / (ac2 * ac2);
    if (init_axion(&options->axion, background->omega_de, background->omega_gamma, density, &model)) return 1;
  }
  *out = model;
  return 0;
}

void camb_dark_energy_release(camb_dark_energy_t* model) {
  if (model) {
    camb_quintessence_free(model->field);
    *model = (camb_dark_energy_t){0};
  }
}

real_t camb_dark_energy_density(const camb_dark_energy_t* model, real_t a) {
  if (!model || !(a >= 0. && a <= 1.)) return NAN;
  if (model->kind == CAMB_DE_QUINTESSENCE) return camb_quintessence_at(model->field, a).density;
  if (a == 0. || a == 1.) return a;
  if (model->kind == CAMB_DE_LAMBDA) return (a * a) * (a * a);
  if (model->kind == CAMB_DE_AXION) {
    real_t power = real_pow(a, model->axion.exponent);
    real_t ratio = model->axion.fraction_today * (1. - power) / (power + model->axion.transition_power);
    return (a * a) * (a * a) * (1. + ratio);
  }
  const camb_dark_energy_table_t* table = model->table;
  if (!table) return equation_cpl_density_scaled_a4(a, model->w0, model->wa);
  real_t point = real_log(a);
  if (point <= table->log_a[0])
    return real_exp(table->density[0] + (1. - 3. * table->w[0]) * (point - table->log_a[0]));
  return real_exp(camb_spline_value(table->log_a, table->density, table->density_curvature, table->count, point));
}

/** Evaluate the axion pressure and its scale-dependent effective sound speed.
 * @param model Initialized axion model.
 * @param a Scale factor normalized to one today.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @return Perturbation coefficients at this epoch and mode.
 */
static camb_dark_energy_state_t axion_state(const camb_dark_energy_t* model, real_t a, real_t k) {
  real_t power = real_pow(a, model->axion.exponent);
  real_t transition = model->axion.transition_power;
  real_t progress = power / (power + transition);
  real_t today = model->axion.fraction_today;
  real_t fraction = today * (1. + transition) / (power + transition + today * (1. - power));
  real_t enthalpy = (1. + model->axion.w_n) * progress * fraction;
  real_t sound = 1.;
  if (model->axion.index > 0.) {
    real_t frequency = model->axion.frequency_mpc_inv;
    real_t scale = 2. * real_pow(a, 2. - 6. * model->axion.w_n) * frequency * frequency;
    sound = equation_axion_sound_speed2(model->axion.index, scale, k);
  }
  return (camb_dark_energy_state_t){.w = enthalpy - 1.,
                                    .enthalpy = enthalpy,
                                    .sound_speed2 = sound,
                                    .derivative = model->axion.exponent * (1. - progress * (2. - fraction))};
}

camb_dark_energy_state_t camb_dark_energy_state(const camb_dark_energy_t* model, real_t a, real_t k) {
  if (!model || !(a > 0. && a <= 1.) || !(k >= 0.) || !real_isfinite(k))
    return (camb_dark_energy_state_t){NAN, NAN, NAN, NAN};
  if (model->kind == CAMB_DE_QUINTESSENCE) {
    real_t enthalpy = camb_quintessence_at(model->field, a).enthalpy;
    return (camb_dark_energy_state_t){.w = enthalpy - 1., .enthalpy = enthalpy, .sound_speed2 = 1.};
  }
  if (model->kind == CAMB_DE_AXION) return axion_state(model, a, k);
  const camb_dark_energy_table_t* table = model->table;
  real_t w, derivative = 0.;
  if (!table) {
    w = equation_cpl_w(a, model->w0, model->wa);
    derivative = -model->wa * a;
  } else {
    real_t point = real_log(a);
    const real_t* x = table->log_a;
    if (point <= x[0])
      w = table->w[0];
    else if (point >= x[table->count - 1])
      w = table->w[table->count - 1];
    else {
      size_t i = camb_spline_interval(x, table->count, point);
      real_t width = x[i + 1] - x[i], t = (point - x[i]) / width;
      w = equation_spline_value(width, t, table->w[i], table->w[i + 1], table->curvature[i], table->curvature[i + 1]);
      derivative = equation_spline_derivative(width, t, table->w[i], table->w[i + 1], table->curvature[i],
                                              table->curvature[i + 1]);
    }
  }
  return (camb_dark_energy_state_t){
      .w = w, .enthalpy = 1. + w, .sound_speed2 = model->sound_speed2, .derivative = derivative};
}

void camb_dark_energy_fluid_rhs(camb_dark_energy_kind_t kind, const camb_dark_energy_state_t* state, real_t hubble,
                                real_t k, real_t z, real_t delta, real_t velocity, real_t* delta_dot,
                                real_t* velocity_dot) {
  real_t enthalpy = state->enthalpy, sound = state->sound_speed2;
  real_t expansion = 3. * hubble * velocity / k;
  if (kind == CAMB_DE_AXION) {
    *delta_dot = -3. * hubble * (sound - state->w) * (delta + expansion) - k * (velocity + enthalpy * z) -
                 hubble * state->derivative * expansion;
    *velocity_dot = hubble * (3. * sound - 1. + state->derivative) * velocity + k * sound * delta;
  } else {
    *delta_dot = -3. * hubble * (sound - state->w) * (delta + enthalpy * expansion) - enthalpy * k * (velocity + z) -
                 hubble * state->derivative * expansion;
    *velocity_dot = 0.;
    if (real_fabs(enthalpy) > CAMB_DARK_ENERGY_MINIMUM_ENTHALPY)
      *velocity_dot = hubble * (3. * sound - 1.) * velocity + k * sound * delta / enthalpy;
  }
}
