/* HMcode growth and spherical collapse from CAMB halofit.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_hmcode.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <numerics/numerics_dop853.h>

static const real_t collapse_coefficients[CAMB_COLLAPSE_FITS][CAMB_HMCODE_COLLAPSE_COEFFS] =
    CAMB_HMCODE_COLLAPSE_VALUES;
static const real_t quadrature_gauss_nodes[GAUSS_HALF_NODES] = QUADRATURE_GAUSS_NODES_VALUES;
static const real_t quadrature_gauss_weights[GAUSS_HALF_NODES] = QUADRATURE_GAUSS_WEIGHTS_VALUES;

/** Apply Mead (2017) Eq. A3 to the growth deficits and fitted coefficients.
 * @param growth_deficit One minus the growth factor divided by a.
 * @param integral_deficit One minus the accumulated growth divided by a.
 * @param quantity Select the threshold or virial fit for density or growth.
 * @return Dimensionless correction polynomial.
 */
static real_t collapse_fit(real_t growth_deficit, real_t integral_deficit, camb_collapse_fit_t quantity) {
  const real_t* coefficients = collapse_coefficients[quantity];
  return coefficients[0] + growth_deficit * (coefficients[1] + growth_deficit * coefficients[2]) +
         integral_deficit * coefficients[3];
}

int camb_hmcode_collapse(real_t a, real_t growth, real_t accumulated_growth, real_t omega_m, real_t neutrino_fraction,
                         camb_hmcode_collapse_t* out) {
  camb_hmcode_collapse_t result;
  real_t growth_deficit, integral_deficit, log_matter;

  if (!out || !(a > 0.) || !real_isfinite(a) || !(growth > 0.) || !(accumulated_growth > 0.) || !(omega_m > 0.) ||
      !(neutrino_fraction >= 0. && neutrino_fraction < 1.))
    return 1;

  growth_deficit = 1. - growth / a;
  integral_deficit = 1. - accumulated_growth / a;
  log_matter = real_log10(omega_m);
  result.linear_threshold =
      CAMB_HMCODE_COLLAPSE_PREFACTOR * MATH_TWELVE_PI_TWO_THIRDS *
      (1. - CAMB_HMCODE_COLLAPSE_NU_COEFF * neutrino_fraction) *
      (1. + collapse_fit(growth_deficit, integral_deficit, CAMB_COLLAPSE_THRESHOLD_DENSITY) * log_matter +
       collapse_fit(growth_deficit, integral_deficit, CAMB_COLLAPSE_THRESHOLD_GROWTH));
  result.virial_overdensity =
      CAMB_HMCODE_EDS_VIRIAL_PI_SQUARED_FACTOR * MATH_PI_SQUARED *
      (1. + CAMB_HMCODE_VIRIAL_NU_COEFF * neutrino_fraction) *
      (1. + collapse_fit(growth_deficit, integral_deficit, CAMB_COLLAPSE_VIRIAL_DENSITY) * log_matter +
       collapse_fit(growth_deficit, integral_deficit, CAMB_COLLAPSE_VIRIAL_GROWTH) * log_matter * log_matter);
  if (!real_isfinite(result.linear_threshold) || !real_isfinite(result.virial_overdensity) ||
      result.linear_threshold <= 0. || result.virial_overdensity <= 0.)
    return 1;
  *out = result;
  return 0;
}

/** Evaluate the matter fraction and acceleration in units of H(a)^2.
 * @param model Cosmology and epoch for the HMcode calculation.
 * @param log_a Natural logarithm of the scale factor.
 * @param matter_fraction Matter density fraction at the requested epoch.
 * @param acceleration Acceleration divided by the scale factor and Hubble rate squared.
 * @return Zero on success and nonzero on failure.
 */
static int growth_background(const camb_halofit_cosmology_t* model, real_t log_a, real_t* matter_fraction,
                             real_t* acceleration) {
  real_t a = real_exp(log_a);
  real_t dark_energy = model->omega_de0 * real_exp(-3. * ((model->w + model->wa) * log_a + model->wa * (1. - a)));
  real_t curvature = (1. - model->omega_m0 - model->omega_de0) * a;
  real_t expansion = model->omega_m0 + dark_energy + curvature;
  real_t w = equation_cpl_w(a, model->w, model->wa);

  /* Densities are scaled by a^3. CAMB HMcode omits radiation here. */
  if (!(expansion > 0.) || !real_isfinite(expansion)) return 1;
  *matter_fraction = model->omega_m0 / expansion;
  *acceleration = -.5 * (*matter_fraction + (1. + 3. * w) * (dark_energy / expansion));
  return !real_isfinite(*acceleration);
}

/** Advance the linear growing mode, its logarithmic-time derivative and
 * the integral used in the spherical-collapse fit. */
enum growth_component { growing_mode, growth_rate, accumulated, growth_width };

/** Evolve the linear growing mode, its logarithmic-coordinate slope and accumulated growth.
 * @param context Background cosmology.
 * @param log_a Natural logarithm of the scale factor.
 * @param y Current three-component growth state.
 * @param dy Derivatives with respect to log scale factor.
 * @return Zero on success and nonzero on failure.
 */
static int growth_rhs(const void* context, real_t log_a, const real_t* y, real_t* dy) {
  real_t matter, acceleration;
  if (growth_background(context, log_a, &matter, &acceleration)) return 1;
  dy[growing_mode] = y[growth_rate];
  dy[growth_rate] = 1.5 * matter * y[growing_mode] - (1. + acceleration) * y[growth_rate];
  dy[accumulated] = y[growing_mode];
  return 0;
}

/** Integrate in log(a) from matter domination. Optional samples use the
 * continuous solution and do not initiate separate growth integrations.
 * @param model Cosmology and epoch for the HMcode calculation.
 * @param end Final log scale factor.
 * @param samples Optional dense output epochs and values.
 * @param state Output growth, log-coordinate slope and accumulated growth.
 * @return Zero on success and nonzero on failure.
 */
static int solve_growth(const camb_halofit_cosmology_t* model, real_t end, const dop853_samples_t* samples,
                        real_t* state) {
  const real_t initial = CAMB_HMCODE_GROWTH_INITIAL_A;
  const real_t begin = real_log(initial);
  real_t matter, acceleration;
  if (!(model->a >= initial && model->a <= 1.) || !(model->omega_m0 > 0.) || !(model->omega_de0 >= 0.) ||
      !real_isfinite(model->w) || !real_isfinite(model->wa) || growth_background(model, begin, &matter, &acceleration))
    return 1;

  real_t exponent = 1. - CAMB_HMCODE_INITIAL_GROWTH_DEFICIT * (1. - matter);
  state[growing_mode] = real_pow(initial, exponent);
  state[growth_rate] = exponent * state[growing_mode];
  /* CAMB fills the small missing early integral with g at the first node. */
  state[accumulated] = state[growing_mode];

  const real_t tolerance = CAMB_HMCODE_GROWTH_TOLERANCE;
  const real_t absolute_floor = tolerance * initial;
  const real_t absolute[growth_width] = {absolute_floor, absolute_floor, absolute_floor};
  const dop853_system_t system = {.dimension = growth_width,
                                  .rhs = growth_rhs,
                                  .context = model,
                                  .maximum_step = CAMB_HMCODE_GROWTH_MAX_LOG_STEP,
                                  .relative_tolerance = tolerance,
                                  .absolute_tolerance = absolute};
  dop853_result_t result;
  return dop853_solve(&system, begin, end, state, samples, &result) != DOP853_OK;
}

/** Combine the integrated epoch with its background matter fraction.
 * @param model Cosmology and epoch for the HMcode calculation.
 * @param log_a Natural logarithm of the scale factor.
 * @param state Integrated three-component growth state.
 * @param out Growth observables at the requested epoch.
 * @return Zero on success and nonzero on failure.
 */
static int growth_at(const camb_halofit_cosmology_t* model, real_t log_a, const real_t* state,
                     camb_hmcode_growth_t* out) {
  real_t matter, acceleration;
  if (!(state[growing_mode] > 0.) || !(state[accumulated] > 0.) ||
      growth_background(model, log_a, &matter, &acceleration))
    return 1;
  *out = (camb_hmcode_growth_t){state[growing_mode], state[accumulated], matter};
  return 0;
}

int camb_hmcode_growth(const camb_halofit_cosmology_t* model, camb_hmcode_growth_t* out) {
  real_t state[growth_width];
  if (!model || !out || !(model->a > 0.)) return 1;
  real_t end = real_log(model->a);
  return solve_growth(model, end, NULL, state) || growth_at(model, end, state, out);
}

/** Increasing formation-time knots and the growth factors used for the
 * Dolag concentration correction. All entries use the same normalization. */
struct formation_history {
  real_t log_start, log_step;
  real_t growth[CAMB_HMCODE_GROWTH_GRID_COUNT];
  real_t dolag, today;
};

/** Add the Dolag epoch to the ordered sampling points when needed. Earlier
 * HMcode fits also require growth at a=1, beyond the requested halo epoch.
 * @param model Cosmology and epoch for the HMcode calculation.
 * @param variant HMcode fitting prescription.
 * @param history Formation grid and auxiliary growth samples.
 * @param epoch Growth observables at the target epoch.
 * @return Zero on success and nonzero on failure.
 */
static int formation_history(const camb_halofit_cosmology_t* model, camb_hmcode_variant_t variant,
                             struct formation_history* history, camb_hmcode_growth_t* epoch) {
  enum { knots = CAMB_HMCODE_GROWTH_GRID_COUNT, capacity = knots + 1 };
  const real_t initial = CAMB_HMCODE_GROWTH_INITIAL_A;
  const real_t dolag = CAMB_HMCODE_DOLAG_CONCENTRATION_A;
  if (!model || !(model->a >= initial && model->a <= 1.)) return 1;
  const real_t log_a = real_log(model->a), log_dolag = real_log(dolag);
  const int correction = model->a > dolag;
  const real_t end = correction && variant < CAMB_HMCODE_2020 ? 0. : log_a;
  real_t times[capacity], values[capacity * growth_width], final[growth_width];
  size_t count = 0, extra = capacity;
  history->log_start = real_log(initial);
  history->log_step = (log_a - history->log_start) / (knots - 1);
  for (size_t i = 0; i < knots; ++i) {
    real_t x = i == knots - 1 ? log_a : history->log_start + i * history->log_step;
    if (correction && extra == capacity && log_dolag <= x) {
      extra = count;
      times[count++] = log_dolag;
    }
    times[count++] = x;
  }
  const dop853_samples_t samples = {count, times, values};
  if (solve_growth(model, end, &samples, final) || growth_at(model, log_a, values + (count - 1) * growth_width, epoch))
    return 1;
  if (end == 0.) history->today = final[growing_mode];
  if (correction) {
    if (extra >= count) return 1;
    history->dolag = values[extra * growth_width + growing_mode];
  }
  for (size_t i = 0; i < knots; ++i) {
    size_t index = i + (i >= extra);
    real_t growth = values[index * growth_width + growing_mode];
    if (!(growth > 0.) || (i && history->log_step > 0. && !(growth > history->growth[i - 1]))) return 1;
    history->growth[i] = growth;
  }
  return 0;
}

/** Integrate the NFW oscillatory tail from phase to infinity by parts.
 * @param phase Wavenumber times physical radius at the endpoint.
 * @param inverse_radius Reciprocal of the wavenumber times the sum of scale and endpoint radii.
 * @return Asymptotic contribution beyond the integration endpoint.
 */
static real_t nfw_tail(real_t phase, real_t inverse_radius) {
  const real_t cosine = real_cos(phase), sine = real_sin(phase);
  const real_t cycle[] = {cosine, sine, -cosine, -sine};
  const size_t terms = CAMB_HMCODE_NFW_TERMS;
  real_t coefficient = inverse_radius * inverse_radius, sum = 0.;

  for (size_t i = 0; i < terms; ++i) {
    sum += coefficient * cycle[i % 4];
    coefficient *= (i + REAL_C(2.)) * inverse_radius;
  }
  return sum;
}

/** Evaluate x/(1+x) sinc(q*x) at u=log(1+x).
 * @param u Logarithm of one plus radius in scale-radius units.
 * @param q Wavenumber times scale radius.
 * @return Logarithmic-radius integrand of the Fourier transform.
 */
static real_t nfw_log_integrand(real_t u, real_t q) {
  real_t phase = q * real_expm1(u);
  return -real_expm1(-u) * (phase == 0. ? 1. : real_sin(phase) / phase);
}

real_t camb_hmcode_nfw_window(real_t kr, real_t concentration) {
  const real_t tail_start = CAMB_HMCODE_NFW_TAIL_START;
  const real_t max_log_step = CAMB_HMCODE_NFW_MAX_LOG_STEP;
  const real_t small_mass_u = CAMB_HMCODE_NFW_SMALL_MASS_U;
  real_t upper, u = 0., q, norm, sum = 0.;

  if (!(kr >= 0.) || !real_isfinite(kr) || !(concentration > 0.) || !real_isfinite(concentration)) return NAN;
  if (kr == 0.) return 1.;
  /* The normalized profile tends to a truncated 1/r cusp as c tends to zero. */
  concentration = real_fmax(concentration, CAMB_HMCODE_MIN_CONCENTRATION);
  q = kr / concentration;
  upper = real_log1p(concentration);
  if (upper < small_mass_u)
    norm = upper * upper * (.5 + upper * (-REAL_C(1.) / 6. + upper * (REAL_C(1.) / 24. - upper / 120.)));
  else
    norm = upper + real_expm1(-upper);

  /*
   * Integrate in log radius to resolve the core. Once q(1+x) is large,
   * subtract the two asymptotic tails instead of resolving every oscillation.
   */
  if (kr >= tail_start) {
    real_t phase = real_fmax(0., tail_start - q);
    real_t inverse_start = REAL_C(1.) / real_fmax(tail_start, q);
    real_t inverse_end = REAL_C(1.) / (q + kr);

    if (real_isinf(q)) return 0.;
    sum = nfw_tail(phase, inverse_start) - nfw_tail(kr, inverse_end);
    upper = real_log1p(phase / q);
  }
  while (u < upper) {
    real_t phase_step = real_log1p(REAL_C(2.) / (q * real_exp(u)));
    real_t span = real_fmin(real_fmin(max_log_step, phase_step), upper - u);
    if (!(u + span > u)) return NAN;
    real_t half = .5 * span;
    real_t midpoint = u + half;

    for (size_t i = 0; i < GAUSS_HALF_NODES; ++i) {
      real_t offset = half * quadrature_gauss_nodes[i];
      sum += half * quadrature_gauss_weights[i] *
             (nfw_log_integrand(midpoint - offset, q) + nfw_log_integrand(midpoint + offset, q));
    }
    u += span;
  }
  return sum / norm;
}

real_t camb_hmcode_mass_function(real_t nu) {
  const real_t normalization = CAMB_HMCODE_ST_NORMALIZATION;
  const real_t ellipsoidal_collapse = CAMB_HMCODE_ST_ELLIPSOIDAL_Q;
  const real_t low_mass_exponent = CAMB_HMCODE_ST_EXPONENT_P;
  real_t peak;

  if (!(nu > 0.) || !real_isfinite(nu)) return NAN;
  peak = real_sqrt(ellipsoidal_collapse) * nu;
  return normalization * (1. + real_pow(peak, -2. * low_mass_exponent)) * real_exp(-.5 * peak * peak);
}

/** Effective feedback mass and stellar, gas and cold dark matter fractions at one epoch. */
struct feedback_profile {
  real_t mass_scale, star_fraction, gas_fraction, cdm_fraction;
};

/** Compute epoch-dependent gas-expulsion and stellar fractions.
 * @param model One-halo fit settings at the requested epoch.
 * @return Gas-expulsion mass, stellar fraction and baryon parameters.
 */
static struct feedback_profile feedback_profile(const camb_hmcode_one_halo_t* model) {
  real_t theta = model->log_agn_temperature - CAMB_HMCODE_FEEDBACK_THETA_REF;
  real_t star =
      (CAMB_HMCODE_FEEDBACK_STAR_0 - CAMB_HMCODE_FEEDBACK_STAR_THETA * theta) *
      real_pow(10., (CAMB_HMCODE_FEEDBACK_STAR_Z0 + CAMB_HMCODE_FEEDBACK_STAR_ZTHETA * theta) * model->redshift);
  real_t mass =
      real_pow(10., CAMB_HMCODE_FEEDBACK_MASS_0 + CAMB_HMCODE_FEEDBACK_MASS_THETA * theta +
                        (-CAMB_HMCODE_FEEDBACK_MASS_Z0 + CAMB_HMCODE_FEEDBACK_MASS_ZTHETA * theta) * model->redshift);

  star = real_fmin(star, model->baryon_fraction);
  return (struct feedback_profile){mass, star, model->baryon_fraction - star,
                                   1. - model->neutrino_fraction - model->baryon_fraction};
}

/** Evaluate x^2/(1+x^2), using inverse x on the high side.
 * @param ratio Smaller of x and its reciprocal.
 * @param inverse Nonzero if @p ratio contains the reciprocal.
 * @return Bounded dimensionless transition factor.
 */
static real_t squared_transition(real_t ratio, int inverse) {
  real_t squared = ratio * ratio;
  return (inverse ? 1. : squared) / (1. + squared);
}

/** Identify the HMcode branches calibrated by total-matter sigma8.
 * @param variant HMcode fitting prescription.
 * @return Nonzero for the 2015 and 2016 fits, zero otherwise.
 */
static int uses_sigma8_fit(camb_hmcode_variant_t variant) {
  return variant == CAMB_HMCODE_2015 || variant == CAMB_HMCODE_2016;
}

/** Apply CAMB's variant-dependent compensation at large scales.
 * @param variant HMcode fitting prescription.
 * @param k Wavenumber in h/Mpc.
 * @param scale Compensation wavenumber in h/Mpc.
 * @return Multiplier for dimensionless one-halo power.
 */
static real_t one_halo_damping(camb_hmcode_variant_t variant, real_t k, real_t scale) {
  if (variant == CAMB_HMCODE_VANILLA || scale == 0.) return 1.;
  if (uses_sigma8_fit(variant)) {
    real_t ratio = k / scale;
    return -real_expm1(-ratio * ratio);
  }
  real_t ratio = k >= scale ? scale / k : k / scale;
  return squared_transition(ratio * ratio, k >= scale);
}

real_t camb_hmcode_one_halo(const camb_hmcode_one_halo_t* model, const camb_hmcode_halo_t* halo, size_t count,
                            real_t k) {
  struct feedback_profile feedback = {0};
  real_t previous_nu = 0., previous = 0., integral = 0.;

  if (!model || !halo || count < 2 || !(k >= 0.) || !real_isfinite(k) || !(model->mean_density > 0.) ||
      !real_isfinite(model->mean_density) || !real_isfinite(model->bloating) || !(model->damping_k >= 0.) ||
      !real_isfinite(model->damping_k) || model->variant < CAMB_HMCODE_VANILLA ||
      model->variant > CAMB_HMCODE_FEEDBACK || !(model->neutrino_fraction >= 0. && model->neutrino_fraction < 1.))
    return NAN;
  if (model->variant == CAMB_HMCODE_FEEDBACK) {
    if (!(model->baryon_fraction >= 0. && model->baryon_fraction <= 1. - model->neutrino_fraction) ||
        !(model->redshift >= 0.) || !real_isfinite(model->redshift) || !real_isfinite(model->log_agn_temperature))
      return NAN;
    feedback = feedback_profile(model);
    if (!(feedback.mass_scale > 0.) || !real_isfinite(feedback.mass_scale) || !(feedback.star_fraction >= 0.))
      return NAN;
  }
  for (size_t i = 0; i < count; ++i) {
    real_t nu = halo[i].peak_height;
    real_t mass = halo[i].mass;
    real_t radius = halo[i].virial_radius;
    real_t power, window;

    if (!(nu > previous_nu) || !(mass > 0.) || !real_isfinite(mass) || !(radius > 0.) || !real_isfinite(radius))
      return NAN;
    window = camb_hmcode_nfw_window(k * radius * real_pow(nu, model->bloating), halo[i].concentration);
    if (model->variant == CAMB_HMCODE_FEEDBACK) {
      int above = mass >= feedback.mass_scale;
      real_t ratio = above ? feedback.mass_scale / mass : mass / feedback.mass_scale;
      real_t retained = squared_transition(ratio, above);
      window = window * (feedback.cdm_fraction + feedback.gas_fraction * retained) + feedback.star_fraction;
    }
    power = camb_hmcode_mass_function(nu) * window * window * mass;
    if (!real_isfinite(power)) return NAN;
    if (i) integral += .5 * (power + previous) * (nu - previous_nu);
    previous = power;
    previous_nu = nu;
  }
  if (model->variant == CAMB_HMCODE_2020 || model->variant == CAMB_HMCODE_FEEDBACK_BASELINE) {
    real_t cold = 1. - model->neutrino_fraction;
    integral *= cold * cold;
  }
  real_t volume = integral / model->mean_density;
  return volume * (k * k * k / MATH_TWO_PI_SQUARED) * one_halo_damping(model->variant, k, model->damping_k);
}

real_t camb_hmcode_halo_power(camb_hmcode_variant_t variant, const camb_hmcode_power_moments_t* moments, real_t k,
                              real_t linear, real_t wiggle, real_t one_halo) {
  const real_t min_damping = CAMB_HMCODE_MIN_DAMPING, max_damping = CAMB_HMCODE_MAX_DAMPING;
  real_t fraction, alpha, displacement, two_halo;

  if (variant < CAMB_HMCODE_VANILLA || variant > CAMB_HMCODE_FEEDBACK || !(k >= 0.) || !real_isfinite(k) ||
      !(linear >= 0.) || !real_isfinite(linear) || !(one_halo >= 0.) || !real_isfinite(one_halo))
    return NAN;
  if (k == 0.) return 0.;
  if (variant == CAMB_HMCODE_VANILLA || variant == CAMB_HMCODE_FEEDBACK_BASELINE || variant == CAMB_HMCODE_FEEDBACK)
    return linear + one_halo;
  if (!moments || !(moments->displacement >= 0.) || !real_isfinite(moments->displacement) ||
      !real_isfinite(moments->effective_index))
    return NAN;

  displacement = k * moments->displacement;
  switch (variant) {
    case CAMB_HMCODE_2015:
      if (!(moments->sigma8 > 0.) || !real_isfinite(moments->sigma8)) return NAN;
      fraction = CAMB_HMCODE_DAMPING_2015_FRAC * real_pow(moments->sigma8, CAMB_HMCODE_DAMPING_2015_POW);
      alpha = CAMB_HMCODE_DAMPING_2015_ALPHA0 * real_pow(CAMB_HMCODE_DAMPING_2015_BASE, moments->effective_index);
      break;
    case CAMB_HMCODE_2016:
      if (!(moments->displacement_100 >= 0.) || !real_isfinite(moments->displacement_100)) return NAN;
      fraction = CAMB_HMCODE_DAMPING_2016_FRAC * real_pow(moments->displacement_100, CAMB_HMCODE_DAMPING_2016_POW);
      alpha = CAMB_HMCODE_DAMPING_2016_ALPHA0 * real_pow(CAMB_HMCODE_DAMPING_2016_BASE, moments->effective_index);
      break;
    case CAMB_HMCODE_2020:
      if (!(moments->sigma8_cold > 0.) || !real_isfinite(moments->sigma8_cold) || !real_isfinite(wiggle)) return NAN;
      fraction = CAMB_HMCODE_DAMPING_2020_FRAC * real_pow(moments->sigma8_cold, CAMB_HMCODE_DAMPING_2020_POW);
      alpha = CAMB_HMCODE_DAMPING_2020_ALPHA0 * real_pow(CAMB_HMCODE_DAMPING_2020_BASE, moments->effective_index);
      break;
    default:
      return NAN;
  }
  fraction = real_fmin(max_damping, real_fmax(min_damping, fraction));
  alpha = real_fmin(CAMB_HMCODE_DAMPING_ALPHA_MAX, real_fmax(CAMB_HMCODE_DAMPING_ALPHA_MIN, alpha));

  if (variant == CAMB_HMCODE_2020) {
    real_t damping_k = CAMB_HMCODE_DAMPING_2020_K0 * real_pow(moments->sigma8_cold, CAMB_HMCODE_DAMPING_2020_KS8);
    real_t ratio = real_pow(k / damping_k, CAMB_HMCODE_DAMPING_2020_KEXP);
    /* Use the reciprocal to retain the large-k limit when ratio overflows. */
    real_t saturation = REAL_C(1.) / (1. + REAL_C(1.) / ratio);
    real_t dewiggled = linear + real_expm1(-displacement * displacement) * wiggle;
    two_halo = dewiggled * (1. - fraction * saturation);
  } else {
    real_t suppression = real_tanh(displacement / real_sqrt(fraction));
    two_halo = linear * (1. - fraction * suppression * suppression);
  }

  two_halo = real_fmax(0., two_halo);
  real_t larger = real_fmax(one_halo, two_halo);
  real_t smaller = real_fmin(one_halo, two_halo);
  if (larger == 0.) return 0.;
  return larger * real_pow(1. + real_pow(smaller / larger, alpha), REAL_C(1.) / alpha);
}

/** Choice of density or displacement integral for the HMcode smoothing filter. */
enum spectrum_moment { DENSITY_VARIANCE, DENSITY_SLOPE, DISPLACEMENT_VARIANCE };

/** Integrate one HMcode moment on CAMB's map from t in (0,1) to k.
 * @param power Linear power in (Mpc/h)³ on the HMcode grid.
 * @param radius Smoothing radius in Mpc/h.
 * @param moment Density variance, density slope or displacement variance.
 * @param out Converged moment.
 * @return Zero on convergence and one on invalid input or failed convergence.
 */
static int spectrum_moment(const camb_power_table_t* power, real_t radius, enum spectrum_moment moment, real_t* out) {
  const real_t tolerance = CAMB_HMCODE_TOPHAT_TOLERANCE;
  const size_t initial_cells = CAMB_HMCODE_TOPHAT_INITIAL_CELLS;
  const size_t maximum_cells = CAMB_HMCODE_TOPHAT_MAX_CELLS;
  real_t exponent = moment == DENSITY_SLOPE ? 2. : 3.;
  real_t minimum_k = camb_power_table_minimum_k(power);
  real_t scale = radius == 0. ? 1. : radius;
  /* The mapped wavenumber decreases with t, so the mode floor sets its upper
   * bound. */
  real_t upper = REAL_C(1.) / (1. + real_pow(minimum_k * scale, REAL_C(1.) / exponent));
  real_t previous = 0.;

  for (size_t cells = initial_cells; cells <= maximum_cells; cells *= 2) {
    real_t half = .5 * upper / cells, sum = 0.;

    for (size_t i = 0; i < cells; ++i) {
      real_t center = (REAL_C(2.) * i + REAL_C(1.)) * half;

      for (size_t j = 0; j < GAUSS_HALF_NODES; ++j) {
        real_t offset = half * quadrature_gauss_nodes[j];
        real_t weight = half * quadrature_gauss_weights[j];

        for (int sign = -1; sign <= 1; sign += 2) {
          real_t t = center + sign * offset;
          real_t mapped = real_pow((1. - t) / t, exponent);
          real_t x = radius == 0. ? 0. : mapped;
          real_t k = radius == 0. ? mapped : mapped / radius;
          real_t window = equation_tophat_window(x), pk, factor;

          if (camb_power_table_value(power, k, &pk)) return 1;
          if (moment == DENSITY_SLOPE)
            factor = k * k * window * equation_tophat_log_derivative(x, window);
          else if (moment == DENSITY_VARIANCE)
            factor = (k * window) * (k * window);
          else
            factor = window * window / 3.;
          sum += weight * exponent * (pk * k) * factor / (MATH_TWO_PI_SQUARED * t * (1. - t));
        }
      }
    }
    if (!real_isfinite(sum)) return 1;
    if (cells > initial_cells && real_fabs(sum - previous) <= tolerance * real_fabs(sum)) {
      *out = sum;
      return 0;
    }
    previous = sum;
  }
  return 1;
}

int camb_hmcode_variance(const camb_power_table_t* power, real_t radius, camb_hmcode_variance_t* out) {
  real_t variance, slope;

  if (!power || !out || !(radius > 0.) || !real_isfinite(radius) ||
      spectrum_moment(power, radius, DENSITY_VARIANCE, &variance) || !(variance > 0.) ||
      spectrum_moment(power, radius, DENSITY_SLOPE, &slope))
    return 1;
  real_t index = -3. - 2. * slope / variance;
  if (!real_isfinite(index)) return 1;
  *out = (camb_hmcode_variance_t){real_sqrt(variance), index};
  return 0;
}

int camb_hmcode_displacement(const camb_power_table_t* power, real_t radius, real_t* out) {
  real_t variance;

  if (!power || !out || !(radius >= 0.) || !real_isfinite(radius) ||
      spectrum_moment(power, radius, DISPLACEMENT_VARIANCE, &variance) || !(variance >= 0.))
    return 1;
  *out = real_sqrt(variance);
  return 0;
}

/** Invert the monotone growth grid for the Bullock halo formation epoch.
 * @param growth Ordered growth samples.
 * @param log_start Natural logarithm of the first scale factor.
 * @param log_step Logarithmic grid step.
 * @param target Growth amplitude at collapse.
 * @return Inferred scale factor, with early linear continuation and a late endpoint cap.
 */
static real_t formation_scale(const real_t* growth, real_t log_start, real_t log_step, real_t target) {
  size_t low = 0, high = CAMB_HMCODE_GROWTH_GRID_COUNT - 1;

  if (target <= growth[0]) return real_exp(log_start) * target / growth[0];
  if (target >= growth[high]) return real_exp(log_start + high * log_step);
  while (high - low > 1) {
    size_t middle = low + (high - low) / 2;

    if (growth[middle] < target)
      low = middle;
    else
      high = middle;
  }
  real_t fraction = real_log(target / growth[low]) / real_log(growth[high] / growth[low]);
  return real_exp(log_start + (low + fraction) * log_step);
}

/** CAMB's flat Lambda growth-index approximation for the Dolag denominator.
 * @param omega_m0 Present matter density fraction.
 * @param a Scale factor normalized to one today.
 * @return Approximate growing mode normalized to one today.
 */
static real_t dolag_reference_growth(real_t omega_m0, real_t a) {
  const size_t panels = CAMB_HMCODE_GROWTH_PANELS;
  real_t log_a = real_log(a), half = -.5 * log_a / panels, integral = 0.;
  real_t vacuum_ratio = (1. - omega_m0) / omega_m0;

  for (size_t i = 0; i < panels; ++i) {
    real_t center = log_a + (REAL_C(2.) * i + REAL_C(1.)) * half;
    for (size_t j = 0; j < GAUSS_HALF_NODES; ++j) {
      real_t offset = half * quadrature_gauss_nodes[j];
      real_t left = real_pow(1. + vacuum_ratio * real_exp(3. * (center - offset)), CAMB_HMCODE_DOLAG_EXPONENT);
      real_t right = real_pow(1. + vacuum_ratio * real_exp(3. * (center + offset)), CAMB_HMCODE_DOLAG_EXPONENT);
      integral += half * quadrature_gauss_weights[j] * (left + right);
    }
  }
  return real_exp(-integral);
}

/** Apply the variant-dependent concentration fit to the growth history.
 * @param model Cosmology and epoch for the HMcode calculation.
 * @param variant HMcode fitting prescription.
 * @param log_agn Base-ten logarithm of the AGN temperature in kelvin.
 * @param history Growth samples used in the Dolag correction.
 * @param amplitude Positive concentration normalization.
 * @return Zero on success and nonzero on failure.
 */
static int concentration_amplitude(const camb_halofit_cosmology_t* model, camb_hmcode_variant_t variant, real_t log_agn,
                                   const struct formation_history* history, real_t* amplitude) {
  real_t theta = log_agn - CAMB_HMCODE_FEEDBACK_THETA_REF;
  real_t redshift = equation_redshift(model->a);

  if (variant == CAMB_HMCODE_2020)
    *amplitude = CAMB_HMCODE_CONCENTRATION_2020;
  else if (variant == CAMB_HMCODE_FEEDBACK)
    *amplitude = (CAMB_HMCODE_FEEDBACK_HALO_0 - CAMB_HMCODE_FEEDBACK_HALO_THETA * theta) *
                 real_pow(10., (-CAMB_HMCODE_FEEDBACK_HALO_Z0 - CAMB_HMCODE_FEEDBACK_HALO_ZTHETA * theta) * redshift);
  if (model->a > CAMB_HMCODE_DOLAG_CONCENTRATION_A) {
    real_t correction = history->dolag / dolag_reference_growth(model->omega_m0, CAMB_HMCODE_DOLAG_CONCENTRATION_A);

    if (variant >= CAMB_HMCODE_2020)
      correction *=
          dolag_reference_growth(model->omega_m0, model->a) / history->growth[CAMB_HMCODE_GROWTH_GRID_COUNT - 1];
    else
      correction /= history->today;
    *amplitude *= real_pow(correction, variant == CAMB_HMCODE_2016 ? CAMB_HMCODE_FEEDBACK_2016_POWER : 1.);
  }
  return !real_isfinite(*amplitude) || !(*amplitude > 0.);
}

/** CAMB find(..., order=3) on a regular grid, with first-order
 * continuation outside the tabulated range.
 * @param values Values on the regular grid.
 * @param count Number of values.
 * @param index Fractional zero-based grid position.
 * @return Interpolated or linearly continued value.
 */
static real_t cubic_sample(const real_t* values, size_t count, real_t index) {
  if (index <= 0.) return values[0] + index * (values[1] - values[0]);
  if (index >= count - 1) return values[count - 1] + (index - (count - 1)) * (values[count - 1] - values[count - 2]);
  size_t cell = (size_t)index;
  size_t start = cell > 0 ? cell - 1 : 0;
  if (start > count - 4) start = count - 4;
  real_t t = index - start;
  const real_t* y = values + start;
  return -y[0] * (t - 1.) * (t - 2.) * (t - 3.) / 6. + y[1] * t * (t - 2.) * (t - 3.) / 2. -
         y[2] * t * (t - 1.) * (t - 3.) / 2. + y[3] * t * (t - 1.) * (t - 2.) / 6.;
}

/** CAMB fill_sigtab and sigma_lut. At fixed redshift the growth factor
 * cancels between normalization to today and evaluation at the epoch.
 */
struct sigma_grid {
  real_t log_min, log_step;
  real_t log_sigma[CAMB_HMCODE_SIGMA_GRID_COUNT];
};

/** Tabulate log rms density contrast on the fixed HMcode radius grid.
 * @param power Linear power in (Mpc/h)³ on the HMcode grid.
 * @param grid Destination for the sampled curve and its log spacing.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int fill_sigma_grid(const camb_power_table_t* power, struct sigma_grid* grid) {
  const size_t count = CAMB_HMCODE_SIGMA_GRID_COUNT;
  grid->log_min = real_log(CAMB_HMCODE_SIGMA_RADIUS_MIN);
  grid->log_step = (real_log(CAMB_HMCODE_SIGMA_RADIUS_MAX) - grid->log_min) / (count - 1);
  for (size_t i = 0; i < count; ++i) {
    real_t radius = real_exp(grid->log_min + i * grid->log_step), variance;
    if (spectrum_moment(power, radius, DENSITY_VARIANCE, &variance) || !(variance > 0.)) return 1;
    grid->log_sigma[i] = .5 * real_log(variance);
  }
  return 0;
}

/** Interpolate the rms density contrast in log radius and log amplitude.
 * @param grid Precomputed log rms grid.
 * @param radius Smoothing radius in Mpc/h.
 * @return Dimensionless rms density contrast.
 */
static real_t sigma_at(const struct sigma_grid* grid, real_t radius) {
  real_t index = (real_log(radius) - grid->log_min) / grid->log_step;
  return real_exp(cubic_sample(grid->log_sigma, CAMB_HMCODE_SIGMA_GRID_COUNT, index));
}

int camb_hmcode_halo_table(const camb_halofit_cosmology_t* model, camb_hmcode_variant_t variant,
                           const camb_power_table_t* cold_power, real_t sigma8, real_t baryon_concentration,
                           real_t log_agn_temperature, camb_hmcode_halo_t halo[CAMB_HMCODE_HALO_GRID_COUNT]) {
  const real_t minimum_mass = CAMB_HMCODE_MIN_HALO_MASS, maximum_mass = CAMB_HMCODE_MAX_HALO_MASS;
  camb_hmcode_growth_t epoch;
  camb_hmcode_collapse_t collapse;
  struct sigma_grid sigma;
  struct formation_history history = {0};
  real_t amplitude = CAMB_HMCODE_CONCENTRATION_VANILLA;
  real_t mass_to_volume;

  if (!halo || !cold_power || variant < CAMB_HMCODE_VANILLA || variant > CAMB_HMCODE_FEEDBACK || !model ||
      !(model->neutrino_fraction >= 0. && model->neutrino_fraction < 1.) ||
      formation_history(model, variant, &history, &epoch))
    return 1;
  if (uses_sigma8_fit(variant)) {
    if (!(sigma8 > 0.) || !real_isfinite(sigma8)) return 1;
    amplitude = baryon_concentration;
    collapse.linear_threshold =
        HMCODE_SIGMA8_THRESHOLD_AT_UNIT_SIGMA8 + HMCODE_SIGMA8_THRESHOLD_LOG_SIGMA8_SLOPE * real_log(sigma8);
    collapse.virial_overdensity =
        HMCODE_SIGMA8_VIRIAL_AT_UNIT_OMEGA_M * real_pow(epoch.omega_m, HMCODE_SIGMA8_VIRIAL_OMEGA_M_EXPONENT);
    if (variant == CAMB_HMCODE_2016) {
      collapse.linear_threshold *=
          (1. + HMCODE_SIGMA8_MEAD_2016_THRESHOLD_NEUTRINO_FRACTION * model->neutrino_fraction) *
          (1. + HMCODE_SIGMA8_MEAD_2016_THRESHOLD_LOG10_OMEGA_M * real_log10(epoch.omega_m));
      collapse.virial_overdensity *= 1. + HMCODE_SIGMA8_MEAD_2016_VIRIAL_NEUTRINO_FRACTION * model->neutrino_fraction;
    }
  } else if (camb_hmcode_collapse(model->a, epoch.growth, epoch.accumulated_growth, epoch.omega_m,
                                  model->neutrino_fraction, &collapse)) {
    return 1;
  }
  if (!(collapse.linear_threshold > 0.) || !real_isfinite(collapse.virial_overdensity) ||
      fill_sigma_grid(cold_power, &sigma) ||
      concentration_amplitude(model, variant, log_agn_temperature, &history, &amplitude))
    return 1;
  mass_to_volume = REAL_C(.75) / (MATH_PI * CRITICAL_DENSITY_MSUN_PER_MPC3_H2 * model->omega_m0);

  for (size_t i = 0; i < CAMB_HMCODE_HALO_GRID_COUNT; ++i) {
    real_t mass =
        minimum_mass * real_exp(real_log(maximum_mass / minimum_mass) * i / (CAMB_HMCODE_HALO_GRID_COUNT - 1));
    real_t radius = real_cbrt(mass * mass_to_volume);
    real_t formation_radius = radius * real_cbrt(CAMB_HMCODE_COLD_HALO_FRAC_R_SCALE);
    real_t peak = collapse.linear_threshold / sigma_at(&sigma, radius);
    real_t formation = formation_scale(history.growth, history.log_start, history.log_step,
                                       epoch.growth * collapse.linear_threshold / sigma_at(&sigma, formation_radius));
    if (!(peak > 0.) || !real_isfinite(peak) || !(formation > 0.) || (i && !(peak > halo[i - 1].peak_height))) return 1;
    halo[i] = (camb_hmcode_halo_t){peak, mass, radius / real_cbrt(collapse.virial_overdensity),
                                   amplitude * model->a / formation};
  }
  return 0;
}

/** Eisenstein–Hu smooth transfer shape used to isolate the acoustic residual. */
struct no_wiggle_shape {
  real_t gamma;
  real_t sound_horizon_h;
  real_t baryon_suppression;
  real_t temperature_ratio_squared;
  real_t scalar_index;
};

/** Evaluate the dimensionless Eisenstein–Hu no-wiggle power shape.
 * @param shape Eisenstein–Hu shape parameters and primordial tilt.
 * @param k Wavenumber in h/Mpc.
 * @return Unnormalized dimensionless smooth power.
 */
static real_t no_wiggle_power(const struct no_wiggle_shape* shape, real_t k) {
  real_t scale = CAMB_HMCODE_EH_WIGGLE_SCALE * k * shape->sound_horizon_h;
  real_t squared = scale * scale;
  real_t alpha = shape->baryon_suppression;
  real_t gamma = shape->gamma * (alpha + (1. - alpha) / (1. + squared * squared));
  real_t q = k * shape->temperature_ratio_squared / gamma;
  real_t logarithm = real_log(2. * MATH_E + CAMB_HMCODE_EH_T0_COEFF * q);
  real_t coefficient = CAMB_HMCODE_EH_T0_NUM0 + CAMB_HMCODE_EH_T0_NUM1 / (1. + CAMB_HMCODE_EH_T0_DEN * q);
  real_t transfer = logarithm / (logarithm + coefficient * q * q);

  return real_pow(k, shape->scalar_index + 3.) * transfer * transfer;
}

int camb_hmcode_wiggles(const camb_power_table_t* power, real_t h, real_t omega_m, real_t omega_b, real_t temperature,
                        real_t scalar_index, camb_hmcode_wiggles_t* out) {
  const real_t step =
      real_log(CAMB_HMCODE_WIGGLE_K_MAX / CAMB_HMCODE_WIGGLE_K_MIN) / (CAMB_HMCODE_WIGGLE_GRID_COUNT - 1);
  camb_hmcode_wiggles_t result = {0};
  real_t broadband[CAMB_HMCODE_WIGGLE_GRID_COUNT], ratio[CAMB_HMCODE_WIGGLE_GRID_COUNT];
  real_t wm, wb, baryon_ratio;

  if (!power || !out || !(h > 0.) || !real_isfinite(h) || !(omega_m > 0.) || !real_isfinite(omega_m) ||
      !(omega_b >= 0. && omega_b <= omega_m) || !(temperature > 0.) || !real_isfinite(temperature) ||
      !real_isfinite(scalar_index))
    return 1;
  wm = omega_m * h * h;
  wb = omega_b * h * h;
  baryon_ratio = omega_b / omega_m;
  struct no_wiggle_shape shape = {
      .gamma = omega_m * h,
      .sound_horizon_h = CAMB_HMCODE_EH_ZEQ_COEFF * h * real_log(CAMB_HMCODE_EH_ZEQ_LOG / wm) /
                         real_sqrt(1. + CAMB_HMCODE_EH_ZEQ_BARYON * real_pow(wb, CAMB_HMCODE_EH_ZEQ_POW)),
      .baryon_suppression = 1. - CAMB_HMCODE_EH_SUP_0 * real_log(CAMB_HMCODE_EH_SUP_WM0 * wm) * baryon_ratio +
                            CAMB_HMCODE_EH_SUP_1 * real_log(CAMB_HMCODE_EH_SUP_WM1 * wm) * baryon_ratio * baryon_ratio,
      .temperature_ratio_squared = (temperature / CAMB_HMCODE_EH_TCMB_REF) * (temperature / CAMB_HMCODE_EH_TCMB_REF),
      .scalar_index = scalar_index};
  if (!(shape.baryon_suppression > 0.) || !real_isfinite(shape.sound_horizon_h)) return 1;
  for (size_t i = 0; i < CAMB_HMCODE_WIGGLE_GRID_COUNT; ++i) {
    real_t k = CAMB_HMCODE_WIGGLE_K_MIN * real_exp(step * i), dimensional;

    if (camb_power_table_value(power, k, &dimensional)) return 1;
    broadband[i] = no_wiggle_power(&shape, k);
    if (!(broadband[i] > 0.) || !real_isfinite(broadband[i])) return 1;
    ratio[i] = dimensional * k * k * k / (MATH_TWO_PI_SQUARED * broadband[i]);
    if (!real_isfinite(ratio[i])) return 1;
  }

  const real_t margin = CAMB_HMCODE_WIGGLE_MARGIN * CAMB_HMCODE_WIGGLE_WIDTH;
  /* The normalization of the template cancels between division and
   * multiplication. CAMB leaves the outer three Gaussian widths untouched.
   */
  for (size_t i = 0; i < CAMB_HMCODE_WIGGLE_GRID_COUNT; ++i) {
    if (step * i < margin || step * (CAMB_HMCODE_WIGGLE_GRID_COUNT - 1 - i) < margin) continue;
    real_t sum = 0., weights = 0.;
    for (size_t j = 0; j < CAMB_HMCODE_WIGGLE_GRID_COUNT; ++j) {
      real_t separation = ((real_t)i - (real_t)j) * step / CAMB_HMCODE_WIGGLE_WIDTH;
      real_t weight = real_exp(-.5 * separation * separation);
      sum += weight * ratio[j];
      weights += weight;
    }
    result.residual[i] = broadband[i] * (ratio[i] - sum / weights);
    if (!real_isfinite(result.residual[i])) return 1;
  }
  *out = result;
  return 0;
}

real_t camb_hmcode_wiggle_at(const camb_hmcode_wiggles_t* wiggles, real_t k) {
  if (!wiggles || !(k >= 0.) || !real_isfinite(k)) return NAN;
  if (k < CAMB_HMCODE_WIGGLE_K_MIN || k > CAMB_HMCODE_WIGGLE_K_MAX) return 0.;
  real_t index = real_log(k / CAMB_HMCODE_WIGGLE_K_MIN) * (CAMB_HMCODE_WIGGLE_GRID_COUNT - 1) /
                 real_log(CAMB_HMCODE_WIGGLE_K_MAX / CAMB_HMCODE_WIGGLE_K_MIN);
  return cubic_sample(wiggles->residual, CAMB_HMCODE_WIGGLE_GRID_COUNT, index);
}

/** Find the Lagrangian radius where halo peak height crosses one.
 * @param halo Halo mass grid ordered by peak height.
 * @param density Mean comoving density in solar masses/h per (Mpc/h)³.
 * @return Lagrangian radius in Mpc/h.
 */
static real_t nonlinear_radius(const camb_hmcode_halo_t* halo, real_t density) {
  size_t right = 0;
  real_t mass;

  while (right + 1 < CAMB_HMCODE_HALO_GRID_COUNT && halo[right].peak_height < 1.) ++right;
  mass = halo[right].mass;
  if (right && halo[right].peak_height >= 1.) {
    const camb_hmcode_halo_t* left = halo + right - 1;
    real_t fraction = -real_log(left->peak_height) / real_log(halo[right].peak_height / left->peak_height);
    mass = left->mass * real_pow(mass / left->mass, fraction);
  }
  return real_cbrt(.75 * mass / (MATH_PI * density));
}

/** Eisenstein & Hu (1999), equations 5, 11–14. CAMB's HMcode obtains the
 * cold transfer from the total spectrum, even when separate transfers are
 * available. Work with the ratio to cancel the common growth factors.
 * @param kh Wavenumber in h/Mpc.
 * @param f_nu Massive neutrino fraction of total matter.
 * @param massive_species Number of massive species.
 * @param q_scale Temperature and density factor converting k/h to the EH scale.
 * @param equality_growth Linear growth relative to matter-radiation equality.
 * @return Cold-to-total transfer amplitude ratio.
 */
static real_t cold_transfer_ratio(real_t kh, real_t f_nu, unsigned massive_species, real_t q_scale,
                                  real_t equality_growth) {
  const real_t exponent = CAMB_HMCODE_EH_GROWTH_EXPONENT;
  /* Rationalized form of (5 - sqrt(25 - 24 f_nu))/4 for small fractions. */
  real_t p_cb = 6. * f_nu / (5. + real_sqrt(25. - 24. * f_nu));
  real_t q_nu = massive_species * kh * q_scale / f_nu;
  real_t y_fs = CAMB_HMCODE_EH_FREE_STREAMING * f_nu *
                (1. + CAMB_HMCODE_EH_FREE_STREAMING_NU * real_pow(f_nu, CAMB_HMCODE_EH_FREE_STREAMING_EXPONENT)) *
                q_nu * q_nu;
  real_t streaming_growth = real_pow(equality_growth / (1. + y_fs), exponent);
  real_t cold_fraction = real_exp(real_log1p(-f_nu) * exponent / p_cb);

  return real_pow((1. + streaming_growth) / (cold_fraction + streaming_growth), p_cb / exponent);
}

int camb_hmcode_rebin(const camb_halofit_cosmology_t* model, unsigned massive_species, real_t temperature,
                      const camb_power_table_t* input, real_t minimum_k, camb_power_table_t** total,
                      camb_power_table_t** cold) {
  const size_t count = CAMB_HMCODE_POWER_GRID_COUNT;
  const real_t log_min = real_log(CAMB_HMCODE_POWER_K_MIN);
  const real_t step = (real_log(CAMB_HMCODE_POWER_K_MAX) - log_min) / (count - 1);
  real_t pk[CAMB_HMCODE_POWER_GRID_COUNT], pk_cold[CAMB_HMCODE_POWER_GRID_COUNT];
  real_t q_scale = 0., equality_growth = 0.;

  if (!model || !input || !total || !cold || total == cold ||
      !(model->neutrino_fraction >= 0. && model->neutrino_fraction < 1.) || !(model->h > 0.) ||
      !real_isfinite(model->h) || !(temperature > 0.) || !real_isfinite(temperature) || !real_isfinite(minimum_k) ||
      minimum_k < 0.)
    return 1;
  if (model->neutrino_fraction > 0.) {
    camb_hmcode_growth_t state;
    if (!massive_species || camb_hmcode_growth(model, &state)) return 1;
    real_t theta = temperature / CAMB_HMCODE_EH_TCMB_REF;
    real_t omega_m_h2 = model->omega_m0 * model->h * model->h;
    real_t z_eq = CAMB_HMCODE_EH_EQUALITY_REDSHIFT * omega_m_h2 / real_pow(theta, 4.);
    q_scale = model->h * theta * theta / omega_m_h2;
    equality_growth = (1. + z_eq) * state.growth;
  }

  /* At a single epoch, log Delta^2(k,0) differs from log P(k,z) by a
   * constant and 3 log k. Both are exactly reproduced by the linear rule. */
  for (size_t i = 0; i < count; ++i) {
    real_t kh = real_exp(log_min + i * step);
    if (camb_power_table_value(input, kh, &pk[i])) return 1;
    real_t ratio = model->neutrino_fraction > 0.
                       ? cold_transfer_ratio(kh, model->neutrino_fraction, massive_species, q_scale, equality_growth)
                       : 1.;
    pk_cold[i] = pk[i] * ratio * ratio;
  }
  camb_power_table_t* p = camb_log_linear_power_table_create(log_min, step, pk, count, minimum_k);
  camb_power_table_t* pc = camb_log_linear_power_table_create(log_min, step, pk_cold, count, minimum_k);
  if (!p || !pc) {
    camb_power_table_free(pc);
    camb_power_table_free(p);
    return 1;
  }
  *total = p;
  *cold = pc;
  return 0;
}

int camb_hmcode_ratios(const camb_halofit_cosmology_t* model, camb_hmcode_variant_t variant, real_t baryon_fraction,
                       real_t temperature, real_t scalar_index, const camb_power_table_t* total_power,
                       const camb_power_table_t* cold_power, const real_t* k, size_t count, real_t* ratios) {
  const real_t default_baryon_concentration = HMCODE_SIGMA8_CONCENTRATION_AMPLITUDE,
               default_eta_baryon = HMCODE_SIGMA8_BLOATING_INTERCEPT, log_agn_default = CAMB_HMCODE_FEEDBACK_THETA_REF;
  camb_hmcode_halo_t halo[CAMB_HMCODE_HALO_GRID_COUNT];
  camb_hmcode_halo_t baseline[CAMB_HMCODE_HALO_GRID_COUNT], feedback[CAMB_HMCODE_HALO_GRID_COUNT];
  camb_hmcode_wiggles_t wiggles;
  camb_hmcode_power_moments_t moments = {0};
  real_t cold_variance, total_variance;
  int use_response = variant == CAMB_HMCODE_FEEDBACK;
  int use_mead_2020 = variant == CAMB_HMCODE_2020 || use_response;
  camb_hmcode_variant_t primary = use_response ? CAMB_HMCODE_2020 : variant;
  const camb_power_table_t* halo_power = variant == CAMB_HMCODE_2015 ? total_power : cold_power;

  if (!model || !total_power || !cold_power || !k || !count || !ratios ||
      (!use_mead_2020 && !uses_sigma8_fit(variant) && variant != CAMB_HMCODE_VANILLA) ||
      !(baryon_fraction >= 0. && baryon_fraction <= 1.) || !real_isfinite(scalar_index) ||
      spectrum_moment(total_power, CAMB_HMCODE_RVIR_SIGMA8_R_SCALE, DENSITY_VARIANCE, &total_variance) ||
      spectrum_moment(cold_power, CAMB_HMCODE_RVIR_SIGMA8_R_SCALE, DENSITY_VARIANCE, &cold_variance) ||
      !(total_variance > 0.) || !(cold_variance > 0.) ||
      camb_hmcode_displacement(total_power, 0., &moments.displacement))
    return 1;
  real_t log_agn = model->feedback.log_agn_temperature == 0. ? log_agn_default : model->feedback.log_agn_temperature;
  real_t baryon_concentration =
      model->feedback.baryon_concentration ? model->feedback.baryon_concentration : default_baryon_concentration;
  real_t eta_baryon = model->feedback.baryon_eta_set ? model->feedback.baryon_eta : default_eta_baryon;
  if (uses_sigma8_fit(variant) &&
      (!(baryon_concentration > 0.) || !real_isfinite(baryon_concentration) || !real_isfinite(eta_baryon)))
    return 1;
  moments.sigma8 = real_sqrt(total_variance);
  moments.sigma8_cold = real_sqrt(cold_variance);
  if (variant == CAMB_HMCODE_2016 &&
      camb_hmcode_displacement(total_power, CAMB_HMCODE_RVIR_DISPLACEMENT_R_SCALE, &moments.displacement_100))
    return 1;
  if (camb_hmcode_halo_table(model, primary, halo_power, moments.sigma8, baryon_concentration, log_agn, halo)) return 1;
  if (use_mead_2020 && camb_hmcode_wiggles(total_power, model->h, model->omega_m0, baryon_fraction * model->omega_m0,
                                           temperature, scalar_index, &wiggles))
    return 1;
  if (use_response && (camb_hmcode_halo_table(model, CAMB_HMCODE_FEEDBACK_BASELINE, cold_power, moments.sigma8,
                                              baryon_concentration, log_agn, baseline) ||
                       camb_hmcode_halo_table(model, CAMB_HMCODE_FEEDBACK, cold_power, moments.sigma8,
                                              baryon_concentration, log_agn, feedback)))
    return 1;

  camb_hmcode_one_halo_t fit = {.variant = primary,
                                .mean_density = CRITICAL_DENSITY_MSUN_PER_MPC3_H2 * model->omega_m0,
                                .neutrino_fraction = model->neutrino_fraction,
                                .baryon_fraction = baryon_fraction,
                                .redshift = equation_redshift(model->a),
                                .log_agn_temperature = log_agn};
  if (use_mead_2020 || uses_sigma8_fit(variant)) {
    camb_hmcode_variance_t variance;
    if (camb_hmcode_variance(halo_power, nonlinear_radius(halo, fit.mean_density), &variance)) return 1;
    moments.effective_index = real_fmin(scalar_index, real_fmax(scalar_index - 4., variance.effective_index));
  }
  if (uses_sigma8_fit(variant)) {
    fit.bloating = eta_baryon + HMCODE_SIGMA8_BLOATING_SIGMA8_SLOPE * moments.sigma8;
    fit.damping_k = CAMB_HMCODE_DEWIGGLE_K_0 / moments.displacement;
  } else if (use_mead_2020) {
    fit.bloating = CAMB_HMCODE_BLOATING_0 * real_pow(moments.sigma8_cold, CAMB_HMCODE_BLOATING_S8);
    fit.damping_k = CAMB_HMCODE_DAMPING_FB_K0 * real_pow(moments.sigma8_cold, CAMB_HMCODE_DAMPING_FB_KS8);
  }
  camb_hmcode_one_halo_t response = fit;
  response.bloating = 0.;

  for (size_t i = 0; i < count; ++i) {
    real_t pk, delta, wiggle, nonlinear;

    if (!(k[i] > 0.) || camb_power_table_value(total_power, k[i], &pk)) return 1;
    delta = pk * k[i] * k[i] * k[i] / MATH_TWO_PI_SQUARED;
    if (!(delta > 0.) || !real_isfinite(delta)) return 1;
    wiggle = use_mead_2020 ? camb_hmcode_wiggle_at(&wiggles, k[i]) : 0.;
    nonlinear = camb_hmcode_halo_power(primary, &moments, k[i], delta, wiggle,
                                       camb_hmcode_one_halo(&fit, halo, CAMB_HMCODE_HALO_GRID_COUNT, k[i]));
    if (use_response) {
      response.variant = CAMB_HMCODE_FEEDBACK_BASELINE;
      real_t denominator = delta + camb_hmcode_one_halo(&response, baseline, CAMB_HMCODE_HALO_GRID_COUNT, k[i]);
      response.variant = CAMB_HMCODE_FEEDBACK;
      real_t numerator = delta + camb_hmcode_one_halo(&response, feedback, CAMB_HMCODE_HALO_GRID_COUNT, k[i]);
      nonlinear *= numerator / denominator;
    }
    if (!(nonlinear > 0.) || !real_isfinite(nonlinear)) return 1;
    ratios[i] = real_sqrt(nonlinear / delta);
  }
  return 0;
}
