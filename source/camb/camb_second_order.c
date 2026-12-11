/* CAMB SecondOrderPK.f90 and MathUtils.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_integrator.h>
#include <camb/camb_second_order.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>

static const camb_second_order_loop_coefficients_t loop_coefficients[CAMB_LOOP_CHANNELS] = CAMB_SECOND_ORDER_VALUES;

/** Context for evaluating one mode's second-order loop integral. */
typedef struct {
  size_t count;
  const real_t *axis, *power, *second;
  real_t k, pk, minimum, maximum, epsilon, normalization;
  camb_loop_channel_t channel;
} loop_integral_t;

/** Context for the inner angular P22 integral at a fixed radial ratio r. */
typedef struct {
  const loop_integral_t* loop;
  real_t r;
} angular_integral_t;

/** CAMB splines log P on log k/h and uses linear continuation at the ends.
 * @param loop Loop integral context holding the log-log spline table.
 * @param kh Wavenumber k/h in h/Mpc.
 * @return Linear power spectrum P(k/h) in (Mpc/h)^3.
 */
static real_t linear_power(const loop_integral_t* loop, real_t kh) {
  real_t x = real_log(kh);
  size_t last = loop->count - 1;
  if (x >= loop->axis[0] && x <= loop->axis[last])
    return real_exp(camb_spline_value(loop->axis, loop->power, loop->second, loop->count, x));
  size_t i = x < loop->axis[0] ? 0 : last - 1;
  real_t slope = (loop->power[i + 1] - loop->power[i]) / (loop->axis[i + 1] - loop->axis[i]);
  return real_exp(loop->power[i] + slope * (x - loop->axis[i]));
}

/** Angular P22 integrand for density, velocity or their cross spectrum.
 * @param context Pointer to angular_integral_t.
 * @param x Direction cosine between k and the loop momentum.
 * @return Weighted P22 kernel times linear power at |k - q|.
 */
static real_t angular_term(const void* context, real_t x) {
  const angular_integral_t* angular = context;
  const loop_integral_t* loop = angular->loop;
  real_t r = angular->r, r_difference = r - 1.;
  real_t length_squared = r_difference * r_difference + 2. * r * (1. - x);
  real_t kh = loop->k * real_sqrt(length_squared);
  if (!(kh > loop->minimum && kh < loop->maximum)) return 0.;
  real_t d = (3. * r + x * (7. - 10. * r * x)) / length_squared;
  real_t v = (x * (7. - 6. * r * x) - r) / length_squared;
  real_t kernel = loop->channel == CAMB_LOOP_DENSITY ? d * d : loop->channel == CAMB_LOOP_VELOCITY ? v * v : d * v;
  return kernel * linear_power(loop, kh);
}

/** Combine P13 with the angular P22 integral for one radial node.
 * @param loop Loop integral context.
 * @param r Radial wavenumber ratio q/k.
 * @param weight Symmetry weight applied to the P22 term (1 or 2).
 * @return Combined P13 + P22 radial integrand contribution.
 */
static real_t loop_term(const loop_integral_t* loop, real_t r, real_t weight) {
  const camb_second_order_loop_coefficients_t* c = &loop_coefficients[loop->channel];
  real_t r2 = r * r;
  real_t kernel = c->inverse_square / r2 + c->constant + r2 * (c->quadratic + c->quartic * r2);
  if (real_fabs(r - 1.) > CAMB_SECOND_ORDER_SINGULARITY_TOL) {
    real_t d = r2 - 1.;
    real_t logarithm = real_log1p(2. * real_fmin(1., r) / real_fabs(1. - r));
    kernel += REAL_C(3.) / (r2 * r) * d * d * d * (c->log_quadratic * r2 + c->log_constant) * logarithm;
  }
  /* Keep CAMB's angular interval. The sampled power mask in angular_term
   * determines the finite-band behaviour at the last input wavenumber. */
  real_t upper = 1.;
  if (real_fabs(r - 1.) <= loop->epsilon) upper = 1. + ((r - 1.) * (r - 1.) - loop->epsilon * loop->epsilon) / (2. * r);
  angular_integral_t angular = {loop, r};
  real_t p22 = weight *
               camb_romberg(angular_term, &angular, -1., upper, CAMB_SECOND_ORDER_ANGULAR_TOL, CAMB_ROMBERG_MAX, 0) /
               CAMB_SECOND_ORDER_ANGULAR_NORM;
  real_t p13 = kernel * loop->pk / c->denominator;
  return (p13 + p22) * loop->normalization * linear_power(loop, r * loop->k);
}

/** Evaluate loop_term in linear radial coordinate r with unit symmetry weight.
 * @param context Pointer to loop_integral_t.
 * @param r Radial wavenumber ratio q/k.
 * @return Radial loop integrand value.
 */
static real_t radial_term(const void* context, real_t r) { return loop_term(context, r, 1.); }

/** Evaluate loop_term in log(r) below epsilon with doubled symmetry weight.
 * Below epsilon the equal contribution with the two modes exchanged is
 * folded into this region. Use the same weight at its upper endpoint.
 * @param context Pointer to loop_integral_t.
 * @param log_r Natural logarithm of r = q/k.
 * @return Jacobian-weighted radial loop integrand value.
 */
static real_t log_radial_term(const void* context, real_t log_r) {
  real_t r = real_exp(log_r);
  return r * loop_term(context, r, 2.);
}

/** Low-r asymptotic integrand in log(r) for CAMB's series region.
 * @param context Pointer to loop_integral_t.
 * @param log_r Natural logarithm of r = q/k.
 * @return Low-momentum integrand r^3 P(k) normalization P(r k).
 */
static real_t small_momentum_term(const void* context, real_t log_r) {
  const loop_integral_t* loop = context;
  real_t r = real_exp(log_r);
  return r * r * r * loop->pk * loop->normalization * linear_power(loop, r * loop->k);
}

/** Integrate the low-r series and the radial regions of CAMB's loop.
 * @param loop Loop integral context with channel selected.
 * @param index Grid index corresponding to loop->k.
 * @return Nonlinear amplitude ratio sqrt(|1 + P_1loop / P_lin|).
 */
static real_t channel_ratio(const loop_integral_t* loop, size_t index) {
  const camb_second_order_loop_coefficients_t* c = &loop_coefficients[loop->channel];
  const real_t series_limit = CAMB_SECOND_ORDER_SERIES_LIMIT;
  real_t min_r = loop->minimum / loop->k, max_r = loop->maximum / loop->k;
  real_t tolerance = CAMB_SECOND_ORDER_REL_TOL * loop->pk, epsilon = loop->epsilon;
  real_t correction = 0.;

  if (min_r < series_limit) {
    size_t i = index + 1 < loop->count ? index : index - 1;
    real_t width = loop->axis[i + 1] - loop->axis[i];
    real_t slope = (loop->power[i + 1] - loop->power[i]) / width;
    slope += i == index ? -width * (2. * loop->second[i] + loop->second[i + 1]) / 6.
                        : width * (loop->second[i] + 2. * loop->second[i + 1]) / 6.;
    correction = c->series_scale * camb_romberg(small_momentum_term, loop, real_log(min_r), real_log(series_limit),
                                                tolerance, CAMB_ROMBERG_MAX, 1);
    correction *= 1. - c->series_slope * slope + c->series_curvature * (loop->second[index] + slope * slope);
    min_r = series_limit;
  }
  if (min_r < epsilon)
    correction += camb_romberg(log_radial_term, loop, real_log(min_r), real_log(epsilon), tolerance,
                               CAMB_SECOND_ORDER_MID_ROMBERG_STEPS, 1);
  correction += camb_romberg(radial_term, loop, epsilon, 1. - epsilon, tolerance, CAMB_ROMBERG_MAX, 1);
  correction += camb_romberg(radial_term, loop, 1. + epsilon, 1. + 2. * epsilon, tolerance, CAMB_ROMBERG_MAX, 1);
  if (max_r > 1. + 2. * epsilon)
    correction += camb_romberg(radial_term, loop, 1. + 2. * epsilon, max_r, tolerance, CAMB_ROMBERG_MAX, 1);
  correction += camb_romberg(radial_term, loop, 1. - epsilon, 1. + epsilon, tolerance, CAMB_ROMBERG_MAX, 1);
  return real_sqrt(real_fabs(1. + correction / loop->pk));
}

int camb_second_order_ratios(const real_t* kh, const real_t* linear, size_t count, camb_second_order_ratio_t* out) {
  if (!kh || !linear || !out || count < 2 || count > SIZE_MAX / 3 / sizeof(real_t)) return 1;
  real_t* axis = calloc(3 * count, sizeof *axis);
  if (!axis) return 1;
  real_t *power = axis + count, *second = power + count;
  int rc = 1;
  for (size_t i = 0; i < count; ++i) {
    if (!(kh[i] > 0.) || !real_isfinite(kh[i]) || !(linear[i] > 0.) || !real_isfinite(linear[i])) goto out_free;
    axis[i] = real_log(kh[i]);
    power[i] = real_log(linear[i]);
    if (i && !(axis[i] > axis[i - 1])) goto out_free;
  }
  if (camb_natural_spline(axis, power, count, second)) goto out_free;
  for (size_t i = 0; i < count; ++i) {
    if (kh[i] <= CAMB_SECOND_ORDER_LOW_K_CUTOFF) {
      out[i] = (camb_second_order_ratio_t){1., 1., 1.};
      continue;
    }
    loop_integral_t loop = {
        .count = count,
        .axis = axis,
        .power = power,
        .second = second,
        .k = kh[i],
        .pk = linear[i],
        .minimum = kh[0],
        .maximum = real_fmin(kh[count - 1], CAMB_SECOND_ORDER_K_WINDOW_FACTOR * kh[i]),
        .epsilon = real_fmax(kh[0] / kh[i], CAMB_SECOND_ORDER_MIN_EPSILON),
        .normalization = (kh[i] / MATH_TWO_PI) * (kh[i] / MATH_TWO_PI) * kh[i],
    };
    if (!(loop.epsilon < CAMB_SECOND_ORDER_MAX_EPSILON)) goto out_free;
    real_t ratio[CAMB_LOOP_CHANNELS];
    for (int j = 0; j < CAMB_LOOP_CHANNELS; ++j) {
      loop.channel = (camb_loop_channel_t)j;
      ratio[j] = channel_ratio(&loop, i);
      if (!real_isfinite(ratio[j])) goto out_free;
    }
    out[i] = (camb_second_order_ratio_t){ratio[CAMB_LOOP_DENSITY], ratio[CAMB_LOOP_VELOCITY], ratio[CAMB_LOOP_CROSS]};
  }
  rc = 0;
out_free:
  free(axis);
  return rc;
}
