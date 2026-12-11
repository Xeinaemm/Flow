/* USpherBesselWithDeriv and phi_langer, CAMB 1.6.6.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_bessel.h>
#include <cmb/cmb_projection.h>
#include <equations.h>
#include <numerics/numerics_airy.h>

/* Integral of |alpha^2 - 1/r^2|^(1/2) from the turning point.
 * The inverse sine form avoids angle branch corrections at the closed
 * equator and the cancellation of two nearly equal right angles. */
static real_t eikonal(int sign, real_t alpha, real_t radius) {
  real_t x = alpha * radius;
  real_t change = real_sqrt(real_fabs((x - 1.) * (x + 1.)) / (alpha * alpha - sign));
  real_t scaled = alpha * change / x;
  if (x > 1.) {
    if (sign > 0) change = real_fmin(change, 1.);
    return alpha * equation_radial_angle(sign, change) - real_asin(real_fmin(scaled, 1.));
  }
  return real_asinh(scaled) - alpha * equation_radial_angle(-sign, change);
}

/* Uniform Airy approximation for ell >= 2. The highest closed harmonic
 * has no oscillatory region. Its amplitude follows the large-ell
 * expansion of the normalized sin(chi)^ell solution. */
static real_t langer(unsigned order, int sign, real_t nu, real_t chi) {
  const real_t first_expanded_order = 20., small_angle = REAL_C(1e-8), turning_width = REAL_C(1e-5);
  const real_t leading_correction = REAL_C(.1875), next_correction = REAL_C(.013671875);
  real_t ell = order, parity = 1.;
  if (sign > 0 && chi > data.math.half_pi) {
    chi = data.math.pi - chi;
    parity = real_fmod(nu - ell - 1., 2.) == 0. ? 1. : -1.;
  }
  real_t radius = sign > 0 ? real_sin(chi) : real_sinh(chi);
  if (sign > 0 && nu == ell + 1.) {
    real_t modes = 2. * ell + 1.;
    real_t norm = real_sqrt(real_sqrt(data.math.two_pi / modes) * ell / ((ell + 1.) * modes));
    return parity * real_pow(radius, ell) * norm * (1. + leading_correction / ell - next_correction / (ell * ell));
  }
  if (chi < small_angle) return 0.;
  real_t frequency = nu;
  if (sign > 0) frequency += -1. / (8. * ell) + 1. / (16. * ell * ell);
  real_t epsilon = ell < first_expanded_order ? 1. / real_sqrt(equation_ell_factor(ell))
                                              : (1. - .5 / ell + REAL_C(.375) / (ell * ell)) / ell;
  real_t alpha = epsilon * frequency;
  real_t turn = equation_radial_angle(sign, 1. / alpha);
  real_t distance = turn - chi;
  real_t amplitude = parity * data.math.sqrt_pi / radius;
  if (real_fabs(distance) < turning_width) {
    /* At the turn both the eikonal and the local wave number vanish.
     * Expand their ratio before evaluating the Airy argument. */
    real_t square = alpha * alpha;
    real_t a = 2. * square * real_sqrt(square - sign);
    real_t b = square * (3. * square - 2. * sign);
    real_t correction = b * distance / (5. * a);
    real_t arg = distance * (1. + correction) * real_cbrt(a / (epsilon * epsilon));
    real_t scale = real_sqrt(epsilon / (frequency * real_cbrt(a * epsilon)));
    return amplitude * (1. - correction) * scale * numerics_airy_ai(arg);
  }
  real_t local = real_sqrt(real_fabs(1. / (radius * radius) - alpha * alpha));
  real_t phase = eikonal(sign, alpha, radius);
  real_t root = real_cbrt(1.5 * phase / epsilon);
  real_t arg = real_copysign(root * root, distance);
  return amplitude * real_sqrt(root * epsilon / (frequency * local)) * numerics_airy_ai(arg);
}

int camb_hyperspherical_seed(unsigned ell, int sign, real_t nu, real_t chi, real_t accuracy, real_t* u,
                             real_t* derivative) {
  const real_t recurrence_order = 45., open_limit = 750., closed_limit = 4000.;
  if (!u || !derivative || u == derivative || (sign != -1 && sign != 1) || ell < 2 || ell > ANGULAR_GRID_MAX_ELL ||
      !(nu > 0.) || !real_isfinite(nu) || !(chi > 0.) || !real_isfinite(chi) || !(accuracy > 0.) ||
      !real_isfinite(accuracy) || (sign > 0 && (nu != real_round(nu) || nu <= ell || chi >= data.math.pi)))
    return 1;
  real_t radius = sign > 0 ? real_sin(chi) : real_sinh(chi);
  real_t cosine = sign > 0 ? real_cos(chi) : real_cosh(chi);
  if (ell <= recurrence_order * accuracy || nu * ell < (sign > 0 ? closed_limit : open_limit)) {
    real_t phi, slope;
    if (cmb_hyperspherical_derivative(ell, sign, nu, chi, &phi, &slope)) return 1;
    *u = radius * phi;
    *derivative = cosine * phi + radius * slope;
  } else {
    real_t phi = langer(ell, sign, nu, chi);
    real_t next = ell + 1.;
    *u = radius * phi;
    *derivative = next * cosine * phi;
    if (sign < 0 || next < nu)
      *derivative -= real_sqrt(nu * nu - sign * next * next) * radius * langer(ell + 1, sign, nu, chi);
  }
  return !real_isfinite(*u) || !real_isfinite(*derivative);
}
