/* Scalar radial kernel for the flat-space line-of-sight integral.
 * Spherical Bessel series and recurrences follow DLMF 10.51 and 10.53.
 */
#include <camb/camb_tensor.h>
#include <cmb/cmb_projection.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>

/** Return j_ell and optionally j_(ell+1) from a single recurrence.
 * @param ell Nonnegative multipole order.
 * @param x Nonnegative finite argument.
 * @param out Output value for j_ell(x).
 * @param adjacent Optional output for j_(ell+1)(x).
 * @return Zero on success, or 1 on invalid input or non-finite result. */
static int bessel_pair(unsigned ell, real_t x, real_t* out, real_t* adjacent) {
  real_t j0, j1, current, previous;

  if (!out || !real_isfinite(x) || x < 0. || ell > CAMB_BESSEL_MAX_ELL || (adjacent && ell == CAMB_BESSEL_MAX_ELL))
    return 1;
  /* Bound the absolute series by (e*x/(2*ell))^ell times
   * exp(x*x/(2*(2*ell+3))). The margin below half the smallest
   * representable subnormal lets deeply evanescent modes skip recurrence.
   */
  if (ell > 0 && x > 0. && x <= CAMB_BESSEL_EVANESCENT_RATIO * ell &&
      ell * (1. + real_log(x / (REAL_C(2.) * ell))) + x * x / (REAL_C(4.) * ell + 6.) < CAMB_BESSEL_LOG_FLOOR) {
    *out = 0.;
    if (adjacent) *adjacent = 0.;
    return 0;
  }
  if (x < CAMB_BESSEL_SERIES_TRANSITION) {
    *out = equation_bessel_series(ell, x, CAMB_BESSEL_SERIES_TERMS);
    if (adjacent) *adjacent = equation_bessel_series(ell + 1, x, CAMB_BESSEL_SERIES_TERMS);
    return 0;
  }
  j0 = real_sin(x) / x;
  j1 = (j0 - real_cos(x)) / x;
  if (!ell) {
    *out = j0;
    if (adjacent) *adjacent = j1;
    return 0;
  }
  if (ell == 1 || x > ell) {
    previous = j0;
    current = j1;
    for (unsigned order = 1; order < ell; ++order) {
      real_t next = equation_bessel_step(order, x, current, previous);
      previous = current;
      current = next;
    }
    *out = current;
    if (adjacent) *adjacent = equation_bessel_step(ell, x, current, previous);
  } else {
    /* Downward recurrence remains stable in the evanescent regime.
     * Leave a margin past the turning point before normalization.
     */
    unsigned first = ell + (unsigned)CAMB_BESSEL_RECURRENCE_FIXED_MARGIN +
                     (unsigned)(CAMB_BESSEL_RECURRENCE_ELL_MARGIN_FACTOR * real_cbrt(ell + REAL_C(1.)));
    real_t target = 0., upper = 0.;

    previous = 0.;
    current = 1.;
    for (unsigned order = first; order; --order) {
      real_t next = equation_bessel_step(order, x, current, previous);
      if (order == ell) {
        target = current;
        upper = previous;
      }
      previous = current;
      current = next;
      if (real_fabs(current) > CAMB_BESSEL_RECURRENCE_RESCALE_LIMIT) {
        current *= CAMB_BESSEL_RECURRENCE_RESCALE_FACTOR;
        previous *= CAMB_BESSEL_RECURRENCE_RESCALE_FACTOR;
        target *= CAMB_BESSEL_RECURRENCE_RESCALE_FACTOR;
        upper *= CAMB_BESSEL_RECURRENCE_RESCALE_FACTOR;
      }
    }
    /* Choose the safer anchor near a zero of j0 or j1. */
    real_t anchor = real_fabs(j0) >= real_fabs(j1) ? j0 : j1;
    real_t normalization = real_fabs(j0) >= real_fabs(j1) ? current : previous;
    *out = target / normalization * anchor;
    if (adjacent) *adjacent = upper / normalization * anchor;
  }
  return !real_isfinite(*out) || (adjacent && !real_isfinite(*adjacent));
}

int cmb_spherical_bessel(unsigned ell, real_t x, real_t* out) { return bessel_pair(ell, x, out, NULL); }

/** Radial recurrence coefficient in units of the curvature radius.
 * @param curvature Unit curvature sign (+1 closed, -1 open).
 * @param nu Dimensionless radial eigenvalue.
 * @param ell Multipole order.
 * @return sqrt(nu^2 - K*ell^2). */
static real_t curved_radial_coefficient(int curvature, real_t nu, unsigned ell) {
  real_t order = ell;
  return curvature > 0 ? real_sqrt((nu - order) * (nu + order)) : real_hypot(nu, order);
}

/** Evaluate Phi_l and optionally Phi_(l-1) in one recurrence.
 * The two orders have opposite reflection parities across the closed equator.
 * @param ell Multipole order.
 * @param curvature Unit curvature sign (+1 closed, -1 open).
 * @param nu Dimensionless radial eigenvalue (integer > @p ell for closed geometry).
 * @param chi Radial distance in curvature-radius units (in [0, pi] for closed).
 * @param out Output value for Phi_ell(chi).
 * @param lower_order Optional output for Phi_(ell-1)(chi).
 * @return Zero on success, or 1 on invalid input or non-finite result. */
static int hyperspherical_pair(unsigned ell, int curvature, real_t nu, real_t chi, real_t* out, real_t* lower_order) {
  real_t radial, cosine, phase, base, dipole, coefficient, cotangent;
  real_t current, previous, sign = 1., reflection = 1.;
  const real_t rescale = CAMB_BESSEL_RECURRENCE_RESCALE_FACTOR;
  const real_t limit = CAMB_BESSEL_RECURRENCE_RESCALE_LIMIT;

  if (!out || (curvature != -1 && curvature != 1) || !(nu > 0.) || !real_isfinite(nu) || !(chi >= 0.) ||
      !real_isfinite(chi) || ell > CAMB_BESSEL_MAX_ELL)
    return 1;
  if (curvature > 0) {
    if (nu != real_floor(nu) || nu <= ell || chi > MATH_PI) return 1;
    if (chi > MATH_HALF_PI) {
      chi = MATH_PI - chi;
      reflection = -1.;
      sign = real_fmod(nu - ell - 1., 2.) == 0. ? 1. : -1.;
    }
  }
  if (chi == 0.) {
    *out = ell ? 0. : sign;
    if (lower_order) *lower_order = ell == 1 ? reflection * sign : 0.;
    return 0;
  }
  radial = curvature > 0 ? real_sin(chi) : real_sinh(chi);
  cosine = curvature > 0 ? real_cos(chi) : real_cosh(chi);
  phase = nu * chi;
  if (!real_isfinite(phase) || !real_isfinite(radial) || !(radial > 0.)) return 1;
  base = phase == 0. ? 1. : (real_sin(phase) / phase) * (chi / radial);
  if (!ell) {
    *out = sign * base;
    return 0;
  }
  coefficient = curved_radial_coefficient(curvature, nu, 1);
  cotangent = cosine / radial;
  /* Avoid subtracting equal leading terms at the origin. */
  if (real_fmax(phase, chi) < CAMB_CURVATURE_SERIES_TRANSITION) {
    real_t scaled = coefficient * chi;
    dipole = scaled / 3. * (1. + (REAL_C(7.) * curvature * chi * chi - 3. * phase * phase) / 30.);
  } else {
    dipole = (cosine * base - real_cos(phase)) / (radial * coefficient);
  }
  if (ell == 1) {
    *out = sign * dipole;
    if (lower_order) *lower_order = reflection * sign * base;
    return !real_isfinite(*out);
  }
  if (nu * radial > real_sqrt(equation_ell_factor(ell))) {
    previous = base;
    current = dipole;
    for (unsigned order = 1; order < ell; ++order) {
      real_t next_coefficient = curved_radial_coefficient(curvature, nu, order + 1);
      real_t next = ((REAL_C(2.) * order + REAL_C(1.)) * (cotangent / next_coefficient) * current -
                     (coefficient / next_coefficient) * previous);
      previous = current;
      current = next;
      coefficient = next_coefficient;
    }
  } else {
    /* The regular solution is minimal above the turning point. In a closed
     * model the recurrence also terminates exactly at order nu.
     */
    unsigned first = ell + (unsigned)CAMB_BESSEL_RECURRENCE_FIXED_MARGIN +
                     (unsigned)(CAMB_BESSEL_RECURRENCE_ELL_MARGIN_FACTOR * real_cbrt(ell + REAL_C(1.)));
    if (curvature > 0 && nu - 1. < first) first = (unsigned)(nu - 1.);
    real_t target = 0., adjacent = 0.;
    previous = 0.;
    current = 1.;
    for (unsigned order = first; order; --order) {
      real_t lower = curved_radial_coefficient(curvature, nu, order);
      real_t upper = curved_radial_coefficient(curvature, nu, order + 1);
      real_t multiplier = ((REAL_C(2.) * order + REAL_C(1.)) / lower) * cotangent;

      if (order == ell) target = current;
      if (order == ell - 1) adjacent = current;
      if (!real_isfinite(multiplier)) {
        if (lower_order) *lower_order = 0.;
        *out = 0.;
        return 0;
      }
      while (real_fabs(current) > limit / real_fmax(1., real_fabs(multiplier))) {
        current *= rescale;
        previous *= rescale;
        target *= rescale;
        adjacent *= rescale;
      }
      real_t next = multiplier * current - (upper / lower) * previous;
      previous = current;
      current = next;
    }
    int use_base = real_fabs(base) >= real_fabs(dipole);
    real_t normal = use_base ? current : previous;
    real_t amplitude = use_base ? base : dipole;
    current = target / normal * amplitude;
    if (lower_order) previous = adjacent / normal * amplitude;
  }
  *out = sign * current;
  if (lower_order) *lower_order = reflection * sign * previous;
  return !real_isfinite(*out) || (lower_order && !real_isfinite(*lower_order));
}

int cmb_hyperspherical_bessel(unsigned ell, int curvature, real_t nu, real_t chi, real_t* out) {
  return hyperspherical_pair(ell, curvature, nu, chi, out, NULL);
}

int cmb_hyperspherical_derivative(unsigned ell, int curvature, real_t nu, real_t chi, real_t* value, real_t* slope) {
  real_t lower;
  if (ell < 2 || !slope || value == slope || hyperspherical_pair(ell, curvature, nu, chi, value, &lower)) return 1;
  if (chi == 0. || (curvature > 0 && chi == MATH_PI)) {
    *slope = 0.;
    return 0;
  }
  real_t cotangent = equation_radial_inverse(curvature, chi);
  *slope = curved_radial_coefficient(curvature, nu, ell) * lower - (ell + 1.) * cotangent * *value;
  return !real_isfinite(*slope);
}
/** Normalized curvature sign, inverse curvature radius, and radial eigenvalue. */
struct radial_mode {
  int sign;
  real_t inverse_radius, nu;
};

/** Convert dimensional eigenvalues to the radial-function convention.
 * @param q Radial eigenvalue in Mpc^-1.
 * @param curvature Spatial curvature K in Mpc^-2.
 * @param mode Destination radial mode descriptor.
 * @return Zero on success, or 1 on invalid or non-finite input. */
static int radial_mode(real_t q, real_t curvature, struct radial_mode* mode) {
  if (!(q > 0.) || !real_isfinite(q) || !real_isfinite(curvature)) return 1;
  mode->sign = (curvature > 0.) - (curvature < 0.);
  mode->inverse_radius = real_sqrt(real_fabs(curvature));
  mode->nu = mode->sign ? q / mode->inverse_radius : q;
  if (mode->sign > 0) mode->nu = equation_closed_harmonic(mode->nu);
  return !real_isfinite(mode->nu);
}

/** Evaluate the normalized radial function at a comoving distance.
 * @param mode Radial mode descriptor.
 * @param ell Multipole order.
 * @param chi Comoving radial distance in Mpc.
 * @param out Output radial function value.
 * @return Zero on success, or 1 on evaluation error. */
static int radial_at(const struct radial_mode* mode, unsigned ell, real_t chi, real_t* out) {
  if (!mode->sign) return cmb_spherical_bessel(ell, mode->nu * chi, out);
  return cmb_hyperspherical_bessel(ell, mode->sign, mode->nu, mode->inverse_radius * chi, out);
}

int cmb_project_source_curved(unsigned ell, real_t q, real_t curvature, real_t today, const real_t* eta,
                              const real_t* source, size_t count, real_t* out) {
  real_t sum = 0., previous = 0.;
  struct radial_mode mode;

  if (!eta || !source || !out || count < 2 || !real_isfinite(today) || today <= 0. || radial_mode(q, curvature, &mode))
    return 1;
  for (size_t i = 0; i < count; ++i) {
    real_t radial, value;

    if (!real_isfinite(eta[i]) || eta[i] < 0. || eta[i] > today || (i && eta[i] <= eta[i - 1]) ||
        !real_isfinite(source[i]))
      return 1;
    if (radial_at(&mode, ell, today - eta[i], &radial)) return 1;
    value = source[i] * radial;
    if (i) sum += .5 * (eta[i] - eta[i - 1]) * (previous + value);
    previous = value;
  }
  if (!real_isfinite(sum)) return 1;
  *out = sum;
  return 0;
}

int cmb_project_source(unsigned ell, real_t k, real_t today, const real_t* eta, const real_t* source, size_t count,
                       real_t* out) {
  return cmb_project_source_curved(ell, k, 0., today, eta, source, count, out);
}

/** Integrate pre-projected temperature transfer nodes into paired TT C_l in uK^2.
 * @param cosmology Cosmology supplying CMB temperature.
 * @param ell Multipole order.
 * @param k Physical wavenumbers in Mpc^-1.
 * @param power Primordial power table aligned with @p k.
 * @param nodes Projected transfer nodes aligned with @p k.
 * @param k_count Odd number of wavenumbers (at least 3).
 * @param out Destination paired TT power and grid-change diagnostics.
 * @return Zero on success, or 1 on quadrature error or non-finite output. */
static int integrate_tt(const cmb_cosmology_t* cosmology, int ell, const real_t* k, const transfer_power_t* power,
                        const camb_mode_transfer_t* nodes, size_t k_count, scalar_tt_t* out) {
  angular_result_t spectra;
  real_t scale, lqc, gr;

  camb_power_grid_t grid = {0};
  if (camb_scalar_power_grid(0., k, power, k_count, &grid)) return 1;
  int failed = camb_integrate_spectra(&grid, ell, cosmology->temperature, nodes, NULL, &spectra, NULL);
  camb_power_grid_release(&grid);
  if (failed) return 1;
  scale = equation_cmb_microkelvin(cosmology->temperature);
  lqc = spectra.lqc_cl.tt * scale * scale;
  gr = spectra.gr_cl.tt * scale * scale;
  if (!real_isfinite(lqc) || !real_isfinite(gr)) return 1;
  *out = (scalar_tt_t){lqc, gr, spectra.grid_change, spectra.gr_grid_change};
  return 0;
}

int cmb_scalar_tt(const cmb_cosmology_t* cosmology, int ell, const real_t* eta, size_t eta_count, const real_t* k,
                  const transfer_power_t* power, size_t k_count, const real_t* sources, scalar_tt_t* out) {
  camb_mode_transfer_t* nodes;
  int rc = 1;

  if (!out || !sources || !eta || !k || !power || !camb_spectra_inputs_valid(cosmology, &ell, 1) || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || eta_count < 2 || k_count < 3 || !(k_count % 2) ||
      k_count > ANGULAR_GRID_MAX_NODES || eta_count > SIZE_MAX / k_count / sizeof *sources)
    return 1;
  nodes = calloc(k_count, sizeof *nodes);
  if (!nodes) return 1;
  for (size_t i = 0; i < k_count; ++i) {
    if (cmb_project_source((unsigned)ell, k[i], eta[eta_count - 1], eta, sources + i * eta_count, eta_count,
                           &nodes[i].t))
      goto out_free;
  }
  rc = integrate_tt(cosmology, ell, k, power, nodes, k_count, out);
out_free:
  free(nodes);
  return rc;
}

int cmb_bessel_derivatives(unsigned ell, real_t x, real_t* j, real_t* dj, real_t* d2j) {
  real_t next;

  if (ell < 2 || !j || !dj || !d2j || bessel_pair(ell, x, j, &next)) return 1;
  if (x >= CAMB_BESSEL_SERIES_TRANSITION) {
    equation_bessel_derivatives(ell, x, *j, next, dj, d2j);
  } else {
    real_t lower, lower2, next2;
    real_t order = ell;
    real_t a = order / (2. * order + 1.), b = 1. - a;
    real_t a_lower = (order - 1.) / (2. * order - 1.);
    real_t a_upper = (order + 1.) / (2. * order + 3.);

    if (cmb_spherical_bessel(ell - 1, x, &lower) || cmb_spherical_bessel(ell - 2, x, &lower2) ||
        cmb_spherical_bessel(ell + 2, x, &next2))
      return 1;
    /* These derivative recurrences include the exact x=0 limit. */
    *dj = a * lower - b * next;
    *d2j = a * a_lower * lower2 - (a * (1. - a_lower) + b * a_upper) * *j + b * (1. - a_upper) * next2;
  }
  return 0;
}

static int tensor_curved_radial(const struct radial_mode* mode, unsigned ell, real_t q, real_t k, real_t curvature,
                                real_t distance, real_t* temperature, real_t* electric, real_t* magnetic);

int camb_tensor_transfer_curved(unsigned ell, real_t q, real_t curvature, const cmb_history_t* history,
                                const camb_tensor_source_t* source, size_t count, camb_mode_transfer_t* out) {
  real_t previous[3] = {0}, sum[3] = {0}, today, norm;
  struct radial_mode mode;
  real_t k;

  if (!history || !history->background || !history->thermo || !source || !out || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || count < 2 || history->count != count || radial_mode(q, curvature, &mode))
    return 1;
  if (curvature > 0.) {
    real_t cutoff = MATH_SQRT_THREE * mode.inverse_radius;

    k = equation_root_difference(q, cutoff);
  } else {
    k = real_hypot(q, MATH_SQRT_THREE * mode.inverse_radius);
  }
  if (!(k > 0.) || !real_isfinite(k) || (mode.sign > 0 && mode.nu <= ell)) return 1;
  today = history->background[count - 1].eta;
  norm = equation_spin_two_norm(ell);
  for (size_t i = 0; i < count; ++i) {
    const thermo_point_t* thermo = history->thermo + i;
    real_t eta = history->background[i].eta, x = k * (today - eta);
    real_t radial_t, radial_e, radial_b, value[3];
    real_t polarization = CAMB_PHOTON_POLARIZATION_NORMALIZATION * source[i].polter * thermo->visibility_mpc_inv;

    if (!real_isfinite(x) || !real_isfinite(eta) || eta < 0. || (i && eta <= history->background[i - 1].eta)) return 1;
    if (mode.sign) {
      if (tensor_curved_radial(&mode, ell, q, k, curvature, today - eta, &radial_t, &radial_e, &radial_b)) return 1;
    } else if (x < CAMB_BESSEL_SMALL_ARGUMENT_THRESHOLD) {
      radial_t = CAMB_PHOTON_RADIAL_QUADRUPOLE_LIMIT;
      for (unsigned j = 3; j <= ell && radial_t != 0.; ++j) radial_t *= x / (REAL_C(2.) * j + REAL_C(1.));
      radial_e = (ell + REAL_C(1.)) * (ell + REAL_C(2.)) * radial_t;
      radial_b = 2. * (ell + REAL_C(2.)) * x * radial_t;
    } else {
      real_t j, dj, d2j;
      if (cmb_bessel_derivatives(ell, x, &j, &dj, &d2j)) return 1;
      radial_t = (j / x) / x;
      radial_e = d2j + 4. * dj / x + 2. * radial_t - j;
      radial_b = 2. * (dj + 2. * j / x);
    }
    /* Integrate the polarization source derivatives by parts so
     * only the Bessel kernel is differentiated.
     */
    value[0] = (k * source[i].shear * thermo->transmission + polarization) * radial_t;
    value[1] = polarization * radial_e;
    value[2] = polarization * radial_b;
    for (size_t j = 0; j < 3; ++j) {
      if (!real_isfinite(value[j])) return 1;
      if (i) sum[j] += .5 * (eta - history->background[i - 1].eta) * (previous[j] + value[j]);
      previous[j] = value[j];
    }
  }
  sum[0] *= norm / 4.;
  if (!real_isfinite(sum[0]) || !real_isfinite(sum[1]) || !real_isfinite(sum[2])) return 1;
  out->t = sum[0];
  out->e = sum[1] / 4.;
  out->b = sum[2] / 4.;
  return 0;
}

int camb_tensor_transfer(unsigned ell, real_t k, const cmb_history_t* history, const camb_tensor_source_t* source,
                         size_t count, camb_mode_transfer_t* out) {
  return camb_tensor_transfer_curved(ell, k, 0., history, source, count, out);
}

/** Return the transverse comoving distance in curvature-radius units.
 * @param mode Curved radial mode descriptor.
 * @param distance Comoving radial distance in Mpc.
 * @return sin(chi) for closed or sinh(chi) for open geometry. */
static real_t transverse_distance(const struct radial_mode* mode, real_t distance) {
  real_t x = mode->inverse_radius * distance;
  return mode->sign > 0 ? real_sin(x) : real_sinh(x);
}

/** Evaluate radial derivatives with respect to distance, divided by k and k^2.
 * @param mode Radial mode descriptor.
 * @param ell Multipole order.
 * @param distance Comoving radial distance in Mpc.
 * @param radial Output radial function value.
 * @param first Output first derivative scaled by 1/k.
 * @param second Output second derivative scaled by 1/k^2.
 * @return Zero on success, or 1 on invalid input or non-finite result. */
static int radial_derivatives(const struct radial_mode* mode, unsigned ell, real_t distance, real_t* radial,
                              real_t* first, real_t* second) {
  if (!mode->sign) return cmb_bessel_derivatives(ell, mode->nu * distance, radial, first, second);

  real_t chi = mode->inverse_radius * distance;
  if (!real_isfinite(chi) || chi < 0. || (mode->sign > 0 && (mode->nu <= ell || chi >= MATH_PI))) return 1;
  real_t k_radius = curved_radial_coefficient(mode->sign, mode->nu, 1);
  real_t phase = k_radius * chi;
  if (real_fmax(chi, phase) < CAMB_BESSEL_SMALL_ARGUMENT_THRESHOLD) {
    real_t leading = curved_radial_coefficient(mode->sign, mode->nu, 2) / k_radius / 15.;
    for (unsigned order = 3; order <= ell && leading != 0.; ++order)
      leading *= chi * curved_radial_coefficient(mode->sign, mode->nu, order) / (REAL_C(2.) * order + REAL_C(1.));
    *radial = leading * phase * phase;
    *first = ell * leading * phase;
    *second = ell * (ell - REAL_C(1.)) * leading;
    return 0;
  }
  real_t slope;
  if (cmb_hyperspherical_derivative(ell, mode->sign, mode->nu, chi, radial, &slope)) return 1;
  real_t transverse = transverse_distance(mode, distance);
  real_t cosine = mode->sign > 0 ? real_cos(chi) : real_cosh(chi);
  real_t inverse = REAL_C(1.) / (k_radius * transverse);
  real_t cotangent = cosine * inverse;
  *first = slope / k_radius;
  *second = -2. * cotangent * *first + (equation_ell_factor(ell) * inverse * inverse - 1.) * *radial;
  return !real_isfinite(*first) || !real_isfinite(*second);
}

/** Project curved tensor radial kernels after integrating visibility derivatives by parts.
 * The derivatives from radial_derivatives are scaled by the radial
 * wavenumber sqrt(q^2-K), while tensor propagation uses sqrt(q^2-3K).
 * @param mode Curved radial mode descriptor.
 * @param ell Multipole order.
 * @param q Radial eigenvalue in Mpc^-1.
 * @param k Physical tensor wavenumber sqrt(q^2 - 3K) in Mpc^-1.
 * @param curvature Spatial curvature K in Mpc^-2.
 * @param distance Comoving radial distance in Mpc.
 * @param temperature Output temperature radial kernel.
 * @param electric Output E-mode polarization radial kernel.
 * @param magnetic Output B-mode polarization radial kernel.
 * @return Zero on success, or 1 on invalid argument or evaluation error. */
static int tensor_curved_radial(const struct radial_mode* mode, unsigned ell, real_t q, real_t k, real_t curvature,
                                real_t distance, real_t* temperature, real_t* electric, real_t* magnetic) {
  real_t chi = mode->inverse_radius * distance;
  real_t radial_k = mode->inverse_radius * curved_radial_coefficient(mode->sign, mode->nu, 1);
  real_t phase = radial_k * distance;
  real_t scale = radial_k / k;

  if (!real_isfinite(chi) || chi < 0. || (mode->sign > 0 && chi >= MATH_PI)) return 1;
  if (real_fmax(chi, phase) < CAMB_BESSEL_SMALL_ARGUMENT_THRESHOLD) {
    real_t leading = curved_radial_coefficient(mode->sign, mode->nu, 2) * mode->inverse_radius / radial_k / 15.;

    for (unsigned order = 3; order <= ell && leading != 0.; ++order)
      leading *= chi * curved_radial_coefficient(mode->sign, mode->nu, order) / (REAL_C(2.) * order + REAL_C(1.));
    *temperature = scale * leading;
    *electric = scale * (ell + REAL_C(1.)) * (ell + REAL_C(2.)) * leading;
    *magnetic = 2. * (q / k) * (ell + REAL_C(2.)) * phase * leading;
    return 0;
  }
  real_t radial, first, second;
  if (radial_derivatives(mode, ell, distance, &radial, &first, &second)) return 1;
  real_t inverse = mode->inverse_radius / (radial_k * transverse_distance(mode, distance));
  real_t cotangent = (mode->sign > 0 ? real_cos(chi) : real_cosh(chi)) * inverse;
  real_t potential = (k / radial_k) * (k / radial_k) + 6. * (curvature / radial_k) / radial_k;
  real_t transverse = radial * inverse * inverse;

  *temperature = scale * transverse;
  *electric = scale * (second + 4. * cotangent * first + 2. * transverse - potential * radial);
  *magnetic = 2. * (q / k) * (first + 2. * cotangent * radial);
  return 0;
}

int cmb_temperature_transfer_curved(unsigned ell, real_t q, real_t curvature, const cmb_history_t* history,
                                    const scalar_temperature_terms_t* terms, size_t count, real_t* out) {
  real_t today, previous_eta = 0., previous = 0., sum = 0.;
  struct radial_mode mode;

  if (!history || !history->background || !history->thermo || !terms || !out || ell < 2 || ell > ANGULAR_GRID_MAX_ELL ||
      count < 2 || count != history->count || radial_mode(q, curvature, &mode))
    return 1;
  today = history->background[count - 1].eta;
  for (size_t i = 0; i < count; ++i) {
    const thermo_point_t* thermo = history->thermo + i;
    const scalar_temperature_terms_t* source = terms + i;
    real_t eta = history->background[i].eta;
    real_t j, dj, d2j, value;

    if (!real_isfinite(eta) || eta < 0. || (i && eta <= previous_eta) ||
        radial_derivatives(&mode, ell, today - eta, &j, &dj, &d2j))
      return 1;
    /* Multipole projection of i*mu gives -j', and P2(mu)
     * gives -(j+3j'')/2. Keep derivatives on the radial kernel.
     */
    value = thermo->visibility_mpc_inv *
                (source->monopole * j - source->dipole * dj - .5 * source->quadrupole * (j + 3. * d2j)) +
            thermo->transmission * source->integrated_potential * j;
    if (!real_isfinite(value)) return 1;
    if (i) sum += .5 * (eta - previous_eta) * (previous + value);
    previous_eta = eta;
    previous = value;
  }
  if (!real_isfinite(sum)) return 1;
  *out = sum;
  return 0;
}

int cmb_temperature_transfer(unsigned ell, real_t k, const cmb_history_t* history,
                             const scalar_temperature_terms_t* terms, size_t count, real_t* out) {
  return cmb_temperature_transfer_curved(ell, k, 0., history, terms, count, out);
}

int cmb_polarization_transfer_curved(unsigned ell, real_t q, real_t curvature, const cmb_history_t* history,
                                     const real_t* polter, size_t count, real_t* out) {
  real_t previous = 0., sum = 0., normalization, today, k_radius;
  struct radial_mode mode;

  if (!history || !history->background || !history->thermo || !polter || !out || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || count < 2 || count != history->count || radial_mode(q, curvature, &mode))
    return 1;
  today = history->background[count - 1].eta;
  if (mode.sign > 0 && (mode.nu <= ell || mode.inverse_radius * (today - history->background[0].eta) >= MATH_PI))
    return 1;
  k_radius = mode.sign ? curved_radial_coefficient(mode.sign, mode.nu, 1) : q;
  normalization = CAMB_PHOTON_POLARIZATION_NORMALIZATION * equation_spin_two_norm(ell);
  for (size_t i = 0; i < count; ++i) {
    real_t eta = history->background[i].eta;
    real_t distance = today - eta;
    real_t x = mode.sign ? mode.inverse_radius * distance : q * distance;
    real_t kernel, value;

    if (!real_isfinite(eta) || eta < 0. || (i && eta <= history->background[i - 1].eta)) return 1;
    if (real_fmax(x, k_radius * distance * (mode.sign ? mode.inverse_radius : 1.)) <
        CAMB_BESSEL_SMALL_ARGUMENT_THRESHOLD) {
      /* Leading radial series divided by (k f_K)^2 at the observer. */
      kernel = mode.sign ? curved_radial_coefficient(mode.sign, mode.nu, 2) / k_radius / 15.
                         : CAMB_PHOTON_RADIAL_QUADRUPOLE_LIMIT;
      for (unsigned j = 3; j <= ell && kernel != 0.; ++j) {
        real_t argument = mode.sign ? x * curved_radial_coefficient(mode.sign, mode.nu, j) : x;
        kernel *= argument / (REAL_C(2.) * j + REAL_C(1.));
      }
    } else {
      if (radial_at(&mode, ell, distance, &kernel)) return 1;
      real_t scaled_distance = mode.sign ? k_radius * transverse_distance(&mode, distance) : x;
      kernel = (kernel / scaled_distance) / scaled_distance;
    }
    value = history->thermo[i].visibility_mpc_inv * polter[i] * kernel;
    if (!real_isfinite(value)) return 1;
    if (i) sum += .5 * (eta - history->background[i - 1].eta) * (previous + value);
    previous = value;
  }
  sum *= normalization;
  if (!real_isfinite(sum)) return 1;
  *out = sum;
  return 0;
}

int cmb_polarization_transfer(unsigned ell, real_t k, const cmb_history_t* history, const real_t* polter, size_t count,
                              real_t* out) {
  return cmb_polarization_transfer_curved(ell, k, 0., history, polter, count, out);
}

/** Evaluate the geometric lensing-potential kernel times the Weyl source.
 * @param mode Radial mode descriptor.
 * @param eta Conformal time of the lens in Mpc.
 * @param today Present-day conformal time in Mpc.
 * @param scattering Conformal time of last scattering in Mpc.
 * @param weyl Weyl potential source value at @p eta.
 * @return Lensing source integrand factor in Mpc^-1. */
static real_t lensing_source(const struct radial_mode* mode, real_t eta, real_t today, real_t scattering, real_t weyl) {
  if (!mode->sign) return equation_lensing_source(weyl, eta - scattering, today - scattering, today - eta);
  /* The curved radial kernels use distances in units of the curvature radius.
   */
  return mode->inverse_radius * equation_lensing_source(weyl, transverse_distance(mode, eta - scattering),
                                                        transverse_distance(mode, today - scattering),
                                                        transverse_distance(mode, today - eta));
}

/** Evaluate the Limber approximation for small-scale lensing-potential projection.
 * CAMB cmbmain.f90, small-scale potential projection. Evaluate
 * the time-interpolated source at q f_K(chi) = ell + 1/2.
 * @param ell Multipole order.
 * @param q Radial eigenvalue in Mpc^-1.
 * @param mode Radial mode descriptor.
 * @param history Built CMB history.
 * @param scattering Conformal time of last scattering in Mpc.
 * @param weyl Weyl potential source aligned with @p history.
 * @param out Output dimensionless lensing-potential transfer.
 * @return Zero on success, or 1 if the mode is out of closed-space range or non-finite. */
static int limber_lensing(unsigned ell, real_t q, const struct radial_mode* mode, const cmb_history_t* history,
                          real_t scattering, const real_t* weyl, real_t* out) {
  const late_point_t* axis = history->background;
  size_t lo = 0, hi = history->count - 1;
  real_t today = axis[hi].eta, order = ell + REAL_C(.5), radius = order / q;
  real_t distance = radius, jacobian = 1.;
  if (mode->sign) {
    real_t r = order / mode->nu;
    if (mode->sign > 0 && r >= 1.) return 1;
    distance = equation_radial_angle(mode->sign, r) / mode->inverse_radius;
    real_t ratio = ell / mode->nu;
    jacobian = real_sqrt(1. - mode->sign * ratio * ratio);
  }
  real_t eta = today - distance;
  if (eta <= scattering || distance < CAMB_PROJECTION_TODAY_MARGIN) {
    *out = 0.;
    return 0;
  }
  while (hi - lo > 1) {
    size_t mid = lo + (hi - lo) / 2;
    if (axis[mid].eta <= eta)
      lo = mid;
    else
      hi = mid;
  }
  real_t source[2] = {0};
  for (size_t i = lo; i <= hi; ++i) {
    real_t t = axis[i].eta;
    if (t <= scattering || today - t < CAMB_PROJECTION_TODAY_MARGIN) continue;
    source[i - lo] = lensing_source(mode, t, today, scattering, weyl[i]);
  }
  real_t fraction = (eta - axis[lo].eta) / (axis[hi].eta - axis[lo].eta);
  real_t result =
      ((1. - fraction) * source[0] + fraction * source[1]) * (MATH_SQRT_HALF_PI / real_sqrt(order * jacobian)) / q;
  if (!real_isfinite(result) || !(fraction >= 0. && fraction <= 1.)) return 1;
  *out = result;
  return 0;
}

/** Multiply the lensing source by the radial kernel at conformal time @p eta.
 * @param ell Multipole order.
 * @param mode Radial mode descriptor.
 * @param eta Conformal time of the lens in Mpc.
 * @param today Present-day conformal time in Mpc.
 * @param last_scattering Conformal time of last scattering in Mpc.
 * @param weyl Weyl potential source value at @p eta.
 * @param out Output integrand value.
 * @return Zero on success, or 1 on radial evaluation error or non-finite result. */
static int lensing_integrand(unsigned ell, const struct radial_mode* mode, real_t eta, real_t today,
                             real_t last_scattering, real_t weyl, real_t* out) {
  real_t distance = today - eta, radial;

  if (radial_at(mode, ell, distance, &radial)) return 1;
  *out = lensing_source(mode, eta, today, last_scattering, weyl) * radial;
  return !real_isfinite(*out);
}

int cmb_lensing_transfer_curved(unsigned ell, real_t q, real_t curvature, const cmb_history_t* history,
                                real_t last_scattering, const real_t* weyl, size_t count, real_t* out) {
  real_t today, stop, sum = 0., previous_end = 0.;
  int have_previous = 0;
  struct radial_mode mode;

  if (!history || !history->background || !weyl || !out || ell < 2 || ell > ANGULAR_GRID_MAX_ELL ||
      radial_mode(q, curvature, &mode) || count < 2 || count != history->count)
    return 1;
  today = history->background[count - 1].eta;
  stop = today - CAMB_PROJECTION_TODAY_MARGIN;
  if (!real_isfinite(today) || !real_isfinite(last_scattering) ||
      !(last_scattering >= history->background[0].eta && last_scattering < stop))
    return 1;
  if (mode.sign > 0 && mode.inverse_radius * (today - last_scattering) >= MATH_PI) return 1;
  if (history->limber_phi_lmin && ell >= history->limber_phi_lmin)
    return limber_lensing(ell, q, &mode, history, last_scattering, weyl, out);
  for (size_t i = 1; i < count; ++i) {
    real_t left = history->background[i - 1].eta;
    real_t right = history->background[i].eta;
    real_t begin, end, a, b, slope;

    if (!real_isfinite(left) || left < 0. || !real_isfinite(right) || right <= left || !real_isfinite(weyl[i - 1]) ||
        !real_isfinite(weyl[i]))
      return 1;
    begin = real_fmax(left, last_scattering);
    end = real_fmin(right, stop);
    if (end <= begin) continue;
    slope = (weyl[i] - weyl[i - 1]) / (right - left);
    if (have_previous) {
      a = previous_end;
    } else if (lensing_integrand(ell, &mode, begin, today, last_scattering, weyl[i - 1] + (begin - left) * slope, &a)) {
      return 1;
    }
    if (lensing_integrand(ell, &mode, end, today, last_scattering,
                          end == right ? weyl[i] : weyl[i - 1] + (end - left) * slope, &b))
      return 1;
    previous_end = b;
    have_previous = 1;
    sum += .5 * (end - begin) * (a + b);
  }
  if (!real_isfinite(sum)) return 1;
  *out = sum;
  return 0;
}

int cmb_lensing_transfer(unsigned ell, real_t k, const cmb_history_t* history, real_t last_scattering,
                         const real_t* weyl, size_t count, real_t* out) {
  return cmb_lensing_transfer_curved(ell, k, 0., history, last_scattering, weyl, count, out);
}

int cmb_temperature_tt(const cmb_cosmology_t* cosmology, int ell, const cmb_history_t* history, const real_t* k,
                       const transfer_power_t* power, size_t k_count, const scalar_temperature_terms_t* terms,
                       scalar_tt_t* out) {
  camb_mode_transfer_t* nodes;
  int rc = 1;

  if (!out || !terms || !history || !k || !power || !camb_spectra_inputs_valid(cosmology, &ell, 1) || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || history->count < 2 || k_count < 3 || !(k_count % 2) ||
      k_count > ANGULAR_GRID_MAX_NODES || history->count > SIZE_MAX / k_count / sizeof *terms)
    return 1;
  nodes = calloc(k_count, sizeof *nodes);
  if (!nodes) return 1;
  for (size_t i = 0; i < k_count; ++i) {
    if (cmb_temperature_transfer((unsigned)ell, k[i], history, terms + i * history->count, history->count, &nodes[i].t))
      goto out_free;
  }
  rc = integrate_tt(cosmology, ell, k, power, nodes, k_count, out);
out_free:
  free(nodes);
  return rc;
}
