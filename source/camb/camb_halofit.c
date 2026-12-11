/* Port of the original Halofit fitting branches in CAMB halofit.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_halofit.h>
#include <camb/camb_initial_power.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>

/** Fitted Halofit parameters evaluated at the nonlinear scale for one epoch. */
struct fitting_terms {
  real_t a, b, c, mu, nu, alpha, beta, gamma;
  real_t f1, f2, f3;
};

/** Gaussian-smoothed variance and radial moments determining its slope and curvature. */
struct variance {
  real_t value, slope_moment, curvature_moment;
};

/** Integrate H0 times the conformal distance in log scale factor.
 * @param model Cosmology supplying the endpoint and density fractions.
 * @param radiation Radiation fraction today.
 * @param first Scale factor at last scattering.
 * @param w Trial present equation of state.
 * @param wa Coefficient of 1 − a in the dark energy equation of state.
 * @return Dimensionless distance, or NaN on an invalid expansion history.
 */
static real_t casarini_distance(const camb_halofit_cosmology_t* model, real_t radiation, real_t first, real_t w,
                                real_t wa) {
  real_t curvature = 1. - model->omega_m0 - model->omega_de0 - radiation;
  real_t lower = real_log(first);
  real_t step = (real_log(model->a) - lower) / (real_t)HALOFIT_DISTANCE_INTERVALS;
  real_t sum = 0.;

  for (size_t j = 0; j <= HALOFIT_DISTANCE_INTERVALS; ++j) {
    real_t a = real_exp(lower + (real_t)j * step);
    real_t dark = model->omega_de0 * equation_cpl_density_scaled_a4(a, w, wa);
    real_t expansion = radiation + a * model->omega_m0 + a * a * curvature + dark;
    real_t weight = j == 0 || j == HALOFIT_DISTANCE_INTERVALS ? 1. : j % 2 ? 4. : 2.;

    if (!(expansion > 0.) || !real_isfinite(expansion)) return NAN;
    sum += weight * a / real_sqrt(expansion);
  }
  return sum * step / 3.;
}

int camb_casarini_equivalent_w(const camb_halofit_cosmology_t* cosmology, real_t omega_r0, real_t last_scattering_a,
                               real_t* equivalent_w) {
  real_t low, high, target;

  if (!cosmology || !equivalent_w || !(last_scattering_a > 0.) ||
      !(last_scattering_a < cosmology->a && cosmology->a <= 1.) || !real_isfinite(omega_r0) || omega_r0 < 0. ||
      !real_isfinite(cosmology->omega_m0) || cosmology->omega_m0 <= 0. || !real_isfinite(cosmology->omega_de0) ||
      cosmology->omega_de0 < 0. || !real_isfinite(cosmology->w) || !real_isfinite(cosmology->wa))
    return 1;
  if (cosmology->wa == 0. || cosmology->omega_de0 == 0.) {
    *equivalent_w = cosmology->w;
    return 0;
  }
  /* The equivalent w lies between the extreme instantaneous equations
   * of state. These also bound the CPL density over a <= 1.
   */
  low = real_fmin(cosmology->w, cosmology->w + cosmology->wa);
  high = real_fmax(cosmology->w, cosmology->w + cosmology->wa);
  target = casarini_distance(cosmology, omega_r0, last_scattering_a, cosmology->w, cosmology->wa);
  if (!(target > 0.) || !real_isfinite(target)) return 1;
  for (size_t i = 0; i < HALOFIT_ROOT_ITERATIONS; ++i) {
    real_t mid = .5 * low + .5 * high;
    real_t distance = casarini_distance(cosmology, omega_r0, last_scattering_a, mid, 0.);

    if (!real_isfinite(distance)) return 1;
    if (real_fabs(distance / target - 1.) <= HALOFIT_DISTANCE_RELATIVE_TOLERANCE) {
      *equivalent_w = mid;
      return 0;
    }
    if (distance > target)
      low = mid;
    else
      high = mid;
  }
  return 1;
}

int camb_halofit_casarini(const camb_halofit_cosmology_t* cosmology, real_t omega_r0, real_t last_scattering_a,
                          const real_t* k, const real_t* linear, size_t count, real_t* nonlinear,
                          camb_halofit_scale_t* scale) {
  real_t w;
  camb_halofit_cosmology_t equivalent;

  if (camb_casarini_equivalent_w(cosmology, omega_r0, last_scattering_a, &w)) return 1;
  equivalent = *cosmology;
  equivalent.w = w;
  equivalent.wa = 0.;
  equivalent.version = CAMB_HALOFIT_TAKAHASHI;
  return camb_halofit(&equivalent, k, linear, count, nonlinear, scale);
}

/** Integrate the Gaussian-smoothed density variance and its radius moments.
 * @param table Linear power in cubic Mpc at wavenumbers in inverse Mpc.
 * @param h Reduced Hubble parameter H0 / (100 km/s/Mpc).
 * @param radius Smoothing radius in Mpc/h.
 * @param out Variance, slope and curvature moments.
 * @return Zero on success and nonzero on failure.
 */
static int gaussian_variance(const camb_power_table_t* table, real_t h, real_t radius, struct variance* out) {
  struct variance sum = {0};

  /* CAMB maps the semi-infinite k/h integral to uniform midpoints in t.
   */
  for (size_t i = 0; i < HALOFIT_VARIANCE_SAMPLES; ++i) {
    real_t t = ((real_t)i + .5) / (real_t)HALOFIT_VARIANCE_SAMPLES;
    real_t kh = REAL_C(1.) / t - 1.;
    real_t x = kh * radius, x2 = x * x;
    real_t k = kh * h, power, weighted;

    if (x2 > HALOFIT_GAUSSIAN_EXPONENT_CUTOFF) continue;
    if (camb_power_table_value(table, k, &power)) return 1;
    weighted =
        power * real_exp(-x2) * k * k * k / (MATH_TWO_PI_SQUARED * kh * t * t * (real_t)HALOFIT_VARIANCE_SAMPLES);
    sum.value += weighted;
    sum.slope_moment += 2. * x2 * weighted;
    sum.curvature_moment += 4. * x2 * (1. - x2) * weighted;
  }
  if (!real_isfinite(sum.value) || !real_isfinite(sum.slope_moment) || !real_isfinite(sum.curvature_moment)) return 1;
  *out = sum;
  return 0;
}

/** Locate unit Gaussian variance by bisection in log radius.
 * @param table Linear power in cubic Mpc at wavenumbers in inverse Mpc.
 * @param h Reduced Hubble parameter H0 / (100 km/s/Mpc).
 * @param out Nonlinear wavenumber, effective index and curvature.
 * @return Zero on success and nonzero on failure.
 */
static int nonlinear_scale(const camb_power_table_t* table, real_t h, camb_halofit_scale_t* out) {
  real_t low = HALOFIT_LOG_RADIUS_MIN;
  real_t high = HALOFIT_LOG_RADIUS_MAX;

  for (size_t i = 0; i < HALOFIT_ROOT_ITERATIONS; ++i) {
    real_t log_radius = .5 * (low + high);
    real_t radius = real_pow(10., log_radius);
    struct variance measured;

    if (gaussian_variance(table, h, radius, &measured)) return 1;
    real_t difference = real_sqrt(measured.value) - 1.;

    if (real_fabs(difference) <= HALOFIT_VARIANCE_TOLERANCE) {
      real_t slope = measured.slope_moment / measured.value;
      *out =
          (camb_halofit_scale_t){h / radius, -3. + slope, slope * slope + measured.curvature_moment / measured.value};
      return 0;
    }
    if (difference > 0.)
      low = log_radius;
    else
      high = log_radius;
    if (high < HALOFIT_LOG_RADIUS_MIN + HALOFIT_LOG_RADIUS_BOUNDARY_MARGIN) {
      *out = (camb_halofit_scale_t){0};
      return 0;
    }
    if (low > HALOFIT_LOG_RADIUS_MAX - HALOFIT_LOG_RADIUS_BOUNDARY_MARGIN) return 1;
  }
  return 1;
}

/** Evaluate the selected Halofit branch at the nonlinear scale.
 * @param model Cosmology and Halofit version.
 * @param scale Nonlinear scale and shape parameters.
 * @param out Fitted quasi-linear and halo coefficients.
 * @return Zero on success and nonzero on failure.
 */
static int fitting_terms(const camb_halofit_cosmology_t* model, const camb_halofit_scale_t* scale,
                         struct fitting_terms* out) {
  real_t n = scale->effective_index, c = scale->curvature;
  real_t n2 = n * n, n3 = n2 * n, n4 = n2 * n2;
  real_t fnu = model->neutrino_fraction;
  real_t dark = model->omega_de0 * real_pow(model->a, -3. * (1. + model->w + model->wa)) *
                real_exp(-3. * (1. - model->a) * model->wa);
  real_t matter = model->omega_m0 / (model->a * model->a * model->a);
  real_t curvature = (1. - model->omega_m0 - model->omega_de0) / (model->a * model->a);
  real_t total = matter + dark + curvature;
  real_t om = matter / total, ov = dark / total;
  struct fitting_terms p = {.f1 = 1., .f2 = 1., .f3 = 1.};

  if (!(om > 0.) || !real_isfinite(om) || !real_isfinite(ov)) return 1;
  if (model->version == CAMB_HALOFIT_TAKAHASHI) {
    real_t w_term = ov * (1. + equation_cpl_w(model->a, model->w, model->wa));

    p.gamma = CAMB_HALOFIT_TAKAHASHI_GAMMA_0 + CAMB_HALOFIT_TAKAHASHI_GAMMA_N * n + CAMB_HALOFIT_TAKAHASHI_GAMMA_C * c;
    p.a = real_pow(CAMB_HALOFIT_LOG_BASE, CAMB_HALOFIT_TAKAHASHI_A_0 + CAMB_HALOFIT_TAKAHASHI_A_N * n +
                                              CAMB_HALOFIT_TAKAHASHI_A_N2 * n2 + CAMB_HALOFIT_TAKAHASHI_A_N3 * n3 +
                                              CAMB_HALOFIT_TAKAHASHI_A_N4 * n4 + CAMB_HALOFIT_TAKAHASHI_A_C * c +
                                              CAMB_HALOFIT_TAKAHASHI_A_W * w_term);
    p.b = real_pow(CAMB_HALOFIT_LOG_BASE, CAMB_HALOFIT_TAKAHASHI_B_0 + CAMB_HALOFIT_TAKAHASHI_B_N * n +
                                              CAMB_HALOFIT_TAKAHASHI_B_N2 * n2 + CAMB_HALOFIT_TAKAHASHI_B_C * c +
                                              CAMB_HALOFIT_TAKAHASHI_B_W * w_term);
    p.c = real_pow(CAMB_HALOFIT_LOG_BASE, CAMB_HALOFIT_TAKAHASHI_C_0 + CAMB_HALOFIT_TAKAHASHI_C_N * n +
                                              CAMB_HALOFIT_TAKAHASHI_C_N2 * n2 + CAMB_HALOFIT_TAKAHASHI_C_C * c);
    p.nu = real_pow(CAMB_HALOFIT_LOG_BASE, CAMB_HALOFIT_TAKAHASHI_NU_0 + CAMB_HALOFIT_TAKAHASHI_NU_N * n);
    p.alpha = real_fabs(CAMB_HALOFIT_TAKAHASHI_ALPHA_0 + CAMB_HALOFIT_TAKAHASHI_ALPHA_N * n +
                        CAMB_HALOFIT_TAKAHASHI_ALPHA_N2 * n2 + CAMB_HALOFIT_TAKAHASHI_ALPHA_C * c);
    p.beta = CAMB_HALOFIT_TAKAHASHI_BETA_0 + CAMB_HALOFIT_TAKAHASHI_BETA_N * n + CAMB_HALOFIT_TAKAHASHI_BETA_N2 * n2 +
             CAMB_HALOFIT_TAKAHASHI_BETA_N3 * n3 + CAMB_HALOFIT_TAKAHASHI_BETA_N4 * n4 +
             CAMB_HALOFIT_TAKAHASHI_BETA_C * c +
             fnu * (CAMB_HALOFIT_TAKAHASHI_BETA_FNU_0 + CAMB_HALOFIT_TAKAHASHI_BETA_FNU_N2 * n2);
  } else {
    p.gamma = CAMB_HALOFIT_SMITH_GAMMA_0 + CAMB_HALOFIT_SMITH_GAMMA_N * n + CAMB_HALOFIT_SMITH_GAMMA_C * c;
    if (model->version == CAMB_HALOFIT_BIRD)
      p.gamma += CAMB_HALOFIT_SMITH_GAMMA_2012_DELTA_0 + CAMB_HALOFIT_SMITH_GAMMA_2012_DELTA_N * n +
                 CAMB_HALOFIT_SMITH_GAMMA_2012_DELTA_C * c;
    p.a = real_pow(CAMB_HALOFIT_LOG_BASE, CAMB_HALOFIT_SMITH_A_0 + CAMB_HALOFIT_SMITH_A_N * n +
                                              CAMB_HALOFIT_SMITH_A_N2 * n2 + CAMB_HALOFIT_SMITH_A_N3 * n3 +
                                              CAMB_HALOFIT_SMITH_A_N4 * n4 + CAMB_HALOFIT_SMITH_A_C * c);
    p.b = real_pow(CAMB_HALOFIT_LOG_BASE, CAMB_HALOFIT_SMITH_B_0 + CAMB_HALOFIT_SMITH_B_N * n +
                                              CAMB_HALOFIT_SMITH_B_N2 * n2 + CAMB_HALOFIT_SMITH_B_C * c);
    p.c = real_pow(CAMB_HALOFIT_LOG_BASE, CAMB_HALOFIT_SMITH_C_0 + CAMB_HALOFIT_SMITH_C_N * n +
                                              CAMB_HALOFIT_SMITH_C_N2 * n2 + CAMB_HALOFIT_SMITH_C_C * c);
    p.mu = real_pow(CAMB_HALOFIT_LOG_BASE, CAMB_HALOFIT_SMITH_MU_0 + CAMB_HALOFIT_SMITH_MU_N * n);
    p.nu = real_pow(CAMB_HALOFIT_LOG_BASE, CAMB_HALOFIT_SMITH_NU_0 + CAMB_HALOFIT_SMITH_NU_N * n);
    p.alpha = CAMB_HALOFIT_SMITH_ALPHA_0 + CAMB_HALOFIT_SMITH_ALPHA_N * n + CAMB_HALOFIT_SMITH_ALPHA_N2 * n2;
    p.beta = CAMB_HALOFIT_SMITH_BETA_0 + CAMB_HALOFIT_SMITH_BETA_N * n + CAMB_HALOFIT_SMITH_BETA_N2 * n2 +
             fnu * (CAMB_HALOFIT_SMITH_BETA_FNU_0 + CAMB_HALOFIT_SMITH_BETA_FNU_N2 * n2);
  }
  if (real_fabs(1. - om) > HALOFIT_OMEGA_M_TRANSITION) {
    real_t weight = ov / (1. - om);

    p.f1 = weight * real_pow(om, CAMB_HALOFIT_F1_A) + (1. - weight) * real_pow(om, CAMB_HALOFIT_F1_B);
    p.f2 = weight * real_pow(om, CAMB_HALOFIT_F2_A) + (1. - weight) * real_pow(om, CAMB_HALOFIT_F2_B);
    p.f3 = weight * real_pow(om, CAMB_HALOFIT_F3_A) + (1. - weight) * real_pow(om, CAMB_HALOFIT_F3_B);
  }
  *out = p;
  return 0;
}

/** Blend the quasi-linear and halo contributions through the low-k transition.
 * @param model Cosmology and Halofit version.
 * @param p Fitted coefficients for the current epoch.
 * @param kh Wavenumber in h/Mpc.
 * @param y Wavenumber divided by the nonlinear wavenumber.
 * @param linear_delta Dimensionless linear power.
 * @return Dimensionless nonlinear power.
 */
static real_t nonlinear_delta(const camb_halofit_cosmology_t* model, const struct fitting_terms* p, real_t kh, real_t y,
                              real_t linear_delta) {
  real_t kh2 = kh * kh, fnu = model->neutrino_fraction;
  real_t halo =
      p->a * real_pow(y, 3. * p->f1) / (1. + p->b * real_pow(y, p->f2) + real_pow(p->f3 * p->c * y, 3. - p->gamma));
  real_t boosted = linear_delta * (1. + fnu * CAMB_HALOFIT_TAKAHASHI_BIRD_NU_BOOST_NUM_F * kh2 /
                                            (1. + CAMB_HALOFIT_TAKAHASHI_BIRD_NU_BOOST_DENOM * kh2));
  real_t quasi = linear_delta * real_pow(1. + boosted, p->beta) / (1. + boosted * p->alpha) *
                 real_exp(-y / CAMB_HALOFIT_HALO_EXP_LINEAR - y * y / CAMB_HALOFIT_HALO_EXP_QUAD);

  halo *= (1. + fnu * CAMB_HALOFIT_TAKAHASHI_BIRD_NU_HALO_SCALE) / (1. + p->mu / y + p->nu / (y * y));
  if (model->version == CAMB_HALOFIT_PEACOCK) {
    real_t correction = kh2 / CAMB_HALOFIT_TAKAHASHI_K_CORR_SCALE;

    return linear_delta + (quasi + halo - linear_delta) * (1. + 2. * correction) / (1. + correction);
  }
  return quasi + halo;
}

int camb_halofit(const camb_halofit_cosmology_t* cosmology, const real_t* k, const real_t* linear, size_t count,
                 real_t* nonlinear, camb_halofit_scale_t* scale) {
  camb_power_table_t* table;
  camb_halofit_scale_t result;
  struct fitting_terms terms;
  int rc = 1;

  if (!cosmology || !nonlinear || !scale || cosmology->version < CAMB_HALOFIT_SMITH ||
      cosmology->version > CAMB_HALOFIT_TAKAHASHI || !real_isfinite(cosmology->h) || cosmology->h <= 0. ||
      !real_isfinite(cosmology->omega_m0) || cosmology->omega_m0 <= 0. || !real_isfinite(cosmology->omega_de0) ||
      !(cosmology->neutrino_fraction >= 0. && cosmology->neutrino_fraction <= 1.) || !real_isfinite(cosmology->a) ||
      cosmology->a <= 0. || !real_isfinite(cosmology->w) || !real_isfinite(cosmology->wa))
    return 1;
  real_t min_kh = cosmology->feedback.min_kh_set ? cosmology->feedback.min_kh : HALOFIT_LINEAR_K_TRANSITION;
  if (!(min_kh >= 0.) || !real_isfinite(min_kh)) return 1;
  table = camb_log_power_table_create(k, linear, count);
  if (!table) return 1;
  if (nonlinear_scale(table, cosmology->h, &result) ||
      (result.k_nonlinear > 0. && fitting_terms(cosmology, &result, &terms)))
    goto out_free;
  for (size_t i = 0; i < count; ++i) {
    real_t kh = k[i] / cosmology->h, value = linear[i];

    if (result.k_nonlinear > 0. && kh > min_kh) {
      real_t factor = k[i] * k[i] * k[i] / MATH_TWO_PI_SQUARED;
      value = nonlinear_delta(cosmology, &terms, kh, k[i] / result.k_nonlinear, value * factor) / factor;
    }
    if (!real_isfinite(value) || value <= 0.) goto out_free;
    nonlinear[i] = value;
  }
  *scale = result;
  rc = 0;
out_free:
  camb_power_table_free(table);
  return rc;
}
