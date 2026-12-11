/* Port of the original Halofit fitting branches in CAMB 1.6.6 halofit.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_halofit.h>
#include <camb/camb_initial_power.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>

struct fitting_terms {
  real_t a, b, c, mu, nu, alpha, beta, gamma;
  real_t f1, f2, f3;
};

struct variance {
  real_t value, slope_moment, curvature_moment;
};

/** Integrate H0 times the conformal distance in log scale factor. */
static real_t casarini_distance(const camb_halofit_cosmology_t* model, real_t radiation, real_t first, real_t w,
                                real_t wa) {
  real_t curvature = 1. - model->omega_m0 - model->omega_de0 - radiation;
  real_t lower = real_log(first);
  real_t step = (real_log(model->a) - lower) / (real_t)data.halofit.distance_intervals;
  real_t sum = 0.;

  for (size_t j = 0; j <= data.halofit.distance_intervals; ++j) {
    real_t a = real_exp(lower + (real_t)j * step);
    real_t dark = model->omega_de0 * equation_cpl_density_scaled_a4(a, w, wa);
    real_t expansion = radiation + a * model->omega_m0 + a * a * curvature + dark;
    real_t weight = j == 0 || j == data.halofit.distance_intervals ? 1. : j % 2 ? 4. : 2.;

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
  for (size_t i = 0; i < data.halofit.root_iterations; ++i) {
    real_t mid = .5 * low + .5 * high;
    real_t distance = casarini_distance(cosmology, omega_r0, last_scattering_a, mid, 0.);

    if (!real_isfinite(distance)) return 1;
    if (real_fabs(distance / target - 1.) <= data.halofit.distance_relative_tolerance) {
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

static int gaussian_variance(const camb_power_table_t* table, real_t h, real_t radius, struct variance* out) {
  struct variance sum = {0};

  /* CAMB maps the semi-infinite k/h integral to uniform midpoints in t.
   */
  for (size_t i = 0; i < data.halofit.variance_samples; ++i) {
    real_t t = ((real_t)i + .5) / (real_t)data.halofit.variance_samples;
    real_t kh = REAL_C(1.) / t - 1.;
    real_t x = kh * radius, x2 = x * x;
    real_t k = kh * h, power, weighted;

    if (x2 > data.halofit.gaussian_exponent_cutoff) continue;
    if (camb_power_table_value(table, k, &power)) return 1;
    weighted = power * real_exp(-x2) * k * k * k /
               (data.math.two_pi_squared * kh * t * t * (real_t)data.halofit.variance_samples);
    sum.value += weighted;
    sum.slope_moment += 2. * x2 * weighted;
    sum.curvature_moment += 4. * x2 * (1. - x2) * weighted;
  }
  if (!real_isfinite(sum.value) || !real_isfinite(sum.slope_moment) || !real_isfinite(sum.curvature_moment)) return 1;
  *out = sum;
  return 0;
}

static int nonlinear_scale(const camb_power_table_t* table, real_t h, camb_halofit_scale_t* out) {
  real_t low = data.halofit.log_radius_min;
  real_t high = data.halofit.log_radius_max;

  for (size_t i = 0; i < data.halofit.root_iterations; ++i) {
    real_t log_radius = .5 * (low + high);
    real_t radius = real_pow(10., log_radius);
    struct variance measured;

    if (gaussian_variance(table, h, radius, &measured)) return 1;
    real_t difference = real_sqrt(measured.value) - 1.;

    if (real_fabs(difference) <= data.halofit.variance_tolerance) {
      real_t slope = measured.slope_moment / measured.value;
      *out =
          (camb_halofit_scale_t){h / radius, -3. + slope, slope * slope + measured.curvature_moment / measured.value};
      return 0;
    }
    if (difference > 0.)
      low = log_radius;
    else
      high = log_radius;
    if (high < data.halofit.log_radius_min + data.halofit.log_radius_boundary_margin) {
      *out = (camb_halofit_scale_t){0};
      return 0;
    }
    if (low > data.halofit.log_radius_max - data.halofit.log_radius_boundary_margin) return 1;
  }
  return 1;
}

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

    p.gamma = data.camb_halofit_fits.takahashi.gamma_0 + data.camb_halofit_fits.takahashi.gamma_n * n +
              data.camb_halofit_fits.takahashi.gamma_c * c;
    p.a = real_pow(data.camb_halofit_fits.log_base,
                   data.camb_halofit_fits.takahashi.a_0 + data.camb_halofit_fits.takahashi.a_n * n +
                       data.camb_halofit_fits.takahashi.a_n2 * n2 + data.camb_halofit_fits.takahashi.a_n3 * n3 +
                       data.camb_halofit_fits.takahashi.a_n4 * n4 + data.camb_halofit_fits.takahashi.a_c * c +
                       data.camb_halofit_fits.takahashi.a_w * w_term);
    p.b = real_pow(data.camb_halofit_fits.log_base,
                   data.camb_halofit_fits.takahashi.b_0 + data.camb_halofit_fits.takahashi.b_n * n +
                       data.camb_halofit_fits.takahashi.b_n2 * n2 + data.camb_halofit_fits.takahashi.b_c * c +
                       data.camb_halofit_fits.takahashi.b_w * w_term);
    p.c = real_pow(data.camb_halofit_fits.log_base,
                   data.camb_halofit_fits.takahashi.c_0 + data.camb_halofit_fits.takahashi.c_n * n +
                       data.camb_halofit_fits.takahashi.c_n2 * n2 + data.camb_halofit_fits.takahashi.c_c * c);
    p.nu = real_pow(data.camb_halofit_fits.log_base,
                    data.camb_halofit_fits.takahashi.nu_0 + data.camb_halofit_fits.takahashi.nu_n * n);
    p.alpha = real_fabs(data.camb_halofit_fits.takahashi.alpha_0 + data.camb_halofit_fits.takahashi.alpha_n * n +
                        data.camb_halofit_fits.takahashi.alpha_n2 * n2 + data.camb_halofit_fits.takahashi.alpha_c * c);
    p.beta = data.camb_halofit_fits.takahashi.beta_0 + data.camb_halofit_fits.takahashi.beta_n * n +
             data.camb_halofit_fits.takahashi.beta_n2 * n2 + data.camb_halofit_fits.takahashi.beta_n3 * n3 +
             data.camb_halofit_fits.takahashi.beta_n4 * n4 + data.camb_halofit_fits.takahashi.beta_c * c +
             fnu * (data.camb_halofit_fits.takahashi.beta_fnu_0 + data.camb_halofit_fits.takahashi.beta_fnu_n2 * n2);
  } else {
    p.gamma = data.camb_halofit_fits.smith.gamma_0 + data.camb_halofit_fits.smith.gamma_n * n +
              data.camb_halofit_fits.smith.gamma_c * c;
    if (model->version == CAMB_HALOFIT_BIRD)
      p.gamma += data.camb_halofit_fits.smith.gamma_2012_delta_0 + data.camb_halofit_fits.smith.gamma_2012_delta_n * n +
                 data.camb_halofit_fits.smith.gamma_2012_delta_c * c;
    p.a = real_pow(data.camb_halofit_fits.log_base,
                   data.camb_halofit_fits.smith.a_0 + data.camb_halofit_fits.smith.a_n * n +
                       data.camb_halofit_fits.smith.a_n2 * n2 + data.camb_halofit_fits.smith.a_n3 * n3 +
                       data.camb_halofit_fits.smith.a_n4 * n4 + data.camb_halofit_fits.smith.a_c * c);
    p.b = real_pow(data.camb_halofit_fits.log_base,
                   data.camb_halofit_fits.smith.b_0 + data.camb_halofit_fits.smith.b_n * n +
                       data.camb_halofit_fits.smith.b_n2 * n2 + data.camb_halofit_fits.smith.b_c * c);
    p.c = real_pow(data.camb_halofit_fits.log_base,
                   data.camb_halofit_fits.smith.c_0 + data.camb_halofit_fits.smith.c_n * n +
                       data.camb_halofit_fits.smith.c_n2 * n2 + data.camb_halofit_fits.smith.c_c * c);
    p.mu = real_pow(data.camb_halofit_fits.log_base,
                    data.camb_halofit_fits.smith.mu_0 + data.camb_halofit_fits.smith.mu_n * n);
    p.nu = real_pow(data.camb_halofit_fits.log_base,
                    data.camb_halofit_fits.smith.nu_0 + data.camb_halofit_fits.smith.nu_n * n);
    p.alpha = data.camb_halofit_fits.smith.alpha_0 + data.camb_halofit_fits.smith.alpha_n * n +
              data.camb_halofit_fits.smith.alpha_n2 * n2;
    p.beta = data.camb_halofit_fits.smith.beta_0 + data.camb_halofit_fits.smith.beta_n * n +
             data.camb_halofit_fits.smith.beta_n2 * n2 +
             fnu * (data.camb_halofit_fits.smith.beta_fnu_0 + data.camb_halofit_fits.smith.beta_fnu_n2 * n2);
  }
  if (real_fabs(1. - om) > data.halofit.omega_m_transition) {
    real_t weight = ov / (1. - om);

    p.f1 =
        weight * real_pow(om, data.camb_halofit_fits.f1_a) + (1. - weight) * real_pow(om, data.camb_halofit_fits.f1_b);
    p.f2 =
        weight * real_pow(om, data.camb_halofit_fits.f2_a) + (1. - weight) * real_pow(om, data.camb_halofit_fits.f2_b);
    p.f3 =
        weight * real_pow(om, data.camb_halofit_fits.f3_a) + (1. - weight) * real_pow(om, data.camb_halofit_fits.f3_b);
  }
  *out = p;
  return 0;
}

static real_t nonlinear_delta(const camb_halofit_cosmology_t* model, const struct fitting_terms* p, real_t kh, real_t y,
                              real_t linear_delta) {
  real_t kh2 = kh * kh, fnu = model->neutrino_fraction;
  real_t halo =
      p->a * real_pow(y, 3. * p->f1) / (1. + p->b * real_pow(y, p->f2) + real_pow(p->f3 * p->c * y, 3. - p->gamma));
  real_t boosted = linear_delta * (1. + fnu * data.camb_halofit_fits.takahashi.bird_nu_boost_num_f * kh2 /
                                            (1. + data.camb_halofit_fits.takahashi.bird_nu_boost_denom * kh2));
  real_t quasi = linear_delta * real_pow(1. + boosted, p->beta) / (1. + boosted * p->alpha) *
                 real_exp(-y / data.camb_halofit_fits.halo_exp_linear - y * y / data.camb_halofit_fits.halo_exp_quad);

  halo *= (1. + fnu * data.camb_halofit_fits.takahashi.bird_nu_halo_scale) / (1. + p->mu / y + p->nu / (y * y));
  if (model->version == CAMB_HALOFIT_PEACOCK) {
    real_t correction = kh2 / data.camb_halofit_fits.takahashi.k_corr_scale;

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
  real_t min_kh = cosmology->feedback.min_kh_set ? cosmology->feedback.min_kh : data.halofit.linear_k_transition;
  if (!(min_kh >= 0.) || !real_isfinite(min_kh)) return 1;
  table = camb_log_power_table_create(k, linear, count);
  if (!table) return 1;
  if (nonlinear_scale(table, cosmology->h, &result) ||
      (result.k_nonlinear > 0. && fitting_terms(cosmology, &result, &terms)))
    goto out_free;
  for (size_t i = 0; i < count; ++i) {
    real_t kh = k[i] / cosmology->h, value = linear[i];

    if (result.k_nonlinear > 0. && kh > min_kh) {
      real_t factor = k[i] * k[i] * k[i] / data.math.two_pi_squared;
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
