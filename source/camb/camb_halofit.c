/* Port of the original Halofit fitting branches in CAMB 1.6.6 halofit.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_halofit.h>
#include <equations.h>
#include <camb/camb_initial_power.h>
#include <constants.h>
#include <math.h>

struct fitting_terms {
  double a, b, c, mu, nu, alpha, beta, gamma;
  double f1, f2, f3;
};

struct variance {
  double value, slope_moment, curvature_moment;
};

/** Integrate H0 times the conformal distance in log scale factor. */
static double casarini_distance(const camb_halofit_cosmology_t *model,
				double radiation, double first, double w,
				double wa)
{
  double curvature = 1. - model->omega_m0 - model->omega_de0 - radiation;
  double lower = log(first);
  double step = (log(model->a) - lower) /
		(double)policy_constants.halofit.distance_intervals;
  double sum = 0.;

  for (size_t j = 0; j <= policy_constants.halofit.distance_intervals; ++j) {
    double a = exp(lower + (double)j * step);
    double dark = model->omega_de0 * equation_cpl_density_scaled_a4(a, w, wa);
    double expansion =
	radiation + a * model->omega_m0 + a * a * curvature + dark;
    double weight = j == 0 || j == policy_constants.halofit.distance_intervals
			? 1.
		    : j % 2 ? 4.
			    : 2.;

    if (!(expansion > 0.) || !isfinite(expansion))
      return NAN;
    sum += weight * a / sqrt(expansion);
  }
  return sum * step / 3.;
}

int camb_casarini_equivalent_w(const camb_halofit_cosmology_t *cosmology,
			       double omega_r0, double last_scattering_a,
			       double *equivalent_w)
{
  double low, high, target;

  if (!cosmology || !equivalent_w || !(last_scattering_a > 0.) ||
      !(last_scattering_a < cosmology->a && cosmology->a <= 1.) ||
      !isfinite(omega_r0) || omega_r0 < 0. || !isfinite(cosmology->omega_m0) ||
      cosmology->omega_m0 <= 0. || !isfinite(cosmology->omega_de0) ||
      cosmology->omega_de0 < 0. || !isfinite(cosmology->w) ||
      !isfinite(cosmology->wa))
    return 1;
  if (cosmology->wa == 0. || cosmology->omega_de0 == 0.) {
    *equivalent_w = cosmology->w;
    return 0;
  }
  /* The equivalent w lies between the extreme instantaneous equations
	 * of state. These also bound the CPL density over a <= 1.
	 */
  low = fmin(cosmology->w, cosmology->w + cosmology->wa);
  high = fmax(cosmology->w, cosmology->w + cosmology->wa);
  target = casarini_distance(cosmology, omega_r0, last_scattering_a,
			     cosmology->w, cosmology->wa);
  if (!(target > 0.) || !isfinite(target))
    return 1;
  for (size_t i = 0; i < policy_constants.halofit.root_iterations; ++i) {
    double mid = .5 * low + .5 * high;
    double distance =
	casarini_distance(cosmology, omega_r0, last_scattering_a, mid, 0.);

    if (!isfinite(distance))
      return 1;
    if (fabs(distance / target - 1.) <=
	policy_constants.halofit.distance_relative_tolerance) {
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

int camb_halofit_casarini(const camb_halofit_cosmology_t *cosmology,
			  double omega_r0, double last_scattering_a,
			  const double *k, const double *linear, size_t count,
			  double *nonlinear, camb_halofit_scale_t *scale)
{
  double w;
  camb_halofit_cosmology_t equivalent;

  if (camb_casarini_equivalent_w(cosmology, omega_r0, last_scattering_a, &w))
    return 1;
  equivalent = *cosmology;
  equivalent.w = w;
  equivalent.wa = 0.;
  equivalent.version = CAMB_HALOFIT_TAKAHASHI;
  return camb_halofit(&equivalent, k, linear, count, nonlinear, scale);
}

static int gaussian_variance(const camb_power_table_t *table, double h,
			     double radius, struct variance *out)
{
  struct variance sum = {0};

  /* CAMB maps the semi-infinite k/h integral to uniform midpoints in t.
	 */
  for (size_t i = 0; i < policy_constants.halofit.variance_samples; ++i) {
    double t =
	((double)i + .5) / (double)policy_constants.halofit.variance_samples;
    double kh = 1. / t - 1.;
    double x = kh * radius, x2 = x * x;
    double k = kh * h, power, weighted;

    if (x2 > policy_constants.halofit.gaussian_exponent_cutoff)
      continue;
    if (camb_power_table_value(table, k, &power))
      return 1;
    weighted = power * exp(-x2) * k * k * k /
	       (2. * pi * pi * kh * t * t *
		(double)policy_constants.halofit.variance_samples);
    sum.value += weighted;
    sum.slope_moment += 2. * x2 * weighted;
    sum.curvature_moment += 4. * x2 * (1. - x2) * weighted;
  }
  if (!isfinite(sum.value) || !isfinite(sum.slope_moment) ||
      !isfinite(sum.curvature_moment))
    return 1;
  *out = sum;
  return 0;
}

static int nonlinear_scale(const camb_power_table_t *table, double h,
			   camb_halofit_scale_t *out)
{
  double low = policy_constants.halofit.log_radius_min;
  double high = policy_constants.halofit.log_radius_max;

  for (size_t i = 0; i < policy_constants.halofit.root_iterations; ++i) {
    double log_radius = .5 * (low + high);
    double radius = pow(10., log_radius);
    struct variance measured;

    if (gaussian_variance(table, h, radius, &measured))
      return 1;
    double difference = sqrt(measured.value) - 1.;

    if (fabs(difference) <= policy_constants.halofit.variance_tolerance) {
      double slope = measured.slope_moment / measured.value;
      *out = (camb_halofit_scale_t){h / radius, -3. + slope,
				    slope * slope + measured.curvature_moment /
							measured.value};
      return 0;
    }
    if (difference > 0.)
      low = log_radius;
    else
      high = log_radius;
    if (high < policy_constants.halofit.log_radius_min +
		   policy_constants.halofit.log_radius_boundary_margin) {
      *out = (camb_halofit_scale_t){0};
      return 0;
    }
    if (low > policy_constants.halofit.log_radius_max -
		  policy_constants.halofit.log_radius_boundary_margin)
      return 1;
  }
  return 1;
}

static int fitting_terms(const camb_halofit_cosmology_t *model,
			 const camb_halofit_scale_t *scale,
			 struct fitting_terms *out)
{
  double n = scale->effective_index, c = scale->curvature;
  double n2 = n * n, n3 = n2 * n, n4 = n2 * n2;
  double fnu = model->neutrino_fraction;
  double dark = model->omega_de0 *
		pow(model->a, -3. * (1. + model->w + model->wa)) *
		exp(-3. * (1. - model->a) * model->wa);
  double matter = model->omega_m0 / (model->a * model->a * model->a);
  double curvature =
      (1. - model->omega_m0 - model->omega_de0) / (model->a * model->a);
  double total = matter + dark + curvature;
  double om = matter / total, ov = dark / total;
  struct fitting_terms p = {.f1 = 1., .f2 = 1., .f3 = 1.};

  const struct camb_halofit_fits *fit = &accepted_constants.camb_halofit_fits;

  if (!(om > 0.) || !isfinite(om) || !isfinite(ov))
    return 1;
  if (model->version == CAMB_HALOFIT_TAKAHASHI) {
    const struct camb_halofit_takahashi_fit *takahashi = &fit->takahashi;
    double w_term = ov * (1. + model->w + model->wa * (1. - model->a));

    p.gamma =
	takahashi->gamma_0 + takahashi->gamma_n * n + takahashi->gamma_c * c;
    p.a = pow(fit->log_base, takahashi->a_0 + takahashi->a_n * n +
				 takahashi->a_n2 * n2 + takahashi->a_n3 * n3 +
				 takahashi->a_n4 * n4 + takahashi->a_c * c +
				 takahashi->a_w * w_term);
    p.b = pow(fit->log_base, takahashi->b_0 + takahashi->b_n * n +
				 takahashi->b_n2 * n2 + takahashi->b_c * c +
				 takahashi->b_w * w_term);
    p.c = pow(fit->log_base, takahashi->c_0 + takahashi->c_n * n +
				 takahashi->c_n2 * n2 + takahashi->c_c * c);
    p.nu = pow(fit->log_base, takahashi->nu_0 + takahashi->nu_n * n);
    p.alpha = fabs(takahashi->alpha_0 + takahashi->alpha_n * n +
		   takahashi->alpha_n2 * n2 + takahashi->alpha_c * c);
    p.beta = takahashi->beta_0 + takahashi->beta_n * n +
	     takahashi->beta_n2 * n2 + takahashi->beta_n3 * n3 +
	     takahashi->beta_n4 * n4 + takahashi->beta_c * c +
	     fnu * (takahashi->beta_fnu_0 + takahashi->beta_fnu_n2 * n2);
  } else {
    const struct camb_halofit_smith_fit *smith = &fit->smith;

    p.gamma = smith->gamma_0 + smith->gamma_n * n + smith->gamma_c * c;
    if (model->version == CAMB_HALOFIT_BIRD)
      p.gamma += smith->gamma_2012_delta_0 + smith->gamma_2012_delta_n * n +
		 smith->gamma_2012_delta_c * c;
    p.a = pow(fit->log_base, smith->a_0 + smith->a_n * n + smith->a_n2 * n2 +
				 smith->a_n3 * n3 + smith->a_n4 * n4 +
				 smith->a_c * c);
    p.b = pow(fit->log_base,
	      smith->b_0 + smith->b_n * n + smith->b_n2 * n2 + smith->b_c * c);
    p.c = pow(fit->log_base,
	      smith->c_0 + smith->c_n * n + smith->c_n2 * n2 + smith->c_c * c);
    p.mu = pow(fit->log_base, smith->mu_0 + smith->mu_n * n);
    p.nu = pow(fit->log_base, smith->nu_0 + smith->nu_n * n);
    p.alpha = smith->alpha_0 + smith->alpha_n * n + smith->alpha_n2 * n2;
    p.beta = smith->beta_0 + smith->beta_n * n + smith->beta_n2 * n2 +
	     fnu * (smith->beta_fnu_0 + smith->beta_fnu_n2 * n2);
  }
  if (fabs(1. - om) > policy_constants.halofit.omega_m_transition) {
    double weight = ov / (1. - om);

    p.f1 = weight * pow(om, fit->f1_a) + (1. - weight) * pow(om, fit->f1_b);
    p.f2 = weight * pow(om, fit->f2_a) + (1. - weight) * pow(om, fit->f2_b);
    p.f3 = weight * pow(om, fit->f3_a) + (1. - weight) * pow(om, fit->f3_b);
  }
  *out = p;
  return 0;
}

static double nonlinear_delta(const camb_halofit_cosmology_t *model,
			      const struct fitting_terms *p, double kh,
			      double y, double linear_delta)
{
  const struct camb_halofit_fits *fit = &accepted_constants.camb_halofit_fits;
  double kh2 = kh * kh, fnu = model->neutrino_fraction;
  double halo =
      p->a * pow(y, 3. * p->f1) /
      (1. + p->b * pow(y, p->f2) + pow(p->f3 * p->c * y, 3. - p->gamma));
  double boosted =
      linear_delta * (1. + fnu * fit->takahashi.bird_nu_boost_num_f * kh2 /
			       (1. + fit->takahashi.bird_nu_boost_denom * kh2));
  double quasi = linear_delta * pow(1. + boosted, p->beta) /
		 (1. + boosted * p->alpha) *
		 exp(-y / fit->halo_exp_linear - y * y / fit->halo_exp_quad);

  halo *= (1. + fnu * fit->takahashi.bird_nu_halo_scale) /
	  (1. + p->mu / y + p->nu / (y * y));
  if (model->version == CAMB_HALOFIT_PEACOCK) {
    double correction = kh2 / fit->takahashi.k_corr_scale;

    return linear_delta + (quasi + halo - linear_delta) *
			      (1. + 2. * correction) / (1. + correction);
  }
  return quasi + halo;
}

int camb_halofit(const camb_halofit_cosmology_t *cosmology, const double *k,
		 const double *linear, size_t count, double *nonlinear,
		 camb_halofit_scale_t *scale)
{
  camb_power_table_t *table;
  camb_halofit_scale_t result;
  struct fitting_terms terms;
  int rc = 1;

  if (!cosmology || !nonlinear || !scale ||
      cosmology->version < CAMB_HALOFIT_SMITH ||
      cosmology->version > CAMB_HALOFIT_TAKAHASHI || !isfinite(cosmology->h) ||
      cosmology->h <= 0. || !isfinite(cosmology->omega_m0) ||
      cosmology->omega_m0 <= 0. || !isfinite(cosmology->omega_de0) ||
      !(cosmology->neutrino_fraction >= 0. &&
	cosmology->neutrino_fraction <= 1.) ||
      !isfinite(cosmology->a) || cosmology->a <= 0. ||
      !isfinite(cosmology->w) || !isfinite(cosmology->wa))
    return 1;
  double min_kh = cosmology->feedback.min_kh_set
		      ? cosmology->feedback.min_kh
		      : policy_constants.halofit.linear_k_transition;
  if (!(min_kh >= 0.) || !isfinite(min_kh))
    return 1;
  table = camb_log_power_table_create(k, linear, count);
  if (!table)
    return 1;
  if (nonlinear_scale(table, cosmology->h, &result) ||
      (result.k_nonlinear > 0. && fitting_terms(cosmology, &result, &terms)))
    goto out_free;
  for (size_t i = 0; i < count; ++i) {
    double kh = k[i] / cosmology->h, value = linear[i];

    if (result.k_nonlinear > 0. && kh > min_kh) {
      double factor = k[i] * k[i] * k[i] / (2. * pi * pi);
      value = nonlinear_delta(cosmology, &terms, kh, k[i] / result.k_nonlinear,
			      value * factor) /
	      factor;
    }
    if (!isfinite(value) || value <= 0.)
      goto out_free;
    nonlinear[i] = value;
  }
  *scale = result;
  rc = 0;
out_free:
  camb_power_table_free(table);
  return rc;
}
