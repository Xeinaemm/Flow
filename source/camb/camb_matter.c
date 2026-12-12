/* Matter transfer and variance conventions from CAMB 1.6.6 results.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_initial_power.h>
#include <equations.h>
#include <camb/camb_integrator.h>
#include <camb/camb_hmcode.h>
#include <camb/camb_matter.h>
#include <camb/camb_flat_projection.h>
#include <camb/camb_parallel.h>
#include <constants.h>
#include <limits.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

int camb_matter_transfer(const cmb_history_t *history, size_t index, double k,
			 const camb_scalar_sample_t *sample,
			 camb_matter_transfer_t *out)
{
  const late_point_t *point;
  double ordinary, contrast, massive_density, massive_perturbation = 0.;
  double velocity_scale;
  camb_matter_transfer_t result;

  if (!history || !history->background || index >= history->count || !sample ||
      !out || !isfinite(k) || k <= 0. || !(history->summary.omega_gamma > 0.))
    return 1;
  point = history->background + index;
  ordinary = point->rho_b + point->rho_c;
  if (!(ordinary > 0.) || !(point->conformal_hubble > 0.))
    return 1;
  contrast = point->rho_c * sample->matter.cdm_contrast +
	     point->rho_b * sample->matter.baryon_contrast;
  massive_density = 0.;
  if (history->summary.omega_nu_massive_today > 0.) {
    double massless = point->rho_gamma * history->summary.omega_nu_massless /
		      history->summary.omega_gamma;
    double relativistic_massive =
	point->rho_gamma * history->massive_per_photon;

    massive_density = point->rho_nu - massless;
    if (!(massive_density > 0.) || !(relativistic_massive > 0.))
      return 1;
    massive_perturbation = relativistic_massive * sample->massive.density;
  }
  velocity_scale = -k / point->conformal_hubble;
  result = (camb_matter_transfer_t){
      .cdm = sample->matter.cdm_contrast,
      .baryon = sample->matter.baryon_contrast,
      .photon = sample->photon[0],
      .massless = sample->massless[0],
      .massive =
	  massive_density > 0. ? massive_perturbation / massive_density : 0.,
      .total = (contrast + massive_perturbation) / (ordinary + massive_density),
      .non_neutrino = contrast / ordinary,
      .total_de =
	  sample->total_density_perturbation / (ordinary + massive_density),
      .k2_weyl = k * k * sample->weyl,
      .newtonian_cdm_velocity = velocity_scale * sample->metric.shear,
      .newtonian_baryon_velocity =
	  velocity_scale *
	  (sample->metric.shear + sample->matter.baryon_velocity),
      .baryon_cdm_velocity = sample->matter.baryon_velocity,
  };
  if (!isfinite(result.cdm) || !isfinite(result.baryon) ||
      !isfinite(result.photon) || !isfinite(result.massless) ||
      !isfinite(result.massive) || !isfinite(result.total) ||
      !isfinite(result.non_neutrino) || !isfinite(result.total_de) ||
      !isfinite(result.k2_weyl) || !isfinite(result.newtonian_cdm_velocity) ||
      !isfinite(result.newtonian_baryon_velocity) ||
      !isfinite(result.baryon_cdm_velocity))
    return 1;
  *out = result;
  return 0;
}

int camb_matter_power(const cmb_cosmology_t *cosmology,
		      const cmb_history_t *history, const size_t *epochs,
		      size_t epoch_count, const double *k,
		      const transfer_power_t *primordial, size_t k_count,
		      double step_scale, camb_matter_power_t *out)
{
  return camb_matter_power_initial(cosmology, history, NULL, epochs,
				   epoch_count, k, primordial, k_count,
				   step_scale, out);
}

struct matter_job {
  const cmb_cosmology_t *cosmology;
  const cmb_history_t *history;
  const camb_scalar_initial_condition_t *condition;
  const size_t *epochs;
  const double *k;
  const transfer_power_t *primordial;
  size_t epoch_count, k_count;
  double step_scale;
  camb_matter_power_t *power;
  camb_matter_transfer_t *transfers;
};

static int matter_modes(const void *context, size_t first, size_t stride)
{
  const struct matter_job *job = context;
  camb_scalar_sample_t *samples = calloc(job->history->count, sizeof *samples);
  if (!samples)
    return 1;
  int rc = 1;
  for (size_t i = first; i < job->k_count; i += stride) {
    double k = job->k[i];
    if (camb_scalar_evolve_initial(job->cosmology, job->history, k,
				   job->condition, job->step_scale, samples))
      goto out_free;
    for (size_t j = 0; j < job->epoch_count; ++j) {
      size_t epoch = job->epochs[j], index = j * job->k_count + i;
      camb_matter_transfer_t t;
      if (camb_matter_transfer(job->history, epoch, k, samples + epoch, &t))
	goto out_free;
      if (job->transfers)
	job->transfers[index] = t;
      if (!job->power)
	continue;
      const transfer_power_t *p = job->primordial + i;
      double scale = equation_dimensional_power_factor(k);
      double total = scale * t.total * t.total;
      double ordinary = scale * t.non_neutrino * t.non_neutrino;
      double cross = scale * t.total * t.newtonian_cdm_velocity;
      camb_matter_power_t power = {
	  total * p->scalar,	   total * p->gr_scalar, ordinary * p->scalar,
	  ordinary * p->gr_scalar, cross * p->scalar,	 cross * p->gr_scalar};
      if (!isfinite(power.total) || !isfinite(power.gr_total) ||
	  !isfinite(power.non_neutrino) || !isfinite(power.gr_non_neutrino) ||
	  !isfinite(power.density_velocity) ||
	  !isfinite(power.gr_density_velocity))
	goto out_free;
      job->power[index] = power;
    }
  }
  rc = 0;
out_free:
  free(samples);
  return rc;
}

int camb_matter_grid(const cmb_cosmology_t *cosmology,
		     const cmb_history_t *history,
		     const camb_scalar_initial_condition_t *condition,
		     const size_t *epochs, size_t epoch_count, const double *k,
		     const transfer_power_t *primordial, size_t k_count,
		     double step_scale, unsigned workers,
		     camb_matter_power_t *out,
		     camb_matter_transfer_t *transfers)
{
  if (!cosmology || !history || !history->background || !history->thermo ||
      history->count < 2 || history->count > LATE_BG_MAX_NODES || !epochs ||
      !epoch_count || epoch_count > history->count || !k || !k_count ||
      (!out && !transfers) ||
      (out &&
       (!primordial || epoch_count > SIZE_MAX / k_count / sizeof *out)) ||
      (transfers && epoch_count > SIZE_MAX / k_count / sizeof *transfers) ||
      !(step_scale > 0. && step_scale <= 1.))
    return 1;
  for (size_t j = 0; j < epoch_count; ++j)
    if (epochs[j] >= history->count || (j && epochs[j] <= epochs[j - 1]))
      return 1;
  for (size_t i = 0; i < k_count; ++i) {
    if (!isfinite(k[i]) || k[i] <= 0. || (i && k[i] <= k[i - 1]))
      return 1;
    if (out &&
	(!isfinite(primordial[i].scalar) || primordial[i].scalar < 0. ||
	 !isfinite(primordial[i].gr_scalar) || primordial[i].gr_scalar < 0.))
      return 1;
  }
  const struct matter_job job = {cosmology,  history,	 condition,   epochs,
				 k,	     primordial, epoch_count, k_count,
				 step_scale, out,	 transfers};
  return camb_parallel_stage(&job, workers, k_count, matter_modes);
}

int camb_matter_power_initial(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const camb_scalar_initial_condition_t *condition, const size_t *epochs,
    size_t epoch_count, const double *k, const transfer_power_t *primordial,
    size_t k_count, double step_scale, camb_matter_power_t *out)
{
  return camb_matter_grid(cosmology, history, condition, epochs, epoch_count, k,
			  primordial, k_count, step_scale, 1, out, NULL);
}

/** Locate CAMB's last-scattering epoch at recombination optical depth one. */
static double recombination_scale_factor(const cmb_history_t *history)
{
  if (!history->thermo)
    return 0.;
  double target = 1. + history->reionization_tau;
  for (size_t i = 1; i < history->count; ++i) {
    double left = history->thermo[i - 1].tau;
    double right = history->thermo[i].tau;
    if (left > target && right <= target) {
      double fraction = (left - target) / (left - right);
      double a = history->background[i - 1].a;
      return a + fraction * (history->background[i].a - a);
    }
  }
  return 0.;
}

double camb_matter_primordial_index(const double *k,
				    const transfer_power_t *power, size_t count)
{
  const double pivot = accepted_constants.planck_baseline.pivot_mpc;
  if (!k || !power || count < 2)
    return NAN;
  size_t right = 1;
  while (right + 1 < count && k[right] < pivot)
    ++right;
  double left_power = power[right - 1].gr_scalar;
  double right_power = power[right].gr_scalar;
  if (!(left_power > 0.) || !(right_power > 0.))
    return NAN;
  return 1. + (log(right_power) - log(left_power)) /
		  (log(k[right]) - log(k[right - 1]));
}

/** Convert the linear spectra to HMcode units and evaluate one epoch. */
static int matter_hmcode(const camb_halofit_cosmology_t *fit,
			 const cmb_cosmology_t *cosmology, double scalar_index,
			 double minimum_k, const double *k,
			 const camb_matter_power_t *linear, size_t count,
			 int gr, double *scratch)
{
  static const camb_hmcode_variant_t variants[] = {
      CAMB_HMCODE_VANILLA, CAMB_HMCODE_2015, CAMB_HMCODE_2016, CAMB_HMCODE_2020,
      CAMB_HMCODE_FEEDBACK};
  double h = fit->h, measure = h * h * h;
  double *kh = scratch, *total = scratch + count, *cold = scratch + 2 * count;
  camb_power_table_t *total_table, *cold_table;
  int rc;

  for (size_t i = 0; i < count; ++i) {
    kh[i] = k[i] / h;
    total[i] = measure * (gr ? linear[i].gr_total : linear[i].total);
    cold[i] =
	measure * (gr ? linear[i].gr_non_neutrino : linear[i].non_neutrino);
  }
  total_table =
      camb_hmcode_power_table_create(kh, total, count, scalar_index, minimum_k);
  cold_table =
      camb_hmcode_power_table_create(kh, cold, count, scalar_index, minimum_k);
  rc = camb_hmcode_ratios(fit, variants[fit->version - CAMB_HALOFIT_VANILLA],
			  cosmology->omega_b / (fit->omega_m0 * h * h),
			  cosmology->temperature, scalar_index, total_table,
			  cold_table, kh, count, scratch + 3 * count);
  camb_power_table_free(cold_table);
  camb_power_table_free(total_table);
  return rc;
}

static int matter_halofit_growth(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const size_t *epochs, size_t epoch_count, double a, const double *k,
    size_t k_count, const camb_matter_power_t *linear,
    camb_halofit_version_t version, double scalar_index,
    camb_hmcode_feedback_t feedback, camb_matter_amplitude_t *out)
{
  camb_halofit_cosmology_t fit = {
      .w = -1., .version = version, .feedback = feedback};
  double h2, matter, *power;
  int rc = 1;
  int hmcode = version >= CAMB_HALOFIT_VANILLA;
  size_t columns = hmcode ? 4 : 2;

  if (!cosmology || !history || !history->background ||
      (!epochs && (!(a > 0. && a <= 1.) || epoch_count != 1)) || !epoch_count ||
      epoch_count > history->count || !k || k_count < 2 || !linear || !out ||
      version > CAMB_HALOFIT_MEAD2020_FEEDBACK ||
      k_count > SIZE_MAX / columns / sizeof *power ||
      epoch_count > SIZE_MAX / k_count / sizeof *linear)
    return 1;
  fit.h = cosmology->hubble / accepted_constants.units.hubble_100_km_s_mpc;
  h2 = fit.h * fit.h;
  matter = cosmology->omega_b + cosmology->omega_c +
	   history->summary.omega_nu_massive_today;
  if (!(h2 > 0.) || !(matter > 0.))
    return 1;
  /* The open scalar spectrum is supported only for k^2 + K >= 0. */
  double minimum_k = history->spatial_curvature < 0.
			 ? sqrt(-history->spatial_curvature) / fit.h
			 : 0.;
  fit.omega_m0 = matter / h2;
  fit.omega_de0 = history->summary.omega_lambda / h2;
  if (history->dynamical_dark_energy) {
    fit.w = history->dark_energy_w0;
    fit.wa = history->dark_energy_wa;
  }
  fit.neutrino_fraction = history->summary.omega_nu_massive_today / matter;
  for (size_t j = 0; j < epoch_count; ++j)
    if (epochs &&
	(epochs[j] >= history->count || (j && epochs[j] <= epochs[j - 1])))
      return 1;

  int casarini = version == CAMB_HALOFIT_CASARINI && fit.wa != 0.;
  double last_scattering_a =
      casarini ? recombination_scale_factor(history) : 0.;
  double radiation =
      (history->summary.omega_gamma + history->summary.omega_nu_massless) / h2;
  if (version == CAMB_HALOFIT_CASARINI)
    fit.version = CAMB_HALOFIT_TAKAHASHI;
  power = malloc(columns * k_count * sizeof *power);
  if (!power)
    return 1;
  for (size_t j = 0; j < epoch_count; ++j) {
    fit.a = epochs ? history->background[epochs[j]].a : a;
    camb_halofit_cosmology_t epoch_fit = fit;
    if (casarini) {
      if (camb_casarini_equivalent_w(&fit, radiation, last_scattering_a,
				     &epoch_fit.w))
	goto out_free;
      epoch_fit.wa = 0.;
    }
    const camb_matter_power_t *epoch_power = linear + j * k_count;
    int identical = 1;
    for (size_t i = 0; i < k_count; ++i) {
      const camb_matter_power_t *row = epoch_power + i;
      if (row->total != row->gr_total ||
	  (hmcode && row->non_neutrino != row->gr_non_neutrino)) {
	identical = 0;
	break;
      }
    }
    for (int gr = 0; gr < (identical ? 1 : 2); ++gr) {
      if (hmcode) {
	if (matter_hmcode(&epoch_fit, cosmology, scalar_index, minimum_k, k,
			  epoch_power, k_count, gr, power))
	  goto out_free;
      } else {
	camb_halofit_scale_t scale;
	for (size_t i = 0; i < k_count; ++i) {
	  const camb_matter_power_t *row = epoch_power + i;
	  power[i] = gr ? row->gr_total : row->total;
	}
	if (camb_halofit(&epoch_fit, k, power, k_count, power + k_count,
			 &scale))
	  goto out_free;
      }
      for (size_t i = 0; i < k_count; ++i) {
	camb_matter_amplitude_t *row = out + j * k_count + i;
	double ratio = hmcode ? power[3 * k_count + i]
			      : sqrt(power[k_count + i]) / sqrt(power[i]);
	if (!(ratio > 0.) || !isfinite(ratio))
	  goto out_free;
	if (!gr)
	  row->lqc = ratio;
	if (gr || identical)
	  row->gr = ratio;
      }
    }
  }
  rc = 0;
out_free:
  free(power);
  return rc;
}

int camb_matter_lensing_growth(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const size_t *epochs, size_t epoch_count, const double *k, size_t k_count,
    const camb_matter_power_t *linear, camb_halofit_version_t version,
    double scalar_index, camb_hmcode_feedback_t feedback,
    camb_matter_amplitude_t *out)
{
  return matter_halofit_growth(cosmology, history, epochs, epoch_count, 0., k,
			       k_count, linear, version, scalar_index, feedback,
			       out);
}

int camb_matter_halofit_growth_at(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history, double a,
    const double *k, size_t count, const camb_matter_power_t *linear,
    camb_halofit_version_t version, double scalar_index,
    camb_hmcode_feedback_t feedback, camb_matter_amplitude_t *out)
{
  return matter_halofit_growth(cosmology, history, NULL, 1, a, k, count, linear,
			       version, scalar_index, feedback, out);
}

int camb_project_nonlinear_weyl_grid(
    const cmb_history_t *history, const int *ells, size_t ell_count, double k,
    double last_scattering, const double *weyl, const size_t *epochs,
    const camb_matter_amplitude_t *growth, size_t epoch_count,
    camb_matter_amplitude_t *out, size_t stride)
{
  double *values, *scaling, *scaled_weyl;
  double curvature, q, nu = 0.;

  int rc = 1, identical = 1;

  if (!history || !history->background || !weyl || !epochs || !growth || !out ||
      !ells || !ell_count || !stride ||
      ell_count - 1 > (SIZE_MAX / sizeof *out - 1) / stride ||
      epoch_count < 2 || epoch_count > history->count ||
      history->count > LATE_BG_MAX_NODES || !(k > 0.) || !isfinite(k))
    return 1;
  curvature = history->spatial_curvature;
  if (!isfinite(curvature))
    return 1;
  if (curvature > 0.) {
    double inverse_radius = sqrt(curvature);
    double eigenvalue = hypot(k, inverse_radius) / inverse_radius;

    nu = round(eigenvalue);
    if (!isfinite(nu) || nu < 3. ||
	fabs(eigenvalue - nu) > 8. * DBL_EPSILON * nu)
      return 1;
    q = nu * inverse_radius;
  } else {
    double inverse_radius = sqrt(-curvature);

    if (k <= inverse_radius)
      return 1;
    q = curvature == 0. ? k
			: sqrt(k - inverse_radius) * sqrt(k + inverse_radius);
  }
  for (size_t j = 0; j < epoch_count; ++j) {
    if (epochs[j] >= history->count || (j && epochs[j] <= epochs[j - 1]) ||
	!(growth[j].lqc > 0.) || !(growth[j].gr > 0.))
      return 1;
    identical &= growth[j].lqc == growth[j].gr;
  }
  /* For a few orders the per-ell recurrence is cheaper and retains the
   * single-transfer summation order. */
  int flat_band =
      curvature == 0. && ell_count >= 8 && ell_count < ANGULAR_GRID_MAX_ELL;
  for (size_t j = 0; j < ell_count; ++j) {
    if (ells[j] < 2 || ells[j] > ANGULAR_GRID_MAX_ELL)
      return 1;
    flat_band &= (size_t)ells[j] == j + 2;
  }
  values = malloc((2 * epoch_count + history->count) * sizeof *values);
  if (!values)
    return 1;
  scaling = values + epoch_count;
  scaled_weyl = scaling + epoch_count;
  for (size_t j = 0; j < epoch_count; ++j)
    values[j] = history->background[epochs[j]].eta;
  for (int gr = 0; gr < (identical ? 1 : 2); ++gr) {
    camb_power_table_t *spline;
    int failed = 0;

    for (size_t j = 0; j < epoch_count; ++j)
      scaling[j] = gr ? growth[j].gr : growth[j].lqc;
    spline = camb_power_table_create(values, scaling, epoch_count, 0);
    if (!spline)
      goto out_free;
    for (size_t i = 0; i < history->count; ++i) {
      double factor = 1.;
      /* CAMB leaves the source linear before the first * transfer time. */
      if (i >= epochs[0] && (camb_power_table_value(
				 spline, history->background[i].eta, &factor) ||
			     !(factor > 0.))) {
	failed = 1;
	break;
      }
      scaled_weyl[i] = factor * weyl[i];
    }
    camb_power_table_free(spline);
    if (failed)
      goto out_free;
    if (flat_band) {
      if (camb_project_flat_band(history, k, NULL, NULL, scaled_weyl,
				 last_scattering, ells[ell_count - 1], NULL,
				 out, stride, gr))
	goto out_free;
      if (identical)
	for (size_t j = 0; j < ell_count; ++j)
	  out[j * stride].gr = out[j * stride].lqc;
      continue;
    }
    for (size_t j = 0; j < ell_count; ++j) {
      camb_matter_amplitude_t *row = out + j * stride;
      if (curvature > 0. && nu <= ells[j]) {
	*row = (camb_matter_amplitude_t){0};
	continue;
      }
      if (cmb_lensing_transfer_curved(
	      (unsigned)ells[j], q, curvature, history, last_scattering,
	      scaled_weyl, history->count, gr ? &row->gr : &row->lqc))
	goto out_free;
      if (identical)
	row->gr = row->lqc;
    }
  }
  rc = 0;
out_free:
  free(values);
  return rc;
}

int camb_project_nonlinear_weyl(const cmb_history_t *history, unsigned ell,
				double k, double last_scattering,
				const double *weyl, const size_t *epochs,
				const camb_matter_amplitude_t *growth,
				size_t epoch_count,
				camb_matter_amplitude_t *out)
{
  if (ell > INT_MAX)
    return 1;
  int multipole = (int)ell;
  camb_matter_amplitude_t projected;
  if (!out || camb_project_nonlinear_weyl_grid(
		  history, &multipole, 1, k, last_scattering, weyl, epochs,
		  growth, epoch_count, &projected, 1))
    return 1;
  *out = projected;
  return 0;
}

static int tophat_integral(const double *k, const double *power, size_t count,
			   int auto_power, double radius, double *refined,
			   double *nested)
{
  double sum = 0., coarse = 0., previous = 0., previous_coarse = 0.;
  double log_previous = 0., log_coarse = 0.;

  if (!k || !power || count < 3 || !isfinite(radius) || radius <= 0. ||
      !refined || !nested || refined == nested)
    return 1;
  for (size_t i = 0; i < count; ++i) {
    double x = k[i] * radius, w, value, log_k;

    if (!isfinite(k[i]) || k[i] <= 0. || !isfinite(x) ||
	(i && k[i] <= k[i - 1]) || !isfinite(power[i]) ||
	(auto_power && power[i] < 0.))
      return 1;
    w = camb_tophat_window(x);
    value = ((power[i] * k[i]) * (k[i] * w) * (k[i] * w)) / (2. * pi * pi);
    log_k = log(k[i]);
    if (i)
      sum += (.5 * previous + .5 * value) * (log_k - log_previous);
    /* Keep both band endpoints even when the eigenmode count is even. */
    if (!(i % 2) || i == count - 1) {
      if (i)
	coarse += (.5 * previous_coarse + .5 * value) * (log_k - log_coarse);
      previous_coarse = value;
      log_coarse = log_k;
    }
    previous = value;
    log_previous = log_k;
  }
  if (!isfinite(sum) || !isfinite(coarse))
    return 1;
  *refined = sum;
  *nested = coarse;
  return 0;
}

int camb_tophat_covariance(const double *k, const double *cross_power,
			   size_t count, double radius, double *refined,
			   double *nested)
{
  return tophat_integral(k, cross_power, count, 0, radius, refined, nested);
}

int camb_sigma_r(const double *k, const double *power, size_t count,
		 double radius, double *refined, double *nested)
{
  if (tophat_integral(k, power, count, 1, radius, refined, nested))
    return 1;
  *refined = sqrt(*refined);
  *nested = sqrt(*nested);
  return 0;
}
