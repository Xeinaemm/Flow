/* Gaussian source windows and count density term from CAMB 1.6.6.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_bias_grid.h>
#include <equations.h>
#include <camb/camb_spline.h>
#include <camb/camb_source_window.h>
#include <constants.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

struct CambSplinedWindow {
  size_t count, k_count;
  double *bias_grid;
  double constant_bias;
  int tabulated_bias;
  double data[]; /* z, W, W'', and optionally bias and bias'' */
};

CambSplinedWindow *camb_splined_window_create(const double *z,
					      const double *selection,
					      const double *bias_z,
					      size_t count,
					      double constant_bias)
{
  const size_t columns = bias_z ? 5 : 3;
  if (!z || !selection || count < 2 || !isfinite(constant_bias) ||
      count > (SIZE_MAX - sizeof(CambSplinedWindow)) / columns / sizeof(double))
    return NULL;
  CambSplinedWindow *window =
      calloc(1, sizeof *window + columns * count * sizeof(double));
  if (!window)
    return NULL;
  window->count = count;
  window->constant_bias = constant_bias;
  window->tabulated_bias = bias_z != NULL;
  double *x = window->data, *w = x + count, *bias = w + 2 * count;
  double peak = 0.;
  for (size_t i = 0; i < count; ++i) {
    if (!isfinite(z[i]) || z[i] < 0. || (i && z[i] <= z[i - 1]) ||
	!isfinite(selection[i]) || selection[i] < 0. ||
	(bias_z && !isfinite(bias_z[i])))
      goto invalid;
    x[i] = z[i];
    w[i] = selection[i];
    peak = fmax(peak, w[i]);
    if (bias_z)
      bias[i] = bias_z[i];
  }
  if (!(peak > 0.) || camb_natural_spline(x, w, count, w + count) ||
      (bias_z && camb_natural_spline(x, bias, count, bias + count)))
    goto invalid;
  return window;
invalid:
  free(window);
  return NULL;
}

void camb_splined_window_free(CambSplinedWindow *window)
{
  if (window)
    free(window->bias_grid);
  free(window);
}

CambSplinedWindow *
camb_splined_window_create_bias_grid(const double *z, const double *selection,
				     size_t z_count, const double *k,
				     size_t k_count, const double *bias_zk)
{
  if (!k || !bias_zk || z_count < 2 || k_count < 2 ||
      k_count > SIZE_MAX / sizeof(double) ||
      z_count > (SIZE_MAX / sizeof(double) / k_count - 1) / 4)
    return NULL;
  for (size_t j = 0; j < k_count; ++j)
    if (!isfinite(k[j]) || k[j] <= 0. || (j && k[j] <= k[j - 1]))
      return NULL;
  size_t cells = z_count * k_count;
  for (size_t i = 0; i < cells; ++i)
    if (!isfinite(bias_zk[i]))
      return NULL;
  CambSplinedWindow *window =
      camb_splined_window_create(z, selection, NULL, z_count, 0.);
  if (!window)
    return NULL;
  window->bias_grid = malloc((k_count + 4 * cells) * sizeof(double));
  if (window->bias_grid) {
    double *grid = window->bias_grid + k_count;
    for (size_t j = 0; j < k_count; ++j)
      window->bias_grid[j] = k[j];
    for (size_t i = 0; i < cells; ++i)
      grid[i] = bias_zk[i];
    if (!camb_bias_grid_derivatives(window->data, z_count, k, k_count, grid,
				    grid + cells)) {
      window->k_count = k_count;
      return window;
    }
  }
  camb_splined_window_free(window);
  return NULL;
}

int camb_splined_window_bias(const CambSplinedWindow *window, double z,
			     double k, double *bias)
{
  if (!window || !bias || !isfinite(k) || k <= 0. || !isfinite(z) || z < 0.)
    return 1;
  if (!window->bias_grid) {
    double selection;
    return camb_splined_window_z(window, z, &selection, bias);
  }
  double value = 0.;
  size_t nz = window->count, nk = window->k_count;
  if (z >= window->data[0] && z <= window->data[nz - 1]) {
    const double *grid = window->bias_grid + nk;
    value = camb_bias_grid_value(window->data, nz, window->bias_grid, nk, grid,
				 grid + nz * nk, z, k);
  }
  if (!isfinite(value))
    return 1;
  *bias = value;
  return 0;
}

int camb_splined_window_z(const CambSplinedWindow *window, double z,
			  double *selection, double *bias)
{
  if (!window || !selection || !isfinite(z) || z < 0. ||
      (bias && window->bias_grid))
    return 1;
  size_t count = window->count;
  const double *x = window->data, *w = x + count, *b = w + 2 * count;
  double value = 0.,
	 tracer_bias = window->tabulated_bias ? 0. : window->constant_bias;
  if (z >= x[0] && z <= x[count - 1]) {
    value = camb_spline_value(x, w, w + count, count, z);
    if (window->tabulated_bias && bias)
      tracer_bias = camb_spline_value(x, b, b + count, count, z);
  }
  if (!isfinite(value) || !isfinite(tracer_bias))
    return 1;
  *selection = value;
  if (bias)
    *bias = tracer_bias;
  return 0;
}

int camb_splined_window_a(const CambSplinedWindow *window, double a,
			  double *selection, double *bias)
{
  double value;
  if (!(a > 0. && a <= 1.) || !selection ||
      camb_splined_window_z(window, equation_redshift(a), &value, bias))
    return 1;
  value = (value / a) / a;
  if (!isfinite(value))
    return 1;
  *selection = value;
  return 0;
}

/** Evaluate a Gaussian at a displacement from its center. */
static int gaussian(const camb_gaussian_window_t *window, double displacement,
		    double *out)
{
  double offset = displacement / window->sigma;
  double value = (exp(-.5 * offset * offset) / sqrt_two_pi) / window->sigma;

  if (!isfinite(value))
    return 1;
  *out = value;
  return 0;
}

/** Check the parameters shared by both window coordinates. */
static int valid_window(const camb_gaussian_window_t *window)
{
  return window && isfinite(window->redshift) && window->redshift >= 0. &&
	 isfinite(window->sigma) && window->sigma > 0.;
}

int camb_gaussian_window_z(const camb_gaussian_window_t *window, double z,
			   double *out)
{
  if (!valid_window(window) || !isfinite(z) || z < 0. || !out)
    return 1;
  return gaussian(window, z - window->redshift, out);
}

int camb_gaussian_window_a(const camb_gaussian_window_t *window, double a,
			   int line_21cm, double *out)
{
  double value;

  if (!valid_window(window) || !(a > 0. && a <= 1.) || !out)
    return 1;
  if (line_21cm) {
    if (gaussian(window, a - equation_scale_factor(window->redshift), &value))
      return 1;
    value *= a;
  } else {
    if (gaussian(window, equation_redshift(a) - window->redshift, &value))
      return 1;
    value = (value / a) / a;
  }
  if (!isfinite(value))
    return 1;
  *out = value;
  return 0;
}

static int valid_source_window(camb_source_window_t window)
{
  return window.splined ? !window.gaussian : valid_window(window.gaussian);
}

static int source_window_a(camb_source_window_t window, double a, double k,
			   double *selection, double *bias)
{
  if (window.splined) {
    if (camb_splined_window_a(window.splined, a, selection, NULL))
      return 1;
    return bias ? camb_splined_window_bias(window.splined, equation_redshift(a),
					   k, bias)
		: 0;
  }
  if (bias) {
    if (!isfinite(window.gaussian->bias))
      return 1;
    *bias = window.gaussian->bias;
  }
  return camb_gaussian_window_a(window.gaussian, a, 0, selection);
}

static int project_count_density(camb_source_window_t window,
				 const cmb_history_t *history,
				 const camb_scalar_sample_t *samples,
				 const double *comoving_density_rate,
				 unsigned ell, double k, unsigned source_terms,
				 double count_slope, double *out)
{
  double today, previous = 0., integral = 0.;
  double delay_kernel = 0., previous_delay_weight = 0.;
  double isw_kernel = 0., previous_isw_weight = 0., previous_isw_radial = 0.;
  double previous_potential_radial = 0.;

  if (!valid_source_window(window) || !history || !history->background ||
      history->count < 2 || !samples || !out || !isfinite(k) || k <= 0. ||
      ell > ANGULAR_GRID_MAX_ELL)
    return 1;
  today = history->background[history->count - 1].eta;
  for (size_t i = 0; i < history->count; ++i) {
    const late_point_t *point = history->background + i;
    double window_a, bias, radial, value;
    double chi = today - point->eta;
    double argument = k * chi;
    double rate = comoving_density_rate ? comoving_density_rate[i] : 0.;

    if (!isfinite(point->eta) || point->eta < 0. || point->eta > today ||
	(i && point->eta <= point[-1].eta) || !(point->conformal_hubble > 0.) ||
	source_window_a(window, point->a, k, &window_a, &bias))
      return 1;
    double velocity = 0., first = 0.;
    if (source_terms & (CAMB_COUNT_REDSHIFT_DISTORTION |
			CAMB_COUNT_RADIAL_VELOCITY | CAMB_COUNT_DOPPLER)) {
      double second;
      if (cmb_bessel_derivatives(ell, argument, &radial, &first, &second))
	return 1; /* Move the conformal-time derivatives onto the Bessel * kernel. */
      double weighted_shear = point->a * window_a * samples[i].metric.shear;
      if (source_terms & CAMB_COUNT_REDSHIFT_DISTORTION)
	velocity = k * weighted_shear * second;
      if ((source_terms & CAMB_COUNT_RADIAL_VELOCITY) &&
	  !(source_terms & CAMB_COUNT_DOPPLER) &&
	  chi > policy_constants.camb_numerical.source_minimum_distance)
	velocity += (2. - 5. * count_slope) * weighted_shear * first / chi;
    } else if (cmb_spherical_bessel(ell, argument, &radial)) {
      return 1;
    }
    /* wing = a' W(a); the shear term converts the count density to
		 * Newtonian gauge while retaining the synchronous CDM bias.
		 */
    value = velocity;
    if (!(source_terms & CAMB_COUNT_OMIT_DENSITY))
      value +=
	  point->a * point->conformal_hubble * window_a * radial *
	  (bias * samples[i].matter.cdm_contrast +
	   (rate - 3. * point->conformal_hubble) * samples[i].metric.shear / k);
    if (source_terms &
	CAMB_COUNT_TIME_DELAY) { /* CAMB's WinV accumulates a' W(a) / chi up to the lens * time. */
      double weight = 0.;
      if (chi > policy_constants.camb_numerical.source_minimum_distance)
	weight = point->a * point->conformal_hubble * window_a / chi;
      if (i)
	delay_kernel += .5 * (point->eta - point[-1].eta) *
			(previous_delay_weight + weight);
      previous_delay_weight = weight;
      value +=
	  (4. - 10. * count_slope) * delay_kernel * samples[i].weyl * radial;
    }
    if (source_terms &
	(CAMB_COUNT_ISW | CAMB_COUNT_POTENTIAL |
	 CAMB_COUNT_DOPPLER)) { /* CAMB uses this local weight for both WinF and the * potential. */
      const late_point_t *left = i ? point - 1 : point;
      const late_point_t *right = i + 1 < history->count ? point + 1 : point;
      double h = point->conformal_hubble;
      double h_dot = (right->conformal_hubble - left->conformal_hubble) /
		     (right->eta - left->eta);
      double selection = point->a * h * window_a;
      double weight =
	  selection * (5. * count_slope + h_dot / (h * h) - rate / h);
      if (chi > policy_constants.camb_numerical.source_minimum_distance)
	weight +=
	    selection * (2. - 5. * count_slope) /
	    (h *
	     chi); /* The full Doppler weight already includes geometric * radial velocity. */
      if (source_terms & CAMB_COUNT_DOPPLER)
	value += weight * samples[i].metric.shear * first;
      if (source_terms & CAMB_COUNT_ISW) {
	if (i)
	  isw_kernel += .5 * (point->eta - point[-1].eta) *
			(previous_isw_weight + weight);
	double isw_radial = isw_kernel * radial;
	if (!isfinite(weight) || !isfinite(isw_radial))
	  return 1;
	if (i)
	  integral += (isw_radial + previous_isw_radial) *
		      (samples[i].weyl - samples[i - 1].weyl);
	previous_isw_weight = weight;
	previous_isw_radial = isw_radial;
      }
      if (source_terms &
	  CAMB_COUNT_POTENTIAL) { /* CAMB approximates the two metric potentials * by Weyl. */
	value += ((5. * count_slope - 1.) * selection + weight) *
		 samples[i].weyl * radial;
	double potential_radial = selection * radial / h;
	if (i)
	  integral += .5 * (potential_radial + previous_potential_radial) *
		      (samples[i].weyl - samples[i - 1].weyl);
	previous_potential_radial = potential_radial;
      }
    }
    if (!isfinite(value))
      return 1;
    if (i)
      integral += .5 * (point->eta - point[-1].eta) * (previous + value);
    previous = value;
  }
  if (!isfinite(integral))
    return 1;
  *out = integral;
  return 0;
}

int camb_gaussian_counts_density(const camb_gaussian_window_t *window,
				 const cmb_history_t *history,
				 const camb_scalar_sample_t *samples,
				 const double *comoving_density_rate,
				 unsigned ell, double k, double *out)
{
  return project_count_density((camb_source_window_t){.gaussian = window},
			       history, samples, comoving_density_rate, ell, k,
			       0, 0., out);
}

static int
counts_transfer(camb_source_window_t window, const cmb_history_t *history,
		const camb_scalar_sample_t *samples,
		const double *comoving_density_rate, unsigned source_terms,
		const double *magnification_kernel, double count_slope,
		unsigned ell, double k, double *out)
{
  double counts;
  if (!out ||
      (source_terms &
       ~(CAMB_COUNT_REDSHIFT_DISTORTION | CAMB_COUNT_RADIAL_VELOCITY |
	 CAMB_COUNT_TIME_DELAY | CAMB_COUNT_ISW | CAMB_COUNT_POTENTIAL |
	 CAMB_COUNT_DOPPLER | CAMB_COUNT_OMIT_DENSITY)) ||
      ((source_terms &
	(CAMB_COUNT_RADIAL_VELOCITY | CAMB_COUNT_TIME_DELAY | CAMB_COUNT_ISW |
	 CAMB_COUNT_POTENTIAL | CAMB_COUNT_DOPPLER)) &&
       !isfinite(count_slope)) ||
      project_count_density(window, history, samples, comoving_density_rate,
			    ell, k, source_terms, count_slope, &counts))
    return 1;
  if (magnification_kernel) {
    double potential;
    if (!isfinite(count_slope) ||
	camb_window_lensing_transfer(history, magnification_kernel, samples,
				     ell, k, &potential))
      return 1;
    counts += (2.5 * count_slope - 1.) * ell * (ell + 1.) * potential;
  }
  if (!isfinite(counts))
    return 1;
  *out = counts;
  return 0;
}

int camb_gaussian_counts_transfer(
    const camb_gaussian_window_t *window, const cmb_history_t *history,
    const camb_scalar_sample_t *samples, const double *comoving_density_rate,
    unsigned source_terms, const double *magnification_kernel,
    double count_slope, unsigned ell, double k, double *out)
{
  return counts_transfer((camb_source_window_t){.gaussian = window}, history,
			 samples, comoving_density_rate, source_terms,
			 magnification_kernel, count_slope, ell, k, out);
}

static int source_lensing_kernel(camb_source_window_t window,
				 const cmb_history_t *history, double *kernel)
{
  double today, norm = 0., inverse_moment = 0., previous = 0.;
  double previous_distance = 0.;

  if (!valid_source_window(window) || !history || !history->background ||
      history->count < 2 || !kernel)
    return 1;
  today = history->background[history->count - 1].eta;
  for (size_t i = 0; i < history->count; ++i) {
    const late_point_t *point = history->background + i;
    double distance = today - point->eta, selection, weight;

    if (!isfinite(distance) || point->eta < 0. ||
	(i && point->eta <= point[-1].eta) || !(point->conformal_hubble > 0.) ||
	source_window_a(window, point->a, 0., &selection, NULL))
      return 1;
    kernel[i] = 0.;
    if (distance <= policy_constants.camb_numerical.source_lensing_min_distance)
      continue;
    weight =
	point->a > policy_constants.camb_numerical.source_lensing_earliest_a
	    ? point->a * point->conformal_hubble * selection
	    : 0.;
    if (i) {
      double step = .5 * (previous_distance - distance);
      norm += step * (previous + weight);
      inverse_moment +=
	  step * (previous / previous_distance + weight / distance);
    }
    kernel[i] = fmax(0., norm / distance - inverse_moment);
    previous = weight;
    previous_distance = distance;
  }
  if (!(norm > 0.) || !isfinite(norm) || !isfinite(inverse_moment))
    return 1;
  for (size_t i = 0; i < history->count; ++i)
    kernel[i] /= norm;
  return 0;
}

int camb_gaussian_lensing_kernel(const camb_gaussian_window_t *window,
				 const cmb_history_t *history, double *kernel)
{
  return source_lensing_kernel((camb_source_window_t){.gaussian = window},
			       history, kernel);
}

int camb_window_lensing_transfer(const cmb_history_t *history,
				 const double *kernel,
				 const camb_scalar_sample_t *samples,
				 unsigned ell, double k, double *out)
{
  double today, integral = 0., previous = 0.;

  if (!history || !history->background || history->count < 2 || !kernel ||
      !samples || !out || ell < 2 || ell > ANGULAR_GRID_MAX_ELL ||
      !isfinite(k) || k <= 0.)
    return 1;
  today = history->background[history->count - 1].eta;
  for (size_t i = 0; i < history->count; ++i) {
    const late_point_t *point = history->background + i;
    double radial, value;

    if (!isfinite(point->eta) || point->eta < 0. || point->eta > today ||
	(i && point->eta <= point[-1].eta) || !isfinite(kernel[i]) ||
	kernel[i] < 0. ||
	cmb_spherical_bessel(ell, k * (today - point->eta), &radial))
      return 1;
    value = -2. * samples[i].weyl * kernel[i] * radial;
    if (!isfinite(value))
      return 1;
    if (i)
      integral += .5 * (point->eta - point[-1].eta) * (previous + value);
    previous = value;
  }
  if (!isfinite(integral))
    return 1;
  *out = integral;
  return 0;
}

int camb_source_window_spectra_initial(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    camb_source_window_t counts, camb_source_window_t lensing,
    const camb_count_terms_t *terms, const int *ells, size_t ell_count,
    const double *k, const transfer_power_t *power, size_t k_count,
    double step_scale, const camb_scalar_initial_condition_t *condition,
    camb_window_spectrum_t *out)
{
  camb_scalar_sample_t *samples = NULL;
  transfer_node_t *nodes = NULL;
  transfer_power_t *scalar = NULL;
  double *kernel = NULL;
  double *magnification_kernel = NULL;
  const camb_count_terms_t density_only = {0};
  if (!terms)
    terms = &density_only;
  cosmology_t angular;
  int rc = 1;

  if (!cosmology || !history || !history->background || !history->thermo ||
      history->count < 2 || history->count > LATE_BG_MAX_NODES ||
      !valid_source_window(counts) || !valid_source_window(lensing) || !ells ||
      !ell_count || ell_count >= ANGULAR_GRID_MAX_ELL || !k || !power ||
      k_count < 3 || !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES ||
      ell_count > SIZE_MAX / k_count / sizeof *nodes || !out ||
      !(step_scale > 0. && step_scale <= 1.))
    return 1;
  angular = (cosmology_t){cosmology->hubble,
			  cosmology->omega_b,
			  cosmology->omega_c,
			  cosmology->tau,
			  cosmology->sum_mnu,
			  cosmology->neff,
			  0.,
			  1.,
			  cosmology->temperature};
  if (cosmology_validate(&angular, sizeof angular))
    return 1;
  for (size_t j = 0; j < ell_count; ++j)
    if (ells[j] < 2 || ells[j] > ANGULAR_GRID_MAX_ELL ||
	(j && ells[j] <= ells[j - 1]))
      return 1;
  for (size_t i = 0; i < k_count; ++i)
    if (!(k[i] > 0.) || !isfinite(k[i]) || (i && k[i] <= k[i - 1]) ||
	!(power[i].scalar > 0.) || !isfinite(power[i].scalar) ||
	!(power[i].gr_scalar > 0.) || !isfinite(power[i].gr_scalar))
      return 1;
  samples = malloc(history->count * sizeof *samples);
  nodes = calloc(ell_count * k_count, sizeof *nodes);
  scalar = calloc(k_count, sizeof *scalar);
  kernel = malloc(history->count * sizeof *kernel);
  if (!samples || !nodes || !scalar || !kernel ||
      source_lensing_kernel(lensing, history, kernel))
    goto out_free;
  if (terms->magnification) {
    if (!isfinite(terms->count_slope))
      goto out_free;
    magnification_kernel =
	malloc(history->count * sizeof *magnification_kernel);
    if (!magnification_kernel ||
	source_lensing_kernel(counts, history, magnification_kernel))
      goto out_free;
  }
  for (size_t i = 0; i < k_count; ++i) {
    scalar[i].scalar = power[i].scalar;
    scalar[i].gr_scalar = power[i].gr_scalar;
    if (camb_scalar_evolve_initial(cosmology, history, k[i], condition,
				   step_scale, samples))
      goto out_free;
    for (size_t j = 0; j < ell_count;
	 ++j) { /* The shared quadrature integrates two scalar * transfers. */
      transfer_node_t *node = nodes + j * k_count + i;
      if (counts_transfer(
	      counts, history, samples, terms->comoving_density_rate,
	      (terms->redshift_distortion ? CAMB_COUNT_REDSHIFT_DISTORTION
					  : 0) |
		  (terms->radial_velocity ? CAMB_COUNT_RADIAL_VELOCITY : 0) |
		  (terms->time_delay ? CAMB_COUNT_TIME_DELAY : 0) |
		  (terms->isw ? CAMB_COUNT_ISW : 0) |
		  (terms->potential ? CAMB_COUNT_POTENTIAL : 0) |
		  (terms->doppler ? CAMB_COUNT_DOPPLER : 0) |
		  (terms->omit_density ? CAMB_COUNT_OMIT_DENSITY : 0),
	      magnification_kernel, terms->count_slope, (unsigned)ells[j], k[i],
	      &node->scalar_t) ||
	  camb_window_lensing_transfer(history, kernel, samples,
				       (unsigned)ells[j], k[i],
				       &node->scalar_e))
	goto out_free;
    }
  }
  for (size_t j = 0; j < ell_count; ++j) {
    angular_result_t result;

    if (angular_integrate(&angular, sizeof angular, ells[j], k, scalar,
			  nodes + j * k_count, k_count, &result, sizeof result))
      goto out_free;
    out[j] = (camb_window_spectrum_t){
	.lqc = {result.lqc_cl.tt, result.lqc_cl.ee, result.lqc_cl.te},
	.gr = {result.gr_cl.tt, result.gr_cl.ee, result.gr_cl.te},
	.grid_change = result.grid_change,
	.gr_grid_change = result.gr_grid_change,
    };
  }
  rc = 0;
out_free:
  free(magnification_kernel);
  free(kernel);
  free(scalar);
  free(nodes);
  free(samples);
  return rc;
}

int camb_source_window_spectra(const cmb_cosmology_t *cosmology,
			       const cmb_history_t *history,
			       camb_source_window_t counts,
			       camb_source_window_t lensing,
			       const camb_count_terms_t *terms, const int *ells,
			       size_t ell_count, const double *k,
			       const transfer_power_t *power, size_t k_count,
			       double step_scale, camb_window_spectrum_t *out)
{
  return camb_source_window_spectra_initial(cosmology, history, counts, lensing,
					    terms, ells, ell_count, k, power,
					    k_count, step_scale, NULL, out);
}

int camb_gaussian_window_spectra_with_counts(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const camb_gaussian_window_t *counts, const camb_gaussian_window_t *lensing,
    const camb_count_terms_t *terms, const int *ells, size_t ell_count,
    const double *k, const transfer_power_t *power, size_t k_count,
    double step_scale, camb_window_spectrum_t *out)
{
  return camb_source_window_spectra(
      cosmology, history, (camb_source_window_t){.gaussian = counts},
      (camb_source_window_t){.gaussian = lensing}, terms, ells, ell_count, k,
      power, k_count, step_scale, out);
}

int camb_gaussian_window_spectra(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const camb_gaussian_window_t *counts, const camb_gaussian_window_t *lensing,
    const double *comoving_density_rate, const int *ells, size_t ell_count,
    const double *k, const transfer_power_t *power, size_t k_count,
    double step_scale, camb_window_spectrum_t *out)
{
  const camb_count_terms_t terms = {.comoving_density_rate =
					comoving_density_rate};
  return camb_gaussian_window_spectra_with_counts(
      cosmology, history, counts, lensing, &terms, ells, ell_count, k, power,
      k_count, step_scale, out);
}
