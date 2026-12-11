/* HMcode growth and spherical collapse from CAMB 1.6.6 halofit.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_hmcode.h>
#include <equations.h>
#include <camb/camb_integrator.h>
#include <constants.h>
#include <math.h>

/** Apply Mead (2017) Eq. A3 to the growth deficits and fitted coefficients. */
static double
collapse_fit(double growth_deficit, double integral_deficit,
	     const double coefficients[CAMB_HMCODE_COLLAPSE_COEFFS])
{
  return coefficients[0] +
	 growth_deficit * (coefficients[1] + growth_deficit * coefficients[2]) +
	 integral_deficit * coefficients[3];
}

int camb_hmcode_collapse(double a, double growth, double accumulated_growth,
			 double omega_m, double neutrino_fraction,
			 camb_hmcode_collapse_t *out)
{
  camb_hmcode_collapse_t result;
  double growth_deficit, integral_deficit, log_matter;

  if (!out || !(a > 0.) || !isfinite(a) || !(growth > 0.) ||
      !(accumulated_growth > 0.) || !(omega_m > 0.) ||
      !(neutrino_fraction >= 0. && neutrino_fraction < 1.))
    return 1;

  growth_deficit = 1. - growth / a;
  integral_deficit = 1. - accumulated_growth / a;
  log_matter = log10(omega_m);
  result.linear_threshold =
      accepted_constants.camb_hmcode_fits.collapse_prefactor *
      pow(12. * pi, 2. / 3.) *
      (1. - accepted_constants.camb_hmcode_fits.collapse_nu_coeff *
		neutrino_fraction) *
      (1. +
       collapse_fit(growth_deficit, integral_deficit,
		    accepted_constants.camb_hmcode_fits.threshold_density) *
	   log_matter +
       collapse_fit(growth_deficit, integral_deficit,
		    accepted_constants.camb_hmcode_fits.threshold_growth));
  result.virial_overdensity =
      accepted_constants.camb_hmcode_fits.eds_virial_pi_squared_factor * pi *
      pi *
      (1. + accepted_constants.camb_hmcode_fits.virial_nu_coeff *
		neutrino_fraction) *
      (1. +
       collapse_fit(growth_deficit, integral_deficit,
		    accepted_constants.camb_hmcode_fits.virial_density) *
	   log_matter +
       collapse_fit(growth_deficit, integral_deficit,
		    accepted_constants.camb_hmcode_fits.virial_growth) *
	   log_matter * log_matter);
  if (!isfinite(result.linear_threshold) ||
      !isfinite(result.virial_overdensity) || result.linear_threshold <= 0. ||
      result.virial_overdensity <= 0.)
    return 1;
  *out = result;
  return 0;
}

struct growth_interval {
  const camb_halofit_cosmology_t *model;
  double log_initial_a;
  double span;
};

/** Evaluate the matter fraction and acceleration in units of H(a)^2. */
static int growth_background(const camb_halofit_cosmology_t *model,
			     double log_a, double *matter_fraction,
			     double *acceleration)
{
  double a = exp(log_a);
  double dark_energy =
      model->omega_de0 *
      exp(-3. * ((model->w + model->wa) * log_a + model->wa * (1. - a)));
  double curvature = (1. - model->omega_m0 - model->omega_de0) * a;
  double expansion = model->omega_m0 + dark_energy + curvature;
  double w = model->w + model->wa * (1. - a);

  /* Densities are scaled by a^3. CAMB HMcode omits radiation here. */
  if (!(expansion > 0.) || !isfinite(expansion))
    return 1;
  *matter_fraction = model->omega_m0 / expansion;
  *acceleration =
      -.5 * (*matter_fraction + (1. + 3. * w) * (dark_energy / expansion));
  return !isfinite(*acceleration);
}

/** Advance g, dg/dlog(a), and the accumulated growth in log(a). */
static int growth_rhs(const void *context, size_t index, double fraction,
		      const double *y, double *dy)
{
  const struct growth_interval *interval = context;
  double matter, acceleration;
  double log_a = interval->log_initial_a + fraction * interval->span;

  (void)index;
  if (growth_background(interval->model, log_a, &matter, &acceleration))
    return 1;
  dy[0] = y[1];
  dy[1] = 1.5 * matter * y[0] - (1. + acceleration) * y[1];
  dy[2] = y[0];
  return 0;
}

int camb_hmcode_growth(const camb_halofit_cosmology_t *model,
		       camb_hmcode_growth_t *out)
{
  struct growth_interval interval;
  double matter, acceleration, exponent, log_a;
  double y[CAMB_HMCODE_GROWTH_STATE_DIM],
      scratch[CAMB_HMCODE_GROWTH_SCRATCH_DIM];

  if (!model || !out ||
      !(model->a >= policy_constants.camb_numerical.hmcode_growth_initial_a &&
	model->a <= 1.) ||
      !(model->omega_m0 > 0.) || !(model->omega_de0 >= 0.) ||
      !isfinite(model->w) || !isfinite(model->wa))
    return 1;
  log_a = log(model->a);
  interval = (struct growth_interval){
      model, log(policy_constants.camb_numerical.hmcode_growth_initial_a), 0.};
  interval.span = log_a - interval.log_initial_a;
  if (growth_background(model, interval.log_initial_a, &matter, &acceleration))
    return 1;
  exponent = 1. - .6 * (1. - matter);
  y[0] = pow(policy_constants.camb_numerical.hmcode_growth_initial_a, exponent);
  y[1] = exponent * y[0];
  /* CAMB fills the small missing early integral with g at the first node. */
  y[2] = y[0];

  if ((interval.span > 0. &&
       camb_rk4_cell(growth_rhs, &interval, 0, interval.span,
		     policy_constants.camb_numerical.hmcode_growth_max_log_step,
		     3, y, scratch)) ||
      growth_background(model, log_a, &matter, &acceleration) || !(y[0] > 0.) ||
      !isfinite(y[0]) || !(y[2] > 0.) || !isfinite(y[2]))
    return 1;
  *out = (camb_hmcode_growth_t){y[0], y[2], matter};
  return 0;
}

/** Integrate the NFW oscillatory tail from phase to infinity by parts. */
static double nfw_tail(double phase, double inverse_radius)
{
  const double cosine = cos(phase), sine = sin(phase);
  const double cycle[] = {cosine, sine, -cosine, -sine};
  const size_t terms = 16;
  double coefficient = inverse_radius * inverse_radius, sum = 0.;

  for (size_t i = 0; i < terms; ++i) {
    sum += coefficient * cycle[i % 4];
    coefficient *= (i + 2.) * inverse_radius;
  }
  return sum;
}

/** Evaluate x/(1+x) sinc(q*x) at u=log(1+x). */
static double nfw_log_integrand(double u, double q)
{
  double phase = q * expm1(u);
  return -expm1(-u) * (phase == 0. ? 1. : sin(phase) / phase);
}

double camb_hmcode_nfw_window(double kr, double concentration)
{
  const double tail_start =
      policy_constants.camb_numerical.hmcode_nfw_tail_start;
  const double max_log_step =
      policy_constants.camb_numerical.hmcode_nfw_max_log_step;
  const double small_mass_u =
      policy_constants.camb_numerical.hmcode_nfw_small_mass_u;
  double upper, u = 0., q, norm, sum = 0.;

  if (!(kr >= 0.) || !isfinite(kr) || !(concentration > 0.) ||
      !isfinite(concentration))
    return NAN;
  if (kr == 0.)
    return 1.;
  /* The normalized profile tends to a truncated 1/r cusp as c tends to zero. */
  concentration = fmax(
      concentration, policy_constants.camb_numerical.hmcode_min_concentration);
  q = kr / concentration;
  upper = log1p(concentration);
  if (upper < small_mass_u)
    norm = upper * upper *
	   (.5 + upper * (-1. / 6. + upper * (1. / 24. - upper / 120.)));
  else
    norm = upper + expm1(-upper);

  /*
   * Integrate in log radius to resolve the core. Once q(1+x) is large,
   * subtract the two asymptotic tails instead of resolving every oscillation.
   */
  if (kr >= tail_start) {
    double phase = fmax(0., tail_start - q);
    double inverse_start = 1. / fmax(tail_start, q);
    double inverse_end = 1. / (q + kr);

    if (isinf(q))
      return 0.;
    sum = nfw_tail(phase, inverse_start) - nfw_tail(kr, inverse_end);
    upper = log1p(phase / q);
  }
  while (u < upper) {
    double phase_step = log1p(2. / (q * exp(u)));
    double span = fmin(fmin(max_log_step, phase_step), upper - u);
    double half = .5 * span;
    double midpoint = u + half;

    for (size_t i = 0; i < GAUSS_HALF_NODES; ++i) {
      double offset = half * policy_constants.quadrature.gauss_nodes[i];
      sum += half * policy_constants.quadrature.gauss_weights[i] *
	     (nfw_log_integrand(midpoint - offset, q) +
	      nfw_log_integrand(midpoint + offset, q));
    }
    u += span;
  }
  return sum / norm;
}

double camb_hmcode_mass_function(double nu)
{
  const double normalization =
      accepted_constants.camb_hmcode_fits.st_normalization;
  const double ellipsoidal_collapse =
      accepted_constants.camb_hmcode_fits.st_ellipsoidal_q;
  const double low_mass_exponent =
      accepted_constants.camb_hmcode_fits.st_exponent_p;
  double peak;

  if (!(nu > 0.) || !isfinite(nu))
    return NAN;
  peak = sqrt(ellipsoidal_collapse) * nu;
  return normalization * (1. + pow(peak, -2. * low_mass_exponent)) *
	 exp(-.5 * peak * peak);
}

struct feedback_profile {
  double mass_scale, star_fraction, gas_fraction, cdm_fraction;
};

/** Compute epoch-dependent gas-expulsion and stellar fractions. */
static struct feedback_profile
feedback_profile(const camb_hmcode_one_halo_t *model)
{
  double theta = model->log_agn_temperature -
		 accepted_constants.camb_hmcode_fits.feedback_theta_ref;
  double star =
      (accepted_constants.camb_hmcode_fits.feedback_star_0 -
       accepted_constants.camb_hmcode_fits.feedback_star_theta * theta) *
      pow(10.,
	  (accepted_constants.camb_hmcode_fits.feedback_star_z0 +
	   accepted_constants.camb_hmcode_fits.feedback_star_ztheta * theta) *
	      model->redshift);
  double mass = pow(
      10.,
      accepted_constants.camb_hmcode_fits.feedback_mass_0 +
	  accepted_constants.camb_hmcode_fits.feedback_mass_theta * theta +
	  (-accepted_constants.camb_hmcode_fits.feedback_mass_z0 +
	   accepted_constants.camb_hmcode_fits.feedback_mass_ztheta * theta) *
	      model->redshift);

  star = fmin(star, model->baryon_fraction);
  return (struct feedback_profile){mass, star, model->baryon_fraction - star,
				   1. - model->neutrino_fraction -
				       model->baryon_fraction};
}

/** Evaluate x^2/(1+x^2), using inverse x on the high side. */
static double squared_transition(double ratio, int inverse)
{
  double squared = ratio * ratio;
  return (inverse ? 1. : squared) / (1. + squared);
}

/** Apply CAMB's variant-dependent compensation at large scales. */
static double one_halo_damping(camb_hmcode_variant_t variant, double k,
			       double scale)
{
  if (variant == CAMB_HMCODE_VANILLA || scale == 0.)
    return 1.;
  if (variant == CAMB_HMCODE_2015 || variant == CAMB_HMCODE_2016) {
    double ratio = k / scale;
    return -expm1(-ratio * ratio);
  }
  double ratio = k >= scale ? scale / k : k / scale;
  return squared_transition(ratio * ratio, k >= scale);
}

double camb_hmcode_one_halo(const camb_hmcode_one_halo_t *model,
			    const camb_hmcode_halo_t *halo, size_t count,
			    double k)
{
  struct feedback_profile feedback = {0};
  double previous_nu = 0., previous = 0., integral = 0.;

  if (!model || !halo || count < 2 || !(k >= 0.) || !isfinite(k) ||
      !(model->mean_density > 0.) || !isfinite(model->mean_density) ||
      !isfinite(model->bloating) || !(model->damping_k >= 0.) ||
      !isfinite(model->damping_k) || model->variant < CAMB_HMCODE_VANILLA ||
      model->variant > CAMB_HMCODE_FEEDBACK ||
      !(model->neutrino_fraction >= 0. && model->neutrino_fraction < 1.))
    return NAN;
  if (model->variant == CAMB_HMCODE_FEEDBACK) {
    if (!(model->baryon_fraction >= 0. &&
	  model->baryon_fraction <= 1. - model->neutrino_fraction) ||
	!(model->redshift >= 0.) || !isfinite(model->redshift) ||
	!isfinite(model->log_agn_temperature))
      return NAN;
    feedback = feedback_profile(model);
    if (!(feedback.mass_scale > 0.) || !isfinite(feedback.mass_scale) ||
	!(feedback.star_fraction >= 0.))
      return NAN;
  }
  for (size_t i = 0; i < count; ++i) {
    double nu = halo[i].peak_height;
    double mass = halo[i].mass;
    double radius = halo[i].virial_radius;
    double power, window;

    if (!(nu > previous_nu) || !(mass > 0.) || !isfinite(mass) ||
	!(radius > 0.) || !isfinite(radius))
      return NAN;
    window = camb_hmcode_nfw_window(k * radius * pow(nu, model->bloating),
				    halo[i].concentration);
    if (model->variant == CAMB_HMCODE_FEEDBACK) {
      int above = mass >= feedback.mass_scale;
      double ratio =
	  above ? feedback.mass_scale / mass : mass / feedback.mass_scale;
      double retained = squared_transition(ratio, above);
      window =
	  window * (feedback.cdm_fraction + feedback.gas_fraction * retained) +
	  feedback.star_fraction;
    }
    power = camb_hmcode_mass_function(nu) * window * window * mass;
    if (!isfinite(power))
      return NAN;
    if (i)
      integral += .5 * (power + previous) * (nu - previous_nu);
    previous = power;
    previous_nu = nu;
  }
  if (model->variant == CAMB_HMCODE_2020 ||
      model->variant == CAMB_HMCODE_FEEDBACK_BASELINE) {
    double cold = 1. - model->neutrino_fraction;
    integral *= cold * cold;
  }
  double volume = integral / model->mean_density;
  return volume * (k * k * k / (2. * pi * pi)) *
	 one_halo_damping(model->variant, k, model->damping_k);
}

double camb_hmcode_halo_power(camb_hmcode_variant_t variant,
			      const camb_hmcode_power_moments_t *moments,
			      double k, double linear, double wiggle,
			      double one_halo)
{
  const double min_damping = policy_constants.camb_numerical.hmcode_min_damping,
	       max_damping = policy_constants.camb_numerical.hmcode_max_damping;
  double fraction, alpha, displacement, two_halo;

  if (variant < CAMB_HMCODE_VANILLA || variant > CAMB_HMCODE_FEEDBACK ||
      !(k >= 0.) || !isfinite(k) || !(linear >= 0.) || !isfinite(linear) ||
      !(one_halo >= 0.) || !isfinite(one_halo))
    return NAN;
  if (k == 0.)
    return 0.;
  if (variant == CAMB_HMCODE_VANILLA ||
      variant == CAMB_HMCODE_FEEDBACK_BASELINE ||
      variant == CAMB_HMCODE_FEEDBACK)
    return linear + one_halo;
  if (!moments || !(moments->displacement >= 0.) ||
      !isfinite(moments->displacement) || !isfinite(moments->effective_index))
    return NAN;

  displacement = k * moments->displacement;
  switch (variant) {
  case CAMB_HMCODE_2015:
    if (!(moments->sigma8 > 0.) || !isfinite(moments->sigma8))
      return NAN;
    fraction = accepted_constants.camb_hmcode_fits.damping_2015_frac *
	       pow(moments->sigma8,
		   accepted_constants.camb_hmcode_fits.damping_2015_pow);
    alpha = accepted_constants.camb_hmcode_fits.damping_2015_alpha0 *
	    pow(accepted_constants.camb_hmcode_fits.damping_2015_base,
		moments->effective_index);
    break;
  case CAMB_HMCODE_2016:
    if (!(moments->displacement_100 >= 0.) ||
	!isfinite(moments->displacement_100))
      return NAN;
    fraction = accepted_constants.camb_hmcode_fits.damping_2016_frac *
	       pow(moments->displacement_100,
		   accepted_constants.camb_hmcode_fits.damping_2016_pow);
    alpha = accepted_constants.camb_hmcode_fits.damping_2016_alpha0 *
	    pow(accepted_constants.camb_hmcode_fits.damping_2016_base,
		moments->effective_index);
    break;
  case CAMB_HMCODE_2020:
    if (!(moments->sigma8_cold > 0.) || !isfinite(moments->sigma8_cold) ||
	!isfinite(wiggle))
      return NAN;
    fraction = accepted_constants.camb_hmcode_fits.damping_2020_frac *
	       pow(moments->sigma8_cold,
		   accepted_constants.camb_hmcode_fits.damping_2020_pow);
    alpha = accepted_constants.camb_hmcode_fits.damping_2020_alpha0 *
	    pow(accepted_constants.camb_hmcode_fits.damping_2020_base,
		moments->effective_index);
    break;
  default:
    return NAN;
  }
  fraction = fmin(max_damping, fmax(min_damping, fraction));
  alpha =
      fmin(accepted_constants.camb_hmcode_fits.damping_alpha_max,
	   fmax(accepted_constants.camb_hmcode_fits.damping_alpha_min, alpha));

  if (variant == CAMB_HMCODE_2020) {
    double damping_k =
	accepted_constants.camb_hmcode_fits.damping_2020_k0 *
	pow(moments->sigma8_cold,
	    accepted_constants.camb_hmcode_fits.damping_2020_ks8);
    double ratio = pow(k / damping_k,
		       accepted_constants.camb_hmcode_fits.damping_2020_kexp);
    /* Use the reciprocal to retain the large-k limit when ratio overflows. */
    double saturation = 1. / (1. + 1. / ratio);
    double dewiggled = linear + expm1(-displacement * displacement) * wiggle;
    two_halo = dewiggled * (1. - fraction * saturation);
  } else {
    double suppression = tanh(displacement / sqrt(fraction));
    two_halo = linear * (1. - fraction * suppression * suppression);
  }

  two_halo = fmax(0., two_halo);
  double larger = fmax(one_halo, two_halo);
  double smaller = fmin(one_halo, two_halo);
  if (larger == 0.)
    return 0.;
  return larger * pow(1. + pow(smaller / larger, alpha), 1. / alpha);
}

enum spectrum_moment { DENSITY_VARIANCE, DENSITY_SLOPE, DISPLACEMENT_VARIANCE };

/** Evaluate x times the derivative of the spherical top-hat window. */
static double tophat_log_derivative(double x, double window)
{
  double square = x * x;

  if (x < policy_constants.camb_numerical.matter_window_series_transition)
    return square * (-.2 + square * (1. / 70. - square / 2520.));
  return 3. * (sin(x) / x - window);
}

/** Integrate one HMcode moment on CAMB's map from t in (0,1) to k. */
static int spectrum_moment(const camb_power_table_t *power, double radius,
			   enum spectrum_moment moment, double *out)
{
  const double tolerance =
      policy_constants.camb_numerical.hmcode_tophat_tolerance;
  const size_t initial_cells = 16, maximum_cells = 16384;
  double exponent = moment == DENSITY_SLOPE ? 2. : 3.;
  double minimum_k = camb_power_table_minimum_k(power);
  double scale = radius == 0. ? 1. : radius;
  /* The mapped wavenumber decreases with t, so the mode floor sets its upper bound. */
  double upper = 1. / (1. + pow(minimum_k * scale, 1. / exponent));
  double previous = 0.;

  for (size_t cells = initial_cells; cells <= maximum_cells; cells *= 2) {
    double half = .5 * upper / cells, sum = 0.;

    for (size_t i = 0; i < cells; ++i) {
      double center = (2. * i + 1.) * half;

      for (size_t j = 0; j < GAUSS_HALF_NODES; ++j) {
	double offset = half * policy_constants.quadrature.gauss_nodes[j];
	double weight = half * policy_constants.quadrature.gauss_weights[j];

	for (int sign = -1; sign <= 1; sign += 2) {
	  double t = center + sign * offset;
	  double mapped = pow((1. - t) / t, exponent);
	  double x = radius == 0. ? 0. : mapped;
	  double k = radius == 0. ? mapped : mapped / radius;
	  double window = camb_tophat_window(x), pk, factor;

	  if (camb_power_table_value(power, k, &pk))
	    return 1;
	  if (moment == DENSITY_SLOPE)
	    factor = k * k * window * tophat_log_derivative(x, window);
	  else if (moment == DENSITY_VARIANCE)
	    factor = (k * window) * (k * window);
	  else
	    factor = window * window / 3.;
	  sum += weight * exponent * (pk * k) * factor /
		 (2. * pi * pi * t * (1. - t));
	}
      }
    }
    if (!isfinite(sum))
      return 1;
    if (cells > initial_cells &&
	fabs(sum - previous) <= tolerance * fabs(sum)) {
      *out = sum;
      return 0;
    }
    previous = sum;
  }
  return 1;
}

int camb_hmcode_variance(const camb_power_table_t *power, double radius,
			 camb_hmcode_variance_t *out)
{
  double variance, slope;

  if (!power || !out || !(radius > 0.) || !isfinite(radius) ||
      spectrum_moment(power, radius, DENSITY_VARIANCE, &variance) ||
      !(variance > 0.) || spectrum_moment(power, radius, DENSITY_SLOPE, &slope))
    return 1;
  double index = -3. - 2. * slope / variance;
  if (!isfinite(index))
    return 1;
  *out = (camb_hmcode_variance_t){sqrt(variance), index};
  return 0;
}

int camb_hmcode_displacement(const camb_power_table_t *power, double radius,
			     double *out)
{
  double variance;

  if (!power || !out || !(radius >= 0.) || !isfinite(radius) ||
      spectrum_moment(power, radius, DISPLACEMENT_VARIANCE, &variance) ||
      !(variance >= 0.))
    return 1;
  *out = sqrt(variance);
  return 0;
}

/** Invert the monotone growth grid for the Bullock halo formation epoch. */
static double formation_scale(const double *growth, double log_start,
			      double log_step, double target)
{
  size_t low = 0, high = CAMB_HMCODE_GROWTH_GRID_COUNT - 1;

  if (target <= growth[0])
    return exp(log_start) * target / growth[0];
  if (target >= growth[high])
    return exp(log_start + high * log_step);
  while (high - low > 1) {
    size_t middle = low + (high - low) / 2;

    if (growth[middle] < target)
      low = middle;
    else
      high = middle;
  }
  double fraction = log(target / growth[low]) / log(growth[high] / growth[low]);
  return exp(log_start + (low + fraction) * log_step);
}

/** CAMB's flat Lambda growth-index approximation for the Dolag denominator. */
static double dolag_reference_growth(double omega_m0, double a)
{
  const size_t panels = 64;
  double log_a = log(a), half = -.5 * log_a / panels, integral = 0.;
  double vacuum_ratio = (1. - omega_m0) / omega_m0;

  for (size_t i = 0; i < panels; ++i) {
    double center = log_a + (2. * i + 1.) * half;
    for (size_t j = 0; j < GAUSS_HALF_NODES; ++j) {
      double offset = half * policy_constants.quadrature.gauss_nodes[j];
      double left = pow(1. + vacuum_ratio * exp(3. * (center - offset)),
			accepted_constants.camb_hmcode_fits.dolag_exponent);
      double right = pow(1. + vacuum_ratio * exp(3. * (center + offset)),
			 accepted_constants.camb_hmcode_fits.dolag_exponent);
      integral +=
	  half * policy_constants.quadrature.gauss_weights[j] * (left + right);
    }
  }
  return exp(-integral);
}

/** Solve the formation grid and concentration correction for one epoch. */
static int concentration_grid(const camb_halofit_cosmology_t *model,
			      camb_hmcode_variant_t variant, double log_agn,
			      double log_start, double log_step, double *growth,
			      double *amplitude)
{
  camb_halofit_cosmology_t epoch = *model;
  camb_hmcode_growth_t state;
  double theta = log_agn - 7.8;
  double redshift = equation_redshift(model->a);

  for (size_t i = 0; i < CAMB_HMCODE_GROWTH_GRID_COUNT; ++i) {
    epoch.a = i == 0 ? policy_constants.camb_numerical.hmcode_growth_initial_a
		     : exp(log_start + i * log_step);
    epoch.a = fmin(model->a, epoch.a);
    if (camb_hmcode_growth(&epoch, &state))
      return 1;
    growth[i] = state.growth;
    if (i && log_step > 0. && !(growth[i] > growth[i - 1]))
      return 1;
  }
  if (variant == CAMB_HMCODE_2020)
    *amplitude = accepted_constants.camb_hmcode_fits.concentration_2015;
  else if (variant == CAMB_HMCODE_FEEDBACK)
    *amplitude =
	(accepted_constants.camb_hmcode_fits.feedback_halo_0 -
	 accepted_constants.camb_hmcode_fits.feedback_halo_theta * theta) *
	pow(10.,
	    (-accepted_constants.camb_hmcode_fits.feedback_halo_z0 -
	     accepted_constants.camb_hmcode_fits.feedback_halo_ztheta * theta) *
		redshift);
  if (model->a > accepted_constants.camb_hmcode_fits.dolag_concentration_a) {
    epoch.a = accepted_constants.camb_hmcode_fits.dolag_concentration_a;
    if (camb_hmcode_growth(&epoch, &state))
      return 1;
    double correction =
	state.growth /
	dolag_reference_growth(
	    model->omega_m0,
	    accepted_constants.camb_hmcode_fits.dolag_concentration_a);

    if (variant >= CAMB_HMCODE_2020)
      correction *= dolag_reference_growth(model->omega_m0, model->a) /
		    growth[CAMB_HMCODE_GROWTH_GRID_COUNT - 1];
    else {
      epoch.a = 1.;
      if (camb_hmcode_growth(&epoch, &state))
	return 1;
      correction /= state.growth;
    }
    *amplitude *=
	pow(correction,
	    variant == CAMB_HMCODE_2016
		? accepted_constants.camb_hmcode_fits.feedback_2016_power
		: 1.);
  }
  return !isfinite(*amplitude) || !(*amplitude > 0.);
}

int camb_hmcode_halo_table(const camb_halofit_cosmology_t *model,
			   camb_hmcode_variant_t variant,
			   const camb_power_table_t *cold_power, double sigma8,
			   double baryon_concentration,
			   double log_agn_temperature,
			   camb_hmcode_halo_t halo[CAMB_HMCODE_HALO_GRID_COUNT])
{
  const double minimum_mass =
		   policy_constants.camb_numerical.hmcode_min_halo_mass,
	       maximum_mass =
		   policy_constants.camb_numerical.hmcode_max_halo_mass;
  camb_hmcode_growth_t epoch;
  camb_hmcode_collapse_t collapse;
  double growth[CAMB_HMCODE_GROWTH_GRID_COUNT], amplitude = 4.;
  double log_start =
	     log(policy_constants.camb_numerical.hmcode_growth_initial_a),
	 log_step, mass_to_volume;
  int legacy = variant == CAMB_HMCODE_2015 || variant == CAMB_HMCODE_2016;

  if (!halo || !cold_power || variant < CAMB_HMCODE_VANILLA ||
      variant > CAMB_HMCODE_FEEDBACK || camb_hmcode_growth(model, &epoch) ||
      !(model->neutrino_fraction >= 0. && model->neutrino_fraction < 1.))
    return 1;
  if (legacy) {
    if (!(sigma8 > 0.) || !isfinite(sigma8))
      return 1;
    amplitude = baryon_concentration;
    collapse.linear_threshold =
	accepted_constants.camb_hmcode_fits.mead2020_threshold_0 +
	accepted_constants.camb_hmcode_fits.mead2020_threshold_s8 * log(sigma8);
    collapse.virial_overdensity =
	accepted_constants.camb_hmcode_fits.mead2020_virial_0 *
	pow(epoch.omega_m,
	    accepted_constants.camb_hmcode_fits.mead2020_virial_om);
    if (variant == CAMB_HMCODE_2016) {
      collapse.linear_threshold *=
	  (1. + accepted_constants.camb_hmcode_fits.mead2020_threshold_nu *
		    model->neutrino_fraction) *
	  (1. + accepted_constants.camb_hmcode_fits.mead2020_threshold_om *
		    log10(epoch.omega_m));
      collapse.virial_overdensity *=
	  1. + accepted_constants.camb_hmcode_fits.mead2020_virial_nu *
		   model->neutrino_fraction;
    }
  } else if (camb_hmcode_collapse(model->a, epoch.growth,
				  epoch.accumulated_growth, epoch.omega_m,
				  model->neutrino_fraction, &collapse)) {
    return 1;
  }
  log_step =
      log(model->a / policy_constants.camb_numerical.hmcode_growth_initial_a) /
      (CAMB_HMCODE_GROWTH_GRID_COUNT - 1);
  if (!(collapse.linear_threshold > 0.) ||
      !isfinite(collapse.virial_overdensity) ||
      concentration_grid(model, variant, log_agn_temperature, log_start,
			 log_step, growth, &amplitude))
    return 1;
  mass_to_volume =
      .75 / (pi * accepted_constants.units.critical_density_msun_per_mpc3_h2 *
	     model->omega_m0);

  for (size_t i = 0; i < CAMB_HMCODE_HALO_GRID_COUNT; ++i) {
    double mass = minimum_mass * exp(log(maximum_mass / minimum_mass) * i /
				     (CAMB_HMCODE_HALO_GRID_COUNT - 1));
    double radius = cbrt(mass * mass_to_volume);
    double variance, formation_variance, peak, formation;

    if (spectrum_moment(cold_power, radius, DENSITY_VARIANCE, &variance) ||
	spectrum_moment(cold_power,
			radius * cbrt(accepted_constants.camb_hmcode_fits
					  .cold_halo_frac_r_scale),
			DENSITY_VARIANCE, &formation_variance) ||
	!(variance > 0.) || !(formation_variance > 0.))
      return 1;
    peak = collapse.linear_threshold / sqrt(variance);
    if (i && !(peak > halo[i - 1].peak_height))
      return 1;
    formation = formation_scale(growth, log_start, log_step,
				epoch.growth * collapse.linear_threshold /
				    sqrt(formation_variance));
    halo[i] = (camb_hmcode_halo_t){peak, mass,
				   radius / cbrt(collapse.virial_overdensity),
				   amplitude * model->a / formation};
  }
  return 0;
}

struct no_wiggle_shape {
  double gamma;
  double sound_horizon_h;
  double baryon_suppression;
  double temperature_ratio_squared;
  double scalar_index;
};

/** Evaluate the dimensionless Eisenstein–Hu no-wiggle power shape. */
static double no_wiggle_power(const struct no_wiggle_shape *shape, double k)
{
  double scale = accepted_constants.camb_hmcode_fits.eh_wiggle_scale * k *
		 shape->sound_horizon_h;
  double squared = scale * scale;
  double alpha = shape->baryon_suppression;
  double gamma =
      shape->gamma * (alpha + (1. - alpha) / (1. + squared * squared));
  double q = k * shape->temperature_ratio_squared / gamma;
  double logarithm =
      log(2. * exp(1.) + accepted_constants.camb_hmcode_fits.eh_t0_coeff * q);
  double coefficient =
      accepted_constants.camb_hmcode_fits.eh_t0_num0 +
      accepted_constants.camb_hmcode_fits.eh_t0_num1 /
	  (1. + accepted_constants.camb_hmcode_fits.eh_t0_den * q);
  double transfer = logarithm / (logarithm + coefficient * q * q);

  return pow(k, shape->scalar_index + 3.) * transfer * transfer;
}

int camb_hmcode_wiggles(const camb_power_table_t *power, double h,
			double omega_m, double omega_b, double temperature,
			double scalar_index, camb_hmcode_wiggles_t *out)
{
  const double step = log(policy_constants.camb_numerical.hmcode_wiggle_k_max /
			  policy_constants.camb_numerical.hmcode_wiggle_k_min) /
		      (CAMB_HMCODE_WIGGLE_GRID_COUNT - 1);
  camb_hmcode_wiggles_t result = {0};
  double broadband[CAMB_HMCODE_WIGGLE_GRID_COUNT],
      ratio[CAMB_HMCODE_WIGGLE_GRID_COUNT];
  double wm, wb, baryon_ratio;

  if (!power || !out || !(h > 0.) || !isfinite(h) || !(omega_m > 0.) ||
      !isfinite(omega_m) || !(omega_b >= 0. && omega_b <= omega_m) ||
      !(temperature > 0.) || !isfinite(temperature) || !isfinite(scalar_index))
    return 1;
  wm = omega_m * h * h;
  wb = omega_b * h * h;
  baryon_ratio = omega_b / omega_m;
  struct no_wiggle_shape shape = {
      .gamma = omega_m * h,
      .sound_horizon_h =
	  accepted_constants.camb_hmcode_fits.eh_zeq_coeff * h *
	  log(accepted_constants.camb_hmcode_fits.eh_zeq_log / wm) /
	  sqrt(1. +
	       accepted_constants.camb_hmcode_fits.eh_zeq_baryon *
		   pow(wb, accepted_constants.camb_hmcode_fits.eh_zeq_pow)),
      .baryon_suppression =
	  1. -
	  accepted_constants.camb_hmcode_fits.eh_sup_0 *
	      log(accepted_constants.camb_hmcode_fits.eh_sup_wm0 * wm) *
	      baryon_ratio +
	  accepted_constants.camb_hmcode_fits.eh_sup_1 *
	      log(accepted_constants.camb_hmcode_fits.eh_sup_wm1 * wm) *
	      baryon_ratio * baryon_ratio,
      .temperature_ratio_squared =
	  (temperature / accepted_constants.camb_hmcode_fits.eh_tcmb_ref) *
	  (temperature / accepted_constants.camb_hmcode_fits.eh_tcmb_ref),
      .scalar_index = scalar_index};
  if (!(shape.baryon_suppression > 0.) || !isfinite(shape.sound_horizon_h))
    return 1;
  for (size_t i = 0; i < CAMB_HMCODE_WIGGLE_GRID_COUNT; ++i) {
    double k = policy_constants.camb_numerical.hmcode_wiggle_k_min *
	       exp(step * i),
	   dimensional;

    if (camb_power_table_value(power, k, &dimensional))
      return 1;
    broadband[i] = no_wiggle_power(&shape, k);
    if (!(broadband[i] > 0.) || !isfinite(broadband[i]))
      return 1;
    ratio[i] = dimensional * k * k * k / (2. * pi * pi * broadband[i]);
    if (!isfinite(ratio[i]))
      return 1;
  }

  /* The normalization of the template cancels between division and
   * multiplication. CAMB leaves the outer three Gaussian widths untouched.
   */
  for (size_t i = 0; i < CAMB_HMCODE_WIGGLE_GRID_COUNT; ++i) {
    if (step * i < 3. * policy_constants.camb_numerical.hmcode_wiggle_width ||
	step * (CAMB_HMCODE_WIGGLE_GRID_COUNT - 1 - i) <
	    3. * policy_constants.camb_numerical.hmcode_wiggle_width)
      continue;
    double sum = 0., weights = 0.;
    for (size_t j = 0; j < CAMB_HMCODE_WIGGLE_GRID_COUNT; ++j) {
      double separation = ((double)i - (double)j) * step /
			  policy_constants.camb_numerical.hmcode_wiggle_width;
      double weight = exp(-.5 * separation * separation);
      sum += weight * ratio[j];
      weights += weight;
    }
    result.residual[i] = broadband[i] * (ratio[i] - sum / weights);
    if (!isfinite(result.residual[i]))
      return 1;
  }
  *out = result;
  return 0;
}

double camb_hmcode_wiggle_at(const camb_hmcode_wiggles_t *wiggles, double k)
{
  if (!wiggles || !(k >= 0.) || !isfinite(k))
    return NAN;
  if (k < policy_constants.camb_numerical.hmcode_wiggle_k_min ||
      k > policy_constants.camb_numerical.hmcode_wiggle_k_max)
    return 0.;
  double index = log(k / policy_constants.camb_numerical.hmcode_wiggle_k_min) *
		 (CAMB_HMCODE_WIGGLE_GRID_COUNT - 1) /
		 log(policy_constants.camb_numerical.hmcode_wiggle_k_max /
		     policy_constants.camb_numerical.hmcode_wiggle_k_min);
  size_t cell = (size_t)index;
  size_t start = cell > 0 ? cell - 1 : 0;
  if (start > CAMB_HMCODE_WIGGLE_GRID_COUNT - 4)
    start = CAMB_HMCODE_WIGGLE_GRID_COUNT - 4;
  double t = index - start;
  const double *y = wiggles->residual + start;
  return -y[0] * (t - 1.) * (t - 2.) * (t - 3.) / 6. +
	 y[1] * t * (t - 2.) * (t - 3.) / 2. -
	 y[2] * t * (t - 1.) * (t - 3.) / 2. +
	 y[3] * t * (t - 1.) * (t - 2.) / 6.;
}

/** Find the Lagrangian radius where halo peak height crosses one. */
static double nonlinear_radius(const camb_hmcode_halo_t *halo, double density)
{
  size_t right = 0;
  double mass;

  while (right + 1 < CAMB_HMCODE_HALO_GRID_COUNT &&
	 halo[right].peak_height < 1.)
    ++right;
  mass = halo[right].mass;
  if (right && halo[right].peak_height >= 1.) {
    const camb_hmcode_halo_t *left = halo + right - 1;
    double fraction = -log(left->peak_height) /
		      log(halo[right].peak_height / left->peak_height);
    mass = left->mass * pow(mass / left->mass, fraction);
  }
  return cbrt(.75 * mass / (pi * density));
}

int camb_hmcode_ratios(const camb_halofit_cosmology_t *model,
		       camb_hmcode_variant_t variant, double baryon_fraction,
		       double temperature, double scalar_index,
		       const camb_power_table_t *total_power,
		       const camb_power_table_t *cold_power, const double *k,
		       size_t count, double *ratios)
{
  const double default_baryon_concentration =
		   accepted_constants.camb_hmcode_fits.baryon_conc_2020,
	       default_eta_baryon =
		   accepted_constants.camb_hmcode_fits.baryon_eta_2020,
	       log_agn_default =
		   accepted_constants.camb_hmcode_fits.feedback_theta_ref;
  camb_hmcode_halo_t halo[CAMB_HMCODE_HALO_GRID_COUNT];
  camb_hmcode_halo_t baseline[CAMB_HMCODE_HALO_GRID_COUNT],
      feedback[CAMB_HMCODE_HALO_GRID_COUNT];
  camb_hmcode_wiggles_t wiggles;
  camb_hmcode_power_moments_t moments = {0};
  double cold_variance, total_variance;
  int use_response = variant == CAMB_HMCODE_FEEDBACK;
  int modern = variant == CAMB_HMCODE_2020 || use_response;
  int legacy = variant == CAMB_HMCODE_2015 || variant == CAMB_HMCODE_2016;
  camb_hmcode_variant_t primary = use_response ? CAMB_HMCODE_2020 : variant;
  const camb_power_table_t *halo_power =
      modern || variant == CAMB_HMCODE_2016 ? cold_power : total_power;

  if (!model || !total_power || !cold_power || !k || !count || !ratios ||
      (!modern && !legacy && variant != CAMB_HMCODE_VANILLA) ||
      !(baryon_fraction >= 0. && baryon_fraction <= 1.) ||
      !isfinite(scalar_index) ||
      spectrum_moment(total_power,
		      accepted_constants.camb_hmcode_fits.rvir_sigma8_r_scale,
		      DENSITY_VARIANCE, &total_variance) ||
      spectrum_moment(cold_power,
		      accepted_constants.camb_hmcode_fits.rvir_sigma8_r_scale,
		      DENSITY_VARIANCE, &cold_variance) ||
      !(total_variance > 0.) || !(cold_variance > 0.) ||
      camb_hmcode_displacement(total_power, 0., &moments.displacement))
    return 1;
  double log_agn = model->feedback.log_agn_temperature == 0.
		       ? log_agn_default
		       : model->feedback.log_agn_temperature;
  double baryon_concentration = model->feedback.baryon_concentration
				    ? model->feedback.baryon_concentration
				    : default_baryon_concentration;
  double eta_baryon = model->feedback.baryon_eta_set
			  ? model->feedback.baryon_eta
			  : default_eta_baryon;
  if (legacy && (!(baryon_concentration > 0.) ||
		 !isfinite(baryon_concentration) || !isfinite(eta_baryon)))
    return 1;
  moments.sigma8 = sqrt(total_variance);
  moments.sigma8_cold = sqrt(cold_variance);
  if (variant == CAMB_HMCODE_2016 &&
      camb_hmcode_displacement(
	  total_power,
	  accepted_constants.camb_hmcode_fits.rvir_displacement_r_scale,
	  &moments.displacement_100))
    return 1;
  if (camb_hmcode_halo_table(model, primary, halo_power, moments.sigma8,
			     baryon_concentration, log_agn, halo))
    return 1;
  if (modern && camb_hmcode_wiggles(total_power, model->h, model->omega_m0,
				    baryon_fraction * model->omega_m0,
				    temperature, scalar_index, &wiggles))
    return 1;
  if (use_response &&
      (camb_hmcode_halo_table(model, CAMB_HMCODE_FEEDBACK_BASELINE, cold_power,
			      moments.sigma8, baryon_concentration, log_agn,
			      baseline) ||
       camb_hmcode_halo_table(model, CAMB_HMCODE_FEEDBACK, cold_power,
			      moments.sigma8, baryon_concentration, log_agn,
			      feedback)))
    return 1;

  camb_hmcode_one_halo_t fit = {
      .variant = primary,
      .mean_density =
	  accepted_constants.units.critical_density_msun_per_mpc3_h2 *
	  model->omega_m0,
      .neutrino_fraction = model->neutrino_fraction,
      .baryon_fraction = baryon_fraction,
      .redshift = equation_redshift(model->a),
      .log_agn_temperature = log_agn};
  if (modern || legacy) {
    camb_hmcode_variance_t variance;
    if (camb_hmcode_variance(
	    halo_power, nonlinear_radius(halo, fit.mean_density), &variance))
      return 1;
    moments.effective_index =
	fmin(scalar_index, fmax(scalar_index - 4., variance.effective_index));
  }
  if (legacy) {
    fit.bloating = eta_baryon - .3 * moments.sigma8;
    fit.damping_k =
	accepted_constants.camb_hmcode_fits.dewiggle_k_0 / moments.displacement;
  } else if (modern) {
    fit.bloating = accepted_constants.camb_hmcode_fits.bloating_0 *
		   pow(moments.sigma8_cold,
		       accepted_constants.camb_hmcode_fits.bloating_s8);
    fit.damping_k = accepted_constants.camb_hmcode_fits.damping_fb_k0 *
		    pow(moments.sigma8_cold,
			accepted_constants.camb_hmcode_fits.damping_fb_ks8);
  }
  camb_hmcode_one_halo_t response = fit;
  response.bloating = 0.;

  for (size_t i = 0; i < count; ++i) {
    double pk, delta, wiggle, nonlinear;

    if (!(k[i] > 0.) || camb_power_table_value(total_power, k[i], &pk))
      return 1;
    delta = pk * k[i] * k[i] * k[i] / (2. * pi * pi);
    if (!(delta > 0.) || !isfinite(delta))
      return 1;
    wiggle = modern ? camb_hmcode_wiggle_at(&wiggles, k[i]) : 0.;
    nonlinear = camb_hmcode_halo_power(
	primary, &moments, k[i], delta, wiggle,
	camb_hmcode_one_halo(&fit, halo, CAMB_HMCODE_HALO_GRID_COUNT, k[i]));
    if (use_response) {
      response.variant = CAMB_HMCODE_FEEDBACK_BASELINE;
      double denominator =
	  delta + camb_hmcode_one_halo(&response, baseline,
				       CAMB_HMCODE_HALO_GRID_COUNT, k[i]);
      response.variant = CAMB_HMCODE_FEEDBACK;
      double numerator =
	  delta + camb_hmcode_one_halo(&response, feedback,
				       CAMB_HMCODE_HALO_GRID_COUNT, k[i]);
      nonlinear *= numerator / denominator;
    }
    if (!(nonlinear > 0.) || !isfinite(nonlinear))
      return 1;
    ratios[i] = sqrt(nonlinear / delta);
  }
  return 0;
}
