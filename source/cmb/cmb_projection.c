/* Scalar radial kernel for the flat-space line-of-sight integral.
 * Spherical Bessel series and recurrences follow DLMF 10.51 and 10.53.
 */
#include <camb/camb_tensor.h>
#include <cmb/cmb_projection.h>
#include <constants.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

static double small_bessel(unsigned ell, double x)
{
  double leading = 1., term = 1., sum = 1.;

  for (unsigned order = 1; order <= ell; ++order)
    leading *= x / (2. * order + 1.);
  for (unsigned i = 1; i < policy_constants.camb_numerical.bessel_series_terms;
       ++i) {
    term *= -x * x / (2. * i * (2. * ell + 2. * i + 1.));
    sum += term;
    if (fabs(term) <= DBL_EPSILON * fabs(sum))
      break;
  }
  return leading * sum;
}

int cmb_spherical_bessel(unsigned ell, double x, double *out)
{
  double j0, j1, current, previous;

  if (!out || !isfinite(x) || x < 0. ||
      ell > policy_constants.camb_numerical.max_bessel_ell)
    return 1;
  /* Bound the absolute series by (e*x/(2*ell))^ell times
   * exp(x*x/(2*(2*ell+3))). The margin below half the smallest
   * binary64 subnormal lets deeply evanescent modes skip recurrence.
   */
  if (ell > 0 && x > 0. && x <= .25 * ell &&
      ell * (1. + log(x / (2. * ell))) + x * x / (4. * ell + 6.) < -750.) {
    *out = 0.;
    return 0;
  }
  if (x < policy_constants.camb_numerical.bessel_series_transition) {
    *out = small_bessel(ell, x);
    return 0;
  }
  j0 = sin(x) / x;
  j1 = (j0 - cos(x)) / x;
  if (ell <= 1) {
    *out = ell ? j1 : j0;
    return 0;
  }
  if (x > ell) {
    previous = j0;
    current = j1;
    for (unsigned order = 1; order < ell; ++order) {
      double next = ((2. * order + 1.) / x) * current - previous;
      previous = current;
      current = next;
    }
    *out = current;
  } else {
    /* Downward recurrence remains stable in the evanescent regime.
		 * Leave a margin past the turning point before normalization.
		 */
    unsigned first =
	ell +
	(unsigned)
	    policy_constants.camb_numerical.bessel_recurrence_fixed_margin +
	(unsigned)(policy_constants.camb_numerical
		       .bessel_recurrence_ell_margin_factor *
		   cbrt(ell + 1.));
    double target = 0.;

    previous = 0.;
    current = 1.;
    for (unsigned order = first; order; --order) {
      double next = ((2. * order + 1.) / x) * current - previous;
      if (order == ell)
	target = current;
      previous = current;
      current = next;
      if (fabs(current) >
	  policy_constants.camb_numerical.bessel_recurrence_rescale_limit) {
	current *=
	    policy_constants.camb_numerical.bessel_recurrence_rescale_factor;
	previous *=
	    policy_constants.camb_numerical.bessel_recurrence_rescale_factor;
	target *=
	    policy_constants.camb_numerical.bessel_recurrence_rescale_factor;
      }
    }
    /* Choose the safer anchor near a zero of j0 or j1. */
    *out =
	fabs(j0) >= fabs(j1) ? target / current * j0 : target / previous * j1;
  }
  return !isfinite(*out);
}

/** Radial recurrence coefficient in units of the curvature radius. */
static double curved_radial_coefficient(int curvature, double nu, unsigned ell)
{
  double order = ell;
  return curvature > 0 ? sqrt((nu - order) * (nu + order)) : hypot(nu, order);
}

int cmb_hyperspherical_bessel(unsigned ell, int curvature, double nu,
			      double chi, double *out)
{
  double radial, cosine, phase, base, dipole, coefficient, cotangent;
  double current, previous, sign = 1.;
  const double rescale =
      policy_constants.camb_numerical.bessel_recurrence_rescale_factor;
  const double limit =
      policy_constants.camb_numerical.bessel_recurrence_rescale_limit;

  if (!out || (curvature != -1 && curvature != 1) || !(nu > 0.) ||
      !isfinite(nu) || !(chi >= 0.) || !isfinite(chi) ||
      ell > policy_constants.camb_numerical.max_bessel_ell)
    return 1;
  if (curvature > 0) {
    if (nu != floor(nu) || nu <= ell || chi > pi)
      return 1;
    if (chi > .5 * pi) {
      chi = pi - chi;
      sign = fmod(nu - ell - 1., 2.) == 0. ? 1. : -1.;
    }
  }
  if (chi == 0.) {
    *out = ell ? 0. : sign;
    return 0;
  }
  radial = curvature > 0 ? sin(chi) : sinh(chi);
  cosine = curvature > 0 ? cos(chi) : cosh(chi);
  phase = nu * chi;
  if (!isfinite(phase) || !isfinite(radial) || !(radial > 0.))
    return 1;
  base = phase == 0. ? 1. : (sin(phase) / phase) * (chi / radial);
  if (!ell) {
    *out = sign * base;
    return 0;
  }
  coefficient = curved_radial_coefficient(curvature, nu, 1);
  cotangent = cosine / radial;
  /* Avoid subtracting equal leading terms at the origin. */
  if (fmax(phase, chi) < 1e-4) {
    double scaled = coefficient * chi;
    dipole = scaled / 3. *
	     (1. + (7. * curvature * chi * chi - 3. * phase * phase) / 30.);
  } else {
    dipole = (cosine * base - cos(phase)) / (radial * coefficient);
  }
  if (ell == 1) {
    *out = sign * dipole;
    return !isfinite(*out);
  }
  if (nu * radial > sqrt((double)ell * (ell + 1.))) {
    previous = base;
    current = dipole;
    for (unsigned order = 1; order < ell; ++order) {
      double next_coefficient =
	  curved_radial_coefficient(curvature, nu, order + 1);
      double next =
	  ((2. * order + 1.) * (cotangent / next_coefficient) * current -
	   (coefficient / next_coefficient) * previous);
      previous = current;
      current = next;
      coefficient = next_coefficient;
    }
  } else {
    /* The regular solution is minimal above the turning point. In a closed
     * model the recurrence also terminates exactly at order nu.
     */
    unsigned first =
	ell +
	(unsigned)
	    policy_constants.camb_numerical.bessel_recurrence_fixed_margin +
	(unsigned)(policy_constants.camb_numerical
		       .bessel_recurrence_ell_margin_factor *
		   cbrt(ell + 1.));
    if (curvature > 0 && nu - 1. < first)
      first = (unsigned)(nu - 1.);
    double target = 0.;
    previous = 0.;
    current = 1.;
    for (unsigned order = first; order; --order) {
      double lower = curved_radial_coefficient(curvature, nu, order);
      double upper = curved_radial_coefficient(curvature, nu, order + 1);
      double multiplier = ((2. * order + 1.) / lower) * cotangent;

      if (order == ell)
	target = current;
      if (!isfinite(multiplier)) {
	*out = 0.;
	return 0;
      }
      while (fabs(current) > limit / fmax(1., fabs(multiplier))) {
	current *= rescale;
	previous *= rescale;
	target *= rescale;
      }
      double next = multiplier * current - (upper / lower) * previous;
      previous = current;
      current = next;
    }
    current = fabs(base) >= fabs(dipole) ? target / current * base
					 : target / previous * dipole;
  }
  *out = sign * current;
  return !isfinite(*out);
}
struct radial_mode {
  int sign;
  double inverse_radius, nu;
};

/** Convert dimensional eigenvalues to the radial-function convention. */
static int radial_mode(double q, double curvature, struct radial_mode *mode)
{
  if (!(q > 0.) || !isfinite(q) || !isfinite(curvature))
    return 1;
  mode->sign = (curvature > 0.) - (curvature < 0.);
  mode->inverse_radius = sqrt(fabs(curvature));
  mode->nu = mode->sign ? q / mode->inverse_radius : q;
  if (!isfinite(mode->nu))
    return 1;
  if (mode->sign > 0) {
    double nearest = round(mode->nu);
    if (fabs(mode->nu - nearest) > 4. * DBL_EPSILON * nearest)
      return 1;
    mode->nu = nearest;
  }
  return 0;
}

/** Evaluate the normalized radial function at a comoving distance. */
static int radial_at(const struct radial_mode *mode, unsigned ell, double chi,
		     double *out)
{
  if (!mode->sign)
    return cmb_spherical_bessel(ell, mode->nu * chi, out);
  return cmb_hyperspherical_bessel(ell, mode->sign, mode->nu,
				   mode->inverse_radius * chi, out);
}

int cmb_project_source_curved(unsigned ell, double q, double curvature,
			      double today, const double *eta,
			      const double *source, size_t count, double *out)
{
  double sum = 0., previous = 0.;
  struct radial_mode mode;

  if (!eta || !source || !out || count < 2 || !isfinite(today) || today <= 0. ||
      radial_mode(q, curvature, &mode))
    return 1;
  for (size_t i = 0; i < count; ++i) {
    double radial, value;

    if (!isfinite(eta[i]) || eta[i] < 0. || eta[i] > today ||
	(i && eta[i] <= eta[i - 1]) || !isfinite(source[i]))
      return 1;
    if (radial_at(&mode, ell, today - eta[i], &radial))
      return 1;
    value = source[i] * radial;
    if (i)
      sum += .5 * (eta[i] - eta[i - 1]) * (previous + value);
    previous = value;
  }
  if (!isfinite(sum))
    return 1;
  *out = sum;
  return 0;
}

int cmb_project_source(unsigned ell, double k, double today, const double *eta,
		       const double *source, size_t count, double *out)
{
  return cmb_project_source_curved(ell, k, 0., today, eta, source, count, out);
}

static int integrate_tt(const cosmology_t *cosmology, int ell, const double *k,
			const transfer_power_t *power,
			const transfer_node_t *nodes, size_t k_count,
			scalar_tt_t *out)
{
  angular_result_t spectra;
  double scale, lqc, gr;

  if (angular_integrate(cosmology, sizeof *cosmology, ell, k, power, nodes,
			k_count, &spectra, sizeof spectra))
    return 1;
  scale =
      cosmology->temperature * accepted_constants.units.microkelvin_per_kelvin;
  lqc = spectra.lqc_cl.tt * scale * scale;
  gr = spectra.gr_cl.tt * scale * scale;
  if (!isfinite(lqc) || !isfinite(gr))
    return 1;
  *out = (scalar_tt_t){lqc, gr, spectra.grid_change, spectra.gr_grid_change};
  return 0;
}

int cmb_scalar_tt(const cosmology_t *cosmology, int ell, const double *eta,
		  size_t eta_count, const double *k,
		  const transfer_power_t *power, size_t k_count,
		  const double *sources, scalar_tt_t *out)
{
  transfer_node_t *nodes;
  int rc = 1;

  if (!out || !sources || !eta || !k || !power ||
      cosmology_validate(cosmology, sizeof *cosmology) || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || eta_count < 2 || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES ||
      eta_count > SIZE_MAX / k_count / sizeof *sources)
    return 1;
  nodes = calloc(k_count, sizeof *nodes);
  if (!nodes)
    return 1;
  for (size_t i = 0; i < k_count; ++i) {
    if (cmb_project_source((unsigned)ell, k[i], eta[eta_count - 1], eta,
			   sources + i * eta_count, eta_count,
			   &nodes[i].scalar_t))
      goto out_free;
  }
  rc = integrate_tt(cosmology, ell, k, power, nodes, k_count, out);
out_free:
  free(nodes);
  return rc;
}

int cmb_bessel_derivatives(unsigned ell, double x, double *j, double *dj,
			   double *d2j)
{
  double next;

  if (ell < 2 || !j || !dj || !d2j || cmb_spherical_bessel(ell, x, j) ||
      cmb_spherical_bessel(ell + 1, x, &next))
    return 1;
  if (x >= policy_constants.camb_numerical.bessel_series_transition) {
    double ratio = ell / x;

    *dj = ratio * *j - next;
    *d2j = (ratio * ((ell - 1.) / x) - 1.) * *j + 2. * next / x;
  } else {
    double lower, lower2, next2;
    double a = ell / (2. * ell + 1.), b = 1. - a;
    double a_lower = (ell - 1.) / (2. * ell - 1.);
    double a_upper = (ell + 1.) / (2. * ell + 3.);

    if (cmb_spherical_bessel(ell - 1, x, &lower) ||
	cmb_spherical_bessel(ell - 2, x, &lower2) ||
	cmb_spherical_bessel(ell + 2, x, &next2))
      return 1;
    /* These derivative recurrences include the exact x=0 limit. */
    *dj = a * lower - b * next;
    *d2j = a * a_lower * lower2 - (a * (1. - a_lower) + b * a_upper) * *j +
	   b * (1. - a_upper) * next2;
  }
  return 0;
}

static int tensor_curved_radial(const struct radial_mode *mode, unsigned ell,
				double q, double k, double curvature,
				double distance, double *temperature,
				double *electric, double *magnetic);

int camb_tensor_transfer_curved(unsigned ell, double q, double curvature,
				const cmb_history_t *history,
				const camb_tensor_source_t *source,
				size_t count, transfer_node_t *out)
{
  double previous[3] = {0}, sum[3] = {0}, today, norm;
  struct radial_mode mode;
  double k;

  if (!history || !history->background || !history->thermo || !source || !out ||
      ell < 2 || ell > ANGULAR_GRID_MAX_ELL || count < 2 ||
      history->count != count || radial_mode(q, curvature, &mode))
    return 1;
  if (curvature > 0.) {
    double cutoff = sqrt(3.) * mode.inverse_radius;

    k = sqrt(q - cutoff) * sqrt(q + cutoff);
  } else {
    k = hypot(q, sqrt(3.) * mode.inverse_radius);
  }
  if (!(k > 0.) || !isfinite(k) || (mode.sign > 0 && mode.nu <= ell))
    return 1;
  today = history->background[count - 1].eta;
  norm = sqrt((ell - 1.) * ell * (ell + 1.) * (ell + 2.));
  for (size_t i = 0; i < count; ++i) {
    const thermo_point_t *thermo = history->thermo + i;
    double eta = history->background[i].eta, x = k * (today - eta);
    double radial_t, radial_e, radial_b, value[3];
    double polarization =
	accepted_constants.cosmology.photon_polarization_normalization *
	source[i].polter * thermo->visibility_mpc_inv;

    if (!isfinite(x) || !isfinite(eta) || eta < 0. ||
	(i && eta <= history->background[i - 1].eta))
      return 1;
    if (mode.sign) {
      if (tensor_curved_radial(&mode, ell, q, k, curvature, today - eta,
			       &radial_t, &radial_e, &radial_b))
	return 1;
    } else if (x < policy_constants.camb_numerical
		       .bessel_small_argument_threshold) {
      radial_t = accepted_constants.cosmology.radial_quadrupole_limit;
      for (unsigned j = 3; j <= ell && radial_t != 0.; ++j)
	radial_t *= x / (2. * j + 1.);
      radial_e = (ell + 1.) * (ell + 2.) * radial_t;
      radial_b = 2. * (ell + 2.) * x * radial_t;
    } else {
      double j, dj, d2j;
      if (cmb_bessel_derivatives(ell, x, &j, &dj, &d2j))
	return 1;
      radial_t = (j / x) / x;
      radial_e = d2j + 4. * dj / x + 2. * radial_t - j;
      radial_b = 2. * (dj + 2. * j / x);
    }
    /* Integrate the polarization source derivatives by parts so
		 * only the Bessel kernel is differentiated.
		 */
    value[0] =
	(k * source[i].shear * thermo->transmission + polarization) * radial_t;
    value[1] = polarization * radial_e;
    value[2] = polarization * radial_b;
    for (size_t j = 0; j < 3; ++j) {
      if (!isfinite(value[j]))
	return 1;
      if (i)
	sum[j] += .5 * (eta - history->background[i - 1].eta) *
		  (previous[j] + value[j]);
      previous[j] = value[j];
    }
  }
  sum[0] *= norm / 4.;
  if (!isfinite(sum[0]) || !isfinite(sum[1]) || !isfinite(sum[2]))
    return 1;
  out->tensor_t = sum[0];
  out->tensor_e = sum[1] / 4.;
  out->tensor_b = sum[2] / 4.;
  return 0;
}

int camb_tensor_transfer(unsigned ell, double k, const cmb_history_t *history,
			 const camb_tensor_source_t *source, size_t count,
			 transfer_node_t *out)
{
  return camb_tensor_transfer_curved(ell, k, 0., history, source, count, out);
}

/** Return the transverse comoving distance in curvature-radius units. */
static double transverse_distance(const struct radial_mode *mode,
				  double distance)
{
  double x = mode->inverse_radius * distance;
  return mode->sign > 0 ? sin(x) : sinh(x);
}

/** Evaluate radial derivatives with respect to distance, divided by k and k^2. */
static int radial_derivatives(const struct radial_mode *mode, unsigned ell,
			      double distance, double *radial, double *first,
			      double *second)
{
  if (!mode->sign)
    return cmb_bessel_derivatives(ell, mode->nu * distance, radial, first,
				  second);

  double chi = mode->inverse_radius * distance;
  if (!isfinite(chi) || chi < 0. ||
      (mode->sign > 0 && (mode->nu <= ell || chi >= pi)))
    return 1;
  double k_radius = curved_radial_coefficient(mode->sign, mode->nu, 1);
  double phase = k_radius * chi;
  if (fmax(chi, phase) <
      policy_constants.camb_numerical.bessel_small_argument_threshold) {
    double leading =
	curved_radial_coefficient(mode->sign, mode->nu, 2) / k_radius / 15.;
    for (unsigned order = 3; order <= ell && leading != 0.; ++order)
      leading *= chi * curved_radial_coefficient(mode->sign, mode->nu, order) /
		 (2. * order + 1.);
    *radial = leading * phase * phase;
    *first = ell * leading * phase;
    *second = ell * (ell - 1.) * leading;
    return 0;
  }
  double lower;
  if (radial_at(mode, ell, distance, radial) ||
      radial_at(mode, ell - 1, distance, &lower))
    return 1;
  double transverse = transverse_distance(mode, distance);
  double cosine = mode->sign > 0 ? cos(chi) : cosh(chi);
  double inverse = 1. / (k_radius * transverse);
  double cotangent = cosine * inverse;
  double recurrence =
      curved_radial_coefficient(mode->sign, mode->nu, ell) / k_radius;

  *first = recurrence * lower - (ell + 1.) * cotangent * *radial;
  *second = -2. * cotangent * *first +
	    ((double)ell * (ell + 1.) * inverse * inverse - 1.) * *radial;
  return !isfinite(*first) || !isfinite(*second);
}

/** Project outputt after integrating the visibility derivatives by parts.
 * The derivatives from radial_derivatives are scaled by the radial
 * wavenumber sqrt(q^2-K), while tensor propagation uses sqrt(q^2-3K).
 */
static int tensor_curved_radial(const struct radial_mode *mode, unsigned ell,
				double q, double k, double curvature,
				double distance, double *temperature,
				double *electric, double *magnetic)
{
  double chi = mode->inverse_radius * distance;
  double radial_k =
      mode->inverse_radius * curved_radial_coefficient(mode->sign, mode->nu, 1);
  double phase = radial_k * distance;
  double scale = radial_k / k;

  if (!isfinite(chi) || chi < 0. || (mode->sign > 0 && chi >= pi))
    return 1;
  if (fmax(chi, phase) <
      policy_constants.camb_numerical.bessel_small_argument_threshold) {
    double leading = curved_radial_coefficient(mode->sign, mode->nu, 2) *
		     mode->inverse_radius / radial_k / 15.;

    for (unsigned order = 3; order <= ell && leading != 0.; ++order)
      leading *= chi * curved_radial_coefficient(mode->sign, mode->nu, order) /
		 (2. * order + 1.);
    *temperature = scale * leading;
    *electric = scale * (ell + 1.) * (ell + 2.) * leading;
    *magnetic = 2. * (q / k) * (ell + 2.) * phase * leading;
    return 0;
  }
  double radial, first, second;
  if (radial_derivatives(mode, ell, distance, &radial, &first, &second))
    return 1;
  double inverse =
      mode->inverse_radius / (radial_k * transverse_distance(mode, distance));
  double cotangent = (mode->sign > 0 ? cos(chi) : cosh(chi)) * inverse;
  double potential =
      (k / radial_k) * (k / radial_k) + 6. * (curvature / radial_k) / radial_k;
  double transverse = radial * inverse * inverse;

  *temperature = scale * transverse;
  *electric = scale * (second + 4. * cotangent * first + 2. * transverse -
		       potential * radial);
  *magnetic = 2. * (q / k) * (first + 2. * cotangent * radial);
  return 0;
}

int cmb_temperature_transfer_curved(unsigned ell, double q, double curvature,
				    const cmb_history_t *history,
				    const scalar_temperature_terms_t *terms,
				    size_t count, double *out)
{
  double today, previous_eta = 0., previous = 0., sum = 0.;
  struct radial_mode mode;

  if (!history || !history->background || !history->thermo || !terms || !out ||
      ell < 2 || ell > ANGULAR_GRID_MAX_ELL || count < 2 ||
      count != history->count || radial_mode(q, curvature, &mode))
    return 1;
  today = history->background[count - 1].eta;
  for (size_t i = 0; i < count; ++i) {
    const thermo_point_t *thermo = history->thermo + i;
    const scalar_temperature_terms_t *source = terms + i;
    double eta = history->background[i].eta;
    double j, dj, d2j, value;

    if (!isfinite(eta) || eta < 0. || (i && eta <= previous_eta) ||
	radial_derivatives(&mode, ell, today - eta, &j, &dj, &d2j))
      return 1;
    /* Multipole projection of i*mu gives -j', and P2(mu)
		 * gives -(j+3j'')/2. Keep derivatives on the radial kernel.
		 */
    value = thermo->visibility_mpc_inv *
		(source->monopole * j - source->dipole * dj -
		 .5 * source->quadrupole * (j + 3. * d2j)) +
	    thermo->transmission * source->integrated_potential * j;
    if (!isfinite(value))
      return 1;
    if (i)
      sum += .5 * (eta - previous_eta) * (previous + value);
    previous_eta = eta;
    previous = value;
  }
  if (!isfinite(sum))
    return 1;
  *out = sum;
  return 0;
}

int cmb_temperature_transfer(unsigned ell, double k,
			     const cmb_history_t *history,
			     const scalar_temperature_terms_t *terms,
			     size_t count, double *out)
{
  return cmb_temperature_transfer_curved(ell, k, 0., history, terms, count,
					 out);
}

int cmb_polarization_transfer_curved(unsigned ell, double q, double curvature,
				     const cmb_history_t *history,
				     const double *polter, size_t count,
				     double *out)
{
  double previous = 0., sum = 0., normalization, today, k_radius;
  struct radial_mode mode;

  if (!history || !history->background || !history->thermo || !polter || !out ||
      ell < 2 || ell > ANGULAR_GRID_MAX_ELL || count < 2 ||
      count != history->count || radial_mode(q, curvature, &mode))
    return 1;
  today = history->background[count - 1].eta;
  if (mode.sign > 0 &&
      (mode.nu <= ell ||
       mode.inverse_radius * (today - history->background[0].eta) >= pi))
    return 1;
  k_radius = mode.sign ? curved_radial_coefficient(mode.sign, mode.nu, 1) : q;
  normalization =
      accepted_constants.cosmology.photon_polarization_normalization *
      sqrt((ell - 1.) * ell * (ell + 1.) * (ell + 2.));
  for (size_t i = 0; i < count; ++i) {
    double eta = history->background[i].eta;
    double distance = today - eta;
    double x = mode.sign ? mode.inverse_radius * distance : q * distance;
    double kernel, value;

    if (!isfinite(eta) || eta < 0. ||
	(i && eta <= history->background[i - 1].eta))
      return 1;
    if (fmax(x, k_radius * distance * (mode.sign ? mode.inverse_radius : 1.)) <
	policy_constants.camb_numerical.bessel_small_argument_threshold) {
      /* Leading radial series divided by (k f_K)^2 at the observer. */
      kernel = mode.sign ? curved_radial_coefficient(mode.sign, mode.nu, 2) /
			       k_radius / 15.
			 : accepted_constants.cosmology.radial_quadrupole_limit;
      for (unsigned j = 3; j <= ell && kernel != 0.; ++j) {
	double argument =
	    mode.sign ? x * curved_radial_coefficient(mode.sign, mode.nu, j)
		      : x;
	kernel *= argument / (2. * j + 1.);
      }
    } else {
      if (radial_at(&mode, ell, distance, &kernel))
	return 1;
      double scaled_distance =
	  mode.sign ? k_radius * transverse_distance(&mode, distance) : x;
      kernel = (kernel / scaled_distance) / scaled_distance;
    }
    value = history->thermo[i].visibility_mpc_inv * polter[i] * kernel;
    if (!isfinite(value))
      return 1;
    if (i)
      sum += .5 * (eta - history->background[i - 1].eta) * (previous + value);
    previous = value;
  }
  sum *= normalization;
  if (!isfinite(sum))
    return 1;
  *out = sum;
  return 0;
}

int cmb_polarization_transfer(unsigned ell, double k,
			      const cmb_history_t *history,
			      const double *polter, size_t count, double *out)
{
  return cmb_polarization_transfer_curved(ell, k, 0., history, polter, count,
					  out);
}

/* CAMB 1.6.6 cmbmain.f90, small-scale potential projection. Evaluate
 * the time-interpolated source at q f_K(chi) = ell + 1/2. */
static int limber_lensing(unsigned ell, double q,
			  const struct radial_mode *mode,
			  const cmb_history_t *history, double scattering,
			  const double *weyl, double *out)
{
  const late_point_t *axis = history->background;
  size_t lo = 0, hi = history->count - 1;
  double today = axis[hi].eta, order = ell + .5, radius = order / q;
  double distance = radius, jacobian = 1.;
  if (mode->sign) {
    double r = order / mode->nu;
    if (mode->sign > 0 && r >= 1.)
      return 1;
    distance = (mode->sign > 0 ? asin(r) : asinh(r)) / mode->inverse_radius;
    double ratio = ell / mode->nu;
    jacobian = sqrt(1. - mode->sign * ratio * ratio);
  }
  double eta = today - distance;
  if (eta <= scattering ||
      distance < policy_constants.camb_numerical.projection_today_margin) {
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
  double source[2] = {0};
  for (size_t i = lo; i <= hi; ++i) {
    double t = axis[i].eta;
    if (t <= scattering ||
	today - t < policy_constants.camb_numerical.projection_today_margin)
      continue;
    double geometry =
	mode->sign
	    ? mode->inverse_radius * transverse_distance(mode, t - scattering) /
		  (transverse_distance(mode, today - scattering) *
		   transverse_distance(mode, today - t))
	    : (t - scattering) / ((today - scattering) * (today - t));
    source[i - lo] = -2. * weyl[i] * geometry;
  }
  double fraction = (eta - axis[lo].eta) / (axis[hi].eta - axis[lo].eta);
  double result = ((1. - fraction) * source[0] + fraction * source[1]) *
		  sqrt(pi / (2. * order * jacobian)) / q;
  if (!isfinite(result) || !(fraction >= 0. && fraction <= 1.))
    return 1;
  *out = result;
  return 0;
}

static int lensing_integrand(unsigned ell, const struct radial_mode *mode,
			     double eta, double today, double last_scattering,
			     double weyl, double *out)
{
  double distance = today - eta, radial;

  if (radial_at(mode, ell, distance, &radial))
    return 1;
  if (!mode->sign) {
    *out = -2. * weyl * (eta - last_scattering) / (today - last_scattering) *
	   (radial / distance);
  } else {
    double source = transverse_distance(mode, today - last_scattering);
    double separation = transverse_distance(mode, eta - last_scattering);
    double observer = transverse_distance(mode, distance);
    *out = -2. * weyl * (separation / source) * (radial / observer) *
	   mode->inverse_radius;
  }
  return !isfinite(*out);
}

int cmb_lensing_transfer_curved(unsigned ell, double q, double curvature,
				const cmb_history_t *history,
				double last_scattering, const double *weyl,
				size_t count, double *out)
{
  double today, stop, sum = 0., previous_end = 0.;
  int have_previous = 0;
  struct radial_mode mode;

  if (!history || !history->background || !weyl || !out || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || radial_mode(q, curvature, &mode) ||
      count < 2 || count != history->count)
    return 1;
  today = history->background[count - 1].eta;
  stop = today - policy_constants.camb_numerical.projection_today_margin;
  if (!isfinite(today) || !isfinite(last_scattering) ||
      !(last_scattering >= history->background[0].eta &&
	last_scattering < stop))
    return 1;
  if (mode.sign > 0 && mode.inverse_radius * (today - last_scattering) >= pi)
    return 1;
  if (history->limber_phi_lmin && ell >= history->limber_phi_lmin)
    return limber_lensing(ell, q, &mode, history, last_scattering, weyl, out);
  for (size_t i = 1; i < count; ++i) {
    double left = history->background[i - 1].eta;
    double right = history->background[i].eta;
    double begin, end, a, b, slope;

    if (!isfinite(left) || left < 0. || !isfinite(right) || right <= left ||
	!isfinite(weyl[i - 1]) || !isfinite(weyl[i]))
      return 1;
    begin = fmax(left, last_scattering);
    end = fmin(right, stop);
    if (end <= begin)
      continue;
    slope = (weyl[i] - weyl[i - 1]) / (right - left);
    if (have_previous) {
      a = previous_end;
    } else if (lensing_integrand(ell, &mode, begin, today, last_scattering,
				 weyl[i - 1] + (begin - left) * slope, &a)) {
      return 1;
    }
    if (lensing_integrand(
	    ell, &mode, end, today, last_scattering,
	    end == right ? weyl[i] : weyl[i - 1] + (end - left) * slope, &b))
      return 1;
    previous_end = b;
    have_previous = 1;
    sum += .5 * (end - begin) * (a + b);
  }
  if (!isfinite(sum))
    return 1;
  *out = sum;
  return 0;
}

int cmb_lensing_transfer(unsigned ell, double k, const cmb_history_t *history,
			 double last_scattering, const double *weyl,
			 size_t count, double *out)
{
  return cmb_lensing_transfer_curved(ell, k, 0., history, last_scattering, weyl,
				     count, out);
}

int cmb_temperature_tt(const cosmology_t *cosmology, int ell,
		       const cmb_history_t *history, const double *k,
		       const transfer_power_t *power, size_t k_count,
		       const scalar_temperature_terms_t *terms,
		       scalar_tt_t *out)
{
  transfer_node_t *nodes;
  int rc = 1;

  if (!out || !terms || !history || !k || !power ||
      cosmology_validate(cosmology, sizeof *cosmology) || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || history->count < 2 || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES ||
      history->count > SIZE_MAX / k_count / sizeof *terms)
    return 1;
  nodes = calloc(k_count, sizeof *nodes);
  if (!nodes)
    return 1;
  for (size_t i = 0; i < k_count; ++i) {
    if (cmb_temperature_transfer((unsigned)ell, k[i], history,
				 terms + i * history->count, history->count,
				 &nodes[i].scalar_t))
      goto out_free;
  }
  rc = integrate_tt(cosmology, ell, k, power, nodes, k_count, out);
out_free:
  free(nodes);
  return rc;
}
