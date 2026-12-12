#include <camb/camb_flat_projection.h>
#include <math.h>

/* Compute all observable orders for one line-of-sight radius. Upward
 * recurrence is stable up to the turning point. Above it, match Miller's
 * downward solution to j_floor(x), which has no zero in this interval.
 * The tail beyond 16 turning widths plus 32 orders is negligible in
 * absolute transfer amplitude. Small arguments use the regular series. */
static int radial_sequence(double x, int maximum, double *j)
{
  int last = maximum;
  if (x < maximum)
    last = (int)fmin(
	maximum,
	x + policy_constants.camb_numerical.bessel_recurrence_fixed_margin +
	    policy_constants.camb_numerical.bessel_tail_widths * cbrt(x + 1.));
  if (x < policy_constants.camb_numerical.bessel_series_transition) {
    for (int l = 0; l <= last; ++l)
      if (cmb_spherical_bessel(l, x, j + l))
	return -1;
    return last;
  }
  int match = (int)fmin(x, last);
  j[0] = sin(x) / x;
  j[1] = (j[0] - cos(x)) / x;
  for (int l = 1; l < match; ++l)
    j[l + 1] = ((2. * l + 1.) / x) * j[l] - j[l - 1];
  if (match == last)
    return last;
  double next = 0., current = 1.;
  int start =
      last +
      (int)policy_constants.camb_numerical.bessel_recurrence_fixed_margin +
      (int)(policy_constants.camb_numerical
		.bessel_recurrence_ell_margin_factor *
	    cbrt(last + 1.));
  for (int l = start; l > match; --l) {
    if (l <= last)
      j[l] = current;
    double previous = ((2. * l + 1.) / x) * current - next;
    next = current;
    current = previous;
    if (current >
	policy_constants.camb_numerical.bessel_recurrence_rescale_limit) {
      current *=
	  policy_constants.camb_numerical.bessel_recurrence_rescale_factor;
      next *= policy_constants.camb_numerical.bessel_recurrence_rescale_factor;
      for (int m = l; m <= last; ++m)
	j[m] *=
	    policy_constants.camb_numerical.bessel_recurrence_rescale_factor;
    }
  }
  double scale = j[match] / current;
  for (int l = match + 1; l <= last; ++l)
    j[l] *= scale;
  return last;
}

/* Transpose the flat projection loops to reuse one radial sequence for
 * temperature, polarization and the lensing potential. Each time sample
 * carries half the length of each adjacent trapezoid. */
int camb_project_flat_band(const cmb_history_t *history, double k,
			   const scalar_temperature_terms_t *terms,
			   const double *polter, const double *weyl,
			   double scattering, int lmax, transfer_node_t *nodes,
			   camb_matter_amplitude_t *lens, size_t stride, int gr)
{
  const late_point_t *axis = history->background;
  size_t n = history->count;
  double today = axis[n - 1].eta;
  double stop = today - policy_constants.camb_numerical.projection_today_margin;
  double radial[ANGULAR_GRID_MAX_ELL + 2];
  struct {
    double t, e, phi;
  } sum[ANGULAR_GRID_MAX_ELL + 1] = {0};
  if (lens && !(scattering >= axis[0].eta && scattering < stop))
    return 1;
  int exact_max = lmax;
  if (lens && history->limber_phi_lmin &&
      history->limber_phi_lmin <= (unsigned)lmax)
    exact_max = (int)history->limber_phi_lmin - 1;
  for (size_t i = 0; i < n; ++i) {
    double eta = axis[i].eta;
    double left = i ? axis[i - 1].eta : eta;
    double right = i + 1 < n ? axis[i + 1].eta : eta;
    double distance = today - eta, x = k * distance;
    if (!isfinite(x) || eta < 0. || (i && eta <= left))
      return 1;
    double monopole = 0., dipole = 0., quad = 0., electric = 0.;
    if (nodes) {
      double weight = .5 * (right - left);
      double visibility = weight * history->thermo[i].visibility_mpc_inv;
      monopole = visibility * terms[i].monopole +
		 weight * history->thermo[i].transmission *
		     terms[i].integrated_potential;
      dipole = visibility * terms[i].dipole;
      quad = .5 * visibility * terms[i].quadrupole;
      electric = visibility * polter[i];
    } else if (!isfinite(weyl[i]))
      return 1;
    double phi = 0.;
    if (lens && eta > scattering && eta <= stop) {
      double width = fmin(right, stop) - fmax(left, scattering);
      phi = -width * weyl[i] * (eta - scattering) / (today - scattering) /
	    distance;
    }
    /* The lower lensing endpoint has zero geometric weight. Interpolate
     * the upper endpoint when the observer cut falls inside a cell. */
    if (lens && eta < stop && right > stop) {
      double w =
	  weyl[i] + (stop - eta) * (weyl[i + 1] - weyl[i]) / (right - eta);
      double factor = -(stop - fmax(eta, scattering)) * w *
		      (stop - scattering) / (today - scattering) /
		      (today - stop);
      int end = radial_sequence(k * (today - stop), lmax, radial);
      if (end < 0)
	return 1;
      for (int l = 2; l <= end; ++l)
	sum[l].phi += factor * radial[l];
    }
    if (monopole == 0. && dipole == 0. && quad == 0. && electric == 0. &&
	phi == 0.)
      continue;
    int last = radial_sequence(x, (nodes ? lmax : exact_max) + 1, radial);
    if (last < 0)
      return 1;
    if (!nodes) {
      for (int l = 2; l < last; ++l)
	sum[l].phi += phi * radial[l];
      continue;
    }
    double kernel = accepted_constants.cosmology.radial_quadrupole_limit;
    for (int l = 2; l < last; ++l) {
      double j = radial[l], next = radial[l + 1], dj, d2j;
      if (x < policy_constants.camb_numerical.bessel_series_transition) {
	if (cmb_bessel_derivatives(l, x, &j, &dj, &d2j))
	  return 1;
      } else {
	double ratio = l / x;
	dj = ratio * j - next;
	d2j = (ratio * ((l - 1.) / x) - 1.) * j + 2. * next / x;
      }
      if (x >= policy_constants.camb_numerical.bessel_small_argument_threshold)
	kernel = j / x / x;
      else if (l > 2)
	kernel *= x / (2. * l + 1.);
      sum[l].t += monopole * j - dipole * dj - quad * (j + 3. * d2j);
      sum[l].e += electric * kernel;
      sum[l].phi += phi * j;
    }
  }
  for (int l = 2; l <= lmax; ++l) {
    size_t index = (l - 2) * stride;
    if (nodes) {
      nodes[index].scalar_t = sum[l].t;
      nodes[index].scalar_e =
	  sum[l].e *
	  accepted_constants.cosmology.photon_polarization_normalization *
	  sqrt((l - 1.) * l * (l + 1.) * (l + 2.));
    }
    if (lens) {
      if (l > exact_max &&
	  cmb_lensing_transfer(l, k, history, scattering, weyl, n, &sum[l].phi))
	return 1;
      if (!isfinite(sum[l].phi))
	return 1;
      if (gr)
	lens[index].gr = sum[l].phi;
      else
	lens[index].lqc = sum[l].phi;
    }
  }
  return 0;
}
