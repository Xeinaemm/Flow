#include <camb/camb_flat_projection.h>
#include <equations.h>
#include <flow_real.h>

/* Uniform increments of this monotone coordinate resolve oscillations
 * in x = k chi_star across the acoustic peaks. The bounded phase term
 * tends to x at small x and to the cap at large x. The log term keeps
 * both wings sampled without a change of slope at either transition. */
static real_t acoustic_coordinate(real_t log_k, real_t distance, real_t cap)
{
  const cmb_projection_policy_t *grid = &policy_constants.cmb_projection;
  real_t x = real_exp(log_k) * distance;
  real_t smaller = real_fmin(x, cap), ratio = smaller / real_fmax(x, cap);
  real_t p = grid->acoustic_transition_power;
  real_t phase = smaller / real_pow(1. + real_pow(ratio, p), REAL_C(1.) / p);
  return phase + grid->acoustic_log_weight * log_k;
}

int camb_acoustic_grid(real_t k_min, real_t k_max, size_t count,
		       real_t distance, int lmax, real_t *k)
{
  if (!k || count < 2 || count > ANGULAR_GRID_MAX_NODES || !(distance > 0.) ||
      !real_isfinite(distance) || !(k_min > 0. && k_min < k_max) ||
      !real_isfinite(k_max) || lmax < 2 || lmax > ANGULAR_GRID_MAX_ELL)
    return 1;
  real_t cap = policy_constants.cmb_projection.linear_end_factor * lmax;
  real_t left = real_log(k_min), right = real_log(k_max);
  real_t low = acoustic_coordinate(left, distance, cap);
  real_t high = acoustic_coordinate(right, distance, cap);
  k[0] = k_min;
  for (size_t i = 1; i + 1 < count; ++i) {
    real_t target = low + (high - low) * ((real_t)i / (count - 1));
    /* Start from the same bracket at every resolution so that doubling
     * the number of intervals preserves the coarse grid bit for bit. */
    real_t lo = left, hi = right;
    for (unsigned j = 0;
	 j < policy_constants.cmb_projection.acoustic_bisections; ++j) {
      real_t mid = .5 * (lo + hi);
      if (mid == lo || mid == hi)
	break;
      if (acoustic_coordinate(mid, distance, cap) < target)
	lo = mid;
      else
	hi = mid;
    }
    k[i] = real_exp(.5 * (lo + hi));
    if (!(k[i] > k[i - 1] && k[i] < k_max))
      return 1;
  }
  k[count - 1] = k_max;
  return 0;
}

/* Compute all observable orders for one line-of-sight radius. Upward
 * recurrence is stable up to the turning point. Above it, match Miller's
 * downward solution to j_floor(x), which has no zero in this interval.
 * The tail beyond 16 turning widths plus 32 orders is negligible in
 * absolute transfer amplitude. Small arguments use the regular series. */
static int radial_sequence(real_t x, int maximum, real_t *j)
{
  int last = maximum;
  if (x < maximum)
    last = (int)real_fmin(
	maximum,
	x + policy_constants.camb_numerical.bessel_recurrence_fixed_margin +
	    policy_constants.camb_numerical.bessel_tail_widths *
		real_cbrt(x + 1.));
  if (x < policy_constants.camb_numerical.bessel_series_transition) {
    for (int l = 0; l <= last; ++l)
      if (cmb_spherical_bessel(l, x, j + l))
	return -1;
    return last;
  }
  int match = (int)real_fmin(x, last);
  j[0] = real_sin(x) / x;
  j[1] = (j[0] - real_cos(x)) / x;
  for (int l = 1; l < match; ++l)
    j[l + 1] = equation_bessel_step(l, x, j[l], j[l - 1]);
  if (match == last)
    return last;
  real_t next = 0., current = 1.;
  int start =
      last +
      (int)policy_constants.camb_numerical.bessel_recurrence_fixed_margin +
      (int)(policy_constants.camb_numerical
		.bessel_recurrence_ell_margin_factor *
	    real_cbrt(last + REAL_C(1.)));
  for (int l = start; l > match; --l) {
    if (l <= last)
      j[l] = current;
    real_t previous = equation_bessel_step(l, x, current, next);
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
  real_t scale = j[match] / current;
  for (int l = match + 1; l <= last; ++l)
    j[l] *= scale;
  return last;
}

/* CAMB 1.6.6 DoFlatIntegration limits the direct scalar integral to
 * k eta_0 < 3.6 max(850, ell) BessIntBoost. Temperature and E vanish
 * beyond that range. The potential there uses the Limber projection. */
static int first_direct_ell(real_t phase, real_t boost, int lmax)
{
  const cmb_projection_policy_t *grid = &policy_constants.cmb_projection;
  if (boost <= 0.)
    return 2;
  real_t cutoff = phase / (grid->bessel_phase_per_ell * boost);
  if (cutoff < grid->bessel_phase_floor_ell)
    return 2;
  return cutoff >= lmax ? lmax + 1 : (int)cutoff + 1;
}

/* Transpose the flat projection loops to reuse one radial sequence for
 * temperature, polarization and the lensing potential. Each time sample
 * carries half the length of each adjacent trapezoid. */
int camb_project_flat_band(const cmb_history_t *history, real_t k,
			   const scalar_temperature_terms_t *terms,
			   const real_t *polter, const real_t *weyl,
			   real_t scattering, int lmax,
			   camb_mode_transfer_t *nodes,
			   camb_matter_amplitude_t *lens, size_t stride, int gr)
{
  const late_point_t *axis = history->background;
  size_t n = history->count;
  real_t today = axis[n - 1].eta;
  real_t stop = today - policy_constants.camb_numerical.projection_today_margin;
  real_t radial[ANGULAR_GRID_MAX_ELL + 2];
  struct {
    real_t t, e, phi;
  } sum[ANGULAR_GRID_MAX_ELL + 1] = {0};
  if (lens && !(scattering >= axis[0].eta && scattering < stop))
    return 1;
  int exact_max = lmax;
  if (lens && history->limber_phi_lmin &&
      history->limber_phi_lmin <= (unsigned)lmax)
    exact_max = (int)history->limber_phi_lmin - 1;
  real_t boost = history->bessel_integral_boost;
  int first = first_direct_ell(k * today, boost, lmax);
  int direct_max = nodes ? lmax : exact_max;
  int direct_lens = lens && first <= exact_max;
  for (size_t i = 0; first <= direct_max && i < n; ++i) {
    real_t eta = axis[i].eta;
    real_t left = i ? axis[i - 1].eta : eta;
    real_t right = i + 1 < n ? axis[i + 1].eta : eta;
    real_t distance = today - eta, x = k * distance;
    if (!real_isfinite(x) || eta < 0. || (i && eta <= left))
      return 1;
    int lower = first;
    if (boost > 0.) {
      /* Include the left endpoint of the cell containing the initial time. */
      real_t phase = k * (today - right);
      real_t minimum =
	  phase / (policy_constants.cmb_projection.bessel_time_window * boost);
      if (minimum > direct_max)
	continue;
      if (minimum > lower)
	lower = (int)real_ceil(minimum);
    }
    real_t monopole = 0., dipole = 0., quad = 0., electric = 0.;
    if (nodes) {
      real_t weight = .5 * (right - left);
      real_t visibility = weight * history->thermo[i].visibility_mpc_inv;
      monopole = visibility * terms[i].monopole +
		 weight * history->thermo[i].transmission *
		     terms[i].integrated_potential;
      dipole = visibility * terms[i].dipole;
      quad = .5 * visibility * terms[i].quadrupole;
      electric = visibility * polter[i];
    } else if (!real_isfinite(weyl[i]))
      return 1;
    real_t phi = 0.;
    if (direct_lens && eta > scattering && eta <= stop) {
      real_t width = real_fmin(right, stop) - real_fmax(left, scattering);
      phi = .5 * width *
	    equation_lensing_source(weyl[i], eta - scattering,
				    today - scattering, distance);
    }
    /* The lower lensing endpoint has zero geometric weight. Interpolate
     * the upper endpoint when the observer cut falls inside a cell. */
    if (direct_lens && eta < stop && right > stop) {
      real_t w =
	  weyl[i] + (stop - eta) * (weyl[i + 1] - weyl[i]) / (right - eta);
      real_t factor = .5 * (stop - real_fmax(eta, scattering)) *
		      equation_lensing_source(w, stop - scattering,
					      today - scattering, today - stop);
      int end = radial_sequence(k * (today - stop), exact_max, radial);
      if (end < 0)
	return 1;
      for (int l = lower; l <= end; ++l)
	sum[l].phi += factor * radial[l];
    }
    if (monopole == 0. && dipole == 0. && quad == 0. && electric == 0. &&
	phi == 0.)
      continue;
    int last = radial_sequence(x, direct_max + 1, radial);
    if (last < 0)
      return 1;
    if (!nodes) {
      for (int l = lower; l < last; ++l)
	sum[l].phi += phi * radial[l];
      continue;
    }
    real_t kernel = accepted_constants.cosmology.radial_quadrupole_limit;
    if (x < policy_constants.camb_numerical.bessel_small_argument_threshold)
      for (int l = 3; l < lower && l < last; ++l)
	kernel *= x / (REAL_C(2.) * l + REAL_C(1.));
    for (int l = lower; l < last; ++l) {
      real_t j = radial[l], next = radial[l + 1], dj, d2j;
      if (x < policy_constants.camb_numerical.bessel_series_transition) {
	if (cmb_bessel_derivatives(l, x, &j, &dj, &d2j))
	  return 1;
      } else {
	equation_bessel_derivatives(l, x, j, next, &dj, &d2j);
      }
      if (x >= policy_constants.camb_numerical.bessel_small_argument_threshold)
	kernel = j / x / x;
      else if (l > 2)
	kernel *= x / (REAL_C(2.) * l + REAL_C(1.));
      sum[l].t += monopole * j - dipole * dj - quad * (j + 3. * d2j);
      sum[l].e += electric * kernel;
      sum[l].phi += phi * j;
    }
  }
  cmb_history_t limber_history = *history;
  limber_history.limber_phi_lmin = 2;
  for (int l = 2; l <= lmax; ++l) {
    size_t index = (l - 2) * stride;
    if (nodes) {
      nodes[index].t = sum[l].t;
      nodes[index].e =
	  sum[l].e *
	  accepted_constants.cosmology.photon_polarization_normalization *
	  equation_spin_two_norm(l);
    }
    if (lens) {
      if ((l < first || l > exact_max) &&
	  cmb_lensing_transfer(l, k, &limber_history, scattering, weyl, n,
			       &sum[l].phi))
	return 1;
      if (!real_isfinite(sum[l].phi))
	return 1;
      if (gr)
	lens[index].gr = sum[l].phi;
      else
	lens[index].lqc = sum[l].phi;
    }
  }
  return 0;
}
