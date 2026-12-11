#include <camb/camb_flat_projection.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>

/** Uniform increments of this monotone coordinate resolve oscillations
 * in x = k chi_star across the acoustic peaks. The bounded phase term
 * tends to x at small x and to the cap at large x. The log term keeps
 * both wings sampled without a change of slope at either transition.
 * @param log_k Natural logarithm of the wavenumber in inverse Mpc.
 * @param distance Distance to last scattering in Mpc.
 * @param cap High-frequency limit of the phase contribution.
 * @return Monotone sampling coordinate.
 */
static real_t acoustic_coordinate(real_t log_k, real_t distance, real_t cap) {
  real_t x = real_exp(log_k) * distance;
  real_t smaller = real_fmin(x, cap), ratio = smaller / real_fmax(x, cap);
  real_t p = CMB_PROJECTION_ACOUSTIC_TRANSITION_POWER;
  real_t phase = smaller / real_pow(1. + real_pow(ratio, p), REAL_C(1.) / p);
  return phase + CMB_PROJECTION_ACOUSTIC_LOG_WEIGHT * log_k;
}

int camb_acoustic_grid(real_t k_min, real_t k_max, size_t count, real_t distance, int lmax, real_t* k) {
  if (!k || count < 2 || count > ANGULAR_GRID_MAX_NODES || !(distance > 0.) || !real_isfinite(distance) ||
      !(k_min > 0. && k_min < k_max) || !real_isfinite(k_max) || lmax < 2 || lmax > ANGULAR_GRID_MAX_ELL)
    return 1;
  real_t cap = CMB_PROJECTION_LINEAR_END_FACTOR * lmax;
  real_t left = real_log(k_min), right = real_log(k_max);
  real_t low = acoustic_coordinate(left, distance, cap);
  real_t high = acoustic_coordinate(right, distance, cap);
  k[0] = k_min;
  for (size_t i = 1; i + 1 < count; ++i) {
    real_t target = low + (high - low) * ((real_t)i / (count - 1));
    /* Start from the same bracket at every resolution so that doubling
     * the number of intervals preserves the coarse grid bit for bit. */
    real_t lo = left, hi = right;
    for (unsigned j = 0; j < CMB_PROJECTION_ACOUSTIC_BISECTIONS; ++j) {
      real_t mid = .5 * (lo + hi);
      if (mid == lo || mid == hi) break;
      if (acoustic_coordinate(mid, distance, cap) < target)
        lo = mid;
      else
        hi = mid;
    }
    k[i] = real_exp(.5 * (lo + hi));
    if (!(k[i] > k[i - 1] && k[i] < k_max)) return 1;
  }
  k[count - 1] = k_max;
  return 0;
}

/** Compute all observable orders for one line-of-sight radius. Upward
 * recurrence is stable up to the turning point. Above it, match Miller's
 * downward solution to j_floor(x), which has no zero in this interval.
 * The tail beyond 16 turning widths plus 32 orders is negligible in
 * absolute transfer amplitude. Small arguments use the regular series.
 * @param x Wavenumber times radial distance.
 * @param maximum Highest requested order.
 * @param j Workspace for orders zero through @p maximum.
 * @return Largest evaluated order, or −1 on failure.
 */
static int radial_sequence(real_t x, int maximum, real_t* j) {
  int last = maximum;
  if (x < maximum)
    last =
        (int)real_fmin(maximum, x + CAMB_BESSEL_RECURRENCE_FIXED_MARGIN + CAMB_BESSEL_TAIL_WIDTHS * real_cbrt(x + 1.));
  if (x < CAMB_BESSEL_SERIES_TRANSITION) {
    for (int l = 0; l <= last; ++l)
      if (cmb_spherical_bessel(l, x, j + l)) return -1;
    return last;
  }
  int match = (int)real_fmin(x, last);
  real_t inverse_x = REAL_C(1.) / x;
  j[0] = real_sin(x) / x;
  j[1] = (j[0] - real_cos(x)) / x;
  for (int l = 1; l < match; ++l) j[l + 1] = equation_bessel_step_inverse(l, inverse_x, j[l], j[l - 1]);
  if (match == last) return last;
  real_t next = 0., current = 1.;
  int start = last + (int)CAMB_BESSEL_RECURRENCE_FIXED_MARGIN +
              (int)(CAMB_BESSEL_RECURRENCE_ELL_MARGIN_FACTOR * real_cbrt(last + REAL_C(1.)));
  for (int l = start; l > match; --l) {
    if (l <= last) j[l] = current;
    real_t previous = equation_bessel_step_inverse(l, inverse_x, current, next);
    next = current;
    current = previous;
    if (current > CAMB_BESSEL_RECURRENCE_RESCALE_LIMIT) {
      current *= CAMB_BESSEL_RECURRENCE_RESCALE_FACTOR;
      next *= CAMB_BESSEL_RECURRENCE_RESCALE_FACTOR;
      for (int m = l; m <= last; ++m) j[m] *= CAMB_BESSEL_RECURRENCE_RESCALE_FACTOR;
    }
  }
  real_t scale = j[match] / current;
  for (int l = match + 1; l <= last; ++l) j[l] *= scale;
  return last;
}

/** CAMB DoFlatIntegration limits the direct scalar integral to
 * k eta_0 < 3.6 max(850, ell) BessIntBoost. Temperature and E vanish
 * beyond that range. The potential there uses the Limber projection.
 * @param phase Mode wavenumber times conformal age.
 * @param boost Bessel integration accuracy boost.
 * @param lmax Largest requested multipole, inclusive.
 * @return First directly projected order, or lmax + 1 if none.
 */
static int first_direct_ell(real_t phase, real_t boost, int lmax) {
  if (boost <= 0.) return 2;
  real_t cutoff = phase / (CMB_PROJECTION_BESSEL_PHASE_PER_ELL * boost);
  if (cutoff < CMB_PROJECTION_BESSEL_PHASE_FLOOR_ELL) return 2;
  return cutoff >= lmax ? lmax + 1 : (int)cutoff + 1;
}

/** Temperature, E-mode and potential accumulator at one angular order. */
struct band_sum {
  real_t t, e, phi;
};

/** Transpose the flat projection loops to reuse one radial sequence for
 * temperature, polarization and the lensing potential. Each time sample
 * carries half the length of each adjacent trapezoid.
 * @param history Flat history and projection limits.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param terms Per-node temperature contributions.
 * @param polter Polarization source per history node.
 * @param weyl Weyl potential at each history node.
 * @param scattering Conformal time of last scattering in Mpc.
 * @param lmax Largest requested multipole, inclusive.
 * @param nodes Optional strided temperature and polarization output.
 * @param lens Optional strided potential transfers.
 * @param stride Number of output elements between orders.
 * @param gr Nonzero for the GR lens column, zero for LQC.
 * @param radial Bessel workspace indexed by order.
 * @param sum Transfer accumulators indexed by order.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int project_band(const cmb_history_t* history, real_t k, const scalar_temperature_terms_t* terms,
                        const real_t* polter, const real_t* weyl, real_t scattering, int lmax,
                        camb_mode_transfer_t* nodes, camb_matter_amplitude_t* lens, size_t stride, int gr,
                        real_t* radial, struct band_sum* sum) {
  const late_point_t* axis = history->background;
  size_t n = history->count;
  real_t today = axis[n - 1].eta;
  real_t stop = today - CAMB_PROJECTION_TODAY_MARGIN;
  if (lens && !(scattering >= axis[0].eta && scattering < stop)) return 1;
  int exact_max = lmax;
  if (lens && history->limber_phi_lmin && history->limber_phi_lmin <= (unsigned)lmax)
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
    if (!real_isfinite(x) || eta < 0. || (i && eta <= left)) return 1;
    int lower = first;
    if (boost > 0.) {
      /* Include the left endpoint of the cell containing the initial time. */
      real_t phase = k * (today - right);
      real_t minimum = phase / (CMB_PROJECTION_BESSEL_TIME_WINDOW * boost);
      if (minimum > direct_max) continue;
      if (minimum > lower) lower = (int)real_ceil(minimum);
    }
    real_t monopole = 0., dipole = 0., quad = 0., electric = 0.;
    if (nodes) {
      real_t weight = .5 * (right - left);
      real_t visibility = weight * history->thermo[i].visibility_mpc_inv;
      monopole =
          visibility * terms[i].monopole + weight * history->thermo[i].transmission * terms[i].integrated_potential;
      dipole = visibility * terms[i].dipole;
      quad = .5 * visibility * terms[i].quadrupole;
      electric = visibility * polter[i];
    } else if (!real_isfinite(weyl[i]))
      return 1;
    real_t phi = 0.;
    if (direct_lens && eta > scattering && eta <= stop) {
      real_t width = real_fmin(right, stop) - real_fmax(left, scattering);
      phi = .5 * width * equation_lensing_source(weyl[i], eta - scattering, today - scattering, distance);
    }
    /* The lower lensing endpoint has zero geometric weight. Interpolate
     * the upper endpoint when the observer cut falls inside a cell. */
    if (direct_lens && eta < stop && right > stop) {
      real_t w = weyl[i] + (stop - eta) * (weyl[i + 1] - weyl[i]) / (right - eta);
      real_t factor = .5 * (stop - real_fmax(eta, scattering)) *
                      equation_lensing_source(w, stop - scattering, today - scattering, today - stop);
      int end = radial_sequence(k * (today - stop), exact_max, radial);
      if (end < 0) return 1;
      for (int l = lower; l <= end; ++l) sum[l].phi += factor * radial[l];
    }
    if (monopole == 0. && dipole == 0. && quad == 0. && electric == 0. && phi == 0.) continue;
    int last = radial_sequence(x, direct_max + 1, radial);
    if (last < 0) return 1;
    if (!nodes) {
      for (int l = lower; l < last; ++l) sum[l].phi += phi * radial[l];
      continue;
    }
    if (x >= CAMB_BESSEL_SERIES_TRANSITION) {
      real_t inverse_x = REAL_C(1.) / x;
      real_t polarization = electric * inverse_x * inverse_x;
      equation_temperature_weights_t weights = equation_temperature_weights(monopole, dipole, quad, inverse_x);
      for (int l = lower; l < last; ++l) {
        real_t j = radial[l];
        sum[l].t += equation_temperature_radial(weights, l, j, radial[l + 1]);
        sum[l].e += polarization * j;
        sum[l].phi += phi * j;
      }
      continue;
    }
    /* Regular series for the derivatives and j_l/x^2 at the observer. */
    real_t kernel = CAMB_PHOTON_RADIAL_QUADRUPOLE_LIMIT;
    if (x < CAMB_BESSEL_SMALL_ARGUMENT_THRESHOLD)
      for (int l = 3; l < lower && l < last; ++l) kernel *= x / (REAL_C(2.) * l + REAL_C(1.));
    for (int l = lower; l < last; ++l) {
      real_t j, dj, d2j;
      if (cmb_bessel_derivatives(l, x, &j, &dj, &d2j)) return 1;
      if (x >= CAMB_BESSEL_SMALL_ARGUMENT_THRESHOLD)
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
      if (!real_isfinite(sum[l].t) || !real_isfinite(sum[l].e)) return 1;
      nodes[index].t = sum[l].t;
      nodes[index].e = sum[l].e * CAMB_PHOTON_POLARIZATION_NORMALIZATION * equation_spin_two_norm(l);
    }
    if (lens) {
      if ((l < first || l > exact_max) && cmb_lensing_transfer(l, k, &limber_history, scattering, weyl, n, &sum[l].phi))
        return 1;
      if (!real_isfinite(sum[l].phi)) return 1;
      if (gr)
        lens[index].gr = sum[l].phi;
      else
        lens[index].lqc = sum[l].phi;
    }
  }
  return 0;
}

int camb_project_flat_band(const cmb_history_t* history, real_t k, const scalar_temperature_terms_t* terms,
                           const real_t* polter, const real_t* weyl, real_t scattering, int lmax,
                           camb_mode_transfer_t* nodes, camb_matter_amplitude_t* lens, size_t stride, int gr) {
  if (!history || history->count < 2 || !history->background || !(k > 0.) || !real_isfinite(k) || lmax < 2 ||
      lmax > ANGULAR_GRID_MAX_ELL || (!nodes && !lens) || (nodes && (!terms || !polter || !history->thermo)) ||
      (lens && !weyl) || !stride || (nodes && stride > SIZE_MAX / sizeof *nodes / (size_t)(lmax - 1)) ||
      (lens && stride > SIZE_MAX / sizeof *lens / (size_t)(lmax - 1)))
    return 1;
  /* The derivative uses the next radial order. Size both buffers for the
   * requested band and keep them off each worker's stack. */
  real_t* radial = malloc(((size_t)lmax + 2) * sizeof *radial);
  struct band_sum* sum = calloc((size_t)lmax + 1, sizeof *sum);
  int rc = 1;
  if (radial && sum)
    rc = project_band(history, k, terms, polter, weyl, scattering, lmax, nodes, lens, stride, gr, radial, sum);
  free(sum);
  free(radial);
  return rc;
}
