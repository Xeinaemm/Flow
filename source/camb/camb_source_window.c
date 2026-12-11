/* Gaussian and splined selections from CAMB SourceWindows.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_bias_grid.h>
#include <camb/camb_source_window.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>

/** Owned redshift selection spline and optional redshift or scale-dependent tracer bias. */
struct CambSplinedWindow {
  size_t count, k_count;
  real_t* bias_grid;
  real_t constant_bias;
  size_t peak;
  int tabulated_bias;
  real_t data[]; /* z, W, W'', and optionally bias and bias'' */
};

CambSplinedWindow* camb_splined_window_create(const real_t* z, const real_t* selection, const real_t* bias_z,
                                              size_t count, real_t constant_bias) {
  const size_t columns = bias_z ? 5 : 3;
  if (!z || !selection || count < 2 || !real_isfinite(constant_bias) ||
      count > (SIZE_MAX - sizeof(CambSplinedWindow)) / columns / sizeof(real_t))
    return NULL;
  CambSplinedWindow* window = calloc(1, sizeof *window + columns * count * sizeof(real_t));
  if (!window) return NULL;
  window->count = count;
  window->constant_bias = constant_bias;
  window->tabulated_bias = bias_z != NULL;
  real_t *x = window->data, *w = x + count, *bias = w + 2 * count;
  real_t peak = 0.;
  for (size_t i = 0; i < count; ++i) {
    if (!real_isfinite(z[i]) || z[i] < 0. || (i && z[i] <= z[i - 1]) || !real_isfinite(selection[i]) ||
        selection[i] < 0. || (bias_z && !real_isfinite(bias_z[i])))
      goto invalid;
    x[i] = z[i];
    w[i] = selection[i];
    if (w[i] > peak) {
      peak = w[i];
      window->peak = i;
    }
    if (bias_z) bias[i] = bias_z[i];
  }
  if (!(peak > 0.) || camb_natural_spline(x, w, count, w + count) ||
      (bias_z && camb_natural_spline(x, bias, count, bias + count)))
    goto invalid;
  return window;
invalid:
  free(window);
  return NULL;
}

/** Measure the shortest edge with a rise of at least half the peak.
 * The queue stores increasing densities. A nearer, lower sample dominates
 * any higher one behind it. Each index enters and leaves at most once.
 * @param window Borrowed table with a positive maximum.
 * @param reverse Nonzero to scan towards lower redshift.
 * @param queue Scratch storage for one index per table row.
 * @param width Current upper bound on the width in redshift.
 * @return Width reduced by any steeper edge, following TSplinedSourceWindow_GetScales.
 */
static real_t edge_width(const CambSplinedWindow* window, int reverse, size_t* queue, real_t width) {
  const size_t n = window->count;
  const real_t *z = window->data, *w = z + n;
  const real_t half_peak = w[window->peak] / 2.;
  const real_t tail_limit = w[window->peak] * CAMB_SAMPLE_C(.45), edge_fraction = CAMB_SAMPLE_C(.85);
  size_t first = 0, end = 0;
  for (size_t step = 0; step < n; ++step) {
    size_t i = reverse ? n - 1 - step : step;
    while (first < end && w[i] >= w[queue[first]] + half_peak) {
      real_t span = real_fabs(z[i] - z[queue[first++]]);
      width = real_fmin(width, span / edge_fraction);
    }
    if (w[i] < tail_limit) {
      while (end > first && w[queue[end - 1]] >= w[i]) --end;
      queue[end++] = i;
    }
  }
  return width;
}

int camb_splined_window_scales(const CambSplinedWindow* window, camb_window_scales_t* scales) {
  if (!window || !scales) return 1;
  const size_t n = window->count;
  const real_t *z = window->data, *w = z + n;
  const real_t peak = w[window->peak], peak_limit = peak / 15., half_peak = peak / 2.;
  const real_t peak_widths = 3.;
  size_t first = 0, last = n - 1;
  while (w[first] <= peak_limit) ++first;
  while (w[last] <= peak_limit) --last;
  /* A single peak node falls back to the low end of the entire table. */
  real_t low = first < last ? z[first] : z[0], high = z[last];
  real_t width = (high - low) / peak_widths, rising = 0.;
  for (size_t i = 0; i < n; ++i) {
    if (w[i] > half_peak && !rising)
      rising = z[i];
    else if (w[i] < half_peak && rising) {
      width = real_fmin(width, z[i] - rising);
      rising = 0.;
    }
  }
  size_t* queue = malloc(n * sizeof *queue);
  if (!queue) return 1;
  width = edge_width(window, 0, queue, width);
  width = edge_width(window, 1, queue, width);
  free(queue);
  if (!(width > 0. && z[window->peak] > 0.)) return 1;
  *scales =
      (camb_window_scales_t){.redshift = z[window->peak], .sigma = width, .high = high, .low = low, .amplitude = peak};
  return 0;
}

void camb_splined_window_free(CambSplinedWindow* window) {
  if (window) free(window->bias_grid);
  free(window);
}

CambSplinedWindow* camb_splined_window_create_bias_grid(const real_t* z, const real_t* selection, size_t z_count,
                                                        const real_t* k, size_t k_count, const real_t* bias_zk) {
  if (!k || !bias_zk || z_count < 2 || k_count < 2 || k_count > SIZE_MAX / sizeof(real_t) ||
      z_count > (SIZE_MAX / sizeof(real_t) / k_count - 1) / 4)
    return NULL;
  for (size_t j = 0; j < k_count; ++j)
    if (!real_isfinite(k[j]) || k[j] <= 0. || (j && k[j] <= k[j - 1])) return NULL;
  size_t cells = z_count * k_count;
  for (size_t i = 0; i < cells; ++i)
    if (!real_isfinite(bias_zk[i])) return NULL;
  CambSplinedWindow* window = camb_splined_window_create(z, selection, NULL, z_count, 0.);
  if (!window) return NULL;
  window->bias_grid = malloc((k_count + 4 * cells) * sizeof(real_t));
  if (window->bias_grid) {
    real_t* grid = window->bias_grid + k_count;
    for (size_t j = 0; j < k_count; ++j) window->bias_grid[j] = k[j];
    for (size_t i = 0; i < cells; ++i) grid[i] = bias_zk[i];
    if (!camb_bias_grid_derivatives(window->data, z_count, k, k_count, grid, grid + cells)) {
      window->k_count = k_count;
      return window;
    }
  }
  camb_splined_window_free(window);
  return NULL;
}

int camb_splined_window_bias(const CambSplinedWindow* window, real_t z, real_t k, real_t* bias) {
  if (!window || !bias || !real_isfinite(k) || k <= 0. || !real_isfinite(z) || z < 0.) return 1;
  if (!window->bias_grid) {
    real_t selection;
    return camb_splined_window_z(window, z, &selection, bias);
  }
  real_t value = 0.;
  size_t nz = window->count, nk = window->k_count;
  if (z >= window->data[0] && z <= window->data[nz - 1]) {
    const real_t* grid = window->bias_grid + nk;
    value = camb_bias_grid_value(window->data, nz, window->bias_grid, nk, grid, grid + nz * nk, z, k);
  }
  if (!real_isfinite(value)) return 1;
  *bias = value;
  return 0;
}

int camb_splined_window_z(const CambSplinedWindow* window, real_t z, real_t* selection, real_t* bias) {
  if (!window || !selection || !real_isfinite(z) || z < 0. || (bias && window->bias_grid)) return 1;
  size_t count = window->count;
  const real_t *x = window->data, *w = x + count, *b = w + 2 * count;
  real_t value = 0., tracer_bias = window->tabulated_bias ? 0. : window->constant_bias;
  if (z >= x[0] && z <= x[count - 1]) {
    value = camb_spline_value(x, w, w + count, count, z);
    if (window->tabulated_bias && bias) tracer_bias = camb_spline_value(x, b, b + count, count, z);
  }
  if (!real_isfinite(value) || !real_isfinite(tracer_bias)) return 1;
  *selection = value;
  if (bias) *bias = tracer_bias;
  return 0;
}

int camb_splined_window_a(const CambSplinedWindow* window, real_t a, real_t* selection, real_t* bias) {
  real_t value;
  if (!(a > 0. && a <= 1.) || !selection || camb_splined_window_z(window, equation_redshift(a), &value, bias)) return 1;
  value = (value / a) / a;
  if (!real_isfinite(value)) return 1;
  *selection = value;
  return 0;
}

/** Evaluate a Gaussian at a displacement from its center.
 * @param window Gaussian width and normalization.
 * @param displacement Offset in the same units as the width.
 * @param out Normalized density at this offset.
 * @return Zero on success and nonzero on failure.
 */
static int gaussian(const camb_gaussian_window_t* window, real_t displacement, real_t* out) {
  real_t offset = displacement / window->sigma;
  real_t value = (real_exp(-.5 * offset * offset) / MATH_SQRT_TWO_PI) / window->sigma;

  if (!real_isfinite(value)) return 1;
  *out = value;
  return 0;
}

/** Check the parameters shared by both window coordinates.
 * @param window Gaussian center, width and tracer settings.
 * @return Nonzero when valid, zero otherwise.
 */
static int valid_window(const camb_gaussian_window_t* window) {
  return window && real_isfinite(window->redshift) && window->redshift >= 0. && real_isfinite(window->sigma) &&
         window->sigma > 0.;
}

int camb_gaussian_window_z(const camb_gaussian_window_t* window, real_t z, real_t* out) {
  if (!valid_window(window) || !real_isfinite(z) || z < 0. || !out) return 1;
  return gaussian(window, z - window->redshift, out);
}

int camb_gaussian_window_a(const camb_gaussian_window_t* window, real_t a, int line_21cm, real_t* out) {
  real_t value;

  if (!valid_window(window) || !(a > 0. && a <= 1.) || !out) return 1;
  if (line_21cm) {
    if (gaussian(window, a - equation_scale_factor(window->redshift), &value)) return 1;
    value *= a;
  } else {
    if (gaussian(window, equation_redshift(a) - window->redshift, &value)) return 1;
    value = (value / a) / a;
  }
  if (!real_isfinite(value)) return 1;
  *out = value;
  return 0;
}

/** Check that exactly one supported representation supplies the window.
 * @param window Gaussian or splined source selection.
 * @return Nonzero when valid, zero otherwise.
 */
static int valid_source_window(camb_source_window_t window) {
  return window.splined ? !window.gaussian : valid_window(window.gaussian);
}

/** Sample a Gaussian or tabulated selection and optional scale-dependent bias.
 * @param window Gaussian or splined source selection.
 * @param a Scale factor normalized to one today.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param selection Density per unit scale factor.
 * @param bias Optional tracer bias at the same coordinates.
 * @return Zero on success and nonzero on failure.
 */
static int source_window_a(camb_source_window_t window, real_t a, real_t k, real_t* selection, real_t* bias) {
  if (window.splined) {
    if (camb_splined_window_a(window.splined, a, selection, NULL)) return 1;
    return bias ? camb_splined_window_bias(window.splined, equation_redshift(a), k, bias) : 0;
  }
  if (bias) {
    if (!real_isfinite(window.gaussian->bias)) return 1;
    *bias = window.gaussian->bias;
  }
  return camb_gaussian_window_a(window.gaussian, a, 0, selection);
}

/** Integrate the density and selected local and integrated number count terms.
 * @param window Gaussian or splined source selection.
 * @param history Sampled expansion and thermal history.
 * @param samples Scalar perturbations at the history nodes.
 * @param comoving_density_rate Optional comoving density evolution rate in inverse Mpc per history node.
 * @param ell Angular multipole.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param source_terms Selected CAMB number count contributions.
 * @param count_slope Logarithmic count slope per magnitude.
 * @param out Count transfer before the separate magnification correction.
 * @return Zero on success and nonzero on failure.
 */
static int project_count_density(camb_source_window_t window, const cmb_history_t* history,
                                 const camb_scalar_sample_t* samples, const real_t* comoving_density_rate, unsigned ell,
                                 real_t k, unsigned source_terms, real_t count_slope, real_t* out) {
  real_t today, previous = 0., integral = 0.;
  real_t delay_kernel = 0., previous_delay_weight = 0.;
  real_t isw_kernel = 0., previous_isw_weight = 0., previous_isw_radial = 0.;
  real_t previous_potential_radial = 0.;

  if (!valid_source_window(window) || !history || !history->background || history->count < 2 || !samples || !out ||
      !real_isfinite(k) || k <= 0. || ell > ANGULAR_GRID_MAX_ELL)
    return 1;
  today = history->background[history->count - 1].eta;
  for (size_t i = 0; i < history->count; ++i) {
    const late_point_t* point = history->background + i;
    real_t window_a, bias, radial, value;
    real_t chi = today - point->eta;
    real_t argument = k * chi;
    real_t rate = comoving_density_rate ? comoving_density_rate[i] : 0.;

    if (!real_isfinite(point->eta) || point->eta < 0. || point->eta > today || (i && point->eta <= point[-1].eta) ||
        !(point->conformal_hubble > 0.) || source_window_a(window, point->a, k, &window_a, &bias))
      return 1;
    real_t velocity = 0., first = 0.;
    if (source_terms & (CAMB_COUNT_REDSHIFT_DISTORTION | CAMB_COUNT_RADIAL_VELOCITY | CAMB_COUNT_DOPPLER)) {
      real_t second;
      if (cmb_bessel_derivatives(ell, argument, &radial, &first, &second))
        return 1; /* Move the conformal-time derivatives onto the Bessel *
                     kernel. */
      real_t weighted_shear = point->a * window_a * samples[i].metric.shear;
      if (source_terms & CAMB_COUNT_REDSHIFT_DISTORTION) velocity = k * weighted_shear * second;
      if ((source_terms & CAMB_COUNT_RADIAL_VELOCITY) && !(source_terms & CAMB_COUNT_DOPPLER) &&
          chi > CAMB_SOURCE_MINIMUM_DISTANCE)
        velocity += equation_count_volume(count_slope) * weighted_shear * first / chi;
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
          (bias * samples[i].matter.cdm_contrast + (rate - 3. * point->conformal_hubble) * samples[i].metric.shear / k);
    if (source_terms & CAMB_COUNT_TIME_DELAY) { /* CAMB's WinV accumulates a' W(a) / chi up to
                                                   the lens * time. */
      real_t weight = 0.;
      if (chi > CAMB_SOURCE_MINIMUM_DISTANCE) weight = point->a * point->conformal_hubble * window_a / chi;
      if (i) delay_kernel += .5 * (point->eta - point[-1].eta) * (previous_delay_weight + weight);
      previous_delay_weight = weight;
      value += 2. * equation_count_volume(count_slope) * delay_kernel * samples[i].weyl * radial;
    }
    if (source_terms &
        (CAMB_COUNT_ISW | CAMB_COUNT_POTENTIAL | CAMB_COUNT_DOPPLER)) { /* CAMB uses this local weight for both WinF and
                                                                           the * potential. */
      const late_point_t* left = i ? point - 1 : point;
      const late_point_t* right = i + 1 < history->count ? point + 1 : point;
      real_t h = point->conformal_hubble;
      real_t h_dot = (right->conformal_hubble - left->conformal_hubble) / (right->eta - left->eta);
      real_t selection = point->a * h * window_a;
      real_t weight = selection * (5. * count_slope + h_dot / (h * h) - rate / h);
      if (chi > CAMB_SOURCE_MINIMUM_DISTANCE)
        weight += selection * equation_count_volume(count_slope) / (h * chi); /* The full Doppler weight already
                                                                      includes geometric * radial velocity. */
      if (source_terms & CAMB_COUNT_DOPPLER) value += weight * samples[i].metric.shear * first;
      if (source_terms & CAMB_COUNT_ISW) {
        if (i) isw_kernel += .5 * (point->eta - point[-1].eta) * (previous_isw_weight + weight);
        real_t isw_radial = isw_kernel * radial;
        if (!real_isfinite(weight) || !real_isfinite(isw_radial)) return 1;
        if (i) integral += (isw_radial + previous_isw_radial) * (samples[i].weyl - samples[i - 1].weyl);
        previous_isw_weight = weight;
        previous_isw_radial = isw_radial;
      }
      if (source_terms & CAMB_COUNT_POTENTIAL) { /* CAMB approximates the two metric potentials
                                                  * by Weyl. */
        value += ((5. * count_slope - 1.) * selection + weight) * samples[i].weyl * radial;
        real_t potential_radial = selection * radial / h;
        if (i)
          integral += .5 * (potential_radial + previous_potential_radial) * (samples[i].weyl - samples[i - 1].weyl);
        previous_potential_radial = potential_radial;
      }
    }
    if (!real_isfinite(value)) return 1;
    if (i) integral += .5 * (point->eta - point[-1].eta) * (previous + value);
    previous = value;
  }
  if (!real_isfinite(integral)) return 1;
  *out = integral;
  return 0;
}

int camb_gaussian_counts_density(const camb_gaussian_window_t* window, const cmb_history_t* history,
                                 const camb_scalar_sample_t* samples, const real_t* comoving_density_rate, unsigned ell,
                                 real_t k, real_t* out) {
  return project_count_density((camb_source_window_t){.gaussian = window}, history, samples, comoving_density_rate, ell,
                               k, 0, 0., out);
}

/** Combine the number count projection with any requested magnification.
 * @param window Gaussian or splined source selection.
 * @param history Sampled expansion and thermal history.
 * @param samples Scalar perturbations at the history nodes.
 * @param comoving_density_rate Optional comoving density evolution rate in inverse Mpc per history node.
 * @param source_terms Selected CAMB number count contributions.
 * @param magnification_kernel Lensing kernel of the count window when magnification is enabled.
 * @param count_slope Logarithmic count slope per magnitude.
 * @param ell Angular multipole.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param out Total number count transfer.
 * @return Zero on success and nonzero on failure.
 */
static int counts_transfer(camb_source_window_t window, const cmb_history_t* history,
                           const camb_scalar_sample_t* samples, const real_t* comoving_density_rate,
                           unsigned source_terms, const real_t* magnification_kernel, real_t count_slope, unsigned ell,
                           real_t k, real_t* out) {
  real_t counts;
  if (!out ||
      (source_terms & ~(CAMB_COUNT_REDSHIFT_DISTORTION | CAMB_COUNT_RADIAL_VELOCITY | CAMB_COUNT_TIME_DELAY |
                        CAMB_COUNT_ISW | CAMB_COUNT_POTENTIAL | CAMB_COUNT_DOPPLER | CAMB_COUNT_OMIT_DENSITY)) ||
      ((source_terms & (CAMB_COUNT_RADIAL_VELOCITY | CAMB_COUNT_TIME_DELAY | CAMB_COUNT_ISW | CAMB_COUNT_POTENTIAL |
                        CAMB_COUNT_DOPPLER)) &&
       !real_isfinite(count_slope)) ||
      project_count_density(window, history, samples, comoving_density_rate, ell, k, source_terms, count_slope,
                            &counts))
    return 1;
  if (magnification_kernel) {
    real_t potential;
    if (!real_isfinite(count_slope) ||
        camb_window_lensing_transfer(history, magnification_kernel, samples, ell, k, &potential))
      return 1;
    counts += (2.5 * count_slope - 1.) * equation_ell_factor(ell) * potential;
  }
  if (!real_isfinite(counts)) return 1;
  *out = counts;
  return 0;
}

int camb_gaussian_counts_transfer(const camb_gaussian_window_t* window, const cmb_history_t* history,
                                  const camb_scalar_sample_t* samples, const real_t* comoving_density_rate,
                                  unsigned source_terms, const real_t* magnification_kernel, real_t count_slope,
                                  unsigned ell, real_t k, real_t* out) {
  return counts_transfer((camb_source_window_t){.gaussian = window}, history, samples, comoving_density_rate,
                         source_terms, magnification_kernel, count_slope, ell, k, out);
}

/** Integrate a normalized source distribution from the far side of the light cone.
 * @param window Gaussian or splined source selection.
 * @param history Sampled expansion and thermal history.
 * @param kernel Caller-owned kernel in inverse Mpc at each history node.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int source_lensing_kernel(camb_source_window_t window, const cmb_history_t* history, real_t* kernel) {
  real_t today, norm = 0., inverse_moment = 0., previous = 0.;
  real_t previous_distance = 0.;

  if (!valid_source_window(window) || !history || !history->background || history->count < 2 || !kernel) return 1;
  today = history->background[history->count - 1].eta;
  for (size_t i = 0; i < history->count; ++i) {
    const late_point_t* point = history->background + i;
    real_t distance = today - point->eta, selection, weight;

    if (!real_isfinite(distance) || point->eta < 0. || (i && point->eta <= point[-1].eta) ||
        !(point->conformal_hubble > 0.) || source_window_a(window, point->a, 0., &selection, NULL))
      return 1;
    kernel[i] = 0.;
    if (distance <= CAMB_SOURCE_LENSING_MIN_DISTANCE) continue;
    weight = point->a > CAMB_SOURCE_LENSING_EARLIEST_A ? point->a * point->conformal_hubble * selection : 0.;
    if (i) {
      real_t step = .5 * (previous_distance - distance);
      norm += step * (previous + weight);
      inverse_moment += step * (previous / previous_distance + weight / distance);
    }
    kernel[i] = real_fmax(0., norm / distance - inverse_moment);
    previous = weight;
    previous_distance = distance;
  }
  if (!(norm > 0.) || !real_isfinite(norm) || !real_isfinite(inverse_moment)) return 1;
  for (size_t i = 0; i < history->count; ++i) kernel[i] /= norm;
  return 0;
}

int camb_gaussian_lensing_kernel(const camb_gaussian_window_t* window, const cmb_history_t* history, real_t* kernel) {
  return source_lensing_kernel((camb_source_window_t){.gaussian = window}, history, kernel);
}

int camb_window_lensing_transfer(const cmb_history_t* history, const real_t* kernel,
                                 const camb_scalar_sample_t* samples, unsigned ell, real_t k, real_t* out) {
  real_t today, integral = 0., previous = 0.;

  if (!history || !history->background || history->count < 2 || !kernel || !samples || !out || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || !real_isfinite(k) || k <= 0.)
    return 1;
  today = history->background[history->count - 1].eta;
  for (size_t i = 0; i < history->count; ++i) {
    const late_point_t* point = history->background + i;
    real_t radial, value;

    if (!real_isfinite(point->eta) || point->eta < 0. || point->eta > today || (i && point->eta <= point[-1].eta) ||
        !real_isfinite(kernel[i]) || kernel[i] < 0. || cmb_spherical_bessel(ell, k * (today - point->eta), &radial))
      return 1;
    value = -2. * samples[i].weyl * kernel[i] * radial;
    if (!real_isfinite(value)) return 1;
    if (i) integral += .5 * (point->eta - point[-1].eta) * (previous + value);
    previous = value;
  }
  if (!real_isfinite(integral)) return 1;
  *out = integral;
  return 0;
}

int camb_source_window_spectra_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                       camb_source_window_t counts, camb_source_window_t lensing,
                                       const camb_count_terms_t* terms, const int* ells, size_t ell_count,
                                       const real_t* k, const transfer_power_t* power, size_t k_count,
                                       real_t step_scale, const camb_scalar_initial_condition_t* condition,
                                       camb_window_spectrum_t* out) {
  camb_scalar_sample_t* samples = NULL;
  camb_mode_transfer_t* nodes = NULL;
  camb_power_grid_t grid = {0};
  real_t* kernel = NULL;
  real_t* magnification_kernel = NULL;
  const camb_count_terms_t density_only = {0};
  if (!terms) terms = &density_only;
  int rc = 1;

  if (!cosmology || !history || !history->background || !history->thermo || history->count < 2 ||
      history->count > BACKGROUND_MAX_NODES || !valid_source_window(counts) || !valid_source_window(lensing) || !ells ||
      !ell_count || ell_count >= ANGULAR_GRID_MAX_ELL || !k || !power || k_count < 3 || !(k_count % 2) ||
      k_count > ANGULAR_GRID_MAX_NODES || ell_count > SIZE_MAX / k_count / sizeof *nodes || !out ||
      !(step_scale > 0. && step_scale <= 1.))
    return 1;
  if (!camb_spectra_inputs_valid(cosmology, ells, ell_count) || camb_scalar_power_grid(0., k, power, k_count, &grid))
    return 1;
  samples = malloc(history->count * sizeof *samples);
  nodes = calloc(ell_count * k_count, sizeof *nodes);
  kernel = malloc(history->count * sizeof *kernel);
  if (!samples || !nodes || !kernel || source_lensing_kernel(lensing, history, kernel)) goto out_free;
  if (terms->magnification) {
    if (!real_isfinite(terms->count_slope)) goto out_free;
    magnification_kernel = malloc(history->count * sizeof *magnification_kernel);
    if (!magnification_kernel || source_lensing_kernel(counts, history, magnification_kernel)) goto out_free;
  }
  for (size_t i = 0; i < k_count; ++i) {
    if (camb_scalar_evolve_initial(cosmology, history, k[i], condition, step_scale, samples)) goto out_free;
    for (size_t j = 0; j < ell_count; ++j) {
      camb_mode_transfer_t* node = nodes + j * k_count + i;
      if (counts_transfer(counts, history, samples, terms->comoving_density_rate,
                          (terms->redshift_distortion ? CAMB_COUNT_REDSHIFT_DISTORTION : 0) |
                              (terms->radial_velocity ? CAMB_COUNT_RADIAL_VELOCITY : 0) |
                              (terms->time_delay ? CAMB_COUNT_TIME_DELAY : 0) | (terms->isw ? CAMB_COUNT_ISW : 0) |
                              (terms->potential ? CAMB_COUNT_POTENTIAL : 0) |
                              (terms->doppler ? CAMB_COUNT_DOPPLER : 0) |
                              (terms->omit_density ? CAMB_COUNT_OMIT_DENSITY : 0),
                          magnification_kernel, terms->count_slope, (unsigned)ells[j], k[i], &node->t) ||
          camb_window_lensing_transfer(history, kernel, samples, (unsigned)ells[j], k[i], &node->e))
        goto out_free;
    }
  }
  for (size_t j = 0; j < ell_count; ++j) {
    angular_result_t result;

    if (camb_integrate_spectra(&grid, ells[j], cosmology->temperature, nodes + j * k_count, NULL, &result, NULL))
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
  camb_power_grid_release(&grid);
  free(nodes);
  free(samples);
  return rc;
}

int camb_source_window_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               camb_source_window_t counts, camb_source_window_t lensing,
                               const camb_count_terms_t* terms, const int* ells, size_t ell_count, const real_t* k,
                               const transfer_power_t* power, size_t k_count, real_t step_scale,
                               camb_window_spectrum_t* out) {
  return camb_source_window_spectra_initial(cosmology, history, counts, lensing, terms, ells, ell_count, k, power,
                                            k_count, step_scale, NULL, out);
}

int camb_gaussian_window_spectra_with_counts(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                             const camb_gaussian_window_t* counts,
                                             const camb_gaussian_window_t* lensing, const camb_count_terms_t* terms,
                                             const int* ells, size_t ell_count, const real_t* k,
                                             const transfer_power_t* power, size_t k_count, real_t step_scale,
                                             camb_window_spectrum_t* out) {
  return camb_source_window_spectra(cosmology, history, (camb_source_window_t){.gaussian = counts},
                                    (camb_source_window_t){.gaussian = lensing}, terms, ells, ell_count, k, power,
                                    k_count, step_scale, out);
}

int camb_gaussian_window_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                 const camb_gaussian_window_t* counts, const camb_gaussian_window_t* lensing,
                                 const real_t* comoving_density_rate, const int* ells, size_t ell_count,
                                 const real_t* k, const transfer_power_t* power, size_t k_count, real_t step_scale,
                                 camb_window_spectrum_t* out) {
  const camb_count_terms_t terms = {.comoving_density_rate = comoving_density_rate};
  return camb_gaussian_window_spectra_with_counts(cosmology, history, counts, lensing, &terms, ells, ell_count, k,
                                                  power, k_count, step_scale, out);
}
