/* CAMB results.f90 (Thermo_Init, SetTimeStepWindows) and equations.f90
 * (output). Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 * See LICENSE-CAMB. */
#include <camb/camb_source_window.h>
#include <camb/camb_spline.h>
#include <camb/camb_window_sources.h>
#include <constants.h>
#include <equations.h>
#include <stdint.h>
#include <stdlib.h>

/** Selection weights for counts, magnification and weak lensing. */
struct camb_window_kernel {
  real_t lens, density, evolution, delay, isw;
  real_t distortion, distortion_dot, distortion_ddot;
  real_t velocity, velocity_dot;
};

/** Evaluate the observed density per unit scale factor before applying bias.
 * @param window Borrowed redshift selection.
 * @param a Scale factor normalized to one today.
 * @param density Output density in scale factor.
 * @return Zero for a finite selection or nonzero on invalid data.
 */
static int window_density(const camb_redshift_window_t* window, real_t a, real_t* density) {
  if (window->splined) return camb_splined_window_a(window->splined, a, density, NULL);
  return camb_gaussian_window_a(&window->selection, a, 0, density);
}

/** Integrate the normalized lensing efficiency on CAMB's log-time thermal
 * grid. The upper endpoint near the observer is omitted before fitting.
 * @param history Prepared expansion and thermal grid.
 * @param window Gaussian or splined redshift selection.
 * @param time Late-time source knots in Mpc.
 * @param count Number of source knots.
 * @param kernel Destination for the radial potential weight.
 * @return Zero on success or nonzero on invalid support or allocation failure.
 */
static int lens_weights(const cmb_history_t* history, const camb_redshift_window_t* window, const real_t* time,
                        size_t count, struct camb_window_kernel* kernel) {
  const real_t observer_margin = 2.;
  const camb_thermal_times_t* mesh = &history->times;
  const real_t today = history->background[history->count - 1].eta;
  size_t n = mesh->count;
  enum { spline_arrays = 3 };
  if (n < 4 || n > SIZE_MAX / (spline_arrays * sizeof(real_t))) return 1;
  real_t* values = calloc(spline_arrays * n, sizeof *values);
  if (!values) return 1;
  real_t *slopes = values + n, *factors = slopes + n;
  int failed = 1;
  real_t previous = mesh->first, integral = 0., inverse = 0.;
  for (size_t i = 1; i + 1 < n; ++i) {
    real_t eta = mesh->first * real_exp(i * mesh->log_step);
    real_t chi = today - eta;
    if (chi <= observer_margin) break;
    if (eta >= history->background[0].eta) {
      camb_expansion_t point = camb_window_expansion(history, eta);
      if (point.a > CAMB_WINDOW_MINIMUM_SCALE) {
        real_t selection;
        if (window_density(window, point.a, &selection)) goto done;
        real_t weight = point.a * point.conformal_hubble * selection * (eta - previous);
        integral += weight;
        inverse += weight / chi;
        values[i] = integral / chi - inverse;
      }
    }
    previous = eta;
  }
  if (!(integral > 0.) || !real_isfinite(integral) || camb_uniform_factors(factors, n) ||
      camb_uniform_slopes(values, slopes, factors, n))
    goto done;
  for (size_t j = 0; j + 1 < count; ++j) {
    real_t position = real_log(time[j] / mesh->first) / mesh->log_step;
    if (!(position >= 0. && position < n - 1)) goto done;
    size_t i = (size_t)position;
    kernel[j].lens = equation_hermite(1., position - i, values[i], values[i + 1], slopes[i], slopes[i + 1]) / integral;
  }
  failed = 0;
done:
  free(values);
  return failed;
}

/** Compute velocity and density-evolution weights from the observed
 * number density with its geometric and flux-selection corrections.
 * @param time Source times in Mpc.
 * @param n Number of times.
 * @param volume Magnification coefficient of the selected counts.
 * @param hubble Conformal expansion rates.
 * @param rate Background comoving abundance, overwritten with its logarithmic derivative.
 * @param velocity Output weight multiplying the radial velocity.
 * @param second Spline workspace.
 * @param slopes First derivative workspace.
 * @param kernel Selection weights before normalization.
 * @return Zero on success or nonzero on spline failure.
 */
static int evolving_weights(const real_t* time, size_t n, real_t volume, const real_t* hubble, real_t* rate,
                            real_t* velocity, real_t* second, real_t* slopes, struct camb_window_kernel* kernel) {
  real_t today = time[n - 1], slope = 2. - volume;
  for (size_t j = 0; j < n; ++j) rate[j] = kernel[j].density / hubble[j];
  if (camb_spline_weights(time, rate, n, second, slopes, NULL)) return 1;
  for (size_t j = 0; j < n; ++j) {
    real_t chi = today - time[j], weight = kernel[j].density;
    velocity[j] = weight ? -slopes[j] + 2. * slope * weight : 0.;
    rate[j] = chi > CAMB_SOURCE_MINIMUM_DISTANCE ? weight / (chi * chi) : 0.;
  }
  if (camb_spline_weights(time, rate, n, second, slopes, NULL)) return 1;
  for (size_t j = 0; j < n; ++j)
    if (rate[j]) kernel[j].evolution = slopes[j] / rate[j] - slope * (hubble[j] + 1. / (today - time[j]));
  return 0;
}

/** Normalize one tracer and construct the spline derivatives and cumulative
 * line-of-sight integrals in CAMB's SetTimeStepWindows.
 * @param history Expansion model.
 * @param support Peak support and slope of the tracer.
 * @param evolve Nonzero to evolve the background comoving density.
 * @param time Late-time grid in Mpc.
 * @param n Number of late-time knots.
 * @param kernel Zeroed output receiving all count weights for this window.
 * @return Zero on success, nonzero on invalid data or allocation failure.
 */
static int count_weights(const cmb_history_t* history, const camb_window_support_t* support, int evolve,
                         const real_t* time, size_t n, struct camb_window_kernel* kernel) {
  enum { arrays = 7 };
  real_t* hubble = calloc(arrays * n, sizeof *hubble);
  if (!hubble) return 1;
  real_t *density = hubble + n, *velocity = density + n, *second = velocity + n, *slopes = second + n;
  real_t *integral = slopes + n, *work = integral + n;
  int failed = 1;
  real_t volume = equation_count_volume(support->field.count_slope), today = time[n - 1];
  for (size_t j = 0; j < n; ++j) {
    camb_expansion_t point = camb_window_expansion(history, time[j]);
    hubble[j] = point.conformal_hubble;
    if (time[j] < support->start) continue;
    real_t selection, chi = today - time[j];
    if (window_density(&support->field, point.a, &selection)) goto done;
    kernel[j].density = density[j] = point.a * hubble[j] * selection;
    if (chi > CAMB_SOURCE_MINIMUM_DISTANCE) work[j] = density[j] / chi;
  }
  if (camb_spline_weights(time, density, n, second, NULL, integral)) goto done;
  real_t norm = integral[n - 1];
  if (!(norm > 0.) || !real_isfinite(norm) || camb_spline_weights(time, work, n, second, NULL, integral)) goto done;
  for (size_t j = 0; j < n; ++j) kernel[j].delay = integral[j];
  if (evolve) {
    if (evolving_weights(time, n, volume, hubble, work, velocity, second, slopes, kernel)) goto done;
  } else {
    if (camb_spline_weights(time, hubble, n, second, slopes, NULL)) goto done;
    for (size_t j = 0; j < n; ++j)
      velocity[j] = volume * work[j] / hubble[j] + (2. - volume + slopes[j] / (hubble[j] * hubble[j])) * density[j];
  }
  if (camb_spline_weights(time, velocity, n, second, slopes, integral)) goto done;
  for (size_t j = 0; j < n; ++j) {
    kernel[j].velocity = velocity[j] / norm;
    kernel[j].velocity_dot = slopes[j] / norm;
    kernel[j].isw = integral[j] / norm;
    kernel[j].delay /= norm;
    kernel[j].density /= norm;
    work[j] = kernel[j].density / hubble[j];
  }
  if (camb_spline_weights(time, work, n, second, slopes, NULL)) goto done;
  for (size_t j = 0; j < n; ++j) {
    kernel[j].distortion = work[j];
    kernel[j].distortion_dot = slopes[j];
    kernel[j].distortion_ddot = second[j];
  }
  failed = 0;
done:
  free(hubble);
  return failed;
}

void camb_window_sources_release(camb_window_sources_t* table) {
  if (!table) return;
  free(table->values);
  free(table->kernel);
  camb_line_grid_free(table->lines);
  *table = (camb_window_sources_t){0};
}

int camb_window_sources_init(const cmb_history_t* history, const camb_sampling_t* grid, int paired,
                             camb_window_sources_t* out) {
  if (!history || !history->background || history->count < 2 || history->spatial_curvature != 0. ||
      !(history->times.first > 0. && history->times.log_step > 0.) || !grid || !grid->windows ||
      !camb_source_grid_valid(grid) || !camb_sampling_has_lensing(grid) || grid->spatial_curvature != 0. || !out ||
      out->values || out->kernel || out->lines)
    return 1;
  const camb_window_grid_t* windows = grid->windows;
  if (!camb_window_layout_valid(windows) || windows->first_time >= grid->time.count - 1) return 1;
  size_t n = grid->time.count - windows->first_time;
  const real_t* time = grid->time.points + windows->first_time;
  camb_window_sources_t table = {.grid = grid, .times = n, .channels = windows->sources * (paired ? 2 : 1)};
  if (n > SIZE_MAX / windows->count / sizeof *table.kernel ||
      grid->source_k.count > SIZE_MAX / n / table.channels / sizeof *table.values)
    return 1;
  table.kernel = calloc(windows->count * n, sizeof *table.kernel);
  table.values = calloc(grid->source_k.count * n * table.channels, sizeof *table.values);
  if (!table.kernel || !table.values) goto fail;
  if (windows->has_21cm) {
    table.lines = camb_line_grid_create(history, grid);
    if (!table.lines) goto fail;
  }
  for (size_t i = 0; i < windows->count; ++i) {
    const camb_window_support_t* support = windows->support + i;
    struct camb_window_kernel* kernel = table.kernel + i * n;
    if ((support->field.kind == CAMB_WINDOW_LENSING || support->magnification) &&
        lens_weights(history, &support->field, time, n, kernel))
      goto fail;
    if (support->field.kind == CAMB_WINDOW_COUNTS &&
        count_weights(history, support, windows->evolve_counts, time, n, kernel))
      goto fail;
  }
  *out = table;
  return 0;
fail:
  camb_window_sources_release(&table);
  return 1;
}

/** Combine flat-space number-count sources in the synchronous CDM frame.
 * The two density terms in CAMB's redshift-distortion source cancel for
 * zero curvature. Its remaining momentum transfer is twice eta_k_dot.
 * @param terms Requested count contributions.
 * @param w Normalized selection and integral weights.
 * @param s Metric and matter solution at this time.
 * @param k Physical wavenumber in inverse Mpc.
 * @param chi Distance to the observer in Mpc.
 * @param phi Weyl potential.
 * @param field Tracer bias and magnification slope.
 * @return Number-count source per unit conformal distance.
 */
static real_t count_source(const camb_count_terms_t* terms, const struct camb_window_kernel* w,
                           const camb_time_sample_t* s, real_t k, real_t chi, real_t phi,
                           const camb_redshift_window_t* field) {
  real_t h = s->conformal_hubble;
  real_t volume = equation_count_volume(field->count_slope);
  real_t value = 0.;
  if (!terms->omit_density && w->density) {
    real_t bias = field->selection.bias;
    if (field->splined && (!(s->a > 0.) || camb_splined_window_bias(field->splined, equation_redshift(s->a), k, &bias)))
      return NAN;
    value = w->density * (bias * s->transfer.cdm + (w->evolution - 3. * h) * s->shear / k);
  }
  if (terms->redshift_distortion) {
    real_t shear_weight =
        (5. * h * h + s->total_pressure) * w->distortion - 4. * h * w->distortion_dot + w->distortion_ddot;
    real_t velocity_weight = (s->eta_k_dot - 2. * h * s->eta_k) * w->distortion + 2. * w->distortion_dot * s->eta_k;
    value += (shear_weight * s->shear + velocity_weight) / k;
  }
  /* The full Doppler source already contains the radial velocity. */
  if (terms->doppler) {
    value += ((w->velocity_dot - 2. * h * w->velocity) * s->shear + w->velocity * s->eta_k) / k;
  } else if (terms->radial_velocity && chi > CAMB_SOURCE_MINIMUM_DISTANCE) {
    value += volume *
             ((w->distortion_dot + w->distortion * (1. / chi - 2. * h)) * s->shear + w->distortion * s->eta_k) /
             (chi * k);
  }
  if (terms->time_delay) value += 2. * volume * w->delay * phi;
  if (terms->isw) value += 2. * w->isw * s->weyl_dot;
  if (terms->potential) value += (s->weyl_dot / h + (1. - volume) * phi) * w->density + phi * w->velocity;
  return value;
}

int camb_window_source_sample(camb_window_sources_t* table, size_t mode, size_t time,
                              const camb_time_sample_t* sample) {
  if (!table || !table->grid || !table->kernel || !table->values || !sample) return 1;
  const camb_sampling_t* grid = table->grid;
  const camb_window_grid_t* windows = grid->windows;
  if (mode >= grid->source_k.count || time >= grid->time.count) return 1;
  if (time < windows->first_time || time == 0 || time + 1 == grid->time.count) return 0;
  size_t offset = time - windows->first_time;
  real_t* row = table->values + (mode * table->times + offset) * table->channels;
  real_t chi = grid->time.points[grid->time.count - 1] - grid->time.points[time];
  real_t k = grid->source_k.points[mode], phi = sample->transfer.k2_weyl / (k * k);
  for (size_t i = 0; i < windows->count; ++i) {
    const camb_window_support_t* support = windows->support + i;
    const struct camb_window_kernel* w = table->kernel + i * table->times + offset;
    if (support->field.kind == CAMB_WINDOW_LENSING)
      row[i] = -2. * phi * w->lens;
    else if (support->field.kind == CAMB_WINDOW_21CM)
      row[i] = camb_line_source(table->lines, i, offset, sample, k);
    else {
      row[i] = count_source(&windows->counts, w, sample, k, chi, phi, &support->field);
      if (support->magnification)
        row[support->magnification] = phi * w->lens * equation_count_volume(support->field.count_slope);
    }
  }
  for (size_t i = 0; i < windows->sources; ++i) {
    if (!real_isfinite(row[i])) return 1;
    if (table->channels > windows->sources) row[windows->sources + i] = row[i];
  }
  return 0;
}
