/* Source interpolation and line-of-sight integration, CAMB.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_angular_transfer.h>
#include <camb/camb_bessel.h>
#include <camb/camb_curved_projection.h>
#include <camb/camb_lensing.h>
#include <camb/camb_local_bispectrum.h>
#include <camb/camb_parallel.h>
#include <camb/camb_spline.h>
#include <camb/camb_window_projection.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>

/** Shared state for parallel source-spline fitting and line-of-sight projection. */
struct projection_job {
  const camb_sampling_t* grid;
  const camb_sampled_transfer_t* sources;
  camb_sampled_transfer_t *second, *out;
  real_t *bessel, *bessel_second;
  camb_window_projection_t* windows;
};

/** Fit natural cubic splines along one row of source vectors.
 * Fits across radial wavenumber q (`pitch == nt`) or conformal time (`pitch == 1`).
 * @param axis Strictly increasing spline axis.
 * @param pitch Stride between consecutive samples along `axis`.
 * @param grid Sampling grid selecting T/E, spin or scalar lensing channels.
 * @param sources Source values to fit.
 * @param second Output natural spline second derivatives matching `sources`.
 * @param work Scratch buffer of length `2 * axis->count`, reusable across rows.
 * @return Zero on success, or one on cancellation or spline failure.
 */
static int fit_sources(const camb_axis_t* axis, size_t pitch, const camb_sampling_t* grid,
                       const camb_sampled_transfer_t* sources, camb_sampled_transfer_t* second, real_t* work) {
  enum { temperature, electric, third, gr_phi, scalar_fields };
  int fields = camb_sampling_has_lensing(grid) ? scalar_fields : grid->mode == CAMB_SCALAR ? third : gr_phi;
  real_t* derivative = work + axis->count;
  for (int field = 0; field < fields; ++field) {
    for (size_t i = 0; i < axis->count; ++i) {
      const camb_sampled_transfer_t* v = sources + i * pitch;
      work[i] = field == temperature ? v->temperature
                : field == electric  ? v->electric
                : field == third     ? v->third
                                     : v->gr_phi;
    }
    if (camb_cancelled() || camb_natural_spline(axis->points, work, axis->count, derivative)) return 1;
    for (size_t i = 0; i < axis->count; ++i) {
      camb_sampled_transfer_t* v = second + i * pitch;
      switch (field) {
        case temperature:
          v->temperature = derivative[i];
          break;
        case electric:
          v->electric = derivative[i];
          break;
        case third:
          v->third = derivative[i];
          break;
        case gr_phi:
          v->gr_phi = derivative[i];
          break;
      }
    }
  }
  return 0;
}

/** Worker callback fitting source splines across `source_k` for strided time knots.
 * @param context Pointer to `struct projection_job`.
 * @param first Initial time-knot index for this worker.
 * @param stride Index step between knots assigned to this worker.
 * @return Zero on success, or one on allocation failure, cancellation, or spline error.
 */
static int source_splines(const void* context, size_t first, size_t stride) {
  const struct projection_job* job = context;
  const camb_sampling_t* grid = job->grid;
  size_t nt = grid->time.count;
  real_t* work = malloc(2 * grid->source_k.count * sizeof *work);
  if (!work) return 1;
  int failed = 0;
  for (size_t t = first; t < nt; t = camb_stage_next(t, stride)) {
    failed = fit_sources(&grid->source_k, nt, grid, job->sources + t, job->second + t, work);
    if (!failed && job->windows) failed = camb_window_splines(job->windows, t, work);
    if (failed) break;
  }
  free(work);
  return failed;
}

/** Locate the lower spline interval index for `argument` on `axis`.
 * @param axis Tabulated axis.
 * @param argument Query coordinate.
 * @return Lower knot index returned by `camb_spline_interval`.
 */
static size_t interval(const camb_axis_t* axis, real_t argument) {
  return camb_spline_interval(axis->points, axis->count, argument);
}

/** Precomputed source vector and Bessel cubic interpolation weights at one time knot. */
struct projection_sample {
  camb_sampled_transfer_t source;
  size_t radial_index;
  spline_weights_t bessel;
};

/** Interpolate source vectors across `source_k` at radial wavenumber `q`.
 * Curved models keep raw source vectors in `curved`; flat models fold time
 * quadrature weights into the Bessel interpolation coefficients in `point`.
 * @param job Projection job with source values and `source_k` second derivatives.
 * @param q Radial wavenumber in Mpc^-1.
 * @param point Output flat-model samples, or NULL when `curved` is used.
 * @param curved Output curved-model source row, or NULL for flat models.
 * @param windows Optional flat-model window sources on the late-time axis.
 */
static void prepare_samples(const struct projection_job* job, real_t q, struct projection_sample* point,
                            camb_sampled_transfer_t* curved, real_t* windows) {
  const camb_sampling_t* grid = job->grid;
  const camb_axis_t *k = &grid->source_k, *time = &grid->time, *bessel = &grid->bessel;
  size_t nt = time->count;
  real_t today = time->points[nt - 1];
  size_t lo = interval(k, q);
  real_t width = k->points[lo + 1] - k->points[lo];
  real_t f = (q - k->points[lo]) / width;
  if (windows) camb_window_interpolate(job->windows, lo, width, f, windows);
  for (size_t t = 0; t < nt; ++t) {
    camb_sampled_transfer_t* source = curved ? curved + t : &point[t].source;
    size_t i = lo * nt + t;
    real_t x = q * (today - time->points[t]);
    if ((curved && !t) || x <= CAMB_GRID_PROJECTION_MINIMUM_PHASE ||
        (grid->source_cutoff > 0. && q * time->points[t] >= grid->source_cutoff))
      *source = (camb_sampled_transfer_t){0};
    else {
      const camb_sampled_transfer_t *s = job->sources + i, *d = job->second + i;
#define INTERPOLATE(member) equation_spline_value(width, f, s[0].member, s[nt].member, d[0].member, d[nt].member)
      *source = (camb_sampled_transfer_t){
          .temperature = INTERPOLATE(temperature),
          .electric = INTERPOLATE(electric),
          .third = grid->mode == CAMB_SCALAR && grid->source_cutoff > 0. ? 0. : INTERPOLATE(third),
          .gr_phi = camb_sampling_has_lensing(grid) ? INTERPOLATE(gr_phi) : 0.};
#undef INTERPOLATE
    }
    if (curved) continue;
    struct projection_sample* p = point + t;
    size_t b = interval(bessel, x);
    real_t step = bessel->points[b + 1] - bessel->points[b];
    real_t left = (bessel->points[b + 1] - x) / step;
    p->radial_index = b;
    p->bessel = equation_spline_weights(step, left, time->widths[t]);
  }
}

/** Evaluate the flat-space Limber lensing transfer at `q * chi = ell + 1/2`.
 * Keeps `phi` and `gr_phi` separate when their nonlinear corrections differ.
 * @param time Conformal time axis ending today.
 * @param point Interpolated source samples along `time`.
 * @param q Radial wavenumber in Mpc^-1.
 * @param ell Multipole order.
 * @param transfer Transfer struct whose `phi` and `gr_phi` fields are overwritten.
 */
static void limber(const camb_axis_t* time, const struct projection_sample* point, real_t q, int ell,
                   camb_sampled_transfer_t* transfer) {
  real_t today = time->points[time->count - 1];
  real_t order = ell + REAL_C(.5), eta = today - order / q;
  transfer->phi = transfer->gr_phi = 0.;
  if (eta <= time->points[0] || eta >= today) return;
  size_t i = interval(time, eta);
  real_t f = (eta - time->points[i]) / (time->points[i + 1] - time->points[i]);
  real_t factor = (MATH_SQRT_HALF_PI / real_sqrt(order)) / q;
  const camb_sampled_transfer_t *lo = &point[i].source, *hi = &point[i + 1].source;
  transfer->phi = factor * equation_linear(lo->phi, hi->phi, f);
  transfer->gr_phi = factor * equation_linear(lo->gr_phi, hi->gr_phi, f);
}

/** Project one flat-space multipole at fixed radial wavenumber `q`.
 * Reuses Bessel interpolation coefficients prepared by `prepare_samples`.
 * Time bounds are the lower knots of each CAMB integration endpoint.
 * @param job Projection job with Bessel tables and sampling settings.
 * @param point Prepared source samples and interpolation weights.
 * @param q Radial wavenumber in Mpc^-1.
 * @param index Multipole index within `job->grid->ell`.
 * @param windows Optional interpolated window channels on the late-time grid.
 * @param output Zeroed window transfer channels for this mode and order, or NULL.
 * @return Projected transfer vector before multipole normalization.
 */
static camb_sampled_transfer_t project_order(const struct projection_job* job, const struct projection_sample* point,
                                             real_t q, size_t index, const real_t* windows, real_t* output) {
  const camb_sampling_t* grid = job->grid;
  const camb_axis_t* time = &grid->time;
  real_t today = time->points[time->count - 1], boost = grid->accuracy;
  int ell = grid->ell[index];
  real_t first = time->points[1];
  real_t extent = CMB_PROJECTION_BESSEL_TIME_WINDOW;
  if (grid->windows) extent *= CAMB_WINDOW_BESSEL_BOOST;
  if (!grid->bispectrum) first = real_fmax(first, today - extent * ell * boost / q);
  real_t last = real_fmin(today, today - camb_bessel_cutoff(ell) / q);
  real_t cutoff = real_fmax(ell, CMB_PROJECTION_BESSEL_PHASE_FLOOR_ELL) * CMB_PROJECTION_BESSEL_PHASE_PER_ELL * boost;
  int lensing = camb_sampling_has_lensing(grid);
  int direct = !lensing || q * today < cutoff;
  camb_sampled_transfer_t sum = {0};
  if (last < time->points[1]) return sum;
  if (direct || windows) {
    size_t base = index * grid->bessel.count;
    const real_t *radial = job->bessel + base, *second = job->bessel_second + base;
    if (!lensing) last = real_fmin(last, grid->source_cutoff / q);
    size_t lo = interval(time, first), hi = interval(time, last);
    size_t start = windows ? grid->windows->first_time : time->count;
    size_t channels = windows ? job->windows->sources->channels : 0;
    if (!direct)
      lo = start;
    else if (windows && grid->windows->omit_cmb && grid->windows->omit_cmb_lensing && lo < start)
      lo = start;
    for (size_t t = lo; t <= hi; ++t) {
      const struct projection_sample* p = point + t;
      size_t b = p->radial_index;
      real_t weight = equation_apply_spline(&p->bessel, radial + b, second + b);
      if (direct) {
        sum.temperature += weight * p->source.temperature;
        sum.electric += weight * p->source.electric;
        sum.third += weight * p->source.third;
        if (lensing) sum.gr_phi += weight * p->source.gr_phi;
      }
      if (t >= start) {
        const real_t* row = windows + (t - start) * channels;
        for (size_t s = 0; s < channels; ++s) output[s] += weight * row[s];
      }
    }
  }
  if (lensing && (!direct || (unsigned)ell >= grid->limber_phi_lmin)) limber(time, point, q, ell, &sum);
  return sum;
}

/** Worker callback projecting flat-space modes assigned to one worker.
 * @param context Pointer to `struct projection_job`.
 * @param first Initial `integration_k` index.
 * @param stride Index step between modes.
 * @return Zero on success, or one on allocation failure, cancellation, or nonfinite transfer.
 */
static int project_modes(const void* context, size_t first, size_t stride) {
  const struct projection_job* job = context;
  const camb_sampling_t* grid = job->grid;
  size_t nt = grid->time.count;
  real_t today = grid->time.points[nt - 1];
  struct projection_sample* samples = malloc(nt * sizeof *samples);
  if (!samples) return 1;
  const camb_window_sources_t* table = job->windows ? job->windows->sources : NULL;
  real_t* windows = table ? malloc(table->times * table->channels * sizeof *windows) : NULL;
  int failed = 1;
  if (table && !windows) goto done;
  for (size_t i = first; i < grid->integration_k.count; i = camb_stage_next(i, stride)) {
    real_t q = grid->integration_k.points[i];
    real_t phase = q * today;
    real_t limit = real_round(phase) < CAMB_BESSEL_GRID_LOW_PHASE
                       ? CAMB_BESSEL_GRID_LOW_ORDER
                       : real_round(phase + CAMB_BESSEL_GRID_PHASE_MARGIN * MATH_PI);
    prepare_samples(job, q, samples, NULL, windows);
    for (size_t j = 0; j < grid->ell_count; ++j) {
      size_t row = i * grid->ell_count + j;
      camb_sampled_transfer_t* out = job->out + row;
      real_t* extra = table ? job->windows->transfer + row * table->channels : NULL;
      if (extra)
        for (size_t s = 0; s < table->channels; ++s) extra[s] = 0.;
      if (grid->ell[j] > limit)
        *out = (camb_sampled_transfer_t){0};
      else
        *out = project_order(job, samples, q, j, windows, extra);
      if (camb_cancelled() || !real_isfinite(out->temperature) || !real_isfinite(out->electric) ||
          !real_isfinite(out->third) || !real_isfinite(out->gr_phi))
        goto done;
    }
  }
  failed = 0;
done:
  free(windows);
  free(samples);
  return failed;
}

/** Worker callback interpolating in `source_k` and projecting curved modes.
 * @param context Pointer to `struct projection_job`.
 * @param first Initial `integration_k` index.
 * @param stride Index step between modes.
 * @return Zero on success, or one on allocation failure, spline error, or projection failure.
 */
static int project_curved_modes(const void* context, size_t first, size_t stride) {
  const struct projection_job* job = context;
  const camb_sampling_t* grid = job->grid;
  size_t nt = grid->time.count;
  camb_sampled_transfer_t* row = calloc(2 * nt, sizeof *row);
  real_t* work = malloc(2 * nt * sizeof *work);
  int failed = !row || !work;
  for (size_t i = first; !failed && i < grid->integration_k.count; i = camb_stage_next(i, stride)) {
    real_t q = grid->integration_k.points[i];
    prepare_samples(job, q, NULL, row, NULL);
    failed = fit_sources(&grid->time, 1, grid, row, row + nt, work) ||
             camb_project_curved_mode(grid, q, row, row + nt, job->out + i * grid->ell_count);
  }
  free(row);
  free(work);
  return failed;
}

/** Validate multipoles, mode, integration axis, and curvature of a projection grid.
 * @param grid Sampling configuration to validate.
 * @return Nonzero if valid, zero otherwise.
 */
static int valid_projection_grid(const camb_sampling_t* grid) {
  if (!camb_multipoles_valid(grid) ||
      (grid->mode != CAMB_SCALAR && grid->mode != CAMB_TENSOR && grid->mode != CAMB_VECTOR) ||
      grid->integration_k.count > (grid->bispectrum ? CAMB_BISPECTRUM_MAX_NODES : ANGULAR_GRID_MAX_NODES) ||
      !camb_axis_valid(&grid->integration_k, 1) || grid->integration_k.points[0] <= 0.)
    return 0;
  if (!real_isfinite(grid->spatial_curvature) || (grid->spatial_curvature != 0. && grid->mode == CAMB_VECTOR)) return 0;
  if (grid->spatial_curvature > 0.) {
    real_t inverse_radius = real_sqrt(grid->spatial_curvature);
    for (size_t i = 0; i < grid->integration_k.count; ++i)
      if (!real_isfinite(equation_closed_harmonic(grid->integration_k.points[i] / inverse_radius))) return 0;
  }
  return 1;
}

/** Validate source array and geometry-specific sampling axes before projection.
 * @param grid Sampling configuration to validate.
 * @param sources Source table pointer.
 * @return Nonzero if valid, zero otherwise.
 */
static int valid_source_data(const camb_sampling_t* grid, const camb_sampled_transfer_t* sources) {
  if (!sources || !camb_source_grid_valid(grid) || !valid_projection_grid(grid)) return 0;
  if (grid->spatial_curvature != 0.)
    return !grid->bessel.count && grid->transverse_distance > 0. && real_isfinite(grid->transverse_distance) &&
           camb_time_regions_valid(grid);
  return grid->bessel.count <= SIZE_MAX / (2 * sizeof(real_t)) / grid->ell_count && camb_axis_valid(&grid->bessel, 0);
}

/** Free spline derivative and Bessel table buffers owned by `job`.
 * @param job Projection job whose scratch buffers are released.
 */
static void release_projection(struct projection_job* job) {
  free(job->second);
  free(job->bessel);
  free(job->bessel_second);
}

/** Allocate projection workspaces and fit `source_k` cubic splines.
 * @param job Projection job to initialize.
 * @param workers Worker thread count (zero for serial execution).
 * @return Zero on success, or one on allocation or spline failure.
 */
static int prepare_projection(struct projection_job* job, unsigned workers) {
  const camb_sampling_t* grid = job->grid;
  size_t radial = grid->bessel.count * grid->ell_count;
  size_t sources = grid->source_k.count * grid->time.count;
  job->second = malloc(sources * sizeof *job->second);
  if (grid->spatial_curvature == 0.) {
    job->bessel = malloc(radial * sizeof *job->bessel);
    job->bessel_second = malloc(radial * sizeof *job->bessel_second);
    if (!job->bessel || !job->bessel_second) return 1;
  }
  return !job->second || camb_parallel_named("Source splines", job, workers, grid->time.count, source_splines);
}

/** Project all configured multipole orders for flat or curved geometry.
 * @param job Prepared projection job.
 * @param workers Worker thread count (zero for serial execution).
 * @return Zero on success, or one on Bessel table or projection failure.
 */
static int project_orders(struct projection_job* job, unsigned workers) {
  if (job->grid->spatial_curvature != 0.)
    return camb_parallel_named("Angular transfers", job, workers, job->grid->integration_k.count, project_curved_modes);
  return camb_bessel_table(job->grid, workers, job->bessel, job->bessel_second) ||
         camb_parallel_named("Angular transfers", job, workers, job->grid->integration_k.count, project_modes);
}

int camb_sampled_transfers(const camb_sampling_t* grid, const camb_sampled_transfer_t* sources, unsigned workers,
                           camb_sampled_transfer_t* out) {
  if (!valid_source_data(grid, sources) || !out || sources == out) return 1;
  struct projection_job job = {.grid = grid, .sources = sources, .out = out};
  int failed = prepare_projection(&job, workers) || project_orders(&job, workers);
  release_projection(&job);
  return failed;
}

/** Spectrum channels integrated on the dense k grid at sampled multipoles.
 * Multipole interpolation uses D_ell for CMB channels, ell^4 C_pp for PP,
 * and ell^3 C_pX for potential cross-spectra before final unit conversion.
 */
enum spectrum_channel { TT, EE, TE, BB, PP, PT, PE, spectrum_channels };
/** Per-multipole vector of unscaled angular power spectrum channels. */
struct sampled_power {
  real_t value[spectrum_channels];
};

/** Return the multipole scaling factor used when splining `channel`.
 * @param channel Spectrum channel index.
 * @param ell Multipole order.
 * @return `ell(ell+1)/(2pi)` for CMB, `ell^4` for PP, or `ell^3` for PT/PE.
 */
static real_t channel_scale(enum spectrum_channel channel, real_t ell) {
  if (channel <= BB) return equation_cl_to_dl(ell);
  real_t cube = ell * ell * ell;
  return channel == PP ? cube * ell : cube;
}

/** Return the smooth fiducial template subtracted before splining scalar TT/EE/TE.
 * @param grid Sampling configuration.
 * @param channel Spectrum channel index.
 * @param ell Multipole order.
 * @return Template power value, or zero when no template applies.
 */
static real_t channel_template(const camb_sampling_t* grid, enum spectrum_channel channel, int ell) {
  if (grid->mode != CAMB_SCALAR || grid->omit_cl_template || channel > TE) return 0.;
  angular_power_t reference = camb_unlensed_template(ell);
  if (channel == TT) return reference.tt;
  return channel == EE ? reference.ee : reference.te;
}

/** Integrate tensor or vector angular power spectra with spin-two normalizations.
 * Keeps CAMB's original transfer normalization for CalcTensCls and CalcVecCls.
 * @param grid Sampling configuration (tensor or vector mode).
 * @param transfer Projected transfers `[integration_k.count][ell_count]`.
 * @param power Primordial spectra at each `integration_k` node.
 * @param gr Nonzero to select GR primordial power; zero for LQC.
 * @param sample Output array of `grid->ell_count` sampled power vectors.
 * @return Zero on success, or one on cancellation or invalid primordial power.
 */
static int integrate_spin_power(const camb_sampling_t* grid, const camb_sampled_transfer_t* transfer,
                                const transfer_power_t* power, int gr, struct sampled_power* sample) {
  const camb_axis_t* k = &grid->integration_k;
  size_t n = grid->ell_count;
  int tensor = grid->mode == CAMB_TENSOR;
  for (size_t i = 0; i < k->count; ++i) {
    if (camb_cancelled()) return 1;
    real_t primordial =
        tensor ? (gr ? power[i].gr_tensor : power[i].tensor) : (gr ? power[i].gr_scalar : power[i].scalar);
    if (!(primordial >= 0.) || !real_isfinite(primordial)) return 1;
    real_t weight =
        grid->spatial_curvature == 0.
            ? primordial * k->widths[i] / k->points[i]
            : primordial * equation_cmb_mode_weight(k->points[i], k->widths[i], grid->spatial_curvature, tensor);
    real_t order = grid->spatial_curvature > 0.
                       ? equation_closed_harmonic(k->points[i] / real_sqrt(grid->spatial_curvature))
                       : INFINITY;
    for (size_t j = 0; j < n; ++j) {
      if (grid->ell[j] >= order) break;
      const camb_sampled_transfer_t* row = transfer + i * n + j;
      real_t* sum = sample[j].value;
      sum[TT] += weight * row->temperature * row->temperature;
      sum[EE] += weight * row->electric * row->electric;
      sum[BB] += weight * row->magnetic * row->magnetic;
      sum[TE] += weight * row->temperature * row->electric;
    }
  }
  const real_t normalization = tensor ? MATH_QUARTER_PI : MATH_EIGHTH_PI;
  for (size_t j = 0; j < n; ++j) {
    real_t ell = grid->ell[j], angular = equation_ell_factor(ell);
    real_t spin = equation_spin_two_factor(ell);
    real_t temperature_weight = tensor ? angular * spin : angular;
    real_t polarization_weight = tensor ? 1. : spin;
    real_t* sum = sample[j].value;
    sum[TT] *= normalization * temperature_weight;
    sum[EE] *= normalization * polarization_weight;
    sum[BB] *= normalization * polarization_weight;
    sum[TE] *= normalization * equation_spin_two_norm(ell);
  }
  return 0;
}

/** Integrate scalar, tensor, or vector angular power at the sampled multipoles.
 * @param grid Sampling configuration.
 * @param transfer Projected transfers `[integration_k.count][ell_count]`.
 * @param power Primordial spectra at each `integration_k` node.
 * @param gr Nonzero to select GR primordial power and `gr_phi`; zero for LQC.
 * @param sample Output array of `grid->ell_count` sampled power vectors.
 * @return Zero on success, or one on cancellation, invalid power, or nonfinite result.
 */
static int integrate_power(const camb_sampling_t* grid, const camb_sampled_transfer_t* transfer,
                           const transfer_power_t* power, int gr, struct sampled_power* sample) {
  const camb_axis_t* k = &grid->integration_k;
  size_t n = grid->ell_count;
  for (size_t j = 0; j < n; ++j) sample[j] = (struct sampled_power){0};
  if (grid->mode != CAMB_SCALAR) return integrate_spin_power(grid, transfer, power, gr, sample);
  for (size_t i = 0; i < k->count; ++i) {
    if (camb_cancelled()) return 1;
    real_t primordial = gr ? power[i].gr_scalar : power[i].scalar;
    if (!(primordial > 0.) || !real_isfinite(primordial)) return 1;
    real_t amplitude = real_sqrt(primordial) *
                       real_sqrt(equation_cmb_mode_weight(k->points[i], k->widths[i], grid->spatial_curvature, 0));
    real_t order = grid->spatial_curvature > 0.
                       ? equation_closed_harmonic(k->points[i] / real_sqrt(grid->spatial_curvature))
                       : INFINITY;
    for (size_t j = 0; j < n; ++j) {
      if (grid->ell[j] >= order) break;
      const camb_sampled_transfer_t* row = transfer + i * n + j;
      real_t t = amplitude * row->temperature, e = amplitude * row->electric;
      real_t p = amplitude * (gr ? row->gr_phi : row->phi);
      real_t* sum = sample[j].value;
      sum[TT] += t * t;
      sum[EE] += e * e;
      sum[TE] += t * e;
      sum[PP] += p * p;
      sum[PT] += p * t;
      sum[PE] += p * e;
    }
  }
  for (size_t j = 0; j < n; ++j) {
    real_t spin = equation_spin_two_norm(grid->ell[j]);
    real_t* sum = sample[j].value;
    sum[EE] *= spin * spin;
    sum[TE] *= spin;
    sum[PE] *= spin;
    for (int channel = TT; channel < spectrum_channels; ++channel) {
      sum[channel] *= MATH_FOUR_PI;
      if (!real_isfinite(sum[channel])) return 1;
    }
  }
  return 0;
}

/** Interpolate sampled spectra to every integer multipole from 2 to `grid->lmax`.
 * Subtracts the smooth fiducial model only for scalar TT, EE, and TE.
 * @param grid Sampling configuration.
 * @param sample Sampled spectra at `grid->ell`.
 * @param work Scratch buffer of length `3 * grid->ell_count`.
 * @param full Output array indexed directly by integer `ell` up to `grid->lmax`.
 * @return Zero on success, or one on spline failure.
 */
static int interpolate_power(const camb_sampling_t* grid, const struct sampled_power* sample, real_t* work,
                             struct sampled_power* full) {
  size_t count = grid->ell_count;
  real_t *axis = work, *value = axis + count, *second = value + count;
  for (size_t j = 0; j < count; ++j) {
    axis[j] = grid->ell[j];
    full[grid->ell[j]] = sample[j];
  }
  if (count == (size_t)grid->lmax - 1) return 0;
  int channels = grid->mode == CAMB_SCALAR ? spectrum_channels : PP;
  for (int channel = TT; channel < channels; ++channel) {
    if (channel == BB && grid->mode == CAMB_SCALAR) continue;
    for (size_t j = 0; j < count; ++j)
      value[j] =
          sample[j].value[channel] * channel_scale(channel, axis[j]) - channel_template(grid, channel, grid->ell[j]);
    if (camb_natural_spline(axis, value, count, second)) return 1;
    for (size_t j = 1; j < count; ++j) {
      real_t width = axis[j] - axis[j - 1];
      for (int ell = grid->ell[j - 1] + 1; ell < grid->ell[j]; ++ell) {
        real_t f = (ell - axis[j - 1]) / width;
        real_t delta = equation_spline_value(width, f, value[j - 1], value[j], second[j - 1], second[j]);
        full[ell].value[channel] = (delta + channel_template(grid, channel, ell)) / channel_scale(channel, ell);
      }
    }
  }
  return 0;
}

/** Convert and store one multipole's LQC or GR spectra into output records.
 * @param power Unscaled angular spectra at `ell`.
 * @param ell Multipole order.
 * @param temperature CMB monopole temperature in kelvin.
 * @param gr Nonzero to populate GR fields; zero to initialize LQC fields.
 * @param primary Output CMB spectrum record (dimensionless C_ell, D_ell in uK^2).
 * @param lens Optional lensing power record (dimensionless), or NULL.
 * @return Zero on success, or one on nonfinite power or invalid BB or potential power.
 */
static int save_power(const struct sampled_power* power, int ell, real_t temperature, int gr, angular_result_t* primary,
                      camb_lensing_power_t* lens) {
  const real_t* cl = power->value;
  real_t conversion = equation_temperature_dl_factor(ell, temperature);
  angular_power_t raw = {.tt = cl[TT], .ee = cl[EE], .te = cl[TE], .bb = cl[BB]};
  angular_power_t dl = {
      .tt = raw.tt * conversion, .ee = raw.ee * conversion, .te = raw.te * conversion, .bb = raw.bb * conversion};
  if (!real_isfinite(dl.bb) || raw.bb < 0. || !real_isfinite(dl.tt) || !real_isfinite(dl.ee) || !real_isfinite(dl.te) ||
      !real_isfinite(cl[PP]) || !real_isfinite(cl[PT]) || !real_isfinite(cl[PE]) || cl[PP] < 0.)
    return 1;
  if (gr) {
    primary->gr_cl = raw;
    primary->gr_dl = dl;
    if (!lens) return 0;
    lens->gr_phi_phi = cl[PP];
    lens->cross.gr_phi_t = cl[PT];
    lens->cross.gr_phi_e = cl[PE];
  } else {
    *primary = (angular_result_t){
        .ell = ell, .lqc_cl = raw, .lqc_dl = dl, .grid_change = NAN, .gr_grid_change = NAN, .model_change = NAN};
    if (!lens) return 0;
    *lens = (camb_lensing_power_t){.lqc_phi_phi = cl[PP],
                                   .grid_change = NAN,
                                   .gr_grid_change = NAN,
                                   .cross = {.lqc_phi_t = cl[PT], .lqc_phi_e = cl[PE]}};
  }
  return 0;
}

/** Validate output buffers, temperature, and endpoint multipoles for spectra integration.
 * @param grid Sampling configuration.
 * @param power Primordial power array pointer.
 * @param temperature CMB temperature in kelvin.
 * @param spectra Output CMB spectra pointer.
 * @param lensing Output lensing spectra pointer (required for scalar mode).
 * @return Nonzero if valid, zero otherwise.
 */
static int valid_power_request(const camb_sampling_t* grid, const transfer_power_t* power, real_t temperature,
                               const angular_result_t* spectra, const camb_lensing_power_t* lensing) {
  return power && spectra && (grid->mode != CAMB_SCALAR || lensing) && temperature > 0. && real_isfinite(temperature) &&
         grid->ell[0] == 2 && grid->ell[grid->ell_count - 1] == grid->lmax;
}

/** Integrate both LQC and GR spectra for a transfer block.
 * @param grid Sampling configuration (or multipole block view).
 * @param transfer Projected transfers for `grid`.
 * @param power Primordial spectra at each `integration_k` node.
 * @param sample Output array holding LQC followed by GR at `model_stride`.
 * @param model_stride Offset between LQC and GR entries in `sample`.
 * @return Zero on success, or one if either integration fails.
 */
static int integrate_pair(const camb_sampling_t* grid, const camb_sampled_transfer_t* transfer,
                          const transfer_power_t* power, struct sampled_power* sample, size_t model_stride) {
  return integrate_power(grid, transfer, power, 0, sample) ||
         integrate_power(grid, transfer, power, 1, sample + model_stride);
}

/** Spline sampled LQC and GR spectra onto all integer multipoles and store results.
 * @param grid Sampling configuration.
 * @param sample Array of `2 * grid->ell_count` sampled spectra (LQC then GR).
 * @param temperature CMB temperature in kelvin.
 * @param spectra Output array of `lmax - 1` CMB spectra starting at `ell == 2`.
 * @param lensing Output array of `lmax - 1` lensing spectra (scalar mode), or NULL.
 * @return Zero on success, or one on allocation, spline, or validation failure.
 */
static int finish_spectra(const camb_sampling_t* grid, const struct sampled_power* sample, real_t temperature,
                          angular_result_t* spectra, camb_lensing_power_t* lensing) {
  struct sampled_power* full = calloc((size_t)grid->lmax + 1, sizeof *full);
  real_t* work = malloc(3 * grid->ell_count * sizeof *work);
  int failed = 1;
  if (!full || !work) goto done;
  for (int gr = 0; gr <= 1; ++gr) {
    if (interpolate_power(grid, sample + gr * grid->ell_count, work, full)) goto done;
    for (int ell = 2; ell <= grid->lmax; ++ell) {
      /* With both CMB flags off, CAMB projects only the window time range.
       * Its templated interpolation can give signed residuals in the unused
       * primary columns. Retain them only in this tracer-only mode. */
      int late_only = grid->windows && grid->windows->omit_cmb && grid->windows->omit_cmb_lensing;
      if (!late_only && (full[ell].value[TT] < 0. || full[ell].value[EE] < 0.)) goto done;
      if (save_power(full + ell, ell, temperature, gr, spectra + ell - 2,
                     grid->mode == CAMB_SCALAR ? lensing + ell - 2 : NULL))
        goto done;
    }
  }
  failed = 0;
done:
  free(full);
  free(work);
  return failed;
}

int camb_sampled_spectra(const camb_sampling_t* grid, const camb_sampled_transfer_t* transfer,
                         const transfer_power_t* power, real_t temperature, angular_result_t* spectra,
                         camb_lensing_power_t* lensing) {
  if (!valid_projection_grid(grid) || !transfer || !valid_power_request(grid, power, temperature, spectra, lensing))
    return 1;
  struct sampled_power* sample = malloc(2 * grid->ell_count * sizeof *sample);
  int failed = !sample || integrate_pair(grid, transfer, power, sample, grid->ell_count) ||
               finish_spectra(grid, sample, temperature, spectra, lensing);
  free(sample);
  return failed;
}

/** Choose the number of multipoles projected per block within a 256 MiB budget.
 * Accounts for the transfer matrix and both Bessel tables; source splines are shared.
 * @param grid Sampling configuration.
 * @param channels Additional window transfer channels per mode and order.
 * @return Positive block size in multipole orders.
 */
static size_t projection_block_size(const camb_sampling_t* grid, size_t channels) {
  const size_t workspace_bytes = 256U * 1024U * 1024U;
  const size_t per_order = grid->integration_k.count * (sizeof(camb_sampled_transfer_t) + channels * sizeof(real_t)) +
                           grid->bessel.count * (2 * sizeof(real_t));
  size_t count = workspace_bytes / per_order;
  return count ? count : 1;
}

int camb_project_sampled_spectra(const camb_sampling_t* grid, const camb_sampled_transfer_t* sources,
                                 const transfer_power_t* power, real_t temperature, unsigned workers, size_t block_size,
                                 angular_result_t* spectra, camb_lensing_power_t* lensing) {
  return camb_project_sampled_observables(grid, sources, power, temperature, workers, block_size, spectra, lensing,
                                          NULL);
}

int camb_project_sampled_observables(const camb_sampling_t* grid, const camb_sampled_transfer_t* sources,
                                     const transfer_power_t* power, real_t temperature, unsigned workers,
                                     size_t block_size, angular_result_t* spectra, camb_lensing_power_t* lensing,
                                     camb_local_bispectrum_t* local) {
  return camb_project_window_covariance(grid, sources, power, temperature, workers, block_size, spectra, lensing, local,
                                        NULL);
}

int camb_project_window_covariance(const camb_sampling_t* grid, const camb_sampled_transfer_t* sources,
                                   const transfer_power_t* power, real_t temperature, unsigned workers,
                                   size_t block_size, angular_result_t* spectra, camb_lensing_power_t* lensing,
                                   camb_local_bispectrum_t* local, const camb_window_request_t* request) {
  if (!valid_source_data(grid, sources) || !valid_power_request(grid, power, temperature, spectra, lensing)) return 1;
  const camb_window_sources_t* windows = request ? request->sources : NULL;
  if (request && (!windows || windows->grid != grid || windows->channels > 4 * CAMB_MAX_WINDOWS)) return 1;
  if (!block_size) block_size = projection_block_size(grid, windows ? windows->channels : 0);
  if (block_size > grid->ell_count) block_size = grid->ell_count;
  camb_sampling_t block = *grid;
  block.ell_count = block_size;
  camb_window_projection_t projection = {0};
  if (windows && camb_window_projection_init(&projection, windows, block_size, request->amplitude)) return 1;
  struct projection_job job = {.grid = &block, .sources = sources, .windows = windows ? &projection : NULL};
  job.out = malloc(grid->integration_k.count * block_size * sizeof *job.out);
  struct sampled_power* sample = malloc(2 * grid->ell_count * sizeof *sample);
  int failed = 1;
  if (!job.out || !sample || prepare_projection(&job, workers)) goto done;
  for (size_t start = 0; start < grid->ell_count; start += block_size) {
    block.ell = grid->ell + start;
    size_t remaining = grid->ell_count - start;
    block.ell_count = remaining < block_size ? remaining : block_size;
    if (camb_cancelled() || project_orders(&job, workers) ||
        integrate_pair(&block, job.out, power, sample + start, grid->ell_count) ||
        (windows && camb_window_covariance_block(&projection, job.out, power, start, block.ell_count, workers)) ||
        (local && camb_local_bispectrum_block(local, &block, job.out, job.bessel, job.bessel_second, workers)))
      goto done;
  }
  if (windows && grid->windows->limber) {
    if (camb_window_limber_spectra(&projection, request, sources, job.second, workers)) goto done;
    for (size_t j = 0; j < grid->ell_count; ++j) {
      if (!camb_window_limber_field(grid, CAMB_FIELD_P, grid->ell[j])) continue;
      for (size_t gr = 0; gr <= 1; ++gr) {
        size_t index = gr * grid->ell_count + j;
        sample[index].value[PP] = projection.limber_phi[index];
        /* CalcLimberScalCls supplies PP only in the scalar lensing table.
         * The full covariance keeps the direct T and E cross correlations. */
        sample[index].value[PT] = sample[index].value[PE] = 0.;
      }
    }
  }
  failed = finish_spectra(grid, sample, temperature, spectra, lensing) ||
           (windows && camb_window_covariance_write(&projection, spectra, request->sink));
done:
  camb_window_projection_release(&projection);
  release_projection(&job);
  free(job.out);
  free(sample);
  return failed;
}
