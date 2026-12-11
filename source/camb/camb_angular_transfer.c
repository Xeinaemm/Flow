/* Source interpolation and line-of-sight integration, CAMB 1.6.6.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_angular_transfer.h>
#include <camb/camb_bessel.h>
#include <camb/camb_curved_projection.h>
#include <camb/camb_lensing.h>
#include <camb/camb_parallel.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>

struct projection_job {
  const camb_sampling_t* grid;
  const camb_sampled_transfer_t* sources;
  camb_sampled_transfer_t *second, *out;
  real_t *bessel, *bessel_second;
};

/* Fit a row of source vectors across q (pitch nt) or time (pitch 1).
 * Work holds twice the axis length and can be reused on the next row. */
static int fit_sources(const camb_axis_t* axis, size_t pitch, int scalar, const camb_sampled_transfer_t* sources,
                       camb_sampled_transfer_t* second, real_t* work) {
  enum { temperature, electric, third, gr_phi, scalar_fields };
  int fields = scalar ? scalar_fields : gr_phi;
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

static int source_splines(const void* context, size_t first, size_t stride) {
  const struct projection_job* job = context;
  const camb_sampling_t* grid = job->grid;
  size_t nt = grid->time.count;
  real_t* work = malloc(2 * grid->source_k.count * sizeof *work);
  if (!work) return 1;
  int failed = 0;
  for (size_t t = first; t < nt; t = camb_stage_next(t, stride)) {
    failed = fit_sources(&grid->source_k, nt, grid->mode == CAMB_SCALAR, job->sources + t, job->second + t, work);
    if (failed) break;
  }
  free(work);
  return failed;
}

static size_t interval(const camb_axis_t* axis, real_t argument) {
  return camb_spline_interval(axis->points, axis->count, argument);
}

struct projection_sample {
  camb_sampled_transfer_t source;
  size_t radial_index;
  real_t left, right, curvature_left, curvature_right;
};

/* Curved models reuse the physical source at a knot. Only flat models
 * fold the time weights into table interpolation at this stage. */
static void prepare_samples(const struct projection_job* job, real_t q, struct projection_sample* point,
                            camb_sampled_transfer_t* curved) {
  const camb_sampling_t* grid = job->grid;
  const camb_axis_t *k = &grid->source_k, *time = &grid->time, *bessel = &grid->bessel;
  size_t nt = time->count;
  real_t today = time->points[nt - 1];
  size_t lo = interval(k, q);
  real_t width = k->points[lo + 1] - k->points[lo];
  real_t f = (q - k->points[lo]) / width;
  for (size_t t = 0; t < nt; ++t) {
    camb_sampled_transfer_t* source = curved ? curved + t : &point[t].source;
    size_t i = lo * nt + t;
    real_t x = q * (today - time->points[t]);
    if ((curved && !t) || x <= data.camb_sampling.projection_minimum_phase ||
        (grid->mode != CAMB_SCALAR && q * time->points[t] >= grid->source_cutoff))
      *source = (camb_sampled_transfer_t){0};
    else {
      const camb_sampled_transfer_t *s = job->sources + i, *d = job->second + i;
#define INTERPOLATE(member) equation_spline_value(width, f, s[0].member, s[nt].member, d[0].member, d[nt].member)
      *source = (camb_sampled_transfer_t){.temperature = INTERPOLATE(temperature),
                                          .electric = INTERPOLATE(electric),
                                          .third = INTERPOLATE(third),
                                          .gr_phi = grid->mode == CAMB_SCALAR ? INTERPOLATE(gr_phi) : 0.};
#undef INTERPOLATE
    }
    if (curved) continue;
    struct projection_sample* p = point + t;
    size_t b = interval(bessel, x);
    real_t step = bessel->points[b + 1] - bessel->points[b];
    real_t left = (bessel->points[b + 1] - x) / step;
    real_t right = 1. - left;
    p->radial_index = b;
    p->left = left * time->widths[t];
    p->right = right * time->widths[t];
    p->curvature_left = (left * left - 1.) * p->left * step * step / 6.;
    p->curvature_right = (right * right - 1.) * p->right * step * step / 6.;
  }
}

/* Interpolate the lensing source at q chi = ell+1/2. Keep the two
 * primordial solutions separate when their nonlinear corrections differ. */
static void limber(const camb_axis_t* time, const struct projection_sample* point, real_t q, int ell,
                   camb_sampled_transfer_t* transfer) {
  real_t today = time->points[time->count - 1];
  real_t order = ell + REAL_C(.5), eta = today - order / q;
  transfer->phi = transfer->gr_phi = 0.;
  if (eta <= time->points[0] || eta >= today) return;
  size_t i = interval(time, eta);
  real_t f = (eta - time->points[i]) / (time->points[i + 1] - time->points[i]);
  real_t factor = (data.math.sqrt_half_pi / real_sqrt(order)) / q;
  const camb_sampled_transfer_t *lo = &point[i].source, *hi = &point[i + 1].source;
  transfer->phi = factor * equation_linear(lo->phi, hi->phi, f);
  transfer->gr_phi = factor * equation_linear(lo->gr_phi, hi->gr_phi, f);
}

/* Reuse the Bessel interpolation coefficients for every ell at fixed q.
 * The time bounds are the lower knot of each CAMB integration endpoint. */
static camb_sampled_transfer_t project_order(const struct projection_job* job, const struct projection_sample* point,
                                             real_t q, size_t index) {
  const camb_sampling_t* grid = job->grid;
  const camb_axis_t* time = &grid->time;
  real_t today = time->points[time->count - 1], boost = grid->accuracy;
  int ell = grid->ell[index];
  real_t first = real_fmax(time->points[1], today - data.cmb_projection.bessel_time_window * ell * boost / q);
  real_t last = real_fmin(today, today - camb_bessel_cutoff(ell) / q);
  real_t cutoff =
      real_fmax(ell, data.cmb_projection.bessel_phase_floor_ell) * data.cmb_projection.bessel_phase_per_ell * boost;
  int scalar = grid->mode == CAMB_SCALAR;
  int direct = !scalar || q * today < cutoff;
  camb_sampled_transfer_t sum = {0};
  if (last < time->points[1]) return sum;
  if (direct) {
    size_t base = index * grid->bessel.count;
    const real_t *radial = job->bessel + base, *second = job->bessel_second + base;
    if (!scalar) last = real_fmin(last, grid->source_cutoff / q);
    size_t lo = interval(time, first), hi = interval(time, last);
    for (size_t t = lo; t <= hi; ++t) {
      const struct projection_sample* p = point + t;
      size_t b = p->radial_index;
      real_t weight = p->left * radial[b] + p->right * radial[b + 1] + p->curvature_left * second[b] +
                      p->curvature_right * second[b + 1];
      sum.temperature += weight * p->source.temperature;
      sum.electric += weight * p->source.electric;
      sum.third += weight * p->source.third;
      if (scalar) sum.gr_phi += weight * p->source.gr_phi;
    }
  }
  if (scalar && (!direct || (unsigned)ell >= grid->limber_phi_lmin)) limber(time, point, q, ell, &sum);
  return sum;
}

static int project_modes(const void* context, size_t first, size_t stride) {
  const struct projection_job* job = context;
  const camb_sampling_t* grid = job->grid;
  size_t nt = grid->time.count;
  real_t today = grid->time.points[nt - 1];
  struct projection_sample* samples = malloc(nt * sizeof *samples);
  if (!samples) return 1;
  for (size_t i = first; i < grid->integration_k.count; i = camb_stage_next(i, stride)) {
    real_t q = grid->integration_k.points[i];
    real_t phase = q * today;
    real_t limit = real_round(phase) < data.camb_sampling.bessel_low_phase
                       ? data.camb_sampling.bessel_low_order
                       : real_round(phase + data.camb_sampling.bessel_phase_margin * data.math.pi);
    prepare_samples(job, q, samples, NULL);
    for (size_t j = 0; j < grid->ell_count; ++j) {
      camb_sampled_transfer_t* out = job->out + i * grid->ell_count + j;
      if (grid->ell[j] > limit)
        *out = (camb_sampled_transfer_t){0};
      else
        *out = project_order(job, samples, q, j);
      if (camb_cancelled() || !real_isfinite(out->temperature) || !real_isfinite(out->electric) ||
          !real_isfinite(out->third) || !real_isfinite(out->gr_phi)) {
        free(samples);
        return 1;
      }
    }
  }
  free(samples);
  return 0;
}

static int project_curved_modes(const void* context, size_t first, size_t stride) {
  const struct projection_job* job = context;
  const camb_sampling_t* grid = job->grid;
  size_t nt = grid->time.count;
  camb_sampled_transfer_t* row = calloc(2 * nt, sizeof *row);
  real_t* work = malloc(2 * nt * sizeof *work);
  int failed = !row || !work;
  for (size_t i = first; !failed && i < grid->integration_k.count; i = camb_stage_next(i, stride)) {
    real_t q = grid->integration_k.points[i];
    prepare_samples(job, q, NULL, row);
    failed = fit_sources(&grid->time, 1, grid->mode == CAMB_SCALAR, row, row + nt, work) ||
             camb_project_curved_mode(grid, q, row, row + nt, job->out + i * grid->ell_count);
  }
  free(row);
  free(work);
  return failed;
}

static int valid_projection_grid(const camb_sampling_t* grid) {
  if (!camb_multipoles_valid(grid) ||
      (grid->mode != CAMB_SCALAR && grid->mode != CAMB_TENSOR && grid->mode != CAMB_VECTOR) ||
      grid->integration_k.count > ANGULAR_GRID_MAX_NODES || !camb_axis_valid(&grid->integration_k, 1) ||
      grid->integration_k.points[0] <= 0.)
    return 0;
  if (!real_isfinite(grid->spatial_curvature) || (grid->spatial_curvature != 0. && grid->mode == CAMB_VECTOR)) return 0;
  if (grid->spatial_curvature > 0.) {
    real_t inverse_radius = real_sqrt(grid->spatial_curvature);
    for (size_t i = 0; i < grid->integration_k.count; ++i)
      if (!real_isfinite(equation_closed_harmonic(grid->integration_k.points[i] / inverse_radius))) return 0;
  }
  return 1;
}

static int valid_source_data(const camb_sampling_t* grid, const camb_sampled_transfer_t* sources) {
  if (!sources || !camb_source_grid_valid(grid) || !valid_projection_grid(grid)) return 0;
  if (grid->spatial_curvature != 0.)
    return !grid->bessel.count && grid->transverse_distance > 0. && real_isfinite(grid->transverse_distance) &&
           camb_time_regions_valid(grid);
  return grid->bessel.count <= SIZE_MAX / (2 * sizeof(real_t)) / grid->ell_count && camb_axis_valid(&grid->bessel, 0);
}

static void release_projection(struct projection_job* job) {
  free(job->second);
  free(job->bessel);
  free(job->bessel_second);
}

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

/* CAMB integrates on the dense k grid at selected multipoles.
 * Its interpolation variables are D_ell for the CMB and ell^4 C_pp or
 * ell^3 C_pX for the potential, before the final output unit conversion. */
enum spectrum_channel { TT, EE, TE, BB, PP, PT, PE, spectrum_channels };
struct sampled_power {
  real_t value[spectrum_channels];
};

static real_t channel_scale(enum spectrum_channel channel, real_t ell) {
  if (channel <= BB) return equation_cl_to_dl(ell);
  real_t cube = ell * ell * ell;
  return channel == PP ? cube * ell : cube;
}

static real_t channel_template(const camb_sampling_t* grid, enum spectrum_channel channel, int ell) {
  if (grid->mode != CAMB_SCALAR || grid->omit_cl_template || channel > TE) return 0.;
  angular_power_t reference = camb_unlensed_template(ell);
  if (channel == TT) return reference.tt;
  return channel == EE ? reference.ee : reference.te;
}

/* CalcTensCls and CalcVecCls use distinct temperature and
 * polarization spin weights. Keep these transfers in their original
 * normalization so they can be checked against CAMB before integration. */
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
  const real_t normalization = tensor ? data.math.quarter_pi : data.math.eighth_pi;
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
      sum[channel] *= data.math.four_pi;
      if (!real_isfinite(sum[channel])) return 1;
    }
  }
  return 0;
}

/* Subtract the smooth fiducial model only for TT, EE and TE. Adding it
 * back after interpolation preserves the acoustic peaks between samples. */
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

static int save_power(const struct sampled_power* power, int ell, real_t temperature, int gr, angular_result_t* primary,
                      camb_lensing_power_t* lens) {
  const real_t* cl = power->value;
  real_t conversion = equation_temperature_dl_factor(ell, temperature);
  angular_power_t raw = {.tt = cl[TT], .ee = cl[EE], .te = cl[TE], .bb = cl[BB]};
  angular_power_t dl = {
      .tt = raw.tt * conversion, .ee = raw.ee * conversion, .te = raw.te * conversion, .bb = raw.bb * conversion};
  if (!real_isfinite(dl.bb) || raw.bb < 0. || !real_isfinite(dl.tt) || !real_isfinite(dl.ee) || !real_isfinite(dl.te) ||
      !real_isfinite(cl[PP]) || !real_isfinite(cl[PT]) || !real_isfinite(cl[PE]) || raw.tt < 0. || raw.ee < 0. ||
      cl[PP] < 0.)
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

static int valid_power_request(const camb_sampling_t* grid, const transfer_power_t* power, real_t temperature,
                               const angular_result_t* spectra, const camb_lensing_power_t* lensing) {
  return power && spectra && (grid->mode != CAMB_SCALAR || lensing) && temperature > 0. && real_isfinite(temperature) &&
         grid->ell[0] == 2 && grid->ell[grid->ell_count - 1] == grid->lmax;
}

static int integrate_pair(const camb_sampling_t* grid, const camb_sampled_transfer_t* transfer,
                          const transfer_power_t* power, struct sampled_power* sample, size_t model_stride) {
  return integrate_power(grid, transfer, power, 0, sample) ||
         integrate_power(grid, transfer, power, 1, sample + model_stride);
}

static int finish_spectra(const camb_sampling_t* grid, const struct sampled_power* sample, real_t temperature,
                          angular_result_t* spectra, camb_lensing_power_t* lensing) {
  struct sampled_power* full = calloc((size_t)grid->lmax + 1, sizeof *full);
  real_t* work = malloc(3 * grid->ell_count * sizeof *work);
  int failed = 1;
  if (!full || !work) goto done;
  for (int gr = 0; gr <= 1; ++gr) {
    if (interpolate_power(grid, sample + gr * grid->ell_count, work, full)) goto done;
    for (int ell = 2; ell <= grid->lmax; ++ell)
      if (save_power(full + ell, ell, temperature, gr, spectra + ell - 2,
                     grid->mode == CAMB_SCALAR ? lensing + ell - 2 : NULL))
        goto done;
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

/* Limit the two Bessel tables and the transfer matrix together. Source
 * splines span k and time only, so all blocks can share the same fit. */
static size_t projection_block_size(const camb_sampling_t* grid) {
  const size_t workspace_bytes = 256U * 1024U * 1024U;
  const size_t per_order =
      grid->integration_k.count * sizeof(camb_sampled_transfer_t) + grid->bessel.count * (2 * sizeof(real_t));
  size_t count = workspace_bytes / per_order;
  return count ? count : 1;
}

int camb_project_sampled_spectra(const camb_sampling_t* grid, const camb_sampled_transfer_t* sources,
                                 const transfer_power_t* power, real_t temperature, unsigned workers, size_t block_size,
                                 angular_result_t* spectra, camb_lensing_power_t* lensing) {
  if (!valid_source_data(grid, sources) || !valid_power_request(grid, power, temperature, spectra, lensing)) return 1;
  if (!block_size) block_size = projection_block_size(grid);
  if (block_size > grid->ell_count) block_size = grid->ell_count;
  camb_sampling_t block = *grid;
  block.ell_count = block_size;
  struct projection_job job = {.grid = &block, .sources = sources};
  job.out = malloc(grid->integration_k.count * block_size * sizeof *job.out);
  struct sampled_power* sample = malloc(2 * grid->ell_count * sizeof *sample);
  int failed = 1;
  if (!job.out || !sample || prepare_projection(&job, workers)) goto done;
  for (size_t start = 0; start < grid->ell_count; start += block_size) {
    block.ell = grid->ell + start;
    size_t remaining = grid->ell_count - start;
    block.ell_count = remaining < block_size ? remaining : block_size;
    if (camb_cancelled() || project_orders(&job, workers) ||
        integrate_pair(&block, job.out, power, sample + start, grid->ell_count))
      goto done;
  }
  failed = finish_spectra(grid, sample, temperature, spectra, lensing);
done:
  release_projection(&job);
  free(job.out);
  free(sample);
  return failed;
}
