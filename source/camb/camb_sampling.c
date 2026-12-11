/* Angular and matter grids from CAMB 1.6.6 cmbmain.f90, results.f90,
 * bessels.f90 and ForUtils RangeUtils.f90. Copyright 2000-2025 Antony Lewis and
 * Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_sampling.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* The scalar CMB ranges are contiguous. Only reionization overlaps the
 * late-time range, so split it out when it requests finer time spacing. */
enum { maximum_sections = 5 };

typedef struct {
  real_t begin, step;
  size_t intervals;
  int logarithmic;
} section_t;

typedef struct {
  section_t sections[maximum_sections];
  size_t used, intervals;
  real_t end;
} mesh_t;

static int extend(mesh_t* mesh, real_t limit, real_t spacing, int logarithmic) {
  real_t begin = mesh->end;
  if (begin == limit) return 0;
  if (!(limit > begin && spacing > 0.) || !real_isfinite(spacing) || mesh->used == maximum_sections ||
      (logarithmic && begin <= 0.))
    return 1;
  real_t length = logarithmic ? real_log(limit / begin) : limit - begin;
  real_t steps = length / spacing + 1. - data.camb_sampling.rounding_tolerance;
  if (!real_isfinite(steps) || steps >= (real_t)(SIZE_MAX / sizeof(real_t) - mesh->intervals)) return 1;
  size_t count = (size_t)real_fmax(1., steps);
  mesh->sections[mesh->used++] = (section_t){begin, length / count, count, logarithmic};
  mesh->intervals += count;
  mesh->end = limit;
  return 0;
}

static int fill(const mesh_t* mesh, size_t limit, int weights, camb_axis_t* axis) {
  if (!mesh->intervals || mesh->intervals >= limit) return 1;
  size_t count = mesh->intervals + 1;
  axis->count = count;
  axis->points = malloc(count * sizeof *axis->points);
  if (!axis->points) return 1;
  real_t* x = axis->points;
  size_t index = 0;
  for (size_t i = 0; i < mesh->used; ++i) {
    const section_t* s = mesh->sections + i;
    for (size_t j = 0; j < s->intervals; ++j) {
      real_t offset = j * s->step;
      x[index++] = s->logarithmic ? s->begin * real_exp(offset) : s->begin + offset;
    }
  }
  x[index] = mesh->end;
  for (size_t i = 1; i < count; ++i)
    if (!(x[i] > x[i - 1])) return 1;
  if (weights) {
    axis->widths = malloc(count * sizeof *axis->widths);
    if (!axis->widths) return 1;
    for (size_t i = 0; i < count; ++i) axis->widths[i] = equation_trapezoid_width(x, count, i, 1);
  }
  return 0;
}

/* CAMB evolves distinct integer harmonics in a closed universe. The first
 * physical mode is always included, even on an otherwise coarse grid. */
static int closed_source_modes(camb_axis_t* axis, real_t spacing) {
  real_t previous = CAMB_FIRST_CLOSED_MODE;
  axis->points[0] = previous * spacing;
  size_t used = 1;
  for (size_t i = 1; i < axis->count; ++i) {
    real_t nu = real_round(axis->points[i] / spacing);
    if (nu > previous) {
      axis->points[used++] = nu * spacing;
      previous = nu;
    }
  }
  axis->count = used;
  return !camb_axis_valid(axis, 0);
}

/* SetClosedkValuesFromArr uses full widths at both endpoints before
 * quantizing the step. The first quadrature bin spans exactly one mode. */
static real_t harmonic_stride(const camb_axis_t* axis, size_t i, real_t spacing) {
  real_t width = axis->widths[i];
  if (!i || i == axis->count - 1) width *= 2.;
  return real_fmax(1., real_floor(width / spacing + data.camb_sampling.closed_stride_margin));
}

static int closed_integration_modes(camb_axis_t* axis, real_t spacing, real_t maximum, int exact) {
  const real_t last = real_round(maximum / spacing);
  const real_t first = CAMB_FIRST_CLOSED_MODE;
  if (!(last > first && real_isfinite(last))) return 1;
  if (!exact && real_round(axis->points[0] / spacing) > first) {
    if (closed_source_modes(axis, spacing)) return 1;
  } else {
    size_t capacity = ANGULAR_GRID_MAX_NODES;
    if (last - first + 1. < capacity) capacity = (size_t)(last - first + 1.);
    real_t* points = malloc(capacity * sizeof *points);
    if (!points) return 1;
    size_t used = 0, index = 0;
    real_t next = first;
    /* Each run of equal strides ends at the first knot of the next run.
     * Keep the stride of the old run for that last interval. */
    for (;;) {
      real_t stride = 1., end = last;
      if (!exact) {
        stride = harmonic_stride(axis, index, spacing);
        while (index < axis->count - 1 && harmonic_stride(axis, index, spacing) == stride) ++index;
        end = real_round(axis->points[index] / spacing);
      }
      while (next <= end) {
        if (used == capacity) {
          free(points);
          return 1;
        }
        points[used++] = next * spacing;
        next += stride;
      }
      if (exact || index == axis->count - 1) break;
    }
    if (used && points[used - 1] < last * spacing) {
      if (used == capacity) {
        free(points);
        return 1;
      }
      points[used++] = last * spacing;
    }
    camb_axis_release(axis);
    axis->points = points;
    axis->count = used;
    if (used < 2) return 1;
    axis->widths = malloc(used * sizeof *axis->widths);
    if (!axis->widths) return 1;
  }
  axis->widths[0] = spacing;
  for (size_t i = 1; i < axis->count; ++i) axis->widths[i] = equation_trapezoid_width(axis->points, axis->count, i, 1);
  axis->widths[axis->count - 1] *= 2.;
  return !camb_axis_valid(axis, 1);
}

/* Evolve a sparse set of modes in radial q, with fine absolute steps around
 * recombination and fine fractional steps on very large scales. */
static int source_axis(const cmb_history_t* history, camb_sampling_t* out, camb_sampling_options_t options) {
  real_t boost = out->accuracy, start = history->times.start;
  real_t distance = out->transverse_distance;
  real_t curvature = out->spatial_curvature;
  real_t log_step = data.camb_sampling.source_log_step / boost;
  if (out->mode != CAMB_SCALAR || !(history->reionization_start_eta > 0.) || options.fast_polarization) {
    log_step *= data.camb_sampling.no_reionization_log_factor;
    if (curvature > 0.) log_step /= data.camb_sampling.closed_log_divisor;
  }
  if (options.fast_reionization) {
    const real_t coarse_log_factor = 2.;
    log_step *= coarse_log_factor;
  }
  real_t linear_step = data.camb_sampling.source_phase_step / start / boost;
  real_t acoustic_step = data.camb_sampling.source_acoustic_step / start / boost;
  if (out->mode != CAMB_SCALAR) {
    log_step *= data.camb_sampling.spin_log_factor;
    linear_step *= data.camb_sampling.spin_linear_factor;
    acoustic_step *= data.camb_sampling.spin_acoustic_factor;
  }
  real_t maximum = out->maximum_phase / distance;
  real_t transition = data.camb_sampling.source_break / start;
  /* rofChi is in curvature-radius units for non-flat models. */
  real_t chi0 = curvature == 0. ? distance : distance * real_sqrt(real_fabs(curvature));
  real_t smooth = 2. * data.camb_sampling.smooth_ell / chi0 * boost;
  if (out->lmax > data.camb_sampling.ell_log_begin && !options.fast_polarization)
    smooth *= data.camb_sampling.source_high_ell_factor;
  smooth = real_fmax(2. * transition, smooth);
  real_t tail = real_log(1. + REAL_C(1.) / (data.camb_sampling.smooth_density * boost * boost));
  mesh_t mesh = {.end = data.camb_sampling.minimum_phase / distance / boost};
  /* SetkValuesForSources always finishes its initial log interval. A
   * short projection can therefore need sparse source knots beyond qmax.
   * Truncating it shifts every knot and changes closed-mode rounding. */
  real_t log_end = linear_step / log_step;
  maximum = real_fmax(maximum, log_end);
  if (extend(&mesh, log_end, log_step, 1) || extend(&mesh, real_fmin(maximum, transition), linear_step, 0) ||
      extend(&mesh, real_fmin(maximum, smooth), acoustic_step, 0) || extend(&mesh, maximum, tail, 1))
    return 1;
  if (fill(&mesh, ANGULAR_GRID_MAX_NODES, 0, &out->source_k)) return 1;
  return curvature > 0. && closed_source_modes(&out->source_k, real_sqrt(curvature));
}

/* SetkValuesForInt uses dq/q in the subsequent power integral, not
 * trapezoids in log(q). The final coarse segment supplies the lensing tail. */
static int integration_axis(real_t today, camb_sampling_t* out) {
  real_t boost = out->accuracy, distance = out->transverse_distance;
  real_t maximum = out->maximum_phase / real_fmax(today, distance);
  real_t curvature = out->spatial_curvature;
  if (curvature > 0. && (curvature > data.camb_sampling.closed_exact_curvature ||
                         distance / today < data.camb_sampling.closed_exact_scale))
    return closed_integration_modes(&out->integration_k, real_sqrt(curvature), maximum, 1);
  real_t logarithmic = real_round(data.camb_sampling.integration_log_steps * boost);
  real_t initial = real_round(data.camb_sampling.integration_linear_steps * boost);
  real_t step = data.camb_sampling.integration_phase_step / distance / boost;
  real_t acoustic_step = data.camb_sampling.integration_acoustic_step / distance / boost;
  real_t tail = real_fmax(data.camb_sampling.integration_phase_floor, REAL_C(2.) * out->lmax) / today;
  mesh_t mesh = {.end = data.camb_sampling.minimum_phase / distance / boost};
  if (extend(&mesh, real_fmin(maximum, logarithmic * step), REAL_C(1.) / logarithmic, 1) ||
      extend(&mesh, real_fmin(maximum, initial * step), step, 0) ||
      extend(&mesh, real_fmin(maximum, tail), acoustic_step, 0) ||
      extend(&mesh, maximum, data.camb_sampling.integration_tail_step / boost, 0))
    return 1;
  if (fill(&mesh, ANGULAR_GRID_MAX_NODES, 1, &out->integration_k)) return 1;
  return curvature > 0. && closed_integration_modes(&out->integration_k, real_sqrt(curvature), maximum, 0);
}

/* The requested late spacing is first rounded to a whole number of
 * intervals. Use that actual spacing on each side of the reionization window.
 */
static int time_axis(const cmb_history_t* history, camb_sampling_t* out) {
  real_t boost = out->accuracy, today = history->background[history->count - 1].eta;
  real_t start = history->times.start, end = history->times.end;
  real_t qmax = out->maximum_phase / out->transverse_distance;
  real_t phase_step = data.camb_sampling.recombination_phase / qmax / boost;
  if (out->spatial_curvature != 0.) phase_step /= data.camb_sampling.curved_recombination_divisor;
  int tensor = out->mode == CAMB_TENSOR;
  real_t resolution = tensor ? data.camb_sampling.tensor_recombination_steps : data.camb_sampling.recombination_steps;
  real_t recombination = real_fmin(phase_step, start / resolution) / boost;
  real_t late = tensor ? real_fmax(start / data.camb_sampling.recombination_steps,
                                   today / data.camb_sampling.tensor_late_steps / boost)
                       : today / data.camb_sampling.late_steps / boost;
  mesh_t mesh = {.end = start};
  if (extend(&mesh, end, recombination, 0)) return 1;
  mesh_t remaining = {.end = end};
  if (extend(&remaining, today, late, 0)) return 1;
  late = remaining.sections[0].step;
  real_t begin = real_fmax(end, history->reionization_start_eta);
  real_t finish = history->reionization_end_eta;
  real_t reionization = (finish - begin) / real_floor(data.camb_sampling.reionization_steps * boost);
  if (reionization > 0. && reionization < late &&
      (extend(&mesh, begin, late, 0) || extend(&mesh, finish, reionization, 0)))
    return 1;
  if (extend(&mesh, today, late, 0) || mesh.used > CAMB_TIME_REGIONS) return 1;
  size_t end_index = 0;
  out->time_region_count = mesh.used;
  for (size_t i = 0; i < mesh.used; ++i) {
    end_index += mesh.sections[i].intervals;
    out->time_region_end[i] = end_index;
  }
  return fill(&mesh, ANGULAR_GRID_MAX_NODES, 1, &out->time);
}

static int bessel_axis(camb_sampling_t* out) {
  enum { first_boosted_region = 3 };
  mesh_t mesh = {0};
  real_t maximum = real_floor(out->maximum_phase) + 1.;
  for (size_t region = 0; region < CAMB_BESSEL_REGIONS; ++region) {
    real_t step = data.camb_sampling.bessel_spacing[region];
    if (region >= first_boosted_region) step /= out->accuracy;
    real_t limit =
        region + 1 == CAMB_BESSEL_REGIONS ? maximum : real_fmin(maximum, data.camb_sampling.bessel_boundary[region]);
    if (extend(&mesh, limit, step, 0)) return 1;
  }
  return fill(&mesh, SIZE_MAX / sizeof(real_t), 0, &out->bessel);
}

static int multipole_axis(camb_sampling_t* out, int fast_reionization, real_t scale) {
  enum {
    first_ell = 2,
    coarse_dense_end = 10,
    coarse_reionization_end = 15,
    coarse_low_intervals = 7,
    minimum_coarse_step = 3,
    reionization_dense_end = 14,
    reionization_end = 37,
    low_begin = 40,
    low_intervals = 10,
    prepeak_intervals = 3,
    peak_intervals = 2,
    minimum_low_step = 2,
    minimum_peak_step = 4,
    minimum_acoustic_step = 7
  };
  real_t boost = out->sample_boost;
  real_t spacing = real_fmin(out->lmax, scale / boost);
  int balance_last_interval = 0;
  int last = out->lmax;
  int* ell = malloc((size_t)(last - first_ell + 1) * sizeof *ell);
  if (!ell) return 1;
  size_t count = 0;
  int dense = fast_reionization ? coarse_dense_end : reionization_dense_end;
  if (boost >= data.camb_sampling.full_ell_boost) dense = last;
  for (int l = first_ell; l <= dense && l < last; ++l) ell[count++] = l;
  if (boost < data.camb_sampling.full_ell_boost) {
    int l, step, intervals;
    if (fast_reionization) {
      if (boost > 1.) {
        for (int j = dense + 1; j <= coarse_reionization_end && j < last; ++j) ell[count++] = j;
      } else {
        const int sparse_end[] = {12, coarse_reionization_end};
        for (size_t j = 0; j < sizeof sparse_end / sizeof *sparse_end; ++j)
          if (sparse_end[j] < last) ell[count++] = sparse_end[j];
      }
      const real_t coarse_step = 10.;
      step = (int)real_fmax(minimum_coarse_step, real_round(coarse_step * spacing));
      l = coarse_reionization_end + (step / 2 > minimum_low_step ? step / 2 : minimum_low_step);
      intervals = coarse_low_intervals;
    } else {
      for (int j = dense + 1; j <= reionization_end && j < last; j += boost > 1. ? 1 : 2) ell[count++] = j;
      step = (int)real_fmax(minimum_low_step, real_round(data.camb_sampling.ell_reionization_step * spacing));
      l = low_begin;
      intervals = low_intervals;
    }
    for (int j = 0; j <= intervals && l < last; ++j, l += step) ell[count++] = l;
    l -= step;
    step = (int)real_fmax(minimum_peak_step, real_round(data.camb_sampling.ell_low_step * spacing));
    if (out->spatial_curvature != 0. && last <= data.camb_sampling.ell_log_begin && l + prepeak_intervals * step < last)
      balance_last_interval = 1;
    for (int j = 0; j < prepeak_intervals && l + step < last; ++j) ell[count++] = (l += step);
    step = (int)real_fmax(minimum_peak_step, real_round(data.camb_sampling.ell_peak_step * spacing));
    for (int j = 0; j < peak_intervals && l + step < last; ++j) ell[count++] = (l += step);
    const real_t acoustic_step =
        out->omit_cl_template ? data.camb_sampling.ell_untemplated_step : data.camb_sampling.ell_acoustic_step;
    step = (int)real_fmax(minimum_acoustic_step, real_round(acoustic_step * spacing));
    while (l + step <= data.camb_sampling.ell_log_begin && l + step < last) ell[count++] = (l += step);
    if (last > data.camb_sampling.ell_log_begin) {
      /* Beyond the acoustic peaks the damping tail is sampled with
       * growing intervals. Keep a knot near the convolution boundary. */
      step = (int)real_fmax(data.camb_sampling.ell_log_min_step, real_round(data.camb_sampling.ell_log_step * spacing));
      while (l + step <= last) {
        ell[count++] = (l += step);
        step = (int)real_round(step * data.camb_sampling.ell_log_growth);
      }
      const int boundary = last - CAMB_LENS_CONVOLUTION_MARGIN;
      if (l < boundary)
        ell[count++] = boundary;
      else if (l - ell[count - 2] > CAMB_LENS_CONVOLUTION_MARGIN)
        ell[count - 1] = boundary;
    }
  }
  if (!count || ell[count - 1] != last) ell[count++] = last;
  /* In curved models CAMB centers the penultimate sample to keep a
   * short final interval from distorting the spectrum spline. */
  if (balance_last_interval && count >= 3) ell[count - 2] = (ell[count - 3] + last) / 2;
  out->ell = ell;
  out->ell_count = count;
  return 0;
}

int camb_sampling_lensed_endpoint(const camb_sampling_t* grid) {
  if (!grid || grid->mode != CAMB_SCALAR || !grid->ell || grid->ell_count < 2 || grid->lmax > ANGULAR_GRID_MAX_ELL ||
      grid->lmax < CAMB_LENS_CONVOLUTION_MARGIN + 2 || grid->ell[0] != 2 ||
      grid->ell[grid->ell_count - 1] != grid->lmax)
    return 0;
  int boundary = grid->lmax - CAMB_LENS_CONVOLUTION_MARGIN;
  size_t end = grid->ell_count - 2;
  while (end && grid->ell[end] > boundary) --end;
  int padded = grid->lmax - data.camb_sampling.lens_margin;
  return grid->ell[end] > padded ? grid->ell[end] : padded;
}

int camb_sampling_lensed_limit(int lmax, camb_sampling_options_t options) {
  if (lmax > ANGULAR_GRID_MAX_ELL || lmax < CAMB_LENS_CONVOLUTION_MARGIN + 2) return 0;
  const real_t sample = equation_camb_angular_boost(options.accuracy, options.sample_boost);
  if (!(sample >= CAMB_MIN_BOOST) || !real_isfinite(sample)) return 0;
  camb_sampling_t band = {.lmax = lmax, .sample_boost = sample, .omit_cl_template = options.omit_cl_template};
  if (multipole_axis(&band, options.fast_reionization, 1.)) return 0;
  int last = camb_sampling_lensed_endpoint(&band);
  free(band.ell);
  return last;
}

int camb_axis_valid(const camb_axis_t* axis, int weighted) {
  if (!axis || !axis->points || axis->count < 2 || (weighted && !axis->widths)) return 0;
  for (size_t i = 0; i < axis->count; ++i)
    if (!real_isfinite(axis->points[i]) || (i && axis->points[i] <= axis->points[i - 1]) ||
        (weighted && (!(axis->widths[i] > 0.) || !real_isfinite(axis->widths[i]))))
      return 0;
  return 1;
}

int camb_multipoles_valid(const camb_sampling_t* s) {
  if (!s || !s->ell || !s->ell_count || s->ell_count > ANGULAR_GRID_MAX_ELL) return 0;
  for (size_t i = 0; i < s->ell_count; ++i)
    if (s->ell[i] < 2 || s->ell[i] > ANGULAR_GRID_MAX_ELL || (i && s->ell[i] <= s->ell[i - 1])) return 0;
  return 1;
}

int camb_time_regions_valid(const camb_sampling_t* s) {
  if (!s || s->time.count < 3 || s->time.count > ANGULAR_GRID_MAX_NODES || !s->time_region_count ||
      s->time_region_count > CAMB_TIME_REGIONS)
    return 0;
  size_t start = 0;
  for (size_t i = 0; i < s->time_region_count; ++i) {
    if (s->time_region_end[i] <= start) return 0;
    start = s->time_region_end[i];
  }
  return start == s->time.count - 1;
}

int camb_source_grid_valid(const camb_sampling_t* s) {
  return s &&
         (s->mode == CAMB_SCALAR || ((s->mode == CAMB_TENSOR || s->mode == CAMB_VECTOR) && s->source_cutoff > 0. &&
                                     real_isfinite(s->source_cutoff))) &&
         s->source_k.count <= ANGULAR_GRID_MAX_NODES && s->time.count >= 3 && s->time.count <= ANGULAR_GRID_MAX_NODES &&
         s->accuracy >= CAMB_MIN_BOOST && s->accuracy <= CAMB_MAX_BOOST && camb_axis_valid(&s->source_k, 0) &&
         camb_axis_valid(&s->time, 1) && s->source_k.points[0] > 0. && s->time.points[0] > 0.;
}

void camb_axis_release(camb_axis_t* axis) {
  if (!axis) return;
  free(axis->points);
  free(axis->widths);
  *axis = (camb_axis_t){0};
}

/* InitTransfer counts the first point in its initial region. Subsequent
 * regions append at least one step across each boundary. Only the final
 * logarithmic region fixes the upper endpoint. */
enum transfer_section { first_log, next_log, linear, final_log };

static int transfer_region(camb_axis_t* axis, real_t end, real_t density, enum transfer_section section) {
  const int logarithmic = section != linear;
  real_t begin = axis->points[axis->count - 1];
  if (end <= begin) return 0;
  real_t span = logarithmic ? real_log(end / begin) : end - begin;
  real_t steps = real_floor(span * density) + (section != first_log);
  if (!(steps >= 0. && steps <= ANGULAR_GRID_MAX_NODES - axis->count)) return 1;
  size_t count = (size_t)steps;
  if (section == final_log) {
    real_t margin = data.cmb_history.nonlinear_k_overshoot;
    density = count / real_log(end * margin / begin);
  }
  for (size_t i = 1; i <= count; ++i) {
    real_t offset = i / density;
    real_t point = logarithmic ? begin * real_exp(offset) : begin + offset;
    if (!real_isfinite(point) || point <= axis->points[axis->count - 1]) return 1;
    axis->points[axis->count++] = point;
  }
  return 0;
}

int camb_matter_sampling(const cmb_history_t* history, const camb_axis_t* source, real_t maximum_k, real_t accuracy,
                         int high_precision, camb_axis_t* out) {
  return camb_transfer_sampling(history, source, maximum_k, accuracy, high_precision, 0, out);
}

static int logarithmic_transfers(const cmb_history_t* history, real_t maximum, real_t accuracy, unsigned per_log,
                                 camb_axis_t* axis) {
  if (!history->background || history->count < 2) return 1;
  const real_t today = history->background[history->count - 1].eta;
  /* InitVars scales qmin by curvature_radius * chi0. CAMB's chi0 is
   * the transverse projection of today's conformal distance. */
  const real_t distance = equation_transverse_distance(history->spatial_curvature, today);
  if (!(today > 0.) || !(distance > 0.) || !real_isfinite(distance)) return 1;
  const real_t first = data.camb_sampling.minimum_phase / distance / accuracy;
  if (!(maximum > first)) return 1;
  real_t n = real_floor(real_log(maximum / first) * per_log) + 1.;
  if (!(n >= 2. && n <= ANGULAR_GRID_MAX_NODES)) return 1;
  axis->count = (size_t)n;
  for (size_t i = 0; i < axis->count; ++i) axis->points[i] = first * real_exp((real_t)(i + 1) / per_log);
  return !camb_axis_valid(axis, 0);
}

/* InitTransfer builds its trial grid in q, including the low-k cutoff.
 * Closed models retain the first occurrence of each admissible integer
 * harmonic. The evolution and public matter spectrum both use physical k. */
static int curved_transfer_grid(camb_axis_t* axis, real_t curvature) {
  const real_t inverse_radius = real_sqrt(real_fabs(curvature));
  real_t previous = 0.;
  size_t used = 0;
  for (size_t i = 0; i < axis->count; ++i) {
    real_t q = axis->points[i], k;
    if (curvature > 0.) {
      real_t nu = real_round(q / inverse_radius);
      if (nu < CAMB_FIRST_CLOSED_MODE || nu <= previous) continue;
      k = equation_closed_scalar_k(nu, curvature);
      previous = nu;
    } else {
      k = equation_scalar_wavenumber(q, curvature);
    }
    axis->points[used++] = k;
  }
  axis->count = used;
  return !camb_axis_valid(axis, 0);
}

int camb_transfer_sampling(const cmb_history_t* history, const camb_axis_t* source, real_t maximum_k, real_t accuracy,
                           int high_precision, unsigned per_log, camb_axis_t* out) {
  if (!history || !real_isfinite(history->spatial_curvature) || !out || out == source || !(history->times.start > 0.) ||
      !real_isfinite(history->times.start) || !(accuracy >= CAMB_MIN_BOOST && accuracy <= CAMB_MAX_BOOST) ||
      !(maximum_k > (per_log ? 0. : data.camb_sampling.transfer_first_k)) || !real_isfinite(maximum_k))
    return 1;
  if (source) {
    if (source->count > ANGULAR_GRID_MAX_NODES || !camb_axis_valid(source, 0) || source->points[0] <= 0.) return 1;
    if (history->spatial_curvature > 0.) {
      real_t inverse_radius = real_sqrt(history->spatial_curvature);
      for (size_t i = 0; i < source->count; ++i)
        if (!real_isfinite(equation_closed_harmonic(source->points[i] / inverse_radius))) return 1;
    }
  }
  real_t start = history->times.start;
  real_t boost = accuracy * (high_precision ? data.cmb_history.nonlinear_transfer_boost : 1.);
  camb_axis_t axis = {.points = malloc(ANGULAR_GRID_MAX_NODES * sizeof(real_t)), .count = 1};
  if (!axis.points) return 1;
  if (per_log) {
    if (logarithmic_transfers(history, maximum_k, accuracy, per_log, &axis)) goto fail;
  } else {
    axis.points[0] = data.camb_sampling.transfer_first_k;
    if (transfer_region(&axis, data.camb_sampling.transfer_superhorizon_end / start,
                        data.camb_sampling.transfer_superhorizon_density * boost, first_log) ||
        transfer_region(&axis, data.camb_sampling.transfer_linear_start / start,
                        data.camb_sampling.transfer_horizon_density * boost, next_log) ||
        transfer_region(
            &axis, real_fmin(maximum_k, data.camb_sampling.transfer_linear_end / start),
            data.camb_sampling.transfer_linear_density * boost * data.camb_sampling.transfer_linear_refinement,
            linear) ||
        transfer_region(&axis, real_fmin(maximum_k, data.camb_sampling.transfer_oscillation_end / start),
                        data.camb_sampling.transfer_oscillation_density * boost, next_log) ||
        transfer_region(&axis, maximum_k, data.cmb_history.nonlinear_high_k_density * boost, final_log))
      goto fail;
  }
  /* CAMB compares radial q on both meshes before converting the common
   * prefix and the matter-only tail to physical scalar wavenumbers. */
  if (source) {
    real_t cutoff = source->points[source->count - 1] + data.camb_sampling.transfer_merge_gap;
    size_t i = 0;
    while (i < axis.count && axis.points[i] <= cutoff) ++i;
    size_t extra = axis.count - i;
    if (extra > ANGULAR_GRID_MAX_NODES - source->count) goto fail;
    memmove(axis.points + source->count, axis.points + i, extra * sizeof(real_t));
    memcpy(axis.points, source->points, source->count * sizeof(real_t));
    axis.count = source->count + extra;
  }
  if (history->spatial_curvature != 0. && curved_transfer_grid(&axis, history->spatial_curvature)) goto fail;
  *out = axis;
  return 0;
fail:
  camb_axis_release(&axis);
  return 1;
}

void camb_sampling_release(camb_sampling_t* sampling) {
  if (!sampling) return;
  camb_axis_t* axes[] = {&sampling->source_k, &sampling->integration_k, &sampling->time, &sampling->bessel};
  for (size_t i = 0; i < sizeof axes / sizeof axes[0]; ++i) camb_axis_release(axes[i]);
  free(sampling->ell);
  *sampling = (camb_sampling_t){0};
}

int camb_scalar_sampling(const cmb_history_t* history, int lmax, real_t maximum_phase, real_t accuracy,
                         camb_sampling_t* out) {
  return camb_sampling_init(history, CAMB_SCALAR, lmax, maximum_phase, accuracy, out);
}

int camb_sampling_init(const cmb_history_t* history, camb_angular_mode_t mode, int lmax, real_t maximum_phase,
                       real_t accuracy, camb_sampling_t* out) {
  return camb_sampling_configure(history, mode, lmax, maximum_phase, (camb_sampling_options_t){.accuracy = accuracy},
                                 out);
}

int camb_sampling_configure(const cmb_history_t* history, camb_angular_mode_t mode, int lmax, real_t maximum_phase,
                            camb_sampling_options_t options, camb_sampling_t* out) {
  const real_t sample = equation_camb_angular_boost(options.accuracy, options.sample_boost);
  if (!(sample >= CAMB_MIN_BOOST) || !real_isfinite(sample) ||
      !(options.tensor_phase >= 0. && options.tensor_phase <= data.camb_sampling.maximum_phase) ||
      (mode != CAMB_SCALAR && mode != CAMB_TENSOR && mode != CAMB_VECTOR) || !history || history->count < 2 ||
      !history->background || !real_isfinite(history->spatial_curvature) ||
      (mode == CAMB_VECTOR && history->spatial_curvature != 0.) || !out || lmax < 2 || lmax > ANGULAR_GRID_MAX_ELL ||
      !(maximum_phase >= lmax && maximum_phase <= data.camb_sampling.maximum_phase) ||
      !(options.accuracy >= CAMB_MIN_BOOST && options.accuracy <= CAMB_MAX_BOOST))
    return 1;
  real_t today = history->background[history->count - 1].eta;
  if (!(history->times.start > 0. && history->times.peak > history->times.start &&
        history->times.end > history->times.peak && history->times.end < today && real_isfinite(today)))
    return 1;
  const real_t curvature = history->spatial_curvature;
  const real_t distance = equation_transverse_distance(curvature, today);
  if (!(distance > 0. && real_isfinite(distance)) || (curvature > 0. && today * real_sqrt(curvature) >= data.math.pi))
    return 1;
  camb_sampling_t sampling = {
      .spatial_curvature = curvature,
      .transverse_distance = distance,
      .lmax = lmax,
      .mode = mode,
      .maximum_phase = mode == CAMB_SCALAR   ? equation_camb_scalar_support(lmax, maximum_phase, options.tensor_phase)
                       : mode == CAMB_VECTOR ? equation_camb_vector_phase(maximum_phase)
                                             : maximum_phase,
      .limber_phi_lmin =
          history->limber_phi_lmin ? history->limber_phi_lmin : equation_cmb_limber_start(options.accuracy),
      .omit_cl_template = options.omit_cl_template,
      .sample_boost = sample,
      .accuracy = options.accuracy};
  if (mode != CAMB_SCALAR)
    sampling.source_cutoff = equation_camb_spin_cutoff(sampling.maximum_phase, options.accuracy, mode == CAMB_TENSOR);
  if (source_axis(history, &sampling, options) || integration_axis(today, &sampling) || time_axis(history, &sampling) ||
      (curvature == 0. && bessel_axis(&sampling)) ||
      multipole_axis(&sampling, options.fast_reionization, distance / today)) {
    camb_sampling_release(&sampling);
    return 1;
  }
  *out = sampling;
  return 0;
}
