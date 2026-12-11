/* Angular and matter grids from CAMB cmbmain.f90, results.f90,
 * bessels.f90 and ForUtils RangeUtils.f90. Copyright 2000-2025 Antony Lewis and
 * Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_sampling.h>
#include <camb/camb_window_sampling.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static const real_t camb_sampling_bessel_spacing[CAMB_BESSEL_REGIONS] = CAMB_BESSEL_GRID_SPACING_VALUES;
static const real_t camb_sampling_bessel_boundary[CAMB_BESSEL_REGIONS - 1] = CAMB_BESSEL_GRID_BOUNDARY_VALUES;

/** Low-q log and linear sections, a transition, acoustic modes, and up to
 * three high-q sections for the different redshift window kernels. */
enum { maximum_sections = 7 };

/** One linear or logarithmic interval sequence in a sampling mesh. */
typedef struct {
  real_t begin, step;
  size_t intervals;
  int logarithmic;
} section_t;

/** Contiguous sampling sections before expansion into an owned axis. */
typedef struct {
  section_t sections[maximum_sections];
  size_t used, intervals;
  real_t end;
} mesh_t;

/** Append a uniformly spaced section to a piecewise mesh, rounding to whole intervals.
 * @param mesh Mesh whose endpoint and interval count are updated.
 * @param limit Requested new endpoint.
 * @param spacing Positive target spacing in the selected coordinate.
 * @param logarithmic Nonzero for logarithmic spacing.
 * @return Zero on success and nonzero on failure.
 */
static int extend(mesh_t* mesh, real_t limit, real_t spacing, int logarithmic) {
  real_t begin = mesh->end;
  if (begin == limit) return 0;
  if (!(limit > begin && spacing > 0.) || !real_isfinite(spacing) || mesh->used == maximum_sections ||
      (logarithmic && begin <= 0.))
    return 1;
  real_t length = logarithmic ? real_log(limit / begin) : limit - begin;
  real_t steps = length / spacing + 1. - CAMB_GRID_ROUNDING_TOLERANCE;
  if (!real_isfinite(steps) || steps >= (real_t)(SIZE_MAX / sizeof(real_t) - mesh->intervals)) return 1;
  size_t count = (size_t)real_fmax(1., steps);
  mesh->sections[mesh->used++] = (section_t){begin, length / count, count, logarithmic};
  mesh->intervals += count;
  mesh->end = limit;
  return 0;
}

/** Expand the mesh sections into explicit sample coordinates.
 * @param mesh Completed piecewise mesh.
 * @param limit Maximum permitted number of nodes.
 * @param weights Nonzero to build trapezoidal widths.
 * @param axis Destination axis to release with camb_axis_release.
 * @return Zero on success and nonzero on failure.
 */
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

/** CAMB evolves distinct integer harmonics in a closed universe. The first
 * physical mode is always included, even on an otherwise coarse grid.
 * @param axis Radial source grid compacted in place.
 * @param spacing Fundamental harmonic spacing in inverse Mpc.
 * @return Zero if the quantized axis remains valid, one otherwise.
 */
static int closed_source_modes(camb_axis_t* axis, real_t spacing) {
  real_t previous = real_fmax(CAMB_FIRST_CLOSED_MODE, real_round(axis->points[0] / spacing));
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

/** SetClosedkValuesFromArr uses full widths at both endpoints before
 * quantizing the step. The first quadrature bin spans exactly one mode.
 * @param axis Trial radial quadrature.
 * @param i Index of the current radial point.
 * @param spacing Fundamental harmonic spacing in inverse Mpc.
 * @return Positive integer spacing in harmonic order.
 */
static real_t harmonic_stride(const camb_axis_t* axis, size_t i, real_t spacing) {
  real_t width = axis->widths[i];
  if (!i || i == axis->count - 1) width *= 2.;
  return real_fmax(1., real_floor(width / spacing + CAMB_GRID_CLOSED_STRIDE_MARGIN));
}

/** Build discrete closed-universe integration nodes and their mode widths.
 * @param axis Trial axis replaced by the quantized nodes.
 * @param spacing Fundamental harmonic spacing in inverse Mpc.
 * @param maximum Largest radial wavenumber in inverse Mpc.
 * @param capacity Maximum number of integration modes for this projection.
 * @return Zero on success and nonzero on failure.
 */
static int closed_integration_modes(camb_axis_t* axis, real_t spacing, real_t maximum, size_t capacity) {
  const real_t last = real_round(maximum / spacing);
  const real_t first = CAMB_FIRST_CLOSED_MODE;
  if (!(last > first && real_isfinite(last))) return 1;
  if (real_round(axis->points[0] / spacing) > first) {
    if (closed_source_modes(axis, spacing)) return 1;
  } else {
    if (last - first + 1. < capacity) capacity = (size_t)(last - first + 1.);
    real_t* points = malloc(capacity * sizeof *points);
    if (!points) return 1;
    size_t used = 0, index = 0;
    real_t next = first;
    /* Each run of equal strides ends at the first knot of the next run.
     * Keep the stride of the old run for that last interval. */
    for (;;) {
      real_t stride = harmonic_stride(axis, index, spacing);
      while (index < axis->count - 1 && harmonic_stride(axis, index, spacing) == stride) ++index;
      real_t end = real_round(axis->points[index] / spacing);
      while (next <= end) {
        if (used == capacity) {
          free(points);
          return 1;
        }
        points[used++] = next * spacing;
        next += stride;
      }
      if (index == axis->count - 1) break;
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
  for (size_t i = 0; i < axis->count; ++i) axis->widths[i] = equation_trapezoid_width(axis->points, axis->count, i, 1);
  if (real_round(axis->points[0] / spacing) == first) axis->widths[0] = spacing;
  return !camb_axis_valid(axis, 1);
}

/** Evolve a sparse set of modes in radial q, with fine absolute steps around
 * recombination and fine fractional steps on very large scales.
 * @param history Sampled expansion and thermal history.
 * @param out Sampling record receiving the source axis.
 * @param options Accuracy boosts and mode-specific sampling flags.
 * @return Zero on success and nonzero on failure.
 */
static int source_axis(const cmb_history_t* history, camb_sampling_t* out, camb_sampling_options_t options) {
  real_t boost = out->accuracy, start = history->times.start;
  real_t distance = out->transverse_distance;
  real_t curvature = out->spatial_curvature;
  real_t log_step = CAMB_GRID_SOURCE_LOG_STEP / boost;
  if (out->mode != CAMB_SCALAR || !(history->reionization_start_eta > 0.) || options.fast_polarization) {
    log_step *= CAMB_GRID_NO_REIONIZATION_LOG_FACTOR;
    if (curvature > 0.) log_step /= CAMB_GRID_CLOSED_LOG_DIVISOR;
  }
  if (options.fast_reionization) {
    const real_t coarse_log_factor = 2.;
    log_step *= coarse_log_factor;
  }
  int cmb = !options.windows || !options.windows->omit_cmb;
  if (cmb && out->mode == CAMB_SCALAR) {
    if (history->reionization_start_eta > 0. && !options.fast_polarization && !options.fast_reionization)
      log_step = real_fmin(log_step, CAMB_GRID_REIONIZATION_LOG_MAX);
    if (history->high_precision_transfer)
      log_step = real_fmin(log_step, 1. / real_fmax(CAMB_GRID_TRANSFER_LOG_DENSITY, options.transfer_per_log));
  }
  real_t linear_step = CAMB_GRID_SOURCE_PHASE_STEP / start / boost;
  real_t acoustic_step = CAMB_GRID_SOURCE_ACOUSTIC_STEP / start / boost;
  if (out->mode != CAMB_SCALAR) {
    log_step *= CAMB_GRID_SPIN_LOG_FACTOR;
    linear_step *= CAMB_GRID_SPIN_LINEAR_FACTOR;
    acoustic_step *= CAMB_GRID_SPIN_ACOUSTIC_FACTOR;
  }
  real_t maximum = out->maximum_phase / distance;
  real_t transition = CAMB_GRID_SOURCE_BREAK / start;
  /* rofChi is in curvature-radius units for non-flat models. */
  real_t smooth = 2. * CAMB_GRID_SMOOTH_ELL / distance * boost;
  int unlensed = options.primary_only || (options.windows && options.windows->omit_remapping);
  int fine_limit = unlensed ? CAMB_GRID_ELL_UNLENSED_BREAK : CAMB_GRID_ELL_LOG_BEGIN;
  if (cmb && out->lmax > fine_limit && !options.fast_polarization) smooth *= CAMB_GRID_SOURCE_HIGH_ELL_FACTOR;
  smooth = real_fmax(2. * transition, smooth);
  const real_t window_tail_density = 2.;
  real_t density = cmb ? CAMB_GRID_SMOOTH_DENSITY : window_tail_density;
  real_t tail = real_log(1. + REAL_C(1.) / (density * boost * boost));
  mesh_t mesh = {.end = CAMB_GRID_MINIMUM_PHASE / distance / boost};
  /* SetkValuesForSources always finishes its initial log interval. A
   * short projection can therefore need sparse source knots beyond qmax.
   * Truncating it shifts every knot and changes closed-mode rounding. */
  real_t log_end = real_fmin(maximum, real_fmin(transition, linear_step / log_step));
  if (extend(&mesh, log_end, log_step, 1) || extend(&mesh, real_fmin(maximum, transition), linear_step, 0) ||
      extend(&mesh, real_fmin(maximum, smooth), acoustic_step, 0) || extend(&mesh, maximum, tail, 1))
    return 1;
  if (fill(&mesh, ANGULAR_GRID_MAX_NODES, 0, &out->source_k)) return 1;
  return curvature > 0. && closed_source_modes(&out->source_k, real_sqrt(curvature));
}

/** Append window and lensing intervals beyond the acoustic projection.
 * @param mesh Radial grid ending at the last acoustic mode.
 * @param grid Scalar sampling with resolved window cutoffs.
 * @param maximum Final integration mode in inverse Mpc.
 * @param step Acoustic spacing in inverse Mpc.
 * @return Zero for a complete mesh, nonzero if the requested span is invalid.
 */
static int window_tail(mesh_t* mesh, const camb_sampling_t* grid, real_t maximum, real_t step) {
  const camb_window_grid_t* windows = grid->windows;
  const real_t today = grid->transverse_distance, boost = grid->accuracy;
  const real_t lens_step = CAMB_WINDOW_LENS_STEP_RATIO * step;
  real_t density_step = CAMB_WINDOW_DENSITY_STEP * MATH_PI / real_fmax(1., windows->farthest) / boost;
  density_step = real_fmin(lens_step, real_fmax(step, density_step));
  real_t direct =
      real_fmax(equation_camb_integral_phase(grid->lmax, 1., boost), equation_camb_radial_phase(grid->lmax, boost)) /
      today;
  if (windows->farthest > 0.) direct = real_fmax(direct, windows->counts_q);
  if (windows->narrow) {
    const int first_order = 2;
    real_t narrow = real_fmax(boost, CAMB_WINDOW_TAIL_MIN_ELL / first_order);
    direct = real_fmax(direct, equation_camb_radial_phase(0, narrow) / today);
  }
  direct = real_fmin(maximum, real_fmax(mesh->end, direct));
  real_t counts = density_step == lens_step ? direct : real_fmin(direct, real_fmax(mesh->end, windows->counts_q));
  return extend(mesh, counts, density_step, 0) || extend(mesh, direct, lens_step, 0) ||
         extend(mesh, maximum, CAMB_WINDOW_LIMBER_STEP_RATIO * lens_step, 0);
}

/** SetkValuesForInt uses dq/q in the subsequent power integral, not
 * trapezoids in log(q). The final coarse segment supplies the lensing tail.
 * @param today Present conformal age in Mpc.
 * @param out Sampling record receiving radial quadrature nodes and weights.
 * @return Zero on success and nonzero on failure.
 */
static int integration_axis(real_t today, camb_sampling_t* out) {
  real_t boost = out->accuracy, distance = out->transverse_distance;
  const camb_window_grid_t* windows = out->windows;
  real_t maximum = out->maximum_phase / distance;
  if (windows) maximum = real_fmin(maximum, windows->bessel_phase / today);
  size_t capacity = out->bispectrum ? CAMB_BISPECTRUM_MAX_NODES : ANGULAR_GRID_MAX_NODES;
  real_t curvature = out->spatial_curvature;
  real_t low_boost = boost;
  if ((!windows || !windows->omit_cmb) && out->mode != CAMB_VECTOR && !out->fast_polarization &&
      !out->fast_reionization) {
    low_boost *= CAMB_GRID_LOW_Q_BOOST;
    if (curvature > 0.) {
      real_t compression = real_fmin(1., real_fabs(distance / today - 1.) / CAMB_GRID_LOW_Q_CURVATURE);
      low_boost *= 1. + CAMB_GRID_LOW_Q_CLOSED_BOOST * compression;
    }
  }

  /* Interpolate smoothly between the low-q and acoustic linear steps
   * using a logarithmic section with the same fractional step at its start. */
  real_t longest = real_fmax(today, distance);
  real_t logarithmic = real_round(CAMB_GRID_INTEGRATION_LOG_STEPS * low_boost);
  real_t initial = real_round(CAMB_GRID_INTEGRATION_LINEAR_STEPS * boost);
  real_t step = CAMB_GRID_INTEGRATION_PHASE_STEP / longest / low_boost;
  real_t acoustic = curvature > 0. || windows ? CAMB_GRID_INTEGRATION_FINE_STEP / longest / boost
                                              : CAMB_GRID_INTEGRATION_ACOUSTIC_STEP / today / boost;
  real_t linear_end = initial * step;
  real_t ramp_end = initial * real_fmax(step, acoustic);
  mesh_t mesh = {.end = CAMB_GRID_MINIMUM_PHASE / distance / boost};
  if (extend(&mesh, real_fmin(maximum, logarithmic * step), 1. / logarithmic, 1) ||
      extend(&mesh, real_fmin(maximum, linear_end), step, 0) ||
      extend(&mesh, real_fmin(maximum, ramp_end), 1. / initial, 1))
    return 1;

  real_t shortest = real_fmin(today, distance);
  real_t limit = real_fmax(CAMB_GRID_INTEGRATION_PHASE_FLOOR, 2. * out->lmax);
  real_t primary = out->lmax + CAMB_GRID_UNLENSED_MARGIN;
  if (!windows) limit = real_fmin(limit, real_fmax(CAMB_GRID_INTEGRATION_PHASE_FLOOR, primary));
  if (out->mode == CAMB_SCALAR && !camb_sampling_has_lensing(out)) limit = real_fmax(limit, primary);
  real_t tail = limit / shortest;
  if (out->primordial) {
    tail = real_fmax(tail, equation_camb_radial_phase(out->lmax, boost) / today);
  }
  if (tail > mesh.end && extend(&mesh, real_fmin(maximum, tail), acoustic, 0)) return 1;
  if (maximum > mesh.end) {
    if (windows) {
      if (window_tail(&mesh, out, maximum, acoustic)) return 1;
    } else if (extend(&mesh, maximum, CAMB_GRID_INTEGRATION_TAIL_STEP / boost, 1))
      return 1;
  }
  camb_axis_t* axis = &out->integration_k;
  if (fill(&mesh, capacity, 1, axis)) return 1;
  if (curvature > 0. && closed_integration_modes(axis, real_sqrt(curvature), maximum, capacity)) return 1;

  /* CorrectIntegrationWeights removes the leading curvature error without
   * changing the integral of a constant. Skip sharp changes of spacing. */
  for (size_t i = 1; i + 1 < axis->count; ++i) {
    real_t before = axis->points[i] - axis->points[i - 1];
    real_t after = axis->points[i + 1] - axis->points[i];
    if (real_fmax(before, after) > CAMB_GRID_WEIGHT_STEP_RATIO * real_fmin(before, after)) continue;
    real_t correction = (after - before) * CAMB_GRID_WEIGHT_CORRECTION;
    axis->widths[i - 1] -= correction;
    axis->widths[i + 1] += correction;
  }
  return !camb_axis_valid(axis, 1);
}

/** The requested late spacing is first rounded to a whole number of
 * intervals. Use that actual spacing on each side of the reionization window.
 * @param history Sampled expansion and thermal history.
 * @param windows Optional flat redshift window selections.
 * @param out Sampling record receiving time nodes and region boundaries.
 * @return Zero on success and nonzero on failure.
 */
static int time_axis(const cmb_history_t* history, const camb_window_options_t* windows, camb_sampling_t* out) {
  real_t boost = out->accuracy, today = history->background[history->count - 1].eta;
  real_t start = history->times.start;
  real_t phase = out->maximum_phase;
  if (camb_sampling_has_lensing(out) && !camb_windows_have_21cm(windows)) {
    real_t cap =
        real_fmax(CAMB_GRID_RECOMBINATION_LIMIT, real_fmax(today, CAMB_GRID_RECOMBINATION_PER_ELL * out->lmax));
    phase = real_fmin(phase, cap);
  }
  real_t phase_step = CAMB_GRID_RECOMBINATION_PHASE * out->transverse_distance / phase / boost;
  int tensor = out->mode == CAMB_TENSOR;
  real_t resolution = tensor ? CAMB_GRID_TENSOR_RECOMBINATION_STEPS : CAMB_GRID_RECOMBINATION_STEPS;
  real_t recombination = real_fmin(phase_step, start / resolution) / boost;
  out->recombination_step = recombination;
  real_t late = tensor ? real_fmax(start / CAMB_GRID_RECOMBINATION_STEPS, today / CAMB_GRID_TENSOR_LATE_STEPS / boost)
                       : today / CAMB_GRID_LATE_STEPS / boost;
  return camb_source_time_axis(history, windows, late, out);
}

/** Build the piecewise grid of dimensionless spherical Bessel arguments.
 * @param out Sampling record receiving the Bessel axis.
 * @return Zero on success and nonzero on failure.
 */
static int bessel_axis(camb_sampling_t* out) {
  enum { first_boosted_region = 3 };
  mesh_t mesh = {0};
  real_t maximum = real_floor(out->windows ? out->windows->bessel_phase : out->maximum_phase) + 1.;
  for (size_t region = 0; region < CAMB_BESSEL_REGIONS; ++region) {
    real_t step = camb_sampling_bessel_spacing[region];
    if (region >= first_boosted_region) step /= out->accuracy;
    real_t limit;
    if (region + 1 == CAMB_BESSEL_REGIONS) {
      /* Keep the same final knots when the requested maximum increases. */
      real_t intervals = real_fmax(1., real_ceil((maximum - mesh.end) / step));
      limit = mesh.end + intervals * step;
    } else {
      limit = camb_sampling_bessel_boundary[region];
    }
    if (extend(&mesh, limit, step, 0)) return 1;
  }
  return fill(&mesh, SIZE_MAX / sizeof(real_t), 0, &out->bessel);
}

/** Select sparse angular orders for transfer projection and spectrum interpolation.
 * @param out Sampling record receiving the multipoles.
 * @param options Angular and reionization sampling settings.
 * @param scale Ratio of transverse distance to conformal age.
 * @return Zero on success and nonzero on failure.
 */
static int multipole_axis(camb_sampling_t* out, const camb_sampling_options_t* options, real_t scale) {
  enum {
    first_ell = 2,
    coarse_dense_end = 10,
    coarse_reionization_end = 15,
    coarse_low_intervals = 7,
    minimum_coarse_step = 3,
    reionization_dense_end = 14,
    polarization_dense_end = 18,
    reionization_end = 37,
    low_begin = 40,
    low_intervals = 10,
    prepeak_intervals = 3,
    peak_intervals = 2,
    minimum_low_step = 2,
    minimum_peak_step = 4,
    minimum_acoustic_step = 7
  };
  int fast_reionization = options->fast_reionization;
  real_t boost = out->sample_boost;
  real_t geometry = scale < 1. - CAMB_GRID_ELL_SCALE_TOLERANCE ? scale : 1.;
  real_t spacing = real_fmin(out->lmax, geometry / boost);
  int balance_last_interval = 0, refine_unlensed_end = 0;
  int last = out->lmax;
  int* ell = malloc((size_t)(last - first_ell + 1) * sizeof *ell);
  if (!ell) return 1;
  size_t count = 0;
  int dense = fast_reionization ? coarse_dense_end : reionization_dense_end;
  if (!fast_reionization && (out->mode == CAMB_SCALAR || (out->mode == CAMB_TENSOR && !out->spatial_curvature)))
    dense = polarization_dense_end;
  if (boost >= CAMB_GRID_FULL_ELL_BOOST) dense = last;
  for (int l = first_ell; l <= dense && l < last; ++l) ell[count++] = l;
  if (boost < CAMB_GRID_FULL_ELL_BOOST) {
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
      step = (int)real_fmax(minimum_low_step, real_round(CAMB_GRID_ELL_REIONIZATION_STEP * spacing));
      l = low_begin;
      intervals = low_intervals;
    }
    for (int j = 0; j <= intervals && l < last; ++j, l += step) ell[count++] = l;
    l -= step;
    step = (int)real_fmax(minimum_peak_step, real_round(CAMB_GRID_ELL_LOW_STEP * spacing));
    int peak_end = l + prepeak_intervals * step;
    if (out->spatial_curvature != 0. && last <= CAMB_GRID_ELL_LOG_BEGIN && l + prepeak_intervals * step < last)
      balance_last_interval = 1;
    for (int j = 0; j < prepeak_intervals && l + step < last; ++j) ell[count++] = (l += step);
    step = (int)real_fmax(minimum_peak_step, real_round(CAMB_GRID_ELL_PEAK_STEP * spacing));
    if (peak_end < last) peak_end += peak_intervals * step;
    refine_unlensed_end = (options->primary_only || (options->windows && options->windows->omit_remapping)) &&
                          out->mode == CAMB_SCALAR && peak_end <= last;
    for (int j = 0; j < peak_intervals && l + step < last; ++j) ell[count++] = (l += step);
    const real_t acoustic_step = out->omit_cl_template ? CAMB_GRID_ELL_UNTEMPLATED_STEP : CAMB_GRID_ELL_ACOUSTIC_STEP;
    step = (int)real_fmax(minimum_acoustic_step, real_round(acoustic_step * spacing));
    while (l + step <= CAMB_GRID_ELL_LOG_BEGIN && l + step < last) ell[count++] = (l += step);
    if (last > CAMB_GRID_ELL_LOG_BEGIN) {
      /* Beyond the acoustic peaks the damping tail is sampled with
       * growing intervals. Keep a knot near the convolution boundary. */
      int scalar = out->mode == CAMB_SCALAR && (!options->windows || !options->windows->omit_cmb);
      real_t initial = scalar ? CAMB_GRID_ELL_SCALAR_TAIL_STEP : CAMB_GRID_ELL_LOG_STEP;
      real_t growth = scalar ? CAMB_GRID_ELL_SCALAR_TAIL_GROWTH : CAMB_GRID_ELL_LOG_GROWTH;
      step = (int)real_fmax(CAMB_GRID_ELL_LOG_MIN_STEP, real_round(initial * spacing));
      while (l + step <= last) {
        ell[count++] = (l += step);
        step = (int)real_round(step * growth);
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
  /* Improve the interpolation near the last point when no lensing
   * convolution extends the scalar band. */
  if (refine_unlensed_end && count >= 2) {
    int step = (int)real_fmax(minimum_low_step, real_round(CAMB_GRID_ELL_UNLENSED_STEP * spacing));
    --count;
    for (int l = last - 2 * step; l < last; l += step)
      if (l > ell[count - 1] + step / 2) ell[count++] = l;
    if (last - ell[count - 1] > step) {
      int middle = (last + ell[count - 1]) / 2;
      ell[count++] = middle;
    }
    ell[count++] = last;
  }
  out->geometry_scale = scale;
  out->ell = ell;
  out->ell_count = count;
  return 0;
}

int camb_sampling_lensed_endpoint(const camb_sampling_t* grid) {
  if (!grid || grid->mode != CAMB_SCALAR || !camb_multipoles_valid(grid) || grid->ell_count < 2 || grid->ell[0] != 2 ||
      grid->ell[grid->ell_count - 1] != grid->lmax)
    return 0;
  const int margin = camb_lensing_margin(grid->lensing_method);
  if (!margin || grid->lmax < margin + 2) return 0;
  int boundary = grid->lmax - margin;
  size_t end = grid->ell_count - 2;
  while (end && grid->ell[end] > boundary) --end;
  if (!camb_lensing_curved(grid->lensing_method)) return grid->ell[end];
  int padded = grid->lmax - CAMB_LENS_MARGIN;
  return grid->ell[end] > padded ? grid->ell[end] : padded;
}

int camb_sampling_scalar_orders(int lmax, real_t curvature, real_t scale, camb_sampling_options_t options,
                                camb_sampling_t* out) {
  if (options.accuracy == 0.) options.accuracy = CAMB_MIN_BOOST;
  const real_t sample = options.bispectrum ? CAMB_GRID_FULL_ELL_BOOST
                                           : equation_camb_angular_boost(options.accuracy, options.sample_boost);
  if (!out || lmax < 2 || lmax > ANGULAR_GRID_MAX_ELL || !real_isfinite(curvature) || !(scale > 0.) ||
      !real_isfinite(scale) || !camb_lensing_margin(options.lensing_method) ||
      !(options.accuracy >= CAMB_MIN_BOOST && options.accuracy <= CAMB_MAX_BOOST) || !(sample >= CAMB_MIN_BOOST) ||
      !real_isfinite(sample))
    return 1;
  camb_sampling_t band = {.mode = CAMB_SCALAR,
                          .lmax = lmax,
                          .lensing_method = options.lensing_method,
                          .bispectrum = options.bispectrum,
                          .primordial = options.primordial,
                          .spatial_curvature = curvature,
                          .accuracy = options.accuracy,
                          .sample_boost = sample,
                          .fast_polarization = options.fast_polarization,
                          .omit_cl_template = options.omit_cl_template};
  if (multipole_axis(&band, &options, scale)) return 1;
  *out = band;
  return 0;
}

int camb_sampling_lensed_limit(int lmax, camb_sampling_options_t options) {
  const int margin = camb_lensing_margin(options.lensing_method);
  camb_sampling_t band = {0};
  if (!margin || lmax < margin + 2 || camb_sampling_scalar_orders(lmax, 0., 1., options, &band)) return 0;
  int last = camb_sampling_lensed_endpoint(&band);
  camb_sampling_release(&band);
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
  return s && real_isfinite(s->source_cutoff) &&
         ((s->mode == CAMB_SCALAR && s->source_cutoff >= 0.) ||
          ((s->mode == CAMB_TENSOR || s->mode == CAMB_VECTOR) && s->source_cutoff > 0.)) &&
         s->source_k.count <= ANGULAR_GRID_MAX_NODES && s->time.count >= 3 && s->time.count <= ANGULAR_GRID_MAX_NODES &&
         s->accuracy >= CAMB_MIN_BOOST && s->accuracy <= CAMB_MAX_BOOST && camb_axis_valid(&s->source_k, 0) &&
         camb_axis_valid(&s->time, 1) && s->source_k.points[0] > 0. && s->time.points[0] > 0.;
}

int camb_sampling_local_radii(const camb_sampling_t* sampling, camb_axis_t* radii) {
  if (!sampling || !sampling->bispectrum || sampling->mode != CAMB_SCALAR || !camb_source_grid_valid(sampling) ||
      !(sampling->recombination_step > 0.) || !radii || radii->count || radii->points || radii->widths)
    return 1;
  const camb_axis_t* time = &sampling->time;
  const real_t start = time->points[0], today = time->points[time->count - 1];
  /* CAMB appends the pre-recombination interval using the requested
   * dtaurec, independently of the rounded step in the first time region. */
  mesh_t early = {.end = -start * CAMB_BISPECTRUM_EARLY_EXTENT * sampling->accuracy};
  if (extend(&early, start, sampling->recombination_step, 0) || early.intervals > ANGULAR_GRID_MAX_NODES) return 1;
  const real_t step = early.sections[0].step;
  const size_t interior = time->count - 2;
  size_t count = interior + early.intervals;
  camb_axis_t result = {
      .count = count, .points = malloc(count * sizeof(real_t)), .widths = malloc(count * sizeof(real_t))};
  if (!result.points || !result.widths) goto failed;
  for (size_t j = 0; j < interior; ++j) {
    size_t index = interior - j;
    result.points[j] = today - time->points[index];
    result.widths[j] = time->widths[index];
  }
  for (size_t j = 0; j < early.intervals; ++j) {
    result.points[interior + j] = today - start + step * j;
    result.widths[interior + j] = step;
  }
  result.widths[interior] = (time->points[1] - start + step) / 2.;
  if (!camb_axis_valid(&result, 1)) goto failed;
  *radii = result;
  return 0;
failed:
  camb_axis_release(&result);
  return 1;
}

void camb_axis_release(camb_axis_t* axis) {
  if (!axis) return;
  free(axis->points);
  free(axis->widths);
  *axis = (camb_axis_t){0};
}

/** InitTransfer counts the first point in its initial region. Subsequent
 * regions append at least one step across each boundary. Only the final
 * logarithmic region fixes the upper endpoint.
 */
enum transfer_section { first_log, next_log, linear, final_log };

/** Append one section of the optimized matter transfer grid.
 * @param axis Preallocated axis extended from its current last point.
 * @param end Requested section limit in inverse Mpc.
 * @param density Sample density in the selected linear or logarithmic coordinate.
 * @param section Section selecting spacing and endpoint rules.
 * @return Zero on success and nonzero on failure.
 */
static int transfer_region(camb_axis_t* axis, real_t end, real_t density, enum transfer_section section) {
  const int logarithmic = section != linear;
  real_t begin = axis->points[axis->count - 1];
  if (end <= begin) return 0;
  real_t span = logarithmic ? real_log(end / begin) : end - begin;
  real_t steps = real_floor(span * density) + (section != first_log);
  if (!(steps >= 0. && steps <= ANGULAR_GRID_MAX_NODES - axis->count)) return 1;
  size_t count = (size_t)steps;
  if (section == final_log) {
    real_t margin = CAMB_NONLINEAR_K_OVERSHOOT;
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

/** Add the low-q prefix of CAMB's adaptive matter grid.
 *
 * Closed models retain every physical low harmonic. The acoustic grid
 * may overlap this prefix, so remove repeated harmonics after sampling.
 * @param history Geometry and initial-condition selection.
 * @param minimum Minimum angular phase divided by the projection distance.
 * @param maximum Requested upper wavenumber in inverse Mpc.
 * @param density Superhorizon samples per unit log wavenumber.
 * @param axis Allocated axis, initially empty.
 * @return Zero on success, nonzero if the prefix would exceed capacity.
 */
static int large_scale_transfers(const cmb_history_t* history, real_t minimum, real_t maximum, real_t density,
                                 camb_axis_t* axis) {
  const real_t curvature = history->spatial_curvature;
  const real_t anchor = CAMB_TRANSFER_ANCHOR;
  if (!curvature && !history->nonadiabatic_transfer)
    density = real_fmax(1., density / CAMB_TRANSFER_ADIABATIC_COARSENING);
  if (curvature > 0.) {
    real_t spacing = real_sqrt(curvature);
    int last = (int)real_fmin(CAMB_TRANSFER_DENSE_HARMONIC, real_floor(maximum / spacing));
    if (last < CAMB_FIRST_CLOSED_MODE) return 1;
    for (int nu = CAMB_FIRST_CLOSED_MODE; nu <= last; ++nu) axis->points[axis->count++] = nu * spacing;
    minimum = last * spacing;
  }
  if (minimum < anchor) {
    real_t intervals = real_ceil(real_log(anchor / minimum) * density);
    if (!(intervals > 0. && intervals < ANGULAR_GRID_MAX_NODES - axis->count)) return 1;
    for (size_t i = curvature > 0. ? 1 : 0; i < (size_t)intervals; ++i)
      axis->points[axis->count++] = minimum * real_pow(anchor / minimum, i / intervals);
  }
  axis->points[axis->count++] = anchor;
  return 0;
}

/** Build a logarithmic matter grid starting one step above the minimum phase.
 * @param first Minimum phase wavenumber in inverse Mpc.
 * @param maximum Requested upper wavenumber in inverse Mpc.
 * @param per_log Positive number of samples per unit log wavenumber.
 * @param axis Allocated axis to fill.
 * @return Zero on success and nonzero on failure.
 */
static int logarithmic_transfers(real_t first, real_t maximum, unsigned per_log, camb_axis_t* axis) {
  if (!(maximum > first)) return 1;
  real_t n = real_floor(real_log(maximum / first) * per_log) + 1.;
  if (!(n >= 2. && n <= ANGULAR_GRID_MAX_NODES)) return 1;
  axis->count = (size_t)n;
  for (size_t i = 0; i < axis->count; ++i) axis->points[i] = first * real_exp((real_t)(i + 1) / per_log);
  return !camb_axis_valid(axis, 0);
}

/** InitTransfer builds its trial grid in q, including the low-k cutoff.
 * Closed models retain the first occurrence of each admissible integer
 * harmonic. The evolution and public matter spectrum both use physical k.
 * @param axis Trial radial modes converted in place to physical wavenumbers.
 * @param curvature Spatial curvature K in inverse square Mpc.
 * @return Zero if the resulting axis is valid, one otherwise.
 */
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
  if (!history || !history->background || history->count < 2 || !real_isfinite(history->spatial_curvature) || !out ||
      out == source || !(history->times.start > 0.) || !real_isfinite(history->times.start) ||
      !(accuracy >= CAMB_MIN_BOOST && accuracy <= CAMB_MAX_BOOST) ||
      !(maximum_k > (per_log ? 0. : CAMB_TRANSFER_ANCHOR)) || !real_isfinite(maximum_k))
    return 1;
  if (source) {
    if (source->count > ANGULAR_GRID_MAX_NODES || !camb_axis_valid(source, 0) || source->points[0] <= 0.) return 1;
    if (history->spatial_curvature > 0.) {
      real_t inverse_radius = real_sqrt(history->spatial_curvature);
      for (size_t i = 0; i < source->count; ++i)
        if (!real_isfinite(equation_closed_harmonic(source->points[i] / inverse_radius))) return 1;
    }
  }
  real_t today = history->background[history->count - 1].eta;
  real_t distance = equation_transverse_distance(history->spatial_curvature, today);
  if (!(today > 0.) || !(distance > 0.) || !real_isfinite(distance)) return 1;
  real_t minimum = CAMB_GRID_MINIMUM_PHASE / distance / accuracy;
  if (!(minimum > 0.) || !real_isfinite(minimum)) return 1;
  real_t start = history->times.start;
  real_t boost = accuracy * (high_precision ? CAMB_NONLINEAR_TRANSFER_BOOST : 1.);
  camb_axis_t axis = {.points = malloc(ANGULAR_GRID_MAX_NODES * sizeof(real_t))};
  if (!axis.points) return 1;
  if (per_log) {
    if (logarithmic_transfers(minimum, maximum_k, per_log, &axis)) goto fail;
  } else {
    real_t density = CAMB_TRANSFER_SUPERHORIZON_DENSITY * boost;
    if (large_scale_transfers(history, minimum, maximum_k, density, &axis) ||
        transfer_region(&axis, real_fmin(maximum_k, CAMB_TRANSFER_SUPERHORIZON_END / start), density, first_log) ||
        transfer_region(&axis, real_fmin(maximum_k, CAMB_TRANSFER_LINEAR_START / start),
                        CAMB_TRANSFER_HORIZON_DENSITY * boost, next_log) ||
        transfer_region(&axis, real_fmin(maximum_k, CAMB_TRANSFER_LINEAR_END / start),
                        CAMB_TRANSFER_LINEAR_DENSITY * boost * CAMB_TRANSFER_LINEAR_REFINEMENT, linear) ||
        transfer_region(&axis, real_fmin(maximum_k, CAMB_TRANSFER_OSCILLATION_END / start),
                        CAMB_TRANSFER_OSCILLATION_DENSITY * boost, next_log) ||
        transfer_region(&axis, maximum_k, CAMB_NONLINEAR_HIGH_K_DENSITY * boost, final_log))
      goto fail;
    real_t* last = axis.points + axis.count - 1;
    *last = real_fmin(*last, maximum_k * CAMB_TRANSFER_MAX_OVERSHOOT);
  }
  /* CAMB compares radial q on both meshes before converting the common
   * prefix and the matter-only tail to physical scalar wavenumbers. */
  if (source) {
    real_t cutoff = source->points[source->count - 1] + CAMB_TRANSFER_MERGE_GAP;
    size_t i = 0;
    while (i < axis.count && axis.points[i] <= cutoff) ++i;
    size_t extra = axis.count - i;
    if (extra > ANGULAR_GRID_MAX_NODES - source->count) goto fail;
    memmove(axis.points + source->count, axis.points + i, extra * sizeof(real_t));
    memcpy(axis.points, source->points, source->count * sizeof(real_t));
    axis.count = source->count + extra;
  }
  if (history->spatial_curvature != 0. && curved_transfer_grid(&axis, history->spatial_curvature)) goto fail;
  if (!camb_axis_valid(&axis, 0)) goto fail;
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
  free(sampling->windows);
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
  const real_t sample = options.bispectrum ? CAMB_GRID_FULL_ELL_BOOST
                                           : equation_camb_angular_boost(options.accuracy, options.sample_boost);
  if (!(sample >= CAMB_MIN_BOOST) || !real_isfinite(sample) || !camb_lensing_margin(options.lensing_method) ||
      !(options.tensor_phase >= 0. && options.tensor_phase <= CAMB_GRID_MAXIMUM_PHASE) ||
      (mode != CAMB_SCALAR && mode != CAMB_TENSOR && mode != CAMB_VECTOR) || !history || history->count < 2 ||
      !history->background || !real_isfinite(history->spatial_curvature) ||
      (mode == CAMB_VECTOR && history->spatial_curvature != 0.) || !out || lmax < 2 || lmax > ANGULAR_GRID_MAX_ELL ||
      !(maximum_phase >= lmax && maximum_phase <= CAMB_GRID_MAXIMUM_PHASE) ||
      !(options.accuracy >= CAMB_MIN_BOOST && options.accuracy <= CAMB_MAX_BOOST))
    return 1;
  real_t today = history->background[history->count - 1].eta;
  if (!(history->times.start > 0. && history->times.peak > history->times.start &&
        history->times.end > history->times.peak && history->times.end < today && real_isfinite(today)))
    return 1;
  const real_t curvature = history->spatial_curvature;
  const real_t distance = equation_transverse_distance(curvature, today);
  if (!(distance > 0. && real_isfinite(distance)) || (curvature > 0. && today * real_sqrt(curvature) >= MATH_PI))
    return 1;
  camb_sampling_t sampling = {
      .spatial_curvature = curvature,
      .transverse_distance = distance,
      .lmax = lmax,
      .mode = mode,
      .lensing_method = options.lensing_method,
      .bispectrum = options.bispectrum,
      .primordial = options.primordial,
      .maximum_phase = mode == CAMB_SCALAR   ? equation_camb_scalar_support(lmax, maximum_phase, options.tensor_phase)
                       : mode == CAMB_VECTOR ? equation_camb_vector_phase(maximum_phase)
                                             : maximum_phase,
      .limber_phi_lmin =
          history->limber_phi_lmin ? history->limber_phi_lmin : equation_cmb_limber_start(options.accuracy),
      .omit_cl_template = options.omit_cl_template,
      .fast_polarization = options.fast_polarization,
      .fast_reionization = options.fast_reionization,
      .sample_boost = sample,
      .accuracy = options.accuracy};
  if (mode == CAMB_SCALAR)
    sampling.maximum_phase = equation_camb_projection_phase(lmax, sampling.maximum_phase, options.primary_only,
                                                            options.primordial, options.accuracy);
  else
    options.windows = NULL;
  if (options.windows) {
    real_t required = camb_window_phase(history, options.windows, lmax, options.accuracy);
    if (!real_isfinite(required) || required > CAMB_GRID_MAXIMUM_PHASE || options.primary_only) return 1;
    sampling.maximum_phase = real_fmax(sampling.maximum_phase, required);
  }
  if (mode == CAMB_TENSOR) {
    sampling.source_cutoff = sampling.maximum_phase * options.accuracy / CAMB_GRID_TENSOR_SOURCE_DIVISOR;
  } else if (mode == CAMB_VECTOR) {
    sampling.source_cutoff = equation_camb_vector_cutoff(sampling.maximum_phase, options.accuracy);
  } else if (options.primary_only) {
    real_t minimum = CAMB_GRID_SCALAR_CUTOFF_PHASE;
    if (curvature > 0.) minimum *= real_fmax(1., today * real_sqrt(curvature));
    sampling.source_cutoff =
        options.accuracy * real_fmax(sampling.maximum_phase, minimum) / CAMB_GRID_PRIMARY_SOURCE_DIVISOR;
    sampling.limber_phi_lmin = 0;
  }
  if (multipole_axis(&sampling, &options, distance / today) || source_axis(history, &sampling, options) ||
      time_axis(history, options.windows, &sampling) || integration_axis(today, &sampling) ||
      (curvature == 0. && bessel_axis(&sampling))) {
    camb_sampling_release(&sampling);
    return 1;
  }
  *out = sampling;
  return 0;
}
