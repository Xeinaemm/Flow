/* CAMB results.f90 (WindowKmaxForL, SetTimeSteps), SourceWindows.f90
 * and ForUtils RangeUtils.f90. Copyright 2000-2025 Antony Lewis and
 * Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_source_window.h>
#include <camb/camb_spline.h>
#include <camb/camb_window_sampling.h>
#include <constants.h>
#include <equations.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

/** One interval with the requested spacing and the spacing after rounding. */
struct time_region {
  real_t begin, end, request, step;
  size_t intervals;
};

/** Nonoverlapping intervals used while merging time-step requests. */
struct time_regions {
  struct time_region region[CAMB_TIME_REGIONS];
  size_t count;
};

/** Check which tracers accept an analytic selection or a tabulated distribution.
 * @param field One indexed observable.
 * @return Nonzero for a supported combination.
 */
static int valid_tracer(const camb_redshift_window_t* field) {
  return field->kind == CAMB_WINDOW_COUNTS || field->kind == CAMB_WINDOW_LENSING ||
         (field->kind == CAMB_WINDOW_21CM && !field->splined);
}

int camb_window_layout_valid(const camb_window_grid_t* windows) {
  if (!windows || !windows->count || windows->count > CAMB_MAX_WINDOWS) return 0;
  size_t next = windows->count;
  int line = 0;
  for (size_t i = 0; i < windows->count; ++i) {
    const camb_window_support_t* support = windows->support + i;
    if (!valid_tracer(&support->field)) return 0;
    line |= support->field.kind == CAMB_WINDOW_21CM;
    if (!support->magnification) continue;
    if (support->field.kind != CAMB_WINDOW_COUNTS || support->magnification != next) return 0;
    ++next;
  }
  const unsigned supported = CAMB_21CM_VELOCITY_DISTORTION | CAMB_21CM_OMIT_BASIC | CAMB_21CM_EVOLVE_IONIZATION |
                             CAMB_21CM_FRACTIONAL_POWER | CAMB_21CM_PHOTON_DIPOLE | CAMB_21CM_PHOTON_QUADRUPOLE |
                             CAMB_21CM_EXTRA | CAMB_21CM_EVOLVE_SPIN | CAMB_21CM_REIONIZATION_POLARIZATION;
  if ((windows->line_terms & CAMB_21CM_REIONIZATION_POLARIZATION) && windows->count != 1) return 0;
  return next == windows->sources && line == windows->has_21cm && !(windows->line_terms & ~supported) &&
         (line || !windows->line_terms);
}

camb_expansion_t camb_window_expansion(const cmb_history_t* history, real_t eta) {
  const late_point_t* axis = history->background;
  size_t lo = 0, hi = history->count - 1;
  while (hi > lo + 1) {
    size_t mid = lo + (hi - lo) / 2;
    if (axis[mid].eta < eta)
      lo = mid;
    else
      hi = mid;
  }
  real_t f = (eta - axis[lo].eta) / (axis[hi].eta - axis[lo].eta);
  return camb_expansion_at(axis + lo, f);
}

/** Convert the redshift peak and width to the distances used by WindowKmaxForL.
 * @param history Flat expansion history.
 * @param field Gaussian or splined selection and observable.
 * @param support Destination for peak times and radial distances.
 * @return Zero on success and nonzero for invalid support.
 */
static int distances(const cmb_history_t* history, const camb_redshift_window_t* field,
                     camb_window_support_t* support) {
  const real_t peak_sigmas = 3., redshift_floor = REAL_C(.05);
  if (!valid_tracer(field) || !real_isfinite(field->count_slope)) return 1;
  camb_window_scales_t scales = {0};
  if (field->splined) {
    if (camb_splined_window_scales(field->splined, &scales)) return 1;
  } else {
    real_t z = field->selection.redshift, sigma = field->selection.sigma;
    /* A frequency Gaussian is uniform in a. Estimate its redshift width
     * only for the peak, Limber threshold and wavenumber range. */
    if (field->kind == CAMB_WINDOW_21CM) sigma *= (1. + z) * (1. + z);
    if (!(z > 0. && sigma > 0.) || !real_isfinite(z + peak_sigmas * sigma) || !real_isfinite(field->selection.bias))
      return 1;
    scales = (camb_window_scales_t){
        .redshift = z, .sigma = sigma, .high = z + peak_sigmas * sigma, .low = real_fmax(0., z - peak_sigmas * sigma)};
  }
  real_t today = history->background[history->count - 1].eta;
  real_t a = equation_scale_factor(scales.redshift);
  real_t peak = cmb_history_age_at(history, a);
  real_t near = cmb_history_age_at(history, equation_scale_factor(real_fmax(redshift_floor, scales.low)));
  support->field = *field;
  support->peak_density = scales.amplitude;
  support->distance = today - peak;
  support->minimum_distance = real_fmin(support->distance, today - near);
  support->peak_start = cmb_history_age_at(history, equation_scale_factor(scales.high));
  support->peak_end = cmb_history_age_at(history, equation_scale_factor(scales.low));
  support->sigma_time = scales.sigma * a / camb_window_expansion(history, peak).conformal_hubble;
  return !(support->minimum_distance > 0. && support->sigma_time > 0. && support->peak_end > support->peak_start);
}

/** Calculate the wavenumber support of a window for one angular limit.
 * @param window Peak geometry and observable.
 * @param ell Highest order using the support.
 * @param boost Combined accuracy and Kmax boosts.
 * @return Maximum comoving wavenumber in inverse Mpc.
 */
static real_t maximum_k(const camb_window_support_t* window, int ell, real_t boost) {
  if (window->field.kind == CAMB_WINDOW_LENSING) return boost * CAMB_WINDOW_LENS_PHASE * ell / window->distance;
  real_t angular = CAMB_WINDOW_DENSITY_PHASE * ell / window->minimum_distance;
  real_t radial = real_fmin(CAMB_WINDOW_RADIAL_CAP, 1. / window->sigma_time);
  return boost * real_fmax(CAMB_WINDOW_RADIAL_FLOOR, real_fmax(angular, radial));
}

/** Find the first-order Limber switch used to design the source grids.
 * @param window Geometry of the redshift selection.
 * @param options User controls for the shared lensing and window projections.
 * @param lmax Final scalar multipole.
 * @param boost Time sampling accuracy.
 * @return First Limber order, or a negative value on overflow.
 */
static int first_order_switch(const camb_window_support_t* window, const camb_window_options_t* options, int lmax,
                              real_t boost) {
  if (!options->limber) return lmax;
  real_t transition = window->field.kind == CAMB_WINDOW_LENSING
                          ? CAMB_WINDOW_LENS_SWITCH
                          : CAMB_WINDOW_COUNTS_SWITCH * window->distance / window->sigma_time;
  real_t order = real_fmax(options->limber_phi_lmin, real_round(boost * transition));
  return order <= INT_MAX ? (int)order : -1;
}

real_t camb_window_phase(const cmb_history_t* history, const camb_window_options_t* options, int lmax,
                         real_t accuracy) {
  if (!history || history->count < 2 || !history->background || history->spatial_curvature != 0. || !options ||
      !options->items || !options->count || options->count > CAMB_MAX_WINDOWS ||
      options->counts.comoving_density_rate || !(options->kmax_boost >= 0.) || !real_isfinite(options->kmax_boost) ||
      !(accuracy >= CAMB_MIN_BOOST && accuracy <= CAMB_MAX_BOOST) || lmax < 2 || lmax > ANGULAR_GRID_MAX_ELL)
    return NAN;
  real_t boost = accuracy * (options->kmax_boost ? options->kmax_boost : 1.);
  real_t k = 0.;
  for (size_t i = 0; i < options->count; ++i) {
    camb_window_support_t support = {0};
    if (distances(history, options->items + i, &support)) return NAN;
    k = real_fmax(k, maximum_k(&support, lmax, boost));
    int lens = support.field.kind == CAMB_WINDOW_LENSING;
    if (lens || (support.field.kind == CAMB_WINDOW_COUNTS && options->counts.magnification)) {
      int order = first_order_switch(&support, options, lmax, accuracy);
      if (order < 0) return NAN;
      real_t rate = boost * CAMB_WINDOW_LENS_PHASE / support.distance;
      k = real_fmax(k, rate * real_fmax(lmax, CAMB_WINDOW_LENS_DIRECT_FACTOR * real_fmin(lmax, order)));
    }
  }
  real_t phase = k * history->background[history->count - 1].eta;
  return options->omit_remapping ? real_fmax(phase, lmax + CAMB_GRID_UNLENSED_MARGIN) : phase;
}

/** Add a linear subinterval, following TRanges' fractional rounding tolerance.
 * @param regions Ordered intervals being constructed.
 * @param begin First time in Mpc.
 * @param end Last time in Mpc.
 * @param request Maximum requested spacing in Mpc before rounding.
 * @return Zero on success or nonzero on invalid or excessive sampling.
 */
static int append_region(struct time_regions* regions, real_t begin, real_t end, real_t request) {
  if (end == begin) return 0;
  if (!(end > begin && request > 0.) || regions->count >= CAMB_TIME_REGIONS) return 1;
  real_t count = real_fmax(1., (end - begin) / request + 1. - CAMB_GRID_ROUNDING_TOLERANCE);
  if (!real_isfinite(count) || count > ANGULAR_GRID_MAX_NODES) return 1;
  size_t intervals = (size_t)count;
  regions->region[regions->count++] = (struct time_region){begin, end, request, (end - begin) / intervals, intervals};
  return 0;
}

/** Merge an isolated short interval into a neighbor when its requested
 * step permits the change. CAMB considers the later neighbor first.
 * @param regions Contiguous regions after splitting at new endpoints.
 */
static void merge_short_regions(struct time_regions* regions) {
  const real_t tolerance = CAMB_GRID_ROUNDING_TOLERANCE;
  for (size_t i = regions->count; i-- > 0;) {
    struct time_region* r = regions->region + i;
    if (r->intervals != 1 || r->request < r->step) continue;
    struct time_region* join;
    if (i + 1 < regions->count && r->step <= r[1].step && r[1].step <= r->request) {
      join = r + 1;
      join->begin = r->begin;
    } else if (i && r->step <= r[-1].step && (r[-1].step <= r->request || r->step < r[-1].step * tolerance)) {
      join = r - 1;
      join->end = r->end;
    } else
      continue;
    if (r->step > join->step * tolerance) ++join->intervals;
    join->step = (join->end - join->begin) / join->intervals;
    --regions->count;
    memmove(r, r + 1, (regions->count - i) * sizeof *r);
  }
}

/** Overlay one finer time request on the current grid. Existing boundaries
 * inside a fully replaced range are discarded before rounding the pieces.
 * @param regions Current sorted regions spanning the entire time domain.
 * @param begin Lower time of the request in Mpc.
 * @param end Upper time in Mpc.
 * @param count Requested number of intervals.
 * @return Zero on success and nonzero on excessive or inconsistent sampling.
 */
static int refine(struct time_regions* regions, real_t begin, real_t end, real_t count) {
  if (!(count >= 1. && count <= ANGULAR_GRID_MAX_NODES && end > begin)) return 1;
  real_t step = (end - begin) / count;
  struct time_regions next = {0};
  real_t cursor = begin;
  for (size_t i = 0; i < regions->count; ++i) {
    const struct time_region* old = regions->region + i;
    if (old->end <= begin || old->begin >= end) {
      if (old->begin >= end && cursor < end) {
        if (append_region(&next, cursor, end, step)) return 1;
        cursor = end;
      }
      if (append_region(&next, old->begin, old->end, old->step)) return 1;
      continue;
    }
    if (begin >= old->begin && end <= old->end && step >= old->step) return 0;
    if (begin <= old->begin && end >= old->end && step <= old->step) continue;
    real_t left = real_fmax(begin, old->begin), right = real_fmin(end, old->end);
    if (append_region(&next, old->begin, left, old->step) || append_region(&next, cursor, left, step) ||
        append_region(&next, left, right, real_fmin(old->step, step)) ||
        append_region(&next, right, old->end, old->step))
      return 1;
    cursor = right;
  }
  if (cursor < end && append_region(&next, cursor, end, step)) return 1;
  merge_short_regions(&next);
  *regions = next;
  return 0;
}

/** Locate the first rise and fall of the selection on the thermal grid.
 * @param history Thermal grid and expansion history.
 * @param window Tabulated window receiving the time interval in Mpc.
 * @param threshold Absolute density threshold in redshift.
 * @return Zero for a resolved interval or nonzero if the table has no support.
 */
static int spline_support(const cmb_history_t* history, camb_window_support_t* window, real_t threshold) {
  const camb_thermal_times_t* times = &history->times;
  const real_t today = history->background[history->count - 1].eta;
  if (times->count < 3 || times->count > ANGULAR_GRID_MAX_NODES) return 1;
  real_t previous = times->first;
  window->start = 0.;
  window->end = today;
  for (size_t j = 1; j + 1 < times->count; ++j) {
    real_t eta = times->first * real_exp(j * times->log_step);
    if (eta >= history->background[0].eta) {
      real_t a = camb_window_expansion(history, eta).a;
      if (a > CAMB_WINDOW_MINIMUM_SCALE) {
        real_t density;
        if (camb_splined_window_z(window->field.splined, equation_redshift(a), &density, NULL)) return 1;
        if (!window->start && density > threshold)
          window->start = real_fmax(times->start, previous);
        else if (window->start && density < threshold) {
          window->end = real_fmin(today, eta + (eta - previous));
          break;
        }
      }
    }
    previous = eta;
  }
  return !(window->start > 0. && window->end > window->start);
}

/** Bracket the selection tails on CAMB's log-time thermal mesh.
 * @param history Thermal grid and background.
 * @param window Geometry receiving start and end times in Mpc.
 * @return Zero on success or nonzero if the window misses the thermal mesh.
 */
static int thermal_support(const cmb_history_t* history, camb_window_support_t* window) {
  const real_t amplitude_limit = REAL_C(1e-8);
  const camb_gaussian_window_t* g = &window->field.selection;
  const camb_thermal_times_t* times = &history->times;
  const real_t today = history->background[history->count - 1].eta;
  if (!(times->log_step > 0. && times->first > 0.)) return 1;
  if (window->field.splined) return spline_support(history, window, amplitude_limit * window->peak_density);
  real_t width = real_sqrt(-2. * real_log(amplitude_limit)) * g->sigma;
  int line = window->field.kind == CAMB_WINDOW_21CM;
  real_t center = equation_scale_factor(g->redshift);
  real_t low = line ? center - width : equation_scale_factor(g->redshift + width);
  real_t high = line ? center + width : equation_scale_factor(real_fmax(0., g->redshift - width));
  real_t begin = cmb_history_age_at(history, real_fmax(CAMB_WINDOW_MINIMUM_SCALE, low));
  real_t end = cmb_history_age_at(history, real_fmin(1., high));
  real_t first = real_floor(real_log(begin / times->first) / times->log_step);
  real_t last = real_floor(real_log(end / times->first) / times->log_step) + 1.;
  window->start = real_fmax(times->start, times->first * real_exp(first * times->log_step));
  /* The reference extends the first knot beyond the tail by the width of
   * the preceding thermal interval. */
  real_t after = times->first * real_exp(last * times->log_step);
  window->end = real_fmin(today, after * (2. - real_exp(-times->log_step)));
  return !(window->end > window->start);
}

/** Merge a selection's broad support and the denser region around its peak.
 * @param history Thermal and expansion history.
 * @param options Shared source settings.
 * @param grid Scalar grid with angular and phase limits.
 * @param regions Time mesh to refine.
 * @param window Window support receiving the expanded source limits.
 * @return Zero on success or nonzero on an unsupported resolution.
 */
static int refine_window(const cmb_history_t* history, const camb_window_options_t* options,
                         const camb_sampling_t* grid, struct time_regions* regions, camb_window_support_t* window) {
  const real_t lens_step = 100., count_intervals = 150., peak_intervals = 60.;
  const real_t steps_per_sigma = 8., phase_step = 3., padding_before = 3., padding_after = 2.;
  int lens = window->field.kind == CAMB_WINDOW_LENSING;
  real_t today = history->background[history->count - 1].eta, boost = grid->accuracy;
  if (thermal_support(history, window)) return 1;
  real_t end = lens ? today : window->end;
  real_t length = end - window->start;
  real_t intervals = real_round(boost * (lens ? window->distance / lens_step : count_intervals));
  const real_t photon_window_refinement = 3.;
  if (window->field.kind == CAMB_WINDOW_21CM &&
      (options->line_terms & (CAMB_21CM_PHOTON_DIPOLE | CAMB_21CM_PHOTON_QUADRUPOLE)))
    intervals *= photon_window_refinement;
  window->limber_ell = first_order_switch(window, options, grid->lmax, boost);
  if (window->limber_ell < 0) return 1;
  real_t effective_k = maximum_k(window, window->limber_ell, boost * (options->kmax_boost ? options->kmax_boost : 1.));
  intervals = real_fmax(intervals, real_round(boost * length * effective_k / phase_step));
  if (!lens && window->sigma_time * intervals < length * steps_per_sigma)
    intervals = real_round(boost * length / window->sigma_time * steps_per_sigma);
  if (!(intervals > 0. && intervals <= ANGULAR_GRID_MAX_NODES)) return 1;
  real_t step = length / intervals;
  window->start = real_fmax(history->times.start, window->start - step * padding_before);
  end = real_fmin(today, end + step * padding_after);
  if (refine(regions, window->start, end, intervals)) return 1;
  real_t peak = real_round(peak_intervals * boost);
  if (!lens && window->peak_end - window->peak_start < peak * step &&
      refine(regions, real_fmax(history->times.start, window->peak_start), window->peak_end, peak))
    return 1;
  return 0;
}

/** Return the first sampled order at or above the switch, or the final order.
 * @param grid Scalar mesh with increasing multipoles.
 * @param start Minimum order for one source.
 * @return Upper order for estimating explicit Bessel support.
 */
static int transition_order(const camb_sampling_t* grid, unsigned start) {
  for (size_t j = 0; j < grid->ell_count; ++j)
    if ((unsigned)grid->ell[j] >= start) return grid->ell[j];
  return grid->lmax;
}

real_t camb_window_resolved_q(const camb_sampling_t* grid, const camb_window_support_t* window, int ell) {
  real_t q = maximum_k(window, ell, grid->accuracy * grid->windows->kmax_boost);
  if (window->field.kind != CAMB_WINDOW_LENSING)
    q = real_fmax(q, CAMB_WINDOW_RESOLVED_SIGMAS * grid->accuracy / window->sigma_time);
  return q;
}

void camb_window_radial_limits(camb_sampling_t* grid) {
  const real_t cmb_limit = 3000., cmb_extent = REAL_C(2.5), no_cmb_phase = 5000., deflection_extent = 25.;
  camb_window_grid_t* windows = grid->windows;
  real_t today = grid->time.points[grid->time.count - 1];
  real_t maximum = grid->maximum_phase / today;
  real_t boost = grid->accuracy;
  real_t cmb_phase = real_fmin(grid->lmax, cmb_limit) * cmb_extent * boost;
  real_t counts = windows->omit_cmb ? 0. : real_fmin(maximum, cmb_phase / today);
  real_t lens = 0.;
  windows->narrow = 0;
  windows->tail_ell = CAMB_WINDOW_TAIL_MIN_ELL;
  windows->farthest = 0.;
  for (size_t w = 0; w < windows->count; ++w) {
    camb_window_support_t* window = windows->support + w;
    int order = transition_order(grid, (unsigned)window->limber_ell);
    window->switch_order = order;
    window->resolved_q = camb_window_resolved_q(grid, window, order);
    counts = real_fmax(counts, window->resolved_q);
    if (window->field.kind == CAMB_WINDOW_LENSING || window->magnification) {
      real_t direct = CAMB_WINDOW_LENS_DIRECT_FACTOR * boost * windows->kmax_boost * CAMB_WINDOW_LENS_PHASE * order /
                      window->distance;
      lens = real_fmax(lens, direct);
    }
    if (window->field.kind == CAMB_WINDOW_LENSING) continue;
    int line = window->field.kind == CAMB_WINDOW_21CM;
    windows->farthest = real_fmax(windows->farthest, window->distance);
    windows->narrow |= line || window->sigma_time < CAMB_WINDOW_NARROW_RATIO * window->distance;
    real_t extent = line ? CAMB_WINDOW_TAIL_MAX_ELL : CAMB_WINDOW_TAIL_WIDTHS * window->distance / window->sigma_time;
    windows->tail_ell = real_fmax(windows->tail_ell, real_fmin(CAMB_WINDOW_TAIL_MAX_ELL, extent));
  }
  windows->counts_q = counts;
  windows->lens_q = real_fmax(counts, real_fmin(lens, maximum));
  real_t phase = grid->maximum_phase;
  if (windows->limber) {
    phase = windows->omit_cmb ? no_cmb_phase
                              : real_fmax(cmb_phase, equation_camb_integral_phase(grid->lmax, 1., boost) + 1.);
    if (!windows->omit_cmb_lensing) {
      int ell = transition_order(grid, grid->limber_phi_lmin);
      phase = real_fmax(phase, ell * deflection_extent * boost);
    }
    phase = real_fmax(phase, windows->lens_q * today);
  }
  windows->bessel_phase = real_fmin(phase, grid->maximum_phase);
}

/** Resolve late-time intervals before including reionization and window knots.
 * @param history Initialized background and scattering history.
 * @param grid Sampling geometry and active perturbation type.
 * @param has_windows Nonzero when redshift windows require their own late resolution.
 * @param late Base late-time step in Mpc.
 * @param regions Output interval list already containing recombination.
 * @return Zero on success, nonzero if the requested spacing cannot be represented.
 */
static int late_regions(const cmb_history_t* history, camb_sampling_t* grid, int has_windows, real_t late,
                        struct time_regions* regions) {
  real_t today = history->background[history->count - 1].eta;
  real_t start = history->times.end;
  real_t begin = real_fmax(CAMB_GRID_SMOOTH_START, CAMB_GRID_SMOOTH_DELAY * start);
  real_t end = today - CAMB_GRID_SMOOTH_TODAY_MARGIN;
  const camb_dark_energy_t* dark = &history->dark_energy;
  int smooth =
      dark->kind != CAMB_DE_QUINTESSENCE && (!dark->table || dark->table_step_mpc > CAMB_GRID_SMOOTH_DARK_STEP);
  grid->late_time_factor = 1.;
  if (!smooth || grid->spatial_curvature || grid->mode != CAMB_SCALAR || has_windows || end <= begin)
    return append_region(regions, start, today, late);
  grid->late_time_factor = CAMB_GRID_SMOOTH_LATE_FACTOR;
  if (append_region(regions, start, begin, late) ||
      append_region(regions, begin, end, late * CAMB_GRID_SMOOTH_LATE_FACTOR) ||
      append_region(regions, end, today, late))
    return 1;
  real_t complete = history->reionization_end_eta;
  if (complete > 0. && complete < end) {
    begin = real_fmax(begin, complete);
    end = real_fmin(end, real_fmax(complete + CAMB_GRID_REIONIZATION_TAIL, CAMB_GRID_REIONIZATION_END));
    if (end > begin) return refine(regions, begin, end, (end - begin) / late);
  }
  return 0;
}

int camb_source_time_axis(const cmb_history_t* history, const camb_window_options_t* options, real_t late,
                          camb_sampling_t* grid) {
  if (!history || history->count < 2 || !history->background || !grid || grid->windows || grid->time.count ||
      !camb_multipoles_valid(grid) || !(late > 0.) ||
      (options &&
       (grid->mode != CAMB_SCALAR || !real_isfinite(camb_window_phase(history, options, grid->lmax, grid->accuracy)))))
    return 1;
  real_t today = history->background[history->count - 1].eta;
  struct time_regions regions = {0};
  if (append_region(&regions, history->times.start, history->times.end, grid->recombination_step) ||
      late_regions(history, grid, options != NULL, late, &regions))
    return 1;
  real_t earliest = today;
  camb_window_grid_t* windows = NULL;
  if (options) {
    windows = calloc(1, sizeof *windows + options->count * sizeof *windows->support);
    if (!windows) return 1;
    grid->windows = windows;
    windows->count = windows->sources = options->count;
    windows->counts = options->counts;
    windows->has_21cm = camb_windows_have_21cm(options);
    windows->line_terms = options->line_terms;
    windows->evolve_counts = options->evolve_counts;
    windows->limber = options->limber;
    windows->omit_cmb = options->omit_cmb;
    windows->omit_cmb_lensing = options->omit_cmb_lensing;
    for (size_t i = 0; i < windows->count; ++i) {
      camb_window_support_t* support = windows->support + i;
      if (distances(history, options->items + i, support) || refine_window(history, options, grid, &regions, support))
        return 1;
      if (support->field.kind == CAMB_WINDOW_COUNTS && options->counts.magnification)
        support->magnification = windows->sources++;
      earliest = real_fmin(earliest, support->start);
    }
  }
  if (history->reionization_start_eta > 0. && history->reionization_end_eta > history->reionization_start_eta &&
      refine(&regions, history->reionization_start_eta, history->reionization_end_eta,
             real_floor(CAMB_GRID_REIONIZATION_STEPS * grid->accuracy)))
    return 1;
  size_t count = 1;
  grid->time_region_count = regions.count;
  for (size_t i = 0; i < regions.count; ++i) {
    count += regions.region[i].intervals;
    grid->time_region_end[i] = count - 1;
  }
  if (count < 3 || count > ANGULAR_GRID_MAX_NODES) return 1;
  camb_axis_t* time = &grid->time;
  time->count = count;
  time->points = malloc(count * sizeof *time->points);
  time->widths = malloc(count * sizeof *time->widths);
  if (!time->points || !time->widths) return 1;
  size_t index = 0;
  for (size_t i = 0; i < regions.count; ++i) {
    const struct time_region* r = regions.region + i;
    for (size_t j = 0; j < r->intervals; ++j) time->points[index++] = r->begin + j * r->step;
  }
  time->points[index] = today;
  for (size_t i = 0; i < count; ++i) time->widths[i] = equation_trapezoid_width(time->points, count, i, 1);
  if (!windows) return !camb_axis_valid(time, 1) || !camb_time_regions_valid(grid);
  windows->first_time = camb_spline_interval(time->points, count, earliest);
  windows->phi_start = camb_spline_interval(time->points, count, history->times.peak);
  for (size_t w = 0; w < windows->count; ++w) {
    camb_window_support_t* support = windows->support + w;
    support->first_time = camb_spline_interval(time->points, count, support->start);
    support->last_time = support->field.kind == CAMB_WINDOW_LENSING || support->magnification
                             ? count - 2
                             : camb_spline_interval(time->points, count, support->end);
  }
  if (options->limber) grid->limber_phi_lmin = options->limber_phi_lmin;
  windows->kmax_boost = options->kmax_boost ? options->kmax_boost : 1.;
  camb_window_radial_limits(grid);
  return !camb_axis_valid(time, 1) || !camb_time_regions_valid(grid);
}
