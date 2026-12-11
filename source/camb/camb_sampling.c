/* Flat scalar grids from CAMB 1.6.6 cmbmain.f90, results.f90, bessels.f90
 * and ForUtils RangeUtils.f90. Copyright 2000-2025 Antony Lewis and
 * Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_sampling.h>
#include <constants.h>
#include <equations.h>
#include <flow_real.h>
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

static int extend(mesh_t *mesh, real_t limit, real_t spacing, int logarithmic)
{
  real_t begin = mesh->end;
  if (begin == limit)
    return 0;
  if (!(limit > begin && spacing > 0.) || !real_isfinite(spacing) ||
      mesh->used == maximum_sections || (logarithmic && begin <= 0.))
    return 1;
  real_t length = logarithmic ? real_log(limit / begin) : limit - begin;
  real_t steps =
      length / spacing + 1. - policy_constants.camb_sampling.rounding_tolerance;
  if (!real_isfinite(steps) ||
      steps >= (real_t)(SIZE_MAX / sizeof(real_t) - mesh->intervals))
    return 1;
  size_t count = (size_t)real_fmax(1., steps);
  mesh->sections[mesh->used++] =
      (section_t){begin, length / count, count, logarithmic};
  mesh->intervals += count;
  mesh->end = limit;
  return 0;
}

static int fill(const mesh_t *mesh, size_t limit, int weights,
		camb_axis_t *axis)
{
  if (!mesh->intervals || mesh->intervals >= limit)
    return 1;
  size_t count = mesh->intervals + 1;
  axis->count = count;
  axis->points = malloc(count * sizeof *axis->points);
  if (!axis->points)
    return 1;
  real_t *x = axis->points;
  size_t index = 0;
  for (size_t i = 0; i < mesh->used; ++i) {
    const section_t *s = mesh->sections + i;
    for (size_t j = 0; j < s->intervals; ++j) {
      real_t offset = j * s->step;
      x[index++] =
	  s->logarithmic ? s->begin * real_exp(offset) : s->begin + offset;
    }
  }
  x[index] = mesh->end;
  for (size_t i = 1; i < count; ++i)
    if (!(x[i] > x[i - 1]))
      return 1;
  if (weights) {
    axis->widths = malloc(count * sizeof *axis->widths);
    if (!axis->widths)
      return 1;
    for (size_t i = 0; i < count; ++i)
      axis->widths[i] = equation_trapezoid_width(x, count, i, 1);
  }
  return 0;
}

/* Evolve a sparse set of modes in k, with fine absolute steps around
 * recombination and fine fractional steps on very large scales. */
static int source_axis(const cmb_history_t *history,
		       camb_scalar_sampling_t *out)
{
  const camb_sampling_policy_t *p = &policy_constants.camb_sampling;
  real_t boost = out->accuracy, start = history->times.start;
  real_t today = history->background[history->count - 1].eta;
  real_t log_step = p->source_log_step / boost;
  if (!(history->reionization_start_eta > 0.))
    log_step *= p->no_reionization_log_factor;
  real_t linear_step = p->source_phase_step / start / boost;
  real_t acoustic_step = p->source_acoustic_step / start / boost;
  real_t maximum = out->maximum_phase / today;
  real_t transition = p->source_break / start;
  real_t smooth =
      real_fmax(2. * transition, 2. * p->smooth_ell / today * boost);
  real_t tail = real_log(1. + REAL_C(1.) / (p->smooth_density * boost * boost));
  mesh_t mesh = {.end = p->minimum_phase / today / boost};
  if (extend(&mesh, real_fmin(maximum, linear_step / log_step), log_step, 1) ||
      extend(&mesh, real_fmin(maximum, transition), linear_step, 0) ||
      extend(&mesh, real_fmin(maximum, smooth), acoustic_step, 0) ||
      extend(&mesh, maximum, tail, 1))
    return 1;
  return fill(&mesh, ANGULAR_GRID_MAX_NODES, 0, &out->source_k);
}

/* SetkValuesForInt uses dq/q in the subsequent power integral, not
 * trapezoids in log(q). The final coarse segment supplies the lensing tail. */
static int integration_axis(real_t today, camb_scalar_sampling_t *out)
{
  const camb_sampling_policy_t *p = &policy_constants.camb_sampling;
  real_t boost = out->accuracy, maximum = out->maximum_phase / today;
  real_t logarithmic = real_round(p->integration_log_steps * boost);
  real_t initial = real_round(p->integration_linear_steps * boost);
  real_t step = p->integration_phase_step / today / boost;
  real_t acoustic_step = p->integration_acoustic_step / today / boost;
  real_t tail =
      real_fmax(p->integration_phase_floor, REAL_C(2.) * out->lmax) / today;
  mesh_t mesh = {.end = p->minimum_phase / today / boost};
  if (extend(&mesh, real_fmin(maximum, logarithmic * step),
	     REAL_C(1.) / logarithmic, 1) ||
      extend(&mesh, real_fmin(maximum, initial * step), step, 0) ||
      extend(&mesh, real_fmin(maximum, tail), acoustic_step, 0) ||
      extend(&mesh, maximum, p->integration_tail_step / boost, 0))
    return 1;
  return fill(&mesh, ANGULAR_GRID_MAX_NODES, 1, &out->integration_k);
}

/* The requested late spacing is first rounded to a whole number of
 * intervals. Use that actual spacing on each side of the reionization window. */
static int time_axis(const cmb_history_t *history, camb_scalar_sampling_t *out)
{
  const camb_sampling_policy_t *p = &policy_constants.camb_sampling;
  real_t boost = out->accuracy,
	 today = history->background[history->count - 1].eta;
  real_t start = history->times.start, end = history->times.end;
  real_t qmax = out->maximum_phase / today;
  real_t recombination = real_fmin(p->recombination_phase / qmax / boost,
				   start / p->recombination_steps) /
			 boost;
  real_t late = today / p->late_steps / boost;
  mesh_t mesh = {.end = start};
  if (extend(&mesh, end, recombination, 0))
    return 1;
  mesh_t remaining = {.end = end};
  if (extend(&remaining, today, late, 0))
    return 1;
  late = remaining.sections[0].step;
  real_t begin = real_fmax(end, history->reionization_start_eta);
  real_t finish = history->reionization_end_eta;
  real_t reionization =
      (finish - begin) / real_floor(p->reionization_steps * boost);
  if (reionization > 0. && reionization < late &&
      (extend(&mesh, begin, late, 0) || extend(&mesh, finish, reionization, 0)))
    return 1;
  if (extend(&mesh, today, late, 0))
    return 1;
  return fill(&mesh, ANGULAR_GRID_MAX_NODES, 1, &out->time);
}

static int bessel_axis(camb_scalar_sampling_t *out)
{
  const camb_sampling_policy_t *p = &policy_constants.camb_sampling;
  enum { first_boosted_region = 3 };
  mesh_t mesh = {0};
  real_t maximum = real_floor(out->maximum_phase) + 1.;
  for (size_t region = 0; region < CAMB_BESSEL_REGIONS; ++region) {
    real_t step = p->bessel_spacing[region];
    if (region >= first_boosted_region)
      step /= out->accuracy;
    real_t limit = region + 1 == CAMB_BESSEL_REGIONS
		       ? maximum
		       : real_fmin(maximum, p->bessel_boundary[region]);
    if (extend(&mesh, limit, step, 0))
      return 1;
  }
  return fill(&mesh, SIZE_MAX / sizeof(real_t), 0, &out->bessel);
}

static int multipole_axis(camb_scalar_sampling_t *out)
{
  const camb_sampling_policy_t *p = &policy_constants.camb_sampling;
  enum {
    first_ell = 2,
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
  real_t boost = out->accuracy;
  int last = out->lmax;
  int *ell = malloc((size_t)(last - first_ell + 1) * sizeof *ell);
  if (!ell)
    return 1;
  size_t count = 0;
  int dense = boost >= p->full_ell_boost ? last : reionization_dense_end;
  for (int l = first_ell; l <= dense && l < last; ++l)
    ell[count++] = l;
  if (boost < p->full_ell_boost) {
    for (int l = dense + 1; l <= reionization_end && l < last;
	 l += boost > 1. ? 1 : 2)
      ell[count++] = l;
    int step = (int)real_fmax(minimum_low_step,
			      real_round(p->ell_reionization_step / boost));
    int l = low_begin;
    for (int j = 0; j <= low_intervals && l < last; ++j, l += step)
      ell[count++] = l;
    l -= step;
    step =
	(int)real_fmax(minimum_peak_step, real_round(p->ell_low_step / boost));
    for (int j = 0; j < prepeak_intervals && l + step < last; ++j)
      ell[count++] = (l += step);
    step =
	(int)real_fmax(minimum_peak_step, real_round(p->ell_peak_step / boost));
    for (int j = 0; j < peak_intervals && l + step < last; ++j)
      ell[count++] = (l += step);
    step = (int)real_fmax(minimum_acoustic_step,
			  real_round(p->ell_acoustic_step / boost));
    while (l + step < last)
      ell[count++] = (l += step);
  }
  ell[count++] = last;
  out->ell = ell;
  out->ell_count = count;
  return 0;
}

int camb_axis_valid(const camb_axis_t *axis, int weighted)
{
  if (!axis || !axis->points || axis->count < 2 || (weighted && !axis->widths))
    return 0;
  for (size_t i = 0; i < axis->count; ++i)
    if (!real_isfinite(axis->points[i]) ||
	(i && axis->points[i] <= axis->points[i - 1]) ||
	(weighted &&
	 (!(axis->widths[i] > 0.) || !real_isfinite(axis->widths[i]))))
      return 0;
  return 1;
}

int camb_source_grid_valid(const camb_scalar_sampling_t *s)
{
  return s && s->source_k.count <= ANGULAR_GRID_MAX_NODES &&
	 s->time.count >= 3 && s->time.count <= ANGULAR_GRID_MAX_NODES &&
	 s->accuracy >= CAMB_MIN_BOOST && s->accuracy <= CAMB_MAX_BOOST &&
	 camb_axis_valid(&s->source_k, 0) && camb_axis_valid(&s->time, 1) &&
	 s->source_k.points[0] > 0. && s->time.points[0] > 0.;
}

void camb_axis_release(camb_axis_t *axis)
{
  if (!axis)
    return;
  free(axis->points);
  free(axis->widths);
  *axis = (camb_axis_t){0};
}

/* InitTransfer overshoots a regional boundary by up to one step. The
 * final logarithmic section fixes its upper endpoint instead. */
static int transfer_region(camb_axis_t *axis, real_t end, real_t density,
			   int logarithmic, int tail)
{
  real_t begin = axis->points[axis->count - 1];
  if (end <= begin)
    return 0;
  real_t span = logarithmic ? real_log(end / begin) : end - begin;
  real_t steps = real_floor(span * density) + 1.;
  if (!(steps > 0. && steps <= ANGULAR_GRID_MAX_NODES - axis->count))
    return 1;
  size_t count = (size_t)steps;
  if (tail) {
    real_t margin = policy_constants.cmb_history.nonlinear_k_overshoot;
    density = count / real_log(end * margin / begin);
  }
  for (size_t i = 1; i <= count; ++i) {
    real_t offset = i / density;
    real_t point = logarithmic ? begin * real_exp(offset) : begin + offset;
    if (!real_isfinite(point) || point <= axis->points[axis->count - 1])
      return 1;
    axis->points[axis->count++] = point;
  }
  return 0;
}

int camb_matter_sampling(const cmb_history_t *history,
			 const camb_axis_t *source, real_t maximum_k,
			 real_t accuracy, int high_precision, camb_axis_t *out)
{
  const camb_sampling_policy_t *p = &policy_constants.camb_sampling;
  if (!history || history->spatial_curvature != 0. || !out || out == source ||
      !(history->times.start > 0.) || !real_isfinite(history->times.start) ||
      !(accuracy >= CAMB_MIN_BOOST && accuracy <= CAMB_MAX_BOOST) ||
      !(maximum_k > p->transfer_first_k) || !real_isfinite(maximum_k))
    return 1;
  if (source) {
    if (source->count > ANGULAR_GRID_MAX_NODES || !camb_axis_valid(source, 0) ||
	source->points[0] <= 0.)
      return 1;
  }
  real_t start = history->times.start;
  real_t boost =
      accuracy * (high_precision
		      ? policy_constants.cmb_history.nonlinear_transfer_boost
		      : 1.);
  camb_axis_t axis = {.points = malloc(ANGULAR_GRID_MAX_NODES * sizeof(real_t)),
		      .count = 1};
  if (!axis.points)
    return 1;
  axis.points[0] = p->transfer_first_k;
  if (transfer_region(&axis, p->transfer_superhorizon_end / start,
		      p->transfer_superhorizon_density * boost, 1, 0) ||
      transfer_region(&axis, p->transfer_linear_start / start,
		      p->transfer_horizon_density * boost, 1, 0) ||
      transfer_region(
	  &axis, real_fmin(maximum_k, p->transfer_linear_end / start),
	  p->transfer_linear_density * boost * p->transfer_linear_refinement, 0,
	  0) ||
      transfer_region(&axis,
		      real_fmin(maximum_k, p->transfer_oscillation_end / start),
		      p->transfer_oscillation_density * boost, 1, 0) ||
      transfer_region(
	  &axis, maximum_k,
	  policy_constants.cmb_history.nonlinear_high_k_density * boost, 1, 1))
    goto fail;
  if (source) {
    real_t cutoff = source->points[source->count - 1] + p->transfer_merge_gap;
    size_t i = 0;
    while (i < axis.count && axis.points[i] <= cutoff)
      ++i;
    size_t extra = axis.count - i;
    if (extra > ANGULAR_GRID_MAX_NODES - source->count)
      goto fail;
    memmove(axis.points + source->count, axis.points + i,
	    extra * sizeof(real_t));
    memcpy(axis.points, source->points, source->count * sizeof(real_t));
    axis.count = source->count + extra;
  }
  *out = axis;
  return 0;
fail:
  camb_axis_release(&axis);
  return 1;
}

void camb_scalar_sampling_release(camb_scalar_sampling_t *sampling)
{
  if (!sampling)
    return;
  camb_axis_t *axes[] = {&sampling->source_k, &sampling->integration_k,
			 &sampling->time, &sampling->bessel};
  for (size_t i = 0; i < sizeof axes / sizeof axes[0]; ++i)
    camb_axis_release(axes[i]);
  free(sampling->ell);
  *sampling = (camb_scalar_sampling_t){0};
}

int camb_scalar_sampling(const cmb_history_t *history, int lmax,
			 real_t maximum_phase, real_t accuracy,
			 camb_scalar_sampling_t *out)
{
  if (!history || history->count < 2 || !history->background ||
      history->spatial_curvature != 0. || !out || lmax < 2 ||
      lmax > ANGULAR_GRID_MAX_ELL ||
      !(maximum_phase >= lmax &&
	maximum_phase <= policy_constants.camb_sampling.maximum_phase) ||
      !(accuracy >= CAMB_MIN_BOOST && accuracy <= CAMB_MAX_BOOST))
    return 1;
  real_t today = history->background[history->count - 1].eta;
  if (!(history->times.start > 0. &&
	history->times.peak > history->times.start &&
	history->times.end > history->times.peak &&
	history->times.end < today && real_isfinite(today)))
    return 1;
  camb_scalar_sampling_t sampling = {
      .lmax = lmax,
      .maximum_phase = equation_camb_scalar_phase(lmax, maximum_phase),
      .limber_phi_lmin = history->limber_phi_lmin
			     ? history->limber_phi_lmin
			     : equation_cmb_limber_start(accuracy),
      .accuracy = accuracy};
  if (source_axis(history, &sampling) || integration_axis(today, &sampling) ||
      time_axis(history, &sampling) || bessel_axis(&sampling) ||
      multipole_axis(&sampling)) {
    camb_scalar_sampling_release(&sampling);
    return 1;
  }
  *out = sampling;
  return 0;
}
