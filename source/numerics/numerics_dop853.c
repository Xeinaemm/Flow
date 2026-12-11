/* Dormand-Prince 8(5,3) with seventh-order continuous output. The
 * coefficients and adaptive-step policy live in constants.h. */
#include <constants.h>
#include <numerics/numerics_dop853.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static const real_t dop853_c[DOP853_STAGE_COUNT] = DOP853_C_VALUES;
static const real_t dop853_a[DOP853_STAGE_COUNT][DOP853_STAGE_COUNT] = DOP853_A_VALUES;
static const real_t dop853_b[DOP853_UPDATE_STAGES] = DOP853_B_VALUES;
static const real_t dop853_e5[DOP853_ERR_STAGES] = DOP853_E5_VALUES;
static const real_t dop853_e3[DOP853_ERR_STAGES] = DOP853_E3_VALUES;
static const real_t dop853_d[DOP853_DENSE_STAGES][DOP853_STAGE_COUNT] = DOP853_D_VALUES;

/** Reuse the same storage for every step. The previous derivative is
 * retained on retries and the final one becomes the next initial slope. */
struct step {
  const dop853_system_t* system;
  dop853_result_t* result;
  real_t* slope[DOP853_STAGE_COUNT];
  real_t* coeff[DOP853_INTERPOLATION_TERMS];
  real_t *trial, *temporary, *scale;
};

/** Workspace row count and endpoint polynomial term count per step. */
enum {
  work_rows = DOP853_STAGE_COUNT + DOP853_INTERPOLATION_TERMS + 3,
  endpoint_terms = DOP853_INTERPOLATION_TERMS - DOP853_DENSE_STAGES
};

/** Validate all caller-owned extents and coordinates before writing.
 * @param p Problem description and tolerances.
 * @param begin Start coordinate of integration.
 * @param end End coordinate of integration (must satisfy end >= begin).
 * @param y Initial state vector of length @c p->dimension.
 * @param samples Optional nondecreasing sample specification.
 * @return One if all arguments are valid, zero otherwise. */
static int valid_problem(const dop853_system_t* p, real_t begin, real_t end, const real_t* y,
                         const dop853_samples_t* samples) {
  if (!p || !p->rhs || !p->dimension || !p->absolute_tolerance || !y ||
      p->dimension > SIZE_MAX / sizeof(real_t) / work_rows || !real_isfinite(begin) || !(end >= begin) ||
      !real_isfinite(end - begin) || !(p->maximum_step > 0.) || !real_isfinite(p->maximum_step) ||
      !(p->relative_tolerance >= DOP853_MIN_TOLERANCE_EPS * REAL_EPSILON) || !real_isfinite(p->relative_tolerance))
    return 0;
  if (samples && samples->count) {
    if (!samples->coordinates || !samples->values || samples->count > SIZE_MAX / sizeof(real_t) / p->dimension)
      return 0;
    real_t previous = begin;
    for (size_t i = 0; i < samples->count; ++i) {
      real_t x = samples->coordinates[i];
      if (!(x >= previous && x <= end)) return 0;
      previous = x;
    }
  }
  for (size_t j = 0; j < p->dimension; ++j)
    if (!real_isfinite(y[j]) || !(p->absolute_tolerance[j] > 0.) || !real_isfinite(p->absolute_tolerance[j])) return 0;
  return 1;
}

/** Compute one stage, rejecting nonfinite states and incomplete slopes.
 * @param step Solver workspace and evaluation counter.
 * @param index Stage slot to fill in @c step->slope.
 * @param x Independent coordinate for evaluation.
 * @param y State vector of length @c step->system->dimension.
 * @return Zero on success, one if any state or slope is nonfinite or the RHS fails. */
static int evaluate(struct step* step, size_t index, real_t x, const real_t* y) {
  const dop853_system_t* p = step->system;
  real_t* slope = step->slope[index];
  for (size_t j = 0; j < p->dimension; ++j) {
    if (!real_isfinite(y[j])) return 1;
    slope[j] = NAN;
  }
  ++step->result->evaluations;
  if (p->rhs(p->context, x, y, slope)) return 1;
  for (size_t j = 0; j < p->dimension; ++j)
    if (!real_isfinite(slope[j])) return 1;
  return 0;
}

/** Scale local errors by the larger endpoint magnitude in each component.
 * @param step Solver workspace whose @c scale vector is updated.
 * @param left State at the start of the step.
 * @param right State at the end of the step.
 * @return Zero on success, one if any scale component is nonfinite. */
static int set_scale(struct step* step, const real_t* left, const real_t* right) {
  const dop853_system_t* p = step->system;
  for (size_t j = 0; j < p->dimension; ++j) {
    real_t size = real_fmax(real_fabs(left[j]), real_fabs(right[j]));
    step->scale[j] = p->absolute_tolerance[j] + p->relative_tolerance * size;
    if (!real_isfinite(step->scale[j])) return 1;
  }
  return 0;
}

/** Root mean square in units of the requested component tolerances.
 * @param step Solver workspace holding the current @c scale vector.
 * @param values Vector of length @c step->system->dimension.
 * @return Scaled RMS norm of @p values. */
static real_t scaled_norm(const struct step* step, const real_t* values) {
  real_t norm = 0.;
  size_t n = step->system->dimension;
  for (size_t j = 0; j < n; ++j) norm = real_hypot(norm, values[j] / step->scale[j]);
  return norm / real_sqrt(n);
}

/** Estimate the first step from the state, slope and a short Euler trial.
 * @param step Solver workspace; populates stages 0 and 1.
 * @param x Initial coordinate.
 * @param end End coordinate of integration.
 * @param y Initial state vector.
 * @return Initial step size bounded by @c min(end - x, maximum_step), or NaN on failure. */
static real_t initial_step(struct step* step, real_t x, real_t end, const real_t* y) {
  const size_t n = step->system->dimension;
  const real_t limit = real_fmin(end - x, step->system->maximum_step);
  if (evaluate(step, 0, x, y) || set_scale(step, y, y)) return NAN;
  real_t state = scaled_norm(step, y), slope = scaled_norm(step, step->slope[0]);
  real_t h = real_fmin(state, slope) < DOP853_INITIAL_NORM_FLOOR ? DOP853_INITIAL_FALLBACK
                                                                 : DOP853_INITIAL_SCALE * state / slope;
  h = real_fmin(limit, h);
  if (!(h > 0.) || !real_isfinite(state) || !real_isfinite(slope)) return NAN;
  for (size_t j = 0; j < n; ++j) step->temporary[j] = y[j] + h * step->slope[0][j];
  if (evaluate(step, 1, real_fmin(x + h, end), step->temporary)) return NAN;
  for (size_t j = 0; j < n; ++j) step->temporary[j] = step->slope[1][j] - step->slope[0][j];
  real_t curvature = scaled_norm(step, step->temporary) / h;
  real_t rate = real_fmax(slope, curvature);
  real_t estimate = rate <= DOP853_DERIVATIVE_FLOOR ? real_fmax(DOP853_INITIAL_FALLBACK, h * DOP853_SMALL_STEP_FACTOR)
                                                    : real_pow(DOP853_INITIAL_SCALE / rate, DOP853_EXPONENT);
  return real_fmin(limit, real_fmin(h * DOP853_INITIAL_GROWTH, estimate));
}

/** Combine stage slopes using exact row sums and slope differences.
 * Accumulating slope differences enforces the known analytical row sums
 * even where published decimal weights are shorter than binary128, so a
 * constant derivative has zero embedded error.
 * @param step Solver workspace containing stage slopes.
 * @param component State component index.
 * @param weights Butcher or error weights for stages 1..@p count - 1.
 * @param count Number of stages included.
 * @param row_sum Analytical sum of all weights including stage 0.
 * @return Weighted slope combination for @p component. */
static real_t combine(const struct step* step, size_t component, const real_t* weights, size_t count, real_t row_sum) {
  real_t first = step->slope[0][component];
  real_t value = row_sum * first;
  for (size_t i = 1; i < count; ++i)
    if (weights[i] != 0.) value += weights[i] * (step->slope[i][component] - first);
  return value;
}

/** Evaluate either the primary stages or the extra dense-output stages.
 * @param step Solver workspace.
 * @param first First stage index to evaluate.
 * @param end Exclusive upper stage index.
 * @param left Step start coordinate.
 * @param right Step end coordinate.
 * @param y State at @p left.
 * @return Zero on success, one if any stage evaluation fails. */
static int stages(struct step* step, size_t first, size_t end, real_t left, real_t right, const real_t* y) {
  real_t h = right - left;
  for (size_t i = first; i < end; ++i) {
    real_t c = dop853_c[i];
    for (size_t j = 0; j < step->system->dimension; ++j)
      step->temporary[j] = y[j] + h * combine(step, j, dop853_a[i], i, c);
    if (evaluate(step, i, c == 1. ? right : left + c * h, step->temporary)) return 1;
  }
  return 0;
}

/** Compute the embedded fifth-order error with the third-order stabilizer.
 * @param step Solver workspace; writes the candidate state to @c step->trial.
 * @param left Step start coordinate.
 * @param right Step end coordinate.
 * @param y State at @p left.
 * @return Scaled error estimate (zero if the fifth-order error vanishes), or NaN on failure. */
static real_t trial_error(struct step* step, real_t left, real_t right, const real_t* y) {
  size_t n = step->system->dimension;
  real_t h = right - left;
  if (stages(step, 1, DOP853_UPDATE_STAGES, left, right, y)) return NAN;
  for (size_t j = 0; j < n; ++j) step->trial[j] = y[j] + h * combine(step, j, dop853_b, DOP853_UPDATE_STAGES, 1.);
  if (evaluate(step, DOP853_UPDATE_STAGES, right, step->trial) || set_scale(step, y, step->trial)) return NAN;
  real_t fifth = 0., third = 0.;
  for (size_t j = 0; j < n; ++j) {
    real_t e5 = combine(step, j, dop853_e5, DOP853_ERR_STAGES, 0.);
    real_t e3 = combine(step, j, dop853_e3, DOP853_ERR_STAGES, 0.);
    fifth = real_hypot(fifth, e5 / step->scale[j]);
    third = real_hypot(third, e3 / step->scale[j]);
  }
  if (!real_isfinite(fifth) || !real_isfinite(third)) return NAN;
  if (fifth == 0.) return 0.;
  real_t norm = real_hypot(fifth, real_sqrt(DOP853_ERROR_CORRECTION) * third);
  return h * (fifth / norm) * (fifth / real_sqrt(n));
}

/** Complete the continuous extension only for steps with interior samples
 * or a bracketed event. The coefficients always cover the original step.
 * @param step Solver workspace whose @c coeff rows are populated.
 * @param left Step start coordinate.
 * @param right Step end coordinate.
 * @param y State at @p left.
 * @return Zero on success, one on stage failure or nonfinite coefficients. */
static int dense_step(struct step* step, real_t left, real_t right, const real_t* y) {
  if (stages(step, DOP853_ERR_STAGES, DOP853_STAGE_COUNT, left, right, y)) return 1;
  real_t h = right - left;
  for (size_t j = 0; j < step->system->dimension; ++j) {
    real_t change = step->trial[j] - y[j];
    step->coeff[0][j] = change;
    step->coeff[1][j] = h * step->slope[0][j] - change;
    step->coeff[2][j] = 2. * change - h * (step->slope[0][j] + step->slope[DOP853_UPDATE_STAGES][j]);
    for (size_t i = 0; i < DOP853_DENSE_STAGES; ++i)
      step->coeff[endpoint_terms + i][j] = h * combine(step, j, dop853_d[i], DOP853_STAGE_COUNT, 0.);
    for (size_t i = 0; i < DOP853_INTERPOLATION_TERMS; ++i)
      if (!real_isfinite(step->coeff[i][j])) return 1;
  }
  return 0;
}

/** Evaluate the alternating polynomial at a fraction of the full step.
 * @param step Solver workspace holding populated dense coefficients.
 * @param y State at the start of the step.
 * @param fraction Normalized coordinate in [0, 1] across the step.
 * @param out Output buffer of length @c step->system->dimension.
 * @return Zero on success, one if any interpolated component is nonfinite. */
static int interpolate(const struct step* step, const real_t* y, real_t fraction, real_t* out) {
  for (size_t j = 0; j < step->system->dimension; ++j) {
    real_t value = 0.;
    for (size_t i = DOP853_INTERPOLATION_TERMS; i-- > 0;)
      value = (value + step->coeff[i][j]) * (i % 2 ? 1. - fraction : fraction);
    out[j] = y[j] + value;
    if (!real_isfinite(out[j])) return 1;
  }
  return 0;
}

/** Bisect the crossing within a single accepted interval.
 * @param step Solver workspace holding dense coefficients for [@p left, @p right].
 * @param y State at @p left.
 * @param left Lower bracket endpoint.
 * @param right Upper bracket endpoint.
 * @return Root coordinate within [@p left, @p right], or NaN on evaluation failure. */
static real_t event_coordinate(const struct step* step, const real_t* y, real_t left, real_t right) {
  const dop853_system_t* p = step->system;
  real_t lo = left, hi = right;
  for (size_t i = 0; i < DOP853_ROOT_ITERATIONS; ++i) {
    real_t x = lo + .5 * (hi - lo);
    if (x == lo || x == hi || hi - lo <= DOP853_EVENT_ULPS * real_fabs(real_nextafter(x, hi) - x)) break;
    if (interpolate(step, y, (x - left) / (right - left), step->temporary)) return NAN;
    real_t value = p->event(p->context, x, step->temporary);
    if (!real_isfinite(value)) return NAN;
    if (value == 0.) return x;
    if (value < 0.)
      lo = x;
    else
      hi = x;
  }
  return lo + .5 * (hi - lo);
}

/** Publish a complete step or its prefix up to the terminal event.
 * @param step Solver workspace and progress record.
 * @param y State vector updated to the accepted endpoint or event state.
 * @param right Trial step end coordinate.
 * @param samples Non-NULL sample output specification.
 * @param previous Previous event function value, updated on acceptance.
 * @return Zero on success, one if event, dense-output, or interpolation fails. */
static int accept_step(struct step* step, real_t* y, real_t right, const dop853_samples_t* samples, real_t* previous) {
  const dop853_system_t* p = step->system;
  dop853_result_t* result = step->result;
  real_t left = result->x, stop = right;
  size_t next = result->sampled, bytes = p->dimension * sizeof *y;
  real_t current = p->event ? p->event(p->context, right, step->trial) : 0.;
  if (!real_isfinite(current)) return 1;
  int event = *previous < 0. && current >= 0.;
  if ((event && current > 0.) || (next < samples->count && samples->coordinates[next] < right)) {
    if (dense_step(step, left, right, y)) return 1;
    if (event && current > 0.) {
      stop = event_coordinate(step, y, left, right);
      if (!real_isfinite(stop)) return 1;
    }
  }
  if (stop < right && interpolate(step, y, (stop - left) / (right - left), step->trial)) return 1;
  while (next < samples->count && samples->coordinates[next] <= stop) {
    real_t x = samples->coordinates[next];
    real_t* out = samples->values + next * p->dimension;
    if (x == stop)
      memcpy(out, step->trial, bytes);
    else if (interpolate(step, y, (x - left) / (right - left), out))
      return 1;
    ++next;
  }
  memcpy(y, step->trial, bytes);
  memcpy(step->slope[0], step->slope[DOP853_UPDATE_STAGES], bytes);
  *previous = current;
  ++result->accepted;
  result->x = stop;
  result->event_found = event;
  result->sampled = next;
  return 0;
}

/** Advance to an event or the end. Failed trials never modify the state.
 * @param step Solver workspace and progress record.
 * @param end End coordinate of integration.
 * @param y State vector advanced in place on accepted steps.
 * @param samples Non-NULL sample output specification.
 * @param previous Event function value at the initial coordinate.
 * @return DOP853_OK, DOP853_DOMAIN, DOP853_LIMIT, or DOP853_STEP_UNDERFLOW. */
static dop853_status_t advance(struct step* step, real_t end, real_t* y, const dop853_samples_t* samples,
                               real_t previous) {
  dop853_result_t* r = step->result;
  real_t h = initial_step(step, r->x, end, y);
  if (!real_isfinite(h)) return DOP853_DOMAIN;
  int retry = 0;
  while (r->x < end && !r->event_found) {
    if (r->accepted + r->rejected >= DOP853_MAX_ATTEMPTS) return DOP853_LIMIT;
    real_t remaining = end - r->x;
    real_t minimum = real_fmin(remaining, DOP853_MIN_STEP_ULPS * (real_nextafter(r->x, end) - r->x));
    if (!retry) h = real_fmax(minimum, h);
    h = real_fmin(h, step->system->maximum_step);
    real_t next = h >= remaining ? end : r->x + h;
    if (h < minimum || !(next > r->x)) return DOP853_STEP_UNDERFLOW;
    h = next - r->x;
    real_t error = trial_error(step, r->x, next, y);
    if (!real_isfinite(error)) return DOP853_DOMAIN;
    real_t factor = error == 0. ? DOP853_MAX_GROWTH : DOP853_SAFETY * real_pow(error, -DOP853_EXPONENT);
    if (error >= 1.) {
      h *= real_fmax(factor, DOP853_MIN_SHRINK);
      ++r->rejected;
      retry = 1;
      continue;
    }
    if (accept_step(step, y, next, samples, &previous)) return DOP853_DOMAIN;
    h *= real_fmin(factor, retry ? 1. : DOP853_MAX_GROWTH);
    retry = 0;
  }
  return DOP853_OK;
}

dop853_status_t dop853_solve(const dop853_system_t* p, real_t begin, real_t end, real_t* y,
                             const dop853_samples_t* samples, dop853_result_t* result) {
  const dop853_samples_t empty = {0};
  if (!result || !valid_problem(p, begin, end, y, samples)) return DOP853_INVALID;
  if (!samples) samples = &empty;
  *result = (dop853_result_t){.x = begin};
  while (result->sampled < samples->count && samples->coordinates[result->sampled] == begin) {
    memcpy(samples->values + result->sampled * p->dimension, y, p->dimension * sizeof *y);
    ++result->sampled;
  }
  real_t previous = p->event ? p->event(p->context, begin, y) : 0.;
  if (!real_isfinite(previous)) return DOP853_DOMAIN;
  result->event_found = p->event && previous == 0.;
  if (begin == end || result->event_found) return DOP853_OK;

  real_t* work = malloc(work_rows * p->dimension * sizeof *work);
  if (!work) return DOP853_ALLOCATION;
  struct step step = {.system = p, .result = result};
  real_t* row = work;
  for (size_t i = 0; i < DOP853_STAGE_COUNT; ++i, row += p->dimension) step.slope[i] = row;
  for (size_t i = 0; i < DOP853_INTERPOLATION_TERMS; ++i, row += p->dimension) step.coeff[i] = row;
  step.trial = row;
  step.temporary = row + p->dimension;
  step.scale = step.temporary + p->dimension;
  dop853_status_t status = advance(&step, end, y, samples, previous);
  free(work);
  return status;
}
