/* Dormand-Prince 8(5,3) with seventh-order continuous output. The
 * coefficients and adaptive-step policy live in constants.c. */
#include <constants.h>
#include <numerics/numerics_dop853.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/** Reuse the same storage for every step. The previous derivative is
 * retained on retries and the final one becomes the next initial slope. */
struct step {
  const dop853_system_t* system;
  dop853_result_t* result;
  real_t* slope[DOP853_STAGE_COUNT];
  real_t* coeff[DOP853_INTERPOLATION_TERMS];
  real_t *trial, *temporary, *scale;
};

enum {
  work_rows = DOP853_STAGE_COUNT + DOP853_INTERPOLATION_TERMS + 3,
  endpoint_terms = DOP853_INTERPOLATION_TERMS - DOP853_DENSE_STAGES
};

/** Validate all caller-owned extents and coordinates before writing. */
static int valid_problem(const dop853_system_t* p, real_t begin, real_t end, const real_t* y,
                         const dop853_samples_t* samples) {
  if (!p || !p->rhs || !p->dimension || !p->absolute_tolerance || !y ||
      p->dimension > SIZE_MAX / sizeof(real_t) / work_rows || !real_isfinite(begin) || !(end >= begin) ||
      !real_isfinite(end - begin) || !(p->maximum_step > 0.) || !real_isfinite(p->maximum_step) ||
      !(p->relative_tolerance >= data.dop853.min_tolerance_eps * REAL_EPSILON) || !real_isfinite(p->relative_tolerance))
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

/** Compute one stage, rejecting nonfinite states and incomplete slopes. */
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

/** Scale local errors by the larger endpoint magnitude in each component. */
static int set_scale(struct step* step, const real_t* left, const real_t* right) {
  const dop853_system_t* p = step->system;
  for (size_t j = 0; j < p->dimension; ++j) {
    real_t size = real_fmax(real_fabs(left[j]), real_fabs(right[j]));
    step->scale[j] = p->absolute_tolerance[j] + p->relative_tolerance * size;
    if (!real_isfinite(step->scale[j])) return 1;
  }
  return 0;
}

/** Root mean square in units of the requested component tolerances. */
static real_t scaled_norm(const struct step* step, const real_t* values) {
  real_t norm = 0.;
  size_t n = step->system->dimension;
  for (size_t j = 0; j < n; ++j) norm = real_hypot(norm, values[j] / step->scale[j]);
  return norm / real_sqrt(n);
}

/** Estimate the first step from the state, slope and a short Euler trial. */
static real_t initial_step(struct step* step, real_t x, real_t end, const real_t* y) {
  const size_t n = step->system->dimension;
  const real_t limit = real_fmin(end - x, step->system->maximum_step);
  if (evaluate(step, 0, x, y) || set_scale(step, y, y)) return NAN;
  real_t state = scaled_norm(step, y), slope = scaled_norm(step, step->slope[0]);
  real_t h = real_fmin(state, slope) < data.dop853.initial_norm_floor ? data.dop853.initial_fallback
                                                                      : data.dop853.initial_scale * state / slope;
  h = real_fmin(limit, h);
  if (!(h > 0.) || !real_isfinite(state) || !real_isfinite(slope)) return NAN;
  for (size_t j = 0; j < n; ++j) step->temporary[j] = y[j] + h * step->slope[0][j];
  if (evaluate(step, 1, real_fmin(x + h, end), step->temporary)) return NAN;
  for (size_t j = 0; j < n; ++j) step->temporary[j] = step->slope[1][j] - step->slope[0][j];
  real_t curvature = scaled_norm(step, step->temporary) / h;
  real_t rate = real_fmax(slope, curvature);
  real_t estimate = rate <= data.dop853.derivative_floor
                        ? real_fmax(data.dop853.initial_fallback, h * data.dop853.small_step_factor)
                        : real_pow(data.dop853.initial_scale / rate, data.dop853.exponent);
  return real_fmin(limit, real_fmin(h * data.dop853.initial_growth, estimate));
}

/** The row sums are known analytically. Accumulating slope differences
 * enforces those sums even where published decimal weights are shorter
 * than binary128. A constant derivative then has zero embedded error. */
static real_t combine(const struct step* step, size_t component, const real_t* weights, size_t count, real_t row_sum) {
  real_t first = step->slope[0][component];
  real_t value = row_sum * first;
  for (size_t i = 1; i < count; ++i)
    if (weights[i] != 0.) value += weights[i] * (step->slope[i][component] - first);
  return value;
}

/** Evaluate either the primary stages or the extra dense-output stages. */
static int stages(struct step* step, size_t first, size_t end, real_t left, real_t right, const real_t* y) {
  real_t h = right - left;
  for (size_t i = first; i < end; ++i) {
    real_t c = data.dop853.c[i];
    for (size_t j = 0; j < step->system->dimension; ++j)
      step->temporary[j] = y[j] + h * combine(step, j, data.dop853.a[i], i, c);
    if (evaluate(step, i, c == 1. ? right : left + c * h, step->temporary)) return 1;
  }
  return 0;
}

/** Embedded fifth-order error with the third-order stabilizer. */
static real_t trial_error(struct step* step, real_t left, real_t right, const real_t* y) {
  size_t n = step->system->dimension;
  real_t h = right - left;
  if (stages(step, 1, DOP853_UPDATE_STAGES, left, right, y)) return NAN;
  for (size_t j = 0; j < n; ++j) step->trial[j] = y[j] + h * combine(step, j, data.dop853.b, DOP853_UPDATE_STAGES, 1.);
  if (evaluate(step, DOP853_UPDATE_STAGES, right, step->trial) || set_scale(step, y, step->trial)) return NAN;
  real_t fifth = 0., third = 0.;
  for (size_t j = 0; j < n; ++j) {
    real_t e5 = combine(step, j, data.dop853.e5, DOP853_ERR_STAGES, 0.);
    real_t e3 = combine(step, j, data.dop853.e3, DOP853_ERR_STAGES, 0.);
    fifth = real_hypot(fifth, e5 / step->scale[j]);
    third = real_hypot(third, e3 / step->scale[j]);
  }
  if (!real_isfinite(fifth) || !real_isfinite(third)) return NAN;
  if (fifth == 0.) return 0.;
  real_t norm = real_hypot(fifth, real_sqrt(data.dop853.error_correction) * third);
  return h * (fifth / norm) * (fifth / real_sqrt(n));
}

/** Complete the continuous extension only for steps with interior samples
 * or a bracketed event. The coefficients always cover the original step. */
static int dense_step(struct step* step, real_t left, real_t right, const real_t* y) {
  if (stages(step, DOP853_ERR_STAGES, DOP853_STAGE_COUNT, left, right, y)) return 1;
  real_t h = right - left;
  for (size_t j = 0; j < step->system->dimension; ++j) {
    real_t change = step->trial[j] - y[j];
    step->coeff[0][j] = change;
    step->coeff[1][j] = h * step->slope[0][j] - change;
    step->coeff[2][j] = 2. * change - h * (step->slope[0][j] + step->slope[DOP853_UPDATE_STAGES][j]);
    for (size_t i = 0; i < DOP853_DENSE_STAGES; ++i)
      step->coeff[endpoint_terms + i][j] = h * combine(step, j, data.dop853.d[i], DOP853_STAGE_COUNT, 0.);
    for (size_t i = 0; i < DOP853_INTERPOLATION_TERMS; ++i)
      if (!real_isfinite(step->coeff[i][j])) return 1;
  }
  return 0;
}

/** Evaluate the alternating polynomial at a fraction of the full step. */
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

/** Bisect the crossing within a single accepted interval. */
static real_t event_coordinate(const struct step* step, const real_t* y, real_t left, real_t right) {
  const dop853_system_t* p = step->system;
  real_t lo = left, hi = right;
  for (size_t i = 0; i < data.dop853.root_iterations; ++i) {
    real_t x = lo + .5 * (hi - lo);
    if (x == lo || x == hi || hi - lo <= data.dop853.event_ulps * real_fabs(real_nextafter(x, hi) - x)) break;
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

/** Publish a complete step or its prefix up to the terminal event. */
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

/** Advance to an event or the end. Failed trials never modify the state. */
static dop853_status_t advance(struct step* step, real_t end, real_t* y, const dop853_samples_t* samples,
                               real_t previous) {
  dop853_result_t* r = step->result;
  real_t h = initial_step(step, r->x, end, y);
  if (!real_isfinite(h)) return DOP853_DOMAIN;
  int retry = 0;
  while (r->x < end && !r->event_found) {
    if (r->accepted + r->rejected >= data.dop853.max_attempts) return DOP853_LIMIT;
    real_t remaining = end - r->x;
    real_t minimum = real_fmin(remaining, data.dop853.min_step_ulps * (real_nextafter(r->x, end) - r->x));
    if (!retry) h = real_fmax(minimum, h);
    h = real_fmin(h, step->system->maximum_step);
    real_t next = h >= remaining ? end : r->x + h;
    if (h < minimum || !(next > r->x)) return DOP853_STEP_UNDERFLOW;
    h = next - r->x;
    real_t error = trial_error(step, r->x, next, y);
    if (!real_isfinite(error)) return DOP853_DOMAIN;
    real_t factor = error == 0. ? data.dop853.max_growth : data.dop853.safety * real_pow(error, -data.dop853.exponent);
    if (error >= 1.) {
      h *= real_fmax(factor, data.dop853.min_shrink);
      ++r->rejected;
      retry = 1;
      continue;
    }
    if (accept_step(step, y, next, samples, &previous)) return DOP853_DOMAIN;
    h *= real_fmin(factor, retry ? 1. : data.dop853.max_growth);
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
