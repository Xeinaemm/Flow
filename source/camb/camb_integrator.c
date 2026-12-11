#include <camb/camb_integrator.h>
#include <camb/camb_parallel.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdint.h>
#include <string.h>

/* Port of MathUtils.f90, copyright Antony Lewis and Anthony Challinor. */
/** Integrate with CAMB's trapezoidal refinement and five Richardson levels. */
real_t camb_romberg(real_t (*integrand)(const void*, real_t), const void* context, real_t lo, real_t hi,
                    real_t tolerance, unsigned maximum_iterations, int absolute) {
  if (!integrand || !real_isfinite(lo) || !real_isfinite(hi) || !(tolerance > 0.) || !real_isfinite(tolerance) ||
      !maximum_iterations || maximum_iterations > CAMB_ROMBERG_MAX)
    return NAN;
  if (lo == hi) return 0.;
  real_t half_step = .5 * (hi - lo);
  real_t previous = half_step * (integrand(context, lo) + integrand(context, hi));
  real_t column[CAMB_ROMBERG_COLS] = {previous};
  size_t intervals = 1;

  for (unsigned iteration = 1; iteration <= maximum_iterations; ++iteration) {
    real_t sum = 0.;
    for (size_t j = 0; j < intervals; ++j) sum += integrand(context, lo + (REAL_C(2.) * j + REAL_C(1.)) * half_step);
    real_t value = .5 * column[0] + half_step * sum;
    half_step *= .5;
    intervals *= 2;
    unsigned order = iteration < CAMB_ROMBERG_ORDER ? iteration : CAMB_ROMBERG_ORDER;
    real_t factor = 1.;
    for (unsigned j = 0; j < order; ++j) {
      factor *= 4.;
      real_t extrapolated = value + (value - column[j]) / (factor - 1.);
      column[j] = value;
      value = extrapolated;
    }
    column[order] = value;
    real_t error = absolute ? previous - value : real_fabs(value) > tolerance ? 1. - previous / value : previous;
    previous = value;
    if (!real_isfinite(value) || (iteration >= CAMB_ROMBERG_ORDER && real_fabs(error) < tolerance)) break;
  }
  return previous;
}

int camb_rk4_cell(camb_cell_rhs_t rhs, const void* context, size_t index, real_t span, real_t maximum_step,
                  size_t count, real_t* y, real_t* scratch) {
  return camb_rk4_interval(rhs, context, index, span, 0., 1., maximum_step, count, y, scratch);
}

int camb_rk4_interval(camb_cell_rhs_t rhs, const void* context, size_t index, real_t cell_width, real_t start,
                      real_t end, real_t maximum_step, size_t count, real_t* y, real_t* scratch) {
  if (!rhs || !count || !y || !scratch || !(cell_width > 0.) || !(maximum_step > 0.) ||
      !(start >= 0. && start < end && end <= 1.))
    return 1;
  real_t span = cell_width * (end - start);
  real_t requested = real_ceil(span / maximum_step);
  real_t* trial = scratch + 4 * count;
  real_t* stages[] = {scratch, scratch + count, scratch + 2 * count, scratch + 3 * count};

  if (!(requested >= 1. && requested <= (real_t)data.camb_numerical.max_rk4_steps)) return 1;
  size_t steps = (size_t)requested;
  real_t step = span / steps;

  for (size_t i = 0; i < steps; ++i) {
    if (camb_cancelled()) return 1;
    if (rhs(context, index, equation_linear(start, end, (real_t)i / steps), y, stages[0])) return 1;
    for (size_t stage = 1; stage < 4; ++stage) {
      real_t fraction = stage == 3 ? 1. : .5;
      for (size_t j = 0; j < count; ++j) trial[j] = y[j] + step * fraction * stages[stage - 1][j];
      real_t point = equation_linear(start, end, (i + fraction) / steps);
      if (rhs(context, index, point, trial, stages[stage])) return 1;
    }
    for (size_t j = 0; j < count; ++j)
      y[j] += (step / 6.) * (stages[0][j] + 2. * stages[1][j] + 2. * stages[2][j] + stages[3][j]);
  }
  return 0;
}

/* Default, non-interrupting path of CAMB's DVERK. Keep stage derivatives
 * separate from the trial solution so a rejected step leaves y untouched. */
static real_t weighted_stage(const real_t* weights, size_t stages, const real_t* work, size_t count, size_t index) {
  real_t sum = 0.;
  for (size_t s = 0; s < stages; ++s) sum += weights[s] * work[s * count + index];
  return sum;
}

static real_t next_step(real_t previous, real_t error, real_t tolerance, unsigned failures) {
  const real_t exponent = REAL_C(1.) / CAMB_DVERK_ORDER;
  if (previous == 0.) return data.camb_dverk_table.max_step * real_pow(tolerance, exponent);
  if (failures > 1) return previous * data.camb_dverk_table.min_scale;
  real_t factor = error > 0. ? data.camb_dverk_table.safety * real_pow(tolerance / error, exponent)
                             : data.camb_dverk_table.max_scale;
  return previous * real_fmin(data.camb_dverk_table.max_scale, real_fmax(data.camb_dverk_table.min_scale, factor));
}

int camb_dverk_advance(camb_dverk_t* solver, camb_ode_rhs_t rhs, const void* context, real_t target, real_t tolerance,
                       size_t count, real_t* y, real_t* work, size_t capacity) {
  return camb_dverk_constrained(solver, rhs, NULL, context, target, tolerance, count, y, work, capacity);
}

int camb_dverk_constrained(camb_dverk_t* solver, camb_ode_rhs_t rhs, camb_ode_constraint_t project, const void* context,
                           real_t target, real_t tolerance, size_t count, real_t* y, real_t* work, size_t capacity) {
  if (!solver || !rhs || !y || !work || !count || count > capacity / CAMB_DVERK_WORK_ROWS ||
      count > SIZE_MAX / sizeof(real_t) / CAMB_DVERK_WORK_ROWS || !real_isfinite(target) || !real_isfinite(solver->x) ||
      !real_isfinite(solver->step) || !real_isfinite(solver->error) || solver->step < 0. || solver->error < 0. ||
      !(tolerance > 0.) || !real_isfinite(tolerance))
    return 1;
  real_t* trial = work + CAMB_DVERK_STAGES * count;
  real_t step = solver->step, error = solver->error;
  unsigned failures = 0;
  for (;;) {
    if (camb_cancelled()) return 1;
    if (!failures && project && solver->x != target && project(context, solver->x, y)) return 1;
    real_t norm = 0.;
    for (size_t j = 0; j < count; ++j) {
      if (!real_isfinite(y[j])) return 1;
      norm = real_fmax(norm, real_fabs(y[j]));
    }
    if (solver->x == target) return 0;
    const real_t scale = real_fmax(real_fmin(norm, 1.) / tolerance, real_fabs(solver->x));
    real_t minimum = data.camb_dverk_table.step_margin *
                     real_fmax(data.camb_dverk_table.smallest, data.camb_dverk_table.roundoff * scale);
    if (minimum > data.camb_dverk_table.max_step) return 1;
    step = next_step(step, error, tolerance, failures);
    step = real_fmax(minimum, real_fmin(data.camb_dverk_table.max_step, step));
    real_t remaining = target - solver->x;
    /* Split the last pair of steps to avoid a very short final step. */
    step = step >= real_fabs(remaining) ? real_fabs(remaining) : real_fmin(step, .5 * real_fabs(remaining));
    real_t end = step == real_fabs(remaining) ? target : solver->x + real_copysign(step, remaining);
    if (end == solver->x) return 1;
    const real_t span = end - solver->x, unit = span / data.camb_dverk_table.denominator;
    if (!failures && rhs(context, solver->x, y, work)) return 1;
    int status = 0;
    for (size_t i = 1; i < CAMB_DVERK_STAGES; ++i) {
      for (size_t j = 0; j < count; ++j)
        trial[j] = y[j] + unit * weighted_stage(data.camb_dverk_table.a[i], i, work, count, j);
      status = rhs(context, solver->x + span * data.camb_dverk_table.c[i], trial, work + i * count);
      if (status == CAMB_DVERK_RETRY) break;
      if (status) return 1;
    }
    error = status ? INFINITY : 0.;
    for (size_t j = 0; !status && j < count; ++j) {
      real_t update = weighted_stage(data.camb_dverk_table.b, CAMB_DVERK_STAGES, work, count, j);
      real_t delta = weighted_stage(data.camb_dverk_table.error, CAMB_DVERK_STAGES, work, count, j) /
                     data.camb_dverk_table.denominator;
      trial[j] = y[j] + unit * update;
      if (!real_isfinite(trial[j]) || !real_isfinite(delta)) return 1;
      error = real_fmax(error, real_fabs(delta) / real_fmax(1., real_fabs(y[j])));
    }
    error *= step;
    if (error > tolerance) {
      ++failures;
      ++solver->rejected;
      if (step <= minimum) return 1;
      continue;
    }
    memcpy(y, trial, count * sizeof *y);
    failures = 0;
    solver->step = step;
    solver->error = error;
    solver->x = end;
    ++solver->accepted;
  }
}
