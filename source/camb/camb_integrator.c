#include <camb/camb_integrator.h>
#include <camb/camb_parallel.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdint.h>
#include <string.h>

static const real_t camb_dverk_a[CAMB_DVERK_STAGES][CAMB_DVERK_STAGES] = CAMB_DVERK_A_VALUES;
static const real_t camb_dverk_c[CAMB_DVERK_STAGES] = CAMB_DVERK_C_VALUES;
static const real_t camb_dverk_b[CAMB_DVERK_STAGES] = CAMB_DVERK_B_VALUES;
static const real_t camb_dverk_error[CAMB_DVERK_STAGES] = CAMB_DVERK_ERROR_VALUES;

/* Port of MathUtils.f90, copyright Antony Lewis and Anthony Challinor. */
real_t camb_brent(real_t (*residual)(const void*, real_t), const void* context, real_t lo, real_t hi,
                  real_t tolerance) {
  if (!residual || !(lo <= hi) || !real_isfinite(hi - lo) || !real_isfinite(tolerance) || !(tolerance > 0.)) return NAN;
  real_t a = lo, b = hi, c = lo;
  real_t fa = residual(context, a), fb = residual(context, b), fc = fa;
  if (!real_isfinite(fa) || !real_isfinite(fb)) return NAN;
  if (!fa) return a;
  if (!fb) return b;
  if ((fa > 0.) == (fb > 0.)) return NAN;
  real_t step = b - a, previous = step;
  for (int iteration = 0; iteration < CAMB_BRENT_MAX_ITERATIONS; ++iteration) {
    if (camb_cancelled()) return NAN;
    /* b is the best endpoint, c the opposite side of the bracket. */
    if (real_fabs(fc) < real_fabs(fb)) {
      a = b;
      b = c;
      c = a;
      fa = fb;
      fb = fc;
      fc = fa;
    }
    const real_t minimum = 2. * REAL_EPSILON * real_fabs(b) + .5 * tolerance;
    const real_t halfway = .5 * (c - b);
    if (!fb || real_fabs(halfway) <= minimum) return b;
    if (real_fabs(previous) >= minimum && real_fabs(fa) > real_fabs(fb)) {
      const real_t ratio = fb / fa;
      real_t p, q;
      if (a == c) {
        p = 2. * halfway * ratio;
        q = 1. - ratio;
      } else {
        const real_t ac = fa / fc, bc = fb / fc;
        p = ratio * (2. * halfway * ac * (ac - bc) - (b - a) * (bc - 1.));
        q = (ac - 1.) * (bc - 1.) * (ratio - 1.);
      }
      if (p <= 0.)
        p = -p;
      else
        q = -q;
      /* Accept a secant or inverse quadratic step only when it shortens the bracket safely. */
      if (2. * p < 3. * halfway * q - real_fabs(minimum * q) && p < real_fabs(.5 * previous * q)) {
        previous = step;
        step = p / q;
      } else {
        step = previous = halfway;
      }
    } else {
      step = previous = halfway;
    }
    a = b;
    fa = fb;
    b += real_fabs(step) > minimum ? step : (halfway > 0. ? minimum : -minimum);
    fb = residual(context, b);
    if (!real_isfinite(fb)) return NAN;
    if ((fb > 0. && fc > 0.) || (fb < 0. && fc < 0.)) {
      c = a;
      fc = fa;
      step = previous = b - a;
    }
  }
  return NAN;
}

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

  if (!(requested >= 1. && requested <= (real_t)RK4_MAX_STEPS)) return 1;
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
/** Compute the weighted sum across DVERK stage derivatives for one variable.
 * @param weights Butcher tableau weights of length stages.
 * @param stages Number of stages to combine.
 * @param work Row-major stage derivative table [stages][count].
 * @param count Number of state variables per row.
 * @param index Variable index in [0, count).
 * @return Weighted stage combination. */
static real_t weighted_stage(const real_t* weights, size_t stages, const real_t* work, size_t count, size_t index) {
  real_t sum = 0.;
  for (size_t s = 0; s < stages; ++s) sum += weights[s] * work[s * count + index];
  return sum;
}

/* Calvo, Franco, Montijano and Rández 7(5) pair from CAMB RungeKutta75.f90. */
static const real_t rk75_a[CAMB_RK75_STAGES][CAMB_RK75_STAGES] = CAMB_RK75_A_VALUES;
static const real_t rk75_c[CAMB_RK75_STAGES] = CAMB_RK75_C_VALUES;
static const real_t rk75_b[CAMB_RK75_STAGES] = CAMB_RK75_B_VALUES;
static const real_t rk75_error[CAMB_RK75_STAGES - 1] = CAMB_RK75_ERROR_VALUES;
static const real_t rk75_dense[][CAMB_RK75_DENSE_TERMS] = CAMB_RK75_DENSE_VALUES;

enum {
  rk75_endpoint = CAMB_RK75_STAGES,
  rk75_initial,
  rk75_trial,
  rk75_interpolation_rows = sizeof rk75_dense / sizeof *rk75_dense
};

void camb_rk75_restart(camb_rk75_t* solver) {
  if (solver) {
    solver->derivative_valid = 0;
    solver->dense_valid = 0;
    solver->count = 0;
  }
}

/** Evaluate the continuous extension, retaining both endpoints for subsequent calls.
 * @param solver Solver holding an accepted step spanning target.
 * @param target Coordinate inside the step.
 * @param y Destination state.
 * @param work Derivative stages, endpoint derivative and saved endpoint states.
 */
static void rk75_interpolate(camb_rk75_t* solver, real_t target, real_t* y, const real_t* work) {
  const size_t n = solver->count;
  const real_t span = solver->right - solver->left;
  const real_t theta = (target - solver->left) / span;
  real_t weights[rk75_interpolation_rows];
  for (size_t s = 0; s < rk75_interpolation_rows; ++s)
    weights[s] = span * theta * equation_polynomial(rk75_dense[s], CAMB_RK75_DENSE_TERMS - 1, theta);
  for (size_t j = 0; j < n; ++j) {
    real_t value = work[rk75_initial * n + j] + weights[0] * work[j];
    /* The extension omits the second and third stage derivatives. */
    for (size_t s = 1; s < rk75_interpolation_rows; ++s) value += weights[s] * work[(s + 2) * n + j];
    y[j] = value;
  }
  solver->x = target;
}

/** Compute the floor in CAMB's mixed absolute and relative error norm.
 * @param solver Settings and starting coordinate of the proposed step.
 * @return Positive scale for small components of the state.
 */
static real_t rk75_error_floor(const camb_rk75_t* solver) {
  if (!solver->error_floor_k) return solver->error_floor > 0. ? solver->error_floor : 1.;
  const real_t phase = solver->error_floor_k * solver->x;
  return real_fmin(1., real_fmax(CAMB_RK75_MIN_ERROR_FLOOR, CAMB_RK75_SUPERHORIZON_SCALE * phase * phase));
}

/** Form one trial. The first eight stages determine the error before the final
 * stage or the derivative at the accepted endpoint needs to be evaluated.
 * @param solver Current solver with first derivative in work.
 * @param rhs Stage derivative callback.
 * @param context Borrowed callback data.
 * @param end Candidate endpoint.
 * @param tolerance Local error tolerance.
 * @param y Current accepted state.
 * @param work Caller-owned workspace, including the candidate solution.
 * @param error Scaled local error, above unity on rejection.
 * @return Zero on a complete trial, CAMB_ODE_RETRY on a rejected stage or another callback error.
 */
static int rk75_trial_step(const camb_rk75_t* solver, camb_ode_rhs_t rhs, const void* context, real_t end,
                           real_t tolerance, const real_t* y, real_t* work, real_t* error) {
  const size_t n = solver->count;
  const real_t h = end - solver->x;
  real_t* trial = work + rk75_trial * n;
  for (size_t stage = 1; stage < CAMB_RK75_STAGES; ++stage) {
    if (stage == CAMB_RK75_STAGES - 1) {
      const real_t floor = rk75_error_floor(solver);
      real_t worst = 0.;
      for (size_t j = 0; j < n; ++j) {
        const real_t delta = weighted_stage(rk75_error, stage, work, n, j);
        if (!real_isfinite(delta)) return CAMB_ODE_RETRY;
        worst = real_fmax(worst, real_fabs(delta) / real_fmax(floor, real_fabs(y[j])));
      }
      *error = worst * h / tolerance;
      if (*error > 1.) return 0;
    }
    for (size_t j = 0; j < n; ++j) trial[j] = y[j] + h * weighted_stage(rk75_a[stage], stage, work, n, j);
    const real_t x = stage + 1 == CAMB_RK75_STAGES ? end : solver->x + rk75_c[stage] * h;
    int status = rhs(context, x, trial, work + stage * n);
    if (status) return status;
  }
  for (size_t j = 0; j < n; ++j) {
    trial[j] = y[j] + h * weighted_stage(rk75_b, CAMB_RK75_STAGES, work, n, j);
    if (!real_isfinite(trial[j])) return CAMB_ODE_RETRY;
  }
  return rhs(context, end, trial, work + rk75_endpoint * n);
}

int camb_rk75_advance(camb_rk75_t* solver, camb_ode_rhs_t rhs, const void* context, real_t target, real_t tolerance,
                      size_t count, real_t* y, real_t* work, size_t capacity) {
  if (!solver || !rhs || !y || !work || !count || count > capacity / CAMB_RK75_WORK_ROWS ||
      count > SIZE_MAX / sizeof(real_t) / CAMB_RK75_WORK_ROWS || (solver->count && count != solver->count) ||
      !real_isfinite(target) || !real_isfinite(solver->x) || target < solver->x || !real_isfinite(solver->step) ||
      solver->step < 0. || !real_isfinite(solver->dense_limit) || !real_isfinite(solver->max_step) ||
      solver->max_step < 0. || !real_isfinite(solver->max_relative_step) || solver->max_relative_step < 0. ||
      !real_isfinite(solver->error_floor) || solver->error_floor < 0. || !real_isfinite(solver->error_floor_k) ||
      solver->error_floor_k < 0. || !(tolerance > 0.) || !real_isfinite(tolerance) || camb_cancelled())
    return 1;
  for (size_t j = 0; j < count; ++j)
    if (!real_isfinite(y[j])) return 1;
  if (target == solver->x) return 0;

  solver->count = count;
  if (solver->dense_valid) {
    if (target < solver->right) {
      rk75_interpolate(solver, target, y, work);
      return 0;
    }
    solver->x = solver->right;
    memcpy(y, work + rk75_trial * count, count * sizeof *y);
    memcpy(work, work + rk75_endpoint * count, count * sizeof *work);
    solver->dense_valid = 0;
    solver->derivative_valid = 1;
  }
  if (!solver->step) solver->step = solver->x > 0. ? solver->x / 2. : target - solver->x;
  const real_t limit = real_fmax(target, solver->dense_limit);
  while (solver->x < target) {
    if (camb_cancelled()) return 1;
    if (!solver->derivative_valid) {
      if (rhs(context, solver->x, y, work)) return 1;
      solver->derivative_valid = 1;
    }

    real_t maximum = solver->max_step > 0. ? solver->max_step : CAMB_RK75_DEFAULT_MAX_STEP;
    if (solver->x > 0. && solver->max_relative_step > 0.)
      maximum = real_fmin(maximum, solver->max_relative_step * solver->x);
    const real_t proposed = real_fmin(maximum, solver->step);
    const real_t remaining = limit - solver->x;
    const real_t end = remaining <= real_fmin(CAMB_RK75_STRETCH * proposed, maximum)
                           ? limit
                           : solver->x + real_fmin(proposed, remaining / 2.);
    if (!(end > solver->x) || !real_isfinite(end)) return 1;
    const real_t h = end - solver->x;
    real_t error = 0.;
    const int status = rk75_trial_step(solver, rhs, context, end, tolerance, y, work, &error);
    if (status == CAMB_ODE_RETRY)
      error = INFINITY;
    else if (status)
      return 1;

    const real_t multiplier = error > CAMB_RK75_TINY_ERROR
                                  ? CAMB_RK75_SAFETY / real_pow(error, REAL_RATIO(1, CAMB_RK75_ERROR_ORDER))
                                  : INFINITY;
    if (error > 1.) {
      ++solver->rejected;
      const real_t minimum = CAMB_RK75_STEP_MARGIN * real_fmax(REAL_MIN, REAL_EPSILON * real_fabs(solver->x));
      if (h <= CAMB_RK75_STRETCH * minimum) return 1;
      solver->step = real_fmax(minimum, h * real_fmax(CAMB_RK75_MIN_SCALE, multiplier));
      continue;
    }

    ++solver->accepted;
    solver->step = real_fmin(h * multiplier, real_fmax(solver->step, CAMB_RK75_MAX_SCALE * h));
    if (end > target) {
      memcpy(work + rk75_initial * count, y, count * sizeof *y);
      solver->left = solver->x;
      solver->right = end;
      solver->dense_valid = 1;
      rk75_interpolate(solver, target, y, work);
      return 0;
    }
    memcpy(y, work + rk75_trial * count, count * sizeof *y);
    memcpy(work, work + rk75_endpoint * count, count * sizeof *work);
    solver->x = end;
  }
  return 0;
}

/** Propose the next unclipped DVERK step size from the previous error estimate.
 * @param previous Last accepted step size, or zero on startup.
 * @param error Scaled error estimate of the last step.
 * @param tolerance Positive error tolerance.
 * @param failures Consecutive rejected attempts on the current step.
 * @return Proposed positive step size before domain clamping. */
static real_t next_step(real_t previous, real_t error, real_t tolerance, unsigned failures) {
  const real_t exponent = REAL_C(1.) / CAMB_DVERK_ORDER;
  if (previous == 0.) return CAMB_DVERK_MAX_STEP * real_pow(tolerance, exponent);
  if (failures > 1) return previous * CAMB_DVERK_MIN_SCALE;
  real_t factor = error > 0. ? CAMB_DVERK_SAFETY * real_pow(tolerance / error, exponent) : CAMB_DVERK_MAX_SCALE;
  return previous * real_fmin(CAMB_DVERK_MAX_SCALE, real_fmax(CAMB_DVERK_MIN_SCALE, factor));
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
    real_t minimum = CAMB_DVERK_STEP_MARGIN * real_fmax(REAL_MIN, REAL_EPSILON * scale);
    if (minimum > CAMB_DVERK_MAX_STEP) return 1;
    step = next_step(step, error, tolerance, failures);
    step = real_fmax(minimum, real_fmin(CAMB_DVERK_MAX_STEP, step));
    real_t remaining = target - solver->x;
    /* Split the last pair of steps to avoid a very short final step. */
    step = step >= real_fabs(remaining) ? real_fabs(remaining) : real_fmin(step, .5 * real_fabs(remaining));
    real_t end = step == real_fabs(remaining) ? target : solver->x + real_copysign(step, remaining);
    if (end == solver->x) return 1;
    const real_t span = end - solver->x, unit = span / CAMB_DVERK_DENOMINATOR;
    if (!failures && rhs(context, solver->x, y, work)) return 1;
    int status = 0;
    for (size_t i = 1; i < CAMB_DVERK_STAGES; ++i) {
      for (size_t j = 0; j < count; ++j) trial[j] = y[j] + unit * weighted_stage(camb_dverk_a[i], i, work, count, j);
      status = rhs(context, solver->x + span * camb_dverk_c[i], trial, work + i * count);
      if (status == CAMB_ODE_RETRY) break;
      if (status) return 1;
    }
    error = status ? INFINITY : 0.;
    for (size_t j = 0; !status && j < count; ++j) {
      real_t update = weighted_stage(camb_dverk_b, CAMB_DVERK_STAGES, work, count, j);
      real_t delta = weighted_stage(camb_dverk_error, CAMB_DVERK_STAGES, work, count, j) / CAMB_DVERK_DENOMINATOR;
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
