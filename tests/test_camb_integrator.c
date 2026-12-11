#include <camb/camb_integrator.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <helpers/real.h>
#include <helpers/test_cases.h>

enum { position, velocity, variables, capacity = variables * CAMB_DVERK_WORK_ROWS };
static const real_t step_tolerance = REAL_C(1.e-10);

static int oscillator(const void* context, real_t x, const real_t* y, real_t* dy) {
  const real_t frequency = *(const real_t*)context;
  (void)x;
  dy[position] = frequency * y[velocity];
  dy[velocity] = -frequency * y[position];
  return 0;
}

static int dverk_continuation(void) {
  const real_t omega = 20., final_error = REAL_C(2.e-8);
  const real_t targets[] = {REAL_C(.31), REAL_C(1.2), REAL_C(.92), -REAL_C(.17), 0.};
  camb_dverk_t solver = {0};
  real_t y[variables] = {1., 0.}, scratch[capacity];
  size_t previous = 0;
  for (size_t i = 0; i < sizeof targets / sizeof *targets; ++i) {
    real_t x = targets[i];
    if (camb_dverk_advance(&solver, oscillator, &omega, x, step_tolerance, variables, y, scratch, capacity) ||
        solver.x != x || solver.accepted <= previous || !solver.rejected ||
        real_fabs(y[position] - real_cos(omega * x)) > final_error ||
        real_fabs(y[velocity] + real_sin(omega * x)) > final_error)
      return 1;
    previous = solver.accepted;
  }
  /* Repeating a target is a no-op. */
  return camb_dverk_advance(&solver, oscillator, &omega, solver.x, step_tolerance, variables, y, scratch, capacity) ||
         solver.accepted != previous;
}

static int reject_negative_trial(const void* context, real_t x, const real_t* y, real_t* dy) {
  const real_t rate = *(const real_t*)context;
  (void)x;
  if (y[0] <= 0.) return CAMB_ODE_RETRY;
  dy[0] = -rate * y[0];
  return 0;
}

static int dverk_recovery(void) {
  const real_t rate = 100., target = REAL_C(.1), error_limit = REAL_C(5.e-10);
  camb_dverk_t solver = {.step = target};
  real_t y = 1., scratch[CAMB_DVERK_WORK_ROWS];
  return camb_dverk_advance(&solver, reject_negative_trial, &rate, target, step_tolerance, 1, &y, scratch,
                            CAMB_DVERK_WORK_ROWS) ||
         !solver.rejected || solver.x != target || real_fabs(y - real_exp(-target * rate)) > error_limit;
}

struct constraint_log {
  size_t calls;
  real_t last_start;
};

struct constrained_decay {
  real_t rate;
  struct constraint_log* log;
};

static int constrain_start(const void* context, real_t x, real_t* y) {
  const struct constrained_decay* model = context;
  if (!model->log) return 1;
  ++model->log->calls;
  model->log->last_start = x;
  y[velocity] = x;
  return 0;
}

static int decay(const void* context, real_t x, const real_t* y, real_t* dy) {
  const struct constrained_decay* model = context;
  if (y[velocity] != model->log->last_start) return 1;
  dy[velocity] = 0.;
  return reject_negative_trial(&model->rate, x, y, dy);
}

static int dverk_constraint(void) {
  const real_t target = REAL_C(.1), error_limit = REAL_C(5.e-10);
  struct constraint_log log = {0};
  struct constrained_decay model = {.rate = 100., .log = &log};
  camb_dverk_t solver = {.step = target};
  real_t y[variables] = {1., -1.}, scratch[capacity];
  /* An intentionally overlong first trial forces retries. Neither a
   * rejected stage nor a repeated output request may reproject the state. */
  if (camb_dverk_constrained(&solver, decay, constrain_start, &model, target, step_tolerance, variables, y, scratch,
                             capacity) ||
      !solver.rejected || !solver.accepted || log.calls != solver.accepted || !(log.last_start < target) ||
      y[velocity] != log.last_start || real_fabs(y[position] - real_exp(-target * model.rate)) > error_limit)
    return 1;
  model.log = NULL;
  return camb_dverk_constrained(&solver, decay, constrain_start, &model, target, step_tolerance, variables, y, scratch,
                                capacity) ||
         !camb_dverk_constrained(&solver, decay, constrain_start, &model, 0., step_tolerance, variables, y, scratch,
                                 capacity) ||
         solver.x != target || solver.accepted != log.calls;
}

static int dverk_invalid(void) {
  const real_t omega = 1., invalid_rate = NAN;
  camb_dverk_t solver = {0};
  real_t y[variables] = {1., 0.}, scratch[capacity];
  if (!camb_dverk_advance(&solver, NULL, &omega, 1., step_tolerance, variables, y, scratch, capacity) ||
      !camb_dverk_advance(&solver, oscillator, &omega, 1., 0., variables, y, scratch, capacity) ||
      !camb_dverk_advance(&solver, oscillator, &omega, 1., step_tolerance, variables, y, scratch, capacity - 1) ||
      !camb_dverk_advance(&solver, oscillator, &invalid_rate, 1., step_tolerance, variables, y, scratch, capacity) ||
      !camb_dverk_advance(&solver, oscillator, &omega, INFINITY, step_tolerance, variables, y, scratch, capacity) ||
      solver.accepted || solver.x != 0. || y[position] != 1. || y[velocity] != 0.)
    return 1;
  y[velocity] = NAN;
  return !camb_dverk_advance(&solver, oscillator, &omega, 0., step_tolerance, variables, y, scratch, capacity);
}

static int rk75_continuation(void) {
  enum { rows = CAMB_RK75_WORK_ROWS * variables };
  const real_t omega = 7., first = REAL_C(.001), limit = 2., accuracy = REAL_C(2.e-9);
  camb_rk75_t solver = {.step = 1., .dense_limit = limit, .error_floor_k = omega};
  real_t y[variables] = {1., 0.}, scratch[rows];
  if (camb_rk75_advance(&solver, oscillator, &omega, first, step_tolerance, variables, y, scratch, rows) ||
      !solver.dense_valid || !solver.rejected || solver.x != first || solver.right <= first)
    return 1;
  const size_t accepted = solver.accepted;
  const real_t midway = (solver.right + first) / 2.;
  const real_t targets[] = {midway, midway, solver.right, REAL_C(.72), limit};
  for (size_t j = 0; j < sizeof targets / sizeof *targets; ++j) {
    real_t x = targets[j];
    if (camb_rk75_advance(&solver, oscillator, &omega, x, step_tolerance, variables, y, scratch, rows) ||
        solver.x != x || (x <= targets[2] && solver.accepted != accepted) ||
        real_fabs(y[position] - real_cos(omega * x)) > accuracy ||
        real_fabs(y[velocity] + real_sin(omega * x)) > accuracy)
      return 1;
  }
  return solver.dense_valid || solver.accepted <= accepted;
}

static int rk75_restart(void) {
  const real_t rate = 100., target = REAL_C(.1), first = REAL_C(.00001);
  const real_t tolerance = REAL_C(1.e-11), solution_error = REAL_C(1.e-9);
  camb_rk75_t solver = {.step = target, .dense_limit = target, .error_floor = REAL_C(.001)};
  real_t y = 1., work[CAMB_RK75_WORK_ROWS];
  if (camb_rk75_advance(&solver, reject_negative_trial, &rate, first, tolerance, 1, &y, work, CAMB_RK75_WORK_ROWS) ||
      !solver.dense_valid || !solver.rejected)
    return 1;
  const real_t step = solver.step;
  camb_rk75_restart(&solver);
  if (solver.x != first || solver.step != step || solver.derivative_valid || solver.dense_valid) return 1;
  y = 2.;
  solver.max_relative_step = REAL_C(.25);
  return camb_rk75_advance(&solver, reject_negative_trial, &rate, target, tolerance, 1, &y, work,
                           CAMB_RK75_WORK_ROWS) ||
         real_fabs(y - 2. * real_exp(-rate * (target - first))) > solution_error;
}

static int rk75_invalid(void) {
  const real_t rate = 1.;
  camb_rk75_t solver = {0};
  real_t y = 1., work[CAMB_RK75_WORK_ROWS];
  if (!camb_rk75_advance(&solver, decay, &rate, 1., step_tolerance, 1, &y, work, CAMB_RK75_WORK_ROWS - 1) ||
      !camb_rk75_advance(&solver, decay, &rate, -1., step_tolerance, 1, &y, work, CAMB_RK75_WORK_ROWS) ||
      !camb_rk75_advance(&solver, decay, &rate, 1., 0., 1, &y, work, CAMB_RK75_WORK_ROWS))
    return 1;
  solver.dense_limit = INFINITY;
  return !camb_rk75_advance(&solver, decay, &rate, 1., step_tolerance, 1, &y, work, CAMB_RK75_WORK_ROWS) || y != 1. ||
         solver.x != 0.;
}

static real_t sine(const void* context, real_t x) {
  (void)context;
  return real_sin(x);
}

static int bracketed_root(void) {
  const real_t tolerance = REAL_C(1.e-28);
  const real_t root = camb_brent(sine, NULL, 2., 4., tolerance);
  return !real_isfinite(root) || real_fabs(root - MATH_PI) > tolerance ||
         camb_brent(sine, NULL, 0., 1., tolerance) != 0. || camb_brent(sine, NULL, -1., 0., tolerance) != 0. ||
         !real_isnan(camb_brent(sine, NULL, 1., 2., tolerance)) || !real_isnan(camb_brent(sine, NULL, 1., 2., 0.));
}

static int quadrature(void) {
  const real_t tolerance = REAL_C(1.e-12), integral = 2.;
  const unsigned maximum = CAMB_ROMBERG_MAX;
  return real_fabs(camb_romberg(sine, NULL, 0., MATH_PI, tolerance, maximum, 0) - integral) > tolerance ||
         real_fabs(camb_romberg(sine, NULL, MATH_PI, 0., tolerance, maximum, 1) + integral) > tolerance ||
         camb_romberg(sine, NULL, MATH_PI, MATH_PI, tolerance, maximum, 0) != 0. ||
         real_isfinite(camb_romberg(sine, NULL, 0., MATH_PI, tolerance, maximum + 1, 0));
}

static int natural_spline(void) {
  /* On [0,1] the natural interpolant is (3x - x^3)/2. */
  const real_t x[] = {0., 1., 2.}, y[] = {0., 1., 0.};
  const real_t expected_curvature = -3., midpoint = REAL_C(11.) / 16., area = REAL_C(5.) / 8.;
  const size_t count = sizeof x / sizeof *x;
  real_t second[] = {NAN, NAN, NAN};
  if (camb_natural_spline(x, y, count, second) || second[0] != 0. || second[1] != expected_curvature ||
      second[2] != 0. || camb_spline_value(x, y, second, count, .5) != midpoint ||
      equation_spline_integral(1., y[0], y[1], second[0], second[1]) != area)
    return 1;
  return !camb_natural_spline(y, x, count, second) || !camb_natural_spline(x, y, 0, second) ||
         real_isfinite(camb_spline_value(x, y, second, 1, 0.));
}

static int clamped_spline(void) {
  /* A clamped spline reproduces x^3 on any mesh. Test the minimal
   * two-knot system too, where both boundary equations share a cell. */
  const real_t x[] = {-2., -.5, .25, 1., 3.};
  const real_t tolerance = 128. * REAL_EPSILON;
  enum { knots = sizeof x / sizeof *x };
  real_t y[knots], slope[knots], second[knots];
  for (size_t j = 0; j < knots; ++j) y[j] = x[j] * x[j] * x[j];
  for (size_t count = 2; count <= knots; ++count) {
    real_t last = x[count - 1];
    if (camb_clamped_spline(x, y, count, 3. * x[0] * x[0], 3. * last * last, second)) return 1;
    camb_spline_slopes(x, y, second, count, slope);
    for (size_t j = 0; j < count; ++j) {
      if (!(real_fabs(second[j] - 6. * x[j]) <= tolerance && real_fabs(slope[j] - 3. * x[j] * x[j]) <= tolerance))
        return 1;
      if (j) {
        real_t mid = .5 * (x[j - 1] + x[j]);
        real_t value = camb_spline_value(x, y, second, count, mid);
        if (!(real_fabs(value - mid * mid * mid) <= tolerance)) return 1;
      }
    }
  }
  return !camb_clamped_spline(x, y, knots, NAN, 0., second) || !camb_clamped_spline(x, y, knots, 0., INFINITY, second);
}

static int uniform_spline(void) {
  /* Quartic endpoint conditions and the interior system both reproduce a
   * quadratic exactly. Reuse the same factors for each derivative. */
  enum { count = 11, too_few = 3 };
  const real_t tolerance = 128. * REAL_EPSILON;
  real_t y[count], slope[count], curvature[count], factors[count];
  for (size_t j = 0; j < count; ++j) y[j] = j * j;
  if (!camb_uniform_factors(factors, too_few) || !camb_uniform_slopes(y, slope, factors, too_few) ||
      camb_uniform_factors(factors, count) || camb_uniform_slopes(y, slope, factors, count) ||
      camb_uniform_slopes(slope, curvature, factors, count))
    return 1;
  for (size_t j = 0; j < count; ++j)
    if (!(real_fabs(slope[j] - REAL_C(2.) * j) <= tolerance && real_fabs(curvature[j] - 2.) <= tolerance)) return 1;
  return 0;
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {TEST_CASE(rk75_continuation),  TEST_CASE(rk75_restart),   TEST_CASE(rk75_invalid),
                               TEST_CASE(dverk_continuation), TEST_CASE(dverk_recovery), TEST_CASE(dverk_constraint),
                               TEST_CASE(dverk_invalid),      TEST_CASE(bracketed_root), TEST_CASE(quadrature),
                               TEST_CASE(natural_spline),     TEST_CASE(clamped_spline), TEST_CASE(uniform_spline)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
