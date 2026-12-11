#include "test_cases.h"
#include <camb/camb_integrator.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <flow_real.h>

enum {
  position,
  velocity,
  variables,
  capacity = variables * CAMB_DVERK_WORK_ROWS
};
static const real_t step_tolerance = REAL_C(1.e-10);

static int oscillator(const void *context, real_t x, const real_t *y,
		      real_t *dy)
{
  const real_t frequency = *(const real_t *)context;
  (void)x;
  dy[position] = frequency * y[velocity];
  dy[velocity] = -frequency * y[position];
  return 0;
}

static int dverk_continuation(void)
{
  const real_t omega = 20., final_error = REAL_C(2.e-8);
  const real_t targets[] = {REAL_C(.31), REAL_C(1.2), REAL_C(.92), -REAL_C(.17),
			    0.};
  camb_dverk_t solver = {0};
  real_t y[variables] = {1., 0.}, scratch[capacity];
  size_t previous = 0;
  for (size_t i = 0; i < sizeof targets / sizeof *targets; ++i) {
    real_t x = targets[i];
    if (camb_dverk_advance(&solver, oscillator, &omega, x, step_tolerance,
			   variables, y, scratch, capacity) ||
	solver.x != x || solver.accepted <= previous || !solver.rejected ||
	real_fabs(y[position] - real_cos(omega * x)) > final_error ||
	real_fabs(y[velocity] + real_sin(omega * x)) > final_error)
      return 1;
    previous = solver.accepted;
  }
  /* Repeating a target is a no-op. */
  return camb_dverk_advance(&solver, oscillator, &omega, solver.x,
			    step_tolerance, variables, y, scratch, capacity) ||
	 solver.accepted != previous;
}

static int reject_negative_trial(const void *context, real_t x, const real_t *y,
				 real_t *dy)
{
  const real_t rate = *(const real_t *)context;
  (void)x;
  if (y[0] <= 0.)
    return CAMB_DVERK_RETRY;
  dy[0] = -rate * y[0];
  return 0;
}

static int dverk_recovery(void)
{
  const real_t rate = 100., target = REAL_C(.1), error_limit = REAL_C(5.e-10);
  camb_dverk_t solver = {.step = target};
  real_t y = 1., scratch[CAMB_DVERK_WORK_ROWS];
  return camb_dverk_advance(&solver, reject_negative_trial, &rate, target,
			    step_tolerance, 1, &y, scratch,
			    CAMB_DVERK_WORK_ROWS) ||
	 !solver.rejected || solver.x != target ||
	 real_fabs(y - real_exp(-target * rate)) > error_limit;
}

static int dverk_invalid(void)
{
  const real_t omega = 1., invalid_rate = NAN;
  camb_dverk_t solver = {0};
  real_t y[variables] = {1., 0.}, scratch[capacity];
  if (!camb_dverk_advance(&solver, NULL, &omega, 1., step_tolerance, variables,
			  y, scratch, capacity) ||
      !camb_dverk_advance(&solver, oscillator, &omega, 1., 0., variables, y,
			  scratch, capacity) ||
      !camb_dverk_advance(&solver, oscillator, &omega, 1., step_tolerance,
			  variables, y, scratch, capacity - 1) ||
      !camb_dverk_advance(&solver, oscillator, &invalid_rate, 1.,
			  step_tolerance, variables, y, scratch, capacity) ||
      !camb_dverk_advance(&solver, oscillator, &omega, INFINITY, step_tolerance,
			  variables, y, scratch, capacity) ||
      solver.accepted || solver.x != 0. || y[position] != 1. ||
      y[velocity] != 0.)
    return 1;
  y[velocity] = NAN;
  return !camb_dverk_advance(&solver, oscillator, &omega, 0., step_tolerance,
			     variables, y, scratch, capacity);
}

static real_t sine(const void *context, real_t x)
{
  (void)context;
  return real_sin(x);
}

static int quadrature(void)
{
  const real_t tolerance = REAL_C(1.e-12), integral = 2.;
  const unsigned maximum = CAMB_ROMBERG_MAX;
  return real_fabs(camb_romberg(sine, NULL, 0., pi, tolerance, maximum, 0) -
		   integral) > tolerance ||
	 real_fabs(camb_romberg(sine, NULL, pi, 0., tolerance, maximum, 1) +
		   integral) > tolerance ||
	 camb_romberg(sine, NULL, pi, pi, tolerance, maximum, 0) != 0. ||
	 real_isfinite(
	     camb_romberg(sine, NULL, 0., pi, tolerance, maximum + 1, 0));
}

static int natural_spline(void)
{
  /* On [0,1] the natural interpolant is (3x - x^3)/2. */
  const real_t x[] = {0., 1., 2.}, y[] = {0., 1., 0.};
  const real_t expected_curvature = -3., midpoint = REAL_C(11.) / 16.,
	       area = REAL_C(5.) / 8.;
  const size_t count = sizeof x / sizeof *x;
  real_t second[] = {NAN, NAN, NAN};
  if (camb_natural_spline(x, y, count, second) || second[0] != 0. ||
      second[1] != expected_curvature || second[2] != 0. ||
      camb_spline_value(x, y, second, count, .5) != midpoint ||
      equation_spline_integral(1., y[0], y[1], second[0], second[1]) != area)
    return 1;
  return !camb_natural_spline(y, x, count, second) ||
	 !camb_natural_spline(x, y, 0, second) ||
	 real_isfinite(camb_spline_value(x, y, second, 1, 0.));
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {TEST_CASE(dverk_continuation),
			       TEST_CASE(dverk_recovery),
			       TEST_CASE(dverk_invalid), TEST_CASE(quadrature),
			       TEST_CASE(natural_spline)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
