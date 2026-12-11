#ifndef CAMB_INTEGRATOR_H
#define CAMB_INTEGRATOR_H

#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <late_background.h>
#include <stddef.h>

/** Romberg integral, with absolute error if absolute is nonzero and relative
 * error otherwise. Returns the last extrapolation at the refinement limit. */
real_t camb_romberg(real_t (*integrand)(const void*, real_t), const void* context, real_t lo, real_t hi,
                    real_t tolerance, unsigned maximum_iterations, int absolute);

/* Cubic Hermite interpolation in conformal time, using a' = a H_conf.
 * Interpolating rho_gamma or rho_m directly biases the radiation-era
 * source at each RK substep. Scale the left density by (a_left/a)^n
 * instead, with n=4 for radiation and n=3 for nonrelativistic matter. */
typedef struct {
  real_t a, conformal_hubble, ratio;
} camb_expansion_t;

static inline camb_expansion_t camb_expansion_at(const late_point_t* left, real_t u) {
  const late_point_t* right = left + 1;
  real_t dt = right->eta - left->eta;
  real_t slope = (right->a - left->a) / dt;
  real_t v0 = left->a * left->conformal_hubble;
  real_t v1 = right->a * right->conformal_hubble;
  real_t a = equation_hermite(dt, u, left->a, right->a, v0, v1);
  real_t v = v0 + u * (v1 - v0) + 3. * u * (1. - u) * (2. * slope - v0 - v1);
  return (camb_expansion_t){a, v / a, left->a / a};
}

/* RHS fraction is the position within the current conformal-time cell. */
typedef int (*camb_cell_rhs_t)(const void* context, size_t index, real_t fraction, const real_t* y, real_t* dy);

/* Advance one cell. The caller supplies 5*count real_t values of scratch space.
 */
int camb_rk4_cell(camb_cell_rhs_t rhs, const void* context, size_t index, real_t span, real_t maximum_step,
                  size_t count, real_t* y, real_t* scratch);

/** Advance the fraction [start,end] of one cell without rescaling its
 * background interpolation coordinates. Same workspace as camb_rk4_cell. */
int camb_rk4_interval(camb_cell_rhs_t rhs, const void* context, size_t index, real_t cell_width, real_t start,
                      real_t end, real_t maximum_step, size_t count, real_t* y, real_t* scratch);

/* CAMB's default DVERK error control. Initialize all fields to zero,
 * then set x to the initial coordinate. Keep the record between targets. */
typedef struct {
  real_t x, step, error;
  size_t accepted, rejected;
} camb_dverk_t;

/* A trial outside the physical domain can request a smaller step.
 * Other nonzero callback results stop the integration immediately. */
enum { CAMB_DVERK_RETRY = 2 };

typedef int (*camb_ode_rhs_t)(const void* context, real_t x, const real_t* y, real_t* dy);

/** Advance count variables to target, in either direction. The caller
 * supplies CAMB_DVERK_WORK_ROWS * count real_t values in work. On failure,
 * solver and y describe the last accepted step. */
int camb_dverk_advance(camb_dverk_t* solver, camb_ode_rhs_t rhs, const void* context, real_t target, real_t tolerance,
                       size_t count, real_t* y, real_t* work, size_t capacity);

/** Project algebraically constrained variables once at the beginning of
 * each step. Retries reuse this initial state and its slope. The ordinary
 * RHS remains read-only, including on rejected trial stages. */
typedef int (*camb_ode_constraint_t)(const void* context, real_t x, real_t* y);
int camb_dverk_constrained(camb_dverk_t* solver, camb_ode_rhs_t rhs, camb_ode_constraint_t project, const void* context,
                           real_t target, real_t tolerance, size_t count, real_t* y, real_t* work, size_t capacity);

#endif
