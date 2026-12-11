#ifndef CAMB_INTEGRATOR_H
#define CAMB_INTEGRATOR_H

#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <late_background.h>
#include <stddef.h>

/** Find a zero using CAMB's safeguarded Brent iteration.
 * @param residual Continuous function with a zero in the bracket.
 * @param context Borrowed callback data.
 * @param lo Lower bound.
 * @param hi Upper bound.
 * @param tolerance Positive absolute tolerance in the independent variable.
 * @return Best root estimate, or NaN on an invalid bracket, cancellation or failure.
 */
real_t camb_brent(real_t (*residual)(const void*, real_t), const void* context, real_t lo, real_t hi, real_t tolerance);

/** Romberg integral, with absolute error if absolute is nonzero and relative
 * error otherwise. Returns the last extrapolation at the refinement limit.
 * @param integrand Function to integrate over [lo, hi].
 * @param context Opaque caller context forwarded to integrand.
 * @param lo Lower integration limit.
 * @param hi Upper integration limit.
 * @param tolerance Positive error tolerance.
 * @param maximum_iterations Refinement cap, in [1, CAMB_ROMBERG_MAX].
 * @param absolute Nonzero for absolute error control, zero for relative error.
 * @return Last extrapolated integral, or NaN on invalid arguments.
 */
real_t camb_romberg(real_t (*integrand)(const void*, real_t), const void* context, real_t lo, real_t hi,
                    real_t tolerance, unsigned maximum_iterations, int absolute);

/** Cubic Hermite interpolation in conformal time, using a' = a H_conf.
 * Interpolating rho_gamma or rho_m directly biases the radiation-era
 * source at each RK substep. Scale the left density by (a_left/a)^n
 * instead, with n=4 for radiation and n=3 for nonrelativistic matter.
 */
typedef struct {
  real_t a, conformal_hubble, ratio;
} camb_expansion_t;

/** Reconstruct the expansion inside a background cell by cubic Hermite interpolation.
 * @param left First of two adjacent background samples.
 * @param u Fractional conformal-time position in [0, 1].
 * @return Scale factor, conformal Hubble rate and ratio of the left scale factor to the interpolated value.
 */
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

/** Evaluate the evolution equations within one conformal-time cell.
 * @param context Borrowed data supplied by the caller.
 * @param index Index of the left history node.
 * @param fraction Position between the left and right nodes in [0, 1].
 * @param y Current state vector.
 * @param dy Conformal-time derivatives in state order.
 * @return Zero on success and nonzero on failure.
 */
typedef int (*camb_cell_rhs_t)(const void* context, size_t index, real_t fraction, const real_t* y, real_t* dy);

/** Advance one conformal-time cell using fixed-step classical RK4.
 * @param rhs Derivative callback taking fractional position in [0, 1].
 * @param context Opaque caller context forwarded to rhs.
 * @param index Current cell index passed to rhs.
 * @param span Width of the cell in conformal time.
 * @param maximum_step Positive maximum allowed substep size.
 * @param count Number of state variables.
 * @param y In-place state vector of length count.
 * @param scratch Caller-supplied workspace of 5 * count elements.
 * @return Zero on success, one on invalid input, step-limit failure, cancellation, or rhs failure.
 */
int camb_rk4_cell(camb_cell_rhs_t rhs, const void* context, size_t index, real_t span, real_t maximum_step,
                  size_t count, real_t* y, real_t* scratch);

/** Advance the fraction [start,end] of one cell without rescaling its
 * background interpolation coordinates. Same workspace as camb_rk4_cell.
 * @param rhs Derivative callback taking fractional position in [0, 1].
 * @param context Opaque caller context forwarded to rhs.
 * @param index Current cell index passed to rhs.
 * @param cell_width Full width of the cell in conformal time.
 * @param start Starting fraction in [0, end).
 * @param end Ending fraction in (start, 1].
 * @param maximum_step Positive maximum allowed substep size.
 * @param count Number of state variables.
 * @param y In-place state vector of length count.
 * @param scratch Caller-supplied workspace of 5 * count elements.
 * @return Zero on success, one on invalid input, step-limit failure, cancellation, or rhs failure.
 */
int camb_rk4_interval(camb_cell_rhs_t rhs, const void* context, size_t index, real_t cell_width, real_t start,
                      real_t end, real_t maximum_step, size_t count, real_t* y, real_t* scratch);

/** CAMB's default DVERK error control. Initialize all fields to zero,
 * then set x to the initial coordinate. Keep the record between targets.
 */
typedef struct {
  real_t x, step, error;
  size_t accepted, rejected;
} camb_dverk_t;

/** A trial outside the physical domain can request a smaller step.
 * Other nonzero callback results stop the integration immediately.
 */
enum { CAMB_ODE_RETRY = 2 };

/** Evaluate the first-order system at an integration stage.
 * @param context Borrowed data supplied by the caller.
 * @param x Independent coordinate.
 * @param y Current state vector.
 * @param dy Derivatives with respect to @p x in state order.
 * @return Zero on success and nonzero on failure.
 */
typedef int (*camb_ode_rhs_t)(const void* context, real_t x, const real_t* y, real_t* dy);

/** Continuation state for CAMB's low-dispersion Runge–Kutta 7(5) pair.
 * Zero-initialize and set x. Keep the same work buffer between targets.
 */
typedef struct {
  real_t x, step;            /**< Returned coordinate and proposed step. */
  real_t max_step;           /**< Absolute ceiling, zero selects the CAMB default. */
  real_t max_relative_step;  /**< Optional step limit relative to positive x. */
  real_t error_floor;        /**< Absolute component scale, zero selects unity. */
  real_t error_floor_k;      /**< Positive wavenumber selects the horizon-dependent error floor. */
  real_t dense_limit;        /**< Furthest safe look-ahead coordinate for interpolation. */
  real_t left, right;        /**< Endpoints of the retained interpolation interval. */
  size_t count;              /**< State size associated with the cached derivatives. */
  size_t accepted, rejected; /**< Whole steps taken and trials discarded. */
  int derivative_valid, dense_valid;
} camb_rk75_t;

/** Discard cached derivatives and interpolation after an equation or state change.
 * The current coordinate, step proposal and settings are retained.
 * @param solver Solver to restart, or NULL.
 */
void camb_rk75_restart(camb_rk75_t* solver);

/** Advance to a nondecreasing target with adaptive seventh-order integration.
 * Set dense_limit to the next physical switch to share steps across output epochs.
 * Restart after changing the state, equations, work buffer or number of variables.
 * @param solver Persistent solver state with initial coordinate in x.
 * @param rhs Stage callback, which may return CAMB_ODE_RETRY for a smaller step.
 * @param context Borrowed callback data.
 * @param target Requested coordinate at or after the returned coordinate.
 * @param tolerance Positive local error tolerance.
 * @param count Number of state variables.
 * @param y In/out state at the returned coordinate.
 * @param work Caller-owned stage buffer.
 * @param capacity Available real_t elements, at least CAMB_RK75_WORK_ROWS times count.
 * @return Zero on success, one on invalid input, cancellation or integration failure.
 */
int camb_rk75_advance(camb_rk75_t* solver, camb_ode_rhs_t rhs, const void* context, real_t target, real_t tolerance,
                      size_t count, real_t* y, real_t* work, size_t capacity);

/** Advance count variables to target, in either direction. The caller
 * supplies CAMB_DVERK_WORK_ROWS * count real_t values in work. On failure,
 * solver and y describe the last accepted step.
 * @param solver Persistent solver state initialized with zeros except x.
 * @param rhs Derivative callback returning 0 on success, CAMB_ODE_RETRY to shrink step, or nonzero to abort.
 * @param context Opaque caller context forwarded to rhs.
 * @param target Destination coordinate.
 * @param tolerance Positive relative/absolute error tolerance.
 * @param count Number of state variables.
 * @param y In-place state vector of length count.
 * @param work Scratch buffer of at least CAMB_DVERK_WORK_ROWS * count elements.
 * @param capacity Element capacity of work.
 * @return Zero on success, one on failure or cancellation.
 */
int camb_dverk_advance(camb_dverk_t* solver, camb_ode_rhs_t rhs, const void* context, real_t target, real_t tolerance,
                       size_t count, real_t* y, real_t* work, size_t capacity);

/** Project algebraically constrained variables once at the beginning of
 * each step. Retries reuse this initial state and its slope. The ordinary
 * RHS remains read-only, including on rejected trial stages.
 * @param context Borrowed data supplied by the caller.
 * @param x Coordinate at the start of the step.
 * @param y State whose constrained entries are updated in place.
 * @return Zero on success and nonzero on failure.
 */
typedef int (*camb_ode_constraint_t)(const void* context, real_t x, real_t* y);
/** Advance count variables with optional algebraic projection at each step start.
 * Retries reuse the projected initial state and its slope; rhs remains read-only.
 * On failure, solver and y describe the last accepted step.
 * @param solver Persistent solver state initialized with zeros except x.
 * @param rhs Derivative callback returning 0 on success, CAMB_ODE_RETRY to shrink step, or nonzero to abort.
 * @param project Optional state projection callback invoked once before each new step.
 * @param context Opaque caller context forwarded to callbacks.
 * @param target Destination coordinate.
 * @param tolerance Positive relative/absolute error tolerance.
 * @param count Number of state variables.
 * @param y In-place state vector of length count.
 * @param work Scratch buffer of at least CAMB_DVERK_WORK_ROWS * count elements.
 * @param capacity Element capacity of work.
 * @return Zero on success, one on failure or cancellation.
 */
int camb_dverk_constrained(camb_dverk_t* solver, camb_ode_rhs_t rhs, camb_ode_constraint_t project, const void* context,
                           real_t target, real_t tolerance, size_t count, real_t* y, real_t* work, size_t capacity);

#endif
