#ifndef NUMERICS_DOP853_H
#define NUMERICS_DOP853_H

#include <helpers/real.h>
#include <stddef.h>

/** Forward real-valued initial value problem for the Dormand-Prince 8(5,3)
 * method. The context and all arrays are borrowed for one solve. The RHS
 * writes dimension derivatives and returns zero on success. A nonzero
 * return or a nonfinite value stops the solve. The optional event function
 * reports a signed distance to a terminal rising zero. */
typedef struct {
  size_t dimension;
  /** Evaluate a DOP853 stage using the caller's state.
   * @param context Borrowed system data.
   * @param x Independent coordinate.
   * @param state Current state of dimension components.
   * @param slope Destination for one derivative per component.
   * @return Zero on success, nonzero to stop integration.
   */
  int (*rhs)(const void* context, real_t x, const real_t* state, real_t* slope);
  /** Optionally detect a rising zero of an event function.
   * @param context Borrowed system data.
   * @param x Independent coordinate.
   * @param state Current or interpolated state.
   * @return Finite signed event value. A nonfinite result aborts the solve.
   */
  real_t (*event)(const void* context, real_t x, const real_t* state);
  const void* context;
  real_t relative_tolerance, maximum_step;
  const real_t* absolute_tolerance; /**< One positive value per component. */
} dop853_system_t;

/** Optional ordered output. Coordinates are nondecreasing and lie within
 * the integration interval. The caller provides count * dimension values,
 * one state per row. Output must be disjoint from state and inputs. */
typedef struct {
  size_t count;
  const real_t* coordinates;
  real_t* values;
} dop853_samples_t;

/** Progress through the last accepted step. At a terminal event, x is the
 * event coordinate and rows after sampled are untouched. */
typedef struct {
  real_t x;
  size_t accepted, rejected, evaluations, sampled;
  int event_found;
} dop853_result_t;

/** Termination reasons for an adaptive DOP853 integration. */
typedef enum {
  DOP853_OK,
  DOP853_INVALID,
  DOP853_DOMAIN,
  DOP853_STEP_UNDERFLOW,
  DOP853_LIMIT,
  DOP853_ALLOCATION
} dop853_status_t;

/** Integrate state[dimension] over [begin, end], stopping at an initial
 * event zero or the first negative-to-nonnegative crossing bracketed by a
 * step. Use maximum_step to resolve nearby crossings. Dense output never
 * changes the step sequence. No trajectory allocation escapes the call.
 *
 * Invalid arguments leave all outputs untouched. Otherwise state, result
 * and the first result->sampled rows describe progress even on failure.
 * Return DOP853_OK on reaching end or a terminal event.
 * @param system Problem description, callbacks, and tolerances.
 * @param begin Start coordinate of integration.
 * @param end End coordinate of integration.
 * @param state Caller-owned state vector updated in place.
 * @param samples Optional ordered output sampling specification.
 * @param result Caller-owned progress summary updated on valid calls.
 * @return DOP853_OK on reaching @p end or a terminal event, or a failure status.
 */
dop853_status_t dop853_solve(const dop853_system_t* system, real_t begin, real_t end, real_t* state,
                             const dop853_samples_t* samples, dop853_result_t* result);

#endif
