#ifndef KERNEL_API_H
#define KERNEL_API_H
#include <flow_real.h>
#include <equations.h>
/* Stages for the caller-parameterized DOP853 equations. */
enum {
  MODE_BOUNCE,
  MODE_PRE_INFLATION,
  MODE_INFLATION,
  BACKGROUND_BOUNCE,
  BACKGROUND_PRE_INFLATION,
  BACKGROUND_INFLATION
};
/** Status of a forward DOP853 integration. */
enum {
  DOP853_OK,
  DOP853_INVALID,
  DOP853_DOMAIN,
  DOP853_STEP_UNDERFLOW,
  DOP853_LIMIT,
  DOP853_ALLOCATION
};

/** Return the discrete nonoscillating-vacuum objective for @n samples.
 * @f contains the four packed fundamental solution arrays and @w the weights.
 * @c and @d are the vacuum parameters, with @d positive.
 */
real_t vacuum_reduce(size_t n, const real_t *f, const real_t *w, real_t c,
		     real_t d);
/** Evaluate @count pairs of coordinates over the same @n samples.
 * Reject invalid coordinates and counts above VACUUM_BATCH_LIMIT before
 * writing any of the @count results to @out. */
int vacuum_reduce_batch(size_t n, const real_t *f, const real_t *w,
			size_t count, const real_t *c, const real_t *d,
			real_t *out);
/** Return the number of doubles evaluated per SIMD instruction, or one. */
int vacuum_simd_width(void);
/** Minimize the weighted objective from @nstarts pairs (C, log D).
 * On success @best contains C, log D, the minimum objective and D.
 * The counters report function evaluations, converged searches, reduction
 * passes and node groups. A positive return means no search converged. */
int vacuum_minimize(size_t n, const real_t *f, const real_t *w, size_t nstarts,
		    const real_t *starts, real_t *best, size_t *evaluations,
		    size_t *successes, size_t *passes, size_t *node_groups);
/** Integrate a background using the supplied density and potential parameters.
 * @initial and @atol have the dimension of @kind. Stop at a rising crossing
 * of @target or at @end. @event_time is NaN if no event was found.
 * On success the caller owns @count records and releases them with dop853_free.
 * No allocation is transferred on failure. */
int background_integrate(int kind, real_t critical, real_t amplitude,
			 real_t steepness, real_t t, real_t end, real_t rtol,
			 real_t max_step, real_t target, const real_t *initial,
			 const real_t *atol, real_t **records, size_t *count,
			 size_t *rejected_count, size_t *nfev,
			 real_t *event_time);
/** Evolve a scalar or tensor mode over @n dense background intervals.
 * If @orig is null, @ts holds packed records of dimension @d. Otherwise
 * @ts holds n+1 knots, @orig and @bg_h are interval origins and widths,
 * and @old and @f hold the states and seven polynomial terms per interval.
 * On success the caller owns @count records of dimension LQC_MODE_STATE_DIM.
 * Return a DOP853 status. No allocation is transferred on failure. */
int dop853_integrate(size_t n, size_t d, const real_t *ts, const real_t *orig,
		     const real_t *bg_h, const real_t *f, const real_t *old,
		     int kind, int scalar, real_t k, real_t critical,
		     real_t amplitude, real_t steepness, real_t t, real_t end,
		     real_t rtol, real_t atol, real_t max_step,
		     const real_t *initial, real_t **records, size_t *count,
		     size_t *rejected_count, size_t *nfev);
/** Release records returned by either integrator, including a null pointer. */
void dop853_free(real_t *data);
/** Evaluate @m times inside @n mode records into @m consecutive mode states. */
void dop853_sample(size_t n, const real_t *records, size_t m,
		   const real_t *points, real_t *out);
/** Sample @m times within @n background records. The output holds m*d doubles. */
void records_sample(size_t n, size_t d, const real_t *records, size_t m,
		    const real_t *points, real_t *out);
/** Pairwise sum @n weighted objective values in a deterministic order. */
real_t vacuum_sum(size_t n, const real_t *x);
/** Form @n weighted summands with strides in doubles for the modes and weights. */
void vacuum_summands(size_t n, const real_t *a, const real_t *ad,
		     const real_t *b, const real_t *bd, const real_t *w,
		     ptrdiff_t fstep, ptrdiff_t wstep, real_t c, real_t d,
		     real_t *out);
#endif
