#ifndef KERNEL_API_H
#define KERNEL_API_H
#include <equations.h>
/* Existing numerical API, now also consumable directly by C programs. */
/** Return the discrete nonoscillating-vacuum objective for @n samples.
 * @f contains the four packed fundamental solution arrays and @w the weights.
 * @c and @d are the vacuum parameters, with @d positive.
 */
EXPORT_API double vacuum_reduce(size_t n, const double *f, const double *w,
				double c, double d);
EXPORT_API int vacuum_reduce_batch(size_t n, const double *f, const double *w,
				   size_t count, const double *c,
				   const double *d, double *out);
EXPORT_API int vacuum_simd_width(void);
EXPORT_API int vacuum_minimize(size_t n, const double *f, const double *w,
			       size_t nstarts, const double *starts,
			       double *best, size_t *evaluations,
			       size_t *successes, size_t *passes,
			       size_t *node_groups);
EXPORT_API int background_integrate(int kind, double critical, double amplitude,
				    double steepness, double t, double end,
				    double rtol, double max_step, double target,
				    const double *initial, const double *atol,
				    double **records, size_t *count,
				    size_t *rejected_count, size_t *nfev,
				    double *event_time);
EXPORT_API int dop853_integrate(size_t n, size_t d, const double *ts,
				const double *orig, const double *bg_h,
				const double *f, const double *old, int kind,
				int scalar, double k, double critical,
				double amplitude, double steepness, double t,
				double end, double rtol, double atol,
				double max_step, const double *initial,
				double **records, size_t *count,
				size_t *rejected_count, size_t *nfev);
EXPORT_API void dop853_free(double *data);
EXPORT_API void records_sample(size_t n, size_t d, const double *records,
			       size_t m, const double *points, double *out);
EXPORT_API double vacuum_sum(size_t n, const double *x);
EXPORT_API void vacuum_summands(size_t n, const double *a, const double *ad,
				const double *b, const double *bd,
				const double *w, ptrdiff_t fstep,
				ptrdiff_t wstep, double c, double d,
				double *out);
#endif
