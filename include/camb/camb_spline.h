#ifndef CAMB_SPLINE_H
#define CAMB_SPLINE_H

#include <flow_real.h>
#include <stddef.h>

/** Fit at least two finite samples on an increasing axis. The caller
 * supplies count entries for the second derivatives, including endpoints. */
int camb_natural_spline(const real_t *x, const real_t *y, size_t count,
			real_t *second);
/** Evaluate the first derivative of a fitted cubic at each of its nodes.
 * The output buffer must be separate from the three input arrays. */
void camb_spline_slopes(const real_t *x, const real_t *y, const real_t *second,
			size_t count, real_t *slopes);

/** Evaluate a fitted spline. Outside the table, continue the end cubic. */
real_t camb_spline_value(const real_t *x, const real_t *y, const real_t *second,
			 size_t count, real_t point);

#endif
