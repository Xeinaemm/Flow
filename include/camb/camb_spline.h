#ifndef CAMB_SPLINE_H
#define CAMB_SPLINE_H

#include <helpers/real.h>
#include <stddef.h>

/** Initialize the elimination factors for a uniform grid of count >= 4
 * samples. Supply count entries. Reuse this array for every derivative. */
int camb_uniform_factors(real_t* factors, size_t count);

/** CAMB splder, with derivatives in units of the grid index. The three
 * arrays must be disjoint, and factors must match this grid's count. */
int camb_uniform_slopes(const real_t* y, real_t* slopes, const real_t* factors, size_t count);

/** Fit at least two finite samples on an increasing axis. The caller
 * supplies count entries for the second derivatives, including endpoints. */
int camb_natural_spline(const real_t* x, const real_t* y, size_t count, real_t* second);
/** Fit a cubic with prescribed first derivatives at both endpoints. */
int camb_clamped_spline(const real_t* x, const real_t* y, size_t count, real_t first_slope, real_t last_slope,
                        real_t* second);
/** Evaluate the first derivative of a fitted cubic at each of its nodes.
 * The output buffer must be separate from the three input arrays. */
void camb_spline_slopes(const real_t* x, const real_t* y, const real_t* second, size_t count, real_t* slopes);

/** Return the left index of the cell containing point, clamped to the end
 * cells. Requires at least two strictly increasing abscissae. */
size_t camb_spline_interval(const real_t* x, size_t count, real_t point);

/** Evaluate a fitted spline. Outside the table, continue the end cubic. */
real_t camb_spline_value(const real_t* x, const real_t* y, const real_t* second, size_t count, real_t point);

#endif
