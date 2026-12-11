#ifndef CAMB_SPLINE_H
#define CAMB_SPLINE_H

#include <helpers/real.h>
#include <stddef.h>

/** Initialize the elimination factors for a uniform grid of count >= 4
 * samples. Supply count entries. Reuse this array for every derivative.
 * @param factors Output array of count elimination factors.
 * @param count Number of grid nodes (at least 4).
 * @return Zero on success, one on invalid arguments.
 */
int camb_uniform_factors(real_t* factors, size_t count);

/** CAMB splder, with derivatives in units of the grid index. The three
 * arrays must be disjoint, and factors must match this grid's count.
 * @param y Input sample array of length count.
 * @param slopes Output derivative array of length count.
 * @param factors Precomputed elimination factors from camb_uniform_factors.
 * @param count Number of grid nodes (at least 4).
 * @return Zero on success, one on invalid arguments.
 */
int camb_uniform_slopes(const real_t* y, real_t* slopes, const real_t* factors, size_t count);

/** Fit at least two finite samples on an increasing axis. The caller
 * supplies count entries for the second derivatives, including endpoints.
 * @param x Strictly increasing finite abscissae of length count.
 * @param y Finite ordinates of length count.
 * @param count Number of samples (at least 2).
 * @param second Output second derivatives of length count.
 * @return Zero on success, one on error.
 */
int camb_natural_spline(const real_t* x, const real_t* y, size_t count, real_t* second);
/** Fit a cubic spline with prescribed first derivatives at both endpoints.
 * @param x Strictly increasing finite abscissae of length count.
 * @param y Finite ordinates of length count.
 * @param count Number of samples (at least 2).
 * @param first_slope First derivative at x[0].
 * @param last_slope First derivative at x[count-1].
 * @param second Output second derivatives of length count.
 * @return Zero on success, one on error.
 */
int camb_clamped_spline(const real_t* x, const real_t* y, size_t count, real_t first_slope, real_t last_slope,
                        real_t* second);
/** Fit a cubic spline with a specified left slope and natural right boundary.
 * @param x Strictly increasing abscissae of length count.
 * @param y Ordinates of length count.
 * @param count Number of samples, at least two.
 * @param first_slope First derivative at the first point.
 * @param second Output second derivatives of length count.
 * @return Zero on success, one on error.
 */
int camb_left_clamped_spline(const real_t* x, const real_t* y, size_t count, real_t first_slope, real_t* second);
/** Evaluate the first derivative of a fitted cubic at each of its nodes.
 * The output buffer must be separate from the three input arrays.
 * @param x Strictly increasing abscissae of length count.
 * @param y Ordinates of length count.
 * @param second Second derivatives of length count.
 * @param count Number of samples (at least 2).
 * @param slopes Output first derivatives of length count.
 */
void camb_spline_slopes(const real_t* x, const real_t* y, const real_t* second, size_t count, real_t* slopes);

/** Return the left index of the cell containing point, clamped to the end cells.
 * Requires at least two strictly increasing abscissae.
 * @param x Strictly increasing abscissae of length count.
 * @param count Number of samples (at least 2).
 * @param point Evaluation coordinate.
 * @return Left cell index in [0, count-2].
 */
size_t camb_spline_interval(const real_t* x, size_t count, real_t point);

/** Evaluate a fitted cubic spline, continuing the end cubic outside the table.
 * @param x Strictly increasing abscissae of length count.
 * @param y Ordinates of length count.
 * @param second Second derivatives of length count.
 * @param count Number of samples (at least 2).
 * @param point Finite evaluation coordinate.
 * @return Interpolated or extrapolated value, or NAN on invalid input.
 */
real_t camb_spline_value(const real_t* x, const real_t* y, const real_t* second, size_t count, real_t point);

/** Integrate a natural cubic and optionally return derivatives at its knots.
 * @param time Increasing conformal times in Mpc.
 * @param values Ordinates at the time knots.
 * @param n Number of samples.
 * @param second Output second derivatives at the time knots.
 * @param slopes Optional first derivative output.
 * @param integral Optional cumulative integral starting at zero.
 * @return Zero on success, nonzero on spline failure.
 */
int camb_spline_weights(const real_t* time, const real_t* values, size_t n, real_t* second, real_t* slopes,
                        real_t* integral);

#endif
