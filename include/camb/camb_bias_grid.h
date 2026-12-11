#ifndef CAMB_BIAS_GRID_H
#define CAMB_BIAS_GRID_H
#include <helpers/real.h>
#include <stddef.h>

/** Compute revised Akima partial and mixed derivatives on a 2D grid.
 * Short axes (2 or 3 nodes) are temporarily padded via linear or quadratic extrapolation.
 * @param x Strictly increasing first axis of length `nx >= 2`.
 * @param nx Number of nodes along `x`.
 * @param y Strictly increasing second axis of length `ny >= 2`.
 * @param ny Number of nodes along `y`.
 * @param values Grid samples laid out with `x` contiguous (`ny * nx` entries).
 * @param out Caller-owned output of `3 * nx * ny` entries `(df/dx, df/dy, d^2f/dxdy)` per node.
 * @return Zero on success, or one on overflow, allocation failure, or nonfinite derivative.
 */
int camb_bias_grid_derivatives(const real_t* x, size_t nx, const real_t* y, size_t ny, const real_t* values,
                               real_t* out);
/** Evaluate the revised Akima bicubic interpolant at `(z, k)`.
 * Uses cubic Hermite extrapolation along `x` and linear extrapolation outside `[y[0], y[ny - 1]]`.
 * @param x Strictly increasing first axis of length `nx >= 2`.
 * @param nx Number of nodes along `x`.
 * @param y Strictly increasing second axis of length `ny >= 2`.
 * @param ny Number of nodes along `y`.
 * @param values Grid samples laid out with `x` contiguous (`ny * nx` entries).
 * @param derivatives Derivative array produced by `camb_bias_grid_derivatives`.
 * @param z Query coordinate along `x`.
 * @param k Query coordinate along `y`.
 * @return Interpolated value at `(z, k)`.
 */
real_t camb_bias_grid_value(const real_t* x, size_t nx, const real_t* y, size_t ny, const real_t* values,
                            const real_t* derivatives, real_t z, real_t k);
#endif
