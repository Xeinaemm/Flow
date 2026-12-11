/* Revised Akima interpolation from CAMB forutils/Interpolation.f90.
 * Original algorithm by Hiroshi Akima, NTIA/ITS, August 1995.
 */
#include <camb/camb_bias_grid.h>
#include <constants.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>

/** Four-point cubic Lagrange stencil and least-squares plane fit statistics at one node. */
typedef struct {
  real_t offset[4], derivative[4], slope, intercept, distance, residual, scale;
  size_t index[4];
} stencil_t;

/** Weighted and exact-fit accumulators for Akima derivative estimates. */
typedef struct {
  real_t finite_sum, weights, exact_sum;
  unsigned exact_count;
} estimates_t;

/** Accumulate one derivative estimate weighted by inverse residual and span.
 * Estimates matching the local plane within tolerance are averaged uniformly.
 * @param acc Accumulator to update.
 * @param estimate Candidate derivative estimate.
 * @param residual Squared deviation from the linear/bilinear fit.
 * @param scale Sum of squared sample values over the stencil.
 * @param distance Squared coordinate spread over the stencil.
 */
static void add_estimate(estimates_t* acc, real_t estimate, real_t residual, real_t scale, real_t distance) {
  if (residual <= CAMB_BIAS_GRID_RESIDUAL_RELATIVE_TOLERANCE * scale) {
    acc->exact_sum += estimate;
    ++acc->exact_count;
  } else {
    real_t weight = REAL_C(1.) / (residual * distance);
    acc->finite_sum += weight * estimate;
    acc->weights += weight;
  }
}

/** Finalize the weighted Akima derivative estimate, preferring exact linear fits.
 * @param acc Filled accumulator.
 * @return Combined derivative estimate.
 */
static real_t estimate_value(estimates_t acc) {
  return acc.exact_count ? acc.exact_sum / acc.exact_count : acc.finite_sum / acc.weights;
}

/** Build up to four adjacent 4-point Lagrange stencils containing `node`.
 * @param axis Strictly increasing coordinate axis.
 * @param count Number of nodes on `axis` (at least 4).
 * @param node Target node index.
 * @param out Output stencil array; entry 0 of each stencil is always `node`.
 * @return Number of valid stencils written to `out`.
 */
static size_t stencils(const real_t* axis, size_t count, size_t node, stencil_t out[4]) {
  size_t used = 0;
  for (size_t position = 0; position < 4; ++position) {
    if (node < position || count - node <= 3 - position) continue;
    stencil_t* s = out + used++;
    s->index[0] = node;
    s->offset[0] = 0.;
    size_t next = 1;
    for (size_t j = node - position; j < node - position + 4; ++j) {
      if (j == node) continue;
      s->index[next] = j;
      s->offset[next++] = axis[j] - axis[node];
    }
    s->derivative[0] = 0.;
    for (size_t j = 1; j < 4; ++j) {
      real_t coefficient = REAL_C(1.) / s->offset[j];
      for (size_t m = 1; m < 4; ++m)
        if (m != j) coefficient *= s->offset[m] / (s->offset[m] - s->offset[j]);
      s->derivative[j] = coefficient;
      s->derivative[0] -= coefficient;
    }
  }
  return used;
}

/** Evaluate a 1D stencil's derivative estimate and linear-fit residual statistics.
 * @param s Stencil to populate with fit statistics.
 * @param values Sample array starting at the slice origin.
 * @param stride Element stride along the stencil axis.
 * @return Cubic derivative estimate at `s->index[0]`.
 */
static real_t axis_estimate(stencil_t* s, const real_t* values, size_t stride) {
  real_t x = 0., f = 0., xf = 0., estimate = 0.;
  s->distance = s->residual = s->scale = 0.;
  for (size_t i = 0; i < 4; ++i) {
    real_t coordinate = s->offset[i], value = values[s->index[i] * stride];
    x += coordinate;
    f += value;
    xf += coordinate * value;
    s->distance += coordinate * coordinate;
    s->scale += value * value;
    estimate += s->derivative[i] * value;
  }
  real_t determinant = 4. * s->distance - x * x;
  s->intercept = (s->distance * f - x * xf) / determinant;
  s->slope = (4. * xf - x * f) / determinant;
  for (size_t i = 0; i < 4; ++i) {
    real_t difference = values[s->index[i] * stride] - s->intercept - s->slope * s->offset[i];
    s->residual += difference * difference;
  }
  return estimate;
}

/** Evaluate and accumulate a tensor-product mixed derivative estimate `d^2f/(dx dy)`.
 * @param x Fitted stencil along the first axis.
 * @param y Fitted stencil along the second axis.
 * @param values Row-major grid values with x varying fastest (`nx` columns).
 * @param nx Number of columns along x.
 * @param acc Mixed-derivative accumulator to update.
 */
static void mixed_estimate(const stencil_t* x, const stencil_t* y, const real_t* values, size_t nx, estimates_t* acc) {
  real_t estimate = 0., numerator = 0., scale = 0., residual = 0.;
  real_t intercept = .5 * (x->intercept + y->intercept);
  real_t distance = x->distance * y->distance;
  for (size_t j = 0; j < 4; ++j)
    for (size_t i = 0; i < 4; ++i) {
      real_t u = x->offset[i], v = y->offset[j];
      real_t value = values[x->index[i] + nx * y->index[j]];
      estimate += x->derivative[i] * y->derivative[j] * value;
      numerator += u * v * (value - intercept - x->slope * u - y->slope * v);
      scale += value * value;
    }
  real_t cross_slope = numerator / distance;
  for (size_t j = 0; j < 4; ++j)
    for (size_t i = 0; i < 4; ++i) {
      real_t u = x->offset[i], v = y->offset[j];
      real_t difference =
          values[x->index[i] + nx * y->index[j]] - (intercept + x->slope * u + y->slope * v + cross_slope * u * v);
      residual += difference * difference;
    }
  add_estimate(acc, estimate, residual, scale, distance);
}

/** Compute revised Akima partial and mixed derivatives on a grid with both axes >= 4.
 * @param x Increasing x axis of length `nx`.
 * @param nx Number of x nodes (at least 4).
 * @param y Increasing y axis of length `ny`.
 * @param ny Number of y nodes (at least 4).
 * @param values Values laid out as `[ny][nx]`.
 * @param derivatives Output `[ny][nx][3]` storing `(df/dx, df/dy, d^2f/dxdy)`.
 * @return Zero on success, or one if any computed derivative is nonfinite.
 */
static int grid_derivatives(const real_t* x, size_t nx, const real_t* y, size_t ny, const real_t* values,
                            real_t* derivatives) {
  for (size_t j = 0; j < ny; ++j)
    for (size_t i = 0; i < nx; ++i) {
      stencil_t sx[4], sy[4];
      size_t mx = stencils(x, nx, i, sx), my = stencils(y, ny, j, sy);
      estimates_t dx = {0}, dy = {0}, cross = {0};
      for (size_t a = 0; a < mx; ++a) {
        real_t d = axis_estimate(sx + a, values + j * nx, 1);
        add_estimate(&dx, d, sx[a].residual, sx[a].scale, sx[a].distance);
      }
      for (size_t b = 0; b < my; ++b) {
        real_t d = axis_estimate(sy + b, values + i, nx);
        add_estimate(&dy, d, sy[b].residual, sy[b].scale, sy[b].distance);
      }
      for (size_t a = 0; a < mx; ++a)
        for (size_t b = 0; b < my; ++b) mixed_estimate(sx + a, sy + b, values, nx, &cross);
      real_t* out = derivatives + 3 * (i + nx * j);
      out[0] = estimate_value(dx);
      out[1] = estimate_value(dy);
      out[2] = estimate_value(cross);
      if (!real_isfinite(out[0]) || !real_isfinite(out[1]) || !real_isfinite(out[2])) return 1;
    }
  return 0;
}

/** Extend a two- or three-point axis to four points with uniform end steps.
 * @param axis Input axis of length 2 or 3.
 * @param count Length of `axis` (2 or 3).
 * @param out Output four-point extended axis.
 */
static void extend_axis(const real_t* axis, size_t count, real_t out[4]) {
  if (count == 2) {
    real_t step = axis[1] - axis[0];
    out[0] = axis[0] - step;
    out[1] = axis[0];
    out[2] = axis[1];
    out[3] = axis[1] + step;
  } else {
    for (size_t i = 0; i < 3; ++i) out[i] = axis[i];
    out[3] = axis[2] + (axis[2] - axis[1]);
  }
}

/** Linearly (`count == 2`) or quadratically (`count == 3`) extrapolate a sample slice.
 * @param axis Input coordinates of length `count`.
 * @param values Values starting at the slice origin.
 * @param count Number of source samples (2 or 3).
 * @param stride Element stride between consecutive samples.
 * @param point Target coordinate to extrapolate to.
 * @return Extrapolated value at `point`.
 */
static real_t extrapolate(const real_t* axis, const real_t* values, size_t count, size_t stride, real_t point) {
  real_t first = (values[stride] - values[0]) / (axis[1] - axis[0]);
  real_t result = values[0] + (point - axis[0]) * first;
  if (count == 3) {
    real_t second = (values[2 * stride] - values[stride]) / (axis[2] - axis[1]);
    result += (point - axis[0]) * (point - axis[1]) * (second - first) / (axis[2] - axis[0]);
  }
  return result;
}

int camb_bias_grid_derivatives(const real_t* x, size_t nx, const real_t* y, size_t ny, const real_t* values,
                               real_t* out) {
  if (nx >= 4 && ny >= 4) return grid_derivatives(x, nx, y, ny, values, out);
  real_t short_x[4], short_y[4];
  const real_t *wide_x = x, *wide_y = y;
  size_t width = nx < 4 ? 4 : nx, height = ny < 4 ? 4 : ny;
  size_t x_shift = nx == 2, y_shift = ny == 2;
  if (width > SIZE_MAX / 4 / sizeof(real_t) / height) return 1;
  size_t cells = width * height;
  real_t* extended = malloc(4 * cells * sizeof *extended);
  if (!extended) return 1;
  real_t* derivatives = extended + cells;
  if (nx < 4) {
    extend_axis(x, nx, short_x);
    wide_x = short_x;
  }
  if (ny < 4) {
    extend_axis(y, ny, short_y);
    wide_y = short_y;
  }
  for (size_t j = 0; j < ny; ++j) {
    real_t* row = extended + (j + y_shift) * width;
    const real_t* source = values + j * nx;
    for (size_t i = 0; i < nx; ++i) row[i + x_shift] = source[i];
    if (nx < 4) {
      if (x_shift) row[0] = extrapolate(x, source, nx, 1, wide_x[0]);
      row[3] = extrapolate(x, source, nx, 1, wide_x[3]);
    }
  }
  if (ny < 4)
    for (size_t i = 0; i < width; ++i) {
      real_t* column = extended + i;
      const real_t* source = column + y_shift * width;
      if (y_shift) column[0] = extrapolate(y, source, ny, width, wide_y[0]);
      column[3 * width] = extrapolate(y, source, ny, width, wide_y[3]);
    }
  int failed = grid_derivatives(wide_x, width, wide_y, height, extended, derivatives);
  if (!failed)
    for (size_t j = 0; j < ny; ++j)
      for (size_t i = 0; i < nx; ++i) {
        size_t source = 3 * (i + x_shift + width * (j + y_shift));
        size_t target = 3 * (i + nx * j);
        for (size_t d = 0; d < 3; ++d) out[target + d] = derivatives[source + d];
      }
  free(extended);
  return failed;
}

/** Binary-search the lower enclosing cell index on `axis`, clamped to `[0, count - 2]`.
 * @param axis Strictly increasing axis of length `count >= 2`.
 * @param count Number of axis nodes.
 * @param point Query coordinate.
 * @return Cell index `i` in `[0, count - 2]`.
 */
static size_t lower_cell(const real_t* axis, size_t count, real_t point) {
  size_t lo = 0, hi = count - 1;
  while (hi - lo > 1) {
    size_t mid = lo + (hi - lo) / 2;
    if (point < axis[mid])
      hi = mid;
    else
      lo = mid;
  }
  return lo;
}

/** Evaluate the cubic Hermite polynomial on normalized coordinate `t`.
 * @param a Value at `t == 0`.
 * @param b Value at `t == 1`.
 * @param da Scaled derivative at `t == 0`.
 * @param db Scaled derivative at `t == 1`.
 * @param t Normalized cell coordinate.
 * @return Interpolated value.
 */
static real_t hermite(real_t a, real_t b, real_t da, real_t db, real_t t) {
  real_t t2 = t * t, t3 = t2 * t;
  return a * (1. - 3. * t2 + 2. * t3) + b * (3. * t2 - 2. * t3) + da * (t - 2. * t2 + t3) + db * (t3 - t2);
}

real_t camb_bias_grid_value(const real_t* x, size_t nx, const real_t* y, size_t ny, const real_t* values,
                            const real_t* derivatives, real_t z, real_t k) {
  size_t i = lower_cell(x, nx, z), j = lower_cell(y, ny, k);
  real_t x_width = x[i + 1] - x[i], y_width = y[j + 1] - y[j];
  real_t tx = (z - x[i]) / x_width, ty = (k - y[j]) / y_width;
  real_t row[2], slope[2];
  for (size_t b = 0; b < 2; ++b) {
    size_t at = i + nx * (j + b);
    const real_t *left = derivatives + 3 * at, *right = left + 3;
    row[b] = hermite(values[at], values[at + 1], x_width * left[0], x_width * right[0], tx);
    slope[b] = hermite(left[1], right[1], x_width * left[2], x_width * right[2], tx);
  }
  if (ty < 0.) return row[0] + (k - y[j]) * slope[0];
  if (ty > 1.) return row[1] + (k - y[j + 1]) * slope[1];
  return hermite(row[0], row[1], slope[0] * y_width, slope[1] * y_width, ty);
}
