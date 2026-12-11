/* Revised Akima interpolation from CAMB 1.6.6 forutils/Interpolation.f90.
 * Original algorithm by Hiroshi Akima, NTIA/ITS, August 1995.
 */
#include <camb/camb_bias_grid.h>
#include <constants.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

typedef struct {
  double offset[4], derivative[4], slope, intercept, distance, residual, scale;
  size_t index[4];
} stencil_t;

typedef struct {
  double finite_sum, weights, exact_sum;
  unsigned exact_count;
} estimates_t;

static void add_estimate(estimates_t *acc, double estimate, double residual,
			 double scale, double distance)
{
  if (residual <=
      policy_constants.camb_numerical.bias_grid_residual_relative_tolerance *
	  scale) {
    acc->exact_sum += estimate;
    ++acc->exact_count;
  } else {
    double weight = 1. / (residual * distance);
    acc->finite_sum += weight * estimate;
    acc->weights += weight;
  }
}

static double estimate_value(estimates_t acc)
{
  return acc.exact_count ? acc.exact_sum / acc.exact_count
			 : acc.finite_sum / acc.weights;
}

/* Each estimate uses the node and one of the four adjacent cubic stencils. */
static size_t stencils(const double *axis, size_t count, size_t node,
		       stencil_t out[4])
{
  size_t used = 0;
  for (size_t position = 0; position < 4; ++position) {
    if (node < position || count - node <= 3 - position)
      continue;
    stencil_t *s = out + used++;
    s->index[0] = node;
    s->offset[0] = 0.;
    size_t next = 1;
    for (size_t j = node - position; j < node - position + 4; ++j) {
      if (j == node)
	continue;
      s->index[next] = j;
      s->offset[next++] = axis[j] - axis[node];
    }
    s->derivative[0] = 0.;
    for (size_t j = 1; j < 4; ++j) {
      double coefficient = 1. / s->offset[j];
      for (size_t m = 1; m < 4; ++m)
	if (m != j)
	  coefficient *= s->offset[m] / (s->offset[m] - s->offset[j]);
      s->derivative[j] = coefficient;
      s->derivative[0] -= coefficient;
    }
  }
  return used;
}

static double axis_estimate(stencil_t *s, const double *values, size_t stride)
{
  double x = 0., f = 0., xf = 0., estimate = 0.;
  s->distance = s->residual = s->scale = 0.;
  for (size_t i = 0; i < 4; ++i) {
    double coordinate = s->offset[i], value = values[s->index[i] * stride];
    x += coordinate;
    f += value;
    xf += coordinate * value;
    s->distance += coordinate * coordinate;
    s->scale += value * value;
    estimate += s->derivative[i] * value;
  }
  double determinant = 4. * s->distance - x * x;
  s->intercept = (s->distance * f - x * xf) / determinant;
  s->slope = (4. * xf - x * f) / determinant;
  for (size_t i = 0; i < 4; ++i) {
    double difference =
	values[s->index[i] * stride] - s->intercept - s->slope * s->offset[i];
    s->residual += difference * difference;
  }
  return estimate;
}

static void mixed_estimate(const stencil_t *x, const stencil_t *y,
			   const double *values, size_t nx, estimates_t *acc)
{
  double estimate = 0., numerator = 0., scale = 0., residual = 0.;
  double intercept = .5 * (x->intercept + y->intercept);
  double distance = x->distance * y->distance;
  for (size_t j = 0; j < 4; ++j)
    for (size_t i = 0; i < 4; ++i) {
      double u = x->offset[i], v = y->offset[j];
      double value = values[x->index[i] + nx * y->index[j]];
      estimate += x->derivative[i] * y->derivative[j] * value;
      numerator += u * v * (value - intercept - x->slope * u - y->slope * v);
      scale += value * value;
    }
  double cross_slope = numerator / distance;
  for (size_t j = 0; j < 4; ++j)
    for (size_t i = 0; i < 4; ++i) {
      double u = x->offset[i], v = y->offset[j];
      double difference =
	  values[x->index[i] + nx * y->index[j]] -
	  (intercept + x->slope * u + y->slope * v + cross_slope * u * v);
      residual += difference * difference;
    }
  add_estimate(acc, estimate, residual, scale, distance);
}

static int grid_derivatives(const double *x, size_t nx, const double *y,
			    size_t ny, const double *values,
			    double *derivatives)
{
  for (size_t j = 0; j < ny; ++j)
    for (size_t i = 0; i < nx; ++i) {
      stencil_t sx[4], sy[4];
      size_t mx = stencils(x, nx, i, sx), my = stencils(y, ny, j, sy);
      estimates_t dx = {0}, dy = {0}, cross = {0};
      for (size_t a = 0; a < mx; ++a) {
	double d = axis_estimate(sx + a, values + j * nx, 1);
	add_estimate(&dx, d, sx[a].residual, sx[a].scale, sx[a].distance);
      }
      for (size_t b = 0; b < my; ++b) {
	double d = axis_estimate(sy + b, values + i, nx);
	add_estimate(&dy, d, sy[b].residual, sy[b].scale, sy[b].distance);
      }
      for (size_t a = 0; a < mx; ++a)
	for (size_t b = 0; b < my; ++b)
	  mixed_estimate(sx + a, sy + b, values, nx, &cross);
      double *out = derivatives + 3 * (i + nx * j);
      out[0] = estimate_value(dx);
      out[1] = estimate_value(dy);
      out[2] = estimate_value(cross);
      if (!isfinite(out[0]) || !isfinite(out[1]) || !isfinite(out[2]))
	return 1;
    }
  return 0;
}

/* CAMB fills a four-point stencil with linear or quadratic continuation
 * when an input axis has only two or three samples.
 */
static void extend_axis(const double *axis, size_t count, double out[4])
{
  if (count == 2) {
    double step = axis[1] - axis[0];
    out[0] = axis[0] - step;
    out[1] = axis[0];
    out[2] = axis[1];
    out[3] = axis[1] + step;
  } else {
    for (size_t i = 0; i < 3; ++i)
      out[i] = axis[i];
    out[3] = axis[2] + (axis[2] - axis[1]);
  }
}

static double extrapolate(const double *axis, const double *values,
			  size_t count, size_t stride, double point)
{
  double first = (values[stride] - values[0]) / (axis[1] - axis[0]);
  double result = values[0] + (point - axis[0]) * first;
  if (count == 3) {
    double second = (values[2 * stride] - values[stride]) / (axis[2] - axis[1]);
    result += (point - axis[0]) * (point - axis[1]) * (second - first) /
	      (axis[2] - axis[0]);
  }
  return result;
}

int camb_bias_grid_derivatives(const double *x, size_t nx, const double *y,
			       size_t ny, const double *values, double *out)
{
  if (nx >= 4 && ny >= 4)
    return grid_derivatives(x, nx, y, ny, values, out);
  double short_x[4], short_y[4];
  const double *wide_x = x, *wide_y = y;
  size_t width = nx < 4 ? 4 : nx, height = ny < 4 ? 4 : ny;
  size_t x_shift = nx == 2, y_shift = ny == 2;
  if (width > SIZE_MAX / 4 / sizeof(double) / height)
    return 1;
  size_t cells = width * height;
  double *extended = malloc(4 * cells * sizeof *extended);
  if (!extended)
    return 1;
  double *derivatives = extended + cells;
  if (nx < 4) {
    extend_axis(x, nx, short_x);
    wide_x = short_x;
  }
  if (ny < 4) {
    extend_axis(y, ny, short_y);
    wide_y = short_y;
  }
  for (size_t j = 0; j < ny; ++j) {
    double *row = extended + (j + y_shift) * width;
    const double *source = values + j * nx;
    for (size_t i = 0; i < nx; ++i)
      row[i + x_shift] = source[i];
    if (nx < 4) {
      if (x_shift)
	row[0] = extrapolate(x, source, nx, 1, wide_x[0]);
      row[3] = extrapolate(x, source, nx, 1, wide_x[3]);
    }
  }
  if (ny < 4)
    for (size_t i = 0; i < width; ++i) {
      double *column = extended + i;
      const double *source = column + y_shift * width;
      if (y_shift)
	column[0] = extrapolate(y, source, ny, width, wide_y[0]);
      column[3 * width] = extrapolate(y, source, ny, width, wide_y[3]);
    }
  int failed =
      grid_derivatives(wide_x, width, wide_y, height, extended, derivatives);
  if (!failed)
    for (size_t j = 0; j < ny; ++j)
      for (size_t i = 0; i < nx; ++i) {
	size_t source = 3 * (i + x_shift + width * (j + y_shift));
	size_t target = 3 * (i + nx * j);
	for (size_t d = 0; d < 3; ++d)
	  out[target + d] = derivatives[source + d];
      }
  free(extended);
  return failed;
}

static size_t lower_cell(const double *axis, size_t count, double point)
{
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

static double hermite(double a, double b, double da, double db, double t)
{
  double t2 = t * t, t3 = t2 * t;
  return a * (1. - 3. * t2 + 2. * t3) + b * (3. * t2 - 2. * t3) +
	 da * (t - 2. * t2 + t3) + db * (t3 - t2);
}

double camb_bias_grid_value(const double *x, size_t nx, const double *y,
			    size_t ny, const double *values,
			    const double *derivatives, double z, double k)
{
  size_t i = lower_cell(x, nx, z), j = lower_cell(y, ny, k);
  double x_width = x[i + 1] - x[i], y_width = y[j + 1] - y[j];
  double tx = (z - x[i]) / x_width, ty = (k - y[j]) / y_width;
  double row[2], slope[2];
  for (size_t b = 0; b < 2; ++b) {
    size_t at = i + nx * (j + b);
    const double *left = derivatives + 3 * at, *right = left + 3;
    row[b] = hermite(values[at], values[at + 1], x_width * left[0],
		     x_width * right[0], tx);
    slope[b] =
	hermite(left[1], right[1], x_width * left[2], x_width * right[2], tx);
  }
  if (ty < 0.)
    return row[0] + (k - y[j]) * slope[0];
  if (ty > 1.)
    return row[1] + (k - y[j + 1]) * slope[1];
  return hermite(row[0], row[1], slope[0] * y_width, slope[1] * y_width, ty);
}
