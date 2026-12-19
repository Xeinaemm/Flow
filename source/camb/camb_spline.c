/* Natural cubic interpolation as used by CAMB 1.6.6 and its Fortran
 * utilities. Coefficients are second derivatives in physical coordinates. */
#include <camb/camb_spline.h>
#include <equations.h>
#include <flow_real.h>
#include <stdlib.h>

/* CAMB subroutines.f90, splini and splder. The same tridiagonal matrix
 * applies to every equally spaced abscissa, including log conformal time. */
enum { boundary_samples = 4 };

int camb_uniform_factors(real_t *g, size_t count)
{
  if (!g || count < boundary_samples)
    return 1;
  g[0] = 0.;
  for (size_t i = 1; i < count; ++i)
    g[i] = REAL_C(1.) / (4. - g[i - 1]);
  return 0;
}

int camb_uniform_slopes(const real_t *y, real_t *slope, const real_t *g,
			size_t count)
{
  if (!y || !slope || !g || count < boundary_samples)
    return 1;
  const size_t last = count - 1;

  slope[0] = (-10. * y[0] + 15. * y[1] - 6. * y[2] + y[3]) / 6.;
  slope[last] =
      (10. * y[last] - 15. * y[last - 1] + 6. * y[last - 2] - y[last - 3]) / 6.;
  for (size_t i = 1; i < last; ++i)
    slope[i] = g[i] * (3. * (y[i + 1] - y[i - 1]) - slope[i - 1]);
  for (size_t i = last; i > 0; --i)
    slope[i - 1] -= g[i - 1] * slope[i];
  return 0;
}

int camb_natural_spline(const real_t *x, const real_t *y, size_t count,
			real_t *second)
{
  if (!x || !y || !second || count < 2)
    return 1;
  for (size_t i = 0; i < count; ++i)
    if (!real_isfinite(x[i]) || !real_isfinite(y[i]) ||
	(i && !(x[i] > x[i - 1])))
      return 1;
  second[0] = second[count - 1] = 0.;
  real_t *rhs = calloc(count, sizeof *rhs);
  int rc = 1;

  if (!rhs)
    return 1;
  for (size_t i = 1; i + 1 < count; ++i) {
    real_t left = x[i] - x[i - 1], right = x[i + 1] - x[i];
    real_t span = left + right, fraction = left / span;
    real_t inverse = REAL_C(1.) / (2. + fraction * second[i - 1]);
    real_t slope_change = (y[i + 1] - y[i]) / right - (y[i] - y[i - 1]) / left;

    second[i] = (fraction - 1.) * inverse;
    rhs[i] = (6. * slope_change / span - fraction * rhs[i - 1]) * inverse;
  }
  for (size_t i = count - 1; i > 0; --i) {
    second[i - 1] = second[i - 1] * second[i] + rhs[i - 1];
    if (!real_isfinite(second[i - 1]))
      goto out_free;
  }
  rc = 0;
out_free:
  free(rhs);
  return rc;
}

void camb_spline_slopes(const real_t *x, const real_t *y, const real_t *second,
			size_t count, real_t *slopes)
{
  for (size_t j = 0; j < count; ++j) {
    size_t i = j + 1 < count ? j : j - 1;
    slopes[j] =
	equation_spline_derivative(x[i + 1] - x[i], j == i ? 0. : 1., y[i],
				   y[i + 1], second[i], second[i + 1]);
  }
}

real_t camb_spline_value(const real_t *x, const real_t *y, const real_t *second,
			 size_t count, real_t point)
{
  if (!x || !y || !second || count < 2 || !real_isfinite(point))
    return NAN;
  size_t lo = 0, hi = count - 1;
  while (hi - lo > 1) {
    size_t mid = lo + (hi - lo) / 2;

    if (x[mid] > point)
      hi = mid;
    else
      lo = mid;
  }
  real_t width = x[hi] - x[lo];
  real_t right = (point - x[lo]) / width;
  return equation_spline_value(width, right, y[lo], y[hi], second[lo],
			       second[hi]);
}
