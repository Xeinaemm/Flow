/* Port of CAMB 1.6.6 InitialPower.f90 and its natural cubic interpolation.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_initial_power.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

static double scalar_power(const camb_initial_power_law_t *model, double k)
{
  double x = log(k) - log(model->scalar_pivot);

  return model->scalar_amplitude *
	 exp(x * (model->scalar_index - 1. +
		  x * (model->scalar_running / 2. +
		       x * model->scalar_second_running / 6.)));
}

int camb_initial_power_law(const camb_initial_power_law_t *model, double k,
			   double *scalar, double *tensor)
{
  double p, t, x;

  if (!model || !scalar || !tensor || scalar == tensor || !isfinite(k) ||
      k <= 0. || !(model->scalar_pivot > 0.) ||
      !isfinite(model->scalar_pivot) || !(model->tensor_pivot > 0.) ||
      !isfinite(model->tensor_pivot) || !isfinite(model->curvature))
    return 1;
  p = scalar_power(model, k);
  switch (model->tensor_normalization) {
  case CAMB_TENSOR_INDEPENDENT_TILT:
    t = model->tensor_ratio * model->scalar_amplitude;
    break;
  case CAMB_TENSOR_RATIO_AT_PIVOT:
    t = model->tensor_ratio * scalar_power(model, model->tensor_pivot);
    break;
  case CAMB_TENSOR_AMPLITUDE:
    t = model->tensor_amplitude;
    break;
  default:
    return 1;
  }
  x = log(k) - log(model->tensor_pivot);
  t *= exp(x * (model->tensor_index + x * model->tensor_running / 2.));
  if (model->curvature < 0.) {
    double nu = k / sqrt(-model->curvature);
    double nu2 = nu * nu - 3.;

    if (nu2 < 0.)
      return 1;
    t *= tanh(.5 * pi * sqrt(nu2));
  }
  if (!isfinite(p) || p < 0. || !isfinite(t) || t < 0.)
    return 1;
  *scalar = p;
  *tensor = t;
  return 0;
}

struct camb_power_table_t {
  size_t count;
  int log_k, log_power;
  double tail_index, tail_log_rate, minimum_k;
  double data[]; /* k coordinate, power, spline second derivative */
};

int camb_natural_spline(const double *x, const double *y, size_t count,
			double *second)
{
  double *rhs = calloc(count, sizeof *rhs);
  int rc = 1;

  if (!rhs)
    return 1;
  for (size_t i = 1; i + 1 < count; ++i) {
    double left = x[i] - x[i - 1], right = x[i + 1] - x[i];
    double span = left + right, fraction = left / span;
    double inverse = 1. / (2. + fraction * second[i - 1]);
    double slope_change = (y[i + 1] - y[i]) / right - (y[i] - y[i - 1]) / left;

    second[i] = (fraction - 1.) * inverse;
    rhs[i] = (6. * slope_change / span - fraction * rhs[i - 1]) * inverse;
  }
  for (size_t i = count - 1; i > 0; --i) {
    second[i - 1] = second[i - 1] * second[i] + rhs[i - 1];
    if (!isfinite(second[i - 1]))
      goto out_free;
  }
  rc = 0;
out_free:
  free(rhs);
  return rc;
}

static camb_power_table_t *power_table_create(const double *k,
					      const double *power, size_t count,
					      int log_k, int log_power)
{
  camb_power_table_t *table;
  double *x, *y;

  if (!k || !power || count < 2 ||
      count > (SIZE_MAX - sizeof *table) / (3 * sizeof *x))
    return NULL;
  table = calloc(1, sizeof *table + 3 * count * sizeof *x);
  if (!table)
    return NULL;
  table->count = count;
  table->log_k = log_k;
  table->log_power = log_power;
  x = table->data;
  y = x + count;
  for (size_t i = 0; i < count; ++i) {
    if (!isfinite(k[i]) || k[i] <= 0. || !isfinite(power[i]) || power[i] < 0. ||
	(log_power && power[i] == 0.))
      goto out_free;
    x[i] = log_k ? log(k[i]) : k[i];
    y[i] = log_power ? log(power[i]) : power[i];
    if (i && !(x[i] > x[i - 1]))
      goto out_free;
  }
  if (camb_natural_spline(x, y, count, y + count))
    goto out_free;
  return table;
out_free:
  free(table);
  return NULL;
}

camb_power_table_t *camb_power_table_create(const double *k,
					    const double *power, size_t count,
					    int log_k)
{
  return power_table_create(k, power, count, log_k, 0);
}

camb_power_table_t *
camb_log_power_table_create(const double *k, const double *power, size_t count)
{
  return power_table_create(k, power, count, 1, 1);
}

camb_power_table_t *camb_hmcode_power_table_create(const double *k,
						   const double *power,
						   size_t count,
						   double scalar_index,
						   double minimum_k)
{
  if (!isfinite(scalar_index) || !isfinite(minimum_k) || minimum_k < 0. || !k ||
      count < 2 || minimum_k > k[0])
    return NULL;
  camb_power_table_t *table = camb_log_power_table_create(k, power, count);
  if (!table)
    return NULL;
  const double *x = table->data;
  const double *y = x + count;
  size_t end = count - 1;
  double slope = (y[end] - y[end - 1]) / (x[end] - x[end - 1]);

  /* P tends to k^(ns-4) log^2(k). Match value and slope at the band edge. */
  table->tail_index = scalar_index - 4.;
  table->tail_log_rate = fmax(0., .5 * (slope - table->tail_index));
  table->minimum_k = minimum_k;
  return table;
}

double camb_power_table_minimum_k(const camb_power_table_t *table)
{
  return table->minimum_k;
}

void camb_power_table_free(camb_power_table_t *table) { free(table); }

int camb_power_table_value(const camb_power_table_t *table, double k,
			   double *out)
{
  const double *x, *y, *second;
  size_t lo = 0, hi;
  double point, value;

  if (!table || !out || !isfinite(k) || k <= 0.)
    return 1;
  if (k < table->minimum_k) {
    *out = 0.;
    return 0;
  }
  hi = table->count - 1;
  x = table->data;
  y = x + table->count;
  second = y + table->count;
  point = table->log_k ? log(k) : k;
  if (point <= x[lo]) {
    value = y[lo];
    if (table->log_power)
      value += (point - x[lo]) * (y[1] - y[lo]) / (x[1] - x[lo]);
  } else if (point >= x[hi]) {
    value = y[hi];
    if (table->tail_log_rate > 0.) {
      double distance = point - x[hi];
      value += table->tail_index * distance +
	       2. * log1p(table->tail_log_rate * distance);
    } else if (table->log_power)
      value += (point - x[hi]) * (y[hi] - y[hi - 1]) / (x[hi] - x[hi - 1]);
  } else {
    value = camb_spline_value(x, y, second, table->count, point);
  }
  if (table->log_power)
    value = exp(value);
  if (!isfinite(value))
    return 1;
  *out = value;
  return 0;
}

double camb_spline_value(const double *x, const double *y, const double *second,
			 size_t count, double point)
{
  size_t lo = 0, hi = count - 1;
  while (hi - lo > 1) {
    size_t mid = lo + (hi - lo) / 2;

    if (x[mid] > point)
      hi = mid;
    else
      lo = mid;
  }
  double width = x[hi] - x[lo];
  double a = (x[hi] - point) / width, b = 1. - a;

  return a * y[lo] + b * y[hi] +
	 width * width / 6. *
	     ((a * a * a - a) * second[lo] + (b * b * b - b) * second[hi]);
}
