/* Port of CAMB InitialPower.f90 and its natural cubic interpolation.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_initial_power.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>

/** Evaluate the running scalar power-law spectrum at wavenumber k.
 * @param model Initial power-law parameters.
 * @param k Positive wavenumber in Mpc^-1.
 * @return Dimensionless scalar primordial power. */
static real_t scalar_power(const camb_initial_power_law_t* model, real_t k) {
  real_t x = real_log(k) - real_log(model->scalar_pivot);

  return model->scalar_amplitude *
         real_exp(
             x * (model->scalar_index - 1. + x * (model->scalar_running / 2. + x * model->scalar_second_running / 6.)));
}

int camb_initial_power_law(const camb_initial_power_law_t* model, real_t k, real_t* scalar, real_t* tensor) {
  real_t p, t, x;

  if (!model || !scalar || !tensor || scalar == tensor || !real_isfinite(k) || k <= 0. || !(model->scalar_pivot > 0.) ||
      !real_isfinite(model->scalar_pivot) || !(model->tensor_pivot > 0.) || !real_isfinite(model->tensor_pivot) ||
      !real_isfinite(model->curvature))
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
  x = real_log(k) - real_log(model->tensor_pivot);
  t *= real_exp(x * (model->tensor_index + x * model->tensor_running / 2.));
  if (model->curvature < 0.) {
    real_t nu = k / real_sqrt(-model->curvature);
    real_t nu2 = nu * nu - 3.;

    if (nu2 < 0.) return 1;
    t *= real_tanh(MATH_HALF_PI * real_sqrt(nu2));
  }
  if (!real_isfinite(p) || p < 0. || !real_isfinite(t) || t < 0.) return 1;
  *scalar = p;
  *tensor = t;
  return 0;
}

/** Tabulated power spectrum interpolated by natural cubic spline or uniform log-linear rule. */
struct camb_power_table_t {
  size_t count;
  int log_k, log_power;
  real_t tail_index, tail_log_rate, minimum_k;
  real_t log_k_step; /**< Nonzero for a uniform, piecewise linear log table. */
  real_t data[];     /**< k coordinate, power, spline second derivative. */
};

/** Allocate and build a natural cubic spline power table.
 * @param k Strictly increasing positive wavenumbers.
 * @param power Finite nonnegative (positive if log_power is nonzero) values.
 * @param count Number of samples, at least two.
 * @param log_k Nonzero to tabulate against log(k).
 * @param log_power Nonzero to tabulate log(power).
 * @return Owned table, or NULL on invalid input, overflow, or allocation failure. */
static camb_power_table_t* power_table_create(const real_t* k, const real_t* power, size_t count, int log_k,
                                              int log_power) {
  camb_power_table_t* table;
  real_t *x, *y;

  if (!k || !power || count < 2 || count > (SIZE_MAX - sizeof *table) / (3 * sizeof *x)) return NULL;
  table = calloc(1, sizeof *table + 3 * count * sizeof *x);
  if (!table) return NULL;
  table->count = count;
  table->log_k = log_k;
  table->log_power = log_power;
  x = table->data;
  y = x + count;
  for (size_t i = 0; i < count; ++i) {
    if (!real_isfinite(k[i]) || k[i] <= 0. || !real_isfinite(power[i]) || power[i] < 0. ||
        (log_power && power[i] == 0.))
      goto out_free;
    x[i] = log_k ? real_log(k[i]) : k[i];
    y[i] = log_power ? real_log(power[i]) : power[i];
    if (i && !(x[i] > x[i - 1])) goto out_free;
  }
  if (camb_natural_spline(x, y, count, y + count)) goto out_free;
  return table;
out_free:
  free(table);
  return NULL;
}

camb_power_table_t* camb_power_table_create(const real_t* k, const real_t* power, size_t count, int log_k) {
  return power_table_create(k, power, count, log_k, 0);
}

camb_power_table_t* camb_log_power_table_create(const real_t* k, const real_t* power, size_t count) {
  return power_table_create(k, power, count, 1, 1);
}

camb_power_table_t* camb_hmcode_power_table_create(const real_t* k, const real_t* power, size_t count,
                                                   real_t scalar_index, real_t minimum_k) {
  if (!real_isfinite(scalar_index) || !real_isfinite(minimum_k) || minimum_k < 0. || !k || count < 2 ||
      minimum_k > k[0])
    return NULL;
  camb_power_table_t* table = camb_log_power_table_create(k, power, count);
  if (!table) return NULL;
  const real_t* x = table->data;
  const real_t* y = x + count;
  size_t end = count - 1;
  real_t slope = (y[end] - y[end - 1]) / (x[end] - x[end - 1]);

  /* P tends to k^(ns-4) log^2(k). Match value and slope at the band edge. */
  table->tail_index = scalar_index - 4.;
  table->tail_log_rate = real_fmax(0., .5 * (slope - table->tail_index));
  table->minimum_k = minimum_k;
  return table;
}

camb_power_table_t* camb_log_linear_power_table_create(real_t log_k_min, real_t log_k_step, const real_t* power,
                                                       size_t count, real_t minimum_k) {
  camb_power_table_t* table;
  if (!real_isfinite(log_k_min) || !(log_k_step > 0.) || !real_isfinite(log_k_step) || !power || count < 2 ||
      !real_isfinite(minimum_k) || minimum_k < 0. || count > (SIZE_MAX - sizeof *table) / sizeof *power - 1)
    return NULL;
  table = calloc(1, sizeof *table + (count + 1) * sizeof *power);
  if (!table) return NULL;
  table->count = count;
  table->minimum_k = minimum_k;
  table->log_k_step = log_k_step;
  table->data[0] = log_k_min;
  for (size_t i = 0; i < count; ++i) {
    if (!(power[i] > 0.) || !real_isfinite(power[i])) {
      free(table);
      return NULL;
    }
    table->data[i + 1] = real_log(power[i]);
  }
  return table;
}

real_t camb_power_table_minimum_k(const camb_power_table_t* table) { return table->minimum_k; }

void camb_power_table_free(camb_power_table_t* table) { free(table); }

int camb_power_table_value(const camb_power_table_t* table, real_t k, real_t* out) {
  const real_t *x, *y, *second;
  size_t lo = 0, hi;
  real_t point, value;

  if (!table || !out || !real_isfinite(k) || k <= 0.) return 1;
  if (k < table->minimum_k) {
    *out = 0.;
    return 0;
  }
  hi = table->count - 1;
  if (table->log_k_step > 0.) {
    const real_t* log_power = table->data + 1;
    real_t index = (real_log(k) - table->data[0]) / table->log_k_step;

    /* Extrapolate with the two end nodes without clamping the fraction. */
    lo = index <= 0. ? 0 : index >= hi ? hi - 1 : (size_t)index;
    value = real_exp(log_power[lo] + (index - lo) * (log_power[lo + 1] - log_power[lo]));
    if (!real_isfinite(value)) return 1;
    *out = value;
    return 0;
  }
  x = table->data;
  y = x + table->count;
  second = y + table->count;
  point = table->log_k ? real_log(k) : k;
  if (point <= x[lo]) {
    value = y[lo];
    if (table->log_power) value += (point - x[lo]) * (y[1] - y[lo]) / (x[1] - x[lo]);
  } else if (point >= x[hi]) {
    value = y[hi];
    if (table->tail_log_rate > 0.) {
      real_t distance = point - x[hi];
      value += table->tail_index * distance + 2. * real_log1p(table->tail_log_rate * distance);
    } else if (table->log_power)
      value += (point - x[hi]) * (y[hi] - y[hi - 1]) / (x[hi] - x[hi - 1]);
  } else {
    value = camb_spline_value(x, y, second, table->count, point);
  }
  if (table->log_power) value = real_exp(value);
  if (!real_isfinite(value)) return 1;
  *out = value;
  return 0;
}
