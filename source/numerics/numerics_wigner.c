/* Bidirectional Wigner 3j recurrence from CAMB MathUtils.GetThreeJs.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <constants.h>
#include <numerics/numerics_wigner.h>
#include <stdint.h>
#include <stdlib.h>

/** Fixed integer factors in the recurrence along the first angular order. */
struct wigner_series {
  int64_t sum, difference, m1, m_difference, offset;
};

/** Off-diagonal factor. Each integer triple fits in int64_t over the full
 * CMB band. Convert before the final product of six factors.
 * @param series Fixed angular orders and projections.
 * @param l Current first angular order.
 * @return Positive square root of the triangle and projection factors.
 */
static real_t wigner_factor(const struct wigner_series* series, int64_t l) {
  int64_t triangle = (l + series->sum + 1) * (l - series->difference) * (l + series->difference);
  int64_t projection = (l + series->m1) * (l - series->m1) * (series->sum + 1 - l);
  return real_sqrt((real_t)triangle * projection);
}

/** Diagonal factor shared by both directions.
 * @param series Fixed angular orders and projections.
 * @param l Upper of the three coupled orders.
 * @return Signed coefficient multiplying the central value.
 */
static real_t wigner_diagonal(const struct wigner_series* series, int64_t l) {
  return -(2 * l - 1) * (series->offset + l * (l - 1) * series->m_difference);
}

/** Keep the unnormalized sequence well below the overflow threshold
 * for sums of squares. A power of two preserves the significands.
 * @param values Initialized segment of the sequence.
 * @param count Number of entries in the segment.
 * @param latest Most recent unnormalized value.
 */
static void rescale(real_t* values, int count, real_t latest) {
  const real_t limit = REAL_C(0x1p512);
  if (real_fabs(latest) < limit) return;
  for (int i = 0; i < count; ++i) values[i] /= limit;
}

/** Recur from small l until the central coefficient stops decreasing.
 * @param series Fixed angular orders and projections.
 * @param first Lowest allowed order.
 * @param count Number of allowed orders.
 * @param values Storage for the sequence.
 * @return Index of the last value computed in the forward direction.
 */
static int wigner_forward(const struct wigner_series* series, int first, int count, real_t* values) {
  real_t previous = 0., previous_factor = 0.;
  values[0] = 1.;
  for (int i = 1; i < count; ++i) {
    int l = first + i;
    real_t factor = wigner_factor(series, l);
    /* At l = 1 the triangle forces l2 = l3 and m1 = 0. Cancel
     * the common (l-1) analytically before dividing. */
    real_t denominator = (l - 1) * factor;
    real_t central = l == 1 ? -series->m_difference / factor : wigner_diagonal(series, l) / denominator;
    values[i] = central * values[i - 1];
    if (i >= 2) values[i] -= l * previous_factor / denominator * values[i - 2];
    rescale(values, i + 1, values[i]);
    if (i >= 2 && real_fabs(central) >= previous) return i;
    previous = real_fabs(central);
    previous_factor = factor;
  }
  return count - 1;
}

/** Match a descending solution to the ascending one by least squares over
 * three consecutive orders. A single order can be an exact parity zero.
 * @param series Fixed angular orders and projections.
 * @param first Lowest allowed order.
 * @param count Number of allowed orders.
 * @param end Index of the last ascending value.
 * @param values Ascending values on entry and combined sequence on success.
 * @return Zero on success, one if the two scales cannot be matched.
 */
static int wigner_match(const struct wigner_series* series, int first, int count, int end, real_t* values) {
  enum { overlap = 3 };
  int start = end + 1 - overlap;
  real_t forward[overlap] = {values[start], values[start + 1], values[end]};
  real_t previous_factor = 0.;
  values[count - 1] = 1.;
  for (int i = count - 2; i >= start; --i) {
    int l = first + i + 2;
    real_t factor = wigner_factor(series, l - 1);
    real_t numerator = wigner_diagonal(series, l) * values[i + 1];
    if (i + 2 < count) numerator -= (l - 1) * previous_factor * values[i + 2];
    values[i] = numerator / (l * factor);
    rescale(values + i, count - i, values[i]);
    previous_factor = factor;
  }
  real_t product = 0., norm = 0.;
  for (int i = 0; i < overlap; ++i) {
    product += forward[i] * values[start + i];
    norm += forward[i] * forward[i];
  }
  if (!product || !norm) return 1;
  real_t ratio = product / norm;
  if (!ratio || !real_isfinite(ratio)) return 1;
  if (real_fabs(ratio) < 1.) {
    for (int i = 0; i < start; ++i) values[i] *= ratio;
  } else {
    for (int i = start; i < count; ++i) values[i] /= ratio;
  }
  return 0;
}

int numerics_wigner_3j(int l2, int l3, int m2, int m3, real_t* values, size_t capacity) {
  if (!values || l2 < 0 || l3 < 0 || l2 > ANGULAR_GRID_MAX_ELL || l3 > ANGULAR_GRID_MAX_ELL || m2 < -l2 || m2 > l2 ||
      m3 < -l3 || m3 > l3)
    return 1;
  int m1 = -m2 - m3;
  int first = abs(l2 - l3);
  if (first < abs(m1)) first = abs(m1);
  int count = l2 + l3 - first + 1;
  if (capacity < (size_t)count) return 1;

  struct wigner_series series = {.sum = l2 + l3,
                                 .difference = l2 - l3,
                                 .m1 = m1,
                                 .m_difference = m3 - m2,
                                 .offset = (int64_t)(l3 - l2) * (l3 + l2 + 1) * m1};
  int end = wigner_forward(&series, first, count, values);
  if (count >= 3 && wigner_match(&series, first, count, end, values)) return 1;
  real_t norm = 0.;
  for (int i = 0; i < count; ++i) norm += (2 * (first + i) + 1) * values[i] * values[i];
  if (!(norm > 0.) || !real_isfinite(norm)) return 1;
  real_t scale = 1. / real_sqrt(norm);
  int odd = abs(l2 + m2 - l3 + m3) % 2;
  if (odd != (values[count - 1] < 0.)) scale = -scale;
  for (int i = 0; i < count; ++i) values[i] *= scale;
  return 0;
}
