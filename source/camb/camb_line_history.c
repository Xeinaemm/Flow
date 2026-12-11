/* Spin-temperature and brightness splines from CAMB recfast.f90 and
 * results.f90. Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 * See LICENSE-CAMB. */
#include <camb/camb_line_history.h>
#include <camb/camb_spline.h>
#include <camb/camb_window_sampling.h>
#include <constants.h>
#include <equations.h>
#include <stdint.h>
#include <stdlib.h>

/** Evaluate residual gas and the interpolated equilibrium spin temperature.
 * @param history Expansion and gas tables.
 * @param eta Conformal time in Mpc.
 * @param epoch Output physical line background.
 * @return Zero for a valid epoch, nonzero on invalid gas or spin temperature.
 */
static int sample_epoch(const cmb_history_t* history, real_t eta, camb_line_epoch_t* epoch) {
  camb_expansion_t point = camb_window_expansion(history, eta);
  real_t spin = camb_recfast_spin_at(history->recfast_opacity, point.a);
  if (!(spin > 0.) || camb_gas_at(history, point.a, point.conformal_hubble, &epoch->gas)) return 1;
  epoch->hubble = point.conformal_hubble;
  epoch->brightness_rate = 0.;
  return camb_21cm_gas_background(&epoch->gas, spin, &epoch->line);
}

/** Differentiate the mean brightness divided by a on CAMB's log-time mesh.
 * @param history Flat thermal history.
 * @param time Source times in Mpc.
 * @param count Number of source knots.
 * @param epochs Destination for the conformal derivative at each source knot.
 * @return Zero on success or nonzero on invalid support or spline failure.
 */
static int brightness_rate(const cmb_history_t* history, const real_t* time, size_t count, camb_line_epoch_t* epochs) {
  const camb_thermal_times_t* mesh = &history->times;
  const real_t today = history->background[history->count - 1].eta;
  const real_t start = cmb_history_age_at(history, CAMB_WINDOW_MINIMUM_SCALE);
  size_t n = mesh->count;
  enum { arrays = 4 };
  if (n < 4 || n > SIZE_MAX / (arrays * sizeof(real_t))) return 1;
  real_t* values = calloc(arrays * n, sizeof *values);
  if (!values) return 1;
  real_t *slopes = values + n, *second = slopes + n, *factors = second + n;
  int failed = 1;
  for (size_t i = 1; i < n; ++i) {
    real_t eta = i + 1 == n ? today : mesh->first * real_exp(i * mesh->log_step);
    if (eta <= start) continue;
    camb_line_epoch_t epoch;
    if (sample_epoch(history, eta, &epoch)) goto done;
    values[i] = epoch.line.brightness_millikelvin / epoch.gas.a;
  }
  if (camb_uniform_factors(factors, n) || camb_uniform_slopes(values, slopes, factors, n) ||
      camb_uniform_slopes(slopes, second, factors, n))
    goto done;
  for (size_t j = 0; j < count; ++j) {
    if (time[j] == today) continue;
    real_t position = real_log(time[j] / mesh->first) / mesh->log_step;
    if (!(position >= 0. && position < n - 1)) goto done;
    size_t i = (size_t)position;
    epochs[j].brightness_rate = equation_hermite(1., position - i, slopes[i], slopes[i + 1], second[i], second[i + 1]) /
                                (time[j] * mesh->log_step);
  }
  failed = 0;
done:
  free(values);
  return failed;
}

int camb_line_history(const cmb_history_t* history, const real_t* time, size_t count, int velocity,
                      camb_line_epoch_t* epochs) {
  if (!history || !history->background || history->count < 2 || !history->recfast_opacity || !time || !count ||
      !epochs || history->spatial_curvature != 0. || !(history->times.first > 0. && history->times.log_step > 0.))
    return 1;
  const real_t today = history->background[history->count - 1].eta;
  if (!(time[0] >= history->background[0].eta && time[count - 1] <= today)) return 1;
  for (size_t j = 0; j < count; ++j) {
    if ((j && !(time[j] > time[j - 1])) || sample_epoch(history, time[j], epochs + j)) return 1;
  }
  return velocity && brightness_rate(history, time, count, epochs);
}
