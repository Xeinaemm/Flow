/* Infinitesimally narrow 21 cm spectra from CAMB results.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_bessel.h>
#include <camb/camb_integrator.h>
#include <camb/camb_line_power.h>
#include <camb/camb_parallel.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <equations.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>

/** Splines of the two log auto powers on a shared log-k grid. The log of
 * CAMB's absolute cross power is their mean, also after cubic interpolation. */
typedef struct {
  size_t count;
  real_t *log_k, *density, *velocity, *density_second, *velocity_second;
  real_t minimum, maximum;
  int has_density, has_velocity;
} line_power_t;

/** One immutable angular integration, in k near the turning point or
 * in k or log k in the phase-averaged tail. */
typedef struct {
  const line_power_t* power;
  int ell, average, logarithmic;
  real_t distance;
} radial_integral_t;

/** Compute the power in the combination j M - j'' V, using the
 * absolute density-velocity cross power in CAMB's convention.
 * The tail uses the analytic phase averages. In particular <j j''> is
 * negative, so the cross term remains positive there.
 * @param context One radial integral with its current integration variable.
 * @param coordinate Physical k in inverse Mpc, or log k on a logarithmic tail.
 * @return Integrand including the d(log k) Jacobian, or NaN on cancellation.
 */
static real_t radial_power(const void* context, real_t coordinate) {
  const radial_integral_t* integral = context;
  const line_power_t* p = integral->power;
  if (camb_cancelled()) return NAN;
  real_t k = integral->logarithmic ? real_exp(coordinate) : coordinate;
  real_t log_k = integral->logarithmic ? coordinate : real_log(k);
  size_t i = camb_spline_interval(p->log_k, p->count, log_k);
  real_t width = p->log_k[i + 1] - p->log_k[i];
  spline_weights_t weights = equation_spline_weights(width, (p->log_k[i + 1] - log_k) / width, 1.);
  real_t density = equation_apply_spline(&weights, p->density + i, p->density_second + i);
  real_t velocity = equation_apply_spline(&weights, p->velocity + i, p->velocity_second + i);
  /* Preserve exactly absent sources. The log floor only regularizes existing spectra. */
  real_t cross = p->has_density && p->has_velocity
                     ? real_exp(real_fmax(CAMB_21CM_SHARP_LOG_FLOOR, .5 * (density + velocity)))
                     : 0.;
  density = p->has_density ? real_exp(real_fmax(CAMB_21CM_SHARP_LOG_FLOOR, density)) : 0.;
  velocity = p->has_velocity ? real_exp(real_fmax(CAMB_21CM_SHARP_LOG_FLOOR, velocity)) : 0.;

  int ell = integral->ell;
  real_t x = k * integral->distance;
  real_t value;
  if (integral->average) {
    real_t ratio = (ell + .5) / x;
    real_t phase = 1. - ratio * ratio;
    value = (density + phase * (2. * cross + phase * velocity)) / (2. * x * x * real_sqrt(phase));
  } else {
    real_t j = camb_bessel_j(ell, x);
    real_t next = equation_bessel_step(ell, x, j, camb_bessel_j(ell - 1, x));
    real_t first, second;
    equation_bessel_derivatives(ell, x, j, next, &first, &second);
    value = j * j * density + second * second * velocity - 2. * j * second * cross;
  }
  return integral->logarithmic ? value : value / k;
}

/** Resolve the Bessel turning point before integrating the averaged high-k tail.
 * @param power Splined linear 21 cm powers.
 * @param shell Common geometry and accuracy settings.
 * @param mode Order and central k selected from the transfer grid.
 * @param tolerance Relative Romberg tolerance at this accuracy.
 * @return Dimensionless D_ell or mK squared, or NaN on cancellation or invalid quadrature.
 */
static real_t project(const line_power_t* power, const camb_line_shell_t* shell, const camb_line_multipole_t* mode,
                      real_t tolerance) {
  real_t distance = shell->distance_mpc, boost = shell->accuracy;
  int ell = mode->ell;
  real_t k = mode->k;
  radial_integral_t integral = {.power = power, .ell = ell, .distance = distance};
  real_t lo = real_fmax(power->minimum, k * (1. - CAMB_21CM_SHARP_START_MPC * boost / distance));
  real_t width = real_fmax(CAMB_21CM_SHARP_END_MPC / distance, real_pow(ell, -CAMB_21CM_SHARP_TURNING_EXPONENT));
  real_t turn = real_fmax((ell + CAMB_21CM_SHARP_TURNING_MARGIN) / distance, k * boost * (1. + width));
  real_t hi = real_fmin(power->maximum, turn);
  real_t value = camb_romberg(radial_power, &integral, lo, hi, tolerance, CAMB_ROMBERG_MAX, 0);
  if (hi < power->maximum) {
    integral.average = 1;
    lo = hi;
    if (ell > CAMB_21CM_SHARP_SHORT_TAIL_ELL) {
      hi = k * CAMB_21CM_SHARP_SHORT_EXTENT;
      integral.logarithmic = 1;
    } else if (ell > CAMB_21CM_SHARP_LINEAR_TAIL_ELL) {
      hi = k * CAMB_21CM_SHARP_LINEAR_EXTENT * boost;
    } else {
      hi = real_fmax(CAMB_21CM_SHARP_TAIL_PIVOT_MPC_INV, k) * CAMB_21CM_SHARP_LOG_EXTENT * boost;
      integral.logarithmic = 1;
    }
    hi = real_fmin(hi, power->maximum);
    if (hi > lo) {
      if (integral.logarithmic) {
        lo = real_log(lo);
        hi = real_log(hi);
      }
      value += camb_romberg(radial_power, &integral, lo, hi, tolerance, CAMB_ROMBERG_MAX, 0);
    }
  }
  real_t transmission = shell->transmission;
  return 2. * equation_ell_factor(ell) * transmission * transmission * value / CAMB_21CM_SHARP_POWER_SCALE;
}

/** Shared read-only input for a parallel pass over the selected multipoles. */
typedef struct {
  const camb_line_shell_t* shell;
  const line_power_t* power;
  camb_line_multipole_t* modes;
  size_t count;
  real_t tolerance;
  int gr;
} line_job_t;

/** Project a strided subset of independent sharp-band orders.
 * @param context Shared table and disjoint output slots.
 * @param first First assigned output row.
 * @param stride Number of partitions.
 * @return Zero for finite results, nonzero on cancellation or invalid projection.
 */
static int project_modes(const void* context, size_t first, size_t stride) {
  const line_job_t* job = context;
  for (size_t i = first; i < job->count; i = camb_stage_next(i, stride)) {
    if (camb_cancelled()) return 1;
    camb_line_multipole_t* mode = job->modes + i;
    real_t result = project(job->power, job->shell, mode, job->tolerance);
    if (!real_isfinite(result)) return 1;
    if (job->gr)
      mode->gr = result;
    else
      mode->lqc = result;
  }
  return 0;
}

/** Fit one primordial spectrum. The finite floor at an exact zero keeps
 * adjacent natural-spline intervals well defined.
 * @param power Reusable spline storage and log-k axis.
 * @param row Monopole and velocity transfers before division by k squared.
 * @param initial Primordial spectra on the same axis.
 * @param gr Select GR instead of LQC.
 * @return Zero for finite natural splines, nonzero for invalid power.
 */
static int fit_power(line_power_t* power, const camb_matter_transfer_t* row, const transfer_power_t* initial, int gr) {
  power->has_density = power->has_velocity = 0;
  for (size_t i = 0; i < power->count; ++i) {
    real_t factor = (gr ? initial[i].gr_scalar : initial[i].scalar) * CAMB_21CM_SHARP_POWER_SCALE;
    real_t m = row[i].line.monopole, v = row[i].line.velocity_gradient;
    power->has_density |= m && factor;
    power->has_velocity |= v && factor;
    power->density[i] = m && factor ? real_log(m * m * factor) : CAMB_21CM_SHARP_LOG_FLOOR;
    power->velocity[i] = v && factor ? real_log(v * v * factor) : CAMB_21CM_SHARP_LOG_FLOOR;
  }
  return camb_natural_spline(power->log_k, power->density, power->count, power->density_second) ||
         camb_natural_spline(power->log_k, power->velocity, power->count, power->velocity_second);
}

int camb_line_spectra(const camb_line_shell_t* shell, const camb_axis_t* k, const camb_matter_transfer_t* row,
                      const transfer_power_t* initial, camb_line_multipole_t* out, size_t* count) {
  if (!count) return 1;
  *count = 0;
  enum { spline_columns = 5, first_ell = 2 };
  if (!shell || !k || !k->points || !row || !initial || !out || k->count < 2 ||
      k->count > SIZE_MAX / spline_columns / sizeof(real_t) || !(shell->distance_mpc >= 0.) ||
      !real_isfinite(shell->distance_mpc) || !(shell->transmission >= 0. && shell->transmission <= 1.) ||
      !(shell->accuracy >= CAMB_MIN_BOOST && shell->accuracy <= CAMB_MAX_BOOST))
    return 1;
  size_t n = k->count, used = 0;
  int identical = 1;
  for (size_t i = 0; i < n; ++i) {
    real_t point = k->points[i];
    if (!(point > 0.) || !real_isfinite(point) || (i && point <= k->points[i - 1]) || !row[i].has_21cm) return 1;
    if (!(initial[i].scalar >= 0.) || !(initial[i].gr_scalar >= 0.) || !real_isfinite(initial[i].scalar) ||
        !real_isfinite(initial[i].gr_scalar) || !real_isfinite(row[i].line.monopole) ||
        !real_isfinite(row[i].line.velocity_gradient))
      return 1;
    if (initial[i].scalar != initial[i].gr_scalar) identical = 0;
    if (i + 1 == n) break;
    real_t ell = real_round(point * shell->distance_mpc);
    if (ell > INT_MAX) return 1;
    if (ell < first_ell || (used && out[used - 1].ell == (int)ell)) continue;
    out[used++] = (camb_line_multipole_t){.ell = (int)ell, .k = point};
  }
  if (camb_cancelled()) return 1;
  if (!used || !shell->transmission) {
    *count = used;
    return 0;
  }
  real_t* work = malloc(spline_columns * n * sizeof *work);
  if (!work) return 1;
  line_power_t power = {.count = n,
                        .log_k = work,
                        .density = work + n,
                        .velocity = work + 2 * n,
                        .density_second = work + 3 * n,
                        .velocity_second = work + 4 * n,
                        .minimum = k->points[0],
                        .maximum = k->points[n - 1]};
  for (size_t i = 0; i < n; ++i) power.log_k[i] = real_log(k->points[i]);
  line_job_t job = {.shell = shell,
                    .power = &power,
                    .modes = out,
                    .count = used,
                    .tolerance = CAMB_21CM_SHARP_TOLERANCE * real_exp(1. - shell->accuracy)};
  int failed = 0;
  int solutions = identical ? 1 : 2;
  for (int gr = 0; gr < solutions; ++gr) {
    job.gr = gr;
    failed = fit_power(&power, row, initial, gr);
    if (failed) break;
    if (!power.has_density && !power.has_velocity) continue;
    failed = camb_parallel_named("21cm sharp bands", &job, shell->workers, used, project_modes);
    if (failed) break;
  }
  free(work);
  if (failed) return 1;
  if (identical)
    for (size_t i = 0; i < used; ++i) out[i].gr = out[i].lqc;
  *count = used;
  return 0;
}
