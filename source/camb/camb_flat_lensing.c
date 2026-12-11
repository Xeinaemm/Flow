/* CAMB lensing.f90, CorrFuncFlatSky, GetFlatSkyCgrads and GetBessels.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_lensing_internal.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <equations.h>
#include <stdlib.h>

/** Cylindrical Bessel orders used by scalar and gradient correlations. */
enum { j_zero, j_one, j_two, j_three, j_four, j_five, j_six, j_seven, j_eight, j_nine, order_count };
static const int scalar_orders[] = {j_zero, j_two, j_four, j_six};
static const int gradient_orders[] = {j_zero, j_one, j_two, j_three, j_four, j_five, j_seven, j_nine};

/** Cubic interpolation tables on the common x = ell theta grid. */
struct bessel_table {
  real_t step;
  const int* orders;
  size_t count;
  real_t* storage;
  real_t* value[order_count];
  real_t* second[order_count];
};

/** Raw primary spectra weighted by ell / (2 pi) and the deflection weight ell³ C_phi / (2 pi). */
struct flat_input {
  real_t tt, ee, te, deflection, half_ell_squared;
};

/** Read-only inputs and deterministic partial integrals for a flat-sky lensing calculation. */
struct flat_job {
  struct bessel_table bessel;
  const struct flat_input* input;
  int input_lmax, output_lmax;
  size_t points;
  real_t step;
  camb_lens_blocks_t blocks;
};

/** Fill one set of cylindrical Bessel values. Use upward recurrence only above the largest order.
 * @param table Destination of the requested orders.
 * @param index Knot index, starting at zero.
 * @param x Nonnegative cylindrical Bessel argument.
 */
static void bessel_knot(struct bessel_table* table, size_t index, real_t x) {
  int highest_order = table->orders[table->count - 1];
  if (x < highest_order) {
    for (size_t i = 0; i < table->count; ++i) {
      int n = table->orders[i];
      table->value[n][index] = real_jn(n, x);
    }
    return;
  }
  real_t previous = real_j0(x), current = real_j1(x);
  table->value[j_zero][index] = previous;
  if (table->value[j_one]) table->value[j_one][index] = current;
  for (int n = 1; n < highest_order; ++n) {
    real_t next = (2 * n / x) * current - previous;
    if (table->value[n + 1]) table->value[n + 1][index] = next;
    previous = current;
    current = next;
  }
}

/** Tabulate the requested cylindrical orders with natural endpoint conditions as in CAMB GetBessels.
 * @param table Zero-initialized table. The caller frees its storage even on failure.
 * @param maximum Largest product of angle and input multipole.
 * @param gradients Nonzero for gradient correlations, zero for ordinary spectra.
 * @return Zero on success, one on cancellation, allocation or spline failure.
 */
static int build_bessels(struct bessel_table* table, real_t maximum, int gradients) {
  enum { endpoint_knots = 3 };
  table->orders = gradients ? gradient_orders : scalar_orders;
  table->count =
      gradients ? sizeof gradient_orders / sizeof *gradient_orders : sizeof scalar_orders / sizeof *scalar_orders;
  size_t columns = 1 + 2 * table->count;
  table->step = CAMB_LENS_FLAT_BESSEL_STEP;
  size_t count = (size_t)real_round(maximum / table->step) + endpoint_knots;
  table->storage = malloc(columns * count * sizeof *table->storage);
  if (!table->storage) return 1;
  real_t* x = table->storage;
  for (size_t i = 0; i < table->count; ++i) {
    int n = table->orders[i];
    table->value[n] = x + (1 + i) * count;
    table->second[n] = x + (1 + table->count + i) * count;
  }
  for (size_t i = 0; i < count; ++i) {
    if (camb_cancelled()) return 1;
    x[i] = i * table->step;
    bessel_knot(table, i, x[i]);
  }
  for (size_t i = 0; i < table->count; ++i) {
    int n = table->orders[i];
    if (camb_cancelled() || camb_natural_spline(x, table->value[n], count, table->second[n])) return 1;
  }
  return 0;
}

/** Interpolate all requested orders at the same fractional grid coordinate.
 * @param table Completed uniform Bessel splines.
 * @param coordinate Product ell theta divided by the knot spacing.
 * @param row Output indexed by Bessel order. Only requested entries are set.
 */
static void bessel_values(const struct bessel_table* table, real_t coordinate, real_t row[order_count]) {
  size_t i = (size_t)coordinate;
  real_t fraction = coordinate - i;
  for (size_t k = 0; k < table->count; ++k) {
    int n = table->orders[k];
    const real_t* value = table->value[n] + i;
    const real_t* second = table->second[n] + i;
    row[n] = equation_spline_value(table->step, fraction, value[0], value[1], second[0], second[1]);
  }
}

/** Evaluate the flat-sky correlation changes and project them back onto the angular spectra.
 * The isotropic variance is exponentiated. The anisotropic correlation enters at first order.
 * @param job Validated flat-sky inputs and quadrature grid.
 * @param theta Separation in radians.
 * @param j Interpolated cylindrical Bessel values by input order.
 * @param variance Isotropic deflection variance.
 * @param quadrupole Anisotropic deflection correlation.
 * @param out Block accumulator indexed by output multipole.
 */
static void flat_angle(const struct flat_job* job, real_t theta, const real_t (*j)[order_count], real_t variance,
                       real_t quadrupole, angular_power_t* out) {
  real_t temperature = 0., plus = 0., minus = 0., cross = 0.;
  for (int ell = 2; ell <= job->input_lmax; ++ell) {
    const struct flat_input* p = job->input + ell;
    const real_t* b = j[ell];
    real_t damping = variance * p->half_ell_squared;
    real_t change = real_expm1(-damping);
    real_t anisotropy = quadrupole * p->half_ell_squared * (1. + change);
    real_t common = change * b[j_zero] + anisotropy * b[j_two];
    temperature += p->tt * common;
    plus += p->ee * common;
    minus += p->ee * (change * b[j_four] + .5 * anisotropy * (b[j_two] + b[j_six]));
    cross += p->te * (change * b[j_two] + .5 * anisotropy * (b[j_zero] + b[j_four]));
  }

  real_t weight = MATH_TWO_PI * theta * job->step;
  for (int ell = 2; ell <= job->output_lmax; ++ell) {
    real_t even = plus * j[ell][j_zero], odd = minus * j[ell][j_four];
    out[ell].tt += weight * temperature * j[ell][j_zero];
    out[ell].ee += .5 * weight * (even + odd);
    out[ell].bb += .5 * weight * (even - odd);
    out[ell].te += weight * cross * j[ell][j_two];
  }
}

/** Integrate the eight flat-sky gradient correlations from GetFlatSkyCgrads.
 * The common theta weight is applied in the inverse transform. Spin-one
 * derivatives couple to odd Bessel orders through J9 at second order.
 * @param job Validated scalar and deflection inputs.
 * @param theta Angular separation in radians.
 * @param j Cylindrical Bessel functions at ell times theta.
 * @param variance Isotropic deflection variance.
 * @param quadrupole Anisotropic deflection correlation.
 * @param out Gradient corrections in the current angular block.
 */
static void gradient_angle(const struct flat_job* job, real_t theta, const real_t (*j)[order_count], real_t variance,
                           real_t quadrupole, camb_gradient_power_t* out) {
  real_t temperature = 0., trace = 0., traceless = 0.;
  real_t polarization = 0., spin_five = 0., spin_three = 0., cross_three = 0., cross_one = 0.;
  for (int ell = 2; ell <= job->input_lmax; ++ell) {
    const struct flat_input* p = job->input + ell;
    const real_t* b = j[ell];
    real_t change = real_expm1(-variance * p->half_ell_squared);
    real_t anisotropy = quadrupole * p->half_ell_squared;
    real_t first = anisotropy * (1. + change) / 2.;
    real_t second = first * anisotropy / 4.;
    real_t x = ell * theta;
    real_t one = change * b[j_one] + first * (b[j_three] - b[j_one]);
    real_t three = change * b[j_three] + first * (b[j_one] + b[j_five]);
    real_t radial = -x * (one + second * (b[j_five] - b[j_three] + 2. * b[j_one]));
    temperature += p->tt * radial;
    trace += p->tt * (ell * ell) * (change * b[j_zero] + 2. * first * b[j_two]);
    traceless += p->tt * (ell * ell) * (change * b[j_two] + first * (b[j_zero] + b[j_four]));
    polarization += p->ee * radial;
    spin_five -=
        p->ee * x *
        (change * b[j_five] + first * (b[j_three] + b[j_seven]) + second * (b[j_one] + b[j_nine] + 2. * b[j_five]));
    spin_three += p->ee * x * (three + second * (-b[j_one] + b[j_seven] + 2. * b[j_three]));
    cross_three += p->te * x * three;
    cross_one -= p->te * x * one;
  }

  real_t weight = MATH_TWO_PI * theta * job->step;
  for (int ell = 2; ell <= job->output_lmax; ++ell) {
    const real_t* b = j[ell];
    real_t* row = out[ell].value;
    real_t derivative = weight / (ell * theta);
    real_t tensor = weight / (ell * ell);
    real_t plus = -polarization * b[j_one];
    real_t minus = (spin_three * b[j_three] - spin_five * b[j_five]) / 2.;
    row[CAMB_T_GRAD_T] -= derivative * temperature * b[j_one];
    row[CAMB_E_GRAD_E] += derivative * (plus + minus) / 2.;
    row[CAMB_B_GRAD_B] += derivative * (plus - minus) / 2.;
    row[CAMB_PP_PERP] += derivative * (spin_three * b[j_three] + spin_five * b[j_five]) / 2.;
    row[CAMB_T_GRAD_E] += derivative * (cross_three * b[j_three] - cross_one * b[j_one]) / 2.;
    row[CAMB_TP_PERP] -= derivative * (cross_three * b[j_three] + cross_one * b[j_one]) / 2.;
    row[CAMB_GRAD_T_SQUARED] += tensor * trace * b[j_zero];
    row[CAMB_GRAD_T_GRAD_T] += tensor * traceless * b[j_two];
  }
}

/** Integrate independent angular blocks using one radial workspace per worker.
 * @param context Borrowed flat-sky job.
 * @param first First assigned block index.
 * @param stride Spacing between this worker's blocks.
 * @return Zero on success, one on cancellation or allocation failure.
 */
static int flat_angles(const void* context, size_t first, size_t stride) {
  const struct flat_job* job = context;
  real_t(*j)[order_count] = malloc(((size_t)job->input_lmax + 1) * sizeof *j);
  if (!j) return 1;
  size_t interior = job->points - 1;
  for (size_t block = first; block < job->blocks.count; block = camb_stage_next(block, stride)) {
    size_t begin = 1 + interior * block / job->blocks.count;
    size_t end = 1 + interior * (block + 1) / job->blocks.count;
    size_t offset = block * (job->output_lmax + 1);
    for (size_t i = begin; i < end; ++i) {
      if (camb_cancelled()) {
        free(j);
        return 1;
      }
      real_t theta = i * job->step;
      real_t variance = 0., quadrupole = 0.;
      real_t coordinate = theta / job->bessel.step;
      for (int ell = 2; ell <= job->input_lmax; ++ell) {
        bessel_values(&job->bessel, ell * coordinate, j[ell]);
        variance += (1. - j[ell][j_zero]) * job->input[ell].deflection;
        quadrupole += j[ell][j_two] * job->input[ell].deflection;
      }
      if (job->blocks.gradients)
        gradient_angle(job, theta, j, variance, quadrupole, job->blocks.gradients + offset);
      else
        flat_angle(job, theta, j, variance, quadrupole, job->blocks.partial + offset);
    }
  }
  free(j);
  return 0;
}

/** Set up the common deflection weights, radial tables and angular quadrature.
 * @param unlensed Raw primary spectra.
 * @param phi_phi Dimensionless potential power.
 * @param input_lmax Last input multipole.
 * @param output_lmax Last requested output order.
 * @param options Angular settings and worker limit.
 * @param out Scalar corrections or NULL for gradient output.
 * @param gradients Gradient corrections or NULL for ordinary scalar spectra.
 * @return Zero on success, one on failure or cancellation.
 */
static int integrate_flat_sky(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                              camb_lensing_options_t options, angular_power_t* out, camb_gradient_power_t* gradients) {
  size_t intervals = (size_t)(CAMB_LENS_SAMPLES_PER_ELL * input_lmax);
  if (gradients || options.accurate_bb) intervals *= CAMB_LENS_FLAT_BB_REFINEMENT;
  struct flat_job job = {
      .input_lmax = input_lmax, .output_lmax = output_lmax, .step = MATH_PI / intervals, .points = intervals};
  if (!gradients && !options.accurate_bb) {
    /* CAMB divides the integer point count before applying the boost.
     * The short range retains the original angular step. */
    real_t accuracy = options.accuracy ? options.accuracy : 1.;
    real_t groups = real_floor(intervals / CAMB_LENS_RANGE_DIVISOR);
    real_t boosted = groups * equation_camb_grid_coordinate(real_fmin(CAMB_LENS_RANGE_DIVISOR, accuracy));
    job.points = (size_t)equation_camb_grid_coordinate(boosted);
  }
  if (job.points < 2 || job.points > ANGULAR_GRID_MAX_STEPS) return 1;

  struct flat_input* input = calloc((size_t)input_lmax + 1, sizeof *input);
  if (!input) return 1;
  job.input = input;
  int failed = 1;
  for (int ell = 2; ell <= input_lmax; ++ell) {
    real_t weight = ell / MATH_TWO_PI;
    real_t ell_squared = (real_t)ell * ell;
    input[ell] = (struct flat_input){weight * unlensed[ell].tt, weight * unlensed[ell].ee, weight * unlensed[ell].te,
                                     weight * ell_squared * phi_phi[ell], .5 * ell_squared};
  }
  if (input_lmax >= CAMB_LENS_SANITY_ELL && input[CAMB_LENS_SANITY_ELL].deflection > CAMB_LENS_SANITY_AMPLITUDE)
    goto done;
  if (build_bessels(&job.bessel, job.points * job.step * input_lmax, gradients != NULL)) goto done;
  failed = camb_sum_lens_blocks(&job.blocks, job.points - 1, output_lmax, options.workers, flat_angles, &job, out,
                                gradients);
done:
  free(job.bessel.storage);
  free(input);
  return failed;
}

int camb_flat_lensing_correction(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax,
                                 int output_lmax, camb_lensing_options_t options, angular_power_t* out) {
  return integrate_flat_sky(unlensed, phi_phi, input_lmax, output_lmax, options, out, NULL);
}

int camb_lens_gradients(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                        unsigned workers, camb_gradient_power_t* output) {
  if (!output || (const void*)output == (const void*)unlensed || (const void*)output == (const void*)phi_phi ||
      !camb_lens_inputs_valid(unlensed, phi_phi, input_lmax, output_lmax, workers))
    return 1;
  int deflected = 0;
  for (int ell = 2; ell <= input_lmax; ++ell)
    if (phi_phi[ell] > 0.) {
      deflected = 1;
      break;
    }
  if (deflected) {
    const camb_lensing_options_t options = {.method = CAMB_LENS_FLAT_SKY, .workers = workers};
    if (integrate_flat_sky(unlensed, phi_phi, input_lmax, output_lmax, options, NULL, output)) return 1;
  } else {
    for (int ell = 0; ell <= output_lmax; ++ell) output[ell] = (camb_gradient_power_t){0};
  }
  for (int ell = 2; ell <= output_lmax; ++ell) {
    real_t* row = output[ell].value;
    row[CAMB_T_GRAD_T] += unlensed[ell].tt;
    row[CAMB_E_GRAD_E] += unlensed[ell].ee;
    row[CAMB_T_GRAD_E] += unlensed[ell].te;
    row[CAMB_GRAD_T_SQUARED] += unlensed[ell].tt;
    row[CAMB_GRAD_T_GRAD_T] += unlensed[ell].tt;
    for (int channel = 0; channel < CAMB_GRADIENT_COUNT; ++channel)
      if (!real_isfinite(row[channel])) return 1;
  }
  return 0;
}
