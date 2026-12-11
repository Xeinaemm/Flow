/* Leading-order harmonic lensing from CAMB lensing.f90 (BadHarmonic).
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB.
 */
#include <camb/camb_lensing_internal.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <equations.h>
#include <numerics/numerics_wigner.h>
#include <stdlib.h>

/** Columns of the two successively interpolated spectra. */
enum harmonic_channel { temperature, electric, magnetic, cross, channels };

/** Read-only source spectra and angular knots with one output column per channel. */
struct harmonic_job {
  const angular_power_t* primary;
  const real_t* potential;
  const camb_sampling_t* grid;
  size_t lens_count, report_count;
  real_t variance;
  real_t* orders;
  real_t* samples;
};

/** Temporary series for one worker. The two Wigner sequences start at
 * different angular orders when the triangle includes l = 0 or l = 1. */
struct harmonic_workspace {
  real_t *scalar, *spin, *contribution, *second;
  size_t capacity;
};

/** Contract one pair of lens and output orders against the dense CMB
 * spectrum. Even parity preserves E, odd parity converts E to B. The
 * output multiplicity (2L+1) cancels the inverse factor in the final sum.
 * @param job Validated harmonic inputs and angular grid.
 * @param work Private series and contribution arrays.
 * @param output Output angular order L.
 * @param index Index of the lens order in the sampled grid.
 * @return Zero on success, one on failure to construct the Wigner series.
 */
static int couple_lens_order(const struct harmonic_job* job, struct harmonic_workspace* work, int output,
                             size_t index) {
  const int lens = job->grid->ell[index];
  const int with_spin = !job->grid->fast_polarization;
  const int triangle_min = abs(lens - output);
  const int first = triangle_min < 2 ? 2 : triangle_min;
  const int last = lens + output < job->grid->lmax ? lens + output : job->grid->lmax;
  if (numerics_wigner_3j(lens, output, 0, 0, work->scalar, work->capacity) ||
      (with_spin && numerics_wigner_3j(lens, output, 0, 2, work->spin, work->capacity)))
    return 1;
  real_t tt = 0., ee = 0., bb = 0., te = 0.;
  for (int l = first; l <= last; ++l) {
    const int odd = (output + lens + l) % 2;
    if (odd && !with_spin) continue;
    const angular_power_t* power = job->primary + l;
    real_t gradient = equation_lens_coupling(output, lens, l);
    real_t weight = (2 * l + 1) * gradient * gradient;
    real_t spin = with_spin ? work->spin[l - first] : 0.;
    if (odd) {
      bb += power->ee * weight * spin * spin;
    } else {
      real_t scalar = work->scalar[l - triangle_min];
      tt += power->tt * weight * scalar * scalar;
      if (with_spin) {
        ee += power->ee * weight * spin * spin;
        te += power->te * weight * scalar * spin;
      }
    }
  }
  real_t weight = job->potential[lens] * (2 * lens + 1) / MATH_FOUR_PI;
  real_t* row = work->contribution + index;
  row[temperature * job->lens_count] = tt * weight;
  row[electric * job->lens_count] = ee * weight;
  row[magnetic * job->lens_count] = bb * weight;
  row[cross * job->lens_count] = te * weight;
  return 0;
}

/** Sum the natural cubic interpolant at all integer lens multipoles.
 * Half-weight the outer endpoints once more so each integer occurs once.
 * @param x Integer lens knots as working-precision coordinates.
 * @param y Contributions at the lens knots.
 * @param second Workspace for the spline curvatures.
 * @param count Number of lens knots, at least two.
 * @param sum Destination for the complete discrete sum.
 * @return Zero on success, one on interpolation failure.
 */
static int sum_lens_orders(const real_t* x, const real_t* y, real_t* second, size_t count, real_t* sum) {
  if (camb_natural_spline(x, y, count, second)) return 1;
  real_t value = (y[0] + y[count - 1]) / 2.;
  for (size_t j = 1; j < count; ++j)
    value += equation_spline_unit_sum(x[j] - x[j - 1], y[j - 1], y[j], second[j - 1], second[j]);
  *sum = value;
  return 0;
}

/** Compute all channels at a sampled output multipole in CAMB's D_ell convention.
 * @param job Shared inputs and disjoint output columns.
 * @param work Per-worker arrays.
 * @param index Output knot index.
 * @return Zero on success, one on cancellation or numerical failure.
 */
static int harmonic_sample(const struct harmonic_job* job, struct harmonic_workspace* work, size_t index) {
  const int ell = job->grid->ell[index];
  for (size_t j = 0; j < job->lens_count; ++j)
    if (camb_cancelled() || couple_lens_order(job, work, ell, j)) return 1;

  real_t sum[channels] = {0};
  int active = job->grid->fast_polarization ? 1 : channels;
  for (int i = 0; i < active; ++i)
    if (sum_lens_orders(job->orders, work->contribution + i * job->lens_count, work->second, job->lens_count, sum + i))
      return 1;
  const angular_power_t* p = job->primary + ell;
  real_t* row = job->samples + index;
  real_t factor = equation_ell_factor(ell), scale = equation_cl_to_dl(ell);
  row[temperature * job->report_count] = scale * ((1. - factor * job->variance) * p->tt + sum[temperature]);
  if (job->grid->fast_polarization) {
    /* CAMB copies the bare C_ell into these D_ell columns in its
     * temperature-only branch. Preserve that convention for compatibility. */
    row[electric * job->report_count] = p->ee;
    row[magnetic * job->report_count] = 0.;
    row[cross * job->report_count] = p->te;
  } else {
    row[electric * job->report_count] = scale * ((1. - (factor - 4.) * job->variance) * p->ee + sum[electric]);
    row[magnetic * job->report_count] = scale * sum[magnetic];
    row[cross * job->report_count] = scale * ((1. - (factor - 2.) * job->variance) * p->te + sum[cross]);
  }
  return 0;
}

/** Convolve independent output knots from highest to lowest order.
 * @param context Borrowed harmonic job.
 * @param first First assigned descending index.
 * @param stride Index spacing between assignments.
 * @return Zero on success, one on failure or cancellation.
 */
static int harmonic_orders(const void* context, size_t first, size_t stride) {
  const struct harmonic_job* job = context;
  size_t capacity = (size_t)2 * job->grid->lmax + 1;
  size_t count = 2 * capacity + (channels + 1) * job->lens_count;
  real_t* storage = malloc(count * sizeof *storage);
  if (!storage) return 1;
  struct harmonic_workspace work = {.scalar = storage,
                                    .spin = storage + capacity,
                                    .capacity = capacity,
                                    .contribution = storage + 2 * capacity,
                                    .second = storage + count - job->lens_count};
  int failed = 0;
  for (size_t i = first; i < job->report_count; i = camb_stage_next(i, stride))
    if (harmonic_sample(job, &work, job->report_count - 1 - i)) {
      failed = 1;
      break;
    }
  free(storage);
  return failed;
}

/** Interpolate the complete sampled D_ell band before truncating to the
 * requested endpoint. This keeps shorter requests on the same spline.
 * @param job Completed harmonic samples.
 * @param last Last requested order, no higher than the last output knot.
 * @param out Raw lensed C_ell indexed from zero.
 * @return Zero on success, one on cancellation or interpolation failure.
 */
static int harmonic_output(const struct harmonic_job* job, int last, angular_power_t* out) {
  const size_t count = job->report_count;
  real_t* second = calloc(channels * count, sizeof *second);
  if (!second) return 1;
  int failed = 1;
  for (int i = 0; i < channels; ++i)
    if (count > 1 && camb_natural_spline(job->orders, job->samples + i * count, count, second + i * count)) goto done;
  out[0] = out[1] = (angular_power_t){0};
  for (int ell = 2; ell <= last; ++ell) {
    if (camb_cancelled()) goto done;
    real_t raw[channels];
    for (int i = 0; i < channels; ++i) {
      const real_t* sample = job->samples + i * count;
      real_t value = count == 1 ? sample[0] : camb_spline_value(job->orders, sample, second + i * count, count, ell);
      raw[i] = value * equation_dl_to_cl(ell);
      if (!real_isfinite(raw[i])) goto done;
    }
    out[ell] = (angular_power_t){raw[temperature], raw[electric], raw[magnetic], raw[cross]};
  }
  failed = 0;
done:
  free(second);
  return failed;
}

/** Use the penultimate lens knot for polarized spectra. In the reduced
 * calculation CAMB limits the potential band before the angular convolution.
 * @param grid Scalar angular grid ending at the primary spectrum limit.
 * @return Number of lens knots, or zero for invalid geometry or accuracy.
 */
static size_t harmonic_lens_count(const camb_sampling_t* grid) {
  size_t n = grid->ell_count - 1;
  if (grid->fast_polarization) {
    enum { minimum_limit = 600, fraction_numerator = 2, fraction_denominator = 5 };
    if (!(grid->geometry_scale > 0.) || !real_isfinite(grid->geometry_scale) ||
        !(grid->accuracy >= CAMB_MIN_BOOST && grid->accuracy <= CAMB_MAX_BOOST))
      return 0;
    int base = grid->lmax * fraction_numerator / fraction_denominator;
    if (base < minimum_limit) base = minimum_limit;
    real_t limit = real_round(base * grid->geometry_scale * grid->accuracy);
    while (n && grid->ell[n - 1] > limit) --n;
  }
  return n;
}

int camb_harmonic_lensing(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                          camb_lensing_options_t options, angular_power_t* out) {
  const real_t maximum_variance = REAL_C(1.e-5);
  camb_sampling_t owned = {0};
  const camb_sampling_t* grid = options.harmonic_grid;
  if (!grid) {
    camb_sampling_options_t settings = {.accuracy = options.accuracy ? options.accuracy : CAMB_MIN_BOOST,
                                        .lensing_method = CAMB_LENS_HARMONIC};
    if (camb_sampling_scalar_orders(input_lmax, 0., 1., settings, &owned)) return 1;
    grid = &owned;
  }
  int failed = 1;
  struct harmonic_job job = {.primary = unlensed, .potential = phi_phi, .grid = grid};
  if (grid->lmax != input_lmax || grid->lensing_method != CAMB_LENS_HARMONIC) goto done;
  int endpoint = camb_sampling_lensed_endpoint(grid);
  if (output_lmax > endpoint) goto done;
  job.lens_count = harmonic_lens_count(grid);
  if (job.lens_count < 2) goto done;
  while (job.report_count < grid->ell_count && grid->ell[job.report_count] <= endpoint) ++job.report_count;
  for (int l = 2; l <= input_lmax; ++l) job.variance += equation_ell_factor(l) * (2 * l + 1) * phi_phi[l];
  job.variance /= 2. * MATH_FOUR_PI;
  if (!(job.variance <= maximum_variance)) goto done;

  job.orders = malloc(grid->ell_count * sizeof *job.orders);
  job.samples = malloc(channels * job.report_count * sizeof *job.samples);
  if (!job.orders || !job.samples) goto done;
  for (size_t i = 0; i < grid->ell_count; ++i) job.orders[i] = grid->ell[i];
  if (!camb_parallel_named("Harmonic lensing", &job, options.workers, job.report_count, harmonic_orders))
    failed = harmonic_output(&job, output_lmax, out);
done:
  free(job.samples);
  free(job.orders);
  camb_sampling_release(&owned);
  return failed;
}
