/* CAMB cmbmain.f90, SetForLimber and CalcLimberScalCls.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_parallel.h>
#include <camb/camb_spline.h>
#include <camb/camb_window_projection.h>
#include <equations.h>
#include <stdlib.h>

/** Shared splines for the time integral. Each worker owns complete multipoles. */
struct limber_job {
  camb_window_projection_t* projection;
  const camb_window_request_t* request;
  const camb_sampled_transfer_t *cmb, *second;
};

/** Source-grid position of k = (ell + 1/2) / chi at one time. */
struct limber_knot {
  size_t mode, time;
  real_t width, fraction;
};

/** Evaluate the dimensionless primordial power without resampling the direct k grid.
 * @param request Analytic power or the two original primordial splines.
 * @param k Physical wavenumber in inverse Mpc.
 * @param power Paired LQC and GR powers at k.
 * @return Zero for two positive, finite values or nonzero on failure.
 */
static int primordial_power(const camb_window_request_t* request, real_t k, real_t power[2]) {
  if (request->law) {
    real_t tensor;
    if (camb_initial_power_law(request->law, k, power, &tensor)) return 1;
    power[1] = power[0];
  } else if (camb_power_table_value(request->scalar, k, power) ||
             camb_power_table_value(request->gr_scalar, k, power + 1)) {
    return 1;
  }
  return !(power[0] > 0. && power[1] > 0.);
}

/** Spline the unscaled CMB lensing potential source along the source wavenumbers.
 * @param job Fitted CMB source tables.
 * @param knot Interpolation point on the source mesh.
 * @param gr Nonzero for the GR branch.
 * @return Potential kernel before angular normalization.
 */
static real_t potential_source(const struct limber_job* job, const struct limber_knot* knot, size_t gr) {
  size_t times = job->projection->sources->grid->time.count;
  size_t i = knot->mode * times + knot->time;
  const camb_sampled_transfer_t *v = job->cmb + i, *d = job->second + i;
  if (gr)
    return equation_spline_value(knot->width, knot->fraction, v->gr_phi, v[times].gr_phi, d->gr_phi, d[times].gr_phi);
  return equation_spline_value(knot->width, knot->fraction, v->phi, v[times].phi, d->phi, d[times].phi);
}

/** Interpolate a count, magnification or lensing kernel at the requested time.
 * @param projection Window source table and spline curvatures.
 * @param knot Interpolation point on the source mesh.
 * @param channel Raw source number including any branch offset.
 * @return Source per conformal Mpc.
 */
static real_t window_source(const camb_window_projection_t* projection, const struct limber_knot* knot,
                            size_t channel) {
  const camb_window_sources_t* table = projection->sources;
  size_t t = knot->time - table->grid->windows->first_time;
  size_t i = (knot->mode * table->times + t) * table->channels + channel;
  size_t next = i + table->times * table->channels;
  return equation_spline_value(knot->width, knot->fraction, table->values[i], table->values[next],
                               projection->second[i], projection->second[next]);
}

/** Evaluate one active field inside its time support.
 * @param job Paired CMB and redshift source splines.
 * @param knot Time and radial wavenumber.
 * @param gr Nonzero for the GR branch.
 * @param field Field index starting at the CMB deflection.
 * @param laplacian Magnitude of the angular Laplacian.
 * @return Unscaled potential, counts or convergence kernel, zero outside the selection.
 */
static real_t field_source(const struct limber_job* job, const struct limber_knot* knot, size_t gr, size_t field,
                           real_t laplacian) {
  const camb_window_sources_t* table = job->projection->sources;
  const camb_window_grid_t* windows = table->grid->windows;
  if (field == CAMB_FIELD_P) return knot->time < windows->phi_start ? 0. : potential_source(job, knot, gr);
  size_t w = field - CAMB_FIRST_WINDOW;
  const camb_window_support_t* support = windows->support + w;
  if (knot->time < support->first_time || knot->time > support->last_time) return 0.;
  size_t offset = gr && table->channels != windows->sources ? windows->sources : 0;
  real_t value = window_source(job->projection, knot, offset + w);
  real_t mag = support->magnification ? window_source(job->projection, knot, offset + support->magnification) : 0.;
  return camb_window_field(support, value, mag, laplacian);
}

/** Locate a pair in the row-major upper triangle.
 * @param fields Total fields, including T, E and P.
 * @param a First field.
 * @param b Second field, at least a.
 * @return Zero-based pair index.
 */
static size_t pair_index(size_t fields, size_t a, size_t b) { return a * (2 * fields - a + 1) / 2 + b - a; }

/** Integrate only pairs whose two fields use Limber. Mixed pairs retain their
 * explicit Bessel integrals, including every cross with T and E.
 * @param job Paired sources and sampled covariance output.
 * @param order Sampled multipole index.
 * @return Zero on success, nonzero on cancellation or invalid power.
 */
static int integrate_order(const struct limber_job* job, size_t order) {
  const camb_window_projection_t* projection = job->projection;
  const camb_sampling_t* grid = projection->sources->grid;
  const camb_window_grid_t* windows = grid->windows;
  const camb_axis_t* time = &grid->time;
  const real_t* q = grid->source_k.points;
  int ell = grid->ell[order];
  size_t active[1 + CAMB_MAX_WINDOWS], count = 0;
  for (size_t a = CAMB_FIELD_P; a < projection->fields; ++a)
    if (camb_window_limber_field(grid, a, ell)) active[count++] = a;
  if (!count) return 0;

  real_t laplacian = equation_ell_factor(ell);
  real_t today = time->points[time->count - 1], qmax = grid->maximum_phase / today;
  size_t start = windows->first_time;
  if (active[0] == CAMB_FIELD_P && windows->phi_start < start) start = windows->phi_start;
  for (size_t t = start; t + 1 < time->count; ++t) {
    if (camb_cancelled()) return 1;
    real_t chi = today - time->points[t], k = (ell + REAL_C(.5)) / chi;
    if (k > qmax) break;
    if (k < q[0] || k > q[grid->source_k.count - 1]) return 1;
    size_t i = camb_spline_interval(q, grid->source_k.count, k);
    real_t width = q[i + 1] - q[i];
    struct limber_knot knot = {.mode = i, .time = t, .width = width, .fraction = (k - q[i]) / width};
    real_t power[2];
    if (primordial_power(job->request, k, power)) return 1;
    real_t measure = time->widths[t] * equation_dimensional_power_factor(k) / (chi * chi);
    for (size_t gr = 0; gr <= 1; ++gr) {
      real_t field[1 + CAMB_MAX_WINDOWS];
      for (size_t a = 0; a < count; ++a) field[a] = field_source(job, &knot, gr, active[a], laplacian);
      real_t* sum = projection->covariance + gr * projection->pairs * grid->ell_count + order;
      for (size_t a = 0; a < count; ++a) {
        real_t scaled = measure * power[gr] * field[a];
        for (size_t b = a; b < count; ++b) {
          size_t p = pair_index(projection->fields, active[a], active[b]);
          sum[p * grid->ell_count] += scaled * field[b];
        }
      }
    }
  }

  /* Keep the unscaled potential for remapping, including when Alens is zero.
   * The covariance instead contains the deflection angle and is in D_ell. */
  real_t deflection = real_sqrt(laplacian * projection->amplitude);
  real_t norm = equation_cl_to_dl(ell);
  for (size_t gr = 0; gr <= 1; ++gr) {
    real_t* sum = projection->covariance + gr * projection->pairs * grid->ell_count + order;
    for (size_t a = 0; a < count; ++a) {
      for (size_t b = a; b < count; ++b) {
        size_t p = pair_index(projection->fields, active[a], active[b]);
        real_t* value = sum + p * grid->ell_count;
        if (active[b] == CAMB_FIELD_P) {
          projection->limber_phi[gr * grid->ell_count + order] = *value;
          *value *= laplacian * projection->amplitude;
        } else if (active[a] == CAMB_FIELD_P) {
          *value *= deflection;
        }
        *value *= norm;
        if (!real_isfinite(*value)) return 1;
      }
    }
  }
  return 0;
}

/** Assign a complete time integral to one worker for reproducible summation.
 * @param context Borrowed Limber job.
 * @param first First sampled multipole index for this worker.
 * @param stride Step through the sampled multipoles.
 * @return Zero on success and nonzero on failure.
 */
static int integrate_orders(const void* context, size_t first, size_t stride) {
  const struct limber_job* job = context;
  size_t count = job->projection->sources->grid->ell_count;
  for (size_t i = first; i < count; i = camb_stage_next(i, stride))
    if (camb_cancelled() || integrate_order(job, i)) return 1;
  return 0;
}

int camb_window_limber_spectra(camb_window_projection_t* projection, const camb_window_request_t* request,
                               const camb_sampled_transfer_t* cmb, const camb_sampled_transfer_t* second,
                               unsigned workers) {
  if (!projection || !projection->sources || !projection->second || !projection->covariance || projection->limber_phi ||
      !request || request->sources != projection->sources || !cmb || !second ||
      (!request->law && (!request->scalar || !request->gr_scalar)))
    return 1;
  const camb_sampling_t* grid = projection->sources->grid;
  if (!grid || !camb_window_layout_valid(grid->windows) || !grid->windows->limber || grid->time.count < 2 ||
      grid->windows->phi_start >= grid->time.count - 1)
    return 1;
  for (size_t i = 0; i < grid->windows->count; ++i) {
    const camb_window_support_t* support = grid->windows->support + i;
    if (support->first_time < grid->windows->first_time || support->last_time >= grid->time.count - 1 ||
        support->first_time > support->last_time)
      return 1;
  }
  projection->limber_phi = calloc(2 * grid->ell_count, sizeof *projection->limber_phi);
  if (!projection->limber_phi) return 1;
  struct limber_job job = {.projection = projection, .request = request, .cmb = cmb, .second = second};
  return camb_parallel_named("Window Limber spectra", &job, workers, grid->ell_count, integrate_orders);
}
