/* Scalar redshift-window auto and cross spectra, CAMB.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_parallel.h>
#include <camb/camb_spline.h>
#include <camb/camb_window_projection.h>
#include <equations.h>
#include <stdint.h>
#include <stdlib.h>

void camb_window_projection_release(camb_window_projection_t* projection) {
  if (!projection) return;
  free(projection->second);
  free(projection->transfer);
  free(projection->covariance);
  free(projection->limber_phi);
  *projection = (camb_window_projection_t){0};
}

int camb_window_projection_init(camb_window_projection_t* projection, const camb_window_sources_t* sources,
                                size_t orders, real_t amplitude) {
  if (!projection || projection->sources || !sources || !sources->values || !sources->grid || !orders ||
      !(amplitude >= 0.) || !real_isfinite(amplitude))
    return 1;
  const camb_sampling_t* grid = sources->grid;
  const camb_window_grid_t* windows = grid->windows;
  if (!camb_window_layout_valid(windows) ||
      (sources->channels != windows->sources && sources->channels != 2 * windows->sources) || !sources->times ||
      windows->first_time >= grid->time.count || sources->times != grid->time.count - windows->first_time ||
      orders > grid->ell_count || !grid->integration_k.count || !grid->source_k.count ||
      grid->spatial_curvature != 0. || !camb_sampling_has_lensing(grid))
    return 1;
  size_t fields = CAMB_FIRST_WINDOW + windows->count, pairs = fields * (fields + 1) / 2;
  size_t limit = SIZE_MAX / sizeof(real_t);
  if (grid->ell_count > limit / 2 / pairs || grid->integration_k.count > limit / orders / sources->channels ||
      grid->source_k.count > limit / sources->times / sources->channels)
    return 1;
  *projection = (camb_window_projection_t){
      .sources = sources, .fields = fields, .pairs = pairs, .block_capacity = orders, .amplitude = amplitude};
  projection->second = malloc(grid->source_k.count * sources->times * sources->channels * sizeof(real_t));
  projection->transfer = malloc(grid->integration_k.count * orders * sources->channels * sizeof(real_t));
  projection->covariance = calloc(2 * pairs * grid->ell_count, sizeof(real_t));
  if (projection->second && projection->transfer && projection->covariance) return 0;
  camb_window_projection_release(projection);
  return 1;
}

int camb_window_splines(camb_window_projection_t* projection, size_t time, real_t* work) {
  if (!projection || !projection->sources || !projection->second || !work ||
      time >= projection->sources->grid->time.count)
    return 1;
  const camb_window_sources_t* table = projection->sources;
  const camb_axis_t* axis = &table->grid->source_k;
  size_t start = table->grid->windows->first_time;
  if (time < start) return 0;
  size_t stride = table->times * table->channels;
  real_t* second = work + axis->count;
  for (size_t channel = 0; channel < table->channels; ++channel) {
    size_t index = (time - start) * table->channels + channel;
    for (size_t i = 0; i < axis->count; ++i) work[i] = table->values[index + i * stride];
    if (camb_cancelled() || camb_natural_spline(axis->points, work, axis->count, second)) return 1;
    for (size_t i = 0; i < axis->count; ++i) projection->second[index + i * stride] = second[i];
  }
  return 0;
}

void camb_window_interpolate(const camb_window_projection_t* projection, size_t lo, real_t width, real_t fraction,
                             real_t* values) {
  const camb_window_sources_t* table = projection->sources;
  size_t stride = table->times * table->channels;
  const real_t* source = table->values + lo * stride;
  const real_t* second = projection->second + lo * stride;
  for (size_t i = 0; i < stride; ++i)
    values[i] = equation_spline_value(width, fraction, source[i], source[i + stride], second[i], second[i + stride]);
}

/** Borrowed CMB and window transfers for the current multipole block. */
struct covariance_job {
  camb_window_projection_t* projection;
  const camb_sampled_transfer_t* cmb;
  const transfer_power_t* power;
  size_t start, orders;
};

/** Accumulate dimensionless D_ell matrices in increasing wavenumber order.
 * @param context Borrowed covariance job.
 * @param first Initial sampled order in the block.
 * @param stride Step between orders assigned to the worker.
 * @return Zero on success, nonzero on cancellation or nonfinite power.
 */
static int integrate_orders(const void* context, size_t first, size_t stride) {
  const struct covariance_job* job = context;
  const camb_window_projection_t* projection = job->projection;
  const camb_window_sources_t* table = projection->sources;
  const camb_sampling_t* grid = table->grid;
  const camb_window_grid_t* windows = grid->windows;
  const camb_axis_t* k = &grid->integration_k;
  for (size_t j = first; j < job->orders; j = camb_stage_next(j, stride)) {
    size_t index = job->start + j;
    int ell = grid->ell[index];
    real_t factor = equation_ell_factor(ell), spin = equation_spin_two_norm(ell);
    real_t deflection = real_sqrt(factor * projection->amplitude);
    real_t norm = MATH_FOUR_PI * equation_cl_to_dl(ell);
    int limber[CAMB_FIRST_WINDOW + CAMB_MAX_WINDOWS];
    for (size_t a = 0; a < projection->fields; ++a) limber[a] = camb_window_limber_field(grid, a, ell);
    /* SetForLimber starts P at the first order even for a zero threshold.
     * CalcLimberScalCls then skips P. This suppresses PP and the P cross
     * terms with active windows, but leaves the scalar remapping PP intact. */
    if (windows->limber && !grid->limber_phi_lmin) limber[CAMB_FIELD_P] = 1;
    for (size_t gr = 0; gr <= 1; ++gr) {
      size_t offset = gr && table->channels != windows->sources ? windows->sources : 0;
      real_t* sum = projection->covariance + gr * projection->pairs * grid->ell_count + index;
      for (size_t i = 0; i < k->count; ++i) {
        if (camb_cancelled()) return 1;
        size_t row = i * job->orders + j;
        const camb_sampled_transfer_t* cmb = job->cmb + row;
        const real_t* channels = projection->transfer + row * table->channels + offset;
        real_t field[CAMB_FIRST_WINDOW + CAMB_MAX_WINDOWS];
        field[CAMB_FIELD_T] = cmb->temperature;
        field[CAMB_FIELD_E] = cmb->electric * spin;
        field[CAMB_FIELD_P] = (gr ? cmb->gr_phi : cmb->phi) * deflection;
        for (size_t w = 0; w < windows->count; ++w) {
          const camb_window_support_t* support = windows->support + w;
          real_t mag = support->magnification ? channels[support->magnification] : 0.;
          field[CAMB_FIRST_WINDOW + w] = camb_window_field(support, channels[w], mag, factor);
        }
        real_t primordial = gr ? job->power[i].gr_scalar : job->power[i].scalar;
        real_t weight = norm * primordial * (k->widths[i] / k->points[i]);
        size_t pair = 0;
        for (size_t a = 0; a < projection->fields; ++a) {
          real_t scaled = weight * field[a];
          for (size_t b = a; b < projection->fields; ++b, ++pair)
            if (b >= CAMB_FIELD_P && !(limber[a] && limber[b])) sum[pair * grid->ell_count] += scaled * field[b];
        }
      }
      for (size_t p = 0; p < projection->pairs; ++p)
        if (!real_isfinite(sum[p * grid->ell_count])) return 1;
    }
  }
  return 0;
}

int camb_window_covariance_block(camb_window_projection_t* projection, const camb_sampled_transfer_t* cmb,
                                 const transfer_power_t* power, size_t start, size_t orders, unsigned workers) {
  if (!projection || !projection->sources || !projection->covariance || !projection->transfer || !cmb || !power ||
      !orders || orders > projection->block_capacity)
    return 1;
  const camb_sampling_t* grid = projection->sources->grid;
  if (!grid->integration_k.widths || start >= grid->ell_count || orders > grid->ell_count - start) return 1;
  struct covariance_job job = {.projection = projection, .cmb = cmb, .power = power, .start = start, .orders = orders};
  return camb_parallel_named("Window covariance", &job, workers, orders, integrate_orders);
}

/** Convert an unlensed primary angular power to dimensionless D_ell.
 * @param power Primary spectra in C_ell units.
 * @param row T or E field pair and multipole.
 * @return TT, TE or EE in the window covariance convention.
 */
static real_t primary_field(const angular_power_t* power, const camb_window_covariance_t* row) {
  real_t value = row->first == CAMB_FIELD_E ? power->ee : row->second == CAMB_FIELD_T ? power->tt : power->te;
  return equation_cl_to_dl(row->ell) * value;
}

int camb_window_covariance_write(const camb_window_projection_t* projection, const angular_result_t* spectra,
                                 camb_window_sink_t sink) {
  if (!sink.write) return 0;
  if (!projection || !projection->sources || !projection->covariance || !spectra) return 1;
  const camb_sampling_t* grid = projection->sources->grid;
  size_t n = grid->ell_count;
  enum { spline_arrays = 3 };
  real_t* order = malloc(spline_arrays * n * sizeof *order);
  if (!order) return 1;
  real_t *lqc_second = order + n, *gr_second = lqc_second + n;
  for (size_t j = 0; j < n; ++j) order[j] = grid->ell[j];
  size_t pair = 0;
  int failed = 1;
  for (size_t first = 0; first < projection->fields; ++first) {
    for (size_t second = first; second < projection->fields; ++second, ++pair) {
      const real_t* lqc = projection->covariance + pair * n;
      const real_t* gr = lqc + projection->pairs * n;
      if (second >= CAMB_FIELD_P &&
          (camb_natural_spline(order, lqc, n, lqc_second) || camb_natural_spline(order, gr, n, gr_second)))
        goto done;
      for (int ell = 2; ell <= grid->lmax; ++ell) {
        camb_window_covariance_t row = {.ell = ell, .first = first, .second = second};
        if (second < CAMB_FIELD_P) {
          row.lqc = primary_field(&spectra[ell - 2].lqc_cl, &row);
          row.gr = primary_field(&spectra[ell - 2].gr_cl, &row);
        } else {
          row.lqc = camb_spline_value(order, lqc, lqc_second, n, ell);
          row.gr = camb_spline_value(order, gr, gr_second, n, ell);
        }
        if (camb_cancelled() || !real_isfinite(row.lqc) || !real_isfinite(row.gr) || sink.write(sink.context, &row))
          goto done;
      }
    }
  }
  failed = 0;
done:
  free(order);
  return failed;
}
