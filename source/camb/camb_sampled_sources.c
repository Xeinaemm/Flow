/* CAMB CalcScalarSources, GetTransfer and MakeNonlinearSources.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_angular_transfer.h>
#include <camb/camb_line_sources.h>
#include <camb/camb_parallel.h>
#include <camb/camb_scalar_hierarchy.h>
#include <camb/camb_spline.h>
#include <camb/camb_window_sources.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdlib.h>

/** Shared mode and epoch schedule for CMB sources, matter transfer and nonlinear growth. */
struct source_job {
  const cmb_cosmology_t* cosmology;
  const cmb_history_t* history;
  const camb_sampling_t* grid;
  const camb_scalar_initial_condition_t* condition;
  const camb_source_growth_t* nonlinear;
  const camb_transfer_output_t* output;
  size_t output_index[CAMB_MAX_TRANSFER_REDSHIFTS];
  const camb_axis_t* k;
  camb_sampled_transfer_t* sources;
  camb_window_sources_t* windows;
  /* Source times and matter output epochs may interleave. Both point into
   * the ordered list of ODE stops, so no mode is evolved twice. */
  size_t stops, epochs;
  size_t growth_first, growth_count; /**< Contiguous subset of the merged epochs used for the fit. */
  real_t *times, *eta, *a;
  size_t *source_index, *epoch_index;
  real_t scalar_index;
  camb_matter_power_t* linear;
  camb_matter_amplitude_t* growth;
};

/** Merge the two descending redshift lists. CAMB uses the requested output
 * redshift for a near-coincident growth epoch. Interpolate the growth
 * corrections on the resulting grid, keeping a map to the requested rows.
 * @param job Source calculation receiving the union of redshifts and index mappings.
 * @param boost CAMB accuracy boost for the nonlinear epoch grid.
 * @return Zero on success and nonzero on failure.
 */
static int prepare_epochs(struct source_job* job, real_t boost) {
  const camb_transfer_output_t* out = job->output;
  size_t requested = out ? out->count : 0;
  size_t growth = job->nonlinear ? (size_t)real_round(boost * CAMB_NONLINEAR_EPOCH_COUNT) : 0;
  const camb_window_grid_t* windows = job->windows ? job->grid->windows : NULL;
  int line = growth && windows && windows->has_21cm;
  real_t emission = 0.;
  if (line) {
    /* GetComputedPKRedshifts uses a single growth ratio across the
     * narrow selection. Other requested epochs remain output-only. */
    emission = windows->support[0].field.selection.redshift;
    for (size_t i = 1; i < windows->count; ++i)
      if (windows->support[i].field.selection.redshift != emission) return 1;
    growth = 1;
  }
  size_t capacity = requested + growth;
  if (!capacity) return 0;
  job->eta = malloc(capacity * sizeof *job->eta);
  job->a = malloc(capacity * sizeof *job->a);
  job->epoch_index = malloc(capacity * sizeof *job->epoch_index);
  if (!job->eta || !job->a || !job->epoch_index) return 1;
  real_t zmax = boost >= CAMB_NONLINEAR_HIGH_ACCURACY_BOOST ? CAMB_NONLINEAR_HIGH_ACCURACY_REDSHIFT
                                                            : CAMB_NONLINEAR_START_REDSHIFT;
  const real_t redshift_match = REAL_C(1.e-5);
  size_t r = 0, g = 0;
  while (r < requested || g < growth) {
    real_t output_z = r < requested ? out->redshift[r] : -INFINITY;
    real_t growth_z = -INFINITY;
    if (g < growth) growth_z = line ? emission : zmax * (growth - 1 - g) / growth;
    size_t i = job->epochs++;
    real_t z = growth_z;
    if (r < requested && output_z + redshift_match >= growth_z) {
      z = output_z;
      job->output_index[r++] = i;
    }
    if (g < growth && growth_z + redshift_match >= output_z) {
      if (line) job->growth_first = i;
      ++g;
    }
    job->a[i] = equation_scale_factor(z);
    if (job->a[i] < job->history->background[0].a) return 1;
    job->eta[i] = cmb_history_age_at(job->history, job->a[i]);
    if (!real_isfinite(job->eta[i]) || (i && job->eta[i] <= job->eta[i - 1])) return 1;
  }
  if (job->nonlinear) {
    job->growth_count = line ? 1 : job->epochs;
    size_t rows = job->growth_count * job->k->count;
    job->growth = malloc(rows * sizeof *job->growth);
    if (!job->nonlinear->external) job->linear = malloc(rows * sizeof *job->linear);
    if (!job->growth || (!job->nonlinear->external && !job->linear)) return 1;
  }
  return 0;
}

/** Merge source times and transfer epochs into ordered integration stops.
 * @param job Source calculation receiving the stop times and index mappings.
 * @return Zero on success and nonzero on failure.
 */
static int prepare_stops(struct source_job* job) {
  const camb_axis_t* time = job->grid ? &job->grid->time : NULL;
  size_t n = time ? time->count : 0;
  if (prepare_epochs(job, job->grid ? job->grid->accuracy : job->cosmology->accuracy)) return 1;
  size_t count = job->epochs;
  job->times = malloc((n + count) * sizeof *job->times);
  if (n) job->source_index = malloc(n * sizeof *job->source_index);
  if (!job->times || (n && !job->source_index)) return 1;
  /* The first source is zero before last scattering. InterpolateSources
   * sets the observer term to zero. A matter fit also needs today's state. */
  size_t t = 1, j = 0;
  while (t + 1 < n || j < count) {
    real_t source = t + 1 < n ? time->points[t] : INFINITY;
    real_t matter = j < count ? job->eta[j] : INFINITY;
    if (source <= matter) job->source_index[t++] = job->stops;
    if (matter <= source) job->epoch_index[j++] = job->stops;
    job->times[job->stops++] = real_fmin(source, matter);
  }
  return 0;
}

/** Find the last interior source knot needed by CalcScalarSources. The
 * primary phase cutoff only applies after recombination and after the
 * previous source time has passed the final requested matter epoch.
 * @param job Merged CMB and matter schedule for scalar evolution.
 * @param mode Radial source wavenumber index.
 * @return Inclusive time index of the last required source.
 */
static size_t last_source(const struct source_job* job, size_t mode) {
  const camb_sampling_t* grid = job->grid;
  size_t last = grid->time.count - 2;
  if (camb_sampling_has_lensing(grid)) return last;
  const real_t* time = grid->time.points;
  real_t q = grid->source_k.points[mode];
  while (last && time[last] > job->history->times.end && q * time[last] > grid->source_cutoff &&
         (!job->epochs || time[last - 1] > job->eta[job->epochs - 1]))
    --last;
  return last;
}

/** Copy one mode from the merged evolution samples to the source table.
 * @param job Source calculation with destination storage and time mapping.
 * @param mode Source wavenumber index.
 * @param last Last required source time index.
 * @param sample Time samples at the ordered integration stops.
 * @return Zero on success, nonzero if a window source is invalid.
 */
static int store_sources(const struct source_job* job, size_t mode, size_t last, const camb_time_sample_t* sample) {
  size_t n = job->grid->time.count;
  camb_sampled_transfer_t* row = job->sources + mode * n;
  row[0] = (camb_sampled_transfer_t){0};
  for (size_t j = last + 1; j < n; ++j) row[j] = (camb_sampled_transfer_t){0};
  for (size_t j = 1; j <= last; ++j) {
    const camb_time_sample_t* s = sample + job->source_index[j];
    if (job->windows && camb_window_source_sample(job->windows, mode, j, s)) return 1;
    real_t phi = camb_sampling_has_lensing(job->grid) ? s->lensing_source : 0.;
    row[j] = (camb_sampled_transfer_t){
        .temperature = s->temperature_source, .electric = s->polarization_source, .phi = phi, .gr_phi = phi};
  }
  return 0;
}

/** Evolve the assigned modes once and scatter CMB sources, matter transfers and linear powers.
 * @param context Shared source calculation with disjoint output columns.
 * @param first First index assigned to this worker.
 * @param stride Distance between successive indices assigned to this worker.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int compute_sources(const void* context, size_t first, size_t stride) {
  const struct source_job* job = context;
  camb_time_sample_t* sample = malloc(job->stops * sizeof *sample);
  if (!sample) return 1;
  int rc = 1;
  cmb_history_t matter_history = *job->history;
  matter_history.transfer_only = 1;
  real_t accuracy = job->grid ? job->grid->accuracy : job->cosmology->accuracy;
  if (matter_history.radiation != CAMB_RADIATION_FULL) matter_history.radiation = CAMB_RADIATION_TRANSFER;
  for (size_t i = first; i < job->k->count; i = camb_stage_next(i, stride)) {
    if (camb_cancelled()) goto done;
    real_t k = job->k->points[i];
    int tail = !job->grid || i >= job->grid->source_k.count;
    const cmb_history_t* history = tail ? &matter_history : job->history;
    size_t last = tail ? 0 : last_source(job, i);
    size_t stops = last ? job->source_index[last] + 1 : 0;
    if (tail)
      stops = job->epochs;
    else if (job->epochs && job->epoch_index[job->epochs - 1] >= stops)
      stops = job->epoch_index[job->epochs - 1] + 1;
    const camb_line_grid_t* lines = NULL;
    if (!tail && job->windows && (job->cosmology->line_terms & CAMB_21CM_REIONIZATION_POLARIZATION))
      lines = job->windows->lines;
    if (stops && camb_scalar_source_evolution(job->cosmology, history, k, job->condition, REAL_C(1.) / accuracy,
                                              tail ? job->eta : job->times, stops, sample, lines))
      goto done;
    if (!tail && store_sources(job, i, last, sample)) goto done;
    if (job->output) {
      for (size_t r = 0; r < job->output->count; ++r) {
        size_t epoch = job->output_index[r];
        size_t index = tail ? epoch : job->epoch_index[epoch];
        camb_matter_transfer_t* row = job->output->transfer + r * job->k->count + i;
        *row = sample[index].transfer;
        if (job->cosmology->do_21cm) {
          if (camb_line_transfer(history, sample + index, k, job->cosmology->line_terms, &row->line)) goto done;
          row->has_21cm = 1;
        }
      }
    }
    if (!job->linear) continue;
    for (size_t j = 0; j < job->growth_count; ++j) {
      size_t epoch = job->growth_first + j;
      const camb_time_sample_t* s = sample + (tail ? epoch : job->epoch_index[epoch]);
      if (camb_matter_linear_power(k, &s->transfer, job->nonlinear->power + i, job->linear + j * job->k->count + i))
        goto done;
    }
  }
  rc = 0;
done:
  free(sample);
  return rc;
}

/** A nonlinear fit requires every wavenumber at one epoch. Run it only
 * after the parallel mode evolution has filled the epoch-major table.
 * @param context Completed linear spectra and destination amplitude ratios.
 * @param first First redshift index assigned to this worker.
 * @param stride Distance between successive indices assigned to this worker.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int compute_growth(const void* context, size_t first, size_t stride) {
  const struct source_job* job = context;
  const camb_source_growth_t* model = job->nonlinear;
  const real_t* k = job->k->points;
  size_t n = job->k->count;
  for (size_t j = first; j < job->growth_count; j = camb_stage_next(j, stride)) {
    if (camb_cancelled()) return 1;
    real_t a = job->a[job->growth_first + j];
    camb_matter_amplitude_t* row = job->growth + j * n;
    if (model->external) {
      real_t h = equation_reduced_hubble(job->cosmology->hubble);
      real_t z = equation_redshift(a);
      for (size_t i = 0; i < n; ++i) {
        real_t ratio;
        if (camb_external_nonlinear_ratio(model->external, k[i] / h, z, &ratio)) return 1;
        row[i] = (camb_matter_amplitude_t){ratio, ratio};
      }
    } else if (camb_matter_halofit_growth_at(job->cosmology, job->history, a, k, n, job->linear + j * n, model->version,
                                             job->scalar_index, model->feedback, row))
      return 1;
  }
  return 0;
}

/** Apply CAMB's single-epoch correction to the window channels. Leave
 * temperature, polarization and the deflection source in their linear state.
 * @param context One completed emission-epoch amplitude ratio per physical mode.
 * @param first First source mode assigned to this worker.
 * @param stride Distance between successive modes assigned to this worker.
 * @return Zero for finite sources, nonzero on cancellation or invalid growth.
 */
static int rescale_line_windows(const void* context, size_t first, size_t stride) {
  const struct source_job* job = context;
  camb_window_sources_t* windows = job->windows;
  size_t fields = job->grid->windows->sources;
  for (size_t i = first; i < job->grid->source_k.count; i = camb_stage_next(i, stride)) {
    if (camb_cancelled()) return 1;
    camb_matter_amplitude_t growth = job->growth[i];
    if (!(growth.lqc >= 0. && growth.gr >= 0.) || !real_isfinite(growth.lqc) || !real_isfinite(growth.gr)) return 1;
    real_t* row = windows->values + i * windows->times * windows->channels;
    for (size_t t = 0; t < windows->times; ++t, row += windows->channels) {
      for (size_t j = 0; j < fields; ++j) {
        row[j] *= growth.lqc;
        row[fields + j] *= growth.gr;
        if (!real_isfinite(row[j]) || !real_isfinite(row[fields + j])) return 1;
      }
    }
  }
  return 0;
}

/** MakeNonlinearSources splines the amplitude ratio in conformal time,
 * leaving early times, primary sources and negligible corrections alone.
 * @param context Source calculation with completed nonlinear amplitude ratios.
 * @param first First source mode assigned to this worker.
 * @param stride Distance between successive indices assigned to this worker.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int rescale_lensing(const void* context, size_t first, size_t stride) {
  const struct source_job* job = context;
  const camb_axis_t* time = &job->grid->time;
  const camb_hmcode_feedback_t feedback = job->nonlinear->feedback;
  real_t h = equation_reduced_hubble(job->cosmology->hubble);
  real_t min_k = h * (feedback.min_kh_set ? feedback.min_kh : HALOFIT_LINEAR_K_TRANSITION);
  real_t* values = malloc(2 * job->epochs * sizeof *values);
  if (!values) return 1;
  real_t* second = values + job->epochs;
  int rc = 1;
  for (size_t i = first; i < job->grid->source_k.count; i = camb_stage_next(i, stride)) {
    if (camb_cancelled()) goto done;
    if (job->k->points[i] <= min_k) continue;
    camb_sampled_transfer_t* row = job->sources + i * time->count;
    for (int gr = 0; gr <= 1; ++gr) {
      real_t change = 0.;
      for (size_t j = 0; j < job->epochs; ++j) {
        camb_matter_amplitude_t growth = job->growth[j * job->k->count + i];
        values[j] = gr ? growth.gr : growth.lqc;
        change = real_fmax(change, real_fabs(values[j] - 1.));
      }
      if (change < CAMB_NONLINEAR_NEGLIGIBLE_GROWTH) continue;
      if (camb_natural_spline(job->eta, values, job->epochs, second)) goto done;
      for (size_t t = 1; t + 1 < time->count; ++t) {
        real_t eta = time->points[t];
        if (eta < job->eta[0]) continue;
        real_t factor = camb_spline_value(job->eta, values, second, job->epochs, eta);
        if (!(factor > 0.) || !real_isfinite(factor)) goto done;
        if (job->windows && t >= job->grid->windows->first_time) {
          size_t fields = job->grid->windows->sources;
          size_t index = i * job->windows->times + t - job->grid->windows->first_time;
          real_t* source = job->windows->values + index * job->windows->channels + (gr ? fields : 0);
          for (size_t j = 0; j < fields; ++j) source[j] *= factor;
        }
        if (gr)
          row[t].gr_phi *= factor;
        else
          row[t].phi *= factor;
      }
    }
  }
  rc = 0;
done:
  free(values);
  return rc;
}

int camb_scalar_source_outputs(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               const camb_sampling_t* sampling, const camb_scalar_initial_condition_t* condition,
                               unsigned workers, const camb_source_growth_t* nonlinear,
                               camb_sampled_transfer_t* sources, const camb_transfer_output_t* output) {
  return camb_scalar_window_sources(cosmology, history, sampling, condition, workers, nonlinear, sources, output, NULL);
}

int camb_scalar_window_sources(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               const camb_sampling_t* sampling, const camb_scalar_initial_condition_t* condition,
                               unsigned workers, const camb_source_growth_t* nonlinear,
                               camb_sampled_transfer_t* sources, const camb_transfer_output_t* output,
                               camb_window_sources_t* windows) {
  if (windows && (!sampling || !camb_window_layout_valid(sampling->windows) || windows->grid != sampling ||
                  !windows->values || !windows->kernel || (sampling->windows->has_21cm && !windows->lines) ||
                  sampling->windows->first_time >= sampling->time.count ||
                  windows->times != sampling->time.count - sampling->windows->first_time ||
                  windows->channels != sampling->windows->sources * (nonlinear ? 2 : 1)))
    return 1;
  if (!cosmology || !history || !history->background || history->count < 2 ||
      !real_isfinite(history->spatial_curvature) ||
      (sampling && sampling->spatial_curvature != history->spatial_curvature) ||
      !(cosmology->accuracy >= CAMB_MIN_BOOST && cosmology->accuracy <= CAMB_MAX_BOOST) ||
      (!sampling && (!output || sources || nonlinear)) ||
      (sampling && nonlinear && !camb_sampling_has_lensing(sampling)) ||
      (sampling && (!sources || !camb_source_grid_valid(sampling) || sampling->mode != CAMB_SCALAR)))
    return 1;
  cmb_cosmology_t model = *cosmology;
  if (windows && sampling->windows->has_21cm) {
    model.do_21cm = 1;
    model.line_terms = sampling->windows->line_terms;
    model.evolve_delta_xe |= (sampling->windows->line_terms & CAMB_21CM_EVOLVE_IONIZATION) != 0;
    model.evolve_delta_ts |= (sampling->windows->line_terms & CAMB_21CM_EVOLVE_SPIN) != 0;
  }
  struct source_job job = {.cosmology = &model,
                           .history = history,
                           .grid = sampling,
                           .condition = condition,
                           .nonlinear = nonlinear,
                           .k = sampling ? &sampling->source_k : NULL,
                           .sources = sources,
                           .windows = windows,
                           .output = output};
  if (output) {
    job.k = output->k;
    if (!job.k || job.k->count > ANGULAR_GRID_MAX_NODES || !camb_axis_valid(job.k, 0) || job.k->points[0] <= 0. ||
        !output->redshift || !output->transfer || !output->count || output->count > CAMB_MAX_TRANSFER_REDSHIFTS)
      return 1;
    for (size_t i = 0; i < output->count; ++i)
      if (!real_isfinite(output->redshift[i]) || output->redshift[i] < 0. ||
          (i && output->redshift[i] >= output->redshift[i - 1]))
        return 1;
  }
  if (nonlinear && !nonlinear->external) {
    if (output && output->k != nonlinear->k) return 1;
    job.k = nonlinear->k;
    if (!job.k || job.k->count < sampling->source_k.count || job.k->count > ANGULAR_GRID_MAX_NODES ||
        !camb_axis_valid(job.k, 0) || !nonlinear->power || nonlinear->version < CAMB_HALOFIT_SMITH ||
        nonlinear->version > CAMB_HALOFIT_MEAD2020_FEEDBACK)
      return 1;
    job.scalar_index = camb_matter_primordial_index(job.k->points, nonlinear->power, job.k->count);
    if (!real_isfinite(job.scalar_index)) return 1;
  }
  /* The interpolation mesh is radial q. Evolution, primordial tables and
   * matter fits all use the physical k of each mode. A merged transfer
   * table supplies those coordinates for the common prefix as well. */
  camb_axis_t physical = {0};
  if (sampling && job.k == &sampling->source_k && sampling->spatial_curvature != 0.) {
    physical.count = sampling->source_k.count;
    physical.points = malloc(physical.count * sizeof *physical.points);
    if (!physical.points) return 1;
    for (size_t i = 0; i < physical.count; ++i)
      physical.points[i] = equation_cmb_wavenumber(sampling->source_k.points[i], sampling->spatial_curvature, 0);
    job.k = &physical;
  } else if (sampling && job.k != &sampling->source_k) {
    if (job.k->count < sampling->source_k.count) return 1;
    for (size_t i = 0; i < sampling->source_k.count; ++i)
      if (job.k->points[i] != equation_cmb_wavenumber(sampling->source_k.points[i], sampling->spatial_curvature, 0))
        return 1;
  }
  const char* stage = sampling ? "Scalar sources" : "Matter modes";
  int failed = prepare_stops(&job) || camb_parallel_named(stage, &job, workers, job.k->count, compute_sources);
  if (!failed && nonlinear) {
    int line = windows && sampling->windows->has_21cm;
    failed = camb_parallel_named("Nonlinear growth", &job, workers, job.growth_count, compute_growth) ||
             camb_parallel_named(line ? "21cm rescaling" : "Weyl rescaling", &job, workers, sampling->source_k.count,
                                 line ? rescale_line_windows : rescale_lensing);
  }
  camb_axis_release(&physical);
  free(job.times);
  free(job.source_index);
  free(job.eta);
  free(job.a);
  free(job.epoch_index);
  free(job.linear);
  free(job.growth);
  return failed;
}

int camb_nonlinear_source_table(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                const camb_sampling_t* sampling, const camb_scalar_initial_condition_t* condition,
                                unsigned workers, const camb_source_growth_t* nonlinear,
                                camb_sampled_transfer_t* sources) {
  return camb_scalar_source_outputs(cosmology, history, sampling, condition, workers, nonlinear, sources, NULL);
}

int camb_scalar_source_table(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                             const camb_sampling_t* sampling, const camb_scalar_initial_condition_t* condition,
                             unsigned workers, camb_sampled_transfer_t* sources) {
  return camb_nonlinear_source_table(cosmology, history, sampling, condition, workers, NULL, sources);
}
