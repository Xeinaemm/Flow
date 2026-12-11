/* CAMB 1.6.6 CalcScalarSources, GetTransfer and MakeNonlinearSources.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_angular_transfer.h>
#include <camb/camb_parallel.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdlib.h>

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
  /* Source times and matter output epochs may interleave. Both point into
   * the ordered list of ODE stops, so no mode is evolved twice. */
  size_t stops, epochs;
  real_t *times, *eta, *a;
  size_t *source_index, *epoch_index;
  real_t scalar_index;
  camb_matter_power_t* linear;
  camb_matter_amplitude_t* growth;
};

/* Merge the two descending redshift lists. CAMB uses the requested output
 * redshift for a near-coincident growth epoch. Interpolate the growth
 * corrections on the resulting grid, keeping a map to the requested rows. */
static int prepare_epochs(struct source_job* job, real_t boost) {
  const camb_transfer_output_t* out = job->output;
  size_t requested = out ? out->count : 0;
  size_t growth = job->nonlinear ? (size_t)real_round(boost * data.cmb_history.nonlinear_epoch_count) : 0;
  size_t capacity = requested + growth;
  if (!capacity) return 0;
  job->eta = malloc(capacity * sizeof *job->eta);
  job->a = malloc(capacity * sizeof *job->a);
  job->epoch_index = malloc(capacity * sizeof *job->epoch_index);
  if (!job->eta || !job->a || !job->epoch_index) return 1;
  real_t zmax = boost >= data.cmb_history.nonlinear_high_accuracy_boost
                    ? data.cmb_history.nonlinear_high_accuracy_redshift
                    : data.cmb_history.nonlinear_start_redshift;
  const real_t redshift_match = REAL_C(1.e-5);
  size_t r = 0, g = 0;
  while (r < requested || g < growth) {
    real_t output_z = r < requested ? out->redshift[r] : -INFINITY;
    real_t growth_z = g < growth ? zmax * (growth - 1 - g) / growth : -INFINITY;
    size_t i = job->epochs++;
    real_t z = growth_z;
    if (r < requested && output_z + redshift_match >= growth_z) {
      z = output_z;
      job->output_index[r++] = i;
    }
    if (g < growth && growth_z + redshift_match >= output_z) ++g;
    job->a[i] = equation_scale_factor(z);
    if (job->a[i] < job->history->background[0].a) return 1;
    job->eta[i] = cmb_history_age_at(job->history, job->a[i]);
    if (!real_isfinite(job->eta[i]) || (i && job->eta[i] <= job->eta[i - 1])) return 1;
  }
  if (job->nonlinear) {
    size_t rows = job->epochs * job->k->count;
    job->growth = malloc(rows * sizeof *job->growth);
    if (!job->nonlinear->external) job->linear = malloc(rows * sizeof *job->linear);
    if (!job->growth || (!job->nonlinear->external && !job->linear)) return 1;
  }
  return 0;
}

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

static void store_sources(const struct source_job* job, size_t mode, const camb_time_sample_t* sample) {
  size_t n = job->grid->time.count;
  camb_sampled_transfer_t* row = job->sources + mode * n;
  row[0] = row[n - 1] = (camb_sampled_transfer_t){0};
  for (size_t j = 1; j + 1 < n; ++j) {
    const camb_time_sample_t* s = sample + job->source_index[j];
    row[j] = (camb_sampled_transfer_t){.temperature = s->temperature_source,
                                       .electric = s->polarization_source,
                                       .phi = s->lensing_source,
                                       .gr_phi = s->lensing_source};
  }
}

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
    if (camb_scalar_time_evolution_at(job->cosmology, history, k, job->condition, REAL_C(1.) / accuracy,
                                      tail ? job->eta : job->times, tail ? job->epochs : job->stops, sample))
      goto done;
    if (!tail) store_sources(job, i, sample);
    if (job->output) {
      for (size_t r = 0; r < job->output->count; ++r) {
        size_t epoch = job->output_index[r];
        size_t index = tail ? epoch : job->epoch_index[epoch];
        job->output->transfer[r * job->k->count + i] = sample[index].transfer;
      }
    }
    if (!job->linear) continue;
    for (size_t j = 0; j < job->epochs; ++j) {
      const camb_time_sample_t* s = sample + (tail ? j : job->epoch_index[j]);
      if (camb_matter_linear_power(k, &s->transfer, job->nonlinear->power + i, job->linear + j * job->k->count + i))
        goto done;
    }
  }
  rc = 0;
done:
  free(sample);
  return rc;
}

/* A nonlinear fit requires every wavenumber at one epoch. Run it only
 * after the parallel mode evolution has filled the epoch-major table. */
static int compute_growth(const void* context, size_t first, size_t stride) {
  const struct source_job* job = context;
  const camb_source_growth_t* model = job->nonlinear;
  const real_t* k = job->k->points;
  size_t n = job->k->count;
  for (size_t j = first; j < job->epochs; j = camb_stage_next(j, stride)) {
    if (camb_cancelled()) return 1;
    camb_matter_amplitude_t* row = job->growth + j * n;
    if (model->external) {
      real_t h = equation_reduced_hubble(job->cosmology->hubble);
      real_t z = equation_redshift(job->a[j]);
      for (size_t i = 0; i < n; ++i) {
        real_t ratio;
        if (camb_external_nonlinear_ratio(model->external, k[i] / h, z, &ratio)) return 1;
        row[i] = (camb_matter_amplitude_t){ratio, ratio};
      }
    } else if (camb_matter_halofit_growth_at(job->cosmology, job->history, job->a[j], k, n, job->linear + j * n,
                                             model->version, job->scalar_index, model->feedback, row))
      return 1;
  }
  return 0;
}

/* MakeNonlinearSources splines the amplitude ratio in conformal time,
 * leaving early times, primary sources and negligible corrections alone. */
static int rescale_lensing(const void* context, size_t first, size_t stride) {
  const struct source_job* job = context;
  const camb_axis_t* time = &job->grid->time;
  const camb_hmcode_feedback_t feedback = job->nonlinear->feedback;
  real_t h = equation_reduced_hubble(job->cosmology->hubble);
  real_t min_k = h * (feedback.min_kh_set ? feedback.min_kh : data.halofit.linear_k_transition);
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
      if (change < data.camb_sampling.negligible_growth) continue;
      if (camb_natural_spline(job->eta, values, job->epochs, second)) goto done;
      for (size_t t = 1; t + 1 < time->count; ++t) {
        real_t eta = time->points[t];
        if (eta < job->eta[0]) continue;
        real_t factor = camb_spline_value(job->eta, values, second, job->epochs, eta);
        if (!(factor > 0.) || !real_isfinite(factor)) goto done;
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
  if (!cosmology || !history || !history->background || history->count < 2 ||
      !real_isfinite(history->spatial_curvature) ||
      (sampling && sampling->spatial_curvature != history->spatial_curvature) ||
      !(cosmology->accuracy >= CAMB_MIN_BOOST && cosmology->accuracy <= CAMB_MAX_BOOST) ||
      (!sampling && (!output || sources || nonlinear)) ||
      (sampling && (!sources || !camb_source_grid_valid(sampling) || sampling->mode != CAMB_SCALAR)))
    return 1;
  struct source_job job = {.cosmology = cosmology,
                           .history = history,
                           .grid = sampling,
                           .condition = condition,
                           .nonlinear = nonlinear,
                           .k = sampling ? &sampling->source_k : NULL,
                           .sources = sources,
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
  int failed =
      prepare_stops(&job) || camb_parallel_named("Scalar sources", &job, workers, job.k->count, compute_sources) ||
      (nonlinear && (camb_parallel_named("Nonlinear growth", &job, workers, job.epochs, compute_growth) ||
                     camb_parallel_named("Weyl rescaling", &job, workers, sampling->source_k.count, rescale_lensing)));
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
