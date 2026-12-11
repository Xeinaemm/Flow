/* CAMB 1.6.6 CalcScalarSources, GetTransfer and MakeNonlinearSources.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_angular_transfer.h>
#include <camb/camb_parallel.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <equations.h>
#include <flow_real.h>
#include <stdlib.h>

struct source_job {
  const cmb_cosmology_t *cosmology;
  const cmb_history_t *history;
  const camb_scalar_sampling_t *grid;
  const camb_scalar_initial_condition_t *condition;
  const camb_source_growth_t *nonlinear;
  const camb_axis_t *k;
  camb_scalar_transfer_t *sources;
  /* Source times and matter output epochs may interleave. Both point into
   * the ordered list of ODE stops, so no mode is evolved twice. */
  size_t stops, epochs;
  real_t *times, *eta, *a;
  size_t *source_index, *epoch_index;
  real_t scalar_index;
  camb_matter_power_t *linear;
  camb_matter_amplitude_t *growth;
};

static int prepare_stops(struct source_job *job)
{
  const camb_axis_t *time = &job->grid->time;
  real_t boost = job->grid->accuracy;
  size_t n = time->count;
  size_t count =
      job->nonlinear
	  ? (size_t)real_round(
		boost * policy_constants.cmb_history.nonlinear_epoch_count)
	  : 0;
  job->epochs = count;
  job->times = malloc((n + count) * sizeof *job->times);
  job->source_index = malloc(n * sizeof *job->source_index);
  if (!job->times || !job->source_index)
    return 1;
  if (count) {
    job->eta = malloc(count * sizeof *job->eta);
    job->a = malloc(count * sizeof *job->a);
    job->epoch_index = malloc(count * sizeof *job->epoch_index);
    job->growth = malloc(count * job->k->count * sizeof *job->growth);
    if (!job->nonlinear->external)
      job->linear = malloc(count * job->k->count * sizeof *job->linear);
    if (!job->eta || !job->a || !job->epoch_index || !job->growth ||
	(!job->nonlinear->external && !job->linear))
      return 1;
    real_t zmax =
	boost >= policy_constants.cmb_history.nonlinear_high_accuracy_boost
	    ? policy_constants.cmb_history.nonlinear_high_accuracy_redshift
	    : policy_constants.cmb_history.nonlinear_start_redshift;
    for (size_t j = 0; j < count; ++j) {
      real_t z = zmax * (count - 1 - j) / count;
      job->a[j] = equation_scale_factor(z);
      job->eta[j] = cmb_history_age_at(job->history, job->a[j]);
      if (!real_isfinite(job->eta[j]) || (j && job->eta[j] <= job->eta[j - 1]))
	return 1;
    }
  }
  /* The first source is zero before last scattering. InterpolateSources
   * sets the observer term to zero. A matter fit also needs today's state. */
  size_t t = 1, j = 0;
  while (t + 1 < n || j < count) {
    real_t source = t + 1 < n ? time->points[t] : INFINITY;
    real_t matter = j < count ? job->eta[j] : INFINITY;
    if (source <= matter)
      job->source_index[t++] = job->stops;
    if (matter <= source)
      job->epoch_index[j++] = job->stops;
    job->times[job->stops++] = real_fmin(source, matter);
  }
  return 0;
}

static void store_sources(const struct source_job *job, size_t mode,
			  const camb_time_sample_t *sample)
{
  size_t n = job->grid->time.count;
  camb_scalar_transfer_t *row = job->sources + mode * n;
  row[0] = row[n - 1] = (camb_scalar_transfer_t){0};
  for (size_t j = 1; j + 1 < n; ++j) {
    const camb_time_sample_t *s = sample + job->source_index[j];
    row[j] =
	(camb_scalar_transfer_t){s->temperature_source, s->polarization_source,
				 s->lensing_source, s->lensing_source};
  }
}

static int compute_sources(const void *context, size_t first, size_t stride)
{
  const struct source_job *job = context;
  camb_time_sample_t *sample = malloc(job->stops * sizeof *sample);
  if (!sample)
    return 1;
  int rc = 1;
  cmb_history_t matter_history = *job->history;
  if (matter_history.radiation != CAMB_RADIATION_FULL)
    matter_history.radiation = CAMB_RADIATION_TRANSFER;
  for (size_t i = first; i < job->k->count; i += stride) {
    real_t k = job->k->points[i];
    int tail = i >= job->grid->source_k.count;
    const cmb_history_t *history = tail ? &matter_history : job->history;
    if (camb_scalar_time_evolution_at(
	    job->cosmology, history, k, job->condition,
	    REAL_C(1.) / job->grid->accuracy, tail ? job->eta : job->times,
	    tail ? job->epochs : job->stops, sample))
      goto done;
    if (!tail)
      store_sources(job, i, sample);
    if (!job->linear)
      continue;
    for (size_t j = 0; j < job->epochs; ++j) {
      const camb_time_sample_t *s = sample + (tail ? j : job->epoch_index[j]);
      if (camb_matter_linear_power(k, &s->transfer, job->nonlinear->power + i,
				   job->linear + j * job->k->count + i))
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
static int compute_growth(const void *context, size_t first, size_t stride)
{
  const struct source_job *job = context;
  const camb_source_growth_t *model = job->nonlinear;
  const real_t *k = job->k->points;
  size_t n = job->k->count;
  for (size_t j = first; j < job->epochs; j += stride) {
    camb_matter_amplitude_t *row = job->growth + j * n;
    if (model->external) {
      real_t h = equation_reduced_hubble(job->cosmology->hubble);
      real_t z = equation_redshift(job->a[j]);
      for (size_t i = 0; i < n; ++i) {
	real_t ratio;
	if (camb_external_nonlinear_ratio(model->external, k[i] / h, z, &ratio))
	  return 1;
	row[i] = (camb_matter_amplitude_t){ratio, ratio};
      }
    } else if (camb_matter_halofit_growth_at(
		   job->cosmology, job->history, job->a[j], k, n,
		   job->linear + j * n, model->version, job->scalar_index,
		   model->feedback, row))
      return 1;
  }
  return 0;
}

/* MakeNonlinearSources splines the amplitude ratio in conformal time,
 * leaving early times, primary sources and negligible corrections alone. */
static int rescale_lensing(const void *context, size_t first, size_t stride)
{
  const struct source_job *job = context;
  const camb_axis_t *time = &job->grid->time;
  const camb_hmcode_feedback_t feedback = job->nonlinear->feedback;
  real_t h = equation_reduced_hubble(job->cosmology->hubble);
  real_t min_k =
      h * (feedback.min_kh_set ? feedback.min_kh
			       : policy_constants.halofit.linear_k_transition);
  real_t *values = malloc(2 * job->epochs * sizeof *values);
  if (!values)
    return 1;
  real_t *second = values + job->epochs;
  int rc = 1;
  for (size_t i = first; i < job->grid->source_k.count; i += stride) {
    if (job->k->points[i] <= min_k)
      continue;
    camb_scalar_transfer_t *row = job->sources + i * time->count;
    for (int gr = 0; gr <= 1; ++gr) {
      real_t change = 0.;
      for (size_t j = 0; j < job->epochs; ++j) {
	camb_matter_amplitude_t growth = job->growth[j * job->k->count + i];
	values[j] = gr ? growth.gr : growth.lqc;
	change = real_fmax(change, real_fabs(values[j] - 1.));
      }
      if (change < policy_constants.camb_sampling.negligible_growth)
	continue;
      if (camb_natural_spline(job->eta, values, job->epochs, second))
	goto done;
      for (size_t t = 1; t + 1 < time->count; ++t) {
	real_t eta = time->points[t];
	if (eta < job->eta[0])
	  continue;
	real_t factor =
	    camb_spline_value(job->eta, values, second, job->epochs, eta);
	if (!(factor > 0.) || !real_isfinite(factor))
	  goto done;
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

int camb_nonlinear_source_table(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const camb_scalar_sampling_t *sampling,
    const camb_scalar_initial_condition_t *condition, unsigned workers,
    const camb_source_growth_t *nonlinear, camb_scalar_transfer_t *sources)
{
  if (!cosmology || !history || !history->background || history->count < 2 ||
      history->spatial_curvature != 0. || !sources ||
      !camb_source_grid_valid(sampling))
    return 1;
  struct source_job job = {.cosmology = cosmology,
			   .history = history,
			   .grid = sampling,
			   .condition = condition,
			   .nonlinear = nonlinear,
			   .k = &sampling->source_k,
			   .sources = sources};
  if (nonlinear && !nonlinear->external) {
    job.k = nonlinear->k;
    if (!job.k || job.k->count < sampling->source_k.count ||
	job.k->count > ANGULAR_GRID_MAX_NODES || !camb_axis_valid(job.k, 0) ||
	!nonlinear->power || nonlinear->version < CAMB_HALOFIT_SMITH ||
	nonlinear->version > CAMB_HALOFIT_MEAD2020_FEEDBACK)
      return 1;
    for (size_t i = 0; i < sampling->source_k.count; ++i)
      if (job.k->points[i] != sampling->source_k.points[i])
	return 1;
    job.scalar_index = camb_matter_primordial_index(
	job.k->points, nonlinear->power, job.k->count);
    if (!real_isfinite(job.scalar_index))
      return 1;
  }
  int failed =
      prepare_stops(&job) ||
      camb_parallel_stage(&job, workers, job.k->count, compute_sources) ||
      (nonlinear &&
       (camb_parallel_stage(&job, workers, job.epochs, compute_growth) ||
	camb_parallel_stage(&job, workers, sampling->source_k.count,
			    rescale_lensing)));
  free(job.times);
  free(job.source_index);
  free(job.eta);
  free(job.a);
  free(job.epoch_index);
  free(job.linear);
  free(job.growth);
  return failed;
}

int camb_scalar_source_table(const cmb_cosmology_t *cosmology,
			     const cmb_history_t *history,
			     const camb_scalar_sampling_t *sampling,
			     const camb_scalar_initial_condition_t *condition,
			     unsigned workers, camb_scalar_transfer_t *sources)
{
  return camb_nonlinear_source_table(cosmology, history, sampling, condition,
				     workers, NULL, sources);
}
