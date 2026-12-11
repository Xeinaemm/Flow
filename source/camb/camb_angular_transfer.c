/* Linear source interpolation and DoFlatIntegration, CAMB 1.6.6.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_angular_transfer.h>
#include <camb/camb_bessel.h>
#include <camb/camb_lensing.h>
#include <camb/camb_parallel.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <flow_real.h>
#include <stdint.h>
#include <stdlib.h>

struct projection_job {
  const camb_scalar_sampling_t *grid;
  const camb_scalar_transfer_t *sources;
  camb_scalar_transfer_t *second, *out;
  real_t *bessel, *bessel_second;
};

/* Spline each time and field independently across the coarse k axis.
 * Keep the two neighboring k rows contiguous for each projection. */
static int source_splines(const void *context, size_t first, size_t stride)
{
  const struct projection_job *job = context;
  size_t nt = job->grid->time.count, nk = job->grid->source_k.count;
  const real_t *k = job->grid->source_k.points;
  real_t *row = malloc(2 * nk * sizeof *row);
  if (!row)
    return 1;
  real_t *second = row + nk;
  for (size_t t = first; t < nt; t += stride) {
    enum { temperature, electric, phi, gr_phi, fields };
    for (int field = 0; field < fields; ++field) {
      for (size_t i = 0; i < nk; ++i) {
	const camb_scalar_transfer_t *v = job->sources + i * nt + t;
	row[i] = field == temperature ? v->temperature
		 : field == electric  ? v->electric
		 : field == phi	      ? v->phi
				      : v->gr_phi;
      }
      if (camb_natural_spline(k, row, nk, second)) {
	free(row);
	return 1;
      }
      for (size_t i = 0; i < nk; ++i) {
	camb_scalar_transfer_t *v = job->second + i * nt + t;
	switch (field) {
	case temperature:
	  v->temperature = second[i];
	  break;
	case electric:
	  v->electric = second[i];
	  break;
	case phi:
	  v->phi = second[i];
	  break;
	case gr_phi:
	  v->gr_phi = second[i];
	  break;
	}
      }
    }
  }
  free(row);
  return 0;
}

static size_t interval(const camb_axis_t *axis, real_t argument)
{
  size_t lo = 0, hi = axis->count - 1;
  while (hi - lo > 1) {
    size_t mid = lo + (hi - lo) / 2;
    if (axis->points[mid] <= argument)
      lo = mid;
    else
      hi = mid;
  }
  return lo;
}

struct projection_sample {
  camb_scalar_transfer_t source;
  size_t radial_index;
  real_t left, right, curvature_left, curvature_right;
};

static void prepare_samples(const struct projection_job *job, real_t q,
			    struct projection_sample *point)
{
  const camb_scalar_sampling_t *grid = job->grid;
  const camb_axis_t *k = &grid->source_k, *time = &grid->time,
		    *bessel = &grid->bessel;
  size_t nt = time->count;
  real_t today = time->points[nt - 1];
  size_t lo = interval(k, q);
  real_t width = k->points[lo + 1] - k->points[lo];
  real_t f = (q - k->points[lo]) / width;
  for (size_t t = 0; t < nt; ++t) {
    struct projection_sample *p = point + t;
    size_t i = lo * nt + t;
    real_t x = q * (today - time->points[t]);
    if (x <= policy_constants.camb_sampling.projection_minimum_phase)
      p->source = (camb_scalar_transfer_t){0};
    else {
      const camb_scalar_transfer_t *s = job->sources + i, *d = job->second + i;
#define INTERPOLATE(member)                                                    \
  equation_spline_value(width, f, s[0].member, s[nt].member, d[0].member,      \
			d[nt].member)
      p->source = (camb_scalar_transfer_t){
	  INTERPOLATE(temperature), INTERPOLATE(electric), INTERPOLATE(phi),
	  INTERPOLATE(gr_phi)};
#undef INTERPOLATE
    }
    size_t b = interval(bessel, x);
    real_t step = bessel->points[b + 1] - bessel->points[b];
    real_t left = (bessel->points[b + 1] - x) / step;
    real_t right = 1. - left;
    p->radial_index = b;
    p->left = left * time->widths[t];
    p->right = right * time->widths[t];
    p->curvature_left = (left * left - 1.) * p->left * step * step / 6.;
    p->curvature_right = (right * right - 1.) * p->right * step * step / 6.;
  }
}

/* Interpolate the lensing source at q chi = ell+1/2. Keep the two
 * primordial solutions separate when their nonlinear corrections differ. */
static void limber(const camb_axis_t *time,
		   const struct projection_sample *point, real_t q, int ell,
		   camb_scalar_transfer_t *transfer)
{
  real_t today = time->points[time->count - 1];
  real_t order = ell + REAL_C(.5), eta = today - order / q;
  transfer->phi = transfer->gr_phi = 0.;
  if (eta <= time->points[0] || eta >= today)
    return;
  size_t i = interval(time, eta);
  real_t f = (eta - time->points[i]) / (time->points[i + 1] - time->points[i]);
  real_t factor = real_sqrt(pi / (2. * order)) / q;
  const camb_scalar_transfer_t *lo = &point[i].source,
			       *hi = &point[i + 1].source;
  transfer->phi = factor * equation_linear(lo->phi, hi->phi, f);
  transfer->gr_phi = factor * equation_linear(lo->gr_phi, hi->gr_phi, f);
}

/* Reuse the Bessel interpolation coefficients for every ell at fixed q.
 * The time bounds are the lower knot of each CAMB integration endpoint. */
static camb_scalar_transfer_t
project_order(const struct projection_job *job,
	      const struct projection_sample *point, real_t q, size_t index)
{
  const camb_scalar_sampling_t *grid = job->grid;
  const cmb_projection_policy_t *policy = &policy_constants.cmb_projection;
  const camb_axis_t *time = &grid->time;
  real_t today = time->points[time->count - 1], boost = grid->accuracy;
  int ell = grid->ell[index];
  real_t first = real_fmax(time->points[1], today - policy->bessel_time_window *
							ell * boost / q);
  real_t last = real_fmin(today, today - camb_bessel_cutoff(ell) / q);
  real_t cutoff = real_fmax(ell, policy->bessel_phase_floor_ell) *
		  policy->bessel_phase_per_ell * boost;
  int direct = q * today < cutoff;
  camb_scalar_transfer_t sum = {0};
  if (last < time->points[1])
    return sum;
  if (direct) {
    size_t base = index * grid->bessel.count;
    const real_t *radial = job->bessel + base,
		 *second = job->bessel_second + base;
    size_t lo = interval(time, first), hi = interval(time, last);
    for (size_t t = lo; t <= hi; ++t) {
      const struct projection_sample *p = point + t;
      size_t b = p->radial_index;
      real_t weight = p->left * radial[b] + p->right * radial[b + 1] +
		      p->curvature_left * second[b] +
		      p->curvature_right * second[b + 1];
      sum.temperature += weight * p->source.temperature;
      sum.electric += weight * p->source.electric;
      sum.phi += weight * p->source.phi;
      sum.gr_phi += weight * p->source.gr_phi;
    }
  }
  if (!direct || (unsigned)ell >= grid->limber_phi_lmin)
    limber(time, point, q, ell, &sum);
  return sum;
}

static int project_modes(const void *context, size_t first, size_t stride)
{
  const struct projection_job *job = context;
  const camb_scalar_sampling_t *grid = job->grid;
  const camb_sampling_policy_t *policy = &policy_constants.camb_sampling;
  size_t nt = grid->time.count;
  real_t today = grid->time.points[nt - 1];
  struct projection_sample *samples = malloc(nt * sizeof *samples);
  if (!samples)
    return 1;
  for (size_t i = first; i < grid->integration_k.count; i += stride) {
    real_t q = grid->integration_k.points[i];
    real_t phase = q * today;
    real_t limit = real_round(phase) < policy->bessel_low_phase
		       ? policy->bessel_low_order
		       : real_round(phase + policy->bessel_phase_margin * pi);
    prepare_samples(job, q, samples);
    for (size_t j = 0; j < grid->ell_count; ++j) {
      camb_scalar_transfer_t *out = job->out + i * grid->ell_count + j;
      if (grid->ell[j] > limit)
	*out = (camb_scalar_transfer_t){0};
      else
	*out = project_order(job, samples, q, j);
      if (!real_isfinite(out->temperature) || !real_isfinite(out->electric) ||
	  !real_isfinite(out->phi) || !real_isfinite(out->gr_phi)) {
	free(samples);
	return 1;
      }
    }
  }
  free(samples);
  return 0;
}

static int valid_projection_grid(const camb_scalar_sampling_t *grid)
{
  if (!grid || !grid->ell || !grid->ell_count ||
      grid->ell_count > ANGULAR_GRID_MAX_ELL ||
      grid->integration_k.count > ANGULAR_GRID_MAX_NODES ||
      !camb_axis_valid(&grid->integration_k, 1) ||
      grid->integration_k.points[0] <= 0.)
    return 0;
  for (size_t j = 0; j < grid->ell_count; ++j)
    if (grid->ell[j] < 2 || grid->ell[j] > ANGULAR_GRID_MAX_ELL ||
	(j && grid->ell[j] <= grid->ell[j - 1]))
      return 0;
  return 1;
}

int camb_sampled_transfers(const camb_scalar_sampling_t *grid,
			   const camb_scalar_transfer_t *sources,
			   unsigned workers, camb_scalar_transfer_t *out)
{
  if (!camb_source_grid_valid(grid) || !valid_projection_grid(grid) ||
      !sources || !out || sources == out ||
      !camb_axis_valid(&grid->bessel, 0) ||
      grid->bessel.count > SIZE_MAX / sizeof(real_t) / grid->ell_count)
    return 1;
  size_t bessel_size = grid->bessel.count * grid->ell_count;
  size_t source_size = grid->source_k.count * grid->time.count;
  struct projection_job job = {
      .grid = grid,
      .sources = sources,
      .out = out,
      .second = malloc(source_size * sizeof *job.second),
      .bessel = malloc(bessel_size * sizeof *job.bessel),
      .bessel_second = malloc(bessel_size * sizeof *job.bessel_second)};
  int failed =
      !job.second || !job.bessel || !job.bessel_second ||
      camb_parallel_stage(&job, workers, grid->time.count, source_splines) ||
      camb_bessel_table(grid, workers, job.bessel, job.bessel_second) ||
      camb_parallel_stage(&job, workers, grid->integration_k.count,
			  project_modes);
  free(job.second);
  free(job.bessel);
  free(job.bessel_second);
  return failed;
}

/* CAMB CalcScalCls integrates on the dense k grid at selected multipoles.
 * Its interpolation variables are D_ell for the CMB and ell^4 C_pp or
 * ell^3 C_pX for the potential, before the final output unit conversion. */
enum scalar_channel { TT, EE, TE, PP, PT, PE, scalar_channels };
struct scalar_power {
  real_t value[scalar_channels];
};

static real_t channel_scale(enum scalar_channel channel, real_t ell)
{
  if (channel <= TE)
    return equation_cl_to_dl(ell);
  real_t cube = ell * ell * ell;
  return channel == PP ? cube * ell : cube;
}

static real_t channel_template(enum scalar_channel channel, int ell)
{
  if (channel > TE)
    return 0.;
  angular_power_t reference = camb_unlensed_template(ell);
  if (channel == TT)
    return reference.tt;
  return channel == EE ? reference.ee : reference.te;
}

static int integrate_power(const camb_scalar_sampling_t *grid,
			   const camb_scalar_transfer_t *transfer,
			   const transfer_power_t *power, int gr,
			   struct scalar_power *sample)
{
  const camb_axis_t *k = &grid->integration_k;
  size_t n = grid->ell_count;
  for (size_t j = 0; j < n; ++j)
    sample[j] = (struct scalar_power){0};
  for (size_t i = 0; i < k->count; ++i) {
    real_t primordial = gr ? power[i].gr_scalar : power[i].scalar;
    if (!(primordial > 0.) || !real_isfinite(primordial))
      return 1;
    real_t amplitude =
	real_sqrt(primordial) *
	real_sqrt(equation_cmb_mode_weight(k->points[i], k->widths[i], 0., 0));
    for (size_t j = 0; j < n; ++j) {
      const camb_scalar_transfer_t *row = transfer + i * n + j;
      real_t t = amplitude * row->temperature, e = amplitude * row->electric;
      real_t p = amplitude * (gr ? row->gr_phi : row->phi);
      real_t *sum = sample[j].value;
      sum[TT] += t * t;
      sum[EE] += e * e;
      sum[TE] += t * e;
      sum[PP] += p * p;
      sum[PT] += p * t;
      sum[PE] += p * e;
    }
  }
  for (size_t j = 0; j < n; ++j) {
    real_t spin = equation_spin_two_norm(grid->ell[j]);
    real_t *sum = sample[j].value;
    sum[EE] *= spin * spin;
    sum[TE] *= spin;
    sum[PE] *= spin;
    for (int channel = TT; channel < scalar_channels; ++channel) {
      sum[channel] *= four_pi;
      if (!real_isfinite(sum[channel]))
	return 1;
    }
  }
  return 0;
}

/* Subtract the smooth fiducial model only for TT, EE and TE. Adding it
 * back after interpolation preserves the acoustic peaks between samples. */
static int interpolate_power(const camb_scalar_sampling_t *grid,
			     const struct scalar_power *sample, real_t *work,
			     struct scalar_power *full)
{
  size_t count = grid->ell_count;
  real_t *axis = work, *value = axis + count, *second = value + count;
  for (size_t j = 0; j < count; ++j) {
    axis[j] = grid->ell[j];
    full[grid->ell[j]] = sample[j];
  }
  if (count == (size_t)grid->lmax - 1)
    return 0;
  for (int channel = TT; channel < scalar_channels; ++channel) {
    for (size_t j = 0; j < count; ++j)
      value[j] = sample[j].value[channel] * channel_scale(channel, axis[j]) -
		 channel_template(channel, grid->ell[j]);
    if (camb_natural_spline(axis, value, count, second))
      return 1;
    for (size_t j = 1; j < count; ++j) {
      real_t width = axis[j] - axis[j - 1];
      for (int ell = grid->ell[j - 1] + 1; ell < grid->ell[j]; ++ell) {
	real_t f = (ell - axis[j - 1]) / width;
	real_t delta = equation_spline_value(width, f, value[j - 1], value[j],
					     second[j - 1], second[j]);
	full[ell].value[channel] = (delta + channel_template(channel, ell)) /
				   channel_scale(channel, ell);
      }
    }
  }
  return 0;
}

static int save_power(const struct scalar_power *power, int ell,
		      real_t temperature, int gr, angular_result_t *primary,
		      camb_lensing_power_t *lens)
{
  const real_t *cl = power->value;
  real_t conversion = equation_temperature_dl_factor(ell, temperature);
  angular_power_t raw = {.tt = cl[TT], .ee = cl[EE], .te = cl[TE]};
  angular_power_t dl = {.tt = raw.tt * conversion,
			.ee = raw.ee * conversion,
			.te = raw.te * conversion};
  if (!real_isfinite(dl.tt) || !real_isfinite(dl.ee) || !real_isfinite(dl.te) ||
      !real_isfinite(cl[PP]) || !real_isfinite(cl[PT]) ||
      !real_isfinite(cl[PE]) || raw.tt < 0. || raw.ee < 0. || cl[PP] < 0.)
    return 1;
  if (gr) {
    primary->gr_cl = raw;
    primary->gr_dl = dl;
    lens->gr_phi_phi = cl[PP];
    lens->cross.gr_phi_t = cl[PT];
    lens->cross.gr_phi_e = cl[PE];
  } else {
    *primary = (angular_result_t){.ell = ell,
				  .lqc_cl = raw,
				  .lqc_dl = dl,
				  .grid_change = NAN,
				  .gr_grid_change = NAN,
				  .model_change = NAN};
    *lens = (camb_lensing_power_t){
	.lqc_phi_phi = cl[PP],
	.grid_change = NAN,
	.gr_grid_change = NAN,
	.cross = {.lqc_phi_t = cl[PT], .lqc_phi_e = cl[PE]}};
  }
  return 0;
}

int camb_sampled_spectra(const camb_scalar_sampling_t *grid,
			 const camb_scalar_transfer_t *transfer,
			 const transfer_power_t *power, real_t temperature,
			 angular_result_t *spectra,
			 camb_lensing_power_t *lensing)
{
  if (!valid_projection_grid(grid) || !transfer || !power || !spectra ||
      !lensing || !(temperature > 0.) || !real_isfinite(temperature) ||
      grid->ell[0] != 2 || grid->ell[grid->ell_count - 1] != grid->lmax)
    return 1;
  struct scalar_power *sample = malloc(grid->ell_count * sizeof *sample);
  struct scalar_power *full = malloc(((size_t)grid->lmax + 1) * sizeof *full);
  real_t *work = malloc(3 * grid->ell_count * sizeof *work);
  int failed = 1;
  if (!sample || !full || !work)
    goto done;
  for (int gr = 0; gr <= 1; ++gr) {
    if (integrate_power(grid, transfer, power, gr, sample) ||
	interpolate_power(grid, sample, work, full))
      goto done;
    for (int ell = 2; ell <= grid->lmax; ++ell)
      if (save_power(full + ell, ell, temperature, gr, spectra + ell - 2,
		     lensing + ell - 2))
	goto done;
  }
  failed = 0;
done:
  free(sample);
  free(full);
  free(work);
  return failed;
}
