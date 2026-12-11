#include <cmb/cmb_history.h>
#include <constants.h>
#include <equations.h>
#include <late_model.h>
#include <math.h>
#include <recombination.h>
#include <stdlib.h>

/* Hydrogen and first-helium ionization use a tanh in (1+z)^(3/2).
 * A second, lower-redshift transition adds the remaining helium electron.
 * The optical-depth target is defined relative to residual recombination.
 */
static void history_grid(double *a, size_t count, size_t split)
{
  const double initial_a = policy_constants.cmb_history.initial_recombination_a;
  double first = log(initial_a);
  double start = log(policy_constants.cmb_history.reionization_start_a);

  for (size_t i = 1; i < split; ++i)
    a[i] = exp(first + (start - first) * (double)i / (double)split);
  for (size_t i = split + 1; i + 1 < count; ++i)
    a[i] = exp(start * (double)(count - 1 - i) / (double)(count - 1 - split));
  a[0] = initial_a;
  a[split] = policy_constants.cmb_history.reionization_start_a;
  a[count - 1] = 1.;
}

struct recombination_angle_context {
  const cmb_cosmology_t *cosmology;
  double omk, w0, wa;
};

/** Evaluate the thermal-history acoustic angle at trial H0. */
static int recombination_angle_at_hubble(const void *context, double hubble,
					 double *angle)
{
  const struct recombination_angle_context *params = context;
  cmb_cosmology_t trial = *params->cosmology;
  cmb_history_t history = {0};

  trial.hubble = hubble;
  trial.tau = 0.;
  if (camb_cmb_history_build_curved(
	  &trial, params->omk, params->w0, params->wa,
	  policy_constants.cmb_history.standard_node_count, NULL, &history))
    return 1;
  *angle = history.recombination_theta_star;
  cmb_history_release(&history);
  return !isfinite(*angle) || !(*angle > 0.);
}

int camb_hubble_from_theta_star(const cmb_cosmology_t *cosmology, double omk,
				double w0, double wa, double theta,
				double *hubble)
{
  if (!cosmology)
    return 1;
  const struct recombination_angle_context context = {cosmology, omk, w0, wa};

  return camb_hubble_from_angle(recombination_angle_at_hubble, &context, theta,
				hubble);
}

static const double default_tanh_width = .5;

/** Return the additional electron fraction per helium atom. */
static double second_helium_fraction(double z,
				     const camb_helium_reionization_t *profile)
{
  if (!profile || z >= profile->start_redshift)
    return 0.;
  return .5 * (1. + tanh((profile->redshift - z) / profile->width));
}

static void add_reionization(const double *a, const thermo_point_t *residual,
			     size_t count, double helium_y, double fraction,
			     double z_mid, double delta_redshift,
			     const camb_helium_reionization_t *helium_profile,
			     double *xe, double *tb)
{
  double helium = helium_to_hydrogen_number_ratio(helium_y);
  double root = sqrt(1. + z_mid), midpoint = root * root * root;
  double width = policy_constants.cmb_history.reionization_width_factor * root *
		 delta_redshift;

  /* CAMB starts the tanh transition eight widths above the midpoint and
   * uses the residual recombination fraction at that handoff throughout. */
  double start_a = 1. / (1. + z_mid + 8. * delta_redshift);
  size_t start = 0;
  while (start < count && a[start] < start_a) {
    xe[start] = residual[start].xe;
    tb[start] = residual[start].baryon_temperature;
    ++start;
  }
  if (start == count)
    return;

  double residual_at_start = residual[start].xe;
  if (start) {
    double weight = (start_a - a[start - 1]) / (a[start] - a[start - 1]);
    residual_at_start = residual[start - 1].xe +
			weight * (residual[start].xe - residual[start - 1].xe);
  }
  for (size_t i = start; i < count; ++i) {
    double y = 1. / a[i], z = y - 1.;
    double hydrogen = .5 * (1. + tanh((midpoint - y * sqrt(y)) / width));
    xe[i] = residual_at_start + hydrogen * (fraction - residual_at_start) +
	    helium * second_helium_fraction(z, helium_profile);
    tb[i] = residual[i].baryon_temperature;
  }
}

/** Apply the exponential profile below CAMB's 1e-4 nominal tail cutoff. */
static void add_exponential_reionization(
    const double *a, const thermo_point_t *residual, size_t count,
    double helium_y, double fraction, double redshift,
    const camb_exp_reionization_t *profile,
    const camb_helium_reionization_t *helium_profile, double *xe, double *tb)
{
  double helium = helium_to_hydrogen_number_ratio(helium_y);
  double complete = profile->completion_redshift;
  double extent = redshift - complete;
  double start =
      extent == 0.
	  ? complete
	  : complete + extent * pow(log(policy_constants.cmb_history
					    .exp_reionization_extent_norm) /
					log(2.),
				    1. / profile->power);
  double residual_at_start = residual[0].xe;

  for (size_t i = 0; i < count; ++i) {
    double z = equation_redshift(a[i]);
    tb[i] = residual[i].baryon_temperature;
    if (i == 0 || z > start) {
      residual_at_start = residual[i].xe;
      xe[i] = residual[i].xe;
      continue;
    }
    double offset = z - complete;
    double hydrogen = 1.;
    if (offset > policy_constants.cmb_history.exp_reionization_offset_min) {
      double squared = offset * offset;
      double smoothing = squared / (squared + profile->smoothing_width);
      hydrogen =
	  extent > 0.
	      ? exp(-log(2.) * pow(offset / extent, profile->power) * smoothing)
	      : 0.;
    }
    xe[i] = residual_at_start + hydrogen * (fraction - residual_at_start) +
	    helium * second_helium_fraction(z, helium_profile);
  }
}

static int solve_reionization(const late_model_t *model, double helium_y,
			      double target, double fixed_redshift,
			      const double *a, size_t count,
			      const camb_exp_reionization_t *profile,
			      double tanh_width, double fraction,
			      const camb_helium_reionization_t *helium_profile,
			      thermo_point_t *thermo, double *z_mid,
			      double *tau)
{
  double *values = malloc(2 * count * sizeof *values);
  thermo_point_t *candidate = malloc(count * sizeof *candidate);
  double low = profile ? profile->completion_redshift : 0.;
  double high = policy_constants.cmb_history.reionization_max_z;
  double extra = 0., redshift;
  int rc = 1;

  if (!values || !candidate)
    goto out_free;
  /* Reuse the production opacity quadrature on the late-time tail. */
  for (size_t iteration = 0;
       iteration < policy_constants.cmb_history.reionization_iterations;
       ++iteration) {
    redshift = fixed_redshift > 0. ? fixed_redshift
	       : iteration == 0	   ? low
	       : iteration == 1	   ? high
				   : .5 * (low + high);
    if (profile)
      add_exponential_reionization(a, thermo, count, helium_y, fraction,
				   redshift, profile, helium_profile, values,
				   values + count);
    else
      add_reionization(a, thermo, count, helium_y, fraction, redshift,
		       tanh_width, helium_profile, values, values + count);
    if (camb_late_thermodynamics_model(model, helium_y, a, values,
				       values + count, count, candidate))
      goto out_free;
    extra = candidate[0].tau - thermo[0].tau;
    if (fixed_redshift > 0. ||
	fabs(extra - target) <=
	    policy_constants.cmb_history.reionization_tau_tolerance) {
      *tau = extra;
      *z_mid = redshift;
      for (size_t i = 0; i < count; ++i)
	thermo[i] = candidate[i];
      rc = 0;
      break;
    }
    if ((iteration == 0 && extra > target) ||
	(iteration == 1 && extra < target))
      goto out_free;
    if (extra < target)
      low = redshift;
    else
      high = redshift;
  }
out_free:
  free(candidate);
  free(values);
  return rc;
}

static int extend_thermodynamics(const late_model_t *model, double helium_y,
				 const double *a, size_t count,
				 size_t early_count, thermo_point_t *thermo)
{
  double *values = malloc(2 * count * sizeof *values);
  double fully_ionized = 1. + accepted_constants.atomic.helium_nuclear_charge *
				  helium_to_hydrogen_number_ratio(helium_y);
  int rc;

  if (!values)
    return 1;
  for (size_t i = 0; i < early_count; ++i) {
    values[i] = fully_ionized;
    values[count + i] = model->c.temperature / a[i];
  }
  for (size_t i = early_count; i < count; ++i) {
    values[i] = thermo[i].xe;
    values[count + i] = thermo[i].baryon_temperature;
  }
  rc = camb_late_thermodynamics_model(model, helium_y, a, values,
				      values + count, count, thermo);
  free(values);
  return rc;
}

/** Photon diffusion variance integrand per unit conformal time. */
static double diffusion_integrand(const cmb_history_t *history, size_t i,
				  double baryon_loading_today)
{
  double loading = baryon_loading_today * history->background[i].a;
  double ratio = loading / (1. + loading);
  double viscosity = (16. / 15.) / (1. + loading);

  return (ratio * ratio + viscosity) /
	 (6. * history->thermo[i].opacity_mpc_inv);
}

/** Integrate photon diffusion through the bracket containing decoupling. */
static void recombination_diffusion(cmb_history_t *history, size_t upper,
				    double toward_lower,
				    double baryon_loading_today)
{
  const late_point_t *high = history->background + upper, *low = high - 1;
  double previous = diffusion_integrand(history, 0, baryon_loading_today);
  /* At early times opacity scales as eta^-2 in radiation domination. */
  double variance = history->background[0].eta * previous / 3.;

  for (size_t i = 1; i < upper; ++i) {
    double current = diffusion_integrand(history, i, baryon_loading_today);
    double step = history->background[i].eta - history->background[i - 1].eta;

    variance += .5 * step * (previous + current);
    previous = current;
  }
  double fraction = 1. - toward_lower;
  double current = diffusion_integrand(history, upper, baryon_loading_today);
  double endpoint = previous + fraction * (current - previous);
  variance += .5 * fraction * (high->eta - low->eta) * (previous + endpoint);
  double distance = high->angular_distance / high->a +
		    toward_lower * (low->angular_distance / low->a -
				    high->angular_distance / high->a);

  if (!(variance > 0.) || !isfinite(variance) || !(distance > 0.))
    return;
  history->recombination_k_d_mpc_inv = 1. / sqrt(variance);
  history->recombination_distance_star_mpc = distance;
  history->recombination_theta_d = pi * sqrt(variance) / distance;
  history->recombination_theta_star =
      history->recombination_r_star_mpc / distance;
}

/** Locate unit photon and baryon drag depths before adding reionization. */
static void recombination_epochs(cmb_history_t *history, size_t first,
				 double omega_b)
{
  double drag = 0.;
  double baryon_loading_today =
      accepted_constants.cosmology.baryon_photon_sound_factor * omega_b /
      history->summary.omega_gamma;

  for (size_t i = history->count - 1; i > first; --i) {
    const late_point_t *high = history->background + i, *low = high - 1;
    const thermo_point_t *thermo = history->thermo + i;
    double step = .5 * (high->eta - low->eta) / baryon_loading_today *
		  (thermo[0].opacity_mpc_inv / high->a +
		   thermo[-1].opacity_mpc_inv / low->a);
    if (thermo[0].tau < 1. && thermo[-1].tau >= 1.) {
      double weight = (1. - thermo[0].tau) / (thermo[-1].tau - thermo[0].tau);

      history->recombination_z_star =
	  equation_redshift(high->a + weight * (low->a - high->a));
      history->recombination_r_star_mpc =
	  high->sound_horizon +
	  weight * (low->sound_horizon - high->sound_horizon);
      recombination_diffusion(history, i, weight, baryon_loading_today);
    }
    if (drag < 1. && drag + step >= 1.) {
      double weight = (1. - drag) / step;

      history->recombination_z_drag =
	  equation_redshift(high->a + weight * (low->a - high->a));
      history->recombination_r_drag_mpc =
	  high->sound_horizon +
	  weight * (low->sound_horizon - high->sound_horizon);
    }
    if (history->recombination_z_star > 0. &&
	history->recombination_z_drag > 0.)
      break;
    drag += step;
  }
}

static int build_history(const cmb_cosmology_t *cosmology, double omk,
			 double w0, double wa, size_t count, double initial_a,
			 size_t early_count,
			 const camb_exp_reionization_t *profile,
			 double tanh_width, double fixed_redshift,
			 int omit_helium_second,
			 const camb_helium_reionization_t *helium_profile,
			 const double *ionized_fraction, cmb_history_t *out)
{
  const double helium_center =
      policy_constants.cmb_history.helium_second_transition_z;
  const double helium_width =
      policy_constants.cmb_history.helium_second_transition_width;
  const camb_helium_reionization_t default_helium = {
      helium_center, helium_width,
      helium_center +
	  policy_constants.cmb_history.helium_window_sigmas * helium_width};
  if (omit_helium_second)
    helium_profile = NULL;
  else if (!helium_profile)
    helium_profile = &default_helium;
  cmb_history_t history = {0};
  late_cosmology_t late;
  late_model_t model;
  size_t split = profile ? early_count : early_count + count / 2;
  size_t total;
  double *a;
  int rc = 1;

  if (!out || !cosmology || count < 3 || !isfinite(omk) ||
      count > LATE_BG_MAX_NODES || early_count > LATE_BG_MAX_NODES - count ||
      !(cosmology->tau >= 0. && cosmology->tau < 1.) || !isfinite(w0) ||
      !isfinite(wa) || !(w0 + wa <= 0.) ||
      (early_count &&
       !(initial_a >= policy_constants.cmb_history.minimum_initial_a &&
	 initial_a < policy_constants.cmb_history.initial_recombination_a)))
    return 1;
  total = count + early_count;
  late = (late_cosmology_t){
      cosmology->hubble,      cosmology->omega_b, cosmology->omega_c,
      cosmology->temperature, cosmology->neff,	  cosmology->sum_mnu,
  };
  if (late_model_init_curved(&late, sizeof late, omk, w0, wa, &model))
    return 1;
  history.neutrino_mass_ratio = model.mass_ratio;
  history.massive_per_photon =
      model.nu_scale *
      accepted_constants.cosmology.neutrino_entropy_integral_i3 /
      model.s.omega_gamma;
  double inverse_hubble_distance =
      cosmology->hubble / accepted_constants.late.light_km_s;
  history.spatial_curvature =
      -omk * inverse_hubble_distance * inverse_hubble_distance;
  history.dynamical_dark_energy = w0 != -1. || wa != 0.;
  history.dark_energy_w0 = w0;
  history.dark_energy_wa = wa;
  history.count = total;
  history.background = calloc(total, sizeof *history.background);
  history.thermo = calloc(total, sizeof *history.thermo);
  a = malloc(total * sizeof *a);
  if (!a || !history.background || !history.thermo)
    goto out_free;
  history_grid(a + early_count, count, count / 2);
  if (early_count) {
    double log_start = log(initial_a);
    double log_span =
	log(policy_constants.cmb_history.initial_recombination_a / initial_a);

    a[0] = initial_a;
    for (size_t i = 1; i < early_count; ++i)
      a[i] = exp(log_start + log_span * (double)i / early_count);
  }
  if (camb_late_background_curved(&late, omk, w0, wa, a, total,
				  &history.summary, history.background) ||
      camb_recombination_model(&model, cosmology->helium_y, a + early_count,
			       count,
			       policy_constants.recombination.default_rtol,
			       history.thermo + early_count))
    goto out_free;
  if (early_count && extend_thermodynamics(&model, cosmology->helium_y, a,
					   total, early_count, history.thermo))
    goto out_free;
  recombination_epochs(&history, early_count, cosmology->omega_b);
  if (!profile && (cosmology->tau > 0. || fixed_redshift > 0.)) {
    double max_midpoint = fixed_redshift > 0.
			      ? fixed_redshift
			      : policy_constants.cmb_history.reionization_max_z;
    double start_a = 1. / (1. + max_midpoint + 8. * tanh_width);
    while (split > early_count && a[split] > start_a)
      --split;
  }
  if ((cosmology->tau > 0. || fixed_redshift > 0.) &&
      solve_reionization(
	  &model, cosmology->helium_y, cosmology->tau, fixed_redshift,
	  a + split, total - split, profile, tanh_width,
	  ionized_fraction
	      ? *ionized_fraction
	      : 1. + helium_to_hydrogen_number_ratio(cosmology->helium_y),
	  helium_profile, history.thermo + split,
	  &history.reionization_redshift, &history.reionization_tau))
    goto out_free;
  /* All earlier points gain the same integrated depth from the late tail.
	 */
  for (size_t i = 0; i < split; ++i) {
    thermo_point_t *point = history.thermo + i;

    point->tau += history.reionization_tau;
    point->transmission = exp(-point->tau);
    point->visibility_mpc_inv = point->opacity_mpc_inv * point->transmission;
  }
  *out = history;
  rc = 0;
out_free:
  free(a);
  if (rc)
    cmb_history_release(&history);
  return rc;
}

int cmb_history_build(const cmb_cosmology_t *cosmology, size_t count,
		      cmb_history_t *out)
{
  return build_history(cosmology, 0., -1., 0., count,
		       policy_constants.cmb_history.initial_recombination_a, 0,
		       NULL, default_tanh_width, 0., 0, NULL, NULL, out);
}

int cmb_history_build_early(const cmb_cosmology_t *cosmology, size_t count,
			    double initial_a, size_t early_count,
			    cmb_history_t *out)
{
  if (!(initial_a >= policy_constants.cmb_history.minimum_initial_a &&
	initial_a < policy_constants.cmb_history.initial_recombination_a) ||
      !early_count)
    return 1;
  return build_history(cosmology, 0., -1., 0., count, initial_a, early_count,
		       NULL, default_tanh_width, 0., 0, NULL, NULL, out);
}

int camb_cmb_history_build_cpl(const cmb_cosmology_t *cosmology, double w0,
			       double wa, size_t count, double initial_a,
			       size_t early_count, cmb_history_t *out)
{
  return build_history(cosmology, 0., w0, wa, count, initial_a, early_count,
		       NULL, default_tanh_width, 0., 0, NULL, NULL, out);
}

int camb_cmb_history_build_curved(const cmb_cosmology_t *cosmology, double omk,
				  double w0, double wa, size_t count,
				  const camb_exp_reionization_t *profile,
				  cmb_history_t *out)
{
  return camb_cmb_history_build_curved_early(cosmology, omk, w0, wa, count, 0.,
					     0, profile, out);
}

int camb_cmb_history_build_curved_early(const cmb_cosmology_t *cosmology,
					double omk, double w0, double wa,
					size_t count, double initial_a,
					size_t early_count,
					const camb_exp_reionization_t *profile,
					cmb_history_t *out)
{
  return camb_cmb_history_build_reionization(cosmology, omk, w0, wa, count,
					     initial_a, early_count, profile,
					     0., 0., 0, NULL, NULL, out);
}

int camb_cmb_history_build_reionization(
    const cmb_cosmology_t *cosmology, double omk, double w0, double wa,
    size_t count, double initial_a, size_t early_count,
    const camb_exp_reionization_t *profile, double tanh_width,
    double fixed_redshift, int omit_helium_second,
    const camb_helium_reionization_t *helium_profile,
    const double *ionized_fraction, cmb_history_t *out)
{
  if (ionized_fraction &&
      !(*ionized_fraction >= 0. && *ionized_fraction <= 1.5))
    return 1;
  if (helium_profile &&
      (!(helium_profile->redshift >= 0.) || !(helium_profile->width > 0.) ||
       !isfinite(helium_profile->width) ||
       !(helium_profile->start_redshift >= helium_profile->redshift) ||
       !isfinite(helium_profile->start_redshift)))
    return 1;
  if (tanh_width == 0.)
    tanh_width = default_tanh_width;
  else if (profile || !(tanh_width >= .1 && tanh_width <= 3.))
    return 1;
  if (profile && (!(profile->completion_redshift >= 0. &&
		    profile->completion_redshift <
			policy_constants.cmb_history.reionization_max_z) ||
		  !(profile->power > 0.) || !isfinite(profile->power) ||
		  !(profile->smoothing_width >= 0.) ||
		  !isfinite(profile->smoothing_width)))
    return 1;
  if (!(fixed_redshift >= 0. &&
	fixed_redshift <= policy_constants.cmb_history.reionization_max_z) ||
      (profile && fixed_redshift > 0. &&
       fixed_redshift < profile->completion_redshift))
    return 1;
  return build_history(cosmology, omk, w0, wa, count, initial_a, early_count,
		       profile, tanh_width, fixed_redshift, omit_helium_second,
		       helium_profile, ionized_fraction, out);
}

int camb_cmb_history_build_exponential(const cmb_cosmology_t *cosmology,
				       double w0, double wa, size_t count,
				       double initial_a, size_t early_count,
				       const camb_exp_reionization_t *profile,
				       cmb_history_t *out)
{
  if (!profile ||
      !(profile->completion_redshift >= 0. &&
	profile->completion_redshift <
	    policy_constants.cmb_history.reionization_max_z) ||
      !(profile->power > 0.) || !isfinite(profile->power) ||
      !(profile->smoothing_width >= 0.) || !isfinite(profile->smoothing_width))
    return 1;
  return build_history(cosmology, 0., w0, wa, count, initial_a, early_count,
		       profile, default_tanh_width, 0., 0, NULL, NULL, out);
}

void cmb_history_release(cmb_history_t *history)
{
  free(history->thermo);
  free(history->background);
  *history = (cmb_history_t){0};
}
