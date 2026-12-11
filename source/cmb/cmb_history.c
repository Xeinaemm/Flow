#include <cmb/cmb_history.h>
#include <camb/camb_integrator.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <equations.h>
#include <late_model.h>
#include <flow_real.h>
#include <recombination.h>
#include <stdlib.h>

real_t cmb_history_age_at(const cmb_history_t *history, real_t a)
{
  if (!history || !history->background || !history->count || !real_isfinite(a))
    return NAN;
  const late_point_t *axis = history->background;
  size_t lo = 0, hi = history->count - 1;
  if (a >= axis[hi].a)
    return axis[hi].eta;
  if (a <= axis[lo].a)
    return axis[lo].eta;
  while (hi > lo + 1) {
    size_t mid = lo + (hi - lo) / 2;
    if (axis[mid].a < a)
      lo = mid;
    else
      hi = mid;
  }
  real_t f = (a - axis[lo].a) / (axis[hi].a - axis[lo].a);
  return equation_hermite(
      axis[hi].a - axis[lo].a, f, axis[lo].eta, axis[hi].eta,
      REAL_C(1.) / (axis[lo].a * axis[lo].conformal_hubble),
      REAL_C(1.) / (axis[hi].a * axis[hi].conformal_hubble));
}

/* CAMB 1.6.6 GetTauStart and Thermo_Init. Set the logarithmic grid from
 * the highest physical k, then find the visibility events on that grid.
 * Sampling the opacity spline here keeps the output history independent
 * of the spacing used for the hierarchy switches. */
int cmb_history_set_mode_range(cmb_history_t *history, real_t k_max,
			       real_t accuracy)
{
  if (!history || history->count < 2 || !history->background ||
      !history->thermo || !history->opacity_curvature ||
      history->neutrino_count > CAMB_MAX_NU_STATES ||
      !(accuracy >= CAMB_MIN_BOOST && accuracy <= CAMB_MAX_BOOST) ||
      !real_isfinite(k_max) || !(k_max > 0.))
    return 1;
  real_t start = real_fmin(policy_constants.cmb_history.initial_eta_limit,
			   policy_constants.cmb_history.initial_k_eta / k_max);
  real_t radiation =
      history->summary.omega_gamma * (1. + history->massive_per_photon) +
      history->summary.omega_nu_massless;
  real_t a_dot = equation_hubble100_over_c() * real_sqrt(radiation);
  for (unsigned i = 0; i < history->neutrino_count; ++i)
    start =
	real_fmin(start, policy_constants.cmb_history.initial_mass_temperature /
			     (a_dot * history->neutrinos[i].mass_ratio));
  real_t reference = policy_constants.cmb_history.thermal_reference_today;
  real_t nominal = policy_constants.cmb_history.thermal_reference_start;
  real_t first = policy_constants.cmb_history.thermal_start_margin * start;
  real_t today = history->background[history->count - 1].eta;
  if (!(first > 0. && today > first && history->background[0].eta > 0.))
    return 1;
  real_t nodes = real_round(
      policy_constants.cmb_history.thermal_reference_count *
      real_log(reference / start) / real_log(reference / nominal) * accuracy);
  if (!(real_isfinite(nodes) && nodes > 1.))
    return 1;
  camb_thermal_times_t times = {
      .first = first, .log_step = real_log(today / first) / (nodes - 1.)};
  real_t peak = 0., integral = 0.;
  size_t cell = 0;
  for (size_t j = 0; j < (size_t)nodes; ++j) {
    real_t eta = first * real_exp(j * times.log_step);
    if (eta < history->background[0].eta)
      continue;
    while (cell + 1 < history->count && history->background[cell + 1].eta < eta)
      ++cell;
    if (cell + 1 == history->count ||
	history->background[cell].a >
	    policy_constants.cmb_history.reionization_start_a)
      break;
    real_t width =
	history->background[cell + 1].eta - history->background[cell].eta;
    real_t offset = eta - history->background[cell].eta;
    real_t fraction = offset / width;
    real_t opacity = cmb_opacity_at(history, cell, fraction, NULL);
    real_t tau = cmb_depth_at(history, cell, fraction, opacity);
    /* Remove attenuation after recombination in the cumulative visibility. */
    real_t visibility =
	opacity * real_exp(history->reionization_start_tau - tau);
    integral += visibility * eta * times.log_step;
    if (!times.start &&
	integral >
	    policy_constants.camb_sampling.start_visibility_fraction / accuracy)
      times.start = policy_constants.camb_sampling.start_margin * eta;
    if (visibility > peak) {
      peak = visibility;
      times.peak = eta;
    }
    if (integral > policy_constants.camb_hierarchy.end_visibility_fraction) {
      times.end = eta;
      break;
    }
  }
  if (!(times.peak > 0. && times.end > times.peak))
    return 1;
  history->times = times;
  return 0;
}

static real_t visibility_slope(const cmb_history_t *history, size_t i,
			       real_t fraction)
{
  real_t derivative;
  real_t opacity = cmb_opacity_at(history, i, fraction, &derivative);
  return equation_visibility_slope(opacity, derivative);
}

real_t cmb_recombination_peak(const cmb_history_t *history)
{
  real_t peak = 0.;
  size_t best = 0;

  if (!history || !history->background || !history->thermo)
    return 0.;
  if (history->times.peak > 0.)
    return history->times.peak;
  for (size_t i = 0; i < history->count; ++i) {
    const thermo_point_t *point = history->thermo + i;
    if (point->a > policy_constants.cmb_history.reionization_start_a)
      break;
    if (point->visibility_mpc_inv > peak) {
      peak = point->visibility_mpc_inv;
      best = i;
    }
  }
  if (peak == 0.)
    return 0.;
  real_t eta = history->background[best].eta;
  if (!history->opacity_curvature || !best || best + 1 == history->count)
    return eta;

  /* The transmission is positive here. Divide it out before finding g'=0. */
  size_t i = visibility_slope(history, best, 0.) < 0. ? best - 1 : best;
  if (visibility_slope(history, i, 0.) < 0. ||
      visibility_slope(history, i, 1.) > 0.)
    return eta;
  real_t lo = 0., hi = 1.;
  for (size_t j = 0; j < policy_constants.cmb_history.event_bisections; ++j) {
    real_t mid = .5 * (lo + hi);
    if (visibility_slope(history, i, mid) > 0.)
      lo = mid;
    else
      hi = mid;
  }
  return equation_linear(history->background[i].eta,
			 history->background[i + 1].eta, .5 * (lo + hi));
}

static void history_grid(real_t *a, size_t count, size_t split)
{
  const real_t initial_a = policy_constants.cmb_history.initial_recombination_a;
  real_t first = real_log(initial_a);
  real_t start = real_log(policy_constants.cmb_history.reionization_start_a);

  for (size_t i = 1; i < split; ++i)
    a[i] = real_exp(first + (start - first) * (real_t)i / (real_t)split);
  for (size_t i = split + 1; i + 1 < count; ++i)
    a[i] =
	real_exp(start * (real_t)(count - 1 - i) / (real_t)(count - 1 - split));
  a[0] = initial_a;
  a[split] = policy_constants.cmb_history.reionization_start_a;
  a[count - 1] = 1.;
}

struct recombination_angle_context {
  const cmb_cosmology_t *cosmology;
  real_t omk, w0, wa;
};

/** Evaluate the thermal-history acoustic angle at trial H0. */
static int recombination_angle_at_hubble(const void *context, real_t hubble,
					 real_t *angle)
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
  return !real_isfinite(*angle) || !(*angle > 0.);
}

int camb_hubble_from_theta_star(const cmb_cosmology_t *cosmology, real_t omk,
				real_t w0, real_t wa, real_t theta,
				real_t *hubble)
{
  if (!cosmology)
    return 1;
  const struct recombination_angle_context context = {cosmology, omk, w0, wa};

  return camb_hubble_from_angle(recombination_angle_at_hubble, &context, theta,
				hubble);
}

static const real_t default_tanh_width = .5;

/** Return the additional electron fraction per helium atom. */
static real_t second_helium_fraction(real_t z,
				     const camb_helium_reionization_t *profile)
{
  if (!profile || z >= profile->start_redshift)
    return 0.;
  return .5 * (1. + real_tanh((profile->redshift - z) / profile->width));
}

typedef struct {
  const late_model_t *model;
  const camb_exp_reionization_t *exponential;
  const camb_helium_reionization_t *helium;
  real_t helium_ratio, fraction, tanh_width, opacity_today;
  real_t midpoint, start, center, width;
} reionization_t;

/* CAMB's tanh uses y=(1+z)^(3/2), exponential uses z directly. */
static void reionization_window(reionization_t *window, real_t redshift)
{
  const camb_exp_reionization_t *profile = window->exponential;
  window->midpoint = redshift;
  if (profile) {
    real_t tail =
	real_log(policy_constants.cmb_history.exp_reionization_extent_norm);
    window->center = profile->completion_redshift;
    window->width = redshift - window->center;
    window->start =
	window->width > 0.
	    ? window->center +
		  window->width *
		      real_pow(tail / real_log(2.), REAL_C(1.) / profile->power)
	    : window->center;
  } else {
    real_t root = real_sqrt(1. + redshift);
    window->center = root * root * root;
    window->width = policy_constants.cmb_history.reionization_width_factor *
		    root * window->tanh_width;
    window->start = equation_reionization_start_z(redshift, window->tanh_width);
  }
}

/** TBaseTauWithHeReionization.x_e, including the second helium electron.
 * CAMB passes zero residual for its optical-depth solve and the nonzero
 * recombination value at the start of the window for the actual history. */
static real_t reionization_electrons(const reionization_t *window, real_t z,
				     real_t residual)
{
  const camb_exp_reionization_t *profile = window->exponential;
  real_t hydrogen = 1.;
  if (profile) {
    real_t dz = z - window->center;
    if (dz > policy_constants.cmb_history.exp_reionization_offset_min) {
      real_t smoothing = dz * dz / (dz * dz + profile->smoothing_width);
      hydrogen = window->width > 0.
		     ? real_exp(-real_log(2.) *
				real_pow(dz / window->width, profile->power) *
				smoothing)
		     : 0.;
    }
  } else {
    real_t u = 1. + z;
    hydrogen =
	.5 *
	(1. + real_tanh((window->center - u * real_sqrt(u)) / window->width));
  }
  return residual + hydrogen * (window->fraction - residual) +
	 window->helium_ratio * second_helium_fraction(z, window->helium);
}

static real_t reionization_depth_dz(const void *context, real_t z)
{
  const reionization_t *window = context;
  return reionization_electrons(window, z, 0.) * window->opacity_today *
	 late_deta_da(window->model, equation_scale_factor(z));
}

static int solve_reionization(reionization_t *window, real_t target,
			      real_t fixed_redshift, real_t *tau)
{
  real_t low =
      window->exponential ? window->exponential->completion_redshift : 0.;
  real_t high = policy_constants.cmb_history.reionization_max_z;
  for (size_t iteration = 0;
       iteration < policy_constants.cmb_history.reionization_iterations;
       ++iteration) {
    real_t z = fixed_redshift > 0. ? fixed_redshift : .5 * (low + high);
    reionization_window(window, z);
    if (!real_isfinite(window->start))
      return 1;
    real_t depth = camb_romberg(
	reionization_depth_dz, window, 0., window->start,
	policy_constants.cmb_history.reionization_integral_tolerance,
	CAMB_ROMBERG_MAX, 0);
    if (!real_isfinite(depth) || depth < 0.)
      return 1;
    if (fixed_redshift > 0. ||
	real_fabs(depth - target) <=
	    policy_constants.cmb_history.reionization_tau_tolerance) {
      *tau = depth;
      return 0;
    }
    if (depth < target)
      low = z;
    else
      high = z;
  }
  return 1;
}

/** Replace only the free electrons. The pre-reionization gas pressure and
 * the independently derived photon decoupling and drag epochs stay fixed. */
static int apply_reionization(const reionization_t *window, real_t helium_y,
			      const real_t *a, cmb_history_t *history)
{
  size_t count = history->count, start = 0;
  thermo_point_t *thermo = history->thermo;
  real_t start_a = equation_scale_factor(window->start);
  while (start < count && a[start] <= start_a)
    ++start;
  if (!start || start >= count)
    return 1;
  real_t residual = thermo[start - 1].xe;
  real_t weight = (start_a - a[start - 1]) / (a[start] - a[start - 1]);
  residual += weight * (thermo[start].xe - residual);

  real_t *values = malloc(2 * count * sizeof *values);
  if (!values)
    return 1;
  real_t *xe = values, *tb = values + count;
  for (size_t i = 0; i < count; ++i) {
    xe[i] = i < start ? thermo[i].xe
		      : reionization_electrons(window, equation_redshift(a[i]),
					       residual);
    tb[i] = thermo[i].baryon_temperature;
  }
  real_t initial_depth = thermo[start - 1].tau;
  int rc = camb_late_thermodynamics_model(window->model, helium_y, a, xe, tb,
					  count, history->background, thermo);
  free(values);
  if (!rc) {
    history->reionization_start_tau = thermo[start - 1].tau;
    real_t end_z = window->exponential
		       ? window->center
		       : real_fmax(0., 2. * window->midpoint - window->start);
    history->reionization_start_eta = cmb_history_age_at(history, start_a);
    history->reionization_end_eta =
	cmb_history_age_at(history, equation_scale_factor(end_z));
    history->reionization_redshift = window->midpoint;
    history->reionization_excess_tau = thermo[start - 1].tau - initial_depth;
  }
  return rc;
}

/** Evaluate both sound horizons and the transverse distance at the
 * continuous RECFAST redshifts, independent of the requested output grid. */
static int recombination_scales(cmb_history_t *history,
				const late_model_t *model, real_t omk,
				const camb_recfast_epochs_t *epochs)
{
  camb_background_distances_t star, drag;
  if (late_model_distances(model, omk, epochs->z_star, &star) ||
      late_model_distances(model, omk, epochs->z_drag, &drag) ||
      !(star.transverse_mpc > 0.))
    return 1;
  history->recombination_z_star = epochs->z_star;
  history->recombination_z_drag = epochs->z_drag;
  history->recombination_r_star_mpc = star.sound_horizon_mpc;
  history->recombination_r_drag_mpc = drag.sound_horizon_mpc;
  history->recombination_distance_star_mpc = star.transverse_mpc;
  history->recombination_k_d_mpc_inv = epochs->k_d_mpc_inv;
  history->recombination_theta_d =
      pi / (epochs->k_d_mpc_inv * star.transverse_mpc);
  history->recombination_theta_star =
      star.sound_horizon_mpc / star.transverse_mpc;
  return 0;
}

/* CAMB ThermoData forms the adiabatic baryon pressure perturbation from
 * the residual (pre-reionization) ionization fraction. A late reionization
 * profile changes Thomson drag, but does not instantaneously heat this gas. */
static int baryon_pressure(const cmb_cosmology_t *cosmology,
			   cmb_history_t *history)
{
  const real_t thermal = equation_baryon_thermal_factor();
  const real_t neutral =
      equation_neutral_particles_per_nucleon(cosmology->helium_y);
  const real_t hydrogen = hydrogen_mass_fraction(cosmology->helium_y);
  real_t cmb = cosmology->temperature;
  real_t compton =
      equation_compton_temperature_prefactor() *
      real_pow(cmb,
	       accepted_constants.cosmology.blackbody_energy_temperature_power);
  for (size_t i = 0; i < history->count; ++i) {
    const thermo_point_t *gas = history->thermo + i;
    const late_point_t *point = history->background + i;
    real_t a = point->a, a2 = a * a;
    real_t electrons = hydrogen * gas->xe;
    real_t particles = neutral + electrons;
    real_t temperature = gas->baryon_temperature;
    real_t lag = cmb - a * temperature;
    /* CAMB's pressure closure starts with adiabatic cooling. Add Compton
     * exchange only when the temperature difference is resolved. */
    real_t derivative = -2. * temperature;
    if (lag > policy_constants.cmb_history.gas_temperature_lag_k) {
      real_t hubble = equation_hubble_per_second(point->hubble);
      real_t coupling = compton * (electrons / particles) / (a2 * a2 * hubble);
      derivative += coupling * (lag / a);
    }
    real_t cs2 = thermal * particles * (temperature - derivative / 3.);
    if (!real_isfinite(cs2) || cs2 < 0.)
      return 1;
    history->baryon_sound_speed2[i] = cs2;
  }
  return 0;
}

/** Fit thermodynamic coefficients once for all wavenumbers. The pressure
 * spline uses pre-reionization electrons, opacity includes reionization. */
static int thermal_splines(cmb_history_t *history)
{
  const size_t count = history->count;
  history->opacity_curvature =
      malloc(count * sizeof *history->opacity_curvature);
  history->sound_curvature = malloc(count * sizeof *history->sound_curvature);
  history->opacity_ddot = malloc(count * sizeof *history->opacity_ddot);
  history->opacity_ddot_curvature =
      malloc(count * sizeof *history->opacity_ddot_curvature);
  if (!history->opacity_curvature || !history->sound_curvature ||
      !history->opacity_ddot || !history->opacity_ddot_curvature)
    return 1;
  real_t *eta = malloc(3 * count * sizeof *eta);
  if (!eta)
    return 1;
  real_t *opacity = eta + count;
  for (size_t i = 0; i < count; ++i) {
    eta[i] = history->background[i].eta;
    opacity[i] = history->thermo[i].opacity_mpc_inv;
  }
  int rc =
      camb_natural_spline(eta, opacity, count, history->opacity_curvature) ||
      camb_natural_spline(eta, history->baryon_sound_speed2, count,
			  history->sound_curvature);
  /* CAMB's splder is applied twice to dotmu. Directly using the fitted
   * curvatures here gives only second-order accuracy in the quadrupole. */
  if (!rc) {
    real_t *slope = opacity + count;
    camb_spline_slopes(eta, opacity, history->opacity_curvature, count, slope);
    rc = camb_natural_spline(eta, slope, count, opacity);
    if (!rc) {
      camb_spline_slopes(eta, slope, opacity, count, history->opacity_ddot);
      rc = camb_natural_spline(eta, history->opacity_ddot, count,
			       history->opacity_ddot_curvature);
    }
  }
  free(eta);
  return rc;
}

/* Keep the density and pressure of each thermal population for its
 * own fluid transition. A single total rho_nu does not fix those ratios. */
static int neutrino_history(const late_model_t *model, const real_t *a,
			    cmb_history_t *history)
{
  real_t total = 0.;
  history->neutrino_count = model->neutrinos.count;
  for (unsigned i = 0; i < history->neutrino_count; ++i)
    total += model->relativistic_density[i];
  history->massive_per_photon = total / model->s.omega_gamma;
  for (unsigned i = 0; i < history->neutrino_count; ++i) {
    cmb_massive_state_t *group = &history->neutrinos[i];
    group->mass_ratio = model->mass_ratio[i];
    group->weight = model->relativistic_density[i] / total;
    group->thermal = calloc(history->count, sizeof *group->thermal);
    if (!group->thermal)
      return 1;
    for (size_t j = 0; j < history->count; ++j) {
      cmb_massive_thermal_t *entry = &group->thermal[j];
      late_neutrino_thermal(model, a[j] * group->mass_ratio, &entry->density,
			    &entry->pressure);
    }
  }
  return 0;
}

static int build_history(const cmb_cosmology_t *cosmology, real_t omk,
			 real_t w0, real_t wa, size_t count, real_t initial_a,
			 size_t early_count,
			 const camb_exp_reionization_t *profile,
			 real_t tanh_width, real_t fixed_redshift,
			 int omit_helium_second,
			 const camb_helium_reionization_t *helium_profile,
			 const real_t *ionized_fraction, cmb_history_t *out)
{
  const real_t helium_center =
      policy_constants.cmb_history.helium_second_transition_z;
  const real_t helium_width =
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
  camb_recfast_epochs_t epochs;
  size_t total;
  real_t *a;
  int rc = 1;

  if (!out || !cosmology || count < 3 || !real_isfinite(omk) ||
      count > LATE_BG_MAX_NODES || early_count > LATE_BG_MAX_NODES - count ||
      !(cosmology->tau >= 0. && cosmology->tau < 1.) || !real_isfinite(w0) ||
      !real_isfinite(wa) || !(w0 + wa <= 0.) ||
      (early_count &&
       !(initial_a >= policy_constants.cmb_history.minimum_initial_a &&
	 initial_a < policy_constants.cmb_history.initial_recombination_a)))
    return 1;
  total = count + early_count;
  late = (late_cosmology_t){
      cosmology->hubble,      cosmology->omega_b, cosmology->omega_c,
      cosmology->temperature, cosmology->neff,	  cosmology->sum_mnu,
  };
  if (late_model_init_neutrinos(&late, sizeof late, omk, w0, wa,
				cmb_neutrino_settings(cosmology), &model))
    return 1;
  history.spatial_curvature =
      equation_spatial_curvature(cosmology->hubble, omk);
  history.dynamical_dark_energy = w0 != -1. || wa != 0.;
  history.dark_energy_w0 = w0;
  history.dark_energy_wa = wa;
  history.count = total;
  history.background = calloc(total, sizeof *history.background);
  history.thermo = calloc(total, sizeof *history.thermo);
  history.baryon_sound_speed2 =
      malloc(total * sizeof *history.baryon_sound_speed2);
  a = malloc(total * sizeof *a);
  if (!a || !history.background || !history.thermo ||
      !history.baryon_sound_speed2)
    goto out_free;
  history_grid(a + early_count, count, count / 2);
  if (early_count) {
    real_t log_start = real_log(initial_a);
    real_t log_span = real_log(
	policy_constants.cmb_history.initial_recombination_a / initial_a);

    a[0] = initial_a;
    for (size_t i = 1; i < early_count; ++i)
      a[i] = real_exp(log_start + log_span * (real_t)i / early_count);
  }
  if (neutrino_history(&model, a, &history) ||
      late_model_background(&model, omk, a, total, &history.summary,
			    history.background) ||
      camb_recfast_calculate(&model, cosmology->helium_y, cosmology->recfast, a,
			     total, history.background, history.thermo,
			     &epochs) ||
      recombination_scales(&history, &model, omk, &epochs))
    goto out_free;
  if (baryon_pressure(cosmology, &history))
    goto out_free;
  if (cosmology->tau > 0. || fixed_redshift > 0.) {
    real_t f_he = helium_to_hydrogen_number_ratio(cosmology->helium_y);
    reionization_t window = {
	.model = &model,
	.exponential = profile,
	.helium = helium_profile,
	.helium_ratio = f_he,
	.fraction = ionized_fraction ? *ionized_fraction : 1. + f_he,
	.tanh_width = tanh_width,
	.opacity_today =
	    equation_thomson_opacity_today(equation_hydrogen_density_today(
		cosmology->omega_b, cosmology->helium_y))};
    if (solve_reionization(&window, cosmology->tau, fixed_redshift,
			   &history.reionization_tau) ||
	apply_reionization(&window, cosmology->helium_y, a, &history))
      goto out_free;
  }
  if (thermal_splines(&history))
    goto out_free;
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
			    real_t initial_a, size_t early_count,
			    cmb_history_t *out)
{
  if (!(initial_a >= policy_constants.cmb_history.minimum_initial_a &&
	initial_a < policy_constants.cmb_history.initial_recombination_a) ||
      !early_count)
    return 1;
  return build_history(cosmology, 0., -1., 0., count, initial_a, early_count,
		       NULL, default_tanh_width, 0., 0, NULL, NULL, out);
}

int camb_cmb_history_build_cpl(const cmb_cosmology_t *cosmology, real_t w0,
			       real_t wa, size_t count, real_t initial_a,
			       size_t early_count, cmb_history_t *out)
{
  return build_history(cosmology, 0., w0, wa, count, initial_a, early_count,
		       NULL, default_tanh_width, 0., 0, NULL, NULL, out);
}

int camb_cmb_history_build_curved(const cmb_cosmology_t *cosmology, real_t omk,
				  real_t w0, real_t wa, size_t count,
				  const camb_exp_reionization_t *profile,
				  cmb_history_t *out)
{
  return camb_cmb_history_build_curved_early(cosmology, omk, w0, wa, count, 0.,
					     0, profile, out);
}

int camb_cmb_history_build_curved_early(const cmb_cosmology_t *cosmology,
					real_t omk, real_t w0, real_t wa,
					size_t count, real_t initial_a,
					size_t early_count,
					const camb_exp_reionization_t *profile,
					cmb_history_t *out)
{
  return camb_cmb_history_build_reionization(cosmology, omk, w0, wa, count,
					     initial_a, early_count, profile,
					     0., 0., 0, NULL, NULL, out);
}

int camb_cmb_history_build_reionization(
    const cmb_cosmology_t *cosmology, real_t omk, real_t w0, real_t wa,
    size_t count, real_t initial_a, size_t early_count,
    const camb_exp_reionization_t *profile, real_t tanh_width,
    real_t fixed_redshift, int omit_helium_second,
    const camb_helium_reionization_t *helium_profile,
    const real_t *ionized_fraction, cmb_history_t *out)
{
  if (ionized_fraction &&
      !(*ionized_fraction >= 0. &&
	*ionized_fraction <= policy_constants.cmb_history.max_ionized_fraction))
    return 1;
  if (helium_profile &&
      (!(helium_profile->redshift >= 0.) || !(helium_profile->width > 0.) ||
       !real_isfinite(helium_profile->width) ||
       !(helium_profile->start_redshift >= helium_profile->redshift) ||
       !real_isfinite(helium_profile->start_redshift)))
    return 1;
  if (tanh_width == 0.)
    tanh_width = default_tanh_width;
  else if (profile ||
	   !(tanh_width >= policy_constants.cmb_history.min_tanh_width &&
	     tanh_width <= policy_constants.cmb_history.max_tanh_width))
    return 1;
  if (profile && (!(profile->completion_redshift >= 0. &&
		    profile->completion_redshift <
			policy_constants.cmb_history.reionization_max_z) ||
		  !(profile->power > 0.) || !real_isfinite(profile->power) ||
		  !(profile->smoothing_width >= 0.) ||
		  !real_isfinite(profile->smoothing_width)))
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
				       real_t w0, real_t wa, size_t count,
				       real_t initial_a, size_t early_count,
				       const camb_exp_reionization_t *profile,
				       cmb_history_t *out)
{
  if (!profile ||
      !(profile->completion_redshift >= 0. &&
	profile->completion_redshift <
	    policy_constants.cmb_history.reionization_max_z) ||
      !(profile->power > 0.) || !real_isfinite(profile->power) ||
      !(profile->smoothing_width >= 0.) ||
      !real_isfinite(profile->smoothing_width))
    return 1;
  return build_history(cosmology, 0., w0, wa, count, initial_a, early_count,
		       profile, default_tanh_width, 0., 0, NULL, NULL, out);
}

void cmb_history_release(cmb_history_t *history)
{
  for (unsigned i = 0; i < history->neutrino_count; ++i)
    free(history->neutrinos[i].thermal);
  free(history->opacity_ddot_curvature);
  free(history->opacity_ddot);
  free(history->sound_curvature);
  free(history->opacity_curvature);
  free(history->baryon_sound_speed2);
  free(history->thermo);
  free(history->background);
  *history = (cmb_history_t){0};
}
