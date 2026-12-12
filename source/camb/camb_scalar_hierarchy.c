/* Scalar hierarchy size and momentum transitions from CAMB 1.6.6,
 * equations.f90. Copyright 2000-2025 Antony Lewis and Anthony Challinor. */
#include <camb/camb_scalar_hierarchy.h>
#include <float.h>
#include <math.h>
#include <string.h>

enum { fluid_density, fluid_pressure, fluid_flux, fluid_shear, fluid_count };

static void layout(camb_scalar_state_t *e)
{
  e->massless_offset = SCALAR_PHOTON + e->photons + e->polarization;
  e->massive_offset = e->massless_offset + e->massless_count;
  e->correction_offset = e->massive_offset + e->resolved * e->multipoles;
  e->state_size = e->massive_fluid
		      ? e->massive_offset + fluid_count
		      : e->correction_offset +
			    (e->resolved < e->bins ? e->correction_count : 0);
}

/* Find the conformal age at which the species becomes nonrelativistic.
 * The moment cap depends on how far a wave has propagated by this time. */
static double age_at(const cmb_history_t *history, double a)
{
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
  double f = (a - axis[lo].a) / (axis[hi].a - axis[lo].a);
  return axis[lo].eta + f * (axis[hi].eta - axis[lo].eta);
}

static void massive_setup(camb_scalar_state_t *e, double q, double boost,
			  double limit)
{
  const camb_hierarchy_policy_t *policy = &policy_constants.camb_hierarchy;
  const cmb_history_t *history = e->history;
  double mass = e->mass;
  double radiation =
      history->summary.omega_gamma * (1. + e->massive_per_photon) +
      history->summary.omega_nu_massless;
  double early_adot = accepted_constants.units.hubble_100_km_s_mpc /
		      accepted_constants.late.light_km_s * sqrt(radiation);
  /* Resolve bins already becoming nonrelativistic near horizon entry.
   * For just one or two unresolved bins CAMB starts all of them. */
  for (size_t j = 0; j < e->bins; ++j) {
    if (e->nodes[j].q * q <= mass * early_adot)
      ++e->resolved;
    e->resolve_at[j] =
	policy->massive_resolution_am * e->nodes[j].q / (mass * boost);
  }
  if (e->bins - e->resolved <= policy->initial_unresolved_limit)
    e->resolved = e->bins;

  e->nonrelativistic_a = policy->nonrelativistic_am * boost / mass;
  double resolved_ell = round(policy->massive_horizon_fraction * q *
			      age_at(history, e->nonrelativistic_a) * boost);
  resolved_ell = fmax(policy->minimum_lmax, resolved_ell);
  double slow_ell =
      fmin(resolved_ell, round(policy->late_massive_lmax * boost));
  double fluid_ell = floor(policy->late_massive_lmax * boost);
  if (history->high_precision_transfer)
    fluid_ell *= policy->transfer_moment_factor;
  if (history->high_precision_transfer &&
      mass > policy->very_heavy_mass_ratio) {
    resolved_ell *= policy->very_heavy_multiplier;
    slow_ell *= policy->very_heavy_multiplier;
    fluid_ell *= policy->very_heavy_multiplier;
  }
  e->correction_count = (size_t)limit + 1;
  e->multipoles = (size_t)fmin(limit, resolved_ell) + 1;
  e->nonrelativistic_multipoles = (size_t)fmin(limit, slow_ell) + 1;
  e->late_multipoles = (size_t)fmin(limit, fluid_ell) + 1;

  double min_a = policy->massive_fluid_min_am * boost / mass;
  double scale_a = policy->massive_fluid_k_scale * e->k * boost * boost / mass;
  e->massive_fluid_a =
      history->integrate_massive || scale_a >= policy->massive_fluid_max_a
	  ? DBL_MAX
	  : fmax(min_a, scale_a);
}

/* CAMB GaugeInterface_EvolveScal hierarchy selection for accurate
 * polarization, reionization and matter transfers. Keep enough photon
 * moments for callers requesting the full Flow photon sample. */
int camb_scalar_hierarchy_setup(camb_scalar_state_t *e,
				const cmb_cosmology_t *cosmology)
{
  const cmb_history_t *history = e->history;
  double curvature = history->spatial_curvature;
  double q = sqrt(fmax(0., e->k * e->k + curvature));
  const camb_hierarchy_policy_t *policy = &policy_constants.camb_hierarchy;
  double boost =
      fmin(CAMB_MAX_BOOST, fmax(CAMB_MIN_BOOST, cosmology->accuracy));
  double temperature = round(policy->photon_lmax * boost),
	 polarization = temperature;
  int heavy = e->mass > policy->heavy_mass_ratio;
  double massive_limit =
      heavy ? policy->heavy_massive_lmax : policy->massive_lmax;
  if (history->high_precision_transfer)
    massive_limit = CAMB_TRANSFER_MASSIVE_LMAX;
  double massive = e->bins ? round(massive_limit * boost) : 0.;
  double massless = round(
      (heavy ? policy->heavy_massless_lmax : policy->neutrino_lmax) * boost);
  if (q < policy->large_scale_q) {
    double photon_base =
	fmin(CAMB_LARGE_SCALE_PHOTON_LMAX, round(policy->photon_q_scale * q));
    double neutrino_base = fmin(policy->large_scale_neutrino_lmax,
				round(policy->neutrino_q_scale * q));
    double base = fmax(policy->minimum_lmax, round(photon_base * boost));
    temperature = CAMB_T_REION_FACTOR * base;
    polarization = CAMB_E_REION_FACTOR * base;
    massless =
	fmax(massive, fmax(policy->minimum_lmax, round(neutrino_base * boost)));
  }
  if (history->high_precision_transfer)
    massless = round(CAMB_TRANSFER_MASSLESS_LMAX * boost);
  temperature = fmax(CAMB_PHOTON_MULTIPOLE_COUNT - 1, temperature);
  polarization = fmax(CAMB_PHOTON_MULTIPOLE_COUNT - 1, polarization);
  if (curvature > 0.) {
    /* Closed harmonics stop at ell = nu-1. */
    double last = round(q / sqrt(curvature)) - 1.;
    temperature = fmin(temperature, last);
    polarization = fmin(polarization, last);
    massive = fmin(massive, last);
    massless = fmin(massless, last);
  }
  e->photons = (size_t)temperature + 1;
  e->polarization = (size_t)polarization - 1;
  e->massless_count = (size_t)massless + 1;
  if (e->bins)
    massive_setup(e, q, boost, massive);
  e->fluid_time =
      fmax(policy->fluid_k_eta, massless - policy->fluid_ell_margin) / e->k;
  layout(e);
  if (e->state_size > SCALAR_MAX_STATE ||
      e->correction_count > e->massless_count)
    return 1;

  e->photon_stop = e->massless_stop = DBL_MAX;
  if (history->radiation == CAMB_RADIATION_FULL)
    return 0;

  /* Premature streaming affects baryon acoustic modes in transfer-only
   * runs. Keep radiation active through at least the boost-2 transition. */
  if (history->high_precision_transfer)
    boost = fmax(boost, policy->transfer_min_streaming_boost);

  /* End of last scattering from integrated visibility, with the
   * optical depth of reionization removed. The neutrino hierarchy can
   * also be dropped once the background is well into matter domination. */
  double end = DBL_MAX, domination = DBL_MAX;
  double target =
      history->reionization_tau - log(policy->end_visibility_fraction);
  double a_dom =
      policy->matter_domination_ratio * boost *
      (history->summary.omega_gamma + history->summary.omega_nu_massless) /
      (cosmology->omega_b + cosmology->omega_c);
  for (size_t i = 0; i < history->count; ++i) {
    const late_point_t *point = history->background + i;
    if (point->a > a_dom && domination == DBL_MAX)
      domination = point->eta;
    if (history->thermo[i].tau <= target) {
      end = point->eta;
      break;
    }
  }
  e->massless_stop =
      fmax(policy->streaming_k_eta * boost / e->k, fmin(end, domination));
  if (end < DBL_MAX && (history->radiation == CAMB_RADIATION_TRANSFER ||
			e->k > policy->photon_streaming_k * boost))
    e->photon_stop = fmax(policy->streaming_k_eta / e->k, end) * boost;
  return 0;
}

static double density_ratio(const camb_scalar_state_t *e,
			    const late_point_t *point)
{
  double massless =
      e->history->summary.omega_nu_massless / e->history->summary.omega_gamma;
  return (point->rho_nu / point->rho_gamma - massless) / e->massive_per_photon;
}

void camb_scalar_massive_background(const camb_scalar_state_t *e,
				    const late_point_t *left, double fraction,
				    double *density, double *w)
{
  double rho = density_ratio(e, left);
  double pressure = left->p_nu / left->rho_gamma;
  double next_pressure = left[1].p_nu / left[1].rho_gamma;
  double massless =
      e->history->summary.omega_nu_massless / e->history->summary.omega_gamma;
  *density = rho + fraction * (density_ratio(e, left + 1) - rho);
  *w = (pressure + fraction * (next_pressure - pressure) - massless / 3.) /
       (e->massive_per_photon * *density);
}

static void write_fluid(double *y, camb_neutrino_fluid_t f)
{
  y[fluid_density] = f.density;
  y[fluid_pressure] = f.pressure;
  y[fluid_flux] = f.flux;
  y[fluid_shear] = f.shear;
}

static int start_fluid(camb_scalar_state_t *e, const late_point_t *point,
		       double *y)
{
  camb_neutrino_fluid_t f;
  if (camb_neutrino_fluid_start(e->nodes, e->bins, y + e->massive_offset,
				e->multipoles, e->mass, point->a,
				density_ratio(e, point), &f, &e->closure))
    return 1;
  e->massive_fluid = 1;
  layout(e);
  write_fluid(y + e->massive_offset, f);
  return 0;
}

/* Transitions can both add and remove moments. Use the old layout as
 * the source for every copy so a new bin can never overwrite its seed. */
static void repack(const camb_scalar_state_t *old, const camb_scalar_state_t *e,
		   double *y)
{
  double previous[SCALAR_MAX_STATE];
  memcpy(previous, y, old->state_size * sizeof *y);
  memcpy(y + e->massless_offset, previous + old->massless_offset,
	 e->massless_count * sizeof *y);
  if (e->massive_fluid) {
    memcpy(y + e->massive_offset, previous + old->massive_offset,
	   fluid_count * sizeof *y);
    return;
  }
  for (size_t j = 0; j < e->resolved; ++j) {
    double *bin = y + e->massive_offset + j * e->multipoles;
    if (j < old->resolved) {
      size_t count =
	  old->multipoles < e->multipoles ? old->multipoles : e->multipoles;
      memcpy(bin, previous + old->massive_offset + j * old->multipoles,
	     count * sizeof *y);
      memset(bin + count, 0, (e->multipoles - count) * sizeof *y);
    } else {
      double ratio = e->mass / e->nodes[j].q;
      double correction = .5 * ratio * ratio;
      for (size_t ell = 0; ell < e->multipoles; ++ell)
	bin[ell] = previous[old->massless_offset + ell] +
		   correction * previous[old->correction_offset + ell];
    }
  }
  if (e->resolved < e->bins)
    memcpy(y + e->correction_offset, previous + old->correction_offset,
	   e->correction_count * sizeof *y);
}

int camb_scalar_hierarchy_switch(camb_scalar_state_t *e, size_t index,
				 double *y)
{
  const late_point_t *point = e->history->background + index;
  double eta = point->eta, a = point->a;
  int fluid = !e->neutrino_fluid && !e->no_massless && eta >= e->fluid_time;
  int photons = !e->no_photons && !e->tight && eta >= e->photon_stop;
  int massless = !e->no_massless && eta >= e->massless_stop;
  int slow = e->bins && !e->nonrelativistic && a >= e->nonrelativistic_a;
  int resolve = e->resolved < e->bins && a >= e->resolve_at[e->resolved];
  if (fluid || photons || massless || slow || resolve) {
    camb_scalar_state_t old = *e;
    if (fluid || massless || slow)
      e->resolved = e->bins;
    while (e->resolved < e->bins && a >= e->resolve_at[e->resolved])
      ++e->resolved;
    if (fluid) {
      e->neutrino_fluid = 1;
      e->multipoles = e->late_multipoles;
    }
    if (slow) {
      e->nonrelativistic = 1;
      if (!e->neutrino_fluid)
	e->multipoles = e->nonrelativistic_multipoles;
    }
    if (fluid || massless)
      e->massless_count = CAMB_RADIATION_LOW_MOMENTS;
    if (massless)
      e->no_massless = 1;
    if (photons) {
      e->no_photons = 1;
      e->photons = CAMB_RADIATION_LOW_MOMENTS;
      e->polarization = 1;
    }
    layout(e);
    if (e->state_size > SCALAR_MAX_STATE)
      return 1;
    repack(&old, e, y);
  }
  if (e->bins && !e->massive_fluid && a >= e->massive_fluid_a)
    return start_fluid(e, point, y);
  return 0;
}

static camb_neutrino_multipoles_t moments(const double *y, const double *dy,
					  size_t index)
{
  return (camb_neutrino_multipoles_t){y[index], y[index + 1], y[index + 2],
				      dy ? dy[index + 2] : 0.};
}

int camb_scalar_massive_stress(const camb_scalar_state_t *e, double a,
			       double hubble, double density, double w,
			       const double *y, const double *dy,
			       camb_neutrino_stress_t *stress)
{
  if (e->massive_fluid) {
    const double *state = y + e->massive_offset;
    /* Fluid variables are normalized to the evolving massive density.
     * Return the common relativistic normalization used for all sources. */
    *stress = (camb_neutrino_stress_t){
	.density = density * state[fluid_density],
	.pressure = density * state[fluid_pressure],
	.flux = density * state[fluid_flux],
	.shear = density * state[fluid_shear],
    };
    if (dy)
      stress->shear_dot = density * dy[e->massive_offset + fluid_shear] +
			  hubble * (1. - 3. * w) * stress->shear;
    return 0;
  }
  camb_neutrino_multipoles_t bins[CAMB_NEUTRINO_MAX_BINS], massless = {0},
							   correction = {0};
  for (size_t j = 0; j < e->resolved; ++j)
    bins[j] = moments(y, dy, e->massive_offset + j * e->multipoles);
  if (e->resolved < e->bins) {
    massless = moments(y, dy, e->massless_offset);
    correction = moments(y, dy, e->correction_offset);
  }
  return camb_neutrino_stress(e->nodes, e->bins, bins, e->resolved, &massless,
			      &correction, e->mass, a, hubble, stress);
}

int camb_scalar_massive_rhs(const camb_scalar_state_t *e,
			    const camb_neutrino_mode_t *mode,
			    const camb_scalar_metric_t *metric, double a,
			    double hubble, double w, const double *y,
			    double *dy)
{
  if (e->massive_fluid) {
    const double *state = y + e->massive_offset;
    camb_neutrino_fluid_t f = {state[fluid_density], state[fluid_pressure],
			       state[fluid_flux], state[fluid_shear]},
			  derivative;
    if (camb_neutrino_fluid_rhs(mode, &f, &e->closure, a, w, hubble,
				metric->expansion, metric->shear, &derivative))
      return 1;
    write_fluid(dy + e->massive_offset, derivative);
    return 0;
  }
  for (size_t j = 0; j < e->resolved; ++j) {
    size_t index = e->massive_offset + j * e->multipoles;
    double speed = 1. / hypot(1., a * e->mass / e->nodes[j].q);
    if (camb_neutrino_rhs(mode, speed, metric->expansion, metric->shear,
			  y + index, e->multipoles, dy + index))
      return 1;
  }
  if (e->resolved < e->bins)
    return camb_neutrino_correction_rhs(
	mode, a, y + e->massless_offset, y + e->correction_offset,
	e->correction_count, dy + e->correction_offset);
  return 0;
}
