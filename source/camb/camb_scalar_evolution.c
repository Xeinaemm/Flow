#include <camb/camb_flat_projection.h>
#include <camb/camb_external_nonlinear.h>
#include <equations.h>
#include <camb/camb_integrator.h>
#include <camb/camb_lensing.h>
#include <camb/camb_matter.h>
#include <camb/camb_scalar_evolution.h>
#include <constants.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <threads.h>

enum {
  matter_size = 4,
  hierarchy_size = CAMB_PHOTON_MULTIPOLE_COUNT,
  momentum_count = 3,
  massless_offset = matter_size,
  massive_offset = massless_offset + hierarchy_size,
  dark_energy_offset = massive_offset + momentum_count * hierarchy_size,
  photon_offset = dark_energy_offset + 2,
  /* At boost 3 the reionization hierarchy reaches ell=96 for temperature
   * and ell=48 for polarization. E starts at ell=2. */
  max_state_size = photon_offset + 97 + 47,
};

struct evolution {
  const cmb_history_t *history;
  double k, mass, density_factor, ion_temperature_factor, massive_per_photon;
  camb_neutrino_node_t nodes[momentum_count];
  int tight, dark_energy_ppf;
  size_t multipoles;
  size_t photons, polarization, state_size;
};

/* CAMB GaugeInterface_EvolveScal hierarchy selection for accurate
 * polarization and reionization. Retain at least the standard Flow
 * hierarchy so callers requesting the first 17 photon moments still
 * receive evolved values. Closed harmonics stop at ell = nu-1. */
static void photon_hierarchy(struct evolution *e, double boost)
{
  double curvature = e->history->spatial_curvature;
  double q = sqrt(fmax(0., e->k * e->k + curvature));
  boost = fmin(3., fmax(1., boost));
  double temperature = round(11. * boost), polarization = temperature;
  if (q < .05) {
    double base = fmax(3., round(fmin(8., round(600. * q)) * boost));
    temperature = 4. * base;
    polarization = 2. * base;
  }
  temperature = fmax(hierarchy_size - 1, temperature);
  polarization = fmax(hierarchy_size - 1, polarization);
  if (curvature > 0.) {
    double last = round(q / sqrt(curvature)) - 1.;
    temperature = fmin(temperature, last);
    polarization = fmin(polarization, last);
  }
  e->photons = (size_t)temperature + 1;
  e->polarization = (size_t)polarization - 1;
  e->state_size = photon_offset + e->photons + e->polarization;
}

struct coefficients {
  camb_scalar_background_t background;
  double a, dark_energy_density, w;
};

static double blend(double start, double end, double fraction)
{
  return start + fraction * (end - start);
}

static double tight_polarization(const camb_scalar_metric_t *metric, double k,
				 double opacity, double opacity_dot)
{
  double rate = k / opacity;
  double slope = (opacity_dot / opacity) / opacity;

  return metric->photon_quadrupole * (.25 - 5. / 56. * rate * rate) -
	 metric->photon_quadrupole_dot / opacity *
	     (5. / 8. + 25. / 16. * slope);
}

static struct coefficients coefficients(const struct evolution *e, size_t i,
					double fraction)
{
  const late_point_t *left = e->history->background + i;
  const late_point_t *right = left + 1;
  const thermo_point_t *thermo = e->history->thermo + i;
  double a = blend(left->a, right->a, fraction);
  double factor = e->density_factor * a * a;
  double photon = factor * blend(left->rho_gamma, right->rho_gamma, fraction);
  double massless = photon * e->history->summary.omega_nu_massless /
		    e->history->summary.omega_gamma;
  double slope = (thermo[1].opacity_mpc_inv - thermo[0].opacity_mpc_inv) /
		 (right->eta - left->eta);
  double w =
      e->history->dynamical_dark_energy
	  ? e->history->dark_energy_w0 + e->history->dark_energy_wa * (1. - a)
	  : -1.;
  double dark = blend(left->rho_lambda, right->rho_lambda, fraction);

  return (struct coefficients){
      .a = a,
      .w = w,
      .dark_energy_density = factor * dark,
      .background =
	  {
	      .conformal_hubble = blend(left->conformal_hubble,
					right->conformal_hubble, fraction),
	      .cdm_density =
		  factor * blend(left->rho_c, right->rho_c, fraction),
	      .baryon_density =
		  factor * blend(left->rho_b, right->rho_b, fraction),
	      .photon_density = photon,
	      .massless_density = massless,
	      .baryon_sound_speed2 =
		  e->ion_temperature_factor *
		  blend(thermo[0].baryon_temperature,
			thermo[1].baryon_temperature, fraction),
	      .opacity = blend(thermo[0].opacity_mpc_inv,
			       thermo[1].opacity_mpc_inv, fraction),
	      .opacity_dot = slope,
	      .total_pressure =
		  photon / 3. +
		  factor *
		      (blend(left->p_nu, right->p_nu, fraction) + w * dark),
	  },
  };
}

static int rhs(const struct evolution *e, size_t index, double fraction,
	       const double *y, double *dy, camb_scalar_sample_t *sample)
{
  struct coefficients c = coefficients(e, index, fraction);
  double eta = blend(e->history->background[index].eta,
		     e->history->background[index + 1].eta, fraction);
  double curvature = e->history->spatial_curvature;
  double radial_inverse = 1. / eta;
  if (curvature != 0.) {
    double inverse_radius = sqrt(fabs(curvature));
    double chi = inverse_radius * eta;
    radial_inverse = inverse_radius / (curvature < 0. ? tanh(chi) : tan(chi));
  }
  camb_neutrino_mode_t mode = {e->k, curvature, radial_inverse};
  camb_scalar_matter_t matter = {y[0], y[1], y[2], y[3]}, matter_dot;
  camb_scalar_metric_t metric;
  camb_scalar_stress_t additional = {0};
  camb_neutrino_stress_t massive = {0};
  camb_neutrino_multipoles_t resolved[momentum_count];
  double normalization = 0., gamma_dot = 0.;

  if (e->mass > 0.) {
    for (size_t q = 0; q < momentum_count; ++q) {
      const double *bin = y + massive_offset + q * hierarchy_size;
      resolved[q] = (camb_neutrino_multipoles_t){bin[0], bin[1], bin[2], 0.};
    }
    if (camb_neutrino_stress(e->nodes, momentum_count, resolved, momentum_count,
			     NULL, NULL, e->mass, c.a,
			     c.background.conformal_hubble, &massive))
      return 1;
    normalization = c.background.photon_density * e->massive_per_photon;
    additional.density = normalization * massive.density;
    additional.flux = normalization * massive.flux;
  }
  if (e->dark_energy_ppf) {
    /* CAMB DarkEnergyPPF with unit rest-frame sound speed. */
    double k = e->k, h = c.background.conformal_hubble;
    double kf1 = 1. - 3. * (curvature / k) / k;
    double density = additional.density +
		     c.background.cdm_density * matter.cdm_contrast +
		     c.background.baryon_density * matter.baryon_contrast +
		     c.background.photon_density * y[photon_offset] +
		     c.background.massless_density * y[massless_offset];
    double flux = additional.flux +
		  c.background.baryon_density * matter.baryon_velocity +
		  c.background.photon_density * y[photon_offset + 1] +
		  c.background.massless_density * y[massless_offset + 1];
    double enthalpy = 3. * (h * h + curvature) + c.background.total_pressure -
		      (1. + c.w) * c.dark_energy_density;
    double ck = policy_constants.camb_numerical.dark_energy_ppf_transition * k /
		h,
	   ck2 = ck * ck;
    double gamma = y[dark_energy_offset];

    if (!(enthalpy > 0.) || !(kf1 > 0.))
      return 1;
    double velocity = flux / enthalpy;
    double shear =
	((matter.eta_k + .5 * (density + 3. * h * flux / k) / k) / kf1 -
	 k * gamma) /
	h;
    double source =
	c.dark_energy_density * (1. + c.w) * (velocity + shear) / (2. * k * h);

    if (ck2 > policy_constants.camb_numerical.dark_energy_ppf_cutoff_squared)
      gamma = 0.;
    else
      gamma_dot = h * (source / (1. + ck2) - (1. + ck2) * gamma);
    double dark_flux = -2. * k * h * (source - gamma_dot / h - gamma) /
			   (1. + 1.5 * enthalpy / (k * k) / kf1) +
		       velocity * c.dark_energy_density * (1. + c.w);

    additional.flux += dark_flux;
    additional.density += -2. * k * k * kf1 * gamma - 3. * h * dark_flux / k;
  } else if (e->history->dynamical_dark_energy) {
    additional.density += c.dark_energy_density * y[dark_energy_offset];
    additional.flux +=
	c.dark_energy_density * (1. + c.w) * y[dark_energy_offset + 1];
  }
  size_t polarization_offset = photon_offset + e->photons;
  for (size_t j = 0; j < e->state_size; ++j)
    dy[j] = 0.;
  if (camb_scalar_rhs(&mode, &c.background, &matter, &additional,
		      y + photon_offset, e->tight ? 2 : e->photons,
		      y + polarization_offset, e->tight ? 0 : e->polarization,
		      y + massless_offset, e->multipoles, e->tight, 0,
		      &matter_dot, &metric, dy + photon_offset,
		      dy + polarization_offset, dy + massless_offset))
    return 1;
  dy[0] = matter_dot.eta_k;
  dy[1] = matter_dot.cdm_contrast;
  dy[2] = matter_dot.baryon_contrast;
  dy[3] = matter_dot.baryon_velocity;
  if (e->dark_energy_ppf) {
    dy[dark_energy_offset] = gamma_dot;
  } else if (e->history->dynamical_dark_energy) {
    /* CAMB DarkEnergyFluid with unit rest-frame sound speed. */
    double hubble = c.background.conformal_hubble;
    double delta = y[dark_energy_offset], velocity = y[dark_energy_offset + 1];
    double enthalpy = 1. + c.w;
    double velocity_term = 3. * hubble * velocity / e->k;

    dy[dark_energy_offset] =
	-3. * hubble * (1. - c.w) * (delta + enthalpy * velocity_term) -
	enthalpy * e->k * (velocity + metric.expansion) +
	velocity_term * e->history->dark_energy_wa * hubble * c.a;
    if (fabs(enthalpy) >
	policy_constants.camb_numerical.dark_energy_minimum_enthalpy)
      dy[dark_energy_offset + 1] =
	  2. * hubble * velocity + e->k * delta / enthalpy;
  }

  if (e->mass > 0.) {
    for (size_t q = 0; q < momentum_count; ++q) {
      size_t offset = massive_offset + q * hierarchy_size;
      double speed = 1. / hypot(1., c.a * e->mass / e->nodes[q].q);
      if (camb_neutrino_rhs(&mode, speed, metric.expansion, metric.shear,
			    y + offset, e->multipoles, dy + offset))
	return 1;
      resolved[q].quadrupole_dot = dy[offset + 2];
    }
    if (sample && camb_neutrino_stress(e->nodes, momentum_count, resolved,
				       momentum_count, NULL, NULL, e->mass, c.a,
				       c.background.conformal_hubble, &massive))
      return 1;
  }
  if (sample) {
    double density = c.background.cdm_density * matter.cdm_contrast +
		     c.background.baryon_density * matter.baryon_contrast +
		     c.background.photon_density * y[photon_offset] +
		     c.background.massless_density * y[massless_offset] +
		     additional.density;
    double anisotropic =
	c.background.photon_density * metric.photon_quadrupole +
	c.background.massless_density * y[massless_offset + 2] +
	normalization * massive.shear;
    double k = e->k, h = c.background.conformal_hubble;
    double weyl;
    if (curvature == 0.) {
      weyl =
	  -.5 *
	  ((density + anisotropic) / k + 6. * matter_dot.eta_k * h / (k * k)) /
	  k;
    } else {
      double flux = 2. * (matter_dot.eta_k - curvature * metric.expansion);
      double k_squared = k * k;
      double kf1 = 1. - 3. * curvature / k_squared;
      weyl =
	  -.5 * ((density + 3. * h * flux / k) / kf1 + anisotropic) / k_squared;
    }
    if (!isfinite(weyl))
      return 1;
    *sample = (camb_scalar_sample_t){
	.matter = matter,
	.metric = metric,
	.massive = massive,
	.weyl = weyl,
	.dark_energy_contrast = e->dark_energy_ppf ? 0. : y[dark_energy_offset],
	.dark_energy_gamma = e->dark_energy_ppf ? y[dark_energy_offset] : 0.,
	.dark_energy_velocity = y[dark_energy_offset + 1],
	.photon = {y[photon_offset], y[photon_offset + 1],
		   metric.photon_quadrupole},
	.polarization_e2 =
	    e->tight ? tight_polarization(&metric, e->k, c.background.opacity,
					  c.background.opacity_dot)
		     : y[polarization_offset],
	.massless = {y[massless_offset], y[massless_offset + 1],
		     y[massless_offset + 2]},
    };
  }
  for (size_t j = 0; j < e->state_size; ++j)
    if (!isfinite(dy[j]))
      return 1;
  return 0;
}

static int cell_rhs(const void *e, size_t index, double fraction,
		    const double *y, double *dy)
{
  return rhs(e, index, fraction, y, dy, NULL);
}

static int integrate_interval(const struct evolution *e, size_t index,
			      double step_scale, double *y)
{
  const double eta = e->history->background[index].eta;
  double span = e->history->background[index + 1].eta - eta;
  double rate = fmax(e->k, 1. / eta);
  struct coefficients left = coefficients(e, index, 0.);
  struct coefficients right = coefficients(e, index, 1.);
  double scratch[5 * max_state_size];

  if (e->dark_energy_ppf) {
    double h = fmin(left.background.conformal_hubble,
		    right.background.conformal_hubble);
    double ck =
	policy_constants.camb_numerical.dark_energy_ppf_transition * e->k / h;

    if (ck * ck <=
	policy_constants.camb_numerical.dark_energy_ppf_cutoff_squared)
      rate = fmax(rate, h * (1. + ck * ck));
    else if (policy_constants.camb_numerical.dark_energy_ppf_transition *
		 e->k <=
	     sqrt(policy_constants.camb_numerical
		      .dark_energy_ppf_cutoff_squared) *
		 fmax(left.background.conformal_hubble,
		      right.background.conformal_hubble))
      rate = fmax(
	  rate,
	  h * (1. +
	       policy_constants.camb_numerical.dark_energy_ppf_cutoff_squared));
  }

  if (!e->tight) {
    double inertia = 1. + (4. / 3.) * left.background.photon_density /
			      left.background.baryon_density;

    rate = fmax(rate, inertia * fmax(left.background.opacity,
				     right.background.opacity));
  }
  return camb_rk4_cell(cell_rhs, e, index, span,
		       policy_constants.camb_numerical.rk4_step_fraction *
			   step_scale / rate,
		       e->state_size, y, scratch);
}

static void store_photons(const camb_scalar_sample_t *sample,
			  const double *state, const struct evolution *e,
			  size_t count, double *photon)
{
  for (size_t ell = 0; ell < count; ++ell)
    photon[ell] = ell < 3			  ? sample->photon[ell]
		  : e->tight || ell >= e->photons ? 0.
						  : state[photon_offset + ell];
}

static int scalar_evolve(const cmb_cosmology_t *cosmology,
			 const cmb_history_t *history, double k,
			 const camb_scalar_initial_condition_t *condition,
			 double step_scale, camb_scalar_sample_t *samples,
			 size_t photon_count, double *photon)
{
  const double c = accepted_constants.late.light_km_s;
  struct evolution e = {
      .history = history, .k = k, .tight = 2, .multipoles = hierarchy_size};
  camb_scalar_initial_t initial;
  camb_neutrino_mode_t mode = {k, 0., 0.};
  double y[max_state_size] = {0}, scratch[max_state_size];
  double radiation, matter, eta0, massive_rel, neutrino_rel;

  if (!history || !history->background || !history->thermo ||
      history->count < 2 || !cosmology || !samples || !isfinite(k) || k <= 0. ||
      !(step_scale > 0. && step_scale <= 1.) || cosmology->sum_mnu < 0.)
    return 1;
  e.dark_energy_ppf =
      history->dynamical_dark_energy && history->dark_energy_wa != 0. &&
      (history->dark_energy_w0 <
	   policy_constants.camb_numerical.dark_energy_ppf_threshold ||
       history->dark_energy_w0 + history->dark_energy_wa <
	   policy_constants.camb_numerical.dark_energy_ppf_threshold);
  mode.curvature = history->spatial_curvature;
  if (!isfinite(mode.curvature))
    return 1;
  if (mode.curvature > 0.) {
    double nu = hypot(k / sqrt(mode.curvature), 1.);
    double integer = round(nu);
    if (!isfinite(nu) || integer < 3. ||
	fabs(nu - integer) > 4. * DBL_EPSILON * integer ||
	sqrt(mode.curvature) * history->background[history->count - 1].eta >=
	    pi)
      return 1;
    if (integer < hierarchy_size)
      e.multipoles = (size_t)integer;
  }
  photon_hierarchy(&e, cosmology->accuracy);
  size_t polarization_offset = photon_offset + e.photons;
  eta0 = history->background[0].eta;
  if (!(eta0 > 0.) ||
      k * eta0 > policy_constants.camb_numerical.max_today_k_eta)
    return 1;
  for (size_t i = 1; i < history->count; ++i)
    if (!(history->background[i].eta > history->background[i - 1].eta))
      return 1;

  const double h100_over_c = accepted_constants.units.hubble_100_km_s_mpc / c;
  const double meters_per_km = accepted_constants.units.meters_per_km;

  e.density_factor = 3. * h100_over_c * h100_over_c;
  e.ion_temperature_factor =
      accepted_constants.late.boltzmann_j_k /
      (accepted_constants.late.proton_mass_kg * c * c *
       (meters_per_km * meters_per_km)) *
      (1. - accepted_constants.cosmology.helium_electron_nucleon_factor *
		cosmology->helium_y);
  if (history->neutrino_mass_ratio > 0.) {
    e.mass = history->neutrino_mass_ratio;
    if (!isfinite(e.mass) || camb_neutrino_rule(1., e.nodes, momentum_count))
      return 1;
  }
  e.massive_per_photon = history->massive_per_photon;
  massive_rel = history->summary.omega_gamma * e.massive_per_photon;
  neutrino_rel = history->summary.omega_nu_massless + massive_rel;
  radiation = neutrino_rel + history->summary.omega_gamma;
  matter = cosmology->omega_b + cosmology->omega_c;
  if (!(matter > 0.) || !(radiation > 0.) ||
      camb_scalar_initial(&mode, eta0,
			  h100_over_c * matter * eta0 / sqrt(radiation),
			  neutrino_rel / radiation, cosmology->omega_c / matter,
			  condition ? condition->mode : CAMB_ADIABATIC,
			  condition ? condition->weights : NULL, &initial))
    return 1;
  y[0] = initial.matter.eta_k;
  y[1] = initial.matter.cdm_contrast;
  y[2] = initial.matter.baryon_contrast;
  y[3] = initial.matter.baryon_velocity;
  for (size_t j = 0; j < 2; ++j)
    y[photon_offset + j] = initial.photon[j];
  for (size_t j = 0; j < 4 && j < e.multipoles; ++j) {
    y[massless_offset + j] = initial.massless[j];
    for (size_t q = 0; q < momentum_count; ++q)
      y[massive_offset + q * hierarchy_size + j] = initial.massless[j];
  }
  /* CAMB's second-order tight coupling ends when the mean free path
   * becomes appreciable on either the wave or conformal time scale.
   * The latter condition matters for modes outside the sound horizon. */
  double release_opacity =
      policy_constants.camb_numerical.tight_coupling_opacity_factor * k;
  if (k * history->background[history->count - 1].eta > 500.)
    release_opacity *= fmax(1., cosmology->accuracy) / (5. * .65);
  for (size_t i = 0; i + 1 < history->count; ++i) {
    if (rhs(&e, i, 0., y, scratch, samples + i))
      return 1;
    if (photon)
      store_photons(samples + i, y, &e, photon_count,
		    photon + i * photon_count);
    double opacity = history->thermo[i].opacity_mpc_inv;
    if (e.tight &&
	(opacity < release_opacity ||
	 opacity * history->background[i].eta <
	     policy_constants.camb_numerical.tight_coupling_eta_factor)) {
      struct coefficients c = coefficients(&e, i, 0.);
      double rate = k / opacity;
      double slope = (c.background.opacity_dot / opacity) / opacity;
      double pig_dot = samples[i].metric.photon_quadrupole_dot;
      y[photon_offset + 2] = samples[i].metric.photon_quadrupole;
      y[polarization_offset] = samples[i].polarization_e2;
      if (e.photons > 3)
	y[photon_offset + 3] =
	    3. / 7. * rate *
	    ((1. + slope) * y[photon_offset + 2] - pig_dot / opacity);
      if (e.polarization > 1)
	y[polarization_offset + 1] =
	    3. / 7. * rate *
	    ((1. + slope) * y[polarization_offset] -
	     .25 * (1. + 2.5 * slope) * pig_dot / opacity);
      e.tight = 0;
    }
    if (integrate_interval(&e, i, step_scale, y))
      return 1;
  }
  size_t last = history->count - 1;
  if (rhs(&e, last - 1, 1., y, scratch, samples + last))
    return 1;
  if (photon)
    store_photons(samples + last, y, &e, photon_count,
		  photon + last * photon_count);
  return 0;
}

int camb_scalar_evolve(const cmb_cosmology_t *cosmology,
		       const cmb_history_t *history, double k,
		       camb_scalar_initial_mode_t initial_mode,
		       double step_scale, camb_scalar_sample_t *samples)
{
  const camb_scalar_initial_condition_t condition = {.mode = initial_mode};
  return camb_scalar_evolve_initial(cosmology, history, k, &condition,
				    step_scale, samples);
}

int camb_scalar_evolve_initial(const cmb_cosmology_t *cosmology,
			       const cmb_history_t *history, double k,
			       const camb_scalar_initial_condition_t *condition,
			       double step_scale, camb_scalar_sample_t *samples)
{
  return scalar_evolve(cosmology, history, k, condition, step_scale, samples, 0,
		       NULL);
}

int camb_scalar_evolve_photons_initial(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history, double k,
    const camb_scalar_initial_condition_t *condition, double step_scale,
    camb_scalar_sample_t *samples, size_t count, double *photon)
{
  if (!history || !photon || count < 3 || count > CAMB_PHOTON_MULTIPOLE_COUNT ||
      history->count > SIZE_MAX / count / sizeof *photon)
    return 1;
  return scalar_evolve(cosmology, history, k, condition, step_scale, samples,
		       count, photon);
}

int camb_scalar_evolve_photons(const cmb_cosmology_t *cosmology,
			       const cmb_history_t *history, double k,
			       camb_scalar_initial_mode_t initial_mode,
			       double step_scale, camb_scalar_sample_t *samples,
			       size_t count, double *photon)
{
  const camb_scalar_initial_condition_t condition = {.mode = initial_mode};
  return camb_scalar_evolve_photons_initial(cosmology, history, k, &condition,
					    step_scale, samples, count, photon);
}

static double weyl_slope(const late_point_t *axis,
			 const camb_scalar_sample_t *samples, size_t count,
			 size_t i)
{
  if (!i)
    return (samples[1].weyl - samples[0].weyl) / (axis[1].eta - axis[0].eta);
  double before = axis[i].eta - axis[i - 1].eta;
  double incoming = (samples[i].weyl - samples[i - 1].weyl) / before;

  if (i + 1 == count)
    return incoming;
  double after = axis[i + 1].eta - axis[i].eta;
  double outgoing = (samples[i + 1].weyl - samples[i].weyl) / after;

  return (after * incoming + before * outgoing) / (before + after);
}

int camb_scalar_sources(const cmb_history_t *history, double k,
			const camb_scalar_sample_t *samples,
			scalar_temperature_terms_t *temperature, double *polter)
{
  if (!history || !history->background || history->count < 2 || !samples ||
      !temperature || !polter || !isfinite(k) || k <= 0. ||
      !isfinite(history->background[0].eta))
    return 1;
  for (size_t i = 1; i < history->count; ++i)
    if (!isfinite(history->background[i].eta) ||
	!(history->background[i].eta > history->background[i - 1].eta))
      return 1;

  for (size_t i = 0; i < history->count; ++i) {
    const camb_scalar_sample_t *sample = samples + i;
    double polarization_source =
	sample->photon[2] / 10. + .6 * sample->polarization_e2;
    scalar_temperature_terms_t source = {
	.monopole = -sample->matter.eta_k /
			(k * (1. - 3. * (history->spatial_curvature / k) / k)) +
		    2. * sample->weyl + sample->photon[0] / 4.,
	.dipole = -(sample->metric.shear + sample->matter.baryon_velocity),
	.quadrupole =
	    -accepted_constants.cosmology.photon_los_quadrupole_factor *
	    polarization_source,
	.integrated_potential =
	    2. * weyl_slope(history->background, samples, history->count, i),
    };

    /* Moving the CAMB visibility derivatives onto j_l gives +j_l'
		 * for the velocity and +(j_l + 3j_l'')*5/8 for polter.
		 */
    if (!isfinite(source.monopole) || !isfinite(source.dipole) ||
	!isfinite(source.quadrupole) || !isfinite(source.integrated_potential))
      return 1;
    temperature[i] = source;
    polter[i] = polarization_source;
  }
  return 0;
}

static double recombination_peak(const cmb_history_t *history)
{
  double peak = 0., eta = 0.;

  for (size_t i = 0; i < history->count; ++i) {
    const thermo_point_t *point = history->thermo + i;

    if (point->a > policy_constants.cmb_history.reionization_start_a)
      break;
    if (point->visibility_mpc_inv > peak) {
      peak = point->visibility_mpc_inv;
      eta = history->background[i].eta;
    }
  }
  return eta;
}

/** Convert physical wavenumbers to the radial mode axis and integration widths.
 * Returns one if a mode is below the open cutoff or off the closed lattice.
 */
static int curved_scalar_modes(double curvature, const double *k, size_t count,
			       double *q, double *dq)
{
  double inverse_radius = sqrt(fabs(curvature));

  for (size_t i = 0; i < count; ++i) {
    if (curvature > 0.) {
      double nu = hypot(k[i], inverse_radius) / inverse_radius;
      double integer = round(nu);

      if (integer < 3. || fabs(nu - integer) > 8. * DBL_EPSILON * integer ||
	  (i && integer != round(q[i - 1] / inverse_radius) + 1.))
	return 1;
      q[i] = integer * inverse_radius;
      dq[i] = inverse_radius;
    } else {
      if (k[i] <= inverse_radius)
	return 1;
      q[i] = sqrt(k[i] - inverse_radius) * sqrt(k[i] + inverse_radius);
    }
  }
  if (curvature < 0.)
    for (size_t i = 0; i < count; ++i) {
      size_t lower = i ? i - 1 : i;
      size_t upper = i + 1 < count ? i + 1 : i;

      dq[i] = .5 * (q[upper] - q[lower]);
    }
  return 0;
}

/** Integrate a scalar transfer row and convert the dimensionless C_l to D_l. */
static int integrate_scalar_modes(const cosmology_t *cosmology, int ell,
				  double curvature, const double *k,
				  const double *q, const double *dq,
				  const transfer_power_t *power,
				  const transfer_node_t *nodes, size_t count,
				  angular_result_t *out)
{
  angular_power_t cl[2];

  if (curvature == 0.)
    return angular_integrate(cosmology, sizeof *cosmology, ell, k, power, nodes,
			     count, out, sizeof *out);
  if (angular_integrate_modes(ell, curvature, q, dq, power, nodes, count, cl))
    return 1;
  double scale = equation_temperature_dl_factor(ell, cosmology->temperature);
  *out = (angular_result_t){
      .ell = ell,
      .lqc_cl = cl[0],
      .gr_cl = cl[1],
      .lqc_dl = {scale * cl[0].tt, scale * cl[0].ee, scale * cl[0].bb,
		 scale * cl[0].te},
      .gr_dl = {scale * cl[1].tt, scale * cl[1].ee, scale * cl[1].bb,
		scale * cl[1].te},
      .grid_change = NAN,
      .gr_grid_change = NAN,
      .model_change = NAN,
  };
  return 0;
}

/* Each worker owns a strided subset of k columns and private evolution
 * scratch. Integration over k always runs in the original order. */
struct mode_job {
  const cmb_cosmology_t *cosmology;
  const cmb_history_t *history;
  const camb_scalar_initial_condition_t *condition;
  const transfer_power_t *power;
  const double *k, *q, *dq;
  const int *ells;
  const size_t *epochs;
  size_t k_count, ell_count, epoch_count, first, stride;
  double step_scale, last_scattering;
  transfer_node_t *nodes;
  camb_matter_power_t *linear;
  camb_matter_amplitude_t *lens_transfers;
  camb_matter_amplitude_t *growth;
  camb_halofit_version_t version;
  camb_hmcode_feedback_t feedback;
  double scalar_index;
  double *weyl;
};

/* Each nonlinear fit needs the entire k axis at one redshift. Partition
 * the epoch rows only after all evolution columns have finished. */
static int nonlinear_epochs(void *context)
{
  const struct mode_job *job = context;
  for (size_t j = job->first; j < job->epoch_count; j += job->stride) {
    size_t offset = j * job->k_count;
    if (camb_matter_lensing_growth(
	    job->cosmology, job->history, job->epochs + j, 1, job->k,
	    job->k_count, job->linear + offset, job->version, job->scalar_index,
	    job->feedback, job->growth + offset))
      return 1;
  }
  return 0;
}

static int nonlinear_modes(void *context)
{
  const struct mode_job *job = context;
  camb_matter_amplitude_t *column = malloc(job->epoch_count * sizeof *column);
  if (!column)
    return 1;
  for (size_t i = job->first; i < job->k_count; i += job->stride) {
    for (size_t j = 0; j < job->epoch_count; ++j)
      column[j] = job->growth[j * job->k_count + i];
    if (camb_project_nonlinear_weyl_grid(
	    job->history, job->ells, job->ell_count, job->k[i],
	    job->last_scattering, job->weyl + i * job->history->count,
	    job->epochs, column, job->epoch_count, job->lens_transfers + i,
	    job->k_count)) {
      free(column);
      return 1;
    }
  }
  free(column);
  return 0;
}

static int project_modes(void *context)
{
  const struct mode_job *job = context;
  const cmb_history_t *history = job->history;
  const double *k = job->k;
  const int *ells = job->ells;
  const size_t *epochs = job->epochs;
  size_t k_count = job->k_count, ell_count = job->ell_count,
	 epoch_count = job->epoch_count;
  double last_scattering = job->last_scattering;
  camb_matter_amplitude_t *lens_transfers = job->lens_transfers;
  int rc = 1;
  const cmb_cosmology_t *cosmology = job->cosmology;
  const camb_scalar_initial_condition_t *condition = job->condition;
  const transfer_power_t *power = job->power;
  const double *q = job->q, *dq = job->dq;
  double curvature = history->spatial_curvature, step_scale = job->step_scale;
  transfer_node_t *nodes = job->nodes;
  camb_matter_power_t *linear = job->linear;
  camb_scalar_sample_t *samples = calloc(history->count, sizeof *samples);
  scalar_temperature_terms_t *temperature =
      calloc(history->count, sizeof *temperature);
  double *polter = calloc(history->count, sizeof *polter);
  double *local_weyl = lens_transfers && !epochs
			   ? malloc(history->count * sizeof *local_weyl)
			   : NULL;
  if (!samples || !temperature || !polter ||
      (lens_transfers && !epochs && !local_weyl))
    goto out_free;
  for (size_t i = job->first; i < k_count; i += job->stride) {
    if (camb_scalar_evolve_initial(cosmology, history, k[i], condition,
				   step_scale, samples) ||
	camb_scalar_sources(history, k[i], samples, temperature, polter))
      goto out_free;
    double *weyl = epochs ? job->weyl + i * history->count : local_weyl;
    if (lens_transfers)
      for (size_t j = 0; j < history->count; ++j)
	weyl[j] = samples[j].weyl;
    if (linear) {
      double normalization = equation_dimensional_power_factor(k[i]);
      for (size_t j = 0; j < epoch_count; ++j) {
	camb_matter_transfer_t transfer;
	if (camb_matter_transfer(history, epochs[j], k[i], samples + epochs[j],
				 &transfer))
	  goto out_free;
	double total = normalization * transfer.total * transfer.total;
	double cold =
	    normalization * transfer.non_neutrino * transfer.non_neutrino;
	linear[j * k_count + i] =
	    (camb_matter_power_t){.total = total * power[i].scalar,
				  .gr_total = total * power[i].gr_scalar,
				  .non_neutrino = cold * power[i].scalar,
				  .gr_non_neutrino = cold * power[i].gr_scalar};
      }
    }
    if (!curvature && ells[ell_count - 1] == (int)ell_count + 1) {
      if (camb_project_flat_band(
	      history, k[i], temperature, polter, weyl, last_scattering,
	      ells[ell_count - 1], nodes + i,
	      lens_transfers && !epochs ? lens_transfers + i : NULL, k_count,
	      0))
	goto out_free;
      continue;
    }
    for (size_t j = 0; j < ell_count; ++j) {
      transfer_node_t *node = nodes + j * k_count + i;
      double mode = q ? q[i] : k[i];

      if (curvature > 0. && round(mode / dq[i]) <= ells[j])
	continue;
      if (cmb_temperature_transfer_curved((unsigned)ells[j], mode, curvature,
					  history, temperature, history->count,
					  &node->scalar_t) ||
	  cmb_polarization_transfer_curved((unsigned)ells[j], mode, curvature,
					   history, polter, history->count,
					   &node->scalar_e))
	goto out_free;
      if (lens_transfers && !epochs &&
	  cmb_lensing_transfer_curved(
	      (unsigned)ells[j], mode, curvature, history, last_scattering,
	      weyl, history->count, &lens_transfers[j * k_count + i].lqc))
	goto out_free;
    }
  }

  rc = 0;
out_free:
  free(local_weyl);
  free(polter);
  free(temperature);
  free(samples);
  return rc;
}

static int run_stage(struct mode_job *job, unsigned workers, size_t count,
		     thrd_start_t stage)
{
  if (workers > count)
    workers = (unsigned)count;
  if (workers <= 1) {
    job->stride = 1;
    return stage(job);
  }
  if (workers > policy_constants.resource.workers)
    return 1;
  struct mode_job *jobs = malloc(workers * sizeof *jobs);
  thrd_t *threads = malloc((workers - 1) * sizeof *threads);
  int failed = 0;
  if (!jobs || !threads) {
    free(jobs);
    free(threads);
    return 1;
  }
  job->stride = workers;
  unsigned started = 0;
  for (unsigned i = 1; i < workers; ++i) {
    jobs[i] = *job;
    jobs[i].first = i;
    if (thrd_create(threads + started, stage, jobs + i) != thrd_success) {
      failed = 1;
      break;
    }
    ++started;
  }
  if (!failed)
    failed = stage(job);
  for (unsigned i = 0; i < started; ++i) {
    int status;
    if (thrd_join(threads[i], &status) != thrd_success || status)
      failed = 1;
  }
  free(threads);
  free(jobs);
  return failed;
}

/* CAMB CalcScalCls cross terms use the unlensed primary transfers.
 * All mode axes and amplitudes have been checked by the auto quadrature.
 * Compensated summation matters for the oscillatory signed cross powers. */
static int potential_cross(const transfer_node_t *primary,
			   const camb_matter_amplitude_t *lens,
			   const transfer_power_t *power, const double *k,
			   const double *q, const double *dq, size_t count,
			   int nonlinear, camb_lensing_cross_t *out)
{
  double sum[4] = {0}, correction[4] = {0};
  for (size_t i = 0; i < count; ++i) {
    size_t left = i ? i - 1 : i, right = i + 1 < count ? i + 1 : i;
    double weight = q ? (q[i] / k[i]) * (dq[i] / k[i])
		      : .5 * (log(k[right]) - log(k[left]));
    double lqc = power[i].scalar * lens[i].lqc;
    double gr = power[i].gr_scalar * (nonlinear ? lens[i].gr : lens[i].lqc);
    double terms[] = {lqc * primary[i].scalar_t, lqc * primary[i].scalar_e,
		      gr * primary[i].scalar_t, gr * primary[i].scalar_e};
    for (size_t j = 0; j < 4; ++j) {
      double y = weight * terms[j] - correction[j];
      double next = sum[j] + y;
      correction[j] = (next - sum[j]) - y;
      sum[j] = next;
    }
  }
  for (size_t j = 0; j < 4; ++j) {
    sum[j] *= 4. * pi;
    if (!isfinite(sum[j]))
      return 1;
  }
  *out = (camb_lensing_cross_t){sum[0], sum[1], sum[2], sum[3]};
  return 0;
}

static int scalar_spectra_model(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const int *ells, size_t ell_count, const double *k,
    const transfer_power_t *power, size_t k_count, double step_scale,
    const size_t *epochs, size_t epoch_count, camb_halofit_version_t version,
    camb_hmcode_feedback_t feedback, const camb_external_nonlinear_t *external,
    const camb_scalar_initial_condition_t *condition, angular_result_t *out,
    camb_lensing_power_t *lensing, unsigned workers)
{
  transfer_node_t *nodes = NULL;
  double *weyl = NULL, last_scattering = 0.;
  double *q = NULL, *dq = NULL, curvature;
  camb_matter_power_t *linear = NULL;
  camb_matter_amplitude_t *lens_transfers = NULL, *growth = NULL;
  cosmology_t angular;
  int rc = 1;

  if (!cosmology || !history || !history->background || !history->thermo ||
      !isfinite(history->spatial_curvature) || history->count < 2 ||
      history->count > LATE_BG_MAX_NODES || !ells || !ell_count ||
      ell_count > ANGULAR_GRID_MAX_ELL - 1 || !k || !power || !out ||
      k_count < 3 || k_count > ANGULAR_GRID_MAX_NODES ||
      ell_count > SIZE_MAX / k_count / sizeof *nodes ||
      !(step_scale > 0. && step_scale <= 1.))
    return 1;
  curvature = history->spatial_curvature;
  if (curvature == 0. && !(k_count % 2))
    return 1;
  if (epochs) {
    if (!lensing || epoch_count < 2 || epoch_count > history->count ||
	epoch_count > SIZE_MAX / k_count / sizeof *linear ||
	history->count > SIZE_MAX / k_count / sizeof *weyl ||
	(!external && (version < CAMB_HALOFIT_SMITH ||
		       version > CAMB_HALOFIT_MEAD2020_FEEDBACK)))
      return 1;
    for (size_t j = 0; j < epoch_count; ++j)
      if (epochs[j] >= history->count || (j && epochs[j] <= epochs[j - 1]))
	return 1;
  }
  /* The amplitude is metadata for angular_integrate. The supplied
	 * power samples already contain the physical normalization.
	 */
  angular = (cosmology_t){cosmology->hubble,
			  cosmology->omega_b,
			  cosmology->omega_c,
			  cosmology->tau,
			  cosmology->sum_mnu,
			  cosmology->neff,
			  0.,
			  1.,
			  cosmology->temperature};
  if (cosmology_validate(&angular, sizeof angular))
    return 1;
  for (size_t j = 0; j < ell_count; ++j)
    if (ells[j] < 2 || ells[j] > ANGULAR_GRID_MAX_ELL ||
	(j && ells[j] <= ells[j - 1]))
      return 1;
  for (size_t i = 0; i < k_count; ++i)
    if (!(k[i] > 0.) || !isfinite(k[i]) || (i && k[i] <= k[i - 1]) ||
	k[i] * history->background[0].eta >
	    policy_constants.camb_numerical.max_today_k_eta ||
	!(power[i].scalar > 0.) || !isfinite(power[i].scalar) ||
	!(power[i].gr_scalar > 0.) || !isfinite(power[i].gr_scalar))
      return 1;
  if (curvature != 0.) {
    q = malloc(k_count * sizeof *q);
    dq = malloc(k_count * sizeof *dq);
    if (!q || !dq || curved_scalar_modes(curvature, k, k_count, q, dq))
      goto out_free;
  }
  nodes = calloc(ell_count * k_count, sizeof *nodes);
  if (!nodes)
    goto out_free;
  if (lensing) {
    last_scattering = recombination_peak(history);
    if (epochs)
      weyl = malloc(k_count * history->count * sizeof *weyl);
    lens_transfers = calloc(ell_count * k_count, sizeof *lens_transfers);
    if (last_scattering <= 0. || (epochs && !weyl) || !lens_transfers)
      goto out_free;
  }
  if (epochs) {
    if (!external)
      linear = malloc(epoch_count * k_count * sizeof *linear);
    growth = malloc(epoch_count * k_count * sizeof *growth);
    if ((!external && !linear) || !growth)
      goto out_free;
  }
  struct mode_job job = {.cosmology = cosmology,
			 .history = history,
			 .condition = condition,
			 .power = power,
			 .k = k,
			 .q = q,
			 .dq = dq,
			 .ells = ells,
			 .epochs = epochs,
			 .k_count = k_count,
			 .ell_count = ell_count,
			 .epoch_count = epoch_count,
			 .step_scale = step_scale,
			 .last_scattering = last_scattering,
			 .nodes = nodes,
			 .linear = linear,
			 .growth = growth,
			 .version = version,
			 .feedback = feedback,
			 .lens_transfers = lens_transfers,
			 .weyl = weyl};
  if (run_stage(&job, workers, k_count, project_modes))
    goto out_free;
  if (epochs) {
    if (external) {
      double h =
	  cosmology->hubble / accepted_constants.units.hubble_100_km_s_mpc;
      for (size_t j = 0; j < epoch_count; ++j) {
	double redshift = equation_redshift(history->background[epochs[j]].a);
	for (size_t i = 0; i < k_count; ++i) {
	  double ratio;
	  if (camb_external_nonlinear_ratio(external, k[i] / h, redshift,
					    &ratio))
	    goto out_free;
	  growth[j * k_count + i] = (camb_matter_amplitude_t){ratio, ratio};
	}
      }
    } else {
      job.scalar_index = camb_matter_primordial_index(k, power, k_count);
      if (run_stage(&job, workers, epoch_count, nonlinear_epochs))
	goto out_free;
    }
    if (run_stage(&job, workers, k_count, nonlinear_modes))
      goto out_free;
  }
  for (size_t j = 0; j < ell_count; ++j)
    if (integrate_scalar_modes(&angular, ells[j], curvature, k, q, dq, power,
			       nodes + j * k_count, k_count, out + j))
      goto out_free;
  if (lensing) {
    for (size_t j = 0; j < ell_count; ++j) {
      angular_result_t result;
      camb_lensing_cross_t cross;
      if (potential_cross(nodes + j * k_count, lens_transfers + j * k_count,
			  power, k, q, dq, k_count, epochs != NULL, &cross))
	goto out_free;
      /* Reuse the first primary row for the dimensionless potential auto
       * quadrature once its cross terms have been integrated. */
      for (size_t i = 0; i < k_count; ++i)
	nodes[i] =
	    (transfer_node_t){.scalar_t = lens_transfers[j * k_count + i].lqc};
      if (integrate_scalar_modes(&angular, ells[j], curvature, k, q, dq, power,
				 nodes, k_count, &result))
	goto out_free;
      lensing[j] = (camb_lensing_power_t){result.lqc_cl.tt, result.gr_cl.tt,
					  result.grid_change,
					  result.gr_grid_change, cross};
      if (epochs) {
	for (size_t i = 0; i < k_count; ++i)
	  nodes[i].scalar_t = lens_transfers[j * k_count + i].gr;
	if (integrate_scalar_modes(&angular, ells[j], curvature, k, q, dq,
				   power, nodes, k_count, &result))
	  goto out_free;
	lensing[j].gr_phi_phi = result.gr_cl.tt;
	lensing[j].gr_grid_change = result.gr_grid_change;
      }
    }
  }
  rc = 0;
out_free:
  free(dq);
  free(q);
  free(growth);
  free(linear);
  free(lens_transfers);
  free(weyl);
  free(nodes);
  return rc;
}

int camb_scalar_spectra_halofit(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const int *ells, size_t ell_count, const double *k,
    const transfer_power_t *power, size_t k_count, double step_scale,
    const size_t *epochs, size_t epoch_count, camb_halofit_version_t version,
    angular_result_t *out, camb_lensing_power_t *lensing)
{
  return scalar_spectra_model(cosmology, history, ells, ell_count, k, power,
			      k_count, step_scale, epochs, epoch_count, version,
			      (camb_hmcode_feedback_t){0}, NULL, NULL, out,
			      lensing, 1);
}

int camb_scalar_spectra_external(const cmb_cosmology_t *cosmology,
				 const cmb_history_t *history, const int *ells,
				 size_t ell_count, const double *k,
				 const transfer_power_t *power, size_t k_count,
				 double step_scale, const size_t *epochs,
				 size_t epoch_count,
				 const camb_external_nonlinear_t *external,
				 angular_result_t *out,
				 camb_lensing_power_t *lensing)
{
  if (!external || !epochs)
    return 1;
  return scalar_spectra_model(cosmology, history, ells, ell_count, k, power,
			      k_count, step_scale, epochs, epoch_count, 0,
			      (camb_hmcode_feedback_t){0}, external, NULL, out,
			      lensing, 1);
}

int camb_scalar_spectra_lensing(const cmb_cosmology_t *cosmology,
				const cmb_history_t *history, const int *ells,
				size_t ell_count, const double *k,
				const transfer_power_t *power, size_t k_count,
				double step_scale, angular_result_t *out,
				camb_lensing_power_t *lensing)
{
  return camb_scalar_spectra_halofit(cosmology, history, ells, ell_count, k,
				     power, k_count, step_scale, NULL, 0, 0,
				     out, lensing);
}

int camb_scalar_spectra(const cmb_cosmology_t *cosmology,
			const cmb_history_t *history, const int *ells,
			size_t ell_count, const double *k,
			const transfer_power_t *power, size_t k_count,
			double step_scale, angular_result_t *out)
{
  return camb_scalar_spectra_lensing(cosmology, history, ells, ell_count, k,
				     power, k_count, step_scale, out, NULL);
}

int camb_scalar_spectra_initial(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const int *ells, size_t ell_count, const double *k,
    const transfer_power_t *power, size_t k_count, double step_scale,
    const camb_scalar_initial_condition_t *condition, angular_result_t *out,
    camb_lensing_power_t *lensing)
{
  return scalar_spectra_model(
      cosmology, history, ells, ell_count, k, power, k_count, step_scale, NULL,
      0, 0, (camb_hmcode_feedback_t){0}, NULL, condition, out, lensing, 1);
}

static int remap_model(const angular_result_t *spectra,
		       const camb_lensing_power_t *lensing, int input_lmax,
		       int output_lmax, size_t angular_steps, double scale,
		       double lensing_amplitude, int gr, int lens_template,
		       angular_power_t *unlensed, double *phi,
		       angular_power_t *remapped, cmb_point_t *out)
{
  if (lensing_amplitude > 0.) {
    for (int ell = 2; ell <= input_lmax; ++ell) {
      const angular_result_t *row = spectra + ell - 2;
      const camb_lensing_power_t *potential = lensing + ell - 2;

      unlensed[ell] = gr ? row->gr_cl : row->lqc_cl;
      phi[ell] = lensing_amplitude *
		 (gr ? potential->gr_phi_phi : potential->lqc_phi_phi);
    }
    if ((lens_template ? camb_lens_scalar_template : camb_lens_scalar)(
	    unlensed, phi, input_lmax, output_lmax, angular_steps, remapped))
      return 1;
  }
  out[0] = out[1] = (cmb_point_t){0};
  for (int ell = 2; ell <= output_lmax; ++ell) {
    const angular_result_t *spectrum = spectra + ell - 2;
    const angular_power_t *row =
	lensing_amplitude > 0. ? remapped + ell
			       : (gr ? &spectrum->gr_cl : &spectrum->lqc_cl);
    cmb_point_t converted = {row->tt * scale, row->ee * scale, row->bb * scale,
			     row->te * scale,
			     lensing_amplitude > 0. ? phi[ell] : 0.};

    if (!isfinite(converted.tt) || !isfinite(converted.ee) ||
	!isfinite(converted.bb) || !isfinite(converted.te))
      return 1;
    out[ell] = converted;
  }
  return 0;
}

int camb_scalar_lensed_initial(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const double *k, const transfer_power_t *power, size_t k_count,
    int input_lmax, int output_lmax, double step_scale, size_t angular_steps,
    double lensing_amplitude, const size_t *epochs, size_t epoch_count,
    camb_halofit_version_t version, camb_hmcode_feedback_t feedback,
    const camb_external_nonlinear_t *external,
    const camb_scalar_initial_condition_t *condition, cmb_point_t *lqc,
    cmb_point_t *gr)
{
  return camb_scalar_lensed_parallel(
      cosmology, history, k, power, k_count, input_lmax, output_lmax,
      step_scale, angular_steps, lensing_amplitude, epochs, epoch_count,
      version, feedback, external, condition, lqc, gr, (camb_scalar_run_t){0});
}

int camb_scalar_lensed_parallel(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const double *k, const transfer_power_t *power, size_t k_count,
    int input_lmax, int output_lmax, double step_scale, size_t angular_steps,
    double lensing_amplitude, const size_t *epochs, size_t epoch_count,
    camb_halofit_version_t version, camb_hmcode_feedback_t feedback,
    const camb_external_nonlinear_t *external,
    const camb_scalar_initial_condition_t *condition, cmb_point_t *lqc,
    cmb_point_t *gr, camb_scalar_run_t run)
{
  camb_lensing_cross_t *cross = run.cross;
  angular_result_t *spectra = NULL;
  camb_lensing_power_t *lensing = NULL;
  angular_power_t *unlensed = NULL, *remapped = NULL;
  double *phi = NULL, scale;
  int *ells = NULL, rc = 1;
  size_t count;

  if (!cosmology || !lqc || !gr || lqc == gr || output_lmax < 2 ||
      input_lmax <= output_lmax || input_lmax > ANGULAR_GRID_MAX_ELL ||
      !(cosmology->temperature > 0.) || !(lensing_amplitude >= 0.) ||
      !isfinite(lensing_amplitude))
    return 1;
  size_t minimum_angular_steps =
      (size_t)input_lmax *
      policy_constants.camb_numerical.min_angular_step_factor;
  if (angular_steps &&
      (angular_steps < minimum_angular_steps ||
       angular_steps > policy_constants.camb_numerical.max_angular_steps))
    return 1;
  scale =
      cosmology->temperature * accepted_constants.units.microkelvin_per_kelvin;
  scale *= scale;
  if (!isfinite(scale))
    return 1;
  int apply_lensing = lensing_amplitude > 0.;
  count = (size_t)(apply_lensing ? input_lmax : output_lmax) - 1;
  ells = malloc(count * sizeof *ells);
  spectra = malloc(count * sizeof *spectra);
  if (apply_lensing || epochs)
    lensing = malloc(count * sizeof *lensing);
  if (apply_lensing) {
    unlensed = calloc((size_t)input_lmax + 1, sizeof *unlensed);
    remapped = malloc(((size_t)output_lmax + 1) * sizeof *remapped);
    phi = calloc((size_t)input_lmax + 1, sizeof *phi);
  }
  if (!ells || !spectra || ((apply_lensing || epochs) && !lensing) ||
      (apply_lensing && (!unlensed || !remapped || !phi)))
    goto out_free;
  for (size_t i = 0; i < count; ++i)
    ells[i] = (int)i + 2;
  if (scalar_spectra_model(cosmology, history, ells, count, k, power, k_count,
			   step_scale, epochs, epoch_count, version, feedback,
			   external, condition, spectra, lensing,
			   run.workers) ||
      remap_model(spectra, lensing, input_lmax, output_lmax, angular_steps,
		  scale, lensing_amplitude, 0, run.lens_template, unlensed, phi,
		  remapped, lqc))
    goto out_free;
  /* The power-law CLI feeds identical primary spectra to the pair. */
  int identical = 1;
  for (size_t j = 0; j < count; ++j) {
    const angular_power_t a = spectra[j].lqc_cl, b = spectra[j].gr_cl;
    if (a.tt != b.tt || a.ee != b.ee || a.te != b.te ||
	(apply_lensing && lensing[j].lqc_phi_phi != lensing[j].gr_phi_phi)) {
      identical = 0;
      break;
    }
  }
  if (identical)
    memcpy(gr, lqc, ((size_t)output_lmax + 1) * sizeof *gr);
  else if (remap_model(spectra, lensing, input_lmax, output_lmax, angular_steps,
		       scale, lensing_amplitude, 1, run.lens_template, unlensed,
		       phi, remapped, gr))
    goto out_free;
  if (cross) {
    double unit = sqrt(scale) * sqrt(lensing_amplitude);
    for (int l = 0; l <= output_lmax; ++l) {
      camb_lensing_cross_t raw = apply_lensing && l >= 2
				     ? lensing[l - 2].cross
				     : (camb_lensing_cross_t){0};
      cross[l] =
	  (camb_lensing_cross_t){unit * raw.lqc_phi_t, unit * raw.lqc_phi_e,
				 unit * raw.gr_phi_t, unit * raw.gr_phi_e};
      if (!isfinite(cross[l].lqc_phi_t) || !isfinite(cross[l].lqc_phi_e) ||
	  !isfinite(cross[l].gr_phi_t) || !isfinite(cross[l].gr_phi_e))
	goto out_free;
    }
  }
  rc = 0;
out_free:
  free(phi);
  free(remapped);
  free(unlensed);
  free(lensing);
  free(spectra);
  free(ells);
  return rc;
}

int camb_scalar_lensed_halofit(const cmb_cosmology_t *cosmology,
			       const cmb_history_t *history, const double *k,
			       const transfer_power_t *power, size_t k_count,
			       int input_lmax, int output_lmax,
			       double step_scale, size_t angular_steps,
			       const size_t *epochs, size_t epoch_count,
			       camb_halofit_version_t version, cmb_point_t *lqc,
			       cmb_point_t *gr)
{
  return camb_scalar_lensed_initial(
      cosmology, history, k, power, k_count, input_lmax, output_lmax,
      step_scale, angular_steps, 1., epochs, epoch_count, version,
      (camb_hmcode_feedback_t){0}, NULL, NULL, lqc, gr);
}

int camb_scalar_lensed_external(const cmb_cosmology_t *cosmology,
				const cmb_history_t *history, const double *k,
				const transfer_power_t *power, size_t k_count,
				int input_lmax, int output_lmax,
				double step_scale, size_t angular_steps,
				const size_t *epochs, size_t epoch_count,
				const camb_external_nonlinear_t *external,
				cmb_point_t *lqc, cmb_point_t *gr)
{
  if (!external || !epochs)
    return 1;
  return camb_scalar_lensed_initial(
      cosmology, history, k, power, k_count, input_lmax, output_lmax,
      step_scale, angular_steps, 1., epochs, epoch_count, 0,
      (camb_hmcode_feedback_t){0}, external, NULL, lqc, gr);
}

int camb_scalar_lensed(const cmb_cosmology_t *cosmology,
		       const cmb_history_t *history, const double *k,
		       const transfer_power_t *power, size_t k_count,
		       int input_lmax, int output_lmax, double step_scale,
		       size_t angular_steps, cmb_point_t *lqc, cmb_point_t *gr)
{
  return camb_scalar_lensed_halofit(cosmology, history, k, power, k_count,
				    input_lmax, output_lmax, step_scale,
				    angular_steps, NULL, 0, 0, lqc, gr);
}
