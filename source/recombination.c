#include <equations.h>
#include <float.h>
#include <late_model.h>
#include <math.h>
#include <recombination.h>
#include <saha.h>
#include <stdlib.h>

static double alpha_b(double temperature)
{
  double t =
      temperature / accepted_constants.hydrogen_rates.alpha_temperature_k;

  return accepted_constants.hydrogen_rates.alpha_m3_s *
	 pow(t, accepted_constants.hydrogen_rates.alpha_b) /
	 (1. + accepted_constants.hydrogen_rates.alpha_c *
		   pow(t, accepted_constants.hydrogen_rates.alpha_d));
}

static double helium_alpha(size_t line_index, double temperature)
{
  double s =
      sqrt(temperature / accepted_constants.helium_fit_temperatures_k[0]);
  double t =
      sqrt(temperature / accepted_constants.helium_fit_temperatures_k[1]);
  double p = accepted_constants.helium_lines[line_index].alpha_power;

  return accepted_constants.helium_lines[line_index].alpha_m3_s /
	 (s * pow(1. + s, 1. - p) * pow(1. + t, 1. + p));
}

static double hydrogen_density(const recombination_model_t *m, double a)
{
  return equation_number_density(m->n_h0, a);
}

static double compton_rate(const recombination_model_t *m, double temperature,
			   double hubble)
{
  double t2 = temperature * temperature;

  return m->compton_prefactor * t2 * t2 / hubble;
}

static double compton_coupling(const recombination_model_t *m, double rate,
			       double xe)
{
  return rate * xe / (1. + m->helium + xe);
}

static void init_atomic(recombination_model_t *m, double y)
{
  const accepted_constants_t *accepted = &accepted_constants;
  double c = accepted->units.meters_per_km * accepted->late.light_km_s;
  double h = 2. * pi * accepted->late.hbar_j_s;
  double energy = accepted->atomic.hydrogen_ev * accepted->late.electronvolt_j;
  double mu =
      accepted->atomic.electron_mass_kg /
      (1. + accepted->atomic.electron_mass_kg / accepted->late.proton_mass_kg);

  m->n_h0 =
      m->expansion.s.hydrogen_density_factor_m3 * hydrogen_mass_fraction(y);
  m->helium = helium_to_hydrogen_number_ratio(y);
  m->alpha_wavelength_m =
      h * c / (accepted->cosmology.lyman_alpha_energy_fraction * energy);
  m->ionization_k = energy / accepted->late.boltzmann_j_k;
  m->electron_phase =
      mu * accepted->late.boltzmann_j_k / (h * accepted->late.hbar_j_s);
  mu = accepted->atomic.electron_mass_kg /
       (1. + accepted->atomic.electron_mass_kg /
		 (4. * accepted->late.proton_mass_kg));
  m->helium_phase =
      mu * accepted->late.boltzmann_j_k / (h * accepted->late.hbar_j_s);
  m->helium_ionization_k = accepted->atomic.helium_first_ev *
			   accepted->late.electronvolt_j /
			   accepted->late.boltzmann_j_k;
  m->evolve_helium = m->helium > 0.;
  m->compton_prefactor = equation_compton_temperature_prefactor();
}

static void helium_line_rates(const recombination_model_t *m, double hubble,
			      recombination_rates_t *r)
{
  const accepted_constants_t *accepted = &accepted_constants;
  double c = accepted->units.meters_per_km * accepted->late.light_km_s;
  double hc_k =
      2. * pi * accepted->late.hbar_j_s * c / accepted->late.boltzmann_j_k;
  double phase = m->helium_phase * r->temperature;
  double phase_volume = phase * sqrt(phase);
  double doppler_fraction =
      sqrt(2. * accepted->late.boltzmann_j_k * r->temperature /
	   (4. * accepted->late.proton_mass_kg * c * c));
  double ground_boltzmann = exp(-m->helium_ionization_k / r->temperature);

  for (size_t i = 0; i < 2; ++i) {
    double wavelength = 1. / accepted->helium_lines[i].resonance_m_inv;
    double doppler_hz = c / wavelength * doppler_fraction;
    double excitation_k = hc_k * accepted->helium_lines[i].metastable_m_inv;
    double split_k = hc_k * (accepted->helium_lines[i].resonance_m_inv -
			     accepted->helium_lines[i].metastable_m_inv);
    double decay = 3. * accepted->helium_lines[i].resonance_decay_s;
    double beta = 4. * helium_alpha(i, r->temperature) * phase_volume;
    helium_line_rates_t *p = r->helium + i;

    p->sobolev = decay * wavelength * wavelength * wavelength * m->helium *
		 r->density_over_hubble / (8. * pi);
    p->continuum = decay * m->helium * wavelength * wavelength /
		   (8. * pi * sqrt(pi) * doppler_hz *
		    accepted->helium_lines[i].hydrogen_cross_section_m2);
    p->boltzmann = exp(-split_k / r->temperature);
    p->photoionization =
	beta * exp(-(m->helium_ionization_k - excitation_k) / r->temperature) /
	(i == 0 ? 1. : 3.);
    p->ground_photoionization = beta * ground_boltzmann / hubble;
  }
}

static recombination_rates_t rates_at(const recombination_model_t *m,
				      double log_a)
{
  double a = exp(log_a);
  double temperature = m->expansion.c.temperature / a;
  double hubble = late_hubble_s(&m->expansion, a);
  double density_over_hubble = hydrogen_density(m, a) / hubble;
  double wave = m->alpha_wavelength_m;
  double phase = m->electron_phase * temperature;
  double energy_over_t = m->ionization_k / temperature;
  double beta_scale = alpha_b(temperature) * phase * sqrt(phase);

  recombination_rates_t rates = {
      .temperature = temperature,
      .compton = compton_rate(m, temperature, hubble),
      .density_over_hubble = density_over_hubble,
      .escape_density = wave * wave * wave * density_over_hubble / (8. * pi),
      .photoionization =
	  beta_scale *
	  exp(-accepted_constants.cosmology.hydrogen_two_to_ground_factor *
	      energy_over_t),
      .ground_photoionization = beta_scale * exp(-energy_over_t) / hubble,
      .hydrogen_fudge =
	  m->recfast_hydrogen ? accepted_constants.recfast.hydrogen_fudge : 0.,
      .electron_phase = m->electron_phase,
      .ionization_k = m->ionization_k,
      .hubble = hubble,
  };
  if (m->recfast_hydrogen) {
    /* RECFAST's double-Gaussian correction to Lyman-alpha escape.
		 */
    double log_z =
	log(temperature / accepted_constants.recfast.log_temp_pivot_k);
    double first = (log_z - accepted_constants.recfast.bump_1_center) /
		   accepted_constants.recfast.bump_1_width;
    double second = (log_z - accepted_constants.recfast.bump_2_center) /
		    accepted_constants.recfast.bump_2_width;
    rates.escape_density *=
	1. - accepted_constants.recfast.bump_1_amplitude * exp(-first * first) +
	accepted_constants.recfast.bump_2_amplitude * exp(-second * second);
  }

  if (m->evolve_helium)
    helium_line_rates(m, hubble, &rates);
  return rates;
}

static double electron_fraction(const recombination_model_t *m,
				recombination_state_t state)
{
  return state.proton + m->helium * state.helium_ion;
}

static double helium_rhs(const recombination_rates_t *r,
			 recombination_state_t state, double xe)
{
  double neutral = 1. - state.helium_ion;
  double neutral_h = 1. - state.proton;
  double temperature = state.theta * r->temperature;
  double rhs = 0.;

  for (size_t i = 0; i < 2; ++i) {
    const helium_line_rates_t *p = r->helium + i;
    double tau = p->sobolev * neutral;
    double escape = tau > 0. ? -expm1(-tau) / tau : 1.;
    double decay, capture;

    if (neutral_h > 0.) {
      double ratio = p->continuum * neutral / (neutral_h * sqrt(state.theta));
      double probability =
	  1. /
	  (1. +
	   accepted_constants.helium_lines[i].continuum_scale *
	       pow(ratio, accepted_constants.helium_lines[i].continuum_power));
      escape = fmin(1., escape + probability / (i == 0 ? 1. : 3.));
    }
    /* The 2p/2s statistical weight ratio is 3 for singlets. */
    decay = accepted_constants.helium_lines[i].resonance_decay_s * escape *
	    p->boltzmann;
    if (i == 0)
      decay = 3. * decay + accepted_constants.helium_two_photon_s;
    capture = r->density_over_hubble * helium_alpha(i, temperature);
    rhs +=
	decay / (decay + p->photoionization) *
	(p->ground_photoionization * neutral - capture * xe * state.helium_ion);
  }
  return rhs;
}

/*
 * The case-B capture rates use T_m, and detailed-balance photoionization
 * uses T_gamma. At equal temperatures the ionic stationary states obey
 * the Saha relations for H and He I.
 */
static double hydrogen_rhs(const recombination_rates_t *r,
			   recombination_state_t state, double xe)
{
  double neutral = 1. - state.proton;
  double escape = r->escape_density * neutral;
  double decay = 1. + escape * accepted_constants.hydrogen_rates.two_photon_s;
  double matter = state.theta * r->temperature;
  double alpha = alpha_b(matter);
  double photoionization = r->photoionization;
  double ground_photoionization = r->ground_photoionization;
  double fudge = 1.;
  if (r->hydrogen_fudge) {
    /* RECFAST evaluates both rates at the gas temperature and
		 * applies its hydrogen fudge to capture and photoionization
		 * together. */
    double phase = r->electron_phase * matter;
    double beta = alpha * phase * sqrt(phase);
    double energy = r->ionization_k / matter;
    photoionization =
	beta * exp(-accepted_constants.cosmology.hydrogen_two_to_ground_factor *
		   energy);
    ground_photoionization = beta * exp(-energy) / r->hubble;
    fudge = r->hydrogen_fudge;
  }
  double c_factor = decay / (decay + escape * fudge * photoionization);
  double capture = r->density_over_hubble * alpha;
  return fudge * c_factor *
	 (ground_photoionization * neutral - capture * xe * state.proton);
}

/* Hold the other ion fixed and eliminate theta in each scalar solve. */
static int implicit_ion(const recombination_model_t *m,
			const recombination_rates_t *r, double h, int helium,
			recombination_state_t base,
			recombination_state_t *stage)
{
  double lo = 0., hi = 1.;
  double old = helium ? base.helium_ion : base.proton;

  /* A trace ion needs absolute resolution well below DBL_EPSILON. */
  for (int i = 0; i < 2 * DBL_MANT_DIG; ++i) {
    double mid = lo + .5 * (hi - lo);
    double xe, mix, rhs, residual;

    if (helium)
      stage->helium_ion = mid;
    else
      stage->proton = mid;
    xe = electron_fraction(m, *stage);
    mix = h * compton_coupling(m, r->compton, xe);
    stage->theta = (base.theta + mix) / (1. + h + mix);
    rhs = helium ? helium_rhs(r, *stage, xe) : hydrogen_rhs(r, *stage, xe);
    residual = mid - old - h * rhs;
    if (!isfinite(residual))
      return 1;
    if (mid == lo || mid == hi)
      break;
    if (residual > 0.)
      hi = mid;
    else
      lo = mid;
  }
  return 0;
}

static int implicit_stage(const recombination_model_t *m, double t, double h,
			  recombination_state_t base,
			  recombination_state_t *stage)
{
  recombination_rates_t r;
  const double tolerance = 64. * DBL_EPSILON;

  if (!(base.proton >= 0. && base.proton <= 1.) ||
      !(base.helium_ion >= 0. && base.helium_ion <= 1.) ||
      !(base.theta > 0. && base.theta <= 1.))
    return 1;
  *stage = base;
  r = rates_at(m, t);
  if (!m->evolve_helium)
    return implicit_ion(m, &r, h, 0, base, stage);

  /* Iterate the two bracketed ion solves to a common stage charge. */
  for (int i = 0; i < 12; ++i) {
    recombination_state_t previous = *stage;
    double helium_scale;

    if (implicit_ion(m, &r, h, 1, base, stage) ||
	implicit_ion(m, &r, h, 0, base, stage))
      return 1;
    helium_scale =
	fmax(stage->helium_ion,
	     policy_constants.recombination.freeze_helium_charge / m->helium);
    if (fabs(stage->proton - previous.proton) <= tolerance * stage->proton &&
	fabs(stage->helium_ion - previous.helium_ion) <=
	    tolerance * helium_scale)
      return 0;
  }
  return 1;
}

/* Two-stage, second-order, L-stable SDIRK with gamma = 1 - 1/sqrt(2). */
static int sdirk_step(const recombination_model_t *m, double t, double h,
		      recombination_state_t old, recombination_state_t *next)
{
  const double gamma = policy_constants.recombination.sdirk_gamma;
  const double stage_ratio = (1. - gamma) / gamma;
  recombination_state_t first, base;

  if (implicit_stage(m, t + gamma * h, gamma * h, old, &first))
    return 1;
  base.proton = old.proton + stage_ratio * (first.proton - old.proton);
  base.helium_ion =
      old.helium_ion + stage_ratio * (first.helium_ion - old.helium_ion);
  base.theta = old.theta + stage_ratio * (first.theta - old.theta);
  return implicit_stage(m, t + h, gamma * h, base, next);
}

static int evolve(recombination_model_t *m, double target, double rtol,
		  double *t, double *step, size_t *attempts,
		  recombination_state_t *state)
{
  while (*t < target) {
    double end = fmin(target, *t + *step);
    double h = end - *t;
    double error = INFINITY;
    recombination_state_t full, mid, refined;

    if (h <= 0. ||
	++*attempts > policy_constants.recombination.max_step_attempts)
      return 1;
    if (!sdirk_step(m, *t, h, *state, &full) &&
	!sdirk_step(m, *t, .5 * h, *state, &mid) &&
	!sdirk_step(m, *t + .5 * h, .5 * h, mid, &refined)) {
      double err_x = fabs(full.proton / refined.proton - 1.);
      double err_t = fabs(full.theta / refined.theta - 1.);
      error = fmax(err_x, err_t) / 3.;
      if (m->evolve_helium) {
	double charge = m->helium * refined.helium_ion;
	double delta = m->helium * fabs(full.helium_ion - refined.helium_ion);
	double floor = policy_constants.recombination.freeze_helium_charge;
	error = fmax(error, delta / (3. * fmax(charge, floor)));
      }
    }
    if (error <= rtol) {
      *state = refined;
      *t =
	  end; /* Retain the trace species and its charge after * freeze-out. */
      if (m->evolve_helium &&
	  m->expansion.c.temperature <=
	      exp(end) * policy_constants.recombination.handoff_temperature_k &&
	  m->helium * state->helium_ion <=
	      policy_constants.recombination.freeze_helium_charge)
	m->evolve_helium = 0;
    }
    *step =
	h * (error == 0. ? 2. : fmin(2., fmax(.2, .9 * cbrt(rtol / error))));
    *step = fmin(*step, policy_constants.recombination.max_log_step);
  }
  return 0;
}

static int equilibrium(const recombination_model_t *m, double y, double a,
		       saha_state_t *saha, double *theta)
{
  double temperature = m->expansion.c.temperature / a;
  double hubble = late_hubble_s(&m->expansion, a);
  double coupling;

  if (saha_equilibrium(temperature, hydrogen_density(m, a), y, saha))
    return 1;
  coupling =
      compton_coupling(m, compton_rate(m, temperature, hubble), saha->xe);
  *theta = coupling / (1. + coupling);
  return !(*theta > 0. && *theta <= 1.);
}

static int integrate_recombination(const late_model_t *model, double y,
				   const double *a, size_t count, double rtol,
				   thermo_point_t *out,
				   recombination_species_t *species,
				   int recfast_hydrogen)
{
  recombination_model_t m;
  saha_state_t initial;
  recombination_state_t state;
  double handoff, handoff_temperature, t;
  double step = policy_constants.recombination.max_log_step, *xe, *tb;
  size_t attempts = 0;
  int rc = 1;

  if (!model)
    return 1;
  const late_cosmology_t *c = &model->c;
  m.expansion = *model;
  m.recfast_hydrogen = recfast_hydrogen;
  if (!out || !(y >= 0. && y <= .5) ||
      !(rtol >= policy_constants.recombination.min_rtol &&
	rtol <= policy_constants.recombination.max_rtol) ||
      late_axis_invalid(a, count) || c->omega_b <= 0. ||
      c->temperature / a[0] >
	  policy_constants.recombination.max_initial_temperature_k)
    return 1;

  init_atomic(&m, y);
  handoff_temperature =
      m.evolve_helium
	  ? policy_constants.recombination.helium_handoff_temperature_k
	  : policy_constants.recombination.handoff_temperature_k;
  handoff = c->temperature / handoff_temperature;
  if (equilibrium(&m, y, handoff, &initial, &state.theta) ||
      initial.h_i > policy_constants.recombination.max_h_neutral ||
      (m.evolve_helium &&
       initial.he_i > policy_constants.recombination.max_he_neutral) ||
      m.helium * initial.he_iii >
	  policy_constants.recombination.max_heiii_charge)
    return 1;
  state.proton = initial.h_ii;
  state.helium_ion = m.evolve_helium ? initial.he_ii + initial.he_iii : 0.;
  t = log(handoff);

  /* count is bounded by the late-background grid contract. */
  xe = calloc(2 * count, sizeof *xe);
  if (!xe)
    return 1;
  tb = xe + count;
  for (size_t i = 0; i < count; ++i) {
    recombination_species_t ions;
    double theta;

    if (a[i] <= handoff) {
      saha_state_t saha;
      if (equilibrium(&m, y, a[i], &saha, &theta))
	goto out_free;
      xe[i] = saha.xe;
      ions = (recombination_species_t){
	  saha.h_ii,
	  y > 0. ? saha.he_ii : 0.,
	  y > 0. ? saha.he_iii : 0.,
      };
    } else {
      if (evolve(&m, log(a[i]), rtol, &t, &step, &attempts, &state))
	goto out_free;
      xe[i] = electron_fraction(&m, state);
      theta = state.theta;
      ions = (recombination_species_t){
	  state.proton,
	  state.helium_ion,
	  0.,
      };
    }
    if (species)
      species[i] = ions;
    tb[i] = theta * (c->temperature / a[i]);
  }
  rc = camb_late_thermodynamics_model(model, y, a, xe, tb, count, out);
out_free:
  free(xe);
  return rc;
}

int camb_recombination_model(const late_model_t *model, double y,
			     const double *a, size_t count, double rtol,
			     thermo_point_t *out)
{
  return integrate_recombination(model, y, a, count, rtol, out, NULL, 1);
}

int camb_recombination_curved(const late_cosmology_t *c, double omk, double w0,
			      double wa, double y, const double *a,
			      size_t count, double rtol, thermo_point_t *out,
			      recombination_species_t *species)
{
  late_model_t model;
  if (late_model_init_curved(c, sizeof *c, omk, w0, wa, &model))
    return 1;
  return integrate_recombination(&model, y, a, count, rtol, out, species, 0);
}

int recombination_with_species(const late_cosmology_t *c, double y,
			       const double *a, size_t count, double rtol,
			       thermo_point_t *out,
			       recombination_species_t *species)
{
  return camb_recombination_curved(c, 0., -1., 0., y, a, count, rtol, out,
				   species);
}

int recombination(const late_cosmology_t *c, double y, const double *a,
		  size_t count, double rtol, thermo_point_t *out)
{
  return recombination_with_species(c, y, a, count, rtol, out, NULL);
}
