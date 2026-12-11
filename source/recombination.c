#include <equations.h>
#include <helpers/real.h>
#include <late_model.h>
#include <recombination.h>
#include <saha.h>
#include <stdlib.h>

/**
 * Compute physical hydrogen nuclei number density at scale factor a.
 * @param m Initialized recombination model.
 * @param a Scale factor.
 * @return Hydrogen number density in m^-3.
 */
static real_t hydrogen_density(const recombination_model_t* m, real_t a) { return equation_number_density(m->n_h0, a); }

/**
 * Compute the dimensionless Compton temperature-coupling rate factor.
 * @param temperature Radiation temperature in K.
 * @param hubble Expansion rate H in s^-1.
 * @return Compton exchange rate divided by the expansion rate.
 */
static real_t compton_rate(real_t temperature, real_t hubble) {
  real_t t2 = temperature * temperature;

  return COMPTON_TEMPERATURE_S_INV_K4 * t2 * t2 / hubble;
}

/**
 * Scale the Compton rate by the free-electron fraction per total particle.
 * @param m Initialized recombination model.
 * @param rate Rate factor returned by compton_rate().
 * @param xe Free electrons per hydrogen nucleus.
 * @return Dimensionless Compton thermal coupling `rate * xe / (1 + f_He + xe)`.
 */
static real_t compton_coupling(const recombination_model_t* m, real_t rate, real_t xe) {
  return rate * xe / (1. + m->helium + xe);
}

/**
 * Populate atomic constants, densities, and phase factors in a recombination model.
 * Requires `m->expansion.s` to be initialized beforehand.
 * @param m Model to populate.
 * @param y Primordial helium mass fraction.
 */
static void init_atomic(recombination_model_t* m, real_t y) {
  real_t c = LIGHT_SPEED_M_S;
  real_t h = PLANCK_CONSTANT_J_S;
  real_t energy = ATOMIC_HYDROGEN_EV * ELECTRONVOLT_J;
  real_t mu = ATOMIC_ELECTRON_MASS_KG / (1. + ATOMIC_ELECTRON_MASS_KG / PROTON_MASS_KG);

  m->n_h0 = m->expansion.s.hydrogen_density_factor_m3 * hydrogen_mass_fraction(y);
  m->helium = helium_to_hydrogen_number_ratio(y);
  m->alpha_wavelength_m = h * c / (HYDROGEN_LYMAN_ALPHA_ENERGY_FRACTION * energy);
  m->ionization_k = energy / BOLTZMANN_J_K;
  m->electron_phase = mu * BOLTZMANN_J_K / (h * REDUCED_PLANCK_CONSTANT_J_S);
  mu = ATOMIC_ELECTRON_MASS_KG / (1. + ATOMIC_ELECTRON_MASS_KG / (ATOMIC_HELIUM_MASS_NUMBER * PROTON_MASS_KG));
  m->helium_phase = mu * BOLTZMANN_J_K / (h * REDUCED_PLANCK_CONSTANT_J_S);
  m->helium_ionization_k = ATOMIC_HELIUM_FIRST_EV * ELECTRONVOLT_J / BOLTZMANN_J_K;
  m->evolve_helium = m->helium > 0.;
}

/**
 * Compute singlet and triplet He I line-escape and photoionization rates.
 * @param m Initialized recombination model.
 * @param hubble Expansion rate H in s^-1.
 * @param r Rate table with temperature and density_over_hubble set; receives helium[0..1].
 */
static void helium_line_rates(const recombination_model_t* m, real_t hubble, recombination_rates_t* r) {
  real_t c = LIGHT_SPEED_M_S;
  real_t phase = m->helium_phase * r->temperature;
  real_t phase_volume = phase * real_sqrt(phase);
  real_t doppler_fraction =
      real_sqrt(2. * BOLTZMANN_J_K * r->temperature / (ATOMIC_HELIUM_MASS_NUMBER * PROTON_MASS_KG * c * c));
  real_t ground_boltzmann = real_exp(-m->helium_ionization_k / r->temperature);

  for (size_t i = 0; i < 2; ++i) {
    real_t wavelength = REAL_C(1.) / helium_lines[i].resonance_m_inv;
    real_t doppler_hz = c / wavelength * doppler_fraction;
    real_t excitation_k = WAVENUMBER_TO_K_M * helium_lines[i].metastable_m_inv;
    real_t split_k = WAVENUMBER_TO_K_M * (helium_lines[i].resonance_m_inv - helium_lines[i].metastable_m_inv);
    real_t decay = 3. * helium_lines[i].resonance_decay_s;
    real_t beta = 4. * equation_helium_capture(i, r->temperature) * phase_volume;
    helium_line_rates_t* p = r->helium + i;

    p->sobolev = decay * wavelength * wavelength * wavelength * m->helium * r->density_over_hubble / MATH_EIGHT_PI;
    p->continuum = decay * m->helium * wavelength * wavelength /
                   (MATH_EIGHT_PI * MATH_SQRT_PI * doppler_hz * helium_lines[i].hydrogen_cross_section_m2);
    p->boltzmann = real_exp(-split_k / r->temperature);
    p->photoionization =
        beta * real_exp(-(m->helium_ionization_k - excitation_k) / r->temperature) / (i == 0 ? 1. : 3.);
    p->ground_photoionization = beta * ground_boltzmann / hubble;
  }
}

/**
 * Evaluate H and, when active, He I recombination rates at log(a).
 * @param m Initialized recombination model.
 * @param log_a Natural logarithm of the scale factor.
 * @return Precomputed rates for the effective-atom RHS functions.
 */
static recombination_rates_t rates_at(const recombination_model_t* m, real_t log_a) {
  real_t a = real_exp(log_a);
  real_t temperature = m->expansion.c.temperature / a;
  real_t hubble = late_hubble_s(&m->expansion, a);
  real_t density_over_hubble = hydrogen_density(m, a) / hubble;
  real_t wave = m->alpha_wavelength_m;
  real_t phase = m->electron_phase * temperature;
  real_t energy_over_t = m->ionization_k / temperature;
  real_t beta_scale = equation_hydrogen_capture(temperature) * phase * real_sqrt(phase);

  recombination_rates_t rates = {
      .temperature = temperature,
      .compton = compton_rate(temperature, hubble),
      .density_over_hubble = density_over_hubble,
      .escape_density = wave * wave * wave * density_over_hubble / MATH_EIGHT_PI,
      .photoionization = beta_scale * real_exp(-HYDROGEN_TWO_TO_GROUND_FACTOR * energy_over_t),
      .ground_photoionization = beta_scale * real_exp(-energy_over_t) / hubble,
  };
  if (m->evolve_helium) helium_line_rates(m, hubble, &rates);
  return rates;
}

/**
 * Compute free electrons per hydrogen nucleus from the evolved ionic state.
 * @param m Initialized recombination model.
 * @param state Current ionization state.
 * @return Free-electron fraction `proton + f_He * helium_ion`.
 */
static real_t electron_fraction(const recombination_model_t* m, recombination_state_t state) {
  return state.proton + m->helium * state.helium_ion;
}

/**
 * Evaluate the kinetic He I ionization derivative with respect to ln(a).
 * @param r Precomputed rates at the current scale factor.
 * @param state Trial ionization state and matter-to-radiation ratio theta.
 * @param xe Free electrons per hydrogen nucleus.
 * @return `dx_HeII / d(ln a)` summed over singlet and triplet channels.
 */
static real_t helium_rhs(const recombination_rates_t* r, recombination_state_t state, real_t xe) {
  real_t neutral = 1. - state.helium_ion;
  real_t neutral_h = 1. - state.proton;
  real_t temperature = state.theta * r->temperature;
  real_t rhs = 0.;

  for (size_t i = 0; i < 2; ++i) {
    const helium_line_rates_t* p = r->helium + i;
    real_t tau = p->sobolev * neutral;
    real_t escape = tau > 0. ? -real_expm1(-tau) / tau : 1.;
    real_t decay, capture;

    if (neutral_h > 0.) {
      real_t ratio = p->continuum * neutral / (neutral_h * real_sqrt(state.theta));
      real_t probability =
          REAL_C(1.) / (1. + helium_lines[i].continuum_scale * real_pow(ratio, helium_lines[i].continuum_power));
      escape = real_fmin(1., escape + probability / (i == 0 ? 1. : 3.));
    }
    /* The 2p/2s statistical weight ratio is 3 for singlets. */
    decay = helium_lines[i].resonance_decay_s * escape * p->boltzmann;
    if (i == 0) decay = 3. * decay + HELIUM_TWO_PHOTON_S;
    capture = r->density_over_hubble * equation_helium_capture(i, temperature);
    rhs +=
        decay / (decay + p->photoionization) * (p->ground_photoionization * neutral - capture * xe * state.helium_ion);
  }
  return rhs;
}

/**
 * Evaluate the Peebles effective-atom H ionization derivative with respect to ln(a).
 * The case-B capture rates use T_m, and detailed-balance photoionization
 * uses T_gamma. At equal temperatures the ionic stationary states obey
 * the Saha relations for H and He I.
 * @param r Precomputed rates at the current scale factor.
 * @param state Trial ionization state and matter-to-radiation ratio theta.
 * @param xe Free electrons per hydrogen nucleus.
 * @return `dx_HII / d(ln a)`.
 */
static real_t hydrogen_rhs(const recombination_rates_t* r, recombination_state_t state, real_t xe) {
  real_t neutral = 1. - state.proton;
  real_t escape = r->escape_density * neutral;
  real_t decay = 1. + escape * HYDROGEN_RATES_TWO_PHOTON_S;
  real_t matter = state.theta * r->temperature;
  real_t alpha = equation_hydrogen_capture(matter);
  real_t photoionization = r->photoionization;
  real_t ground_photoionization = r->ground_photoionization;
  real_t c_factor = decay / (decay + escape * photoionization);
  real_t capture = r->density_over_hubble * alpha;
  return c_factor * (ground_photoionization * neutral - capture * xe * state.proton);
}

/**
 * Solve one implicit SDIRK ion equation holding the other ion fixed and eliminating theta.
 * @param m Initialized recombination model.
 * @param r Precomputed rates at the stage time.
 * @param h Scaled implicit step `gamma * d(ln a)`.
 * @param helium Nonzero to solve for He II; zero to solve for H II.
 * @param base Stage base state.
 * @param stage In/out stage state updated with the solved ion fraction and theta.
 * @return 0 on convergence, 1 on non-finite residual or exhausted iterations.
 */
static int implicit_ion(const recombination_model_t* m, const recombination_rates_t* r, real_t h, int helium,
                        recombination_state_t base, recombination_state_t* stage) {
  real_t lo = 0., hi = 1.;
  real_t old = helium ? base.helium_ion : base.proton;

  /* The previous stage is normally close to the root. Use secant steps
   * only inside the physical bracket. Reserve a full bisection budget
   * for the small trace ion when the two residuals nearly cancel. */
  enum { secant_attempts = 12, bisections = 2 * REAL_MANT_DIG };
  real_t* fraction = helium ? &stage->helium_ion : &stage->proton;
  real_t previous = *fraction, previous_residual = 0.;
  for (int i = 0; i <= secant_attempts + bisections; ++i) {
    real_t ion = *fraction;
    real_t xe = electron_fraction(m, *stage);
    real_t mix = h * compton_coupling(m, r->compton, xe);
    stage->theta = (base.theta + mix) / (1. + h + mix);
    real_t rhs = helium ? helium_rhs(r, *stage, xe) : hydrogen_rhs(r, *stage, xe);
    real_t residual = ion - old - h * rhs;
    if (!real_isfinite(residual)) return 1;
    if (residual == 0.) return 0;
    if (residual > 0.)
      hi = ion;
    else
      lo = ion;

    real_t next = lo + .5 * (hi - lo);
    if (next == lo || next == hi) {
      /* Recompute theta at the rounded midpoint of adjacent values. */
      if (next != ion) {
        *fraction = next;
        mix = h * compton_coupling(m, r->compton, electron_fraction(m, *stage));
        stage->theta = (base.theta + mix) / (1. + h + mix);
      }
      return 0;
    }
    if (i && i <= secant_attempts && previous_residual != residual) {
      real_t trial = ion - residual * (ion - previous) / (residual - previous_residual);
      if (trial == ion) trial = real_nextafter(ion, residual > 0. ? lo : hi);
      if (trial > lo && trial < hi) next = trial;
    }
    previous_residual = residual;
    previous = ion;
    *fraction = next;
  }
  return 1;
}

/**
 * Solve a coupled implicit SDIRK stage for H II, He II, and theta.
 * @param m Initialized recombination model.
 * @param t Stage coordinate `ln(a)`.
 * @param h Scaled implicit step `gamma * d(ln a)`.
 * @param base Stage base state with ion fractions in [0, 1] and theta in (0, 1].
 * @param stage Output converged stage state.
 * @return 0 on convergence, 1 on invalid base state or non-convergence.
 */
static int implicit_stage(const recombination_model_t* m, real_t t, real_t h, recombination_state_t base,
                          recombination_state_t* stage) {
  recombination_rates_t r;
  const real_t tolerance = RECOMBINATION_JACOBIAN_TOLERANCE_EPS * REAL_EPSILON;

  if (!(base.proton >= 0. && base.proton <= 1.) || !(base.helium_ion >= 0. && base.helium_ion <= 1.) ||
      !(base.theta > 0. && base.theta <= 1.))
    return 1;
  *stage = base;
  r = rates_at(m, t);
  if (!m->evolve_helium) return implicit_ion(m, &r, h, 0, base, stage);

  /* Iterate the two bracketed ion solves to a common stage charge. */
  for (size_t i = 0; i < RECOMBINATION_NEWTON_MAX_ITERATIONS; ++i) {
    recombination_state_t previous = *stage;
    real_t helium_scale;

    if (implicit_ion(m, &r, h, 1, base, stage) || implicit_ion(m, &r, h, 0, base, stage)) return 1;
    helium_scale = real_fmax(stage->helium_ion, RECOMBINATION_FREEZE_HELIUM_CHARGE / m->helium);
    if (real_fabs(stage->proton - previous.proton) <= tolerance * stage->proton &&
        real_fabs(stage->helium_ion - previous.helium_ion) <= tolerance * helium_scale)
      return 0;
  }
  return 1;
}

/**
 * Advance one step with a two-stage, second-order, L-stable SDIRK method.
 * Uses `gamma = 1 - 1/sqrt(2)`.
 * @param m Initialized recombination model.
 * @param t Starting coordinate `ln(a)`.
 * @param h Step size in `ln(a)`.
 * @param old State at `t`.
 * @param next Output state at `t + h`.
 * @return 0 on success, 1 if either implicit stage fails.
 */
static int sdirk_step(const recombination_model_t* m, real_t t, real_t h, recombination_state_t old,
                      recombination_state_t* next) {
  const real_t gamma = RECOMBINATION_SDIRK_GAMMA;
  const real_t stage_ratio = (1. - gamma) / gamma;
  recombination_state_t first, base;

  if (implicit_stage(m, t + gamma * h, gamma * h, old, &first)) return 1;
  base.proton = old.proton + stage_ratio * (first.proton - old.proton);
  base.helium_ion = old.helium_ion + stage_ratio * (first.helium_ion - old.helium_ion);
  base.theta = old.theta + stage_ratio * (first.theta - old.theta);
  return implicit_stage(m, t + h, gamma * h, base, next);
}

/**
 * Integrate the coupled recombination ODEs to target ln(a) with step doubling.
 * Clears `m->evolve_helium` once He II freezes out below the handoff temperature.
 * @param m Mutable recombination model.
 * @param target Target coordinate `ln(a)`.
 * @param rtol Local relative error tolerance.
 * @param t In/out current coordinate `ln(a)`.
 * @param step In/out proposed step size in `ln(a)`.
 * @param attempts In/out cumulative attempted step counter.
 * @param state In/out evolved ionization and temperature-ratio state.
 * @return 0 on reaching target, 1 on non-positive step or exhausted step attempts.
 */
static int evolve(recombination_model_t* m, real_t target, real_t rtol, real_t* t, real_t* step, size_t* attempts,
                  recombination_state_t* state) {
  while (*t < target) {
    real_t end = real_fmin(target, *t + *step);
    real_t h = end - *t;
    real_t error = INFINITY;
    recombination_state_t full, mid, refined;

    if (h <= 0. || ++*attempts > RECOMBINATION_MAX_STEP_ATTEMPTS) return 1;
    if (!sdirk_step(m, *t, h, *state, &full) && !sdirk_step(m, *t, .5 * h, *state, &mid) &&
        !sdirk_step(m, *t + .5 * h, .5 * h, mid, &refined)) {
      real_t err_x = real_fabs(full.proton / refined.proton - 1.);
      real_t err_t = real_fabs(full.theta / refined.theta - 1.);
      error = real_fmax(err_x, err_t) / 3.;
      if (m->evolve_helium) {
        real_t charge = m->helium * refined.helium_ion;
        real_t delta = m->helium * real_fabs(full.helium_ion - refined.helium_ion);
        real_t floor = RECOMBINATION_FREEZE_HELIUM_CHARGE;
        error = real_fmax(error, delta / (3. * real_fmax(charge, floor)));
      }
    }
    if (error <= rtol) {
      *state = refined;
      *t = end;
      /* Retain the trace species and its charge after freeze-out. */
      if (m->evolve_helium && m->expansion.c.temperature <= real_exp(end) * RECOMBINATION_HANDOFF_TEMPERATURE_K &&
          m->helium * state->helium_ion <= RECOMBINATION_FREEZE_HELIUM_CHARGE)
        m->evolve_helium = 0;
    }
    real_t growth = RECOMBINATION_STEP_MAX_SCALE;
    if (error > 0.) {
      real_t proposed = RECOMBINATION_STEP_SAFETY * real_cbrt(rtol / error);
      growth = real_fmin(growth, real_fmax(RECOMBINATION_STEP_MIN_SCALE, proposed));
    }
    *step = real_fmin(h * growth, RECOMBINATION_MAX_LOG_STEP);
  }
  return 0;
}

/**
 * Evaluate Saha equilibrium and steady-state Compton temperature ratio at scale factor a.
 * @param m Initialized recombination model.
 * @param y Primordial helium mass fraction in [0, 1).
 * @param a Scale factor.
 * @param saha Output Saha equilibrium populations.
 * @param theta Output matter-to-radiation temperature ratio `T_m / T_gamma`.
 * @return 0 on success, 1 if Saha fails or theta falls outside (0, 1].
 */
static int equilibrium(const recombination_model_t* m, real_t y, real_t a, saha_state_t* saha, real_t* theta) {
  real_t temperature = m->expansion.c.temperature / a;
  real_t hubble = late_hubble_s(&m->expansion, a);
  real_t coupling;

  if (saha_equilibrium(temperature, hydrogen_density(m, a), y, saha)) return 1;
  coupling = compton_coupling(m, compton_rate(temperature, hubble), saha->xe);
  *theta = coupling / (1. + coupling);
  return !(*theta > 0. && *theta <= 1.);
}

/**
 * Run Saha equilibrium followed by kinetic H/He I recombination on a given grid.
 * @param model Initialized expansion model with positive `omega_b`.
 * @param y Helium mass fraction in [0, `BACKGROUND_MAX_HELIUM_Y`].
 * @param a Strictly increasing scale-factor grid ending at 1.
 * @param count Number of grid nodes.
 * @param rtol Local rate-integration relative tolerance.
 * @param out Caller-owned thermodynamics output of length count; discard on failure.
 * @param species Optional caller-owned ionic-population output of length count, or NULL.
 * @return 0 on success, 1 on validation, allocation, handoff, or integration failure.
 */
static int integrate_recombination(const late_model_t* model, real_t y, const real_t* a, size_t count, real_t rtol,
                                   thermo_point_t* out, recombination_species_t* species) {
  recombination_model_t m;
  saha_state_t initial;
  recombination_state_t state;
  real_t handoff, handoff_temperature, t;
  real_t step = RECOMBINATION_MAX_LOG_STEP, *xe, *tb;
  size_t attempts = 0;
  int rc = 1;

  if (!model) return 1;
  const late_cosmology_t* c = &model->c;
  m.expansion = *model;
  if (!out || !(y >= 0. && y <= BACKGROUND_MAX_HELIUM_Y) ||
      !(rtol >= RECOMBINATION_MIN_RTOL && rtol <= RECOMBINATION_MAX_RTOL) || late_axis_invalid(a, count) ||
      c->omega_b <= 0. || c->temperature / a[0] > RECOMBINATION_MAX_INITIAL_TEMPERATURE_K)
    return 1;

  init_atomic(&m, y);
  handoff_temperature =
      m.evolve_helium ? RECOMBINATION_HELIUM_HANDOFF_TEMPERATURE_K : RECOMBINATION_HANDOFF_TEMPERATURE_K;
  handoff = c->temperature / handoff_temperature;
  if (equilibrium(&m, y, handoff, &initial, &state.theta) || initial.h_i > RECOMBINATION_MAX_H_NEUTRAL ||
      (m.evolve_helium && initial.he_i > RECOMBINATION_MAX_HE_NEUTRAL) ||
      m.helium * initial.he_iii > RECOMBINATION_MAX_HEIII_CHARGE)
    return 1;
  state.proton = initial.h_ii;
  state.helium_ion = m.evolve_helium ? initial.he_ii + initial.he_iii : 0.;
  t = real_log(handoff);

  /* count is bounded by the late-background grid contract. */
  xe = calloc(2 * count, sizeof *xe);
  if (!xe) return 1;
  tb = xe + count;
  for (size_t i = 0; i < count; ++i) {
    recombination_species_t ions;
    real_t theta;

    if (a[i] <= handoff) {
      saha_state_t saha;
      if (equilibrium(&m, y, a[i], &saha, &theta)) goto out_free;
      xe[i] = saha.xe;
      ions = (recombination_species_t){
          saha.h_ii,
          y > 0. ? saha.he_ii : 0.,
          y > 0. ? saha.he_iii : 0.,
      };
    } else {
      if (evolve(&m, real_log(a[i]), rtol, &t, &step, &attempts, &state)) goto out_free;
      xe[i] = electron_fraction(&m, state);
      theta = state.theta;
      ions = (recombination_species_t){
          state.proton,
          state.helium_ion,
          0.,
      };
    }
    if (species) species[i] = ions;
    tb[i] = theta * (c->temperature / a[i]);
  }
  rc = camb_late_thermodynamics_model(model, y, a, xe, tb, count, NULL, out);
out_free:
  free(xe);
  return rc;
}

int camb_recombination_curved(const late_cosmology_t* c, real_t omk, real_t w0, real_t wa, real_t y, const real_t* a,
                              size_t count, real_t rtol, thermo_point_t* out, recombination_species_t* species) {
  late_model_t model;
  if (late_model_init_curved(c, sizeof *c, omk, w0, wa, &model)) return 1;
  return integrate_recombination(&model, y, a, count, rtol, out, species);
}

/* Evaluate recombination in a flat Lambda-CDM background with optional ionic populations.
 * At zero helium abundance both helium fractions are zero. Caller must discard out on failure.
 */
int recombination_with_species(const late_cosmology_t* c, real_t y, const real_t* a, size_t count, real_t rtol,
                               thermo_point_t* out, recombination_species_t* species) {
  return camb_recombination_curved(c, 0., -1., 0., y, a, count, rtol, out, species);
}

int recombination(const late_cosmology_t* c, real_t y, const real_t* a, size_t count, real_t rtol,
                  thermo_point_t* out) {
  return recombination_with_species(c, y, a, count, rtol, out, NULL);
}
