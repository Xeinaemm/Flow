/* Scalar hierarchy size and momentum transitions from CAMB,
 * equations.f90. Copyright 2000-2025 Antony Lewis and Anthony Challinor. */
#include <camb/camb_integrator.h>
#include <camb/camb_scalar_hierarchy.h>
#include <camb/camb_windows.h>
#include <equations.h>
#include <helpers/real.h>
#include <string.h>

/** Slot offsets for a massive neutrino species in the late fluid closure. */
enum { fluid_density, fluid_pressure, fluid_flux, fluid_shear, fluid_count };

/** Compute state offsets and total packed state size for the current hierarchy.
 * @param e Scalar evolution state whose offsets and state_size are updated.
 */
static void layout(camb_scalar_state_t* e) {
  e->massless_offset = SCALAR_PHOTON + e->photons + e->polarization;
  e->line_offset = e->massless_offset + e->massless_count;
  e->state_size = e->line_offset + (e->lines ? 2 * e->line_lmax : 0);
  int unresolved = 0;
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    camb_scalar_group_t* group = &e->group[i];
    group->offset = e->state_size;
    e->state_size += group->massive_fluid ? fluid_count : group->resolved * group->multipoles;
    unresolved |= group->resolved < e->bins;
  }
  e->correction_offset = e->state_size;
  if (unresolved) e->state_size += e->correction_count;
}

/** Look up the conformal time of scale factor a, or REAL_MAX past the history.
 * @param history Shared background history.
 * @param a Target scale factor.
 * @return Conformal time in Mpc, or REAL_MAX if a exceeds the final node.
 */
static real_t transition_time(const cmb_history_t* history, real_t a) {
  return a > history->background[history->count - 1].a ? REAL_MAX : cmb_history_age_at(history, a);
}

/** Select an explicit low-order massive hierarchy or the full fitted neutrino tail.
 * @param limit Upper multipole of the parent neutrino hierarchy.
 * @param ell Requested terminal multipole of a momentum bin.
 * @param modes Active fitted modes, zero on curvature-sensitive scales.
 * @return Number of stored real variables including the monopole.
 */
static size_t massive_moments(real_t limit, real_t ell, unsigned modes) {
  if (modes && ell > CAMB_HIERARCHY_TAIL_FIRST) return (size_t)limit + 1;
  return (size_t)real_fmax(2., real_fmin(limit, ell)) + 1;
}

/** Configure momentum resolution, truncation orders, and transition times for one massive neutrino group.
 * @param e Scalar evolution state containing k, nodes, bins, and history.
 * @param group Massive neutrino group to configure.
 * @param q Radial wavenumber in Mpc^-1.
 * @param hierarchy Angular hierarchy accuracy boost factor.
 * @param evolution Evolution accuracy boost factor.
 * @param limit Maximum multipole order allowed for massive neutrinos.
 */
static void massive_setup(const camb_scalar_state_t* e, camb_scalar_group_t* group, real_t q, real_t hierarchy,
                          real_t evolution, real_t limit) {
  const cmb_history_t* history = e->history;
  real_t mass = group->mass;
  real_t radiation =
      history->summary.omega_gamma * (1. + history->massive_per_photon) + history->summary.omega_nu_massless;
  real_t early_adot = HUBBLE100_OVER_C_MPC_INV * real_sqrt(radiation);
  const real_t switch_mass = real_fmax(mass, CAMB_HIERARCHY_MASSIVE_MIN_RATIO);
  /* Once the resolved momenta reach the exponential tail, add all
   * remaining nodes together when the highest momentum becomes massive. */
  for (size_t j = 0; j < e->bins; ++j) {
    if (e->nodes[j].q * q <= mass * early_adot) ++group->resolved;
    size_t next = j && e->nodes[j - 1].q >= CAMB_HIERARCHY_MASSIVE_TAIL_Q ? e->bins - 1 : j;
    group->resolve_time[j] =
        transition_time(history, CAMB_HIERARCHY_MASSIVE_RESOLUTION_AM * e->nodes[next].q / (switch_mass * hierarchy));
  }
  if (e->bins - group->resolved <= CAMB_HIERARCHY_INITIAL_UNRESOLVED_LIMIT) group->resolved = e->bins;

  real_t physical_a = CAMB_HIERARCHY_NONRELATIVISTIC_AM / switch_mass;
  real_t switch_boost = evolution;
  if (mass > CAMB_HIERARCHY_HEAVY_TRANSFER_RATIO) {
    if (history->high_precision_transfer || !history->transfer_only) switch_boost *= CAMB_HIERARCHY_HEAVY_SWITCH_BOOST;
    if (q * transition_time(history, physical_a) < CAMB_HIERARCHY_HEAVY_TRANSFER_HORIZON)
      hierarchy *=
          history->high_precision_transfer ? CAMB_HIERARCHY_HEAVY_TRANSFER_BOOST : CAMB_HIERARCHY_HEAVY_CMB_BOOST;
  }
  group->nonrelativistic_time = transition_time(history, physical_a * switch_boost);
  real_t age = real_fmin(group->nonrelativistic_time, history->background[history->count - 1].eta);
  real_t resolved_ell = real_round(CAMB_HIERARCHY_MASSIVE_HORIZON_FRACTION * q * age * hierarchy);
  resolved_ell = real_fmax(CAMB_HIERARCHY_MINIMUM_LMAX, real_fmin(limit, resolved_ell));
  real_t accurate = history->accurate_massive_transfer ? CAMB_HIERARCHY_TRANSFER_MOMENT_FACTOR : 1.;
  real_t depth = CAMB_HIERARCHY_LATE_MASSIVE_LMAX * hierarchy;
  real_t slow_ell = real_fmin(resolved_ell, real_round(depth) * accurate);
  real_t fluid_ell = real_fmin(resolved_ell, real_floor(depth) * accurate);
  if (history->high_precision_transfer && mass > CAMB_HIERARCHY_VERY_HEAVY_MASS_RATIO) {
    resolved_ell *= CAMB_HIERARCHY_VERY_HEAVY_MULTIPLIER;
    slow_ell *= CAMB_HIERARCHY_VERY_HEAVY_MULTIPLIER;
    fluid_ell *= CAMB_HIERARCHY_VERY_HEAVY_MULTIPLIER;
  }
  group->multipoles = massive_moments(limit, resolved_ell, e->tails.neutrino);
  group->nonrelativistic_multipoles = massive_moments(limit, slow_ell, e->tails.neutrino);
  group->late_multipoles = massive_moments(limit, fluid_ell, e->tails.neutrino);

  /* A fluid is valid once both bounds in any pair are reached. Early
   * time output skips the relativistic approximation on the first row. */
  static const struct {
    real_t am, k_eta;
  } thresholds[] = {{REAL_C(.01), 200.}, {2., 90.}, {6., 30.}};
  group->massive_fluid_time = REAL_MAX;
  if (history->integrate_massive) return;
  real_t delay = CAMB_HIERARCHY_HEAVY_FLUID_DELAY * real_fmax(0., mass - CAMB_HIERARCHY_HEAVY_TRANSFER_RATIO);
  for (size_t j = e->early_output ? 1 : 0; j < sizeof thresholds / sizeof *thresholds; ++j) {
    real_t a = thresholds[j].am * evolution / switch_mass;
    if (a >= 1.) continue;
    real_t eta = real_fmax(transition_time(history, a), (thresholds[j].k_eta + delay) * evolution / e->k);
    group->massive_fluid_time = real_fmin(group->massive_fluid_time, eta);
  }
}

/** Determine whether diffusion erases this mode before photons decouple.
 * @param e Current mode and thermal history.
 * @param boost Time-switch accuracy boost.
 * @return Conformal time to truncate both radiation hierarchies, or REAL_MAX.
 */
static real_t damping_time(const camb_scalar_state_t* e, real_t boost) {
  const cmb_history_t* history = e->history;
  if (e->early_output || history->radiation == CAMB_RADIATION_FULL || e->gas_pressure) return REAL_MAX;
  real_t variance = CAMB_SCALAR_DAMPING_EXPONENT * boost / (e->k * e->k);
  real_t eta = real_fmax(cmb_photon_diffusion_time(history, variance), CAMB_SCALAR_DAMPING_PHASE * boost / e->k);
  cmb_ionization_t ion;
  if (eta < history->times.end && !cmb_ionization_at(history, eta, &ion) && ion.opacity > e->k) return eta;
  return REAL_MAX;
}

int camb_scalar_hierarchy_setup(camb_scalar_state_t* e, const cmb_cosmology_t* cosmology, size_t photon_count) {
  const cmb_history_t* history = e->history;
  real_t curvature = history->spatial_curvature;
  real_t q = real_sqrt(real_fmax(0., e->k * e->k + curvature));
  const real_t evolution = real_fmin(CAMB_MAX_BOOST, real_fmax(CAMB_MIN_BOOST, cosmology->accuracy));
  real_t boost = equation_camb_angular_boost(evolution, cosmology->hierarchy_boost);
  const real_t minimum = history->minimum_radiation_boost;
  if (!(boost >= CAMB_MIN_BOOST && boost <= CAMB_MAX_BOOST) || !(minimum >= 0. && minimum <= CAMB_MAX_BOOST)) return 1;
  const real_t photon_boost = real_fmax(boost, minimum);
  e->tails = camb_hierarchy_tails(q, curvature, boost, e->early_output);
  /* A caller requesting explicit photon moments above the octupole
   * must never see the real and imaginary parts of the fitted modes. */
  if (photon_count > CAMB_HIERARCHY_TAIL_FIRST) e->tails.temperature = e->tails.polarization = 0;
  real_t temperature = e->tails.temperature ? 3 + 2 * e->tails.temperature
                                            : real_round(CAMB_HIERARCHY_CURVED_TEMPERATURE * photon_boost);
  real_t polarization = e->tails.polarization ? 3 + 2 * e->tails.polarization
                                              : real_round(CAMB_HIERARCHY_CURVED_POLARIZATION * photon_boost);
  real_t massless = e->tails.neutrino ? 3 + 2 * e->tails.neutrino : real_round(CAMB_HIERARCHY_CURVED_NEUTRINO * boost);
  real_t massive = e->bins ? massless : 0.;
  for (unsigned i = 0; i < history->neutrino_count; ++i) e->group[i].mass = history->neutrinos[i].mass_ratio;

  if (e->lines) {
    if (curvature != 0. || !e->tails.temperature || temperature > SCALAR_MAX_LINE_ELL) return 1;
    e->line_lmax = (size_t)temperature;
    e->line_closure = polarization / (polarization - 2.);
  }
  if (photon_count) {
    temperature = real_fmax((real_t)(photon_count - 1), temperature);
    polarization = real_fmax((real_t)(photon_count - 1), polarization);
  }
  if (temperature > SCALAR_MAX_T_ELL || polarization > SCALAR_MAX_E_ELL) return 1;
  if (curvature > 0.) {
    /* Closed harmonics stop at ell = nu-1. */
    real_t last = real_round(q / real_sqrt(curvature)) - 1.;
    temperature = real_fmin(temperature, last);
    polarization = real_fmin(polarization, last);
    massive = real_fmin(massive, last);
    massless = real_fmin(massless, last);
  }
  e->photons = (size_t)temperature + 1;
  e->polarization = (size_t)polarization - 1;
  e->massless_count = (size_t)massless + 1;
  e->correction_count = (size_t)massive + 1;
  for (unsigned i = 0; i < history->neutrino_count; ++i) massive_setup(e, e->group + i, q, boost, evolution, massive);
  e->fluid_time = CAMB_HIERARCHY_FLUID_K_ETA * real_fmax(CAMB_HIERARCHY_NEUTRINO_BOOST_FLOOR, boost) / e->k;
  e->massive_rate_limit = CAMB_NEUTRINO_MAX_RATE * real_fmax(1., evolution);
  layout(e);
  if (e->state_size > (e->lines ? SCALAR_MAX_STATE : SCALAR_MAX_PRIMARY) || e->correction_count > e->massless_count)
    return 1;

  const real_t accuracy = real_fmax(1., evolution);
  const real_t damped = damping_time(e, accuracy);
  const real_t release = damped < REAL_MAX ? CAMB_SCALAR_DAMPED_RELEASE : CAMB_SCALAR_TIGHT_RELEASE;
  e->slip_limit = CAMB_SCALAR_SLIP_LIMIT / accuracy;
  e->drag_limit = CAMB_SCALAR_DRAG_HUBBLE_LIMIT * accuracy;
  e->tight_horizon = cmb_tight_release(history, 0.);
  e->tight_release = real_fmin(damped, cmb_tight_release(history, e->k * accuracy / release));
  e->photon_stop = e->massless_stop = REAL_MAX;
  if (history->radiation == CAMB_RADIATION_FULL) return 0;

  /* Streaming exits are set by AccuracyBoost, independently of lAccuracyBoost.
   */
  real_t photon_switch_boost = real_fmax(evolution, minimum);
  if (history->high_precision_transfer)
    photon_switch_boost = real_fmax(photon_switch_boost, CAMB_HIERARCHY_MATTER_BAND_RADIATION_BOOST);

  /* End of last scattering from integrated visibility, with the
   * optical depth of reionization removed. The neutrino hierarchy can
   * also be dropped once the background is well into matter domination. */
  real_t end = history->times.end;
  if (!(end > 0.)) {
    real_t target = history->reionization_excess_tau - real_log(CAMB_HIERARCHY_END_VISIBILITY_FRACTION);
    end = REAL_MAX;
    for (size_t i = 0; i < history->count; ++i)
      if (history->thermo[i].tau <= target) {
        end = history->background[i].eta;
        break;
      }
  }
  real_t a_dom = CAMB_HIERARCHY_MATTER_DOMINATION_RATIO * evolution *
                 (history->summary.omega_gamma + history->summary.omega_nu_massless) /
                 (cosmology->omega_b + cosmology->omega_c);
  real_t domination = transition_time(history, a_dom);
  e->massless_stop = real_fmax(CAMB_HIERARCHY_MASSLESS_STREAMING_K_ETA * evolution / e->k, real_fmin(end, domination));
  if (!e->lines && end < REAL_MAX &&
      (history->transfer_only || e->k >= CAMB_HIERARCHY_PHOTON_STREAMING_K * photon_switch_boost)) {
    e->photon_stop =
        real_fmax(CAMB_HIERARCHY_STREAMING_K_ETA * photon_switch_boost / e->k,
                  real_fmax(end * real_fmax(evolution, 1.), CAMB_HIERARCHY_PHOTON_DOMINATION_TIME * domination));
    e->photon_stop = real_fmax(e->photon_stop, e->gas_start);
  }
  e->photon_stop = real_fmin(e->photon_stop, damped);
  e->massless_stop = real_fmin(e->massless_stop, damped);
  return 0;
}

/** Store the four massive-neutrino fluid variables into a packed slice.
 * @param y Destination slice with at least fluid_count entries.
 * @param f Fluid density, pressure, flux, and shear perturbations.
 */
static void write_fluid(real_t* y, camb_neutrino_fluid_t f) {
  y[fluid_density] = f.density;
  y[fluid_pressure] = f.pressure;
  y[fluid_flux] = f.flux;
  y[fluid_shear] = f.shear;
}

/** Extract monopole through quadrupole and optional quadrupole derivative from a row.
 * @param y Packed state vector.
 * @param dy Optional derivative vector, or NULL to set shear_dot to zero.
 * @param index Offset of the ell=0 moment in y.
 * @return Multipole bundle with ell=0, 1, 2 and optional ell=2 derivative.
 */
static camb_neutrino_multipoles_t moments(const real_t* y, const real_t* dy, size_t index) {
  return (camb_neutrino_multipoles_t){y[index], y[index + 1], y[index + 2], dy ? dy[index + 2] : 0.};
}

/** Compute stress-energy moments for one massive neutrino group.
 * @param e Scalar evolution state.
 * @param group Massive neutrino group descriptor.
 * @param a Scale factor.
 * @param hubble Conformal Hubble parameter in Mpc^-1.
 * @param density Normalized group density relative to the massless limit.
 * @param w Group equation-of-state ratio p/rho.
 * @param y Packed state vector.
 * @param dy Optional derivative vector for shear_dot, or NULL.
 * @param stress Output stress-energy moments for this group.
 * @return Zero on success, one on failure.
 */
static int group_stress(const camb_scalar_state_t* e, const camb_scalar_group_t* group, real_t a, real_t hubble,
                        real_t density, real_t w, const real_t* y, const real_t* dy, camb_neutrino_stress_t* stress) {
  if (group->massive_fluid) {
    const real_t* state = y + group->offset;
    /* Fluid variables are normalized to the evolving massive density.
     * Return the common relativistic normalization used for all sources. */
    *stress = (camb_neutrino_stress_t){
        .density = density * state[fluid_density],
        .pressure = density * state[fluid_pressure],
        .flux = density * state[fluid_flux],
        .shear = density * state[fluid_shear],
    };
    if (dy) stress->shear_dot = density * dy[group->offset + fluid_shear] + hubble * (1. - 3. * w) * stress->shear;
    return 0;
  }
  camb_neutrino_multipoles_t bins[CAMB_NEUTRINO_MAX_BINS], massless = {0}, correction = {0};
  for (size_t j = 0; j < group->resolved; ++j) bins[j] = moments(y, dy, group->offset + j * group->multipoles);
  if (group->resolved < e->bins) {
    massless = moments(y, dy, e->massless_offset);
    correction = moments(y, dy, e->correction_offset);
  }
  return camb_neutrino_stress(e->nodes, e->bins, bins, group->resolved, &massless, &correction, group->mass, a, hubble,
                              stress);
}

/** Transition one massive neutrino group into the integrated fluid closure.
 * @param e Scalar evolution state updated with the new group layout.
 * @param i Massive neutrino group index.
 * @param index Left history cell index.
 * @param fraction Conformal-time fraction in [index, index+1].
 * @param y Packed state vector updated in place.
 * @return Zero on success, one if the integrated stress or new layout is invalid.
 */
static int start_fluid(camb_scalar_state_t* e, unsigned i, size_t index, real_t fraction, real_t* y) {
  camb_scalar_group_t* group = e->group + i;
  const cmb_massive_state_t* state = e->history->neutrinos + i;
  real_t a = camb_expansion_at(e->history->background + index, fraction).a;
  real_t density, pressure;
  camb_neutrino_density_pressure(a * state->mass_ratio, &density, &pressure);
  camb_neutrino_stress_t stress;
  camb_neutrino_fluid_t f;
  if (group_stress(e, group, a, 0., density, 0., y, NULL, &stress) || camb_neutrino_fluid_start(&stress, density, &f))
    return 1;

  /* The first transition can occur before every momentum is resolved.
   * Move later species together and drop the correction only once the
   * last unresolved group no longer needs it. */
  size_t end = group->offset + group->resolved * group->multipoles;
  group->resolved = e->bins;
  group->nonrelativistic = 1;
  group->massive_fluid = 1;
  layout(e);
  if (e->state_size > (e->lines ? SCALAR_MAX_STATE : SCALAR_MAX_PRIMARY)) return 1;
  size_t next = group->offset + fluid_count;
  memmove(y + next, y + end, (e->state_size - next) * sizeof *y);
  write_fluid(y + group->offset, f);
  return 0;
}

/** Repack the state vector from the previous hierarchy layout to the new one.
 * Transitions can both add and remove moments. Use the old layout as
 * the source for every copy so a new bin can never overwrite its seed.
 * @param old Previous hierarchy state layout.
 * @param e New hierarchy state layout.
 * @param y Packed state vector rewritten in place.
 */
static void repack(const camb_scalar_state_t* old, const camb_scalar_state_t* e, real_t* y) {
  real_t previous[SCALAR_MAX_STATE];
  memcpy(previous, y, old->state_size * sizeof *y);
  memcpy(y + e->massless_offset, previous + old->massless_offset, e->massless_count * sizeof *y);
  if (e->lines) memcpy(y + e->line_offset, previous + old->line_offset, (2 * e->line_lmax) * sizeof *y);
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    const camb_scalar_group_t *group = e->group + i, *before = old->group + i;
    if (group->massive_fluid) {
      memcpy(y + group->offset, previous + before->offset, fluid_count * sizeof *y);
      continue;
    }
    for (size_t j = 0; j < group->resolved; ++j) {
      real_t* bin = y + group->offset + j * group->multipoles;
      /* When a species leaves the fit, reconstruct F4 from the sum of
       * real modes. Relativistic bins receive the same operation on their
       * shared correction before normalization by m²/(2q²). */
      int resolved = j < before->resolved;
      size_t source_count = resolved ? before->multipoles : old->massless_count;
      const real_t* seed = previous + (resolved ? before->offset + j * before->multipoles : old->massless_offset);
      const real_t* correction = previous + old->correction_offset;
      real_t ratio = group->mass / e->nodes[j].q, scale = .5 * ratio * ratio;
      size_t count = source_count < group->multipoles ? source_count : group->multipoles;
      int old_fit = old->tails.neutrino && source_count > CAMB_HIERARCHY_TAIL_FIRST + 1;
      int new_fit = e->tails.neutrino && group->multipoles > CAMB_HIERARCHY_TAIL_FIRST + 1;
      if (old_fit != new_fit && count > CAMB_HIERARCHY_TAIL_FIRST) count = CAMB_HIERARCHY_TAIL_FIRST;
      memcpy(bin, seed, count * sizeof *bin);
      memset(bin + count, 0, (group->multipoles - count) * sizeof *bin);
      if (!resolved)
        for (size_t ell = 0; ell < count; ++ell) bin[ell] += scale * correction[ell];
      if (old_fit && !new_fit && group->multipoles > CAMB_HIERARCHY_TAIL_FIRST) {
        for (size_t ell = CAMB_HIERARCHY_TAIL_FIRST; ell < source_count; ell += 2)
          bin[CAMB_HIERARCHY_TAIL_FIRST] += seed[ell] + (resolved ? 0. : scale * correction[ell]);
      }
    }
  }
  if (e->correction_offset < e->state_size)
    memcpy(y + e->correction_offset, previous + old->correction_offset, e->correction_count * sizeof *y);
}

real_t camb_scalar_next_switch(const camb_scalar_state_t* e) {
  real_t next = REAL_MAX;
  if (!e->no_massless) {
    next = e->massless_stop;
    if (!e->neutrino_fluid) next = real_fmin(next, e->fluid_time);
  }
  if (e->gas_start > 0.) next = real_fmin(next, e->gas_start);
  if (e->electron_start > 0.) next = real_fmin(next, e->electron_start);
  if (!e->tight && !e->no_photons) next = real_fmin(next, e->photon_stop);
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    const camb_scalar_group_t* group = e->group + i;
    if (group->massive_fluid) continue;
    if (group->resolved < e->bins)
      next = real_fmin(next, group->resolve_time[group->resolved]);
    else if (!group->nonrelativistic)
      next = real_fmin(next, group->nonrelativistic_time);
    next = real_fmin(next, group->massive_fluid_time);
  }
  return next;
}

int camb_scalar_hierarchy_switch(camb_scalar_state_t* e, size_t index, real_t fraction, real_t eta, real_t* y) {
  if (e->electron_start > 0. && eta >= e->electron_start) {
    real_t a = camb_expansion_at(e->history->background + index, fraction).a;
    real_t xe, temperature;
    if (camb_recfast_gas_at(e->history->recfast_opacity, a, &xe, &temperature)) return 1;
    y[SCALAR_FREE_ELECTRONS] = equation_saha_perturbation(xe, e->history->cmb_today_k / a, y[SCALAR_BARYON],
                                                          y[SCALAR_PHOTON] / BLACKBODY_TEMPERATURE_EXPONENT);
    e->electrons_active = 1;
    e->electron_start = 0.;
  }
  if (e->gas_start > 0. && eta >= e->gas_start) {
    y[SCALAR_GAS_TEMPERATURE] = y[SCALAR_PHOTON] / BLACKBODY_TEMPERATURE_EXPONENT;
    if (e->evolve_spin) y[SCALAR_SPIN_TEMPERATURE] = y[SCALAR_GAS_TEMPERATURE];
    e->gas_active = 1;
    e->gas_start = 0.;
  }
  int fluid = !e->neutrino_fluid && !e->no_massless && eta >= e->fluid_time;
  int photons = !e->no_photons && !e->tight && eta >= e->photon_stop;
  int massless = !e->no_massless && eta >= e->massless_stop;
  int change = fluid || photons || massless;
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    const camb_scalar_group_t* group = e->group + i;
    if (group->massive_fluid) continue;
    change |= (group->resolved == e->bins && !group->nonrelativistic && eta >= group->nonrelativistic_time) ||
              (group->resolved < e->bins && eta >= group->resolve_time[group->resolved]);
  }
  if (change) {
    camb_scalar_state_t old = *e;
    if (fluid) e->neutrino_fluid = 1;
    for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
      camb_scalar_group_t* group = e->group + i;
      if (group->massive_fluid) continue;
      int slow = group->resolved == e->bins && !group->nonrelativistic && eta >= group->nonrelativistic_time;
      if (fluid || massless || slow) group->resolved = e->bins;
      while (group->resolved < e->bins && eta >= group->resolve_time[group->resolved]) ++group->resolved;
      if (fluid) group->multipoles = group->late_multipoles;
      if (slow) {
        group->nonrelativistic = 1;
        if (!e->neutrino_fluid) group->multipoles = group->nonrelativistic_multipoles;
      }
    }
    if (fluid || massless) e->massless_count = CAMB_RADIATION_LOW_MOMENTS;
    if (massless) e->no_massless = 1;
    if (photons) {
      e->no_photons = 1;
      e->photons = CAMB_RADIATION_LOW_MOMENTS;
      e->polarization = 1;
    }
    layout(e);
    if (e->state_size > (e->lines ? SCALAR_MAX_STATE : SCALAR_MAX_PRIMARY)) return 1;
    repack(&old, e, y);
  }
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    camb_scalar_group_t* group = e->group + i;
    if (!group->massive_fluid && eta >= group->massive_fluid_time && start_fluid(e, i, index, fraction, y)) return 1;
  }
  return 0;
}

int camb_scalar_massive_stress(const camb_scalar_state_t* e, real_t a, real_t hubble,
                               const cmb_massive_thermal_t* thermal, const real_t* y, const real_t* dy,
                               camb_neutrino_stress_t* stress) {
  camb_neutrino_stress_t total = {0};
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    camb_neutrino_stress_t part;
    if (group_stress(e, e->group + i, a, hubble, thermal[i].density, thermal[i].pressure / thermal[i].density, y, dy,
                     &part))
      return 1;
    real_t weight = e->history->neutrinos[i].weight;
    total.density += weight * part.density;
    total.flux += weight * part.flux;
    total.pressure += weight * part.pressure;
    total.shear += weight * part.shear;
    total.shear_dot += weight * part.shear_dot;
  }
  *stress = total;
  return 0;
}

/** Compute RHS derivatives for one massive neutrino group in fluid or Boltzmann mode.
 * @param e Scalar evolution state.
 * @param group Massive neutrino group descriptor.
 * @param mode Wave mode parameters.
 * @param metric Metric expansion and shear variables.
 * @param a Scale factor.
 * @param hubble Conformal Hubble parameter in Mpc^-1.
 * @param omega_m Instantaneous matter fraction for the static response.
 * @param w Group equation-of-state ratio p/rho.
 * @param y Packed state vector.
 * @param dy Output derivative vector.
 * @return Zero on success, one on failure.
 */
static int group_rhs(const camb_scalar_state_t* e, const camb_scalar_group_t* group, const camb_hierarchy_mode_t* mode,
                     const camb_scalar_metric_t* metric, real_t a, real_t hubble, real_t omega_m, real_t w,
                     const real_t* y, real_t* dy) {
  if (group->massive_fluid) {
    const real_t* state = y + group->offset;
    camb_neutrino_fluid_t f = {state[fluid_density], state[fluid_pressure], state[fluid_flux], state[fluid_shear]},
                          derivative;
    camb_neutrino_fluid_stage_t stage = {.am = a * group->mass,
                                         .w = w,
                                         .hubble = hubble,
                                         .z = metric->expansion,
                                         .shear = metric->shear,
                                         .eta_k = y[SCALAR_ETA_K],
                                         .omega_m = omega_m,
                                         .rate_limit = e->no_photons ? e->massive_rate_limit : 0.};
    if (camb_neutrino_fluid_rhs(mode, &f, &stage, &derivative)) return 1;
    write_fluid(dy + group->offset, derivative);
    return 0;
  }
  for (size_t j = 0; j < group->resolved; ++j) {
    size_t index = group->offset + j * group->multipoles;
    real_t speed = equation_neutrino_speed(a, group->mass, e->nodes[j].q);
    if (camb_neutrino_rhs(mode, speed, metric->expansion, metric->shear, y + index, group->multipoles, dy + index))
      return 1;
  }
  return 0;
}

int camb_scalar_massive_rhs(const camb_scalar_state_t* e, const camb_hierarchy_mode_t* mode,
                            const camb_scalar_metric_t* metric, real_t a, real_t hubble, real_t omega_m,
                            const cmb_massive_thermal_t* thermal, const real_t* y, real_t* dy) {
  for (unsigned i = 0; i < e->history->neutrino_count; ++i)
    if (group_rhs(e, e->group + i, mode, metric, a, hubble, omega_m, thermal[i].pressure / thermal[i].density, y, dy))
      return 1;
  if (e->correction_offset < e->state_size)
    return camb_neutrino_correction_rhs(mode, a, y + e->massless_offset, y + e->correction_offset, e->correction_count,
                                        dy + e->correction_offset);
  return 0;
}
