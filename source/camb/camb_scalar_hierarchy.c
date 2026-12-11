/* Scalar hierarchy size and momentum transitions from CAMB 1.6.6,
 * equations.f90. Copyright 2000-2025 Antony Lewis and Anthony Challinor. */
#include <camb/camb_integrator.h>
#include <camb/camb_scalar_hierarchy.h>
#include <equations.h>
#include <helpers/real.h>
#include <string.h>

enum { fluid_density, fluid_pressure, fluid_flux, fluid_shear, fluid_count };

static void layout(camb_scalar_state_t* e) {
  e->massless_offset = SCALAR_PHOTON + e->photons + e->polarization;
  e->state_size = e->massless_offset + e->massless_count;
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

static real_t transition_time(const cmb_history_t* history, real_t a) {
  return a > history->background[history->count - 1].a ? REAL_MAX : cmb_history_age_at(history, a);
}

static void massive_setup(const camb_scalar_state_t* e, camb_scalar_group_t* group, real_t q, real_t hierarchy,
                          real_t evolution, real_t limit) {
  const camb_hierarchy_t* policy = &data.camb_hierarchy;
  const cmb_history_t* history = e->history;
  real_t mass = group->mass;
  real_t radiation =
      history->summary.omega_gamma * (1. + history->massive_per_photon) + history->summary.omega_nu_massless;
  real_t early_adot = equation_hubble100_over_c() * real_sqrt(radiation);
  /* Resolve bins already becoming nonrelativistic near horizon entry.
   * For just one or two unresolved bins CAMB starts all of them. */
  for (size_t j = 0; j < e->bins; ++j) {
    if (e->nodes[j].q * q <= mass * early_adot) ++group->resolved;
    group->resolve_time[j] =
        transition_time(history, policy->massive_resolution_am * e->nodes[j].q / (mass * hierarchy));
  }
  if (e->bins - group->resolved <= policy->initial_unresolved_limit) group->resolved = e->bins;

  real_t nonrelativistic_a = policy->nonrelativistic_am * evolution / mass;
  group->nonrelativistic_time = transition_time(history, nonrelativistic_a);
  real_t resolved_ell =
      real_round(policy->massive_horizon_fraction * q * cmb_history_age_at(history, nonrelativistic_a) * hierarchy);
  resolved_ell = real_fmax(policy->minimum_lmax, resolved_ell);
  real_t slow_ell = real_fmin(resolved_ell, real_round(policy->late_massive_lmax * hierarchy));
  real_t fluid_ell = real_floor(policy->late_massive_lmax * hierarchy);
  if (history->accurate_massive_transfer) fluid_ell *= policy->transfer_moment_factor;
  if (history->high_precision_transfer && mass > policy->very_heavy_mass_ratio) {
    resolved_ell *= policy->very_heavy_multiplier;
    slow_ell *= policy->very_heavy_multiplier;
    fluid_ell *= policy->very_heavy_multiplier;
  }
  group->multipoles = (size_t)real_fmin(limit, resolved_ell) + 1;
  group->nonrelativistic_multipoles = (size_t)real_fmin(limit, slow_ell) + 1;
  group->late_multipoles = (size_t)real_fmin(limit, fluid_ell) + 1;

  real_t min_a = policy->massive_fluid_min_am * evolution / mass;
  real_t scale_a = policy->massive_fluid_k_scale * e->k * evolution * hierarchy / mass;
  group->massive_fluid_time = history->integrate_massive || scale_a >= policy->massive_fluid_max_a
                                  ? REAL_MAX
                                  : transition_time(history, real_fmax(min_a, scale_a));
}

/* CAMB GaugeInterface_EvolveScal hierarchy selection for accurate
 * polarization, reionization and matter transfers. Keep enough photon
 * moments for callers requesting the full Flow photon sample. */
int camb_scalar_hierarchy_setup(camb_scalar_state_t* e, const cmb_cosmology_t* cosmology, size_t photon_count) {
  const cmb_history_t* history = e->history;
  real_t curvature = history->spatial_curvature;
  real_t q = real_sqrt(real_fmax(0., e->k * e->k + curvature));
  const camb_hierarchy_t* policy = &data.camb_hierarchy;
  const real_t evolution = real_fmin(CAMB_MAX_BOOST, real_fmax(CAMB_MIN_BOOST, cosmology->accuracy));
  real_t boost = equation_camb_angular_boost(evolution, cosmology->hierarchy_boost);
  const real_t minimum = history->minimum_radiation_boost;
  if (!(boost >= CAMB_MIN_BOOST && boost <= CAMB_MAX_BOOST) || !(minimum >= 0. && minimum <= CAMB_MAX_BOOST)) return 1;
  const real_t photon_boost = real_fmax(boost, minimum);
  const int coarse = cosmology->fast_polarization;
  const real_t coarse_temperature = 8., coarse_polarization = 4.;
  real_t temperature = real_round((coarse ? coarse_temperature : policy->photon_lmax) * photon_boost);
  real_t polarization = coarse ? real_round(coarse_polarization * photon_boost) : temperature;
  int heavy = 0;
  for (unsigned i = 0; i < history->neutrino_count; ++i) {
    e->group[i].mass = history->neutrinos[i].mass_ratio;
    heavy |= e->group[i].mass > policy->heavy_mass_ratio;
  }
  real_t massive_limit = heavy ? policy->heavy_massive_lmax : policy->massive_lmax;
  if (history->high_precision_transfer) massive_limit = CAMB_TRANSFER_MASSIVE_LMAX;
  real_t massive = e->bins ? real_round(massive_limit * boost) : 0.;
  real_t massless = real_round((heavy ? policy->heavy_massless_lmax : policy->neutrino_lmax) * boost);
  if (q < policy->large_scale_q) {
    /* CAMB increases the low-q T and neutrino orders by sqrt(4) and
     * the polarization order by 4 when accurate polarization is requested. */
    const real_t temperature_factor = 2., polarization_factor = 4.;
    real_t intensity = policy->photon_q_scale * q;
    real_t neutrino = policy->neutrino_q_scale * q;
    real_t electric = intensity;
    if (coarse) {
      intensity /= temperature_factor;
      neutrino /= temperature_factor;
      electric /= polarization_factor;
    }
    real_t photon_base = real_fmin(CAMB_LARGE_SCALE_PHOTON_LMAX, real_round(intensity));
    real_t electric_base = real_fmin(CAMB_LARGE_SCALE_PHOTON_LMAX, real_round(electric));
    real_t neutrino_base = real_fmin(policy->large_scale_neutrino_lmax, real_round(neutrino));
    temperature = real_fmax(policy->minimum_lmax, real_round(photon_base * photon_boost));
    polarization = real_fmax(policy->minimum_lmax, real_round(electric_base * photon_boost));
    if (!cosmology->fast_reionization) {
      temperature *= CAMB_T_REION_FACTOR;
      polarization *= CAMB_E_REION_FACTOR;
    }
    massless = real_fmax(massive, real_fmax(policy->minimum_lmax, real_round(neutrino_base * boost)));
  }
  if (history->transfer_only) {
    temperature = real_fmin(temperature, real_round(policy->transfer_photon_lmax * photon_boost));
    polarization = real_fmin(polarization, real_round(policy->transfer_polarization_lmax * photon_boost));
  }
  if (history->high_precision_transfer) {
    massless = real_round(CAMB_TRANSFER_MASSLESS_LMAX * boost);
    if (q > policy->transfer_acoustic_q_min && q < policy->transfer_acoustic_q_max)
      temperature = real_fmax(temperature, policy->transfer_acoustic_lmax);
  }
  /* Extra photon multipoles are required only by callers storing the
   * hierarchy (e.g. 21 cm reionization), not by the primary CMB sources. */
  if (photon_count) {
    temperature = real_fmax((real_t)(photon_count - 1), temperature);
    polarization = real_fmax((real_t)(photon_count - 1), polarization);
  }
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
  e->fluid_time = real_fmax(policy->fluid_k_eta, massless - policy->fluid_ell_margin) / e->k;
  layout(e);
  if (e->state_size > SCALAR_MAX_STATE || e->correction_count > e->massless_count) return 1;

  e->photon_stop = e->massless_stop = REAL_MAX;
  if (history->radiation == CAMB_RADIATION_FULL) return 0;

  /* Streaming exits are set by AccuracyBoost, independently of lAccuracyBoost.
   */
  const real_t streaming_boost = real_fmax(evolution, minimum);

  /* End of last scattering from integrated visibility, with the
   * optical depth of reionization removed. The neutrino hierarchy can
   * also be dropped once the background is well into matter domination. */
  real_t end = history->times.end;
  if (!(end > 0.)) {
    real_t target = history->reionization_excess_tau - real_log(policy->end_visibility_fraction);
    end = REAL_MAX;
    for (size_t i = 0; i < history->count; ++i)
      if (history->thermo[i].tau <= target) {
        end = history->background[i].eta;
        break;
      }
  }
  real_t a_dom = policy->matter_domination_ratio * streaming_boost *
                 (history->summary.omega_gamma + history->summary.omega_nu_massless) /
                 (cosmology->omega_b + cosmology->omega_c);
  real_t domination = transition_time(history, a_dom);
  e->massless_stop = real_fmax(policy->streaming_k_eta * streaming_boost / e->k, real_fmin(end, domination));
  if (end < REAL_MAX &&
      (history->radiation == CAMB_RADIATION_TRANSFER || e->k > policy->photon_streaming_k * streaming_boost))
    e->photon_stop = real_fmax(policy->streaming_k_eta / e->k, end) * streaming_boost;
  return 0;
}

void camb_scalar_massive_background(const camb_scalar_state_t* e, size_t index, real_t fraction,
                                    camb_scalar_thermal_t* thermal) {
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    if (!e->group[i].massive_fluid) continue;
    const cmb_massive_thermal_t* left = e->history->neutrinos[i].thermal + index;
    real_t density = left->density + fraction * (left[1].density - left->density);
    real_t pressure = left->pressure + fraction * (left[1].pressure - left->pressure);
    thermal[i].density = density;
    thermal[i].w = pressure / density;
  }
}

static void write_fluid(real_t* y, camb_neutrino_fluid_t f) {
  y[fluid_density] = f.density;
  y[fluid_pressure] = f.pressure;
  y[fluid_flux] = f.flux;
  y[fluid_shear] = f.shear;
}

static int start_fluid(camb_scalar_state_t* e, unsigned i, size_t index, real_t fraction, real_t* y) {
  camb_scalar_group_t* group = e->group + i;
  const cmb_massive_state_t* state = e->history->neutrinos + i;
  real_t a = camb_expansion_at(e->history->background + index, fraction).a;
  real_t density = equation_linear(state->thermal[index].density, state->thermal[index + 1].density, fraction);
  camb_neutrino_fluid_t f;
  if (group->resolved != e->bins || camb_neutrino_fluid_start(e->nodes, e->bins, y + group->offset, group->multipoles,
                                                              group->mass, a, density, &f, &group->closure))
    return 1;
  /* Shrink only this group. Keep later groups and the shared correction. */
  size_t end = group->offset + e->bins * group->multipoles;
  memmove(y + group->offset + fluid_count, y + end, (e->state_size - end) * sizeof *y);
  group->massive_fluid = 1;
  layout(e);
  write_fluid(y + group->offset, f);
  return 0;
}

/* Transitions can both add and remove moments. Use the old layout as
 * the source for every copy so a new bin can never overwrite its seed. */
static void repack(const camb_scalar_state_t* old, const camb_scalar_state_t* e, real_t* y) {
  real_t previous[SCALAR_MAX_STATE];
  memcpy(previous, y, old->state_size * sizeof *y);
  memcpy(y + e->massless_offset, previous + old->massless_offset, e->massless_count * sizeof *y);
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    const camb_scalar_group_t *group = e->group + i, *before = old->group + i;
    if (group->massive_fluid) {
      memcpy(y + group->offset, previous + before->offset, fluid_count * sizeof *y);
      continue;
    }
    for (size_t j = 0; j < group->resolved; ++j) {
      real_t* bin = y + group->offset + j * group->multipoles;
      if (j < before->resolved) {
        size_t count = before->multipoles < group->multipoles ? before->multipoles : group->multipoles;
        memcpy(bin, previous + before->offset + j * before->multipoles, count * sizeof *y);
        memset(bin + count, 0, (group->multipoles - count) * sizeof *y);
      } else {
        real_t ratio = group->mass / e->nodes[j].q;
        real_t correction = .5 * ratio * ratio;
        for (size_t ell = 0; ell < group->multipoles; ++ell)
          bin[ell] = previous[old->massless_offset + ell] + correction * previous[old->correction_offset + ell];
      }
    }
  }
  if (e->correction_offset < e->state_size)
    memcpy(y + e->correction_offset, previous + old->correction_offset, e->correction_count * sizeof *y);
}

/** Boundaries at which the state layout or the radiation closure changes.
 * All triggers are conformal times, including those defined by a*m/q. */
real_t camb_scalar_next_switch(const camb_scalar_state_t* e) {
  real_t next = REAL_MAX;
  if (!e->no_massless) {
    next = e->massless_stop;
    if (!e->neutrino_fluid) next = real_fmin(next, e->fluid_time);
  }
  if (!e->tight && !e->no_photons) next = real_fmin(next, e->photon_stop);
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    const camb_scalar_group_t* group = e->group + i;
    if (group->resolved < e->bins) next = real_fmin(next, group->resolve_time[group->resolved]);
    if (!group->nonrelativistic) next = real_fmin(next, group->nonrelativistic_time);
    if (!group->massive_fluid) next = real_fmin(next, group->massive_fluid_time);
  }
  return next;
}

int camb_scalar_hierarchy_switch(camb_scalar_state_t* e, size_t index, real_t fraction, real_t eta, real_t* y) {
  int fluid = !e->neutrino_fluid && !e->no_massless && eta >= e->fluid_time;
  int photons = !e->no_photons && !e->tight && eta >= e->photon_stop;
  int massless = !e->no_massless && eta >= e->massless_stop;
  int change = fluid || photons || massless;
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    const camb_scalar_group_t* group = e->group + i;
    change |= (!group->nonrelativistic && eta >= group->nonrelativistic_time) ||
              (group->resolved < e->bins && eta >= group->resolve_time[group->resolved]);
  }
  if (change) {
    camb_scalar_state_t old = *e;
    if (fluid) e->neutrino_fluid = 1;
    for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
      camb_scalar_group_t* group = e->group + i;
      int slow = !group->nonrelativistic && eta >= group->nonrelativistic_time;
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
    if (e->state_size > SCALAR_MAX_STATE) return 1;
    repack(&old, e, y);
  }
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    camb_scalar_group_t* group = e->group + i;
    if (!group->massive_fluid && eta >= group->massive_fluid_time && start_fluid(e, i, index, fraction, y)) return 1;
  }
  return 0;
}

static camb_neutrino_multipoles_t moments(const real_t* y, const real_t* dy, size_t index) {
  return (camb_neutrino_multipoles_t){y[index], y[index + 1], y[index + 2], dy ? dy[index + 2] : 0.};
}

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

int camb_scalar_massive_stress(const camb_scalar_state_t* e, real_t a, real_t hubble,
                               const camb_scalar_thermal_t* thermal, const real_t* y, const real_t* dy,
                               camb_neutrino_stress_t* stress) {
  camb_neutrino_stress_t total = {0};
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    camb_neutrino_stress_t part;
    if (group_stress(e, e->group + i, a, hubble, thermal[i].density, thermal[i].w, y, dy, &part)) return 1;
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

static int group_rhs(const camb_scalar_state_t* e, const camb_scalar_group_t* group, const camb_neutrino_mode_t* mode,
                     const camb_scalar_metric_t* metric, real_t a, real_t hubble, real_t w, const real_t* y,
                     real_t* dy) {
  if (group->massive_fluid) {
    const real_t* state = y + group->offset;
    camb_neutrino_fluid_t f = {state[fluid_density], state[fluid_pressure], state[fluid_flux], state[fluid_shear]},
                          derivative;
    if (camb_neutrino_fluid_rhs(mode, &f, &group->closure, a, w, hubble, metric->expansion, metric->shear, &derivative))
      return 1;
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

int camb_scalar_massive_rhs(const camb_scalar_state_t* e, const camb_neutrino_mode_t* mode,
                            const camb_scalar_metric_t* metric, real_t a, real_t hubble,
                            const camb_scalar_thermal_t* thermal, const real_t* y, real_t* dy) {
  for (unsigned i = 0; i < e->history->neutrino_count; ++i)
    if (group_rhs(e, e->group + i, mode, metric, a, hubble, thermal[i].w, y, dy)) return 1;
  if (e->correction_offset < e->state_size)
    return camb_neutrino_correction_rhs(mode, a, y + e->massless_offset, y + e->correction_offset, e->correction_count,
                                        dy + e->correction_offset);
  return 0;
}
