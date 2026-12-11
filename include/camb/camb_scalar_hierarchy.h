#ifndef CAMB_SCALAR_HIERARCHY_H
#define CAMB_SCALAR_HIERARCHY_H

#include <camb/camb_scalar.h>
#include <camb/camb_time_evolution.h>
#include <cmb/cmb_history.h>
#include <constants.h>
#include <helpers/real.h>

/* Internal packed scalar RK state. The photon hierarchy begins after
 * matter and the density/velocity pair reserved for dark energy. */
enum {
  SCALAR_ETA_K,
  SCALAR_CDM,
  SCALAR_BARYON,
  SCALAR_BARYON_VELOCITY,
  SCALAR_DARK_ENERGY,
  SCALAR_DARK_VELOCITY,
  SCALAR_PHOTON,
  SCALAR_MAX_T_ELL = CAMB_LARGE_SCALE_PHOTON_LMAX * CAMB_T_REION_FACTOR * CAMB_MAX_BOOST,
  SCALAR_MAX_E_ELL = CAMB_LARGE_SCALE_PHOTON_LMAX * CAMB_E_REION_FACTOR * CAMB_MAX_BOOST,
  SCALAR_MAX_MASSLESS = CAMB_TRANSFER_MASSLESS_LMAX * CAMB_MAX_BOOST + 1,
  SCALAR_MAX_MASSIVE = CAMB_TRANSFER_MASSIVE_LMAX * CAMB_MAX_BOOST + 1,
  SCALAR_MAX_STATE = SCALAR_PHOTON + (SCALAR_MAX_T_ELL + 1) + (SCALAR_MAX_E_ELL - 1) + SCALAR_MAX_MASSLESS +
      CAMB_MAX_NU_STATES * CAMB_NEUTRINO_MAX_BINS * SCALAR_MAX_MASSIVE,
};

/* Independently resolved momenta for a group of degenerate particles. */
typedef struct {
  real_t mass;
  size_t resolved, multipoles, offset;
  size_t late_multipoles, nonrelativistic_multipoles;
  real_t resolve_time[CAMB_NEUTRINO_MAX_BINS];
  real_t nonrelativistic_time, massive_fluid_time;
  int nonrelativistic, massive_fluid;
  camb_neutrino_closure_t closure;
} camb_scalar_group_t;

typedef struct {
  const cmb_history_t* history;
  real_t k, density_factor, ion_temperature_factor;
  camb_neutrino_node_t nodes[CAMB_NEUTRINO_MAX_BINS];
  int tight, dark_energy_ppf;
  size_t photons, polarization, massless_count, massless_offset, state_size;
  real_t fluid_time, photon_stop, massless_stop;
  real_t last_scattering; /* Visibility maximum for time-domain lensing. */
  int neutrino_fluid, no_photons, no_massless;

  /* All unresolved bins share one mass-independent correction hierarchy. */
  size_t bins, correction_offset, correction_count;
  camb_scalar_group_t group[CAMB_MAX_NU_STATES];
} camb_scalar_state_t;

typedef struct {
  real_t density, w;
} camb_scalar_thermal_t;

/** Collect a single output node using the active hierarchy and its derivatives.
 */
int camb_scalar_time_output(const camb_scalar_state_t* state, size_t index, real_t fraction,
                            const camb_scalar_background_t* b, const camb_scalar_sample_t* sample, const real_t* dy,
                            real_t stress, real_t flux_dot, camb_time_sample_t* out);

/* Called once per mode, before filling the initial moment arrays. */
int camb_scalar_hierarchy_setup(camb_scalar_state_t* state, const cmb_cosmology_t* cosmology, size_t photon_count);

/** Return the next conformal time at which a hierarchy changes. */
real_t camb_scalar_next_switch(const camb_scalar_state_t* state);

/** Apply transitions through eta, interpolating thermal quantities at the
 * given fraction of [index,index+1]. The packed state is updated in place. */
int camb_scalar_hierarchy_switch(camb_scalar_state_t* state, size_t index, real_t fraction, real_t eta, real_t* y);

/* Normalized density and pressure of a massive species relative to its
 * massless limit. Only needed during the late fluid evolution. */
void camb_scalar_massive_background(const camb_scalar_state_t* state, size_t index, real_t fraction,
                                    camb_scalar_thermal_t* thermal);

/* The first pass, before evaluating metric sources, uses dy=NULL.
 * Supply derivatives as well for the sampled shear time derivative. */
int camb_scalar_massive_stress(const camb_scalar_state_t* state, real_t a, real_t hubble,
                               const camb_scalar_thermal_t* thermal, const real_t* y, const real_t* dy,
                               camb_neutrino_stress_t* stress);
int camb_scalar_massive_rhs(const camb_scalar_state_t* state, const camb_neutrino_mode_t* mode,
                            const camb_scalar_metric_t* metric, real_t a, real_t hubble,
                            const camb_scalar_thermal_t* thermal, const real_t* y, real_t* dy);

#endif
