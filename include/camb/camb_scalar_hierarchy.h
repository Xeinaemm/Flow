#ifndef CAMB_SCALAR_HIERARCHY_H
#define CAMB_SCALAR_HIERARCHY_H

#include <camb/camb_scalar.h>
#include <cmb/cmb_history.h>
#include <constants.h>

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
  SCALAR_MAX_T_ELL = CAMB_LARGE_SCALE_PHOTON_LMAX * CAMB_T_REION_FACTOR *
      CAMB_MAX_BOOST,
  SCALAR_MAX_E_ELL = CAMB_LARGE_SCALE_PHOTON_LMAX * CAMB_E_REION_FACTOR *
      CAMB_MAX_BOOST,
  SCALAR_MAX_MASSLESS = CAMB_TRANSFER_MASSLESS_LMAX * CAMB_MAX_BOOST + 1,
  SCALAR_MAX_MASSIVE = CAMB_TRANSFER_MASSIVE_LMAX * CAMB_MAX_BOOST + 1,
  SCALAR_MAX_STATE = SCALAR_PHOTON + (SCALAR_MAX_T_ELL + 1) +
      (SCALAR_MAX_E_ELL - 1) + SCALAR_MAX_MASSLESS +
      CAMB_NEUTRINO_MAX_BINS * SCALAR_MAX_MASSIVE,
};

typedef struct {
  const cmb_history_t *history;
  double k, mass, density_factor, ion_temperature_factor, massive_per_photon;
  camb_neutrino_node_t nodes[CAMB_NEUTRINO_MAX_BINS];
  int tight, dark_energy_ppf;
  size_t photons, polarization, massless_count, massless_offset, state_size;
  double fluid_time, photon_stop, massless_stop;
  int neutrino_fluid, no_photons, no_massless;

  /* The first resolved momentum bins have separate hierarchies. Until
   * all bins are resolved, the remaining ones share a mass correction. */
  size_t bins, resolved, multipoles, massive_offset, correction_offset;
  size_t correction_count, late_multipoles, nonrelativistic_multipoles;
  double resolve_at[CAMB_NEUTRINO_MAX_BINS];
  double nonrelativistic_a, massive_fluid_a;
  int nonrelativistic, massive_fluid;
  camb_neutrino_closure_t closure;
} camb_scalar_state_t;

/* Called once per mode, before filling the initial moment arrays. */
int camb_scalar_hierarchy_setup(camb_scalar_state_t *state,
				const cmb_cosmology_t *cosmology);

/* Apply any transitions due at this node and transform the packed state. */
int camb_scalar_hierarchy_switch(camb_scalar_state_t *state, size_t index,
				 double *y);

/* Normalized density and pressure of a massive species relative to its
 * massless limit. Only needed during the late fluid evolution. */
void camb_scalar_massive_background(const camb_scalar_state_t *state,
				    const late_point_t *left, double fraction,
				    double *density, double *w);

/* The first pass, before evaluating metric sources, uses dy=NULL.
 * Supply derivatives as well for the sampled shear time derivative. */
int camb_scalar_massive_stress(const camb_scalar_state_t *state, double a,
			       double hubble, double density, double w,
			       const double *y, const double *dy,
			       camb_neutrino_stress_t *stress);
int camb_scalar_massive_rhs(const camb_scalar_state_t *state,
			    const camb_neutrino_mode_t *mode,
			    const camb_scalar_metric_t *metric, double a,
			    double hubble, double w, const double *y,
			    double *dy);

#endif
