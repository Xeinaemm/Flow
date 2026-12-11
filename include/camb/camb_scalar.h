#ifndef CAMB_SCALAR_H
#define CAMB_SCALAR_H

#include <camb/camb_neutrino.h>

typedef struct {
  double conformal_hubble;
  double cdm_density, baryon_density, photon_density, massless_density;
  double baryon_sound_speed2;
  double opacity, opacity_dot;
  double total_pressure;
} camb_scalar_background_t;

typedef struct {
  double eta_k, cdm_contrast, baryon_contrast, baryon_velocity;
} camb_scalar_matter_t;

typedef struct {
  double density, flux; /* Additional Einstein sources, in Mpc^-2. */
} camb_scalar_stress_t;

typedef struct {
  double expansion, shear, photon_quadrupole, photon_quadrupole_dot;
} camb_scalar_metric_t;

/* All background densities and total_pressure include 8 pi G a^2.
 * Photon and neutrino rows begin at ell=0. Polarization begins at ell=2.
 * In tight coupling (1 for first order, 2 for second order), only photon
 * ell=0,1 are evolved and polarization can be omitted. Inputs and output rows
 * must not overlap.
 */
int camb_scalar_rhs(const camb_neutrino_mode_t *mode,
		    const camb_scalar_background_t *background,
		    const camb_scalar_matter_t *matter,
		    const camb_scalar_stress_t *additional,
		    const double *photon, size_t photon_count,
		    const double *polarization, size_t polarization_count,
		    const double *massless, size_t massless_count,
		    int tight_coupling, int neutrino_fluid,
		    camb_scalar_matter_t *matter_dot,
		    camb_scalar_metric_t *metric, double *photon_dot,
		    double *polarization_dot, double *massless_dot);

typedef enum {
  CAMB_ADIABATIC,
  CAMB_CDM_ISOCURVATURE,
  CAMB_BARYON_ISOCURVATURE,
  CAMB_NEUTRINO_DENSITY_ISOCURVATURE,
  CAMB_NEUTRINO_VELOCITY_ISOCURVATURE,
  CAMB_SCALAR_INITIAL_COUNT,
} camb_scalar_initial_mode_t;

/** A named mode or a coherent combination of CAMB's five scalar bases.
 * Optional weights are borrowed and indexed by camb_scalar_initial_mode_t.
 */
typedef struct camb_scalar_initial_condition_t {
  camb_scalar_initial_mode_t mode;
  const double *weights;
} camb_scalar_initial_condition_t;

typedef struct {
  camb_scalar_matter_t matter;
  double photon[2], massless[4];
} camb_scalar_initial_t;

/* Early-time series in k*eta and matter_time (CAMB's omtau).
 * neutrino_fraction includes all relativistic neutrino eigenstates.
 * With weights, combine the five CAMB basis modes in enumeration order.
 * With NULL weights, use the named mode and CAMB's adiabatic sign convention.
 * Massive momentum bins initially share the massless multipoles.
 */
int camb_scalar_initial(const camb_neutrino_mode_t *mode, double eta,
			double matter_time, double neutrino_fraction,
			double cdm_fraction,
			camb_scalar_initial_mode_t initial_mode,
			const double *weights, camb_scalar_initial_t *out);

#endif
