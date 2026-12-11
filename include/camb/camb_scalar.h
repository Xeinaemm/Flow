#ifndef CAMB_SCALAR_H
#define CAMB_SCALAR_H

#include <camb/camb_neutrino.h>
#include <helpers/real.h>

/** Scalar evolution coefficients with background densities and pressure scaled by 8 pi G a². */
typedef struct {
  real_t conformal_hubble;
  real_t cdm_density, baryon_density, photon_density, massless_density;
  real_t baryon_sound_speed2;
  real_t opacity, opacity_dot;
  real_t total_pressure;
  real_t slip_limit; /**< Expand the velocity derivative while k times the slip time is below this bound. */
  real_t baryon_pressure_correction; /**< Nonadiabatic pressure divided by baryon energy density. */
} camb_scalar_background_t;

/** Synchronous curvature variable, matter density contrasts and baryon velocity. */
typedef struct {
  real_t eta_k, cdm_contrast, baryon_contrast, baryon_velocity;
} camb_scalar_matter_t;

/** Additional density and momentum sources of the scalar Einstein constraints in inverse square Mpc. */
typedef struct {
  real_t density, flux; /**< Additional Einstein sources, in Mpc^-2. */
} camb_scalar_stress_t;

/** Metric constraints and the photon quadrupole with its conformal-time derivative. */
typedef struct {
  real_t expansion, shear, photon_quadrupole, photon_quadrupole_dot;
} camb_scalar_metric_t;

/** Evaluate scalar Einstein constraints and species Boltzmann RHS equations.
 * All background densities and total_pressure include 8 pi G a^2.
 * Photon and neutrino rows begin at ell=0. Polarization begins at ell=2.
 * In tight coupling (1 for first order, 2 for second order), only photon
 * ell=0,1 are evolved and polarization can be omitted. Inputs and output rows
 * must not overlap.
 * @param mode Wave mode parameters (k in Mpc^-1, curvature in Mpc^-2, radial inverse).
 * @param background Background densities, Hubble rate, sound speed, opacity, and pressure.
 * @param matter Synchronous-gauge matter variables and metric curvature k*eta_s.
 * @param additional Additional Einstein density and flux sources in Mpc^-2.
 * @param photon Photon temperature multipoles starting at ell=0.
 * @param photon_count Number of photon multipoles (2 in tight coupling, >= 3 otherwise).
 * @param polarization E-mode polarization multipoles starting at ell=2 (unused in tight coupling).
 * @param polarization_count Number of polarization multipoles (0 in tight coupling, >= 1 otherwise).
 * @param massless Massless neutrino multipoles starting at ell=0.
 * @param massless_count Number of massless neutrino multipoles (at least 3).
 * @param tight_coupling Zero for full evolution, 1 for first-order, 2 for second-order.
 * @param neutrino_fluid Nonzero to close massless neutrinos as a fluid at ell=2.
 * @param matter_dot Output derivatives of matter and metric curvature variables.
 * @param metric Output algebraic metric and photon quadrupole variables.
 * @param photon_dot Output photon temperature derivatives.
 * @param polarization_dot Output E-mode derivatives (unused in tight coupling).
 * @param massless_dot Output massless neutrino derivatives.
 * @return Zero on success, one on invalid input or singular curvature factor.
 */
int camb_scalar_rhs(const camb_hierarchy_mode_t* mode, const camb_scalar_background_t* background,
                    const camb_scalar_matter_t* matter, const camb_scalar_stress_t* additional, const real_t* photon,
                    size_t photon_count, const real_t* polarization, size_t polarization_count, const real_t* massless,
                    size_t massless_count, int tight_coupling, int neutrino_fluid, camb_scalar_matter_t* matter_dot,
                    camb_scalar_metric_t* metric, real_t* photon_dot, real_t* polarization_dot, real_t* massless_dot);

/** Adiabatic and independent isocurvature basis modes of the scalar initial solution. */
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
  const real_t* weights;
} camb_scalar_initial_condition_t;

/** Leading matter, photon and massless-neutrino moments for a scalar mode. */
typedef struct {
  camb_scalar_matter_t matter;
  real_t photon[2], massless[4];
} camb_scalar_initial_t;

/** Compute early-time scalar initial conditions from CAMB's series expansion.
 * Early-time series in k*eta and matter_time (CAMB's omtau).
 * neutrino_fraction includes all relativistic neutrino eigenstates.
 * With weights, combine the five CAMB basis modes in enumeration order.
 * With NULL weights, use the named mode and CAMB's adiabatic sign convention.
 * Massive momentum bins initially share the massless multipoles.
 * @param mode Wave mode parameters (k in Mpc^-1 and curvature in Mpc^-2).
 * @param eta Initial conformal time in Mpc (positive and finite).
 * @param matter_time CAMB's early matter-radiation parameter omtau (nonnegative).
 * @param neutrino_fraction Relativistic neutrino fraction of radiation in [0, 1).
 * @param cdm_fraction CDM fraction of total matter in [0, 1].
 * @param initial_mode Named basis mode used when weights is NULL.
 * @param weights Optional weights of length CAMB_SCALAR_INITIAL_COUNT, or NULL.
 * @param out Output initial matter and radiation multipole amplitudes.
 * @return Zero on success, one on invalid input or non-finite output.
 */
int camb_scalar_initial(const camb_hierarchy_mode_t* mode, real_t eta, real_t matter_time, real_t neutrino_fraction,
                        real_t cdm_fraction, camb_scalar_initial_mode_t initial_mode, const real_t* weights,
                        camb_scalar_initial_t* out);

#endif
