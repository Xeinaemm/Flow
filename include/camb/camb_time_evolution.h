#ifndef CAMB_TIME_EVOLUTION_H
#define CAMB_TIME_EVOLUTION_H

#include <camb/camb_matter.h>
#include <helpers/real.h>

/** Scalar perturbations per unit initial curvature, in CAMB's CDM frame.
 * Conformal time is in Mpc. The raw transfers include k^2 times the Weyl
 * potential. Growth is d ln|delta_cb| / d ln a and is NaN at a zero of
 * delta_cb. As in GetOutputEvolutionFork, inactive radiation multipoles are
 * zero. Source functions include their visibility or transmission weights. */
typedef struct {
  camb_matter_transfer_t transfer;
  real_t a, eta_mpc, eta_k, conformal_hubble, growth;
  real_t shear, eta_k_dot, weyl_dot,
      total_pressure; /**< Metric sources for flat number counts, pressure in 8 pi G a^2 units. */
  real_t field_perturbation, field_perturbation_dot; /**< Quintessence only. */
  real_t photon_velocity, photon_quadrupole, polarization_e2, massless_velocity;
  real_t xe, baryon_temperature, baryon_sound_speed2;
  real_t delta_tm, delta_xe; /**< Fractional gas temperature and residual ionization perturbations. */
  real_t delta_ts;           /**< Fractional spin-temperature perturbation when evolve_delta_ts is active. */
  real_t baryon_velocity, baryon_velocity_dot;
  real_t photon_slip; /**< Baryon minus photon velocity including the streaming limit. */
  real_t photon_quadrupole_dot, polarization_e3;
  real_t line_scattering;                      /**< Reionization correction to the 21 cm source, mK per Mpc. */
  real_t photon_octupole, photon_octupole_dot; /**< Photon ell=3 moment and its derivative for 21 cm sources. */
  real_t stress, stress_dot; /**< Anisotropic stress and its physical derivative, both scaled by 8 pi G a^2. */
  real_t expansion;          /**< Synchronous expansion variable z, with delta_c' = -k z. */
  real_t opacity, opacity_dot, opacity_ddot, transmission;
  real_t visibility, visibility_dot, visibility_ddot;
  real_t isw, monopole, doppler, quadrupole;
  real_t temperature_source, polarization_source, lensing_source;
} camb_time_sample_t;

/** Evolve one scalar mode at every node of the supplied history.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history of the model.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param step_scale Relative integration step size in (0, 1].
 * @param out Caller-owned array of history->count samples.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_time_evolution(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                               const camb_scalar_initial_condition_t* condition, real_t step_scale,
                               camb_time_sample_t* out);

/** Evolve one scalar mode, stopping the integrator at each requested epoch.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history of the model.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param step_scale Relative integration step size in (0, 1].
 * @param times Increasing conformal times in Mpc within the history, endpoints included.
 * @param count Number of requested epochs.
 * @param out Caller-owned array of @p count samples.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_time_evolution_at(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                                  const camb_scalar_initial_condition_t* condition, real_t step_scale,
                                  const real_t* times, size_t count, camb_time_sample_t* out);

/** Coordinate used to request individual evolution samples. */
typedef enum { CAMB_TIME_CONFORMAL_MPC, CAMB_TIME_REDSHIFT } camb_time_axis_t;

/** Borrowed conformal times in Mpc or redshifts, in the requested output order. */
typedef struct camb_evolution_grid {
  camb_time_axis_t axis;
  size_t count;
  const real_t* values;
} camb_evolution_grid_t;

/** Sample a scalar mode in caller order. Repeated coordinates share an integration step.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history of the model.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param step_scale Relative integration step size in (0, 1].
 * @param grid Conformal times in Mpc or redshifts in any order.
 * @param out Caller-owned array of grid->count samples.
 * @param today Optional destination for a separate present-day sample.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_evolution_samples(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                                  const camb_scalar_initial_condition_t* condition, real_t step_scale,
                                  const camb_evolution_grid_t* grid, camb_time_sample_t* out,
                                  camb_time_sample_t* today);

#endif
