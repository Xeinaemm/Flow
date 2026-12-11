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
  real_t field_perturbation, field_perturbation_dot; /* Quintessence only. */
  real_t photon_velocity, photon_quadrupole, polarization_e2, massless_velocity;
  real_t xe, baryon_temperature, baryon_sound_speed2;
  real_t opacity, opacity_dot, opacity_ddot, transmission;
  real_t visibility, visibility_dot, visibility_ddot;
  real_t isw, monopole, doppler, quadrupole;
  real_t temperature_source, polarization_source, lensing_source;
} camb_time_sample_t;

/** Evolve one mode on the supplied history. A NULL condition selects the
 * adiabatic mode. Supply a step scale in (0,1] and history->count writable
 * samples. The history must include opacity spline curvatures. Returns one
 * on error, in which case the caller should discard the output. */
int camb_scalar_time_evolution(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                               const camb_scalar_initial_condition_t* condition, real_t step_scale,
                               camb_time_sample_t* out);

/** As above, at increasing conformal times in Mpc, between the first and
 * last history nodes inclusive. The integrator stops at each requested
 * time, independently of the background grid. Supply count output rows. */
int camb_scalar_time_evolution_at(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                                  const camb_scalar_initial_condition_t* condition, real_t step_scale,
                                  const real_t* times, size_t count, camb_time_sample_t* out);

typedef enum { CAMB_TIME_CONFORMAL_MPC, CAMB_TIME_REDSHIFT } camb_time_axis_t;

typedef struct camb_evolution_grid {
  camb_time_axis_t axis;
  size_t count;
  const real_t* values;
} camb_evolution_grid_t;

/** Sample a single scalar mode at conformal times or redshifts in any order.
 * Supply grid->count output rows. Repeated coordinates share one integration
 * step. If today is non-NULL, also return the present-day sample there.
 * Returns zero on success. The caller owns all inputs and outputs. */
int camb_scalar_evolution_samples(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                                  const camb_scalar_initial_condition_t* condition, real_t step_scale,
                                  const camb_evolution_grid_t* grid, camb_time_sample_t* out,
                                  camb_time_sample_t* today);

#endif
