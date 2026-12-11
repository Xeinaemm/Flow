#ifndef CAMB_SCALAR_HIERARCHY_H
#define CAMB_SCALAR_HIERARCHY_H

#include <camb/camb_line_sources.h>
#include <camb/camb_scalar.h>
#include <camb/camb_time_evolution.h>
#include <cmb/cmb_history.h>
#include <constants.h>
#include <helpers/real.h>

/** Internal packed scalar RK state. The photon hierarchy begins after
 * matter, dark energy and the gas temperature and electron perturbations.
 */
enum {
  SCALAR_ETA_K,
  SCALAR_CDM,
  SCALAR_BARYON,
  SCALAR_BARYON_VELOCITY,
  SCALAR_DARK_ENERGY,
  SCALAR_DARK_VELOCITY,
  SCALAR_GAS_TEMPERATURE,
  SCALAR_FREE_ELECTRONS,
  SCALAR_SPIN_TEMPERATURE,
  SCALAR_PHOTON,
  SCALAR_MAX_T_ELL = CAMB_HIERARCHY_CURVED_TEMPERATURE * CAMB_MAX_BOOST,
  SCALAR_MAX_E_ELL = CAMB_HIERARCHY_CURVED_POLARIZATION * CAMB_MAX_BOOST,
  SCALAR_MAX_NEUTRINOS = CAMB_HIERARCHY_CURVED_NEUTRINO * CAMB_MAX_BOOST + 1,
  SCALAR_MAX_PRIMARY = SCALAR_PHOTON + SCALAR_MAX_T_ELL + SCALAR_MAX_E_ELL +
      (1 + CAMB_MAX_NU_STATES * CAMB_NEUTRINO_MAX_BINS) * SCALAR_MAX_NEUTRINOS,
  SCALAR_MAX_LINE_ELL = 3 + 2 * CAMB_HIERARCHY_TAIL_T_MAX,
  SCALAR_MAX_STATE = SCALAR_MAX_PRIMARY + 2 * SCALAR_MAX_LINE_ELL,
};

/** Independently resolved momenta for a group of degenerate particles. */
typedef struct {
  real_t mass;
  size_t resolved, multipoles, offset;
  size_t late_multipoles, nonrelativistic_multipoles;
  real_t resolve_time[CAMB_NEUTRINO_MAX_BINS];
  real_t nonrelativistic_time, massive_fluid_time;
  int nonrelativistic, massive_fluid;
} camb_scalar_group_t;

/** Active scalar hierarchy layout, mode constants and approximation switches for one evolution. */
typedef struct {
  const cmb_history_t* history;
  real_t k, ion_temperature_factor;
  camb_neutrino_node_t nodes[CAMB_NEUTRINO_MAX_BINS];
  int tight, dark_energy_ppf;
  int gas_pressure, gas_active, electrons_active, evolve_spin;
  camb_hierarchy_tails_t tails;     /**< Fitted intensity, polarization and neutrino modes. */
  real_t gas_start, electron_start; /**< Pending thermal switches in conformal Mpc, zero once active. */
  real_t helium_ratio;              /**< Helium nuclei per hydrogen nucleus. */
  size_t photons, polarization, massless_count, massless_offset, state_size;
  const camb_line_grid_t* lines; /**< Borrowed single frequency band during rescattering. */
  size_t line_offset, line_lmax;
  real_t line_closure; /**< E hierarchy closure set by the photon polarization limit. */
  real_t fluid_time, photon_stop, massless_stop;
  real_t tight_horizon;          /**< Time beyond which slip is evolved explicitly, in Mpc. */
  real_t tight_release;          /**< End of the tight photon hierarchy in Mpc. */
  real_t slip_limit, drag_limit; /**< Accuracy-scaled slip and late baryon drag thresholds. */
  real_t last_scattering;        /**< Visibility maximum for time-domain lensing. */
  int neutrino_fluid, no_photons, no_massless;
  int early_output;          /**< Direct perturbation output requested before the end of recombination. */
  real_t massive_rate_limit; /**< Accuracy-scaled static fluid rate limit in Hubble units. */

  /* All unresolved bins share one mass-independent correction hierarchy. */
  size_t bins, correction_offset, correction_count;
  camb_scalar_group_t group[CAMB_MAX_NU_STATES];
} camb_scalar_state_t;

/** Collect raw transfers and line-of-sight sources from the active scalar hierarchy.
 * @param state Hierarchy layout and mode being evolved.
 * @param index Left node of the background interval.
 * @param fraction Fractional position within that interval.
 * @param b Background interpolated to the output epoch.
 * @param sample Scalar state at the output epoch.
 * @param dy Conformal-time derivatives in hierarchy order.
 * @param flux_dot Conformal-time derivative of the photon flux.
 * @param out Caller-owned sample for this epoch.
 * @return Zero on success and nonzero on failure.
 */
int camb_scalar_time_output(const camb_scalar_state_t* state, size_t index, real_t fraction,
                            const camb_scalar_background_t* b, const camb_scalar_sample_t* sample, const real_t* dy,
                            real_t flux_dot, camb_time_sample_t* out);

/** Collect scalar sources with an optional 21 cm radiation hierarchy.
 * @param cosmology Model and approximation choices.
 * @param history Prepared scalar background and thermodynamics.
 * @param k Physical wavenumber in inverse Mpc.
 * @param condition Initial amplitudes or NULL for the adiabatic mode.
 * @param step_scale Relative integration step in (0, 1].
 * @param times Increasing conformal times in Mpc.
 * @param count Number of integration stops.
 * @param out Caller-owned array of count samples.
 * @param lines Borrowed single-band grid for line rescattering, or NULL.
 * @return Zero for a completed mode or nonzero on invalid data or integration failure.
 */
int camb_scalar_source_evolution(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                                 const camb_scalar_initial_condition_t* condition, real_t step_scale,
                                 const real_t* times, size_t count, camb_time_sample_t* out,
                                 const camb_line_grid_t* lines);

/** Select scalar hierarchy sizes and streaming switch times for one mode.
 * Called once per mode, before filling the initial moment arrays.
 * Follows CAMB GaugeInterface_EvolveScal hierarchy selection for accurate
 * polarization, reionization, and matter transfers while retaining enough
 * photon moments for callers requesting the full Flow photon sample.
 * @param state Scalar evolution state to initialize.
 * @param cosmology Cosmological parameters and accuracy settings.
 * @param photon_count Minimum photon multipole count requested by caller, or zero.
 * @return Zero on success, one if boosts are invalid or state exceeds SCALAR_MAX_STATE.
 */
int camb_scalar_hierarchy_setup(camb_scalar_state_t* state, const cmb_cosmology_t* cosmology, size_t photon_count);

/** Return the next conformal time at which a hierarchy changes.
 * All triggers are conformal times in Mpc, including those defined by a*m/q.
 * @param state Scalar evolution state.
 * @return Next switch conformal time in Mpc, or REAL_MAX if none remain.
 */
real_t camb_scalar_next_switch(const camb_scalar_state_t* state);

/** Apply transitions through eta, interpolating thermal quantities at the
 * given fraction of [index,index+1]. The packed state is updated in place.
 * @param state Scalar evolution state to update.
 * @param index Left history cell index.
 * @param fraction Conformal-time fraction in [index, index+1].
 * @param eta Current conformal time in Mpc.
 * @param y Packed state vector repacked in place on transitions.
 * @return Zero on success, one if state exceeds SCALAR_MAX_STATE or fluid start fails.
 */
int camb_scalar_hierarchy_switch(camb_scalar_state_t* state, size_t index, real_t fraction, real_t eta, real_t* y);

/** Sum weighted stress-energy moments over all massive neutrino groups.
 * The first pass, before evaluating metric sources, uses dy=NULL.
 * Supply derivatives as well for the sampled shear time derivative.
 * @param state Scalar evolution state.
 * @param a Scale factor.
 * @param hubble Conformal Hubble parameter in Mpc^-1.
 * @param thermal Thermal background entries for each massive neutrino group.
 * @param y Packed state vector.
 * @param dy Optional derivative vector for shear_dot, or NULL.
 * @param stress Output combined massive-neutrino stress-energy moments.
 * @return Zero on success, one on failure.
 */
int camb_scalar_massive_stress(const camb_scalar_state_t* state, real_t a, real_t hubble,
                               const cmb_massive_thermal_t* thermal, const real_t* y, const real_t* dy,
                               camb_neutrino_stress_t* stress);
/** Compute RHS derivatives for all massive neutrino groups and the shared correction hierarchy.
 * @param state Scalar evolution state.
 * @param mode Wave mode parameters.
 * @param metric Metric expansion and shear variables.
 * @param a Scale factor.
 * @param hubble Conformal Hubble parameter in Mpc^-1.
 * @param omega_m Instantaneous matter fraction for the static fluid response.
 * @param thermal Thermal background entries for each massive neutrino group.
 * @param y Packed state vector.
 * @param dy Output derivative vector.
 * @return Zero on success, one on failure.
 */
int camb_scalar_massive_rhs(const camb_scalar_state_t* state, const camb_hierarchy_mode_t* mode,
                            const camb_scalar_metric_t* metric, real_t a, real_t hubble, real_t omega_m,
                            const cmb_massive_thermal_t* thermal, const real_t* y, real_t* dy);

#endif
