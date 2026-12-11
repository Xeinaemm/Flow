#ifndef CAMB_21CM_H
#define CAMB_21CM_H

#include <camb/camb_gas.h>
#include <camb/camb_hierarchy.h>
#include <camb/camb_scalar_evolution.h>
#include <camb/camb_transfer.h>
#include <camb/camb_windows.h>
#include <helpers/real.h>

/** Hydrogen and electron collisional coupling rates and their logarithmic temperature slopes. */
typedef struct {
  real_t hydrogen_rate, electron_rate; /**< m^3 s^-1 */
  real_t hydrogen_log_slope, electron_log_slope;
} camb_21cm_collision_rates_t;

/** Evaluate CAMB's collisional rate coefficients and logarithmic slopes.
 * @param matter_kelvin Gas kinetic temperature in kelvin (finite and positive).
 * @param out Output rates in m^3 s^-1 and logarithmic temperature slopes.
 * @return Zero on success, or one on invalid input, nonfinite rate, or spline failure.
 */
int camb_21cm_collision_rates(real_t matter_kelvin, camb_21cm_collision_rates_t* out);

/** Evaluate RECFAST's equilibrium spin temperature including its leading
 * optical-depth correction. Densities are physical, H is in s^-1 and the
 * ionized hydrogen fraction is separate from the free-electron fraction.
 * @param matter_kelvin Gas kinetic temperature in kelvin.
 * @param radiation_kelvin CMB temperature in kelvin (finite and positive).
 * @param hydrogen_density_m3 Physical hydrogen number density in m^-3 (finite and nonnegative).
 * @param expansion_s Hubble expansion rate in s^-1 (finite and positive).
 * @param hydrogen_ionized Ionized hydrogen fraction in `[0, 1]`.
 * @param electron_fraction Free-electron fraction (finite and nonnegative).
 * @param spin_kelvin Output equilibrium spin temperature in kelvin.
 * @return Zero on success, or one on invalid input or nonpositive/nonfinite result.
 */
int camb_21cm_spin_temperature(real_t matter_kelvin, real_t radiation_kelvin, real_t hydrogen_density_m3,
                               real_t expansion_s, real_t hydrogen_ionized, real_t electron_fraction,
                               real_t* spin_kelvin);

/** Fractional gas, radiation and ionization perturbations entering the hydrogen line source. */
typedef struct {
  real_t density, radiation_temperature, matter_temperature, electron_fraction;
  real_t velocity; /**< CAMB's dimensionless velocity and expansion term. */
} camb_21cm_perturbations_t;

/** Linear spin equation d(delta_Ts)/d eta = rate * (equilibrium - delta_Ts). */
typedef struct {
  real_t rate;        /**< Positive relaxation rate in inverse conformal Mpc. */
  real_t equilibrium; /**< Instantaneous fractional spin perturbation at zero derivative. */
} camb_spin_drive_t;

/** Resolve the collisional and radiative terms of CAMB's Get21cm_dTs.
 * The relaxation rate is capped in conformal Hubble units as in Get21cm_dTs.
 * @param gas Residual hydrogen, photons and physical expansion rate before late reionization.
 * @param spin Equilibrium spin temperature in kelvin.
 * @param delta Baryon density and fractional matter and photon temperatures.
 * @param out Destination for the rate and driven solution.
 * @return Zero for finite coefficients with positive relaxation rate, nonzero otherwise.
 */
int camb_21cm_spin_drive(const camb_gas_point_t* gas, real_t spin, const camb_21cm_perturbations_t* delta,
                         camb_spin_drive_t* out);

/** Compute CAMB's local Delta_Tspin - Delta_TCMB source including its leading
 * optical-depth correction. The background assumes negligible helium
 * ionization so the free-electron fraction also gives the ionized hydrogen
 * fraction. The supplied spin temperature may come from an evolved history.
 * @param matter_kelvin Gas kinetic temperature in kelvin.
 * @param radiation_kelvin CMB temperature in kelvin (finite and positive).
 * @param spin_kelvin Spin temperature in kelvin (may come from an evolved history).
 * @param hydrogen_density_m3 Physical hydrogen number density in m^-3 (finite and nonnegative).
 * @param expansion_s Hubble expansion rate in s^-1 (finite and positive).
 * @param electron_fraction Free-electron fraction in `[0, 1]`.
 * @param delta Local perturbation bundle.
 * @param out Output dimensionless spin source response.
 * @return Zero on success, or one on invalid input or nonfinite result.
 */
int camb_21cm_spin_source(real_t matter_kelvin, real_t radiation_kelvin, real_t spin_kelvin, real_t hydrogen_density_m3,
                          real_t expansion_s, real_t electron_fraction, const camb_21cm_perturbations_t* delta,
                          real_t* out);

/** Spin temperature in kelvin, line optical depth and differential brightness in millikelvin. */
typedef struct {
  real_t spin_kelvin, optical_depth, brightness_millikelvin;
} camb_21cm_background_t;

/** Evaluate the 21 cm opacity and brightness at any thermal sample.
 * @param gas Physical expansion, density, temperature and residual ionization.
 * @param spin Spin temperature in kelvin, or zero to solve for equilibrium.
 * @param out Destination for spin temperature, optical depth and mean brightness.
 * @return Zero for a physical result, nonzero for invalid inputs.
 */
int camb_21cm_gas_background(const camb_gas_point_t* gas, real_t spin, camb_21cm_background_t* out);

/** Evaluate the equilibrium dark-age background at one native history node.
 * The thermal history supplies gas temperature and electron fraction.
 * Helium ionization must be negligible at the requested node.
 * @param cosmology Cosmology parameters.
 * @param history Thermal history supplying gas temperature and electron fraction.
 * @param node History node index.
 * @param out Output background quantities.
 * @return Zero on success, or one on failure.
 */
int camb_21cm_background(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t node,
                         camb_21cm_background_t* out);

/** Evaluate CAMB's local 21 cm matter transfers in millikelvin.
 * newtonian_gradient is k(v_b + sigma)/H_conformal.
 * spin_source is the dimensionless response returned by camb_21cm_spin_source.
 * @param a Scale factor in `(0, 1]`.
 * @param radiation_kelvin CMB temperature in kelvin (finite and positive).
 * @param background Background spin temperature, optical depth, and brightness.
 * @param delta Local perturbation bundle.
 * @param spin_source Dimensionless response from `camb_21cm_spin_source`.
 * @param newtonian_gradient `k (v_b + sigma) / H_conformal`.
 * @param out Output brightness transfer components in mK.
 * @return Zero on success, or one on invalid input or nonfinite output.
 */
int camb_21cm_brightness_transfer(real_t a, real_t radiation_kelvin, const camb_21cm_background_t* background,
                                  const camb_21cm_perturbations_t* delta, real_t spin_source, real_t newtonian_gradient,
                                  camb_21cm_brightness_transfer_t* out);

/** Evolve CAMB's fractional matter-temperature perturbation over the
 * supplied scalar mode and thermal history, starting at history node first.
 * ionization_delta, when supplied, contains fractional electron perturbations.
 * Inputs and output have history->count entries. Earlier output is untouched.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history with `history->count` entries.
 * @param samples Scalar mode samples indexed by history node.
 * @param ionization_delta Optional fractional electron perturbations, or NULL.
 * @param first Starting history node index.
 * @param k Physical wavenumber in Mpc^-1 (finite and positive).
 * @param initial Initial fractional matter-temperature perturbation at `first`.
 * @param out Caller-owned array of `history->count` evolved perturbations.
 * @return Zero on success, or one on invalid input, nonincreasing time, or nonfinite state.
 */
int camb_21cm_evolve_matter_temperature(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                        const camb_scalar_sample_t* samples, const real_t* ionization_delta,
                                        size_t first, real_t k, real_t initial, real_t* out);

/** Evaluate local 21 cm transfers from one synchronous-gauge scalar sample.
 * Supply evolved matter and electron perturbations at the same history node.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param node History node index.
 * @param sample Synchronous-gauge scalar sample at `node`.
 * @param k Physical wavenumber in Mpc^-1.
 * @param matter_delta Evolved fractional matter-temperature perturbation at `node`.
 * @param electron_delta Evolved fractional electron perturbation at `node`.
 * @param out Output brightness transfer components in mK.
 * @return Zero on success, or one on failure.
 */
int camb_21cm_mode_transfer(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t node,
                            const camb_scalar_sample_t* sample, real_t k, real_t matter_delta, real_t electron_delta,
                            camb_21cm_brightness_transfer_t* out);

struct camb_gaussian_window_t;

/** Project the basic flat-space brightness and optional leading velocity
 * distortion or photon multipoles through a Gaussian 21 cm frequency window.
 * The width is in scale factor. Integrate over the inclusive history range
 * [first,last]. The samples and perturbation arrays are indexed by history
 * node.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param window Gaussian observing window.
 * @param samples Scalar samples indexed by history node.
 * @param matter_delta Fractional matter-temperature perturbations by node.
 * @param electron_delta Optional fractional electron perturbations, or NULL.
 * @param first First inclusive history node index.
 * @param last Last inclusive history node index.
 * @param ell Multipole order.
 * @param k Physical wavenumber in Mpc^-1.
 * @param line_terms Bitmask of `CAMB_21CM_*` flags.
 * @param out Output projected transfer amplitude in mK.
 * @return Zero on success, or one on failure.
 */
int camb_21cm_project_gaussian(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               const struct camb_gaussian_window_t* window, const camb_scalar_sample_t* samples,
                               const real_t* matter_delta, const real_t* electron_delta, size_t first, size_t last,
                               unsigned ell, real_t k, unsigned line_terms, real_t* out);

/** Paired angular line power in millikelvin squared and in fractional brightness units. */
typedef struct {
  real_t lqc_cl_mk2, gr_cl_mk2;
  real_t lqc_cl_fractional, gr_cl_fractional;
  real_t ee_mk2, gr_ee_mk2, te_mk2, gr_te_mk2;
  real_t ee_fractional, gr_ee_fractional, te_fractional, gr_te_fractional;
} camb_21cm_angular_power_t;

/** Compute finite-band, basic flat-space 21 cm auto-spectra.
 * Evolves adiabatic modes and gas temperature. Pass CAMB_21CM_EVOLVE_IONIZATION
 * to evolve electron perturbations after the hydrogen Saha handoff.
 * Uses equilibrium spin temperature unless CAMB_21CM_EVOLVE_SPIN is set.
 * CAMB_21CM_FRACTIONAL_POWER also returns power normalized by the squared
 * unattenuated window mean.
 * CAMB_21CM_REIONIZATION_POLARIZATION outputs single-window EE and TE. k must
 * be increasing with an odd number of at least three nodes.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param window Gaussian observing window.
 * @param first First inclusive history node index.
 * @param last Last inclusive history node index.
 * @param ells Array of `ell_count` multipole orders.
 * @param ell_count Number of multipoles.
 * @param k Increasing wavenumber grid in Mpc^-1 (odd count >= 3).
 * @param power Primordial spectra paired with `k`.
 * @param k_count Number of wavenumber nodes.
 * @param step_scale Evolution step-size multiplier in `(0, 1]`.
 * @param line_terms Bitmask of `CAMB_21CM_*` flags.
 * @param out Caller-owned array of `ell_count` angular power entries.
 * @return Zero on success, or one on failure.
 */
int camb_21cm_gaussian_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               const struct camb_gaussian_window_t* window, size_t first, size_t last, const int* ells,
                               size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                               real_t step_scale, unsigned line_terms, camb_21cm_angular_power_t* out);

/** Compute the signed cross-spectrum of two Gaussian observing windows.
 * Each window has its own inclusive history interval. Fractional power
 * is normalized by the product of their unattenuated means.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param window First Gaussian observing window.
 * @param first First inclusive node index for `window`.
 * @param last Last inclusive node index for `window`.
 * @param other Second Gaussian observing window (required, non-NULL).
 * @param other_first First inclusive node index for `other`.
 * @param other_last Last inclusive node index for `other`.
 * @param ells Array of `ell_count` multipole orders.
 * @param ell_count Number of multipoles.
 * @param k Increasing wavenumber grid in Mpc^-1 (odd count >= 3).
 * @param power Primordial spectra paired with `k`.
 * @param k_count Number of wavenumber nodes.
 * @param step_scale Evolution step-size multiplier in `(0, 1]`.
 * @param line_terms Bitmask of `CAMB_21CM_*` flags.
 * @param out Caller-owned array of `ell_count` angular power entries.
 * @return Zero on success, or one on failure.
 */
int camb_21cm_gaussian_cross_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                     const struct camb_gaussian_window_t* window, size_t first, size_t last,
                                     const struct camb_gaussian_window_t* other, size_t other_first, size_t other_last,
                                     const int* ells, size_t ell_count, const real_t* k, const transfer_power_t* power,
                                     size_t k_count, real_t step_scale, unsigned line_terms,
                                     camb_21cm_angular_power_t* out);

/** Evaluate RECFAST's fractional electron perturbation derivative per Mpc
 * of conformal time in the neutral-helium regime. delta->velocity is
 * k (metric expansion + baryon velocity) / (3 H_conformal).
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param node History node index.
 * @param delta Perturbations with `velocity = k (metric expansion + v_b) / (3 H_conformal)`.
 * @param out Output derivative per conformal Mpc.
 * @return Zero on success, or one on invalid input or nonfinite derivative.
 */
int camb_21cm_ionization_derivative(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t node,
                                    const camb_21cm_perturbations_t* delta, real_t* out);

/** Gas temperature and free-electron perturbations for a single scalar mode. */
typedef struct {
  real_t matter_temperature, electron_fraction;
} camb_21cm_thermal_mode_t;

/** Evolve coupled fractional temperature and electron perturbations on
 * [first,last] in the neutral-helium regime. Output is indexed by history
 * node. Set the initial condition at first explicitly.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param samples Scalar samples indexed by history node.
 * @param first Starting inclusive history node index.
 * @param last Ending inclusive history node index (`last >= first`).
 * @param k Physical wavenumber in Mpc^-1 (finite and positive).
 * @param initial Initial `(matter_temperature, electron_fraction)` state at `first`.
 * @param out Output array indexed by history node.
 * @return Zero on success, or one on invalid input, singular step, or nonfinite state.
 */
int camb_21cm_evolve_thermal_mode(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                  const camb_scalar_sample_t* samples, size_t first, size_t last, real_t k,
                                  camb_21cm_thermal_mode_t initial, camb_21cm_thermal_mode_t* out);

/** Evolve RECFAST's spin-temperature equation on [first,last] in the
 * neutral-helium regime. Output spin temperatures are indexed by history
 * node and initialized to initial_kelvin at first.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param first Starting inclusive history node index.
 * @param last Ending inclusive history node index (`last >= first`).
 * @param initial_kelvin Initial spin temperature in kelvin at `first` (positive).
 * @param out Output spin temperatures in kelvin indexed by history node.
 * @return Zero on success, or one on invalid input or nonpositive/nonfinite result.
 */
int camb_21cm_evolve_spin_temperature(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t first,
                                      size_t last, real_t initial_kelvin, real_t* out);

/** Evolve CAMB's fractional spin-temperature perturbation on [first,last].
 * spin_kelvin, matter_delta, samples, and out are indexed by history node.
 * The equation assumes neutral helium and omits electron perturbations.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param samples Scalar samples indexed by history node.
 * @param matter_delta Fractional matter-temperature perturbations by node.
 * @param spin_kelvin Background spin temperatures in kelvin by node.
 * @param first Starting inclusive history node index.
 * @param last Ending inclusive history node index (`last >= first`).
 * @param initial Initial fractional spin-temperature perturbation at `first`.
 * @param out Output fractional spin-temperature perturbations by node.
 * @return Zero on success, or one on invalid input or nonfinite result.
 */
int camb_21cm_evolve_spin_perturbation(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                       const camb_scalar_sample_t* samples, const real_t* matter_delta,
                                       const real_t* spin_kelvin, size_t first, size_t last, real_t initial,
                                       real_t* out);

/** Window-weighted emission and scattering terms driving the 21 cm hierarchy. */
typedef struct {
  real_t brightness_window, radiation_window, velocity_window;
  real_t density, spin_source, baryon_velocity, expansion, shear;
  camb_hierarchy_tails_t tails; /**< Use the incident photon fits for simultaneous line evolution. */
} camb_21cm_hierarchy_source_t;

/** Build CAMB's emission terms for the rescattering hierarchy on [first,last].
 * Gas perturbations and scalar samples are indexed by history node.
 * Optional spin_kelvin overrides equilibrium where its entries are positive.
 * Output has history->count entries. The accumulated velocity window remains
 * active after the emission interval.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param window Gaussian observing window.
 * @param samples Scalar samples indexed by history node.
 * @param matter_delta Fractional matter-temperature perturbations by node.
 * @param electron_delta Optional fractional electron perturbations, or NULL.
 * @param spin_kelvin Optional spin temperatures overriding equilibrium where positive, or NULL.
 * @param first First inclusive emission node index.
 * @param last Last inclusive emission node index.
 * @param k Physical wavenumber in Mpc^-1.
 * @param out Caller-owned array of `history->count` emission source entries.
 * @return Zero on success, or one on invalid input or nonfinite source term.
 */
int camb_21cm_hierarchy_sources(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                const struct camb_gaussian_window_t* window, const camb_scalar_sample_t* samples,
                                const real_t* matter_delta, const real_t* electron_delta, const real_t* spin_kelvin,
                                size_t first, size_t last, real_t k, camb_21cm_hierarchy_source_t* out);

/** Compute CAMB's flat-space 21 cm rescattering hierarchy derivative.
 * Intensity and photon rows start at ell=0 with count entries, and
 * polarization starts at ell=2 with count-2 entries. Supply the CAMB
 * photon-polarization truncation factor and nonoverlapping output arrays.
 * @param k Physical wavenumber in Mpc^-1 (positive and finite).
 * @param eta Conformal time in Mpc (positive and finite).
 * @param opacity Thomson scattering opacity in Mpc^-1 (nonnegative and finite).
 * @param polarization_closure CAMB photon E-mode closure factor (positive).
 * @param source Emission and velocity window sources at this epoch.
 * @param photon Ordinary photon temperature multipoles starting at ell=0.
 * @param intensity 21 cm intensity multipoles starting at ell=0.
 * @param polarization 21 cm E-mode multipoles starting at ell=2.
 * @param count Number of intensity and photon multipoles (at least 4).
 * @param intensity_dot Output intensity derivatives with count entries.
 * @param polarization_dot Output E-mode derivatives with count-2 entries.
 * @return Zero on success, one on invalid input or non-finite derivatives.
 */
int camb_21cm_hierarchy_rhs(real_t k, real_t eta, real_t opacity, real_t polarization_closure,
                            const camb_21cm_hierarchy_source_t* source, const real_t* photon, const real_t* intensity,
                            const real_t* polarization, size_t count, real_t* intensity_dot, real_t* polarization_dot);

/** Intensity and polarization moments of the line radiation at one epoch. */
typedef struct {
  real_t intensity_quadrupole, polarization_quadrupole;
  real_t intensity_monopole;
} camb_21cm_hierarchy_sample_t;

/** Evolve the initially empty 21 cm radiation hierarchy on [first,last].
 * Supply one emission source and count ordinary photon multipoles per
 * history node. Photon rows are contiguous with ell varying fastest.
 * Output contains the quadrupoles needed for the Thomson scattering source.
 * @param history Background and thermal history.
 * @param sources Emission sources indexed by history node.
 * @param photon Ordinary photon multipoles (`history->count * count` entries).
 * @param count Number of multipoles per node (at least 4).
 * @param first Starting inclusive history node index.
 * @param last Ending inclusive history node index (`last > first`).
 * @param k Physical wavenumber in Mpc^-1 (finite and positive).
 * @param polarization_closure CAMB photon-polarization truncation factor (positive).
 * @param step_scale RK4 step-size multiplier in `(0, 1]`.
 * @param out Output hierarchy quadrupoles and intensity monopole by node.
 * @return Zero on success, or one on invalid input, allocation failure, or RK4 error.
 */
int camb_21cm_evolve_hierarchy(const cmb_history_t* history, const camb_21cm_hierarchy_source_t* sources,
                               const real_t* photon, size_t count, size_t first, size_t last, real_t k,
                               real_t polarization_closure, real_t step_scale, camb_21cm_hierarchy_sample_t* out);

/** Project CAMB's reionization E source from evolved 21 cm quadrupoles.
 * Samples are indexed by history node. The line hierarchy is zero before
 * first and samples extend to the observer. Returns an E transfer in mK.
 * @param history Background and thermal history.
 * @param samples Hierarchy samples indexed by history node.
 * @param first First active history node index.
 * @param ell Multipole order.
 * @param k Physical wavenumber in Mpc^-1.
 * @param out Output E-mode transfer in mK.
 * @return Zero on success, or one on invalid input, allocation failure, or projection error.
 */
int camb_21cm_project_reionization_e(const cmb_history_t* history, const camb_21cm_hierarchy_sample_t* samples,
                                     size_t first, unsigned ell, real_t k, real_t* out);

/** Project the direct Thomson-scattered line intensity in millikelvin.
 * The samples start at first and extend to the observer.
 * @param history Background and thermal history.
 * @param samples Hierarchy samples indexed by history node.
 * @param first First active history node index.
 * @param ell Multipole order in `[2, ANGULAR_GRID_MAX_ELL]`.
 * @param k Physical wavenumber in Mpc^-1 (finite and positive).
 * @param out Output temperature transfer in mK.
 * @return Zero on success, or one on invalid input or nonfinite result.
 */
int camb_21cm_project_reionization_temperature(const cmb_history_t* history,
                                               const camb_21cm_hierarchy_sample_t* samples, size_t first, unsigned ell,
                                               real_t k, real_t* out);

/** Compute 21 cm auto spectra, or cross spectra when other is supplied,
 * for a named or coherent scalar condition. A NULL condition selects the
 * standard adiabatic mode. Output follows camb_21cm_gaussian_spectra.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param window Primary Gaussian observing window.
 * @param first First inclusive node index for `window`.
 * @param last Last inclusive node index for `window`.
 * @param other Optional secondary Gaussian window for cross-spectra, or NULL.
 * @param other_first First inclusive node index for `other`.
 * @param other_last Last inclusive node index for `other`.
 * @param ells Array of `ell_count` multipole orders.
 * @param ell_count Number of multipoles.
 * @param k Strictly increasing wavenumber grid in Mpc^-1 (odd count >= 3).
 * @param power Primordial spectra paired with `k`.
 * @param k_count Number of wavenumber nodes (odd, at least 3).
 * @param step_scale Evolution step-size multiplier in `(0, 1]`.
 * @param line_terms Bitmask of `CAMB_21CM_*` flags; reionization polarization forbids `other`.
 * @param condition Optional initial condition, or NULL for adiabatic perturbations.
 * @param out Caller-owned array of `ell_count` angular power entries.
 * @return Zero on success, or one on invalid input, allocation failure, or evolution/integration error.
 */
int camb_21cm_gaussian_spectra_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                       const struct camb_gaussian_window_t* window, size_t first, size_t last,
                                       const struct camb_gaussian_window_t* other, size_t other_first,
                                       size_t other_last, const int* ells, size_t ell_count, const real_t* k,
                                       const transfer_power_t* power, size_t k_count, real_t step_scale,
                                       unsigned line_terms, const camb_scalar_initial_condition_t* condition,
                                       camb_21cm_angular_power_t* out);

#endif
