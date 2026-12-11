#ifndef CAMB_21CM_H
#define CAMB_21CM_H

#include <camb/camb_scalar_evolution.h>
#include <helpers/real.h>

typedef struct {
  real_t hydrogen_rate, electron_rate; /* m^3 s^-1 */
  real_t hydrogen_log_slope, electron_log_slope;
} camb_21cm_collision_rates_t;

/** Evaluate CAMB's collisional rate coefficients and logarithmic slopes. */
int camb_21cm_collision_rates(real_t matter_kelvin, camb_21cm_collision_rates_t* out);

/** Evaluate RECFAST's equilibrium spin temperature including its leading
 * optical-depth correction. Densities are physical, H is in s^-1 and the
 * ionized hydrogen fraction is separate from the free-electron fraction.
 */
int camb_21cm_spin_temperature(real_t matter_kelvin, real_t radiation_kelvin, real_t hydrogen_density_m3,
                               real_t expansion_s, real_t hydrogen_ionized, real_t electron_fraction,
                               real_t* spin_kelvin);

typedef struct {
  real_t density, radiation_temperature, matter_temperature, electron_fraction;
  real_t velocity; /* CAMB's dimensionless velocity and expansion term. */
} camb_21cm_perturbations_t;

/** Compute CAMB's local Delta_Tspin - Delta_TCMB source including its leading
 * optical-depth correction. The background assumes negligible helium
 * ionization so the free-electron fraction also gives the ionized hydrogen
 * fraction. The supplied spin temperature may come from an evolved history.
 */
int camb_21cm_spin_source(real_t matter_kelvin, real_t radiation_kelvin, real_t spin_kelvin, real_t hydrogen_density_m3,
                          real_t expansion_s, real_t electron_fraction, const camb_21cm_perturbations_t* delta,
                          real_t* out);

typedef struct {
  real_t spin_kelvin, optical_depth, brightness_millikelvin;
} camb_21cm_background_t;

/** Evaluate the equilibrium dark-age background at one native history node.
 * The thermal history supplies gas temperature and electron fraction.
 * Helium ionization must be negligible at the requested node.
 */
int camb_21cm_background(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t node,
                         camb_21cm_background_t* out);

typedef struct {
  real_t monopole, velocity_gradient, matter_temperature; /* mK */
} camb_21cm_brightness_transfer_t;

/** Evaluate CAMB's local 21 cm matter transfers in millikelvin.
 * newtonian_gradient is k(v_b + sigma)/H_conformal.
 * spin_source is the dimensionless response returned by camb_21cm_spin_source.
 */
int camb_21cm_brightness_transfer(real_t a, real_t radiation_kelvin, const camb_21cm_background_t* background,
                                  const camb_21cm_perturbations_t* delta, real_t spin_source, real_t newtonian_gradient,
                                  camb_21cm_brightness_transfer_t* out);

/** Evolve CAMB's fractional matter-temperature perturbation over the
 * supplied scalar mode and thermal history, starting at history node first.
 * ionization_delta, when supplied, contains fractional electron perturbations.
 * Inputs and output have history->count entries. Earlier output is untouched.
 */
int camb_21cm_evolve_matter_temperature(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                        const camb_scalar_sample_t* samples, const real_t* ionization_delta,
                                        size_t first, real_t k, real_t initial, real_t* out);

/** Evaluate local 21 cm transfers from one synchronous-gauge scalar sample.
 * Supply evolved matter and electron perturbations at the same history node.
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
 */
int camb_21cm_project_gaussian(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               const struct camb_gaussian_window_t* window, const camb_scalar_sample_t* samples,
                               const real_t* matter_delta, const real_t* electron_delta, size_t first, size_t last,
                               unsigned ell, real_t k, unsigned line_terms, real_t* out);

typedef struct {
  real_t lqc_cl_mk2, gr_cl_mk2;
  real_t lqc_cl_fractional, gr_cl_fractional;
  real_t ee_mk2, gr_ee_mk2, te_mk2, gr_te_mk2;
  real_t ee_fractional, gr_ee_fractional, te_fractional, gr_te_fractional;
} camb_21cm_angular_power_t;

enum {
  CAMB_21CM_VELOCITY_DISTORTION = 1,
  CAMB_21CM_EVOLVE_IONIZATION = 2,
  CAMB_21CM_EVOLVE_SPIN = 4,
  CAMB_21CM_PHOTON_DIPOLE = 8,
  CAMB_21CM_PHOTON_QUADRUPOLE = 16,
  CAMB_21CM_OMIT_BASIC = 32,
  CAMB_21CM_FRACTIONAL_POWER = 64,
  CAMB_21CM_REIONIZATION_POLARIZATION = 128,
};

/** Compute finite-band, basic flat-space 21 cm auto-spectra.
 * Evolves adiabatic modes and gas temperature. Pass CAMB_21CM_EVOLVE_IONIZATION
 * to evolve electron perturbations after the hydrogen Saha handoff.
 * Uses equilibrium spin temperature unless CAMB_21CM_EVOLVE_SPIN is set.
 * CAMB_21CM_FRACTIONAL_POWER also returns power normalized by the squared
 * unattenuated window mean.
 * CAMB_21CM_REIONIZATION_POLARIZATION outputs single-window EE and TE. k must
 * be increasing with an odd number of at least three nodes.
 */
int camb_21cm_gaussian_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               const struct camb_gaussian_window_t* window, size_t first, size_t last, const int* ells,
                               size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                               real_t step_scale, unsigned line_terms, camb_21cm_angular_power_t* out);

/** Compute the signed cross-spectrum of two Gaussian observing windows.
 * Each window has its own inclusive history interval. Fractional power
 * is normalized by the product of their unattenuated means.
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
 */
int camb_21cm_ionization_derivative(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t node,
                                    const camb_21cm_perturbations_t* delta, real_t* out);

typedef struct {
  real_t matter_temperature, electron_fraction;
} camb_21cm_thermal_mode_t;

/** Evolve coupled fractional temperature and electron perturbations on
 * [first,last] in the neutral-helium regime. Output is indexed by history
 * node. Set the initial condition at first explicitly.
 */
int camb_21cm_evolve_thermal_mode(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                  const camb_scalar_sample_t* samples, size_t first, size_t last, real_t k,
                                  camb_21cm_thermal_mode_t initial, camb_21cm_thermal_mode_t* out);

/** Evolve RECFAST's spin-temperature equation on [first,last] in the
 * neutral-helium regime. Output spin temperatures are indexed by history
 * node and initialized to initial_kelvin at first.
 */
int camb_21cm_evolve_spin_temperature(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t first,
                                      size_t last, real_t initial_kelvin, real_t* out);

/** Evolve CAMB's fractional spin-temperature perturbation on [first,last].
 * spin_kelvin, matter_delta, samples, and out are indexed by history node.
 * The equation assumes neutral helium and omits electron perturbations.
 */
int camb_21cm_evolve_spin_perturbation(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                       const camb_scalar_sample_t* samples, const real_t* matter_delta,
                                       const real_t* spin_kelvin, size_t first, size_t last, real_t initial,
                                       real_t* out);

typedef struct {
  real_t brightness_window, radiation_window, velocity_window;
  real_t density, spin_source, baryon_velocity, expansion, shear;
} camb_21cm_hierarchy_source_t;

/** Build CAMB's emission terms for the rescattering hierarchy on [first,last].
 * Gas perturbations and scalar samples are indexed by history node.
 * Optional spin_kelvin overrides equilibrium where its entries are positive.
 * Output has history->count entries. The accumulated velocity window remains
 * active after the emission interval.
 */
int camb_21cm_hierarchy_sources(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                const struct camb_gaussian_window_t* window, const camb_scalar_sample_t* samples,
                                const real_t* matter_delta, const real_t* electron_delta, const real_t* spin_kelvin,
                                size_t first, size_t last, real_t k, camb_21cm_hierarchy_source_t* out);

/** Compute CAMB's flat-space 21 cm rescattering hierarchy derivative.
 * Intensity and photon rows start at ell=0 with count entries, and
 * polarization starts at ell=2 with count-2 entries. Supply the CAMB
 * photon-polarization truncation factor and nonoverlapping output arrays.
 */
int camb_21cm_hierarchy_rhs(real_t k, real_t eta, real_t opacity, real_t polarization_closure,
                            const camb_21cm_hierarchy_source_t* source, const real_t* photon, const real_t* intensity,
                            const real_t* polarization, size_t count, real_t* intensity_dot, real_t* polarization_dot);

typedef struct {
  real_t intensity_quadrupole, polarization_quadrupole;
  real_t intensity_monopole;
} camb_21cm_hierarchy_sample_t;

/** Evolve the initially empty 21 cm radiation hierarchy on [first,last].
 * Supply one emission source and count ordinary photon multipoles per
 * history node. Photon rows are contiguous with ell varying fastest.
 * Output contains the quadrupoles needed for the Thomson scattering source.
 */
int camb_21cm_evolve_hierarchy(const cmb_history_t* history, const camb_21cm_hierarchy_source_t* sources,
                               const real_t* photon, size_t count, size_t first, size_t last, real_t k,
                               real_t polarization_closure, real_t step_scale, camb_21cm_hierarchy_sample_t* out);

/** Project CAMB's reionization E source from evolved 21 cm quadrupoles.
 * Samples are indexed by history node. The line hierarchy is zero before
 * first and samples extend to the observer. Returns an E transfer in mK.
 */
int camb_21cm_project_reionization_e(const cmb_history_t* history, const camb_21cm_hierarchy_sample_t* samples,
                                     size_t first, unsigned ell, real_t k, real_t* out);

/** Project the direct Thomson-scattered line intensity in millikelvin.
 * The samples start at first and extend to the observer.
 */
int camb_21cm_project_reionization_temperature(const cmb_history_t* history,
                                               const camb_21cm_hierarchy_sample_t* samples, size_t first, unsigned ell,
                                               real_t k, real_t* out);

/** Compute 21 cm auto spectra, or cross spectra when other is supplied,
 * for a named or coherent scalar condition. A NULL condition selects the
 * standard adiabatic mode. Output follows camb_21cm_gaussian_spectra.
 */
int camb_21cm_gaussian_spectra_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                       const struct camb_gaussian_window_t* window, size_t first, size_t last,
                                       const struct camb_gaussian_window_t* other, size_t other_first,
                                       size_t other_last, const int* ells, size_t ell_count, const real_t* k,
                                       const transfer_power_t* power, size_t k_count, real_t step_scale,
                                       unsigned line_terms, const camb_scalar_initial_condition_t* condition,
                                       camb_21cm_angular_power_t* out);

#endif
