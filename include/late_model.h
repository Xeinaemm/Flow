#ifndef LATE_MODEL_H
#define LATE_MODEL_H

/* Internal expansion model shared by the background and rate solver. */
#include <camb/camb_dark_energy.h>
#include <camb/camb_neutrino.h>
#include <constants.h>
#include <helpers/real.h>
#include <late_background.h>

/** Derived expansion parameters and thermal neutrino masses shared by background evaluations. */
typedef struct {
  late_cosmology_t c;
  late_summary_t s;
  real_t omega_m, omega_curvature;
  camb_neutrino_partition_t neutrinos;
  real_t mass_ratio[CAMB_MAX_NU_STATES];
  real_t relativistic_density[CAMB_MAX_NU_STATES];
  camb_dark_energy_t dark_energy;
} late_model_t;

/** Initialize a flat Lambda-CDM expansion model with CAMB's default single massive species.
 * @param c Late cosmology parameters.
 * @param size Expected byte size of `*c` (`sizeof(late_cosmology_t)`).
 * @param model Output expansion model.
 * @return 0 on success, 1 on failure.
 */
int late_model_init(const late_cosmology_t* c, size_t size, late_model_t* model);
/** Initialize a curved CPL expansion model using CAMB's default single massive species.
 * @param c Late cosmology parameters.
 * @param size Expected byte size of `*c` (`sizeof(late_cosmology_t)`).
 * @param omk Present curvature density fraction.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param model Output expansion model.
 * @return 0 on success, 1 on invalid input or initialization failure.
 */
int late_model_init_curved(const late_cosmology_t* c, size_t size, real_t omk, real_t w0, real_t wa,
                           late_model_t* model);
/** Borrow the already resolved model from the same CMB history. The caller
 * retains that history until the last background evaluation.
 * @param c Late cosmology parameters.
 * @param size Expected byte size of `*c` (`sizeof(late_cosmology_t)`).
 * @param omk Present curvature density fraction.
 * @param settings Neutrino mass-partition settings.
 * @param resolved Borrowed resolved dark-energy model.
 * @param model Output expansion model.
 * @return 0 on success, 1 on invalid input or density failure.
 */
int late_model_init_resolved(const late_cosmology_t* c, size_t size, real_t omk, camb_neutrino_settings_t settings,
                             const camb_dark_energy_t* resolved, late_model_t* model);
/** Initialize an expansion model with explicit neutrino and dark-energy options.
 * For quintessence, release `model->dark_energy` after use or transfer ownership to a `cmb_history_t`.
 * Other variants have no owned allocations.
 * @param c Late cosmology parameters.
 * @param size Expected byte size of `*c` (`sizeof(late_cosmology_t)`).
 * @param omk Present curvature density fraction.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param settings Neutrino mass-partition settings.
 * @param dark_energy Optional dark-energy options, or NULL for default fluid/PPF CPL.
 * @param model Output expansion model.
 * @return 0 on success, 1 on invalid input or dark-energy initialization failure.
 */
int late_model_init_neutrinos(const late_cosmology_t* c, size_t size, real_t omk, real_t w0, real_t wa,
                              camb_neutrino_settings_t settings, const camb_dark_energy_options_t* dark_energy,
                              late_model_t* model);
/** Evaluate background observables on `a` using an initialized expansion model.
 * Caller owns arrays and must discard `out` on failure; `*summary` is written only on success.
 * @param model Initialized expansion model.
 * @param omk Present curvature density fraction.
 * @param a Strictly increasing scale-factor grid in `[minimum_scale_factor, 1]` ending at 1.
 * @param n Number of grid nodes.
 * @param summary Output present-day density summary.
 * @param out Caller-owned background point array of length `n`.
 * @return 0 on success, 1 on failure.
 */
int late_model_background(const late_model_t* model, real_t omk, const real_t* a, size_t n, late_summary_t* summary,
                          late_point_t* out);
/** Compute CAMB's CosmoMC acoustic scale approximation from an initialized model.
 * Uses the Hu-Sugiyama decoupling fit. Failure leaves theta unchanged.
 * @param model Initialized expansion model with positive `omega_b`.
 * @param omk Present curvature density fraction.
 * @param theta Output acoustic angle in radians.
 * @return 0 on success, 1 on failure.
 */
int late_model_cosmomc_theta(const late_model_t* model, real_t omk, real_t* theta);
/** Evaluate CAMB's expansion and distance quantities at `z >= 0` using an initialized model.
 * Failure leaves out unchanged.
 * @param model Initialized expansion model.
 * @param omk Present curvature density fraction.
 * @param z Nonnegative redshift.
 * @param out Output distances structure.
 * @return 0 on success, 1 on failure.
 */
int late_model_distances(const late_model_t* model, real_t omk, real_t z, camb_background_distances_t* out);
/** Compute matter-radiation equality quantities from an initialized expansion model.
 * Counts all neutrino species at their relativistic densities. Failure leaves out unchanged.
 * @param model Initialized expansion model with positive `omega_m`.
 * @param out Output equality epoch, horizon wavenumber, conformal time, and sound horizon.
 * @return 0 on success, 1 on failure.
 */
int late_model_equality(const late_model_t* model, camb_matter_radiation_equality_t* out);
/** Solve for H0 in [10, 100] km/s/Mpc matching CosmoMC theta with custom neutrino and dark-energy models.
 * Failure leaves hubble unchanged.
 * @param c Base cosmology parameters.
 * @param omk Present curvature density fraction.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param settings Neutrino mass-partition settings.
 * @param dark_energy Optional dark-energy options, or NULL.
 * @param theta Target CosmoMC acoustic angle in radians.
 * @param hubble Output H0 in km/s/Mpc.
 * @return 0 on success, 1 on failure.
 */
int late_hubble_from_cosmomc_theta(const late_cosmology_t* c, real_t omk, real_t w0, real_t wa,
                                   camb_neutrino_settings_t settings, const camb_dark_energy_options_t* dark_energy,
                                   real_t theta, real_t* hubble);
/** Validate a scale-factor grid for late background and thermodynamics routines.
 * Requires `2 <= n <= BACKGROUND_MAX_NODES`, strictly increasing values in
 * `[BACKGROUND_MINIMUM_SCALE_FACTOR, 1]`, and `a[n - 1] == 1`.
 * @param a Scale-factor array.
 * @param count Number of elements in `a`.
 * @return 1 if invalid, 0 if valid.
 */
int late_axis_invalid(const real_t* a, size_t count);
/** Conformal distance derivative `d eta / da` in Mpc.
 * @param model Initialized expansion model.
 * @param a Scale factor.
 * @return Derivative `d eta / da` in Mpc.
 */
real_t late_deta_da(const late_model_t* model, real_t a);
/** Evaluate the physical Hubble expansion rate H(a) in inverse seconds.
 * @param model Initialized expansion model.
 * @param a Positive scale factor.
 * @return Hubble rate H(a) in s^-1.
 */
real_t late_hubble_s(const late_model_t* model, real_t a);
/** Use a matching background for conformal-time integration when available.
 * Pass NULL to integrate directly in scale factor.
 * @param model Initialized expansion model.
 * @param helium_y Helium mass fraction in `[0, BACKGROUND_MAX_HELIUM_Y]`.
 * @param a Strictly increasing scale-factor grid ending at 1.
 * @param xe Free-electron fraction `n_e / n_H` at each node.
 * @param tb Positive baryon temperature in K at each node.
 * @param count Number of grid nodes.
 * @param background Optional matching background array of length `count`, or NULL.
 * @param out Caller-owned thermodynamics output array of length `count`.
 * @return 0 on success, 1 on invalid input or non-finite optical depth/visibility.
 */
int camb_late_thermodynamics_model(const late_model_t* model, real_t helium_y, const real_t* a, const real_t* xe,
                                   const real_t* tb, size_t count, const late_point_t* background, thermo_point_t* out);

/** Find H0 in [10, 100] km/s/Mpc matching a target acoustic angle.
 * Publishes `*hubble` only on success.
 * @param evaluate Callback computing angle in radians for a trial H0; returns 0 on success.
 * @param context Opaque context pointer passed to `evaluate`.
 * @param theta Positive finite target angle in radians.
 * @param hubble Output Hubble constant H0 in km/s/Mpc.
 * @return 0 on success, 1 if unbracketed, invalid, or evaluation fails.
 */
int camb_hubble_from_angle(int (*evaluate)(const void*, real_t, real_t*), const void* context, real_t theta,
                           real_t* hubble);

#endif
