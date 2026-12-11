#ifndef CAMB_RECFAST_H
#define CAMB_RECFAST_H

#include <helpers/real.h>
#include <late_model.h>

/** RECFAST_Heswitch from CAMB. Triplet-only refers to which channel
 * receives the neutral-hydrogen continuum escape correction.
 */
typedef enum {
  CAMB_HE_PEEBLES,
  CAMB_HE_SINGLET,
  CAMB_HE_SINGLET_CONTINUUM,
  CAMB_HE_TRIPLET,
  CAMB_HE_TRIPLET_CONTINUUM,
  CAMB_HE_BOTH_SINGLET_CONTINUUM,
  CAMB_HE_BOTH_CONTINUUM
} camb_recfast_helium_t;

/** Hydrogen and helium switches, rate multipliers and Gaussian correction parameters. */
typedef struct {
  int redshift_samples;       /**< Number of uniform redshift intervals, RECFAST_nz. */
  int helium_rate_correction; /**< Apply the calibrated He I rate correction. */
  int hydrogen_correction;    /**< RECFAST_Hswitch. */
  camb_recfast_helium_t helium_switch;
  real_t hydrogen_fudge;                    /**< INI convention, before the Hswitch offset. */
  real_t helium_fudge;                      /**< Singlet hydrogen continuum exponent. */
  real_t amplitude[2], center[2], width[2]; /**< Gaussian fits in log(T/T0). */
  int spin_temperature;                     /**< Tabulate the hydrogen spin temperature with the residual gas. */
} camb_recfast_options_t;

/** Construct the CAMB INI defaults for RECFAST.
 * @return A complete recombination configuration by value.
 */
camb_recfast_options_t camb_recfast_defaults(void);
/** Check switch ranges, rate coefficients and Gaussian corrections.
 * @param options RECFAST settings to validate.
 * @return Nonzero when valid, zero otherwise.
 */
int camb_recfast_options_valid(const camb_recfast_options_t* options);

/** Photon decoupling and baryon drag redshifts and diffusion wavenumber in inverse Mpc. */
typedef struct {
  real_t z_star, z_drag; /**< Unit Thomson and baryon drag depths. */
  real_t k_d_mpc_inv;    /**< Photon diffusion wavenumber at z_star. */
} camb_recfast_epochs_t;

typedef struct camb_recfast_opacity camb_recfast_opacity_t;

/** Compute pre-reionization thermodynamics and optionally retain the electron and temperature splines.
 * @param model Late-time background model.
 * @param helium_y Primordial helium mass fraction.
 * @param options RECFAST configuration, or NULL for camb_recfast_defaults.
 * @param a Increasing scale factors ending at one.
 * @param count Number of scale factors.
 * @param background Optional background points supplying conformal times on the same axis.
 * @param out Caller-owned array of @p count thermodynamic samples.
 * @param epochs Optional output for characteristic epochs and scales.
 * @param opacity Optional destination for an owned profile. Release with camb_recfast_opacity_free.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_recfast_with_opacity(const late_model_t* model, real_t helium_y, const camb_recfast_options_t* options,
                              const real_t* a, size_t count, const late_point_t* background, thermo_point_t* out,
                              camb_recfast_epochs_t* epochs, camb_recfast_opacity_t** opacity);

/** Interpolate the pre-reionization gas state on the original RECFAST redshift grid.
 * @param profile Borrowed RECFAST profile.
 * @param a Scale factor in (0, 1].
 * @param xe Free electrons per hydrogen nucleus.
 * @param temperature_k Baryon temperature in kelvin.
 * @return Zero on success and nonzero on failure.
 */
int camb_recfast_gas_at(const camb_recfast_opacity_t* profile, real_t a, real_t* xe, real_t* temperature_k);

/** Locate the end of Saha equilibrium on the residual ionization grid.
 * @param profile Unmodified RECFAST table without late reionization.
 * @return Scale factor of the last row above the perturbation threshold, or NaN if absent.
 */
real_t camb_recfast_saha_end(const camb_recfast_opacity_t* profile);

/** Interpolate the pre-reionization Thomson scattering rate.
 * @param opacity Borrowed RECFAST profile.
 * @param a Scale factor in (0, 1].
 * @return Opacity in inverse Mpc, or NaN on invalid input.
 */
real_t camb_recfast_opacity_at(const camb_recfast_opacity_t* opacity, real_t a);
/** Interpolate the equilibrium 21 cm spin temperature on the RECFAST redshift axis.
 * @param profile Borrowed profile prepared with spin_temperature enabled.
 * @param a Scale factor in (0, 1]. Redshifts above the table use the hottest knot.
 * @return Spin temperature in kelvin, or NaN for invalid inputs or missing data.
 */
real_t camb_recfast_spin_at(const camb_recfast_opacity_t* profile, real_t a);

/** Release the splines retained by camb_recfast_with_opacity.
 * @param opacity Owned profile, or NULL.
 */
void camb_recfast_opacity_free(camb_recfast_opacity_t* opacity);

/** Evaluate RECFAST before reionization and optionally find characteristic epochs.
 * @param model Late-time background model.
 * @param helium_y Primordial helium mass fraction.
 * @param options RECFAST configuration, or NULL for camb_recfast_defaults.
 * @param a Increasing scale factors ending at one.
 * @param count Number of scale factors.
 * @param background Optional background points supplying conformal times on the same axis.
 * @param out Caller-owned array of @p count thermodynamic samples.
 * @param epochs Optional output for characteristic epochs and scales.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_recfast_calculate(const late_model_t* model, real_t helium_y, const camb_recfast_options_t* options,
                           const real_t* a, size_t count, const late_point_t* background, thermo_point_t* out,
                           camb_recfast_epochs_t* epochs);

/** Compute the pre-reionization history without evaluating decoupling and diffusion scales.
 * @param model Late-time background model.
 * @param helium_y Primordial helium mass fraction.
 * @param options RECFAST configuration, or NULL for camb_recfast_defaults.
 * @param a Increasing scale factors ending at one.
 * @param count Number of scale factors.
 * @param background Optional background points supplying conformal times on the same axis.
 * @param out Caller-owned array of @p count thermodynamic samples.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_recfast_history(const late_model_t* model, real_t helium_y, const camb_recfast_options_t* options,
                         const real_t* a, size_t count, const late_point_t* background, thermo_point_t* out);

#endif
