#ifndef CAMB_HMCODE_H
#define CAMB_HMCODE_H

#include <camb/camb_halofit.h>
#include <camb/camb_initial_power.h>
#include <constants.h>
#include <helpers/real.h>

/** Linear spherical-collapse threshold and nonlinear virial overdensity. */
typedef struct {
  real_t linear_threshold;
  real_t virial_overdensity;
} camb_hmcode_collapse_t;

/** Evaluate the Mead (2017) spherical-collapse fits used by HMcode 2020.
 * @param a Scale factor normalized to one today.
 * @param growth Growing mode normalized to a during matter domination.
 * @param accumulated_growth Integral of the growing mode over log(a).
 * @param omega_m Matter density fraction at the requested epoch.
 * @param neutrino_fraction Present massive-neutrino fraction of total matter.
 * @param out Dimensionless collapse threshold and virial overdensity.
 * @return Zero on success, one on failure with @p out unchanged.
 */
int camb_hmcode_collapse(real_t a, real_t growth, real_t accumulated_growth, real_t omega_m, real_t neutrino_fraction,
                         camb_hmcode_collapse_t* out);

/** Growing mode, integral over log scale factor and instantaneous matter fraction. */
typedef struct {
  real_t growth;
  real_t accumulated_growth;
  real_t omega_m;
} camb_hmcode_growth_t;

/** Evolve the scale-independent total-matter mode with the CPL expansion history.
 * @param model Background fractions and target scale factor in [1e-4, 1].
 * @param out Dimensionless growth and accumulated growth at the target epoch.
 * @return Zero on success, one on failure with @p out unchanged.
 */
int camb_hmcode_growth(const camb_halofit_cosmology_t* model, camb_hmcode_growth_t* out);

/** Fourier transform a truncated NFW halo profile.
 * @param kr Wavenumber times virial radius.
 * @param concentration Ratio of virial radius to scale radius.
 * @return Mass-normalized transform, or NaN on invalid input.
 */
real_t camb_hmcode_nfw_window(real_t kr, real_t concentration);

/** Evaluate CAMB's Sheth–Tormen mass function.
 * @param nu Positive collapse threshold divided by rms density contrast.
 * @return Mass density per unit peak height, or NaN on invalid input.
 */
real_t camb_hmcode_mass_function(real_t nu);

/** One halo mass in solar masses/h, virial radius in Mpc/h, peak height and concentration. */
typedef struct {
  real_t peak_height;
  real_t mass;
  real_t virial_radius;
  real_t concentration;
} camb_hmcode_halo_t;

/** Halo model calibration and optional feedback prescription. */
typedef enum {
  CAMB_HMCODE_VANILLA,
  CAMB_HMCODE_2015,
  CAMB_HMCODE_2016,
  CAMB_HMCODE_2020,
  CAMB_HMCODE_FEEDBACK_BASELINE,
  CAMB_HMCODE_FEEDBACK
} camb_hmcode_variant_t;

/** Density, halo profile, damping and gas parameters for the one-halo integral. */
typedef struct {
  camb_hmcode_variant_t variant;
  real_t mean_density;
  real_t bloating;
  real_t damping_k;
  real_t neutrino_fraction;
  real_t baryon_fraction;
  real_t redshift;
  real_t log_agn_temperature;
} camb_hmcode_one_halo_t;

/** Integrate the one-halo contribution on an ordered peak-height grid.
 * The 2020 feedback fit uses the baryon fraction of total matter and log10(AGN temperature/K).
 * @param model Fit parameters, mean density and damping wavenumber in h/Mpc.
 * @param halo Increasing peak heights with masses in solar masses/h and radii in Mpc/h.
 * @param count Number of halo samples.
 * @param k Comoving wavenumber in h/Mpc.
 * @return Dimensionless one-halo power, or NaN on invalid input.
 */
real_t camb_hmcode_one_halo(const camb_hmcode_one_halo_t* model, const camb_hmcode_halo_t* halo, size_t count,
                            real_t k);

/** Density and displacement moments and effective tilt used to combine halo power terms. */
typedef struct {
  real_t sigma8;
  real_t sigma8_cold;
  real_t displacement;
  real_t displacement_100;
  real_t effective_index;
} camb_hmcode_power_moments_t;

/** Combine the one-halo and damped two-halo terms.
 * @param variant HMcode fitting prescription.
 * @param moments Density moments and displacements in Mpc/h.
 * @param k Comoving wavenumber in h/Mpc.
 * @param linear Dimensionless linear power at this epoch.
 * @param wiggle Signed acoustic part of the linear power.
 * @param one_halo Dimensionless one-halo power.
 * @return Dimensionless total power, or NaN on invalid input.
 */
real_t camb_hmcode_halo_power(camb_hmcode_variant_t variant, const camb_hmcode_power_moments_t* moments, real_t k,
                              real_t linear, real_t wiggle, real_t one_halo);

/** Rms top-hat density contrast and local effective spectral index. */
typedef struct {
  real_t rms;
  real_t effective_index;
} camb_hmcode_variance_t;

/** Evaluate the top-hat density variance and local spectral index.
 * @param power Linear power in (Mpc/h)³ at wavenumbers in h/Mpc.
 * @param radius Top-hat radius in Mpc/h.
 * @param out Density rms and effective index.
 * @return Zero on success, one on invalid data or failed convergence with @p out unchanged.
 */
int camb_hmcode_variance(const camb_power_table_t* power, real_t radius, camb_hmcode_variance_t* out);

/** Evaluate the one-dimensional rms displacement.
 * @param power Linear power in (Mpc/h)³ at wavenumbers in h/Mpc.
 * @param radius Filter radius in Mpc/h, or zero to omit smoothing.
 * @param out Rms displacement in Mpc/h.
 * @return Zero on success, one on invalid data or failed convergence.
 */
int camb_hmcode_displacement(const camb_power_table_t* power, real_t radius, real_t* out);

/** Build the logarithmic halo mass grid for the selected epoch and HMcode fit.
 * @param model Cosmological parameters, target epoch and feedback settings.
 * @param variant HMcode fitting prescription.
 * @param cold_power Linear cold-component power in (Mpc/h)³ at wavenumbers in h/Mpc.
 * @param sigma8 Total-matter rms at 8 Mpc/h for older fits.
 * @param baryon_concentration Positive concentration amplitude for older fits.
 * @param log_agn_temperature Base-ten logarithm of AGN temperature in kelvin for the feedback numerator.
 * @param halo Caller-owned array of CAMB_HMCODE_HALO_GRID_COUNT halo samples.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_hmcode_halo_table(const camb_halofit_cosmology_t* model, camb_hmcode_variant_t variant,
                           const camb_power_table_t* cold_power, real_t sigma8, real_t baryon_concentration,
                           real_t log_agn_temperature, camb_hmcode_halo_t halo[CAMB_HMCODE_HALO_GRID_COUNT]);

/** Signed dimensionless acoustic residual on HMcode's logarithmic wavenumber grid. */
typedef struct {
  real_t residual[CAMB_HMCODE_WIGGLE_GRID_COUNT];
} camb_hmcode_wiggles_t;

/** Extract the acoustic residual of the linear total-matter spectrum.
 * @param power Linear power in (Mpc/h)³ at wavenumbers in h/Mpc.
 * @param h Reduced Hubble parameter H0 / (100 km/s/Mpc).
 * @param omega_m Present matter density fraction.
 * @param omega_b Present baryon density fraction.
 * @param temperature Present CMB temperature in kelvin.
 * @param scalar_index Primordial scalar spectral index.
 * @param out Signed dimensionless acoustic residual on the HMcode grid.
 * @return Zero on success, one on failure with @p out unchanged.
 */
int camb_hmcode_wiggles(const camb_power_table_t* power, real_t h, real_t omega_m, real_t omega_b, real_t temperature,
                        real_t scalar_index, camb_hmcode_wiggles_t* out);

/** Interpolate the acoustic residual in log wavenumber.
 * @param wiggles Acoustic residual from camb_hmcode_wiggles.
 * @param k Comoving wavenumber in h/Mpc.
 * @return Signed dimensionless residual, zero outside the grid or NaN on invalid input.
 */
real_t camb_hmcode_wiggle_at(const camb_hmcode_wiggles_t* wiggles, real_t k);

/** Rebin linear matter power on HMcode's logarithmic grid and infer cold power with the EH99 fit.
 * Free both returned tables with camb_power_table_free.
 * @param model Cosmological parameters, target epoch and feedback settings.
 * @param massive_species Number of massive neutrino species.
 * @param temperature Present CMB temperature in kelvin.
 * @param input Total power at the model epoch, permitting continuation below @p minimum_k.
 * @param minimum_k Physical lower limit of the input band in h/Mpc.
 * @param total Owned table of total power in (Mpc/h)³.
 * @param cold Owned table of cold power in (Mpc/h)³.
 * @return Zero on success, one on failure with both output pointers unchanged.
 */
int camb_hmcode_rebin(const camb_halofit_cosmology_t* model, unsigned massive_species, real_t temperature,
                      const camb_power_table_t* input, real_t minimum_k, camb_power_table_t** total,
                      camb_power_table_t** cold);

/** Compute nonlinear amplitude ratios for one epoch using feedback parameters from the model.
 * @param model Cosmological parameters, target epoch and feedback settings.
 * @param variant HMcode fitting prescription.
 * @param baryon_fraction Ratio of baryons to total matter.
 * @param temperature Present CMB temperature in kelvin.
 * @param scalar_index Primordial scalar spectral index.
 * @param total_power Linear total matter power in (Mpc/h)³ at wavenumbers in h/Mpc.
 * @param cold_power Linear cold-component power in (Mpc/h)³ at wavenumbers in h/Mpc.
 * @param k Wavenumbers to evaluate in h/Mpc.
 * @param count Number of requested modes.
 * @param ratios Caller-owned array of @p count values of sqrt(P_NL/P_L).
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_hmcode_ratios(const camb_halofit_cosmology_t* model, camb_hmcode_variant_t variant, real_t baryon_fraction,
                       real_t temperature, real_t scalar_index, const camb_power_table_t* total_power,
                       const camb_power_table_t* cold_power, const real_t* k, size_t count, real_t* ratios);

#endif
