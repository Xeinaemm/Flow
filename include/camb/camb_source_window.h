#ifndef CAMB_SOURCE_WINDOW_H
#define CAMB_SOURCE_WINDOW_H

#include <camb/camb_scalar_evolution.h>
#include <camb/camb_windows.h>
#include <helpers/real.h>

/** Effective scales of a tabulated redshift selection for the angular grid. */
typedef struct {
  real_t redshift, sigma; /**< First maximum and narrowest feature width in redshift. */
  real_t high, low;       /**< Redshifts bounding the peak region, from early to late times. */
  real_t amplitude;       /**< Maximum tabulated density per unit redshift. */
} camb_window_scales_t;

/** Resolve CAMB's peak, width and edges of a tabulated distribution.
 * @param window Borrowed table of observed redshift densities.
 * @param scales Destination for the characteristic redshifts and peak density.
 * @return Zero for finite sampling scales or nonzero on invalid data.
 */
int camb_splined_window_scales(const CambSplinedWindow* window, camb_window_scales_t* scales);

/** Copy an observed redshift selection and optional redshift-dependent bias.
 * @param z Increasing nonnegative redshifts.
 * @param selection Nonnegative number densities with a positive peak.
 * @param bias_z Optional bias at each redshift.
 * @param count Number of redshift nodes, at least two.
 * @param constant_bias Bias used when @p bias_z is NULL.
 * @return A new window to release with camb_splined_window_free, or NULL on failure.
 */
CambSplinedWindow* camb_splined_window_create(const real_t* z, const real_t* selection, const real_t* bias_z,
                                              size_t count, real_t constant_bias);
/** Copy a selection and scale-dependent bias grid in CAMB order.
 * @param z Increasing nonnegative redshifts.
 * @param selection Nonnegative number densities with a positive peak.
 * @param z_count Number of redshifts, at least two.
 * @param k Increasing positive wavenumbers in inverse Mpc.
 * @param k_count Number of wavenumbers, at least two.
 * @param bias_zk Bias values in [k][z] order, with redshift varying fastest.
 * @return A new window to release with camb_splined_window_free, or NULL on failure.
 */
CambSplinedWindow* camb_splined_window_create_bias_grid(const real_t* z, const real_t* selection, size_t z_count,
                                                        const real_t* k, size_t k_count, const real_t* bias_zk);

/** Interpolate tracer bias. The Akima grid uses tangent extrapolation in wavenumber.
 * @param window Borrowed splined selection and bias data.
 * @param z Nonnegative redshift.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param bias Dimensionless tracer bias at the requested coordinates.
 * @return Zero on success and nonzero on failure.
 */
int camb_splined_window_bias(const CambSplinedWindow* window, real_t z, real_t k, real_t* bias);

/** Release the copied selection and any attached bias grid.
 * @param window Owned window to destroy, or NULL.
 */
void camb_splined_window_free(CambSplinedWindow* window);

/** Evaluate the selection at a redshift. Tabulated functions vanish outside their redshift interval.
 * @param window Borrowed splined selection and bias data.
 * @param z Nonnegative redshift.
 * @param selection Number density per unit redshift.
 * @param bias Optional tracer bias. Pass NULL for a scale-dependent bias grid.
 * @return Zero on success and nonzero on failure.
 */
int camb_splined_window_z(const CambSplinedWindow* window, real_t z, real_t* selection, real_t* bias);

/** Convert the redshift selection to a density per unit scale factor.
 * @param window Borrowed splined selection and bias data.
 * @param a Scale factor in (0, 1].
 * @param selection Converted number density.
 * @param bias Optional tracer bias. Pass NULL for a scale-dependent bias grid.
 * @return Zero on success and nonzero on failure.
 */
int camb_splined_window_a(const CambSplinedWindow* window, real_t a, real_t* selection, real_t* bias);

/** Evaluate the observed Gaussian redshift selection.
 * @param window Gaussian center and width.
 * @param z Nonnegative redshift.
 * @param out Number density per unit redshift.
 * @return Zero on success and nonzero on failure.
 */
int camb_gaussian_window_z(const camb_gaussian_window_t* window, real_t z, real_t* out);

/** Evaluate the Gaussian selection in scale factor.
 * @param window Gaussian center and width.
 * @param a Scale factor in (0, 1].
 * @param line_21cm Nonzero for a width in scale factor and CAMB's extra frequency factor a.
 * @param out Selection at the requested scale factor.
 * @return Zero on success and nonzero on failure.
 */
int camb_gaussian_window_a(const camb_gaussian_window_t* window, real_t a, int line_21cm, real_t* out);

/** Project the density contribution to number counts for one mode.
 * @param window Gaussian tracer selection and bias.
 * @param history Background and thermal grid used for the projection.
 * @param samples Scalar perturbations at each history node.
 * @param comoving_density_rate Optional comoving density evolution rate in inverse Mpc per history node, default zero.
 * @param ell Angular multipole.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param out Raw count transfer per unit primordial curvature.
 * @return Zero on success and nonzero on failure.
 */
int camb_gaussian_counts_density(const camb_gaussian_window_t* window, const cmb_history_t* history,
                                 const camb_scalar_sample_t* samples, const real_t* comoving_density_rate, unsigned ell,
                                 real_t k, real_t* out);

/** Contributions that may be added to the density term in a galaxy count transfer. */
enum {
  CAMB_COUNT_REDSHIFT_DISTORTION = 1,
  CAMB_COUNT_RADIAL_VELOCITY = 2,
  CAMB_COUNT_TIME_DELAY = 4,
  CAMB_COUNT_ISW = 8,
  CAMB_COUNT_POTENTIAL = 16,
  CAMB_COUNT_DOPPLER = 32,
  CAMB_COUNT_OMIT_DENSITY = 64,
};

/** Project flat-space number counts including selected relativistic terms.
 * @param window Gaussian tracer selection and bias.
 * @param history Background and thermal grid used for the projection.
 * @param samples Scalar perturbations at each history node.
 * @param comoving_density_rate Optional comoving density evolution rate in inverse Mpc per history node, default zero.
 * @param source_terms CAMB_COUNT flags, or zero for density only.
 * @param magnification_kernel Normalized count-window lensing kernel for magnification, otherwise NULL.
 * @param count_slope Count slope d log10(N) / dm.
 * @param ell Angular multipole, at least two for optional terms.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param out Raw count transfer per unit primordial curvature.
 * @return Zero on success and nonzero on failure.
 */
int camb_gaussian_counts_transfer(const camb_gaussian_window_t* window, const cmb_history_t* history,
                                  const camb_scalar_sample_t* samples, const real_t* comoving_density_rate,
                                  unsigned source_terms, const real_t* magnification_kernel, real_t count_slope,
                                  unsigned ell, real_t k, real_t* out);

/** Build the normalized flat-space lensing kernel. CAMB omits sources within 2 Mpc of the observer.
 * @param window Gaussian source selection.
 * @param history Background and thermal grid used for the projection.
 * @param kernel Caller-owned history->count kernel values in inverse Mpc.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_gaussian_lensing_kernel(const camb_gaussian_window_t* window, const cmb_history_t* history, real_t* kernel);

/** Project minus twice the Weyl potential against a precomputed lensing kernel.
 * @param history Background and thermal grid used for the projection.
 * @param kernel Normalized kernel in inverse Mpc, one value per history node.
 * @param samples Scalar perturbations at each history node.
 * @param ell Angular multipole.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param out Dimensionless lensing potential transfer.
 * @return Zero on success and nonzero on failure.
 */
int camb_window_lensing_transfer(const cmb_history_t* history, const real_t* kernel,
                                 const camb_scalar_sample_t* samples, unsigned ell, real_t k, real_t* out);

/** Dimensionless count and lensing potential auto- and cross-spectra. */
typedef struct {
  real_t counts_counts, potential_potential, counts_potential;
} camb_window_angular_power_t;

/** Paired angular window spectra and their sensitivity to the wavenumber grid. */
typedef struct {
  camb_window_angular_power_t lqc, gr;
  real_t grid_change, gr_grid_change;
} camb_window_spectrum_t;

/** Project paired count-density and lensing potential power on a common finite band.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal grid used for the projection.
 * @param counts Tracer selection and bias.
 * @param lensing Weak lensing source distribution.
 * @param comoving_density_rate Optional comoving density evolution rate in inverse Mpc per history node, default zero.
 * @param ells Strictly increasing angular multipoles.
 * @param ell_count Number of requested multipoles.
 * @param k Increasing comoving wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k. Tensor columns are ignored.
 * @param k_count Odd number of wavenumbers, at least three.
 * @param step_scale Relative integration step size in (0, 1].
 * @param out Caller-owned array of @p ell_count dimensionless spectra.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_gaussian_window_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                 const camb_gaussian_window_t* counts, const camb_gaussian_window_t* lensing,
                                 const real_t* comoving_density_rate, const int* ells, size_t ell_count,
                                 const real_t* k, const transfer_power_t* power, size_t k_count, real_t step_scale,
                                 camb_window_spectrum_t* out);

/** Project Gaussian windows with optional count contributions.
 * Magnification uses the count sample's own normalized lensing kernel.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal grid used for the projection.
 * @param counts Tracer selection and bias.
 * @param lensing Weak lensing source distribution.
 * @param terms Count contributions, or NULL for density only with zero comoving evolution.
 * @param ells Strictly increasing angular multipoles.
 * @param ell_count Number of requested multipoles.
 * @param k Increasing comoving wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k. Tensor columns are ignored.
 * @param k_count Odd number of wavenumbers, at least three.
 * @param step_scale Relative integration step size in (0, 1].
 * @param out Caller-owned array of @p ell_count dimensionless spectra.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_gaussian_window_spectra_with_counts(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                             const camb_gaussian_window_t* counts,
                                             const camb_gaussian_window_t* lensing, const camb_count_terms_t* terms,
                                             const int* ells, size_t ell_count, const real_t* k,
                                             const transfer_power_t* power, size_t k_count, real_t step_scale,
                                             camb_window_spectrum_t* out);

/** Select exactly one window representation for each projected sample. */
typedef struct camb_source_window_t {
  const camb_gaussian_window_t* gaussian;
  const CambSplinedWindow* splined;
} camb_source_window_t;

/** Project Gaussian or splined windows with adiabatic initial conditions.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal grid used for the projection.
 * @param counts Tracer selection and bias.
 * @param lensing Weak lensing source distribution.
 * @param terms Count contributions, or NULL for density only with zero comoving evolution.
 * @param ells Strictly increasing angular multipoles.
 * @param ell_count Number of requested multipoles.
 * @param k Increasing comoving wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k. Tensor columns are ignored.
 * @param k_count Odd number of wavenumbers, at least three.
 * @param step_scale Relative integration step size in (0, 1].
 * @param out Caller-owned array of @p ell_count dimensionless spectra.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_source_window_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               camb_source_window_t counts, camb_source_window_t lensing,
                               const camb_count_terms_t* terms, const int* ells, size_t ell_count, const real_t* k,
                               const transfer_power_t* power, size_t k_count, real_t step_scale,
                               camb_window_spectrum_t* out);

/** Project source windows from a named or coherent scalar initial condition.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal grid used for the projection.
 * @param counts Tracer selection and bias.
 * @param lensing Weak lensing source distribution.
 * @param terms Count contributions, or NULL for density only with zero comoving evolution.
 * @param ells Strictly increasing angular multipoles.
 * @param ell_count Number of requested multipoles.
 * @param k Increasing comoving wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k. Tensor columns are ignored.
 * @param k_count Odd number of wavenumbers, at least three.
 * @param step_scale Relative integration step size in (0, 1].
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param out Caller-owned array of @p ell_count dimensionless spectra.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_source_window_spectra_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                       camb_source_window_t counts, camb_source_window_t lensing,
                                       const camb_count_terms_t* terms, const int* ells, size_t ell_count,
                                       const real_t* k, const transfer_power_t* power, size_t k_count,
                                       real_t step_scale, const camb_scalar_initial_condition_t* condition,
                                       camb_window_spectrum_t* out);

#endif
