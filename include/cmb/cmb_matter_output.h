#ifndef CMB_MATTER_OUTPUT_H
#define CMB_MATTER_OUTPUT_H

#include <camb/camb_angular_transfer.h>
#include <cmb/cmb.h>

/** Begin a matter power JSON object on stdout. The caller appends optional fields and closes the object.
 * @param options Cosmology, numerical settings and output options.
 * @param history Background and thermal history of the model.
 * @param redshift Nonnegative redshift of the requested epoch.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param linear Linear power in cubic Mpc for both solutions.
 * @param model Name selector for the nonlinear correction.
 * @param growth Optional nonlinear amplitude ratios for both solutions.
 * @param limit Upper wavenumber of the nonlinear calculation in inverse Mpc.
 * @return Zero on success, one if a rescaled power is nonfinite.
 */
int cmb_write_matter_mode(const cmb_options_t* options, const cmb_history_t* history, real_t redshift, real_t k,
                          const camb_matter_power_t* linear, camb_halofit_version_t model,
                          const camb_matter_amplitude_t* growth, real_t limit);
/** Print the finite-band rms on the refined and nested k grids.
 * @param k Physical wavenumbers in Mpc^-1.
 * @param linear Linear matter power spectra aligned with @p k.
 * @param count Number of modes in @p k and @p linear.
 * @param z Redshift of the output.
 * @param radius_h_mpc Top-hat radius in Mpc/h.
 * @param h Reduced Hubble parameter H0 / (100 km/s/Mpc).
 * @return Zero on success, or 1 on allocation or quadrature failure.
 */
int cmb_print_matter_sigma(const real_t* k, const camb_matter_power_t* linear, size_t count, real_t z,
                           real_t radius_h_mpc, real_t h);
/** Print the CAMB wavenumber and fourteen signed matter transfer columns as a JSON object fragment.
 * CAMB Transfer_GetTransfer uses k/h for the first column and divides
 * the signed amplitudes by the physical k^2, including all three metric potentials.
 * @param k Physical wavenumber in Mpc^-1.
 * @param h Reduced Hubble parameter H0 / (100 km/s/Mpc).
 * @param transfer Raw transfer at the requested epoch.
 * @param divisor Normalization divisor (1 for raw, k^2 for CAMB transfer units).
 */
void cmb_print_transfer_columns(real_t k, real_t h, const camb_matter_transfer_t* transfer, real_t divisor);
/** Sample the scalar primordial power of both solutions on the matter grid.
 * @param projection Scalar projection settings and optional analytic power law.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param axis Physical wavenumbers in inverse Mpc.
 * @param out Caller-owned array of axis->count dimensionless power pairs.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int cmb_sample_scalar_power(const cmb_c_projection_t* projection, const cmb_primordial_t* primordial,
                            const camb_axis_t* axis, transfer_power_t* out);

/** Print CAMB matter transfer, power, sigma, and optional interpolated JSONL rows.
 * @param options Solver and projection options (uses @c options->c_projection->transfer).
 * @param primordial Optional primordial table (NULL for analytic power law).
 * @param history Built background and thermal history.
 * @param output Computed transfer rows across requested redshifts and k axis.
 * @param initial Primordial scalar powers aligned with @c output->k.
 * @param band_count Number of requested explicit modes, excluding any nonlinear extension.
 * Zero selects the complete CAMB grid with its configured interpolation.
 * @return Zero on success, or 1 on failure or stdout error.
 */
int cmb_write_transfer_outputs(const cmb_options_t* options, const cmb_primordial_t* primordial,
                               const cmb_history_t* history, const camb_transfer_output_t* output,
                               const transfer_power_t* initial, size_t band_count);
#endif
