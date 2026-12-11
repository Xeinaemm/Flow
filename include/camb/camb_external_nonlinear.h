#ifndef CAMB_EXTERNAL_NONLINEAR_H
#define CAMB_EXTERNAL_NONLINEAR_H

#include <helpers/real.h>
#include <stddef.h>

typedef struct camb_external_nonlinear_t camb_external_nonlinear_t;

/** Copy an external grid of nonlinear amplitude corrections.
 * @param kh Increasing wavenumbers in h/Mpc.
 * @param k_count Number of wavenumbers, at least two.
 * @param redshift Increasing redshifts.
 * @param z_count Number of redshifts, at least two.
 * @param ratio Values of sqrt(P_NL/P_L) in [redshift][k/h] order.
 * @return Owned grid to release with camb_external_nonlinear_free, or NULL on failure.
 */
camb_external_nonlinear_t* camb_external_nonlinear_create(const real_t* kh, size_t k_count, const real_t* redshift,
                                                          size_t z_count, const real_t* ratio);
/** Release a nonlinear ratio grid and its spline data.
 * @param grid Owned grid, or NULL.
 */
void camb_external_nonlinear_free(camb_external_nonlinear_t* grid);

/** Interpolate the bicubic amplitude ratio, clamping coordinates to the grid edges.
 * @param grid Borrowed nonlinear amplitude grid.
 * @param kh Wavenumber in h/Mpc.
 * @param redshift Nonnegative redshift of the requested epoch.
 * @param out Resulting dimensionless sqrt(P_NL/P_L).
 * @return Zero on success and nonzero on failure.
 */
int camb_external_nonlinear_ratio(const camb_external_nonlinear_t* grid, real_t kh, real_t redshift, real_t* out);

/** Apply the squared amplitude correction to linear power at one epoch.
 * @param grid Borrowed nonlinear amplitude grid.
 * @param h Reduced Hubble parameter H0 / (100 km/s/Mpc).
 * @param redshift Nonnegative redshift of the requested epoch.
 * @param k Wavenumbers in inverse Mpc.
 * @param linear Linear power at each wavenumber.
 * @param count Number of wavenumbers and powers.
 * @param nonlinear Corrected powers in the input units. May alias @p linear.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_external_nonlinear_power(const camb_external_nonlinear_t* grid, real_t h, real_t redshift, const real_t* k,
                                  const real_t* linear, size_t count, real_t* nonlinear);

/** Hash the grid dimensions, axes and amplitude ratios used by the solver.
 * @param grid Borrowed nonlinear amplitude grid.
 * @param out Caller-owned buffer for the 64 hexadecimal SHA-256 digits and terminating NUL.
 */
void camb_external_nonlinear_digest(const camb_external_nonlinear_t* grid, char out[65]);

#endif
