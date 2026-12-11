#ifndef CAMB_EXTERNAL_NONLINEAR_H
#define CAMB_EXTERNAL_NONLINEAR_H

#include <helpers/real.h>
#include <stddef.h>

typedef struct camb_external_nonlinear_t camb_external_nonlinear_t;

/** Copy increasing k/h and redshift axes and sqrt(P_NL/P_L) samples.
 * Samples are redshift-major with k/h contiguous. Both axes have at least
 * two nodes. Returns an owned grid, or NULL for invalid input or allocation
 * failure.
 */
camb_external_nonlinear_t* camb_external_nonlinear_create(const real_t* kh, size_t k_count, const real_t* redshift,
                                                          size_t z_count, const real_t* ratio);
void camb_external_nonlinear_free(camb_external_nonlinear_t* grid);

/** Evaluate the CAMB bicubic amplitude ratio, clamping to the grid edges.
 * The query wavenumber is in h/Mpc. Returns zero on success.
 */
int camb_external_nonlinear_ratio(const camb_external_nonlinear_t* grid, real_t kh, real_t redshift, real_t* out);

/** Apply the ratio squared to a row of linear power. Supply wavenumbers in
 * Mpc^-1 and h = H0 / 100. Input and output may be the same array.
 * On failure discard the output row.
 */
int camb_external_nonlinear_power(const camb_external_nonlinear_t* grid, real_t h, real_t redshift, const real_t* k,
                                  const real_t* linear, size_t count, real_t* nonlinear);

/** Hash the validated grid dimensions, axes and samples used by the solver. */
void camb_external_nonlinear_digest(const camb_external_nonlinear_t* grid, char out[65]);

#endif
