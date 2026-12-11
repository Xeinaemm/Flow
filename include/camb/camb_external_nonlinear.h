#ifndef CAMB_EXTERNAL_NONLINEAR_H
#define CAMB_EXTERNAL_NONLINEAR_H

#include <stddef.h>

typedef struct camb_external_nonlinear_t camb_external_nonlinear_t;

/** Copy increasing k/h and redshift axes and sqrt(P_NL/P_L) samples.
 * Samples are redshift-major with k/h contiguous. Both axes have at least
 * two nodes. Returns an owned grid, or NULL for invalid input or allocation
 * failure.
 */
camb_external_nonlinear_t *
camb_external_nonlinear_create(const double *kh, size_t k_count,
			       const double *redshift, size_t z_count,
			       const double *ratio);
void camb_external_nonlinear_free(camb_external_nonlinear_t *grid);

/** Evaluate the CAMB bicubic amplitude ratio, clamping to the grid edges.
 * The query wavenumber is in h/Mpc. Returns zero on success.
 */
int camb_external_nonlinear_ratio(const camb_external_nonlinear_t *grid,
				  double kh, double redshift, double *out);

/** Apply the ratio squared to a row of linear power. Supply wavenumbers in
 * Mpc^-1 and h = H0 / 100. Input and output may be the same array.
 * On failure discard the output row.
 */
int camb_external_nonlinear_power(const camb_external_nonlinear_t *grid,
				  double h, double redshift, const double *k,
				  const double *linear, size_t count,
				  double *nonlinear);

/** Hash the validated grid dimensions, axes and samples used by the solver. */
void camb_external_nonlinear_digest(const camb_external_nonlinear_t *grid,
				    char out[65]);

#endif
