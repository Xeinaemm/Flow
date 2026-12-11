#ifndef CAMB_LENSING_H
#define CAMB_LENSING_H

#include <angular_transfer.h>

/* CAMB curved-sky scalar correlation-function remapping. All rows are raw
 * C_l indexed directly by ell. The CMB input and output use the same units;
 * phi_phi is dimensionless. Scalar input BB must be zero. Supply the entire
 * input band, including a high-l margin above the requested output band.
 * The caller owns output[0..output_lmax] and discards it on error.
 * Arrays must not overlap. angular_steps=0 selects automatic full-sky sampling.
 */
int camb_lens_scalar(const angular_power_t *unlensed, const double *phi_phi,
		     int input_lmax, int output_lmax, size_t angular_steps,
		     angular_power_t *output);

#endif
