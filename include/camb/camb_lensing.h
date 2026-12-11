#ifndef CAMB_LENSING_H
#define CAMB_LENSING_H

#include <flow_real.h>
#include <camb/camb_spectra.h>

/** Fiducial dimensionless D_ell used for interpolation of scalar spectra.
 * Return zero outside the tabulated range. */
angular_power_t camb_unlensed_template(int ell);

/* CAMB curved-sky scalar correlation-function remapping. All rows are raw
 * C_l indexed directly by ell. The CMB input and output use the same units;
 * phi_phi is dimensionless. Scalar input BB must be zero. Supply the entire
 * input band, including a high-l margin above the requested output band.
 * The caller owns output[0..output_lmax] and discards it on error.
 * Arrays must not overlap. angular_steps=0 selects automatic full-sky sampling.
 */
int camb_lens_scalar(const angular_power_t *unlensed, const real_t *phi_phi,
		     int input_lmax, int output_lmax, size_t angular_steps,
		     angular_power_t *output);

/** As above, continuing the input through input_lmax + 650 using the
 * CAMB 1.6.6 high-L template, with independent CMB and potential anchors. */
int camb_lens_scalar_template(const angular_power_t *unlensed,
			      const real_t *phi_phi, int input_lmax,
			      int output_lmax, size_t angular_steps,
			      angular_power_t *output);

/** Use the CAMB 1.6.6 angle grid and high-L template at the given accuracy.
 * Set accurate_bb to one for a full angular integral or zero for CAMB's
 * default tapered interval and subsampled correlation sums. Units and
 * output ownership are the same as for camb_lens_scalar. */
int camb_lens_scalar_sampled(const angular_power_t *unlensed,
			     const real_t *phi_phi, int input_lmax,
			     int output_lmax, real_t accuracy, int accurate_bb,
			     angular_power_t *output);

#endif
