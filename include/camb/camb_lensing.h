#ifndef CAMB_LENSING_H
#define CAMB_LENSING_H

#include <camb/camb_spectra.h>
#include <helpers/real.h>

/** Fiducial dimensionless D_ell used for interpolation of scalar spectra.
 * Return zero outside the tabulated range. */
angular_power_t camb_unlensed_template(int ell);

/** A zero accuracy selects a full-sky quadrature with the requested
 * number of steps (zero for automatic). Positive accuracy selects the
 * CAMB sampling prescription including the high-ell template. */
typedef struct {
  size_t angular_steps;
  unsigned workers;
  int use_template, accurate_bb;
  real_t accuracy;
} camb_lensing_options_t;

/** Remap a CMB band. Fixed angular blocks make results independent of the
 * worker count. Array layout and ownership match camb_lens_scalar. */
int camb_lens_scalar_parallel(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                              camb_lensing_options_t options, angular_power_t* output);

/* CAMB curved-sky scalar correlation-function remapping. All rows are raw
 * C_l indexed directly by ell. The CMB input and output use the same units;
 * phi_phi is dimensionless. Scalar input BB must be zero. Supply the entire
 * input band, including a high-l margin above the requested output band.
 * The caller owns output[0..output_lmax] and discards it on error.
 * Arrays must not overlap. angular_steps=0 selects automatic full-sky sampling.
 */
int camb_lens_scalar(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                     size_t angular_steps, angular_power_t* output);

/** As above, extending up to 650 multipoles (at most ell = 8000) with the
 * CAMB 1.6.6 high-L template, with independent CMB and potential anchors. */
int camb_lens_scalar_template(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                              size_t angular_steps, angular_power_t* output);

/** Use the CAMB 1.6.6 angle grid and high-L template at the given accuracy.
 * Set accurate_bb to one for a full angular integral or zero for CAMB's
 * default tapered interval and subsampled correlation sums. Units and
 * output ownership are the same as for camb_lens_scalar. */
int camb_lens_scalar_sampled(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                             real_t accuracy, int accurate_bb, angular_power_t* output);

#endif
