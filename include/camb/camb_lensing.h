#ifndef CAMB_LENSING_H
#define CAMB_LENSING_H

#include <camb/camb_lensing_method.h>
#include <camb/camb_sampling.h>
#include <camb/camb_spectra.h>
#include <helpers/real.h>

/** Fiducial dimensionless D_ell used for interpolation of scalar spectra.
 * Return zero outside the tabulated range.
 * @param ell Multipole order.
 * @return Tabulated TT, EE, and TE values, or zero outside the supported range.
 */
angular_power_t camb_unlensed_template(int ell);

/** Remapping method and angular quadrature. Curved-sky calculations with
 * positive accuracy use CAMB's high-order extension. At zero accuracy they
 * use angular_steps, with zero selecting automatic full-sky quadrature.
 * Flat-sky calculations use their own angle grid, with zero accuracy
 * selecting the unit boost. The first-order harmonic method uses the
 * projection's sampled orders. Neither alternate method uses a template
 * or an explicit angular step count. */
typedef struct {
  size_t angular_steps;
  unsigned workers;
  int use_template, accurate_bb;
  real_t accuracy;
  const camb_sampling_t* harmonic_grid; /**< Borrowed scalar grid, or NULL for flat geometry and standard sampling. */
  camb_lensing_method_t method;         /**< Zero selects the curved-sky correlation calculation. */
} camb_lensing_options_t;

/** Remap a CMB band. Fixed angular blocks make results independent of the
 * worker count. Array layout and ownership match camb_lens_scalar.
 * @param unlensed Input unlensed spectra [0..input_lmax].
 * @param phi_phi Input dimensionless lensing potential spectrum [0..input_lmax].
 * @param input_lmax Maximum input multipole (at most ANGULAR_GRID_MAX_ELL).
 * @param output_lmax Maximum output order, at most input_lmax and within the sampled endpoint for harmonic lensing.
 * @param options Method, quadrature, template, accurate_bb and worker settings.
 * @param output Writable lensed spectra [0..output_lmax].
 * @return Zero on success, one on failure.
 */
int camb_lens_scalar_parallel(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                              camb_lensing_options_t options, angular_power_t* output);

/** Compute the eight flat-sky lensed gradient spectra for a supplied potential.
 * The angular range is always full and the input spectra are never extended.
 * Supply enough primary multipoles above the output limit for convergence.
 * All arrays are caller-owned, disjoint and indexed by multipole starting at zero.
 * @param unlensed Raw primary C_ell through @p input_lmax with zero BB.
 * @param phi_phi Raw dimensionless potential C_ell through @p input_lmax.
 * @param input_lmax Maximum primary order, at most ANGULAR_GRID_MAX_ELL.
 * @param output_lmax Last requested gradient order in [2, input_lmax].
 * @param workers Worker budget, zero for serial integration.
 * @param output Writable rows through @p output_lmax in the primary power units.
 * @return Zero on success, one on invalid input, allocation failure, cancellation or numerical failure.
 */
int camb_lens_gradients(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                        unsigned workers, camb_gradient_power_t* output);

/** CAMB curved-sky scalar correlation-function remapping. All rows are raw
 * C_l indexed directly by ell. The CMB input and output use the same units;
 * phi_phi is dimensionless. Scalar input BB must be zero. Supply the entire
 * input band, including a high-l margin above the requested output band.
 * The caller owns output[0..output_lmax] and discards it on error.
 * Arrays must not overlap. angular_steps=0 selects automatic full-sky sampling.
 * @param unlensed Input unlensed spectra [0..input_lmax] with zero BB.
 * @param phi_phi Input dimensionless lensing potential spectrum [0..input_lmax].
 * @param input_lmax Maximum input multipole.
 * @param output_lmax Maximum output multipole in [2, input_lmax].
 * @param angular_steps Quadrature step count, or zero for automatic full-sky sampling.
 * @param output Writable lensed spectra [0..output_lmax].
 * @return Zero on success, one on failure.
 */
int camb_lens_scalar(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                     size_t angular_steps, angular_power_t* output);

/** As above, extending up to 650 multipoles (at most ell = 8000) with the
 * CAMB high-L template, with independent CMB and potential anchors.
 * @param unlensed Input unlensed spectra [0..input_lmax] with zero BB.
 * @param phi_phi Input dimensionless lensing potential spectrum [0..input_lmax].
 * @param input_lmax Maximum input multipole.
 * @param output_lmax Maximum output multipole in [2, input_lmax].
 * @param angular_steps Quadrature step count, or zero for automatic full-sky sampling.
 * @param output Writable lensed spectra [0..output_lmax].
 * @return Zero on success, one on failure.
 */
int camb_lens_scalar_template(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                              size_t angular_steps, angular_power_t* output);

/** Use the CAMB angle grid and high-L template at the given accuracy.
 * Set accurate_bb to one for a full angular integral or zero for CAMB's
 * default tapered interval and subsampled correlation sums. Units and
 * output ownership are the same as for camb_lens_scalar.
 * @param unlensed Input unlensed spectra [0..input_lmax] with zero BB.
 * @param phi_phi Input dimensionless lensing potential spectrum [0..input_lmax].
 * @param input_lmax Maximum input multipole.
 * @param output_lmax Maximum output multipole in [2, input_lmax].
 * @param accuracy Positive accuracy boost factor.
 * @param accurate_bb One for a full angular integral, zero for default tapering and subsampling.
 * @param output Writable lensed spectra [0..output_lmax].
 * @return Zero on success, one on failure.
 */
int camb_lens_scalar_sampled(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                             real_t accuracy, int accurate_bb, angular_power_t* output);

#endif
