#ifndef CAMB_LENSING_INTERNAL_H
#define CAMB_LENSING_INTERNAL_H

#include <camb/camb_lensing.h>
#include <camb/camb_parallel.h>

/** Internal partitions of an angular integral, independent of the worker count. */
typedef struct {
  size_t count;
  angular_power_t* partial;
  camb_gradient_power_t* gradients;
} camb_lens_blocks_t;

/** Integrate independent angular blocks and combine them in a fixed pairwise order.
 * @param blocks Block count and temporary storage made available to the worker callback.
 * @param interior Number of interior angular samples.
 * @param output_lmax Last output multipole.
 * @param workers Worker budget, zero for serial execution.
 * @param stage Callback that integrates a strided subset of blocks.
 * @param context Borrowed job containing @p blocks and the inputs used by @p stage.
 * @param out Destination for primary corrections, or NULL for a gradient calculation.
 * @param gradients Destination for gradient corrections, or NULL for ordinary remapping.
 * @return Zero on success, one on failure or cancellation.
 */
int camb_sum_lens_blocks(camb_lens_blocks_t* blocks, size_t interior, int output_lmax, unsigned workers,
                         camb_stage_fn stage, const void* context, angular_power_t* out,
                         camb_gradient_power_t* gradients);

/** Validate raw scalar primary power and lensing potential before an angular calculation.
 * @param unlensed Primary spectra with zero BB.
 * @param phi_phi Dimensionless nonnegative potential power.
 * @param input_lmax Last input multipole.
 * @param output_lmax Last requested multipole.
 * @param workers Requested worker budget.
 * @return Nonzero for finite spectra and a supported band and worker count.
 */
int camb_lens_inputs_valid(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                           unsigned workers);

/** Compute the flat-sky lensing correction to validated raw scalar spectra.
 * @param unlensed Primary CMB power through @p input_lmax.
 * @param phi_phi Dimensionless raw lens potential power at the same orders.
 * @param input_lmax Last multipole in the input band.
 * @param output_lmax Last requested output multipole.
 * @param options Angular accuracy, BB setting and worker budget.
 * @param out Raw corrections indexed from zero through @p output_lmax.
 * @return Zero on success, one on invalid settings, numerical failure or cancellation.
 */
int camb_flat_lensing_correction(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax,
                                 int output_lmax, camb_lensing_options_t options, angular_power_t* out);

/** Apply CAMB's leading-order harmonic convolution on an angular grid.
 * @param unlensed Raw primary spectra up to @p input_lmax.
 * @param phi_phi Dimensionless raw lens potential power over the same band.
 * @param input_lmax Last multipole of both inputs.
 * @param output_lmax Last requested output order, at most the sampled endpoint.
 * @param options Borrowed grid, fallback accuracy and worker limit.
 * @param out Destination for the complete remapped band starting at index zero.
 * @return Zero on success, one on invalid data, cancellation or numerical failure.
 */
int camb_harmonic_lensing(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                          camb_lensing_options_t options, angular_power_t* out);

#endif
