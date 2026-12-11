#ifndef CAMB_ANGULAR_TRANSFER_H
#define CAMB_ANGULAR_TRANSFER_H

#include <flow_real.h>
#include <camb/camb_sampling.h>
#include <camb/camb_scalar_evolution.h>
#include <camb/camb_time_evolution.h>

/** Scalar line-of-sight sources or projected transfer amplitudes.
 * The electric component precedes the spin-two normalization in both.
 * Initially phi and gr_phi are equal. Nonlinear growth may split them. */
typedef struct {
  real_t temperature, electric, phi, gr_phi;
} camb_scalar_transfer_t;

/** Evolve linear sources on the sparse CAMB grid. Provide writable storage
 * [source_k.count][time.count]. The condition may be NULL for adiabatic
 * perturbations. The time grid includes both zero endpoints. */
int camb_scalar_source_table(const cmb_cosmology_t *cosmology,
			     const cmb_history_t *history,
			     const camb_scalar_sampling_t *sampling,
			     const camb_scalar_initial_condition_t *condition,
			     unsigned workers, camb_scalar_transfer_t *sources);

/** Nonlinear lensing inputs. For Halofit supply the matter axis from
 * camb_matter_sampling, starting with the entire source k axis, and
 * matching primordial powers. For an external amplitude grid, only
 * external is required. All inputs are borrowed for the call. */
typedef struct {
  const camb_axis_t *k;
  const transfer_power_t *power;
  camb_halofit_version_t version;
  camb_hmcode_feedback_t feedback;
  const camb_external_nonlinear_t *external;
} camb_source_growth_t;

/** Evolve scalar sources and rescale the lens potential with the specified
 * growth model. A NULL nonlinear argument leaves all sources linear.
 * Output layout and ownership follow camb_scalar_source_table. */
int camb_nonlinear_source_table(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const camb_scalar_sampling_t *sampling,
    const camb_scalar_initial_condition_t *condition, unsigned workers,
    const camb_source_growth_t *nonlinear, camb_scalar_transfer_t *sources);

/** Project a source table returned by camb_scalar_source_table using cubic
 * interpolation in k. The caller owns [integration_k.count][ell_count]
 * output transfers. Use zero workers for serial execution. */
int camb_sampled_transfers(const camb_scalar_sampling_t *sampling,
			   const camb_scalar_transfer_t *sources,
			   unsigned workers, camb_scalar_transfer_t *out);

/** Reuse projected transfers with a pair of scalar primordial spectra.
 * Supply one power per integration node and a CMB temperature in kelvin.
 * The caller owns lmax-1 spectrum and lensing rows starting at ell=2.
 * C_ell and all potential spectra are dimensionless, D_ell in uK^2.
 * This quadrature has no nested estimate. Discard both arrays on failure. */
int camb_sampled_spectra(const camb_scalar_sampling_t *sampling,
			 const camb_scalar_transfer_t *transfer,
			 const transfer_power_t *power, real_t temperature,
			 angular_result_t *spectra,
			 camb_lensing_power_t *lensing);

#endif
