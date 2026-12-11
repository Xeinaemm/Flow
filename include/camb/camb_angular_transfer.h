#ifndef CAMB_ANGULAR_TRANSFER_H
#define CAMB_ANGULAR_TRANSFER_H

#include <camb/camb_sampling.h>
#include <camb/camb_scalar_evolution.h>
#include <camb/camb_time_evolution.h>
#include <helpers/real.h>

/** Line-of-sight sources or projected transfer amplitudes, before
 * multipole normalization. The third column is the scalar lens potential
 * or magnetic polarization. Only scalars use the extra GR lens column. */
typedef struct {
  real_t temperature, electric;
  union {
    real_t third, phi, magnetic;
  };
  real_t gr_phi;
} camb_sampled_transfer_t;

/** Evolve linear sources on the sparse CAMB grid. Provide writable storage
 * [source_k.count][time.count]. The condition may be NULL for adiabatic
 * perturbations. The time grid includes both zero endpoints. */
int camb_scalar_source_table(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                             const camb_sampling_t* sampling, const camb_scalar_initial_condition_t* condition,
                             unsigned workers, camb_sampled_transfer_t* sources);

/** CAMB tensor and vector sources at the sampled k and time nodes.
 * Allocate source_k.count * time.count entries, k major. Tensors start
 * with unit metric amplitude. For vectors supply the initial shear and
 * the magnetic stress in units of the photon density. */
int camb_tensor_source_table(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                             const camb_sampling_t* sampling, unsigned workers, camb_sampled_transfer_t* sources);
int camb_vector_source_table(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                             const camb_sampling_t* sampling, real_t shear, real_t stress, unsigned workers,
                             camb_sampled_transfer_t* sources);

/** Nonlinear lensing inputs. For Halofit supply the matter axis from
 * camb_matter_sampling, starting with the physical k of each source, and
 * matching primordial powers. For an external amplitude grid, only
 * external is required. All inputs are borrowed for the call. */
typedef struct {
  const camb_axis_t* k;
  const transfer_power_t* power;
  camb_halofit_version_t version;
  camb_hmcode_feedback_t feedback;
  const camb_external_nonlinear_t* external;
} camb_source_growth_t;

/** Extra transfer outputs from the same scalar evolution. The caller
 * supplies a physical k grid starting with every CMB source mode (if present),
 * strictly decreasing redshifts, and count * k->count writable transfers.
 * Each redshift occupies one contiguous row of raw, unscaled transfers. */
typedef struct {
  const camb_axis_t* k;
  const real_t* redshift;
  size_t count;
  camb_matter_transfer_t* transfer;
} camb_transfer_output_t;

/** Evolve scalar CMB sources, matter transfers, or both. Supply a NULL
 * sampling and NULL sources for a transfer-only calculation. A joint
 * nonlinear run uses the same k grid for output and the growth fit. */
int camb_scalar_source_outputs(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               const camb_sampling_t* sampling, const camb_scalar_initial_condition_t* condition,
                               unsigned workers, const camb_source_growth_t* nonlinear,
                               camb_sampled_transfer_t* sources, const camb_transfer_output_t* output);

/** Evolve scalar sources and rescale the lens potential with the specified
 * growth model. A NULL nonlinear argument leaves all sources linear.
 * Output layout and ownership follow camb_scalar_source_table. */
int camb_nonlinear_source_table(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                const camb_sampling_t* sampling, const camb_scalar_initial_condition_t* condition,
                                unsigned workers, const camb_source_growth_t* nonlinear,
                                camb_sampled_transfer_t* sources);

/** Project a scalar, tensor or vector source table using cubic
 * interpolation in radial q. The caller owns [integration_k.count][ell_count]
 * output transfers. Use zero workers for serial execution. */
int camb_sampled_transfers(const camb_sampling_t* sampling, const camb_sampled_transfer_t* sources, unsigned workers,
                           camb_sampled_transfer_t* out);

/** Reuse projected transfers with paired primordial spectra. Use the tensor
 * columns for tensors and the scalar columns for scalars or vectors.
 * Lensing storage is required for scalars and ignored for other modes.
 * Supply one power at the physical k of each integration node and a CMB temperature in kelvin.
 * The caller owns lmax-1 spectrum and lensing rows starting at ell=2.
 * C_ell and all potential spectra are dimensionless, D_ell in uK^2.
 * This quadrature has no nested estimate. Discard both arrays on failure. */
int camb_sampled_spectra(const camb_sampling_t* sampling, const camb_sampled_transfer_t* transfer,
                         const transfer_power_t* power, real_t temperature, angular_result_t* spectra,
                         camb_lensing_power_t* lensing);

/** Project and integrate sources without retaining the transfer matrix.
 * This uses the same input and output layouts as camb_scalar_source_table
 * and camb_sampled_spectra. Set block_size to the maximum number of orders
 * held together, or zero to choose it from the sizes of the k and radial
 * axes. The complete multipole spline is fitted after the last block. */
int camb_project_sampled_spectra(const camb_sampling_t* sampling, const camb_sampled_transfer_t* sources,
                                 const transfer_power_t* power, real_t temperature, unsigned workers, size_t block_size,
                                 angular_result_t* spectra, camb_lensing_power_t* lensing);

#endif
