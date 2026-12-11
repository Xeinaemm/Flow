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

/** Evolve linear scalar sources on the sparse grid, including both zero endpoints.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history of the model.
 * @param sampling Source, time and angular grids for the selected mode.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param workers Requested worker count, with zero selecting serial execution.
 * @param sources Caller-owned source rows in [source k][time] order.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_source_table(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                             const camb_sampling_t* sampling, const camb_scalar_initial_condition_t* condition,
                             unsigned workers, camb_sampled_transfer_t* sources);

/** Evolve tensor sources with unit initial metric amplitude.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history of the model.
 * @param sampling Source, time and angular grids for the selected mode.
 * @param workers Requested worker count, with zero selecting serial execution.
 * @param sources Caller-owned source rows in [source k][time] order.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_tensor_source_table(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                             const camb_sampling_t* sampling, unsigned workers, camb_sampled_transfer_t* sources);
/** Evolve vector temperature and polarization sources on the sparse grid.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history of the model.
 * @param sampling Source, time and angular grids for the selected mode.
 * @param shear Initial vector shear amplitude.
 * @param stress Initial magnetic anisotropic stress in units of the photon density.
 * @param workers Requested worker count, with zero selecting serial execution.
 * @param sources Caller-owned source rows in [source k][time] order.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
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

/** Compute scalar CMB sources, matter transfers, or both.
 * Joint nonlinear calculations use the same physical k grid for output and growth.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history of the model.
 * @param sampling CMB sampling, or NULL for a transfer-only calculation.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param workers Requested worker count, with zero selecting serial execution.
 * @param nonlinear Growth model for the lens potential, or NULL for linear sources.
 * @param sources Source rows in [source k][time] order, or NULL when @p sampling is NULL.
 * @param output Transfer grid and caller-owned rows, or NULL for sources only.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_source_outputs(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               const camb_sampling_t* sampling, const camb_scalar_initial_condition_t* condition,
                               unsigned workers, const camb_source_growth_t* nonlinear,
                               camb_sampled_transfer_t* sources, const camb_transfer_output_t* output);

/** Rescale the lens potential during scalar source evolution.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history of the model.
 * @param sampling Source, time and angular grids for the selected mode.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param workers Requested worker count, with zero selecting serial execution.
 * @param nonlinear Growth model for the lens potential, or NULL for linear sources.
 * @param sources Caller-owned source rows in [source k][time] order.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_nonlinear_source_table(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                const camb_sampling_t* sampling, const camb_scalar_initial_condition_t* condition,
                                unsigned workers, const camb_source_growth_t* nonlinear,
                                camb_sampled_transfer_t* sources);

/** Project a scalar, tensor or vector source table using cubic
 * interpolation in radial q. The caller owns [integration_k.count][ell_count]
 * output transfers. Use zero workers for serial execution.
 * @param sampling Validated sampling configuration.
 * @param sources Source table laid out as `[source_k.count][time.count]`.
 * @param workers Worker count (zero for serial execution).
 * @param out Distinct caller-owned `[integration_k.count][ell_count]` output transfers.
 * @return Zero on success, or one on invalid input, allocation failure, or projection error.
 */
int camb_sampled_transfers(const camb_sampling_t* sampling, const camb_sampled_transfer_t* sources, unsigned workers,
                           camb_sampled_transfer_t* out);

/** Reuse projected transfers with paired primordial spectra. Use the tensor
 * columns for tensors and the scalar columns for scalars or vectors.
 * Lensing storage is required for scalars and ignored for other modes.
 * Supply one power at the physical k of each integration node and a CMB temperature in kelvin.
 * The caller owns lmax-1 spectrum and lensing rows starting at ell=2.
 * C_ell and all potential spectra are dimensionless, D_ell in uK^2.
 * This quadrature has no nested estimate. Discard both arrays on failure.
 * @param sampling Validated sampling configuration covering `ell == 2` through `lmax`.
 * @param transfer Projected transfers `[integration_k.count][ell_count]`.
 * @param power Primordial spectra at each integration node.
 * @param temperature CMB monopole temperature in kelvin.
 * @param spectra Caller-owned `lmax - 1` CMB spectrum rows starting at `ell == 2`.
 * @param lensing Caller-owned `lmax - 1` lensing rows (required for scalars; ignored otherwise).
 * @return Zero on success, or one on invalid input, allocation failure, or integration error.
 */
int camb_sampled_spectra(const camb_sampling_t* sampling, const camb_sampled_transfer_t* transfer,
                         const transfer_power_t* power, real_t temperature, angular_result_t* spectra,
                         camb_lensing_power_t* lensing);

/** Project and integrate sources without retaining the transfer matrix.
 * This uses the same input and output layouts as camb_scalar_source_table
 * and camb_sampled_spectra. Set block_size to the maximum number of orders
 * held together, or zero to choose it from the sizes of the k and radial
 * axes. The complete multipole spline is fitted after the last block.
 * @param sampling Validated sampling configuration covering `ell == 2` through `lmax`.
 * @param sources Source table `[source_k.count][time.count]`.
 * @param power Primordial spectra at each integration node.
 * @param temperature CMB monopole temperature in kelvin.
 * @param workers Worker count (zero for serial execution).
 * @param block_size Maximum orders held together, or zero for automatic sizing.
 * @param spectra Caller-owned `lmax - 1` CMB spectrum rows starting at `ell == 2`.
 * @param lensing Caller-owned `lmax - 1` lensing rows (required for scalars; ignored otherwise).
 * @return Zero on success, or one on invalid input, allocation failure, or projection/integration error.
 */
int camb_project_sampled_spectra(const camb_sampling_t* sampling, const camb_sampled_transfer_t* sources,
                                 const transfer_power_t* power, real_t temperature, unsigned workers, size_t block_size,
                                 angular_result_t* spectra, camb_lensing_power_t* lensing);

struct camb_local_bispectrum_t;

/** Project sampled power spectra and integrate an optional primordial local
 * template before releasing each block of angular transfers.
 * @param sampling Validated sampling grid covering ell two through lmax.
 * @param sources Source table indexed by source wavenumber and time.
 * @param power One paired primordial spectrum per radial integration mode.
 * @param temperature CMB monopole temperature in kelvin.
 * @param workers Worker count, or zero for serial execution.
 * @param block_size Maximum orders held together, or zero for automatic sizing.
 * @param spectra Destination angular powers starting at ell two.
 * @param lensing Destination potential powers starting at ell two, required for scalars.
 * @param local Optional radial table created for this sampling and power.
 * @return Zero on success, nonzero on invalid input, allocation failure or projection error.
 */
int camb_project_sampled_observables(const camb_sampling_t* sampling, const camb_sampled_transfer_t* sources,
                                     const transfer_power_t* power, real_t temperature, unsigned workers,
                                     size_t block_size, angular_result_t* spectra, camb_lensing_power_t* lensing,
                                     struct camb_local_bispectrum_t* local);

#endif
