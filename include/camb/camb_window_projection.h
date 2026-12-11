#ifndef CAMB_WINDOW_PROJECTION_H
#define CAMB_WINDOW_PROJECTION_H

#include <camb/camb_initial_power.h>
#include <camb/camb_window_sources.h>

/** Borrowed inputs for a sampled redshift projection. Limber orders need
 * power at k = (ell + 1/2) / chi, including modes beyond the direct grid.
 * Supply either an analytic model or the two original primordial splines. */
typedef struct {
  const camb_window_sources_t* sources;
  const camb_initial_power_law_t* law;
  const camb_power_table_t *scalar, *gr_scalar;
  real_t amplitude; /**< CMB deflection power multiplier before remapping. */
  camb_window_sink_t sink;
} camb_window_request_t;

/** Shared workspace for projecting the redshift sources alongside T, E and phi.
 * Columns of the covariance table are consecutive sampled multipoles. */
typedef struct {
  const camb_window_sources_t* sources;
  real_t* second;     /**< Second derivatives on the source wavenumber grid. */
  real_t* transfer;   /**< Wavenumber, multipole and window channel within the current block. */
  real_t* covariance; /**< Upper triangle for each model, in units of dimensionless D_ell. */
  real_t* limber_phi; /**< Unscaled C_ell of the CMB potential for each model and sampled order. */
  size_t fields, pairs;
  size_t block_capacity; /**< Allocated multipoles per integration mode in transfer. */
  real_t amplitude;      /**< CMB potential power multiplier before conversion to deflection. */
} camb_window_projection_t;

/** Decide whether a scalar field can use the time-domain Limber integral.
 * @param grid Scalar mesh with redshift windows.
 * @param field Field index in the covariance matrix.
 * @param ell Sampled angular order.
 * @return Nonzero for an active deflection or window field.
 */
static inline int camb_window_limber_field(const camb_sampling_t* grid, size_t field, int ell) {
  if (!grid->windows->limber || field < CAMB_FIELD_P) return 0;
  if (field == CAMB_FIELD_P) return grid->limber_phi_lmin && (unsigned)ell >= grid->limber_phi_lmin;
  return ell >= grid->windows->support[field - CAMB_FIRST_WINDOW].limber_ell;
}

/** Combine a redshift source with its separate magnification channel.
 * @param support Kind and magnification index of one window.
 * @param source Raw count or lensing transfer, or the corresponding Limber source.
 * @param magnification Magnification weighted by the count slope, zero if absent.
 * @param laplacian Magnitude ell times ell plus one of the angular Laplacian.
 * @return Count contrast or lensing convergence.
 */
static inline real_t camb_window_field(const camb_window_support_t* support, real_t source, real_t magnification,
                                       real_t laplacian) {
  if (support->field.kind == CAMB_WINDOW_LENSING) return source * laplacian / 2.;
  return source + laplacian * magnification;
}

/** Allocate interpolation, transfer and covariance buffers for a scalar projection.
 * @param projection Empty workspace to initialize.
 * @param sources Borrowed source table for all redshift windows.
 * @param orders Maximum number of sampled orders held at once.
 * @param amplitude Nonnegative CMB lensing power amplitude.
 * @return Zero on success, nonzero on invalid dimensions or allocation failure.
 */
int camb_window_projection_init(camb_window_projection_t* projection, const camb_window_sources_t* sources,
                                size_t orders, real_t amplitude);

/** Release all projection buffers, retaining the caller's sources.
 * @param projection Workspace to reset or NULL.
 */
void camb_window_projection_release(camb_window_projection_t* projection);

/** Fit source splines across wavenumbers at a single time.
 * @param projection Initialized projection.
 * @param time Index on the full integration time grid.
 * @param work Workspace with twice as many entries as source wavenumbers.
 * @return Zero on success, nonzero on cancellation or spline failure.
 */
int camb_window_splines(camb_window_projection_t* projection, size_t time, real_t* work);

/** Interpolate windows in wavenumber onto all late-time knots.
 * @param projection Initialized projection with fitted source splines.
 * @param lo Lower index in the source wavenumber interval.
 * @param width Width of that interval in inverse Mpc.
 * @param fraction Position of the integration wavenumber within the interval.
 * @param values Destination in time-major order, with one value per channel at each late-time knot.
 */
void camb_window_interpolate(const camb_window_projection_t* projection, size_t lo, real_t width, real_t fraction,
                             real_t* values);

/** Integrate auto and cross powers for one block of projected transfers.
 * @param projection Projection holding the window transfers for the block.
 * @param cmb CMB transfers for the same modes and orders.
 * @param power Paired primordial power along the integration grid.
 * @param start First sampled order index in this block.
 * @param orders Number of orders stored in this block.
 * @param workers Worker budget.
 * @return Zero on success, nonzero on cancellation or nonfinite covariance.
 */
int camb_window_covariance_block(camb_window_projection_t* projection, const camb_sampled_transfer_t* cmb,
                                 const transfer_power_t* power, size_t start, size_t orders, unsigned workers);

/** Integrate pairs whose two fields have crossed their Limber thresholds.
 * @param projection Workspace containing direct powers and fitted window splines.
 * @param request Borrowed window sources and primordial power.
 * @param cmb CMB sources on the source wavenumber and time axes.
 * @param second CMB spline second derivatives with the same layout.
 * @param workers Worker budget.
 * @return Zero on success, nonzero on invalid input, allocation failure or cancellation.
 */
int camb_window_limber_spectra(camb_window_projection_t* projection, const camb_window_request_t* request,
                               const camb_sampled_transfer_t* cmb, const camb_sampled_transfer_t* second,
                               unsigned workers);

/** Interpolate the upper triangle to every integer multipole, reusing the
 * template-corrected primary spectra for TT, TE and EE.
 * @param projection Completed sampled covariance.
 * @param spectra CMB spectra indexed by ell minus two.
 * @param sink Receiver of the dimensionless unlensed entries.
 * @return Zero on success, nonzero on interpolation or receiver failure.
 */
int camb_window_covariance_write(const camb_window_projection_t* projection, const angular_result_t* spectra,
                                 camb_window_sink_t sink);

/** Project sampled power spectra and a redshift-window covariance matrix.
 * @param sampling Validated sampling grid covering ell two through lmax.
 * @param sources Source table indexed by source wavenumber and time.
 * @param power One paired primordial spectrum per radial integration mode.
 * @param temperature CMB monopole temperature in kelvin.
 * @param workers Worker count, or zero for serial execution.
 * @param block_size Maximum orders held together, or zero for automatic sizing.
 * @param spectra Destination angular powers starting at ell two.
 * @param lensing Destination potential powers starting at ell two, required for scalars.
 * @param local Optional radial table created for this sampling and power.
 * @param request Optional sampled windows, continuous primordial model and covariance receiver.
 * @return Zero on success, nonzero on invalid input, allocation failure or projection error.
 */
int camb_project_window_covariance(const camb_sampling_t* sampling, const camb_sampled_transfer_t* sources,
                                   const transfer_power_t* power, real_t temperature, unsigned workers,
                                   size_t block_size, angular_result_t* spectra, camb_lensing_power_t* lensing,
                                   struct camb_local_bispectrum_t* local, const camb_window_request_t* request);

#endif
