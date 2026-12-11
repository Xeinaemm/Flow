#ifndef CAMB_SAMPLING_H
#define CAMB_SAMPLING_H

#include <camb/camb_lensing_method.h>
#include <camb/camb_windows.h>
#include <cmb/cmb_history.h>
#include <helpers/real.h>

/** One increasing axis. Weights are trapezoidal widths in the original
 * coordinate, even when some of the points are logarithmically spaced. */
typedef struct {
  size_t count;
  real_t *points, *widths;
} camb_axis_t;

/** Perturbation type selecting radial eigenvalues and source sampling. */
typedef enum { CAMB_SCALAR, CAMB_TENSOR, CAMB_VECTOR } camb_angular_mode_t;

/** The time and wavenumber accuracy is independent of multipole spacing. */
typedef struct {
  real_t accuracy, sample_boost;
  const camb_window_options_t* windows; /**< Optional extra scalar fields, sampled only in flat space. */
  real_t tensor_phase;                  /**< Explicit companion grid in a mixed scalar run. */
  int omit_cl_template;
  int fast_polarization, fast_reionization;
  int primary_only;                     /**< Omit the late-time lensing source for scalar modes. */
  int bispectrum;                       /**< Sample every order for a bispectrum calculation. */
  int primordial;                       /**< Retain high-q modes for primordial radial integrals. */
  unsigned transfer_per_log;            /**< Matter-transfer samples per e-fold on a shared source grid. */
  camb_lensing_method_t lensing_method; /**< Selects the padding of lensed scalar output. */
} camb_sampling_options_t;

/** Each window can split the ordinary regions at four support and peak boundaries. */
enum { CAMB_STANDARD_TIME_REGIONS = 8, CAMB_TIME_REGIONS = CAMB_STANDARD_TIME_REGIONS + 4 * CAMB_MAX_WINDOWS };

struct camb_window_grid;

/** Separate meshes for evolving sources and integrating the CMB transfer.
 * source_k and integration_k store radial q in Mpc^-1, equal to k for
 * flat geometries. Conformal times and transverse_distance are in Mpc.
 * Curved projection integrates the radial functions directly, so the
 * flat Bessel table is empty. */
typedef struct {
  camb_axis_t source_k, integration_k, time, bessel;
  struct camb_window_grid* windows; /**< Owned redshift support, or NULL for a standard projection. */
  real_t spatial_curvature, transverse_distance;
  real_t geometry_scale;     /**< Transverse distance divided by conformal age for angular sampling. */
  real_t recombination_step; /**< Requested step in Mpc before rounding recombination intervals. */
  int bispectrum;            /**< Sample every angular order for bispectra. */
  int primordial;            /**< Resolve high-q transfer modes for primordial radial integrals. */
  int fast_reionization;     /**< Use the coarser low-q integration grid. */
  real_t late_time_factor;   /**< Late source spacing relative to the nominal lensing resolution. */
  int fast_polarization;     /**< Use the reduced temperature-only harmonic convolution. */
  size_t time_region_count, time_region_end[CAMB_TIME_REGIONS]; /**< Inclusive knots. */
  int* ell;
  size_t ell_count;
  int lmax;
  unsigned limber_phi_lmin;
  real_t accuracy, sample_boost, maximum_phase;
  camb_angular_mode_t mode;
  camb_lensing_method_t lensing_method; /**< Method used to resolve the last lensed sample. */
  int omit_cl_template;                 /**< Set for non-adiabatic or untemplated scalar spectra. */
  real_t source_cutoff;                 /**< Maximum source phase q eta, or zero to include late-time lensing. */
} camb_sampling_t;

/** Identify scalar grids with a third, late-time potential source.
 * @param grid Configured angular sampling grid.
 * @return Nonzero for scalar grids retaining the lensing source.
 */
static inline int camb_sampling_has_lensing(const camb_sampling_t* grid) {
  return grid->mode == CAMB_SCALAR && grid->source_cutoff == 0.;
}

/** Build scalar CMB grids after preparing the history with cmb_history_set_mode_range.
 * @param history Background and thermal history with mode range configured.
 * @param lmax Largest requested multipole, inclusive.
 * @param maximum_phase Maximum dimensionless phase k times conformal age.
 * @param accuracy CAMB accuracy boost for the grid.
 * @param out Empty destination for owned grids. Release with camb_sampling_release.
 * @return Zero on success and nonzero on failure.
 */
int camb_scalar_sampling(const cmb_history_t* history, int lmax, real_t maximum_phase, real_t accuracy,
                         camb_sampling_t* out);
/** Build independent scalar, tensor or flat vector grids. Tensor limits exclude scalar lensing padding.
 * @param history Background and thermal history with mode range configured.
 * @param mode Scalar, tensor or flat vector perturbation type.
 * @param lmax Largest requested multipole, inclusive.
 * @param maximum_phase Maximum dimensionless phase k times conformal age.
 * @param accuracy CAMB accuracy boost for the grid.
 * @param out Empty destination for owned grids. Release with camb_sampling_release.
 * @return Zero on success and nonzero on failure.
 */
int camb_sampling_init(const cmb_history_t* history, camb_angular_mode_t mode, int lmax, real_t maximum_phase,
                       real_t accuracy, camb_sampling_t* out);
/** Build sampling grids with separate angular spacing and interpolation settings.
 * @param history Background and thermal history with mode range configured.
 * @param mode Scalar, tensor or flat vector perturbation type.
 * @param lmax Largest requested multipole, inclusive.
 * @param maximum_phase Maximum dimensionless phase k times conformal age.
 * @param options Accuracy boosts, optional tensor phase and spline settings.
 * @param out Empty destination for owned grids. Release with camb_sampling_release.
 * @return Zero on success and nonzero on failure.
 */
int camb_sampling_configure(const cmb_history_t* history, camb_angular_mode_t mode, int lmax, real_t maximum_phase,
                            camb_sampling_options_t options, camb_sampling_t* out);
/** Reverse the source time grid and extend it past last scattering for the local template.
 * Excludes the observer and the outermost radial endpoint as in CAMB GetBispectrum.
 * @param sampling Dense scalar grid prepared with bispectrum enabled.
 * @param radii Empty destination for comoving radii and integration widths in Mpc.
 *              Release the returned arrays with camb_axis_release.
 * @return Zero on success, nonzero on invalid data or allocation failure.
 */
int camb_sampling_local_radii(const camb_sampling_t* sampling, camb_axis_t* radii);

/** Release all owned sampling arrays and clear the structure.
 * @param sampling Sampling grids to release, or NULL.
 */
void camb_sampling_release(camb_sampling_t* sampling);

/** Find the lensed endpoint on the actual scalar grid, including curvature effects.
 * @param sampling Completed scalar sampling grids.
 * @return Last usable multipole, or zero for invalid or insufficient support.
 */
int camb_sampling_lensed_endpoint(const camb_sampling_t* sampling);

/** Build only the multipole axis for a scalar remapping calculation.
 * @param lmax Last primary multipole, including lensing padding.
 * @param curvature Spatial curvature in inverse Mpc squared.
 * @param scale Positive ratio of transverse distance to conformal age, unity for flat geometry.
 * @param options Accuracy, interpolation, polarization and remapping settings.
 * @param out Empty destination for owned orders. Release with camb_sampling_release.
 * @return Zero on success, one on invalid input or allocation failure.
 */
int camb_sampling_scalar_orders(int lmax, real_t curvature, real_t scale, camb_sampling_options_t options,
                                camb_sampling_t* out);

/** Determine the CAMB lensed endpoint for a flat scalar input band.
 * @param lmax Largest scalar order including padding.
 * @param options Angular spacing, interpolation and remapping settings.
 * @return Last usable multipole, or zero for invalid or insufficient support.
 */
int camb_sampling_lensed_limit(int lmax, camb_sampling_options_t options);

/** Build the optimized CAMB matter grid with acoustic spacing.
 * @param history Background and thermal history with mode range configured.
 * @param source Optional radial CMB source axis, replacing overlapping matter nodes.
 * @param maximum_k Requested physical wavenumber limit in inverse Mpc before padding.
 * @param accuracy CAMB accuracy boost for the grid.
 * @param high_precision Nonzero to request high precision transfer spacing.
 * @param out Empty destination for the matter axis. Release with camb_axis_release.
 * @return Zero on success and nonzero on failure.
 */
int camb_matter_sampling(const cmb_history_t* history, const camb_axis_t* source, real_t maximum_k, real_t accuracy,
                         int high_precision, camb_axis_t* out);
/** Combine matter transfer nodes with any overlapping CMB source nodes.
 * @param history Background and thermal history with mode range configured.
 * @param source Optional radial CMB source axis, replacing overlapping matter nodes.
 * @param maximum_k Requested physical wavenumber limit in inverse Mpc before padding.
 * @param accuracy CAMB accuracy boost for the grid.
 * @param high_precision Nonzero to request high precision transfer spacing.
 * @param per_log Samples per logarithmic interval, or zero for optimized acoustic spacing.
 * @param out Empty destination for the transfer axis. Release with camb_axis_release.
 * @return Zero on success and nonzero on failure.
 */
int camb_transfer_sampling(const cmb_history_t* history, const camb_axis_t* source, real_t maximum_k, real_t accuracy,
                           int high_precision, unsigned per_log, camb_axis_t* out);
/** Free the owned points and quadrature widths and reset the axis.
 * @param axis Axis to clear, or NULL.
 */
void camb_axis_release(camb_axis_t* axis);

/** Check for at least two finite, strictly increasing nodes.
 * @param axis Axis to inspect.
 * @param weighted Nonzero to also require positive finite quadrature widths.
 * @return Nonzero when valid, zero otherwise.
 */
int camb_axis_valid(const camb_axis_t* axis, int weighted);
/** Check that angular orders increase strictly within the supported band.
 * @param sampling Grid containing the orders and multipole limit.
 * @return Nonzero when valid, zero otherwise.
 */
int camb_multipoles_valid(const camb_sampling_t* sampling);
/** Check that consecutive regions share knots and span the time axis.
 * @param sampling Grid whose time axis has already passed camb_axis_valid.
 * @return Nonzero when valid, zero otherwise.
 */
int camb_time_regions_valid(const camb_sampling_t* sampling);
/** Check the mode, source wavenumbers and times for source evolution.
 * @param sampling Sampling grids to inspect.
 * @return Nonzero when valid, zero otherwise.
 */
int camb_source_grid_valid(const camb_sampling_t* sampling);

#endif
