#ifndef CAMB_SAMPLING_H
#define CAMB_SAMPLING_H

#include <cmb/cmb_history.h>
#include <helpers/real.h>

/** One increasing axis. Weights are trapezoidal widths in the original
 * coordinate, even when some of the points are logarithmically spaced. */
typedef struct {
  size_t count;
  real_t *points, *widths;
} camb_axis_t;

typedef enum { CAMB_SCALAR, CAMB_TENSOR, CAMB_VECTOR } camb_angular_mode_t;

/** The time and wavenumber accuracy is independent of multipole spacing. */
typedef struct {
  real_t accuracy, sample_boost;
  real_t tensor_phase; /* Explicit companion grid in a mixed scalar run. */
  int omit_cl_template;
  int fast_polarization, fast_reionization;
} camb_sampling_options_t;

/** Recombination, the gap before reionization, reionization and late times. */
enum { CAMB_TIME_REGIONS = 4 };

/** Separate meshes for evolving sources and integrating the CMB transfer.
 * source_k and integration_k store radial q in Mpc^-1, equal to k for
 * flat geometries. Conformal times and transverse_distance are in Mpc.
 * Curved projection integrates the radial functions directly, so the
 * flat Bessel table is empty. */
typedef struct {
  camb_axis_t source_k, integration_k, time, bessel;
  real_t spatial_curvature, transverse_distance;
  size_t time_region_count, time_region_end[CAMB_TIME_REGIONS]; /* Inclusive knots. */
  int* ell;
  size_t ell_count;
  int lmax;
  unsigned limber_phi_lmin;
  real_t accuracy, sample_boost, maximum_phase;
  camb_angular_mode_t mode;
  int omit_cl_template; /* Set for non-adiabatic or untemplated scalar spectra.
                         */
  real_t source_cutoff; /* Maximum q eta for tensors and vectors. */
} camb_sampling_t;

/** Fill empty storage using the CAMB 1.6.6 scalar CMB prescription.
 * Prepare the history with cmb_history_set_mode_range before sampling.
 * maximum_phase is k_eta_max_scalar. Return one for invalid or oversized
 * meshes. The caller owns the arrays and releases them together. */
int camb_scalar_sampling(const cmb_history_t* history, int lmax, real_t maximum_phase, real_t accuracy,
                         camb_sampling_t* out);
/** Select scalar, tensor or flat vector sampling. Tensor
 * phase and lmax are independent of scalar lensing padding. */
int camb_sampling_init(const cmb_history_t* history, camb_angular_mode_t mode, int lmax, real_t maximum_phase,
                       real_t accuracy, camb_sampling_t* out);
/** Use independent angular sampling and the chosen spline convention. */
int camb_sampling_configure(const cmb_history_t* history, camb_angular_mode_t mode, int lmax, real_t maximum_phase,
                            camb_sampling_options_t options, camb_sampling_t* out);
void camb_sampling_release(camb_sampling_t* sampling);

/** Last lensed multipole on the actual scalar grid, after curvature has
 * changed the angular sampling. Returns zero for an unpadded band. */
int camb_sampling_lensed_endpoint(const camb_sampling_t* sampling);

/** Last lensed multipole output by CAMB for this flat scalar limit.
 * Returns zero when there is no usable padded band. */
int camb_sampling_lensed_limit(int lmax, camb_sampling_options_t options);

/** Optimized matter-transfer spacing (transfer_k_per_logint = 0).
 * A non-NULL radial CMB source axis replaces overlapping matter nodes. maximum_k
 * is the requested support before CAMB's five percent tail margin.
 * Release the unweighted result with camb_axis_release. */
int camb_matter_sampling(const cmb_history_t* history, const camb_axis_t* source, real_t maximum_k, real_t accuracy,
                         int high_precision, camb_axis_t* out);
/** CAMB InitTransfer with optional uniform log spacing. When per_log is
 * positive, start one logarithmic step beyond the minimum phase. Otherwise
 * use the acoustic grid from camb_matter_sampling. Supply radial q
 * for shared CMB sources. The resulting axis contains physical k (Mpc^-1)
 * in flat, open and closed geometries. Ownership is the same. */
int camb_transfer_sampling(const cmb_history_t* history, const camb_axis_t* source, real_t maximum_k, real_t accuracy,
                           int high_precision, unsigned per_log, camb_axis_t* out);
void camb_axis_release(camb_axis_t* axis);

/** Return true for a finite increasing axis with at least two samples.
 * Request weighted validation to require finite positive quadrature widths. */
int camb_axis_valid(const camb_axis_t* axis, int weighted);
/** Return true for strictly increasing CMB orders within the supported band. */
int camb_multipoles_valid(const camb_sampling_t* sampling);
/** Check that the time regions share boundary knots and span the time axis.
 * The axis itself must have been checked with camb_axis_valid. */
int camb_time_regions_valid(const camb_sampling_t* sampling);
/** Return true for an increasing positive source k and conformal time mesh. */
int camb_source_grid_valid(const camb_sampling_t* sampling);

#endif
