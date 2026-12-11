#ifndef CAMB_SAMPLING_H
#define CAMB_SAMPLING_H

#include <flow_real.h>
#include <cmb/cmb_history.h>

/** One increasing axis. Weights are trapezoidal widths in the original
 * coordinate, even when some of the points are logarithmically spaced. */
typedef struct {
  size_t count;
  real_t *points, *widths;
} camb_axis_t;

/** Separate meshes for evolving sources and integrating the CMB transfer.
 * Wavenumbers are in Mpc^-1, conformal times in Mpc and Bessel arguments
 * and multipoles dimensionless. */
typedef struct {
  camb_axis_t source_k, integration_k, time, bessel;
  int *ell;
  size_t ell_count;
  int lmax;
  unsigned limber_phi_lmin;
  real_t accuracy, maximum_phase;
} camb_scalar_sampling_t;

/** Fill empty storage using the CAMB 1.6.6 flat scalar CMB prescription.
 * Prepare the history with cmb_history_set_mode_range before sampling.
 * maximum_phase is k_eta_max_scalar. Return one for invalid or oversized
 * meshes. The caller owns the arrays and releases them together. */
int camb_scalar_sampling(const cmb_history_t *history, int lmax,
			 real_t maximum_phase, real_t accuracy,
			 camb_scalar_sampling_t *out);
void camb_scalar_sampling_release(camb_scalar_sampling_t *sampling);

/** Optimized flat matter-transfer spacing (transfer_k_per_logint = 0).
 * A non-NULL CMB source axis replaces overlapping matter nodes. maximum_k
 * is the requested support before CAMB's five percent tail margin.
 * Release the unweighted result with camb_axis_release. */
int camb_matter_sampling(const cmb_history_t *history,
			 const camb_axis_t *source, real_t maximum_k,
			 real_t accuracy, int high_precision, camb_axis_t *out);
void camb_axis_release(camb_axis_t *axis);

/** Return true for a finite increasing axis with at least two samples.
 * Request weighted validation to require finite positive quadrature widths. */
int camb_axis_valid(const camb_axis_t *axis, int weighted);
/** Return true for an increasing positive source k and conformal time mesh. */
int camb_source_grid_valid(const camb_scalar_sampling_t *sampling);

#endif
