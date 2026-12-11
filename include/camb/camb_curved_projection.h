#ifndef CAMB_CURVED_PROJECTION_H
#define CAMB_CURVED_PROJECTION_H

#include <camb/camb_angular_transfer.h>

/** Project one radial mode on a nonflat scalar or tensor grid.
 *
 * @param grid Borrowed increasing multipoles and conformal times in Mpc.
 *   Each time region has uniform spacing and shares its last knot with
 *   the next region. The final time is today.
 * @param q Positive radial wavenumber in inverse Mpc. Closed models
 *   require integer q/sqrt(K) of at least three.
 * @param source Array of grid->time.count unweighted source vectors.
 * @param second Natural spline second derivatives at the same times.
 * @param out Distinct caller-owned array of grid->ell_count transfers.
 *   Closed orders at or above q/sqrt(K) receive zero.
 * @return Zero on success. Discard partial output on invalid input,
 *   integration failure or cancellation.
 */
int camb_project_curved_mode(const camb_sampling_t* grid, real_t q, const camb_sampled_transfer_t* source,
                             const camb_sampled_transfer_t* second, camb_sampled_transfer_t* out);

#endif
