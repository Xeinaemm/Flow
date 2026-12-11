#ifndef CAMB_SECOND_ORDER_H
#define CAMB_SECOND_ORDER_H

#include <flow_real.h>
#include <stddef.h>

typedef struct {
  real_t density, velocity, density_velocity;
} camb_second_order_ratio_t;

/** Compute CAMB's perturbative nonlinear amplitude ratios for one redshift.
 * Supply a positive, increasing k/h grid in h/Mpc and positive linear
 * matter power in (Mpc/h)^3. Output has one row per grid node. This model
 * is intended for high redshift where the correction is perturbative.
 * Returns zero on success. Discard output on failure.
 */
int camb_second_order_ratios(const real_t *kh, const real_t *linear,
			     size_t count, camb_second_order_ratio_t *out);

#endif
