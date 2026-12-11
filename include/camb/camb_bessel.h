#ifndef CAMB_BESSEL_H
#define CAMB_BESSEL_H

#include <flow_real.h>
#include <camb/camb_sampling.h>

/** CAMB's BJL approximation to the spherical Bessel function. Returns NaN
 * for nonfinite x or a negative order. For the direct recurrence use
 * cmb_spherical_bessel from cmb_projection.h. */
real_t camb_bessel_j(int ell, real_t x);

/** Lower argument cutoff used in the sampled flat line-of-sight integral. */
real_t camb_bessel_cutoff(int ell);

/** Fill two arrays [ell_count][bessel.count] for a scalar sampling returned
 * by camb_scalar_sampling. Each row contains the truncated CAMB radial
 * function and its natural cubic curvature. */
int camb_bessel_table(const camb_scalar_sampling_t *sampling, unsigned workers,
		      real_t *values, real_t *second);

#endif
