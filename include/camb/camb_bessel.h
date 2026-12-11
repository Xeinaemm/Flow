#ifndef CAMB_BESSEL_H
#define CAMB_BESSEL_H

#include <camb/camb_sampling.h>
#include <helpers/real.h>

/** CAMB's BJL approximation to the spherical Bessel function. Returns NaN
 * for nonfinite x or a negative order. For the direct recurrence use
 * cmb_spherical_bessel from cmb_projection.h.
 * @param ell Nonnegative multipole order.
 * @param x Finite argument.
 * @return Approximate `j_ell(x)`, or NaN for nonfinite `x` or negative `ell`.
 */
real_t camb_bessel_j(int ell, real_t x);

/** Initialize the nonflat line-of-sight equation with CAMB's choice
 * between recurrence and Langer approximation. Output u = r Phi_ell
 * and du/dchi at positive chi in curvature-radius units. sign is +/-1,
 * nu = q R, ell >= 2. Returns zero on success.
 * @param ell Multipole order, 2 <= ell <= ANGULAR_GRID_MAX_ELL.
 * @param sign Curvature sign (+1 closed, -1 open).
 * @param nu Radial mode q R (integer > ell for closed models).
 * @param chi Positive radial distance in curvature-radius units (< pi if closed).
 * @param accuracy Positive accuracy boost controlling the recurrence threshold.
 * @param u Output u = r Phi_ell(chi); must not alias derivative.
 * @param derivative Output du/dchi; must not alias u.
 * @return Zero on success, one on invalid input or nonfinite output.
 */
int camb_hyperspherical_seed(unsigned ell, int sign, real_t nu, real_t chi, real_t accuracy, real_t* u,
                             real_t* derivative);

/** Return the lower argument cutoff used in the sampled flat line-of-sight integral.
 * @param ell Multipole order.
 * @return Cutoff argument below which `j_ell(x)` is truncated to zero.
 */
real_t camb_bessel_cutoff(int ell);

/** Fill two arrays [ell_count][bessel.count] for a scalar sampling returned
 * by camb_scalar_sampling. Each row contains the truncated CAMB radial
 * function and its clamped cubic curvature with analytic endpoint slopes.
 * @param sampling Sampling configuration providing `ell` and `bessel` axes.
 * @param workers Worker thread count (zero for serial execution).
 * @param values Caller-owned `[ell_count][bessel.count]` array of radial values.
 * @param second Distinct caller-owned `[ell_count][bessel.count]` array of second derivatives.
 * @return Zero on success, or one on invalid input, overflow, cancellation, or spline failure.
 */
int camb_bessel_table(const camb_sampling_t* sampling, unsigned workers, real_t* values, real_t* second);

#endif
