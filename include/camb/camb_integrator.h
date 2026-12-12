#ifndef CAMB_INTEGRATOR_H
#define CAMB_INTEGRATOR_H

#include <stddef.h>
#include <late_background.h>

/* Cubic Hermite interpolation in conformal time, using a' = a H_conf.
 * Interpolating rho_gamma or rho_m directly biases the radiation-era
 * source at each RK substep. Scale the left density by (a_left/a)^n
 * instead, with n=4 for radiation and n=3 for nonrelativistic matter. */
typedef struct {
  double a, conformal_hubble, ratio;
} camb_expansion_t;

static inline camb_expansion_t camb_expansion_at(const late_point_t *left,
						 double u)
{
  const late_point_t *right = left + 1;
  double dt = right->eta - left->eta;
  double slope = (right->a - left->a) / dt;
  double v0 = left->a * left->conformal_hubble;
  double v1 = right->a * right->conformal_hubble;
  double a = left->a + u * (right->a - left->a) +
	     dt * u * (1. - u) * ((1. - u) * (v0 - slope) - u * (v1 - slope));
  double v = v0 + u * (v1 - v0) + 3. * u * (1. - u) * (2. * slope - v0 - v1);
  return (camb_expansion_t){a, v / a, left->a / a};
}

/* RHS fraction is the position within the current conformal-time cell. */
typedef int (*camb_cell_rhs_t)(const void *context, size_t index,
			       double fraction, const double *y, double *dy);

/* Advance one cell. The caller supplies 5*count doubles of scratch space. */
int camb_rk4_cell(camb_cell_rhs_t rhs, const void *context, size_t index,
		  double span, double maximum_step, size_t count, double *y,
		  double *scratch);

/* Fourier transform of the normalized spherical top-hat at x >= 0. */
double camb_tophat_window(double x);

#endif
