#ifndef CAMB_INTEGRATOR_H
#define CAMB_INTEGRATOR_H

#include <stddef.h>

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
