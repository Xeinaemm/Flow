#ifndef CAMB_BIAS_GRID_H
#define CAMB_BIAS_GRID_H
#include <stddef.h>

/* Both increasing axes have at least two nodes. Output has 3*nx*ny entries. */
int camb_bias_grid_derivatives(const double *x, size_t nx, const double *y,
			       size_t ny, const double *values, double *out);
double camb_bias_grid_value(const double *x, size_t nx, const double *y,
			    size_t ny, const double *values,
			    const double *derivatives, double z, double k);
#endif
