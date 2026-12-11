#ifndef CAMB_BIAS_GRID_H
#define CAMB_BIAS_GRID_H
#include <helpers/real.h>
#include <stddef.h>

/* Both increasing axes have at least two nodes. Output has 3*nx*ny entries. */
int camb_bias_grid_derivatives(const real_t* x, size_t nx, const real_t* y, size_t ny, const real_t* values,
                               real_t* out);
real_t camb_bias_grid_value(const real_t* x, size_t nx, const real_t* y, size_t ny, const real_t* values,
                            const real_t* derivatives, real_t z, real_t k);
#endif
