#ifndef CAMB_SPLINE_H
#define CAMB_SPLINE_H

#include <stddef.h>

/* x must be increasing. second must have count zero-initialized entries. */
int camb_natural_spline(const double *x, const double *y, size_t count,
			double *second);
double camb_spline_value(const double *x, const double *y, const double *second,
			 size_t count, double point);

#endif
