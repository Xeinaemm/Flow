#ifndef PLANCK_FITS_H
#define PLANCK_FITS_H

#include <helpers/real.h>
#include <stdint.h>
#include <stdio.h>

enum { FITS_BLOCK = 2880, FITS_CARD = 80 };

/** Check the dimensions of a binary64 image and advance to its data. */
int planck_fits_image_header(FILE* file, int dimensions, const int* axes);
/** Read count big-endian binary64 values into out. Return nonzero on error. */
int planck_fits_read_f64(FILE* file, real_t* out, size_t count);

/** Check a one-dimensional signed 64-bit FITS image and read its values. */
int planck_fits_read_i64_vector(FILE* file, int64_t* out, int count);

#endif
