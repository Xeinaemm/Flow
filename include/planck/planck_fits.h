#ifndef PLANCK_FITS_H
#define PLANCK_FITS_H

#include <helpers/real.h>
#include <stdint.h>
#include <stdio.h>

/** FITS block and header card lengths in bytes. */
enum { FITS_BLOCK = 2880, FITS_CARD = 80 };

/** Check the dimensions of a binary64 image and advance to its data.
 * @param file Open FITS stream positioned at the start of an HDU header.
 * @param dimensions Required axis count (1..3).
 * @param axes Expected length along each axis.
 * @return Zero on success, one on invalid header or dimension mismatch.
 */
int planck_fits_image_header(FILE* file, int dimensions, const int* axes);
/** Read @p count big-endian binary64 values into @p out.
 * @param file Open FITS stream positioned at the image payload.
 * @param out Caller-owned destination array of length @p count.
 * @param count Number of IEEE binary64 values to read.
 * @return Zero on success, nonzero on error.
 */
int planck_fits_read_f64(FILE* file, real_t* out, size_t count);

/** Check a one-dimensional signed 64-bit FITS image and read its values.
 * @param file Open FITS stream positioned at the start of an HDU header.
 * @param out Caller-owned destination array of length @p count.
 * @param count Expected nonnegative number of signed 64-bit entries.
 * @return Zero on success, one on invalid arguments, header mismatch, or read error.
 */
int planck_fits_read_i64_vector(FILE* file, int64_t* out, int count);

#endif
