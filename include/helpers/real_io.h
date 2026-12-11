#ifndef REAL_IO_H
#define REAL_IO_H

#include <helpers/real.h>
#include <stddef.h>
#include <stdio.h>

/* Account for a sign, radix point, signed exponent with four digits, and NUL.
 * The same bound covers fixed-point output down to exponent -4. */
enum { REAL_TEXT_CAPACITY = REPORT_DIGITS + 9 };

/** Parse directly to binary128 with the strtod end-pointer contract.
 * Preserve representable subnormals. With errno initially zero, ERANGE
 * indicates overflow or a nonzero magnitude that rounded to zero. */
real_t real_parse(const char* text, char** end);

/** Read one complete, finite, whitespace-delimited number. Return zero on
 * success. */
int real_read(FILE* stream, real_t* value);

/** Parse a row with an optional # comment. Return the field count or -1. */
int real_read_row(const char* line, real_t* values, size_t capacity);

/** Write the significant digits in the C locale. The caller owns the buffer. */
const char* real_format(char text[REAL_TEXT_CAPACITY], real_t value);

/** Round a finite value to the same decimal representation a reader sees.
 * Lossless for finite binary128 values when REPORT_DIGITS == __FLT128_DECIMAL_DIG__.
 * Return nonzero without modifying the input if it cannot be represented. */
int real_round_for_output(real_t* value);

/* Each expression has separate block-local storage, including multiple
 * numbers in one printf call. No shared scratch buffers or varargs casts. */
#define REAL_TEXT(value) real_format((char[REAL_TEXT_CAPACITY]){0}, (value))

#endif
