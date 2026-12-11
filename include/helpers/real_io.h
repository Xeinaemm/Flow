#ifndef REAL_IO_H
#define REAL_IO_H

#include <helpers/real.h>
#include <stddef.h>
#include <stdio.h>

/** Buffer size for formatted real_t text in bytes.
 * Accounts for sign, radix point, signed four-digit exponent, and NUL.
 * The same bound covers fixed-point output down to exponent -4. */
enum { REAL_TEXT_CAPACITY = REPORT_DIGITS + 9 };

/** Parse a decimal string directly to binary128 using strtod end-pointer rules.
 * Preserves representable subnormals. With errno initially zero, ERANGE
 * indicates overflow or a nonzero magnitude that rounded to zero.
 * @param text NUL-terminated input string in the C locale.
 * @param end Optional output receiving the first unparsed character.
 * @return Parsed binary128 value. */
real_t real_parse(const char* text, char** end);

/** Read one complete, finite, whitespace-delimited binary128 value.
 * Accepts finite subnormals; rejects overflow and underflow to zero.
 * @param stream Open input stream positioned at or before the token.
 * @param value Caller-owned destination updated only on success.
 * @return Zero on success, nonzero on invalid input, I/O error, or NULL arguments. */
int real_read(FILE* stream, real_t* value);

/** Parse a row of finite binary128 values with an optional # comment.
 * Accepts finite subnormals; rejects overflow and underflow to zero.
 * @param line NUL-terminated input line.
 * @param values Caller-owned output array.
 * @param capacity Maximum number of entries writable to @p values.
 * @return Parsed field count on success, or -1 on error or overflow of @p capacity. */
int real_read_row(const char* line, real_t* values, size_t capacity);

/** Format a finite binary128 value to REPORT_DIGITS significant digits in the C locale.
 * @param text Caller-owned output buffer of size REAL_TEXT_CAPACITY.
 * @param value Value to format.
 * @return @p text on success, or "null" for non-finite values or formatting errors. */
const char* real_format(char text[REAL_TEXT_CAPACITY], real_t value);

/** Round a finite value to the same decimal representation a reader sees.
 * Lossless for finite binary128 values when REPORT_DIGITS == __FLT128_DECIMAL_DIG__.
 * Leaves @p value unmodified on failure.
 * @param value Pointer to the value to round in place.
 * @return Zero on success, nonzero if @p value is NULL or non-finite. */
int real_round_for_output(real_t* value);

/** Format a value in a separate block-local buffer for each invocation.
 * @param value Binary128 number to report.
 * @return Decimal text for the current block, or the string "null" as in real_format.
 */
#define REAL_TEXT(value) real_format((char[REAL_TEXT_CAPACITY]){0}, (value))

#endif
