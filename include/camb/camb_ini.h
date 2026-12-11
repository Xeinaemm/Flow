#ifndef CAMB_INI_H
#define CAMB_INI_H

#include <helpers/real.h>
#include <stddef.h>
#include <stdio.h>

/** CAMB's flat parameter format, with INCLUDE and DEFAULT files. The reader
 * owns the values, keeps source locations and records the first input error.
 * Call camb_ini_close after processing a non-NULL result. The optional error
 * stream is borrowed. Keys and logical values are case independent. */
typedef struct camb_ini camb_ini_t;
/** Open and parse a CAMB parameter file with INCLUDE and DEFAULT support.
 * The reader owns all stored values; the optional error stream is borrowed.
 * @param path Root parameter file path.
 * @param errors Optional stream for the first diagnostic message.
 * @return Newly allocated reader handle to free with camb_ini_close, or NULL on error.
 */
camb_ini_t* camb_ini_open(const char* path, FILE* errors);
/** Free a reader handle and all owned strings and entries.
 * @param ini Reader handle, or NULL.
 */
void camb_ini_close(camb_ini_t* ini);

/** Look up a key, returning the supplied default if absent. Returned strings
 * remain valid until close. An invalid present value records an error and
 * returns the default. Check camb_ini_ok before using the combined inputs.
 * @param ini Reader handle.
 * @param key Case-insensitive key name.
 * @param fallback Value returned when the key is absent.
 * @return Borrowed value valid until camb_ini_close, or fallback if absent.
 */
const char* camb_ini_text(camb_ini_t* ini, const char* key, const char* fallback);
/** Compare a string value case insensitively.
 * @param ini Reader handle.
 * @param key Case-insensitive key name.
 * @param value Expected string value.
 * @param absent Result returned when the key is unspecified.
 * @return Nonzero on match (or absent when unset), zero otherwise.
 */
int camb_ini_matches(camb_ini_t* ini, const char* key, const char* value, int absent);
/** Parse one finite real value.
 * Records an error and returns fallback if the present value is invalid.
 * @param ini Reader handle.
 * @param key Case-insensitive key name.
 * @param fallback Value returned when absent or invalid.
 * @return Parsed real value, or fallback when absent or invalid.
 */
real_t camb_ini_real(camb_ini_t* ini, const char* key, real_t fallback);
/** Parse a base-10 integer within the range of int.
 * Records an error and returns fallback if the present value is invalid.
 * @param ini Reader handle.
 * @param key Case-insensitive key name.
 * @param fallback Value returned when absent or invalid.
 * @return Parsed integer, or fallback when absent or invalid.
 */
int camb_ini_integer(camb_ini_t* ini, const char* key, int fallback);
/** Parse a case-insensitive logical value (t/true/.true./1 or f/false/.false./0).
 * Records an error and returns fallback if the present value is invalid.
 * @param ini Reader handle.
 * @param key Case-insensitive key name.
 * @param fallback Value returned when absent or invalid.
 * @return 1 for true, 0 for false, or fallback when absent or invalid.
 */
int camb_ini_logical(camb_ini_t* ini, const char* key, int fallback);

/** Read exactly count values, separated by whitespace or commas. Return
 * nonzero and leave output unchanged on invalid or absent input.
 * @param ini Reader handle.
 * @param key Case-insensitive key name.
 * @param out Destination array of length count.
 * @param count Number of values required.
 * @return Zero on success, one on failure.
 */
int camb_ini_array(camb_ini_t* ini, const char* key, real_t* out, size_t count);

/** Allocate a path resolved relative to the containing parameter file.
 * @param ini Reader handle.
 * @param key Case-insensitive key name.
 * @return Heap-allocated path owned by the caller, or NULL on absent or invalid value.
 */
char* camb_ini_path(camb_ini_t* ini, const char* key);

/** Record a model-specific input error at a key's source location.
 * @param ini Reader handle.
 * @param key Key name whose location is reported when found.
 * @param message Diagnostic message.
 */
void camb_ini_error(camb_ini_t* ini, const char* key, const char* message);
/** Return whether a reader is non-NULL and has recorded no errors.
 * @param ini Reader handle.
 * @return Nonzero if valid with no error recorded, zero otherwise.
 */
int camb_ini_ok(const camb_ini_t* ini);
/** Reject unused keys so a misspelled physical input cannot silently default.
 * @param ini Reader handle.
 * @return Zero if valid and every key was read, one otherwise.
 */
int camb_ini_check_used(camb_ini_t* ini);

#endif
