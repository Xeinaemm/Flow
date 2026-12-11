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
camb_ini_t* camb_ini_open(const char* path, FILE* errors);
void camb_ini_close(camb_ini_t* ini);

/** Look up a key, returning the supplied default if absent. Returned strings
 * remain valid until close. An invalid present value records an error and
 * returns the default. Check camb_ini_ok before using the combined inputs. */
const char* camb_ini_text(camb_ini_t* ini, const char* key, const char* fallback);
/** Compare a string value case insensitively. Return absent if unspecified. */
int camb_ini_matches(camb_ini_t* ini, const char* key, const char* value, int absent);
real_t camb_ini_real(camb_ini_t* ini, const char* key, real_t fallback);
int camb_ini_integer(camb_ini_t* ini, const char* key, int fallback);
int camb_ini_logical(camb_ini_t* ini, const char* key, int fallback);

/** Read exactly count values, separated by whitespace or commas. Return
 * nonzero and leave output unchanged on invalid or absent input. */
int camb_ini_array(camb_ini_t* ini, const char* key, real_t* out, size_t count);

/** Allocate a path relative to the containing file. Caller frees the result. */
char* camb_ini_path(camb_ini_t* ini, const char* key);

/** Record a model-specific input error at a key's source location. */
void camb_ini_error(camb_ini_t* ini, const char* key, const char* message);
int camb_ini_ok(const camb_ini_t* ini);
/** Reject unused keys so a misspelled physical input cannot silently default.
 */
int camb_ini_check_used(camb_ini_t* ini);

#endif
