#ifndef CMB_JSON_H
#define CMB_JSON_H

#include <flow_real.h>

/* Read a single JSON object. The callback sees only top-level members.
 * Strings and keys are valid only during the call. Nested metadata is
 * checked for valid syntax but does not allocate an object tree. */
typedef enum {
  CMB_JSON_STRING,
  CMB_JSON_INTEGER,
  CMB_JSON_NUMBER,
  CMB_JSON_OTHER
} cmb_json_kind_t;

typedef struct {
  cmb_json_kind_t kind;
  real_t number;
  const char *text;
} cmb_json_value_t;

typedef int (*cmb_json_member_t)(void *context, const char *key,
				 const cmb_json_value_t *value);

/* Return nonzero on invalid input or if the callback rejects a field. */
int cmb_json_fields(const char *json, cmb_json_member_t member, void *context);

#endif
