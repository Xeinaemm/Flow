#ifndef CMB_JSON_H
#define CMB_JSON_H

#include <helpers/real.h>

/** Supported scalar types and the catch-all category for other valid JSON values. */
typedef enum { CMB_JSON_STRING, CMB_JSON_INTEGER, CMB_JSON_NUMBER, CMB_JSON_OTHER } cmb_json_kind_t;

/** Borrowed top-level JSON value valid during a reader callback. */
typedef struct {
  cmb_json_kind_t kind;
  real_t number;
  const char* text;
} cmb_json_value_t;

/** Inspect one top-level member while parsing a JSON object.
 * @param context User context supplied to the reader.
 * @param key Member name valid only during the call.
 * @param value Parsed value whose string storage expires on return.
 * @return Zero to continue, nonzero to reject the object.
 */
typedef int (*cmb_json_member_t)(void* context, const char* key, const cmb_json_value_t* value);

/** Read a single JSON object.
 * The callback sees only top-level members. Strings and keys are valid only
 * during the call. Nested metadata is checked for valid syntax but does not
 * allocate an object tree.
 * @param json NUL-terminated JSON text (optional UTF-8 BOM is skipped).
 * @param member Callback invoked for each top-level member.
 * @param context Caller context forwarded to @p member.
 * @return Zero on success, or 1 on invalid input or if the callback rejects a field.
 */
int cmb_json_fields(const char* json, cmb_json_member_t member, void* context);

#endif
