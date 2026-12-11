/* Flat numeric nuisance objects and JSONL spectrum records. */
#include <cmb/cmb_json.h>
#include <ctype.h>
#include <errno.h>
#include <helpers/real_io.h>
#include <stdlib.h>
#include <string.h>

/** Limits and ASCII character bounds for JSON tokenization. */
enum {
  string_capacity = 256, /**< Longest decoded Flow key or scalar string, including NUL. */
  maximum_depth = 16,    /**< Limit nesting even in ignored metadata. */
  unicode_digits = 4,
  hex_radix = 16,
  first_printable = 0x20,
  last_ascii = 0x7f
};

/** Skip ASCII JSON whitespace.
 * @param p Input cursor.
 * @return Pointer to the first non-whitespace byte. */
static const char* spaces(const char* p) { return p + strspn(p, " \t\r\n"); }

/** Test whether a byte is an ASCII decimal digit.
 * @param c Character to inspect.
 * @return Nonzero if @p c is between `'0'` and `'9'`. */
static int digit(char c) { return c >= '0' && c <= '9'; }

/** Parse a JSON string token into an optional ASCII buffer.
 * All scalar names and labels in these two formats are ASCII. Accept JSON
 * escapes for them and reject embedded NUL or a truncated token.
 * @param p Cursor positioned at the opening quote.
 * @param out Optional output buffer of size @c string_capacity, or NULL to validate only.
 * @return Pointer past the closing quote, or NULL on invalid syntax or overflow. */
static const char* string_token(const char* p, char* out) {
  size_t used = 0;
  if (*p++ != '"') return NULL;
  while (*p != '"') {
    unsigned c = (unsigned char)*p++;
    if (c < first_printable || c > last_ascii) return NULL;
    if (c == '\\') {
      static const char escapes[] = "\"\\/bfnrt";
      static const char decoded[] = "\"\\/\b\f\n\r\t";
      if (*p == 'u') {
        ++p;
        c = 0;
        for (size_t i = 0; i < unicode_digits; ++i) {
          static const char hex[] = "0123456789abcdef";
          if (!*p) return NULL;
          const char* h = strchr(hex, tolower((unsigned char)*p++));
          if (!h) return NULL;
          c = c * hex_radix + (unsigned)(h - hex);
        }
        if (!c || c > last_ascii) return NULL;
      } else {
        const char* e = *p ? strchr(escapes, *p++) : NULL;
        if (!e) return NULL;
        c = (unsigned char)decoded[e - escapes];
      }
    }
    if (out) {
      if (used + 1 >= string_capacity) return NULL;
      out[used++] = (char)c;
    }
  }
  if (out) out[used] = '\0';
  return p + 1;
}

/** Parse and strictly validate a JSON number token.
 * Validate the JSON grammar before conversion. real_parse alone also accepts
 * hexadecimal floats, NaN and numbers with a leading plus or leading zeros.
 * @param p Cursor positioned at the start of the number.
 * @param value Output token kind (integer or number) and parsed value.
 * @return Pointer past the number token, or NULL on invalid syntax or non-finite/underflowed value. */
static const char* number_token(const char* p, cmb_json_value_t* value) {
  const char* start = p;
  if (*p == '-') ++p;
  if (!digit(*p)) return NULL;
  if (*p == '0')
    ++p;
  else
    while (digit(*p)) ++p;
  value->kind = CMB_JSON_INTEGER;
  if (*p == '.') {
    value->kind = CMB_JSON_NUMBER;
    if (!digit(*++p)) return NULL;
    while (digit(*p)) ++p;
  }
  if (*p == 'e' || *p == 'E') {
    value->kind = CMB_JSON_NUMBER;
    ++p;
    if (*p == '-' || *p == '+') ++p;
    if (!digit(*p)) return NULL;
    while (digit(*p)) ++p;
  }
  char* end;
  errno = 0;
  value->number = real_parse(start, &end);
  if (end != p || !real_isfinite(value->number) || (errno == ERANGE && value->number == 0.)) return NULL;
  return p;
}

/** Parse a JSON object or array, optionally reporting top-level members.
 * @param p Cursor positioned at `'{'` or `'['`.
 * @param depth Current container nesting depth (1 at the root object).
 * @param member Callback invoked for top-level object members, or NULL to validate nested containers.
 * @param context Caller context forwarded to @p member.
 * @return Pointer past the closing brace or bracket, or NULL on error or callback rejection. */
static const char* container(const char* p, unsigned depth, cmb_json_member_t member, void* context) {
  if (depth > maximum_depth) return NULL;
  int object = *p == '{';
  char close = object ? '}' : ']';
  p = spaces(p + 1);
  if (*p == close) return p + 1;
  for (;;) {
    char key[string_capacity], text[string_capacity];
    cmb_json_value_t value = {.kind = CMB_JSON_OTHER};
    if (object) {
      p = string_token(p, member ? key : NULL);
      if (!p) return NULL;
      p = spaces(p);
      if (*p != ':') return NULL;
      p = spaces(p + 1);
    }
    if (*p == '{' || *p == '[')
      p = container(p, depth + 1, NULL, NULL);
    else if (*p == '"') {
      p = string_token(p, member ? text : NULL);
      value.kind = CMB_JSON_STRING;
      value.text = text;
    } else if (!strncmp(p, "true", sizeof "true" - 1))
      p += sizeof "true" - 1;
    else if (!strncmp(p, "false", sizeof "false" - 1))
      p += sizeof "false" - 1;
    else if (!strncmp(p, "null", sizeof "null" - 1))
      p += sizeof "null" - 1;
    else
      p = number_token(p, &value);
    if (!p || (member && member(context, key, &value))) return NULL;
    p = spaces(p);
    if (*p == close) return p + 1;
    if (*p != ',') return NULL;
    p = spaces(p + 1);
  }
}

int cmb_json_fields(const char* json, cmb_json_member_t member, void* context) {
  static const char bom[] = "\xef\xbb\xbf";
  if (!json || !member) return 1;
  if (!strncmp(json, bom, sizeof bom - 1)) json += sizeof bom - 1;
  const char* p = spaces(json);
  if (*p != '{') return 1;
  p = container(p, 1, member, context);
  return !p || *spaces(p);
}
