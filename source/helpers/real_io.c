#include <ctype.h>
#include <errno.h>
#include <helpers/real_io.h>
#include <limits.h>

real_t real_parse(const char* text, char** end) {
  /* Converting a rounded decimal back to a subnormal can signal underflow
   * even when the binary result is exactly the value that Flow wrote. */
  int previous = errno;
  errno = 0;
  real_t value = strtoflt128(text, end);
  if (!errno || (errno == ERANGE && value != 0. && real_fabs(value) <= REAL_MIN)) errno = previous;
  return value;
}

int real_read(FILE* stream, real_t* value) {
  enum { field_capacity = 128 };
  char field[field_capacity], *end;
  size_t length = 0;
  if (!stream || !value) return 1;
  int ch;
  do {
    ch = fgetc(stream);
  } while (ch != EOF && isspace(ch));
  while (ch != EOF && !isspace(ch)) {
    if (length + 1 == sizeof field || !ch) return 1;
    field[length++] = (char)ch;
    ch = fgetc(stream);
  }
  if (!length || ferror(stream)) return 1;
  field[length] = 0;
  errno = 0;
  real_t parsed = real_parse(field, &end);
  if (errno == ERANGE || end != field + length || !real_isfinite(parsed)) return 1;
  *value = parsed;
  return 0;
}

int real_read_row(const char* line, real_t* values, size_t capacity) {
  if (!line || !values) return -1;
  size_t count = 0;
  for (;;) {
    while (isspace((unsigned char)*line)) ++line;
    if (!*line || *line == '#') return (int)count;
    if (count == capacity || count == INT_MAX) return -1;
    char* end;
    errno = 0;
    real_t x = real_parse(line, &end);
    if (end == line || errno == ERANGE || !real_isfinite(x) || (*end && !isspace((unsigned char)*end) && *end != '#'))
      return -1;
    values[count++] = x;
    line = end;
  }
}

const char* real_format(char text[REAL_TEXT_CAPACITY], real_t value) {
  if (!real_isfinite(value)) return "null";
  int n = quadmath_snprintf(text, REAL_TEXT_CAPACITY, "%.*Qg", REPORT_DIGITS, value);
  return n > 0 && n < REAL_TEXT_CAPACITY ? text : "null";
}

int real_round_for_output(real_t* value) {
  if (!value) return 1;
  char* end;
  const char* decimal = REAL_TEXT(*value);
  real_t rounded = real_parse(decimal, &end);
  if (end == decimal || *end || !real_isfinite(rounded)) return 1;
  *value = rounded;
  return 0;
}
