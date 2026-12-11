/* Native reader for CAMB parameter files. No environment expansion or
 * output-file actions are performed while reading a model. */
#include <camb/camb_ini.h>
#include <ctype.h>
#include <errno.h>
#include <helpers/file.h>
#include <helpers/real_io.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/** Fixed bounds for included parameter files, assignments, and line length. */
enum { max_input_files = 64, max_include_depth = 12, max_assignments = 4096, max_line_length = 8192 };

/** One parsed key-value assignment and its source location. */
struct entry {
  const char* file;
  size_t line;
  char *key, *value;
  int used;
};

/** Owning reader state for a CAMB parameter file hierarchy. */
struct camb_ini {
  FILE* errors;
  int failed;
  char* file[max_input_files];
  size_t files, count, capacity;
  struct entry* entry;
};

/** Pending INCLUDE or DEFAULT directive collected from the current file. */
struct include {
  char* path;
  int defaults;
};

/** Trim leading and trailing ASCII whitespace in place.
 * @param s Mutable NUL-terminated string.
 * @return Pointer to the trimmed substring within s. */
static char* trim(char* s) {
  while (isspace((unsigned char)*s)) ++s;
  size_t n = strlen(s);
  while (n && isspace((unsigned char)s[n - 1])) s[--n] = 0;
  return s;
}

/** Compare two strings ignoring ASCII case.
 * @param a First NUL-terminated string.
 * @param b Second NUL-terminated string.
 * @return Nonzero if equal ignoring case, zero otherwise. */
static int same(const char* a, const char* b) {
  while (*a && *b) {
    if (tolower((unsigned char)*a++) != tolower((unsigned char)*b++)) return 0;
  }
  return *a == *b;
}

/** Resolve a path relative to the directory of an enclosing file.
 * @param file Containing file path, or NULL to copy path directly.
 * @param path Requested relative or absolute path.
 * @return Heap-allocated path owned by the caller, or NULL on error. */
static char* relative_path(const char* file, const char* path) {
  size_t prefix = 0;
  if (!path || !*path) return NULL;
  if (file && path[0] != '/' && path[0] != '\\' && path[1] != ':')
    for (size_t j = 0; file[j]; ++j)
      if (file[j] == '/' || file[j] == '\\') prefix = j + 1;
  size_t len = strlen(path);
  if (len >= SIZE_MAX - prefix) return NULL;
  char* result = malloc(prefix + len + 1);
  if (result) {
    if (prefix) memcpy(result, file, prefix);
    memcpy(result + prefix, path, len + 1);
  }
  return result;
}

/** Find an entry by case-insensitive key match.
 * @param ini Reader handle.
 * @param key Key name to search for.
 * @return Matching entry, or NULL if absent or invalid. */
static struct entry* lookup(camb_ini_t* ini, const char* key) {
  if (ini && key)
    for (size_t i = 0; i < ini->count; ++i)
      if (same(ini->entry[i].key, key)) return &ini->entry[i];
  return NULL;
}

/** Record the first error on a reader and optionally print it.
 * @param ini Reader handle.
 * @param path Source file path for the diagnostic.
 * @param line One-based line number, or zero when unavailable.
 * @param key Optional key name associated with the error.
 * @param reason Diagnostic message. */
static void failure(camb_ini_t* ini, const char* path, size_t line, const char* key, const char* reason) {
  if (!ini || ini->failed) return;
  if (ini->errors) {
    fprintf(ini->errors, "%s", path);
    if (line) fprintf(ini->errors, " (line %zu)", line);
    if (key) fprintf(ini->errors, " [%s]", key);
    fprintf(ini->errors, " %s\n", reason);
  }
  ini->failed = 1;
}

void camb_ini_error(camb_ini_t* ini, const char* key, const char* message) {
  if (!ini) return;
  struct entry* e = lookup(ini, key);
  failure(ini, e ? e->file : ini->file[0], e ? e->line : 0, key, message);
}

/** Trim and strip one matching pair of single or double quotes in place.
 * @param text Mutable NUL-terminated token.
 * @return Unquoted substring, or NULL on unbalanced quotes or trailing text. */
static char* unquote(char* text) {
  char* s = trim(text);
  if (*s != '"' && *s != '\'') return s;
  char* end = strchr(s + 1, *s);
  if (!end || *trim(end + 1)) return NULL;
  *end = 0;
  return s + 1;
}

/** Store one key-value assignment, rejecting duplicates outside defaults.
 * @param ini Reader handle.
 * @param file Source file path owned by ini.
 * @param line One-based line number.
 * @param defaults Nonzero when reading a lower-priority DEFAULT file.
 * @param key Assignment key.
 * @param value Assignment value. */
static void insert(camb_ini_t* ini, const char* file, size_t line, int defaults, const char* key, const char* value) {
  if (lookup(ini, key)) {
    if (!defaults) failure(ini, file, line, key, "Duplicate assignment");
    return;
  }
  if (ini->count == max_assignments) {
    failure(ini, file, line, key, "Too many assignments");
    return;
  }
  if (ini->count == ini->capacity) {
    const size_t initial_entries = 128;
    size_t n = ini->capacity ? 2 * ini->capacity : initial_entries;
    struct entry* entries = realloc(ini->entry, n * sizeof *entries);
    if (!entries) {
      failure(ini, file, line, key, "Out of memory");
      return;
    }
    ini->capacity = n;
    ini->entry = entries;
  }
  size_t offset = strlen(key) + 1;
  size_t bytes = strlen(value) + 1;
  char* copy = malloc(offset + bytes);
  if (!copy) {
    failure(ini, file, line, key, "Out of memory");
    return;
  }
  memcpy(copy, key, offset);
  memcpy(copy + offset, value, bytes);
  ini->entry[ini->count++] = (struct entry){file, line, copy, copy + offset, 0};
}

/** Read one file and recursively process INCLUDE then DEFAULT directives.
 * The file name is owned by ini after entry. All local definitions are read
 * first, then includes, then lower-priority defaults, regardless of where
 * the directives appeared. Both cycles and wide trees are bounded.
 * @param ini Reader handle.
 * @param path Heap-allocated path whose ownership transfers to ini (or is freed on error).
 * @param depth Current include nesting depth.
 * @param defaults Nonzero when inside a DEFAULT include tree. */
static void read_file(camb_ini_t* ini, char* path, unsigned depth, int defaults) {
  if (depth >= max_include_depth || ini->files == max_input_files) {
    failure(ini, path, 0, NULL, "Include depth or file count exceeded");
    free(path);
    return;
  }
  ini->file[ini->files++] = path;
  FILE* stream = open_input(path);
  if (!stream) {
    failure(ini, path, 0, NULL, "Cannot open CAMB input");
    return;
  }
  struct include nested[max_input_files];
  size_t files = 0;
  for (size_t line = 1; !ini->failed; ++line) {
    char buffer[max_line_length + 1];
    size_t n = 0;
    int ch;
    while ((ch = fgetc(stream)) != EOF && ch != '\n') {
      if (!ch || n == max_line_length) {
        failure(ini, path, line, NULL, "Invalid or oversized input line");
        break;
      }
      buffer[n++] = (char)ch;
    }
    if (ini->failed || (!n && ch == EOF)) break;
    buffer[n] = 0;
    const char bom[] = "\xef\xbb\xbf";
    char* s = buffer;
    if (line == 1 && !strncmp(s, bom, sizeof bom - 1)) s += sizeof bom - 1;
    char quote = 0;
    for (char* p = s; *p; ++p) {
      if (quote) {
        if (*p == quote) quote = 0;
      } else if (*p == '"' || *p == '\'') {
        quote = *p;
      } else if (*p == '#' || *p == '!' || *p == ';') {
        *p = 0;
        break;
      }
    }
    s = trim(s);
    if (!*s || !strncmp(s, "COMMENT", sizeof "COMMENT" - 1)) continue;
    if (same(s, "END")) break;
    char* eq = strchr(s, '=');
    if (eq) {
      *eq = 0;
      char *key = trim(s), *value = unquote(eq + 1);
      if (!*key || strpbrk(key, " \t\r\n") || !value || quote)
        failure(ini, path, line, NULL, "Malformed assignment");
      else
        insert(ini, path, line, defaults, key, value);
      continue;
    }
    char* open = strchr(s, '(');
    size_t end = strlen(s) - 1;
    if (!open || s[end] != ')' || files == max_input_files) {
      failure(ini, path, line, NULL, "Expected a key, INCLUDE or DEFAULT");
      break;
    }
    *open = 0;
    s[end] = 0;
    char* kind = trim(s);
    int fallback = same(kind, "default");
    char* name = unquote(open + 1);
    if ((!fallback && !same(kind, "include")) || !name || !*name) {
      failure(ini, path, line, NULL, "Invalid include directive");
      break;
    }
    char* child = relative_path(path, name);
    if (!child)
      failure(ini, path, line, NULL, "Cannot resolve include path");
    else
      nested[files++] = (struct include){child, fallback};
  }
  if (ferror(stream)) failure(ini, path, 0, NULL, "Input read error");
  fclose(stream);
  for (int pass = 0; pass <= 1; ++pass)
    for (size_t j = 0; j < files; ++j)
      if (nested[j].defaults == pass) {
        if (ini->failed)
          free(nested[j].path);
        else
          read_file(ini, nested[j].path, depth + 1, defaults || pass);
      }
}

camb_ini_t* camb_ini_open(const char* path, FILE* errors) {
  char* name = relative_path(NULL, path);
  if (!name) return NULL;
  camb_ini_t* ini = calloc(1, sizeof *ini);
  if (!ini) {
    free(name);
    return NULL;
  }
  ini->errors = errors;
  read_file(ini, name, 0, 0);
  if (ini->failed) {
    camb_ini_close(ini);
    return NULL;
  }
  return ini;
}

void camb_ini_close(camb_ini_t* ini) {
  if (!ini) return;
  for (size_t j = 0; j < ini->files; ++j) free(ini->file[j]);
  for (size_t j = 0; j < ini->count; ++j) free(ini->entry[j].key);
  free(ini->entry);
  free(ini);
}

int camb_ini_ok(const camb_ini_t* ini) { return ini && !ini->failed; }

int camb_ini_check_used(camb_ini_t* ini) {
  if (!camb_ini_ok(ini)) return 1;
  for (size_t j = 0; j < ini->count; ++j) {
    const struct entry* e = &ini->entry[j];
    if (!e->used) {
      failure(ini, e->file, e->line, e->key, "Unknown or unsupported CAMB input");
      return 1;
    }
  }
  return 0;
}

const char* camb_ini_text(camb_ini_t* ini, const char* key, const char* fallback) {
  struct entry* e = lookup(ini, key);
  if (!e) return fallback;
  e->used = 1;
  return e->value;
}

int camb_ini_matches(camb_ini_t* ini, const char* key, const char* value, int absent) {
  const char* s = camb_ini_text(ini, key, NULL);
  return s ? value && same(s, value) : absent;
}

char* camb_ini_path(camb_ini_t* ini, const char* key) {
  struct entry* e = lookup(ini, key);
  char* result = NULL;
  if (e) {
    e->used = 1;
    result = relative_path(e->file, e->value);
  }
  if (!result) camb_ini_error(ini, key, "Expected a file name");
  return result;
}

int camb_ini_logical(camb_ini_t* ini, const char* key, int fallback) {
  const char* s = camb_ini_text(ini, key, NULL);
  if (!s) return fallback;
  if (same(s, "t") || same(s, "true") || same(s, ".true.") || same(s, "1")) return 1;
  if (same(s, "f") || same(s, "false") || same(s, ".false.") || same(s, "0")) return 0;
  camb_ini_error(ini, key, "Expected a logical value");
  return fallback;
}

int camb_ini_integer(camb_ini_t* ini, const char* key, int fallback) {
  const char* s = camb_ini_text(ini, key, NULL);
  if (!s) return fallback;
  char* end;
  errno = 0;
  long n = strtol(s, &end, 10);
  if (errno || end == s || *end || n < INT_MIN || n > INT_MAX) {
    camb_ini_error(ini, key, "Expected an integer");
    return fallback;
  }
  return (int)n;
}

/** Parse exactly count finite real values separated by whitespace or commas.
 * Converts Fortran D exponents before parsing, never via double. Rejects
 * adjacent tokens without an actual separator and empty list fields.
 * @param s Input text starting at the first number.
 * @param out Destination buffer of length count.
 * @param count Expected number of values.
 * @return Zero on success, one on malformed, nonfinite, or trailing input. */
static int numbers(const char* s, real_t* out, size_t count) {
  enum { number_capacity = 128 };
  for (size_t j = 0; j < count; ++j) {
    char field[number_capacity], *end;
    size_t n = 0;
    while (*s && *s != ',' && !isspace((unsigned char)*s)) {
      if (n + 1 == sizeof field) return 1;
      field[n++] = *s == 'D' || *s == 'd' ? 'e' : *s;
      ++s;
    }
    field[n] = 0;
    errno = 0;
    real_t x = real_parse(field, &end);
    if (!n || errno == ERANGE || *end || !real_isfinite(x)) return 1;
    out[j] = x;
    while (isspace((unsigned char)*s)) ++s;
    if (j + 1 < count && *s == ',') {
      ++s;
      while (isspace((unsigned char)*s)) ++s;
    }
  }
  return *s != 0;
}

real_t camb_ini_real(camb_ini_t* ini, const char* key, real_t fallback) {
  const char* s = camb_ini_text(ini, key, NULL);
  real_t x;
  if (!s) return fallback;
  if (numbers(s, &x, 1)) {
    camb_ini_error(ini, key, "Expected a finite number");
    return fallback;
  }
  return x;
}

int camb_ini_array(camb_ini_t* ini, const char* key, real_t* out, size_t count) {
  const char* s = camb_ini_text(ini, key, NULL);
  real_t* work = s && out && count && count <= max_line_length ? malloc(count * sizeof *work) : NULL;
  if (!work || numbers(s, work, count)) {
    free(work);
    camb_ini_error(ini, key, "Expected a list of the requested length");
    return 1;
  }
  memcpy(out, work, count * sizeof *out);
  free(work);
  return 0;
}
