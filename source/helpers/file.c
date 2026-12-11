#include <helpers/file.h>
#include <stdlib.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
static wchar_t* wide(const char* s) {
  if (!s) return NULL;
  int n = MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, s, -1, NULL, 0);
  if (!n) return NULL;
  wchar_t* w = calloc((size_t)n, sizeof *w);
  if (w && !MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, s, -1, w, n)) {
    free(w);
    w = NULL;
  }
  return w;
}

FILE* open_input(const char* p) {
  wchar_t* w = wide(p);
  if (!w) return NULL;
  FILE* f = _wfopen(w, L"rb");
  free(w);
  return f;
}
#else
FILE* open_input(const char* path) { return path ? fopen(path, "rb") : NULL; }
#endif
