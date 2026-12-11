#ifndef FLOW_TEST_CASES_H
#define FLOW_TEST_CASES_H

#include <stdio.h>
#include <string.h>

typedef struct {
  const char *name;
  int (*run)(void);
} test_case_t;

#define TEST_CASE(fn) {#fn, fn}

/* With no selector, the test executable can still run its whole suite. */
static inline int run_test_cases(int argc, char **argv,
				 const test_case_t *cases, size_t count)
{
  if (argc != 1 && (argc != 3 || strcmp(argv[1], "--case"))) {
    fprintf(stderr, "Usage: %s [--case NAME]\n", argv[0]);
    return 2;
  }
  const char *name = argc == 3 ? argv[2] : NULL;
  int matched = 0, failed = 0;
  for (size_t i = 0; i < count; ++i) {
    if (name && strcmp(name, cases[i].name))
      continue;
    matched = 1;
    if (cases[i].run()) {
      fprintf(stderr, "Failed case: %s\n", cases[i].name);
      failed = 1;
    }
  }
  if (!matched) {
    fprintf(stderr, "Unknown test case: %s\n", name);
    return 2;
  }
  return failed;
}

#endif
