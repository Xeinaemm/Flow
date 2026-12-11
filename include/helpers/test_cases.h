#ifndef TEST_CASES_H
#define TEST_CASES_H

#include <stdio.h>
#include <string.h>

/** Named numerical check returning zero on success. */
typedef struct {
  const char* name;
  /** Run this test in the current process.
   * @return Zero on success, nonzero on failure.
   */
  int (*run)(void);
} test_case_t;

/** Register a test under its function name.
 * @param fn Test function taking no arguments.
 * @return Initializer for a test_case_t entry.
 */
#define TEST_CASE(fn) {#fn, fn}

/** Run a selected test or every case when no selector is supplied.
 * @param argc Argument count including the program name.
 * @param argv Program name and optional --case NAME selector.
 * @param cases Named callbacks in execution order.
 * @param count Number of registered cases.
 * @return Zero on success, one for a failed test or two for invalid arguments or an unknown case.
 */
static inline int run_test_cases(int argc, char** argv, const test_case_t* cases, size_t count) {
  if (argc != 1 && (argc != 3 || strcmp(argv[1], "--case"))) {
    fprintf(stderr, "Usage: %s [--case NAME]\n", argv[0]);
    return 2;
  }
  const char* name = argc == 3 ? argv[2] : NULL;
  int matched = 0, failed = 0;
  for (size_t i = 0; i < count; ++i) {
    if (name && strcmp(name, cases[i].name)) continue;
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
