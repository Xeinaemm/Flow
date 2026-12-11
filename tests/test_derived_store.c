#include "test_cases.h"
#include <derived_store.h>
#include <stdio.h>

static int storage_round_trip(void)
{
  if (derived_abi() != 1)
    return 1;
  if (derived_check())
    return 1;
  return 0;
}

static int invalid_load_and_release(void)
{
  derived_primordial_t p = {0};
  derived_angular_t a = {0};
  char error[512] = {0};
  if (!derived_load_primordial(NULL, "invalid-name", &p, error, sizeof error) ||
      p.rows)
    return 1;
  if (!derived_load_angular(NULL, "invalid-name", &a, error, sizeof error) ||
      a.rows)
    return 1;
  derived_primordial_release(&p);
  derived_angular_release(&a);
  if (p.rows || a.rows)
    return 1;
  return 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(storage_round_trip),
      TEST_CASE(invalid_load_and_release),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
