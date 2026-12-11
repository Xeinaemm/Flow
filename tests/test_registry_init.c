#include "test_cases.h"
#include <workflow/registry.h>
#include <workflow/registry_init.h>
#include <stdio.h>
#ifdef _WIN32
#include <winsqlite/winsqlite3.h>
#else
#include <sqlite3.h>
#endif
static const char ref[] =
    "c63005b5f75f84ee1b3107161196efc2e89a88fdab042426fcb0a99932df0804";
static const char path[] = "init-fixture.sqlite3";
static int checks, failures;
#define CHECK(x)                                                               \
  do {                                                                         \
    ++checks;                                                                  \
    if (!(x)) {                                                                \
      ++failures;                                                              \
      fprintf(stderr, "FAIL %d: %s\n", __LINE__, #x);                          \
    }                                                                          \
  } while (0)
static int scalar(sqlite3 *db, const char *sql)
{
  sqlite3_stmt *s = NULL;
  int n = -1;
  if (sqlite3_prepare_v2(db, sql, -1, &s, NULL) == SQLITE_OK &&
      sqlite3_step(s) == SQLITE_ROW)
    n = sqlite3_column_int(s, 0);
  sqlite3_finalize(s);
  return n;
}
static int invalid_paths(void)
{
  char error[512];
  CHECK(registry_init(path, "invalid", error, sizeof error) != 0);
  CHECK(registry_init(":memory:", ref, error, sizeof error) != 0);
  CHECK(registry_init("file:memory?mode=memory", ref, error, sizeof error) !=
	0);
#ifndef _WIN32
  /* On POSIX these are legal filenames; neither may be reserved. */
  FILE *special = fopen(":memory:", "rb");
  CHECK(!special);
  if (special)
    fclose(special);
  special = fopen("file:memory?mode=memory", "rb");
  CHECK(!special);
  if (special)
    fclose(special);
#endif
  return failures != 0;
}

static int bootstrap(void)
{
  char error[512];
  sqlite3 *db = NULL;
  registry_design_t *design = NULL;
  registry_options_t opt = {0};
  remove(path);
  CHECK(registry_init(path, ref, error, sizeof error) == 0);
  CHECK(registry_init(path, ref, error, sizeof error) != 0);
  CHECK(sqlite3_open_v2(path, &db, SQLITE_OPEN_READONLY, NULL) == SQLITE_OK);
  CHECK(scalar(db, "PRAGMA user_version") == 1);
  CHECK(scalar(db, "SELECT count(*) FROM background_configurations") == 36);
  CHECK(scalar(db, "SELECT count(*) FROM perturbation_tasks") == 3816);
  CHECK(scalar(db, "SELECT count(*) FROM gr_tasks") == 2364);
  CHECK(scalar(db, "SELECT count(*) FROM physical_modes") == 197);
  CHECK(scalar(db, "SELECT count(DISTINCT mode_id) FROM perturbation_tasks") ==
	53);
  CHECK(scalar(db, "SELECT count(*) FROM background_solutions") == 0);
  CHECK(scalar(db, "SELECT count(*) FROM perturbation_results") == 0);
  CHECK(scalar(db, "SELECT count(*) FROM gr_results") == 0);
  CHECK(scalar(db, "SELECT count(*) FROM pragma_foreign_key_check") == 0);
  CHECK(scalar(db, "SELECT count(*) FROM workflow_identity WHERE "
		   "profile='production'") == 1);
  CHECK(scalar(db, "SELECT count(*) FROM pragma_integrity_check WHERE "
		   "integrity_check='ok'") == 1);
  sqlite3_close(db);
  opt.families = 1;
  CHECK(registry_load_production(path, ref, &opt, sizeof opt, 0, &design, error,
				 sizeof error) == 0 &&
	registry_count(design) == 36);
  registry_release(&design);
  opt.families = 6;
  CHECK(registry_load_production(path, ref, &opt, sizeof opt, 1, &design, error,
				 sizeof error) != 0 &&
	!design);
  remove(path);
  return failures != 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(invalid_paths),
      TEST_CASE(bootstrap),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
