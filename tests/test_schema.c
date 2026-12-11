#include "test_cases.h"
/* Fresh schema parity without workers. */
#include <clean_bootstrap.h>
#include <workflow/registry_init.h>
#include <stdio.h>
#ifdef _WIN32
#include <winsqlite/winsqlite3.h>
#else
#include <sqlite3.h>
#endif

static const char reference_sha[] =
    "c63005b5f75f84ee1b3107161196efc2e89a88fdab042426fcb0a99932df0804";
static int checks, failures;

#define CHECK(expr)                                                            \
  do {                                                                         \
    ++checks;                                                                  \
    if (!(expr)) {                                                             \
      ++failures;                                                              \
      fprintf(stderr, "FAIL %d: %s\n", __LINE__, #expr);                       \
    }                                                                          \
  } while (0)

static int execute(sqlite3 *db, const char *sql)
{
  char *error = NULL;
  int rc = sqlite3_exec(db, sql, NULL, NULL, &error);

  if (rc != SQLITE_OK)
    fprintf(stderr, "SQL: %s\n", error ? error : "unknown error");
  sqlite3_free(error);
  return rc == SQLITE_OK;
}

static int zero(sqlite3 *db, const char *sql)
{
  sqlite3_stmt *stmt = NULL;
  int ok = sqlite3_prepare_v2(db, sql, -1, &stmt, NULL) == SQLITE_OK &&
	   sqlite3_step(stmt) == SQLITE_ROW &&
	   sqlite3_column_int(stmt, 0) == 0 &&
	   sqlite3_step(stmt) == SQLITE_DONE;

  sqlite3_finalize(stmt);
  return ok;
}

static int same_table(sqlite3 *db, const char *table)
{
  char *sql =
      sqlite3_mprintf("SELECT count(*) FROM (SELECT * FROM main.\"%w\" EXCEPT "
		      "SELECT * FROM database.\"%w\")",
		      table, table);
  int ok = sql && zero(db, sql);

  sqlite3_free(sql);
  sql = sqlite3_mprintf(
      "SELECT count(*) FROM (SELECT * FROM database.\"%w\" EXCEPT "
      "SELECT * FROM main.\"%w\")",
      table, table);
  ok = ok && sql && zero(db, sql);
  sqlite3_free(sql);
  if (!ok)
    fprintf(stderr, "Different table: %s\n", table);
  return ok;
}

static int bootstrap(sqlite3 **db)
{
  char error[512];

  CHECK(registry_init("database.sqlite3", reference_sha, error, sizeof error) ==
	0);
  if (sqlite3_open(":memory:", db) != SQLITE_OK)
    return 1;
  CHECK(execute(*db, CLEAN_BOOTSTRAP_SQL));
  CHECK(execute(*db, "ATTACH 'database.sqlite3' AS database"));
  return failures != 0;
}

static int seed_parity(void)
{
  static const char *const seed_tables[] = {
      "workflow_identity",  "histories",	 "scale_factors",
      "numerical_settings", "physical_modes",	 "sectors",
      "vacuum_windows",	    "quadrature_levels", "background_configurations",
      "perturbation_tasks", "gr_configurations", "gr_tasks",
      "checkpoint_schema",  "refinement_schema",
  };
  sqlite3 *db = NULL;
  if (bootstrap(&db)) {
    sqlite3_close(db);
    return 1;
  }
  for (size_t i = 0; i < sizeof seed_tables / sizeof *seed_tables; i++)
    CHECK(same_table(db, seed_tables[i]));
  CHECK(sqlite3_close(db) == SQLITE_OK);
  remove("database.sqlite3");
  return failures != 0;
}
static int integrity(void)
{
  sqlite3 *db = NULL;
  if (bootstrap(&db)) {
    sqlite3_close(db);
    return 1;
  }
  CHECK(zero(db, "SELECT count(*) FROM pragma_foreign_key_check"));
  CHECK(zero(db, "SELECT count(*) FROM pragma_integrity_check "
		 "WHERE integrity_check <> 'ok'"));
  CHECK(sqlite3_close(db) == SQLITE_OK);
  remove("database.sqlite3");
  return failures != 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(seed_parity),
      TEST_CASE(integrity),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
