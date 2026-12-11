#include "test_cases.h"
/* Standalone parent-side transfer storage fixture. No physical CMB data. */
#include <transfer_bank.h>
#include <transfer_fixture_schema.h>
#ifdef _WIN32
#include <winsqlite/winsqlite3.h>
#else
#include <sqlite3.h>
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define PI 3.14159265358979323846
static unsigned checks = 0;
#define CHECK(x)                                                               \
  do {                                                                         \
    ++checks;                                                                  \
    if (!(x)) {                                                                \
      fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #x);             \
      return 1;                                                                \
    }                                                                          \
  } while (0)
static int execute(sqlite3 *db, const char *sql)
{
  return sqlite3_exec(db, sql, NULL, NULL, NULL) != SQLITE_OK;
}
static int cancel_now(void) { return 1; }
static const char *path;

static int create_fixture(void)
{
  CHECK(transfer_bank_abi() == 1);
  sqlite3 *db = NULL;
  CHECK(sqlite3_open_v2(path, &db, SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE,
			NULL) == SQLITE_OK);
  CHECK(!execute(db, "PRAGMA foreign_keys=ON"));
  CHECK(!execute(db, TRANSFER_FIXTURE_SQL));
  CHECK(!execute(
      db, "INSERT INTO transfer_sets VALUES(1,1,'fixture','analytic-fixture',"
	  "'aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa'"
	  ",'fractional-total-tensor-v1',"
	  "67.4,.0224,.12,.054,.06,3.046,0,2.1e-9,2.7255,3,5)"));
  CHECK(!execute(
      db, "INSERT INTO transfer_k "
	  "VALUES(1,0,.001),(1,1,.002),(1,2,.004),(1,3,.008),(1,4,.016)"));
  CHECK(!execute(db, "INSERT INTO transfer_nodes SELECT "
		     "transfer_id,2,node,1,-.5,.25,.5,.75 FROM transfer_k"));
  CHECK(!execute(db, "INSERT INTO transfer_nodes SELECT "
		     "transfer_id,3,node,1,.5,.25,-.5,.75 FROM transfer_k"));
  CHECK(sqlite3_close(db) == SQLITE_OK);
  return 0;
}
static int integration(void)
{
  spectrum_point_t points[2] = {{.0001, 2e-9, 4e-13, 1e-9, 2e-13},
				{.1, 2e-9, 4e-13, 1e-9, 2e-13}};
  transfer_bank_result_t out = {0};
  char error[512], digest[65];
  CHECK(
      !transfer_bank_integrate(path, 1, points, 2, &out, error, sizeof error));
  CHECK(out.transfer_id == 1 && out.ell_max == 3 && out.nodes == 5);
  CHECK(!strcmp(out.origin, "fixture") && strlen(out.bank_sha256) == 64 &&
	strlen(out.primordial_sha256) == 64);
  double expected = 4. * PI * log(16.) * (2e-9 + 4e-13 * .0625);
  CHECK(fabs(out.rows[0].lqc_cl.tt / expected - 1.) < 2e-14);
  CHECK(out.rows[0].lqc_cl.te < 0. && out.rows[1].lqc_cl.te > 0.);
  CHECK(out.max_grid_change < 2e-14);
  memcpy(digest, out.bank_sha256, 65);
  transfer_bank_release(&out);
  CHECK(!out.rows);
  CHECK(
      !transfer_bank_integrate(path, 1, points, 2, &out, error, sizeof error));
  CHECK(!strcmp(digest, out.bank_sha256));
  transfer_bank_release(&out);
  return 0;
}
static int rejected_inputs(void)
{
  spectrum_point_t points[2] = {{.0001, 2e-9, 4e-13, 1e-9, 2e-13},
				{.1, 2e-9, 4e-13, 1e-9, 2e-13}};
  transfer_bank_result_t out = {0};
  char error[512];
  CHECK(transfer_bank_integrate_cancelable(path, 1, points, 2, &out, error,
					   sizeof error, cancel_now));
  CHECK(!out.rows && strstr(error, "cancelled") != NULL);
  CHECK(transfer_bank_integrate(path, 2, points, 2, &out, error, sizeof error));
  CHECK(!out.rows);
  points[1].k = .01;
  CHECK(transfer_bank_integrate(path, 1, points, 2, &out, error, sizeof error));
  CHECK(!out.rows);
  CHECK(transfer_bank_integrate(path, 1, NULL, 0, &out, error, sizeof error));
  transfer_bank_release(&out);
  transfer_bank_release(&out);
  return 0;
}
static int database_changes(void)
{
  sqlite3 *db = NULL;
  spectrum_point_t points[2] = {{.0001, 2e-9, 4e-13, 1e-9, 2e-13},
				{.1, 2e-9, 4e-13, 1e-9, 2e-13}};
  transfer_bank_result_t out = {0};
  char error[512], digest[65];
  CHECK(
      !transfer_bank_integrate(path, 1, points, 2, &out, error, sizeof error));
  memcpy(digest, out.bank_sha256, 65);
  transfer_bank_release(&out);
  CHECK(sqlite3_open_v2(path, &db, SQLITE_OPEN_READWRITE, NULL) == SQLITE_OK);
  CHECK(!execute(
      db, "UPDATE transfer_nodes SET scalar_t=1.1 WHERE ell=2 AND node=1"));
  CHECK(sqlite3_close(db) == SQLITE_OK);
  db = NULL;
  CHECK(
      !transfer_bank_integrate(path, 1, points, 2, &out, error, sizeof error));
  CHECK(strcmp(digest, out.bank_sha256));
  transfer_bank_release(&out);
  CHECK(sqlite3_open_v2(path, &db, SQLITE_OPEN_READWRITE, NULL) == SQLITE_OK);
  CHECK(!execute(db, "DELETE FROM transfer_nodes WHERE ell=3 AND node=4"));
  CHECK(sqlite3_close(db) == SQLITE_OK);
  db = NULL;
  CHECK(transfer_bank_integrate(path, 1, points, 2, &out, error, sizeof error));
  CHECK(!out.rows);
  return 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(integration),
      TEST_CASE(rejected_inputs),
      TEST_CASE(database_changes),
  };
  if (argc != 2 && argc != 4)
    return 2;
  path = argv[argc - 1];
  if (create_fixture())
    return 1;
  return run_test_cases(argc - 1, argv, cases, sizeof cases / sizeof cases[0]);
}
