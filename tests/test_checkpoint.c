#include "test_cases.h"
/* Standalone C storage tests. Fixture creation and inspection are external to
 * the production checkpoint API. No worker is launched by this executable. */
#include <checkpoint_schema.h>
#include <checkpoint_sha.h>
#include <checkpoint_store.h>
#include <constants.h>
#include <kernel_api.h>
#include <provenance.h>
#ifdef _WIN32
#include <windows.h>
#include <winsqlite/winsqlite3.h>
#else
#include <sqlite3.h>
#endif
#include <math.h>
#include <stdio.h>
#include <string.h>
static unsigned checks, failures;
#define CHECK(x)                                                               \
  do {                                                                         \
    ++checks;                                                                  \
    if (!(x)) {                                                                \
      ++failures;                                                              \
      fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #x);             \
    }                                                                          \
  } while (0)
static const char ref[] =
    "c63005b5f75f84ee1b3107161196efc2e89a88fdab042426fcb0a99932df0804";
static const char identity[] =
    "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";
static const char worker[] =
    "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";
static const char *path = "checkpoint-test.sqlite3";
static int raw(const char *sql)
{
  sqlite3 *db = NULL;
  int rc = sqlite3_open(path, &db);
  if (rc == SQLITE_OK)
    rc = sqlite3_exec(db, sql, NULL, NULL, NULL);
  if (db)
    sqlite3_close(db);
  return rc;
}
static int64_t count(const char *sql)
{
  sqlite3 *db = NULL;
  sqlite3_stmt *stmt = NULL;
  int64_t n = -1;
  if (sqlite3_open_v2(path, &db, SQLITE_OPEN_READONLY, NULL) == SQLITE_OK &&
      sqlite3_prepare_v2(db, sql, -1, &stmt, NULL) == SQLITE_OK &&
      sqlite3_step(stmt) == SQLITE_ROW)
    n = sqlite3_column_int64(stmt, 0);
  sqlite3_finalize(stmt);
  if (db)
    sqlite3_close(db);
  return n;
}
static int hash_eq(const unsigned char *data, size_t n, const char *expected)
{
  unsigned char hash[32];
  char actual[65];
  sha256(data, n, hash);
  for (size_t i = 0; i < 32; ++i)
    snprintf(actual + 2 * i, 3, "%02x", (unsigned)hash[i]);
  return !strcmp(actual, expected);
}
static int sha256_vectors(void)
{
  CHECK(hash_eq((const unsigned char *)"", 0,
		"e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b"
		"7852b855"));
  CHECK(hash_eq((const unsigned char *)"abc", 3,
		"ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61"
		"f20015ad"));
  const char multi[] =
      "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq";
  CHECK(hash_eq((const unsigned char *)multi, strlen(multi),
		"248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd4"
		"19db06c1"));
  return failures != 0;
}

static int lineage(void)
{
  calibration_lineage_t link = {0};
  link.source_run = 42;
  strcpy(link.source_name, "calibration");
  memset(link.source_manifest, 'b', 64);
  memset(link.bindings, 'c', 64);
  char linked[65];
  strcpy(linked, identity);
  CHECK(checkpoint_linked_design(linked, sizeof linked, &link) == 0);
  CHECK(!strcmp(linked, "0702ac709265b8e3ca088af5825a7823c8423aeb2645a2f4"
			"c7fd18f7c6ef94b2"));
  link.source_run = 43;
  strcpy(linked, identity);
  CHECK(checkpoint_linked_design(linked, sizeof linked, &link) == 0 &&
	strcmp(linked, "0702ac709265b8e3ca088af5825a7823c8423aeb2645a2f4c"
		       "7fd18f7c6ef94b2"));
  link.source_run = 0;
  strcpy(linked, identity);
  CHECK(checkpoint_linked_design(linked, sizeof linked, &link) != 0);
  return failures != 0;
}

static int persistence(void)
{
  checkpoint_t *db = NULL;
  CHECK(checkpoint_open("does-not-exist.sqlite3", 0, &db) != 0 && db == NULL);
  CHECK(checkpoint_abi() == 2 && checkpoint_sqlite_version() != NULL);
  char sql[512];
  snprintf(sql, sizeof sql,
	   "CREATE TABLE workflow_identity(singleton INTEGER PRIMARY "
	   "KEY,schema_version INTEGER,profile TEXT,catalog_sha256 "
	   "TEXT);INSERT INTO workflow_identity "
	   "VALUES(1,1,'smoke','%s');CREATE TABLE unrelated_sentinel(value "
	   "INTEGER);INSERT INTO unrelated_sentinel VALUES(17)",
	   ref);
  CHECK(raw(sql) == SQLITE_OK);
  CHECK(checkpoint_open(path, 1, &db) == 0);
  CHECK(checkpoint_schema(db) != 0);
  checkpoint_close(&db);
  CHECK(raw(CHECKPOINT_SCHEMA_SQL) == SQLITE_OK);
  CHECK(checkpoint_open(path, 0, &db) == 0);
  CHECK(checkpoint_schema(db) == 0);
  checkpoint_build_t b = {ref,
			  provenance_build_source(),
			  identity,
			  worker,
			  1,
			  SCIENCE_ABI,
			  1,
			  1,
			  1,
			  1,
			  1,
			  1,
			  1,
			  IPC_ABI,
			  1,
			  "test-platform",
			  "test-machine",
			  "test-cpu"};
  b.simd_width = vacuum_simd_width();
  schedule_item_t items[2] = {0};
  items[0].task.task_id = 7;
  items[0].task.kind = TASK_LQC;
  items[0].task.grid_scale = 1;
  items[0].task.payload.mode =
      (perturbation_task_t){16.04039155949641,	  1e-9,		 1e-8,
			    1.959389970904881e-5, SECTOR_SCALAR, PROFILE_SMOKE};
  items[0].priority = 2.;
  items[1].task.task_id = 7;
  items[1].task.kind = TASK_GR;
  items[1].task.grid_scale = 1;
  items[1].task.payload.gr = (gr_task_t){54.74, 1., 100., 1e-12, 1e-12};
  items[1].priority = 1.;
  int64_t run = 0, session = 0;
  char design[65], digest[65];
  unsigned char pending[2];
  CHECK(checkpoint_find_run(db, "test", &b, sizeof b, "smoke", items, 2,
			    sizeof *items, 1, &run, design, 65) == 0);
  CHECK(run > 0 && strlen(design) == 64);
  CHECK(checkpoint_pending(db, run, items, 2, sizeof *items, pending, 1) != 0);
  if (!run)
    return 2;
  CHECK(checkpoint_pending(db, run, items, 2, sizeof *items, pending,
			   sizeof pending) == 0 &&
	pending[0] == 1 && pending[1] == 1);
  resource_policy_t policy = policy_constants.resource;
  policy.workers = 1025;
  CHECK(checkpoint_start(db, run, &policy, sizeof policy, &session) == 0 &&
	session > 0);
  checkpoint_close(&db);
  CHECK(db == NULL);
  execution_t *ctx = NULL;
  execution_result_t result[2];
  worker_meta_t meta = {0};
  meta.pid = 1;
  CHECK(execution_create(0, &ctx) == 0);
  for (size_t i = 0; i < 2; ++i)
    CHECK(execution_run(ctx, &items[i].task, sizeof items[i].task, &result[i],
			sizeof result[i]) == 0);
  execution_destroy(&ctx);
  CHECK(raw("CREATE TRIGGER reject_last BEFORE INSERT ON "
	    "checkpoint_mode_rows WHEN NEW.window=1 AND NEW.level=8 "
	    "BEGIN SELECT RAISE(ABORT,'sixth row'); END") == SQLITE_OK);
  CHECK(checkpoint_open(path, 0, &db) == 0);
  CHECK(checkpoint_find_run(db, "test", &b, sizeof b, "smoke", items, 2,
			    sizeof *items, 0, &run, design, 65) == 0);
  CHECK(checkpoint_commit(db, run, session, &items[0].task,
			  sizeof items[0].task, &result[0], sizeof result[0],
			  &meta, sizeof meta, digest, 65) != 0);
  CHECK(strstr(checkpoint_error(db), "sixth row") != NULL);
  CHECK(checkpoint_pending(db, run, items, 2, sizeof *items, pending,
			   sizeof pending) == 0 &&
	pending[0] == 1 && pending[1] == 1);
  checkpoint_close(&db);
  CHECK(count("SELECT COUNT(*) FROM checkpoint_mode_rows") == 0);
  CHECK(raw("DROP TRIGGER reject_last;CREATE TRIGGER unrelated_write "
	    "AFTER INSERT ON checkpoint_mode_rows BEGIN UPDATE "
	    "unrelated_sentinel SET value=0; END") == SQLITE_OK);
  CHECK(checkpoint_open(path, 0, &db) == 0);
  CHECK(checkpoint_find_run(db, "test", &b, sizeof b, "smoke", items, 2,
			    sizeof *items, 0, &run, design, 65) == 0);
  CHECK(checkpoint_commit(db, run, session, &items[0].task,
			  sizeof items[0].task, &result[0], sizeof result[0],
			  &meta, sizeof meta, digest, 65) != 0);
  checkpoint_close(&db);
  CHECK(count("SELECT value FROM unrelated_sentinel") == 17);
  CHECK(count("SELECT COUNT(*) FROM checkpoint_mode_rows") == 0);
  CHECK(raw("DROP TRIGGER unrelated_write") == SQLITE_OK);
  CHECK(checkpoint_open(path, 0, &db) == 0);
  CHECK(checkpoint_find_run(db, "test", &b, sizeof b, "smoke", items, 2,
			    sizeof *items, 0, &run, design, 65) == 0);
  CHECK(checkpoint_commit(db, run, session, &items[0].task,
			  sizeof items[0].task, &result[0], sizeof result[0],
			  &meta, sizeof meta, digest, 65) == 0);
  CHECK(strlen(digest) == 64);
  CHECK(checkpoint_commit(db, run, session, &items[0].task,
			  sizeof items[0].task, &result[0], sizeof result[0],
			  &meta, sizeof meta, digest, 65) != 0);
  CHECK(checkpoint_pending(db, run, items, 2, sizeof *items, pending,
			   sizeof pending) == 0 &&
	pending[0] == 0 && pending[1] == 1);
  /* Simulate parent exit without closing the attempt. */
  checkpoint_close(&db);
  CHECK(checkpoint_open(path, 0, &db) == 0);
  CHECK(checkpoint_find_run(db, "test", &b, sizeof b, "smoke", items, 2,
			    sizeof *items, 0, &run, design, 65) == 0);
  int64_t second = 0;
  CHECK(checkpoint_start(db, run, &policy, sizeof policy, &second) == 0 &&
	second != session);
  CHECK(checkpoint_commit(db, run, session, &items[1].task,
			  sizeof items[1].task, &result[1], sizeof result[1],
			  &meta, sizeof meta, digest, 65) != 0);
  CHECK(checkpoint_commit(db, run, second, &items[1].task, sizeof items[1].task,
			  &result[1], sizeof result[1], &meta, sizeof meta,
			  digest, 65) == 0);
  CHECK(checkpoint_end(db, second, 1) == 0);
  checkpoint_close(&db);
  CHECK(count("SELECT COUNT(*) FROM checkpoint_sessions WHERE "
	      "state='interrupted'") == 1);
  CHECK(count("SELECT COUNT(*) FROM checkpoint_tasks WHERE result_sha256 "
	      "IS NOT NULL") == 2);
  CHECK(count("SELECT COUNT(*) FROM checkpoint_mode_rows") == 6);
  CHECK(count("SELECT COUNT(*) FROM checkpoint_gr_rows") == 3);
  CHECK(checkpoint_open(path, 1, &db) == 0);
  CHECK(checkpoint_schema(db) == 0);
  CHECK(checkpoint_find_run(db, "test", &b, sizeof b, "smoke", items, 2,
			    sizeof *items, 0, &run, design, 65) == 0);
  CHECK(checkpoint_pending(db, run, items, 2, sizeof *items, pending,
			   sizeof pending) == 0 &&
	pending[0] == 0 && pending[1] == 0);
  CHECK(checkpoint_start(db, run, &policy, sizeof policy, &second) != 0);
  b.worker_sha256 = identity;
  CHECK(checkpoint_find_run(db, "test", &b, sizeof b, "smoke", items, 2,
			    sizeof *items, 0, &run, design, 65) != 0);
  checkpoint_close(&db);
  CHECK(count("SELECT COUNT(*) FROM checkpoint_mode_rows") == 6);
  CHECK(count("SELECT COUNT(*) FROM checkpoint_gr_rows") == 3);
  CHECK(count("SELECT COUNT(*) FROM checkpoint_tasks WHERE result_sha256 "
	      "IS NOT NULL") == 2);
  CHECK(count("SELECT COUNT(*) FROM checkpoint_runs WHERE "
	      "resolution='smoke'") == 1);
  CHECK(raw("UPDATE checkpoint_mode_rows SET power=power*1.01") == SQLITE_OK);
  CHECK(checkpoint_open(path, 1, &db) == 0);
  b.worker_sha256 = worker;
  CHECK(checkpoint_find_run(db, "test", &b, sizeof b, "smoke", items, 2,
			    sizeof *items, 0, &run, design, 65) == 0);
  CHECK(checkpoint_pending(db, run, items, 2, sizeof *items, pending,
			   sizeof pending) != 0);
  checkpoint_close(&db);
  CHECK(count("SELECT value FROM unrelated_sentinel") == 17);
  /* Storage-level production budget, membership and quality gates. The GR
	 * payload is reused as a synthetic registry fixture with distinct IDs;
	 * this exercises transactions without performing extra integrations. */
  CHECK(raw("UPDATE workflow_identity SET profile='production'") == SQLITE_OK);
  CHECK(checkpoint_open(path, 0, &db) == 0);
  schedule_item_t prod[2];
  unsigned char prod_pending[2];
  for (size_t i = 0; i < 2; ++i) {
    prod[i] = items[1];
    prod[i].task.task_id = 100 + i;
  }
  CHECK(checkpoint_find_run_resolution(
	    db, "invalid-production", &b, sizeof b, "production", "production",
	    items, 2, sizeof *items, 1, &run, design, 65) != 0);
  if (b.simd_width == 1) {
    CHECK(checkpoint_find_run_resolution(
	      db, "production", &b, sizeof b, "production", "production", prod,
	      2, sizeof *prod, 1, &run, design, 65) == 0);
    CHECK(checkpoint_pending(db, run, prod, 2, sizeof *prod, prod_pending, 2) ==
	  0);
    for (size_t i = 0; i < 2; ++i)
      CHECK(prod_pending[i] == 1);
    resource_policy_t restricted = policy_constants.resource;
    restricted.workers = 0;
    CHECK(checkpoint_start(db, run, &restricted, sizeof restricted, &session) !=
	  0);
    restricted.workers = 1;
    CHECK(checkpoint_start(db, run, &restricted, sizeof restricted, &session) ==
	  0);
    execution_result_t trial = result[1];
    trial.task_id = prod[0].task.task_id;
    trial.payload.gr.diag.wavenumber *= 2.;
    CHECK(checkpoint_commit(db, run, session, &prod[0].task,
			    sizeof prod[0].task, &trial, sizeof trial, &meta,
			    sizeof meta, digest, 65) != 0);
    trial = result[1];
    trial.task_id = prod[0].task.task_id;
    CHECK(checkpoint_commit(db, run, session, &prod[0].task,
			    sizeof prod[0].task, &trial, sizeof trial, &meta,
			    sizeof meta, digest, 65) == 0);
    trial.task_id = prod[1].task.task_id;
    CHECK(checkpoint_commit(db, run, session, &prod[1].task,
			    sizeof prod[1].task, &trial, sizeof trial, &meta,
			    sizeof meta, digest, 65) != 0);
    CHECK(checkpoint_end(db, session, 1) == 0);
    CHECK(checkpoint_pending(db, run, prod, 2, sizeof *prod, prod_pending, 2) ==
	  0);
    CHECK(prod_pending[0] == 0 && prod_pending[1] == 1);
    CHECK(checkpoint_start(db, run, &restricted, sizeof restricted, &session) ==
	  0);
    CHECK(checkpoint_commit(db, run, session, &prod[1].task,
			    sizeof prod[1].task, &trial, sizeof trial, &meta,
			    sizeof meta, digest, 65) == 0);
    CHECK(checkpoint_end(db, session, 1) == 0);
    CHECK(checkpoint_pending(db, run, prod, 2, sizeof *prod, prod_pending, 2) ==
	      0 &&
	  prod_pending[1] == 0);
  } else {
    CHECK(checkpoint_find_run_resolution(
	      db, "production", &b, sizeof b, "production", "production", prod,
	      2, sizeof *prod, 1, &run, design, 65) != 0);
  }
  checkpoint_close(&db);
  return failures != 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(sha256_vectors),
      TEST_CASE(lineage),
      TEST_CASE(persistence),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
