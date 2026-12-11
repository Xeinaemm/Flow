/* Bootstrap of the frozen production registry, no scientific execution. */
#include <constants.h>
#include <clean_schema.h>
#include <clean_seeds.h>
#include <workflow/registry_init.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <winsqlite/winsqlite3.h>
#else
#include <fcntl.h>
#include <unistd.h>
#include <sqlite3.h>
#endif

static int reserve_path(const char *path)
{
#ifdef _WIN32
  int n = MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, path, -1, NULL, 0);
  if (!n)
    return 1;
  wchar_t *wide = malloc((size_t)n * sizeof *wide);
  if (!wide)
    return 1;
  if (!MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, path, -1, wide, n)) {
    free(wide);
    return 1;
  }
  HANDLE f = CreateFileW(wide, GENERIC_WRITE, 0, NULL, CREATE_NEW,
			 FILE_ATTRIBUTE_NORMAL, NULL);
  free(wide);
  if (f == INVALID_HANDLE_VALUE)
    return 1;
  return !CloseHandle(f);
#else
  int fd = open(path, O_WRONLY | O_CREAT | O_EXCL, POSIX_FILE_MODE_PRIVATE);
  return fd < 0 || close(fd) != 0;
#endif
}

static int exec_sql(sqlite3 *db, const char *sql)
{
  return sqlite3_exec(db, sql, NULL, NULL, NULL) != SQLITE_OK;
}

static int scalar_count(sqlite3 *db, const char *sql, int expected)
{
  sqlite3_stmt *stmt = NULL;
  int bad = sqlite3_prepare_v2(db, sql, -1, &stmt, NULL) != SQLITE_OK;
  if (!bad)
    bad = sqlite3_step(stmt) != SQLITE_ROW ||
	  sqlite3_column_int(stmt, 0) != expected ||
	  sqlite3_step(stmt) != SQLITE_DONE;
  sqlite3_finalize(stmt);
  return bad;
}

int registry_init(const char *path, const char *reference_sha, char *error,
		  size_t error_size)
{
  sqlite3 *db = NULL;
  const char *message = "Invalid fresh registry arguments";
  int bad = 1;
  if (error && error_size)
    *error = 0;
  /* SQLite treats these as special connection names, not ordinary disk
	 * filenames. Reject them before creating a filesystem placeholder. */
  if (!path || !*path || !strcmp(path, ":memory:") ||
      !strncmp(path, "file:", 5) || !reference_sha ||
      strlen(reference_sha) != 64 ||
      strspn(reference_sha, "0123456789abcdef") != 64)
    goto done;
  message = "Cannot exclusively create fresh database; existing paths "
	    "are refused";
  if (reserve_path(path))
    goto done;
  message = "Cannot open reserved database";
  if (sqlite3_open_v2(path, &db, SQLITE_OPEN_READWRITE | SQLITE_OPEN_FULLMUTEX,
		      NULL) != SQLITE_OK ||
      sqlite3_db_readonly(db, "main") != 0 ||
      sqlite3_busy_timeout(db, SQLITE_BUSY_TIMEOUT_MS))
    goto done;
  message = "Cannot start fresh registry transaction";
  if (exec_sql(db, "PRAGMA foreign_keys=ON; PRAGMA synchronous=FULL; "
		   "BEGIN IMMEDIATE") ||
      scalar_count(db, "PRAGMA foreign_keys", 1) ||
      scalar_count(db, "PRAGMA synchronous", 2) ||
      scalar_count(db, "SELECT count(*) FROM sqlite_master", 0))
    goto done;
  message = "Cannot initialize database catalog and accepted inputs";
  if (exec_sql(db, "PRAGMA user_version=1") || exec_sql(db, CLEAN_SCHEMA_SQL) ||
      exec_sql(db, CLEAN_SEEDS_SQL))
    goto done;
  message = "Fresh registry membership or integrity check failed";
  if (scalar_count(db, "SELECT count(*) FROM background_configurations", 36) ||
      scalar_count(db, "SELECT count(*) FROM physical_modes", GR_MODE_COUNT) ||
      scalar_count(db, "SELECT count(*) FROM perturbation_tasks",
		   REGISTRY_EXPECTED_MODE_TASKS) ||
      scalar_count(db, "SELECT count(*) FROM gr_tasks",
		   REGISTRY_EXPECTED_GR_TASKS) ||
      scalar_count(db, "SELECT count(*) FROM pragma_foreign_key_check", 0))
    goto done;
  message = "Cannot commit fresh registry";
  if (exec_sql(db, "COMMIT"))
    goto done;
  bad = 0;
done:
  if (bad && error && error_size)
    snprintf(error, error_size, "%s%s%s", message, db ? ": " : "",
	     db ? sqlite3_errmsg(db) : "");
  if (db) {
    if (bad && !sqlite3_get_autocommit(db))
      exec_sql(db, "ROLLBACK");
    sqlite3_close(db);
  }
  return bad;
}
