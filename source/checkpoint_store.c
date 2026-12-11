/* All checkpoint schema changes, reads and writes are owned by this parent API.
 * SQLite is deliberately not linked into the standalone numerical executable.
 */
#include <checkpoint_sha.h>
#include <checkpoint_store.h>
#include <constants.h>
#include <spectrum.h>
#include <kernel_api.h>
#include <provenance.h>
#include <refinement.h>
#ifdef _WIN32
#include <windows.h>
#include <winsqlite/winsqlite3.h>
static uint64_t pid_now(void) { return GetCurrentProcessId(); }
#else
#include <unistd.h>
#include <sqlite3.h>
static uint64_t pid_now(void) { return (uint64_t)getpid(); }
#endif
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define CHECKPOINT_PREFIX "checkpoint_"
#define STRINGIFY_INNER(value) #value
#define STRINGIFY(value) STRINGIFY_INNER(value)
#define D(T, F) {offsetof(T, F), 0}
#define I(T, F) {offsetof(T, F), 1}
#define U(T, F) {offsetof(T, F), 2}
#define BUILD_COLUMNS                                                          \
  "catalog_sha256,source_sha256,library_sha256,worker_sha256,"                 \
  "provenance_abi,science_abi,background_abi,perturbation_abi,"                \
  "classical_abi,execution_abi,scheduling_abi,dispatch_abi,worker_abi,"        \
  "ipc_abi,simd_width,system,machine,cpu"
#define BUILD_WHERE                                                            \
  "catalog_sha256=? AND source_sha256=? AND library_sha256=? AND "             \
  "worker_sha256=? AND provenance_abi=? AND science_abi=? AND "                \
  "background_abi=? AND perturbation_abi=? AND classical_abi=? AND "           \
  "execution_abi=? AND scheduling_abi=? AND dispatch_abi=? AND "               \
  "worker_abi=? AND ipc_abi=? AND simd_width=? AND system=? AND "              \
  "machine=? AND cpu=?"

/* Fixed descriptors; never store raw struct bytes or compiler padding. */
typedef struct {
  size_t offset;
  int type;
} field_t;

typedef struct {
  const char *insert, *select;
  const field_t *fields;
  size_t n, size;
} table_t;

struct checkpoint_t {
  sqlite3 *sql;
  uint64_t owner;
  int readonly, installing, production;
  int64_t run;
  calibration_lineage_t lineage;
  refinement_link_t refinement;
  char error[DIAGNOSTICS_ERROR_BUFFER];
};

static const field_t background_inputs_fields[] = {
    I(background_task_t, history), D(background_task_t, factor),
    D(background_task_t, tolerance)};

static const table_t background_inputs = {
    "INSERT INTO "
    "checkpoint_background_inputs(run_id,kind,task_id,history,factor,tolerance)"
    " "
    "VALUES(?,?,?,?,?,?)",
    "SELECT history,factor,tolerance FROM checkpoint_background_inputs "
    "WHERE run_id=? AND kind=? AND task_id=?",
    background_inputs_fields, 3, sizeof(background_task_t)};

static const field_t mode_inputs_fields[] = {
    D(perturbation_task_t, field),
    D(perturbation_task_t, background_tolerance),
    D(perturbation_task_t, mode_tolerance),
    D(perturbation_task_t, wavenumber),
    I(perturbation_task_t, sector),
    I(perturbation_task_t, profile)};

static const table_t mode_inputs = {
    "INSERT INTO "
    "checkpoint_mode_inputs(run_id,kind,task_id,field,background_tolerance,"
    "mode_tolerance,wavenumber,sector,profile) "
    "VALUES(?,?,?,?,?,?,?,?,?)",
    "SELECT "
    "field,background_tolerance,mode_tolerance,wavenumber,sector,profile FROM "
    "checkpoint_mode_inputs "
    "WHERE run_id=? AND kind=? AND task_id=?",
    mode_inputs_fields, CHECKPOINT_MODE_INPUT_FIELDS,
    sizeof(perturbation_task_t)};

static const field_t gr_inputs_fields[] = {
    D(gr_task_t, pivot_remaining), D(gr_task_t, pivot_ratio),
    D(gr_task_t, depth), D(gr_task_t, background_tolerance),
    D(gr_task_t, mode_tolerance)};

static const table_t gr_inputs = {
    "INSERT INTO "
    "checkpoint_gr_inputs(run_id,kind,task_id,pivot_remaining,pivot_ratio,"
    "depth,background_tolerance,mode_tolerance) "
    "VALUES(?,?,?,?,?,?,?,?)",
    "SELECT "
    "pivot_remaining,pivot_ratio,depth,background_tolerance,mode_tolerance "
    "FROM checkpoint_gr_inputs "
    "WHERE run_id=? AND kind=? AND task_id=?",
    gr_inputs_fields, CHECKPOINT_GR_INPUT_FIELDS, sizeof(gr_task_t)};

static const field_t background_rows_fields[] = {
    D(background_result_t, bounce_field),
    D(background_result_t, bounce_velocity),
    D(background_result_t, onset_efolds),
    D(background_result_t, end_efolds),
    D(background_result_t, pivot_remaining),
    D(background_result_t, simulation_pivot),
    D(background_result_t, pivot_hubble),
    D(background_result_t, temperature),
    D(background_result_t, reheating_efolds),
    D(background_result_t, end_density),
    D(background_result_t, onset_conformal),
    D(background_result_t, constraint_error),
    D(background_result_t, pivot_residual)};

static const table_t background_rows = {
    "INSERT INTO "
    "checkpoint_background_rows(run_id,kind,task_id,bounce_field,bounce_"
    "velocity,onset_efolds,end_efolds,pivot_remaining,simulation_pivot,pivot_"
    "hubble,temperature,reheating_efolds,end_density,onset_conformal,"
    "constraint_error,pivot_residual) "
    "VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
    "SELECT "
    "bounce_field,bounce_velocity,onset_efolds,end_efolds,pivot_remaining,"
    "simulation_pivot,pivot_hubble,temperature,reheating_efolds,end_density,"
    "onset_conformal,constraint_error,pivot_residual FROM "
    "checkpoint_background_rows "
    "WHERE run_id=? AND kind=? AND task_id=?",
    background_rows_fields, CHECKPOINT_BACKGROUND_ROW_FIELDS,
    sizeof(background_result_t)};

static const field_t mode_rows_fields[] = {
    D(perturbation_result_t, window),
    I(perturbation_result_t, level),
    D(perturbation_result_t, vacuum_real),
    D(perturbation_result_t, vacuum_frequency),
    D(perturbation_result_t, objective),
    I(perturbation_result_t, successes),
    U(perturbation_result_t, nodes),
    D(perturbation_result_t, power),
    D(perturbation_result_t, freeze_power),
    D(perturbation_result_t, wronskian),
    D(perturbation_result_t, initial_efolds),
    D(perturbation_result_t, final_efolds)};

static const table_t mode_rows = {
    "INSERT INTO "
    "checkpoint_mode_rows(run_id,kind,task_id,window,level,vacuum_real,vacuum_"
    "frequency,objective,successes,nodes,power,freeze_power,wronskian,initial_"
    "efolds,final_efolds) "
    "VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
    "SELECT "
    "window,level,vacuum_real,vacuum_frequency,objective,successes,nodes,power,"
    "freeze_power,wronskian,initial_efolds,final_efolds FROM "
    "checkpoint_mode_rows "
    "WHERE run_id=? AND kind=? AND task_id=? ORDER BY window,level",
    mode_rows_fields, CHECKPOINT_MODE_ROW_FIELDS,
    sizeof(perturbation_result_t)};

static const field_t gr_rows_fields[] = {D(gr_result_t, freeze_efolds),
					 D(gr_result_t, scalar_power),
					 D(gr_result_t, tensor_power)};

static const table_t gr_rows = {
    "INSERT INTO "
    "checkpoint_gr_rows(run_id,kind,task_id,freeze_efolds,scalar_power,tensor_"
    "power) "
    "VALUES(?,?,?,?,?,?)",
    "SELECT freeze_efolds,scalar_power,tensor_power FROM checkpoint_gr_rows "
    "WHERE run_id=? AND kind=? AND task_id=? ORDER BY freeze_efolds",
    gr_rows_fields, 3, sizeof(gr_result_t)};

static const field_t mode_diagnostics_fields[] = {
    D(mode_diagnostics_t, background_constraint),
    D(mode_diagnostics_t, onset_efolds),
    D(mode_diagnostics_t, end_efolds),
    D(mode_diagnostics_t, total_conformal),
    U(mode_diagnostics_t, evaluations),
    U(mode_diagnostics_t, objective_nodes),
    U(mode_diagnostics_t, objective_grid_passes),
    U(mode_diagnostics_t, objective_input_node_groups),
    U(mode_diagnostics_t, sampled_nodes),
    U(mode_diagnostics_t, max_grid_nodes),
    U(mode_diagnostics_t, rhs_evaluations),
    U(mode_diagnostics_t, accepted),
    U(mode_diagnostics_t, rejected)};

static const table_t mode_diagnostics = {
    "INSERT INTO "
    "checkpoint_mode_diagnostics(run_id,kind,task_id,background_constraint,"
    "onset_efolds,end_efolds,total_conformal,evaluations,objective_nodes,"
    "objective_grid_passes,objective_input_node_groups,sampled_nodes,max_grid_"
    "nodes,rhs_evaluations,accepted,rejected) "
    "VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
    "SELECT "
    "background_constraint,onset_efolds,end_efolds,total_conformal,evaluations,"
    "objective_nodes,objective_grid_passes,objective_input_node_groups,sampled_"
    "nodes,max_grid_nodes,rhs_evaluations,accepted,rejected FROM "
    "checkpoint_mode_diagnostics "
    "WHERE run_id=? AND kind=? AND task_id=?",
    mode_diagnostics_fields, CHECKPOINT_MODE_DIAG_FIELDS,
    sizeof(mode_diagnostics_t)};

static const field_t gr_diagnostics_fields[] = {
    D(gr_diagnostics_t, end_efolds),	 D(gr_diagnostics_t, pivot_efolds),
    D(gr_diagnostics_t, initial_efolds), D(gr_diagnostics_t, crossing_efolds),
    D(gr_diagnostics_t, pivot_hubble),	 D(gr_diagnostics_t, wavenumber),
    D(gr_diagnostics_t, initial_ratio),	 D(gr_diagnostics_t, crossing_ratio),
    U(gr_diagnostics_t, accepted),	 U(gr_diagnostics_t, rejected),
    U(gr_diagnostics_t, rhs_evaluations)};

static const table_t gr_diagnostics = {
    "INSERT INTO "
    "checkpoint_gr_diagnostics(run_id,kind,task_id,end_efolds,pivot_efolds,"
    "initial_efolds,crossing_efolds,pivot_hubble,wavenumber,initial_ratio,"
    "crossing_ratio,accepted,rejected,rhs_evaluations) "
    "VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
    "SELECT "
    "end_efolds,pivot_efolds,initial_efolds,crossing_efolds,pivot_hubble,"
    "wavenumber,initial_ratio,crossing_ratio,accepted,rejected,rhs_evaluations "
    "FROM checkpoint_gr_diagnostics "
    "WHERE run_id=? AND kind=? AND task_id=?",
    gr_diagnostics_fields, CHECKPOINT_GR_DIAG_FIELDS, sizeof(gr_diagnostics_t)};

static const size_t checkpoint_prefix_length = sizeof CHECKPOINT_PREFIX - 1;

static const char *tables[] = {
    "schema",	     "builds",	  "runs",
    "sessions",	     "tasks",	  "background_inputs",
    "mode_inputs",   "gr_inputs", "background_rows",
    "mode_rows",     "gr_rows",	  "mode_diagnostics",
    "gr_diagnostics"};

static int ledger_table(const char *name)
{
  if (name && (!strcmp(name, "calibration_lineage") ||
	       !strcmp(name, "refinement_lineage") ||
	       !strcmp(name, "refinement_schema")))
    return 1;
  if (!name || strncmp(name, CHECKPOINT_PREFIX, checkpoint_prefix_length))
    return 0;
  for (size_t i = 0; i < CHECKPOINT_TABLE_COUNT; ++i)
    if (!strcmp(name + checkpoint_prefix_length, tables[i]))
      return 1;
  return 0;
}

/* The connection cannot mutate unrelated tables even indirectly via triggers.
 * SQLite's internal schema catalog writes are allowed only while installing
 * the compiled, fixed additive schema. No arbitrary SQL is exposed. */
static int authorize(void *ctx, int action, const char *a, const char *b,
		     const char *database, const char *source)
{
  checkpoint_t *d = ctx;
  switch (action) {
  case SQLITE_INSERT:
  case SQLITE_UPDATE:
    if (a && !strcmp(a, "refinement_schema"))
      return SQLITE_DENY;
    if (action == SQLITE_UPDATE && a &&
	(!strcmp(a, "calibration_lineage") || !strcmp(a, "refinement_lineage")))
      return SQLITE_DENY;
    if (d->readonly || source || !database || strcmp(database, "main"))
      return SQLITE_DENY;
    if (ledger_table(a))
      return SQLITE_OK;
    if (d->installing && a &&
	(!strcmp(a, "sqlite_master") || !strcmp(a, "sqlite_schema")))
      return SQLITE_OK;
    return SQLITE_DENY;
  case SQLITE_CREATE_TABLE:
    return d->installing && !source && ledger_table(a) ? SQLITE_OK
						       : SQLITE_DENY;
  case SQLITE_CREATE_INDEX:
    return d->installing && !source && ledger_table(b) ? SQLITE_OK
						       : SQLITE_DENY;
  case SQLITE_SELECT:
  case SQLITE_READ:
  case SQLITE_TRANSACTION:
    return SQLITE_OK;
  case SQLITE_PRAGMA:
    return a &&
		   (!strcmp(a, "foreign_key_check") ||
		    !strcmp(a, "foreign_keys") || !strcmp(a, "synchronous")) &&
		   (!b || !strcmp(a, "foreign_key_check"))
	       ? SQLITE_OK
	       : SQLITE_DENY;
  case SQLITE_FUNCTION:
    return b && !strcmp(b, "load_extension") ? SQLITE_DENY : SQLITE_OK;
  default:
    return SQLITE_DENY;
  }
}

static int fail(checkpoint_t *d, const char *msg)
{
  if (d)
    snprintf(d->error, sizeof d->error, "%s", msg);
  return 1;
}

static int sqlfail(checkpoint_t *d, const char *msg)
{
  if (d)
    snprintf(d->error, sizeof d->error, "%s: %s", msg, sqlite3_errmsg(d->sql));
  return 1;
}

static int valid(checkpoint_t *d)
{
  return d && d->sql && d->owner == pid_now();
}

/* The SQL may be an entire schema. Preserve SQLite's actual diagnostic
 * rather than filling the bounded error buffer with SQL text. */
static int exec(checkpoint_t *d, const char *sql)
{
  if (sqlite3_exec(d->sql, sql, NULL, NULL, NULL) != SQLITE_OK)
    return sqlfail(d, "Execute checkpoint SQL");
  return 0;
}

static int begin(checkpoint_t *d)
{
  if (!valid(d) || d->readonly)
    return fail(d, "Invalid or read-only checkpoint owner");
  return exec(d, "BEGIN IMMEDIATE");
}

static int finish(checkpoint_t *d, int err)
{
  if (!err && !exec(d, "COMMIT"))
    return 0;
  /* Preserve the original diagnostic, including COMMIT failures. */
  if (!sqlite3_get_autocommit(d->sql) &&
      sqlite3_exec(d->sql, "ROLLBACK", NULL, NULL, NULL) != SQLITE_OK)
    return sqlfail(d, "Checkpoint rollback failed");
  return 1;
}

static int prep(checkpoint_t *d, const char *sql, sqlite3_stmt **s)
{
  return sqlite3_prepare_v2(d->sql, sql, -1, s, NULL) == SQLITE_OK
	     ? 0
	     : sqlfail(d, "Prepare checkpoint SQL");
}

static int text(sqlite3_stmt *s, int i, const char *v)
{
  return !v || sqlite3_bind_text(s, i, v, -1, SQLITE_TRANSIENT) != SQLITE_OK;
}

static int integer(sqlite3_stmt *s, int i, int64_t v)
{
  return sqlite3_bind_int64(s, i, v) != SQLITE_OK;
}

static int real(sqlite3_stmt *s, int i, double v)
{
  return !isfinite(v) || sqlite3_bind_double(s, i, v) != SQLITE_OK;
}

static int key(sqlite3_stmt *s, int64_t run, int kind, uint64_t id)
{
  return id > INT64_MAX || integer(s, 1, run) || integer(s, 2, kind) ||
	 integer(s, 3, (int64_t)id);
}

static int done(checkpoint_t *d, sqlite3_stmt *s, int err)
{
  if (!err && sqlite3_step(s) != SQLITE_DONE)
    err = sqlfail(d, "Execute checkpoint SQL");
  if (sqlite3_finalize(s) != SQLITE_OK && !err)
    err = sqlfail(d, "Finalize checkpoint SQL");
  return err;
}

static int istext(sqlite3_stmt *s, int i, const char *v)
{
  if (!v || sqlite3_column_type(s, i) != SQLITE_TEXT)
    return 0;
  const unsigned char *p = sqlite3_column_text(s, i);
  return p && sqlite3_column_bytes(s, i) == (int)strlen(v) &&
	 !memcmp(p, v, strlen(v));
}

static int isint(sqlite3_stmt *s, int i, int64_t v)
{
  return sqlite3_column_type(s, i) == SQLITE_INTEGER &&
	 sqlite3_column_int64(s, i) == v;
}

static int exact_one(checkpoint_t *d, sqlite3_stmt *s, int err)
{
  if (!err && sqlite3_step(s) != SQLITE_DONE)
    err = fail(d, "Unexpected additional checkpoint row");
  sqlite3_finalize(s);
  return err;
}

int checkpoint_abi(void) { return CHECKPOINT_ABI; }

const char *checkpoint_sqlite_version(void) { return sqlite3_libversion(); }

const char *checkpoint_error(const checkpoint_t *d)
{
  return d ? d->error : "Cannot open SQLite database";
}

int checkpoint_open(const char *path, int ro, checkpoint_t **out)
{
  if (!out || !path || !*path || (ro != 0 && ro != 1))
    return 1;
  *out = NULL;
  checkpoint_t *d = calloc(1, sizeof *d);
  if (!d)
    return 1;
  d->owner = pid_now();
  d->readonly = ro;
  if (sqlite3_open_v2(path, &d->sql,
		      (ro ? SQLITE_OPEN_READONLY : SQLITE_OPEN_READWRITE) |
			  SQLITE_OPEN_FULLMUTEX,
		      NULL) != SQLITE_OK) {
    if (d->sql)
      sqlite3_close(d->sql);
    free(d);
    return 1;
  }
  if (sqlite3_db_readonly(d->sql, "main") != ro ||
      sqlite3_busy_timeout(d->sql, SQLITE_BUSY_TIMEOUT_MS) != SQLITE_OK ||
      exec(d, "PRAGMA foreign_keys=ON") ||
      (!ro && exec(d, "PRAGMA synchronous=FULL"))) {
    sqlite3_close(d->sql);
    free(d);
    return 1;
  }
  sqlite3_stmt *s = NULL;
  if (prep(d, "PRAGMA foreign_keys", &s) || sqlite3_step(s) != SQLITE_ROW ||
      !isint(s, 0, 1)) {
    sqlite3_finalize(s);
    sqlite3_close(d->sql);
    free(d);
    return 1;
  }
  sqlite3_finalize(s);
  if (!ro) {
    s = NULL;
    if (prep(d, "PRAGMA synchronous", &s) || sqlite3_step(s) != SQLITE_ROW ||
	!isint(s, 0, 2)) {
      sqlite3_finalize(s);
      sqlite3_close(d->sql);
      free(d);
      return 1;
    }
    sqlite3_finalize(s);
  }
  if (sqlite3_set_authorizer(d->sql, authorize, d) != SQLITE_OK) {
    sqlite3_close(d->sql);
    free(d);
    return 1;
  }
  *out = d;
  return 0;
}

void checkpoint_close(checkpoint_t **ptr)
{
  if (!ptr || !valid(*ptr))
    return;
  checkpoint_t *d = *ptr;
  sqlite3_close(d->sql);
  free(d);
  *ptr = NULL;
}

static int lineage_table_exists(checkpoint_t *d, int *exists);
static int refinement_table_exists(checkpoint_t *d, int *exists);
static int refinement_enabled(checkpoint_t *d, int *enabled);
static int refinement_by_id(checkpoint_t *d, int64_t run,
			    refinement_link_t *out);
static int check_task(checkpoint_t *d, int64_t run, const execution_task_t *t,
		      int *pending);
static int schema_check(checkpoint_t *d, int *exists)
{
  sqlite3_stmt *s = NULL;
  unsigned seen = 0;
  int rc;
  if (prep(d,
	   "SELECT name FROM sqlite_master WHERE type='table' AND name "
	   "GLOB '" CHECKPOINT_PREFIX "*'",
	   &s))
    return 1;
  while ((rc = sqlite3_step(s)) == SQLITE_ROW) {
    const char *name = (const char *)sqlite3_column_text(s, 0);
    size_t i;
    for (i = 0; i < CHECKPOINT_TABLE_COUNT; ++i)
      if (name && !strcmp(name + checkpoint_prefix_length, tables[i]))
	break;
    if (i == CHECKPOINT_TABLE_COUNT || (seen & (1u << i))) {
      sqlite3_finalize(s);
      return fail(d, "Unknown checkpoint table");
    }
    seen |= 1u << i;
  }
  sqlite3_finalize(s);
  if (rc != SQLITE_DONE)
    return sqlfail(d, "Read checkpoint schema");
  int lineage_exists = 0, refinement_exists = 0, refinement_version = 0;
  if (lineage_table_exists(d, &lineage_exists) ||
      refinement_table_exists(d, &refinement_exists) ||
      refinement_enabled(d, &refinement_version))
    return 1;
  if (refinement_exists != refinement_version)
    return fail(d, "Incomplete refinement extension");
  *exists = seen != 0;
  if (!seen)
    return (lineage_exists || refinement_exists)
	       ? fail(d, "Orphan lineage catalog")
	       : 0;
  if (seen != CHECKPOINT_DIAG_SEEN_ALL ||
      prep(d, "SELECT singleton,version FROM checkpoint_schema", &s))
    return fail(d, "Incomplete checkpoint schema");
  int err = sqlite3_step(s) != SQLITE_ROW || !isint(s, 0, 1) || !isint(s, 1, 3);
  if (exact_one(d, s, err))
    return fail(d, "Unknown checkpoint schema version");
  for (size_t i = 0; i < CHECKPOINT_TABLE_COUNT; ++i) {
    char query[128];
    snprintf(query, sizeof query,
	     "PRAGMA foreign_key_check(" CHECKPOINT_PREFIX "%s)", tables[i]);
    if (prep(d, query, &s))
      return 1;
    rc = sqlite3_step(s);
    sqlite3_finalize(s);
    if (rc != SQLITE_DONE)
      return fail(d, "Checkpoint foreign-key violation");
  }
  if (lineage_exists) {
    if (prep(d, "PRAGMA foreign_key_check(calibration_lineage)", &s))
      return 1;
    rc = sqlite3_step(s);
    sqlite3_finalize(s);
    if (rc != SQLITE_DONE)
      return fail(d, "Calibration lineage foreign-key violation");
  }
  if (refinement_exists) {
    if (prep(d, "PRAGMA foreign_key_check(refinement_lineage)", &s))
      return 1;
    rc = sqlite3_step(s);
    sqlite3_finalize(s);
    if (rc != SQLITE_DONE)
      return fail(d, "Refinement lineage foreign-key violation");
  }
  return 0;
}

int checkpoint_schema(checkpoint_t *d)
{
  int exists = 0;

  if (!valid(d) || schema_check(d, &exists))
    return 1;
  return exists ? 0 : fail(d, "Missing task catalog");
}

static void hex(const unsigned char bytes[SHA256_DIGEST_BYTES],
		char out[SHA256_HEX_BUFFER])
{
  static const char digits[] = "0123456789abcdef";
  for (size_t i = 0; i < SHA256_DIGEST_BYTES; ++i) {
    out[2 * i] = digits[bytes[i] >> 4];
    out[2 * i + 1] = digits[bytes[i] & 15];
  }
  out[SHA256_HEX_LENGTH] = 0;
}

static int task_hash(const execution_task_t *t,
		     unsigned char hash[SHA256_DIGEST_BYTES])
{
  unsigned char frame[WORKFLOW_IPC_FRAME_BYTES];
  if (!t || !t->task_id || t->task_id > INT64_MAX ||
      (t->grid_scale != 1 &&
       (t->kind != TASK_LQC || (t->grid_scale != 2 && t->grid_scale != 4))) ||
      provenance_task(t, sizeof *t, frame, sizeof frame))
    return 1;
  sha256(frame, sizeof frame, hash);
  return 0;
}

static int result_hash(const execution_task_t *t, const execution_result_t *r,
		       char out[SHA256_HEX_BUFFER])
{
  unsigned char frame[WORKFLOW_IPC_FRAME_BYTES], hash[SHA256_DIGEST_BYTES];
  if (provenance_result(t, sizeof *t, r, sizeof *r, frame, sizeof frame))
    return 1;
  sha256(frame, sizeof frame, hash);
  hex(hash, out);
  return 0;
}

/* The canonical provenance gate is shared with smoke. Additional production
 * gates verify physical normalization explicitly, both before commit and
 * resume. */
static int production_quality(checkpoint_t *d, const execution_task_t *t,
			      const execution_result_t *r)
{
  if (!d->production)
    return 0;
  if (t->kind == TASK_BACKGROUND) {
    const background_result_t *b = &r->payload.background;
    double target = t->payload.background.factor *
		    lqc_study_values.reference_pivot_simulation;
    return !isfinite(target) || target <= 0. || b->simulation_pivot <= 0. ||
	   fabs(log(b->simulation_pivot / target)) >
	       policy_constants.quality.pivot_log_residual ||
	   b->constraint_error > policy_constants.quality.production_constraint;
  }
  if (t->kind == TASK_LQC)
    return r->payload.mode.diag.background_constraint >
	   policy_constants.quality.production_constraint;
  if (t->kind == TASK_GR) {
    const gr_diagnostics_t *g = &r->payload.gr.diag;
    double target = g->pivot_hubble * t->payload.gr.pivot_ratio;
    return !isfinite(target) || target <= 0. ||
	   fabs(g->wavenumber / target - 1.) >
	       policy_constants.quality.gr_ratio_residual ||
	   fabs((g->end_efolds - g->pivot_efolds) -
		t->payload.gr.pivot_remaining) >
	       policy_constants.quality.gr_pivot_efolds_error;
  }
  return 1;
}

static int write_fields(checkpoint_t *d, const table_t *table, int64_t run,
			const execution_task_t *t, const void *row)
{
  sqlite3_stmt *s = NULL;
  if (prep(d, table->insert, &s))
    return 1;
  int err = key(s, run, t->kind, t->task_id);
  for (size_t i = 0; !err && i < table->n; ++i) {
    const unsigned char *p =
	(const unsigned char *)row + table->fields[i].offset;
    int col = (int)i + 4;
    if (table->fields[i].type == 0) {
      double v;
      memcpy(&v, p, sizeof v);
      err = real(s, col, v);
    } else if (table->fields[i].type == 1) {
      int32_t v;
      memcpy(&v, p, sizeof v);
      err = integer(s, col, v);
    } else {
      uint64_t v;
      memcpy(&v, p, sizeof v);
      err = v > INT64_MAX || integer(s, col, (int64_t)v);
    }
  }
  if (err)
    fail(d, "Invalid checkpoint field binding");
  return done(d, s, err);
}
static int read_fields(checkpoint_t *d, const table_t *table, int64_t run,
		       const execution_task_t *t, void *rows, size_t cap,
		       size_t *n)
{
  sqlite3_stmt *s = NULL;
  *n = 0;
  if (prep(d, table->select, &s))
    return 1;
  int err = key(s, run, t->kind, t->task_id), rc = SQLITE_DONE;
  while (!err && (rc = sqlite3_step(s)) == SQLITE_ROW) {
    if (*n >= cap) {
      err = 1;
      break;
    }
    unsigned char *row = (unsigned char *)rows + *n * table->size;
    memset(row, 0, table->size);
    for (size_t i = 0; !err && i < table->n; ++i) {
      unsigned char *p = row + table->fields[i].offset;
      int type = sqlite3_column_type(s, (int)i);
      if (table->fields[i].type == 0) {
	double v = sqlite3_column_double(s, (int)i);
	if ((type != SQLITE_FLOAT && type != SQLITE_INTEGER) || !isfinite(v))
	  err = 1;
	else
	  memcpy(p, &v, sizeof v);
      } else {
	int64_t v = sqlite3_column_int64(s, (int)i);
	if (type != SQLITE_INTEGER)
	  err = 1;
	else if (table->fields[i].type == 1) {
	  if (v < INT32_MIN || v > INT32_MAX)
	    err = 1;
	  else {
	    int32_t x = (int32_t)v;
	    memcpy(p, &x, sizeof x);
	  }
	} else if (v < 0)
	  err = 1;
	else {
	  uint64_t x = (uint64_t)v;
	  memcpy(p, &x, sizeof x);
	}
      }
    }
    ++*n;
  }
  sqlite3_finalize(s);
  return err || rc != SQLITE_DONE
	     ? fail(d, "Invalid or excess checkpoint numerical rows")
	     : 0;
}
static const table_t *input_table(int kind)
{
  return kind == 1   ? &background_inputs
	 : kind == 2 ? &mode_inputs
	 : kind == 3 ? &gr_inputs
		     : NULL;
}
static int load_input(checkpoint_t *d, int64_t run, const execution_task_t *t,
		      execution_task_t *out)
{
  const table_t *table = input_table(t->kind);
  size_t n;
  memset(out, 0, sizeof *out);
  out->kind = t->kind;
  out->task_id = t->task_id;
  out->grid_scale = t->grid_scale;
  if (!table || read_fields(d, table, run, t, &out->payload, 1, &n) || n != 1)
    return fail(d, "Checkpoint input mismatch");
  return 0;
}
static int load_result(checkpoint_t *d, int64_t run, const execution_task_t *t,
		       execution_result_t *r)
{
  size_t n = 0, m = 0;
  memset(r, 0, sizeof *r);
  r->kind = t->kind;
  r->task_id = t->task_id;
  if (t->kind == 1) {
    if (read_fields(d, &background_rows, run, t, &r->payload.background, 1, &n))
      return 1;
  } else if (t->kind == 2) {
    if (read_fields(d, &mode_rows, run, t, r->payload.mode.rows, MODE_ROWS,
		    &n) ||
	read_fields(d, &mode_diagnostics, run, t, &r->payload.mode.diag, 1, &m))
      return 1;
    if ((n || m) && (n != MODE_ROWS || m != 1))
      return fail(d, "Incomplete checkpoint mode result");
  } else if (t->kind == 3) {
    if (read_fields(d, &gr_rows, run, t, r->payload.gr.rows, LQC_GR_ROW_COUNT,
		    &n) ||
	read_fields(d, &gr_diagnostics, run, t, &r->payload.gr.diag, 1, &m))
      return 1;
    if ((n || m) && (n != LQC_GR_ROW_COUNT || m != 1))
      return fail(d, "Incomplete checkpoint GR result");
  } else
    return fail(d, "Unknown checkpoint task kind");
  r->row_count = (int32_t)n;
  return 0;
}
static int write_result(checkpoint_t *d, int64_t run, const execution_task_t *t,
			const execution_result_t *r)
{
  if (t->kind == 1)
    return write_fields(d, &background_rows, run, t, &r->payload.background);
  if (t->kind == 2) {
    for (size_t i = 0; i < MODE_ROWS; ++i)
      if (write_fields(d, &mode_rows, run, t, &r->payload.mode.rows[i]))
	return 1;
    return write_fields(d, &mode_diagnostics, run, t, &r->payload.mode.diag);
  }
  for (size_t i = 0; i < LQC_GR_ROW_COUNT; ++i)
    if (write_fields(d, &gr_rows, run, t, &r->payload.gr.rows[i]))
      return 1;
  return write_fields(d, &gr_diagnostics, run, t, &r->payload.gr.diag);
}
/* The design hash retains the canonical v1 domain and ordering. */
typedef struct {
  int kind;
  uint64_t id;
  unsigned char hash[SHA256_DIGEST_BYTES];
} Member;
static int compare_member(const void *a, const void *b)
{
  const Member *x = a, *y = b;
  if (x->kind != y->kind)
    return x->kind < y->kind ? -1 : 1;
  return x->id == y->id ? 0 : x->id < y->id ? -1 : 1;
}
static int design_hash(const schedule_item_t *items, size_t n, size_t size,
		       char out[SHA256_HEX_BUFFER])
{
  static const unsigned char prefix[] = "LQC checkpoint design v1";
  unsigned char hash[SHA256_DIGEST_BYTES];
  int rc = 1;
  if (!items || !n || n > MAX_CHECKPOINT_TASKS || size != sizeof *items)
    return 1;
  Member *m = calloc(n, sizeof *m);
  unsigned char *buf = malloc(sizeof prefix + n * SHA256_DIGEST_BYTES);
  if (!m || !buf)
    goto end;
  for (size_t i = 0; i < n; ++i) {
    m[i].kind = items[i].task.kind;
    m[i].id = items[i].task.task_id;
    if (task_hash(&items[i].task, m[i].hash))
      goto end;
  }
  qsort(m, n, sizeof *m, compare_member);
  memcpy(buf, prefix, sizeof prefix);
  for (size_t i = 0; i < n; ++i) {
    if (i && !compare_member(&m[i - 1], &m[i]))
      goto end;
    memcpy(buf + sizeof prefix + i * SHA256_DIGEST_BYTES, m[i].hash,
	   SHA256_DIGEST_BYTES);
  }
  sha256(buf, sizeof prefix + n * SHA256_DIGEST_BYTES, hash);
  hex(hash, out);
  rc = 0;
end:
  free(m);
  free(buf);
  return rc;
}

static int hash_valid(const char *s)
{
  return s && strlen(s) == SHA256_HEX_LENGTH &&
	 strspn(s, "0123456789abcdef") == SHA256_HEX_LENGTH;
}

static int build_bind(sqlite3_stmt *s, const checkpoint_build_t *b)
{
  return text(s, 1, b->catalog_sha256) || text(s, 2, b->source_sha256) ||
	 text(s, 3, b->library_sha256) || text(s, 4, b->worker_sha256) ||
	 integer(s, 5, b->provenance_abi) || integer(s, 6, b->science_abi) ||
	 integer(s, 7, b->background_abi) ||
	 integer(s, 8, b->perturbation_abi) ||
	 integer(s, 9, b->classical_abi) || integer(s, 10, b->execution_abi) ||
	 integer(s, 11, b->scheduling_abi) || integer(s, 12, b->dispatch_abi) ||
	 integer(s, 13, b->worker_abi) || integer(s, 14, b->ipc_abi) ||
	 integer(s, 15, b->simd_width) || text(s, 16, b->system) ||
	 text(s, 17, b->machine) || text(s, 18, b->cpu);
}

static int build_id(checkpoint_t *d, const checkpoint_build_t *b, int64_t *id)
{
  sqlite3_stmt *s = NULL;
  *id = 0;
  if (prep(d, "SELECT build_id FROM checkpoint_builds WHERE " BUILD_WHERE, &s))
    return 1;
  if (build_bind(s, b)) {
    sqlite3_finalize(s);
    return fail(d, "Invalid build identity");
  }
  int rc = sqlite3_step(s);
  if (rc == SQLITE_DONE) {
    sqlite3_finalize(s);
    return 0;
  }
  if (rc != SQLITE_ROW || sqlite3_column_type(s, 0) != SQLITE_INTEGER) {
    sqlite3_finalize(s);
    return sqlfail(d, "Read build identity");
  }
  *id = sqlite3_column_int64(s, 0);
  return exact_one(d, s, *id <= 0);
}
static int lookup_run(checkpoint_t *d, const char *name, const char *profile,
		      const char *resolution, const char *design, int64_t bid,
		      int64_t *run)
{
  sqlite3_stmt *s = NULL;
  *run = 0;
  if (prep(d,
	   "SELECT "
	   "run_id,build_id,registry_profile,resolution,design_sha256 "
	   "FROM checkpoint_runs WHERE name=?",
	   &s))
    return 1;
  if (text(s, 1, name)) {
    sqlite3_finalize(s);
    return fail(d, "Invalid run name");
  }
  int rc = sqlite3_step(s);
  if (rc == SQLITE_DONE) {
    sqlite3_finalize(s);
    return 0;
  }
  if (rc != SQLITE_ROW || !bid || !isint(s, 1, bid) || !istext(s, 2, profile) ||
      !istext(s, 3, resolution) || !istext(s, 4, design) ||
      sqlite3_column_type(s, 0) != SQLITE_INTEGER) {
    sqlite3_finalize(s);
    return fail(d, "Checkpoint build or registered inputs changed; "
		   "use a new run name");
  }
  *run = sqlite3_column_int64(s, 0);
  return exact_one(d, s, *run <= 0);
}
/* Additive catalog, installed only as part of a linked-run registration.
 * Older checkpoint tables and their schema version are left unchanged. */
static int lineage_table_exists(checkpoint_t *d, int *exists)
{
  sqlite3_stmt *s = NULL;
  if (prep(d,
	   "SELECT type FROM sqlite_master WHERE "
	   "name='calibration_lineage'",
	   &s))
    return 1;
  int rc = sqlite3_step(s);
  *exists = 0;
  if (rc == SQLITE_DONE) {
    sqlite3_finalize(s);
    return 0;
  }
  if (rc != SQLITE_ROW || !istext(s, 0, "table")) {
    sqlite3_finalize(s);
    return fail(d, "Invalid calibration lineage catalog");
  }
  *exists = 1;
  return exact_one(d, s, 0);
}
static int lineage_by_id(checkpoint_t *d, int64_t rid,
			 calibration_lineage_t *out)
{
  sqlite3_stmt *s = NULL;
  int exists = 0;
  memset(out, 0, sizeof *out);
  if (lineage_table_exists(d, &exists))
    return 1;
  if (!exists)
    return 0;
  if (prep(d,
	   "SELECT "
	   "l.source_run_id,r.name,l.source_manifest_sha256,l.bindings_"
	   "sha256 FROM calibration_lineage l LEFT JOIN checkpoint_runs "
	   "r ON r.run_id=l.source_run_id WHERE l.run_id=?",
	   &s))
    return 1;
  if (integer(s, 1, rid)) {
    sqlite3_finalize(s);
    return 1;
  }
  int rc = sqlite3_step(s);
  if (rc == SQLITE_DONE) {
    sqlite3_finalize(s);
    return 0;
  }
  if (rc != SQLITE_ROW) {
    sqlite3_finalize(s);
    return fail(d, "Cannot read calibration lineage");
  }
  out->source_run = sqlite3_column_int64(s, 0);
  const char *name = (const char *)sqlite3_column_text(s, 1),
	     *manifest = (const char *)sqlite3_column_text(s, 2),
	     *bindings = (const char *)sqlite3_column_text(s, 3);
  int bad = out->source_run <= 0 || out->source_run == rid ||
	    sqlite3_column_type(s, 0) != SQLITE_INTEGER || !name || !*name ||
	    sqlite3_column_bytes(s, 1) != (int)strlen(name) ||
	    strlen(name) >= sizeof out->source_name || !hash_valid(manifest) ||
	    !hash_valid(bindings) ||
	    sqlite3_column_bytes(s, 2) != SHA256_HEX_LENGTH ||
	    sqlite3_column_bytes(s, 3) != SHA256_HEX_LENGTH;
  if (!bad) {
    strcpy(out->source_name, name);
    memcpy(out->source_manifest, manifest, SHA256_HEX_BUFFER);
    memcpy(out->bindings, bindings, SHA256_HEX_BUFFER);
  }
  if (exact_one(d, s, bad))
    return fail(d, "Invalid calibration lineage");
  return 0;
}

int checkpoint_lineage(checkpoint_t *d, const char *name,
		       calibration_lineage_t *out)
{
  if (!valid(d) || !name || !*name || !out)
    return fail(d, "Invalid lineage lookup");
  memset(out, 0, sizeof *out);
  int exists = 0;
  if (lineage_table_exists(d, &exists))
    return 1;
  if (!exists)
    return 0;
  sqlite3_stmt *s = NULL;
  if (prep(d, "SELECT run_id FROM checkpoint_runs WHERE name=?", &s))
    return 1;
  if (text(s, 1, name)) {
    sqlite3_finalize(s);
    return 1;
  }
  int rc = sqlite3_step(s);
  if (rc == SQLITE_DONE) {
    sqlite3_finalize(s);
    return 0;
  }
  if (rc != SQLITE_ROW) {
    sqlite3_finalize(s);
    return 1;
  }
  int64_t rid = sqlite3_column_int64(s, 0);
  if (exact_one(d, s, rid <= 0))
    return 1;
  return lineage_by_id(d, rid, out);
}

int checkpoint_linked_design(char *design, size_t size,
			     const calibration_lineage_t *l)
{
  static const unsigned char prefix[] = "LQC linked checkpoint design v1";
  unsigned char bytes[sizeof prefix + sizeof(uint64_t) + 3 * SHA256_HEX_LENGTH],
      hash[SHA256_DIGEST_BYTES];
  if (!design || size != SHA256_HEX_BUFFER || !memchr(design, 0, size) ||
      !hash_valid(design) || !l || l->source_run <= 0 ||
      !memchr(l->source_manifest, 0, sizeof l->source_manifest) ||
      !memchr(l->bindings, 0, sizeof l->bindings) ||
      !hash_valid(l->source_manifest) || !hash_valid(l->bindings))
    return 1;
  memcpy(bytes, prefix, sizeof prefix);
  unsigned char *b = bytes + sizeof prefix;
  for (size_t i = 0; i < sizeof(uint64_t); ++i)
    b[i] = (unsigned char)((uint64_t)l->source_run >> (8 * i));
  memcpy(b + sizeof(uint64_t), design, SHA256_HEX_LENGTH);
  memcpy(b + sizeof(uint64_t) + SHA256_HEX_LENGTH, l->source_manifest,
	 SHA256_HEX_LENGTH);
  memcpy(b + sizeof(uint64_t) + 2 * SHA256_HEX_LENGTH, l->bindings,
	 SHA256_HEX_LENGTH);
  sha256(bytes, sizeof bytes, hash);
  hex(hash, design);
  return 0;
}

static int lineage_equal(const calibration_lineage_t *a,
			 const calibration_lineage_t *b)
{
  if (!b)
    return a->source_run == 0;
  return memchr(b->source_name, 0, sizeof b->source_name) &&
	 memchr(b->source_manifest, 0, sizeof b->source_manifest) &&
	 memchr(b->bindings, 0, sizeof b->bindings) &&
	 a->source_run == b->source_run &&
	 !strcmp(a->source_name, b->source_name) &&
	 !strcmp(a->source_manifest, b->source_manifest) &&
	 !strcmp(a->bindings, b->bindings);
}

static int lineage_insert(checkpoint_t *d, int64_t rid,
			  const calibration_lineage_t *l)
{
  sqlite3_stmt *s = NULL;
  int exists = 0;
  if (lineage_table_exists(d, &exists))
    return 1;
  if (!exists)
    return fail(d, "Missing calibration lineage table");
  /* Source must still be a complete, production, background-only run. The
       archive validator checked every result hash under the parent lock. */
  if (prep(d,
	   "SELECT r.name,(SELECT COUNT(*) FROM checkpoint_tasks WHERE "
	   "run_id=r.run_id),(SELECT COUNT(*) FROM checkpoint_tasks "
	   "WHERE run_id=r.run_id AND kind=1 AND result_sha256 IS NOT "
	   "NULL),(SELECT COUNT(*) FROM background_configurations) FROM "
	   "checkpoint_runs r WHERE run_id=? AND resolution='production' "
	   "AND registry_profile='production'",
	   &s))
    return 1;
  int bad = integer(s, 1, l->source_run) || sqlite3_step(s) != SQLITE_ROW ||
	    !istext(s, 0, l->source_name) || sqlite3_column_int64(s, 1) <= 0 ||
	    sqlite3_column_int64(s, 1) != sqlite3_column_int64(s, 2) ||
	    sqlite3_column_int64(s, 1) != sqlite3_column_int64(s, 3);
  if (exact_one(d, s, bad))
    return fail(d, "Calibration source is not complete");
  if (prep(d, "INSERT INTO calibration_lineage VALUES(?,?,?,?)", &s))
    return 1;
  return done(d, s,
	      integer(s, 1, rid) || integer(s, 2, l->source_run) ||
		  text(s, 3, l->source_manifest) || text(s, 4, l->bindings));
}

static int refinement_enabled(checkpoint_t *d, int *enabled)
{
  *enabled = 0;
  sqlite3_stmt *s = NULL;
  if (prep(d, "SELECT type FROM sqlite_master WHERE name='refinement_schema'",
	   &s))
    return 1;
  int rc = sqlite3_step(s);
  if (rc == SQLITE_DONE) {
    sqlite3_finalize(s);
    return 0;
  }
  if (rc != SQLITE_ROW || !istext(s, 0, "table")) {
    sqlite3_finalize(s);
    return fail(d, "Invalid refinement schema marker");
  }
  if (exact_one(d, s, 0) ||
      prep(d, "SELECT singleton,version FROM refinement_schema", &s))
    return 1;
  if (exact_one(d, s,
		sqlite3_step(s) != SQLITE_ROW || !isint(s, 0, 1) ||
		    !isint(s, 1, 1)))
    return fail(d, "Unknown refinement extension version");
  if (prep(d,
	   "SELECT sql FROM sqlite_master WHERE type='table' AND "
	   "name='checkpoint_tasks'",
	   &s))
    return 1;
  rc = sqlite3_step(s);
  const char *sql =
      rc == SQLITE_ROW ? (const char *)sqlite3_column_text(s, 0) : NULL;
  if (exact_one(d, s,
		!sql || !strstr(sql, "CHECK(grid_scale=1 OR (kind=2 AND "
				     "grid_scale IN (2,4)))")))
    return fail(d, "Refinement grid catalog is incompatible");
  *enabled = 1;
  return 0;
}

static int refinement_table_exists(checkpoint_t *d, int *exists)
{
  sqlite3_stmt *s = NULL;
  *exists = 0;
  if (prep(d,
	   "SELECT type FROM sqlite_master WHERE "
	   "name='refinement_lineage'",
	   &s))
    return 1;
  int rc = sqlite3_step(s);
  if (rc == SQLITE_DONE) {
    sqlite3_finalize(s);
    return 0;
  }
  if (rc != SQLITE_ROW || !istext(s, 0, "table")) {
    sqlite3_finalize(s);
    return fail(d, "Invalid refinement catalog");
  }
  *exists = 1;
  return exact_one(d, s, 0);
}

static int refinement_by_id(checkpoint_t *d, int64_t run,
			    refinement_link_t *out)
{
  int exists = 0;
  memset(out, 0, sizeof *out);
  if (refinement_table_exists(d, &exists))
    return 1;
  if (!exists)
    return 0;
  sqlite3_stmt *s = NULL;
  if (prep(d,
	   "SELECT "
	   "source_run_id,source_kind,source_task_id,source_result_sha256,"
	   "source_manifest_sha256 FROM refinement_lineage WHERE run_id=?",
	   &s))
    return 1;
  if (integer(s, 1, run)) {
    sqlite3_finalize(s);
    return 1;
  }
  int rc = sqlite3_step(s);
  if (rc == SQLITE_DONE) {
    sqlite3_finalize(s);
    return 0;
  }
  if (rc != SQLITE_ROW) {
    sqlite3_finalize(s);
    return fail(d, "Cannot read refinement lineage");
  }
  out->source_run = sqlite3_column_int64(s, 0);
  out->source_kind = sqlite3_column_int(s, 1);
  out->source_task = (uint64_t)sqlite3_column_int64(s, 2);
  int bad = out->source_run <= 0 || out->source_run == run ||
	    (out->source_kind != 2 && out->source_kind != 3) ||
	    !out->source_task || out->source_task > INT64_MAX;
  char *dst[] = {out->source_result, out->source_manifest};
  for (int i = 0; i < 2; ++i) {
    const char *v = (const char *)sqlite3_column_text(s, 3 + i);
    if (sqlite3_column_type(s, 3 + i) != SQLITE_TEXT ||
	sqlite3_column_bytes(s, 3 + i) != SHA256_HEX_LENGTH || !hash_valid(v))
      bad = 1;
    else
      memcpy(dst[i], v, SHA256_HEX_BUFFER);
  }
  return exact_one(d, s, bad);
}

static int refinement_equal(const refinement_link_t *a,
			    const refinement_link_t *b)
{
  if (!b)
    return a->source_run == 0;
  return a->source_run == b->source_run && a->source_kind == b->source_kind &&
	 a->source_task == b->source_task &&
	 memchr(b->source_result, 0, SHA256_HEX_BUFFER) &&
	 memchr(b->source_manifest, 0, SHA256_HEX_BUFFER) &&
	 !strcmp(a->source_result, b->source_result) &&
	 !strcmp(a->source_manifest, b->source_manifest);
}

static void ref_put64(unsigned char *p, uint64_t v)
{
  for (size_t i = 0; i < sizeof(uint64_t); ++i)
    p[i] = (unsigned char)(v >> (i * 8));
}

static int refinement_design(char out[SHA256_HEX_BUFFER],
			     const refinement_link_t *l)
{
  static const unsigned char prefix[] = "LQC refinement design v1";
  unsigned char
      bytes[sizeof prefix + 3 * sizeof(uint64_t) + 3 * SHA256_HEX_LENGTH],
      h[SHA256_DIGEST_BYTES];
  if (!l || l->source_run <= 0 ||
      (l->source_kind != 2 && l->source_kind != 3) || !l->source_task ||
      l->source_task > INT64_MAX ||
      !memchr(l->source_result, 0, SHA256_HEX_BUFFER) ||
      !memchr(l->source_manifest, 0, SHA256_HEX_BUFFER) ||
      !hash_valid(l->source_result) || !hash_valid(l->source_manifest))
    return 1;
  memcpy(bytes, prefix, sizeof prefix);
  unsigned char *p = bytes + sizeof prefix;
  ref_put64(p, (uint64_t)l->source_run);
  ref_put64(p + sizeof(uint64_t), (uint64_t)l->source_kind);
  ref_put64(p + 2 * sizeof(uint64_t), l->source_task);
  memcpy(p + 3 * sizeof(uint64_t), out, SHA256_HEX_LENGTH);
  memcpy(p + 3 * sizeof(uint64_t) + SHA256_HEX_LENGTH, l->source_result,
	 SHA256_HEX_LENGTH);
  memcpy(p + 3 * sizeof(uint64_t) + 2 * SHA256_HEX_LENGTH, l->source_manifest,
	 SHA256_HEX_LENGTH);
  sha256(bytes, sizeof bytes, h);
  hex(h, out);
  return 0;
}

static int refinement_insert(checkpoint_t *d, int64_t run,
			     const refinement_link_t *l)
{
  int enabled = 0;
  if (refinement_enabled(d, &enabled) || !enabled)
    return fail(d, "Refinement extension not enabled");
  sqlite3_stmt *s = NULL;
  if (prep(d, "INSERT INTO refinement_lineage VALUES(?,?,?,?,?,?)", &s))
    return 1;
  return done(d, s,
	      integer(s, 1, run) || integer(s, 2, l->source_run) ||
		  integer(s, 3, l->source_kind) ||
		  integer(s, 4, (int64_t)l->source_task) ||
		  text(s, 5, l->source_result) ||
		  text(s, 6, l->source_manifest));
}

static int refinement_validate(checkpoint_t *d, const refinement_link_t *l,
			       const schedule_item_t *items, size_t n)
{
  refinement_link_t actual;
  execution_task_t t;
  execution_result_t r;
  if (checkpoint_refinement_source(d, l->source_run, l->source_kind,
				   l->source_task, l->source_result, &actual,
				   &t, &r) ||
      !refinement_equal(&actual, l))
    return fail(d, "Refinement source changed");
  if (items) {
    schedule_item_t plan[REFINEMENT_STAGE_COUNT];
    if (n != REFINEMENT_STAGE_COUNT || refinement_plan(&t, 2000., plan, n))
      return fail(d, "Invalid refinement plan");
    for (size_t i = 0; i < n; ++i) {
      unsigned char a[SHA256_DIGEST_BYTES], b[SHA256_DIGEST_BYTES];
      if (task_hash(&plan[i].task, a) || task_hash(&items[i].task, b) ||
	  memcmp(a, b, SHA256_DIGEST_BYTES))
	return fail(d, "Refinement task differs from "
		       "fixed ladder");
    }
  }
  return 0;
}

static int find_run_extended(checkpoint_t *d, const char *name,
			     const checkpoint_build_t *b, size_t bs,
			     const char *profile, const char *resolution,
			     const schedule_item_t *items, size_t n, size_t is,
			     int create, const calibration_lineage_t *lineage,
			     const refinement_link_t *refinement, int64_t *run,
			     char *design, size_t ds)
{
  if (valid(d)) {
    d->run = 0;
    d->production = 0;
    memset(&d->lineage, 0, sizeof d->lineage);
    memset(&d->refinement, 0, sizeof d->refinement);
  }
  int production = resolution && !strcmp(resolution, "production");
  if (!valid(d) || !run || !design || ds != SHA256_HEX_BUFFER || !name ||
      !*name || strlen(name) > STORE_TEXT_MAX || !profile || !resolution ||
      (!production && strcmp(resolution, "smoke")) ||
      (production && strcmp(profile, "production")) || (!production && n > 4) ||
      (strcmp(profile, "smoke") && strcmp(profile, "production")) || !b ||
      bs != sizeof *b || !hash_valid(b->catalog_sha256) ||
      !hash_valid(b->source_sha256) || !hash_valid(b->library_sha256) ||
      !hash_valid(b->worker_sha256) || design_hash(items, n, is, design))
    return fail(d, "Invalid checkpoint run design");
  if (refinement) {
    int enabled = 0;
    if (!production || lineage || refinement_enabled(d, &enabled) || !enabled ||
	refinement_design(design, refinement) ||
	refinement_validate(d, refinement, items, n))
      return fail(d, "Invalid refinement design or source");
  }
  for (size_t i = 0; !refinement && i < n; ++i)
    if (items[i].task.grid_scale != 1)
      return fail(d, "Refined grid requires refinement lineage");
  if (lineage &&
      (!production || lineage->source_run <= 0 ||
       !memchr(lineage->source_name, 0, sizeof lineage->source_name) ||
       !*lineage->source_name ||
       !memchr(lineage->source_manifest, 0, sizeof lineage->source_manifest) ||
       !memchr(lineage->bindings, 0, sizeof lineage->bindings) ||
       !hash_valid(lineage->source_manifest) || !hash_valid(lineage->bindings)))
    return fail(d, "Invalid calibration lineage");
  if (lineage && checkpoint_linked_design(design, ds, lineage))
    return fail(d, "Invalid linked design fingerprint");
  for (size_t i = 0; lineage && i < n; ++i)
    if (items[i].task.kind == TASK_BACKGROUND)
      return fail(d, "Linked runs contain downstream tasks only");
  for (size_t i = 0; i < n; ++i)
    if (items[i].task.kind == TASK_LQC &&
	items[i].task.payload.mode.profile !=
	    (production ? PROFILE_PRODUCTION : PROFILE_SMOKE))
      return fail(d, "Checkpoint resolution mismatch");
  if (production) {
    sqlite3_stmt *v = NULL;
    if (prep(d,
	     "SELECT version FROM checkpoint_schema WHERE "
	     "singleton=1",
	     &v))
      return 1;
    int bad = sqlite3_step(v) != SQLITE_ROW || !isint(v, 0, 3);
    sqlite3_finalize(v);
    if (bad || b->simd_width != 1)
      return fail(d, "Production requires schema v3 and scalar build");
  }
  d->run = 0;
  *run = 0;
  int64_t bid = 0, rid = 0;
  if (strcmp(b->source_sha256, provenance_build_source()) ||
      b->provenance_abi != PROVENANCE_ABI || b->science_abi != SCIENCE_ABI ||
      b->background_abi != BACKGROUND_ABI ||
      b->perturbation_abi != PERTURBATION_ABI ||
      b->classical_abi != CLASSICAL_ABI || b->execution_abi != EXECUTION_ABI ||
      b->scheduling_abi != SCHEDULING_ABI || b->dispatch_abi != 1 ||
      b->worker_abi != 1 || b->ipc_abi != IPC_ABI ||
      b->simd_width != vacuum_simd_width())
    return fail(d, "Checkpoint build or registered inputs changed; "
		   "use a new run name");
  sqlite3_stmt *registry = NULL;
  if (prep(d,
	   "SELECT schema_version,profile,catalog_sha256 FROM "
	   "workflow_identity WHERE singleton=1",
	   &registry))
    return 1;
  int registry_error =
      sqlite3_step(registry) != SQLITE_ROW || !isint(registry, 0, 1) ||
      !istext(registry, 1, profile) || !istext(registry, 2, b->catalog_sha256);
  if (exact_one(d, registry, registry_error))
    return fail(d, "Registered reference identity mismatch");
  /* Read-only verification never starts a write transaction. */
  if (build_id(d, b, &bid) ||
      lookup_run(d, name, profile, resolution, design, bid, &rid))
    return 1;
  if (rid) {
    refinement_link_t refstored;
    if (refinement_by_id(d, rid, &refstored) ||
	!refinement_equal(&refstored, refinement))
      return fail(d, "Refinement lineage changed");
    calibration_lineage_t stored;
    if (lineage_by_id(d, rid, &stored) || !lineage_equal(&stored, lineage))
      return fail(d, "Calibration lineage changed; use original "
		     "source and design or a new run name");
    d->run = *run = rid;
    d->production = production;
    if (lineage)
      d->lineage = *lineage;
    if (refinement)
      d->refinement = *refinement;
    return 0;
  }
  if (!create)
    return fail(d, "No checkpoint with this run name");
  if (begin(d))
    return 1;
  sqlite3_stmt *s = NULL;
  int err = 0;
  if (prep(d,
	   "INSERT OR IGNORE INTO checkpoint_builds(" BUILD_COLUMNS
	   ") VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
	   &s))
    err = 1;
  else
    err = done(d, s, build_bind(s, b));
  if (!err)
    err = build_id(d, b, &bid) || !bid;
  if (!err) {
    if (prep(d,
	     "INSERT INTO "
	     "checkpoint_runs(name,build_id,registry_profile,"
	     "resolution,design_sha256) VALUES(?,?,?,?,?)",
	     &s))
      err = 1;
    else
      err =
	  done(d, s,
	       text(s, 1, name) || integer(s, 2, bid) || text(s, 3, profile) ||
		   text(s, 4, resolution) || text(s, 5, design));
    rid = sqlite3_last_insert_rowid(d->sql);
  }
  for (size_t i = 0; !err && i < n; ++i) {
    const execution_task_t *t = &items[i].task;
    unsigned char hash[SHA256_DIGEST_BYTES];
    char digest[SHA256_HEX_BUFFER];
    if (task_hash(t, hash)) {
      err = 1;
      break;
    }
    hex(hash, digest);
    if (prep(d,
	     "INSERT INTO "
	     "checkpoint_tasks(run_id,kind,task_id,input_sha256,"
	     "grid_scale) VALUES(?,?,?,?,?)",
	     &s))
      err = 1;
    else
      err = done(d, s,
		 key(s, rid, t->kind, t->task_id) || text(s, 4, digest) ||
		     integer(s, 5, t->grid_scale));
    if (!err)
      err = write_fields(d, input_table(t->kind), rid, t, &t->payload);
    if (!err) {
      execution_task_t stored;
      unsigned char roundtrip[SHA256_DIGEST_BYTES];
      if (load_input(d, rid, t, &stored) || task_hash(&stored, roundtrip) ||
	  memcmp(hash, roundtrip, SHA256_DIGEST_BYTES))
	err = fail(d, "SQLite numerical input round "
		      "trip changed checkpoint data");
    }
  }
  if (!err && lineage)
    err = lineage_insert(d, rid, lineage);
  if (!err && refinement)
    err = refinement_validate(d, refinement, items, n) ||
	  refinement_insert(d, rid, refinement);
  if (finish(d, err))
    return 1;
  d->run = *run = rid;
  d->production = production;
  if (lineage)
    d->lineage = *lineage;
  if (refinement)
    d->refinement = *refinement;
  return 0;
}

int checkpoint_find_run_linked(checkpoint_t *d, const char *name,
			       const checkpoint_build_t *b, size_t bs,
			       const char *profile, const char *resolution,
			       const schedule_item_t *items, size_t n,
			       size_t is, int create,
			       const calibration_lineage_t *lineage,
			       int64_t *run, char *design, size_t ds)
{
  return find_run_extended(d, name, b, bs, profile, resolution, items, n, is,
			   create, lineage, NULL, run, design, ds);
}

int checkpoint_find_run_refined(checkpoint_t *d, const char *name,
				const checkpoint_build_t *b, size_t bs,
				const schedule_item_t *items, size_t n,
				size_t is, int create,
				const refinement_link_t *link, int64_t *run,
				char *design, size_t ds)
{
  if (!link)
    return fail(d, "Missing refinement lineage");
  return find_run_extended(d, name, b, bs, "production", "production", items, n,
			   is, create, NULL, link, run, design, ds);
}

int checkpoint_find_run_resolution(checkpoint_t *d, const char *name,
				   const checkpoint_build_t *b, size_t bs,
				   const char *profile, const char *resolution,
				   const schedule_item_t *items, size_t n,
				   size_t is, int create, int64_t *run,
				   char *design, size_t ds)
{
  return checkpoint_find_run_linked(d, name, b, bs, profile, resolution, items,
				    n, is, create, NULL, run, design, ds);
}

int checkpoint_find_run(checkpoint_t *d, const char *name,
			const checkpoint_build_t *b, size_t bs,
			const char *profile, const schedule_item_t *items,
			size_t n, size_t is, int create, int64_t *run,
			char *design, size_t ds)
{
  return checkpoint_find_run_resolution(d, name, b, bs, profile, "smoke", items,
					n, is, create, run, design, ds);
}

static int check_task(checkpoint_t *d, int64_t run, const execution_task_t *t,
		      int *pending)
{
  unsigned char hash[SHA256_DIGEST_BYTES], stored[SHA256_DIGEST_BYTES];
  char input[SHA256_HEX_BUFFER], result[SHA256_HEX_BUFFER];
  execution_task_t snapshot;
  if (task_hash(t, hash) || load_input(d, run, t, &snapshot) ||
      task_hash(&snapshot, stored) || memcmp(hash, stored, SHA256_DIGEST_BYTES))
    return fail(d, "Checkpoint input mismatch");
  hex(hash, input);
  sqlite3_stmt *s = NULL;
  if (prep(d,
	   "SELECT "
	   "input_sha256,grid_scale,result_sha256,completed_session_id,"
	   "completed_utc,elapsed,cpu_seconds,worker_pid,cache_state FROM "
	   "checkpoint_tasks WHERE run_id=? AND kind=? AND task_id=?",
	   &s))
    return 1;
  if (key(s, run, t->kind, t->task_id) || sqlite3_step(s) != SQLITE_ROW ||
      !istext(s, 0, input) || !isint(s, 1, t->grid_scale)) {
    sqlite3_finalize(s);
    return fail(d, "Checkpoint input mismatch");
  }
  *pending = sqlite3_column_type(s, 2) == SQLITE_NULL;
  if (*pending) {
    for (int i = 3; i < 9; ++i)
      if (sqlite3_column_type(s, i) != SQLITE_NULL) {
	sqlite3_finalize(s);
	return fail(d, "Invalid pending checkpoint metadata");
      }
  } else {
    if (sqlite3_column_type(s, 3) != SQLITE_INTEGER ||
	sqlite3_column_int64(s, 3) <= 0 ||
	sqlite3_column_type(s, 4) != SQLITE_TEXT ||
	sqlite3_column_bytes(s, 4) == 0 ||
	sqlite3_column_type(s, 7) != SQLITE_INTEGER ||
	sqlite3_column_int64(s, 7) <= 0 ||
	sqlite3_column_type(s, 8) != SQLITE_INTEGER ||
	sqlite3_column_int64(s, 8) < 0 || sqlite3_column_int64(s, 8) > 3) {
      sqlite3_finalize(s);
      return fail(d, "Invalid completed checkpoint metadata");
    }
    for (int i = 5; i <= 6; ++i) {
      int type = sqlite3_column_type(s, i);
      double v = sqlite3_column_double(s, i);
      if ((type != SQLITE_FLOAT && type != SQLITE_INTEGER) || !isfinite(v) ||
	  v < 0.) {
	sqlite3_finalize(s);
	return fail(d, "Invalid checkpoint timing");
      }
    }
    if (sqlite3_column_type(s, 2) != SQLITE_TEXT ||
	sqlite3_column_bytes(s, 2) != SHA256_HEX_LENGTH) {
      sqlite3_finalize(s);
      return fail(d, "Invalid stored result digest");
    }
    memcpy(result, sqlite3_column_text(s, 2), SHA256_HEX_LENGTH);
    result[SHA256_HEX_LENGTH] = 0;
  }
  if (exact_one(d, s, 0))
    return 1;
  execution_result_t r;
  char actual[SHA256_HEX_BUFFER];
  if (load_result(d, run, t, &r))
    return 1;
  if (*pending)
    return r.row_count ? fail(d, "Pending checkpoint has scientific rows") : 0;
  return !r.row_count || result_hash(t, &r, actual) ||
		 production_quality(d, t, &r) || strcmp(result, actual)
	     ? fail(d, "Checkpoint result mismatch")
	     : 0;
}

int checkpoint_refinement_source(checkpoint_t *d, int64_t source_run, int kind,
				 uint64_t id, const char *expected_result,
				 refinement_link_t *link,
				 execution_task_t *task,
				 execution_result_t *result)
{
  if (!valid(d) || source_run <= 0 || (kind != 2 && kind != 3) || !id ||
      id > INT64_MAX || !hash_valid(expected_result) || !link || !task ||
      !result)
    return fail(d, "Invalid refinement source");
  refinement_link_t parent;
  if (refinement_by_id(d, source_run, &parent) || parent.source_run)
    return fail(d, "Nested refinement sources are not supported");
  sqlite3_stmt *s = NULL;
  if (prep(d,
	   "SELECT "
	   "r.design_sha256,b.source_sha256,b.library_sha256,b.worker_"
	   "sha256,t.input_sha256,t.result_sha256 FROM checkpoint_runs r "
	   "JOIN checkpoint_builds b USING(build_id) JOIN "
	   "checkpoint_tasks t USING(run_id) WHERE r.run_id=? AND "
	   "t.kind=? AND t.task_id=? AND r.registry_profile='production' "
	   "AND r.resolution='production' AND t.grid_scale=1 AND "
	   "b.catalog_sha256=(SELECT catalog_sha256 FROM "
	   "workflow_identity WHERE singleton=1 AND schema_version=1 AND "
	   "profile='production') AND b.provenance_abi=1 AND "
	   "b.science_abi=" STRINGIFY(
	       SCIENCE_ABI) " AND "
			    "b.background_abi=1 AND "
			    "b.perturbation_abi=1 AND b.classical_abi=1 "
			    "AND "
			    "b.execution_abi=1 AND b.ipc_abi=2 AND "
			    "b.simd_width=1",
	   &s))
    return 1;
  static const unsigned char prefix[] = "LQC refinement source v1";
  unsigned char
      bytes[sizeof prefix + 3 * sizeof(uint64_t) + 6 * SHA256_HEX_LENGTH],
      h[SHA256_DIGEST_BYTES];
  memcpy(bytes, prefix, sizeof prefix);
  unsigned char *p = bytes + sizeof prefix;
  ref_put64(p, (uint64_t)source_run);
  ref_put64(p + sizeof(uint64_t), (uint64_t)kind);
  ref_put64(p + 2 * sizeof(uint64_t), id);
  p += 3 * sizeof(uint64_t);
  int bad = key(s, source_run, kind, id) || sqlite3_step(s) != SQLITE_ROW;
  for (int i = 0; !bad && i < 6; ++i) {
    const char *v = (const char *)sqlite3_column_text(s, i);
    if (sqlite3_column_type(s, i) != SQLITE_TEXT ||
	sqlite3_column_bytes(s, i) != SHA256_HEX_LENGTH || !hash_valid(v) ||
	(i == 5 && strcmp(v, expected_result)))
      bad = 1;
    else {
      memcpy(p, v, SHA256_HEX_LENGTH);
      p += SHA256_HEX_LENGTH;
    }
  }
  if (exact_one(d, s, bad))
    return fail(d, "Refinement source missing or changed");
  execution_task_t k = {0};
  k.kind = kind;
  k.task_id = id;
  k.grid_scale = 1;
  int pending = 0, old = d->production;
  d->production = 1;
  bad = load_input(d, source_run, &k, task) ||
	check_task(d, source_run, task, &pending) || pending ||
	load_result(d, source_run, task, result);
  d->production = old;
  if (bad)
    return fail(d, "Invalid refinement source result");
  memset(link, 0, sizeof *link);
  link->source_run = source_run;
  link->source_kind = kind;
  link->source_task = id;
  memcpy(link->source_result, expected_result, SHA256_HEX_BUFFER);
  sha256(bytes, sizeof bytes, h);
  hex(h, link->source_manifest);
  return 0;
}

int checkpoint_pending(checkpoint_t *d, int64_t run,
		       const schedule_item_t *items, size_t n, size_t is,
		       unsigned char *pending, size_t ps)
{
  char digest[SHA256_HEX_BUFFER];
  if (!valid(d) || run <= 0 || d->run != run || !pending || ps != n ||
      (!d->production && n > 4) || design_hash(items, n, is, digest))
    return fail(d, "Invalid checkpoint membership");
  if (exec(d, "BEGIN"))
    return 1;
  refinement_link_t refstored;
  const refinement_link_t *refaccepted =
      d->refinement.source_run ? &d->refinement : NULL;
  if (refinement_by_id(d, run, &refstored) ||
      !refinement_equal(&refstored, refaccepted) ||
      (refaccepted && (refinement_validate(d, refaccepted, items, n) ||
		       refinement_design(digest, refaccepted))))
    return finish(d, fail(d, "Checkpoint refinement lineage changed"));
  calibration_lineage_t stored;
  const calibration_lineage_t *accepted =
      d->lineage.source_run ? &d->lineage : NULL;
  if (lineage_by_id(d, run, &stored) || !lineage_equal(&stored, accepted) ||
      (accepted && checkpoint_linked_design(digest, sizeof digest, accepted)))
    return finish(d, fail(d, "Checkpoint calibration lineage changed"));
  sqlite3_stmt *s = NULL;
  if (prep(d,
	   "SELECT design_sha256,(SELECT COUNT(*) FROM checkpoint_tasks "
	   "WHERE run_id=?) FROM checkpoint_runs WHERE run_id=?",
	   &s))
    return finish(d, 1);
  int err = integer(s, 1, run) || integer(s, 2, run) ||
	    sqlite3_step(s) != SQLITE_ROW || !istext(s, 0, digest) ||
	    !isint(s, 1, (int64_t)n);
  if (exact_one(d, s, err)) {
    fail(d, "Checkpoint task membership changed");
    return finish(d, 1);
  }
  unsigned char *mask = malloc(n);
  if (!mask)
    return finish(d, fail(d, "Pending mask allocation failed"));
  for (size_t i = 0; i < n; ++i) {
    int p;
    if (check_task(d, run, &items[i].task, &p)) {
      free(mask);
      return finish(d, 1);
    }
    mask[i] = (unsigned char)p;
  }
  if (finish(d, 0)) {
    free(mask);
    return 1;
  }
  memcpy(pending, mask, n);
  free(mask);
  return 0;
}

int checkpoint_refinement_results(checkpoint_t *d, int64_t run,
				  const schedule_item_t *items, size_t n,
				  execution_result_t *results,
				  unsigned char *pending)
{
  if (!valid(d) || !d->refinement.source_run || !results || !pending ||
      n != REFINEMENT_STAGE_COUNT)
    return fail(d, "Invalid refinement result request");
  if (checkpoint_pending(d, run, items, n, sizeof *items, pending, n))
    return 1;
  if (exec(d, "BEGIN"))
    return 1;
  int err = 0;
  refinement_link_t stored;
  if (refinement_by_id(d, run, &stored) ||
      !refinement_equal(&stored, &d->refinement) ||
      refinement_validate(d, &d->refinement, items, n))
    err = fail(d, "Refinement source changed while reading results");
  memset(results, 0, n * sizeof *results);
  for (size_t i = 0; !err && i < n; ++i) {
    int p = 0;
    err = check_task(d, run, &items[i].task, &p) || p != pending[i] ||
	  (!p && load_result(d, run, &items[i].task, results + i));
  }
  return finish(d, err);
}

static int reconcile(checkpoint_t *d, int64_t run)
{
  sqlite3_stmt *s = NULL;
  if (prep(d,
	   "UPDATE checkpoint_sessions SET "
	   "state='interrupted',ended_utc=CURRENT_TIMESTAMP WHERE "
	   "run_id=? AND state='running'",
	   &s))
    return 1;
  return done(d, s, integer(s, 1, run));
}

int checkpoint_reconcile(checkpoint_t *d, int64_t run)
{
  if (!valid(d) || run <= 0 || d->run != run)
    return fail(d, "Invalid run owner");
  /* Avoid a write transaction when no abandoned session exists. */
  sqlite3_stmt *s = NULL;
  if (prep(d,
	   "SELECT 1 FROM checkpoint_sessions WHERE run_id=? AND "
	   "state='running' LIMIT 1",
	   &s))
    return 1;
  int rc = integer(s, 1, run) ? SQLITE_ERROR : sqlite3_step(s);
  sqlite3_finalize(s);
  if (rc == SQLITE_DONE)
    return 0;
  if (rc != SQLITE_ROW || begin(d))
    return 1;
  return finish(d, reconcile(d, run));
}

int checkpoint_start(checkpoint_t *d, int64_t run, const resource_policy_t *p,
		     size_t ps, int64_t *session)
{
  if (!valid(d) || run <= 0 || d->run != run || !p || ps != sizeof *p ||
      !session || p->workers < 1 || p->timeout < 1 || !p->priority ||
      !p->enforcement)
    return fail(d, "Invalid checkpoint session policy");
  if (d->production && (p->workers > policy_constants.resource.workers
#ifdef _WIN32
			|| strcmp(p->priority, "below-normal") ||
			strcmp(p->enforcement, "Windows Job Object")
#endif
			    ))
    return fail(d, "Production resource policy exceeds controlled limits");
  *session = 0;
  if (begin(d))
    return 1;
  int err = reconcile(d, run);
  sqlite3_stmt *s = NULL;
  int64_t sid = 0;
  if (!err) {
    if (prep(d,
	     "INSERT INTO "
	     "checkpoint_sessions(run_id,state,workers,"
	     "task_watchdog_seconds,priority,enforcement)"
	     " VALUES(?,'running',?,?,?,?)",
	     &s))
      err = 1;
    else
      err = done(d, s,
		 integer(s, 1, run) || integer(s, 2, p->workers) ||
		     integer(s, 3, p->timeout) || text(s, 4, p->priority) ||
		     text(s, 5, p->enforcement));
    sid = sqlite3_last_insert_rowid(d->sql);
  }
  if (finish(d, err))
    return 1;
  *session = sid;
  return 0;
}

int checkpoint_end(checkpoint_t *d, int64_t session, int success)
{
  if (!valid(d) || d->run <= 0 || session <= 0 ||
      (success != 0 && success != 1))
    return fail(d, "Invalid checkpoint session");
  if (begin(d))
    return 1;
  sqlite3_stmt *s = NULL;
  int err = prep(d,
		 "UPDATE checkpoint_sessions SET "
		 "state=?,ended_utc=CURRENT_TIMESTAMP WHERE session_id=? "
		 "AND run_id=? AND state='running'",
		 &s);
  if (!err)
    err = done(d, s,
	       text(s, 1, success ? "finished" : "failed") ||
		   integer(s, 2, session) || integer(s, 3, d->run));
  if (!err && sqlite3_changes(d->sql) != 1)
    err = fail(d, "Unexpected checkpoint session state");
  return finish(d, err);
}

int checkpoint_commit(checkpoint_t *d, int64_t run, int64_t session,
		      const execution_task_t *t, size_t ts,
		      const execution_result_t *r, size_t rs,
		      const worker_meta_t *meta, size_t ms, char *digest,
		      size_t ds)
{
  char expected[SHA256_HEX_BUFFER], actual[SHA256_HEX_BUFFER];
  unsigned char hash[SHA256_DIGEST_BYTES];
  if (!valid(d) || d->run != run || run <= 0 || session <= 0 || !t ||
      ts != sizeof *t || !r || rs != sizeof *r || !meta || ms != sizeof *meta ||
      !digest || ds != SHA256_HEX_BUFFER || task_hash(t, hash) ||
      result_hash(t, r, expected) || production_quality(d, t, r) ||
      !isfinite(r->elapsed) || r->elapsed < 0. || !isfinite(r->cpu_seconds) ||
      r->cpu_seconds < 0. || !meta->pid || meta->pid > INT64_MAX ||
      r->cache_state < 0 || r->cache_state > 3)
    return fail(d, "Invalid scientific result or execution metadata");
  digest[0] = 0;
  if (begin(d))
    return 1;
  int pending = 0, err = check_task(d, run, t, &pending);
  sqlite3_stmt *s = NULL;
  if (!err && d->refinement.source_run) {
    refinement_link_t stored;
    if (refinement_by_id(d, run, &stored) ||
	!refinement_equal(&stored, &d->refinement) ||
	refinement_validate(d, &d->refinement, NULL, 0))
      err = fail(d, "Refinement source changed before commit");
  }
  if (!err && !pending)
    err = fail(d, "Already completed checkpoint task");
  if (!err) {
    if (prep(d,
	     "SELECT state FROM checkpoint_sessions WHERE run_id=? "
	     "AND session_id=?",
	     &s))
      err = 1;
    else {
      err = integer(s, 1, run) || integer(s, 2, session) ||
	    sqlite3_step(s) != SQLITE_ROW || !istext(s, 0, "running");
      if (exact_one(d, s, err))
	err = fail(d, "Checkpoint session is not running");
    }
  }
  if (!err && d->production) {
    if (prep(d,
	     "SELECT COUNT(t.task_id),s.workers "
	     "FROM checkpoint_sessions s LEFT JOIN "
	     "checkpoint_tasks t "
	     "ON t.run_id=s.run_id AND "
	     "t.completed_session_id=s.session_id "
	     "WHERE s.run_id=? AND s.session_id=? GROUP BY "
	     "s.workers",
	     &s))
      err = 1;
    else {
      err = integer(s, 1, run) || integer(s, 2, session) ||
	    sqlite3_step(s) != SQLITE_ROW ||
	    sqlite3_column_int64(s, 0) >= sqlite3_column_int64(s, 1);
      err = exact_one(d, s, err);
      if (err)
	err = fail(d, "Production worker batch limit "
		      "exhausted");
    }
  }
  if (!err)
    err = write_result(d, run, t, r);
  if (!err) {
    execution_result_t recovered;
    if (load_result(d, run, t, &recovered) ||
	result_hash(t, &recovered, actual) || strcmp(expected, actual))
      err = fail(d, "SQLite numerical round trip changed "
		    "checkpoint data");
  }
  if (!err) {
    if (prep(d,
	     "UPDATE checkpoint_tasks SET "
	     "completed_session_id=?,result_sha256=?,completed_utc="
	     "CURRENT_TIMESTAMP,elapsed=?,cpu_seconds=?,worker_pid="
	     "?,cache_state=? WHERE run_id=? AND kind=? AND "
	     "task_id=? AND result_sha256 IS NULL",
	     &s))
      err = 1;
    else
      err = done(d, s,
		 integer(s, 1, session) || text(s, 2, expected) ||
		     real(s, 3, r->elapsed) || real(s, 4, r->cpu_seconds) ||
		     integer(s, 5, (int64_t)meta->pid) ||
		     integer(s, 6, r->cache_state) || integer(s, 7, run) ||
		     integer(s, 8, t->kind) ||
		     integer(s, 9, (int64_t)t->task_id));
    if (!err && sqlite3_changes(d->sql) != 1)
      err = fail(d, "Checkpoint completion state changed");
  }
  if (!err && (check_task(d, run, t, &pending) || pending))
    err = fail(d, "Checkpoint post-write validation failed");
  if (finish(d, err))
    return 1;
  memcpy(digest, expected, SHA256_HEX_BUFFER);
  return 0;
}

void spectrum_archive_release(spectrum_archive_t *a)
{
  if (a) {
    free(a->samples);
    memset(a, 0, sizeof *a);
  }
}

static int archive_order(const void *a, const void *b)
{
  const registry_entry_t *x = a, *y = b;
  if (x->item.task.kind != y->item.task.kind)
    return x->item.task.kind < y->item.task.kind ? -1 : 1;
  return x->item.task.task_id == y->item.task.task_id  ? 0
	 : x->item.task.task_id < y->item.task.task_id ? -1
						       : 1;
}

int spectrum_archive_linked(checkpoint_t *d, const char *name,
			    const char *reference,
			    const registry_design_t *registry,
			    const calibration_lineage_t *lineage,
			    spectrum_archive_t *out)
{
  spectrum_archive_t a = {0};
  sqlite3_stmt *s = NULL;
  registry_entry_t *entries = NULL;
  schedule_item_t *items = NULL;
  int err = 1, rc = SQLITE_DONE;
  size_t n = 0;
  if (!out)
    return 1;
  memset(out, 0, sizeof *out);
  if (!valid(d) || !d->readonly || d->run || !name || !*name ||
      !hash_valid(reference) || !registry ||
      registry_profile(registry) != PROFILE_PRODUCTION)
    return fail(d, "Invalid spectrum archive request");
  size_t nr = registry_count(registry);
  if (!nr || nr > MAX_CHECKPOINT_TASKS)
    return fail(d, "Invalid spectrum registry size");
  entries = calloc(nr, sizeof *entries);
  if (!entries)
    return fail(d, "Spectrum allocation failure");
  for (size_t i = 0; i < nr; ++i)
    if (registry_get(registry, i, &entries[i], sizeof entries[i]))
      goto end;
  qsort(entries, nr, sizeof *entries, archive_order);
  if (exec(d, "BEGIN"))
    goto end;
  if (checkpoint_schema(d) ||
      prep(d,
	   "SELECT "
	   "r.run_id,r.build_id,r.design_sha256,b.source_sha256,b."
	   "library_sha256,b.worker_sha256,"
	   "(SELECT COUNT(*) FROM checkpoint_tasks t WHERE "
	   "t.run_id=r.run_id) "
	   "FROM checkpoint_runs r JOIN checkpoint_builds b "
	   "USING(build_id) "
	   "WHERE r.name=? AND r.registry_profile='production' AND "
	   "r.resolution='production' "
	   "AND b.catalog_sha256=? AND b.provenance_abi=1 AND "
	   "b.science_abi=" STRINGIFY(
	       SCIENCE_ABI) " AND "
			    "b.background_abi=1 "
			    "AND b.perturbation_abi=1 AND "
			    "b.classical_abi=1 AND "
			    "b.execution_abi=1 AND b.ipc_abi=2 AND "
			    "b.simd_width=1",
	   &s))
    goto end;
  if (text(s, 1, name) || text(s, 2, reference) ||
      sqlite3_step(s) != SQLITE_ROW) {
    fail(d, "No compatible production run");
    goto end;
  }
  a.run_id = sqlite3_column_int64(s, 0);
  a.build_id = sqlite3_column_int64(s, 1);
  char *hashes[] = {a.design, a.source, a.parent, a.worker};
  for (int i = 0; i < 4; ++i) {
    const char *v = (const char *)sqlite3_column_text(s, i + 2);
    if (sqlite3_column_type(s, i + 2) != SQLITE_TEXT ||
	sqlite3_column_bytes(s, i + 2) != SHA256_HEX_LENGTH || !hash_valid(v)) {
      fail(d, "Invalid archive provenance");
      goto end;
    }
    memcpy(hashes[i], v, SHA256_HEX_BUFFER);
  }
  int64_t total = sqlite3_column_int64(s, 6);
  if (total <= 0 || total > (int64_t)nr || a.run_id <= 0 || a.build_id <= 0 ||
      sqlite3_step(s) != SQLITE_DONE) {
    fail(d, "Invalid archive membership");
    goto end;
  }
  sqlite3_finalize(s);
  s = NULL;
  a.count = (size_t)total;
  refinement_link_t refinement;
  if (refinement_by_id(d, a.run_id, &refinement) || refinement.source_run) {
    fail(d, "Refinement study is not a primordial archive");
    goto end;
  }
  calibration_lineage_t stored;
  if (lineage_by_id(d, a.run_id, &stored) || !lineage_equal(&stored, lineage)) {
    fail(d, "Archive requires matching verified calibration lineage");
    goto end;
  }
  a.samples = calloc(a.count, sizeof *a.samples);
  items = calloc(a.count, sizeof *items);
  if (!a.samples || !items) {
    fail(d, "Spectrum allocation failure");
    goto end;
  }
  if (prep(d,
	   "SELECT kind,task_id,grid_scale FROM checkpoint_tasks WHERE "
	   "run_id=? ORDER BY kind,task_id",
	   &s) ||
      integer(s, 1, a.run_id))
    goto end;
  d->production = 1;
  while ((rc = sqlite3_step(s)) == SQLITE_ROW) {
    int kind = sqlite3_column_int(s, 0);
    int64_t idv = sqlite3_column_int64(s, 1);
    if (n >= a.count || kind < 1 || kind > 3 || idv <= 0 || !isint(s, 2, 1) ||
	!isint(s, 0, kind) || !isint(s, 1, idv)) {
      fail(d, "Invalid archive task key");
      goto end;
    }
    registry_entry_t key_entry = {0};
    key_entry.item.task.kind = kind;
    key_entry.item.task.task_id = (uint64_t)idv;
    registry_entry_t *e =
	bsearch(&key_entry, entries, nr, sizeof *entries, archive_order);
    if (!e) {
      fail(d, "Archive task missing from current registry");
      goto end;
    }
    spectrum_sample_t *sample = &a.samples[n];
    sample->entry = *e;
    items[n] = e->item;
    if (check_task(d, a.run_id, &e->item.task, &sample->pending))
      goto end;
    if (!sample->pending) {
      if (load_result(d, a.run_id, &e->item.task, &sample->result) ||
	  result_hash(&e->item.task, &sample->result, sample->result_sha256))
	goto end;
      ++a.completed;
    }
    ++n;
  }
  char calculated[SHA256_HEX_BUFFER];
  if (rc != SQLITE_DONE || n != a.count ||
      design_hash(items, n, sizeof *items, calculated) ||
      (lineage &&
       checkpoint_linked_design(calculated, sizeof calculated, lineage)) ||
      strcmp(calculated, a.design)) {
    fail(d, "Archive design fingerprint mismatch");
    goto end;
  }
  sqlite3_finalize(s);
  s = NULL;
  if (finish(d, 0))
    goto end;
  *out = a;
  memset(&a, 0, sizeof a);
  err = 0;
end:
  sqlite3_finalize(s);
  if (!sqlite3_get_autocommit(d->sql))
    finish(d, 1);
  d->production = 0;
  free(entries);
  free(items);
  spectrum_archive_release(&a);
  return err;
}

int spectrum_archive_create(checkpoint_t *d, const char *name,
			    const char *reference,
			    const registry_design_t *registry,
			    spectrum_archive_t *out)
{
  return spectrum_archive_linked(d, name, reference, registry, NULL, out);
}

/* Historical child selection never grants resume permission. */
int spectrum_select_refinement(checkpoint_t *d, const char *name,
			       const char *reference, spectrum_archive_t *a)
{
  if (!valid(d) || !d->readonly || !name || !*name ||
      strlen(name) >= STORE_TEXT_BUFFER || !hash_valid(reference) || !a ||
      !a->samples || a->run_id <= 0)
    return fail(d, "Invalid refinement selection request");
  if (exec(d, "BEGIN"))
    return 1;
  sqlite3_stmt *s = NULL;
  int bad = 1, old = d->production;
  int64_t rid = 0;
  char design[SHA256_HEX_BUFFER], writer[SHA256_HEX_BUFFER],
      worker[SHA256_HEX_BUFFER], source[SHA256_HEX_BUFFER],
      computed[SHA256_HEX_BUFFER];
  refinement_link_t link, actual;
  execution_task_t nominal;
  execution_result_t base, rows[4];
  schedule_item_t items[4];
  spectrum_sample_t *sample = NULL;
  spectrum_selection_t selected = {0};
  const char *q =
      "SELECT "
      "r.run_id,r.design_sha256,b.library_sha256,b.worker_sha256,b."
      "source_sha256,(SELECT COUNT(*) FROM checkpoint_tasks t WHERE "
      "t.run_id=r.run_id) FROM checkpoint_runs r JOIN checkpoint_builds "
      "b USING(build_id) WHERE r.name=? AND "
      "r.registry_profile='production' AND r.resolution='production' AND "
      "b.catalog_sha256=? AND b.provenance_abi=1 AND "
      "b.science_abi=" STRINGIFY(
	  SCIENCE_ABI) " AND "
		       "b.background_abi=1 AND b.perturbation_abi=1 AND "
		       "b.classical_abi=1 "
		       "AND b.execution_abi=1 AND b.ipc_abi=2 AND "
		       "b.simd_width=1";
  if (checkpoint_schema(d) || prep(d, q, &s) || text(s, 1, name) ||
      text(s, 2, reference) || sqlite3_step(s) != SQLITE_ROW)
    goto end;
  rid = sqlite3_column_int64(s, 0);
  char *fields[] = {design, writer, worker, source};
  for (int i = 0; i < 4; ++i) {
    const char *v = (const char *)sqlite3_column_text(s, i + 1);
    if (sqlite3_column_type(s, i + 1) != SQLITE_TEXT ||
	sqlite3_column_bytes(s, i + 1) != SHA256_HEX_LENGTH || !hash_valid(v))
      goto end;
    memcpy(fields[i], v, SHA256_HEX_BUFFER);
  }
  if (rid <= 0 || !isint(s, 5, 4) || sqlite3_step(s) != SQLITE_DONE)
    goto end;
  sqlite3_finalize(s);
  s = NULL;
  int enabled = 0;
  calibration_lineage_t cal;
  if (refinement_enabled(d, &enabled) || !enabled ||
      refinement_by_id(d, rid, &link) || !link.source_run ||
      link.source_run != a->run_id || lineage_by_id(d, rid, &cal) ||
      cal.source_run)
    goto end;
  for (size_t i = 0; i < a->count; ++i) {
    spectrum_sample_t *v = a->samples + i;
    if (v->entry.item.task.kind == link.source_kind &&
	v->entry.item.task.task_id == link.source_task) {
      sample = v;
      break;
    }
  }
  if (!sample || sample->pending || sample->selection.child_run ||
      strcmp(sample->result_sha256, link.source_result))
    goto end;
  if (checkpoint_refinement_source(d, a->run_id, link.source_kind,
				   link.source_task, sample->result_sha256,
				   &actual, &nominal, &base) ||
      !refinement_equal(&link, &actual) ||
      refinement_plan(&nominal, sample->entry.conformal_duration, items, 4) ||
      design_hash(items, 4, sizeof *items, computed) ||
      refinement_design(computed, &link) || strcmp(computed, design))
    goto end;
  unsigned char nominal_hash[SHA256_DIGEST_BYTES],
      archive_hash[SHA256_DIGEST_BYTES];
  if (task_hash(&nominal, nominal_hash) ||
      task_hash(&sample->entry.item.task, archive_hash) ||
      memcmp(nominal_hash, archive_hash, SHA256_DIGEST_BYTES))
    goto end;
  const char domain[] = "LQC selected refinement v1";
  unsigned char bytes[sizeof domain + sizeof(uint64_t) + 9 * SHA256_HEX_LENGTH],
      h[SHA256_DIGEST_BYTES];
  unsigned char *p = bytes;
  memcpy(p, domain, sizeof domain);
  p += sizeof domain;
  ref_put64(p, (uint64_t)rid);
  p += sizeof(uint64_t);
  const char *meta[] = {design, writer, worker, source, link.source_manifest};
  for (int i = 0; i < 5; ++i) {
    memcpy(p, meta[i], SHA256_HEX_LENGTH);
    p += SHA256_HEX_LENGTH;
  }
  d->production = 1;
  for (size_t i = 0; i < 4; ++i) {
    int pending = 0;
    char digest[SHA256_HEX_BUFFER];
    refinement_metrics_t m;
    if (check_task(d, rid, &items[i].task, &pending) || pending ||
	load_result(d, rid, &items[i].task, rows + i) ||
	result_hash(&items[i].task, rows + i, digest))
      goto end;
    if (refinement_compare(&nominal, &base, &items[i].task, rows + i, &m) ||
	!m.passed)
      goto end;
    if (i && (refinement_compare(&items[i - 1].task, rows + i - 1,
				 &items[i].task, rows + i, &m) ||
	      !m.passed))
      goto end;
    memcpy(p, digest, SHA256_HEX_LENGTH);
    p += SHA256_HEX_LENGTH;
  }
  if (nominal.kind == TASK_LQC) {
    double change;
    if (refinement_quadrature(&items[3].task, rows + 3, &change) ||
	change > policy_constants.refinement.power)
      goto end;
  }
  selected.child_run = rid;
  memcpy(selected.name, name, strlen(name) + 1);
  selected.finest = rows[3];
  sha256(bytes, sizeof bytes, h);
  hex(h, selected.manifest);
  bad = 0;
end:
  sqlite3_finalize(s);
  d->production = old;
  if (finish(d, bad))
    return fail(d, "Refinement selection refused: missing, incomplete, "
		   "duplicate, incompatible or unconverged child");
  sample->selection = selected;
  return 0;
}
