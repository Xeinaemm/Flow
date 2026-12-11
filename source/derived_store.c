/* Optional parent-owned derived spectra. Explicit typed SQL columns and
 * canonical field encodings; no structure blobs, no worker access. */
#include <checkpoint_sha.h>
#include <equations.h>
#include <constants.h>
#include <derived_schema.h>
#include <derived_store.h>
#include <provenance.h>
#ifdef _WIN32
#include <winsqlite/winsqlite3.h>
#else
#include <sqlite3.h>
#endif
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define I(T, f) {offsetof(T, f), sizeof(((T *)0)->f), SQLITE_INTEGER}
#define D(T, f) {offsetof(T, f), sizeof(((T *)0)->f), SQLITE_FLOAT}
#define S(T, f) {offsetof(T, f), sizeof(((T *)0)->f), SQLITE_TEXT}
#include <derived_fields.h>
#undef I
#undef D
#undef S
#define COUNT(x) (sizeof(x) / sizeof((x)[0]))

static void u64(unsigned char *p, uint64_t v)
{
  for (int i = 0; i < 8; ++i)
    p[i] = (unsigned char)(v >> (8 * i));
}

static void fp(unsigned char *p, double v)
{
  uint64_t b;
  if (v == 0.)
    v = 0.;
  memcpy(&b, &v, 8);
  u64(p, b);
}

static void digest(const unsigned char *p, size_t n,
		   char out[SHA256_HEX_BUFFER])
{
  unsigned char h[SHA256_DIGEST_BYTES];
  static const char d[] = "0123456789abcdef";
  sha256(p, n, h);
  for (int i = 0; i < SHA256_DIGEST_BYTES; ++i) {
    out[2 * i] = d[h[i] >> 4];
    out[2 * i + 1] = d[h[i] & 15];
  }
  out[SHA256_HEX_LENGTH] = 0;
}

static int hash_ok(const char *p)
{
  if (!p || strlen(p) != SHA256_HEX_LENGTH)
    return 0;
  for (int i = 0; i < SHA256_HEX_LENGTH; ++i)
    if (!strchr("0123456789abcdef", p[i]))
      return 0;
  return 1;
}

static int str_copy(char *out, size_t cap, const char *s)
{
  if (!s || !s[0] || strlen(s) >= cap)
    return 1;
  memcpy(out, s, strlen(s) + 1);
  return 0;
}

static int positive(double v) { return isfinite(v) && v > 0.; }

static int nonnegative(double v) { return isfinite(v) && v >= 0.; }

static int name_ok(const char *p)
{
  if (!p || !*p || strlen(p) > STORE_NAME_MAX)
    return 0;
  for (; *p; ++p)
    if (!((*p >= 'a' && *p <= 'z') || (*p >= 'A' && *p <= 'Z') ||
	  (*p >= '0' && *p <= '9') || *p == '-' || *p == '_' || *p == '.'))
      return 0;
  return 1;
}

static int err(char *e, size_t cap, const char *msg)
{
  if (e && cap)
    snprintf(e, cap, "%s", msg);
  return 1;
}

static int sqlerr(sqlite3 *db, char *e, size_t cap, const char *msg)
{
  if (e && cap)
    snprintf(e, cap, "%s: %s", msg, db ? sqlite3_errmsg(db) : "no connection");
  return 1;
}

static int exec(sqlite3 *db, const char *q)
{
  return sqlite3_exec(db, q, NULL, NULL, NULL) != SQLITE_OK;
}

static int bind_text(sqlite3_stmt *s, int i, const char *v)
{
  return sqlite3_bind_text(s, i, v, -1, SQLITE_TRANSIENT) != SQLITE_OK;
}

static int bind_i(sqlite3_stmt *s, int i, int64_t v)
{
  return sqlite3_bind_int64(s, i, v) != SQLITE_OK;
}

static int bind_d(sqlite3_stmt *s, int i, double v)
{
  return !isfinite(v) || sqlite3_bind_double(s, i, v) != SQLITE_OK;
}

static int read_i(sqlite3_stmt *s, int i, int64_t *v)
{
  if (sqlite3_column_type(s, i) != SQLITE_INTEGER)
    return 1;
  *v = sqlite3_column_int64(s, i);
  return 0;
}

static int read_d(sqlite3_stmt *s, int i, double *v)
{
  int t = sqlite3_column_type(s, i);
  *v = sqlite3_column_double(s, i);
  return (t != SQLITE_INTEGER && t != SQLITE_FLOAT) || !isfinite(*v);
}

static int read_s(sqlite3_stmt *s, int i, char *v, size_t cap)
{
  if (sqlite3_column_type(s, i) != SQLITE_TEXT)
    return 1;
  const unsigned char *p = sqlite3_column_text(s, i);
  int n = sqlite3_column_bytes(s, i);
  if (!p || n < 1 || (size_t)n >= cap || memchr(p, 0, (size_t)n))
    return 1;
  memcpy(v, p, (size_t)n);
  v[n] = 0;
  return 0;
}

static int prepare(sqlite3 *db, const char *q, sqlite3_stmt **s)
{
  return sqlite3_prepare_v2(db, q, -1, s, NULL) != SQLITE_OK;
}

static int insert_step(sqlite3_stmt *s)
{
  return sqlite3_step(s) != SQLITE_DONE;
}

static int table_ok(const char *s)
{
  return s &&
	 (!strcmp(s, "derived_primordial") ||
	  !strcmp(s, "derived_primordial_rows") ||
	  !strcmp(s, "derived_angular") || !strcmp(s, "derived_angular_rows") ||
	  !strcmp(s, "derived_refinements"));
}

static int authorize(void *ctx, int action, const char *a, const char *b,
		     const char *db, const char *trigger)
{
  guard_t *g = ctx;
  if (trigger)
    return SQLITE_DENY;
  switch (action) {
  case SQLITE_INSERT:
    return db && !strcmp(db, "main") &&
		   (table_ok(a) ||
		    (g->installing && a && !strcmp(a, "sqlite_master")))
	       ? SQLITE_OK
	       : SQLITE_DENY;
  case SQLITE_UPDATE:
    return g->installing && db && !strcmp(db, "main") && a &&
		   !strcmp(a, "sqlite_master")
	       ? SQLITE_OK
	       : SQLITE_DENY;
  case SQLITE_CREATE_TABLE:
    return g->installing && table_ok(a) ? SQLITE_OK : SQLITE_DENY;
  case SQLITE_CREATE_INDEX:
    return g->installing && table_ok(b) ? SQLITE_OK : SQLITE_DENY;
  case SQLITE_SELECT:
  case SQLITE_READ:
  case SQLITE_TRANSACTION:
    return SQLITE_OK;
  case SQLITE_FUNCTION:
    return b && (!strcmp(b, "length") || !strcmp(b, "current_timestamp"))
	       ? SQLITE_OK
	       : SQLITE_DENY;
  default:
    return SQLITE_DENY;
  }
}
static int pragma_int(sqlite3 *db, const char *q, int want)
{
  sqlite3_stmt *s = NULL;
  int64_t v = 0;
  int bad = prepare(db, q, &s) || sqlite3_step(s) != SQLITE_ROW ||
	    read_i(s, 0, &v) || v != want || sqlite3_step(s) != SQLITE_DONE;
  sqlite3_finalize(s);
  return bad;
}
static int open_db(const char *path, int readonly, sqlite3 **db, guard_t *g)
{
  if (!path ||
      sqlite3_open_v2(path, db,
		      readonly ? SQLITE_OPEN_READONLY : SQLITE_OPEN_READWRITE,
		      NULL) != SQLITE_OK ||
      sqlite3_db_readonly(*db, "main") != readonly ||
      sqlite3_busy_timeout(*db, SQLITE_BUSY_TIMEOUT_MS) != SQLITE_OK ||
      exec(*db, "PRAGMA foreign_keys=ON") ||
      pragma_int(*db, "PRAGMA foreign_keys", 1))
    return 1;
  if (readonly)
    return exec(*db, "PRAGMA query_only=ON; BEGIN");
  if (exec(*db, "PRAGMA synchronous=FULL") ||
      pragma_int(*db, "PRAGMA synchronous", 2) ||
      sqlite3_set_authorizer(*db, authorize, g) != SQLITE_OK ||
      exec(*db, "BEGIN IMMEDIATE"))
    return 1;
  return 0;
}
static int finish(sqlite3 *db, int bad)
{
  if (!bad && !exec(db, "COMMIT"))
    return 0;
  if (db && !sqlite3_get_autocommit(db))
    exec(db, "ROLLBACK");
  return 1;
}
/* Metadata manifest: versioned domain + ordered typed fields, LE64 integers,
 * canonical FP64, UTF-8 byte length then bytes. No timestamps or padding. */
static int record_digest(const void *p, const field_t *fields, size_t n,
			 const char *domain, char out[SHA256_HEX_BUFFER])
{
  unsigned char buf[DERIVED_HASH_BUFFER_BYTES];
  size_t pos = strlen(domain);
  memcpy(buf, domain, pos);
  for (size_t i = 0; i < n; ++i) {
    const field_t *f = fields + i;
    const unsigned char *v = (const unsigned char *)p + f->offset;
    if (pos + 9 + f->size > sizeof buf)
      return 1;
    buf[pos++] = (unsigned char)f->type;
    if (f->type == SQLITE_INTEGER) {
      int64_t x;
      memcpy(&x, v, 8);
      u64(buf + pos, (uint64_t)x);
      pos += 8;
    } else if (f->type == SQLITE_FLOAT) {
      double x;
      memcpy(&x, v, 8);
      if (!isfinite(x))
	return 1;
      fp(buf + pos, x);
      pos += 8;
    } else {
      const unsigned char *end = memchr(v, 0, f->size);
      if (!end || end == v)
	return 1;
      size_t len = (size_t)(end - v);
      u64(buf + pos, len);
      pos += 8;
      memcpy(buf + pos, v, len);
      pos += len;
    }
  }
  digest(buf, pos, out);
  return 0;
}
static int metadata_read(sqlite3_stmt *s, void *p, const field_t *fields,
			 size_t n, char stored[SHA256_HEX_BUFFER],
			 const char *domain)
{
  char h[SHA256_HEX_BUFFER];
  for (size_t i = 0; i < n; ++i) {
    const field_t *f = fields + i;
    unsigned char *v = (unsigned char *)p + f->offset;
    if (f->type == SQLITE_INTEGER) {
      int64_t x;
      if (read_i(s, (int)i, &x))
	return 1;
      memcpy(v, &x, 8);
    } else if (f->type == SQLITE_FLOAT) {
      double x;
      if (read_d(s, (int)i, &x))
	return 1;
      memcpy(v, &x, 8);
    } else if (read_s(s, (int)i, (char *)v, f->size))
      return 1;
  }
  return read_s(s, (int)n, stored, SHA256_HEX_BUFFER) || !hash_ok(stored) ||
	 record_digest(p, fields, n, domain, h) || strcmp(h, stored);
}
static int metadata_insert(sqlite3 *db, const char *sql, const void *p,
			   const field_t *fields, size_t n, const char *h)
{
  sqlite3_stmt *s = NULL;
  int bad = prepare(db, sql, &s);
  for (size_t i = 0; !bad && i < n; ++i) {
    const field_t *f = fields + i;
    const unsigned char *v = (const unsigned char *)p + f->offset;
    if (f->type == SQLITE_INTEGER) {
      int64_t x;
      memcpy(&x, v, 8);
      bad = bind_i(s, (int)i + 1, x);
    } else if (f->type == SQLITE_FLOAT) {
      double x;
      memcpy(&x, v, 8);
      bad = bind_d(s, (int)i + 1, x);
    } else
      bad = bind_text(s, (int)i + 1, (const char *)v);
  }
  if (!bad)
    bad = bind_text(s, (int)n + 1, h) || insert_step(s);
  sqlite3_finalize(s);
  return bad;
}
static void point_values(const spectrum_point_t *p, double v[5])
{
  v[0] = p->k;
  v[1] = p->scalar;
  v[2] = p->tensor;
  v[3] = p->gr_scalar;
  v[4] = p->gr_tensor;
}
static void angular_values(const angular_result_t *a, double v[19])
{
  angular_power_t p[4] = {a->lqc_cl, a->gr_cl, a->lqc_dl, a->gr_dl};
  for (int i = 0; i < 4; ++i) {
    v[4 * i] = p[i].tt;
    v[4 * i + 1] = p[i].ee;
    v[4 * i + 2] = p[i].bb;
    v[4 * i + 3] = p[i].te;
  }
  v[16] = a->grid_change;
  v[17] = a->gr_grid_change;
  v[18] = a->model_change;
}
static angular_power_t power(const double *v)
{
  return (angular_power_t){v[0], v[1], v[2], v[3]};
}
static int point_hash(const spectrum_point_t *p, size_t n,
		      char h[SHA256_HEX_BUFFER])
{
  if (!p || n != SPECTRUM_GRID_NODES ||
      p[0].k != policy_constants.spectrum.min_k_mpc ||
      p[n - 1].k != policy_constants.spectrum.max_k_mpc)
    return 1;
  unsigned char *b = malloc(n * DERIVED_PRIMORDIAL_BYTES_PER_NODE);
  if (!b)
    return 1;
  int bad = 0;
  for (size_t i = 0; i < n && !bad; ++i) {
    double v[5];
    point_values(p + i, v);
    if (i && v[0] <= p[i - 1].k) {
      bad = 1;
      break;
    }
    for (int j = 0; j < 5; ++j) {
      if (!positive(v[j])) {
	bad = 1;
	break;
      }
      fp(b + DERIVED_PRIMORDIAL_BYTES_PER_NODE * i + 8 * (size_t)j, v[j]);
    }
  }
  if (!bad)
    digest(b, n * DERIVED_PRIMORDIAL_BYTES_PER_NODE, h);
  free(b);
  return bad;
}
static int angular_hash(const angular_result_t *r, int ell_max,
			double temperature, char h[SHA256_HEX_BUFFER],
			double *max_grid)
{
  size_t n;
  unsigned char *b;
  int bad = 0;

  if (!r || ell_max < 2 || ell_max > TRANSFER_BANK_MAX_ELL ||
      !positive(temperature))
    return 1;
  n = (size_t)(ell_max - 1);
  b = malloc(DERIVED_ANGULAR_BYTES_PER_ELL * n);
  if (!b)
    return 1;
  *max_grid = 0.;
  for (size_t i = 0; i < n && !bad; ++i) {
    double v[19];
    angular_values(r + i, v);
    if (r[i].ell != (int)i + 2) {
      bad = 1;
      break;
    }
    u64(b + DERIVED_ANGULAR_BYTES_PER_ELL * i, (uint64_t)r[i].ell);
    for (int j = 0; j < 19; ++j) {
      if (!isfinite(v[j]) || (j % 4 != 3 && !nonnegative(v[j])) ||
	  (j >= 16 && !nonnegative(v[j]))) {
	bad = 1;
	break;
      }
      fp(b + DERIVED_ANGULAR_BYTES_PER_ELL * i + 8 + 8 * (size_t)j, v[j]);
    }
    for (int j = 0; j < 16 && !bad; j += 4)
      if (fabs(v[j + 3]) > sqrt(v[j]) * sqrt(v[j + 1]) * (1. + 1e-12))
	bad = 1;
    double conversion =
	equation_temperature_dl_factor((double)r[i].ell, temperature);
    for (int j = 0; j < 8 && !bad; ++j) {
      double expected = v[j] * conversion;
      if (!isfinite(expected) ||
	  fabs(expected - v[j + 8]) >
	      1e-12 * fmax(fabs(expected), fabs(v[j + 8])))
	bad = 1;
    }
    *max_grid = fmax(*max_grid, fmax(v[16], v[17]));
  }
  if (!bad)
    digest(b, DERIVED_ANGULAR_BYTES_PER_ELL * n, h);
  free(b);
  return bad;
}
/* Only the exact history, required anchor(s), and GR controls contribute.
 * Digest in archive order (already canonical checkpoint membership order).
 * Each dependency binds its typed input, result digest and physical labels. */
static int64_t dependency_count(double lo, double hi)
{
  /* Two tolerance settings; three GR depths, two LQC sectors. */
  return GR_MODE_COUNT * TOLERANCE_COUNT * 3 +
	 BASE_MODE_COUNT * TOLERANCE_COUNT * 2 * (lo == hi ? 1 : 2);
}

static int dependency_hash(const spectrum_archive_t *a, int history, double lo,
			   double hi, char out[SHA256_HEX_BUFFER],
			   int64_t *count)
{
  if (!a || !a->samples || a->count > MAX_CHECKPOINT_TASKS || history < 0 ||
      history > 1 || !positive(lo) || hi < lo ||
      spectrum_selection_scope(a, history, lo, hi))
    return 1;
  const size_t width = 7 * sizeof(uint64_t) + 2 * SHA256_HEX_LENGTH;
  unsigned char *b = malloc(64 + a->count * (width + 80));
  if (!b)
    return 1;
  size_t pos = 0;
  int bad = 0;
  *count = 0;
  const char domain[] = "LQC_DERIVED_DEPENDENCIES_V1";
  memcpy(b, domain, sizeof domain - 1);
  pos = sizeof domain - 1;
  for (size_t i = 0; i < a->count; ++i) {
    const spectrum_sample_t *s = a->samples + i;
    const registry_entry_t *e = &s->entry;
    const execution_task_t *t = &e->item.task;
    if (e->history != history ||
	(t->kind != TASK_GR &&
	 (t->kind != TASK_LQC || (e->factor != lo && e->factor != hi))))
      continue;
    unsigned char frame[WORKFLOW_IPC_FRAME_BYTES];
    char th[SHA256_HEX_BUFFER];
    if (s->pending || !hash_ok(s->result_sha256) ||
	provenance_task(t, sizeof *t, frame, sizeof frame)) {
      bad = 1;
      break;
    }
    digest(frame, sizeof frame, th);
    u64(b + pos, (uint64_t)t->kind);
    pos += 8;
    u64(b + pos, t->task_id);
    pos += 8;
    u64(b + pos, (uint64_t)e->history);
    pos += 8;
    u64(b + pos, (uint64_t)e->setting_id);
    pos += 8;
    fp(b + pos, e->k_mpc);
    pos += 8;
    fp(b + pos, e->factor);
    pos += 8;
    fp(b + pos, e->conformal_duration);
    pos += 8;
    memcpy(b + pos, th, SHA256_HEX_LENGTH);
    pos += SHA256_HEX_LENGTH;
    memcpy(b + pos, s->result_sha256, SHA256_HEX_LENGTH);
    pos += SHA256_HEX_LENGTH;
    ++*count;
  }
  if (*count != dependency_count(lo, hi))
    bad = 1;
  int first = 1;
  for (size_t i = 0; i < a->count && !bad; ++i) {
    const spectrum_selection_t *v = &a->samples[i].selection;
    if (!v->child_run)
      continue;
    if (!hash_ok(v->manifest) || v->child_run <= 0) {
      bad = 1;
      break;
    }
    if (first) {
      const char tag[] = "LQC_SELECTED_REFINEMENTS_V1";
      memcpy(b + pos, tag, sizeof tag - 1);
      pos += sizeof tag - 1;
      first = 0;
    }
    u64(b + pos, (uint64_t)v->child_run);
    pos += 8;
    memcpy(b + pos, v->manifest, SHA256_HEX_LENGTH);
    pos += SHA256_HEX_LENGTH;
  }
  if (!bad)
    digest(b, pos, out);
  free(b);
  return bad;
}
int derived_verify_source(const derived_primordial_t *p,
			  const spectrum_archive_t *a)
{
  char h[SHA256_HEX_BUFFER];
  int64_t n;
  return !p || !a || p->run_id != a->run_id || p->build_id != a->build_id ||
	 strcmp(p->design_sha256, a->design) ||
	 strcmp(p->writer_sha256, a->parent) ||
	 strcmp(p->worker_sha256, a->worker) ||
	 strcmp(p->writer_source_sha256, a->source) ||
	 dependency_hash(a, (int)p->history, p->lower_factor, p->upper_factor,
			 h, &n) ||
	 n != p->dependency_count || strcmp(h, p->dependency_sha256);
}
/* Bind the stored source name/build metadata in the same SQL transaction. */
static int source_catalog(sqlite3 *db, derived_primordial_t *p, int capture)
{
  const char *q =
      "SELECT "
      "r.name,r.build_id,r.design_sha256,b.library_sha256,b.worker_"
      "sha256,b.source_sha256,b.system,b.catalog_sha256 FROM "
      "checkpoint_runs r JOIN checkpoint_builds b USING(build_id) WHERE "
      "r.run_id=? AND r.resolution='production' AND "
      "r.registry_profile='production'";
  sqlite3_stmt *s = NULL;
  char name[STORE_TEXT_BUFFER], design[SHA256_HEX_BUFFER],
      writer[SHA256_HEX_BUFFER], worker[SHA256_HEX_BUFFER],
      source[SHA256_HEX_BUFFER], system[STORE_TEXT_BUFFER],
      reference[SHA256_HEX_BUFFER];
  int64_t build;
  int bad = prepare(db, q, &s) || bind_i(s, 1, p->run_id) ||
	    sqlite3_step(s) != SQLITE_ROW || read_s(s, 0, name, sizeof name) ||
	    read_i(s, 1, &build) || read_s(s, 2, design, SHA256_HEX_BUFFER) ||
	    read_s(s, 3, writer, SHA256_HEX_BUFFER) ||
	    read_s(s, 4, worker, SHA256_HEX_BUFFER) ||
	    read_s(s, 5, source, SHA256_HEX_BUFFER) ||
	    read_s(s, 6, system, sizeof system) ||
	    read_s(s, 7, reference, SHA256_HEX_BUFFER) ||
	    sqlite3_step(s) != SQLITE_DONE;
  if (!bad)
    bad = strcmp(name, p->source_run) || build != p->build_id ||
	  strcmp(design, p->design_sha256) ||
	  strcmp(writer, p->writer_sha256) ||
	  strcmp(worker, p->worker_sha256) ||
	  strcmp(source, p->writer_source_sha256) ||
	  (capture
	       ? (str_copy(p->writer_system, sizeof p->writer_system, system) ||
		  str_copy(p->catalog_sha256, SHA256_HEX_BUFFER, reference))
	       : (strcmp(system, p->writer_system) ||
		  strcmp(reference, p->catalog_sha256)));
  sqlite3_finalize(s);
  return bad;
}
static int valid_p(const derived_primordial_t *p)
{
  int window_ok = 0;

  for (size_t i = 0; i < WINDOW_COUNT; i++)
    if (p->window == policy_constants.ranges.vacuum_windows[i])
      window_ok = 1;
  return p->abi == 1 && p->spectrum_abi == SPECTRUM_ABI && name_ok(p->name) &&
	 p->writer_system[0] && p->run_id > 0 && p->build_id > 0 &&
	 p->history >= HISTORY_INSTANT && p->history <= HISTORY_MATTER &&
	 p->factor >= policy_constants.ranges.expansion_factors[0] &&
	 p->factor <=
	     policy_constants.ranges.expansion_factors[EXPANSION_COUNT - 1] &&
	 window_ok && p->lower_factor <= p->factor &&
	 p->upper_factor >= p->factor &&
	 p->lower_factor >= policy_constants.ranges.expansion_factors[0] &&
	 p->upper_factor <=
	     policy_constants.ranges.expansion_factors[EXPANSION_COUNT - 1] &&
	 p->node_count == SPECTRUM_GRID_NODES && p->gr_modes == GR_MODE_COUNT &&
	 p->modes == BASE_MODE_COUNT &&
	 p->dependency_count ==
	     dependency_count(p->lower_factor, p->upper_factor) &&
	 positive(p->normalization) && positive(p->raw_scalar_pivot) &&
	 positive(p->raw_tensor_pivot) && isfinite(p->tilt) &&
	 nonnegative(p->quadrature_change) &&
	 p->quadrature_change <= policy_constants.spectrum.nominal_change &&
	 nonnegative(p->tolerance_change) &&
	 p->tolerance_change <= policy_constants.spectrum.nominal_change &&
	 nonnegative(p->depth_change) &&
	 p->depth_change <= policy_constants.spectrum.nominal_change &&
	 hash_ok(p->design_sha256) && hash_ok(p->writer_sha256) &&
	 hash_ok(p->worker_sha256) && hash_ok(p->writer_source_sha256) &&
	 hash_ok(p->catalog_sha256) && hash_ok(p->reader_sha256) &&
	 hash_ok(p->reader_source_sha256) && hash_ok(p->dependency_sha256) &&
	 hash_ok(p->data_sha256);
}

static int valid_a(const derived_angular_t *a)
{
  cosmology_t c = {
      a->hubble,	a->baryon_density,   a->dark_matter_density,
      a->optical_depth, a->neutrino_mass,    a->neutrino_number,
      a->curvature,	a->scalar_amplitude, a->temperature,
  };

  return a->abi == 1 && a->angular_abi == ANGULAR_ABI &&
	 a->bank_abi == TRANSFER_BANK_ABI && name_ok(a->name) &&
	 name_ok(a->primordial_name) && a->transfer_id > 0 && a->ell_max >= 2 &&
	 a->ell_max <= TRANSFER_BANK_MAX_ELL && a->node_count >= 3 &&
	 a->node_count <= ANGULAR_GRID_MAX_NODES && a->node_count % 2 == 1 &&
	 (uint64_t)(a->ell_max - 1) * (uint64_t)a->node_count <=
	     TRANSFER_MAX_SAMPLES &&
	 positive(a->k_min) && a->k_max > a->k_min &&
	 a->k_min >= policy_constants.spectrum.min_k_mpc &&
	 a->k_max <= policy_constants.spectrum.max_k_mpc &&
	 (!strcmp(a->origin, "fixture") || !strcmp(a->origin, "external")) &&
	 !strcmp(a->convention, "fractional-total-tensor-v1") &&
	 !cosmology_validate(&c, sizeof c) &&
	 c.scalar_amplitude == policy_constants.spectrum.scalar_amplitude &&
	 nonnegative(a->max_grid_change) &&
	 hash_ok(a->primordial_record_sha256) &&
	 hash_ok(a->primordial_data_sha256) && hash_ok(a->bank_sha256) &&
	 hash_ok(a->provider_source_sha256) && hash_ok(a->reader_sha256) &&
	 hash_ok(a->reader_source_sha256) && hash_ok(a->data_sha256);
}

void derived_primordial_release(derived_primordial_t *p)
{
  if (p) {
    free(p->rows);
    memset(p, 0, sizeof *p);
  }
}
void derived_angular_release(derived_angular_t *a)
{
  if (a) {
    free(a->rows);
    memset(a, 0, sizeof *a);
  }
}
/* Return 2 for a genuinely absent name, 1 for invalid/corrupt data. */
static int load_p(sqlite3 *db, const char *name, derived_primordial_t *out)
{
  derived_primordial_t p = {0};
  sqlite3_stmt *s = NULL;
  int rc = 1;
  char h[SHA256_HEX_BUFFER];
  if (prepare(db, primordial_select, &s) || bind_text(s, 1, name))
    goto end;
  int step = sqlite3_step(s);
  if (step == SQLITE_DONE) {
    rc = 2;
    goto end;
  }
  if (step != SQLITE_ROW ||
      metadata_read(s, &p, primordial_fields, COUNT(primordial_fields),
		    p.record_sha256, DERIVED_RECORD_DOMAIN_PRIMORDIAL) ||
      !valid_p(&p) || strcmp(p.name, name) || sqlite3_step(s) != SQLITE_DONE)
    goto end;
  sqlite3_finalize(s);
  s = NULL;
  p.rows = calloc(SPECTRUM_GRID_NODES, sizeof *p.rows);
  if (!p.rows || prepare(db, primordial_row_select, &s) ||
      bind_text(s, 1, name))
    goto end;
  for (size_t i = 0; i < SPECTRUM_GRID_NODES; ++i) {
    int64_t j;
    double v[5];
    if (sqlite3_step(s) != SQLITE_ROW || read_i(s, 0, &j) || j != (int64_t)i)
      goto end;
    for (int m = 0; m < 5; ++m)
      if (read_d(s, m + 1, v + m))
	goto end;
    p.rows[i] = (spectrum_point_t){v[0], v[1], v[2], v[3], v[4]};
  }
  if (sqlite3_step(s) != SQLITE_DONE ||
      point_hash(p.rows, SPECTRUM_GRID_NODES, h) || strcmp(h, p.data_sha256))
    goto end;
  *out = p;
  p.rows = NULL;
  rc = 0;
end:
  sqlite3_finalize(s);
  derived_primordial_release(&p);
  return rc;
}
static int load_a(sqlite3 *db, const char *name, derived_angular_t *out)
{
  derived_angular_t a = {0};
  sqlite3_stmt *s = NULL;
  int rc = 1;
  char h[SHA256_HEX_BUFFER];
  double mx;
  if (prepare(db, angular_select, &s) || bind_text(s, 1, name))
    goto end;
  int step = sqlite3_step(s);
  if (step == SQLITE_DONE) {
    rc = 2;
    goto end;
  }
  if (step != SQLITE_ROW ||
      metadata_read(s, &a, angular_fields, COUNT(angular_fields),
		    a.record_sha256, DERIVED_RECORD_DOMAIN_ANGULAR) ||
      !valid_a(&a) || strcmp(a.name, name) || sqlite3_step(s) != SQLITE_DONE)
    goto end;
  sqlite3_finalize(s);
  s = NULL;
  a.rows = calloc((size_t)(a.ell_max - 1), sizeof *a.rows);
  if (!a.rows || prepare(db, angular_row_select, &s) || bind_text(s, 1, name))
    goto end;
  for (int l = 2; l <= a.ell_max; ++l) {
    int64_t j;
    double v[19];
    if (sqlite3_step(s) != SQLITE_ROW || read_i(s, 0, &j) || j != l)
      goto end;
    for (int m = 0; m < 19; ++m)
      if (read_d(s, m + 1, v + m))
	goto end;
    a.rows[l - 2] = (angular_result_t){
	l,     power(v), power(v + 4), power(v + 8), power(v + 12),
	v[16], v[17],	 v[18]};
  }
  if (sqlite3_step(s) != SQLITE_DONE ||
      angular_hash(a.rows, (int)a.ell_max, a.temperature, h, &mx) ||
      mx != a.max_grid_change || strcmp(h, a.data_sha256))
    goto end;
  *out = a;
  a.rows = NULL;
  rc = 0;
end:
  sqlite3_finalize(s);
  derived_angular_release(&a);
  return rc;
}
static int rows_p(sqlite3 *db, const derived_primordial_t *p,
		  const spectrum_point_t *points, transfer_cancel_t cancel)
{
  sqlite3_stmt *s = NULL;
  int bad = prepare(db, primordial_row_insert, &s);
  for (size_t i = 0; i < SPECTRUM_GRID_NODES && !bad; ++i) {
    double v[5];
    point_values(points + i, v);
    bad = (cancel && cancel()) || bind_text(s, 1, p->name) ||
	  bind_i(s, 2, (int64_t)i);
    for (int j = 0; j < 5 && !bad; ++j)
      bad = bind_d(s, j + 3, v[j]);
    if (!bad)
      bad = insert_step(s) || sqlite3_reset(s) != SQLITE_OK ||
	    sqlite3_clear_bindings(s) != SQLITE_OK;
  }
  sqlite3_finalize(s);
  return bad;
}
static int rows_a(sqlite3 *db, const derived_angular_t *a,
		  const angular_result_t *rows, transfer_cancel_t cancel)
{
  sqlite3_stmt *s = NULL;
  int bad = prepare(db, angular_row_insert, &s);
  for (int l = 2; l <= a->ell_max && !bad; ++l) {
    double v[19];
    angular_values(rows + l - 2, v);
    bad = (cancel && cancel()) || bind_text(s, 1, a->name) || bind_i(s, 2, l);
    for (int j = 0; j < 19 && !bad; ++j)
      bad = bind_d(s, j + 3, v[j]);
    if (!bad)
      bad = insert_step(s) || sqlite3_reset(s) != SQLITE_OK ||
	    sqlite3_clear_bindings(s) != SQLITE_OK;
  }
  sqlite3_finalize(s);
  return bad;
}
static int save_p(sqlite3 *db, derived_primordial_t *p,
		  const spectrum_point_t *points, derived_primordial_t *out,
		  int *created, transfer_cancel_t cancel)
{
  int r = load_p(db, p->name, out);

  if (r == 0)
    return (cancel && cancel()) ||
	   strcmp(out->record_sha256, p->record_sha256) != 0;
  if (r != 2)
    return 1;
  if (metadata_insert(db, primordial_insert, p, primordial_fields,
		      COUNT(primordial_fields), p->record_sha256) ||
      rows_p(db, p, points, cancel) || load_p(db, p->name, out) ||
      strcmp(out->record_sha256, p->record_sha256) || (cancel && cancel()))
    return 1;
  *created = 1;
  return 0;
}
static int save_a(sqlite3 *db, derived_angular_t *a,
		  const angular_result_t *rows, derived_angular_t *out,
		  int *created, transfer_cancel_t cancel)
{
  derived_primordial_t p = {0};
  int bad = load_p(db, a->primordial_name, &p) ||
	    strcmp(p.record_sha256, a->primordial_record_sha256) ||
	    strcmp(p.data_sha256, a->primordial_data_sha256);
  int r;

  derived_primordial_release(&p);
  if (bad)
    return 1;

  r = load_a(db, a->name, out);
  if (r == 0)
    return (cancel && cancel()) ||
	   strcmp(out->record_sha256, a->record_sha256) != 0;
  if (r != 2)
    return 1;
  if (metadata_insert(db, angular_insert, a, angular_fields,
		      COUNT(angular_fields), a->record_sha256) ||
      rows_a(db, a, rows, cancel) || load_a(db, a->name, out) ||
      strcmp(out->record_sha256, a->record_sha256) || (cancel && cancel()))
    return 1;
  *created = 1;
  return 0;
}

static int selection_exists(sqlite3 *db, int *exists)
{
  sqlite3_stmt *s = NULL;
  int bad = prepare(
      db, "SELECT type FROM sqlite_master WHERE name='derived_refinements'",
      &s);
  *exists = 0;
  if (!bad) {
    int rc = sqlite3_step(s);
    if (rc == SQLITE_ROW) {
      char type[16];
      bad = read_s(s, 0, type, sizeof type) || strcmp(type, "table") ||
	    sqlite3_step(s) != SQLITE_DONE;
      *exists = !bad;
    } else
      bad = rc != SQLITE_DONE;
  }
  sqlite3_finalize(s);
  return bad;
}
static int save_selections(sqlite3 *db, const char *name,
			   const spectrum_archive_t *a, int created)
{
  size_t count = 0;
  for (size_t i = 0; i < a->count; ++i)
    if (a->samples[i].selection.child_run)
      ++count;
  int exists = 0;
  if (selection_exists(db, &exists))
    return 1;
  if (!exists && !count)
    return 0;
  if (!exists)
    return 1;
  sqlite3_stmt *s = NULL;
  int bad = 0;
  if (created && count) {
    bad = prepare(db, "INSERT INTO derived_refinements VALUES(?,?,?)", &s);
    for (size_t i = 0; i < a->count && !bad; ++i) {
      const spectrum_selection_t *v = &a->samples[i].selection;
      if (!v->child_run)
	continue;
      bad = bind_text(s, 1, name) || bind_i(s, 2, v->child_run) ||
	    bind_text(s, 3, v->manifest) || insert_step(s) ||
	    sqlite3_reset(s) != SQLITE_OK ||
	    sqlite3_clear_bindings(s) != SQLITE_OK;
    }
    sqlite3_finalize(s);
    s = NULL;
  }
  if (!bad)
    bad = prepare(db,
		  "SELECT child_run_id,manifest_sha256 FROM "
		  "derived_refinements WHERE name=?",
		  &s) ||
	  bind_text(s, 1, name);
  size_t seen = 0;
  int step = SQLITE_DONE;
  while (!bad && (step = sqlite3_step(s)) == SQLITE_ROW) {
    int64_t id;
    char h[SHA256_HEX_BUFFER];
    bad = read_i(s, 0, &id) || read_s(s, 1, h, SHA256_HEX_BUFFER);
    size_t i = 0;
    for (; !bad && i < a->count; ++i) {
      const spectrum_selection_t *v = &a->samples[i].selection;
      if (v->child_run == id && !strcmp(v->manifest, h))
	break;
    }
    if (i == a->count)
      bad = 1;
    ++seen;
  }
  sqlite3_finalize(s);
  return bad || step != SQLITE_DONE || seen != count;
}
int derived_restore_selection(const char *path, const char *name,
			      const char *reference, spectrum_archive_t *a)
{
  sqlite3 *db = NULL;
  guard_t g = {0};
  checkpoint_t *checkpoint = NULL;
  sqlite3_stmt *s = NULL;
  int exists = 0, rc = 1;
  if (!a || open_db(path, 1, &db, &g) || selection_exists(db, &exists))
    goto end;
  if (!exists) {
    rc = 0;
    goto end;
  }
  if (prepare(db,
	      "SELECT f.child_run_id,r.name,f.manifest_sha256 FROM "
	      "derived_refinements f LEFT JOIN checkpoint_runs r ON "
	      "r.run_id=f.child_run_id WHERE f.name=? ORDER BY "
	      "f.child_run_id",
	      &s) ||
      bind_text(s, 1, name) || checkpoint_open(path, 1, &checkpoint))
    goto end;
  int step;
  while ((step = sqlite3_step(s)) == SQLITE_ROW) {
    int64_t id;
    char child[STORE_TEXT_BUFFER], h[SHA256_HEX_BUFFER];
    if (read_i(s, 0, &id) || read_s(s, 1, child, sizeof child) ||
	read_s(s, 2, h, SHA256_HEX_BUFFER) ||
	spectrum_select_refinement(checkpoint, child, reference, a))
      goto end;
    size_t i = 0;
    for (; i < a->count; ++i)
      if (a->samples[i].selection.child_run == id &&
	  !strcmp(a->samples[i].selection.manifest, h))
	break;
    if (i == a->count)
      goto end;
  }
  rc = step != SQLITE_DONE;
end:
  sqlite3_finalize(s);
  checkpoint_close(&checkpoint);
  sqlite3_close(db);
  return rc;
}

int derived_abi(void) { return DERIVED_ABI; }

int derived_save_primordial(
    const char *path, const char *name, const char *source_name,
    const spectrum_archive_t *a, int history, double factor, double window,
    const spectrum_summary_t *s, const spectrum_point_t *points,
    const char *reader, const char *reader_source, derived_primordial_t *out,
    int *created, char *error, size_t es, transfer_cancel_t cancel)
{
  derived_primordial_t p = {0};
  sqlite3 *db = NULL;
  guard_t g = {0};

  if (!out || !created)
    return err(error, es, "Invalid derived output");
  memset(out, 0, sizeof *out);
  *created = 0;
  if (!a || !s || !name_ok(name) || str_copy(p.name, sizeof p.name, name) ||
      str_copy(p.source_run, sizeof p.source_run, source_name) ||
      str_copy(p.reader_sha256, SHA256_HEX_BUFFER, reader) ||
      str_copy(p.reader_source_sha256, SHA256_HEX_BUFFER, reader_source))
    return err(error, es, "Invalid primordial identity");
  p.abi = 1;
  p.spectrum_abi = SPECTRUM_ABI;
  p.run_id = a->run_id;
  p.build_id = a->build_id;
  memcpy(p.design_sha256, a->design, SHA256_HEX_BUFFER);
  memcpy(p.writer_sha256, a->parent, SHA256_HEX_BUFFER);
  memcpy(p.worker_sha256, a->worker, SHA256_HEX_BUFFER);
  memcpy(p.writer_source_sha256, a->source, SHA256_HEX_BUFFER);
  p.history = history;
  p.factor = factor;
  p.window = window;
  p.lower_factor = s->lower_factor;
  p.upper_factor = s->upper_factor;
  p.normalization = s->normalization;
  p.tilt = s->tilt;
  p.raw_scalar_pivot = s->raw_scalar_pivot;
  p.raw_tensor_pivot = s->raw_tensor_pivot;
  p.quadrature_change = s->quadrature_change;
  p.tolerance_change = s->tolerance_change;
  p.depth_change = s->depth_change;
  p.gr_modes = (int64_t)s->gr_modes;
  p.modes = (int64_t)s->modes;
  p.node_count = SPECTRUM_GRID_NODES;
  if (dependency_hash(a, history, p.lower_factor, p.upper_factor,
		      p.dependency_sha256, &p.dependency_count) ||
      point_hash(points, SPECTRUM_GRID_NODES, p.data_sha256) ||
      (cancel && cancel()))
    return err(error, es, "Invalid primordial dependency or data manifest");
  int bad = open_db(path, 0, &db, &g);
  if (!bad)
    bad = source_catalog(db, &p, 1) || !valid_p(&p) ||
	  record_digest(&p, primordial_fields, COUNT(primordial_fields),
			DERIVED_RECORD_DOMAIN_PRIMORDIAL, p.record_sha256);
  if (!bad)
    bad = save_p(db, &p, points, out, created, cancel);
  if (!bad)
    bad = save_selections(db, p.name, a, *created);
  if (!bad)
    bad = finish(db, 0);
  else if (db)
    finish(db, 1);
  if (bad) {
    sqlerr(db, error, es,
	   "Derived primordial transaction refused (name conflict, "
	   "integrity or SQL failure)");
    derived_primordial_release(out);
    *created = 0;
  }
  sqlite3_close(db);
  return bad;
}

int derived_save_angular(const char *path, const char *name,
			 const derived_primordial_t *p,
			 const transfer_bank_result_t *b, const char *reader,
			 const char *reader_source, derived_angular_t *out,
			 int *created, char *error, size_t es,
			 transfer_cancel_t cancel)
{
  derived_angular_t a = {0};
  sqlite3 *db = NULL;
  guard_t g = {0};

  if (!out || !created)
    return err(error, es, "Invalid derived output");
  memset(out, 0, sizeof *out);
  *created = 0;
  if (!p || !b || !name_ok(name) || str_copy(a.name, sizeof a.name, name) ||
      str_copy(a.primordial_name, sizeof a.primordial_name, p->name) ||
      strcmp(p->data_sha256, b->primordial_sha256) ||
      str_copy(a.reader_sha256, SHA256_HEX_BUFFER, reader) ||
      str_copy(a.reader_source_sha256, SHA256_HEX_BUFFER, reader_source))
    return err(error, es, "Invalid angular dependency or identity");
  a.abi = 1;
  a.angular_abi = ANGULAR_ABI;
  a.bank_abi = TRANSFER_BANK_ABI;
  a.transfer_id = b->transfer_id;
  a.ell_max = b->ell_max;
  a.node_count = (int64_t)b->nodes;
  a.k_min = b->k_min;
  a.k_max = b->k_max;
  memcpy(a.primordial_record_sha256, p->record_sha256, SHA256_HEX_BUFFER);
  memcpy(a.primordial_data_sha256, p->data_sha256, SHA256_HEX_BUFFER);
  memcpy(a.bank_sha256, b->bank_sha256, SHA256_HEX_BUFFER);
  memcpy(a.origin, b->origin, sizeof a.origin);
  memcpy(a.producer, b->producer, sizeof a.producer);
  memcpy(a.provider_source_sha256, b->source_sha256, SHA256_HEX_BUFFER);
  strcpy(a.convention, "fractional-total-tensor-v1");
  const cosmology_t *c = &b->cosmology;
  a.hubble = c->hubble;
  a.baryon_density = c->baryon_density;
  a.dark_matter_density = c->dark_matter_density;
  a.optical_depth = c->optical_depth;
  a.neutrino_mass = c->neutrino_mass;
  a.neutrino_number = c->neutrino_number;
  a.curvature = c->curvature;
  a.scalar_amplitude = c->scalar_amplitude;
  a.temperature = c->temperature;
  if (angular_hash(b->rows, b->ell_max, a.temperature, a.data_sha256,
		   &a.max_grid_change) ||
      a.max_grid_change != b->max_grid_change || !valid_a(&a) ||
      record_digest(&a, angular_fields, COUNT(angular_fields),
		    DERIVED_RECORD_DOMAIN_ANGULAR, a.record_sha256) ||
      (cancel && cancel()))
    return err(error, es, "Invalid angular data manifest");
  derived_primordial_t source_copy = *p;
  int bad = open_db(path, 0, &db, &g);
  if (!bad)
    bad = source_catalog(db, &source_copy, 0);
  if (!bad)
    bad = save_a(db, &a, b->rows, out, created, cancel);
  if (!bad)
    bad = finish(db, 0);
  else if (db)
    finish(db, 1);
  if (bad) {
    sqlerr(db, error, es,
	   "Derived angular transaction refused (name conflict, "
	   "integrity or SQL failure)");
    derived_angular_release(out);
    *created = 0;
  }
  sqlite3_close(db);
  return bad;
}

int derived_load_primordial(const char *path, const char *name,
			    derived_primordial_t *out, char *error, size_t es)
{
  sqlite3 *db = NULL;
  guard_t g = {0};
  int bad;

  if (!out)
    return 1;
  memset(out, 0, sizeof *out);
  bad = !name_ok(name) || open_db(path, 1, &db, &g) || load_p(db, name, out) ||
	source_catalog(db, out, 0);
  if (!bad)
    bad = finish(db, 0);
  if (bad) {
    err(error, es, "No valid stored primordial record (missing or corrupted)");
    derived_primordial_release(out);
  }
  sqlite3_close(db);
  return bad;
}

int derived_load_angular(const char *path, const char *name,
			 derived_angular_t *out, char *error, size_t es)
{
  sqlite3 *db = NULL;
  guard_t g = {0};
  derived_primordial_t p = {0};
  int bad;

  if (!out)
    return 1;
  memset(out, 0, sizeof *out);
  bad = !name_ok(name) || open_db(path, 1, &db, &g) || load_a(db, name, out) ||
	load_p(db, out->primordial_name, &p) || source_catalog(db, &p, 0) ||
	strcmp(p.record_sha256, out->primordial_record_sha256) ||
	strcmp(p.data_sha256, out->primordial_data_sha256);
  if (!bad)
    bad = finish(db, 0);
  if (bad) {
    err(error, es,
	"No valid stored angular record or primordial dependency "
	"(missing or corrupted)");
    derived_angular_release(out);
  }
  derived_primordial_release(&p);
  sqlite3_close(db);
  return bad;
}

/* Explicit in-memory synthetic transaction fixture. It never opens a user
 * database or invokes a numerical worker. The full source dependency path
 * is exercised independently by the integration tests. */
static int cancel_fixture_count;
static int cancel_fixture(void) { return ++cancel_fixture_count >= 20000; }
int derived_check(void)
{
  sqlite3 *db = NULL;
  guard_t g = {0};
  derived_primordial_t p = {0}, pr = {0};
  derived_angular_t a = {0}, ar = {0};
  spectrum_point_t *points = NULL;
  int created = 0, rc = 1;
  char h[SHA256_HEX_BUFFER];
  memset(h, 'a', SHA256_HEX_LENGTH);
  h[SHA256_HEX_LENGTH] = 0;
  if (sqlite3_open_v2(":memory:", &db,
		      SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE,
		      NULL) != SQLITE_OK ||
      exec(db, "PRAGMA foreign_keys=ON; CREATE TABLE "
	       "checkpoint_runs(run_id INTEGER PRIMARY KEY); INSERT INTO "
	       "checkpoint_runs VALUES(1)") ||
      sqlite3_set_authorizer(db, authorize, &g) != SQLITE_OK ||
      exec(db, "BEGIN IMMEDIATE"))
    goto end;
  g.installing = 1;
  if (exec(db, DERIVED_SCHEMA_SQL))
    goto end;
  g.installing = 0;
  points = calloc(SPECTRUM_GRID_NODES, sizeof *points);
  if (!points)
    goto end;
  for (size_t i = 0; i < SPECTRUM_GRID_NODES; ++i) {
    double k = i == 0 ? policy_constants.spectrum.min_k_mpc
	       : i == SPECTRUM_GRID_NODES - 1
		   ? policy_constants.spectrum.max_k_mpc
		   : exp(log(policy_constants.spectrum.min_k_mpc) +
			 (log(policy_constants.spectrum.max_k_mpc) -
			  log(policy_constants.spectrum.min_k_mpc)) *
			     (double)i / (SPECTRUM_GRID_NODES - 1));
    points[i] = (spectrum_point_t){
	k, policy_constants.self_check.derived_test_scalar_pivot,
	policy_constants.self_check.derived_test_scalar_high,
	policy_constants.spectrum.scalar_amplitude,
	policy_constants.self_check.derived_test_tensor_high};
  }
  p.abi = p.spectrum_abi = 1;
  strcpy(p.name, "synthetic-primordial");
  strcpy(p.source_run, "synthetic-source");
  strcpy(p.writer_system, "synthetic-fixture");
  p.run_id = p.build_id = 1;
  p.factor = p.lower_factor = p.upper_factor = p.window = 1.;
  p.normalization = 1.;
  p.tilt = policy_constants.self_check.derived_test_tilt;
  p.raw_scalar_pivot = policy_constants.spectrum.scalar_amplitude;
  p.raw_tensor_pivot = policy_constants.self_check.derived_test_tensor_high;
  p.gr_modes = GR_MODE_COUNT;
  p.modes = BASE_MODE_COUNT;
  p.node_count = SPECTRUM_GRID_NODES;
  p.dependency_count = policy_constants.self_check.derived_test_deps;
  memcpy(p.design_sha256, h, SHA256_HEX_BUFFER);
  memcpy(p.writer_sha256, h, SHA256_HEX_BUFFER);
  memcpy(p.worker_sha256, h, SHA256_HEX_BUFFER);
  memcpy(p.writer_source_sha256, h, SHA256_HEX_BUFFER);
  memcpy(p.catalog_sha256, h, SHA256_HEX_BUFFER);
  memcpy(p.reader_sha256, h, SHA256_HEX_BUFFER);
  memcpy(p.reader_source_sha256, h, SHA256_HEX_BUFFER);
  memcpy(p.dependency_sha256, h, SHA256_HEX_BUFFER);
  if (point_hash(points, SPECTRUM_GRID_NODES, p.data_sha256) ||
      record_digest(&p, primordial_fields, COUNT(primordial_fields),
		    DERIVED_RECORD_DOMAIN_PRIMORDIAL, p.record_sha256) ||
      save_p(db, &p, points, &pr, &created, NULL) || !created || finish(db, 0))
    goto end;
  derived_primordial_release(&pr);
  created = 0;
  if (exec(db, "BEGIN IMMEDIATE") ||
      save_p(db, &p, points, &pr, &created, NULL) || created || finish(db, 0))
    goto end;
  derived_primordial_release(&pr);
  /* A cancelled insertion must leave neither a catalog record nor rows.
 */
  strcpy(p.name, "cancelled-fixture");
  if (record_digest(&p, primordial_fields, COUNT(primordial_fields),
		    DERIVED_RECORD_DOMAIN_PRIMORDIAL, p.record_sha256) ||
      exec(db, "BEGIN IMMEDIATE"))
    goto end;
  cancel_fixture_count = 0;
  created = 0;
  if (!save_p(db, &p, points, &pr, &created, cancel_fixture) ||
      !finish(db, 1) || load_p(db, p.name, &pr) != 2)
    goto end;
  strcpy(p.name, "synthetic-primordial");
  if (load_p(db, p.name, &pr))
    goto end;
  a.abi = a.angular_abi = a.bank_abi = 1;
  strcpy(a.name, "synthetic-angular");
  strcpy(a.primordial_name, p.name);
  memcpy(a.primordial_record_sha256, pr.record_sha256, SHA256_HEX_BUFFER);
  memcpy(a.primordial_data_sha256, pr.data_sha256, SHA256_HEX_BUFFER);
  memcpy(a.bank_sha256, h, SHA256_HEX_BUFFER);
  memcpy(a.provider_source_sha256, h, SHA256_HEX_BUFFER);
  memcpy(a.reader_sha256, h, SHA256_HEX_BUFFER);
  memcpy(a.reader_source_sha256, h, SHA256_HEX_BUFFER);
  strcpy(a.origin, "fixture");
  strcpy(a.producer, "in-memory analytic fixture");
  strcpy(a.convention, "fractional-total-tensor-v1");
  a.transfer_id = 1;
  a.ell_max = 2;
  a.node_count = 3;
  a.k_min = 1e-7;
  a.k_max = 100.;
  a.hubble = accepted_constants.planck_baseline.hubble;
  a.baryon_density = accepted_constants.planck_baseline.omega_b;
  a.dark_matter_density = accepted_constants.planck_baseline.omega_c;
  a.optical_depth = accepted_constants.planck_baseline.optical_depth;
  a.neutrino_mass = accepted_constants.planck_baseline.neutrino_mass;
  a.neutrino_number = accepted_constants.planck_baseline.neutrino_number;
  a.scalar_amplitude = policy_constants.spectrum.scalar_amplitude;
  a.temperature = accepted_constants.planck_baseline.temperature;
  double conversion =
      (a.temperature * accepted_constants.units.microkelvin_per_kelvin) *
      (a.temperature * accepted_constants.units.microkelvin_per_kelvin) * 2. *
      3. / (2. * pi);
  angular_power_t v = {4., 2., 1., -1.}, dl = {4. * conversion, 2. * conversion,
					       conversion, -conversion};
  angular_result_t row = {2,
			  v,
			  v,
			  dl,
			  dl,
			  policy_constants.self_check.derived_test_row_tt,
			  policy_constants.self_check.derived_test_row_ee,
			  0.};
  created = 0;
  if (angular_hash(&row, 2, a.temperature, a.data_sha256, &a.max_grid_change) ||
      record_digest(&a, angular_fields, COUNT(angular_fields),
		    DERIVED_RECORD_DOMAIN_ANGULAR, a.record_sha256) ||
      exec(db, "BEGIN IMMEDIATE") ||
      save_a(db, &a, &row, &ar, &created, NULL) || !created ||
      ar.rows[0].lqc_cl.te != -1. || finish(db, 0))
    goto end;
  derived_angular_release(&ar);
  if (load_a(db, a.name, &ar) || strcmp(ar.record_sha256, a.record_sha256))
    goto end;
  rc = 0;
end:
  derived_angular_release(&ar);
  derived_primordial_release(&pr);
  free(points);
  sqlite3_close(db);
  return rc;
}
