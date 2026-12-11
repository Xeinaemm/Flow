#include <checkpoint_sha.h>
#include <constants.h>
#include <transfer_bank.h>
#ifdef _WIN32
#include <winsqlite/winsqlite3.h>
#else
#include <sqlite3.h>
#endif
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int positive(double x) { return isfinite(x) && x > 0.; }
static int sql_real(sqlite3_stmt *s, int i, double *v)
{
  int t = sqlite3_column_type(s, i);
  *v = sqlite3_column_double(s, i);
  return (t != SQLITE_FLOAT && t != SQLITE_INTEGER) || !isfinite(*v);
}
static int sql_int(sqlite3_stmt *s, int i, int64_t *v)
{
  if (sqlite3_column_type(s, i) != SQLITE_INTEGER)
    return 1;
  *v = sqlite3_column_int64(s, i);
  return 0;
}
static int sql_text(sqlite3_stmt *s, int i, char *v, size_t cap)
{
  if (sqlite3_column_type(s, i) != SQLITE_TEXT)
    return 1;
  const unsigned char *p = sqlite3_column_text(s, i);
  int n = sqlite3_column_bytes(s, i);
  if (!p || n < 1 || (size_t)n >= cap)
    return 1;
  for (int j = 0; j < n; ++j)
    if (p[j] < ASCII_PRINTABLE_MIN || p[j] > ASCII_PRINTABLE_MAX)
      return 1;
  memcpy(v, p, (size_t)n);
  v[n] = 0;
  return 0;
}
static int hex_digest(const char *p)
{
  if (strlen(p) != SHA256_HEX_LENGTH)
    return 0;
  for (int i = 0; i < SHA256_HEX_LENGTH; ++i)
    if (!strchr("0123456789abcdef", p[i]))
      return 0;
  return 1;
}
static void hex(const unsigned char hash[SHA256_DIGEST_BYTES],
		char out[SHA256_HEX_BUFFER])
{
  static const char digits[] = "0123456789abcdef";
  for (int i = 0; i < SHA256_DIGEST_BYTES; ++i) {
    out[2 * i] = digits[hash[i] >> 4];
    out[2 * i + 1] = digits[hash[i] & 15];
  }
  out[SHA256_HEX_LENGTH] = 0;
}
/* Fixed little endian canonical FP64, no struct padding. Normalize zero sign
 * on SQLite-derived values, matching the checkpoint storage convention. */
static void put_u64(unsigned char *p, uint64_t v)
{
  for (int i = 0; i < 8; ++i)
    p[i] = (unsigned char)(v >> (8 * i));
}
static void put_real(unsigned char *p, double v)
{
  uint64_t bits;
  if (v == 0.)
    v = 0.;
  memcpy(&bits, &v, 8);
  put_u64(p, bits);
}
static int prepare(sqlite3 *db, const char *q, int64_t id, sqlite3_stmt **s)
{
  return sqlite3_prepare_v2(db, q, -1, s, NULL) != SQLITE_OK ||
	 sqlite3_bind_int64(*s, 1, id) != SQLITE_OK;
}
static void set_error(char *out, size_t cap, const char *message)
{
  if (out && cap)
    snprintf(out, cap, "%s", message);
}
static double interpolate(double a, double b, double t)
{
  return a == b ? a : exp(log(a) + t * (log(b) - log(a)));
}
static int resample(const spectrum_point_t *p, size_t count, const double *k,
		    size_t n, transfer_power_t *out)
{
  size_t j = 0;
  for (size_t i = 0; i < n; ++i) {
    double q = k[i];
    if (q < p[0].k || q > p[count - 1].k)
      return 1;
    while (j + 1 < count - 1 && p[j + 1].k < q)
      ++j;
    const spectrum_point_t *a = p + j, *b = a + 1;
    if (q == a->k || q == b->k) {
      const spectrum_point_t *v = q == a->k ? a : b;
      out[i] =
	  (transfer_power_t){v->scalar, v->tensor, v->gr_scalar, v->gr_tensor};
    } else {
      double t = (log(q) - log(a->k)) / (log(b->k) - log(a->k));
      if (!isfinite(t) || t < 0. || t > 1.)
	return 1;
      out[i] = (transfer_power_t){interpolate(a->scalar, b->scalar, t),
				  interpolate(a->tensor, b->tensor, t),
				  interpolate(a->gr_scalar, b->gr_scalar, t),
				  interpolate(a->gr_tensor, b->gr_tensor, t)};
    }
  }
  return 0;
}
int transfer_bank_abi(void) { return TRANSFER_BANK_ABI; }
void transfer_bank_release(transfer_bank_result_t *out)
{
  if (out) {
    free(out->rows);
    memset(out, 0, sizeof *out);
  }
}
int transfer_bank_integrate_cancelable(const char *path, int64_t id,
				       const spectrum_point_t *points,
				       size_t count,
				       transfer_bank_result_t *out, char *error,
				       size_t error_size,
				       transfer_cancel_t cancelled)
{
  if (!out)
    return 1;
  memset(out, 0, sizeof *out);
  if (error && error_size)
    error[0] = 0;
  if (!path || id <= 0 || !points || count < 2 || count > SPECTRUM_GRID_NODES ||
      sizeof(double) != 8 || DBL_MANT_DIG != 53) {
    set_error(error, error_size, "Invalid transfer arguments");
    return 1;
  }
  sqlite3 *db = NULL;
  sqlite3_stmt *s = NULL;
  double *k = NULL;
  transfer_power_t *power = NULL;
  transfer_node_t *nodes = NULL;
  unsigned char *encoded = NULL, *manifest = NULL;
  transfer_bank_result_t r = {0};
  const char *why = "Cannot open read-only transfer bank";
  int rc = 1;
  unsigned char hash[SHA256_DIGEST_BYTES];
  size_t pos = 0;
  if (cancelled && cancelled()) {
    why = "Transfer cancelled";
    goto end;
  }
  encoded = malloc(count * 40);
  if (!encoded) {
    why = "Transfer allocation failed";
    goto end;
  }
  for (size_t i = 0; i < count; ++i) {
    const spectrum_point_t *p = points + i;
    double v[5] = {p->k, p->scalar, p->tensor, p->gr_scalar, p->gr_tensor};
    if ((i && p->k <= points[i - 1].k)) {
      why = "Invalid primordial axis";
      goto end;
    }
    for (int j = 0; j < 5; ++j) {
      if (!positive(v[j])) {
	why = "Invalid primordial power";
	goto end;
      }
      put_real(encoded + 40 * i + 8 * (size_t)j, v[j]);
    }
  }
  sha256(encoded, count * 40, hash);
  hex(hash, r.primordial_sha256);
  free(encoded);
  encoded = NULL;
  if (sqlite3_open_v2(path, &db, SQLITE_OPEN_READONLY, NULL) != SQLITE_OK ||
      sqlite3_db_readonly(db, "main") != 1 ||
      sqlite3_busy_timeout(db, SQLITE_BUSY_TIMEOUT_MS) != SQLITE_OK ||
      sqlite3_exec(db, "PRAGMA query_only=ON; BEGIN", NULL, NULL, NULL) !=
	  SQLITE_OK)
    goto end;
  why = "Missing or invalid transfer set";
  if (prepare(db,
	      "SELECT "
	      "abi,origin,producer,source_sha256,convention,hubble,baryon_"
	      "density,dark_matter_density,optical_depth,neutrino_mass,"
	      "neutrino_number,curvature,scalar_amplitude,temperature,ell_"
	      "max,node_count FROM transfer_sets WHERE transfer_id=?",
	      id, &s) ||
      sqlite3_step(s) != SQLITE_ROW)
    goto end;
  int64_t abi, ell, n;
  double c[9];
  char convention[HASH_CONVENTION_BUFFER];
  if (sql_int(s, 0, &abi) || abi != 1 ||
      sql_text(s, 1, r.origin, sizeof r.origin) ||
      (strcmp(r.origin, "external") && strcmp(r.origin, "fixture")) ||
      sql_text(s, 2, r.producer, sizeof r.producer) ||
      sql_text(s, 3, r.source_sha256, sizeof r.source_sha256) ||
      !hex_digest(r.source_sha256) ||
      sql_text(s, 4, convention, sizeof convention) ||
      strcmp(convention, "fractional-total-tensor-v1"))
    goto end;
  for (int i = 0; i < 9; ++i)
    if (sql_real(s, 5 + i, &c[i]))
      goto end;
  r.cosmology =
      (cosmology_t){c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], c[8]};
  if (cosmology_validate(&r.cosmology, sizeof r.cosmology) ||
      c[7] != policy_constants.spectrum.scalar_amplitude ||
      sql_int(s, 14, &ell) || sql_int(s, 15, &n) || ell < 2 ||
      ell > TRANSFER_BANK_MAX_ELL || n < 3 || n > ANGULAR_GRID_MAX_NODES ||
      !(n % 2) || (uint64_t)(ell - 1) * (uint64_t)n > TRANSFER_MAX_SAMPLES ||
      sqlite3_step(s) != SQLITE_DONE)
    goto end;
  sqlite3_finalize(s);
  s = NULL;
  r.transfer_id = id;
  r.ell_max = (int)ell;
  r.nodes = (size_t)n;
  k = malloc(r.nodes * sizeof *k);
  power = malloc(r.nodes * sizeof *power);
  nodes = malloc(r.nodes * sizeof *nodes);
  encoded = malloc(r.nodes * 40);
  manifest = calloc(1, TRANSFER_BANK_MANIFEST_HEADER_SIZE +
			   (size_t)(ell - 1) * SHA256_DIGEST_BYTES);
  r.rows = calloc((size_t)(ell - 1), sizeof *r.rows);
  if (!k || !power || !nodes || !encoded || !manifest || !r.rows) {
    why = "Transfer allocation failed";
    goto end;
  }
  /* Manifest v1: domain, id, fixed-size zero-padded metadata, dimensions,
	 * nine doubles, axis digest, followed by ordered per-ell coefficient
	 * hashes. */
  memcpy(manifest, TRANSFER_BANK_MANIFEST_MAGIC,
	 TRANSFER_BANK_MANIFEST_MAGIC_LEN);
  pos = TRANSFER_BANK_MANIFEST_MAGIC_LEN;
  put_u64(manifest + pos, (uint64_t)id);
  pos += 8;
  memcpy(manifest + pos, r.origin, strlen(r.origin));
  pos += STORE_ORIGIN_BUFFER;
  memcpy(manifest + pos, r.producer, strlen(r.producer));
  pos += STORE_NAME_BUFFER;
  memcpy(manifest + pos, r.source_sha256, SHA256_HEX_LENGTH);
  pos += SHA256_HEX_LENGTH;
  memcpy(manifest + pos, convention, strlen(convention));
  pos += HASH_CONVENTION_BUFFER;
  put_u64(manifest + pos, (uint64_t)ell);
  pos += 8;
  put_u64(manifest + pos, (uint64_t)n);
  pos += 8;
  for (int j = 0; j < 9; ++j) {
    put_real(manifest + pos, c[j]);
    pos += 8;
  }
  why = "Invalid or incomplete common transfer k grid";
  if (prepare(db,
	      "SELECT node,k_mpc FROM transfer_k WHERE transfer_id=? "
	      "ORDER BY node",
	      id, &s))
    goto end;
  for (size_t i = 0; i < r.nodes; ++i) {
    int64_t j;
    if (sqlite3_step(s) != SQLITE_ROW || sql_int(s, 0, &j) || j != (int64_t)i ||
	sql_real(s, 1, k + i) || !positive(k[i]) || (i && k[i] <= k[i - 1]))
      goto end;
    put_real(encoded + 8 * i, k[i]);
  }
  if (sqlite3_step(s) != SQLITE_DONE)
    goto end;
  sqlite3_finalize(s);
  s = NULL;
  r.k_min = k[0];
  r.k_max = k[r.nodes - 1];
  sha256(encoded, r.nodes * 8, manifest + pos);
  pos += SHA256_DIGEST_BYTES;
  if (resample(points, count, k, r.nodes, power)) {
    why = "Transfer k band outside primordial coverage or invalid "
	  "resampling";
    goto end;
  }
  why = "Invalid or incomplete transfer multipole grid";
  if (prepare(db,
	      "SELECT ell,node,scalar_t,scalar_e,tensor_t,tensor_e,tensor_b "
	      "FROM transfer_nodes WHERE transfer_id=? ORDER BY ell,node",
	      id, &s))
    goto end;
  for (int l = 2; l <= r.ell_max; ++l) {
    if (cancelled && cancelled()) {
      why = "Transfer cancelled";
      goto end;
    }
    for (size_t i = 0; i < r.nodes; ++i) {
      int64_t le, j;
      double v[5];
      if (sqlite3_step(s) != SQLITE_ROW || sql_int(s, 0, &le) || le != l ||
	  sql_int(s, 1, &j) || j != (int64_t)i)
	goto end;
      for (int m = 0; m < 5; ++m) {
	if (sql_real(s, 2 + m, &v[m]))
	  goto end;
	put_real(encoded + 40 * i + 8 * (size_t)m, v[m]);
      }
      nodes[i] = (transfer_node_t){v[0], v[1], v[2], v[3], v[4]};
    }
    sha256(encoded, r.nodes * 40, manifest + pos);
    pos += SHA256_DIGEST_BYTES;
    angular_result_t *a = r.rows + (l - 2);
    if (angular_integrate(&r.cosmology, sizeof r.cosmology, l, k, power, nodes,
			  r.nodes, a, sizeof *a)) {
      why = "Invalid angular integral";
      goto end;
    }
    r.max_grid_change =
	fmax(r.max_grid_change, fmax(a->grid_change, a->gr_grid_change));
  }
  if (sqlite3_step(s) != SQLITE_DONE)
    goto end;
  sqlite3_finalize(s);
  s = NULL;
  if (cancelled && cancelled()) {
    why = "Transfer cancelled";
    goto end;
  }
  why = "Cannot close transfer read transaction";
  if (sqlite3_exec(db, "COMMIT", NULL, NULL, NULL) != SQLITE_OK)
    goto end;
  sha256(manifest, pos, hash);
  hex(hash, r.bank_sha256);
  *out = r;
  r.rows = NULL;
  rc = 0;
end:
  if (rc)
    set_error(error, error_size, why);
  sqlite3_finalize(s);
  if (db)
    sqlite3_close(db);
  free(k);
  free(power);
  free(nodes);
  free(encoded);
  free(manifest);
  transfer_bank_release(&r);
  return rc;
}

int transfer_bank_integrate(const char *path, int64_t id,
			    const spectrum_point_t *points, size_t count,
			    transfer_bank_result_t *out, char *error,
			    size_t error_size)
{
  return transfer_bank_integrate_cancelable(path, id, points, count, out, error,
					    error_size, NULL);
}
