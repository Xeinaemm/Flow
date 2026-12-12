/* Standalone parent: no interpreter, no SQL access in numerical children. */
#ifndef _WIN32
#define _GNU_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <camb/camb_source_window.h>
#include <camb/camb_scalar.h>
#include <camb/camb_external_nonlinear.h>
#include <checkpoint_sha.h>
#include <checkpoint_store.h>
#include <cmb/cmb.h>
#include <cmb/cmb_history.h>
#include <camb/camb_21cm.h>
#include <constants.h>
#include <ctype.h>
#include <derived_store.h>
#include <workflow/dispatch.h>
#include <equations.h>
#include <errno.h>
#include <inttypes.h>
#include <kernel_api.h>
#include <late_background.h>
#include <limits.h>
#include <math.h>
#include <planck/planck_low.h>
#include <planck/planck_lensing.h>
#include <planck/planck_plik.h>
#include <planck/planck_release.h>
#include <provenance.h>
#include <recombination.h>
#include <refinement.h>
#include <workflow/registry.h>
#include <workflow/registry_init.h>
#include <saha.h>
#include <signal.h>
#include <spectrum.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <transfer_bank.h>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <wchar.h>
#include <intrin.h>
#else
#include <unistd.h>
#include <fcntl.h>
#include <sys/file.h>
#include <sys/utsname.h>
#include <sched.h>
#if defined(__x86_64__) || defined(__i386__)
#include <cpuid.h>
#endif
#endif
/* Generated from the actual build, not supplied by an operator. */
extern const char parent_catalog[], parent_worker_sha[], parent_handshake[];
#ifdef _WIN32
static volatile LONG win_cancelled = 0;
static BOOL WINAPI on_console(DWORD event)
{
  if (event == CTRL_C_EVENT || event == CTRL_BREAK_EVENT) {
    InterlockedExchange(&win_cancelled, 1);
    return TRUE;
  }
  return FALSE;
}
static int stopped(void)
{
  return InterlockedCompareExchange(&win_cancelled, 0, 0) != 0;
}
#else
static volatile sig_atomic_t cancelled = 0;
static void on_signal(int sig)
{
  (void)sig;
  cancelled = 1;
}
static int stopped(void) { return cancelled != 0; }
#endif
static void digest_hex(const unsigned char *b, size_t n,
		       char out[SHA256_HEX_BUFFER])
{
  static const char digits[] = "0123456789abcdef";
  unsigned char h[SHA256_DIGEST_BYTES];
  sha256(b, n, h);
  for (size_t i = 0; i < SHA256_DIGEST_BYTES; ++i) {
    out[2 * i] = digits[h[i] >> 4];
    out[2 * i + 1] = digits[h[i] & 15];
  }
  out[SHA256_HEX_LENGTH] = 0;
}
#ifdef _WIN32
static wchar_t *wide(const char *s)
{
  int n = MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, s, -1, NULL, 0);
  if (!n)
    return NULL;
  wchar_t *w = calloc((size_t)n, sizeof *w);
  if (w && !MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, s, -1, w, n)) {
    free(w);
    w = NULL;
  }
  return w;
}
static char *utf8(const wchar_t *w)
{
  int n = WideCharToMultiByte(CP_UTF8, WC_ERR_INVALID_CHARS, w, -1, NULL, 0,
			      NULL, NULL);
  if (!n)
    return NULL;
  char *s = malloc((size_t)n);
  if (s && !WideCharToMultiByte(CP_UTF8, WC_ERR_INVALID_CHARS, w, -1, s, n,
				NULL, NULL)) {
    free(s);
    s = NULL;
  }
  return s;
}
static char *self_path(void)
{
  wchar_t w[WIN32_WIDE_PATH_MAX];
  DWORD n = GetModuleFileNameW(NULL, w, WIN32_WIDE_PATH_MAX);
  return n && n < WIN32_WIDE_PATH_MAX ? utf8(w) : NULL;
}
static char *canonical_db(const char *path)
{
  wchar_t *w = wide(path), buf[WIN32_WIDE_PATH_MAX];
  if (!w)
    return NULL;
  HANDLE f = CreateFileW(w, FILE_READ_ATTRIBUTES,
			 FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
			 NULL, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, NULL);
  free(w);
  if (f == INVALID_HANDLE_VALUE)
    return NULL;
  DWORD n = GetFinalPathNameByHandleW(f, buf, WIN32_WIDE_PATH_MAX,
				      FILE_NAME_NORMALIZED | VOLUME_NAME_DOS);
  CloseHandle(f);
  if (!n || n >= WIN32_WIDE_PATH_MAX)
    return NULL;
  if (!wcsncmp(buf, L"\\\\?\\UNC\\", 8)) {
    buf[6] = L'\\';
    return utf8(buf + 6);
  }
  return utf8(!wcsncmp(buf, L"\\\\?\\", 4) ? buf + 4 : buf);
}
typedef HANDLE ParentLock;
#define NO_LOCK INVALID_HANDLE_VALUE
static ParentLock lock_db(const char *path)
{
  wchar_t *w = wide(path);
  if (!w)
    return NO_LOCK;
  HANDLE f = CreateFileW(w, GENERIC_READ | GENERIC_WRITE,
			 FILE_SHARE_READ | FILE_SHARE_WRITE, NULL, OPEN_ALWAYS,
			 FILE_ATTRIBUTE_NORMAL, NULL);
  free(w);
  if (f == NO_LOCK)
    return f;
  OVERLAPPED o = {0};
  if (!LockFileEx(f, LOCKFILE_EXCLUSIVE_LOCK | LOCKFILE_FAIL_IMMEDIATELY, 0, 1,
		  0, &o)) {
    CloseHandle(f);
    return NO_LOCK;
  }
  return f;
}
static void unlock_db(ParentLock f)
{
  if (f != NO_LOCK)
    CloseHandle(f);
}
static FILE *binary_open(const char *p)
{
  wchar_t *w = wide(p);
  if (!w)
    return NULL;
  FILE *f = _wfopen(w, L"rb");
  free(w);
  return f;
}
#else
static char *self_path(void) { return realpath("/proc/self/exe", NULL); }
static char *canonical_db(const char *path) { return realpath(path, NULL); }
typedef int ParentLock;
#define NO_LOCK (-1)
static ParentLock lock_db(const char *p)
{
  int f = open(p, O_RDWR | O_CREAT | O_CLOEXEC, POSIX_FILE_MODE_PRIVATE);
  if (f >= 0 && flock(f, LOCK_EX | LOCK_NB)) {
    close(f);
    return NO_LOCK;
  }
  return f;
}
static void unlock_db(ParentLock f)
{
  if (f >= 0)
    close(f);
}
static FILE *binary_open(const char *p) { return fopen(p, "rb"); }
#endif
/* Return a caller-owned path, or NULL without publishing a partial path. */
static char *join_path_parts(const char *prefix, size_t prefix_len,
			     const char *suffix)
{
  size_t suffix_len = strlen(suffix);
  char *path;

  if (prefix_len == SIZE_MAX || suffix_len > SIZE_MAX - prefix_len - 1)
    return NULL;

  path = malloc(prefix_len + suffix_len + 1);
  if (!path)
    return NULL;

  memcpy(path, prefix, prefix_len);
  memcpy(path + prefix_len, suffix, suffix_len + 1);
  return path;
}

static char *suffix_path(const char *path, const char *suffix)
{
  return join_path_parts(path, strlen(path), suffix);
}

static char *sibling_path(const char *self, const char *name)
{
  const char *slash = strrchr(self, '/');
#ifdef _WIN32
  const char *back = strrchr(self, '\\');

  if (back && (!slash || back > slash))
    slash = back;
#endif
  if (!slash)
    return NULL;

  return join_path_parts(self, (size_t)(slash - self) + 1, name);
}

static char *sibling_worker(const char *self)
{
#ifdef _WIN32
  return sibling_path(self, "_worker.exe");
#else
  return sibling_path(self, "_worker");
#endif
}

/* The identity covers the full file, not just its declared byte count.
 * Do not change the digest on failure. Never rebuild a running pair. */
static int file_hash(const char *path, char out[SHA256_HEX_BUFFER])
{
  FILE *file = binary_open(path);
  unsigned char *bytes = NULL;
  long length;
  int rc = 1;

  if (!file)
    return 1;

  if (fseek(file, 0, SEEK_END))
    goto out_close;
  length = ftell(file);
  if (length <= 0 || (size_t)length > parent_binary_max_bytes ||
      fseek(file, 0, SEEK_SET))
    goto out_close;

  bytes = malloc((size_t)length);
  if (!bytes)
    goto out_close;
  if (fread(bytes, 1, (size_t)length, file) != (size_t)length ||
      fgetc(file) != EOF || ferror(file))
    goto out_free;

  digest_hex(bytes, (size_t)length, out);
  rc = 0;

out_free:
  free(bytes);
out_close:
  fclose(file);
  return rc;
}

/* Parse within [lo, hi] without unsigned overflow. Leave *out unchanged
 * on invalid text or range failure. All callers pass an output pointer. */
static int number(const char *text, unsigned lo, unsigned hi, unsigned *out)
{
  unsigned value = 0;

  if (!text || !*text || lo > hi || !out)
    return 1;

  for (; *text; ++text) {
    unsigned digit;

    if (*text < '0' || *text > '9')
      return 1;
    digit = (unsigned)(*text - '0');
    if (digit > hi || value > (hi - digit) / 10)
      return 1;
    value = value * 10 + digit;
  }
  if (value < lo)
    return 1;

  *out = value;
  return 0;
}

static int setting(const char *name, unsigned def, unsigned lo, unsigned hi,
		   unsigned *out)
{
#ifdef _WIN32
  char b[32];
  SetLastError(ERROR_SUCCESS);
  DWORD n = GetEnvironmentVariableA(name, b, sizeof b);
  if (!n && GetLastError() == ERROR_ENVVAR_NOT_FOUND) {
    *out = def;
    return 0;
  }
  if (!n || n >= sizeof b)
    return 1;
  return number(b, lo, hi, out);
#else
  const char *s = getenv(name);
  if (!s) {
    *out = def;
    return 0;
  }
  return number(s, lo, hi, out);
#endif
}

static unsigned visible_cpus(void)
{
#ifdef _WIN32
  DWORD_PTR mask = 0, sys = 0;
  unsigned n = 0;
  if (GetProcessAffinityMask(GetCurrentProcess(), &mask, &sys)) {
    while (mask) {
      n += (unsigned)(mask & 1);
      mask >>= 1;
    }
  }
  return n ? n : 1;
#else
  cpu_set_t set;
  if (!sched_getaffinity(0, sizeof set, &set)) {
    int n = CPU_COUNT(&set);
    if (n > 0)
      return (unsigned)n;
  }
  long n = sysconf(_SC_NPROCESSORS_ONLN);
  return n > 0 ? (unsigned)n : 1;
#endif
}
static int policy(resource_policy_t *p)
{
  *p = policy_constants.resource;
  unsigned timeout;
  if (setting("TASK_TIMEOUT", (unsigned)policy_constants.resource.timeout, 1,
	      INT_MAX, &timeout))
    return 1;
  unsigned n = visible_cpus();
  if (n < (uint32_t)p->workers)
    p->workers = (int32_t)n;
  p->timeout = (int)timeout;
  return 0;
}
/* Include CPU vendor/model and feature words in immutable identity. */
static void cpu_identity(char out[160])
{
  unsigned a = 0, b = 0, c = 0, d = 0, b7 = 0, c7 = 0, d7 = 0;
  char vendor[13] = {0};
#ifdef _WIN32
  int r[4];
  __cpuid(r, 0);
  unsigned max = (unsigned)r[0];
  memcpy(vendor, r + 1, 4);
  memcpy(vendor + 4, r + 3, 4);
  memcpy(vendor + 8, r + 2, 4);
  __cpuid(r, 1);
  a = r[0];
  b = r[1];
  c = r[2];
  d = r[3];
  if (max >= 7) {
    __cpuidex(r, 7, 0);
    b7 = r[1];
    c7 = r[2];
    d7 = r[3];
  }
#elif defined(__x86_64__) || defined(__i386__)
  __cpuid(0, a, b, c, d);
  memcpy(vendor, &b, 4);
  memcpy(vendor + 4, &d, 4);
  memcpy(vendor + 8, &c, 4);
  __get_cpuid(1, &a, &b, &c, &d);
  unsigned x;
  __get_cpuid_count(7, 0, &x, &b7, &c7, &d7);
#else
  strcpy(vendor, "unknown");
#endif
  /* EBX leaf 1 contains per-logical-CPU APIC ID: deliberately exclude it.
	 */
  snprintf(out, 160, "%s:%08x:%08x:%08x:%08x:%08x:%08x", vendor, a, c, d, b7,
	   c7, d7);
}
static void system_identity(char out[SYSTEM_ID_BUFFER])
{
#ifdef _WIN32
  /* RtlGetVersion returns the actual OS build even without a manifest. */
  typedef LONG(WINAPI * VersionFn)(OSVERSIONINFOW *);
  OSVERSIONINFOW v = {0};
  v.dwOSVersionInfoSize = sizeof v;
  VersionFn fn = (VersionFn)GetProcAddress(GetModuleHandleW(L"ntdll.dll"),
					   "RtlGetVersion");
  if (fn && fn(&v) == 0)
    snprintf(out, SYSTEM_ID_BUFFER, "parent:Windows-%lu.%lu.%lu;SQLite-%s",
	     (unsigned long)v.dwMajorVersion, (unsigned long)v.dwMinorVersion,
	     (unsigned long)v.dwBuildNumber, checkpoint_sqlite_version());
  else
    snprintf(out, SYSTEM_ID_BUFFER, "parent:Windows;SQLite-%s",
	     checkpoint_sqlite_version());
#else
  struct utsname u;
  if (!uname(&u))
    snprintf(out, SYSTEM_ID_BUFFER, "parent:%.80s-%.100s-%.80s;SQLite-%s",
	     u.sysname, u.release, u.machine, checkpoint_sqlite_version());
  else
    snprintf(out, SYSTEM_ID_BUFFER, "parent:Linux;SQLite-%s",
	     checkpoint_sqlite_version());
#endif
}
static void json_string(const char *s)
{
  putchar('"');
  for (const unsigned char *p = (const unsigned char *)s; *p; ++p) {
    if (*p == '"' || *p == '\\')
      printf("\\%c", *p);
    else if (*p < 32)
      printf("\\u%04x", (unsigned)*p);
    else
      putchar(*p);
  }
  putchar('"');
}
static int status_error(checkpoint_t *db, const char *operation)
{
  fprintf(stderr, "%s: %s\n", operation,
	  db ? checkpoint_error(db) : "SQLite open failed");
  return 1;
}
typedef struct {
  int32_t kind;
  uint64_t id;
  unsigned char hash[SHA256_DIGEST_BYTES];
} DesignMember;
static int compare_members(const void *a, const void *b)
{
  const DesignMember *x = a, *y = b;
  if (x->kind != y->kind)
    return x->kind < y->kind ? -1 : 1;
  return x->id == y->id ? 0 : x->id < y->id ? -1 : 1;
}
static int registry_digest(const registry_design_t *design,
			   char out[SHA256_HEX_BUFFER])
{
  static const unsigned char prefix[] = "LQC checkpoint design v1";
  size_t n = registry_count(design);
  if (!n || n > SIZE_MAX / sizeof(DesignMember) ||
      n > (SIZE_MAX - sizeof prefix) / 32)
    return 1;
  DesignMember *m = calloc(n, sizeof *m);
  unsigned char *b = malloc(sizeof prefix + n * 32);
  int rc = 1;
  if (!m || !b)
    goto end;
  for (size_t i = 0; i < n; ++i) {
    registry_entry_t e;
    unsigned char frame[WORKFLOW_IPC_FRAME_BYTES];
    if (registry_get(design, i, &e, sizeof e) ||
	provenance_task(&e.item.task, sizeof e.item.task, frame, sizeof frame))
      goto end;
    m[i].kind = e.item.task.kind;
    m[i].id = e.item.task.task_id;
    sha256(frame, sizeof frame, m[i].hash);
  }
  qsort(m, n, sizeof *m, compare_members);
  memcpy(b, prefix, sizeof prefix);
  for (size_t i = 0; i < n; ++i) {
    if (i && !compare_members(m + i - 1, m + i))
      goto end;
    memcpy(b + sizeof prefix + i * 32, m[i].hash, 32);
  }
  digest_hex(b, sizeof prefix + n * 32, out);
  rc = 0;
end:
  free(m);
  free(b);
  return rc;
}
/* Read-only validated calibration snapshot; loads production checkpoint
 * results. */
static void put64(unsigned char *out, uint64_t v)
{
  for (int i = 0; i < 8; ++i)
    out[i] = (unsigned char)(v >> (i * 8));
}
static void putdouble(unsigned char *out, double v)
{
  uint64_t bits;
  memcpy(&bits, &v, 8);
  put64(out, bits);
}
static int load_calibrations(const char *path, const char *name,
			     calibration_lineage_t *lineage,
			     calibration_input_t **values, size_t *count)
{
  registry_design_t *registry = NULL;
  checkpoint_t *db = NULL;
  spectrum_archive_t archive = {0};
  registry_options_t opt = {0};
  opt.families = REGISTRY_BACKGROUND;
  int rc = 1;
  char error[DIAGNOSTICS_ERROR_BUFFER];
  unsigned char *bytes = NULL;
  calibration_input_t *rows = NULL;
  static const unsigned char prefix[] = "LQC calibration manifest v1";
  memset(lineage, 0, sizeof *lineage);
  *values = NULL;
  *count = 0;
  if (!name || !*name || strlen(name) >= sizeof lineage->source_name)
    return 1;
  if (registry_load_production(path, parent_catalog, &opt, sizeof opt, 0,
			       &registry, error, sizeof error)) {
    fprintf(stderr, "Calibration registry: %s\n", error);
    goto end;
  }
  if (checkpoint_open(path, 1, &db) ||
      spectrum_archive_create(db, name, parent_catalog, registry, &archive)) {
    status_error(db, "Calibration archive");
    goto end;
  }
  size_t n = registry_count(registry);
  if (archive.count != n || archive.completed != n) {
    fprintf(stderr,
	    "Calibration source must contain all %zu registered "
	    "background tasks, completed %zu\n",
	    n, archive.completed);
    goto end;
  }
  if (n > (SIZE_MAX - sizeof prefix - 256) / 80)
    goto end;
  size_t size = sizeof prefix + 256 + n * 80;
  bytes = malloc(size);
  rows = calloc(n, sizeof *rows);
  if (!bytes || !rows)
    goto end;
  memcpy(bytes, prefix, sizeof prefix);
  unsigned char *b = bytes + sizeof prefix;
  const char *hashes[] = {archive.design, archive.source, archive.parent,
			  archive.worker};
  for (size_t i = 0; i < 4; ++i) {
    memcpy(b, hashes[i], SHA256_HEX_LENGTH);
    b += SHA256_HEX_LENGTH;
  }
  for (size_t i = 0; i < n; ++i) {
    const spectrum_sample_t *sample = archive.samples + i;
    if (sample->pending || sample->entry.item.task.kind != TASK_BACKGROUND ||
	sample->result.row_count != 1)
      goto end;
    rows[i].task_id = sample->entry.item.task.task_id;
    rows[i].setting_id = sample->entry.setting_id;
    rows[i].task = sample->entry.item.task.payload.background;
    rows[i].result = sample->result.payload.background;
    memcpy(rows[i].result_sha256, sample->result_sha256, SHA256_HEX_BUFFER);
    put64(b, rows[i].task_id);
    put64(b + 8, (uint64_t)rows[i].setting_id);
    memcpy(b + 16, rows[i].result_sha256, SHA256_HEX_LENGTH);
    b += 80;
  }
  digest_hex(bytes, size, lineage->source_manifest);
  lineage->source_run = archive.run_id;
  strcpy(lineage->source_name, name);
  *values = rows;
  rows = NULL;
  *count = n;
  rc = 0;
end:
  free(rows);
  free(bytes);
  spectrum_archive_release(&archive);
  registry_release(&registry);
  checkpoint_close(&db);
  return rc;
}
typedef struct {
  int32_t kind;
  uint64_t id;
  unsigned char data[144];
} BindingMember;
static int binding_order(const void *a, const void *b)
{
  const BindingMember *x = a, *y = b;
  if (x->kind != y->kind)
    return x->kind < y->kind ? -1 : 1;
  return x->id == y->id ? 0 : x->id < y->id ? -1 : 1;
}
static int binding_digest(const registry_design_t *design,
			  const spectrum_archive_t *archive,
			  const calibration_input_t *c, size_t nc,
			  calibration_lineage_t *lineage)
{
  static const unsigned char prefix[] = "LQC calibration bindings v1";
  size_t n = archive ? archive->count : registry_count(design);
  int rc = 1;
  if (!n || !nc || n > (SIZE_MAX - sizeof prefix - 64) / 144 ||
      n > SIZE_MAX / sizeof(BindingMember))
    return 1;
  size_t size = sizeof prefix + 64 + n * 144;
  BindingMember *members = calloc(n, sizeof *members);
  unsigned char *bytes = malloc(size);
  if (!members || !bytes)
    goto end;
  double minimum = c[0].task.factor;
  for (size_t i = 1; i < nc; ++i)
    if (c[i].task.factor < minimum)
      minimum = c[i].task.factor;
  for (size_t i = 0; i < n; ++i) {
    registry_entry_t e;
    if (archive)
      e = archive->samples[i].entry;
    else if (registry_get(design, i, &e, sizeof e))
      goto end;
    const execution_task_t *t = &e.item.task;
    int is_mode = t->kind == TASK_LQC;
    if (!is_mode && t->kind != TASK_GR)
      goto end;
    double factor = is_mode ? e.factor : minimum,
	   tol = is_mode ? t->payload.mode.background_tolerance
			 : t->payload.gr.background_tolerance;
    const calibration_input_t *a = NULL;
    for (size_t j = 0; j < nc; ++j)
      if (c[j].task.history == e.history && c[j].task.factor == factor &&
	  c[j].task.tolerance == tol && c[j].setting_id == e.setting_id) {
	if (a)
	  goto end;
	a = c + j;
      }
    if (!a)
      goto end;
    if (is_mode) {
      if (t->payload.mode.field != a->result.bounce_field ||
	  t->payload.mode.wavenumber !=
	      equation_simulation_wavenumber(e.k_mpc,
					     a->result.simulation_pivot) ||
	  e.conformal_duration != a->result.onset_conformal)
	goto end;
    } else if (t->payload.gr.pivot_remaining != a->result.pivot_remaining)
      goto end;
    unsigned char frame[WORKFLOW_IPC_FRAME_BYTES];
    if (provenance_task(t, sizeof *t, frame, sizeof frame))
      goto end;
    BindingMember *m = members + i;
    m->kind = t->kind;
    m->id = t->task_id;
    unsigned char *b = m->data;
    put64(b, a->task_id);
    put64(b + 8, (uint64_t)e.setting_id);
    put64(b + 16, (uint64_t)e.history);
    putdouble(b + 24, factor);
    putdouble(b + 32, e.k_mpc);
    putdouble(b + 40, e.conformal_duration);
    sha256(frame, sizeof frame, b + 48);
    memcpy(b + 80, a->result_sha256, SHA256_HEX_LENGTH);
  }
  qsort(members, n, sizeof *members, binding_order);
  memcpy(bytes, prefix, sizeof prefix);
  memcpy(bytes + sizeof prefix, lineage->source_manifest, SHA256_HEX_LENGTH);
  for (size_t i = 0; i < n; ++i) {
    if (i && !binding_order(members + i - 1, members + i))
      goto end;
    memcpy(bytes + sizeof prefix + 64 + i * 144, members[i].data, 144);
  }
  digest_hex(bytes, size, lineage->bindings);
  rc = 0;
end:
  free(members);
  free(bytes);
  return rc;
}
static void log_lineage(const calibration_lineage_t *l, size_t count)
{
  printf("{\"event\":\"calibration_lineage\",\"source_run\":");
  json_string(l->source_name);
  printf(",\"source_run_id\":%" PRId64
	 ",\"source_calibrations\":%zu,\"source_manifest_sha256\":\"%s\","
	 "\"bindings_sha256\":\"%s\"}\n",
	 l->source_run, count, l->source_manifest, l->bindings);
  fflush(stdout);
}
static void usage(void)
{
  puts("Flow 0.1.57\nUsage:\n flow run [--db "
       "PATH] [--run NAME] [--workers N] "
       "[--until-complete]\n flow cmb --history instant|matter "
       "--factor F --window W [--help]\n flow build-check\n flow "
       "init-db --db NEW_PATH\n flow registry --db PATH [--smoke-only "
       "| --all-modes] [--family background|lqc|gr|modes|all] "
       "[--calibration-run NAME]\n flow checkpoint-smoke --db PATH "
       "--run NAME [--workers N] [--status]\n flow "
       "checkpoint-production --db PATH --run NAME --family "
       "background|modes [--workers N] [--status]\n flow "
       "spectrum --db PATH --run NAME [--construct --history "
       "instant|matter --factor F --window W [--store NAME]] "
       "[--refinement-run CHILD ...]\n flow convergence --db PATH "
       "--run NOMINAL\n flow refine --db PATH --source-run NOMINAL "
       "--family lqc|gr --task-id ID --run CHILD [--plan | --status] "
       "[--workers N]\n flow transfer-check\n flow transfer "
       "--db PATH --run NAME --history instant|matter --factor F --window "
       "W --transfer-id ID [--allow-fixture]\n flow derived-check\n "
       "flow selection-check\n flow background-check\n flow "
       "late-background --hubble H0 --omega-b B --omega-c C --temperature "
       "T --neff N --sum-mnu M [--omk OK --w0 W --wa WA] [--a-min A --nodes N "
       "--points] [--observer-z Z1 --source-z Z2] [--redshift Z] "
       "[--conformal-time ETA_MPC]\n flow "
       "saha-equilibrium --temperature T_K --n-h N_M3 --helium-y Y\n "
       "flow recombination --hubble H0 --omega-b B --omega-c C "
       "--temperature T --neff N --sum-mnu M --helium-y Y [--a-min A "
       "--nodes N --rtol R --points]\n flow derived --db PATH --kind "
       "primordial|angular --name NAME [--points]\n flow "
       "transfer-stored --db PATH --primordial NAME --transfer-id ID "
       "--store NAME [--allow-fixture]\n flow --version\nProduction: "
       "scalar only; worker and batch limits follow available cores.\n"
       "Initialize the database with init-db before starting a run.\n"
       "--calibration-run requires --family lqc, gr or modes "
       "and a complete background-only production run.\nUse explicit --db "
       "database/flow.sqlite3 paths from the project root. Other explicit "
       "paths remain supported.\nResource controls: --workers "
       "(up to detected core count), TASK_TIMEOUT "
       "(default 1800 seconds).");
}
/* All source reads run under the cooperative parent lock. */
static int load_analysis_archive(const char *path, const char *name,
				 spectrum_archive_t *archive)
{
  checkpoint_t *db = NULL;
  registry_design_t *registry = NULL;
  registry_options_t opt = {0};
  opt.families = 7;
  calibration_lineage_t stored = {0}, lineage = {0};
  calibration_input_t *calibrations = NULL;
  size_t nc = 0;
  char error[DIAGNOSTICS_ERROR_BUFFER];
  int rc = 1;
  if (checkpoint_open(path, 1, &db) || checkpoint_lineage(db, name, &stored)) {
    status_error(db, "Analysis lineage");
    goto end;
  }
  if (stored.source_run) {
    if (load_calibrations(path, stored.source_name, &lineage, &calibrations,
			  &nc) ||
	lineage.source_run != stored.source_run ||
	strcmp(lineage.source_manifest, stored.source_manifest)) {
      fprintf(stderr, "Calibration source fingerprint changed\n");
      goto end;
    }
    opt.families = 6;
    if (registry_load_calibrated(path, parent_catalog, &opt, sizeof opt, 1,
				 calibrations, nc, &registry, error,
				 sizeof error)) {
      fprintf(stderr, "%s\n", error);
      goto end;
    }
  } else if (registry_load_production(path, parent_catalog, &opt, sizeof opt, 1,
				      &registry, error, sizeof error)) {
    fprintf(stderr, "%s\n", error);
    goto end;
  }
  if (stored.source_run)
    memcpy(lineage.bindings, stored.bindings, SHA256_HEX_BUFFER);
  if (spectrum_archive_linked(db, name, parent_catalog, registry,
			      stored.source_run ? &lineage : NULL, archive)) {
    status_error(db, "Analysis archive");
    goto end;
  }
  if (stored.source_run) {
    if (binding_digest(NULL, archive, calibrations, nc, &lineage) ||
	strcmp(stored.bindings, lineage.bindings)) {
      fprintf(stderr, "Calibration bindings fingerprint changed\n");
      goto end;
    }
    log_lineage(&lineage, nc);
  }
  rc = 0;
end:
  if (rc)
    spectrum_archive_release(archive);
  free(calibrations);
  registry_release(&registry);
  checkpoint_close(&db);
  return rc;
}
static double screen_change(double a, double b) { return fabs(a / b - 1.); }
/* Registered tolerance comparisons may include differing calibrated inputs. */
static int convergence_report(const spectrum_archive_t *a)
{
  size_t screened = 0, candidates = 0, incomplete = 0;
  for (size_t i = 0; i < a->count; ++i) {
    const spectrum_sample_t *s = a->samples + i;
    const execution_task_t *t = &s->entry.item.task;
    if (s->pending || t->kind == 1)
      continue;
    double q = 0., tol = 0., depth = 0., window = 0.;
    int nt = 0, nd = 0;
    if (t->kind == 2) {
      if (refinement_quadrature(t, &s->result, &q))
	return 1;
      const perturbation_result_t *r = s->result.payload.mode.rows;
      window = screen_change(r[5].power, r[1].power);
    }
    for (size_t j = 0; j < a->count; ++j) {
      const spectrum_sample_t *v = a->samples + j;
      const execution_task_t *u = &v->entry.item.task;
      if (j == i || v->pending || u->kind != t->kind ||
	  v->entry.history != s->entry.history ||
	  v->entry.k_mpc != s->entry.k_mpc)
	continue;
      if (t->kind == 2) {
	if (v->entry.factor != s->entry.factor ||
	    u->payload.mode.sector != t->payload.mode.sector ||
	    v->entry.setting_id == s->entry.setting_id)
	  continue;
	const perturbation_result_t *p = s->result.payload.mode.rows,
				    *r = v->result.payload.mode.rows;
	int tight =
	    t->payload.mode.mode_tolerance < u->payload.mode.mode_tolerance;
	for (size_t k = 0; k < MODE_ROWS; ++k)
	  tol = fmax(tol, tight ? screen_change(r[k].power, p[k].power)
				: screen_change(p[k].power, r[k].power));
	++nt;
      } else if (t->kind == 3) {
	const gr_task_t *p = &t->payload.gr, *r = &u->payload.gr;
	int is_tol =
	    p->depth == r->depth && s->entry.setting_id != v->entry.setting_id;
	int is_depth = s->entry.setting_id == v->entry.setting_id &&
		       (p->depth == 2. * r->depth || r->depth == 2. * p->depth);
	if (!is_tol && !is_depth)
	  continue;
	const gr_result_t *x = s->result.payload.gr.rows,
			  *y = v->result.payload.gr.rows;
	int tight = is_tol ? p->mode_tolerance < r->mode_tolerance
			   : p->depth > r->depth;
	double d = 0.;
	for (size_t k = 0; k < LQC_GR_ROW_COUNT; ++k)
	  d = fmax(
	      d,
	      fmax(tight ? screen_change(y[k].scalar_power, x[k].scalar_power)
			 : screen_change(x[k].scalar_power, y[k].scalar_power),
		   tight
		       ? screen_change(y[k].tensor_power, x[k].tensor_power)
		       : screen_change(x[k].tensor_power, y[k].tensor_power)));
	if (is_tol) {
	  tol = fmax(tol, d);
	  ++nt;
	}
	if (is_depth) {
	  depth = fmax(depth, d);
	  ++nd;
	}
      }
    }
    if (!isfinite(q) || !isfinite(tol) || !isfinite(depth) || !isfinite(window))
      return 1;
    int missing = !nt || (t->kind == 3 && !nd),
	candidate = q > policy_constants.refinement.power ||
		    tol > policy_constants.refinement.power ||
		    depth > policy_constants.refinement.power;
    screened++;
    candidates += (size_t)candidate;
    incomplete += (size_t)missing;
    printf("{\"event\":\"convergence_task\",\"kind\":%d,\"task_"
	   "id\":%" PRIu64 ",\"quadrature_change\":",
	   t->kind, t->task_id);
    if (t->kind == 2)
      printf("%.17g", q);
    else
      printf("null");
    printf(",\"registered_tolerance_change\":");
    if (nt)
      printf("%.17g", tol);
    else
      printf("null");
    printf(",\"depth_change\":");
    if (nd)
      printf("%.17g", depth);
    else
      printf("null");
    printf(",\"window_change\":");
    if (t->kind == 2)
      printf("%.17g", window);
    else
      printf("null");
    printf(",\"missing_comparison\":%s,\"refinement_recommended\":%"
	   "s}\n",
	   missing ? "true" : "false",
	   candidate ? "true"
	   : missing ? "null"
		     : "false");
  }
  printf("{\"event\":\"convergence_end\",\"screened\":%zu,\"candidates\":"
	 "%zu,\"incomplete\":%zu,\"pending\":%zu,\"screen_threshold\":%."
	 "17g,\"workers_started\":0,\"sql_writes\":false}\n",
	 screened, candidates, incomplete, a->count - a->completed,
	 policy_constants.refinement.power);
  return 0;
}
static void refinement_plan_log(const refinement_link_t *link,
				const schedule_item_t *items)
{
  printf("{\"event\":\"refinement_policy\",\"abi\":1,\"power_limit\":%.17g,"
	 "\"objective_limit\":%.17g,\"vacuum_limit\":%.17g,"
	 "\"efolds_limit\":%.17g,\"conformal_limit\":%.17g,"
	 "\"fixed_calibration\":true,\"automatic_promotion\":false}\n",
	 policy_constants.refinement.power,
	 policy_constants.refinement.objective,
	 policy_constants.refinement.vacuum, policy_constants.refinement.efolds,
	 policy_constants.refinement.conformal);
  printf("{\"event\":\"refinement_source\",\"source_run_id\":%" PRId64
	 ",\"kind\":%d,\"task_id\":%" PRIu64
	 ",\"source_result_sha256\":\"%s\",\"source_manifest_sha256\":\"%"
	 "s\"}\n",
	 link->source_run, link->source_kind, link->source_task,
	 link->source_result, link->source_manifest);
  for (size_t i = 0; i < REFINEMENT_STAGE_COUNT; ++i) {
    const execution_task_t *t = &items[i].task;
    int mode = t->kind == 2;
    printf("{\"event\":\"refinement_stage\",\"stage\":%zu,"
	   "\"background_tolerance\":%.17g,\"mode_tolerance\":%."
	   "17g,\"grid_scale\":%d,\"depth\":",
	   i + 1,
	   mode ? t->payload.mode.background_tolerance
		: t->payload.gr.background_tolerance,
	   mode ? t->payload.mode.mode_tolerance : t->payload.gr.mode_tolerance,
	   t->grid_scale);
    if (mode)
      printf("null");
    else
      printf("%.17g", t->payload.gr.depth);
    puts("}");
  }
}
static void print_comparison(size_t from, size_t to,
			     const refinement_metrics_t *m)
{
  printf("{\"event\":\"refinement_comparison\",\"from_stage\":%zu,\"to_"
	 "stage\":%zu,\"power\":%.17g,\"objective\":%.17g,\"vacuum\":%."
	 "17g,\"efolds\":%.17g,\"conformal\":%.17g,\"passed\":%s}\n",
	 from, to, m->power, m->objective, m->vacuum, m->efolds, m->conformal,
	 m->passed ? "true" : "false");
}
static int refinement_report(checkpoint_t *db, int64_t run,
			     const schedule_item_t *items,
			     const execution_task_t *nominal,
			     const execution_result_t *base)
{
  execution_result_t rows[REFINEMENT_STAGE_COUNT];
  unsigned char mask[REFINEMENT_STAGE_COUNT];
  if (checkpoint_refinement_results(db, run, items, REFINEMENT_STAGE_COUNT,
				    rows, mask))
    return status_error(db, "Refinement results");
  int complete = 1, nominal_pass = -1, final_pass = -1, all_adjacent = 1;
  size_t done = 0;
  for (size_t i = 0; i < REFINEMENT_STAGE_COUNT; ++i) {
    if (mask[i]) {
      complete = 0;
      continue;
    }
    ++done;
    refinement_metrics_t m;
    const execution_task_t *t = &items[i].task;
    if (refinement_compare(nominal, base, t, &rows[i], &m))
      return 1;
    print_comparison(0, i + 1, &m);
    if (i == REFINEMENT_STAGE_COUNT - 1)
      nominal_pass = m.passed;
    if (i && !mask[i - 1]) {
      if (refinement_compare(&items[i - 1].task, &rows[i - 1], t, &rows[i], &m))
	return 1;
      print_comparison(i, i + 1, &m);
      if (!m.passed)
	all_adjacent = 0;
      if (i == REFINEMENT_STAGE_COUNT - 1)
	final_pass = m.passed;
    } else if (!i && !m.passed)
      all_adjacent = 0;
  }
  printf("{\"event\":\"refinement_end\",\"completed\":%zu,\"pending\":%"
	 "zu,\"nominal_to_finest_pass\":%s,\"finest_pair_pass\":%s,\"all_"
	 "adjacent_pass\":%s,\"complete\":%s,\"automatic_promotion\":"
	 "false}\n",
	 done, REFINEMENT_STAGE_COUNT - done,
	 nominal_pass < 0 ? "null"
	 : nominal_pass	  ? "true"
			  : "false",
	 final_pass < 0 ? "null"
	 : final_pass	? "true"
			: "false",
	 !complete	? "null"
	 : all_adjacent ? "true"
			: "false",
	 complete ? "true" : "false");
  return 0;
}
/* Historical analysis is read-only and intentionally independent of the
 * current worker binary. It never grants resume permission. */
static int spectrum_cli(int argc, char **argv)
{
  const char *path = NULL, *name = NULL, *store = NULL,
	     *selected[CLI_SELECTIONS_MAX];
  size_t selections = 0;
  int construct = 0, history = -1, has_factor = 0, has_window = 0;
  int convergence = !strcmp(argv[1], "convergence");
  double factor = 0., window = 0.;
  for (int i = 2; i < argc; ++i) {
    if (!strcmp(argv[i], "--db") && !path && i + 1 < argc)
      path = argv[++i];
    else if (!strcmp(argv[i], "--run") && !name && i + 1 < argc)
      name = argv[++i];
    else if (!strcmp(argv[i], "--refinement-run") &&
	     selections < CLI_SELECTIONS_MAX && i + 1 < argc)
      selected[selections++] = argv[++i];
    else if (!strcmp(argv[i], "--construct") && !construct)
      construct = 1;
    else if (!strcmp(argv[i], "--store") && !store && i + 1 < argc)
      store = argv[++i];
    else if (!strcmp(argv[i], "--history") && history < 0 && i + 1 < argc) {
      const char *v = argv[++i];
      history = !strcmp(v, "instant") ? 0 : !strcmp(v, "matter") ? 1 : -1;
      if (history < 0)
	return 2;
    } else if ((!strcmp(argv[i], "--factor") && !has_factor) ||
	       (!strcmp(argv[i], "--window") && !has_window)) {
      int f = !strcmp(argv[i], "--factor");
      if (i + 1 >= argc)
	return 2;
      char *tail;
      errno = 0;
      double v = strtod(argv[++i], &tail);
      if (errno || tail == argv[i] || *tail || !isfinite(v) || v <= 0.)
	return 2;
      if (f) {
	factor = v;
	has_factor = 1;
      } else {
	window = v;
	has_window = 1;
      }
    } else {
      fprintf(stderr, "Invalid spectrum option: %s\n", argv[i]);
      return 2;
    }
  }
  if (!path || !name || !*name || (convergence && (construct || selections)) ||
      (store && !construct) ||
      (construct ? (history < 0 || !has_factor || !has_window)
		 : (history >= 0 || has_factor || has_window))) {
    usage();
    return 2;
  }
  int rc = 1;
  char *dbpath = canonical_db(path), *lp = NULL, *self = NULL,
       error[DIAGNOSTICS_ERROR_BUFFER] = {0}, reader_sha[SHA256_HEX_BUFFER];
  ParentLock lock = NO_LOCK;
  spectrum_archive_t archive = {0};
  spectrum_point_t *points = NULL;
  if (!dbpath || !(lp = suffix_path(dbpath, ".parent.lock")) ||
      (lock = lock_db(lp)) == NO_LOCK) {
    fprintf(stderr, "Cannot resolve database or acquire exclusive "
		    "parent lock\n");
    goto end;
  }
  if (load_analysis_archive(dbpath, name, &archive))
    goto end;
  if (convergence) {
    rc = convergence_report(&archive);
    goto end;
  }
  if (selections) {
    checkpoint_t *db = NULL;
    int bad = checkpoint_open(dbpath, 1, &db);
    for (size_t i = 0; i < selections && !bad; ++i)
      bad =
	  spectrum_select_refinement(db, selected[i], parent_catalog, &archive);
    if (bad)
      status_error(db, "Refinement selection");
    checkpoint_close(&db);
    if (bad)
      goto end;
    for (size_t i = 0; i < archive.count; ++i) {
      const spectrum_sample_t *s = archive.samples + i;
      if (!s->selection.child_run)
	continue;
      printf("{\"event\":\"spectrum_refinement_selection\","
	     "\"kind\":%d,\"task_id\":%" PRIu64 ",\"child_run_id\":%" PRId64
	     ",\"child_run\":",
	     s->entry.item.task.kind, s->entry.item.task.task_id,
	     s->selection.child_run);
      json_string(s->selection.name);
      printf(",\"manifest_sha256\":\"%s\",\"comparisons_"
	     "passed\":7,\"selected_stage\":4,\"preview_"
	     "only\":%s}\n",
	     s->selection.manifest, construct ? "false" : "true");
    }
  }

  self = self_path();
  if (!self || file_hash(self, reader_sha)) {
    fprintf(stderr, "Cannot fingerprint spectrum reader\n");
    goto end;
  }
  printf("{\"event\":\"spectrum_archive\",\"run\":");
  json_string(name);
  printf(",\"run_id\":%" PRId64 ",\"build_id\":%" PRId64
	 ",\"completed\":%zu,\"pending\":%zu,\"design_sha256\":\"%s\","
	 "\"source_sha256\":\"%s\",\"writer_sha256\":\"%s\",\"worker_"
	 "sha256\":\"%s\",\"reader_sha256\":\"%s\",\"reader_source_"
	 "sha256\":\"%s\",\"spectrum_abi\":%d,\"workers_started\":0,"
	 "\"sql_writes\":false}\n",
	 archive.run_id, archive.build_id, archive.completed,
	 archive.count - archive.completed, archive.design, archive.source,
	 archive.parent, archive.worker, reader_sha, provenance_build_source(),
	 spectrum_abi());
  if (construct) {
    spectrum_summary_t summary;
    points = calloc(SPECTRUM_GRID_NODES, sizeof *points);
    if (!points || spectrum_construct(&archive, history, factor, window, points,
				      SPECTRUM_GRID_NODES, &summary, error,
				      sizeof error)) {
      fprintf(stderr, "Spectrum construction refused: %s\n",
	      points ? error : "Allocation failed");
      goto end;
    }
    printf("{\"event\":\"spectrum_design\",\"history\":\"%s\","
	   "\"factor\":%.17g,\"window\":%.17g,\"lower_factor\":%."
	   "17g,\"upper_factor\":%.17g,\"nodes\":%u,\"gr_modes\":%"
	   "zu,\"lqc_modes\":%zu,\"normalization\":%.17g,\"n_s_"
	   "gr\":%.17g,\"r_gr\":%.17g,\"quadrature_change\":%.17g,"
	   "\"tolerance_change\":%.17g,\"depth_change\":%.17g}\n",
	   history ? "matter" : "instant", factor, window, summary.lower_factor,
	   summary.upper_factor, SPECTRUM_GRID_NODES, summary.gr_modes,
	   summary.modes, summary.normalization, summary.tilt,
	   summary.raw_tensor_pivot / summary.raw_scalar_pivot,
	   summary.quadrature_change, summary.tolerance_change,
	   summary.depth_change);
    if (store) {
      derived_primordial_t saved = {0};
      int created = 0;
      if (stopped() ||
	  derived_save_primordial(dbpath, store, name, &archive, history,
				  factor, window, &summary, points, reader_sha,
				  provenance_build_source(), &saved, &created,
				  error, sizeof error, stopped)) {
	fprintf(stderr, "Derived store: %s\n", error);
	derived_primordial_release(&saved);
	goto end;
      }
      printf("{\"event\":\"derived_commit\",\"kind\":"
	     "\"primordial\",\"name\":");
      json_string(saved.name);
      printf(",\"record_sha256\":\"%s\",\"data_sha256\":\"%"
	     "s\",\"dependency_sha256\":\"%s\","
	     "\"dependencies\":%" PRId64 ",\"rows\":%" PRId64
	     ",\"created\":%s,\"sql_writes\":%s}\n",
	     saved.record_sha256, saved.data_sha256, saved.dependency_sha256,
	     saved.dependency_count, saved.node_count,
	     created ? "true" : "false", created ? "true" : "false");
      derived_primordial_release(&saved);
      rc = fflush(stdout) || ferror(stdout) ? 1 : 0;
      goto end;
    }
    for (size_t i = 0; i < SPECTRUM_GRID_NODES; ++i) {
      if (stopped())
	goto end;
      spectrum_point_t *p = &points[i];
      printf("{\"event\":\"spectrum_point\",\"k_mpc\":%.17g,"
	     "\"scalar\":%.17g,\"tensor\":%.17g,\"gr_"
	     "scalar\":%.17g,\"gr_tensor\":%.17g}\n",
	     p->k, p->scalar, p->tensor, p->gr_scalar, p->gr_tensor);
    }
  } else {
    for (size_t i = 0; i < archive.count; ++i) {
      const spectrum_sample_t *s = &archive.samples[i];
      const registry_entry_t *e = &s->entry;
      const execution_task_t *t = &e->item.task;
      if (s->pending)
	continue;
      printf("{\"event\":\"spectrum_task\",\"kind\":%d,"
	     "\"task_id\":%" PRIu64 ",\"rows\":%d,\"result_sha256\":\"%s\"}\n",
	     t->kind, t->task_id, s->result.row_count, s->result_sha256);
      if (t->kind == TASK_LQC)
	for (int j = 0; j < MODE_ROWS; ++j) {
	  const perturbation_result_t *r = &s->result.payload.mode.rows[j];
	  printf("{\"event\":\"lqc_anchor\",\"task_"
		 "id\":%" PRIu64 ",\"history\":\"%s\",\"factor\":%."
		 "17g,\"k_mpc\":%.17g,\"sector\":\"%"
		 "s\",\"background_tolerance\":%."
		 "17g,\"mode_tolerance\":%.17g,"
		 "\"window\":%.17g,\"level\":%d,"
		 "\"raw_power\":%.17g}\n",
		 t->task_id, e->history ? "matter" : "instant", e->factor,
		 e->k_mpc, t->payload.mode.sector ? "scalar" : "tensor",
		 t->payload.mode.background_tolerance,
		 t->payload.mode.mode_tolerance, r->window, r->level, r->power);
	}
      if (t->kind == TASK_GR)
	for (int j = 0; j < LQC_GR_ROW_COUNT; ++j) {
	  const gr_result_t *r = &s->result.payload.gr.rows[j];
	  printf("{\"event\":\"gr_anchor\",\"task_"
		 "id\":%" PRIu64 ",\"history\":\"%s\",\"k_mpc\":%."
		 "17g,\"depth\":%.17g,\"background_"
		 "tolerance\":%.17g,\"mode_"
		 "tolerance\":%.17g,\"freeze\":%."
		 "17g,\"raw_scalar\":%.17g,\"raw_"
		 "tensor\":%.17g}\n",
		 t->task_id, e->history ? "matter" : "instant", e->k_mpc,
		 t->payload.gr.depth, t->payload.gr.background_tolerance,
		 t->payload.gr.mode_tolerance, r->freeze_efolds,
		 r->scalar_power, r->tensor_power);
	}
    }
  }
  puts("{\"event\":\"spectrum_end\",\"passed\":true,\"workers_started\":"
       "0,\"sql_writes\":false}");
  rc = fflush(stdout) || ferror(stdout) ? 1 : 0;
end:
  free(self);
  free(points);
  spectrum_archive_release(&archive);
  unlock_db(lock);
  free(lp);
  free(dbpath);
  return rc;
}
/* This fixture exercises the integration contract, not a Boltzmann
 * solver. Constant integrands make the exact finite-band result analytic. */
static int transfer_check(void)
{
  const cosmology_t c = {accepted_constants.planck_baseline.hubble,
			 accepted_constants.planck_baseline.omega_b,
			 accepted_constants.planck_baseline.omega_c,
			 accepted_constants.planck_baseline.optical_depth,
			 accepted_constants.planck_baseline.neutrino_mass,
			 accepted_constants.planck_baseline.neutrino_number,
			 0.,
			 policy_constants.spectrum.scalar_amplitude,
			 accepted_constants.planck_baseline.temperature};
  double k[5] = {.001, .002, .004, .008, .016}, scores[804] = {0}, log_like,
	 coarse, gaussian;
  const double observed[2] = {3., 7.}, predicted[2] = {1., 3.},
	       lower[4] = {2., 0., 1., 3.};
  transfer_power_t p[5];
  transfer_node_t v[5];
  angular_result_t a;
  for (int i = 0; i < 5; ++i) {
    p[i] = (transfer_power_t){2e-9, 4e-13, 1e-9, 2e-13};
    v[i] = (transfer_node_t){1., -.5, .25, .5, .75};
  }
  if (angular_integrate(&c, sizeof c, 2, k, p, v, 5, &a, sizeof a) ||
      observation_calibration(scores, 804, 1, &log_like) ||
      observation_calibration(scores, 804, 2, &coarse) ||
      observation_gaussian(observed, predicted, lower, 2, &gaussian))
    return 1;
  const double scale = 4. * pi * log(16.);
  double error = fabs(a.lqc_cl.tt / (scale * (2e-9 + 4e-13 * .0625)) - 1.);
  error = fmax(error,
	       fabs(a.lqc_cl.ee / (scale * (2e-9 * .25 + 4e-13 * .25)) - 1.));
  error = fmax(error, fabs(a.lqc_cl.bb / (scale * 4e-13 * .5625) - 1.));
  error =
      fmax(error, fabs(a.lqc_cl.te / (scale * (-1e-9 + 4e-13 * .125)) - 1.));
  error = fmax(error, fabs(a.gr_cl.tt * 2. / a.lqc_cl.tt - 1.));
  double gaussian_error = fabs(gaussian - (-1. - log(6.) - log(2. * pi)));
  int pass = error <= 1e-13 && gaussian_error <= 1e-13 &&
	     fabs(log_like - log(erf(5. / sqrt(2.)))) < 1e-8 &&
	     fabs(log_like - coarse) < 1e-8;
  printf("{\"event\":\"transfer_fixture\",\"synthetic\":true,\"angular_"
	 "abi\":%d,\"max_analytic_relative_error\":%.17g,\"calibration_"
	 "log_integral\":%.17g,\"calibration_stride2\":%.17g,\"gaussian_"
	 "absolute_error\":%.17g,\"workers_started\":0,\"sql_writes\":"
	 "false,\"passed\":%s}\n",
	 angular_abi(), error, log_like, coarse, gaussian_error,
	 pass ? "true" : "false");
  return pass ? 0 : 1;
}
static void angular_json(angular_power_t a)
{
  printf("{\"tt\":%.17g,\"ee\":%.17g,\"bb\":%.17g,\"te\":%.17g}", a.tt, a.ee,
	 a.bb, a.te);
}
static int transfer_cli(int argc, char **argv)
{
  const char *path = NULL, *name = NULL;
  unsigned bank_id = 0;
  int history = -1, has_factor = 0, has_window = 0, allow_fixture = 0;
  double factor = 0., window = 0.;
  for (int i = 2; i < argc; ++i) {
    if (!strcmp(argv[i], "--db") && !path && i + 1 < argc)
      path = argv[++i];
    else if (!strcmp(argv[i], "--run") && !name && i + 1 < argc)
      name = argv[++i];
    else if (!strcmp(argv[i], "--transfer-id") && !bank_id && i + 1 < argc) {
      if (number(argv[++i], 1, 2147483647u, &bank_id))
	return 2;
    } else if (!strcmp(argv[i], "--history") && history < 0 && i + 1 < argc) {
      const char *v = argv[++i];
      history = !strcmp(v, "instant") ? 0 : !strcmp(v, "matter") ? 1 : -1;
      if (history < 0)
	return 2;
    } else if (!strcmp(argv[i], "--allow-fixture") && !allow_fixture)
      allow_fixture = 1;
    else if ((!strcmp(argv[i], "--factor") && !has_factor) ||
	     (!strcmp(argv[i], "--window") && !has_window)) {
      int f = !strcmp(argv[i], "--factor");
      if (i + 1 >= argc)
	return 2;
      char *tail;
      errno = 0;
      double v = strtod(argv[++i], &tail);
      if (errno || tail == argv[i] || *tail || !isfinite(v) || v <= 0.)
	return 2;
      if (f) {
	factor = v;
	has_factor = 1;
      } else {
	window = v;
	has_window = 1;
      }
    } else {
      fprintf(stderr, "Invalid transfer option: %s\n", argv[i]);
      return 2;
    }
  }
  if (!path || !name || !*name || !bank_id || history < 0 || !has_factor ||
      !has_window) {
    usage();
    return 2;
  }
  int rc = 1;
  char *dbpath = canonical_db(path), *lp = NULL, *self = NULL,
       error[DIAGNOSTICS_ERROR_BUFFER] = {0}, reader_sha[SHA256_HEX_BUFFER];
  ParentLock lock = NO_LOCK;
  spectrum_archive_t archive = {0};
  spectrum_point_t *points = NULL;
  transfer_bank_result_t bank = {0};
  spectrum_summary_t summary;
  if (!dbpath || !(lp = suffix_path(dbpath, ".parent.lock")) ||
      (lock = lock_db(lp)) == NO_LOCK) {
    fprintf(stderr, "Cannot resolve database or acquire exclusive "
		    "parent lock\n");
    goto end;
  }
  if (load_analysis_archive(dbpath, name, &archive))
    goto end;
  points = calloc(SPECTRUM_GRID_NODES, sizeof *points);
  if (!points ||
      spectrum_construct(&archive, history, factor, window, points,
			 SPECTRUM_GRID_NODES, &summary, error, sizeof error)) {
    fprintf(stderr, "Transfer refused: %s\n",
	    points ? error : "Allocation failed");
    goto end;
  }
  if (transfer_bank_integrate_cancelable(dbpath, (int64_t)bank_id, points,
					 SPECTRUM_GRID_NODES, &bank, error,
					 sizeof error, stopped)) {
    fprintf(stderr, "Transfer bank: %s\n", error);
    goto end;
  }
  if (!strcmp(bank.origin, "fixture") && !allow_fixture) {
    fprintf(stderr, "Synthetic transfer bank requires --allow-fixture\n");
    goto end;
  }
  self = self_path();
  if (!self || file_hash(self, reader_sha) || stopped())
    goto end;
  printf("{\"event\":\"transfer_design\",\"run\":");
  json_string(name);
  printf(",\"run_id\":%" PRId64 ",\"build_id\":%" PRId64
	 ",\"design_sha256\":\"%s\",\"writer_sha256\":\"%s\",\"worker_"
	 "sha256\":\"%s\",\"reader_sha256\":\"%s\",\"reader_source_"
	 "sha256\":\"%s\",\"primordial_sha256\":\"%s\",\"bank_sha256\":"
	 "\"%s\",\"transfer_id\":%" PRId64 ",\"origin\":\"%s\",\"producer\":",
	 archive.run_id, archive.build_id, archive.design, archive.parent,
	 archive.worker, reader_sha, provenance_build_source(),
	 bank.primordial_sha256, bank.bank_sha256, bank.transfer_id,
	 bank.origin);
  json_string(bank.producer);
  printf(",\"provider_source_sha256\":\"%s\",\"history\":\"%s\",\"factor\":%"
	 ".17g,\"window\":%.17g,\"ell_max\":%d,\"k_nodes\":%zu,\"k_min\":%."
	 "17g,\"k_max\":%.17g,\"normalization\":%.17g,\"angular_abi\":%d,"
	 "\"bank_abi\":%d,\"convention\":\"fractional-total-tensor-v1\","
	 "\"lensed\":false,\"finite_band\":true,\"observational_ready\":"
	 "false,\"workers_started\":0,\"sql_writes\":false}\n",
	 bank.source_sha256, history ? "matter" : "instant", factor, window,
	 bank.ell_max, bank.nodes, bank.k_min, bank.k_max,
	 summary.normalization, angular_abi(), transfer_bank_abi());
  const cosmology_t *c = &bank.cosmology;
  printf("{\"event\":\"transfer_cosmology\",\"hubble\":%.17g,\"baryon_"
	 "density\":%.17g,\"dark_matter_density\":%.17g,\"optical_"
	 "depth\":%.17g,\"neutrino_mass\":%.17g,\"neutrino_number\":%."
	 "17g,\"curvature\":%.17g,\"scalar_amplitude\":%.17g,"
	 "\"temperature\":%.17g}\n",
	 c->hubble, c->baryon_density, c->dark_matter_density, c->optical_depth,
	 c->neutrino_mass, c->neutrino_number, c->curvature,
	 c->scalar_amplitude, c->temperature);
  for (int l = 2; l <= bank.ell_max; ++l) {
    if (stopped())
      goto end;
    angular_result_t *a = bank.rows + l - 2;
    printf("{\"event\":\"angular_power\",\"ell\":%d,\"lqc_cl\":", l);
    angular_json(a->lqc_cl);
    printf(",\"gr_cl\":");
    angular_json(a->gr_cl);
    printf(",\"lqc_dl\":");
    angular_json(a->lqc_dl);
    printf(",\"gr_dl\":");
    angular_json(a->gr_dl);
    printf(",\"lqc_grid_change\":%.17g,\"gr_grid_change\":%.17g,"
	   "\"model_change\":%.17g}\n",
	   a->grid_change, a->gr_grid_change, a->model_change);
  }
  printf("{\"event\":\"transfer_end\",\"computed\":true,\"multipoles\":%d,"
	 "\"max_grid_change\":%.17g,\"grid_screen_limit\":%.17g,\"grid_"
	 "screen_pass\":%s,\"tail_error_qualified\":false,\"observational_"
	 "ready\":false,\"workers_started\":0,\"sql_writes\":false}\n",
	 bank.ell_max - 1, bank.max_grid_change,
	 policy_constants.spectrum.angular_grid_change,
	 bank.max_grid_change <= policy_constants.spectrum.angular_grid_change
	     ? "true"
	     : "false");
  rc = fflush(stdout) || ferror(stdout) ? 1 : 0;
end:
  free(self);
  free(points);
  transfer_bank_release(&bank);
  spectrum_archive_release(&archive);
  unlock_db(lock);
  free(lp);
  free(dbpath);
  return rc;
}

/* All source reads and derived writes use the same parent lock. */
static int derived_source(const char *path, derived_primordial_t *p)
{
  spectrum_archive_t archive = {0};
  int rc =
      load_analysis_archive(path, p->source_run, &archive) ||
      derived_restore_selection(path, p->name, p->catalog_sha256, &archive) ||
      derived_verify_source(p, &archive);
  spectrum_archive_release(&archive);
  if (rc)
    fprintf(stderr, "Derived primordial source lineage no longer matches\n");
  return rc;
}
static void stored_primordial_json(const derived_primordial_t *p)
{
  printf("{\"event\":\"derived_primordial\",\"name\":");
  json_string(p->name);
  printf(",\"source_run\":");
  json_string(p->source_run);
  printf(",\"writer_system\":");
  json_string(p->writer_system);
  printf(",\"catalog_sha256\":\"%s\"", p->catalog_sha256);
  printf(",\"run_id\":%" PRId64
	 ",\"record_sha256\":\"%s\",\"data_sha256\":\"%s\",\"dependency_"
	 "sha256\":\"%s\",\"design_sha256\":\"%s\",\"writer_sha256\":\"%"
	 "s\",\"worker_sha256\":\"%s\",\"writer_source_sha256\":\"%s\","
	 "\"reader_sha256\":\"%s\",\"reader_source_sha256\":\"%s\","
	 "\"spectrum_abi\":%" PRId64
	 ",\"history\":\"%s\",\"factor\":%.17g,\"window\":%.17g,\"lower_"
	 "factor\":%.17g,\"upper_factor\":%.17g,\"normalization\":%.17g,"
	 "\"n_s_gr\":%.17g,\"r_gr\":%.17g,\"quadrature_change\":%.17g,"
	 "\"tolerance_change\":%.17g,\"depth_change\":%.17g,\"rows\":"
	 "%" PRId64 ",\"dependencies\":%" PRId64
	 ",\"source_verified\":true,\"observational_ready\":false}\n",
	 p->run_id, p->record_sha256, p->data_sha256, p->dependency_sha256,
	 p->design_sha256, p->writer_sha256, p->worker_sha256,
	 p->writer_source_sha256, p->reader_sha256, p->reader_source_sha256,
	 p->spectrum_abi, p->history ? "matter" : "instant", p->factor,
	 p->window, p->lower_factor, p->upper_factor, p->normalization, p->tilt,
	 p->raw_tensor_pivot / p->raw_scalar_pivot, p->quadrature_change,
	 p->tolerance_change, p->depth_change, p->node_count,
	 p->dependency_count);
}
static void stored_angular_json(const derived_angular_t *a)
{
  printf("{\"event\":\"derived_angular\",\"name\":");
  json_string(a->name);
  printf(",\"primordial_name\":");
  json_string(a->primordial_name);
  printf(",\"record_sha256\":\"%s\",\"data_sha256\":\"%s\",\"primordial_"
	 "record_sha256\":\"%s\",\"primordial_data_sha256\":\"%s\","
	 "\"bank_sha256\":\"%s\",\"transfer_id\":%" PRId64
	 ",\"origin\":\"%s\",\"producer\":",
	 a->record_sha256, a->data_sha256, a->primordial_record_sha256,
	 a->primordial_data_sha256, a->bank_sha256, a->transfer_id, a->origin);
  json_string(a->producer);
  printf(",\"provider_source_sha256\":\"%s\",\"reader_sha256\":\"%s\","
	 "\"reader_source_sha256\":\"%s\",\"angular_abi\":%" PRId64
	 ",\"bank_abi\":%" PRId64 ",\"ell_max\":%" PRId64
	 ",\"k_nodes\":%" PRId64
	 ",\"k_min\":%.17g,\"k_max\":%.17g,\"max_grid_change\":%.17g,"
	 "\"grid_screen_pass\":%s,\"lensed\":false,\"finite_band\":true,"
	 "\"observational_ready\":false}\n",
	 a->provider_source_sha256, a->reader_sha256, a->reader_source_sha256,
	 a->angular_abi, a->bank_abi, a->ell_max, a->node_count, a->k_min,
	 a->k_max, a->max_grid_change,
	 a->max_grid_change <= policy_constants.spectrum.angular_grid_change
	     ? "true"
	     : "false");
  printf("{\"event\":\"transfer_cosmology\",\"hubble\":%.17g,\"baryon_"
	 "density\":%.17g,\"dark_matter_density\":%.17g,\"optical_"
	 "depth\":%.17g,\"neutrino_mass\":%.17g,\"neutrino_number\":%."
	 "17g,\"curvature\":%.17g,\"scalar_amplitude\":%.17g,"
	 "\"temperature\":%.17g}\n",
	 a->hubble, a->baryon_density, a->dark_matter_density, a->optical_depth,
	 a->neutrino_mass, a->neutrino_number, a->curvature,
	 a->scalar_amplitude, a->temperature);
}
static int derived_cli(int argc, char **argv)
{
  const char *path = NULL, *name = NULL, *kind = NULL, *prim = NULL;
  unsigned bank_id = 0;
  int points = 0, allow_fixture = 0,
      transfer = !strcmp(argv[1], "transfer-stored");
  for (int i = 2; i < argc; ++i) {
    if (!strcmp(argv[i], "--db") && !path && i + 1 < argc)
      path = argv[++i];
    else if (!strcmp(argv[i], transfer ? "--store" : "--name") && !name &&
	     i + 1 < argc)
      name = argv[++i];
    else if (!transfer && !strcmp(argv[i], "--kind") && !kind && i + 1 < argc)
      kind = argv[++i];
    else if (!transfer && !strcmp(argv[i], "--points") && !points)
      points = 1;
    else if (transfer && !strcmp(argv[i], "--primordial") && !prim &&
	     i + 1 < argc)
      prim = argv[++i];
    else if (transfer && !strcmp(argv[i], "--transfer-id") && !bank_id &&
	     i + 1 < argc) {
      if (number(argv[++i], 1, 2147483647u, &bank_id))
	return 2;
    } else if (transfer && !strcmp(argv[i], "--allow-fixture") &&
	       !allow_fixture)
      allow_fixture = 1;
    else {
      fprintf(stderr, "Invalid derived option: %s\n", argv[i]);
      return 2;
    }
  }
  if (!path || !name || !*name ||
      (transfer ? (!prim || !bank_id)
		: (!kind ||
		   (strcmp(kind, "primordial") && strcmp(kind, "angular"))))) {
    usage();
    return 2;
  }
  int rc = 1, created = 0;
  char *dbpath = canonical_db(path), *lp = NULL, *self = NULL,
       error[DIAGNOSTICS_ERROR_BUFFER] = {0}, reader_sha[SHA256_HEX_BUFFER];
  ParentLock lock = NO_LOCK;
  derived_primordial_t p = {0};
  derived_angular_t a = {0};
  transfer_bank_result_t bank = {0};
  if (!dbpath || !(lp = suffix_path(dbpath, ".parent.lock")) ||
      (lock = lock_db(lp)) == NO_LOCK) {
    fprintf(stderr, "Cannot resolve database or acquire exclusive "
		    "parent lock\n");
    goto end;
  }
  if (!transfer && !strcmp(kind, "angular")) {
    if (derived_load_angular(dbpath, name, &a, error, sizeof error)) {
      fprintf(stderr, "Derived read: %s\n", error);
      goto end;
    }
    prim = a.primordial_name;
  }
  if (derived_load_primordial(dbpath, prim ? prim : name, &p, error,
			      sizeof error)) {
    fprintf(stderr, "Derived read: %s\n", error);
    goto end;
  }
  if (derived_source(dbpath, &p) || stopped())
    goto end;
  if (transfer) {
    if (transfer_bank_integrate_cancelable(dbpath, (int64_t)bank_id, p.rows,
					   (size_t)p.node_count, &bank, error,
					   sizeof error, stopped)) {
      fprintf(stderr, "Transfer bank: %s\n", error);
      goto end;
    }
    if (!strcmp(bank.origin, "fixture") && !allow_fixture) {
      fprintf(stderr, "Synthetic transfer bank requires "
		      "--allow-fixture\n");
      goto end;
    }
    self = self_path();
    if (!self || file_hash(self, reader_sha) || stopped())
      goto end;
    if (derived_save_angular(dbpath, name, &p, &bank, reader_sha,
			     provenance_build_source(), &a, &created, error,
			     sizeof error, stopped)) {
      fprintf(stderr, "Derived store: %s\n", error);
      goto end;
    }
    stored_primordial_json(&p);
    stored_angular_json(&a);
    printf("{\"event\":\"derived_commit\",\"kind\":\"angular\","
	   "\"name\":");
    json_string(a.name);
    printf(",\"record_sha256\":\"%s\",\"rows\":%" PRId64
	   ",\"created\":%s,\"sql_writes\":%s}\n",
	   a.record_sha256, a.ell_max - 1, created ? "true" : "false",
	   created ? "true" : "false");
  } else {
    if (a.rows) {
      stored_primordial_json(&p);
      stored_angular_json(&a);
      if (points)
	for (int l = 2; l <= a.ell_max; ++l) {
	  if (stopped())
	    goto end;
	  const angular_result_t *r = a.rows + l - 2;
	  printf("{\"event\":\"angular_power\","
		 "\"ell\":%d,\"lqc_cl\":",
		 l);
	  angular_json(r->lqc_cl);
	  printf(",\"gr_cl\":");
	  angular_json(r->gr_cl);
	  printf(",\"lqc_dl\":");
	  angular_json(r->lqc_dl);
	  printf(",\"gr_dl\":");
	  angular_json(r->gr_dl);
	  printf(",\"lqc_grid_change\":%.17g,"
		 "\"gr_grid_change\":%.17g,"
		 "\"model_change\":%.17g}\n",
		 r->grid_change, r->gr_grid_change, r->model_change);
	}
    } else {
      stored_primordial_json(&p);
      if (points)
	for (size_t i = 0; i < (size_t)p.node_count; ++i) {
	  if (stopped())
	    goto end;
	  const spectrum_point_t *r = p.rows + i;
	  printf("{\"event\":\"spectrum_point\",\"k_"
		 "mpc\":%.17g,\"scalar\":%.17g,"
		 "\"tensor\":%.17g,\"gr_scalar\":%."
		 "17g,\"gr_tensor\":%.17g}\n",
		 r->k, r->scalar, r->tensor, r->gr_scalar, r->gr_tensor);
	}
    }
  }
  printf("{\"event\":\"derived_end\",\"passed\":true,\"source_verified\":"
	 "true,\"bank_revalidated\":%s,\"reconstructed\":false,\"workers_"
	 "started\":0,\"sql_writes\":%s,\"observational_ready\":false}\n",
	 transfer ? "true" : "false", created ? "true" : "false");
  rc = fflush(stdout) || ferror(stdout) ? 1 : 0;
end:
  derived_primordial_release(&p);
  derived_angular_release(&a);
  transfer_bank_release(&bank);
  free(self);
  unlock_db(lock);
  free(lp);
  free(dbpath);
  return rc;
}

/* Standalone bounded diagnostic calculation; no database or workers. */
static int late_check_cli(void)
{
  double err, terr, merr;
  int rc = late_check(&err, &terr, &merr);
  printf("{\"event\":\"late_background_fixture\",\"synthetic\":true,\"late_"
	 "abi\":%d,\"max_analytic_relative_error\":%.17g,\"max_thermo_"
	 "relative_error\":%.17g,\"max_massive_limit_relative_error\":%.17g,"
	 "\"workers_started\":0,\"sql_writes\":false,\"passed\":%s}\n",
	 late_abi(), err, terr, merr, rc ? "false" : "true");
  return rc;
}
static int late_cli(int argc, char **argv)
{
  late_cosmology_t c = {0};
  unsigned nodes = 2001, seen = 0;
  double amin = 1e-8, omk = 0., w0 = -1., wa = 0.;
  double observer_z = 0., source_z = 0.;
  camb_background_interval_t separation;
  double redshift = 0.;
  double conformal_time = 0., time_redshift = 0.;
  camb_background_distances_t distances;
  int points = 0;
  const char *names[] = {"--hubble",	 "--omega-b",
			 "--omega-c",	 "--temperature",
			 "--neff",	 "--sum-mnu",
			 "--a-min",	 "--omk",
			 "--w0",	 "--wa",
			 "--observer-z", "--source-z",
			 "--redshift",	 "--conformal-time",
			 "--nodes"};
  double *values[] = {&c.hubble,   &c.omega_b,
		      &c.omega_c,  &c.temperature,
		      &c.neff,	   &c.sum_mnu,
		      &amin,	   &omk,
		      &w0,	   &wa,
		      &observer_z, &source_z,
		      &redshift,   &conformal_time};
  const int node_option = (int)(sizeof names / sizeof names[0]) - 1;
  const unsigned distance_options =
      (1u << (node_option - 4)) | (1u << (node_option - 3));
  const unsigned redshift_option = 1u << (node_option - 2);
  const unsigned conformal_time_option = 1u << (node_option - 1);
  for (int i = 2; i < argc; ++i) {
    if (!strcmp(argv[i], "--points")) {
      if (points)
	return 2;
      points = 1;
      continue;
    }
    int j;
    for (j = 0; j <= node_option; ++j)
      if (!strcmp(argv[i], names[j]))
	break;
    if (j > node_option || i + 1 >= argc || (seen & (1u << j)))
      return 2;
    seen |= 1u << j;
    if (j == node_option) {
      if (number(argv[++i], 2, LATE_BG_MAX_NODES, &nodes))
	return 2;
    } else {
      char *tail;
      errno = 0;
      const char *v = argv[++i];
      double x = strtod(v, &tail);
      if (errno || tail == v || *tail || !isfinite(x))
	return 2;
      *values[j] = x;
    }
  }
  unsigned distance_selected = seen & distance_options;
  if ((seen & 63u) != 63u || !isfinite(amin) || amin < 1e-12 || amin >= 1. ||
      (distance_selected && distance_selected != distance_options)) {
    usage();
    return 2;
  }
  if (distance_selected && camb_background_interval(&c, omk, w0, wa, observer_z,
						    source_z, &separation))
    return 2;
  if ((seen & redshift_option) &&
      camb_background_distances(&c, omk, w0, wa, redshift, &distances))
    return 2;
  if ((seen & conformal_time_option) &&
      camb_redshift_at_conformal_time(&c, omk, w0, wa, conformal_time,
				      &time_redshift))
    return 2;
  double *a = calloc(nodes, sizeof *a);
  late_point_t *p = calloc(nodes, sizeof *p);
  late_summary_t s;
  int rc = 1;
  if (!a || !p)
    goto end;
  for (unsigned i = 0; i < nodes; ++i)
    a[i] = exp(log(amin) * (1. - (double)i / (nodes - 1)));
  a[0] = amin;
  a[nodes - 1] = 1.;
  if (camb_late_background_curved(&c, omk, w0, wa, a, nodes, &s, p) ||
      stopped()) {
    fprintf(stderr, "Invalid or unresolved late cosmological background\n");
    goto end;
  }
  printf("{\"event\":\"late_background\",\"late_abi\":%d,\"model\":\"%s-"
	 "single-massive-thermal-neutrino\",\"omk\":%.17g,\"w0\":%.17g,\"wa\":%"
	 ".17g,\"hubble\":%.17g,\"omega_"
	 "b\":%.17g,\"omega_c\":%.17g,\"temperature\":%.17g,\"neff\":%.17g,"
	 "\"sum_mnu_ev\":%.17g,\"omega_gamma\":%.17g,\"omega_nu_massless\":%"
	 ".17g,\"omega_nu_massive_today\":%.17g,\"omega_lambda\":%.17g,"
	 "\"eta_today_mpc\":%.17g,\"age_gyr\":%.17g,\"nodes\":%u,\"a_min\":%"
	 ".17g,\"physical_recombination\":false,\"transfer_ready\":false,"
	 "\"workers_started\":0,\"sql_writes\":false}\n",
	 late_abi(),
	 omk == 0. && w0 == -1. && wa == 0. ? "flat-lambda"
	 : omk == 0.			    ? "flat-cpl"
					    : "curved-cpl",
	 omk, w0, wa, c.hubble, c.omega_b, c.omega_c, c.temperature, c.neff,
	 c.sum_mnu, s.omega_gamma, s.omega_nu_massless,
	 s.omega_nu_massive_today, s.omega_lambda, p[nodes - 1].eta,
	 p[nodes - 1].age_gyr, nodes, amin);
  if (distance_selected)
    printf("{\"event\":\"late_background_distance\",\"observer_z\":%.17g,"
	   "\"source_z\":%.17g,\"angular_distance_mpc\":%.17g,"
	   "\"conformal_interval_mpc\":%.17g,\"elapsed_gyr\":%.17g}\n",
	   observer_z, source_z, separation.angular_diameter_mpc,
	   separation.conformal_time_mpc, separation.elapsed_gyr);
  if (seen & redshift_option)
    printf("{\"event\":\"late_background_redshift\",\"z\":%.17g,"
	   "\"hubble_km_s_mpc\":%.17g,\"radial_mpc\":%.17g,"
	   "\"transverse_mpc\":%.17g,\"angular_distance_mpc\":%.17g,"
	   "\"luminosity_distance_mpc\":%.17g,\"bao_volume_mpc\":%.17g,"
	   "\"conformal_time_mpc\":%.17g,\"age_gyr\":%.17g,"
	   "\"sound_horizon_mpc\":%.17g}\n",
	   redshift, distances.hubble_km_s_mpc, distances.radial_mpc,
	   distances.transverse_mpc, distances.angular_diameter_mpc,
	   distances.luminosity_mpc, distances.bao_volume_mpc,
	   distances.conformal_time_mpc, distances.age_gyr,
	   distances.sound_horizon_mpc);
  if (seen & conformal_time_option)
    printf("{\"event\":\"late_background_conformal_time\","
	   "\"conformal_time_mpc\":%.17g,\"z\":%.17g}\n",
	   conformal_time, time_redshift);
  if (points)
    for (unsigned i = 0; i < nodes; ++i) {
      if (stopped())
	goto end;
      const late_point_t *r = p + i;
      printf("{\"event\":\"late_background_point\",\"a\":%."
	     "17g,\"hubble\":%.17g,\"conformal_hubble_mpc_"
	     "inv\":%.17g,\"eta_mpc\":%.17g,\"age_gyr\":%."
	     "17g,\"sound_horizon_mpc\":%.17g,\"chi_mpc\":%."
	     "17g,\"angular_distance_mpc\":%.17g,\"rho_"
	     "gamma\":%.17g,\"rho_b\":%.17g,\"rho_c\":%.17g,"
	     "\"rho_nu\":%.17g,\"p_nu\":%.17g,\"rho_lambda\":"
	     "%.17g,\"sound_speed_over_c\":%.17g}\n",
	     r->a, r->hubble, r->conformal_hubble, r->eta, r->age_gyr,
	     r->sound_horizon, r->chi, r->angular_distance, r->rho_gamma,
	     r->rho_b, r->rho_c, r->rho_nu, r->p_nu, r->rho_lambda,
	     r->sound_speed_over_c);
    }
  printf("{\"event\":\"late_background_end\",\"passed\":true,\"workers_"
	 "started\":0,\"sql_writes\":false}\n");
  rc = fflush(stdout) || ferror(stdout) ? 1 : 0;
end:
  free(a);
  free(p);
  return rc;
}

static int recombination_cli(int argc, char **argv)
{
  late_cosmology_t c = {0};
  double y = 0., amin = 1e-4, omk = 0., w0 = -1., wa = 0.,
	 rtol = policy_constants.recombination.default_rtol;
  unsigned nodes = 12001, seen = 0;
  const char *names[] = {
      "--hubble",  "--omega-b",	 "--omega-c", "--temperature", "--neff",
      "--sum-mnu", "--helium-y", "--a-min",   "--rtol",	       "--omk",
      "--w0",	   "--wa",	 "--nodes",
  };
  double *values[] = {
      &c.hubble, &c.omega_b, &c.omega_c, &c.temperature, &c.neff, &c.sum_mnu,
      &y,	 &amin,	     &rtol,	 &omk,		 &w0,	  &wa,
  };
  const size_t number_options = sizeof values / sizeof values[0];
  thermo_point_t *history;
  recombination_species_t *species = NULL;
  double *a;
  size_t peak = 0;
  int points = 0, rc = 1;

  for (int i = 2; i < argc; ++i) {
    size_t j;
    char *end;
    const char *value;

    if (!strcmp(argv[i], "--points") && !points) {
      points = 1;
      continue;
    }
    for (j = 0; j <= number_options; ++j)
      if (!strcmp(argv[i], names[j]))
	break;
    if (j > number_options || i + 1 == argc || (seen & (1u << j)))
      return 2;
    seen |= 1u << j;
    value = argv[++i];
    if (j == number_options) {
      if (number(value, 2, LATE_BG_MAX_NODES, &nodes))
	return 2;
      continue;
    }
    errno = 0;
    *values[j] = strtod(value, &end);
    if (errno || end == value || *end || !isfinite(*values[j]))
      return 2;
  }
  if ((seen & 127u) != 127u ||
      amin < policy_constants.late_grid.minimum_scale_factor || amin >= 1. ||
      !(y >= 0. && y <= .5) ||
      !(rtol >= policy_constants.recombination.min_rtol &&
	rtol <= policy_constants.recombination.max_rtol)) {
    usage();
    return 2;
  }

  a = calloc(nodes, sizeof *a);
  history = calloc(nodes, sizeof *history);
  if (points)
    species = calloc(nodes, sizeof *species);
  if (!a || !history || (points && !species))
    goto out_free;
  for (size_t i = 0; i < nodes; ++i)
    a[i] = exp(log(amin) * (1. - (double)i / (nodes - 1)));
  a[0] = amin;
  a[nodes - 1] = 1.;
  if (camb_recombination_curved(&c, omk, w0, wa, y, a, nodes, rtol, history,
				species) ||
      stopped()) {
    fputs("Recombination history failed validation or integration\n", stderr);
    goto out_free;
  }
  for (size_t i = 1; i < nodes; ++i)
    if (history[i].visibility_mpc_inv > history[peak].visibility_mpc_inv)
      peak = i;
  printf("{\"event\":\"recombination\",\"model\":\"peebles-h-kinetic-hei\","
	 "\"hubble\":%.17g,\"omega_b\":%.17g,\"omega_c\":%.17g,"
	 "\"temperature_k\":%.17g,\"neff\":%.17g,\"sum_mnu_ev\":%.17g,"
	 "\"omk\":%.17g,\"w0\":%.17g,\"wa\":%.17g,\"helium_mass_fraction\":%."
	 "17g,\"a_min\":%.17g,\"nodes\":%u,"
	 "\"rtol\":%.17g,\"sampled_peak_z\":%.17g,"
	 "\"sampled_peak_visibility_mpc_inv\":%.17g,"
	 "\"xe_today\":%.17g,\"temperature_today_k\":%.17g,"
	 "\"reionization\":false,\"workers_started\":0,\"sql_writes\":false}"
	 "\n",
	 c.hubble, c.omega_b, c.omega_c, c.temperature, c.neff, c.sum_mnu, omk,
	 w0, wa, y, amin, nodes, rtol, equation_redshift(a[peak]),
	 history[peak].visibility_mpc_inv, history[nodes - 1].xe,
	 history[nodes - 1].baryon_temperature);
  for (size_t i = 0; points && i < nodes; ++i) {
    const thermo_point_t *p = history + i;

    if (stopped())
      goto out_free;
    printf("{\"event\":\"recombination_point\",\"a\":%.17g,"
	   "\"z\":%.17g,\"xe\":%.17g,\"temperature_k\":%.17g,"
	   "\"h_ii\":%.17g,\"he_ii\":%.17g,\"he_iii\":%.17g,"
	   "\"electron_density_m3\":%.17g,\"opacity_mpc_inv\":%.17g,"
	   "\"tau\":%.17g,\"transmission\":%.17g,"
	   "\"visibility_mpc_inv\":%.17g}\n",
	   p->a, equation_redshift(p->a), p->xe, p->baryon_temperature,
	   species[i].h_ii, species[i].he_ii, species[i].he_iii,
	   p->electron_density_m3, p->opacity_mpc_inv, p->tau, p->transmission,
	   p->visibility_mpc_inv);
  }
  rc = fflush(stdout) || ferror(stdout) ? 1 : 0;
out_free:
  free(species);
  free(history);
  free(a);
  return rc;
}

static int saha_cli(int argc, char **argv)
{
  const char *options[] = {"--temperature", "--n-h", "--helium-y"};
  double inputs[3];
  unsigned seen = 0;
  saha_state_t state;

  if (argc != 8) {
    usage();
    return 2;
  }
  for (int i = 2; i < argc; i += 2) {
    char *end;
    unsigned j;

    for (j = 0; j < 3; ++j)
      if (!strcmp(argv[i], options[j]))
	break;
    if (j == 3 || (seen & (1u << j)))
      return 2;
    seen |= 1u << j;
    errno = 0;
    inputs[j] = strtod(argv[i + 1], &end);
    if (errno || end == argv[i + 1] || *end || !isfinite(inputs[j]))
      return 2;
  }
  if (saha_equilibrium(inputs[0], inputs[1], inputs[2], &state)) {
    fputs("Saha equilibrium requires positive T and n_H and 0 <= Y "
	  "< 1\n",
	  stderr);
    return 2;
  }
  printf("{\"event\":\"saha_equilibrium\",\"model\":\"ground-state-h-he\","
	 "\"temperature_k\":%.17g,\"hydrogen_density_m3\":%.17g,"
	 "\"helium_mass_fraction\":%.17g,\"xe\":%.17g,"
	 "\"h_i\":%.17g,\"h_ii\":%.17g,\"he_i\":%.17g,"
	 "\"he_ii\":%.17g,\"he_iii\":%.17g,"
	 "\"workers_started\":0,\"sql_writes\":false}\n",
	 inputs[0], inputs[1], inputs[2], state.xe, state.h_i, state.h_ii,
	 state.he_i, state.he_ii, state.he_iii);
  return fflush(stdout) || ferror(stdout) ? 1 : 0;
}

/* Inspect the installed executable pair without starting a worker or opening
 * SQL. */
static int build_check_cli(void)
{
  char parent_sha[SHA256_HEX_BUFFER] = {0}, worker_sha[SHA256_HEX_BUFFER] = {0};
  char *self = self_path();
  char *worker = self ? sibling_worker(self) : NULL;
  const char *source = provenance_build_source();
  int bad = !self || !worker || file_hash(self, parent_sha) ||
	    file_hash(worker, worker_sha) ||
	    strcmp(worker_sha, parent_worker_sha) ||
	    strlen(source) != SHA256_HEX_LENGTH ||
	    strspn(source, "0123456789abcdef") != SHA256_HEX_LENGTH ||
	    strcmp(source, parent_handshake) || vacuum_simd_width() != 1;
  printf("{\"event\":\"build_check\",\"version\":\"0.1.57\","
	 "\"parent_sha256\":\"%s\",\"worker_sha256\":\"%s\","
	 "\"source_sha256\":\"%s\",\"catalog_sha256\":\"%s\","
	 "\"sqlite_version\":\"%s\",\"simd_width\":%d,"
	 "\"workers_started\":0,\"sql_writes\":false,\"passed\":%s}\n",
	 parent_sha, worker_sha, source, parent_catalog,
	 checkpoint_sqlite_version(), vacuum_simd_width(),
	 bad ? "false" : "true");
  free(worker);
  free(self);
  return bad;
}
static int input_double(const char *s, double *out)
{
  char *tail;

  errno = 0;
  *out = strtod(s, &tail);
  return errno || tail == s || *tail || !isfinite(*out);
}

static int current_pair(char **self, char **worker,
			char parent_sha[SHA256_HEX_BUFFER],
			char worker_sha[SHA256_HEX_BUFFER])
{
  *self = self_path();
  *worker = *self ? sibling_worker(*self) : NULL;
  return !*worker || file_hash(*self, parent_sha) ||
	 file_hash(*worker, worker_sha) ||
	 strcmp(worker_sha, parent_worker_sha);
}

static int init_database(const char *path)
{
  char error[DIAGNOSTICS_ERROR_BUFFER];

  if (registry_init(path, parent_catalog, error, sizeof error)) {
    fprintf(stderr, "Registry initialization: %s\n", error);
    return 1;
  }
  printf("{\"event\":\"registry_initialized\",\"profile\":\"production\","
	 "\"background\":%d,\"modes\":%d,\"gr\":%d,\"physical_modes\":%d,"
	 "\"workers_started\":0,\"sql_writes\":true,\"passed\":true}"
	 "\n",
	 REGISTRY_EXPECTED_BACKGROUNDS, REGISTRY_EXPECTED_MODE_TASKS,
	 REGISTRY_EXPECTED_GR_TASKS, GR_MODE_COUNT);
  return 0;
}

static int init_cli(int argc, char **argv)
{
  if (argc != 4 || strcmp(argv[2], "--db") || !argv[3][0])
    return 2;
  return init_database(argv[3]);
}

static int checkpoint_command(int argc, char **argv, size_t *advanced,
			      int *complete)
{
  int refining = argc > 1 && !strcmp(argv[1], "refine");
  int registry = argc > 1 && !strcmp(argv[1], "registry"),
      production =
	  refining || (argc > 1 && !strcmp(argv[1], "checkpoint-production"));
  int checkpoint =
      production || (argc > 1 && !strcmp(argv[1], "checkpoint-smoke"));
  const char *path = NULL, *name = NULL, *calibration_run = NULL,
	     *source_run = NULL;
  unsigned families = 7, target_id = 0, workers = 0;
  int readonly = 0, smoke = 0, all = 0, family_set = 0, plan_only = 0;
  if (advanced)
    *advanced = 0;
  if (complete)
    *complete = 0;
  if (!registry && !checkpoint) {
    usage();
    return 2;
  }
  for (int i = 2; i < argc; ++i) {
    if (!strcmp(argv[i], "--db") && !path && i + 1 < argc)
      path = argv[++i];
    else if (checkpoint && !strcmp(argv[i], "--run") && !name && i + 1 < argc)
      name = argv[++i];
    else if (checkpoint && !strcmp(argv[i], "--status") && !readonly)
      readonly = 1;
    else if (checkpoint && !workers && !strcmp(argv[i], "--workers") &&
	     i + 1 < argc &&
	     !number(argv[i + 1], 1,
		     (unsigned)policy_constants.resource.workers, &workers))
      ++i;
    else if (refining && !strcmp(argv[i], "--plan") && !plan_only)
      plan_only = 1;
    else if (refining && !strcmp(argv[i], "--source-run") && !source_run &&
	     i + 1 < argc)
      source_run = argv[++i];
    else if (refining && !strcmp(argv[i], "--task-id") && !target_id &&
	     i + 1 < argc && !number(argv[i + 1], 1, 1000000000u, &target_id))
      ++i;
    else if (registry && !strcmp(argv[i], "--smoke-only") && !smoke)
      smoke = 1;
    else if ((registry || production) && !strcmp(argv[i], "--all-modes") &&
	     !all)
      all = 1;
    else if ((registry || production) &&
	     !strcmp(argv[i], "--calibration-run") && !calibration_run &&
	     i + 1 < argc)
      calibration_run = argv[++i];
    else if ((registry || production) && !strcmp(argv[i], "--family") &&
	     !family_set && i + 1 < argc) {
      const char *f = argv[++i];
      family_set = 1;
      if (!strcmp(f, "background"))
	families = 1;
      else if (!strcmp(f, "lqc"))
	families = 2;
      else if (!strcmp(f, "gr"))
	families = 4;
      else if (!strcmp(f, "modes"))
	families = 6;
      else if (strcmp(f, "all")) {
	fprintf(stderr, "Invalid family\n");
	return 2;
      }
    } else {
      fprintf(stderr, "Invalid or duplicate argument: %s\n", argv[i]);
      return 2;
    }
  }
  if (!path || !*path || (smoke && (all || family_set)) ||
      (all && families == 1) ||
      (checkpoint && (!name || !*name || strlen(name) > CLI_RUN_NAME_MAX ||
		      isspace((unsigned char)name[0]) ||
		      isspace((unsigned char)name[strlen(name) - 1]))) ||
      (readonly && workers) ||
      (refining &&
       (!source_run || !*source_run || !target_id ||
	(families != 2 && families != 4) || all || calibration_run || !name ||
	!strcmp(name, source_run) || (plan_only && (readonly || workers)))) ||
      (calibration_run &&
       (!*calibration_run || strlen(calibration_run) > CLI_RUN_NAME_MAX ||
	smoke || (families & 1u) || !(families & 6u) ||
	(name && !strcmp(name, calibration_run))))) {
    usage();
    return 2;
  }
  /* Restrict run names to ASCII printable characters for consistent
	 * lengths. */
  if (name)
    for (const unsigned char *p = (const unsigned char *)name; *p; ++p)
      if (*p < 32 || *p > 126) {
	fprintf(stderr, "Run name must be printable ASCII\n");
	return 2;
      }
  if (production && !readonly && !plan_only) {
    if (vacuum_simd_width() != 1) {
      fprintf(stderr, "Controlled production requires a scalar build\n");
      return 2;
    }
  }
  char *dbpath = canonical_db(path), *lockpath = NULL, *self = NULL,
       *worker = NULL;
  ParentLock lock = NO_LOCK;
  calibration_lineage_t lineage = {0};
  calibration_input_t *calibrations = NULL;
  size_t nc = 0;
  registry_design_t *design = NULL;
  checkpoint_t *db = NULL;
  dispatch_t *dispatch = NULL;
  schedule_item_t *items = NULL, *pending_items = NULL;
  unsigned char *pending = NULL;
  char error[DIAGNOSTICS_ERROR_BUFFER], design_sha[SHA256_HEX_BUFFER],
      parent_sha[SHA256_HEX_BUFFER], worker_sha[SHA256_HEX_BUFFER],
      cpu[CPU_ID_BUFFER], system[SYSTEM_ID_BUFFER];
  int rc = 1;
  int64_t run = 0, session = 0;
  size_t n = 0, remaining = 0, selected = 0, completed = 0;
  if (!dbpath || !(lockpath = suffix_path(dbpath, ".parent.lock")) ||
      (lock = lock_db(lockpath)) == NO_LOCK) {
    fprintf(stderr, "Cannot resolve database or acquire exclusive "
		    "parent lock\n");
    goto end;
  }
  refinement_link_t refinement = {0};
  execution_task_t nominal = {0};
  execution_result_t nominal_result = {0};
  int profile = PROFILE_PRODUCTION;
  registry_options_t opt = {0};
  opt.families = families;
  opt.smoke_only = (checkpoint && !production) || smoke;
  if (refining) {
    spectrum_archive_t archive = {0};
    checkpoint_t *source_db = NULL;
    if (load_analysis_archive(dbpath, source_run, &archive))
      goto end;
    int kind = families == 2 ? TASK_LQC : TASK_GR;
    const spectrum_sample_t *sample = NULL;
    for (size_t i = 0; i < archive.count; ++i)
      if (archive.samples[i].entry.item.task.kind == kind &&
	  archive.samples[i].entry.item.task.task_id == target_id)
	sample = archive.samples + i;
    n = REFINEMENT_STAGE_COUNT;
    items = calloc(n, sizeof *items);
    int bad = !sample || sample->pending || !items ||
	      checkpoint_open(dbpath, 1, &source_db);
    if (!bad)
      bad =
	  checkpoint_refinement_source(
	      source_db, archive.run_id, kind, target_id, sample->result_sha256,
	      &refinement, &nominal, &nominal_result) ||
	  refinement_plan(&nominal, sample->entry.conformal_duration, items, n);
    if (bad)
      fprintf(stderr,
	      "Refinement requires a completed nominal task "
	      "and valid FP64 tolerance ladder: %s\n",
	      source_db ? checkpoint_error(source_db) : "missing source");
    checkpoint_close(&source_db);
    spectrum_archive_release(&archive);
    if (bad)
      goto end;
    refinement_plan_log(&refinement, items);
    if (plan_only) {
      puts("{\"event\":\"refinement_plan_end\",\"stages\":4,"
	   "\"workers_started\":0,\"sql_writes\":false}");
      rc = 0;
      goto end;
    }
  } else {
    if (calibration_run) {
      if (load_calibrations(dbpath, calibration_run, &lineage, &calibrations,
			    &nc))
	goto end;
      if (registry_load_calibrated(dbpath, parent_catalog, &opt, sizeof opt,
				   all, calibrations, nc, &design, error,
				   sizeof error)) {
	fprintf(stderr, "%s\n", error);
	goto end;
      }
      if (binding_digest(design, NULL, calibrations, nc, &lineage)) {
	fprintf(stderr, "Cannot validate calibration bindings\n");
	goto end;
      }
      log_lineage(&lineage, nc);
    } else if ((production || all || family_set
		    ? registry_load_production(dbpath, parent_catalog, &opt,
					       sizeof opt, all, &design, error,
					       sizeof error)
		    : registry_load(dbpath, parent_catalog, &opt, sizeof opt,
				    &design, error, sizeof error))) {
      fprintf(stderr, "%s\n", error);
      goto end;
    }
    n = registry_count(design);
    profile = registry_profile(design);
    if (registry) {
      if (registry_digest(design, design_sha) ||
	  (calibration_run &&
	   checkpoint_linked_design(design_sha, sizeof design_sha, &lineage)))
	goto end;
      size_t counts[4] = {0};
      for (size_t i = 0; i < n; ++i) {
	registry_entry_t e;
	if (registry_get(design, i, &e, sizeof e) || e.item.task.kind < 1 ||
	    e.item.task.kind > 3)
	  goto end;
	++counts[e.item.task.kind];
      }
      printf("{\"event\":\"registry_design\",\"cases\":%zu,"
	     "\"background\":%zu,\"modes\":%zu,\"gr\":%zu,"
	     "\"profile\":\"%s\",\"smoke_only\":%s,\"design_"
	     "sha256\":\"%s\",\"workers_started\":0,\"sql_"
	     "writes\":false}\n",
	     n, counts[1], counts[2], counts[3],
	     profile == PROFILE_PRODUCTION ? "production" : "smoke",
	     smoke ? "true" : "false", design_sha);
      rc = 0;
      goto end;
    }
    if (!n || n > MAX_CHECKPOINT_TASKS || (!production && n != 4))
      goto end;
    items = calloc(n, sizeof *items);
    if (!items)
      goto end;
    for (size_t i = 0; i < n; ++i) {
      registry_entry_t e;
      if (registry_get(design, i, &e, sizeof e))
	goto end;
      items[i] = e.item;
    }
    registry_release(&design);
  }
  pending_items = calloc(n, sizeof *pending_items);
  pending = malloc(n);
  if (!items || !pending_items || !pending) {
    fprintf(stderr, "Checkpoint allocation failed\n");
    goto end;
  }
  if (!self && current_pair(&self, &worker, parent_sha, worker_sha)) {
    fprintf(stderr, "Missing or mismatched executable pair; rebuild\n");
    goto end;
  }
  cpu_identity(cpu);
  system_identity(system);
  checkpoint_build_t build = {parent_catalog,
			      provenance_build_source(),
			      parent_sha,
			      worker_sha,
			      provenance_abi(),
			      science_abi(),
			      background_abi(),
			      perturbation_abi(),
			      classical_abi(),
			      execution_abi(),
			      scheduling_abi(),
			      dispatch_abi(),
			      worker_pool_abi(),
			      ipc_abi(),
			      vacuum_simd_width(),
			      system,
			      "x86_64",
			      cpu};
  if (checkpoint_open(dbpath, readonly, &db) || checkpoint_schema(db) ||
      (refining
	   ? checkpoint_find_run_refined(
		 db, name, &build, sizeof build, items, n, sizeof *items,
		 !readonly, &refinement, &run, design_sha, sizeof design_sha)
	   : checkpoint_find_run_linked(
		 db, name, &build, sizeof build,
		 profile == PROFILE_PRODUCTION ? "production" : "smoke",
		 production ? "production" : "smoke", items, n, sizeof *items,
		 !readonly, calibration_run ? &lineage : NULL, &run, design_sha,
		 sizeof design_sha)) ||
      checkpoint_pending(db, run, items, n, sizeof *items, pending, n)) {
    status_error(db, "Checkpoint planning");
    goto end;
  }
  for (size_t i = 0; i < n; ++i)
    if (pending[i])
      ++remaining;
  completed = n - remaining;
  if (complete)
    *complete = remaining == 0;
  printf("{\"event\":\"checkpoint_status\",\"run\":");
  json_string(name);
  printf(",\"run_id\":%" PRId64
	 ",\"completed\":%zu,\"pending\":%zu,\"design_sha256\":\"%s\","
	 "\"parent_sha256\":\"%s\",\"worker_sha256\":\"%s\",\"source_"
	 "sha256\":\"%s\",\"sqlite_version\":\"%s\",\"storage\":"
	 "\"sqlite\",\"registry\":\"sqlite\",\"parent\":\"standalone-c\","
	 "\"resolution\":\"%s\",\"production_activation\":%s}\n",
	 run, completed, remaining, design_sha, parent_sha, worker_sha,
	 build.source_sha256, checkpoint_sqlite_version(),
	 production ? "production" : "smoke", production ? "true" : "false");
  fflush(stdout);
  if (readonly) {
    rc = refining ? refinement_report(db, run, items, &nominal, &nominal_result)
		  : 0;
    goto end;
  }
  if (!remaining) {
    if (checkpoint_reconcile(db, run)) {
      status_error(db, "Reconcile");
      goto end;
    }
    printf("{\"event\":\"checkpoint_noop\",\"completed\":%zu,"
	   "\"pending\":0}\n",
	   n);
    rc = refining ? refinement_report(db, run, items, &nominal, &nominal_result)
		  : 0;
    goto end;
  }
  resource_policy_t pol = {0};
  if (checkpoint && !readonly && !plan_only && policy(&pol)) {
    fprintf(stderr, "Invalid resource configuration\n");
    return 2;
  }
  if (workers && workers > (unsigned)pol.workers) {
    fprintf(stderr, "Requested workers exceed the available workers\n");
    return 2;
  }
  if (workers)
    pol.workers = (int)workers;
  for (size_t i = 0; i < n; ++i)
    if (pending[i] && (!production || selected < (size_t)pol.workers))
      pending_items[selected++] = items[i];
  pol.workers =
      (int)(selected < (size_t)pol.workers ? selected : (size_t)pol.workers);
  if (stopped())
    goto end;
  if (checkpoint_start(db, run, &pol, sizeof pol, &session)) {
    status_error(db, "Start session");
    goto end;
  }
  printf("{\"event\":\"checkpoint_session\",\"session\":%" PRId64
	 ",\"workers\":%d,\"watchdog_seconds\":%d,"
	 "\"simd_width\":%d,"
	 "\"enforcement\":\"%s\",\"priority\":\"%s\"}\n",
	 session, pol.workers, pol.timeout, build.simd_width, pol.enforcement,
	 pol.priority);
  fflush(stdout);
  int st = dispatch_create(pending_items, selected, sizeof *items,
			   (size_t)pol.workers, 0, .9, worker, parent_handshake,
			   &dispatch);
  if (st) {
    fprintf(stderr, "Dispatch startup failed: %d\n", st);
    goto end;
  }
  for (;;) {
    if (stopped()) {
      fprintf(stderr, "Cancelled; committed results retained\n");
      goto end;
    }
    completion_t reply;
    st = dispatch_next(dispatch, 100, &reply, sizeof reply);
    if (st == 2)
      break;
    if (st < 0) {
      fprintf(stderr, "Dispatch failed: %d\n", st);
      goto end;
    }
    if (!st)
      continue;
    if (reply.index >= selected)
      goto end;
    const execution_task_t *task = &pending_items[reply.index].task;
    char digest[SHA256_HEX_BUFFER];
    if (checkpoint_commit(db, run, session, task, sizeof *task, &reply.result,
			  sizeof reply.result, &reply.meta, sizeof reply.meta,
			  digest, sizeof digest)) {
      status_error(db, "Commit");
      goto end;
    }
    if (advanced)
      ++*advanced;
    ++completed;
    printf("{\"event\":\"checkpoint_commit\",\"run\":");
    json_string(name);
    printf(",\"session\":%" PRId64 ",\"kind\":%d,\"task_id\":%" PRIu64
	   ",\"result_sha256\":\"%s\",\"completed\":%zu}\n",
	   session, task->kind, task->task_id, digest, completed);
    fflush(stdout);
  }
  if (dispatch_destroy(&dispatch)) {
    fprintf(stderr, "Worker cleanup failed\n");
    goto end;
  }
  if (checkpoint_pending(db, run, items, n, sizeof *items, pending, n)) {
    status_error(db, "Verify completed rows");
    goto end;
  }
  remaining = 0;
  for (size_t i = 0; i < n; ++i)
    if (pending[i])
      ++remaining;
  if (complete)
    *complete = remaining == 0;
  if (checkpoint_end(db, session, 1)) {
    status_error(db, "End session");
    goto end;
  }

  int64_t finished = session;
  session = 0;
  printf("{\"event\":\"checkpoint_end\",\"run\":");
  json_string(name);
  printf(",\"session\":%" PRId64
	 ",\"completed\":%zu,\"pending\":%zu,\"complete\":%s,\"sql_"
	 "writes\":true,\"production_activation\":%s}\n",
	 finished, n - remaining, remaining, remaining ? "false" : "true",
	 production ? "true" : "false");
  rc = refining ? refinement_report(db, run, items, &nominal, &nominal_result)
		: 0;
end:
  if (dispatch_destroy(&dispatch)) {
    fprintf(stderr, "Worker cleanup failed\n");
    rc = 1;
  }
  if (session && checkpoint_end(db, session, 0)) {
    status_error(db, "Close failed session");
    rc = 1;
  }
  checkpoint_close(&db);
  registry_release(&design);
  unlock_db(lock);
  free(dbpath);
  free(lockpath);
  free(self);
  free(worker);
  free(items);
  free(pending_items);
  free(pending);
  free(calibrations);
  fflush(stdout);
  return rc;
}
static int checkpoint_cli(int argc, char **argv)
{
  return checkpoint_command(argc, argv, NULL, NULL);
}

static int run_cli(int argc, char **argv)
{
  char *path = NULL, *name = NULL, *existing;
  unsigned workers = 0;
  int until_complete = 0;

  for (int i = 2; i < argc; ++i) {
    const char *arg = argv[i];

    if (!strcmp(arg, "--until-complete") && !until_complete)
      until_complete = 1;
    else if (!strcmp(arg, "--db") && !path && i + 1 < argc)
      path = argv[++i];
    else if (!strcmp(arg, "--run") && !name && i + 1 < argc)
      name = argv[++i];
    else if (!strcmp(arg, "--workers") && !workers && i + 1 < argc &&
	     !number(argv[i + 1], 1,
		     (unsigned)policy_constants.resource.workers, &workers))
      ++i;
    else
      return 2;
  }
  path = path ? path : "database/flow.sqlite3";
  name = name ? name : "baseline";
  if (!*path || !*name || strlen(name) > CLI_PREFIX_NAME_MAX ||
      isspace((unsigned char)name[0]) ||
      isspace((unsigned char)name[strlen(name) - 1]))
    return 2;
  existing = canonical_db(path);
  if (!existing && init_database(path))
    return 1;
  free(existing);

  char background_run[CLIPPED_NAME_BUFFER], modes_run[CLIPPED_NAME_BUFFER],
      worker_text[16];
  if (snprintf(background_run, sizeof background_run, "%s-background", name) >=
	  (int)sizeof background_run ||
      snprintf(modes_run, sizeof modes_run, "%s-modes", name) >=
	  (int)sizeof modes_run)
    return 2;
  char *background_args[10] = {
      "flow",  "checkpoint-production", "--db",	    path,
      "--run", background_run,		"--family", "background"};
  char *modes_args[12] = {"flow",
			  "checkpoint-production",
			  "--db",
			  path,
			  "--run",
			  modes_run,
			  "--family",
			  "modes",
			  "--calibration-run",
			  background_run};
  int background_argc = 8, modes_argc = 10;
  if (workers) {
    snprintf(worker_text, sizeof worker_text, "%u", workers);
    background_args[8] = "--workers";
    background_args[9] = worker_text;
    background_argc = 10;
    modes_args[10] = "--workers";
    modes_args[11] = worker_text;
    modes_argc = 12;
  }
  for (;;) {
    size_t advanced = 0;
    int complete = 0;
    if (stopped())
      return 1;
    int rc = checkpoint_command(background_argc, background_args, &advanced,
				&complete);
    if (rc)
      return rc;
    if (!complete) {
      if (!until_complete)
	return 0;
      if (!advanced) {
	fprintf(stderr, "The background batch made no progress\n");
	return 1;
      }
      continue;
    }
    if (!until_complete && advanced)
      return 0;
    advanced = 0;
    complete = 0;
    rc = checkpoint_command(modes_argc, modes_args, &advanced, &complete);
    if (rc || !until_complete || complete)
      return rc;
    if (!advanced) {
      fprintf(stderr, "The modes batch made no progress\n");
      return 1;
    }
  }
}

static int cmb_help(void)
{
  puts("Usage: flow cmb --history instant|matter --factor F --window "
       "W\n"
       " [--db PATH] --run NAME [--refinement-run "
       "NAME ...]\n"
       " [--workers N] [--lmax N] [--accuracy A] "
       "[--points]\n"
       " [--hubble H0] [--omega-b B] [--omega-c C] [--tau T] [--sum-mnu "
       "M]\n"
       " [--neff N] [--helium-y Y]\n"
       " [--planck-data PATH] [--nuisance JSON_FILE]\n"
       " [--spectra-only | --planck-pr3 | [--planck-low "
       "[tt-ee|tt|ee|bb|eebb|tt-bb|tt-eebb]]\n"
       " [--planck-lensing [full|marginal]] [--planck-plik "
       "[ttteee|tt|lite-ttteee|lite-tt]]]\n"
       " [--a-planck A]\n"
       " [--k-min K --k-max K] [--k-nodes N] [--lens-lmax L]\n"
       " flow cmb --score-spectra POINTS.jsonl [Planck selections above]\n"
       " flow cmb --history-only [--temperature Tcmb] [--omk OK --w0 W --wa "
       "WA] [--reionization-exp] [--reionization-width DZ] "
       "[--no-second-helium-reionization] "
       "[--helium-reionization-z Z --helium-reionization-width DZ "
       "--helium-reionization-start-z Z] "
       "[--reionization-complete-z Z --reionization-power P "
       "--reionization-smoothing-width W] "
       "[--points]\n"
       " [--hubble H0 | --cosmomc-theta THETA | --theta-star THETA] [--omega-b "
       "B] [--omega-c C] "
       "[--tau T | --reionization-z "
       "Z] [--reionization-fraction XE] [--bao-z Z]\n"
       " [--sum-mnu M] [--neff N] [--helium-y Y]\n"
       " flow cmb --21cm --line-z Z --line-sigma-a WIDTH --k-min K "
       "--k-max K\n"
       " [--power-law | --history instant|matter --factor F "
       "--window W]\n"
       " [--line-cross-z Z --line-cross-sigma-a WIDTH]\n"
       " [--line-fractional] [--no-line-basic] [--line-distortions] "
       "[--line-ionization] "
       "[--line-spin-evolution] [--line-photon-dipole] "
       "[--line-photon-quadrupole] [--line-reionization] [--k-nodes N] "
       "[--lmax N]\n"
       " flow cmb --source-windows [--history instant|matter "
       "--factor F --window W | --power-law]\n"
       " [--primordial-as AS] [--primordial-ns NS] (with "
       "--power-law)\n"
       " [--counts-bias-grid PATH] (nz nk, k nodes in Mpc^-1, then "
       "z W b(k) rows)\n"
       " [--counts-table PATH] [--lensing-table PATH] (rows: z W; "
       "optional count bias)\n"
       " --counts-z Z --counts-sigma SIGMA --counts-bias B "
       "--lensing-z Z\n"
       " --lensing-sigma SIGMA --k-min K --k-max K [--k-nodes N] "
       "[--lmax N]\n"
       " [--no-count-density] [--count-rsd] [--count-radial] "
       "[--count-doppler] [--count-time-delay] [--count-isw] "
       "[--count-potential] [--count-magnification] [--count-slope S]\n"
       " flow cmb --vectors --sum-mnu 0 --k-min K --k-max K [--power-law | "
       "--run NAME --history instant|matter --factor F --window W]\n"
       " [--vector-shear S] [--magnetic-stress M] [--k-nodes N] [--lmax N] "
       "[--points]\n"
       " flow cmb --c-scalar [--power-law | --history instant|matter "
       "--factor F "
       "--window W]\n"
       " --k-min K --k-max K [--k-nodes N] [--lmax N] [--lens-lmax N] "
       "[--tensors] [--halofit|--nonlinear-ratio PATH] "
       "[--spectra-only|--planck-low|--planck-lensing|--planck-plik|--planck-"
       "pr3] [--points]\n"
       " [--omk OK --w0 W --wa A] [--reionization-exp]\n"
       " [--acoustic-grid] [--limber-phi-lmin L] [--lens-template] "
       "[--lens-cross] [--workers N]\n"
       " flow cmb --matter-power Z --power-law --k-min K --k-max K "
       "[--k-nodes N] [--transfers] [--no-late-rad-truncation] "
       "[--second-order|--halofit|--nonlinear-ratio PATH] "
       "[--sigma8|--sigma-r MPC_OVER_H] [--omk OK --w0 W --wa A]\n"
       " [--scalar-initial MODE | --initial-vector A,C,B,D,V]\n"
       " --halofit-model "
       "smith|bird|peacock|takahashi|casarini|halomodel|mead2015|mead2016|"
       "mead2020|mead2020-feedback selects the "
       "fit.\n"
       " --hmcode-log-agn-temperature LOG10_K sets the Mead 2020 feedback "
       "temperature.\n"
       " --hmcode-a-baryon A and --hmcode-eta-baryon ETA set Mead 2015/2016 "
       "feedback.\n"
       " --halofit-min-kh K sets the classical Halofit cutoff in h/Mpc.\n"
       " --alens A scales the CMB lensing potential power. Default 1.\n"
       " --power-law accepts --primordial-nrun, --primordial-nrunrun, and\n"
       " --primordial-pivot-scalar K. With --tensors, use --primordial-r R,\n"
       " --primordial-ntrun, or --primordial-pivot-tensor K. Pivots are in "
       "Mpc^-1.\n"
       "The C scalar calculation uses a finite band. "
       "Use --planck-low to score TT and EE through ell 29.\n"
       "Use --run to select a completed checkpoint modes run.\n"
       "Use --planck-pr3 for the in-tree baseline likelihoods.");
  return 0;
}

typedef struct {
  char *db, *run, *planck, *nuisance_file, *score_file;
  const char *refinements[CLI_SELECTIONS_MAX];
  size_t refinement_count;
  double factor, window, k_min, k_max, w0, wa, omk;
  unsigned k_nodes;
  int history, spectra_only, history_only, c_scalar, lens_lmax, tensors;
  int vectors, vector_parameters, explicit_scalar;
  unsigned limber_phi_lmin;
  int acoustic_grid, print_lens_cross, lens_template, full_radiation;
  double vector_shear, magnetic_stress;
  camb_halofit_version_t halofit;
  int second_order, matter_power, print_transfers;
  double matter_redshift, sigma_radius, lensing_amplitude;
  int lensing_amplitude_set;
  camb_hmcode_feedback_t feedback;
  camb_exp_reionization_t exponential_profile;
  camb_helium_reionization_t helium_profile;
  int helium_profile_set, helium_start_set;
  int reionization_redshift_set, reionization_tau_set;
  double reionization_fraction;
  double bao_redshift;
  double cosmomc_theta, theta_star;
  int hubble_set;
  int sigma_selected;
  camb_scalar_initial_condition_t initial;
  double initial_weights[CAMB_SCALAR_INITIAL_COUNT];
  const char *nonlinear_ratio;
  int source_windows, line_21cm;
  unsigned line_terms;
  camb_gaussian_window_t line, cross_line;
  const char *counts_table, *lensing_table, *counts_bias_grid;
  int power_law, primordial_parameters, tensor_parameters, tensor_amplitude_set;
  int tensor_index_set;
  camb_initial_power_law_t primordial_power;
  camb_gaussian_window_t counts, lensing;
  camb_count_terms_t count_terms;
  unsigned workers;
  cmb_options_t solver;
} CmbCommand;

/** Parse CAMB's five coherent basis amplitudes in their canonical order. */
static int parse_scalar_vector(const char *text,
			       double weights[CAMB_SCALAR_INITIAL_COUNT])
{
  for (size_t i = 0; i < CAMB_SCALAR_INITIAL_COUNT; ++i) {
    char *end;
    double value = strtod(text, &end);
    char delimiter = i + 1 == CAMB_SCALAR_INITIAL_COUNT ? '\0' : ',';
    if (end == text || *end != delimiter || !isfinite(value))
      return 1;
    weights[i] = value;
    text = end + 1;
  }
  return 0;
}

/** Resolve one named CAMB scalar basis condition. */
static int parse_scalar_mode(const char *text, camb_scalar_initial_mode_t *out)
{
  static const char *names[] = {
      "adiabatic", "cdm", "baryon", "neutrino-density", "neutrino-velocity",
  };
  for (size_t i = 0; i < CAMB_SCALAR_INITIAL_COUNT; ++i)
    if (!strcmp(text, names[i])) {
      *out = (camb_scalar_initial_mode_t)i;
      return 0;
    }
  return 1;
}

/* Each statistical family contributes at most one likelihood. Preserve
 * the original no-argument defaults and reject conflicting selections. */
static int select_planck_product(cmb_options_t *solver, const char *arg,
				 const char *selection)
{
  static const char *const low[] = {
      [CMB_LOW_TT_EE] = "tt-ee",     [CMB_LOW_TT] = "tt",
      [CMB_LOW_EE] = "ee",	     [CMB_LOW_BB] = "bb",
      [CMB_LOW_EEBB] = "eebb",	     [CMB_LOW_TT_BB] = "tt-bb",
      [CMB_LOW_TT_EEBB] = "tt-eebb", NULL};
  static const char *const lens[] = {
      [CMB_LENSING_FULL] = "full", [CMB_LENSING_MARGINAL] = "marginal", NULL};
  static const char *const plik[] = {[CMB_PLIK_TTTEEE] = "ttteee",
				     [CMB_PLIK_TT] = "tt",
				     [CMB_PLIK_LITE_TTTEEE] = "lite-ttteee",
				     [CMB_PLIK_LITE_TT] = "lite-tt",
				     NULL};
  const char *const *labels;
  int *mode;
  if (!strcmp(arg, "--planck-low")) {
    labels = low;
    mode = &solver->planck_low;
  } else if (!strcmp(arg, "--planck-lensing")) {
    labels = lens;
    mode = &solver->planck_lensing;
  } else {
    labels = plik;
    mode = &solver->planck_plik;
  }
  int i = 1;
  while (labels[i] && selection && strcmp(labels[i], selection))
    ++i;
  if (!labels[i] || (*mode && *mode != i))
    return 1;
  *mode = i;
  return 0;
}

static int parse_cmb(int argc, char **argv, CmbCommand *command)
{
  cmb_cosmology_t *c = &command->solver.cosmology;
  int only_score_options = 1;
  const struct {
    const char *name;
    double *value;
  } real_options[] = {
      {"--factor", &command->factor},
      {"--window", &command->window},
      {"--hubble", &c->hubble},
      {"--cosmomc-theta", &command->cosmomc_theta},
      {"--theta-star", &command->theta_star},
      {"--omega-b", &c->omega_b},
      {"--omega-c", &c->omega_c},
      {"--tau", &c->tau},
      {"--reionization-z", &command->solver.fixed_reionization_redshift},
      {"--reionization-fraction", &command->reionization_fraction},
      {"--bao-z", &command->bao_redshift},
      {"--temperature", &c->temperature},
      {"--sum-mnu", &c->sum_mnu},
      {"--neff", &c->neff},
      {"--helium-y", &c->helium_y},
      {"--accuracy", &c->accuracy},
      {"--a-planck", &command->solver.a_planck},
      {"--k-min", &command->k_min},
      {"--k-max", &command->k_max},
      {"--w0", &command->w0},
      {"--wa", &command->wa},
      {"--omk", &command->omk},
      {"--reionization-width", &command->solver.tanh_reionization_width},
      {"--helium-reionization-z", &command->helium_profile.redshift},
      {"--helium-reionization-width", &command->helium_profile.width},
      {"--helium-reionization-start-z",
       &command->helium_profile.start_redshift},
      {"--reionization-complete-z",
       &command->exponential_profile.completion_redshift},
      {"--reionization-power", &command->exponential_profile.power},
      {"--reionization-smoothing-width",
       &command->exponential_profile.smoothing_width},
      {"--matter-power", &command->matter_redshift},
      {"--sigma-r", &command->sigma_radius},
      {"--alens", &command->lensing_amplitude},
      {"--vector-shear", &command->vector_shear},
      {"--magnetic-stress", &command->magnetic_stress},
      {"--hmcode-log-agn-temperature", &command->feedback.log_agn_temperature},
      {"--hmcode-a-baryon", &command->feedback.baryon_concentration},
      {"--halofit-min-kh", &command->feedback.min_kh},
      {"--hmcode-eta-baryon", &command->feedback.baryon_eta},
      {"--primordial-as", &command->primordial_power.scalar_amplitude},
      {"--primordial-ns", &command->primordial_power.scalar_index},
      {"--primordial-at", &command->primordial_power.tensor_amplitude},
      {"--primordial-nt", &command->primordial_power.tensor_index},
      {"--primordial-nrun", &command->primordial_power.scalar_running},
      {"--primordial-nrunrun",
       &command->primordial_power.scalar_second_running},
      {"--primordial-ntrun", &command->primordial_power.tensor_running},
      {"--primordial-pivot-scalar", &command->primordial_power.scalar_pivot},
      {"--primordial-pivot-tensor", &command->primordial_power.tensor_pivot},
      {"--primordial-r", &command->primordial_power.tensor_ratio},
      {"--counts-z", &command->counts.redshift},
      {"--counts-sigma", &command->counts.sigma},
      {"--line-z", &command->line.redshift},
      {"--line-sigma-a", &command->line.sigma},
      {"--line-cross-z", &command->cross_line.redshift},
      {"--line-cross-sigma-a", &command->cross_line.sigma},
      {"--counts-bias", &command->counts.bias},
      {"--lensing-z", &command->lensing.redshift},
      {"--lensing-sigma", &command->lensing.sigma},
      {"--count-slope", &command->count_terms.count_slope},
  };

  for (int i = 2; i < argc; ++i) {
    const char *arg = argv[i];
    unsigned value;
    char *parameter;
    size_t real_index;

    if (strcmp(arg, "--score-spectra") && strncmp(arg, "--planck-", 9) &&
	strcmp(arg, "--a-planck") && strcmp(arg, "--nuisance"))
      only_score_options = 0;
    if (!strcmp(arg, "--score-spectra")) {
      if (command->score_file || i + 1 == argc)
	return 2;
      command->score_file = argv[++i];
      continue;
    }
    if (!strcmp(arg, "--points")) {
      command->solver.print_points = 1;
      continue;
    }
    if (!strcmp(arg, "--reionization-exp")) {
      command->solver.exponential_reionization = 1;
      continue;
    }
    if (!strcmp(arg, "--history-only")) {
      command->history_only = 1;
      continue;
    }
    if (!strcmp(arg, "--no-second-helium-reionization")) {
      command->solver.omit_helium_second = 1;
      continue;
    }
    if (!strcmp(arg, "--power-law")) {
      command->power_law = 1;
      continue;
    }
    if (!strcmp(arg, "--21cm")) {
      command->line_21cm = 1;
      command->c_scalar = 1;
      continue;
    }
    if (!strcmp(arg, "--line-fractional")) {
      command->line_terms |= CAMB_21CM_FRACTIONAL_POWER;
      continue;
    }
    if (!strcmp(arg, "--no-line-basic")) {
      command->line_terms |= CAMB_21CM_OMIT_BASIC;
      continue;
    }
    if (!strcmp(arg, "--line-reionization")) {
      command->line_terms |= CAMB_21CM_REIONIZATION_POLARIZATION;
      continue;
    }
    if (!strcmp(arg, "--line-photon-quadrupole")) {
      command->line_terms |= CAMB_21CM_PHOTON_QUADRUPOLE;
      continue;
    }
    if (!strcmp(arg, "--line-photon-dipole")) {
      command->line_terms |= CAMB_21CM_PHOTON_DIPOLE;
      continue;
    }
    if (!strcmp(arg, "--line-spin-evolution")) {
      command->line_terms |= CAMB_21CM_EVOLVE_SPIN;
      continue;
    }
    if (!strcmp(arg, "--line-ionization")) {
      command->line_terms |= CAMB_21CM_EVOLVE_IONIZATION;
      continue;
    }
    if (!strcmp(arg, "--line-distortions")) {
      command->line_terms |= CAMB_21CM_VELOCITY_DISTORTION;
      continue;
    }
    if (!strcmp(arg, "--source-windows")) {
      command->source_windows = 1;
      command->c_scalar = 1;
      continue;
    }
    if (!strcmp(arg, "--no-count-density")) {
      command->count_terms.omit_density = 1;
      continue;
    }
    if (!strcmp(arg, "--count-doppler")) {
      command->count_terms.doppler = 1;
      continue;
    }
    if (!strcmp(arg, "--count-potential")) {
      command->count_terms.potential = 1;
      continue;
    }
    if (!strcmp(arg, "--count-isw")) {
      command->count_terms.isw = 1;
      continue;
    }
    if (!strcmp(arg, "--count-time-delay")) {
      command->count_terms.time_delay = 1;
      continue;
    }
    if (!strcmp(arg, "--count-radial")) {
      command->count_terms.radial_velocity = 1;
      continue;
    }
    if (!strcmp(arg, "--count-rsd")) {
      command->count_terms.redshift_distortion = 1;
      continue;
    }
    if (!strcmp(arg, "--count-magnification")) {
      command->count_terms.magnification = 1;
      continue;
    }
    if (!strcmp(arg, "--c-scalar")) {
      command->explicit_scalar = 1;
      command->c_scalar = 1;
      continue;
    }
    if (!strcmp(arg, "--vectors")) {
      command->vectors = 1;
      command->c_scalar = 1;
      continue;
    }
    if (!strcmp(arg, "--acoustic-grid")) {
      command->acoustic_grid = 1;
      continue;
    }
    if (!strcmp(arg, "--lens-template")) {
      command->lens_template = 1;
      continue;
    }
    if (!strcmp(arg, "--lens-cross")) {
      command->print_lens_cross = 1;
      continue;
    }
    if (!strcmp(arg, "--tensors")) {
      command->tensors = 1;
      continue;
    }
    if (!strcmp(arg, "--sigma8")) {
      if (command->sigma_selected)
	return 2;
      command->sigma_radius = 8.;
      command->sigma_selected = 1;
      continue;
    }
    if (!strcmp(arg, "--no-late-rad-truncation")) {
      command->full_radiation = 1;
      continue;
    }
    if (!strcmp(arg, "--transfers")) {
      command->print_transfers = 1;
      continue;
    }
    if (!strcmp(arg, "--second-order")) {
      command->second_order = 1;
      continue;
    }
    if (!strcmp(arg, "--halofit")) {
      if (!command->halofit)
	command->halofit = CAMB_HALOFIT_TAKAHASHI;
      continue;
    }
    if (!strcmp(arg, "--spectra-only")) {
      command->spectra_only = 1;
      continue;
    }
    if (!strcmp(arg, "--planck-pr3")) {
      if ((command->solver.planck_low &&
	   command->solver.planck_low != CMB_LOW_TT_EE) ||
	  (command->solver.planck_lensing &&
	   command->solver.planck_lensing != CMB_LENSING_FULL) ||
	  (command->solver.planck_plik &&
	   command->solver.planck_plik != CMB_PLIK_TTTEEE))
	return 2;
      command->solver.planck_low = CMB_LOW_TT_EE;
      command->solver.planck_lensing = CMB_LENSING_FULL;
      command->solver.planck_plik = CMB_PLIK_TTTEEE;
      continue;
    }
    if (!strcmp(arg, "--planck-low") || !strcmp(arg, "--planck-lensing") ||
	!strcmp(arg, "--planck-plik")) {
      const char *selection =
	  i + 1 < argc && argv[i + 1][0] != '-' ? argv[++i] : NULL;
      if (select_planck_product(&command->solver, arg, selection))
	return 2;
      continue;
    }
    if (i + 1 == argc)
      return 2;
    parameter = argv[++i];
    if (!strcmp(arg, "--vector-shear") || !strcmp(arg, "--magnetic-stress"))
      command->vector_parameters = 1;
    if (!strcmp(arg, "--sigma-r")) {
      if (command->sigma_selected)
	return 2;
      command->sigma_selected = 1;
    }
    if (!strcmp(arg, "--matter-power")) {
      command->matter_power = 1;
      command->c_scalar = 1;
    }
    if (!strcmp(arg, "--scalar-initial") || !strcmp(arg, "--initial-vector")) {
      if (command->solver.scalar_initial)
	return 2;
      if (!strcmp(arg, "--initial-vector")) {
	if (parse_scalar_vector(parameter, command->initial_weights))
	  return 2;
	command->initial.weights = command->initial_weights;
      } else if (parse_scalar_mode(parameter, &command->initial.mode)) {
	return 2;
      }
      command->solver.scalar_initial = &command->initial;
    } else if (!strcmp(arg, "--db"))
      command->db = parameter;
    else if (!strcmp(arg, "--nonlinear-ratio"))
      command->nonlinear_ratio = parameter;
    else if (!strcmp(arg, "--halofit-model")) {
      if (!strcmp(parameter, "smith"))
	command->halofit = CAMB_HALOFIT_SMITH;
      else if (!strcmp(parameter, "bird"))
	command->halofit = CAMB_HALOFIT_BIRD;
      else if (!strcmp(parameter, "peacock"))
	command->halofit = CAMB_HALOFIT_PEACOCK;
      else if (!strcmp(parameter, "takahashi"))
	command->halofit = CAMB_HALOFIT_TAKAHASHI;
      else if (!strcmp(parameter, "casarini"))
	command->halofit = CAMB_HALOFIT_CASARINI;
      else if (!strcmp(parameter, "halomodel"))
	command->halofit = CAMB_HALOFIT_VANILLA;
      else if (!strcmp(parameter, "mead2015"))
	command->halofit = CAMB_HALOFIT_MEAD2015;
      else if (!strcmp(parameter, "mead2016"))
	command->halofit = CAMB_HALOFIT_MEAD2016;
      else if (!strcmp(parameter, "mead2020"))
	command->halofit = CAMB_HALOFIT_MEAD2020;
      else if (!strcmp(parameter, "mead2020-feedback"))
	command->halofit = CAMB_HALOFIT_MEAD2020_FEEDBACK;
      else
	return 2;
    } else if (!strcmp(arg, "--counts-bias-grid"))
      command->counts_bias_grid = parameter;
    else if (!strcmp(arg, "--counts-table"))
      command->counts_table = parameter;
    else if (!strcmp(arg, "--lensing-table"))
      command->lensing_table = parameter;
    else if (!strcmp(arg, "--run"))
      command->run = parameter;
    else if (!strcmp(arg, "--planck-data"))
      command->planck = parameter;
    else if (!strcmp(arg, "--nuisance"))
      command->nuisance_file = parameter;
    else if (!strcmp(arg, "--history") && !strcmp(parameter, "instant"))
      command->history = 0;
    else if (!strcmp(arg, "--history") && !strcmp(parameter, "matter"))
      command->history = 1;
    else if (!strcmp(arg, "--refinement-run") &&
	     command->refinement_count < CLI_SELECTIONS_MAX)
      command->refinements[command->refinement_count++] = parameter;
    else if (!strcmp(arg, "--workers") &&
	     !number(parameter, 1, (unsigned)policy_constants.resource.workers,
		     &value))
      command->workers = value;
    else if (!strcmp(arg, "--lmax") &&
	     !number(parameter, 2, CMB_HIGH_MAX_ELL, &value))
      command->solver.lmax = (int)value;
    else if (!strcmp(arg, "--limber-phi-lmin") &&
	     !number(parameter, 2, ANGULAR_GRID_MAX_ELL, &value))
      command->limber_phi_lmin = value;
    else if (!strcmp(arg, "--lens-lmax") &&
	     !number(parameter, 3, ANGULAR_GRID_MAX_ELL, &value))
      command->lens_lmax = (int)value;
    else if (!strcmp(arg, "--k-nodes") &&
	     !number(parameter, 3, ANGULAR_GRID_MAX_NODES, &value))
      command->k_nodes = value;
    else {
      for (real_index = 0;
	   real_index < sizeof real_options / sizeof real_options[0];
	   ++real_index) {
	if (!strcmp(arg, real_options[real_index].name))
	  break;
      }
      if (real_index == sizeof real_options / sizeof real_options[0] ||
	  input_double(parameter, real_options[real_index].value)) {
	fprintf(stderr, "Invalid CMB option or value: %s\n", arg);
	return 2;
      }
      if (!strcmp(arg, "--halofit-min-kh"))
	command->feedback.min_kh_set = 1;
      if (!strncmp(arg, "--primordial-", sizeof "--primordial-" - 1))
	command->primordial_parameters = 1;
      if (!strcmp(arg, "--primordial-r"))
	command->primordial_power.tensor_normalization =
	    CAMB_TENSOR_RATIO_AT_PIVOT;
      if (!strcmp(arg, "--primordial-nt"))
	command->tensor_index_set = 1;
      if (!strcmp(arg, "--primordial-at"))
	command->tensor_amplitude_set = 1;
      if (!strcmp(arg, "--primordial-r") || !strcmp(arg, "--primordial-at") ||
	  !strcmp(arg, "--primordial-nt") ||
	  !strcmp(arg, "--primordial-ntrun") ||
	  !strcmp(arg, "--primordial-pivot-tensor"))
	command->tensor_parameters = 1;
      if (!strcmp(arg, "--alens"))
	command->lensing_amplitude_set = 1;
      if (!strcmp(arg, "--tau"))
	command->reionization_tau_set = 1;
      if (!strcmp(arg, "--a-planck"))
	command->solver.a_planck_set = 1;
      if (!strcmp(arg, "--hubble"))
	command->hubble_set = 1;
      if ((!strcmp(arg, "--cosmomc-theta") && !(command->cosmomc_theta > 0.)) ||
	  (!strcmp(arg, "--theta-star") && !(command->theta_star > 0.))) {
	fprintf(stderr, "%s requires a positive angle in radians\n", arg);
	return 2;
      }
      if (!strcmp(arg, "--bao-z") && !(command->bao_redshift > 0.)) {
	fprintf(stderr, "--bao-z requires a positive redshift\n");
	return 2;
      }
      if (!strcmp(arg, "--reionization-z"))
	command->reionization_redshift_set = 1;
      if (!strcmp(arg, "--reionization-fraction")) {
	if (!(command->reionization_fraction >= 0. &&
	      command->reionization_fraction <= 1.5)) {
	  fprintf(stderr,
		  "--reionization-fraction must be between 0 and 1.5\n");
	  return 2;
	}
	command->solver.reionization_fraction = &command->reionization_fraction;
      }
      if (!strncmp(arg, "--helium-reionization-",
		   sizeof "--helium-reionization-" - 1))
	command->helium_profile_set = 1;
      if (!strcmp(arg, "--helium-reionization-start-z"))
	command->helium_start_set = 1;
      if (!strcmp(arg, "--reionization-width") &&
	  !(command->solver.tanh_reionization_width >= .1 &&
	    command->solver.tanh_reionization_width <= 3.)) {
	fprintf(stderr, "--reionization-width must be between 0.1 and 3\n");
	return 2;
      }
      if (!strcmp(arg, "--reionization-complete-z") ||
	  !strcmp(arg, "--reionization-power") ||
	  !strcmp(arg, "--reionization-smoothing-width"))
	command->solver.exponential_reionization = 1;
      if (!strcmp(arg, "--hmcode-eta-baryon"))
	command->feedback.baryon_eta_set = 1;
      if (!strcmp(arg, "--hmcode-a-baryon") &&
	  !(command->feedback.baryon_concentration > 0.))
	return 2;
    }
  }
  int lensing_likelihood = command->solver.planck_lensing;
  int plik_likelihood = command->solver.planck_plik;
  int planck_likelihood =
      command->solver.planck_low || lensing_likelihood || plik_likelihood;
  int high_ell_likelihood = lensing_likelihood || plik_likelihood;
  if (command->score_file) {
    if (!only_score_options || !planck_likelihood ||
	!(command->solver.a_planck > 0.) ||
	(command->nuisance_file && !plik_likelihood)) {
      fprintf(stderr, "--score-spectra requires Planck selections and a paired "
		      "--points file, with no solver options\n");
      return 2;
    }
    return 0;
  }
  if (command->full_radiation &&
      (command->vectors || command->history_only || command->source_windows ||
       command->line_21cm))
    return 2;
  if (command->print_lens_cross &&
      (!command->explicit_scalar || command->spectra_only ||
       (planck_likelihood && !command->power_law)))
    return 2;
  if ((command->limber_phi_lmin || command->acoustic_grid ||
       command->lens_template || command->print_lens_cross) &&
      (command->vectors || command->line_21cm || command->source_windows ||
       command->matter_power || command->history_only ||
       (command->acoustic_grid && command->omk != 0.)))
    return 2;
  if ((command->vector_parameters && !command->vectors) ||
      (command->vectors &&
       (command->explicit_scalar || command->history_only ||
	command->source_windows || command->line_21cm ||
	command->matter_power || command->solver.scalar_initial ||
	command->tensors || command->halofit || command->nonlinear_ratio ||
	command->lens_lmax || command->lensing_amplitude_set ||
	command->spectra_only || planck_likelihood || c->sum_mnu != 0. ||
	command->omk || command->w0 != -1. || command->wa))) {
    fprintf(stderr, "Vector-only spectra require --vectors --sum-mnu 0 and "
		    "flat Lambda CDM\n");
    return 2;
  }

  /* The high-ell power-law run has no checkpoint support limits. Match
   * the wider reference band unless the user supplied endpoints. */
  if (high_ell_likelihood && command->power_law && !command->k_min &&
      !command->k_max) {
    command->k_min = policy_constants.cmb_projection.k_min_mpc_inv;
    command->k_max = policy_constants.cmb_projection.k_max_mpc_inv;
  }
  /* Store checkpoint predictions by default. */
  if (!command->history_only && !command->c_scalar) {
    command->c_scalar = 1;
    if (!planck_likelihood)
      command->spectra_only = 1;
    if (!command->k_min && !command->k_max) {
      command->k_min = 1.e-4;
      command->k_max = high_ell_likelihood ? .5 : .02;
    }
  }
  if (!command->solver.lmax) {
    int lmax = command->solver.planck_low ? PLANCK_LOW_MAX_MULTIPOLE : 20;

    if (lensing_likelihood)
      lmax = PLANCK_PR3_LENSING_LMAX;
    if (plik_likelihood)
      lmax = CMB_HIGH_MIN_ELL;
    command->solver.lmax = command->c_scalar ? lmax : 2600;
  }
  if (command->c_scalar) {
    int dense = high_ell_likelihood && !command->k_nodes && !command->omk;
    if (!command->lens_lmax) {
      command->lens_lmax = command->solver.lmax + CMB_LENS_ELL_PADDING;
      if (dense &&
	  command->lens_lmax < (int)policy_constants.cmb_projection.lens_lmax)
	command->lens_lmax = (int)policy_constants.cmb_projection.lens_lmax;
    }
    if (dense) {
      command->acoustic_grid = 1;
      command->lens_template = 1;
      command->k_nodes = policy_constants.cmb_projection.k_nodes;
      if (!command->limber_phi_lmin)
	command->limber_phi_lmin =
	    policy_constants.cmb_projection.limber_phi_lmin;
    } else if (!command->k_nodes)
      command->k_nodes = high_ell_likelihood ? 257 : 33;
  }
  if ((command->primordial_parameters && !command->power_law) ||
      (command->tensor_parameters && !command->tensors) ||
      !(command->primordial_power.scalar_pivot > 0.) ||
      !(command->primordial_power.tensor_pivot > 0.) ||
      command->primordial_power.tensor_ratio < 0. ||
      (command->tensor_amplitude_set &&
       command->primordial_power.tensor_normalization ==
	   CAMB_TENSOR_RATIO_AT_PIVOT))
    return 2;
  if (command->primordial_power.tensor_normalization ==
	  CAMB_TENSOR_RATIO_AT_PIVOT &&
      !command->tensor_index_set) {
    camb_initial_power_law_t *power = &command->primordial_power;
    const double ratio = power->tensor_ratio / 8.;

    if (power->tensor_running != 0.) {
      fprintf(
	  stderr,
	  "--primordial-ntrun requires --primordial-nt with --primordial-r\n");
      return 2;
    }
    /* Match the CAMB 1.6.6 InitialPowerLaw inflation consistency defaults. */
    power->tensor_index = -ratio * (2. - power->scalar_index - ratio);
    power->tensor_running = ratio * (ratio + power->scalar_index - 1.);
  }
  if (command->omk != 0. && !command->history_only &&
      (!command->c_scalar || command->line_21cm || command->source_windows))
    return 2;
  if (command->lensing_amplitude_set &&
      (!command->c_scalar || command->history_only || command->matter_power ||
       command->line_21cm || command->source_windows ||
       command->lensing_amplitude < 0.))
    return 2;
  if (command->feedback.min_kh_set &&
      (command->halofit < CAMB_HALOFIT_SMITH ||
       command->halofit > CAMB_HALOFIT_CASARINI ||
       command->feedback.min_kh < 0.))
    return 2;
  if ((command->feedback.baryon_concentration ||
       command->feedback.baryon_eta_set) &&
      command->halofit != CAMB_HALOFIT_MEAD2015 &&
      command->halofit != CAMB_HALOFIT_MEAD2016)
    return 2;
  if ((command->feedback.log_agn_temperature != 0. &&
       (command->halofit != CAMB_HALOFIT_MEAD2020_FEEDBACK ||
	!(command->feedback.log_agn_temperature > 0.))) ||
      !*command->db ||
      ((command->second_order || command->print_transfers) &&
       !command->matter_power) ||
      (command->sigma_selected &&
       (!command->matter_power || !(command->sigma_radius > 0.))) ||
      (command->solver.scalar_initial &&
       (!command->c_scalar || command->history_only)) ||
      (command->matter_power &&
       (!(command->matter_redshift >= 0.) || command->line_21cm ||
	command->source_windows || command->tensors ||
	(command->halofit && command->second_order) ||
	(command->nonlinear_ratio && command->second_order) ||
	command->spectra_only || planck_likelihood)) ||
      (command->nonlinear_ratio &&
       (!command->c_scalar || command->history_only || command->line_21cm ||
	command->source_windows || command->halofit)) ||
      (command->solver.omit_helium_second && !command->history_only &&
       !command->c_scalar) ||
      (command->solver.reionization_fraction && !command->history_only &&
       !command->c_scalar) ||
      (command->bao_redshift && !command->history_only) ||
      ((command->cosmomc_theta || command->theta_star) &&
       (command->hubble_set ||
	(command->cosmomc_theta && command->theta_star) ||
	(!command->history_only && !command->c_scalar))) ||
      (command->reionization_redshift_set &&
       (command->reionization_tau_set ||
	command->solver.fixed_reionization_redshift < 0. ||
	command->solver.fixed_reionization_redshift >
	    policy_constants.cmb_history.reionization_max_z ||
	(!command->history_only && !command->c_scalar))) ||
      (command->helium_profile_set &&
       (command->solver.omit_helium_second ||
	(!command->history_only && !command->c_scalar))) ||
      (command->solver.tanh_reionization_width &&
       (command->solver.exponential_reionization ||
	(!command->history_only && !command->c_scalar))) ||
      (command->solver.exponential_reionization && !command->history_only &&
       !command->c_scalar) ||
      (command->power_law &&
       (!command->c_scalar || command->spectra_only ||
	!(command->primordial_power.scalar_amplitude > 0.) ||
	command->history >= 0 || command->factor || command->window ||
	command->run || command->refinement_count)) ||
      (command->primordial_power.tensor_amplitude != 0. &&
       (!command->power_law || !command->tensors ||
	!(command->primordial_power.tensor_amplitude > 0.))) ||
      (command->counts_bias_grid &&
       (command->counts_table || command->counts.bias)) ||
      (command->line_21cm &&
       (command->source_windows || command->tensors || command->halofit ||
	!(command->line.redshift > 0.) || !(command->line.sigma > 0.))) ||
      ((command->cross_line.redshift || command->cross_line.sigma) &&
       (!command->line_21cm ||
	(command->line_terms & CAMB_21CM_REIONIZATION_POLARIZATION) ||
	!(command->cross_line.redshift > 0.) ||
	!(command->cross_line.sigma > 0.))) ||
      (!command->line_21cm && (command->line.redshift || command->line.sigma ||
			       command->line_terms)) ||
      (command->source_windows &&
       ((command->counts_table || command->counts_bias_grid
	     ? command->counts.sigma || command->counts.redshift
	     : !(command->counts.sigma > 0.)) ||
	(command->lensing_table
	     ? command->lensing.sigma || command->lensing.redshift
	     : !(command->lensing.sigma > 0.)) ||
	command->counts.redshift < 0. || command->lensing.redshift < 0. ||
	command->tensors || command->halofit)) ||
      (!command->source_windows &&
       (command->counts_table || command->lensing_table ||
	command->counts_bias_grid || command->counts.redshift ||
	command->counts.sigma || command->counts.bias ||
	command->lensing.redshift || command->lensing.sigma ||
	command->count_terms.redshift_distortion ||
	command->count_terms.radial_velocity ||
	command->count_terms.time_delay || command->count_terms.isw ||
	command->count_terms.potential || command->count_terms.doppler ||
	command->count_terms.omit_density ||
	command->count_terms.magnification ||
	command->count_terms.count_slope)) ||
      (command->c_scalar &&
       (command->history_only || (command->planck && !planck_likelihood) ||
	(command->nuisance_file && !plik_likelihood) ||
	!(command->k_min > 0. && command->k_min < command->k_max) ||
	!(command->k_nodes % 2) || command->lens_lmax <= command->solver.lmax ||
	command->lens_lmax > ANGULAR_GRID_MAX_ELL || c->helium_y > .5)) ||
      (!command->c_scalar &&
       (command->k_min || command->k_max || command->k_nodes ||
	command->tensors || command->halofit || command->lens_lmax ||
	(!command->history_only && (command->w0 != -1. || command->wa != 0.)) ||
	command->solver.lmax < CMB_HIGH_MIN_ELL)) ||
      !(command->w0 + command->wa <= 0.) ||
      (!command->history_only && !command->power_law &&
       (command->history < 0 || command->factor <= 0. ||
	command->window <= 0. || c->temperature != 0.)) ||
      (command->history_only &&
       (command->run || command->history >= 0 || command->factor != 0. ||
	command->window != 0. || command->planck || command->nuisance_file ||
	command->refinement_count || command->spectra_only ||
	planck_likelihood || c->temperature < 0. || c->helium_y > .5)) ||
      (!command->history_only && !command->power_law && !command->run) ||
      (command->spectra_only &&
       (command->nuisance_file || command->planck || planck_likelihood)) ||
      (planck_likelihood &&
       (command->matter_power || command->line_21cm ||
	command->source_windows ||
	(command->solver.planck_low &&
	 command->solver.lmax < PLANCK_LOW_MAX_MULTIPOLE) ||
	(lensing_likelihood &&
	 command->solver.lmax < PLANCK_PR3_LENSING_LMAX) ||
	(plik_likelihood && command->solver.lmax < CMB_HIGH_MIN_ELL))) ||
      command->solver.a_planck <= 0. ||
      (!planck_likelihood && command->solver.a_planck != 1.) ||
      c->hubble <= 0. || c->omega_b <= 0. || c->omega_c <= 0. ||
      c->neff <= 0. || c->sum_mnu < 0. || c->tau < 0. || c->tau >= 1. ||
      c->helium_y < 0. || c->helium_y >= 1. || c->accuracy < CAMB_MIN_BOOST ||
      c->accuracy > CAMB_MAX_BOOST) {
    fprintf(stderr, "Invalid CMB selection or cosmological input\n");
    return 2;
  }
  return 0;
}

static char *read_nuisance_file(const char *path)
{
  FILE *file = binary_open(path);
  char *text = NULL;
  long size;

  if (!file)
    return NULL;
  if (fseek(file, 0, SEEK_END) || (size = ftell(file)) < 0 ||
      size > CLI_FILE_READ_MAX || fseek(file, 0, SEEK_SET))
    goto out_close;
  text = calloc((size_t)size + 1, 1);
  if (text && (fread(text, 1, (size_t)size, file) != (size_t)size ||
	       memchr(text, 0, (size_t)size))) {
    free(text);
    text = NULL;
  }
out_close:
  fclose(file);
  return text;
}

static int cmb_store_primordial(const CmbCommand *command, const char *dbpath,
				const char *self,
				derived_primordial_t *primordial)
{
  spectrum_archive_t archive = {0};
  spectrum_point_t *points = NULL;
  checkpoint_t *db = NULL;
  spectrum_summary_t summary;
  char error[DIAGNOSTICS_ERROR_BUFFER] = {0}, name[STORE_NAME_BUFFER],
       selection[2 * SHA256_HEX_LENGTH], digest[SHA256_HEX_BUFFER],
       run_digest[SHA256_HEX_BUFFER], reader[SHA256_HEX_BUFFER];
  int created = 0, rc = 1;

  if (load_analysis_archive(dbpath, command->run, &archive)) {
    fprintf(stderr, "Cannot load requested checkpoint run\n");
    goto out_release;
  }
  if (command->refinement_count && checkpoint_open(dbpath, 1, &db))
    goto out_release;
  snprintf(selection, sizeof selection, "%d/%a/%a", command->history,
	   command->factor, command->window);
  digest_hex((const unsigned char *)selection, strlen(selection), digest);
  for (size_t i = 0; i < command->refinement_count; ++i) {
    const char *refinement = command->refinements[i];
    char child[SHA256_HEX_BUFFER];

    if (spectrum_select_refinement(db, refinement, parent_catalog, &archive)) {
      status_error(db, "CMB refinement selection");
      goto out_release;
    }
    digest_hex((const unsigned char *)refinement, strlen(refinement), child);
    memcpy(selection, digest, SHA256_HEX_LENGTH);
    memcpy(selection + SHA256_HEX_LENGTH, child, SHA256_HEX_LENGTH);
    digest_hex((const unsigned char *)selection, sizeof selection, digest);
  }
  points = calloc(SPECTRUM_GRID_NODES, sizeof *points);
  if (!points || stopped())
    goto out_release;
  if (spectrum_construct(&archive, command->history, command->factor,
			 command->window, points, SPECTRUM_GRID_NODES, &summary,
			 error, sizeof error)) {
    fprintf(stderr, "Spectrum construction refused: %s\n", error);
    goto out_release;
  }
  digest_hex((const unsigned char *)command->run, strlen(command->run),
	     run_digest);
  snprintf(name, sizeof name, "cmb-%.64s-%.59s", run_digest, digest);
  if (file_hash(self, reader) ||
      derived_save_primordial(dbpath, name, command->run, &archive,
			      command->history, command->factor,
			      command->window, &summary, points, reader,
			      provenance_build_source(), primordial, &created,
			      error, sizeof error, stopped)) {
    fprintf(stderr, "CMB primordial storage: %s\n", error);
    goto out_release;
  }
  rc = 0;
out_release:
  checkpoint_close(&db);
  free(points);
  spectrum_archive_release(&archive);
  return rc;
}

/** Check the selected PR3 products against the distributed baseline. */
static int verify_planck_products(const char *root,
				  const cmb_options_t *options,
				  char digest[SHA256_HEX_BUFFER])
{
  planck_release_t release;
  if (planck_release_select(options, &release))
    return 1;
  const planck_product_t products[] = {release.commander, release.simall,
				       release.lensing, release.plik};
  /* The configuration records product selectors separately. Hash their
   * ordered, fixed-length file digests independently of install path. */
  size_t count = 0;
  for (size_t j = 0; j < sizeof products / sizeof products[0]; ++j)
    count += products[j].count;
  unsigned char *hashes = malloc(count * SHA256_HEX_LENGTH);
  char *dir = suffix_path(root, "/");
  if (!dir || !hashes) {
    free(dir);
    free(hashes);
    return 1;
  }
  size_t bytes = 0;
  for (size_t j = 0; j < sizeof products / sizeof products[0]; ++j) {
    for (size_t i = 0; i < products[j].count; ++i) {
      const planck_input_t *input = products[j].files + i;
      char hash[SHA256_HEX_BUFFER], *file = suffix_path(dir, input->path);
      int bad = !file || file_hash(file, hash) || strcmp(hash, input->sha256);
      free(file);
      if (bad) {
	fprintf(stderr, "Planck PR3 product failed verification: %s\n",
		input->path);
	free(dir);
	free(hashes);
	return 1;
      }
      memcpy(hashes + bytes, hash, SHA256_HEX_LENGTH);
      bytes += SHA256_HEX_LENGTH;
    }
  }
  free(dir);
  digest_hex(hashes, bytes, digest);
  free(hashes);
  return 0;
}

/** Read rows z W [bias] with a consistent column count. */
static CambSplinedWindow *read_source_table(const char *path, double bias,
					    int allow_bias)
{
  FILE *file = fopen(path, "r");
  if (!file)
    return NULL;
  CambSplinedWindow *window = NULL;
  double (*rows)[3] = NULL;
  double *columns = NULL;
  size_t count = 0, capacity = 0;
  int width = 0;
  char line[512];
  while (fgets(line, sizeof line, file)) {
    if (!strchr(line, '\n') && !feof(file))
      goto out;
    char *row = line + strspn(line, " \t\r\n");
    if (!*row || *row == '#')
      continue;
    char *comment = strchr(row, '#');
    if (comment)
      *comment = 0;
    double values[3] = {0};
    char extra;
    int fields =
	sscanf(row, "%lf %lf %lf %c", values, values + 1, values + 2, &extra);
    if (fields == 2 && sscanf(row, "%*lf %*lf %c", &extra) == 1)
      goto out;
    if (fields < 2 || fields > (allow_bias ? 3 : 2) ||
	(width && fields != width))
      goto out;
    width = fields;
    if (count == capacity) {
      if (capacity > SIZE_MAX / 2 / sizeof *rows)
	goto out;
      size_t next = capacity ? 2 * capacity : 64;
      void *grown = realloc(rows, next * sizeof *rows);
      if (!grown)
	goto out;
      rows = grown;
      capacity = next;
    }
    memcpy(rows[count++], values, sizeof values);
  }
  if (ferror(file) || count < 2)
    goto out;
  columns = malloc(count * sizeof *rows);
  if (!columns)
    goto out;
  for (size_t i = 0; i < count; ++i) {
    columns[i] = rows[i][0];
    columns[count + i] = rows[i][1];
    columns[2 * count + i] = rows[i][2];
  }
  window = camb_splined_window_create(columns, columns + count,
				      width == 3 ? columns + 2 * count : NULL,
				      count, bias);
out:
  free(columns);
  free(rows);
  fclose(file);
  return window;
}

/** Read grid dimensions, wavenumbers, then one selection and bias row per z. */
static CambSplinedWindow *read_source_bias_grid(const char *path)
{
  FILE *file = fopen(path, "r");
  if (!file)
    return NULL;
  CambSplinedWindow *window = NULL;
  double *data = NULL;
  size_t nz, nk;
  const size_t max_values = SIZE_MAX / sizeof *data;
  if (fscanf(file, "%zu %zu", &nz, &nk) != 2 || nz < 2 || nk < 2 ||
      nk > max_values - 2 || nz > (max_values - nk) / (nk + 2))
    goto out;
  data = malloc((nk + nz * (nk + 2)) * sizeof *data);
  if (!data)
    goto out;
  double *k = data, *z = k + nk, *selection = z + nz, *bias = selection + nz;
  for (size_t j = 0; j < nk; ++j)
    if (fscanf(file, "%lf", &k[j]) != 1)
      goto out;
  for (size_t i = 0; i < nz; ++i) {
    if (fscanf(file, "%lf %lf", &z[i], &selection[i]) != 2)
      goto out;
    for (size_t j = 0; j < nk; ++j)
      if (fscanf(file, "%lf", &bias[i + nz * j]) != 1)
	goto out;
  }
  char extra;
  if (fscanf(file, " %c", &extra) != EOF || ferror(file))
    goto out;
  window = camb_splined_window_create_bias_grid(z, selection, nz, k, nk, bias);
out:
  free(data);
  fclose(file);
  return window;
}

/** Read nz nk, nk wavenumbers in h/Mpc, then nz redshift and ratio rows.
 */
static camb_external_nonlinear_t *read_nonlinear_ratio(const char *path)
{
  FILE *file = fopen(path, "r");
  if (!file)
    return NULL;
  camb_external_nonlinear_t *grid = NULL;
  double *data = NULL;
  size_t nz, nk;
  const size_t max_values = SIZE_MAX / sizeof *data;
  if (fseek(file, 0, SEEK_END))
    goto out;
  long length = ftell(file);
  if (length <= 0 || fseek(file, 0, SEEK_SET) ||
      fscanf(file, "%zu %zu", &nz, &nk) != 2 || nz < 2 || nk < 2 ||
      nk > max_values - 1 || nz > (max_values - nk) / (nk + 1) ||
      nz > (size_t)length / nk)
    goto out;
  size_t count = nk + nz * (nk + 1);
  data = malloc(count * sizeof *data);
  if (!data)
    goto out;
  double *kh = data, *redshift = kh + nk, *ratio = redshift + nz;
  for (size_t j = 0; j < nk; ++j)
    if (fscanf(file, "%lf", &kh[j]) != 1)
      goto out;
  for (size_t i = 0; i < nz; ++i) {
    if (fscanf(file, "%lf", &redshift[i]) != 1)
      goto out;
    for (size_t j = 0; j < nk; ++j)
      if (fscanf(file, "%lf", &ratio[i * nk + j]) != 1)
	goto out;
  }
  char extra;
  if (fscanf(file, " %c", &extra) != EOF || ferror(file))
    goto out;
  grid = camb_external_nonlinear_create(kh, nk, redshift, nz, ratio);
out:
  free(data);
  fclose(file);
  return grid;
}

static int cmb_cli(int argc, char **argv)
{
  CmbCommand command = {
      .db = "database/flow.sqlite3",
      .history = -1,
      .primordial_power =
	  {
	      .scalar_pivot = accepted_constants.planck_baseline.pivot_mpc,
	      .tensor_pivot = accepted_constants.planck_baseline.pivot_mpc,
	      .scalar_amplitude = policy_constants.spectrum.scalar_amplitude,
	      .scalar_index = accepted_constants.planck_baseline.scalar_index,
	      .tensor_normalization = CAMB_TENSOR_AMPLITUDE,
	  },
      .w0 = -1.,
      .workers = 1,
      .vector_shear = 1.,
      .solver =
	  {
	      .cosmology = {accepted_constants.planck_baseline.hubble,
			    accepted_constants.planck_baseline.omega_b,
			    accepted_constants.planck_baseline.omega_c,
			    accepted_constants.planck_baseline.optical_depth,
			    accepted_constants.planck_baseline.neutrino_mass,
			    accepted_constants.planck_baseline.neutrino_number,
			    accepted_constants.planck_baseline.helium_y, 0.,
			    1.},
	      .nuisance = "{}",
	      .a_planck = 1.,
	      .cancelled = stopped,
	  },
  };
  camb_external_nonlinear_t *nonlinear = NULL;
  derived_primordial_t primordial = {0};
  ParentLock lock = NO_LOCK;
  char *self = NULL;
  char *planck_root = NULL;
  char *dbpath = NULL, *lockpath = NULL, *nuisance = NULL;
  char planck_sha[SHA256_HEX_BUFFER] = "";
  int rc = 1;

  if (argc == 3 && (!strcmp(argv[2], "--help") || !strcmp(argv[2], "-h")))
    return cmb_help();
  command.exponential_profile = camb_exp_reionization_defaults;
  command.helium_profile.redshift =
      policy_constants.cmb_history.helium_second_transition_z;
  command.helium_profile.width =
      policy_constants.cmb_history.helium_second_transition_width;
  if (parse_cmb(argc, argv, &command))
    return 2;
  if (command.cosmomc_theta > 0.) {
    cmb_cosmology_t *c = &command.solver.cosmology;
    late_cosmology_t late = {c->hubble,
			     c->omega_b,
			     c->omega_c,
			     c->temperature > 0.
				 ? c->temperature
				 : accepted_constants.cmb_temperature_kelvin,
			     c->neff,
			     c->sum_mnu};

    if (camb_hubble_from_cosmomc_theta(&late, command.omk, command.w0,
				       command.wa, command.cosmomc_theta,
				       &c->hubble)) {
      fprintf(stderr, "Cannot solve for H0 at the requested CosmoMC theta\n");
      return 1;
    }
  }
  if (command.theta_star > 0.) {
    cmb_cosmology_t trial = command.solver.cosmology;

    if (trial.temperature == 0.)
      trial.temperature = accepted_constants.cmb_temperature_kelvin;
    if (camb_hubble_from_theta_star(&trial, command.omk, command.w0, command.wa,
				    command.theta_star,
				    &command.solver.cosmology.hubble)) {
      fprintf(stderr,
	      "Cannot solve for H0 at the requested theta-star angle\n");
      return 1;
    }
  }
  /* CAMB transfer-only runs disable reionization. Retain explicit profiles
   * for users who want late Thomson drag in the matter calculation. */
  if (command.reionization_redshift_set ||
      (command.matter_power && !command.reionization_tau_set &&
       !command.solver.exponential_reionization &&
       !command.solver.tanh_reionization_width && !command.helium_profile_set &&
       !command.solver.reionization_fraction &&
       !command.solver.omit_helium_second))
    command.solver.cosmology.tau = 0.;
  if (command.helium_profile_set) {
    if (!command.helium_start_set)
      command.helium_profile.start_redshift =
	  command.helium_profile.redshift +
	  policy_constants.cmb_history.helium_window_sigmas *
	      command.helium_profile.width;
    command.solver.helium_reionization = &command.helium_profile;
  }
  if (command.solver.exponential_reionization)
    command.solver.exponential_profile = &command.exponential_profile;
  if (command.history_only) {
    if (command.solver.cosmology.temperature == 0.)
      command.solver.cosmology.temperature =
	  accepted_constants.cmb_temperature_kelvin;
    return cmb_print_history(&command.solver, command.omk, command.w0,
			     command.wa, command.bao_redshift);
  }
  CambSplinedWindow *counts_table = NULL, *lensing_table = NULL;
  camb_source_window_t counts = {.gaussian = &command.counts};
  camb_source_window_t lensing = {.gaussian = &command.lensing};
  if (command.counts_bias_grid) {
    counts_table = read_source_bias_grid(command.counts_bias_grid);
    if (!counts_table) {
      fprintf(stderr, "Invalid source bias grid: %s\n",
	      command.counts_bias_grid);
      goto out_close;
    }
    counts = (camb_source_window_t){.splined = counts_table};
  }
  if (command.counts_table) {
    counts_table =
	read_source_table(command.counts_table, command.counts.bias, 1);
    if (!counts_table) {
      fprintf(stderr, "Invalid source table: %s\n", command.counts_table);
      goto out_close;
    }
    counts = (camb_source_window_t){.splined = counts_table};
  }
  if (command.lensing_table) {
    lensing_table = read_source_table(command.lensing_table, 1., 0);
    if (!lensing_table) {
      fprintf(stderr, "Invalid source table: %s\n", command.lensing_table);
      goto out_close;
    }
    lensing = (camb_source_window_t){.splined = lensing_table};
  }
  if (command.nonlinear_ratio) {
    nonlinear = read_nonlinear_ratio(command.nonlinear_ratio);
    if (!nonlinear) {
      fprintf(stderr, "Invalid external nonlinear ratio grid: %s\n",
	      command.nonlinear_ratio);
      goto out_close;
    }
  }
  const cmb_c_projection_t projection = {
      .workers = command.workers,
      .limber_phi_lmin = command.limber_phi_lmin,
      .acoustic_grid = command.acoustic_grid,
      .lens_template = command.lens_template,
      .print_lens_cross = command.print_lens_cross,
      .print_transfers = command.print_transfers,
      .full_radiation = command.full_radiation,
      .k_min = command.k_min,
      .k_max = command.k_max,
      .k_count = command.k_nodes,
      .lens_lmax = command.lens_lmax,
      .tensors = command.tensors,
      .halofit = command.halofit,
      .lensing_amplitude = command.lensing_amplitude,
      .lensing_amplitude_set = command.lensing_amplitude_set,
      .feedback = command.feedback,
      .w0 = command.w0,
      .wa = command.wa,
      .omk = command.omk,
      .external_nonlinear = nonlinear,
      .power_law = command.power_law ? &command.primordial_power : NULL,
  };
  command.solver.c_projection = &projection;
  int planck_likelihood = command.solver.planck_low ||
			  command.solver.planck_lensing ||
			  command.solver.planck_plik;

  if (!command.power_law || planck_likelihood) {
    self = self_path();
    if (!self)
      goto out_close;
  }
  if (planck_likelihood) {
    const char *planck_dir =
	command.planck ? command.planck : getenv("PLANCK_ROOT");

    planck_root =
	planck_dir ? suffix_path(planck_dir, "/baseline/plc_3.0")
		   : sibling_path(self, "../obj/planck_data/baseline/plc_3.0");
    if (!planck_root ||
	verify_planck_products(planck_root, &command.solver, planck_sha)) {
      fprintf(stderr, "Extracted Planck PR3 data failed verification\n");
      goto out_close;
    }
    if (command.nuisance_file) {
      nuisance = read_nuisance_file(command.nuisance_file);
      if (!nuisance) {
	fprintf(stderr, "Cannot read the Planck nuisance JSON file\n");
	goto out_close;
      }
      command.solver.nuisance = nuisance;
    }
    command.solver.planck_root = planck_root;
    command.solver.planck_sha256 = planck_sha;
  }
  if (command.score_file) {
    rc = cmb_print_planck_file(&command.solver, command.score_file);
    goto out_close;
  }
  if (command.power_law) {
    if (command.solver.cosmology.temperature == 0.)
      command.solver.cosmology.temperature =
	  accepted_constants.cmb_temperature_kelvin;
    if (command.vectors) {
      rc = cmb_print_vectors(&command.solver, NULL, command.vector_shear,
			     command.magnetic_stress);
      goto out_close;
    }
    if (command.line_21cm) {
      rc = cmb_print_21cm(
	  &command.solver, NULL, &command.primordial_power, &command.line,
	  command.cross_line.sigma > 0. ? &command.cross_line : NULL,
	  command.k_min, command.k_max, command.k_nodes, command.w0, command.wa,
	  command.line_terms);
      goto out_close;
    }
    if (command.matter_power) {
      rc =
	  cmb_print_matter_power(&command.solver, NULL, command.matter_redshift,
				 command.second_order, command.sigma_radius);
      goto out_close;
    }
    if (!command.source_windows) {
      rc = cmb_print_c_scalar(&command.solver, NULL);
      goto out_close;
    }
    rc = cmb_print_windows(&command.solver, NULL, &command.primordial_power,
			   &counts, &lensing, &command.count_terms,
			   command.k_min, command.k_max, command.k_nodes,
			   command.w0, command.wa);
    goto out_close;
  }
  rc = 1;
  dbpath = canonical_db(command.db);
  if (!dbpath || !(lockpath = suffix_path(dbpath, ".parent.lock")) ||
      (lock = lock_db(lockpath)) == NO_LOCK) {
    fprintf(stderr, "Cannot acquire the CMB database lock\n");
    goto out_close;
  }
  if (cmb_store_primordial(&command, dbpath, self, &primordial))
    goto out_close;
  command.solver.cosmology.temperature =
      accepted_constants.cmb_temperature_kelvin;
  if ((command.spectra_only || planck_likelihood) && !command.line_21cm &&
      !command.source_windows) {
    command.solver.planck_sha256 = planck_sha;
    rc = cmb_evaluate(dbpath, command.run, &primordial, &command.solver);
    goto out_close;
  }
  unlock_db(lock);
  lock = NO_LOCK;
  if (command.vectors) {
    rc = cmb_print_vectors(&command.solver, &primordial, command.vector_shear,
			   command.magnetic_stress);
    goto out_close;
  }
  if (command.line_21cm) {
    rc = cmb_print_21cm(&command.solver, &primordial, NULL, &command.line,
			command.cross_line.sigma > 0. ? &command.cross_line
						      : NULL,
			command.k_min, command.k_max, command.k_nodes,
			command.w0, command.wa, command.line_terms);
    goto out_close;
  }
  if (command.source_windows) {
    rc =
	cmb_print_windows(&command.solver, &primordial, NULL, &counts, &lensing,
			  &command.count_terms, command.k_min, command.k_max,
			  command.k_nodes, command.w0, command.wa);
    goto out_close;
  }
  rc = command.matter_power
	   ? cmb_print_matter_power(&command.solver, &primordial,
				    command.matter_redshift,
				    command.second_order, command.sigma_radius)
	   : cmb_print_c_scalar(&command.solver, &primordial);
out_close:
  camb_external_nonlinear_free(nonlinear);
  camb_splined_window_free(lensing_table);
  camb_splined_window_free(counts_table);
  derived_primordial_release(&primordial);
  unlock_db(lock);
  free(nuisance);
  free(lockpath);
  free(dbpath);
  free(planck_root);
  free(self);
  return rc;
}

static int show_help(void)
{
  usage();
  return 0;
}

static int show_version(void)
{
  printf("flow 0.1.57 parent; SQLite %s; SIMD %d\n",
	 checkpoint_sqlite_version(), vacuum_simd_width());
  return 0;
}

static int selection_check_cli(void)
{
  int bad = spectrum_selection_check();

  printf("{\"event\":\"selection_fixture\",\"synthetic\":true,\"archive_"
	 "abi\":%d,"
	 "\"workers_started\":0,\"sql_writes\":false,\"passed\":%s}\n",
	 SPECTRUM_ARCHIVE_ABI, bad ? "false" : "true");
  return bad;
}

static int derived_check_cli(void)
{
  int bad = derived_check();

  printf("{\"event\":\"derived_fixture\",\"synthetic\":true,\"derived_abi\":"
	 "%d,"
	 "\"in_memory_sql\":true,\"workers_started\":0,\"sql_writes\":false,"
	 "\"passed\":%s}\n",
	 derived_abi(), bad ? "false" : "true");
  return bad;
}

static const struct {
  const char *name;
  int (*handler)(int argc, char **argv);
  int (*no_args)(void);
} commands[] = {
    {"run", run_cli},
    {"cmb", cmb_cli},
    {"init-db", init_cli},
    {"registry", checkpoint_cli},
    {"checkpoint-production", checkpoint_cli},
    {"checkpoint-smoke", checkpoint_cli},
    {"refine", checkpoint_cli},
    {"spectrum", spectrum_cli},
    {"convergence", spectrum_cli},
    {"transfer", transfer_cli},
    {"derived", derived_cli},
    {"transfer-stored", derived_cli},
    {"late-background", late_cli},
    {"saha-equilibrium", saha_cli},
    {"recombination", recombination_cli},
    {"build-check", NULL, build_check_cli},
    {"background-check", NULL, late_check_cli},
    {"selection-check", NULL, selection_check_cli},
    {"derived-check", NULL, derived_check_cli},
    {"transfer-check", NULL, transfer_check},
    {"help", NULL, show_help},
    {"--help", NULL, show_help},
    {"-h", NULL, show_help},
    {"--version", NULL, show_version},
};

static int cli(int argc, char **argv)
{
  if (argc < 2) {
    usage();
    return 2;
  }
  for (size_t i = 0; i < sizeof commands / sizeof commands[0]; ++i) {
    if (strcmp(argv[1], commands[i].name))
      continue;
    if (argc == 3 && !strcmp(argv[2], "--help") &&
	commands[i].handler != cmb_cli)
      return show_help();
    if (commands[i].handler)
      return commands[i].handler(argc, argv);
    if (argc == 2)
      return commands[i].no_args();
    fprintf(stderr, "%s takes no arguments\n", argv[1]);
    return 2;
  }
  fprintf(stderr, "Unknown command '%s'. See 'flow help'.\n", argv[1]);
  return 2;
}

#ifdef _WIN32
int wmain(int argc, wchar_t **argv)
{
  char **args = calloc((size_t)argc + 1, sizeof *args);
  if (!args)
    return 1;
  int rc = 1;
  for (int i = 0; i < argc; ++i)
    if (!(args[i] = utf8(argv[i])))
      goto end;
  if (!SetConsoleCtrlHandler(on_console, TRUE))
    goto end;
  rc = cli(argc, args);
  SetConsoleCtrlHandler(on_console, FALSE);
end:
  for (int i = 0; i < argc; ++i)
    free(args[i]);
  free(args);
  return rc;
}
#else
int main(int argc, char **argv)
{
  struct sigaction sa = {0};
  sa.sa_handler = on_signal;
  sigemptyset(&sa.sa_mask);
  if (sigaction(SIGINT, &sa, NULL) || sigaction(SIGTERM, &sa, NULL))
    return 1;
  return cli(argc, argv);
}
#endif
