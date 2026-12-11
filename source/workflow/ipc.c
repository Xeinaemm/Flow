/* Portable fieldwise IPC codec: exact IEEE binary64 bit patterns. */
#include <float.h>
#include <workflow/ipc.h>
#include <limits.h>
#include <math.h>
#include <string.h>
#if CHAR_BIT != 8 || DBL_MANT_DIG != 53 || DBL_MAX_EXP != 1024
#error Unsupported IPC numerical representation
#endif
/* All known message layouts are less than WORKFLOW_IPC_FRAME_BYTES. The reader also
 * verifies exact payload length and reserved zero bytes. */
typedef struct {
  unsigned char *p;
  size_t pos;
} Writer;
typedef struct {
  const unsigned char *p;
  size_t pos, end;
  int bad;
} Reader;
static void put32(Writer *w, uint32_t v)
{
  for (unsigned i = 0; i < 4; ++i)
    w->p[w->pos++] = (unsigned char)(v >> (8 * i));
}
static void put64(Writer *w, uint64_t v)
{
  for (unsigned i = 0; i < 8; ++i)
    w->p[w->pos++] = (unsigned char)(v >> (8 * i));
}
static void putf(Writer *w, double x)
{
  uint64_t v;
  memcpy(&v, &x, sizeof v);
  put64(w, v);
}
static uint32_t get32(Reader *r)
{
  uint32_t v = 0;
  if (r->pos + 4 > r->end) {
    r->bad = 1;
    return 0;
  }
  for (unsigned i = 0; i < 4; ++i)
    v |= (uint32_t)r->p[r->pos++] << (8 * i);
  return v;
}
static uint64_t get64(Reader *r)
{
  uint64_t v = 0;
  if (r->pos + 8 > r->end) {
    r->bad = 1;
    return 0;
  }
  for (unsigned i = 0; i < 8; ++i)
    v |= (uint64_t)r->p[r->pos++] << (8 * i);
  return v;
}
static double getf(Reader *r)
{
  uint64_t v = get64(r);
  double x;
  memcpy(&x, &v, sizeof v);
  return x;
}
static Writer begin(unsigned char *p, uint32_t type)
{
  memset(p, 0, WORKFLOW_IPC_FRAME_BYTES);
  Writer w = {p, 0};
  put32(&w, WORKFLOW_IPC_MAGIC_UINT32);
  put32(&w, IPC_ABI);
  put32(&w, type);
  put32(&w, 0);
  return w;
}
static int finish(Writer w)
{
  if (w.pos > WORKFLOW_IPC_FRAME_BYTES)
    return 1;
  uint32_t n = (uint32_t)(w.pos - WORKFLOW_IPC_HEADER_BYTES);
  w.pos = WORKFLOW_IPC_PAYLOAD_OFFSET;
  put32(&w, n);
  return 0;
}
static Reader open_frame(const unsigned char *p, uint32_t type)
{
  Reader r = {p, 0, WORKFLOW_IPC_FRAME_BYTES, 0};
  uint32_t magic = get32(&r), version = get32(&r), tag = get32(&r),
	   len = get32(&r);
  if (magic != WORKFLOW_IPC_MAGIC_UINT32 || version != IPC_ABI || tag != type ||
      len > WORKFLOW_IPC_FRAME_BYTES - WORKFLOW_IPC_HEADER_BYTES) {
    r.bad = 1;
    return r;
  }
  r.end = WORKFLOW_IPC_HEADER_BYTES + len;
  for (size_t i = r.end; i < WORKFLOW_IPC_FRAME_BYTES; ++i)
    if (p[i])
      r.bad = 1;
  return r;
}
static int closed(Reader r) { return r.bad || r.pos != r.end; }
int ipc_abi(void) { return IPC_ABI; }
int ipc_hello(unsigned char *p, const char *id)
{
  if (!p || !id || strlen(id) != WORKFLOW_IPC_BUILD_ID_BYTES)
    return 1;
  Writer w = begin(p, IPC_HELLO);
  memcpy(p + w.pos, id, WORKFLOW_IPC_BUILD_ID_BYTES);
  w.pos += WORKFLOW_IPC_BUILD_ID_BYTES;
  put32(&w, EXECUTION_ABI);
  put32(&w, SCIENCE_ABI);
  return finish(w);
}
int ipc_check_hello(const unsigned char *p, const char *id)
{
  unsigned char expected[WORKFLOW_IPC_FRAME_BYTES];
  return !p || ipc_hello(expected, id) ||
	 memcmp(p, expected, WORKFLOW_IPC_FRAME_BYTES) != 0;
}
int ipc_encode_task(unsigned char *p, const execution_task_t *t)
{
  if (!p || !t)
    return 1;
  Writer w = begin(p, IPC_TASK);
  put64(&w, t->task_id);
  put32(&w, (uint32_t)t->kind);
  put32(&w, (uint32_t)t->grid_scale);
  if (t->kind == TASK_BACKGROUND) {
    put32(&w, (uint32_t)t->payload.background.history);
    putf(&w, t->payload.background.factor);
    putf(&w, t->payload.background.tolerance);
  } else if (t->kind == TASK_LQC) {
    putf(&w, t->payload.mode.field);
    putf(&w, t->payload.mode.background_tolerance);
    putf(&w, t->payload.mode.mode_tolerance);
    putf(&w, t->payload.mode.wavenumber);
    put32(&w, (uint32_t)t->payload.mode.sector);
    put32(&w, (uint32_t)t->payload.mode.profile);
  } else if (t->kind == TASK_GR) {
    putf(&w, t->payload.gr.pivot_remaining);
    putf(&w, t->payload.gr.pivot_ratio);
    putf(&w, t->payload.gr.depth);
    putf(&w, t->payload.gr.background_tolerance);
    putf(&w, t->payload.gr.mode_tolerance);
  } else
    return 1;
  return finish(w);
}
int ipc_decode_task(const unsigned char *p, execution_task_t *t)
{
  if (!p || !t)
    return 1;
  memset(t, 0, sizeof *t);
  Reader r = open_frame(p, IPC_TASK);
  t->task_id = get64(&r);
  t->kind = (int32_t)get32(&r);
  t->grid_scale = (int32_t)get32(&r);
  if (t->kind == TASK_BACKGROUND) {
    t->payload.background.history = (int32_t)get32(&r);
    t->payload.background.factor = getf(&r);
    t->payload.background.tolerance = getf(&r);
  } else if (t->kind == TASK_LQC) {
    t->payload.mode.field = getf(&r);
    t->payload.mode.background_tolerance = getf(&r);
    t->payload.mode.mode_tolerance = getf(&r);
    t->payload.mode.wavenumber = getf(&r);
    t->payload.mode.sector = (int32_t)get32(&r);
    t->payload.mode.profile = (int32_t)get32(&r);
  } else if (t->kind == TASK_GR) {
    t->payload.gr.pivot_remaining = getf(&r);
    t->payload.gr.pivot_ratio = getf(&r);
    t->payload.gr.depth = getf(&r);
    t->payload.gr.background_tolerance = getf(&r);
    t->payload.gr.mode_tolerance = getf(&r);
  } else
    return 1;
  return closed(r);
}
int ipc_encode_result(unsigned char *p, const execution_result_t *v,
		      const worker_meta_t *m)
{
  if (!p || !v || !m)
    return 1;
  Writer w = begin(p, IPC_RESULT);
  put64(&w, v->task_id);
  put32(&w, (uint32_t)v->kind);
  put32(&w, (uint32_t)v->status);
  put32(&w, (uint32_t)v->row_count);
  put32(&w, (uint32_t)v->cache_state);
  putf(&w, v->elapsed);
  putf(&w, v->cpu_seconds);
  putf(&w, v->background_seconds);
  putf(&w, v->background_cpu_seconds);
  put64(&w, m->pid);
  put64(&w, m->peak_rss_bytes);
  put64(&w, m->rss_bytes);
  put64(&w, m->private_bytes);
  putf(&w, m->start_clock);
  putf(&w, m->end_clock);
  if (v->status < 0 || v->cache_state < 0 || v->cache_state > 3 || !m->pid ||
      !isfinite(m->start_clock) || !isfinite(m->end_clock) ||
      m->end_clock < m->start_clock || !isfinite(v->elapsed) ||
      v->elapsed < 0. || !isfinite(v->cpu_seconds) || v->cpu_seconds < 0. ||
      !isfinite(v->background_seconds) || v->background_seconds < 0. ||
      !isfinite(v->background_cpu_seconds) || v->background_cpu_seconds < 0.)
    return 1;
  if (v->kind < TASK_BACKGROUND || v->kind > TASK_GR)
    return 1;
  if (v->status) {
    if (v->row_count != 0)
      return 1;
    return finish(w);
  }
  if (v->kind == TASK_BACKGROUND) {
    if (v->row_count != 1 || v->cache_state != CACHE_NONE)
      return 1;
    putf(&w, v->payload.background.bounce_field);
    putf(&w, v->payload.background.bounce_velocity);
    putf(&w, v->payload.background.onset_efolds);
    putf(&w, v->payload.background.end_efolds);
    putf(&w, v->payload.background.pivot_remaining);
    putf(&w, v->payload.background.simulation_pivot);
    putf(&w, v->payload.background.pivot_hubble);
    putf(&w, v->payload.background.temperature);
    putf(&w, v->payload.background.reheating_efolds);
    putf(&w, v->payload.background.end_density);
    putf(&w, v->payload.background.onset_conformal);
    putf(&w, v->payload.background.constraint_error);
    putf(&w, v->payload.background.pivot_residual);
  } else if (v->kind == TASK_LQC) {
    if (v->row_count != MODE_ROWS)
      return 1;
    for (size_t i = 0; i < MODE_ROWS; ++i) {
      putf(&w, v->payload.mode.rows[i].window);
      put32(&w, (uint32_t)v->payload.mode.rows[i].level);
      putf(&w, v->payload.mode.rows[i].vacuum_real);
      putf(&w, v->payload.mode.rows[i].vacuum_frequency);
      putf(&w, v->payload.mode.rows[i].objective);
      put32(&w, (uint32_t)v->payload.mode.rows[i].successes);
      put64(&w, v->payload.mode.rows[i].nodes);
      putf(&w, v->payload.mode.rows[i].power);
      putf(&w, v->payload.mode.rows[i].freeze_power);
      putf(&w, v->payload.mode.rows[i].wronskian);
      putf(&w, v->payload.mode.rows[i].initial_efolds);
      putf(&w, v->payload.mode.rows[i].final_efolds);
    }
    putf(&w, v->payload.mode.diag.background_seconds);
    putf(&w, v->payload.mode.diag.background_cpu_seconds);
    putf(&w, v->payload.mode.diag.integration_seconds);
    putf(&w, v->payload.mode.diag.integration_cpu_seconds);
    putf(&w, v->payload.mode.diag.sampling_seconds);
    putf(&w, v->payload.mode.diag.sampling_cpu_seconds);
    putf(&w, v->payload.mode.diag.minimizer_seconds);
    putf(&w, v->payload.mode.diag.minimizer_cpu_seconds);
    putf(&w, v->payload.mode.diag.background_constraint);
    putf(&w, v->payload.mode.diag.onset_efolds);
    putf(&w, v->payload.mode.diag.end_efolds);
    putf(&w, v->payload.mode.diag.total_conformal);
    put64(&w, v->payload.mode.diag.evaluations);
    put64(&w, v->payload.mode.diag.objective_nodes);
    put64(&w, v->payload.mode.diag.objective_grid_passes);
    put64(&w, v->payload.mode.diag.objective_input_node_groups);
    put64(&w, v->payload.mode.diag.sampled_nodes);
    put64(&w, v->payload.mode.diag.max_grid_nodes);
    put64(&w, v->payload.mode.diag.rhs_evaluations);
    put64(&w, v->payload.mode.diag.accepted);
    put64(&w, v->payload.mode.diag.rejected);
  } else {
    if (v->row_count != LQC_GR_ROW_COUNT)
      return 1;
    for (size_t i = 0; i < LQC_GR_ROW_COUNT; ++i) {
      putf(&w, v->payload.gr.rows[i].freeze_efolds);
      putf(&w, v->payload.gr.rows[i].scalar_power);
      putf(&w, v->payload.gr.rows[i].tensor_power);
    }
    putf(&w, v->payload.gr.diag.end_efolds);
    putf(&w, v->payload.gr.diag.pivot_efolds);
    putf(&w, v->payload.gr.diag.initial_efolds);
    putf(&w, v->payload.gr.diag.crossing_efolds);
    putf(&w, v->payload.gr.diag.pivot_hubble);
    putf(&w, v->payload.gr.diag.wavenumber);
    putf(&w, v->payload.gr.diag.initial_ratio);
    putf(&w, v->payload.gr.diag.crossing_ratio);
    put64(&w, v->payload.gr.diag.accepted);
    put64(&w, v->payload.gr.diag.rejected);
    put64(&w, v->payload.gr.diag.rhs_evaluations);
  }
  return finish(w);
}
int ipc_decode_result(const unsigned char *p, execution_result_t *v,
		      worker_meta_t *m)
{
  if (!p || !v || !m)
    return 1;
  memset(v, 0, sizeof *v);
  memset(m, 0, sizeof *m);
  Reader r = open_frame(p, IPC_RESULT);
  v->task_id = get64(&r);
  v->kind = (int32_t)get32(&r);
  v->status = (int32_t)get32(&r);
  v->row_count = (int32_t)get32(&r);
  v->cache_state = (int32_t)get32(&r);
  v->elapsed = getf(&r);
  v->cpu_seconds = getf(&r);
  v->background_seconds = getf(&r);
  v->background_cpu_seconds = getf(&r);
  m->pid = get64(&r);
  m->peak_rss_bytes = get64(&r);
  m->rss_bytes = get64(&r);
  m->private_bytes = get64(&r);
  m->start_clock = getf(&r);
  m->end_clock = getf(&r);
  if (v->status < 0 || v->cache_state < 0 || v->cache_state > 3 || !m->pid ||
      !isfinite(m->start_clock) || !isfinite(m->end_clock) ||
      m->end_clock < m->start_clock || !isfinite(v->elapsed) ||
      v->elapsed < 0. || !isfinite(v->cpu_seconds) || v->cpu_seconds < 0. ||
      !isfinite(v->background_seconds) || v->background_seconds < 0. ||
      !isfinite(v->background_cpu_seconds) || v->background_cpu_seconds < 0.)
    return 1;
  if (v->kind < TASK_BACKGROUND || v->kind > TASK_GR)
    return 1;
  if (v->status) {
    if (v->row_count != 0)
      return 1;
    return closed(r);
  }
  if (v->kind == TASK_BACKGROUND) {
    if (v->row_count != 1 || v->cache_state != CACHE_NONE)
      return 1;
    v->payload.background.bounce_field = getf(&r);
    v->payload.background.bounce_velocity = getf(&r);
    v->payload.background.onset_efolds = getf(&r);
    v->payload.background.end_efolds = getf(&r);
    v->payload.background.pivot_remaining = getf(&r);
    v->payload.background.simulation_pivot = getf(&r);
    v->payload.background.pivot_hubble = getf(&r);
    v->payload.background.temperature = getf(&r);
    v->payload.background.reheating_efolds = getf(&r);
    v->payload.background.end_density = getf(&r);
    v->payload.background.onset_conformal = getf(&r);
    v->payload.background.constraint_error = getf(&r);
    v->payload.background.pivot_residual = getf(&r);
  } else if (v->kind == TASK_LQC) {
    if (v->row_count != MODE_ROWS)
      return 1;
    for (size_t i = 0; i < MODE_ROWS; ++i) {
      v->payload.mode.rows[i].window = getf(&r);
      v->payload.mode.rows[i].level = (int32_t)get32(&r);
      v->payload.mode.rows[i].vacuum_real = getf(&r);
      v->payload.mode.rows[i].vacuum_frequency = getf(&r);
      v->payload.mode.rows[i].objective = getf(&r);
      v->payload.mode.rows[i].successes = (int32_t)get32(&r);
      v->payload.mode.rows[i].nodes = get64(&r);
      v->payload.mode.rows[i].power = getf(&r);
      v->payload.mode.rows[i].freeze_power = getf(&r);
      v->payload.mode.rows[i].wronskian = getf(&r);
      v->payload.mode.rows[i].initial_efolds = getf(&r);
      v->payload.mode.rows[i].final_efolds = getf(&r);
    }
    v->payload.mode.diag.background_seconds = getf(&r);
    v->payload.mode.diag.background_cpu_seconds = getf(&r);
    v->payload.mode.diag.integration_seconds = getf(&r);
    v->payload.mode.diag.integration_cpu_seconds = getf(&r);
    v->payload.mode.diag.sampling_seconds = getf(&r);
    v->payload.mode.diag.sampling_cpu_seconds = getf(&r);
    v->payload.mode.diag.minimizer_seconds = getf(&r);
    v->payload.mode.diag.minimizer_cpu_seconds = getf(&r);
    v->payload.mode.diag.background_constraint = getf(&r);
    v->payload.mode.diag.onset_efolds = getf(&r);
    v->payload.mode.diag.end_efolds = getf(&r);
    v->payload.mode.diag.total_conformal = getf(&r);
    v->payload.mode.diag.evaluations = get64(&r);
    v->payload.mode.diag.objective_nodes = get64(&r);
    v->payload.mode.diag.objective_grid_passes = get64(&r);
    v->payload.mode.diag.objective_input_node_groups = get64(&r);
    v->payload.mode.diag.sampled_nodes = get64(&r);
    v->payload.mode.diag.max_grid_nodes = get64(&r);
    v->payload.mode.diag.rhs_evaluations = get64(&r);
    v->payload.mode.diag.accepted = get64(&r);
    v->payload.mode.diag.rejected = get64(&r);
  } else {
    if (v->row_count != LQC_GR_ROW_COUNT)
      return 1;
    for (size_t i = 0; i < LQC_GR_ROW_COUNT; ++i) {
      v->payload.gr.rows[i].freeze_efolds = getf(&r);
      v->payload.gr.rows[i].scalar_power = getf(&r);
      v->payload.gr.rows[i].tensor_power = getf(&r);
    }
    v->payload.gr.diag.end_efolds = getf(&r);
    v->payload.gr.diag.pivot_efolds = getf(&r);
    v->payload.gr.diag.initial_efolds = getf(&r);
    v->payload.gr.diag.crossing_efolds = getf(&r);
    v->payload.gr.diag.pivot_hubble = getf(&r);
    v->payload.gr.diag.wavenumber = getf(&r);
    v->payload.gr.diag.initial_ratio = getf(&r);
    v->payload.gr.diag.crossing_ratio = getf(&r);
    v->payload.gr.diag.accepted = get64(&r);
    v->payload.gr.diag.rejected = get64(&r);
    v->payload.gr.diag.rhs_evaluations = get64(&r);
  }
  return closed(r);
}
