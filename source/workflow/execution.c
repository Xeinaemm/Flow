/* Task dispatch and bounded, exact-key, process-local ownership. */
#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif
#include <workflow/execution.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif

typedef struct {
  int used;
  double field, tolerance;
  background_t bg;
} ModeCache;
typedef struct {
  int used;
  double tolerance;
  classical_background_t bg;
} GRCache;
struct execution_t {
  size_t capacity, mode_mru, gr_mru;
  ModeCache mode[WORKFLOW_EXECUTION_CACHE_MAX];
  GRCache gr[WORKFLOW_EXECUTION_CACHE_MAX];
};
static double wall_clock(void)
{
#ifdef _WIN32
  LARGE_INTEGER t, f;
  QueryPerformanceCounter(&t);
  QueryPerformanceFrequency(&f);
  return (double)t.QuadPart / (double)f.QuadPart;
#else
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
#endif
}
static double cpu_clock(void)
{
#ifdef _WIN32
  FILETIME c, e, k, u;
  if (!GetProcessTimes(GetCurrentProcess(), &c, &e, &k, &u))
    return 0.;
  ULARGE_INTEGER a, b;
  a.LowPart = k.dwLowDateTime;
  a.HighPart = k.dwHighDateTime;
  b.LowPart = u.dwLowDateTime;
  b.HighPart = u.dwHighDateTime;
  return (double)(a.QuadPart + b.QuadPart) * 1e-7;
#else
  return (double)clock() / CLOCKS_PER_SEC;
#endif
}
int execution_abi(void) { return EXECUTION_ABI; }
int execution_create(size_t capacity, execution_t **out)
{
  if (!out)
    return STATUS_INVALID;
  /* The caller must pass a new or empty owner, not overwrite a live one.
	 */
  *out = NULL;
  if (capacity > WORKFLOW_EXECUTION_CACHE_MAX)
    return STATUS_INVALID;
  execution_t *ctx = calloc(1, sizeof *ctx);
  if (!ctx)
    return 5;
  ctx->capacity = capacity;
  *out = ctx;
  return STATUS_OK;
}
void execution_clear(execution_t *ctx)
{
  if (!ctx)
    return;
  for (size_t i = 0; i < ctx->capacity; ++i) {
    background_release(&ctx->mode[i].bg);
    classical_release(&ctx->gr[i].bg);
  }
  const size_t capacity = ctx->capacity;
  memset(ctx, 0, sizeof *ctx);
  ctx->capacity = capacity;
}
void execution_destroy(execution_t **ctx)
{
  if (!ctx || !*ctx)
    return;
  execution_clear(*ctx);
  free(*ctx);
  *ctx = NULL;
}
static int mode_background(execution_t *ctx, const perturbation_task_t *t,
			   const background_t **bg, execution_result_t *r)
{
  for (size_t i = 0; i < ctx->capacity; ++i) {
    ModeCache *s = &ctx->mode[i];
    if (s->used && memcmp(&s->field, &t->field, sizeof(double)) == 0 &&
	s->tolerance == t->background_tolerance) {
      ctx->mode_mru = i;
      *bg = &s->bg;
      r->cache_state = CACHE_HIT;
      return 0;
    }
  }
  size_t i = 0;
  while (i < ctx->capacity && ctx->mode[i].used)
    ++i;
  if (i == ctx->capacity)
    i = ctx->capacity == 2 ? 1 - ctx->mode_mru : 0;
  ModeCache *s = &ctx->mode[i];
  background_t fresh;
  const double wall = wall_clock(), cpu = cpu_clock();
  int status = background_build(t->field, t->background_tolerance, 1, &fresh,
				sizeof fresh);
  r->background_seconds = wall_clock() - wall;
  r->background_cpu_seconds = cpu_clock() - cpu;
  if (status)
    return status;
  r->cache_state = s->used ? CACHE_EVICT : CACHE_MISS;
  background_release(&s->bg);
  s->bg = fresh;
  s->used = 1;
  s->field = t->field;
  s->tolerance = t->background_tolerance;
  ctx->mode_mru = i;
  *bg = &s->bg;
  return 0;
}
static int gr_background(execution_t *ctx, const gr_task_t *t,
			 const classical_background_t **bg,
			 execution_result_t *r)
{
  for (size_t i = 0; i < ctx->capacity; ++i) {
    GRCache *s = &ctx->gr[i];
    if (s->used && s->tolerance == t->background_tolerance) {
      ctx->gr_mru = i;
      *bg = &s->bg;
      r->cache_state = CACHE_HIT;
      return 0;
    }
  }
  size_t i = 0;
  while (i < ctx->capacity && ctx->gr[i].used)
    ++i;
  if (i == ctx->capacity)
    i = ctx->capacity == 2 ? 1 - ctx->gr_mru : 0;
  GRCache *s = &ctx->gr[i];
  classical_background_t fresh;
  const double wall = wall_clock(), cpu = cpu_clock();
  int status = classical_build(t->background_tolerance, &fresh, sizeof fresh);
  r->background_seconds = wall_clock() - wall;
  r->background_cpu_seconds = cpu_clock() - cpu;
  if (status)
    return status;
  r->cache_state = s->used ? CACHE_EVICT : CACHE_MISS;
  classical_release(&s->bg);
  s->bg = fresh;
  s->used = 1;
  s->tolerance = t->background_tolerance;
  ctx->gr_mru = i;
  *bg = &s->bg;
  return 0;
}
int execution_run(execution_t *ctx, const execution_task_t *t, size_t task_size,
		  execution_result_t *r, size_t out_size)
{
  if (!r || out_size != sizeof *r)
    return STATUS_INVALID;
  memset(r, 0, sizeof *r);
  r->status = STATUS_INVALID;
  if (!ctx || !t || task_size != sizeof *t)
    return STATUS_INVALID;
  r->task_id = t->task_id;
  r->kind = t->kind;
  const double wall = wall_clock(), cpu = cpu_clock();
  int status = STATUS_INVALID;
  if (t->kind == TASK_BACKGROUND && t->grid_scale == 1) {
    const background_task_t *b = &t->payload.background;
    status = background_calibrate(b->history, b->factor, b->tolerance,
				  &r->payload.background,
				  sizeof r->payload.background);
    if (!status)
      r->row_count = 1;
  } else if (t->kind == TASK_LQC &&
	     mode_task_valid(&t->payload.mode, t->grid_scale)) {
    const perturbation_task_t *m = &t->payload.mode;
    mode_diagnostics_t *d = &r->payload.mode.diag;
    if (ctx->capacity) {
      const background_t *bg = NULL;
      status = mode_background(ctx, m, &bg, r);
      if (!status)
	status = perturbation_on_background(
	    bg, m, t->grid_scale, r->payload.mode.rows,
	    sizeof r->payload.mode.rows, d, sizeof *d);
      d->background_seconds = r->background_seconds;
      d->background_cpu_seconds = r->background_cpu_seconds;
    } else {
      status = perturbation_calculate(
	  m, sizeof *m, t->grid_scale, r->payload.mode.rows,
	  sizeof r->payload.mode.rows, d, sizeof *d);
      r->background_seconds = d->background_seconds;
      r->background_cpu_seconds = d->background_cpu_seconds;
    }
    if (!status)
      r->row_count = MODE_ROWS;
  } else if (t->kind == TASK_GR && t->grid_scale == 1 &&
	     gr_task_valid(&t->payload.gr, sizeof t->payload.gr)) {
    const gr_task_t *g = &t->payload.gr;
    gr_diagnostics_t *d = &r->payload.gr.diag;
    if (ctx->capacity) {
      const classical_background_t *bg = NULL;
      status = gr_background(ctx, g, &bg, r);
      if (!status)
	status =
	    classical_on_background(bg, g, sizeof *g, r->payload.gr.rows,
				    sizeof r->payload.gr.rows, d, sizeof *d);
    } else { /* Measure uncached GR construction as well, without * altering the solver. */
      classical_background_t bg;
      const double bw = wall_clock(), bc = cpu_clock();
      status = classical_build(g->background_tolerance, &bg, sizeof bg);
      r->background_seconds = wall_clock() - bw;
      r->background_cpu_seconds = cpu_clock() - bc;
      if (!status)
	status =
	    classical_on_background(&bg, g, sizeof *g, r->payload.gr.rows,
				    sizeof r->payload.gr.rows, d, sizeof *d);
      classical_release(&bg);
    }
    if (!status)
      r->row_count = LQC_GR_ROW_COUNT;
  }
  r->elapsed = wall_clock() - wall;
  r->cpu_seconds = cpu_clock() - cpu;
  r->status = status;
  if (status) {
    r->row_count = 0;
    memset(&r->payload, 0, sizeof r->payload);
  }
  return status;
}
