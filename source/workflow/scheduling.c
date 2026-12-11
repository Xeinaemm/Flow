/* Deterministic longest-priority-first dispatch with bounded cache affinity. */
#include <constants.h>
#include <math.h>
#include <workflow/scheduling.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  int32_t kind;
  double field, tol;
} Key;
typedef struct {
  Key key[2];
  size_t count;
} Cache;
typedef struct {
  Cache mode, gr;
  size_t active;
  int32_t expected;
} Lane;
typedef struct {
  size_t index;
  uint64_t id;
  int32_t kind;
  double priority;
  Key key;
  int pending;
} Entry;
struct scheduler_t {
  Entry *entries;
  Lane *lanes;
  size_t n, workers, head;
  int affinity, failed;
  double locality;
};

int scheduling_abi(void) { return SCHEDULING_ABI; }
static Key key_of(const execution_task_t *t)
{
  Key k = {0};
  if (t->kind == TASK_LQC) {
    k.kind = t->kind;
    k.field = t->payload.mode.field;
    k.tol = t->payload.mode.background_tolerance;
  } else if (t->kind == TASK_GR) {
    k.kind = t->kind;
    k.tol = t->payload.gr.background_tolerance;
  }
  return k;
}
static int valid(const execution_task_t *t)
{
  if (t->kind == TASK_LQC)
    return mode_task_valid(&t->payload.mode, t->grid_scale);
  if (t->kind == TASK_GR)
    return t->grid_scale == 1 &&
	   gr_task_valid(&t->payload.gr, sizeof t->payload.gr);
  if (t->kind != TASK_BACKGROUND || t->grid_scale != 1)
    return 0;
  const background_task_t *b = &t->payload.background;
  return (b->history == HISTORY_INSTANT || b->history == HISTORY_MATTER) &&
	 isfinite(b->factor) && b->factor > 0. && isfinite(b->tolerance) &&
	 b->tolerance > 0.;
}
double schedule_weight(const execution_task_t *t, size_t size, double duration)
{
  if (!t || size != sizeof *t || !valid(t))
    return NAN;
  if (t->kind == TASK_BACKGROUND)
    return policy_constants.scheduling.background_weight;
  if (t->kind == TASK_GR)
    return policy_constants.scheduling.gr_weight *
	   (t->payload.gr.depth /
	    policy_constants.scheduling.gr_reference_depth) *
	   pow(policy_constants.scheduling.reference_tolerance /
		   t->payload.gr.mode_tolerance,
	       policy_constants.scheduling.tolerance_exponent);
  const perturbation_task_t *m = &t->payload.mode;
  if (!isfinite(duration) || duration <= 0.)
    return NAN;
  const double pivot = lqc_study_values.reference_pivot_simulation *
		       policy_constants.scheduling.pivot_factor;
  return (duration / policy_constants.scheduling.reference_duration) *
	 (1. + policy_constants.scheduling.frequency_weight *
		   pow(m->wavenumber / pivot,
		       policy_constants.scheduling.frequency_exponent)) *
	 pow(policy_constants.scheduling.reference_tolerance /
		 m->mode_tolerance,
	     policy_constants.scheduling.tolerance_exponent) *
	 (m->sector == SECTOR_SCALAR ? policy_constants.scheduling.scalar_weight
				     : 1.) *
	 t->grid_scale;
}
static int by_priority(const void *a, const void *b)
{
  const Entry *x = a, *y = b;
  if (x->priority != y->priority)
    return x->priority > y->priority ? -1 : 1;
  if (x->kind != y->kind)
    return x->kind < y->kind ? -1 : 1;
  return x->id == y->id ? 0 : x->id < y->id ? -1 : 1;
}
static int by_identity(const void *a, const void *b)
{
  const Entry *x = a, *y = b;
  if (x->kind != y->kind)
    return x->kind < y->kind ? -1 : 1;
  return x->id == y->id ? 0 : x->id < y->id ? -1 : 1;
}
static int same(Key a, Key b)
{
  return a.kind == b.kind && a.tol == b.tol &&
	 memcmp(&a.field, &b.field, sizeof(double)) == 0;
}
static Cache *cache_of(Lane *l, Key k)
{
  return k.kind == TASK_LQC ? &l->mode : &l->gr;
}
static int state(Lane *l, Key k)
{
  if (!k.kind)
    return CACHE_NONE;
  Cache *c = cache_of(l, k);
  for (size_t i = 0; i < c->count; ++i)
    if (same(k, c->key[i]))
      return CACHE_HIT;
  return c->count == 2 ? CACHE_EVICT : CACHE_MISS;
}
static void touch(Lane *l, Key k)
{
  if (!k.kind)
    return;
  Cache *c = cache_of(l, k);
  if (c->count && same(c->key[0], k))
    return;
  if (c->count)
    c->key[1] = c->key[0];
  c->key[0] = k;
  if (c->count < 2)
    ++c->count;
}
int scheduler_create(const schedule_item_t *items, size_t n, size_t size,
		     size_t lanes, int affinity, double locality,
		     scheduler_t **out)
{
  if (!out)
    return STATUS_INVALID;
  *out = NULL;
  if (!items || !n || size != sizeof *items || !lanes || lanes > n ||
      n > SIZE_MAX / sizeof(Entry) || lanes > SIZE_MAX / sizeof(Lane) ||
      (affinity != 0 && affinity != 1) || !isfinite(locality) ||
      locality <= 0. || locality > 1.)
    return STATUS_INVALID;
  scheduler_t *s = calloc(1, sizeof *s);
  if (!s)
    return 5;
  s->entries = calloc(n, sizeof *s->entries);
  s->lanes = calloc(lanes, sizeof *s->lanes);
  if (!s->entries || !s->lanes) {
    scheduler_destroy(&s);
    return 5;
  }
  s->n = n;
  s->workers = lanes;
  s->affinity = affinity;
  s->locality = locality;
  for (size_t i = 0; i < lanes; ++i)
    s->lanes[i].active = SIZE_MAX;
  for (size_t i = 0; i < n; ++i) {
    const schedule_item_t *item = &items[i];
    if (!valid(&item->task) || !isfinite(item->priority) ||
	item->priority <= 0.) {
      scheduler_destroy(&s);
      return STATUS_INVALID;
    }
    s->entries[i] = (Entry){i,
			    item->task.task_id,
			    item->task.kind,
			    item->priority,
			    key_of(&item->task),
			    1};
  }
  qsort(s->entries, n, sizeof(Entry), by_identity);
  for (size_t i = 1; i < n; ++i)
    if (!by_identity(&s->entries[i - 1], &s->entries[i])) {
      scheduler_destroy(&s);
      return STATUS_INVALID;
    }
  qsort(s->entries, n, sizeof(Entry), by_priority);
  *out = s;
  return STATUS_OK;
}
int scheduler_take(scheduler_t *s, size_t lane, size_t *index,
		   int32_t *expected)
{
  if (!s || s->failed || lane >= s->workers || !index || !expected ||
      s->lanes[lane].active != SIZE_MAX)
    return -1;
  while (s->head < s->n && !s->entries[s->head].pending)
    ++s->head;
  if (s->head == s->n)
    return 0;
  Lane *l = &s->lanes[lane];
  size_t chosen = s->head;
  if (s->affinity && state(l, s->entries[chosen].key) != CACHE_HIT) {
    const double floor = s->entries[chosen].priority * s->locality;
    for (size_t i = chosen + 1; i < s->n && s->entries[i].priority >= floor;
	 ++i) {
      if (s->entries[i].pending && state(l, s->entries[i].key) == CACHE_HIT) {
	chosen = i;
	break;
      }
    }
  }
  Entry *e = &s->entries[chosen];
  e->pending = 0;
  l->active = chosen;
  l->expected = state(l, e->key);
  *expected = l->expected;
  *index = e->index;
  return 1;
}
int scheduler_complete(scheduler_t *s, size_t lane, size_t index,
		       int32_t actual)
{
  if (!s || s->failed)
    return STATUS_INVALID;
  if (lane >= s->workers) {
    s->failed = 1;
    return STATUS_INVALID;
  }
  Lane *l = &s->lanes[lane];
  if (l->active == SIZE_MAX || s->entries[l->active].index != index ||
      l->expected != actual) {
    s->failed = 1;
    return STATUS_INVALID;
  }
  touch(l, s->entries[l->active].key);
  l->active = SIZE_MAX;
  return STATUS_OK;
}
void scheduler_destroy(scheduler_t **s)
{
  if (!s || !*s)
    return;
  free((*s)->entries);
  free((*s)->lanes);
  free(*s);
  *s = NULL;
}
