#include <workflow/dispatch.h>
#include <workflow/scheduling.h>
#include <stdlib.h>
#include <string.h>
#include <workflow/worker_pool.h>

typedef struct {
  size_t index;
  int32_t expected;
} Reservation;
struct dispatch_t {
  schedule_item_t *items;
  Reservation *lanes;
  scheduler_t *scheduler;
  worker_pool *pool;
  size_t n, workers, completed;
  int failed;
};
int dispatch_abi(void) { return DISPATCH_ABI; }
int dispatch_destroy(dispatch_t **owner)
{
  if (!owner || !*owner)
    return 0;
  dispatch_t *d = *owner;
  int status = worker_pool_destroy(&d->pool, d->failed || d->completed != d->n);
  scheduler_destroy(&d->scheduler);
  free(d->items);
  free(d->lanes);
  free(d);
  *owner = NULL;
  return status;
}
static int fail(dispatch_t *d, int status)
{
  d->failed = 1;
  int cleanup = worker_pool_destroy(&d->pool, 1);
  return cleanup ? cleanup : status;
}
static int refill(dispatch_t *d, size_t lane)
{
  Reservation *r = &d->lanes[lane];
  r->index = SIZE_MAX;
  int status = scheduler_take(d->scheduler, lane, &r->index, &r->expected);
  if (status < 0)
    return -7;
  if (!status)
    return 0;
  if (r->index >= d->n)
    return -7;
  return worker_pool_send(d->pool, lane, &d->items[r->index].task,
			  sizeof(execution_task_t));
}
int dispatch_create(const schedule_item_t *items, size_t n, size_t size,
		    size_t workers, int affinity, double locality,
		    const char *path, const char *build_id, dispatch_t **out)
{
  if (!out)
    return -1;
  *out = NULL;
  if (!items || !n || size != sizeof *items || !workers || workers > n ||
      n > SIZE_MAX / sizeof *items || workers > SIZE_MAX / sizeof(Reservation))
    return -1;
  dispatch_t *d = calloc(1, sizeof *d);
  if (!d)
    return -2;
  d->n = n;
  d->workers = workers;
  d->items = malloc(n * sizeof *items);
  d->lanes = calloc(workers, sizeof *d->lanes);
  int status = -2;
  if (!d->items || !d->lanes)
    goto error;
  memcpy(d->items, items, n * sizeof *items);
  if (scheduler_create(d->items, n, size, workers, affinity, locality,
		       &d->scheduler)) {
    status = -7;
    goto error;
  }
  status = worker_pool_create(path, build_id, workers, &d->pool);
  if (status)
    goto error;
  for (size_t lane = 0; lane < workers; ++lane) {
    status = refill(d, lane);
    if (status)
      goto error;
  }
  *out = d;
  return 0;
error:
  dispatch_destroy(&d);
  return status;
}
uint64_t dispatch_pid(const dispatch_t *d, size_t lane)
{
  return d ? worker_pool_pid(d->pool, lane) : 0;
}
int dispatch_next(dispatch_t *d, unsigned timeout, completion_t *out,
		  size_t size)
{
  if (!d || d->failed || !out || size != sizeof *out || timeout > 1000)
    return -1;
  memset(out, 0, sizeof *out);
  if (d->completed == d->n)
    return 2;
  int status =
      worker_pool_poll(d->pool, timeout, &out->lane, &out->result,
		       sizeof out->result, &out->meta, sizeof out->meta);
  if (status < 0)
    return fail(d, status);
  if (!status)
    return 0;
  if (out->lane >= d->workers)
    return fail(d, -7);
  Reservation *r = &d->lanes[out->lane];
  out->index = r->index;
  out->expected_cache = r->expected;
  if (out->index >= d->n)
    return fail(d, -7);
  const execution_task_t *task = &d->items[out->index].task;
  if (task->task_id != out->result.task_id || task->kind != out->result.kind)
    return fail(d, -7);
  if (out->result.status)
    return fail(d, -8);
  if (scheduler_complete(d->scheduler, out->lane, out->index,
			 out->result.cache_state))
    return fail(d, -7);
  ++d->completed;
  /* Stop on refill failure; no partial successful result is published
	 * from this call. Previously delivered results remain valid and
	 * caller-owned. */
  status = refill(d, out->lane);
  if (status)
    return fail(d, status);
  return 1;
}
