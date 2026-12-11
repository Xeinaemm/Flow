#ifndef SCHEDULING_H
#define SCHEDULING_H
#include <workflow/execution.h>
#define SCHEDULING_ABI 1
/* Parent-only scheduling owner. A lane is one persistent isolated worker.
 * No process handles, scientific data, or SQL are held by this object. */
typedef struct scheduler_t scheduler_t;
typedef struct {
  execution_task_t task;
  double priority;
} schedule_item_t;
EXPORT_API int scheduling_abi(void);
/* Relative fallback weights, not a prediction in seconds. */
EXPORT_API double schedule_weight(const execution_task_t *task, size_t size,
				  double conformal_duration);
/* priorities must be finite and positive, in a consistent scale. locality
 * is the minimum fraction of the largest pending priority for a cache hit.
 * Set locality=1 and affinity=0 for strict largest-priority-first dispatch. */
EXPORT_API int scheduler_create(const schedule_item_t *items, size_t n,
				size_t item_size, size_t lanes, int affinity,
				double locality, scheduler_t **out);
/* Return 1 when assigned, 0 when drained, -1 for an invalid/busy lane.
 * Index refers to the original caller-owned input array. */
EXPORT_API int scheduler_take(scheduler_t *s, size_t lane, size_t *index,
			      int32_t *expected_cache);
/* A completion must match the lane's outstanding task and actual cache state.
 * On error abort the scheduling run; do not reuse an uncertain cache model. */
EXPORT_API int scheduler_complete(scheduler_t *s, size_t lane, size_t index,
				  int32_t actual_cache);
EXPORT_API void scheduler_destroy(scheduler_t **s);
#endif
