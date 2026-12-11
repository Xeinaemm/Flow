#ifndef DISPATCH_H
#define DISPATCH_H
#include <workflow/scheduling.h>
#include <workflow/worker_pool.h>
#define DISPATCH_ABI 1
/* Single-threaded parent owner. Copies the input, owns the scheduler/pool.
 * No SQL or callbacks. All result buffers belong to the consumer. */
typedef struct dispatch_t dispatch_t;
typedef struct {
  size_t lane, index;
  int32_t expected_cache;
  execution_result_t result;
  worker_meta_t meta;
} completion_t;
EXPORT_API int dispatch_abi(void);
EXPORT_API int dispatch_create(const schedule_item_t *items, size_t n,
			       size_t item_size, size_t workers, int affinity,
			       double locality, const char *path,
			       const char *build_id, dispatch_t **out);
/* 1: complete result (lane refilled first); 0: timeout; 2: drained;
 * negative: runtime failure stops pool; invalid arguments are rejected.
 * -8 includes failed task status.
 * A bounded poll lets the caller handle cancellation without a C callback. */
EXPORT_API uint64_t dispatch_pid(const dispatch_t *d, size_t lane);
EXPORT_API int dispatch_next(dispatch_t *d, unsigned timeout_ms,
			     completion_t *out, size_t out_size);
/* Early close aborts; complete close checks normal worker exit. */
EXPORT_API int dispatch_destroy(dispatch_t **owner);
#endif
