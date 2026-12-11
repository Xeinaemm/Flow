#ifndef CAMB_PARALLEL_H
#define CAMB_PARALLEL_H

#include <stdatomic.h>
#include <stddef.h>

/** Bind a caller-owned cancellation flag to the current thread. Stages
 * propagate it to their workers. Keep the flag alive until the solve ends
 * and restore the returned binding afterwards. NULL disables the request. */
const atomic_int* camb_bind_cancel_flag(const atomic_int* flag);

/** True after an interrupt or a failure in another worker of this stage. */
int camb_cancelled(void);

/** Optional stage observer. Calls are serialized within a solve and may run
 * on any of its workers. Return promptly without entering the solver.
 * As with the cancel flag, restore the previous binding before releasing it. */
typedef struct {
  void (*report)(void* context, const char* name, size_t done, size_t count);
  void* context;
} camb_progress_t;
const camb_progress_t* camb_bind_progress(const camb_progress_t* observer);

/** Split independent modes or epochs across worker threads. A worker owns
 * first, first + stride, ... up to count. The caller performs reductions
 * after all workers return, in the same order as in a serial solve.
 * Nested stages execute serially within the outer worker budget. */
typedef int (*camb_stage_fn)(const void* context, size_t first, size_t stride);
int camb_parallel_stage(const void* context, unsigned workers, size_t count, camb_stage_fn stage);

/** A named stage reports its initial and final counts, plus intermediate
 * counts as workers advance. Use camb_stage_next in the loop increment
 * to count completed items, including those skipped with continue. */
int camb_parallel_named(const char* name, const void* context, unsigned workers, size_t count, camb_stage_fn stage);
size_t camb_stage_next(size_t completed_index, size_t stride);

#endif
