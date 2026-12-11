#ifndef CAMB_PARALLEL_H
#define CAMB_PARALLEL_H

#include <stdatomic.h>
#include <stddef.h>

/** Bind a cancellation flag to the current thread and propagate it to stage workers.
 * @param flag Caller-owned flag valid through the solve, or NULL to disable external cancellation.
 * @return Previous binding to restore after the solve.
 */
const atomic_int* camb_bind_cancel_flag(const atomic_int* flag);

/** Check for an interrupt or failure elsewhere in this stage.
 * @return Nonzero when work should stop, zero otherwise.
 */
int camb_cancelled(void);

/** Optional stage observer. Calls are serialized within a solve and may run
 * on any of its workers. Return promptly without entering the solver.
 * As with the cancel flag, restore the previous binding before releasing it. */
typedef struct {
  /** Report progress from one worker. Calls are serialized within the solve.
   * @param context Borrowed observer data.
   * @param name Stage label.
   * @param done Completed items.
   * @param count Total items in this stage.
   */
  void (*report)(void* context, const char* name, size_t done, size_t count);
  void* context;
} camb_progress_t;
/** Attach a progress observer to the calling thread.
 * @param observer Observer valid for the duration of the solve, or NULL to disable reporting.
 * @return Previous observer to restore before releasing the binding.
 */
const camb_progress_t* camb_bind_progress(const camb_progress_t* observer);

/** Process indices starting at @p first and increasing by @p stride up to the stage's exclusive count.
 * @param context Borrowed data supplied by the caller.
 * @param first First index assigned to this worker.
 * @param stride Distance between successive indices assigned to this worker.
 * @return Zero on success, nonzero to signal failure to the other workers.
 */
typedef int (*camb_stage_fn)(const void* context, size_t first, size_t stride);
/** Run independent items in strided partitions. Nested stages run serially.
 * Reduce results in a fixed order after all workers return.
 * @param context Borrowed data supplied by the caller.
 * @param workers Requested worker count, with zero selecting serial execution.
 * @param count Positive number of independent items.
 * @param stage Callback for a worker's assigned partition.
 * @return Zero if every worker succeeded, nonzero on failure or cancellation.
 */
int camb_parallel_stage(const void* context, unsigned workers, size_t count, camb_stage_fn stage);

/** Run a parallel stage with progress reports. Advance loops with camb_stage_next to count skipped items.
 * @param name Stage name visible to the observer, or NULL to suppress reports.
 * @param context Borrowed data supplied by the caller.
 * @param workers Requested worker count, with zero selecting serial execution.
 * @param count Positive number of independent items.
 * @param stage Callback for a worker's assigned partition.
 * @return Zero if every worker succeeded, nonzero on failure or cancellation.
 */
int camb_parallel_named(const char* name, const void* context, unsigned workers, size_t count, camb_stage_fn stage);
/** Count a completed item and advance the worker's strided loop.
 * @param completed_index Index of the completed item.
 * @param stride Distance between successive indices assigned to this worker.
 * @return Next index assigned to this worker.
 */
size_t camb_stage_next(size_t completed_index, size_t stride);

#endif
