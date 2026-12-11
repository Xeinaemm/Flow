#include <camb/camb_parallel.h>
#include <constants.h>
#include <stdlib.h>
#if defined(__MINGW32__)
/* MinGW-w64 UCRT does not ship C11 threads.h. Use the CRT thread entry
 * point so each worker has its own runtime state. */
#define WIN32_LEAN_AND_MEAN
#include <process.h>
#include <windows.h>
#else
#include <threads.h>
#endif

/* Each concurrent solve inherits its own interrupt flag. A stage failure
 * is shared only until that stage joins all workers. The atomics convey a
 * stop request, never data or ownership of partially computed results. */
static _Thread_local const atomic_int* interrupt_flag;
static _Thread_local atomic_int* stage_failure;
static _Thread_local const camb_progress_t* observer;

/** Per-stage atomic item count and serialized observer notification state. */
struct progress {
  const camb_progress_t* observer;
  const char* name;
  size_t count, interval, reported;
  atomic_size_t done;
  atomic_flag reporting;
};
static _Thread_local struct progress* current_progress;

const camb_progress_t* camb_bind_progress(const camb_progress_t* binding) {
  const camb_progress_t* previous = observer;
  observer = binding;
  return previous;
}

size_t camb_stage_next(size_t completed_index, size_t stride) {
  struct progress* p = current_progress;
  if (p) {
    size_t done = atomic_fetch_add_explicit(&p->done, 1, memory_order_relaxed) + 1;
    /* Skip a busy reporter instead of making any worker wait. A delayed
     * worker can arrive after a later update. Only report forward progress,
     * and reserve the final count for a successful join. */
    if (done < p->count && done % p->interval == 0 &&
        !atomic_flag_test_and_set_explicit(&p->reporting, memory_order_acquire)) {
      if (done > p->reported) {
        p->reported = done;
        p->observer->report(p->observer->context, p->name, done, p->count);
      }
      atomic_flag_clear_explicit(&p->reporting, memory_order_release);
    }
  }
  return completed_index + stride;
}

const atomic_int* camb_bind_cancel_flag(const atomic_int* flag) {
  const atomic_int* previous = interrupt_flag;
  interrupt_flag = flag;
  return previous;
}

int camb_cancelled(void) {
  return (interrupt_flag && atomic_load_explicit(interrupt_flag, memory_order_relaxed)) ||
         (stage_failure && atomic_load_explicit(stage_failure, memory_order_relaxed));
}

/** Thread handle, strided work assignment and borrowed cancellation and reporting state. */
struct worker {
  const void* context;
  const atomic_int* interrupt;
  atomic_int* failure;
  struct progress* progress;
  camb_stage_fn stage;
  size_t first, stride;
#if defined(__MINGW32__)
  HANDLE thread;
#else
  thrd_t thread;
#endif
};

/** Execute one strided partition and signal failure to its peers.
 * @param context Borrowed data supplied by the caller.
 * @param first First index assigned to this worker.
 * @param stride Distance between successive indices assigned to this worker.
 * @param stage Work callback for the partition.
 * @return Nonzero on cancellation or callback failure, zero otherwise.
 */
static int run_stage(const void* context, size_t first, size_t stride, camb_stage_fn stage) {
  int rc = camb_cancelled() || stage(context, first, stride);
  if (rc) atomic_store_explicit(stage_failure, 1, memory_order_relaxed);
  return rc;
}

/** Set up cancellation and progress bindings before running a worker partition.
 * @param arg Pointer to the worker record retained until join.
 * @return Worker status, zero on success.
 */
#if defined(__MINGW32__)
static unsigned __stdcall execute(void* arg)
#else
static int execute(void* arg)
#endif
{
  const struct worker* worker = arg;
  interrupt_flag = worker->interrupt;
  stage_failure = worker->failure;
  current_progress = worker->progress;
  return run_stage(worker->context, worker->first, worker->stride, worker->stage);
}

/** Start one native worker thread.
 * @param worker Initialized worker record receiving the thread handle.
 * @return Zero on success, nonzero if the thread could not start.
 */
static int start_worker(struct worker* worker) {
#if defined(__MINGW32__)
  worker->thread = (HANDLE)_beginthreadex(NULL, 0, execute, worker, 0, NULL);
  return worker->thread == NULL;
#else
  return thrd_create(&worker->thread, execute, worker) != thrd_success;
#endif
}

/** Wait for a worker and release its thread resources.
 * @param worker Previously started worker.
 * @return Zero on success, nonzero on thread failure or a failed join.
 */
static int join_worker(struct worker* worker) {
#if defined(__MINGW32__)
  DWORD status;
  int failed = WaitForSingleObject(worker->thread, INFINITE) != WAIT_OBJECT_0 ||
               !GetExitCodeThread(worker->thread, &status) || status;
  CloseHandle(worker->thread);
  return failed;
#else
  int status;
  return thrd_join(worker->thread, &status) != thrd_success || status;
#endif
}

int camb_parallel_stage(const void* context, unsigned workers, size_t count, camb_stage_fn stage) {
  return camb_parallel_named(NULL, context, workers, count, stage);
}

int camb_parallel_named(const char* name, const void* context, unsigned workers, size_t count, camb_stage_fn stage) {
  if (!stage || !count || workers > CMB_MAX_WORKERS || camb_cancelled()) return 1;
  if (stage_failure) {
    /* Nested work belongs to the outer item, not its own progress stream. */
    struct progress* outer = current_progress;
    current_progress = NULL;
    int failed = run_stage(context, 0, 1, stage);
    current_progress = outer;
    return failed;
  }
  if (workers > count) workers = (unsigned)count;
  if (!workers) workers = 1;
  struct worker* pool = NULL;
  if (workers > 1) {
    pool = calloc(workers - 1, sizeof *pool);
    if (!pool) return 1;
  }

  atomic_int failure = 0;
  stage_failure = &failure;
  enum { updates_per_stage = 20 };
  struct progress progress = {.observer = observer,
                              .name = name,
                              .count = count,
                              .interval = 1 + (count - 1) / updates_per_stage,
                              .reporting = ATOMIC_FLAG_INIT};
  if (name && observer && observer->report) {
    current_progress = &progress;
    observer->report(observer->context, name, 0, count);
  }
  unsigned started = 0;
  while (started < workers - 1 && !camb_cancelled()) {
    struct worker* w = pool + started;
    w->context = context;
    w->interrupt = interrupt_flag;
    w->failure = &failure;
    w->progress = current_progress;
    w->stage = stage;
    w->first = started + 1;
    w->stride = workers;
    if (start_worker(w)) {
      atomic_store_explicit(&failure, 1, memory_order_relaxed);
      break;
    }
    ++started;
  }
  int failed = run_stage(context, 0, workers, stage);
  /* Even on cancellation the workers may still own scratch buffers and
   * access the caller's context. All of them must finish before we return. */
  for (unsigned i = 0; i < started; ++i)
    if (join_worker(&pool[i])) failed = 1;
  failed |= camb_cancelled();
  if (current_progress && !failed) progress.observer->report(progress.observer->context, name, count, count);
  current_progress = NULL;
  stage_failure = NULL;
  free(pool);
  return failed;
}
