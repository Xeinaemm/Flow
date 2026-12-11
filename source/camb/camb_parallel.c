#include <camb/camb_parallel.h>
#include <constants.h>
#include <stdlib.h>
#if defined(__MINGW32__)
/* MinGW-w64 UCRT does not ship C11 threads.h. Use the CRT thread entry
 * point so each worker has its own runtime state. */
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <process.h>
#else
#include <threads.h>
#endif

struct worker {
  const void *context;
  camb_stage_fn stage;
  size_t first, stride;
#if defined(__MINGW32__)
  HANDLE thread;
#else
  thrd_t thread;
#endif
};

#if defined(__MINGW32__)
static unsigned __stdcall execute(void *arg)
#else
static int execute(void *arg)
#endif
{
  const struct worker *worker = arg;
  return worker->stage(worker->context, worker->first, worker->stride);
}

static int start_worker(struct worker *worker)
{
#if defined(__MINGW32__)
  worker->thread = (HANDLE)_beginthreadex(NULL, 0, execute, worker, 0, NULL);
  return worker->thread == NULL;
#else
  return thrd_create(&worker->thread, execute, worker) != thrd_success;
#endif
}

static int join_worker(struct worker *worker)
{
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

int camb_parallel_stage(const void *context, unsigned workers, size_t count,
			camb_stage_fn stage)
{
  if (!stage || !count || workers > policy_constants.cmb_projection.max_workers)
    return 1;
  if (workers > count)
    workers = (unsigned)count;
  if (workers <= 1)
    return stage(context, 0, 1);
  struct worker *pool = calloc(workers - 1, sizeof *pool);
  if (!pool)
    return 1;
  unsigned started = 0;
  while (started < workers - 1) {
    struct worker *w = pool + started;
    w->context = context;
    w->stage = stage;
    w->first = started + 1;
    w->stride = workers;
    if (start_worker(w))
      break;
    ++started;
  }
  int failed = started != workers - 1 || stage(context, 0, workers);
  for (unsigned i = 0; i < started; ++i) {
    if (join_worker(&pool[i]))
      failed = 1;
  }
  free(pool);
  return failed;
}
