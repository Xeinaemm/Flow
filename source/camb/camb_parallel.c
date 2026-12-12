#include <camb/camb_parallel.h>
#include <constants.h>
#include <stdlib.h>
#include <threads.h>

struct worker {
  const void *context;
  camb_stage_fn stage;
  size_t first, stride;
  thrd_t thread;
};

static int execute(void *arg)
{
  const struct worker *worker = arg;
  return worker->stage(worker->context, worker->first, worker->stride);
}

int camb_parallel_stage(const void *context, unsigned workers, size_t count,
			camb_stage_fn stage)
{
  if (!stage || !count || workers > policy_constants.resource.workers)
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
    if (thrd_create(&w->thread, execute, w) != thrd_success)
      break;
    ++started;
  }
  int failed = started != workers - 1 || stage(context, 0, workers);
  for (unsigned i = 0; i < started; ++i) {
    int status;
    if (thrd_join(pool[i].thread, &status) != thrd_success || status)
      failed = 1;
  }
  free(pool);
  return failed;
}
