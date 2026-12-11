/* Every test ends with all started threads joined. No polling loops or
 * time assumptions are required for an interruption test. */
#include <camb/camb_integrator.h>
#include <camb/camb_parallel.h>
#include <helpers/test_cases.h>
#include <string.h>

enum { workers = 4, columns = 29, repeats = 16 };

struct work {
  atomic_int* stop;
  atomic_int* counts;
};

static int nested(const void* context, size_t first, size_t stride) {
  const struct work* job = context;
  if (first || stride != 1 || camb_cancelled() || camb_bind_cancel_flag(job->stop) != job->stop) return 1;
  return 0;
}

static int count_columns(const void* context, size_t first, size_t stride) {
  const struct work* job = context;
  if (camb_parallel_named("nested", context, workers, columns, nested)) return 1;
  for (size_t j = first; j < columns; j = camb_stage_next(j, stride)) atomic_fetch_add(job->counts + j, 1);
  return 0;
}

static int split_and_join(void) {
  atomic_int stop = 0, counts[columns] = {0};
  struct work job = {&stop, counts};
  const atomic_int* previous = camb_bind_cancel_flag(&stop);
  int failed = 0;
  for (size_t j = 0; j < repeats && !failed; ++j) failed = camb_parallel_stage(&job, workers, columns, count_columns);
  for (size_t i = 0; i < columns; ++i) failed |= atomic_load(counts + i) != repeats;
  camb_bind_cancel_flag(previous);
  return failed;
}

static int request_cancel(const void* context, size_t first, size_t stride) {
  const struct work* job = context;
  if (first == stride - 1) atomic_store(job->stop, 1);
  return 0;
}

static int fail_worker(const void* context, size_t first, size_t stride) {
  (void)context;
  return first == stride - 1;
}

static int recovery(void) {
  atomic_int stop = 0, counts[columns] = {0};
  struct work job = {&stop, counts};
  const atomic_int* previous = camb_bind_cancel_flag(&stop);
  int failed = !camb_parallel_stage(&job, workers, columns, request_cancel) || !camb_cancelled() ||
               !camb_parallel_stage(&job, workers, columns, count_columns);
  atomic_store(&stop, 0);
  failed |= !camb_parallel_stage(&job, workers, columns, fail_worker) || camb_cancelled() ||
            camb_parallel_stage(&job, workers, columns, count_columns);
  for (size_t j = 0; j < columns; ++j) failed |= atomic_load(counts + j) != 1;
  camb_bind_cancel_flag(previous);
  return failed;
}

struct reports {
  size_t calls, done;
  int invalid;
  atomic_int* cancel;
};

static void observe(void* context, const char* name, size_t done, size_t count) {
  struct reports* r = context;
  if (strcmp(name, "columns") || count != columns || done > count || (r->calls == 0 ? done != 0 : done <= r->done))
    r->invalid = 1;
  ++r->calls;
  r->done = done;
  if (r->cancel && done) atomic_store(r->cancel, 1);
}

static int progress(void) {
  atomic_int stop = 0, counts[columns] = {0};
  struct work job = {&stop, counts};
  struct reports reports = {0};
  const camb_progress_t binding = {.report = observe, .context = &reports};
  const atomic_int* previous = camb_bind_cancel_flag(&stop);
  const camb_progress_t* saved = camb_bind_progress(&binding);
  int failed = camb_parallel_named("columns", &job, workers, columns, count_columns) || reports.invalid ||
               reports.done != columns || reports.calls < 3;
  /* A cancellation raised by an observer must never report success. */
  reports = (struct reports){.cancel = &stop};
  failed |= !camb_parallel_named("columns", &job, workers, columns, count_columns) || reports.invalid ||
            !reports.done || reports.done == columns;
  atomic_store(&stop, 0);
  failed |= camb_bind_progress(saved) != &binding;
  size_t calls = reports.calls;
  failed |= camb_parallel_named("columns", &job, workers, columns, count_columns) || calls != reports.calls;
  camb_bind_cancel_flag(previous);
  return failed;
}

static int interrupt_rhs(const void* context, size_t index, real_t position, const real_t* y, real_t* dy) {
  const struct work* job = context;
  (void)position;
  (void)index;
  (void)y;
  atomic_store(job->stop, 1);
  *dy = 1.;
  return 0;
}

static int interrupted_step(void) {
  enum { rk4_workspace = 5 };
  const real_t step = REAL_C(.125);
  real_t y = 0., scratch[rk4_workspace];
  atomic_int stop = 0;
  struct work job = {.stop = &stop};
  const atomic_int* previous = camb_bind_cancel_flag(&stop);
  int rc = camb_rk4_cell(interrupt_rhs, &job, 0, 1., step, 1, &y, scratch);
  camb_bind_cancel_flag(previous);
  return !rc || y > step;
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {TEST_CASE(split_and_join), TEST_CASE(recovery), TEST_CASE(interrupted_step),
                               TEST_CASE(progress)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
