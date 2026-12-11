#ifndef EXECUTION_H
#define EXECUTION_H
#include <classical.h>
#include <perturbations.h>
#define EXECUTION_ABI 1
/* An opaque, process-local owner. Never copy, serialize or share between
 * processes or concurrent calls. A capacity of zero disables reuse. */
typedef struct execution_t execution_t;
typedef enum { TASK_BACKGROUND = 1, TASK_LQC = 2, TASK_GR = 3 } task_kind_t;
typedef enum {
  CACHE_NONE = 0,
  CACHE_HIT = 1,
  CACHE_MISS = 2,
  CACHE_EVICT = 3
} cache_state_t;
/* Only the payload selected by kind is read. IDs are opaque and echoed;
 * grid_scale must be 1 for calibration and GR, 1/2/4 for LQC. */
typedef struct {
  uint64_t task_id;
  int32_t kind, grid_scale;
  union {
    background_task_t background;
    perturbation_task_t mode;
    gr_task_t gr;
  } payload;
} execution_task_t;
typedef struct {
  uint64_t task_id;
  int32_t kind, status, row_count, cache_state;
  double elapsed, cpu_seconds, background_seconds, background_cpu_seconds;
  union {
    background_result_t background;
    struct {
      perturbation_result_t rows[MODE_ROWS];
      mode_diagnostics_t diag;
    } mode;
    struct {
      gr_result_t rows[LQC_GR_ROW_COUNT];
      gr_diagnostics_t diag;
    } gr;
  } payload;
} execution_result_t;
EXPORT_API int execution_abi(void);
EXPORT_API int execution_create(size_t capacity, execution_t **out);
/* Clear both caches, retaining the configured capacity. */
EXPORT_API void execution_clear(execution_t *ctx);
/* Release and null the owner; repeated destroy on the same variable is safe. */
EXPORT_API void execution_destroy(execution_t **ctx);
/* A correctly sized result is initialized even on error. No partial scientific
 * result is published; status is both returned and recorded. Cache contents
 * may change on a valid task whose subsequent integration fails. */
EXPORT_API int execution_run(execution_t *ctx, const execution_task_t *task,
			     size_t task_size, execution_result_t *out,
			     size_t out_size);
#endif
