#ifndef PERTURBATIONS_H
#define PERTURBATIONS_H
#include <background.h>
#define PERTURBATION_ABI 1
#define MODE_ROWS (2 * WINDOW_COUNT)
/* Diagnostics are per invocation, never global; counts are exact uint64_t. */
typedef struct {
  double background_seconds, background_cpu_seconds;
  double integration_seconds, integration_cpu_seconds;
  double sampling_seconds, sampling_cpu_seconds;
  double minimizer_seconds, minimizer_cpu_seconds;
  double background_constraint, onset_efolds, end_efolds, total_conformal;
  uint64_t evaluations, objective_nodes, objective_grid_passes;
  uint64_t objective_input_node_groups, sampled_nodes, max_grid_nodes;
  uint64_t rhs_evaluations, accepted, rejected;
} mode_diagnostics_t;

typedef struct {
  double *records;
  size_t count;
  double offset, duration;
} mode_segment_t;

enum {
  MODE_GRID = 20,
  MODE_SAMPLE = 21,
  MODE_VACUUM = 22,
  MODE_HORIZON = 23,
  MODE_FREEZE = 24,
  MODE_QUALITY = 25
};
EXPORT_API int perturbation_abi(void);
/* Shared internal validation for task dispatch. */
int mode_task_valid(const perturbation_task_t *task, int scale);
/* Allocates a sorted unique grid; release with dop853_free. */
EXPORT_API int mode_grid(double end, size_t base, size_t early, int stride,
			 int scale, const double *offsets, double **grid,
			 size_t *n);
/* Borrow a valid, unmodified background built with the task field/tolerance
 * and late=1 for the entire call. Caller guarantees the tolerance identity.
 * Results are copied
 * into caller-owned storage. On any failure no partial result is published. */
EXPORT_API int
perturbation_on_background(const background_t *bg,
			   const perturbation_task_t *task, int grid_scale,
			   perturbation_result_t *rows, size_t rows_size,
			   mode_diagnostics_t *diag, size_t diag_size);
EXPORT_API int perturbation_calculate(const perturbation_task_t *task,
				      size_t task_size, int grid_scale,
				      perturbation_result_t *rows,
				      size_t rows_size,
				      mode_diagnostics_t *diag,
				      size_t diag_size);
#endif
