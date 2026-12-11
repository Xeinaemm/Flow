#ifndef REFINEMENT_H
#define REFINEMENT_H
#include <workflow/scheduling.h>
#define REFINEMENT_ABI 1
/* Stage IDs 1..4 belong to the child run only. The nominal task retains its
 * registered ID in the lineage. No change of calibrated field or pivot. */
typedef struct {
  double power, objective, vacuum, efolds, conformal;
  int passed;
} refinement_metrics_t;
EXPORT_API int refinement_plan(const execution_task_t *nominal, double duration,
			       schedule_item_t *items, size_t count);
/* Compare finest rows for each window, or all three GR freeze points.
 * The result IDs may differ; each result must validate against its own task. */
EXPORT_API int refinement_compare(const execution_task_t *a,
				  const execution_result_t *ar,
				  const execution_task_t *b,
				  const execution_result_t *br,
				  refinement_metrics_t *out);
EXPORT_API int refinement_quadrature(const execution_task_t *t,
				     const execution_result_t *r,
				     double *change);
#endif
