/* Fixed-calibration numerical convergence; not a physical error proof. */
#include <constants.h>
#include <math.h>
#include <provenance.h>
#include <refinement.h>
#include <string.h>

static double relative(double a, double b) { return fabs(b - a) / fabs(a); }

int refinement_plan(const execution_task_t *t, double duration,
		    schedule_item_t *items, size_t count)
{
  unsigned char frame[WORKFLOW_IPC_FRAME_BYTES];
  if (!t || !items || count != REFINEMENT_STAGE_COUNT || t->grid_scale != 1 ||
      provenance_task(t, sizeof *t, frame, sizeof frame) ||
      !isfinite(duration) || duration <= 0. ||
      (t->kind != TASK_LQC && t->kind != TASK_GR) ||
      (t->kind == TASK_LQC && t->payload.mode.profile != PROFILE_PRODUCTION))
    return 1;
  schedule_item_t temp[REFINEMENT_STAGE_COUNT] = {0};
  for (size_t i = 0; i < count; ++i) {
    execution_task_t *v = &temp[i].task;
    *v = *t;
    v->task_id = i + 1;
    double divisor = i == 0 ? policy_constants.refinement.first_divisor
			    : policy_constants.refinement.tight_divisor;
    if (t->kind == TASK_LQC) {
      v->payload.mode.background_tolerance /= divisor;
      v->payload.mode.mode_tolerance /= divisor;
      v->grid_scale = i < 2 ? 1 : i == 2 ? 2 : 4;
    } else {
      v->payload.gr.background_tolerance /= divisor;
      v->payload.gr.mode_tolerance /= divisor;
      if (i >= 2)
	v->payload.gr.depth *= i == 2 ? 2. : 4.;
    }
    if (provenance_task(v, sizeof *v, frame, sizeof frame))
      return 1;
    temp[i].priority = schedule_weight(v, sizeof *v, duration);
    if (!isfinite(temp[i].priority) || temp[i].priority <= 0.)
      return 1;
  }
  memcpy(items, temp, sizeof temp);
  return 0;
}

static int valid_result(const execution_task_t *t, const execution_result_t *r)
{
  unsigned char frame[WORKFLOW_IPC_FRAME_BYTES];
  return t && r &&
	 !provenance_result(t, sizeof *t, r, sizeof *r, frame, sizeof frame);
}

int refinement_quadrature(const execution_task_t *t,
			  const execution_result_t *r, double *out)
{
  double q = 0.;

  if (!out || !valid_result(t, r) || t->kind != TASK_LQC)
    return 1;
  for (size_t i = 0; i < MODE_ROWS; i += 2) {
    const perturbation_result_t *a = r->payload.mode.rows + i;
    const perturbation_result_t *b = a + 1;

    q = fmax(q, fmax(relative(a->power, b->power),
		     relative(a->freeze_power, b->freeze_power)));
  }
  if (!isfinite(q))
    return 1;
  *out = q;
  return 0;
}

int refinement_compare(const execution_task_t *a, const execution_result_t *ar,
		       const execution_task_t *b, const execution_result_t *br,
		       refinement_metrics_t *out)
{
  if (!out || !valid_result(a, ar) || !valid_result(b, br) ||
      a->kind != b->kind)
    return 1;
  refinement_metrics_t m = {0};
  if (a->kind == TASK_LQC) {
    const perturbation_task_t *x = &a->payload.mode, *y = &b->payload.mode;
    if (x->field != y->field || x->wavenumber != y->wavenumber ||
	x->sector != y->sector || x->profile != y->profile)
      return 1;
    for (size_t i = 1; i < MODE_ROWS; i += 2) {
      const perturbation_result_t *p = ar->payload.mode.rows + i,
				  *q = br->payload.mode.rows + i;
      m.power = fmax(m.power, fmax(relative(p->power, q->power),
				   relative(p->freeze_power, q->freeze_power)));
      m.objective = fmax(m.objective, fabs(q->objective - p->objective) /
					  fmax(1., fabs(p->objective)));
      m.vacuum =
	  fmax(m.vacuum, fmax(fabs(q->vacuum_real - p->vacuum_real),
			      fabs(q->vacuum_frequency - p->vacuum_frequency)) /
			     p->vacuum_frequency);
      m.efolds =
	  fmax(m.efolds, fmax(fabs(q->initial_efolds - p->initial_efolds),
			      fabs(q->final_efolds - p->final_efolds)));
    }
    const mode_diagnostics_t *p = &ar->payload.mode.diag,
			     *q = &br->payload.mode.diag;
    m.efolds = fmax(m.efolds, fmax(fabs(q->onset_efolds - p->onset_efolds),
				   fabs(q->end_efolds - p->end_efolds)));
    m.conformal = relative(p->total_conformal, q->total_conformal);
  } else if (a->kind == TASK_GR) {
    if (a->payload.gr.pivot_remaining != b->payload.gr.pivot_remaining ||
	a->payload.gr.pivot_ratio != b->payload.gr.pivot_ratio)
      return 1;
    for (size_t i = 0; i < LQC_GR_ROW_COUNT; ++i) {
      const gr_result_t *p = ar->payload.gr.rows + i,
			*q = br->payload.gr.rows + i;
      m.power = fmax(m.power, fmax(relative(p->scalar_power, q->scalar_power),
				   relative(p->tensor_power, q->tensor_power)));
    }
    const gr_diagnostics_t *p = &ar->payload.gr.diag, *q = &br->payload.gr.diag;
    m.efolds = fmax(fabs(q->end_efolds - p->end_efolds),
		    fmax(fabs(q->pivot_efolds - p->pivot_efolds),
			 fabs(q->crossing_efolds - p->crossing_efolds)));
  } else
    return 1;
  if (!isfinite(m.power) || !isfinite(m.objective) || !isfinite(m.vacuum) ||
      !isfinite(m.efolds) || !isfinite(m.conformal))
    return 1;
  m.passed = m.power <= policy_constants.refinement.power &&
	     m.objective <= policy_constants.refinement.objective &&
	     m.vacuum <= policy_constants.refinement.vacuum &&
	     m.efolds <= policy_constants.refinement.efolds &&
	     m.conformal <= policy_constants.refinement.conformal;
  *out = m;
  return 0;
}
