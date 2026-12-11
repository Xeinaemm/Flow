/* Canonical provenance and checkpoint acceptance contract. */
#include <constants.h>
#include <math.h>
#include <provenance.h>
#include <workflow/scheduling.h>
#include <string.h>
#define STR_INNER(x) #x
#define STR(x) STR_INNER(x)
#ifndef BUILD_SOURCE_SHA
#define BUILD_SOURCE_SHA unbound
#endif

int provenance_abi(void) { return PROVENANCE_ABI; }

const char *provenance_build_source(void) { return STR(BUILD_SOURCE_SHA); }

int provenance_task(const execution_task_t *t, size_t size, unsigned char *out,
		    size_t out_size)
{
  if (!t || !out || size != sizeof *t || out_size != WORKFLOW_IPC_FRAME_BYTES ||
      !isfinite(schedule_weight(
	  t, size, policy_constants.scheduling.reference_duration)) ||
      schedule_weight(t, size,
		      policy_constants.scheduling.reference_duration) <= 0.)
    return STATUS_INVALID;
  return ipc_encode_task(out, t);
}

static int number(double *v)
{
  if (!isfinite(*v))
    return 0;
  if (*v == 0.)
    *v = 0.; /* positive zero, portable SQLite REAL */
  return 1;
}
#define FINITE(s, f)                                                           \
  if (!number(&(s)->f))                                                        \
  return STATUS_INVALID
int provenance_result(const execution_task_t *t, size_t ts,
		      const execution_result_t *r, size_t rs,
		      unsigned char *out, size_t os)
{
  unsigned char task_frame[WORKFLOW_IPC_FRAME_BYTES];
  if (provenance_task(t, ts, task_frame, sizeof task_frame) || !r ||
      rs != sizeof *r || !out || os != WORKFLOW_IPC_FRAME_BYTES || r->status ||
      r->kind != t->kind || r->task_id != t->task_id)
    return STATUS_INVALID;
  execution_result_t v = *r;
  v.elapsed = v.cpu_seconds = v.background_seconds = v.background_cpu_seconds =
      0.;
  v.cache_state = 0;
  worker_meta_t meta = {0};
  meta.pid = 1;
  if (v.kind == TASK_BACKGROUND) {
    if (v.row_count != 1)
      return STATUS_INVALID;
    background_result_t *b = &v.payload.background;
    FINITE(b, bounce_field);
    FINITE(b, bounce_velocity);
    FINITE(b, onset_efolds);
    FINITE(b, end_efolds);
    FINITE(b, pivot_remaining);
    FINITE(b, simulation_pivot);
    FINITE(b, pivot_hubble);
    FINITE(b, temperature);
    FINITE(b, reheating_efolds);
    FINITE(b, end_density);
    FINITE(b, onset_conformal);
    FINITE(b, constraint_error);
    FINITE(b, pivot_residual);
    if (b->end_efolds <= b->onset_efolds || b->pivot_remaining <= 0. ||
	b->simulation_pivot <= 0. || b->pivot_hubble <= 0. ||
	b->temperature <= 0. || b->end_density <= 0. ||
	b->onset_conformal <= 0. || b->constraint_error < 0. ||
	b->constraint_error >
	    fmax(policy_constants.quality.constraint_floor,
		 policy_constants.quality.constraint_tol_factor *
		     t->payload.background.tolerance) ||
	fabs(b->pivot_residual) > policy_constants.quality.pivot_log_residual)
      return STATUS_INVALID;
  } else if (v.kind == TASK_LQC) {
    if (v.row_count != MODE_ROWS)
      return STATUS_INVALID;
    const int production = t->payload.mode.profile == PROFILE_PRODUCTION;
    for (size_t i = 0; i < MODE_ROWS; ++i) {
      perturbation_result_t *m = &v.payload.mode.rows[i];
      FINITE(m, window);
      FINITE(m, vacuum_real);
      FINITE(m, vacuum_frequency);
      FINITE(m, objective);
      FINITE(m, power);
      FINITE(m, freeze_power);
      FINITE(m, wronskian);
      FINITE(m, initial_efolds);
      FINITE(m, final_efolds);
      if (m->window != policy_constants.ranges.vacuum_windows[i / 2] ||
	  m->level != (production ? policy_constants.solver.production_level
				  : policy_constants.solver.smoke_level) *
			  (i % 2 ? 2 : 1) ||
	  m->nodes < 2 || m->successes < 1 || m->successes > 4 ||
	  m->vacuum_frequency <= 0. || m->objective < 0. || m->power <= 0. ||
	  m->freeze_power <= 0. || m->wronskian < 0. ||
	  m->wronskian > (production
			      ? policy_constants.quality.wronskian_production
			      : policy_constants.quality.wronskian_smoke) ||
	  fabs(m->freeze_power - m->power) / m->power >
	      (production ? policy_constants.quality.freeze_production
			  : policy_constants.quality.freeze_smoke) ||
	  m->final_efolds <= m->initial_efolds)
	return STATUS_INVALID;
    }
    mode_diagnostics_t *d = &v.payload.mode.diag;
    d->background_seconds = d->background_cpu_seconds = 0.;
    d->integration_seconds = d->integration_cpu_seconds = 0.;
    d->sampling_seconds = d->sampling_cpu_seconds = 0.;
    d->minimizer_seconds = d->minimizer_cpu_seconds = 0.;
    FINITE(d, background_constraint);
    FINITE(d, onset_efolds);
    FINITE(d, end_efolds);
    FINITE(d, total_conformal);
    if (d->background_constraint < 0. ||
	d->background_constraint >
	    fmax(policy_constants.quality.constraint_floor,
		 policy_constants.quality.constraint_tol_factor *
		     t->payload.mode.background_tolerance) ||
	d->end_efolds <= d->onset_efolds || d->total_conformal <= 0. ||
	!d->evaluations || !d->objective_nodes || !d->rhs_evaluations)
      return STATUS_INVALID;
  } else if (v.kind == TASK_GR) {
    if (v.row_count != LQC_GR_ROW_COUNT)
      return STATUS_INVALID;
    for (size_t i = 0; i < LQC_GR_ROW_COUNT; ++i) {
      gr_result_t *g = &v.payload.gr.rows[i];
      FINITE(g, freeze_efolds);
      FINITE(g, scalar_power);
      FINITE(g, tensor_power);
      if (g->freeze_efolds != policy_constants.ranges.gr_freeze_efolds[i] ||
	  g->scalar_power <= 0. || g->tensor_power <= 0.)
	return STATUS_INVALID;
    }
    const gr_result_t *g = v.payload.gr.rows;
    for (size_t i = 0; i < 2; ++i) {
      if (fabs(g[i].scalar_power / g[2].scalar_power - 1.) >
	      policy_constants.quality.freeze_gr ||
	  fabs(g[i].tensor_power / g[2].tensor_power - 1.) >
	      policy_constants.quality.freeze_gr)
	return STATUS_INVALID;
    }
    gr_diagnostics_t *d = &v.payload.gr.diag;
    FINITE(d, end_efolds);
    FINITE(d, pivot_efolds);
    FINITE(d, initial_efolds);
    FINITE(d, crossing_efolds);
    FINITE(d, pivot_hubble);
    FINITE(d, wavenumber);
    FINITE(d, initial_ratio);
    FINITE(d, crossing_ratio);
    if (d->pivot_hubble <= 0. || d->wavenumber <= 0. ||
	d->initial_efolds >= d->crossing_efolds ||
	d->crossing_efolds >= d->end_efolds ||
	fabs(d->initial_ratio / t->payload.gr.depth - 1.) >
	    policy_constants.quality.gr_ratio_residual ||
	fabs(d->crossing_ratio - 1.) >
	    policy_constants.quality.gr_ratio_residual ||
	!d->accepted || !d->rhs_evaluations)
      return STATUS_INVALID;
  } else
    return STATUS_INVALID;
  return ipc_encode_result(out, &v, &meta);
}
#undef FINITE
