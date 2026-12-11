/* Independent same-potential GR control; finite-depth first-order WKB.
 * Both control spectra use the same potential as the LQC solver. */
#include <classical.h>
#include <constants.h>
#include <float.h>
#include <string.h>

int classical_abi(void) { return CLASSICAL_ABI; }

static int valid_tol(double tol)
{
  return isfinite(tol) &&
	 tol >= policy_constants.quality.min_tolerance_eps * DBL_EPSILON &&
	 tol < 1.;
}

int gr_background_rhs(const double *y, double *out)
{
  double state[3];
  if (background_expanding(y[0], y[1], 1, state))
    return STATUS_DOMAIN;
  out[0] = y[1] / state[0];
  out[1] = equation_scalar_acceleration(y[0], y[1], state[0]) / state[0];
  return isfinite(out[0]) && isfinite(out[1]) ? 0 : STATUS_DOMAIN;
}

void classical_release(classical_background_t *bg)
{
  if (!bg)
    return;
  dop853_free(bg->segment.records);
  memset(bg, 0, sizeof *bg);
}

int classical_build(double tol, classical_background_t *out, size_t size)
{
  if (!out || size != sizeof *out)
    return STATUS_INVALID;
  memset(out, 0, sizeof *out);
  if (!valid_tol(tol))
    return STATUS_INVALID;
  const double field = policy_constants.solver.gr_initial_field;
  const double initial[2] = {field,
			     -equation_potential_first_derivative(field) /
				 sqrt(3. * equation_t_model_potential(field))};
  background_segment_t *s = &out->segment;
  s->dimension = 2;
  int status = gr_background_integrate(tol, initial, &s->records, &s->count,
				       &s->rejected, &s->nfev, &s->event_time);
  if (status)
    goto fail;
  if (!s->records || !s->count || !isfinite(s->event_time)) {
    status = GR_EVENT;
    goto fail;
  }
  const double *last = s->records + (s->count - 1) * 20;
  if (!(s->event_time > last[0] && s->event_time <= last[1])) {
    status = GR_EVENT;
    goto fail;
  }
  records_sample(s->count, 2, s->records, 1, &s->event_time, s->end_state);
  double state[3];
  if (background_expanding(s->end_state[0], s->end_state[1], 1, state) ||
      fabs(state[1] - 1.) > policy_constants.quality.event_residual) {
    status = GR_EVENT;
    goto fail;
  }
  out->tolerance = tol;
  return 0;
fail:
  classical_release(out);
  return status;
}

static int values(size_t n, const double *records, double pivot, double t,
		  gr_values_t *v)
{
  double y[2], state[3];
  records_sample(n, 2, records, 1, &t, y);
  if (background_expanding(y[0], y[1], 1, state) || y[1] == 0.)
    return STATUS_DOMAIN;
  v->a = exp(t - pivot);
  v->h = state[0];
  v->epsilon = state[1];
  v->velocity = y[1];
  v->log_derivative =
      equation_gr_log_velocity_ratio_derivative(y[0], y[1], v->h, v->epsilon);
  v->potential = equation_gr_scalar_potential(y[0], y[1], v->h);
  return v->a > 0. && isfinite(v->a) && isfinite(v->log_derivative) &&
		 isfinite(v->potential)
	     ? 0
	     : STATUS_DOMAIN;
}

int gr_mode_rhs(size_t n, const double *records, double pivot, double k,
		double t, const double *y, double *out)
{
  gr_values_t v;
  if (values(n, records, pivot, t, &v))
    return STATUS_DOMAIN;
  const double horizon = equation_horizon_ratio(k, v.a, v.h);
  out[0] = y[2];
  out[1] = y[3];
  out[4] = y[6];
  out[5] = y[7];
  equation_gr_curvature_acceleration(y[0], y[1], y[2], y[3], v.epsilon,
				     v.log_derivative, horizon, out + 2);
  equation_rescaled_mode_acceleration(y[4], y[5], y[6], y[7], v.epsilon,
				      horizon, 0., out + 6);
  for (size_t j = 0; j < 8; ++j)
    if (!isfinite(out[j]))
      return STATUS_DOMAIN;
  return 0;
}

static double ratio(const gr_context_t *p, double t)
{
  gr_values_t v;
  if (values(p->n, p->records, p->pivot, t, &v))
    return NAN;
  return equation_horizon_ratio(p->k, v.a, v.h);
}

/* Absolute coordinate tolerance matches the frozen GR root request. */
static int root(const gr_context_t *p, double target, double lo, double hi,
		double *out)
{
  if (!(hi >= lo))
    return GR_ROOT;
  double a = ratio(p, lo) - target, b = ratio(p, hi) - target;
  if (!isfinite(a) || !isfinite(b))
    return GR_ROOT;
  if (a == 0.) {
    *out = lo;
    return 0;
  }
  if (b == 0.) {
    *out = hi;
    return 0;
  }
  if ((a < 0.) == (b < 0.))
    return GR_ROOT;
  for (size_t i = 0; i < policy_constants.solver.root_iterations; ++i) {
    double m = lo + (hi - lo) * .5, f = ratio(p, m) - target;
    if (!isfinite(f))
      return GR_ROOT;
    if (f == 0. || hi - lo <= policy_constants.solver.mode_root_width ||
	m == lo || m == hi) {
      *out = m;
      return 0;
    }
    if ((a < 0.) == (f < 0.)) {
      lo = m;
      a = f;
    } else
      hi = m;
  }
  return GR_ROOT;
}

static double frequency(const gr_context_t *p, double t, int scalar)
{
  gr_values_t v;
  if (values(p->n, p->records, p->pivot, t, &v))
    return NAN;
  return equation_adiabatic_frequency_ratio(
      v.epsilon, scalar ? v.potential : 0., v.h,
      equation_horizon_ratio(p->k, v.a, v.h));
}
int gr_task_valid(const gr_task_t *t, size_t size)
{
  return t && size == sizeof *t && isfinite(t->pivot_remaining) &&
	 t->pivot_remaining > 0. && isfinite(t->pivot_ratio) &&
	 t->pivot_ratio > 0. && isfinite(t->depth) && t->depth > 1. &&
	 valid_tol(t->background_tolerance) && valid_tol(t->mode_tolerance);
}

int classical_on_background(const classical_background_t *bg,
			    const gr_task_t *task, size_t task_size,
			    gr_result_t *rows, size_t rows_size,
			    gr_diagnostics_t *diag, size_t diag_size)
{
  if (!rows || rows_size != LQC_GR_ROW_COUNT * sizeof *rows || !diag ||
      diag_size != sizeof *diag)
    return STATUS_INVALID;
  memset(rows, 0, rows_size);
  memset(diag, 0, diag_size);
  if (!gr_task_valid(task, task_size) || !bg || !bg->segment.records ||
      !bg->segment.count || bg->segment.dimension != 2 ||
      bg->tolerance != task->background_tolerance)
    return STATUS_INVALID;
  const background_segment_t *s = &bg->segment;
  const double end = s->event_time, pivot = end - task->pivot_remaining;
  if (!(pivot > 0. && pivot < end))
    return GR_ROOT;
  gr_values_t v;
  if (values(s->count, s->records, pivot, pivot, &v))
    return STATUS_DOMAIN;
  const double k = task->pivot_ratio * v.h, pivot_hubble = v.h;
  if (!(k > 0.) || !isfinite(k))
    return STATUS_INVALID;
  gr_context_t ctx = {s->count, s->records, pivot, k};
  double crossing, start;
  int status = root(&ctx, 1., 0., end - 1., &crossing);
  if (status)
    return status;
  status = root(&ctx, task->depth, 0., crossing, &start);
  if (status)
    return status;
  if (!(start >= policy_constants.solver.gr_minimum_start_efolds &&
	start + policy_constants.solver.gr_wkb_half_width < end))
    return GR_WKB;
  if (!(crossing + policy_constants.ranges.gr_freeze_efolds[2] < end))
    return GR_FREEZE;
  if (values(s->count, s->records, pivot, start, &v))
    return STATUS_DOMAIN;
  const double initial_ratio = ratio(&ctx, start),
	       crossing_ratio = ratio(&ctx, crossing);
  if (fabs(initial_ratio / task->depth - 1.) >
	  policy_constants.quality.gr_ratio_residual ||
      fabs(crossing_ratio - 1.) > policy_constants.quality.gr_ratio_residual)
    return GR_ROOT;
  double initial[8];
  for (size_t j = 0; j < 2; ++j) {
    const int scalar = j == 0;
    const double
	f = frequency(&ctx, start, scalar),
	fd = (frequency(&ctx, start + policy_constants.solver.gr_wkb_half_width,
			scalar) -
	      frequency(&ctx, start - policy_constants.solver.gr_wkb_half_width,
			scalar)) /
	     policy_constants.solver.gr_wkb_full_width;
    if (!(f > 0.) || !isfinite(fd))
      return GR_WKB;
    double state[3];
    equation_scaled_adiabatic_state(f, fd, initial_ratio,
				    scalar ? v.log_derivative : 0., state);
    initial[j * 4] = state[0];
    initial[j * 4 + 1] = 0.;
    initial[j * 4 + 2] = state[1];
    initial[j * 4 + 3] = state[2];
  }
  const double tensor_norm = 1. / (v.a * sqrt(2. * k)),
	       scalar_norm = tensor_norm * v.h / v.velocity;
  double *records = NULL;
  size_t count = 0, rejected = 0, nfev = 0;
  status = gr_mode_integrate(
      s->count, s->records, pivot, k, start,
      crossing + policy_constants.ranges.gr_freeze_efolds[2],
      task->mode_tolerance, initial, &records, &count, &rejected, &nfev);
  if (status)
    return status;
  gr_result_t result[LQC_GR_ROW_COUNT];
  if (!count || !records) {
    status = GR_FREEZE;
    goto done;
  }
  for (size_t j = 0; j < LQC_GR_ROW_COUNT; ++j) {
    const double freeze = policy_constants.ranges.gr_freeze_efolds[j],
		 t = crossing + freeze;
    double y[8];
    records_sample(count, 8, records, 1, &t, y);
    result[j].freeze_efolds = freeze;
    result[j].scalar_power =
	equation_scalar_power(k, y[0] * scalar_norm, y[1] * scalar_norm);
    result[j].tensor_power =
	equation_tensor_power(k, y[4] * tensor_norm, y[5] * tensor_norm);
    if (!(result[j].scalar_power > 0.) || !(result[j].tensor_power > 0.) ||
	!isfinite(result[j].scalar_power) ||
	!isfinite(result[j].tensor_power)) {
      status = GR_POWER;
      goto done;
    }
  }
  memcpy(rows, result, sizeof result);
  diag->end_efolds = end;
  diag->pivot_efolds = pivot;
  diag->initial_efolds = start;
  diag->crossing_efolds = crossing;
  diag->pivot_hubble = pivot_hubble;
  diag->wavenumber = k;
  diag->initial_ratio = initial_ratio;
  diag->crossing_ratio = crossing_ratio;
  diag->accepted = count;
  diag->rejected = rejected;
  diag->rhs_evaluations = nfev;
done:
  dop853_free(records);
  return status;
}

int classical_calculate(const gr_task_t *task, size_t task_size,
			gr_result_t *rows, size_t rows_size,
			gr_diagnostics_t *diag, size_t diag_size)
{
  if (!rows || rows_size != LQC_GR_ROW_COUNT * sizeof *rows || !diag ||
      diag_size != sizeof *diag)
    return STATUS_INVALID;
  memset(rows, 0, rows_size);
  memset(diag, 0, diag_size);
  if (!gr_task_valid(task, task_size))
    return STATUS_INVALID;
  classical_background_t bg;
  int status = classical_build(task->background_tolerance, &bg, sizeof bg);
  if (!status)
    status = classical_on_background(&bg, task, task_size, rows, rows_size,
				     diag, diag_size);
  classical_release(&bg);
  return status;
}
