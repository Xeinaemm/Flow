/* Orchestration of the frozen effective LQC background model.
 * Integration uses a process-local input case and caller-owned results. */
#include <background.h>
#include <constants.h>
#include <float.h>
#include <string.h>

typedef struct {
  size_t count, dim;
  const double *records;
  double target;
  int kind;
} dense_root_t;

typedef struct {
  int history;
  double target, tol;
} calibration_root_t;

int background_abi(void) { return BACKGROUND_ABI; }

void background_release(background_t *bg)
{
  if (!bg)
    return;
  dop853_free(bg->bounce.records);
  dop853_free(bg->preinflation.records);
  dop853_free(bg->inflation.records);
  dop853_free(bg->late.records);
  memset(bg, 0, sizeof *bg);
}

int background_expanding(double field, double velocity, int classical,
			 double *out)
{
  if (!out || !isfinite(field) || !isfinite(velocity) ||
      (classical != 0 && classical != 1))
    return STATUS_INVALID;
  const double rho = equation_energy_density(field, velocity);
  const double h2 = classical ? equation_gr_friedmann_squared(rho)
			      : equation_friedmann_squared(rho);
  if (!(h2 > 0.) || !isfinite(h2))
    return BG_DOMAIN;
  const double h = sqrt(h2);
  const double hd = classical ? equation_gr_hubble_derivative(velocity)
			      : equation_hubble_derivative(velocity, rho);
  out[0] = h;
  out[1] = equation_epsilon_hubble(h, hd);
  out[2] = rho;
  return isfinite(out[1]) ? STATUS_OK : BG_DOMAIN;
}

static int segment(int kind, double start, double end, double tol,
		   double max_step, double target, const double *initial,
		   const double *scale, background_segment_t *s)
{
  double atol[5];
  s->dimension = (size_t)(8 - kind);
  for (size_t j = 0; j < s->dimension; ++j)
    atol[j] = tol * scale[j];
  int status =
      background_integrate(kind, lqc_study_values.critical_density,
			   lqc_study_values.potential_amplitude,
			   lqc_study_values.potential_steepness, start, end,
			   tol, max_step, target, initial, atol, &s->records,
			   &s->count, &s->rejected, &s->nfev, &s->event_time);
  if (status)
    return status;
  if (!s->records || !s->count || !isfinite(s->event_time))
    return BG_EVENT;
  const size_t width = 2 + 9 * s->dimension;
  const double *last = s->records + (s->count - 1) * width;
  if (!(s->event_time > last[0] && s->event_time <= last[1]))
    return BG_EVENT;
  records_sample(s->count, s->dimension, s->records, 1, &s->event_time,
		 s->end_state);
  double residual;
  if (kind == 5) {
    double state[3];
    status = background_expanding(s->end_state[0], s->end_state[1], 0, state);
    if (status)
      return status;
    residual = state[1] - target;
  } else
    residual = s->end_state[kind == 3 ? 3 : 0] - target;
  return isfinite(residual) &&
		 fabs(residual) <= policy_constants.quality.event_residual
	     ? STATUS_OK
	     : BG_EVENT;
}

/* Safeguarded bracketed bisection. Absolute coordinate tolerance 1e-13,
 * with a representable-number termination check. No extrapolation. */
typedef int (*Residual)(double, void *, double *);
static int root(Residual fn, void *ctx, double lo, double hi, double *out)
{
  double a, b, m, f;
  int status;
  if (!(lo <= hi) || !isfinite(lo) || !isfinite(hi) || !out)
    return BG_ROOT;
  if ((status = fn(lo, ctx, &a)) || (status = fn(hi, ctx, &b)))
    return status;
  if (!isfinite(a) || !isfinite(b))
    return BG_ROOT;
  if (a == 0.) {
    *out = lo;
    return 0;
  }
  if (b == 0.) {
    *out = hi;
    return 0;
  }
  if ((a < 0.) == (b < 0.))
    return BG_ROOT;
  for (size_t iter = 0; iter < policy_constants.solver.root_iterations;
       ++iter) {
    m = lo + (hi - lo) * .5;
    if (m == lo || m == hi ||
	hi - lo <= policy_constants.solver.background_root_width) {
      *out = m;
      return 0;
    }
    if ((status = fn(m, ctx, &f)))
      return status;
    if (!isfinite(f))
      return BG_ROOT;
    if (f == 0.) {
      *out = m;
      return 0;
    }
    if ((a < 0.) == (f < 0.)) {
      lo = m;
      a = f;
    } else
      hi = m;
  }
  return BG_ROOT;
}

static int dense_residual(double t, void *ctx, double *out)
{
  const dense_root_t *p = (const dense_root_t *)ctx;
  double y[5], state[3];
  records_sample(p->count, p->dim, p->records, 1, &t, y);
  if (p->kind == 0) {
    *out = y[0] - p->target;
    return 0;
  }
  int status = background_expanding(y[0], y[1], 0, state);
  if (status)
    return status;
  *out = p->kind == 1 ? state[1] - p->target : exp(t) * state[0] - p->target;
  return 0;
}
int background_conformal(size_t count, const double *records, double event_time,
			 double efolds, double *out)
{
  if (!count || count > policy_constants.solver.max_records || !records ||
      !isfinite(efolds) || !isfinite(event_time) || !out ||
      event_time <= records[0] || event_time > records[(count - 1) * 38 + 1])
    return STATUS_INVALID;
  dense_root_t ctx = {count, 4, records, efolds, 0};
  return root(dense_residual, &ctx, records[0], event_time, out);
}

int background_build(double field, double tol, int late, background_t *out,
		     size_t size)
{
  if (!out || size != sizeof *out)
    return STATUS_INVALID;
  memset(out, 0, sizeof *out);
  if (!isfinite(field) || !isfinite(tol) ||
      tol < policy_constants.quality.min_tolerance_eps * DBL_EPSILON ||
      (late != 0 && late != 1))
    return STATUS_INVALID;
  const double initial[5] = {0., field, equation_bounce_velocity(field), 0.,
			     0.};
  const double *bs = policy_constants.solver.bounce_atol_scale;
  const double *cs = policy_constants.solver.pre_atol_scale;
  const double *is = policy_constants.solver.inflation_atol_scale;
  int status = segment(3, 0., policy_constants.solver.bounce_time_limit, tol,
		       INFINITY, policy_constants.solver.bounce_fraction,
		       initial, bs, &out->bounce);
  if (status)
    goto fail;
  const double *b = out->bounce.end_state;
  out->constraint_error = fabs(
      equation_friedmann_constraint(equation_energy_density(b[1], b[2]), b[3]));
  if (!isfinite(out->constraint_error) ||
      out->constraint_error >
	  fmax(policy_constants.quality.constraint_floor,
	       policy_constants.quality.constraint_tol_factor * tol)) {
    status = BG_CONSTRAINT;
    goto fail;
  }
  const double pre[4] = {b[0], b[1], b[2], b[4]};
  status = segment(4, 0., policy_constants.solver.conformal_time_limit, tol,
		   INFINITY, policy_constants.solver.split_efolds, pre, cs,
		   &out->preinflation);
  if (status)
    goto fail;
  const double *split = out->preinflation.end_state;
  status = segment(5, policy_constants.solver.split_efolds,
		   policy_constants.solver.end_efolds_limit, tol,
		   policy_constants.solver.inflation_max_step, 1., split + 1,
		   is, &out->inflation);
  if (status)
    goto fail;
  out->end_efolds = out->inflation.event_time;
  dense_root_t onset = {out->inflation.count, 3, out->inflation.records, 1., 1};
  status =
      root(dense_residual, &onset, policy_constants.solver.split_efolds,
	   fmin(policy_constants.solver.onset_efolds_max, out->end_efolds - 1.),
	   &out->onset_efolds);
  if (status)
    goto fail;
  if (late) {
    status = segment(
	4, 0., policy_constants.solver.conformal_time_limit, tol, INFINITY,
	out->onset_efolds + policy_constants.solver.late_efolds_margin, split,
	cs, &out->late);
    if (status)
      goto fail;
  }
  return 0;
fail:
  background_release(out);
  return status;
}

int background_thermal_state(double field, double velocity, int history,
			     double *out)
{
  if (!out || !isfinite(field) || !isfinite(velocity) ||
      (history != HISTORY_INSTANT && history != HISTORY_MATTER))
    return STATUS_INVALID;
  const accepted_constants_t *p = &accepted_constants;
  const lqc_study_t *study = &lqc_study_values;
  const double rho = equation_energy_density(field, velocity);
  const double gev = rho * pow(p->reduced_planck_mass_gev, 4.);
  double temperature, expansion = 0.;
  if (history == HISTORY_INSTANT)
    temperature =
	equation_radiation_temperature(gev, p->relativistic_degrees_reheating);
  else {
    temperature = study->matter_reheating_temperature_gev;
    if (equation_reheating_efolds(
	    gev,
	    equation_radiation_density(temperature,
				       p->relativistic_degrees_reheating),
	    0., &expansion))
      return BG_THERMAL;
  }
  if (!(temperature > 0.) || !isfinite(temperature) || !isfinite(expansion) ||
      !(rho > 0.))
    return BG_THERMAL;
  out[0] = temperature;
  out[1] = expansion;
  out[2] = rho;
  return 0;
}

int background_thermal(const background_t *bg, int history, double *out)
{
  if (!bg || !bg->inflation.records)
    return STATUS_INVALID;
  return background_thermal_state(bg->inflation.end_state[0],
				  bg->inflation.end_state[1], history, out);
}

static int field_residual(double field, void *ctx, double *out)
{
  const calibration_root_t *p = (const calibration_root_t *)ctx;
  background_t bg;
  double thermal[3];
  int status = background_build(field, p->tol, 0, &bg, sizeof bg);
  if (status)
    return status;
  status = background_thermal(&bg, p->history, thermal);
  if (!status)
    *out =
	log(equation_simulation_pivot(bg.end_efolds, thermal[1], thermal[0]) /
	    p->target);
  background_release(&bg);
  return status;
}

int background_calibrate(int history, double factor, double tol,
			 background_result_t *out, size_t size)
{
  if (!out || size != sizeof *out)
    return STATUS_INVALID;
  memset(out, 0, sizeof *out);
  if ((history != HISTORY_INSTANT && history != HISTORY_MATTER) ||
      !isfinite(factor) || !(factor > 0.) || !isfinite(tol) ||
      tol < policy_constants.quality.min_tolerance_eps * DBL_EPSILON)
    return STATUS_INVALID;
  calibration_root_t ctx = {
      history, lqc_study_values.reference_pivot_simulation * factor, tol};
  double field, thermal[3], pivot_n, h[3], state[3], eta;
  int status =
      root(field_residual, &ctx, policy_constants.solver.bounce_field_min,
	   policy_constants.solver.bounce_field_max, &field);
  if (status)
    return status;
  background_t bg;
  status = background_build(field, tol, 1, &bg, sizeof bg);
  if (status)
    return status;
  status = background_thermal(&bg, history, thermal);
  if (status)
    goto done;
  const double pivot =
      equation_simulation_pivot(bg.end_efolds, thermal[1], thermal[0]);
  dense_root_t pr = {bg.inflation.count, 3, bg.inflation.records, pivot, 2};
  status = root(dense_residual, &pr, bg.onset_efolds, bg.end_efolds, &pivot_n);
  if (status)
    goto done;
  records_sample(bg.inflation.count, 3, bg.inflation.records, 1, &pivot_n,
		 state);
  status = background_expanding(state[0], state[1], 0, h);
  if (status)
    goto done;
  status = background_conformal(bg.late.count, bg.late.records,
				bg.late.event_time, bg.onset_efolds, &eta);
  if (status)
    goto done;
  const double residual = log(pivot / ctx.target);
  if (!isfinite(residual) ||
      fabs(residual) > policy_constants.quality.pivot_log_residual) {
    status = BG_ROOT;
    goto done;
  }
  const background_result_t result = {field,
				      equation_bounce_velocity(field),
				      bg.onset_efolds,
				      bg.end_efolds,
				      bg.end_efolds - pivot_n,
				      pivot,
				      h[0],
				      thermal[0],
				      thermal[1],
				      thermal[2],
				      bg.bounce.event_time +
					  bg.preinflation.event_time + eta,
				      bg.constraint_error,
				      residual};
  *out = result;
done:
  background_release(&bg);
  return status;
}
