/* FP64 elementwise NO objective; never reassociate or contract operations.
 * The caller reduces the full objective array.
 */
#include <classical.h>
#include <constants.h>
#include <kernel_api.h>
#include <math.h>
#include <stddef.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#define RESTRICT __restrict
#else
#define EXPORT __attribute__((visibility("default")))
#define RESTRICT restrict
#endif

/* Experimental adaptive DOP853, forward integration only. Four FP64
 * components represent two real oscillators or two complex variables;
 * the three background systems have three, four or five real components.
 * Complex error norms use the complex magnitude, not four real components.
 * A dense record contains endpoints, old/new state and 7 coefficient vectors.
 * The objective uses caller-owned inputs and local buffers. */
typedef struct {
  size_t n, d;
  const double *ts, *orig, *h, *f, *old;
  int kind, scalar;
  double k, critical, amplitude, steepness, pivot;
} mode_context_t;

typedef struct {
  double x[2], value;
} no_vertex_t;

typedef struct {
  no_vertex_t s[3], reflection, request;
  double bar[2];
  enum NoPhase phase;
  int index, iteration, outside, success;
} no_search_t;

enum NoPhase {
  NO_INIT,
  NO_REFLECT,
  NO_EXPAND,
  NO_CONTRACT,
  NO_SHRINK,
  NO_DONE
};

static inline double summand(double a, double ad, double b, double bd, double w,
			     double c, double d)
{
  return w * fabs(vacuum_amplitude(a, ad, b, bd, c, d));
}

EXPORT void vacuum_summands(size_t n, const double *a, const double *ad,
			    const double *b, const double *bd, const double *w,
			    ptrdiff_t fstep, ptrdiff_t wstep, double c,
			    double d, double *RESTRICT out)
{
  if (fstep == 1 && wstep == 1) {
    for (size_t i = 0; i < n; ++i) {
      out[i] = summand(a[i], ad[i], b[i], bd[i], w[i], c, d);
    }
  } else {
    for (size_t i = 0; i < n; ++i) {
      ptrdiff_t j = (ptrdiff_t)i * fstep;
      ptrdiff_t k = (ptrdiff_t)i * wstep;
      out[i] = summand(a[j], ad[j], b[j], bd[j], w[k], c, d);
    }
  }
}

/* DOP853 dense output, ascending left-side knot selection.
 * Packed, validated real FP64 coefficients are owned by the caller.
 * Preserve the seven alternating add/multiply stages and final offset.
 */
/* Records: [left,right,y_old,y_new,F0..F6], width 2+9*d. */
static void record_eval(const double *r, size_t d, double t, double *out)
{
  const double x = (t - r[0]) / (r[1] - r[0]);
  const double one_minus_x = 1.0 - x;
  for (size_t j = 0; j < d; ++j) {
    double y = 0.0;
    for (size_t s = 0; s < 7; ++s) {
      y += r[2 + 2 * d + (6 - s) * d + j];
      y *= s % 2 == 0 ? x : one_minus_x;
    }
    out[j] = y + r[2 + j];
  }
}

static void record_search(size_t n, size_t d, const double *records, double t,
			  double *out)
{
  const size_t width = 2 + 9 * d;
  size_t lo = 0, hi = n - 1;
  while (lo < hi) {
    size_t mid = lo + (hi - lo) / 2;
    if (records[mid * width + 1] < t)
      lo = mid + 1;
    else
      hi = mid;
  }
  record_eval(records + lo * width, d, t, out);
}

EXPORT void dense_eval(double t, size_t n, size_t d, const double *ts,
		       const double *orig, const double *h, const double *f,
		       const double *old, double *RESTRICT out)
{
  /* Null orig selects record layout. All records remain owned by caller.
	 */
  if (!orig) {
    record_search(n, d, ts, t, out);
    return;
  }
  size_t lo = 0, hi = n + 1;
  while (lo < hi) {
    size_t mid = lo + (hi - lo) / 2;
    if (ts[mid] < t)
      lo = mid + 1;
    else
      hi = mid;
  }
  size_t s = lo ? lo - 1 : 0;
  if (s >= n)
    s = n - 1;
  const double x = (t - orig[s]) / h[s];
  const double one_minus_x = 1.0 - x;
  for (size_t j = 0; j < d; ++j) {
    double y = 0.0;
    for (size_t i = 0; i < 7; ++i) {
      y += f[(s * 7 + 6 - i) * d + j];
      y *= (i % 2 == 0) ? x : one_minus_x;
    }
    out[j] = y + old[s * d + j];
  }
}

/* Fused perturbation RHS with fixed arithmetic grouping. */
/* kind=0 bounce, 1 expanding conformal, 2 expanding e-folds. In the
 * complex case the state is four interleaved FP64 real/imaginary components. */
EXPORT int mode_rhs(double t, size_t n, size_t d, const double *ts,
		    const double *orig, const double *h, const double *f,
		    const double *old, int kind, int scalar, double k,
		    double critical, double amplitude, double steepness,
		    const double *state, double *out)
{
  double bg[5];
  if (n == 0 || d > 5 || kind < 0 || kind > 2 ||
      d < (kind == 0   ? 4u
	   : kind == 1 ? 3u
		       : 2u))
    return 1;
  dense_eval(t, n, d, ts, orig, h, f, old, bg);
  const double field = bg[kind == 2 ? 0 : 1];
  const double velocity = bg[kind == 2 ? 1 : 2];
  const double v = potential_p(field, amplitude, steepness);
  const double velocity2 = velocity * velocity;
  const double density = velocity2 / 2.0 + v;
  if (!(density > 0.0))
    return 2;
  double hubble;
  if (kind == 0) {
    hubble = sqrt(density / 3.0) * bg[3];
  } else {
    const double h2 = friedmann_p(density, critical);
    if (!(h2 > 0.0))
      return 2;
    hubble = sqrt(h2);
  }
  const double u = scalar ? scalar_potential_p(field, velocity, hubble, density,
					       amplitude, steepness, v)
			  : 0.0;
  const double a = exp(kind == 2 ? t : bg[0]);
  if (kind != 2) {
    const double pressure = velocity2 / 2.0 - v;
    double mass = -(a * a) * (density - 3.0 * pressure) / 6.0;
    if (scalar)
      mass += (a * a) * u;
    const double omega2 = k * k + mass;
    out[0] = state[1];
    out[1] = -omega2 * state[0];
    out[2] = state[3];
    out[3] = -omega2 * state[2];
  } else {
    const double hdot = hdot_p(velocity, density, critical);
    const double epsilon = -hdot / (hubble * hubble);
    const double mass = mass_p(density, velocity, u, hubble, critical);
    const double ratio = k / (a * hubble);
    const double freq = ratio * ratio + mass;
    const double damping = -(3.0 - epsilon);
    out[0] = state[2];
    out[1] = state[3];
    out[2] = damping * state[2] - freq * state[0];
    out[3] = damping * state[3] - freq * state[1];
  }
  for (size_t j = 0; j < 4; ++j) {
    if (!isfinite(out[j]))
      return 3;
  }
  return 0;
}

/* Background system: regularized bounce (5), conformal (4), e-folds (3).
 * All three are the exact equations of background.py; no reprojecting inside
 * RHS. */
static int background_eval(const mode_context_t *p, const double *y,
			   double *out)
{
  const int kind = p->kind;
  const double field = y[kind == 5 ? 0 : 1], v = y[kind == 5 ? 1 : 2];
  double potential_value, vp;
  potential_and_slope_p(field, p->amplitude, p->steepness, &potential_value,
			&vp);
  const double v2 = v * v, rho = v2 / 2.0 + potential_value;
  if (!(rho > 0.0) || !isfinite(rho))
    return 2;
  double H;
  if (kind == 3)
    H = sqrt(rho / 3.0) * y[3];
  else {
    const double h2 = friedmann_p(rho, p->critical);
    if (!(h2 > 0.0))
      return 2;
    H = sqrt(h2);
  }
  const double accel = -3.0 * H * v - vp;
  if (kind == 5) {
    out[0] = v / H;
    out[1] = accel / H;
    out[2] = 1.0 / H;
  } else {
    const double a = exp(y[0]);
    out[0] = a * H;
    out[1] = a * v;
    out[2] = a * accel;
    if (kind == 3) {
      out[3] = a * (sqrt(3.0 * rho) * v2 / (2.0 * p->critical));
      out[4] = a;
    } else
      out[3] = a;
  }
  for (size_t j = 0; j < p->d; ++j)
    if (!isfinite(out[j]))
      return 2;
  return 0;
}

/* Terminal events are rising crossings; inflation uses epsilon_H - 1. */
static double background_event(const mode_context_t *p, const double *y,
			       double target)
{
  if (p->kind == 6) {
    double state[3];
    if (background_expanding(y[0], y[1], 1, state))
      return NAN;
    return state[1] - target;
  }
  if (p->kind == 3)
    return y[3] - target;
  if (p->kind == 4)
    return y[0] - target;
  const double v2 = y[1] * y[1];
  const double rho = v2 / 2.0 + potential_p(y[0], p->amplitude, p->steepness);
  const double h2 = friedmann_p(rho, p->critical);
  if (!(h2 > 0.0))
    return NAN;
  const double H = sqrt(h2);
  return (v2 / 2.0 * (1.0 - 2.0 * rho / p->critical)) / (H * H) - target;
}

static int mode_eval(const mode_context_t *p, double t, const double *y,
		     double *out)
{
  if (p->kind == 6)
    return gr_background_rhs(y, out);
  if (p->kind == 7)
    return gr_mode_rhs(p->n, p->ts, p->pivot, p->k, t, y, out);
  if (p->kind >= 3)
    return background_eval(p, y, out);
  return mode_rhs(t, p->n, p->d, p->ts, p->orig, p->h, p->f, p->old, p->kind,
		  p->scalar, p->k, p->critical, p->amplitude, p->steepness, y,
		  out);
}

static double mag(const double *y, size_t i, int complex_state)
{
  return complex_state ? hypot(y[2 * i], y[2 * i + 1]) : fabs(y[i]);
}

static double scaled_norm(const double *y, const double *scale, int cx,
			  size_t n)
{
  double s = 0.0;
  for (size_t j = 0; j < n; ++j) {
    double v = mag(y, j, cx) / scale[j];
    s += v * v;
  }
  return sqrt(s / (double)n);
}

static void stage_sum(double K[16][8], const double *coef, size_t count,
		      double *out, size_t width)
{
  for (size_t j = 0; j < width; ++j) {
    double s = 0.0;
    for (size_t i = 0; i < count; ++i)
      s += K[i][j] * coef[i];
    out[j] = s;
  }
}

static double step_error(double K[16][8], double h, const double *scale, int cx,
			 size_t width)
{
  double e5[8], e3[8], n5 = 0.0, n3 = 0.0;
  size_t n = cx ? width / 2u : width;
  stage_sum(K, dop853_e5, 13, e5, width);
  stage_sum(K, dop853_e3, 13, e3, width);
  for (size_t j = 0; j < n; ++j) {
    double a = mag(e5, j, cx) / scale[j], b = mag(e3, j, cx) / scale[j];
    n5 += a * a;
    n3 += b * b;
  }
  if (n5 == 0.0 && n3 == 0.0)
    return 0.0;
  return fabs(h) * n5 /
	 sqrt((n5 + policy_constants.dop853.error_correction * n3) * (double)n);
}

/* Status: 1 invalid input, 2 RHS/nonfinite state, 3 step underflow,
 * 4 bounded step/storage limit, 5 allocation failure. On error no ownership
 * transfers; on success caller must use dop853_free. */
static int integrate_core(const mode_context_t *p, size_t width, int cx,
			  double t, double end, double rtol, const double *atol,
			  double max_step, const double *initial,
			  double event_target, double **records, size_t *count,
			  size_t *rejected_count, size_t *nfev,
			  double *event_time)
{
  const size_t components = cx ? width / 2u : width;
  const size_t record_width = 2 + 9 * width;
  double y[8], yn[8], temp[8], delta[8], scale[8], K[16][8];
  double *data = NULL;
  size_t used = 0, cap = 0, attempts = 0;
  int status = 0;
  *records = NULL;
  *count = 0;
  *rejected_count = 0;
  *nfev = 0;
  *event_time = NAN;
  if (!isfinite(t) || !isfinite(end) || !(end > t) || !isfinite(rtol) ||
      rtol < policy_constants.quality.min_tolerance_eps * DBL_EPSILON ||
      !(max_step > 0.0))
    return 1;
  for (size_t j = 0; j < components; ++j)
    if (!isfinite(atol[j]) || !(atol[j] > 0.0))
      return 1;
  memcpy(y, initial, width * sizeof(double));
  for (size_t j = 0; j < width; ++j)
    if (!isfinite(y[j]))
      return 1;
  if (mode_eval(p, t, y, K[0]))
    return 2;
  ++*nfev;
  for (size_t j = 0; j < components; ++j)
    scale[j] = atol[j] + rtol * mag(y, j, cx);
  double d0 = scaled_norm(y, scale, cx, components),
	 d1 = scaled_norm(K[0], scale, cx, components);
  double h0 = (d0 < policy_constants.dop853.initial_norm_floor ||
	       d1 < policy_constants.dop853.initial_norm_floor)
		  ? policy_constants.dop853.initial_fallback
		  : policy_constants.dop853.initial_scale * d0 / d1;
  h0 = fmin(h0, end - t);
  for (size_t j = 0; j < width; ++j)
    temp[j] = y[j] + h0 * K[0][j];
  if (mode_eval(p, t + h0, temp, K[1]))
    return 2;
  ++*nfev;
  for (size_t j = 0; j < width; ++j)
    delta[j] = K[1][j] - K[0][j];
  double d2 = scaled_norm(delta, scale, cx, components) / h0;
  double h1 = (d1 <= policy_constants.dop853.derivative_floor &&
	       d2 <= policy_constants.dop853.derivative_floor)
		  ? fmax(policy_constants.dop853.initial_fallback,
			 h0 * policy_constants.dop853.small_step_factor)
		  : pow(policy_constants.dop853.initial_scale / fmax(d1, d2),
			policy_constants.dop853.exponent);
  double step = fmin(fmin(policy_constants.dop853.initial_growth * h0, h1),
		     fmin(end - t, max_step));
  while (t < end) {
    double min_step = policy_constants.dop853.min_step_ulps *
		      fabs(nextafter(t, INFINITY) - t);
    step = fmin(max_step, fmax(step, min_step));
    int rejected = 0;
    double next = 0.0, h = 0.0;
    for (;;) {
      if (++attempts > policy_constants.solver.max_records) {
	status = 4;
	goto fail;
      }
      if (step < min_step || !(step > 0.0)) {
	status = 3;
	goto fail;
      }
      next = fmin(t + step, end);
      h = next - t;
      if (!(h > 0.0)) {
	status = 3;
	goto fail;
      }
      for (size_t s = 1; s < 12; ++s) {
	stage_sum(K, dop853_a[s], s, delta, width);
	for (size_t j = 0; j < width; ++j)
	  temp[j] = y[j] + h * delta[j];
	if (mode_eval(p, t + dop853_c[s] * h, temp, K[s])) {
	  status = 2;
	  goto fail;
	}
	++*nfev;
      }
      stage_sum(K, dop853_b, 12, delta, width);
      for (size_t j = 0; j < width; ++j)
	yn[j] = y[j] + h * delta[j];
      if (mode_eval(p, next, yn, K[12])) {
	status = 2;
	goto fail;
      }
      ++*nfev;
      for (size_t j = 0; j < components; ++j)
	scale[j] = atol[j] + rtol * fmax(mag(y, j, cx), mag(yn, j, cx));
      double err = step_error(K, h, scale, cx, width);
      if (!isfinite(err)) {
	status = 2;
	goto fail;
      }
      if (err < 1.0) {
	double factor =
	    err == 0.0 ? policy_constants.dop853.max_growth
		       : fmin(policy_constants.dop853.max_growth,
			      policy_constants.dop853.safety *
				  pow(err, -policy_constants.dop853.exponent));
	if (rejected)
	  factor = fmin(1.0, factor);
	step = h * factor;
	break;
      }
      step = h * fmax(policy_constants.dop853.min_shrink,
		      policy_constants.dop853.safety *
			  pow(err, -policy_constants.dop853.exponent));
      rejected = 1;
      ++*rejected_count;
    }
    /* Three additional stages for seventh-order dense output. */
    for (size_t s = 13; s < 16; ++s) {
      stage_sum(K, dop853_a[s], s, delta, width);
      for (size_t j = 0; j < width; ++j)
	temp[j] = y[j] + h * delta[j];
      if (mode_eval(p, t + dop853_c[s] * h, temp, K[s])) {
	status = 2;
	goto fail;
      }
      ++*nfev;
    }
    if (used == cap) {
      size_t new_cap = cap ? cap * 2 : policy_constants.dop853.initial_capacity;
      if (new_cap > policy_constants.solver.max_records)
	new_cap = policy_constants.solver.max_records;
      if (new_cap <= cap) {
	status = 4;
	goto fail;
      }
      double *grown =
	  (double *)realloc(data, new_cap * record_width * sizeof(double));
      if (!grown) {
	status = 5;
	goto fail;
      }
      data = grown;
      cap = new_cap;
    }
    double *r = data + used * record_width;
    r[0] = t;
    r[1] = next;
    memcpy(r + 2, y, width * sizeof(double));
    memcpy(r + 2 + width, yn, width * sizeof(double));
    for (size_t j = 0; j < width; ++j) {
      double dy = yn[j] - y[j];
      r[2 + 2 * width + j] = dy;
      r[2 + 3 * width + j] = h * K[0][j] - dy;
      r[2 + 4 * width + j] = 2.0 * dy - h * (K[12][j] + K[0][j]);
    }
    for (size_t s = 0; s < 4; ++s) {
      stage_sum(K, dop853_d[s], 16, delta, width);
      for (size_t j = 0; j < width; ++j)
	r[2 + (5 + s) * width + j] = h * delta[j];
    }
    for (size_t j = 2; j < record_width; ++j)
      if (!isfinite(r[j])) {
	status = 2;
	goto fail;
      }
    ++used;
    if (p->kind >= 3 && p->kind <= 6) {
      const double left = background_event(p, y, event_target);
      const double right = background_event(p, yn, event_target);
      if (!isfinite(left) || !isfinite(right)) {
	status = 2;
	goto fail;
      }
      if (left <= 0.0 && right >= 0.0) {
	/* Keep the original polynomial denominator;
				 * expose the event separately. */
	double lo = t, hi = next;
	if (left == 0.0)
	  hi = lo;
	else if (right == 0.0)
	  lo = hi;
	else
	  for (size_t iter = 0; iter < policy_constants.solver.root_iterations;
	       ++iter) {
	    const double mid = lo + (hi - lo) * 0.5;
	    if (mid == lo || mid == hi ||
		hi - lo <= policy_constants.dop853.event_ulps * DBL_EPSILON *
			       (1.0 + fabs(mid)))
	      break;
	    record_eval(r, width, mid, temp);
	    double value = background_event(p, temp, event_target);
	    if (!isfinite(value)) {
	      status = 2;
	      goto fail;
	    }
	    if (value == 0.0) {
	      lo = mid;
	      hi = mid;
	      break;
	    }
	    if (value < 0.0)
	      lo = mid;
	    else
	      hi = mid;
	  }
	*event_time = lo + (hi - lo) * 0.5;
	break;
      }
    }
    t = next;
    memcpy(y, yn, width * sizeof(double));
    memcpy(K[0], K[12], width * sizeof(double));
  }
  *records = data;
  *count = used;
  return 0;
fail:
  free(data);
  return status;
}

EXPORT int dop853_integrate(size_t n, size_t d, const double *ts,
			    const double *orig, const double *bg_h,
			    const double *f, const double *old, int kind,
			    int scalar, double k, double critical,
			    double amplitude, double steepness, double t,
			    double end, double rtol, double atol,
			    double max_step, const double *initial,
			    double **records, size_t *count,
			    size_t *rejected_count, size_t *nfev)
{
  mode_context_t p = {n,    d,	    ts, orig,	  bg_h,	     f,		old,
		      kind, scalar, k,	critical, amplitude, steepness, 0.};
  double tolerances[4] = {atol, atol, atol, atol}, ignored;
  if (kind < 0 || kind > 2)
    return 1;
  return integrate_core(&p, 4, kind == 2, t, end, rtol, tolerances, max_step,
			initial, NAN, records, count, rejected_count, nfev,
			&ignored);
}

EXPORT int background_integrate(int kind, double critical, double amplitude,
				double steepness, double t, double end,
				double rtol, double max_step, double target,
				const double *initial, const double *atol,
				double **records, size_t *count,
				size_t *rejected_count, size_t *nfev,
				double *event_time)
{
  if (kind < 3 || kind > 5 || !(critical > 0.0) || !(amplitude > 0.0) ||
      !isfinite(steepness) || !isfinite(target))
    return 1;
  const size_t width = (size_t)(8 - kind);
  mode_context_t p = {0,    width, NULL, NULL,	   NULL,      NULL,	 NULL,
		      kind, 0,	   0.0,	 critical, amplitude, steepness, 0.};
  return integrate_core(&p, width, 0, t, end, rtol, atol, max_step, initial,
			target, records, count, rejected_count, nfev,
			event_time);
}

/* GR background: two real components; paired GR modes: four complex
 * variables (eight interleaved FP64 components). Same adaptive controller. */
int gr_background_integrate(double tol, const double *initial, double **records,
			    size_t *count, size_t *rejected, size_t *nfev,
			    double *event_time)
{
  mode_context_t p = {0, 2, NULL, NULL, NULL, NULL, NULL,
		      6, 0, 0.,	  0.,	0.,   0.,   0.};
  const double atol[2] = {tol * policy_constants.solver.inflation_atol_scale[0],
			  tol *
			      policy_constants.solver.inflation_atol_scale[1]};
  return integrate_core(&p, 2, 0, 0., policy_constants.solver.end_efolds_limit,
			tol, atol, policy_constants.dop853.gr_max_step, initial,
			1., records, count, rejected, nfev, event_time);
}
int gr_mode_integrate(size_t n, const double *bg, double pivot, double k,
		      double start, double end, double tol,
		      const double *initial, double **records, size_t *count,
		      size_t *rejected, size_t *nfev)
{
  mode_context_t p = {n, 2, bg, NULL, NULL, NULL, NULL,
		      7, 0, k,	0.,   0.,   0.,	  pivot};
  const double atol[4] = {tol * .001, tol * .001, tol * .001, tol * .001};
  double ignored;
  return integrate_core(&p, 8, 1, start, end, tol, atol,
			policy_constants.dop853.gr_max_step, initial, NAN,
			records, count, rejected, nfev, &ignored);
}

EXPORT void dop853_free(double *data) { free(data); }

/* Batched dense sampling. Output point-major; the adapter transposes it. */
EXPORT void dop853_sample(size_t n, const double *records, size_t m,
			  const double *points, double *out)
{
  for (size_t i = 0; i < m; ++i)
    record_search(n, 4, records, points[i], out + 4 * i);
}

EXPORT void records_sample(size_t n, size_t d, const double *records, size_t m,
			   const double *points, double *out)
{
  for (size_t i = 0; i < m; ++i)
    record_search(n, d, records, points[i], out + d * i);
}

/* Experimental two-coordinate NO minimizer. Nonadaptive
 * Nelder-Mead, retaining the original objective grouping and multistarts.
 * Contiguous FP64 pairwise reduction topology (block size 128).
 * C exp and platform-specific reduction implementations can differ in rounding.
 */
static double no_pairwise_sum(const double *x, size_t n)
{
  if (n < 8) {
    double s = -0.0;
    for (size_t i = 0; i < n; ++i)
      s += x[i];
    return s;
  }
  if (n <= VACUUM_REDUCTION_BLOCK) {
    double r[8];
    for (size_t j = 0; j < 8; ++j)
      r[j] = x[j];
    size_t i = 8;
    for (; i < n - n % 8; i += 8)
      for (size_t j = 0; j < 8; ++j)
	r[j] += x[i + j];
    double s =
	((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; ++i)
      s += x[i];
    return s;
  }
  size_t m = n / 2;
  m -= m % 8;
  return no_pairwise_sum(x, m) + no_pairwise_sum(x + m, n - m);
}

EXPORT double vacuum_sum(size_t n, const double *x)
{
  return no_pairwise_sum(x, n);
}

/* Use a recursive 128-node partition, eight independent lanes,
 * and final scalar tree. No full-size scratch, approximate reciprocal, FMA,
 * or horizontal reduction with a different grouping. */
#if defined(__AVX2__)
static inline __m256d no_vector(const double *a, const double *ad,
				const double *b, const double *bd,
				const double *w, __m256d c, __m256d d)
{
  const __m256d bv = _mm256_loadu_pd(b), bdv = _mm256_loadu_pd(bd);
  const __m256d x = _mm256_sub_pd(_mm256_loadu_pd(a), _mm256_mul_pd(c, bv));
  const __m256d y = _mm256_sub_pd(_mm256_loadu_pd(ad), _mm256_mul_pd(c, bdv));
  const __m256d q = _mm256_div_pd(_mm256_mul_pd(x, y), d);
  const __m256d extra = _mm256_mul_pd(_mm256_mul_pd(d, bv), bdv);
  const __m256d absolute =
      _mm256_andnot_pd(_mm256_set1_pd(-0.0), _mm256_add_pd(q, extra));
  return _mm256_mul_pd(_mm256_loadu_pd(w), absolute);
}
#endif

static double no_direct(size_t n, const double *a, const double *ad,
			const double *b, const double *bd, const double *w,
			double c, double d)
{
  if (n < 8) {
    double sum = -0.0;
    for (size_t i = 0; i < n; ++i)
      sum += summand(a[i], ad[i], b[i], bd[i], w[i], c, d);
    return sum;
  }
  if (n <= VACUUM_REDUCTION_BLOCK) {
    double r[8];
    size_t i = 8;
#if defined(__AVX2__)
    const __m256d cv = _mm256_set1_pd(c), dv = _mm256_set1_pd(d);
    __m256d lo = no_vector(a, ad, b, bd, w, cv, dv);
    __m256d hi = no_vector(a + 4, ad + 4, b + 4, bd + 4, w + 4, cv, dv);
    for (; i < n - n % 8; i += 8) {
      lo = _mm256_add_pd(
	  lo, no_vector(a + i, ad + i, b + i, bd + i, w + i, cv, dv));
      hi = _mm256_add_pd(hi, no_vector(a + i + 4, ad + i + 4, b + i + 4,
				       bd + i + 4, w + i + 4, cv, dv));
    }
    _mm256_storeu_pd(r, lo);
    _mm256_storeu_pd(r + 4, hi);
#else
    for (size_t j = 0; j < 8; ++j)
      r[j] = summand(a[j], ad[j], b[j], bd[j], w[j], c, d);
    for (; i < n - n % 8; i += 8)
      for (size_t j = 0; j < 8; ++j)
	r[j] +=
	    summand(a[i + j], ad[i + j], b[i + j], bd[i + j], w[i + j], c, d);
#endif
    double sum =
	((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; ++i)
      sum += summand(a[i], ad[i], b[i], bd[i], w[i], c, d);
    return sum;
  }
  size_t m = n / 2;
  m -= m % 8;
  return no_direct(m, a, ad, b, bd, w, c, d) +
	 no_direct(n - m, a + m, ad + m, b + m, bd + m, w + m, c, d);
}

/* Existing scratch-free objective in the same library. */
/* Discrete nonoscillating-vacuum objective, trapezoidal total variation. */
EXPORT double vacuum_reduce(size_t n, const double *f, const double *w,
			    double c, double d)
{
  return no_direct(n, f, f + n, f + 2 * n, f + 3 * n, w, c, d);
}

EXPORT int vacuum_simd_width(void)
{
#if defined(__AVX2__)
  return 4;
#else
  return 1;
#endif
}

/* Evaluate independent trial vertices over the same fixed grid. Each result
 * keeps the original eight lanes and 128-node reduction tree. No algebraic
 * reassociation: data loads, not floating-point results, are shared. */
#if defined(__AVX2__)
static inline __m256d no_loaded(__m256d a, __m256d ad, __m256d b, __m256d bd,
				__m256d w, __m256d c, __m256d d)
{
  const __m256d x = _mm256_sub_pd(a, _mm256_mul_pd(c, b));
  const __m256d y = _mm256_sub_pd(ad, _mm256_mul_pd(c, bd));
  const __m256d q = _mm256_div_pd(_mm256_mul_pd(x, y), d);
  const __m256d extra = _mm256_mul_pd(_mm256_mul_pd(d, b), bd);
  return _mm256_mul_pd(
      w, _mm256_andnot_pd(_mm256_set1_pd(-0.0), _mm256_add_pd(q, extra)));
}

static void no_batch_tree(size_t n, const double *a, const double *ad,
			  const double *b, const double *bd, const double *w,
			  size_t count, const double *c, const double *d,
			  const __m256d *cv, const __m256d *dv, double *out)
{
  if (n > VACUUM_REDUCTION_BLOCK) {
    double right[4];
    size_t m = n / 2;
    m -= m % 8;
    no_batch_tree(m, a, ad, b, bd, w, count, c, d, cv, dv, out);
    no_batch_tree(n - m, a + m, ad + m, b + m, bd + m, w + m, count, c, d, cv,
		  dv, right);
    for (size_t j = 0; j < count; ++j)
      out[j] += right[j];
    return;
  }
  if (n < 8) {
    for (size_t j = 0; j < count; ++j)
      out[j] = -0.0;
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < count; ++j)
	out[j] += summand(a[i], ad[i], b[i], bd[i], w[i], c[j], d[j]);
    return;
  }
  __m256d lo[4], hi[4];
  for (size_t half = 0; half < 8; half += 4) {
    const __m256d av = _mm256_loadu_pd(a + half),
		  adv = _mm256_loadu_pd(ad + half);
    const __m256d bv = _mm256_loadu_pd(b + half),
		  bdv = _mm256_loadu_pd(bd + half);
    const __m256d wv = _mm256_loadu_pd(w + half);
    __m256d *acc = half ? hi : lo;
    for (size_t j = 0; j < count; ++j)
      acc[j] = no_loaded(av, adv, bv, bdv, wv, cv[j], dv[j]);
  }
  size_t i = 8;
  for (; i < n - n % 8; i += 8) {
    for (size_t half = 0; half < 8; half += 4) {
      size_t k = i + half;
      const __m256d av = _mm256_loadu_pd(a + k), adv = _mm256_loadu_pd(ad + k);
      const __m256d bv = _mm256_loadu_pd(b + k), bdv = _mm256_loadu_pd(bd + k);
      const __m256d wv = _mm256_loadu_pd(w + k);
      __m256d *acc = half ? hi : lo;
      for (size_t j = 0; j < count; ++j)
	acc[j] = _mm256_add_pd(acc[j],
			       no_loaded(av, adv, bv, bdv, wv, cv[j], dv[j]));
    }
  }
  for (size_t j = 0; j < count; ++j) {
    double r[8];
    _mm256_storeu_pd(r, lo[j]);
    _mm256_storeu_pd(r + 4, hi[j]);
    out[j] = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (size_t k = i; k < n; ++k)
      out[j] += summand(a[k], ad[k], b[k], bd[k], w[k], c[j], d[j]);
  }
}
#endif

EXPORT int vacuum_reduce_batch(size_t n, const double *f, const double *w,
			       size_t count, const double *c, const double *d,
			       double *out)
{
  if (count < 1 || count > 4 || n < 1)
    return -1;
#if defined(__AVX2__)
  if (count > 1) {
    __m256d cv[4], dv[4];
    for (size_t j = 0; j < count; ++j) {
      cv[j] = _mm256_set1_pd(c[j]);
      dv[j] = _mm256_set1_pd(d[j]);
    }
    no_batch_tree(n, f, f + n, f + 2 * n, f + 3 * n, w, count, c, d, cv, dv,
		  out);
    return 0;
  }
#endif
  for (size_t j = 0; j < count; ++j)
    out[j] = vacuum_reduce(n, f, w, c[j], d[j]);
  return 0;
}

static void no_sort(no_vertex_t *s)
{
  for (int i = 1; i < 3; ++i) {
    no_vertex_t v = s[i];
    int j = i;
    while (j > 0 && v.value < s[j - 1].value) {
      s[j] = s[j - 1];
      --j;
    }
    s[j] = v;
  }
}

static void no_request(no_search_t *s, enum NoPhase phase, double a, double b)
{
  s->phase = phase;
  for (int j = 0; j < 2; ++j)
    s->request.x[j] = a * s->bar[j] + b * s->s[2].x[j];
}

static void no_begin_iteration(no_search_t *s)
{
  no_sort(s->s);
  if (s->iteration >= policy_constants.vacuum.max_iterations) {
    s->phase = NO_DONE;
    return;
  }
  double dx = 0.0, df = 0.0;
  for (int i = 1; i < 3; ++i) {
    for (int j = 0; j < 2; ++j)
      dx = fmax(dx, fabs(s->s[i].x[j] - s->s[0].x[j]));
    df = fmax(df, fabs(s->s[i].value - s->s[0].value));
  }
  if (isfinite(s->s[2].value) &&
      dx <= policy_constants.vacuum.coordinate_tolerance &&
      df <= policy_constants.vacuum.objective_tolerance) {
    s->success = isfinite(s->s[0].value) &&
		 s->s[0].value < policy_constants.vacuum.success_ceiling;
    s->phase = NO_DONE;
    return;
  }
  for (int j = 0; j < 2; ++j)
    s->bar[j] = (s->s[0].x[j] + s->s[1].x[j]) / 2.0;
  no_request(s, NO_REFLECT, 2.0, -1.0);
}

static void no_next_iteration(no_search_t *s)
{
  ++s->iteration;
  no_begin_iteration(s);
}

static void no_shrink(no_search_t *s, int i)
{
  s->phase = NO_SHRINK;
  s->index = i;
  for (int j = 0; j < 2; ++j)
    s->request.x[j] = s->s[0].x[j] + 0.5 * (s->s[i].x[j] - s->s[0].x[j]);
}

static void no_init(no_search_t *s, const double *start)
{
  s->phase = NO_INIT;
  s->index = 0;
  s->iteration = 1;
  s->success = 0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 2; ++j)
      s->s[i].x[j] = start[j];
    if (i > 0) {
      int j = i - 1;
      s->s[i].x[j] =
	  s->s[i].x[j] != 0.0
	      ? policy_constants.vacuum.relative_simplex * s->s[i].x[j]
	      : policy_constants.vacuum.zero_simplex;
    }
    s->s[i].value = INFINITY;
  }
  s->request = s->s[0];
}

/* One state transition per requested objective, independent of all other
 * starts. */
static void no_receive(no_search_t *s, double value)
{
  s->request.value = value;
  switch (s->phase) {
  case NO_INIT:
    s->s[s->index] = s->request;
    if (++s->index < 3)
      s->request = s->s[s->index];
    else
      no_begin_iteration(s);
    break;
  case NO_REFLECT:
    s->reflection = s->request;
    if (value < s->s[0].value)
      no_request(s, NO_EXPAND, 3.0, -2.0);
    else if (value < s->s[1].value) {
      s->s[2] = s->request;
      no_next_iteration(s);
    } else {
      s->outside = value < s->s[2].value;
      if (s->outside)
	no_request(s, NO_CONTRACT, 1.5, -0.5);
      else
	no_request(s, NO_CONTRACT, 0.5, 0.5);
    }
    break;
  case NO_EXPAND:
    s->s[2] = value < s->reflection.value ? s->request : s->reflection;
    no_next_iteration(s);
    break;
  case NO_CONTRACT:
    if (s->outside ? value <= s->reflection.value : value < s->s[2].value) {
      s->s[2] = s->request;
      no_next_iteration(s);
    } else
      no_shrink(s, 1);
    break;
  case NO_SHRINK:
    s->s[s->index] = s->request;
    if (s->index == 1)
      no_shrink(s, 2);
    else
      no_next_iteration(s);
    break;
  case NO_DONE:
    break;
  }
}

EXPORT int vacuum_minimize(size_t n, const double *f, const double *w,
			   size_t nstarts, const double *starts, double *best,
			   size_t *evaluations, size_t *successes,
			   size_t *passes, size_t *node_groups)
{
  if (n < 2 || nstarts < 1 || nstarts > 4)
    return -1;
  no_search_t searches[4];
  *evaluations = 0;
  *successes = 0;
  *passes = 0;
  *node_groups = 0;
  best[2] = INFINITY;
  for (size_t k = 0; k < nstarts; ++k)
    no_init(&searches[k], starts + 2 * k);
  for (;;) {
    size_t count = 0, map[4];
    double c[4], d[4], out[4];
    int pending = 0;
    for (size_t k = 0; k < nstarts; ++k) {
      no_search_t *s = &searches[k];
      if (s->phase == NO_DONE)
	continue;
      pending = 1;
      const double *x = s->request.x;
      if (!isfinite(x[0]) || !isfinite(x[1]) ||
	  fabs(x[0]) > policy_constants.vacuum.max_real ||
	  fabs(x[1]) > policy_constants.vacuum.max_log_frequency) {
	no_receive(s, policy_constants.vacuum.rejection_penalty);
      } else {
	c[count] = x[0];
	d[count] = exp(x[1]);
	map[count++] = k;
      }
    }
    if (!pending)
      break;
    if (count) {
      if (vacuum_reduce_batch(n, f, w, count, c, d, out) != 0)
	return -2;
      *evaluations += count;
      ++*passes;
#if defined(__AVX2__)
      *node_groups += 1;
#else
      *node_groups += count;
#endif
      for (size_t j = 0; j < count; ++j)
	no_receive(&searches[map[j]], isfinite(out[j]) ? out[j] : INFINITY);
    }
  }
  /* Original start order and strict comparison preserve first-wins ties.
	 */
  for (size_t k = 0; k < nstarts; ++k) {
    no_search_t *s = &searches[k];
    if (s->success) {
      ++*successes;
      if (s->s[0].value < best[2]) {
	best[0] = s->s[0].x[0];
	best[1] = s->s[0].x[1];
	best[2] = s->s[0].value;
	best[3] = exp(best[1]);
      }
    }
  }
  return *successes ? 0 : 1;
}
