/* DOP853 evolution and nonoscillating-vacuum objective in solver precision.
 * Preserve summation order and avoid fused contractions. */
#include <constants.h>
#include <kernel_api.h>
#include <flow_real.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

/* Experimental adaptive DOP853, forward integration only. Four FP64
 * components represent two real oscillators or two complex variables;
 * the three background systems have three, four or five real components.
 * Complex error norms use the complex magnitude, not four real components.
 * A dense record contains endpoints, old/new state and 7 coefficient vectors.
 * The objective uses caller-owned inputs and local buffers. */
typedef struct {
  size_t n, d;
  const real_t *ts, *orig, *h, *f, *old;
  int kind, scalar;
  real_t k, critical, amplitude, steepness;
} mode_context_t;

enum {
  vacuum_coordinates = 2,
  simplex_vertices = vacuum_coordinates + 1,
  reduction_lanes = 8,
  avx_double_lanes = 4
};

typedef struct {
  real_t x[vacuum_coordinates], value;
} no_vertex_t;

enum NoPhase {
  NO_INIT,
  NO_REFLECT,
  NO_EXPAND,
  NO_CONTRACT,
  NO_SHRINK,
  NO_DONE
};

typedef struct {
  no_vertex_t s[simplex_vertices], reflection, request;
  real_t bar[vacuum_coordinates];
  enum NoPhase phase;
  int index, iteration, outside, success;
} no_search_t;

static inline real_t summand(real_t a, real_t ad, real_t b, real_t bd, real_t w,
			     real_t c, real_t d)
{
  return w * real_fabs(equation_vacuum_amplitude(a, ad, b, bd, c, d));
}

void vacuum_summands(size_t n, const real_t *a, const real_t *ad,
		     const real_t *b, const real_t *bd, const real_t *w,
		     ptrdiff_t fstep, ptrdiff_t wstep, real_t c, real_t d,
		     real_t *out)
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

/** Evaluate one alternating DOP853 polynomial at the fractional position x.
 * The coefficients are grouped by term with d components per term. */
static void dense_polynomial(size_t d, real_t x, const real_t *old,
			     const real_t *coefficients, real_t *out)
{
  real_t one_minus_x = 1. - x;
  for (size_t j = 0; j < d; ++j) {
    real_t y = 0.;
    for (size_t i = 0; i < DOP853_INTERPOLATION_TERMS; ++i) {
      size_t order = DOP853_INTERPOLATION_TERMS - 1 - i;
      y += coefficients[order * d + j];
      y *= i % 2 == 0 ? x : one_minus_x;
    }
    out[j] = y + old[j];
  }
}

/** Interpolate a record containing [left,right,y_old,y_new,F0..F6]. */
static void record_eval(const real_t *r, size_t d, real_t t, real_t *out)
{
  const real_t *old = r + LQC_RECORD_HEADER_DOUBLES;
  real_t x = (t - r[0]) / (r[1] - r[0]);
  dense_polynomial(d, x, old, old + DOP853_STATE_ENDPOINTS * d, out);
}

static void record_search(size_t n, size_t d, const real_t *records, real_t t,
			  real_t *out)
{
  const size_t width = LQC_RECORD_HEADER_DOUBLES + LQC_DENSE_COEFFS_PER_DIM * d;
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

static void dense_eval(real_t t, size_t n, size_t d, const real_t *ts,
		       const real_t *orig, const real_t *h, const real_t *f,
		       const real_t *old, real_t *out)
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
  real_t x = (t - orig[s]) / h[s];
  dense_polynomial(d, x, old + s * d, f + s * DOP853_INTERPOLATION_TERMS * d,
		   out);
}

/* Fused perturbation RHS with fixed arithmetic grouping. */
/* kind=0 bounce, 1 expanding conformal, 2 expanding e-folds. In the
 * complex case the state is four interleaved FP64 real/imaginary components. */
static int mode_rhs(real_t t, size_t n, size_t d, const real_t *ts,
		    const real_t *orig, const real_t *h, const real_t *f,
		    const real_t *old, int kind, int scalar, real_t k,
		    real_t critical, real_t amplitude, real_t steepness,
		    const real_t *state, real_t *out)
{
  real_t bg[LQC_BOUNCE_STATE_DIM];
  dense_eval(t, n, d, ts, orig, h, f, old, bg);
  const real_t field = bg[kind == MODE_INFLATION ? 0 : 1];
  const real_t velocity = bg[kind == MODE_INFLATION ? 1 : 2];
  const real_t v = equation_potential_p(field, amplitude, steepness);
  const real_t density = equation_energy_density(v, velocity);
  if (!(density > 0.0))
    return 2;
  real_t hubble;
  if (kind == MODE_BOUNCE) {
    hubble = equation_regularized_hubble(density, bg[3]);
  } else {
    const real_t h2 = equation_friedmann_p(density, critical);
    if (!(h2 > 0.0))
      return 2;
    hubble = real_sqrt(h2);
  }
  const real_t u =
      scalar ? equation_scalar_potential_p(field, velocity, hubble, density,
					   amplitude, steepness, v)
	     : 0.0;
  const real_t a = real_exp(kind == MODE_INFLATION ? t : bg[0]);
  if (kind != MODE_INFLATION) {
    const real_t pressure = equation_pressure(v, velocity);
    real_t mass = equation_hybrid_tensor_mass(a, density, pressure);
    if (scalar)
      mass = equation_hybrid_scalar_mass(a, mass, u);
    const real_t omega2 = equation_mode_frequency_squared(k, mass);
    out[0] = state[1];
    out[1] = equation_canonical_mode_acceleration(state[0], omega2);
    out[2] = state[3];
    out[3] = equation_canonical_mode_acceleration(state[2], omega2);
  } else {
    const real_t hdot = equation_hdot_p(velocity, density, critical);
    const real_t epsilon = equation_epsilon_hubble(hubble, hdot);
    const real_t mass = equation_mass_p(density, velocity, u, hubble, critical);
    const real_t ratio = k / (a * hubble);
    const real_t freq = ratio * ratio + mass;
    const real_t damping = -(3.0 - epsilon);
    out[0] = state[2];
    out[1] = state[3];
    out[2] = damping * state[2] - freq * state[0];
    out[3] = damping * state[3] - freq * state[1];
  }
  for (size_t j = 0; j < LQC_MODE_STATE_DIM; ++j) {
    if (!real_isfinite(out[j]))
      return 3;
  }
  return 0;
}

/** Evolve the regularized bounce or the expanding background in conformal time or e-folds. */
static int background_eval(const mode_context_t *p, const real_t *y,
			   real_t *out)
{
  const int kind = p->kind;
  const real_t field = y[kind == BACKGROUND_INFLATION ? 0 : 1],
	       v = y[kind == BACKGROUND_INFLATION ? 1 : 2];
  real_t potential_value, vp;
  equation_potential_and_slope_p(field, p->amplitude, p->steepness,
				 &potential_value, &vp);
  const real_t v2 = v * v, rho = equation_energy_density(potential_value, v);
  if (!(rho > 0.0) || !real_isfinite(rho))
    return 2;
  real_t H;
  if (kind == BACKGROUND_BOUNCE)
    H = equation_regularized_hubble(rho, y[3]);
  else {
    const real_t h2 = equation_friedmann_p(rho, p->critical);
    if (!(h2 > 0.0))
      return 2;
    H = real_sqrt(h2);
  }
  const real_t accel = -3.0 * H * v - vp;
  if (kind == BACKGROUND_INFLATION) {
    out[0] = v / H;
    out[1] = accel / H;
    out[2] = REAL_C(1.0) / H;
  } else {
    const real_t a = real_exp(y[0]);
    out[0] = a * H;
    out[1] = a * v;
    out[2] = a * accel;
    if (kind == BACKGROUND_BOUNCE) {
      out[3] = a * (real_sqrt(3.0 * rho) * v2 / (2.0 * p->critical));
      out[4] = a;
    } else
      out[3] = a;
  }
  for (size_t j = 0; j < p->d; ++j)
    if (!real_isfinite(out[j]))
      return 2;
  return 0;
}

/* Terminal events are rising crossings; inflation uses epsilon_H - 1. */
static real_t background_event(const mode_context_t *p, const real_t *y,
			       real_t target)
{
  if (p->kind == BACKGROUND_BOUNCE)
    return y[3] - target;
  if (p->kind == BACKGROUND_PRE_INFLATION)
    return y[0] - target;
  const real_t potential =
      equation_potential_p(y[0], p->amplitude, p->steepness);
  const real_t rho = equation_energy_density(potential, y[1]);
  const real_t h2 = equation_friedmann_p(rho, p->critical);
  if (!(h2 > 0.0))
    return NAN;
  const real_t H = real_sqrt(h2);
  return equation_epsilon_hubble(H, equation_hdot_p(y[1], rho, p->critical)) -
	 target;
}

static int mode_eval(const mode_context_t *p, real_t t, const real_t *y,
		     real_t *out)
{
  if (p->kind >= BACKGROUND_BOUNCE)
    return background_eval(p, y, out);
  return mode_rhs(t, p->n, p->d, p->ts, p->orig, p->h, p->f, p->old, p->kind,
		  p->scalar, p->k, p->critical, p->amplitude, p->steepness, y,
		  out);
}

static real_t mag(const real_t *y, size_t i, int complex_state)
{
  return complex_state ? real_hypot(y[2 * i], y[2 * i + 1]) : real_fabs(y[i]);
}

static real_t scaled_norm(const real_t *y, const real_t *scale, int cx,
			  size_t n)
{
  real_t s = 0.0;
  for (size_t j = 0; j < n; ++j) {
    real_t v = mag(y, j, cx) / scale[j];
    s += v * v;
  }
  return real_sqrt(s / (real_t)n);
}

static void stage_sum(real_t K[DOP853_STAGE_COUNT][LQC_ODE_MAX_DIMENSION],
		      const real_t *coef, size_t count, real_t *out,
		      size_t width)
{
  for (size_t j = 0; j < width; ++j) {
    real_t s = 0.0;
    for (size_t i = 0; i < count; ++i)
      s += K[i][j] * coef[i];
    out[j] = s;
  }
}

static real_t step_error(real_t K[DOP853_STAGE_COUNT][LQC_ODE_MAX_DIMENSION],
			 real_t h, const real_t *scale, int cx, size_t width)
{
  real_t e5[LQC_ODE_MAX_DIMENSION], e3[LQC_ODE_MAX_DIMENSION], n5 = 0.0,
							       n3 = 0.0;
  size_t n = cx ? width / 2u : width;
  stage_sum(K, dop853_e5, DOP853_ERR_STAGES, e5, width);
  stage_sum(K, dop853_e3, DOP853_ERR_STAGES, e3, width);
  for (size_t j = 0; j < n; ++j) {
    real_t a = mag(e5, j, cx) / scale[j], b = mag(e3, j, cx) / scale[j];
    n5 += a * a;
    n3 += b * b;
  }
  if (n5 == 0.0 && n3 == 0.0)
    return 0.0;
  return real_fabs(h) * n5 /
	 real_sqrt((n5 + policy_constants.dop853.error_correction * n3) *
		   (real_t)n);
}

/* Status: 1 invalid input, 2 RHS/nonfinite state, 3 step underflow,
 * 4 bounded step/storage limit, 5 allocation failure. On error no ownership
 * transfers; on success caller must use dop853_free. */
static int integrate_core(const mode_context_t *p, size_t width, int cx,
			  real_t t, real_t end, real_t rtol, const real_t *atol,
			  real_t max_step, const real_t *initial,
			  real_t event_target, real_t **records, size_t *count,
			  size_t *rejected_count, size_t *nfev,
			  real_t *event_time)
{
  const size_t components = cx ? width / 2u : width;
  const size_t record_width =
      LQC_RECORD_HEADER_DOUBLES + LQC_DENSE_COEFFS_PER_DIM * width;
  real_t y[LQC_ODE_MAX_DIMENSION], yn[LQC_ODE_MAX_DIMENSION],
      temp[LQC_ODE_MAX_DIMENSION], delta[LQC_ODE_MAX_DIMENSION],
      scale[LQC_ODE_MAX_DIMENSION],
      K[DOP853_STAGE_COUNT][LQC_ODE_MAX_DIMENSION];
  real_t *data = NULL;
  size_t used = 0, cap = 0, attempts = 0;
  int status = 0;
  if (!records || !count || !rejected_count || !nfev || !event_time || !atol ||
      !initial)
    return DOP853_INVALID;
  *records = NULL;
  *count = 0;
  *rejected_count = 0;
  *nfev = 0;
  *event_time = NAN;
  if (!real_isfinite(t) || !real_isfinite(end) || !(end > t) ||
      !real_isfinite(rtol) ||
      rtol < policy_constants.dop853.min_tolerance_eps * REAL_EPSILON ||
      !(max_step > 0.0))
    return DOP853_INVALID;
  for (size_t j = 0; j < components; ++j)
    if (!real_isfinite(atol[j]) || !(atol[j] > 0.0))
      return DOP853_INVALID;
  memcpy(y, initial, width * sizeof(real_t));
  for (size_t j = 0; j < width; ++j)
    if (!real_isfinite(y[j]))
      return DOP853_INVALID;
  if (mode_eval(p, t, y, K[0]))
    return DOP853_DOMAIN;
  ++*nfev;
  for (size_t j = 0; j < components; ++j)
    scale[j] = atol[j] + rtol * mag(y, j, cx);
  real_t d0 = scaled_norm(y, scale, cx, components),
	 d1 = scaled_norm(K[0], scale, cx, components);
  real_t h0 = (d0 < policy_constants.dop853.initial_norm_floor ||
	       d1 < policy_constants.dop853.initial_norm_floor)
		  ? policy_constants.dop853.initial_fallback
		  : policy_constants.dop853.initial_scale * d0 / d1;
  h0 = real_fmin(h0, end - t);
  for (size_t j = 0; j < width; ++j)
    temp[j] = y[j] + h0 * K[0][j];
  if (mode_eval(p, t + h0, temp, K[1]))
    return DOP853_DOMAIN;
  ++*nfev;
  for (size_t j = 0; j < width; ++j)
    delta[j] = K[1][j] - K[0][j];
  real_t d2 = scaled_norm(delta, scale, cx, components) / h0;
  real_t h1 =
      (d1 <= policy_constants.dop853.derivative_floor &&
       d2 <= policy_constants.dop853.derivative_floor)
	  ? real_fmax(policy_constants.dop853.initial_fallback,
		      h0 * policy_constants.dop853.small_step_factor)
	  : real_pow(policy_constants.dop853.initial_scale / real_fmax(d1, d2),
		     policy_constants.dop853.exponent);
  real_t step =
      real_fmin(real_fmin(policy_constants.dop853.initial_growth * h0, h1),
		real_fmin(end - t, max_step));
  while (t < end) {
    real_t min_step = policy_constants.dop853.min_step_ulps *
		      real_fabs(real_nextafter(t, INFINITY) - t);
    step = real_fmin(max_step, real_fmax(step, min_step));
    int rejected = 0;
    real_t next = 0.0, h = 0.0;
    for (;;) {
      if (++attempts > policy_constants.dop853.max_records) {
	status = DOP853_LIMIT;
	goto fail;
      }
      if (step < min_step || !(step > 0.0)) {
	status = DOP853_STEP_UNDERFLOW;
	goto fail;
      }
      next = real_fmin(t + step, end);
      h = next - t;
      if (!(h > 0.0)) {
	status = DOP853_STEP_UNDERFLOW;
	goto fail;
      }
      for (size_t s = 1; s < DOP853_UPDATE_STAGES; ++s) {
	stage_sum(K, dop853_a[s], s, delta, width);
	for (size_t j = 0; j < width; ++j)
	  temp[j] = y[j] + h * delta[j];
	if (mode_eval(p, t + dop853_c[s] * h, temp, K[s])) {
	  status = DOP853_DOMAIN;
	  goto fail;
	}
	++*nfev;
      }
      stage_sum(K, dop853_b, DOP853_UPDATE_STAGES, delta, width);
      for (size_t j = 0; j < width; ++j)
	yn[j] = y[j] + h * delta[j];
      if (mode_eval(p, next, yn, K[DOP853_UPDATE_STAGES])) {
	status = DOP853_DOMAIN;
	goto fail;
      }
      ++*nfev;
      for (size_t j = 0; j < components; ++j)
	scale[j] = atol[j] + rtol * real_fmax(mag(y, j, cx), mag(yn, j, cx));
      real_t err = step_error(K, h, scale, cx, width);
      if (!real_isfinite(err)) {
	status = DOP853_DOMAIN;
	goto fail;
      }
      if (err < 1.0) {
	real_t factor =
	    err == 0.0
		? policy_constants.dop853.max_growth
		: real_fmin(
		      policy_constants.dop853.max_growth,
		      policy_constants.dop853.safety *
			  real_pow(err, -policy_constants.dop853.exponent));
	if (rejected)
	  factor = real_fmin(1.0, factor);
	step = h * factor;
	break;
      }
      step =
	  h * real_fmax(policy_constants.dop853.min_shrink,
			policy_constants.dop853.safety *
			    real_pow(err, -policy_constants.dop853.exponent));
      rejected = 1;
      ++*rejected_count;
    }
    /* Three additional stages for seventh-order dense output. */
    for (size_t s = DOP853_ERR_STAGES; s < DOP853_STAGE_COUNT; ++s) {
      stage_sum(K, dop853_a[s], s, delta, width);
      for (size_t j = 0; j < width; ++j)
	temp[j] = y[j] + h * delta[j];
      if (mode_eval(p, t + dop853_c[s] * h, temp, K[s])) {
	status = DOP853_DOMAIN;
	goto fail;
      }
      ++*nfev;
    }
    if (used == cap) {
      size_t new_cap = cap ? cap * 2 : policy_constants.dop853.initial_capacity;
      if (new_cap > policy_constants.dop853.max_records)
	new_cap = policy_constants.dop853.max_records;
      if (new_cap <= cap) {
	status = DOP853_LIMIT;
	goto fail;
      }
      real_t *grown =
	  (real_t *)realloc(data, new_cap * record_width * sizeof(real_t));
      if (!grown) {
	status = DOP853_ALLOCATION;
	goto fail;
      }
      data = grown;
      cap = new_cap;
    }
    real_t *r = data + used * record_width;
    r[0] = t;
    r[1] = next;
    real_t *start = r + LQC_RECORD_HEADER_DOUBLES;
    real_t *coefficients = start + DOP853_STATE_ENDPOINTS * width;
    memcpy(start, y, width * sizeof *y);
    memcpy(start + width, yn, width * sizeof *yn);
    for (size_t j = 0; j < width; ++j) {
      real_t dy = yn[j] - y[j];
      coefficients[j] = dy;
      coefficients[width + j] = h * K[0][j] - dy;
      coefficients[2 * width + j] =
	  2. * dy - h * (K[DOP853_UPDATE_STAGES][j] + K[0][j]);
    }
    const size_t endpoint_terms =
	DOP853_INTERPOLATION_TERMS - DOP853_DENSE_STAGES;
    for (size_t s = 0; s < DOP853_DENSE_STAGES; ++s) {
      stage_sum(K, dop853_d[s], DOP853_STAGE_COUNT, delta, width);
      for (size_t j = 0; j < width; ++j)
	coefficients[(endpoint_terms + s) * width + j] = h * delta[j];
    }
    for (size_t j = LQC_RECORD_HEADER_DOUBLES; j < record_width; ++j)
      if (!real_isfinite(r[j])) {
	status = DOP853_DOMAIN;
	goto fail;
      }
    ++used;
    if (p->kind >= BACKGROUND_BOUNCE) {
      const real_t left = background_event(p, y, event_target);
      const real_t right = background_event(p, yn, event_target);
      if (!real_isfinite(left) || !real_isfinite(right)) {
	status = DOP853_DOMAIN;
	goto fail;
      }
      if (left <= 0.0 && right >= 0.0) {
	/* Keep the original polynomial denominator;
				 * expose the event separately. */
	real_t lo = t, hi = next;
	if (left == 0.0)
	  hi = lo;
	else if (right == 0.0)
	  lo = hi;
	else
	  for (size_t iter = 0; iter < policy_constants.dop853.root_iterations;
	       ++iter) {
	    const real_t mid = lo + (hi - lo) * 0.5;
	    if (mid == lo || mid == hi ||
		hi - lo <= policy_constants.dop853.event_ulps * REAL_EPSILON *
			       (1.0 + real_fabs(mid)))
	      break;
	    record_eval(r, width, mid, temp);
	    real_t value = background_event(p, temp, event_target);
	    if (!real_isfinite(value)) {
	      status = DOP853_DOMAIN;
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
    memcpy(y, yn, width * sizeof(real_t));
    memcpy(K[0], K[DOP853_UPDATE_STAGES], width * sizeof(real_t));
  }
  *records = data;
  *count = used;
  return 0;
fail:
  free(data);
  return status;
}

int dop853_integrate(size_t n, size_t d, const real_t *ts, const real_t *orig,
		     const real_t *bg_h, const real_t *f, const real_t *old,
		     int kind, int scalar, real_t k, real_t critical,
		     real_t amplitude, real_t steepness, real_t t, real_t end,
		     real_t rtol, real_t atol, real_t max_step,
		     const real_t *initial, real_t **records, size_t *count,
		     size_t *rejected_count, size_t *nfev)
{
  mode_context_t p = {n,    d,	    ts, orig,	  bg_h,	     f,	       old,
		      kind, scalar, k,	critical, amplitude, steepness};
  real_t tolerances[LQC_MODE_STATE_DIM] = {atol, atol, atol, atol}, ignored;
  if (kind < MODE_BOUNCE || kind > MODE_INFLATION || !n || !ts ||
      (orig && (!bg_h || !f || !old)) || !real_isfinite(k) ||
      !real_isfinite(critical) || !real_isfinite(amplitude) ||
      !real_isfinite(steepness) || !(critical > 0.))
    return DOP853_INVALID;
  /* The final clock variable in each background record is optional. */
  size_t background_width = kind == MODE_BOUNCE ? LQC_BOUNCE_STATE_DIM
			    : kind == MODE_PRE_INFLATION
				? LQC_PRE_INFLATION_STATE_DIM
				: LQC_INFLATION_STATE_DIM;
  if (d < background_width - 1 || d > LQC_BOUNCE_STATE_DIM ||
      n > SIZE_MAX / (LQC_RECORD_HEADER_DOUBLES + LQC_DENSE_COEFFS_PER_DIM * d))
    return DOP853_INVALID;
  return integrate_core(&p, LQC_MODE_STATE_DIM, kind == MODE_INFLATION, t, end,
			rtol, tolerances, max_step, initial, NAN, records,
			count, rejected_count, nfev, &ignored);
}

int background_integrate(int kind, real_t critical, real_t amplitude,
			 real_t steepness, real_t t, real_t end, real_t rtol,
			 real_t max_step, real_t target, const real_t *initial,
			 const real_t *atol, real_t **records, size_t *count,
			 size_t *rejected_count, size_t *nfev,
			 real_t *event_time)
{
  if (kind < BACKGROUND_BOUNCE || kind > BACKGROUND_INFLATION ||
      !real_isfinite(critical) || !real_isfinite(amplitude) ||
      !(critical > 0.) || !(amplitude > 0.) || !real_isfinite(steepness) ||
      !real_isfinite(target))
    return DOP853_INVALID;
  const size_t width = kind == BACKGROUND_BOUNCE ? LQC_BOUNCE_STATE_DIM
		       : kind == BACKGROUND_PRE_INFLATION
			   ? LQC_PRE_INFLATION_STATE_DIM
			   : LQC_INFLATION_STATE_DIM;
  mode_context_t p = {0,    width, NULL, NULL,	   NULL,      NULL,	NULL,
		      kind, 0,	   0.0,	 critical, amplitude, steepness};
  return integrate_core(&p, width, 0, t, end, rtol, atol, max_step, initial,
			target, records, count, rejected_count, nfev,
			event_time);
}

void dop853_free(real_t *data) { free(data); }

/* Batched dense sampling. Output point-major; the adapter transposes it. */
void dop853_sample(size_t n, const real_t *records, size_t m,
		   const real_t *points, real_t *out)
{
  for (size_t i = 0; i < m; ++i)
    record_search(n, LQC_MODE_STATE_DIM, records, points[i],
		  out + LQC_MODE_STATE_DIM * i);
}

void records_sample(size_t n, size_t d, const real_t *records, size_t m,
		    const real_t *points, real_t *out)
{
  for (size_t i = 0; i < m; ++i)
    record_search(n, d, records, points[i], out + d * i);
}

/* Experimental two-coordinate NO minimizer. Nonadaptive
 * Nelder-Mead, retaining the original objective grouping and multistarts.
 * Contiguous FP64 pairwise reduction topology (block size 128).
 * C exp and platform-specific reduction implementations can differ in rounding.
 */
static real_t no_pairwise_sum(const real_t *x, size_t n)
{
  if (n < reduction_lanes) {
    real_t s = -0.0;
    for (size_t i = 0; i < n; ++i)
      s += x[i];
    return s;
  }
  if (n <= VACUUM_REDUCTION_BLOCK) {
    real_t r[reduction_lanes];
    for (size_t j = 0; j < reduction_lanes; ++j)
      r[j] = x[j];
    size_t i = reduction_lanes;
    for (; i < n - n % reduction_lanes; i += reduction_lanes)
      for (size_t j = 0; j < reduction_lanes; ++j)
	r[j] += x[i + j];
    real_t s =
	((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; ++i)
      s += x[i];
    return s;
  }
  size_t m = n / 2;
  m -= m % reduction_lanes;
  return no_pairwise_sum(x, m) + no_pairwise_sum(x + m, n - m);
}

real_t vacuum_sum(size_t n, const real_t *x) { return no_pairwise_sum(x, n); }

/* Use a recursive 128-node partition, eight independent lanes,
 * and final scalar tree. No full-size scratch, approximate reciprocal, FMA,
 * or horizontal reduction with a different grouping. */
#if defined(__AVX2__)
static inline __m256d no_vector(const real_t *a, const real_t *ad,
				const real_t *b, const real_t *bd,
				const real_t *w, __m256d c, __m256d d)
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

static real_t no_direct(size_t n, const real_t *a, const real_t *ad,
			const real_t *b, const real_t *bd, const real_t *w,
			real_t c, real_t d)
{
  if (n < reduction_lanes) {
    real_t sum = -0.0;
    for (size_t i = 0; i < n; ++i)
      sum += summand(a[i], ad[i], b[i], bd[i], w[i], c, d);
    return sum;
  }
  if (n <= VACUUM_REDUCTION_BLOCK) {
    real_t r[reduction_lanes];
    size_t i = reduction_lanes;
#if defined(__AVX2__)
    const __m256d cv = _mm256_set1_pd(c), dv = _mm256_set1_pd(d);
    __m256d lo = no_vector(a, ad, b, bd, w, cv, dv);
    __m256d hi = no_vector(a + avx_double_lanes, ad + avx_double_lanes,
			   b + avx_double_lanes, bd + avx_double_lanes,
			   w + avx_double_lanes, cv, dv);
    for (; i < n - n % reduction_lanes; i += reduction_lanes) {
      lo = _mm256_add_pd(
	  lo, no_vector(a + i, ad + i, b + i, bd + i, w + i, cv, dv));
      hi = _mm256_add_pd(
	  hi, no_vector(a + i + avx_double_lanes, ad + i + avx_double_lanes,
			b + i + avx_double_lanes, bd + i + avx_double_lanes,
			w + i + avx_double_lanes, cv, dv));
    }
    _mm256_storeu_pd(r, lo);
    _mm256_storeu_pd(r + avx_double_lanes, hi);
#else
    for (size_t j = 0; j < reduction_lanes; ++j)
      r[j] = summand(a[j], ad[j], b[j], bd[j], w[j], c, d);
    for (; i < n - n % reduction_lanes; i += reduction_lanes)
      for (size_t j = 0; j < reduction_lanes; ++j)
	r[j] +=
	    summand(a[i + j], ad[i + j], b[i + j], bd[i + j], w[i + j], c, d);
#endif
    real_t sum =
	((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; ++i)
      sum += summand(a[i], ad[i], b[i], bd[i], w[i], c, d);
    return sum;
  }
  size_t m = n / 2;
  m -= m % reduction_lanes;
  return no_direct(m, a, ad, b, bd, w, c, d) +
	 no_direct(n - m, a + m, ad + m, b + m, bd + m, w + m, c, d);
}

/* Existing scratch-free objective in the same library. */
/* Discrete nonoscillating-vacuum objective, trapezoidal total variation. */
real_t vacuum_reduce(size_t n, const real_t *f, const real_t *w, real_t c,
		     real_t d)
{
  if (!f || !w || n > SIZE_MAX / LQC_MODE_STATE_DIM || !(d > 0.) ||
      !real_isfinite(c) || !real_isfinite(d))
    return NAN;
  return no_direct(n, f, f + n, f + 2 * n, f + 3 * n, w, c, d);
}

int vacuum_simd_width(void)
{
#if defined(__AVX2__)
  return avx_double_lanes;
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

static void no_batch_tree(size_t n, const real_t *a, const real_t *ad,
			  const real_t *b, const real_t *bd, const real_t *w,
			  size_t count, const real_t *c, const real_t *d,
			  const __m256d *cv, const __m256d *dv, real_t *out)
{
  if (n > VACUUM_REDUCTION_BLOCK) {
    real_t right[VACUUM_BATCH_LIMIT];
    size_t m = n / 2;
    m -= m % reduction_lanes;
    no_batch_tree(m, a, ad, b, bd, w, count, c, d, cv, dv, out);
    no_batch_tree(n - m, a + m, ad + m, b + m, bd + m, w + m, count, c, d, cv,
		  dv, right);
    for (size_t j = 0; j < count; ++j)
      out[j] += right[j];
    return;
  }
  if (n < reduction_lanes) {
    for (size_t j = 0; j < count; ++j)
      out[j] = -0.0;
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < count; ++j)
	out[j] += summand(a[i], ad[i], b[i], bd[i], w[i], c[j], d[j]);
    return;
  }
  __m256d lo[VACUUM_BATCH_LIMIT], hi[VACUUM_BATCH_LIMIT];
  for (size_t half = 0; half < reduction_lanes; half += avx_double_lanes) {
    const __m256d av = _mm256_loadu_pd(a + half),
		  adv = _mm256_loadu_pd(ad + half);
    const __m256d bv = _mm256_loadu_pd(b + half),
		  bdv = _mm256_loadu_pd(bd + half);
    const __m256d wv = _mm256_loadu_pd(w + half);
    __m256d *acc = half ? hi : lo;
    for (size_t j = 0; j < count; ++j)
      acc[j] = no_loaded(av, adv, bv, bdv, wv, cv[j], dv[j]);
  }
  size_t i = reduction_lanes;
  for (; i < n - n % reduction_lanes; i += reduction_lanes) {
    for (size_t half = 0; half < reduction_lanes; half += avx_double_lanes) {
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
    real_t r[reduction_lanes];
    _mm256_storeu_pd(r, lo[j]);
    _mm256_storeu_pd(r + avx_double_lanes, hi[j]);
    out[j] = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (size_t k = i; k < n; ++k)
      out[j] += summand(a[k], ad[k], b[k], bd[k], w[k], c[j], d[j]);
  }
}
#endif

int vacuum_reduce_batch(size_t n, const real_t *f, const real_t *w,
			size_t count, const real_t *c, const real_t *d,
			real_t *out)
{
  if (!f || !w || !c || !d || !out || count < 1 || count > VACUUM_BATCH_LIMIT ||
      n < 1 || n > SIZE_MAX / LQC_MODE_STATE_DIM)
    return -1;
  for (size_t j = 0; j < count; ++j)
    if (!real_isfinite(c[j]) || !(d[j] > 0.) || !real_isfinite(d[j]))
      return -1;
#if defined(__AVX2__)
  if (count > 1) {
    __m256d cv[VACUUM_BATCH_LIMIT], dv[VACUUM_BATCH_LIMIT];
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
  for (int i = 1; i < simplex_vertices; ++i) {
    no_vertex_t v = s[i];
    int j = i;
    while (j > 0 && v.value < s[j - 1].value) {
      s[j] = s[j - 1];
      --j;
    }
    s[j] = v;
  }
}

static void no_request(no_search_t *s, enum NoPhase phase, real_t a, real_t b)
{
  s->phase = phase;
  for (int j = 0; j < vacuum_coordinates; ++j)
    s->request.x[j] = a * s->bar[j] + b * s->s[2].x[j];
}

static void no_begin_iteration(no_search_t *s)
{
  no_sort(s->s);
  if (s->iteration >= policy_constants.vacuum.max_iterations) {
    s->phase = NO_DONE;
    return;
  }
  real_t dx = 0.0, df = 0.0;
  for (int i = 1; i < simplex_vertices; ++i) {
    for (int j = 0; j < vacuum_coordinates; ++j)
      dx = real_fmax(dx, real_fabs(s->s[i].x[j] - s->s[0].x[j]));
    df = real_fmax(df, real_fabs(s->s[i].value - s->s[0].value));
  }
  if (real_isfinite(s->s[2].value) &&
      dx <= policy_constants.vacuum.coordinate_tolerance &&
      df <= policy_constants.vacuum.objective_tolerance) {
    s->success = real_isfinite(s->s[0].value) &&
		 s->s[0].value < policy_constants.vacuum.success_ceiling;
    s->phase = NO_DONE;
    return;
  }
  for (int j = 0; j < vacuum_coordinates; ++j)
    s->bar[j] = (s->s[0].x[j] + s->s[1].x[j]) / 2.0;
  no_request(s, NO_REFLECT, policy_constants.vacuum.reflect_alpha,
	     policy_constants.vacuum.reflect_beta);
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
  for (int j = 0; j < vacuum_coordinates; ++j)
    s->request.x[j] = s->s[0].x[j] + policy_constants.vacuum.shrink_beta *
					 (s->s[i].x[j] - s->s[0].x[j]);
}

static void no_init(no_search_t *s, const real_t *start)
{
  s->phase = NO_INIT;
  s->index = 0;
  s->iteration = 1;
  s->success = 0;
  for (int i = 0; i < simplex_vertices; ++i) {
    for (int j = 0; j < vacuum_coordinates; ++j)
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
static void no_receive(no_search_t *s, real_t value)
{
  s->request.value = value;
  switch (s->phase) {
  case NO_INIT:
    s->s[s->index] = s->request;
    if (++s->index < simplex_vertices)
      s->request = s->s[s->index];
    else
      no_begin_iteration(s);
    break;
  case NO_REFLECT:
    s->reflection = s->request;
    if (value < s->s[0].value)
      no_request(s, NO_EXPAND, policy_constants.vacuum.expand_alpha,
		 policy_constants.vacuum.expand_beta);
    else if (value < s->s[1].value) {
      s->s[2] = s->request;
      no_next_iteration(s);
    } else {
      s->outside = value < s->s[2].value;
      if (s->outside)
	no_request(s, NO_CONTRACT, policy_constants.vacuum.contract_alpha,
		   policy_constants.vacuum.contract_beta);
      else
	no_request(s, NO_CONTRACT, policy_constants.vacuum.shrink_alpha,
		   policy_constants.vacuum.shrink_beta);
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

int vacuum_minimize(size_t n, const real_t *f, const real_t *w, size_t nstarts,
		    const real_t *starts, real_t *best, size_t *evaluations,
		    size_t *successes, size_t *passes, size_t *node_groups)
{
  if (!f || !w || !starts || !best || !evaluations || !successes || !passes ||
      !node_groups || n < 2 || nstarts < 1 || nstarts > VACUUM_BATCH_LIMIT)
    return -1;
  no_search_t searches[VACUUM_BATCH_LIMIT];
  *evaluations = 0;
  *successes = 0;
  *passes = 0;
  *node_groups = 0;
  best[2] = INFINITY;
  for (size_t k = 0; k < nstarts; ++k)
    no_init(&searches[k], starts + vacuum_coordinates * k);
  for (;;) {
    size_t count = 0, map[VACUUM_BATCH_LIMIT];
    real_t c[VACUUM_BATCH_LIMIT], d[VACUUM_BATCH_LIMIT],
	out[VACUUM_BATCH_LIMIT];
    int pending = 0;
    for (size_t k = 0; k < nstarts; ++k) {
      no_search_t *s = &searches[k];
      if (s->phase == NO_DONE)
	continue;
      pending = 1;
      const real_t *x = s->request.x;
      if (!real_isfinite(x[0]) || !real_isfinite(x[1]) ||
	  real_fabs(x[0]) > policy_constants.vacuum.max_real ||
	  real_fabs(x[1]) > policy_constants.vacuum.max_log_frequency) {
	no_receive(s, policy_constants.vacuum.rejection_penalty);
      } else {
	c[count] = x[0];
	d[count] = real_exp(x[1]);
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
	no_receive(&searches[map[j]],
		   real_isfinite(out[j]) ? out[j] : INFINITY);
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
	best[3] = real_exp(best[1]);
      }
    }
  }
  return *successes ? 0 : 1;
}
