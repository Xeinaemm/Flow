/* Read-only exact-anchor reconstruction. Scientific interpolation
 * uses log-PCHIP and the documented IR/UV conventions. */
#include <constants.h>
#include <math.h>
#include <spectrum.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int positive(double x) { return isfinite(x) && x > 0.; }

static double endpoint(double h0, double h1, double m0, double m1)
{
  double d = ((2. * h0 + h1) * m0 - h0 * m1) / (h0 + h1);
  if (d == 0. || m0 == 0. || signbit(d) != signbit(m0))
    return 0.;
  if ((m1 == 0. || signbit(m0) != signbit(m1)) && fabs(d) > 3. * fabs(m0))
    return 3. * m0;
  return d;
}
int spectrum_abi(void) { return SPECTRUM_ABI; }

int spectrum_pchip(const double *k, const double *power, size_t n,
		   const double *evaluation, size_t count, double *out,
		   double *derivative)
{
  if (!k || !power || !evaluation || !out || n < 2 ||
      n > LQCFLOW_SPECTRUM_MAX_MODES || !count || count > SPECTRUM_GRID_NODES)
    return 1;
  double *buf = calloc(5 * n, sizeof *buf);
  if (!buf)
    return 1;
  double *x = buf, *y = x + n, *h = y + n, *m = h + n, *d = m + n;
  int rc = 1;
  for (size_t i = 0; i < n; ++i) {
    if (!positive(k[i]) || !positive(power[i]) || (i && k[i] <= k[i - 1]))
      goto end;
    x[i] = log(k[i]);
    y[i] = log(power[i]);
  }
  for (size_t i = 0; i + 1 < n; ++i) {
    h[i] = x[i + 1] - x[i];
    if (!positive(h[i]))
      goto end;
    m[i] = (y[i + 1] - y[i]) / h[i];
    if (!isfinite(m[i]))
      goto end;
  }
  if (n == 2)
    d[0] = d[1] = m[0];
  else {
    d[0] = endpoint(h[0], h[1], m[0], m[1]);
    d[n - 1] = endpoint(h[n - 2], h[n - 3], m[n - 2], m[n - 3]);
    for (size_t i = 1; i + 1 < n; ++i) {
      if (m[i - 1] == 0. || m[i] == 0. || signbit(m[i - 1]) != signbit(m[i]))
	continue;
      double w1 = 2. * h[i] + h[i - 1], w2 = h[i] + 2. * h[i - 1];
      d[i] = (w1 + w2) / (w1 / m[i - 1] + w2 / m[i]);
    }
  }
  for (size_t j = 0; j < count; ++j) {
    double q = evaluation[j];
    if (!positive(q) || q < k[0] || q > k[n - 1])
      goto end;
    size_t lo = 0, hi = n - 1;
    while (hi - lo > 1) {
      size_t mid = lo + (hi - lo) / 2;
      if (k[mid] <= q)
	lo = mid;
      else
	hi = mid;
    }
    double t = (log(q) - x[lo]) / h[lo], t2 = t * t, t3 = t2 * t;
    double v = (2. * t3 - 3. * t2 + 1.) * y[lo] +
	       (t3 - 2. * t2 + t) * h[lo] * d[lo] +
	       (-2. * t3 + 3. * t2) * y[lo + 1] + (t3 - t2) * h[lo] * d[lo + 1];
    out[j] = q == k[lo] ? power[lo] : q == k[lo + 1] ? power[lo + 1] : exp(v);
    if (!positive(out[j]))
      goto end;
    if (derivative) {
      derivative[j] = ((6. * t2 - 6. * t) * (y[lo] - y[lo + 1])) / h[lo] +
		      (3. * t2 - 4. * t + 1.) * d[lo] +
		      (3. * t2 - 2. * t) * d[lo + 1];
      if (!isfinite(derivative[j]))
	goto end;
    }
  }
  rc = 0;
end:
  free(buf);
  return rc;
}

static int cmp(const void *a, const void *b)
{
  double x = ((const group_t *)a)->k, y = ((const group_t *)b)->k;
  return x < y ? -1 : x > y ? 1 : 0;
}

static int add(group_t *g, size_t *n, double k, int slot,
	       const spectrum_sample_t *s)
{
  size_t i;

  if (!positive(k) || slot < 0 || slot >= 6)
    return 1;
  for (i = 0; i < *n; ++i)
    if (g[i].k == k)
      break;
  if (i == *n) {
    if (*n >= LQCFLOW_SPECTRUM_MAX_MODES)
      return 1;
    g[i].k = k;
    ++*n;
  }
  if (g[i].samples[slot])
    return 1;
  g[i].samples[slot] = s;
  return 0;
}

static int tol(double b, double m)
{
  for (int i = 0; i < TOLERANCE_COUNT; ++i)
    if (b == policy_constants.ranges.production_tolerances[i].background &&
	m == policy_constants.ranges.production_tolerances[i].mode)
      return i;
  return -1;
}

int spectrum_selection_scope(const spectrum_archive_t *a, int history,
			     double lo, double hi)
{
  if (!a || !a->samples)
    return 1;
  for (size_t i = 0; i < a->count; ++i) {
    const spectrum_sample_t *s = a->samples + i;
    if (!s->selection.child_run)
      continue;
    const registry_entry_t *e = &s->entry;
    const execution_task_t *t = &e->item.task;
    if (s->pending || e->history != history)
      return 1;
    if (t->kind == TASK_LQC) {
      if ((e->factor != lo && e->factor != hi) ||
	  tol(t->payload.mode.background_tolerance,
	      t->payload.mode.mode_tolerance) != 1 ||
	  s->selection.finest.row_count != MODE_ROWS)
	return 1;
    } else if (t->kind == TASK_GR) {
      if (tol(t->payload.gr.background_tolerance,
	      t->payload.gr.mode_tolerance) != 1 ||
	  t->payload.gr.depth != policy_constants.ranges.gr_depths[2] ||
	  s->selection.finest.row_count != LQC_GR_ROW_COUNT)
	return 1;
    } else
      return 1;
  }
  return 0;
}

static double change(double a, double b)
{
  return positive(a) && positive(b) ? fabs(a / b - 1.) : INFINITY;
}

static int construct_anchor(const spectrum_archive_t *a, int history,
			    double factor, double window,
			    spectrum_point_t *points, size_t count,
			    spectrum_summary_t *summary, char *error, size_t es)
{
  int rc = 1, wi = -1, fi = -1;
  const char *msg = "Invalid spectrum construction request";
  group_t *gr = NULL, *lqc = NULL;
  double *mem = NULL;
  spectrum_point_t *temp = NULL;
  spectrum_summary_t s = {0};
  for (int i = 0; i < WINDOW_COUNT; ++i)
    if (window == policy_constants.ranges.vacuum_windows[i])
      wi = i;
  for (int i = 0; i < EXPANSION_COUNT; ++i)
    if (factor == policy_constants.ranges.expansion_factors[i])
      fi = i;
  if (!a || !a->samples || !a->count || !points || !summary ||
      count != SPECTRUM_GRID_NODES || history < 0 || history > 1 || wi < 0 ||
      fi < 0)
    goto end;
  msg = "Spectrum allocation failed";
  gr = calloc(LQCFLOW_SPECTRUM_MAX_MODES, sizeof *gr);
  lqc = calloc(LQCFLOW_SPECTRUM_MAX_MODES, sizeof *lqc);
  temp = calloc(count, sizeof *temp);
  mem = calloc(6 * LQCFLOW_SPECTRUM_MAX_MODES + 4 * count, sizeof *mem);
  if (!gr || !lqc || !temp || !mem)
    goto end;
  size_t ng = 0, nl = 0;
  msg = "Duplicate, invalid or pending spectrum input";
  for (size_t i = 0; i < a->count; ++i) {
    const spectrum_sample_t *v = &a->samples[i];
    const registry_entry_t *e = &v->entry;
    const execution_task_t *t = &e->item.task;
    if (e->history != history)
      continue;
    if (t->kind == TASK_GR) {
      const gr_task_t *g = &t->payload.gr;
      int ti = tol(g->background_tolerance, g->mode_tolerance),
	  di = g->depth == policy_constants.ranges.gr_depths[0]	  ? 0
	       : g->depth == policy_constants.ranges.gr_depths[1] ? 1
	       : g->depth == policy_constants.ranges.gr_depths[2] ? 2
								  : -1;
      if (ti < 0 || di < 0 || v->pending ||
	  v->result.row_count != LQC_GR_ROW_COUNT ||
	  add(gr, &ng, e->k_mpc, 3 * ti + di, v))
	goto end;
    } else if (t->kind == TASK_LQC && e->factor == factor) {
      const perturbation_task_t *m = &t->payload.mode;
      int ti = tol(m->background_tolerance, m->mode_tolerance);
      if (ti < 0 || m->sector < 0 || m->sector > 1 || v->pending ||
	  v->result.row_count != MODE_ROWS ||
	  add(lqc, &nl, e->k_mpc, 2 * ti + m->sector, v))
	goto end;
    }
  }
  msg = "Incomplete spectrum coverage: require 53 LQC modes, 197 "
	"extended GR modes and all convergence groups in one run";
  if (nl != BASE_MODE_COUNT || ng != GR_MODE_COUNT)
    goto end;
  qsort(gr, ng, sizeof *gr, cmp);
  qsort(lqc, nl, sizeof *lqc, cmp);
  if (gr[0].k != policy_constants.spectrum.min_k_mpc ||
      gr[ng - 1].k != policy_constants.spectrum.max_k_mpc)
    goto end;
  double *gk = mem, *gs = gk + LQCFLOW_SPECTRUM_MAX_MODES,
	 *gt = gs + LQCFLOW_SPECTRUM_MAX_MODES,
	 *lk = gt + LQCFLOW_SPECTRUM_MAX_MODES,
	 *ls = lk + LQCFLOW_SPECTRUM_MAX_MODES,
	 *lt = ls + LQCFLOW_SPECTRUM_MAX_MODES;
  double *grid = lt + LQCFLOW_SPECTRUM_MAX_MODES, *a0 = grid + count,
	 *a1 = a0 + count, *bounded = a1 + count;
  size_t pivot = SIZE_MAX;
  msg = "Incomplete or unconverged GR controls";
  for (size_t i = 0; i < ng; ++i) {
    for (int j = 0; j < 6; ++j)
      if (!gr[i].samples[j])
	goto end;
    const spectrum_sample_t *chosen = gr[i].samples[5];
    const gr_result_t *g = chosen->selection.child_run
			       ? chosen->selection.finest.payload.gr.rows
			       : chosen->result.payload.gr.rows;
    gk[i] = gr[i].k;
    gs[i] = g[2].scalar_power;
    gt[i] = g[2].tensor_power;
    if (!positive(gs[i]) || !positive(gt[i]))
      goto end;
    if (gk[i] == accepted_constants.physical_pivot_mpc)
      pivot = i;
    for (int ti = 0; ti < TOLERANCE_COUNT; ++ti) {
      const gr_result_t *d = gr[i].samples[3 * ti + 1]->result.payload.gr.rows,
			*r = gr[i].samples[3 * ti + 2]->result.payload.gr.rows;
      s.depth_change = fmax(s.depth_change,
			    fmax(change(d[2].scalar_power, r[2].scalar_power),
				 change(d[2].tensor_power, r[2].tensor_power)));
    }
    for (int di = 0; di < 3; ++di) {
      const gr_result_t *d = gr[i].samples[di]->result.payload.gr.rows,
			*r = gr[i].samples[di + 3]->result.payload.gr.rows;
      s.tolerance_change =
	  fmax(s.tolerance_change,
	       fmax(change(d[2].scalar_power, r[2].scalar_power),
		    change(d[2].tensor_power, r[2].tensor_power)));
    }
  }
  if (pivot == SIZE_MAX ||
      s.depth_change > policy_constants.spectrum.nominal_change ||
      s.tolerance_change > policy_constants.spectrum.nominal_change)
    goto end;
  msg = "Incomplete or unconverged LQC anchor";
  for (size_t i = 0; i < nl; ++i) {
    for (int j = 0; j < 4; ++j)
      if (!lqc[i].samples[j])
	goto end;
    lk[i] = lqc[i].k;
    size_t j = 0;
    while (j < ng && gk[j] != lk[i])
      ++j;
    if (j == ng)
      goto end;
    for (int sector = 0; sector < 2; ++sector) {
      const perturbation_result_t
	  *r = lqc[i].samples[2 + sector]->result.payload.mode.rows,
	  *lo = lqc[i].samples[sector]->result.payload.mode.rows;
      for (int w = 0; w < WINDOW_COUNT; ++w) {
	s.quadrature_change =
	    fmax(s.quadrature_change,
		 fmax(change(r[2 * w].power, r[2 * w + 1].power),
		      change(lo[2 * w].power, lo[2 * w + 1].power)));
	for (int l = 0; l < 2; ++l)
	  s.tolerance_change =
	      fmax(s.tolerance_change,
		   change(lo[2 * w + l].power, r[2 * w + l].power));
      }
      const spectrum_sample_t *chosen = lqc[i].samples[2 + sector];
      (sector == SECTOR_SCALAR ? ls : lt)[i] =
	  (chosen->selection.child_run
	       ? chosen->selection.finest.payload.mode.rows
	       : r)[2 * wi + 1]
	      .power;
    }
  }
  if (s.quadrature_change > policy_constants.spectrum.nominal_change ||
      s.tolerance_change > policy_constants.spectrum.nominal_change)
    goto end;
  s.lower_factor = s.upper_factor = factor;
  s.raw_scalar_pivot = gs[pivot];
  s.raw_tensor_pivot = gt[pivot];
  s.normalization = policy_constants.spectrum.scalar_amplitude / gs[pivot];
  s.gr_modes = ng;
  s.modes = nl;
  double val, deriv;
  msg = "Invalid primordial interpolation";
  if (!positive(s.normalization) ||
      spectrum_pchip(gk, gs, ng, &gk[pivot], 1, &val, &deriv))
    goto end;
  s.tilt = 1. + deriv;
  for (size_t i = 0; i < count; ++i) {
    grid[i] = i == 0 ? policy_constants.spectrum.min_k_mpc
	      : i == count - 1
		  ? policy_constants.spectrum.max_k_mpc
		  : exp(log(policy_constants.spectrum.min_k_mpc) +
			(log(policy_constants.spectrum.max_k_mpc) -
			 log(policy_constants.spectrum.min_k_mpc)) *
			    (double)i / (double)(count - 1));
    bounded[i] = fmin(fmax(grid[i], lk[0]), lk[nl - 1]);
    temp[i].k = grid[i];
  }
  for (int sec = 0; sec < 2; ++sec) {
    if (spectrum_pchip(gk, sec ? gs : gt, ng, grid, count, a0, NULL) ||
	spectrum_pchip(lk, sec ? ls : lt, nl, bounded, count, a1, NULL))
      goto end;
    for (size_t i = 0; i < count; ++i) {
      double base = s.normalization * a0[i];
      double ratio = fmin(grid[i] / lk[0], 1.);
      double p = grid[i] > lk[nl - 1]
		     ? base
		     : s.normalization * a1[i] * ratio * ratio * ratio;
      if (!positive(base) || !positive(p))
	goto end;
      if (sec) {
	temp[i].scalar = p;
	temp[i].gr_scalar = base;
      } else {
	temp[i].tensor = p;
	temp[i].gr_tensor = base;
      }
    }
  }
  memcpy(points, temp, count * sizeof *points);
  *summary = s;
  rc = 0;
end:
  if (rc && error && es)
    snprintf(error, es, "%s", msg);
  free(gr);
  free(lqc);
  free(mem);
  free(temp);
  return rc;
}

/* Evaluate log F(k * factor/anchor) on the dense log grid. Match the
 * historical linear log-correction shift, IR slope, and UV F=1. */
static double correction(const spectrum_point_t *p, int scalar, size_t i)
{
  return log((scalar ? p[i].scalar : p[i].tensor) /
	     (scalar ? p[i].gr_scalar : p[i].gr_tensor));
}

static double shifted(const spectrum_point_t *p, size_t n, int scalar, double x)
{
  if (x > log(p[n - 1].k))
    return 0.;
  size_t lo = 0, hi = n - 1;
  if (x <= log(p[0].k))
    hi = 1;
  else
    while (hi - lo > 1) {
      size_t mid = lo + (hi - lo) / 2;
      if (log(p[mid].k) <= x)
	lo = mid;
      else
	hi = mid;
    }
  double c0 = correction(p, scalar, lo), c1 = correction(p, scalar, hi);
  return c0 + (x - log(p[lo].k)) / (log(p[hi].k) - log(p[lo].k)) * (c1 - c0);
}

int spectrum_construct(const spectrum_archive_t *a, int history, double factor,
		       double window, spectrum_point_t *points, size_t count,
		       spectrum_summary_t *summary, char *error, size_t es)
{
  if (!points || !summary || count != SPECTRUM_GRID_NODES ||
      !isfinite(factor) ||
      factor < policy_constants.ranges.expansion_factors[0] ||
      factor > policy_constants.ranges.expansion_factors[EXPANSION_COUNT - 1]) {
    if (error && es)
      snprintf(error, es,
	       "Factor outside declared domain or invalid "
	       "output buffer");
    return 1;
  }
  size_t hi = 0;
  while (hi < EXPANSION_COUNT &&
	 policy_constants.ranges.expansion_factors[hi] < factor)
    ++hi;
  if (hi == EXPANSION_COUNT)
    return 1;
  double upper = policy_constants.ranges.expansion_factors[hi];
  double selected_lower =
      upper == factor ? upper
		      : policy_constants.ranges.expansion_factors[hi - 1];
  if (spectrum_selection_scope(a, history, selected_lower, upper)) {
    if (error && es)
      snprintf(error, es,
	       "Refinement selection outside requested "
	       "history/anchors or not a tight nominal "
	       "output slot");
    return 1;
  }
  if (upper == factor)
    return construct_anchor(a, history, factor, window, points, count, summary,
			    error, es);
  double lower = policy_constants.ranges.expansion_factors[hi - 1];
  spectrum_point_t *lo = calloc(count, sizeof *lo),
		   *up = calloc(count, sizeof *up),
		   *temp = calloc(count, sizeof *temp);
  spectrum_summary_t s0, s1;
  int rc = 1;
  if (!lo || !up || !temp) {
    if (error && es)
      snprintf(error, es, "Spectrum allocation failed");
    goto end;
  }
  if (construct_anchor(a, history, lower, window, lo, count, &s0, error, es) ||
      construct_anchor(a, history, upper, window, up, count, &s1, error, es))
    goto end;
  double w = log(factor / lower) / log(upper / lower),
	 shift0 = log(factor / lower), shift1 = log(factor / upper);
  for (size_t i = 0; i < count; ++i) {
    double x = log(lo[i].k);
    double ps =
	lo[i].gr_scalar * exp((1. - w) * shifted(lo, count, 1, x + shift0) +
			      w * shifted(up, count, 1, x + shift1));
    double pt =
	lo[i].gr_tensor * exp((1. - w) * shifted(lo, count, 0, x + shift0) +
			      w * shifted(up, count, 0, x + shift1));
    if (!positive(ps) || !positive(pt)) {
      if (error && es)
	snprintf(error, es, "Invalid shifted primordial spectrum");
      goto end;
    }
    /* Keep both anchor arrays immutable during the shifts. */
    temp[i] =
	(spectrum_point_t){lo[i].k, ps, pt, lo[i].gr_scalar, lo[i].gr_tensor};
  }
  s0.lower_factor = lower;
  s0.upper_factor = upper;
  s0.quadrature_change = fmax(s0.quadrature_change, s1.quadrature_change);
  s0.tolerance_change = fmax(s0.tolerance_change, s1.tolerance_change);
  s0.depth_change = fmax(s0.depth_change, s1.depth_change);
  memcpy(points, temp, count * sizeof *points);
  *summary = s0;
  rc = 0;
end:
  free(lo);
  free(up);
  free(temp);
  return rc;
}

/* Small synthetic reconstruction fixture; no SQL, workers, or physical data. */
int spectrum_selection_check(void)
{
  spectrum_archive_t a = {0};
  const size_t depth_count = sizeof policy_constants.ranges.gr_depths /
			     sizeof policy_constants.ranges.gr_depths[0];
  const size_t gr_samples = GR_MODE_COUNT * TOLERANCE_COUNT * depth_count;
  const double scalar_scale = policy_constants.self_check.spectrum_test_scale_s;
  const double gr_scale = policy_constants.self_check.spectrum_test_scale_gr;
  const double tolerance = policy_constants.self_check.spectrum_test_tol;
  a.count = gr_samples + BASE_MODE_COUNT * TOLERANCE_COUNT * 2;
  a.completed = a.count;
  a.samples = calloc(a.count, sizeof *a.samples);
  spectrum_point_t *base = calloc(SPECTRUM_GRID_NODES, sizeof *base),
		   *refined = calloc(SPECTRUM_GRID_NODES, sizeof *refined);
  spectrum_summary_t s0, s1;
  char error[DIAGNOSTICS_ERROR_BUFFER];
  int bad = 1;
  if (!a.samples || !base || !refined)
    goto end;
  double grid[GR_MODE_COUNT];
  const double min_k = policy_constants.spectrum.min_k_mpc;
  const double max_k = policy_constants.spectrum.max_k_mpc;
  const size_t last = GR_MODE_COUNT - 1;
  for (size_t i = 0; i <= last; ++i)
    grid[i] =
	i == 0 ? min_k
	: i == last
	    ? max_k
	    : exp(log(min_k) + (log(max_k) - log(min_k)) * (double)i / last);
  size_t pivot = 0;
  while (pivot + 1 < GR_MODE_COUNT &&
	 grid[pivot + 1] < accepted_constants.physical_pivot_mpc)
    ++pivot;
  grid[pivot] = accepted_constants.physical_pivot_mpc;
  size_t n = 0;
  for (size_t i = 0; i < GR_MODE_COUNT; ++i)
    for (int ti = 0; ti < TOLERANCE_COUNT; ++ti)
      for (size_t di = 0; di < depth_count; ++di) {
	spectrum_sample_t *s = a.samples + n++;
	s->entry.item.task.kind = TASK_GR;
	s->entry.k_mpc = grid[i];
	s->entry.item.task.payload.gr = (gr_task_t){
	    54., grid[i] / accepted_constants.physical_pivot_mpc,
	    policy_constants.ranges.gr_depths[di],
	    policy_constants.ranges.production_tolerances[ti].background,
	    policy_constants.ranges.production_tolerances[ti].mode};
	s->result.row_count = LQC_GR_ROW_COUNT;
	for (int f = 0; f < LQC_GR_ROW_COUNT; ++f)
	  s->result.payload.gr.rows[f] = (gr_result_t){
	      policy_constants.self_check.spectrum_test_gr_base + 2. * f,
	      policy_constants.self_check.spectrum_test_gr_scalar,
	      policy_constants.self_check.spectrum_test_gr_tensor};
      }
  for (size_t i = 44; i < 44 + BASE_MODE_COUNT; ++i)
    for (int ti = 0; ti < TOLERANCE_COUNT; ++ti)
      for (int sec = 0; sec < 2; ++sec) {
	spectrum_sample_t *s = a.samples + n++;
	s->entry.item.task.kind = TASK_LQC;
	s->entry.k_mpc = grid[i];
	s->entry.factor = 1.;
	s->entry.item.task.payload.mode = (perturbation_task_t){
	    16.,
	    policy_constants.ranges.production_tolerances[ti].background,
	    policy_constants.ranges.production_tolerances[ti].mode,
	    grid[i],
	    sec,
	    PROFILE_PRODUCTION};
	s->result.row_count = MODE_ROWS;
	for (int j = 0; j < MODE_ROWS; ++j)
	  s->result.payload.mode.rows[j].power =
	      sec ? policy_constants.self_check.spectrum_test_mode_s
		  : policy_constants.self_check.spectrum_test_mode_t;
      }
  if (n != a.count ||
      spectrum_construct(&a, 0, 1., 1., base, SPECTRUM_GRID_NODES, &s0, error,
			 sizeof error))
    goto end;
  spectrum_sample_t *m = a.samples + gr_samples + 3,
		    *g = a.samples +
			 (pivot + 1) * TOLERANCE_COUNT * depth_count - 1;
  m->selection.child_run = 1;
  m->selection.finest = m->result;
  for (int i = 0; i < MODE_ROWS; ++i)
    m->selection.finest.payload.mode.rows[i].power *= scalar_scale;
  if (spectrum_construct(&a, 0, 1., 1., refined, SPECTRUM_GRID_NODES, &s1,
			 error, sizeof error) ||
      fabs(refined[0].scalar / base[0].scalar - scalar_scale) > tolerance ||
      refined[0].tensor != base[0].tensor ||
      s0.normalization != s1.normalization)
    goto end;
  g->selection.child_run = 2;
  g->selection.finest = g->result;
  for (int i = 0; i < LQC_GR_ROW_COUNT; ++i)
    g->selection.finest.payload.gr.rows[i].scalar_power *= gr_scale;
  if (spectrum_construct(&a, 0, 1., 1., refined, SPECTRUM_GRID_NODES, &s1,
			 error, sizeof error) ||
      fabs(s0.normalization / s1.normalization - gr_scale) > tolerance ||
      fabs(refined[0].scalar / base[0].scalar - scalar_scale / gr_scale) >
	  tolerance)
    goto end;
  /* Wrong history, factor or nominal output slot must fail closed. */
  if (!spectrum_selection_scope(&a, 1, 1., 1.) ||
      !spectrum_selection_scope(&a, 0, 2., 2.))
    goto end;
  spectrum_sample_t *lo = a.samples + gr_samples + 1;
  lo->selection = m->selection;
  if (!spectrum_selection_scope(&a, 0, 1., 1.))
    goto end;
  memset(&lo->selection, 0, sizeof lo->selection);
  m->pending = 1;
  if (!spectrum_selection_scope(&a, 0, 1., 1.))
    goto end;
  m->pending = 0;
  /* Selection cannot hide a failed nominal screen. */
  lo->result.payload.mode.rows[0].power *= 2.;
  if (!spectrum_construct(&a, 0, 1., 1., refined, SPECTRUM_GRID_NODES, &s1,
			  error, sizeof error))
    goto end;
  bad = 0;
end:
  free(a.samples);
  free(base);
  free(refined);
  return bad;
}
