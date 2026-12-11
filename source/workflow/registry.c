/* Registry planning: no worker, no scientific calculation, no SQL write. */
#include <constants.h>
#include <equations.h>
#include <provenance.h>
#include <workflow/registry.h>
#ifdef _WIN32
#include <winsqlite/winsqlite3.h>
#else
#include <sqlite3.h>
#endif
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
struct registry_design_t {
  registry_entry_t *entries;
  size_t n, cap;
  int profile;
};
typedef struct {
  double *v;
  size_t n, cap;
} Axis;
/* Return the allocation rather than aliasing a typed pointer through
 * void **. Callers publish the new pointer immediately on success.
 * Capacity and the original allocation remain valid on failure. */
static void *grow(void *p, size_t *cap, size_t n, size_t width)
{
  size_t capacity;
  void *next;

  if (!width || n >= registry_max_entries || n > *cap ||
      *cap > registry_max_entries)
    return NULL;
  if (n < *cap)
    return p;

  capacity = *cap;
  if (!capacity)
    capacity = registry_initial_capacity;
  else if (capacity > registry_max_entries / 2)
    capacity = registry_max_entries;
  else
    capacity *= 2;
  if (capacity <= n || capacity > SIZE_MAX / width)
    return NULL;

  next = realloc(p, capacity * width);
  if (!next)
    return NULL;
  *cap = capacity;
  return next;
}

static int positive(double x) { return isfinite(x) && x > 0.; }
static int real(sqlite3_stmt *s, int i, double *v)
{
  int t = sqlite3_column_type(s, i);
  *v = sqlite3_column_double(s, i);
  return (t != SQLITE_FLOAT && t != SQLITE_INTEGER) || !isfinite(*v);
}
static int pos(sqlite3_stmt *s, int i, double *v)
{
  return real(s, i, v) || !positive(*v);
}
static int id(sqlite3_stmt *s, int i, int64_t *v)
{
  *v = sqlite3_column_int64(s, i);
  return sqlite3_column_type(s, i) != SQLITE_INTEGER || *v <= 0;
}
static int eq(sqlite3_stmt *s, int i, const char *v)
{
  if (sqlite3_column_type(s, i) != SQLITE_TEXT)
    return 0;
  const unsigned char *p = sqlite3_column_text(s, i);
  return p && sqlite3_column_bytes(s, i) == (int)strlen(v) &&
	 !memcmp(p, v, strlen(v));
}
static int history(sqlite3_stmt *s, int i)
{
  return eq(s, i, "instant") ? 0 : eq(s, i, "matter") ? 1 : -1;
}
static int prepare(sqlite3 *db, const char *q, sqlite3_stmt **s)
{
  return sqlite3_prepare_v2(db, q, -1, s, NULL) != SQLITE_OK;
}
static int append(registry_design_t *d, const registry_entry_t *e)
{
  unsigned char frame[WORKFLOW_IPC_FRAME_BYTES];
  if (provenance_task(&e->item.task, sizeof e->item.task, frame,
		      sizeof frame) ||
      !positive(e->item.priority))
    return 1;
  registry_entry_t *entries = grow(d->entries, &d->cap, d->n, sizeof *e);
  if (!entries)
    return 1;
  d->entries = entries;
  d->entries[d->n++] = *e;
  return 0;
}
static int add(registry_design_t *d, registry_entry_t e)
{
  e.item.priority =
      schedule_weight(&e.item.task, sizeof e.item.task, e.conformal_duration);
  return append(d, &e);
}
static int contains(const double *v, size_t n, double x)
{
  for (size_t i = 0; i < n; ++i)
    if (v[i] == x)
      return 1;
  return 0;
}
static int axis(sqlite3 *db, const char *query, Axis *a)
{
  sqlite3_stmt *s = NULL;
  if (prepare(db, query, &s))
    return 1;
  int rc, err = 0;
  double x;
  while ((rc = sqlite3_step(s)) == SQLITE_ROW) {
    if (pos(s, 0, &x)) {
      err = 1;
      break;
    }
    double *v = grow(a->v, &a->cap, a->n, sizeof x);
    if (!v) {
      err = 1;
      break;
    }
    a->v = v;
    a->v[a->n++] = x;
  }
  sqlite3_finalize(s);
  return err || rc != SQLITE_DONE || !a->n;
}
static int count(sqlite3 *db, const char *q, size_t n)
{
  sqlite3_stmt *s = NULL;
  if (prepare(db, q, &s))
    return 1;
  int err = sqlite3_step(s) != SQLITE_ROW ||
	    sqlite3_column_int64(s, 0) != (int64_t)n ||
	    sqlite3_step(s) != SQLITE_DONE;
  sqlite3_finalize(s);
  return err;
}
static int background_rows(sqlite3 *db, registry_design_t *d)
{
  sqlite3_stmt *s = NULL;
  int rc, err = 0;
  size_t start = d->n;
  if (prepare(db,
	      "SELECT "
	      "background_id,history,factor,background_tolerance,setting_"
	      "id FROM v_background ORDER BY background_id",
	      &s))
    return 1;
  while ((rc = sqlite3_step(s)) == SQLITE_ROW) {
    registry_entry_t e = {0};
    int64_t i;
    background_task_t *t = &e.item.task.payload.background;
    t->history = history(s, 1);
    e.history = t->history;
    if (id(s, 0, &i) || t->history < 0 || pos(s, 2, &t->factor) ||
	pos(s, 3, &t->tolerance) || id(s, 4, &e.setting_id)) {
      err = 1;
      break;
    }
    e.factor = t->factor;
    e.conformal_duration = policy_constants.scheduling.reference_duration;
    e.item.task.task_id = (uint64_t)i;
    e.item.task.kind = TASK_BACKGROUND;
    e.item.task.grid_scale = 1;
    if (add(d, e)) {
      err = 1;
      break;
    }
  }
  sqlite3_finalize(s);
  return err || rc != SQLITE_DONE || d->n == start ||
	 count(db, "SELECT COUNT(*) FROM background_configurations",
	       d->n - start);
}
/* Production depends on the existing calibrated registry. Validate every
 * registered calibration in the same read snapshot, including its physical
 * values and the actual pivot normalization (not merely the stored residual).
 */
static int calibrated_dependencies(sqlite3 *db)
{
  sqlite3_stmt *s = NULL;
  size_t n = 0;
  int rc, err = 1;
  if (prepare(db,
	      "SELECT "
	      "background_id,history,factor,background_tolerance,bounce_"
	      "field,bounce_velocity,onset_efolds,end_efolds,remaining_"
	      "pivot_efolds,simulation_pivot,pivot_hubble,reheating_"
	      "temperature_gev,reheating_efolds,end_density,onset_"
	      "conformal_time,constraint_error,pivot_log_residual FROM "
	      "v_background ORDER BY background_id",
	      &s))
    return 1;
  while ((rc = sqlite3_step(s)) == SQLITE_ROW) {
    execution_task_t t = {0};
    execution_result_t result = {0};
    int64_t key;
    double v[13];
    unsigned char frame[WORKFLOW_IPC_FRAME_BYTES];
    t.kind = TASK_BACKGROUND;
    t.grid_scale = 1;
    t.payload.background.history = history(s, 1);
    if (id(s, 0, &key) || t.payload.background.history < 0 ||
	pos(s, 2, &t.payload.background.factor) ||
	pos(s, 3, &t.payload.background.tolerance))
      goto end;
    for (int i = 0; i < 13; ++i)
      if (real(s, 4 + i, &v[i]))
	goto end;
    t.task_id = (uint64_t)key;
    result.task_id = t.task_id;
    result.kind = t.kind;
    result.row_count = 1;
    result.payload.background =
	(background_result_t){v[0], v[1], v[2], v[3],  v[4],  v[5], v[6],
			      v[7], v[8], v[9], v[10], v[11], v[12]};
    double target = t.payload.background.factor *
		    lqc_study_values.reference_pivot_simulation;
    if (!positive(target) || !positive(v[5]) ||
	fabs(log(v[5] / target)) >
	    policy_constants.quality.pivot_log_residual ||
	v[11] > policy_constants.quality.production_constraint ||
	provenance_result(&t, sizeof t, &result, sizeof result, frame,
			  sizeof frame))
      goto end;
    ++n;
  }
  if (rc == SQLITE_DONE && n &&
      !count(db, "SELECT COUNT(*) FROM background_configurations", n))
    err = 0;
end:
  sqlite3_finalize(s);
  return err;
}
static const calibration_input_t *calibration(const calibration_input_t *c,
					      size_t n, int64_t key,
					      int history_value, double factor,
					      double tolerance, int64_t setting)
{
  for (size_t i = 0; i < n; ++i)
    if (c[i].task_id == (uint64_t)key) {
      if (c[i].task.history != history_value || c[i].task.factor != factor ||
	  c[i].task.tolerance != tolerance || c[i].setting_id != setting)
	return NULL;
      return c + i;
    }
  return NULL;
}
static int verify_calibrations(sqlite3 *db, const calibration_input_t *c,
			       size_t n)
{
  registry_design_t backgrounds = {0};
  int bad = 1;
  if (!c || !n || background_rows(db, &backgrounds) || backgrounds.n != n)
    goto end;
  for (size_t i = 0; i < backgrounds.n; ++i) {
    const registry_entry_t *e = backgrounds.entries + i;
    const execution_task_t *t = &e->item.task;
    const calibration_input_t *a =
	calibration(c, n, (int64_t)t->task_id, e->history, e->factor,
		    t->payload.background.tolerance, e->setting_id);
    if (!a)
      goto end;
    execution_result_t result = {0};
    unsigned char frame[WORKFLOW_IPC_FRAME_BYTES];
    result.kind = t->kind;
    result.task_id = t->task_id;
    result.row_count = 1;
    result.payload.background = a->result;
    double pivot = a->task.factor * lqc_study_values.reference_pivot_simulation;
    if (!positive(pivot) || !positive(a->result.simulation_pivot) ||
	fabs(log(a->result.simulation_pivot / pivot)) >
	    policy_constants.quality.pivot_log_residual ||
	a->result.constraint_error >
	    policy_constants.quality.production_constraint ||
	provenance_result(t, sizeof *t, &result, sizeof result, frame,
			  sizeof frame))
      goto end;
  }
  bad = 0;
end:
  free(backgrounds.entries);
  return bad;
}
static int mode_rows(sqlite3 *db, registry_design_t *d,
		     const registry_options_t *o, int all,
		     const calibration_input_t *c, size_t nc)
{
  Axis factors = {0}, tols = {0};
  registry_design_t raw = {0};
  sqlite3_stmt *s = NULL;
  int err = 1, rc;
  uint32_t histories = 0;
  if (axis(db, "SELECT factor FROM scale_factors ORDER BY factor", &factors) ||
      axis(db,
	   "SELECT DISTINCT background_tolerance FROM numerical_settings "
	   "ORDER BY background_tolerance DESC",
	   &tols) ||
      prepare(db, "SELECT history FROM histories", &s))
    goto end;
  while ((rc = sqlite3_step(s)) == SQLITE_ROW) {
    int h = history(s, 0);
    if (h < 0)
      goto end;
    histories |= 1u << h;
  }
  if (rc != SQLITE_DONE || !histories || (o->histories & ~histories))
    goto end;
  sqlite3_finalize(s);
  s = NULL;
  if (o->histories)
    histories = o->histories;
  double nearest = factors.v[0];
  for (size_t i = 1; i < factors.n; ++i)
    if (fabs(factors.v[i] - policy_constants.ranges.expansion_factors[4]) <
	fabs(nearest - policy_constants.ranges.expansion_factors[4]))
      nearest = factors.v[i];
  double defaults[] = {factors.v[0], nearest, factors.v[factors.n - 1]};
  const double *selected = o->factor_count ? o->factors : defaults;
  size_t nf = o->factor_count ? o->factor_count : 3;
  for (size_t i = 0; i < nf; ++i)
    if (!contains(factors.v, factors.n, selected[i]))
      goto end;
  const double *default_modes = policy_constants.ranges.representative_modes;
  const double *modes = o->mode_count ? o->modes : default_modes;
  size_t nm = o->mode_count ? o->mode_count : 3;
  const char *query =
      c ? "SELECT "
	  "p.task_id,p.sector,m.wavenumber_mpc,NULL,n.background_"
	  "tolerance,n.mode_tolerance,NULL,NULL,b.history,b.factor,b."
	  "setting_id,b.background_id FROM perturbation_tasks p JOIN "
	  "background_configurations b USING(background_id) JOIN "
	  "numerical_settings n USING(setting_id) JOIN physical_modes m "
	  "USING(mode_id) ORDER BY m.wavenumber_mpc,p.sector,p.task_id"
	: "SELECT "
	  "p.task_id,p.sector,m.wavenumber_mpc,b.bounce_field,b."
	  "background_tolerance,b.mode_tolerance,b.simulation_pivot,b."
	  "onset_conformal_time,b.history,b.factor,b.setting_id,b."
	  "background_id FROM perturbation_tasks p JOIN v_background b "
	  "USING(background_id) JOIN physical_modes m USING(mode_id) "
	  "WHERE b.bounce_field IS NOT NULL ORDER BY "
	  "m.wavenumber_mpc,p.sector,p.task_id";
  if (prepare(db, query, &s))
    goto end;
  while ((rc = sqlite3_step(s)) == SQLITE_ROW) {
    registry_entry_t e = {0};
    perturbation_task_t *t = &e.item.task.payload.mode;
    int64_t i;
    double pivot;
    t->sector = eq(s, 1, "scalar")   ? SECTOR_SCALAR
		: eq(s, 1, "tensor") ? SECTOR_TENSOR
				     : -1;
    e.history = history(s, 8);
    if (id(s, 0, &i) || t->sector < 0 || e.history < 0 || pos(s, 2, &e.k_mpc) ||
	pos(s, 4, &t->background_tolerance) || pos(s, 5, &t->mode_tolerance) ||
	pos(s, 9, &e.factor) || id(s, 10, &e.setting_id))
      goto end;
    if (c) {
      int64_t bg;
      if (id(s, 11, &bg))
	goto end;
      const calibration_input_t *a =
	  calibration(c, nc, bg, e.history, e.factor, t->background_tolerance,
		      e.setting_id);
      if (!a)
	goto end;
      t->field = a->result.bounce_field;
      pivot = a->result.simulation_pivot;
      e.conformal_duration = a->result.onset_conformal;
    } else if (real(s, 3, &t->field) || pos(s, 6, &pivot) ||
	       pos(s, 7, &e.conformal_duration))
      goto end;
    t->wavenumber = equation_simulation_wavenumber(e.k_mpc, pivot);
    t->profile = d->profile;
    e.item.task.task_id = (uint64_t)i;
    e.item.task.kind = TASK_LQC;
    e.item.task.grid_scale = 1;
    if (add(&raw, e))
      goto end;
  }
  if (rc != SQLITE_DONE)
    goto end;
  if (all) {
    if (count(db, "SELECT COUNT(*) FROM perturbation_tasks", raw.n))
      goto end;
    for (size_t j = 0; j < raw.n; ++j)
      if (append(d, &raw.entries[j]))
	goto end;
    err = 0;
    goto end;
  }
  /* Preserve historical traversal: sorted history/factor, descending
  tolerance, requested mode order, scalar then tensor; duplicate IDs retain
  first position. */
  for (int h = 0; h < 2; ++h)
    if (histories & (1u << h))
      for (size_t f = 0; f < factors.n; ++f)
	if (contains(selected, nf, factors.v[f]))
	  for (size_t b = 0; b < tols.n; ++b)
	    for (size_t m = 0; m < nm; ++m)
	      for (int sec = 1; sec >= 0; --sec) {
		size_t best = SIZE_MAX;
		double distance = INFINITY;
		for (size_t j = 0; j < raw.n; ++j) {
		  const registry_entry_t *e = &raw.entries[j];
		  const perturbation_task_t *t = &e->item.task.payload.mode;
		  if (e->history != h || e->factor != factors.v[f] ||
		      t->background_tolerance != tols.v[b] || t->sector != sec)
		    continue;
		  double delta = fabs(log(e->k_mpc / modes[m]));
		  if (!isfinite(delta))
		    goto end;
		  if (delta < distance) {
		    distance = delta;
		    best = j;
		  }
		}
		if (best == SIZE_MAX)
		  goto end;
		registry_entry_t e = raw.entries[best];
		size_t j = 0;
		for (; j < d->n; ++j)
		  if (d->entries[j].item.task.kind == TASK_LQC &&
		      d->entries[j].item.task.task_id == e.item.task.task_id)
		    break;
		if (j == d->n && append(d, &e))
		  goto end;
	      }
  err = 0;
end:
  sqlite3_finalize(s);
  free(factors.v);
  free(tols.v);
  free(raw.entries);
  return err;
}
static int gr_rows(sqlite3 *db, registry_design_t *d, int all,
		   const calibration_input_t *c, size_t nc)
{
  Axis modes = {0};
  sqlite3_stmt *s = NULL;
  size_t n = 0;
  int err = 1, rc;
  if (axis(db,
	   "SELECT DISTINCT m.wavenumber_mpc FROM gr_tasks t JOIN "
	   "physical_modes m USING(mode_id) ORDER BY m.wavenumber_mpc",
	   &modes))
    goto end;
  const double *targets = policy_constants.ranges.representative_modes;
  double chosen[5] = {modes.v[0], modes.v[modes.n - 1], 0, 0, 0};
  for (size_t k = 0; k < 3; ++k) {
    double distance = INFINITY;
    for (size_t j = 0; j < modes.n; ++j) {
      double delta = fabs(log(modes.v[j] / targets[k]));
      if (!isfinite(delta))
	goto end;
      if (delta < distance) {
	distance = delta;
	chosen[k + 2] = modes.v[j];
      }
    }
  }
  const char *query =
      c ? "SELECT "
	  "t.gr_task_id,g.history,g.setting_id,m.wavenumber_mpc,NULL,t."
	  "initial_depth,n.background_tolerance,n.mode_tolerance,b."
	  "background_id,b.factor FROM gr_tasks t JOIN gr_configurations "
	  "g USING(gr_configuration_id) JOIN background_configurations b "
	  "USING(history,setting_id) JOIN numerical_settings n "
	  "USING(setting_id) JOIN physical_modes m USING(mode_id) WHERE "
	  "b.factor=(SELECT MIN(factor) FROM scale_factors) ORDER BY "
	  "t.gr_task_id"
	: "SELECT "
	  "t.gr_task_id,c.history,c.setting_id,m.wavenumber_mpc,c."
	  "remaining_pivot_efolds,t.initial_depth,c.background_tolerance,"
	  "c.mode_tolerance FROM gr_tasks t JOIN v_gr_configuration c "
	  "USING(gr_configuration_id) JOIN physical_modes m "
	  "USING(mode_id) ORDER BY t.gr_task_id";
  if (prepare(db, query, &s))
    goto end;
  while ((rc = sqlite3_step(s)) == SQLITE_ROW) {
    registry_entry_t e = {0};
    gr_task_t *t = &e.item.task.payload.gr;
    int64_t i;
    e.history = history(s, 1);
    if (id(s, 0, &i) || e.history < 0 || id(s, 2, &e.setting_id) ||
	pos(s, 3, &e.k_mpc) || pos(s, 5, &t->depth) ||
	pos(s, 6, &t->background_tolerance) || pos(s, 7, &t->mode_tolerance))
      goto end;
    if (c) {
      int64_t bg;
      double factor;
      if (id(s, 8, &bg) || pos(s, 9, &factor))
	goto end;
      const calibration_input_t *a = calibration(
	  c, nc, bg, e.history, factor, t->background_tolerance, e.setting_id);
      if (!a)
	goto end;
      t->pivot_remaining = a->result.pivot_remaining;
    } else if (pos(s, 4, &t->pivot_remaining))
      goto end;
    t->pivot_ratio = e.k_mpc / accepted_constants.physical_pivot_mpc;
    e.item.task.task_id = (uint64_t)i;
    e.item.task.kind = TASK_GR;
    e.item.task.grid_scale = 1;
    e.conformal_duration = policy_constants.scheduling.reference_duration;
    ++n;
    if ((all || contains(chosen, 5, e.k_mpc)) && add(d, e))
      goto end;
  }
  if (rc != SQLITE_DONE || !n || count(db, "SELECT COUNT(*) FROM gr_tasks", n))
    goto end;
  err = 0;
end:
  sqlite3_finalize(s);
  free(modes.v);
  return err;
}
static int matching(const perturbation_task_t *a, const perturbation_task_t *b)
{
  return a->field == b->field &&
	 a->background_tolerance == b->background_tolerance &&
	 a->mode_tolerance == b->mode_tolerance &&
	 a->wavenumber == b->wavenumber;
}
static int smoke(registry_design_t *d)
{
  size_t bg = SIZE_MAX, gr = SIZE_MAX, sc = SIZE_MAX, te = SIZE_MAX;
  for (size_t i = 0; i < d->n; ++i) {
    const execution_task_t *t = &d->entries[i].item.task;
    if (t->kind == TASK_BACKGROUND && bg == SIZE_MAX)
      bg = i;
    if (t->kind == TASK_GR &&
	(gr == SIZE_MAX ||
	 t->payload.gr.depth < d->entries[gr].item.task.payload.gr.depth))
      gr = i;
    if (t->kind == TASK_LQC && t->payload.mode.sector == SECTOR_SCALAR &&
	(sc == SIZE_MAX ||
	 t->payload.mode.wavenumber <
	     d->entries[sc].item.task.payload.mode.wavenumber))
      sc = i;
  }
  if (bg == SIZE_MAX || gr == SIZE_MAX || sc == SIZE_MAX)
    return 1;
  for (size_t i = 0; i < d->n; ++i) {
    const execution_task_t *t = &d->entries[i].item.task;
    if (t->kind == TASK_LQC && t->payload.mode.sector == SECTOR_TENSOR &&
	matching(&t->payload.mode, &d->entries[sc].item.task.payload.mode)) {
      te = i;
      break;
    }
  }
  if (te == SIZE_MAX)
    return 1;
  registry_entry_t keep[4] = {d->entries[bg], d->entries[gr], d->entries[sc],
			      d->entries[te]};
  d->n = 0;
  for (size_t i = 0; i < 4; ++i) {
    if (i >= 2)
      keep[i].item.task.payload.mode.profile = PROFILE_SMOKE;
    if (add(d, keep[i]))
      return 1;
  }
  return 0;
}
int registry_abi(void) { return REGISTRY_ABI; }
size_t registry_count(const registry_design_t *d) { return d ? d->n : 0; }
int registry_profile(const registry_design_t *d) { return d ? d->profile : -1; }
int registry_get(const registry_design_t *d, size_t i, registry_entry_t *out,
		 size_t size)
{
  if (!d || !out || size != sizeof *out || i >= d->n)
    return 1;
  *out = d->entries[i];
  return 0;
}
void registry_release(registry_design_t **d)
{
  if (d && *d) {
    free((*d)->entries);
    free(*d);
    *d = NULL;
  }
}
static int load(const char *path, const char *sha, const registry_options_t *o,
		size_t size, registry_design_t **out, char *error, size_t es,
		int production, int all, const calibration_input_t *c,
		size_t nc)
{
  const char *msg = "Invalid registry options";
  sqlite3 *db = NULL;
  sqlite3_stmt *s = NULL;
  registry_design_t *d = NULL;
  int rc = 1;
  if (!out)
    return 1;
  *out = NULL;
  if (error && es)
    *error = 0;
  if (!path || !*path || !sha || strlen(sha) != 64 ||
      strspn(sha, "0123456789abcdef") != 64 || !o || size != sizeof *o ||
      !o->families || (o->families & ~7u) || o->histories > 3u ||
      (!(o->families & 2u) &&
       (o->factor_count || o->mode_count || o->histories)) ||
      (!(o->families & 4u) && o->all_gr_modes) || o->smoke_only < 0 ||
      o->smoke_only > 1 || o->all_gr_modes < 0 || o->all_gr_modes > 1 ||
      o->factor_count > registry_max_entries ||
      o->mode_count > registry_max_entries ||
      (!o->factors && o->factor_count) || (!o->modes && o->mode_count) ||
      (o->smoke_only && (o->families != 7 || o->factor_count || o->mode_count ||
			 o->histories || o->all_gr_modes)))
    goto end;
  for (size_t i = 0; i < o->factor_count; ++i)
    if (!positive(o->factors[i]))
      goto end;
  for (size_t i = 0; i < o->mode_count; ++i)
    if (!positive(o->modes[i]))
      goto end;
  msg = "Cannot open registry read-only";
  if (sqlite3_open_v2(path, &db, SQLITE_OPEN_READONLY | SQLITE_OPEN_FULLMUTEX,
		      NULL) != SQLITE_OK ||
      sqlite3_db_readonly(db, "main") != 1 ||
      sqlite3_busy_timeout(db, SQLITE_BUSY_TIMEOUT_MS) != SQLITE_OK)
    goto end;
  msg = "Cannot start registry snapshot";
  if (sqlite3_exec(db, "PRAGMA query_only=ON; BEGIN", NULL, NULL, NULL) !=
      SQLITE_OK)
    goto end;
  msg = "Registry catalog identity or schema mismatch";
  if (prepare(db,
	      "SELECT schema_version,profile,catalog_sha256 FROM "
	      "workflow_identity WHERE singleton=1",
	      &s) ||
      sqlite3_step(s) != SQLITE_ROW ||
      sqlite3_column_type(s, 0) != SQLITE_INTEGER ||
      sqlite3_column_int(s, 0) != 1 || !eq(s, 2, sha))
    goto end;
  int profile = eq(s, 1, "smoke")	 ? PROFILE_SMOKE
		: eq(s, 1, "production") ? PROFILE_PRODUCTION
					 : -1;
  if (profile < 0 || sqlite3_step(s) != SQLITE_DONE)
    goto end;
  sqlite3_finalize(s);
  s = NULL;
  if (production) {
    msg = "Production requires a registered production profile";
    if (profile != PROFILE_PRODUCTION)
      goto end;
    /* Production consumes the existing calibrated registry, not
	 uncommitted calibration results from this run. Reject incomplete or
	 poor dependencies. */
    if (o->families & 6u) {
      msg = "Missing or invalid calibrated background "
	    "dependencies";
      if (c ? verify_calibrations(db, c, nc) : calibrated_dependencies(db))
	goto end;
    }
  }
  msg = "Registry allocation failure";
  d = calloc(1, sizeof *d);
  if (!d)
    goto end;
  d->profile = profile;
  msg = "Invalid or incomplete registered background design";
  if ((o->families & 1u) && background_rows(db, d))
    goto end;
  msg = "Invalid or incomplete calibrated LQC design";
  if ((o->families & 2u) && mode_rows(db, d, o, all, c, nc))
    goto end;
  msg = "Invalid or incomplete registered GR design";
  if ((o->families & 4u) && gr_rows(db, d, o->all_gr_modes || all, c, nc))
    goto end;
  msg = "Incomplete matched smoke design";
  if (o->smoke_only && smoke(d))
    goto end;
  msg = "Duplicate or invalid registry task identities";
  if (!d->n)
    goto end;
  /* The scheduler validates typed identities; use an independent compact
	 * array. */
  schedule_item_t *items = malloc(d->n * sizeof *items);
  scheduler_t *scheduler = NULL;
  if (!items)
    goto end;
  for (size_t i = 0; i < d->n; ++i)
    items[i] = d->entries[i].item;
  int bad = scheduler_create(items, d->n, sizeof *items, 1, 0, 1., &scheduler);
  free(items);
  scheduler_destroy(&scheduler);
  if (bad)
    goto end;
  msg = "Cannot finish registry snapshot";
  if (sqlite3_exec(db, "COMMIT", NULL, NULL, NULL) != SQLITE_OK)
    goto end;
  *out = d;
  d = NULL;
  rc = 0;
end:
  sqlite3_finalize(s);
  if (rc && error && es)
    snprintf(error, es, "%s%s%s", msg, db ? ": " : "",
	     db ? sqlite3_errmsg(db) : "");
  if (db)
    sqlite3_close(db);
  registry_release(&d);
  return rc;
}

int registry_load(const char *path, const char *sha,
		  const registry_options_t *o, size_t size,
		  registry_design_t **out, char *error, size_t es)
{
  return load(path, sha, o, size, out, error, es, 0, 0, NULL, 0);
}
int registry_load_production(const char *path, const char *sha,
			     const registry_options_t *o, size_t size, int all,
			     registry_design_t **out, char *error, size_t es)
{
  if (!o || size != sizeof *o || o->smoke_only || o->factor_count ||
      o->mode_count || o->histories || o->all_gr_modes ||
      (all != 0 && all != 1)) {
    if (out)
      *out = NULL;
    if (error && es)
      snprintf(error, es, "Invalid production registry options");
    return 1;
  }
  return load(path, sha, o, size, out, error, es, 1, all, NULL, 0);
}

int registry_load_calibrated(const char *path, const char *sha,
			     const registry_options_t *o, size_t size, int all,
			     const calibration_input_t *c, size_t nc,
			     registry_design_t **out, char *error, size_t es)
{
  if (!o || size != sizeof *o || !(o->families & 6u) || (o->families & ~6u) ||
      o->smoke_only || o->factor_count || o->mode_count || o->histories ||
      o->all_gr_modes || (all != 0 && all != 1) || !c || !nc ||
      nc > registry_max_entries) {
    if (out)
      *out = NULL;
    if (error && es)
      snprintf(error, es, "Invalid calibrated registry options");
    return 1;
  }
  return load(path, sha, o, size, out, error, es, 1, all, c, nc);
}
