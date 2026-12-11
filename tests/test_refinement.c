#include "test_cases.h"
/* Standalone refinement-planning and convergence gates; synthetic valid rows.
 */
#include <math.h>
#include <refinement.h>
#include <stdio.h>
static unsigned checks, failures;
#define CHECK(x)                                                               \
  do {                                                                         \
    ++checks;                                                                  \
    if (!(x)) {                                                                \
      ++failures;                                                              \
      fprintf(stderr, "FAIL %d: %s\n", __LINE__, #x);                          \
    }                                                                          \
  } while (0)
static execution_result_t mode_result(const execution_task_t *t)
{
  execution_result_t r = {0};
  r.task_id = t->task_id;
  r.kind = t->kind;
  r.row_count = 6;
  for (size_t i = 0; i < 6; ++i)
    r.payload.mode.rows[i] = (perturbation_result_t){.5 + .25 * (double)(i / 2),
						     i % 2 ? 32 : 16,
						     -2.,
						     .5,
						     4.,
						     3,
						     2000,
						     1e-10,
						     1e-10,
						     1e-13,
						     12.,
						     14.};
  mode_diagnostics_t *d = &r.payload.mode.diag;
  d->onset_efolds = 5.;
  d->end_efolds = 64.;
  d->total_conformal = 2000.;
  d->evaluations = 10;
  d->objective_nodes = 20000;
  d->rhs_evaluations = 1000;
  return r;
}
static execution_result_t gr_result(const execution_task_t *t)
{
  execution_result_t r = {0};
  r.task_id = t->task_id;
  r.kind = t->kind;
  r.row_count = 3;
  for (size_t i = 0; i < 3; ++i)
    r.payload.gr.rows[i] = (gr_result_t){7. + 2. * i, 2e-9, 1e-12};
  gr_diagnostics_t *d = &r.payload.gr.diag;
  d->end_efolds = 100.;
  d->pivot_efolds = 46.;
  d->initial_efolds = 40.;
  d->crossing_efolds = 46.;
  d->pivot_hubble = 1e-6;
  d->wavenumber = 1e-6;
  d->initial_ratio = t->payload.gr.depth;
  d->crossing_ratio = 1.;
  d->accepted = 10;
  d->rhs_evaluations = 150;
  return r;
}
static int lqc_convergence(void)
{
  execution_task_t nominal = {0};
  nominal.task_id = 2015;
  nominal.kind = 2;
  nominal.grid_scale = 1;
  nominal.payload.mode = (perturbation_task_t){
      16., 1e-12, 1e-12, .01, SECTOR_SCALAR, PROFILE_PRODUCTION};
  schedule_item_t items[4];
  CHECK(refinement_plan(&nominal, 2091., items, 4) == 0);
  for (size_t i = 0; i < 4; ++i) {
    const execution_task_t *t = &items[i].task;
    const perturbation_task_t *m = &t->payload.mode;
    CHECK(t->task_id == i + 1 && t->kind == 2);
    CHECK(t->grid_scale == (i < 2 ? 1 : i == 2 ? 2 : 4));
    CHECK(m->field == nominal.payload.mode.field &&
	  m->wavenumber == nominal.payload.mode.wavenumber &&
	  m->sector == SECTOR_SCALAR && m->profile == PROFILE_PRODUCTION);
    CHECK(m->background_tolerance == 1e-12 / (i ? 16. : 4.) &&
	  m->mode_tolerance == m->background_tolerance);
    CHECK(isfinite(items[i].priority) && items[i].priority > 0.);
  }
  execution_result_t a = mode_result(&nominal), b = mode_result(&items[3].task);
  refinement_metrics_t m;
  double q;
  CHECK(refinement_compare(&nominal, &a, &items[3].task, &b, &m) == 0 &&
	m.passed && m.power == 0.);
  CHECK(refinement_quadrature(&nominal, &a, &q) == 0 && q == 0.);
  b.payload.mode.rows[5].power *= 1.0002;
  b.payload.mode.rows[5].freeze_power = b.payload.mode.rows[5].power;
  CHECK(refinement_compare(&nominal, &a, &items[3].task, &b, &m) == 0 &&
	!m.passed && m.power > 1e-4);
  CHECK(refinement_quadrature(&items[3].task, &b, &q) == 0 && q > 1e-4);
  b = mode_result(&items[3].task);
  b.payload.mode.rows[1].vacuum_real += .001;
  CHECK(refinement_compare(&nominal, &a, &items[3].task, &b, &m) == 0 &&
	!m.passed && m.vacuum > 1e-3);
  b = mode_result(&items[3].task);
  b.payload.mode.rows[1].objective = 4.01;
  CHECK(refinement_compare(&nominal, &a, &items[3].task, &b, &m) == 0 &&
	!m.passed && m.objective > 1e-4);
  b = mode_result(&items[3].task);
  b.payload.mode.diag.end_efolds += 1e-5;
  CHECK(refinement_compare(&nominal, &a, &items[3].task, &b, &m) == 0 &&
	!m.passed && m.efolds > 1e-7);
  b = mode_result(&items[3].task);
  b.payload.mode.diag.total_conformal *= 1.00001;
  CHECK(refinement_compare(&nominal, &a, &items[3].task, &b, &m) == 0 &&
	!m.passed && m.conformal > 1e-6);
  b = mode_result(&items[3].task);
  b.payload.mode.rows[1].wronskian = 1e-5;
  CHECK(refinement_compare(&nominal, &a, &items[3].task, &b, &m) != 0);
  b = mode_result(&items[3].task);
  items[3].task.payload.mode.field += 1.;
  CHECK(refinement_compare(&nominal, &a, &items[3].task, &b, &m) != 0);
  CHECK(refinement_plan(&nominal, 0., items, 4) != 0);
  CHECK(refinement_plan(&nominal, 2000., items, 3) != 0);
  nominal.payload.mode.mode_tolerance = 1e-14;
  CHECK(refinement_plan(&nominal, 2000., items, 4) != 0);
  nominal.payload.mode.mode_tolerance = 1e-12;
  nominal.payload.mode.profile = PROFILE_SMOKE;
  CHECK(refinement_plan(&nominal, 2000., items, 4) != 0);
  return failures != 0;
}
static int gr_convergence(void)
{
  execution_task_t nominal = {.task_id = 2015, .kind = 3, .grid_scale = 1};
  schedule_item_t items[4];
  refinement_metrics_t m;
  double q;
  nominal.payload.gr = (gr_task_t){54., 1., 100., 1e-12, 1e-12};
  CHECK(refinement_plan(&nominal, 2000., items, 4) == 0);
  for (size_t i = 0; i < 4; ++i) {
    const execution_task_t *t = &items[i].task;
    CHECK(t->task_id == i + 1 && t->kind == 3 && t->grid_scale == 1);
    CHECK(t->payload.gr.depth == (i < 2 ? 100. : i == 2 ? 200. : 400.));
    CHECK(t->payload.gr.pivot_remaining == 54. &&
	  t->payload.gr.pivot_ratio == 1.);
    CHECK(t->payload.gr.background_tolerance == 1e-12 / (i ? 16. : 4.) &&
	  t->payload.gr.mode_tolerance == t->payload.gr.background_tolerance);
  }
  execution_result_t a = gr_result(&nominal);
  execution_result_t b = gr_result(&items[3].task);
  CHECK(refinement_compare(&nominal, &a, &items[3].task, &b, &m) == 0 &&
	m.passed);
  for (size_t i = 0; i < 3; ++i)
    b.payload.gr.rows[i].tensor_power *= 1.001;
  CHECK(refinement_compare(&nominal, &a, &items[3].task, &b, &m) == 0 &&
	!m.passed && m.power > 1e-4);
  CHECK(refinement_quadrature(&nominal, &a, &q) != 0);
  nominal.kind = 1;
  CHECK(refinement_plan(&nominal, 2000., items, 4) != 0);
  return failures != 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(lqc_convergence),
      TEST_CASE(gr_convergence),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
