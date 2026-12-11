#include "test_cases.h"
/* Standalone parent-only registry tests: no numerical solves. */
#include <constants.h>
#include <equations.h>
#include <workflow/registry.h>
#include <registry_fixture_schema.h>
#ifdef _WIN32
#include <winsqlite/winsqlite3.h>
#else
#include <sqlite3.h>
#endif
#include <math.h>
#include <stdio.h>
#include <string.h>
static unsigned checks, failures;
#define CHECK(x)                                                               \
  do {                                                                         \
    ++checks;                                                                  \
    if (!(x)) {                                                                \
      ++failures;                                                              \
      fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #x);             \
    }                                                                          \
  } while (0)
static const char ref[] =
    "c63005b5f75f84ee1b3107161196efc2e89a88fdab042426fcb0a99932df0804";
static const char *path = "registry-test.sqlite3";
static int raw(const char *sql)
{
  sqlite3 *db = NULL;
  int rc = sqlite3_open(path, &db);

  if (rc == SQLITE_OK)
    rc = sqlite3_exec(db, sql, NULL, NULL, NULL);
  if (db)
    sqlite3_close(db);
  return rc;
}
static int load(const registry_options_t *o, registry_design_t **d)
{
  char error[512];
  return registry_load(path, ref, o, sizeof *o, d, error, sizeof error);
}
static void create_fixture(void)
{
  remove(path);
  CHECK(registry_abi() == 1);
  CHECK(raw(REGISTRY_FIXTURE_SQL) == SQLITE_OK);
  char identity[512];
  snprintf(identity, sizeof identity,
	   "INSERT INTO workflow_identity VALUES(1,1,'production','%s')", ref);
  CHECK(raw(identity) == SQLITE_OK);
  CHECK(raw("INSERT INTO histories VALUES('instant'),('matter');"
	    "INSERT INTO scale_factors VALUES(1),(5),(25);"
	    "INSERT INTO numerical_settings "
	    "VALUES(1,1e-10,1e-11),(2,1e-12,1e-12);"
	    "INSERT INTO physical_modes "
	    "VALUES(1,1e-7),(2,1e-5),(3,.001),(4,.05),(5,100);"
	    "INSERT INTO sectors VALUES('scalar'),('tensor');"
	    "INSERT INTO "
	    "background_configurations(history,factor,setting_id) SELECT "
	    "history,factor,setting_id FROM histories CROSS JOIN "
	    "scale_factors CROSS JOIN numerical_settings ORDER BY "
	    "history,factor,setting_id;"
	    "INSERT INTO background_solutions SELECT "
	    "background_id,16.,-22.,5.,65.,54.,.0195938997090617*factor,1e-"
	    "6,1e9,0,1e-12,2100,1e-12,0 FROM background_configurations;"
	    "INSERT INTO perturbation_tasks(background_id,mode_id,sector) "
	    "SELECT background_id,mode_id,sector FROM "
	    "background_configurations CROSS JOIN physical_modes CROSS "
	    "JOIN sectors WHERE mode_id BETWEEN 2 AND 4 ORDER BY "
	    "background_id,mode_id,sector;"
	    "INSERT INTO gr_configurations(history,setting_id) SELECT "
	    "history,setting_id FROM histories CROSS JOIN "
	    "numerical_settings ORDER BY history,setting_id;"
	    "INSERT INTO "
	    "gr_tasks(gr_configuration_id,mode_id,initial_depth) SELECT "
	    "gr_configuration_id,mode_id,100 FROM gr_configurations CROSS "
	    "JOIN physical_modes ORDER BY gr_configuration_id,mode_id;") ==
	SQLITE_OK);
}

static int selection(void)
{
  create_fixture();
  registry_options_t o = {7, 0, 0, NULL, NULL, 0, 0, 0};
  registry_design_t *d = NULL;
  registry_entry_t e;
  CHECK(load(&o, &d) == 0 && d);
  CHECK(registry_profile(d) == PROFILE_PRODUCTION);
  CHECK(registry_count(d) == 104); /* 12 + 72 + 20 */
  CHECK(registry_get(d, 0, &e, sizeof e) == 0 &&
	e.item.task.kind == TASK_BACKGROUND && e.item.task.task_id == 1);
  CHECK(registry_get(d, 12, &e, sizeof e) == 0 &&
	e.item.task.kind == TASK_LQC && e.item.task.task_id == 1);
  CHECK(e.item.task.payload.mode.sector == SECTOR_SCALAR && e.k_mpc == 1e-5 &&
	e.conformal_duration == 2100.);
  CHECK(e.item.task.payload.mode.wavenumber ==
	equation_simulation_wavenumber(
	    1e-5, lqc_study_values.reference_pivot_simulation));
  CHECK(e.item.priority ==
	schedule_weight(&e.item.task, sizeof e.item.task, 2100.));
  CHECK(registry_get(d, 84, &e, sizeof e) == 0 && e.item.task.kind == TASK_GR &&
	e.k_mpc == 1e-7);
  CHECK(e.item.task.payload.gr.pivot_ratio ==
	1e-7 / accepted_constants.physical_pivot_mpc);
  CHECK(registry_get(d, 104, &e, sizeof e) != 0);
  CHECK(registry_get(d, 0, &e, 1) != 0);
  registry_release(&d);
  registry_release(&d);
  CHECK(!d);
  o.smoke_only = 1;
  CHECK(load(&o, &d) == 0 && registry_count(d) == 4);
  CHECK(registry_get(d, 1, &e, sizeof e) == 0 && e.item.task.kind == TASK_GR);
  CHECK(registry_get(d, 2, &e, sizeof e) == 0 &&
	e.item.task.payload.mode.profile == PROFILE_SMOKE &&
	e.item.task.payload.mode.sector == SECTOR_SCALAR);
  CHECK(registry_get(d, 3, &e, sizeof e) == 0 &&
	e.item.task.payload.mode.profile == PROFILE_SMOKE &&
	e.item.task.payload.mode.sector == SECTOR_TENSOR);
  registry_release(&d);
  double factors[] = {5, 5}, modes[] = {.049, 1e-5, 1.1e-5};
  o = (registry_options_t){2, 0, 0, factors, modes, 2, 3, 2};
  CHECK(load(&o, &d) == 0 && registry_count(d) == 8);
  CHECK(registry_get(d, 0, &e, sizeof e) == 0 && e.history == 1 &&
	e.factor == 5. && e.k_mpc == .05);
  CHECK(registry_get(d, 2, &e, sizeof e) == 0 && e.k_mpc == 1e-5);
  registry_release(&d);
  factors[0] = 4.;
  CHECK(load(&o, &d) != 0 && !d);
  factors[0] = 5.;
  modes[0] = NAN;
  CHECK(load(&o, &d) != 0 && !d);
  modes[0] = .049;
  o = (registry_options_t){4, 0, 1, NULL, NULL, 0, 0, 0};
  CHECK(load(&o, &d) == 0 && registry_count(d) == 20);
  registry_release(&d);
  remove(path);
  return failures != 0;
}
static int invalid_catalog(void)
{
  create_fixture();
  registry_options_t o = {7, 0, 0, NULL, NULL, 0, 0, 0};
  registry_design_t *d = NULL;
  char identity[512];
  snprintf(identity, sizeof identity,
	   "INSERT INTO workflow_identity VALUES(1,1,'production','%s')", ref);
  CHECK(raw("UPDATE workflow_identity SET "
	    "catalog_sha256='"
	    "111111111111111111111111111111111111111111111111111111111111"
	    "1111'") == SQLITE_OK);
  CHECK(load(&o, &d) != 0 && !d);
  CHECK(raw(identity) == SQLITE_CONSTRAINT); /* cannot replace immutable
						      singleton by accident */
  snprintf(identity, sizeof identity,
	   "UPDATE workflow_identity SET catalog_sha256='%s'", ref);
  CHECK(raw(identity) == SQLITE_OK);
  CHECK(raw("DELETE FROM background_solutions WHERE background_id=1") ==
	SQLITE_OK);
  CHECK(load(&o, &d) != 0 && !d);
  o.families = 1;
  CHECK(load(&o, &d) == 0 && registry_count(d) == 12);
  registry_release(&d);
  o.families = 4;
  CHECK(load(&o, &d) != 0 && !d);
  char error[512];
  remove("registry-missing.sqlite3");
  CHECK(registry_load("registry-missing.sqlite3", ref, &o, sizeof o, &d, error,
		      sizeof error) != 0 &&
	!d);
  FILE *missing = fopen("registry-missing.sqlite3", "rb");
  CHECK(!missing);
  if (missing)
    fclose(missing);
  remove(path);
  return failures != 0;
}
static int calibrated_selection(void)
{
  create_fixture();
  registry_options_t o;
  registry_design_t *d = NULL;
  registry_entry_t e;
  char error[512];
  /* Synthetic calibration results exercise the dependency path without
       integrating modes or using the fixture background_solutions table. */
  o = (registry_options_t){1, 0, 0, NULL, NULL, 0, 0, 0};
  CHECK(load(&o, &d) == 0 && registry_count(d) == 12);
  calibration_input_t c[12] = {0};
  for (size_t j = 0; j < 12; ++j) {
    CHECK(registry_get(d, j, &e, sizeof e) == 0);
    c[j].task_id = e.item.task.task_id;
    c[j].setting_id = e.setting_id;
    c[j].task = e.item.task.payload.background;
    c[j].result = (background_result_t){
	16.01 + (double)j * .001,
	-22.,
	5.,
	65.,
	54. + (double)j * .01,
	lqc_study_values.reference_pivot_simulation * c[j].task.factor,
	1e-6,
	1e9,
	0.,
	1e-12,
	2100. + (double)j,
	1e-12,
	0.};
  }
  registry_release(&d);
  CHECK(raw("DELETE FROM background_solutions") == SQLITE_OK);
  o.families = 6;
  CHECK(registry_load_calibrated(path, ref, &o, sizeof o, 1, c, 12, &d, error,
				 sizeof error) == 0 &&
	registry_count(d) == 92);
  if (d) {
    CHECK(registry_get(d, 0, &e, sizeof e) == 0 &&
	  e.item.task.kind == TASK_LQC && e.item.task.task_id == 1);
    CHECK(e.item.task.payload.mode.field == c[0].result.bounce_field);
    CHECK(e.conformal_duration == c[0].result.onset_conformal);
    CHECK(
	e.item.task.payload.mode.wavenumber ==
	equation_simulation_wavenumber(e.k_mpc, c[0].result.simulation_pivot));
    CHECK(registry_get(d, 72, &e, sizeof e) == 0 &&
	  e.item.task.kind == TASK_GR);
    CHECK(e.item.task.payload.gr.pivot_remaining ==
	  c[0].result.pivot_remaining);
  }
  registry_release(&d);
  CHECK(registry_load_calibrated(path, ref, &o, sizeof o, 1, c, 11, &d, error,
				 sizeof error) != 0 &&
	!d);
  c[0].result.simulation_pivot *= 2.;
  CHECK(registry_load_calibrated(path, ref, &o, sizeof o, 1, c, 12, &d, error,
				 sizeof error) != 0 &&
	!d);
  c[0].result.simulation_pivot /= 2.;
  c[0].setting_id = 999;
  CHECK(registry_load_calibrated(path, ref, &o, sizeof o, 1, c, 12, &d, error,
				 sizeof error) != 0 &&
	!d);
  c[0].setting_id = 1;
  c[0].task_id = c[1].task_id;
  CHECK(registry_load_calibrated(path, ref, &o, sizeof o, 1, c, 12, &d, error,
				 sizeof error) != 0 &&
	!d);
  o.families = 7;
  CHECK(registry_load_calibrated(path, ref, &o, sizeof o, 1, c, 12, &d, error,
				 sizeof error) != 0 &&
	!d);
  remove(path);
  return failures != 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(selection),
      TEST_CASE(invalid_catalog),
      TEST_CASE(calibrated_selection),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
