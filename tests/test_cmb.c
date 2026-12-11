#include "test_cases.h"
#include <camb/camb_scalar.h>
#include <camb/camb_external_nonlinear.h>
#include <planck/planck_low.h>
#include <camb/camb_source_window.h>
#include <cmb/cmb.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#ifdef _WIN32
#include <winsqlite/winsqlite3.h>
#else
#include <sqlite3.h>
#endif

#define CHECK(condition)                                                       \
  do {                                                                         \
    if (!(condition)) {                                                        \
      fprintf(stderr, "CMB test failed: %s\n", #condition);                    \
      goto out_close;                                                          \
    }                                                                          \
  } while (0)

/** Distinct ratio grids must create distinct predictions for the same run. */
static int external_prediction_identity(sqlite3 *db, const char *path,
					const derived_primordial_t *primordial,
					const cmb_options_t *base)
{
  const double kh[] = {.001, .01}, z[] = {0., 10.};
  const double ratios[][4] = {{1., 1., 1., 1.}, {2., 2., 2., 2.}};
  cmb_options_t options = *base;
  cmb_c_projection_t projection = *base->c_projection;
  options.c_projection = &projection;
  for (size_t i = 0; i < 2; ++i) {
    camb_external_nonlinear_t *grid =
	camb_external_nonlinear_create(kh, 2, z, 2, ratios[i]);
    if (!grid)
      return 1;
    projection.external_nonlinear = grid;
    int failed = cmb_evaluate(path, "fixture-run", primordial, &options) ||
		 cmb_evaluate(path, "fixture-run", primordial, &options);
    camb_external_nonlinear_free(grid);
    if (failed)
      return 1;
  }
  sqlite3_stmt *stmt = NULL;
  int rc = sqlite3_prepare_v2(
      db,
      "SELECT count(DISTINCT json_extract(configuration_json,"
      "'$.external_nonlinear_grid_sha256')), min(phi_phi), max(phi_phi)"
      " FROM cmb_predictions JOIN cmb_spectra USING(prediction_sha256)"
      " WHERE length(json_extract(configuration_json,"
      "'$.external_nonlinear_grid_sha256'))=64 AND solution='gr' AND ell=3",
      -1, &stmt, NULL);
  int failed =
      rc != SQLITE_OK || sqlite3_step(stmt) != SQLITE_ROW ||
      sqlite3_column_int(stmt, 0) != 2 ||
      !(sqlite3_column_double(stmt, 1) > 0.) ||
      !(sqlite3_column_double(stmt, 2) > sqlite3_column_double(stmt, 1));
  sqlite3_finalize(stmt);
  return failed;
}

/** Verify named and coherent conditions persist as distinct predictions. */
static int
scalar_initial_prediction_identity(sqlite3 *db, const char *path,
				   const derived_primordial_t *primordial,
				   const cmb_options_t *base)
{
  const double weights[] = {-1., .2, -.1, .03, .01};
  const camb_scalar_initial_condition_t conditions[] = {
      {.mode = CAMB_CDM_ISOCURVATURE},
      {.weights = weights},
  };
  cmb_options_t options = *base;
  for (size_t i = 0; i < sizeof conditions / sizeof conditions[0]; ++i) {
    options.scalar_initial = conditions + i;
    if (cmb_evaluate(path, "fixture-run", primordial, &options) ||
	cmb_evaluate(path, "fixture-run", primordial, &options))
      return 1;
  }
  sqlite3_stmt *stmt = NULL;
  int rc = sqlite3_prepare_v2(
      db,
      "SELECT count(DISTINCT "
      "json_extract(configuration_json,'$.scalar_initial')),"
      " min(tt), max(tt) FROM cmb_predictions JOIN cmb_spectra "
      "USING(prediction_sha256)"
      " WHERE (json_extract(configuration_json,'$.scalar_initial')=1 OR"
      " json_type(configuration_json,'$.scalar_initial')='array')"
      " AND solution='gr' AND ell=3",
      -1, &stmt, NULL);
  int failed =
      rc != SQLITE_OK || sqlite3_step(stmt) != SQLITE_ROW ||
      sqlite3_column_int(stmt, 0) != 2 ||
      !(sqlite3_column_double(stmt, 1) > 0.) ||
      !(sqlite3_column_double(stmt, 2) > sqlite3_column_double(stmt, 1));
  sqlite3_finalize(stmt);
  return failed;
}

/** Two Halofit fits on the same primordial record have separate cache keys. */
static int halofit_prediction_identity(sqlite3 *db, const char *path,
				       const derived_primordial_t *primordial,
				       const cmb_options_t *base)
{
  const camb_halofit_version_t models[] = {
      CAMB_HALOFIT_SMITH,
      CAMB_HALOFIT_BIRD,
  };
  cmb_c_projection_t projection = *base->c_projection;
  cmb_options_t options = *base;
  options.c_projection = &projection;
  for (size_t i = 0; i < sizeof models / sizeof models[0]; ++i) {
    projection.halofit = models[i];
    if (cmb_evaluate(path, "fixture-run", primordial, &options) ||
	cmb_evaluate(path, "fixture-run", primordial, &options))
      return 1;
  }
  sqlite3_stmt *stmt = NULL;
  int rc = sqlite3_prepare_v2(
      db,
      "SELECT count(DISTINCT json_extract(configuration_json,'$.halofit'))"
      " FROM cmb_predictions WHERE json_extract(configuration_json,'$.halofit')"
      " IN (1, 2)",
      -1, &stmt, NULL);
  int failed = rc != SQLITE_OK || sqlite3_step(stmt) != SQLITE_ROW ||
	       sqlite3_column_int(stmt, 0) != 2;
  sqlite3_finalize(stmt);
  return failed;
}

static int print_windows(const cmb_options_t *options,
			 const derived_primordial_t *primordial)
{
  const camb_gaussian_window_t counts = {
      .redshift = .5, .sigma = .15, .bias = 1.5};
  const camb_gaussian_window_t lensing = {.redshift = 1., .sigma = .2};
  const camb_count_terms_t terms = {
      .redshift_distortion = 1,
      .magnification = 1,
      .count_slope = .2,
  };
  cmb_options_t window_options = *options;
  window_options.lmax = 4;
  return cmb_print_windows(&window_options, primordial, NULL,
			   &(camb_source_window_t){.gaussian = &counts},
			   &(camb_source_window_t){.gaussian = &lensing},
			   &terms, .001, .002, 5, -1., 0.);
}

static int print_preview(const cmb_options_t *options,
			 const derived_primordial_t *primordial, size_t index)
{
  const cmb_c_projection_t previews[] = {
      {.k_min = .001, .k_max = .002, .k_count = 5, .lens_lmax = 10, .w0 = -1.},
      {.k_min = .001,
       .k_max = .002,
       .k_count = 5,
       .lens_lmax = 10,
       .w0 = -1.,
       .tensors = 1},
      {.k_min = .001,
       .k_max = .15,
       .k_count = 5,
       .lens_lmax = 10,
       .w0 = -1.2,
       .wa = .4,
       .halofit = CAMB_HALOFIT_TAKAHASHI},
  };
  cmb_options_t preview = *options;
  preview.lmax = 4;
  preview.print_points = 1;
  preview.c_projection = previews + index;
  return cmb_print_c_scalar(&preview, primordial);
}

static int standalone_cache(sqlite3 *db, const char *dbpath,
			    const derived_primordial_t *primordial,
			    const cmb_options_t *standalone)
{
  CHECK(!cmb_evaluate(dbpath, "fixture-run", primordial, standalone));
  CHECK(!cmb_evaluate(dbpath, "fixture-run", primordial, standalone));
  sqlite3_stmt *native = NULL;
  int query_rc = sqlite3_prepare_v2(
      db,
      "SELECT count(*) FROM cmb_spectra JOIN cmb_predictions "
      "USING(prediction_sha256)"
      " WHERE "
      "json_extract(configuration_json,'$.backend')='c-camb-1.6.6-scalar-v1'"
      " AND json_extract(configuration_json,'$.k_nodes')=5 AND ell BETWEEN 2 "
      "AND 4",
      -1, &native, NULL);
  int native_rows = query_rc == SQLITE_OK && sqlite3_step(native) == SQLITE_ROW
			? sqlite3_column_int(native, 0)
			: -1;
  sqlite3_finalize(native);
  return native_rows == 6 ? 0 : 1;
out_close:
  return 1;
}

static int standalone_planck(sqlite3 *db, const char *dbpath,
			     const derived_primordial_t *primordial,
			     const cmb_options_t *standalone,
			     const char *planck_root)
{
  const cmb_c_projection_t scored_projection = {
      .k_min = .00008,
      .k_max = .08,
      .w0 = -1.,
      .k_count = 65,
      .lens_lmax = 40,
  };
  cmb_options_t scored = *standalone;
  scored.c_projection = &scored_projection;
  scored.lmax = PLANCK_LOW_MAX_MULTIPOLE;
  scored.planck_low = 1;
  scored.exponential_reionization = 1;
  scored.planck_root = planck_root;
  CHECK(!cmb_evaluate(dbpath, "fixture-run", primordial, &scored));
  sqlite3_stmt *scores = NULL;
  int score_rc = sqlite3_prepare_v2(
      db,
      "SELECT json_type(likelihood_json,'$.log_likelihood.gr.total')"
      " FROM cmb_predictions WHERE "
      "json_extract(configuration_json,'$.backend')"
      "='c-camb-1.6.6-scalar-v1' AND "
      "json_extract(configuration_json,'$.planck_low')=1",
      -1, &scores, NULL);
  int has_score = score_rc == SQLITE_OK && sqlite3_step(scores) == SQLITE_ROW &&
		  sqlite3_column_type(scores, 0) == SQLITE_TEXT &&
		  !strcmp((const char *)sqlite3_column_text(scores, 0), "real");
  sqlite3_finalize(scores);
  return has_score ? 0 : 1;
out_close:
  return 1;
}

static struct {
  const char *dbpath;
  sqlite3 *db;
  derived_primordial_t primordial;
  cmb_options_t options;
  cmb_options_t standalone;
  int selected;
} fixture = {
    .primordial = {.name = "fixture", .record_sha256 = "synthetic"},
    .options =
	{
	    .cosmology = {67.4, .0224, .120, .054, .06, 3.046, .245, 2.7255,
			  1.},
	    .lmax = CMB_HIGH_MIN_ELL,
	    .nuisance = "{}",
	},
};

static int open_fixture_db(void)
{
  if (fixture.db)
    return 0;
  CHECK(sqlite3_open_v2(fixture.dbpath, &fixture.db,
			SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE,
			NULL) == SQLITE_OK);
  CHECK(sqlite3_exec(fixture.db,
		     "CREATE TABLE derived_primordial(name TEXT PRIMARY KEY);"
		     "INSERT INTO derived_primordial VALUES('fixture');",
		     NULL, NULL, NULL) == SQLITE_OK);
  return 0;
out_close:
  sqlite3_close(fixture.db);
  fixture.db = NULL;
  return 1;
}

static int rejects_corrupt_cache(const cmb_options_t *options)
{
  CHECK(sqlite3_exec(fixture.db,
		     "UPDATE cmb_predictions SET likelihood_json='{}'", NULL,
		     NULL, NULL) == SQLITE_OK);
  CHECK(cmb_evaluate(fixture.dbpath, "fixture-run", &fixture.primordial,
		     options));
  return 0;
out_close:
  return 1;
}

static int windows(void)
{
  return print_windows(&fixture.options, &fixture.primordial);
}

static int preview_scalar(void)
{
  return print_preview(&fixture.options, &fixture.primordial, 0);
}

static int preview_tensors(void)
{
  return print_preview(&fixture.options, &fixture.primordial, 1);
}

static int preview_halofit(void)
{
  return print_preview(&fixture.options, &fixture.primordial, 2);
}

static int cache(void)
{
  return open_fixture_db() ||
	 standalone_cache(fixture.db, fixture.dbpath, &fixture.primordial,
			  &fixture.standalone) ||
	 (fixture.selected && rejects_corrupt_cache(&fixture.standalone));
}

static int external_identity(void)
{
  return open_fixture_db() ||
	 external_prediction_identity(fixture.db, fixture.dbpath,
				      &fixture.primordial, &fixture.standalone);
}

static int initial_identity(void)
{
  return open_fixture_db() || scalar_initial_prediction_identity(
				  fixture.db, fixture.dbpath,
				  &fixture.primordial, &fixture.standalone);
}

static int halofit_identity(void)
{
  return open_fixture_db() ||
	 halofit_prediction_identity(fixture.db, fixture.dbpath,
				     &fixture.primordial, &fixture.standalone);
}

static int planck_low(void)
{
  if (!fixture.options.planck_root)
    return 0;
  return open_fixture_db() ||
	 standalone_planck(fixture.db, fixture.dbpath, &fixture.primordial,
			   &fixture.standalone, fixture.options.planck_root);
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(windows),
      TEST_CASE(preview_scalar),
      TEST_CASE(preview_tensors),
      TEST_CASE(preview_halofit),
      TEST_CASE(cache),
      TEST_CASE(external_identity),
      TEST_CASE(initial_identity),
      TEST_CASE(halofit_identity),
      TEST_CASE(planck_low),
  };
  const size_t count = 4000;
  spectrum_point_t *points = NULL;
  int rc = 1;

  fixture.selected = argc > 1 && !strcmp(argv[1], "--case");
  if (fixture.selected && argc < 3)
    return 2;
  int selector_argc = fixture.selected ? 3 : 1;
  int fixture_argc = argc - selector_argc + 1;
  char **fixture_argv = argv + selector_argc - 1;
  if (fixture_argc != 2 && fixture_argc != 3)
    return 2;
  fixture.dbpath = fixture_argv[1];
  if (fixture_argc == 3)
    fixture.options.planck_root = fixture_argv[2];
  if (fixture.selected && !strcmp(argv[2], "planck_low") &&
      !fixture.options.planck_root)
    return 2;

  points = calloc(count, sizeof *points);
  CHECK(points);
  for (size_t i = 0; i < count; ++i) {
    double k = 1e-7 * pow(1e9, (double)i / (double)(count - 1));
    double scalar = 2.1e-9 * pow(k / .05, -.035);
    double tensor = .01 * scalar;
    double scaled = k / .003;

    points[i] = (spectrum_point_t){
	k, scalar * (1. - .03 * exp(-scaled * scaled)), tensor, scalar, tensor};
  }
  points[count - 1].k = 100.;
  fixture.primordial.node_count = (int64_t)count;
  fixture.primordial.rows = points;

  const cmb_c_projection_t projection = {
      .k_min = .001,
      .k_max = .002,
      .w0 = -1.,
      .k_count = 5,
      .lens_lmax = 10,
  };
  fixture.standalone = (cmb_options_t){
      .c_projection = &projection,
      .cosmology = fixture.options.cosmology,
      .lmax = 4,
      .nuisance = "{}",
      .a_planck = 1.,
  };

  rc = run_test_cases(selector_argc, argv, cases,
		      sizeof cases / sizeof cases[0]);
  if (!rc && !fixture.selected)
    rc = rejects_corrupt_cache(&fixture.standalone);
out_close:
  sqlite3_close(fixture.db);
  free(points);
  return rc;
}
