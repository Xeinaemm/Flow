#include <constants.h>
#include <camb/camb_second_order.h>
#include <camb/camb_matter.h>
#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif
#include <camb/camb_source_window.h>
#include <camb/camb_initial_power.h>
#include <camb/camb_scalar_evolution.h>
#include <camb/camb_tensor.h>
#include <camb/camb_vector.h>
#include <checkpoint_sha.h>
#include <cmb/cmb.h>
#include <camb/camb_21cm.h>
#include <cmb/cmb_history.h>
#include <cmb_schema.h>
#include <float.h>
#include <math.h>
#include <planck/planck_low.h>
#include <planck/planck_lensing.h>
#include <planck/planck_fits.h>
#include <planck/planck_plik.h>
#include <planck/planck_plik_lite.h>
#include <planck/planck_release.h>
#include <provenance.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <winsqlite/winsqlite3.h>
static wchar_t *wide_path(const char *path)
{
  wchar_t *value;
  int size =
      MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, path, -1, NULL, 0);

  if (!size)
    return NULL;
  value = malloc((size_t)size * sizeof *value);
  if (!value ||
      MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, path, -1, value, size))
    return value;
  free(value);
  return NULL;
}

static FILE *open_data(const char *path)
{
  wchar_t *value = wide_path(path);
  FILE *file = value ? _wfopen(value, L"rb") : NULL;

  free(value);
  return file;
}

#else
#include <sqlite3.h>

static FILE *open_data(const char *path) { return fopen(path, "rb"); }
#endif

/** Select the caller's exponential parameters or CAMB's default profile. */
static const camb_exp_reionization_t *
exponential_profile(const cmb_options_t *options)
{
  if (options->exponential_profile)
    return options->exponential_profile;
  return options->exponential_reionization ? &camb_exp_reionization_defaults
					   : NULL;
}

int cmb_print_history(const cmb_options_t *options, double omk, double w0,
		      double wa, double bao_redshift)
{
  cmb_history_t history = {0};
  int rc;

  if (!options || !isfinite(bao_redshift) || bao_redshift < 0.)
    return 1;
  const cmb_cosmology_t *cosmology = &options->cosmology;
  const camb_exp_reionization_t *profile = exponential_profile(options);
  size_t count = policy_constants.cmb_history.standard_node_count;
  int failed = camb_cmb_history_build_reionization(
      cosmology, omk, w0, wa, count, 0., 0, profile,
      options->tanh_reionization_width, options->fixed_reionization_redshift,
      options->omit_helium_second, options->helium_reionization,
      options->reionization_fraction, &history);
  if (failed) {
    fprintf(stderr, "Cannot build the CMB history for these inputs "
		    "or reionization depth\n");
    return 1;
  }
  const late_cosmology_t late = {cosmology->hubble,  cosmology->omega_b,
				 cosmology->omega_c, cosmology->temperature,
				 cosmology->neff,    cosmology->sum_mnu};
  camb_background_distances_t bao;
  if (bao_redshift > 0. &&
      (!(history.recombination_r_drag_mpc > 0.) ||
       camb_background_distances(&late, omk, w0, wa, bao_redshift, &bao) ||
       !(bao.bao_volume_mpc > 0.))) {
    fprintf(stderr,
	    "Cannot compute BAO distance and drag horizon at this redshift\n");
    cmb_history_release(&history);
    return 1;
  }
  camb_matter_radiation_equality_t equality;
  double cosmomc_theta = 0.;
  camb_cosmomc_theta(&late, omk, w0, wa, &cosmomc_theta);
  char equality_fields[384] = "";
  double distance_star = history.recombination_distance_star_mpc;
  if (distance_star > 0. &&
      !camb_matter_radiation_equality(&late, omk, w0, wa, &equality))
    snprintf(
	equality_fields, sizeof equality_fields,
	"\"z_eq\":%.17g,\"k_eq_mpc_inv\":%.17g,\"eta_eq_mpc\":%.17g,"
	"\"r_eq_mpc\":%.17g,\"theta_eq_rad\":%.17g,\"theta_rs_eq_rad\":%.17g,",
	equality.redshift, equality.wavenumber_mpc_inv,
	equality.conformal_time_mpc, equality.sound_horizon_mpc,
	equality.conformal_time_mpc / distance_star,
	equality.sound_horizon_mpc / distance_star);
  printf("{\"event\":\"cmb_history\",\"nodes\":%zu,\"temperature_k\":%.17g,"
	 "\"hubble_km_s_mpc\":%.17g,"
	 "\"omk\":%.17g,\"w0\":%.17g,\"wa\":%.17g,"
	 "\"eta_today_mpc\":%.17g,\"reionization_model\":\"%s\","
	 "\"reionization_midpoint_z\":%.17g,"
	 "\"z_star\":%.17g,\"r_star_mpc\":%.17g,"
	 "\"z_drag\":%.17g,\"r_drag_mpc\":%.17g,"
	 "\"distance_star_comoving_mpc\":%.17g,\"theta_star_rad\":%.17g,"
	 "\"cosmomc_theta_rad\":%.17g,"
	 "\"k_d_mpc_inv\":%.17g,\"theta_d_rad\":%.17g,"
	 "%s"
	 "\"helium_second_reionization\":%s,"
	 "\"reionization_tau\":%.17g,\"tau_definition\":\"excess_over_"
	 "residual\","
	 "\"workers_started\":0,\"sql_writes\":false}\n",
	 history.count, cosmology->temperature, cosmology->hubble, omk, w0, wa,
	 history.background[history.count - 1].eta,
	 profile ? "exponential" : "tanh", history.reionization_redshift,
	 history.recombination_z_star, history.recombination_r_star_mpc,
	 history.recombination_z_drag, history.recombination_r_drag_mpc,
	 history.recombination_distance_star_mpc,
	 history.recombination_theta_star, cosmomc_theta,
	 history.recombination_k_d_mpc_inv, history.recombination_theta_d,
	 equality_fields, options->omit_helium_second ? "false" : "true",
	 history.reionization_tau);
  if (bao_redshift > 0.)
    printf("{\"event\":\"cmb_bao\",\"z\":%.17g,\"hubble_km_s_mpc\":%.17g,"
	   "\"angular_distance_mpc\":%.17g,\"bao_volume_mpc\":%.17g,"
	   "\"r_drag_mpc\":%.17g,\"r_drag_over_dv\":%.17g,"
	   "\"alcock_paczynski\":%.17g}\n",
	   bao_redshift, bao.hubble_km_s_mpc, bao.angular_diameter_mpc,
	   bao.bao_volume_mpc, history.recombination_r_drag_mpc,
	   history.recombination_r_drag_mpc / bao.bao_volume_mpc,
	   bao.transverse_mpc * bao.hubble_km_s_mpc /
	       accepted_constants.late.light_km_s);
  if (options->print_points) {
    for (size_t i = 0; i < history.count; ++i) {
      const late_point_t *background = history.background + i;
      const thermo_point_t *thermo = history.thermo + i;
      printf("{\"event\":\"cmb_history_point\",\"a\":%.17g,"
	     "\"eta_mpc\":%.17g,\"hubble\":%.17g,\"xe\":%.17g,"
	     "\"baryon_temperature_k\":%.17g,\"opacity_mpc_"
	     "inv\":%.17g,"
	     "\"tau\":%.17g,\"visibility_mpc_inv\":%.17g}\n",
	     background->a, background->eta, background->hubble, thermo->xe,
	     thermo->baryon_temperature, thermo->opacity_mpc_inv, thermo->tau,
	     thermo->visibility_mpc_inv);
    }
  }
  rc = fflush(stdout) || ferror(stdout);
  cmb_history_release(&history);
  return rc;
}

typedef struct {
  const char *names[PLANCK_PLIK_NUISANCE_COUNT];
  double values[PLANCK_PLIK_NUISANCE_COUNT];
  int count;
} Nuisance;

static int nuisance_index(const Nuisance *nuisance, const char *name)
{
  for (int i = 0; i < nuisance->count; ++i)
    if (!strcmp(name, nuisance->names[i]))
      return i;
  return -1;
}

static int nuisance_overrides(sqlite3 *db, const char *json, Nuisance *nuisance)
{
  sqlite3_stmt *stmt = NULL;
  int rc = 1, step;

  if (sqlite3_prepare_v2(db,
			 "SELECT key, value, type FROM json_each(?) "
			 "WHERE json_type(?)='object'",
			 -1, &stmt, NULL) != SQLITE_OK ||
      sqlite3_bind_text(stmt, 1, json, -1, SQLITE_STATIC) != SQLITE_OK ||
      sqlite3_bind_text(stmt, 2, json, -1, SQLITE_STATIC) != SQLITE_OK)
    goto out_finalize;
  while ((step = sqlite3_step(stmt)) == SQLITE_ROW) {
    const char *key = (const char *)sqlite3_column_text(stmt, 0);
    int type = sqlite3_column_type(stmt, 1);
    int index = key ? nuisance_index(nuisance, key) : -1;
    double value = sqlite3_column_double(stmt, 1);

    if (index < 0 || (type != SQLITE_INTEGER && type != SQLITE_FLOAT) ||
	!isfinite(value))
      goto out_finalize;
    nuisance->values[index] = value;
  }
  if (step == SQLITE_DONE)
    rc = 0;
out_finalize:
  sqlite3_finalize(stmt);
  if (rc)
    fprintf(stderr, "Invalid or unknown Planck nuisance override\n");
  return rc;
}

static const char *const solutions[] = {"lqc", "gr"};

static void json_score(sqlite3_str *json, double score)
{
  if (isfinite(score))
    sqlite3_str_appendf(json, "%!.17g", score);
  else
    sqlite3_str_appendall(json, "null");
}

static FILE *open_planck_data(const char *root, const char *name)
{
  char *path = sqlite3_mprintf("%s/%s", root, name);
  FILE *file = path ? open_data(path) : NULL;

  sqlite3_free(path);
  return file;
}

static void close_product(FILE **files, size_t count)
{
  for (size_t i = 0; i < count; ++i)
    if (files[i])
      fclose(files[i]);
}

static int open_product(const char *root, planck_product_t product,
			FILE **files)
{
  if (product.count > PLIK_FILE_COUNT)
    return 1;
  for (size_t i = 0; i < product.count; ++i) {
    files[i] = open_planck_data(root, product.files[i].path);
    if (!files[i]) {
      fprintf(stderr, "Cannot read PR3 input %s\n", product.files[i].path);
      close_product(files, i);
      return 1;
    }
  }
  return 0;
}

/** Score the selected low-ell channels for both projected solutions. */
static int native_low_scores(const cmb_options_t *options,
			     const planck_release_t *release,
			     const cmb_point_t *const spectra[2],
			     double scores[2][4])
{
  FILE *tt = NULL, *images[SIMALL_FILE_COUNT] = {0};
  if (release->commander.count) {
    tt = open_planck_data(options->planck_root,
			  release->commander.files[0].path);
    if (!tt)
      return 1;
  }
  int bb_only =
      options->planck_low == CMB_LOW_BB || options->planck_low == CMB_LOW_TT_BB;
  if (release->simall.count > (size_t)(SIMALL_FILE_COUNT - bb_only) ||
      open_product(options->planck_root, release->simall, images + bb_only)) {
    if (tt)
      fclose(tt);
    return 1;
  }
  planck_low_t *data =
      planck_low_load_selected(tt, images[SIMALL_EE], images[SIMALL_BB]);
  if (tt)
    fclose(tt);
  close_product(images, SIMALL_FILE_COUNT);
  if (!data) {
    fprintf(stderr, "Cannot load Planck PR3 low-ell data\n");
    return 1;
  }
  size_t count = (size_t)options->lmax + 1;
  int failed =
      planck_low_score(data, spectra[0], count, options->a_planck, scores[0]) ||
      planck_low_score(data, spectra[1], count, options->a_planck, scores[1]);
  planck_low_free(data);
  return failed;
}

static int native_lensing_scores(const cmb_options_t *options,
				 planck_product_t product,
				 const cmb_point_t *const spectra[2],
				 double scores[2][4])
{
  FILE *f[LENS_FILE_COUNT];
  if (product.count != LENS_FILE_COUNT ||
      open_product(options->planck_root, product, f))
    return 1;
  planck_lensing_t *data = (options->planck_lensing == CMB_LENSING_MARGINAL
				? planck_lensing_load_marginal
				: planck_lensing_load)(
      f[LENS_BINS], f[LENS_RESPONSE], f[LENS_OFFSET], f[LENS_OBSERVED],
      f[LENS_PRECISION]);
  close_product(f, product.count);
  if (!data) {
    fprintf(stderr, "Cannot load Planck PR3 lensing data\n");
    return 1;
  }
  size_t count = (size_t)options->lmax + 1;
  int failed = planck_lensing_score(data, spectra[0], count, options->a_planck,
				    &scores[0][2]) ||
	       planck_lensing_score(data, spectra[1], count, options->a_planck,
				    &scores[1][2]);
  planck_lensing_free(data);
  return failed;
}

static int native_lite_scores(const cmb_options_t *options,
			      planck_product_t product,
			      const cmb_point_t *const spectra[2],
			      double scores[2][4])
{
  FILE *f[LITE_FILE_COUNT];
  if (product.count != LITE_FILE_COUNT ||
      open_product(options->planck_root, product, f))
    return 1;
  int polarization = options->planck_plik == CMB_PLIK_LITE_TTTEEE;
  planck_plik_lite_t *data =
      planck_plik_lite_load(f[LITE_MIN], f[LITE_MAX], f[LITE_WEIGHTS],
			    f[LITE_OBSERVED], f[LITE_COVARIANCE], polarization);
  close_product(f, product.count);
  if (!data) {
    fprintf(stderr, "Cannot load Planck PR3 Plik lite data\n");
    return 1;
  }
  size_t count = (size_t)options->lmax + 1;
  int failed = planck_plik_lite_score(data, spectra[0], count,
				      options->a_planck, &scores[0][3]) ||
	       planck_plik_lite_score(data, spectra[1], count,
				      options->a_planck, &scores[1][3]);
  planck_plik_lite_free(data);
  return failed;
}

/* The released check vector appends nuisance parameters to raw C_l. Read
 * only these defaults, then apply explicit calibration last. */
static int plik_parameters(sqlite3 *db, const cmb_options_t *options,
			   FILE *check, Nuisance *nuisance)
{
  int tt = options->planck_plik == CMB_PLIK_TT;
  int spectra = (tt ? 1 : 3) * (CMB_HIGH_MIN_ELL + 1);
  nuisance->count =
      tt ? PLANCK_PLIK_TT_NUISANCE_COUNT : PLANCK_PLIK_NUISANCE_COUNT;
  for (int i = 0; i < nuisance->count; ++i)
    nuisance->names[i] =
	tt ? planck_plik_tt_nuisance_name(i) : planck_plik_nuisance_names[i];
  int axis = spectra + nuisance->count;
  if (planck_fits_image_header(check, 1, &axis) ||
      fseek(check, (long)spectra * 8L, SEEK_CUR) ||
      planck_fits_read_f64(check, nuisance->values, nuisance->count) ||
      nuisance_overrides(db, options->nuisance, nuisance))
    return 1;
  if (options->a_planck_set)
    nuisance->values[nuisance->count - 1] = options->a_planck;
  return 0;
}

static int native_plik_scores(sqlite3 *db, const cmb_options_t *options,
			      planck_product_t product,
			      const cmb_point_t *const spectra[2],
			      Nuisance *nuisance, double scores[2][4])
{
  int tt = options->planck_plik == CMB_PLIK_TT;
  FILE *f[PLIK_FILE_COUNT];
  if (product.count != (tt ? PLIK_TT_FILE_COUNT : PLIK_FILE_COUNT) ||
      open_product(options->planck_root, product, f))
    return 1;
  size_t check = tt ? PLIK_TT_CHECK : PLIK_CHECK;
  planck_plik_t *data = NULL;
  int rc = 1;
  if (plik_parameters(db, options, f[check], nuisance))
    goto out_close;
  const planck_plik_products_t products = {
      .bin_min = f[PLIK_BIN_MIN],
      .bin_max = f[PLIK_BIN_MAX],
      .weights = f[PLIK_WEIGHTS],
      .mixing = f[PLIK_MIXING],
      .mask = f[PLIK_MASK],
      .order = f[PLIK_ORDER],
      .observed = f[PLIK_OBSERVED],
      .precision = f[PLIK_PRECISION],
      .calibration_maps = f[PLIK_CAL_MAPS],
      .calibration_weights = f[PLIK_CAL_WEIGHTS],
      .calibration_pairs = f[PLIK_CAL_PAIRS]};
  const planck_plik_foregrounds_t foregrounds = {
      .cib = f[PLIK_CIB],
      .cib_sz = f[PLIK_CIB_SZ],
      .thermal_sz = f[PLIK_THERMAL_SZ],
      .kinetic_sz = f[PLIK_KINETIC_SZ],
      .dust_tt = f[PLIK_DUST_TT],
      .leakage = f[PLIK_LEAKAGE],
      .noise_ee = tt ? NULL : f[PLIK_NOISE_EE],
      .subpixel = f[tt ? PLIK_TT_SUBPIXEL : PLIK_SUBPIXEL]};
  data = tt ? planck_plik_load_tt(&products) : planck_plik_load(&products);
  if (!data)
    goto out_close;
  for (size_t i = 0; i < 2; ++i) {
    if (i)
      for (size_t k = PLIK_CIB; k < check; ++k)
	if (fseek(f[k], 0, SEEK_SET))
	  goto out_close;
    size_t count = (size_t)options->lmax + 1;
    if (tt ? planck_plik_evaluate_tt(data, &foregrounds, spectra[i], count,
				     nuisance->values, &scores[i][3])
	   : planck_plik_evaluate(data, &foregrounds, spectra[i], count,
				  nuisance->values, &scores[i][3]))
      goto out_close;
  }
  rc = 0;
out_close:
  if (rc)
    fprintf(stderr, "Cannot score Planck PR3 Plik likelihood\n");
  planck_plik_free(data);
  close_product(f, product.count);
  return rc;
}

static char *json_object(sqlite3 *db, const char *text);

static int planck_components(sqlite3 *db, const cmb_options_t *options,
			     const cmb_point_t *const spectra[2],
			     double scores[2][4], Nuisance *nuisance,
			     planck_release_t *release)
{
  cmb_options_t calibrated = *options;
  if (!options->planck_root || options->lmax > CMB_HIGH_MAX_ELL ||
      planck_release_select(options, release) ||
      (options->planck_low && options->lmax < PLANCK_LOW_MAX_MULTIPOLE) ||
      (options->planck_plik && options->lmax < CMB_HIGH_MIN_ELL) ||
      (options->planck_lensing && options->lmax < PLANCK_PR3_LENSING_LMAX))
    return 1;
  if (options->planck_plik == CMB_PLIK_TTTEEE ||
      options->planck_plik == CMB_PLIK_TT) {
    if (native_plik_scores(db, options, release->plik, spectra, nuisance,
			   scores))
      return 1;
    calibrated.a_planck = nuisance->values[nuisance->count - 1];
  } else {
    nuisance->count = 1;
    nuisance->names[0] = "A_planck";
    nuisance->values[0] = options->a_planck;
    if (nuisance_overrides(db, options->nuisance, nuisance))
      return 1;
    if (options->a_planck_set)
      nuisance->values[0] = options->a_planck;
    calibrated.a_planck = nuisance->values[0];
    if (options->planck_plik &&
	native_lite_scores(&calibrated, release->plik, spectra, scores))
      return 1;
  }
  return (options->planck_low &&
	  native_low_scores(&calibrated, release, spectra, scores)) ||
	 (options->planck_lensing &&
	  native_lensing_scores(&calibrated, release->lensing, spectra,
				scores));
}

int cmb_planck_evaluate(const cmb_options_t *options, const cmb_point_t *lqc,
			const cmb_point_t *gr, size_t count,
			cmb_planck_loglike_t out[2])
{
  if (!options || !lqc || !gr || !out || options->lmax < 2 ||
      count <= (size_t)options->lmax ||
      !(options->planck_low || options->planck_lensing || options->planck_plik))
    return 1;
  sqlite3 *db = NULL;
  int rc = 1;
  char *json = NULL;
  double scores[2][4] = {0};
  Nuisance nuisance;
  planck_release_t release;
  const cmb_point_t *spectra[] = {lqc, gr};
  cmb_options_t settings = *options;
  if (!settings.a_planck_set && settings.a_planck == 0.)
    settings.a_planck = 1.;
  if (sqlite3_open(":memory:", &db) != SQLITE_OK)
    goto done;
  json = json_object(db, options->nuisance ? options->nuisance : "{}");
  if (!json)
    goto done;
  settings.nuisance = json;
  if (planck_components(db, &settings, spectra, scores, &nuisance, &release))
    goto done;
  for (size_t i = 0; i < 2; ++i) {
    const double *s = scores[i];
    out[i] = (cmb_planck_loglike_t){s[0], s[1], s[2], s[3],
				    s[0] + s[1] + s[2] + s[3]};
  }
  rc = 0;
done:
  sqlite3_free(json);
  sqlite3_close(db);
  return rc;
}

/** Serialize the selected in-tree likelihood components and their sum. */
static char *native_planck_scores(sqlite3 *db, const cmb_options_t *options,
				  const cmb_point_t *const spectra[2])
{
  static const char *const names[] = {"commander", "simall", "lensing", "plik"};
  double scores[2][4] = {0};
  Nuisance nuisance;
  planck_release_t release;
  if (planck_components(db, options, spectra, scores, &nuisance, &release))
    return NULL;
  const int enabled[] = {release.commander.count > 0, release.simall.count > 0,
			 release.lensing.count > 0, release.plik.count > 0};
  sqlite3_str *json = sqlite3_str_new(db);
  sqlite3_str_appendf(
      json, "{\"likelihood_scope\":\"planck-pr3%s%s%s\",\"fixed_nuisance\":{",
      release.plik_label, release.low_label, release.lensing_label);
  for (int i = 0; i < nuisance.count; ++i)
    sqlite3_str_appendf(json, "%s\"%s\":%!.17g", i ? "," : "",
			nuisance.names[i], nuisance.values[i]);
  sqlite3_str_appendall(json, "},\"log_likelihood\":{");
  for (size_t i = 0; i < 2; ++i) {
    double total = 0.;

    sqlite3_str_appendf(json, "%s\"%s\":{\"components\":{", i ? "," : "",
			solutions[i]);
    const char *separator = "";
    for (size_t j = 0; j < sizeof enabled / sizeof enabled[0]; ++j) {
      if (!enabled[j])
	continue;
      sqlite3_str_appendf(json, "%s\"%s\":", separator, names[j]);
      separator = ",";
      json_score(json, scores[i][j]);
      total += scores[i][j];
    }
    sqlite3_str_appendall(json, "},\"total\":");
    json_score(json, total);
    sqlite3_str_appendall(json, "}");
  }
  sqlite3_str_appendall(json, "}}");
  return sqlite3_str_finish(json);
}

static char *planck_scores(sqlite3 *db, const cmb_options_t *options,
			   const cmb_point_t *const spectra[2])
{
  if (options->planck_low || options->planck_lensing || options->planck_plik)
    return native_planck_scores(db, options, spectra);
  return sqlite3_mprintf("{\"log_likelihood\":null}");
}

static void sha256_hex(const void *data, size_t size,
		       char out[SHA256_HEX_BUFFER])
{
  unsigned char bytes[SHA256_DIGEST_BYTES];
  static const char digits[] = "0123456789abcdef";

  sha256(data, size, bytes);
  for (size_t i = 0; i < sizeof bytes; ++i) {
    out[2 * i] = digits[bytes[i] >> 4];
    out[2 * i + 1] = digits[bytes[i] & 15];
  }
  out[SHA256_HEX_LENGTH] = 0;
}

static int result_hash(const char *scores, const cmb_point_t *spectra,
		       size_t rows, char out[SHA256_HEX_BUFFER])
{
  /* Hash paired raw FP64 rows in the supported x86-64 layout. */
  _Static_assert(sizeof(cmb_point_t) == 5 * sizeof(double), "CMB row ABI");
  size_t n = strlen(scores) + 1, bytes = rows * sizeof *spectra;
  unsigned char *data = malloc(n + bytes);

  if (!data)
    return 1;
  memcpy(data, scores, n);
  memcpy(data + n, spectra, bytes);
  sha256_hex(data, n + bytes, out);
  free(data);
  return 0;
}

static int bind_text(sqlite3_stmt *stmt, int index, const char *value)
{
  return sqlite3_bind_text(stmt, index, value, -1, SQLITE_STATIC) != SQLITE_OK;
}

static char *json_object(sqlite3 *db, const char *text)
{
  sqlite3_stmt *stmt = NULL;
  char *result = NULL;

  if (sqlite3_prepare_v2(
	  db, "SELECT json(?) WHERE json_valid(?) AND json_type(?)='object'",
	  -1, &stmt, NULL) == SQLITE_OK &&
      !bind_text(stmt, 1, text) && !bind_text(stmt, 2, text) &&
      !bind_text(stmt, 3, text) && sqlite3_step(stmt) == SQLITE_ROW)
    result = sqlite3_mprintf("%s", sqlite3_column_text(stmt, 0));
  sqlite3_finalize(stmt);
  return result;
}

/* Parse a saved --points record with the JSON reader already used by the
 * CMB store. Require numeric, finite raw spectra, including signed TE, and
 * consecutive multipoles in each solution. Ignore the run summary, previous
 * scores and optional cross spectra so files can be replayed as emitted. */
static int read_cmb_record(sqlite3_stmt *stmt, const char *line,
			   cmb_point_t *rows[2], int next[2])
{
  static const char *const keys[] = {"event", "solution", "ell", "tt",
				     "ee",    "bb",	  "te",	 "phi_phi"};
  unsigned seen = 0;
  double value[5];
  int step, which = -1, point = 0, metadata = 0;
  sqlite3_int64 ell = 0;
  if (sqlite3_reset(stmt) != SQLITE_OK ||
      sqlite3_bind_text(stmt, 1, line, -1, SQLITE_TRANSIENT) != SQLITE_OK)
    return 1;
  while ((step = sqlite3_step(stmt)) == SQLITE_ROW) {
    const char *key = (const char *)sqlite3_column_text(stmt, 0);
    const char *type = (const char *)sqlite3_column_text(stmt, 2);
    if (!key || !type)
      return 1;
    if (!strcmp(key, "likelihood_scope"))
      metadata = 1;
    size_t i = 0;
    while (i < sizeof keys / sizeof keys[0] && strcmp(key, keys[i]))
      ++i;
    if (i == sizeof keys / sizeof keys[0])
      continue;
    if (seen & (1u << i))
      return 1;
    seen |= 1u << i;
    if (i < 2) {
      const char *text = (const char *)sqlite3_column_text(stmt, 1);
      if (!text || strcmp(type, "text") ||
	  strlen(text) != (size_t)sqlite3_column_bytes(stmt, 1))
	return 1;
      if (i == 0) {
	point = !strcmp(text, "cmb_point");
	metadata =
	    !strcmp(text, "cmb_c_scalar") || !strcmp(text, "cmb_prediction") ||
	    !strcmp(text, "cmb_lens_cross") || !strcmp(text, "cmb_vectors");
      } else {
	for (int j = 0; j < 2; ++j)
	  if (!strcmp(text, solutions[j]))
	    which = j;
      }
    } else if (i == 2) {
      if (strcmp(type, "integer"))
	return 1;
      ell = sqlite3_column_int64(stmt, 1);
    } else {
      if (strcmp(type, "integer") && strcmp(type, "real"))
	return 1;
      value[i - 3] = sqlite3_column_double(stmt, 1);
      if (!isfinite(value[i - 3]))
	return 1;
    }
  }
  if (step != SQLITE_DONE)
    return 1;
  if (!point)
    return !metadata;
  if (seen != (1u << (sizeof keys / sizeof keys[0])) - 1 || which < 0 ||
      ell != next[which] || ell > CMB_HIGH_MAX_ELL)
    return 1;
  rows[which][next[which]++] =
      (cmb_point_t){value[0], value[1], value[2], value[3], value[4]};
  return 0;
}

int cmb_print_planck_file(const cmb_options_t *options, const char *path)
{
  if (!path || !options ||
      !(options->planck_low || options->planck_lensing || options->planck_plik))
    return 1;
  enum { capacity = CMB_HIGH_MAX_ELL + 1 };
  FILE *fp = open_data(path);
  sqlite3 *db = NULL;
  sqlite3_stmt *stmt = NULL;
  char *scores = NULL, *json = NULL;
  char *line = malloc(CLI_FILE_READ_MAX + 1);
  cmb_point_t *points = calloc(2 * capacity, sizeof *points);
  int rc = 1, next[] = {2, 2};
  size_t number = 0;
  if (!fp || !line || !points || sqlite3_open(":memory:", &db) != SQLITE_OK ||
      sqlite3_prepare_v2(db,
			 "SELECT key, atom, type FROM json_each(?1) "
			 "WHERE json_type(?1)='object'",
			 -1, &stmt, NULL) != SQLITE_OK)
    goto done;
  cmb_point_t *rows[] = {points, points + capacity};
  while (fgets(line, CLI_FILE_READ_MAX + 1, fp)) {
    ++number;
    const char *record = line;
    if (number == 1 && !strncmp(record, "\xef\xbb\xbf", 3))
      record += 3;
    if (strspn(record, " \t\r\n") == strlen(record))
      continue;
    if ((!strchr(record, '\n') && !feof(fp)) ||
	read_cmb_record(stmt, record, rows, next)) {
      fprintf(stderr, "Invalid CMB spectrum record at line %zu\n", number);
      goto done;
    }
  }
  if (ferror(fp) || next[0] != next[1] || next[0] <= 2)
    goto done;
  cmb_options_t settings = *options;
  settings.lmax = next[0] - 1;
  json = json_object(db, options->nuisance ? options->nuisance : "{}");
  if (!json)
    goto done;
  settings.nuisance = json;
  const cmb_point_t *spectra[] = {rows[0], rows[1]};
  scores = native_planck_scores(db, &settings, spectra);
  if (!scores)
    goto done;
  rc = puts(scores) == EOF || fflush(stdout) || ferror(stdout);
done:
  if (rc)
    fprintf(stderr,
	    "Cannot score %s. Expected paired --points JSONL through "
	    "the last multipole of each selected product.\n",
	    path);
  sqlite3_free(scores);
  sqlite3_free(json);
  sqlite3_finalize(stmt);
  sqlite3_close(db);
  if (fp)
    fclose(fp);
  free(line);
  free(points);
  return rc;
}

/** Canonical record of the scalar condition used for a C prediction. */
static char *scalar_initial_json(const camb_scalar_initial_condition_t *initial)
{
  if (!initial)
    return sqlite3_mprintf("%d", CAMB_ADIABATIC);
  if (!initial->weights) {
    if (initial->mode < CAMB_ADIABATIC ||
	initial->mode >= CAMB_SCALAR_INITIAL_COUNT)
      return NULL;
    return sqlite3_mprintf("%d", initial->mode);
  }
  const double *w = initial->weights;
  for (size_t i = 0; i < CAMB_SCALAR_INITIAL_COUNT; ++i)
    if (!isfinite(w[i]))
      return NULL;
  return sqlite3_mprintf("[%!.17g,%!.17g,%!.17g,%!.17g,%!.17g]", w[0], w[1],
			 w[2], w[3], w[4]);
}

static char *configuration_json(const char *source_run,
				const derived_primordial_t *primordial,
				const cmb_options_t *options)
{
  const cmb_cosmology_t *c = &options->cosmology;
  char source_run_sha256[SHA256_HEX_BUFFER];

  sha256_hex(source_run, strlen(source_run), source_run_sha256);

  const cmb_c_projection_t *projection = options->c_projection;
  char *numerics = NULL;
  double alens = projection && projection->lensing_amplitude_set
		     ? projection->lensing_amplitude
		     : 1.;
  if (projection) {
    const camb_exp_reionization_t *profile = exponential_profile(options);
    const camb_helium_reionization_t *helium = options->helium_reionization;
    char nonlinear_sha[SHA256_HEX_BUFFER] = "";
    if (projection->external_nonlinear)
      camb_external_nonlinear_digest(projection->external_nonlinear,
				     nonlinear_sha);
    char *initial = scalar_initial_json(options->scalar_initial);
    if (!initial)
      return NULL;
    numerics = sqlite3_mprintf(
	"\"k_min_mpc_inv\":%!.17g,\"k_max_mpc_inv\":%!.17g,\"k_nodes\":%d,"
	"\"acoustic_grid\":%d,\"limber_phi_lmin\":%d,\"lens_template\":%d,"
	"\"full_radiation\":%d,\"lens_lmax\":%d,\"tensors\":%d,\"halofit\":%d,"
	"\"log_agn_"
	"temperature\":%!.17g,\"hmcode_baryon_concentration\":%!.17g,\"hmcode_"
	"baryon_eta\":%!.17g,\"hmcode_baryon_eta_set\":%d,"
	"\"halofit_min_kh\":%!.17g,\"halofit_min_kh_set\":%d,\"alens\":%!.17g,"
	"\"w0\":%!.17g,\"wa\":%!.17g,\"exponential_reionization\":%d,"
	"\"reionization_complete_z\":%!.17g,\"reionization_power\":%!.17g,"
	"\"reionization_smoothing_width\":%!.17g,"
	"\"tanh_reionization_width\":%!.17g,"
	"\"fixed_reionization_redshift\":%!.17g,"
	"\"reionization_fraction\":%!.17g,"
	"\"helium_second_reionization\":%d,"
	"\"helium_reionization_z\":%!.17g,\"helium_reionization_width\":%!.17g,"
	"\"helium_reionization_start_z\":%!.17g,"
	"\"external_nonlinear_grid_sha256\":\"%s\",\"scalar_initial\":%s,",
	projection->k_min, projection->k_max, (int)projection->k_count,
	projection->acoustic_grid, (int)projection->limber_phi_lmin,
	projection->lens_template, projection->full_radiation,
	projection->lens_lmax, projection->tensors, projection->halofit,
	projection->feedback.log_agn_temperature,
	projection->feedback.baryon_concentration,
	projection->feedback.baryon_eta, projection->feedback.baryon_eta_set,
	projection->feedback.min_kh, projection->feedback.min_kh_set, alens,
	projection->w0, projection->wa, profile != NULL,
	profile ? profile->completion_redshift : 0.,
	profile ? profile->power : 0., profile ? profile->smoothing_width : 0.,
	options->tanh_reionization_width, options->fixed_reionization_redshift,
	options->reionization_fraction ? *options->reionization_fraction : -1.,
	!options->omit_helium_second, helium ? helium->redshift : 0.,
	helium ? helium->width : 0., helium ? helium->start_redshift : 0.,
	nonlinear_sha, initial);
    sqlite3_free(initial);
    if (!numerics)
      return NULL;
  }
  char *configuration = sqlite3_mprintf(
      "{\"backend\":\"%s\",%s"
      "\"source_sha256\":\"%s\",\"source_run_sha256\":\"%s\","
      "\"primordial_sha256\":\"%s\",\"planck_sha256\":\"%s\","
      "\"planck_low\":%d,\"planck_lensing\":%d,\"planck_"
      "plik\":%d,\"a_planck_set\":%d,\"A_"
      "planck\":%!.17g,"
      "\"lmax\":%d,\"accuracy\":%!.17g,"
      "\"cosmology\":{\"H0\":%!.17g,\"ombh2\":%!.17g,"
      "\"omch2\":%!.17g,\"tau\":%!.17g,\"mnu\":%!.17g,"
      "\"nnu\":%!.17g,\"YHe\":%!.17g,\"TCMB\":%!.17g,\"omk\":%!.17g},"
      "\"nuisance_overrides\":%s}",
      "c-camb-1.6.6-scalar-v1", numerics ? numerics : "",
      provenance_build_source(), source_run_sha256, primordial->record_sha256,
      options->planck_sha256, options->planck_low, options->planck_lensing,
      options->planck_plik, options->a_planck_set, options->a_planck,
      options->lmax, c->accuracy, c->hubble, c->omega_b, c->omega_c, c->tau,
      c->sum_mnu, c->neff, c->helium_y, c->temperature, projection->omk,
      options->nuisance);
  sqlite3_free(numerics);
  return configuration;
}

static int load_spectra(sqlite3 *db, const char *id, int lmax,
			cmb_point_t *rows)
{
  sqlite3_stmt *stmt = NULL;
  int rc = 1;

  if (sqlite3_prepare_v2(
	  db,
	  "SELECT solution,ell,tt,ee,bb,te,phi_phi FROM cmb_spectra "
	  "WHERE prediction_sha256=? ORDER BY solution DESC,ell",
	  -1, &stmt, NULL) != SQLITE_OK ||
      bind_text(stmt, 1, id))
    goto out_finalize;
  for (int solution = 0; solution < 2; ++solution) {
    for (int ell = 2; ell <= lmax; ++ell) {
      const unsigned char *name;
      if (sqlite3_step(stmt) != SQLITE_ROW)
	goto out_finalize;
      name = sqlite3_column_text(stmt, 0);
      if (!name || strcmp((const char *)name, solutions[solution]) ||
	  sqlite3_column_int(stmt, 1) != ell)
	goto out_finalize;
      *rows++ = (cmb_point_t){
	  sqlite3_column_double(stmt, 2), sqlite3_column_double(stmt, 3),
	  sqlite3_column_double(stmt, 4), sqlite3_column_double(stmt, 5),
	  sqlite3_column_double(stmt, 6),
      };
    }
  }
  rc = sqlite3_step(stmt) != SQLITE_DONE;
out_finalize:
  sqlite3_finalize(stmt);
  return rc;
}

/* Return 0 for an empty cache, 1 for a matching result, -1 on failure. */
static int load_prediction(sqlite3 *db, const char *id,
			   const char *configuration, int lmax,
			   cmb_point_t *rows, char **scores)
{
  sqlite3_stmt *stmt = NULL;
  const unsigned char *config, *score, *digest;
  char hash[SHA256_HEX_BUFFER];
  int rc = -1, step;

  if (sqlite3_prepare_v2(db,
			 "SELECT 1 FROM sqlite_master WHERE "
			 "type='table' AND name='cmb_predictions'",
			 -1, &stmt, NULL) != SQLITE_OK)
    goto out_finalize;
  step = sqlite3_step(stmt);
  sqlite3_finalize(stmt);
  stmt = NULL;
  if (step == SQLITE_DONE)
    return 0;
  if (step != SQLITE_ROW ||
      sqlite3_prepare_v2(
	  db,
	  "SELECT configuration_json,likelihood_json,"
	  "result_sha256 FROM cmb_predictions WHERE prediction_sha256=?",
	  -1, &stmt, NULL) != SQLITE_OK ||
      bind_text(stmt, 1, id))
    goto out_finalize;
  step = sqlite3_step(stmt);
  if (step == SQLITE_DONE) {
    rc = 0;
    goto out_finalize;
  }
  if (step != SQLITE_ROW)
    goto out_finalize;
  config = sqlite3_column_text(stmt, 0);
  score = sqlite3_column_text(stmt, 1);
  digest = sqlite3_column_text(stmt, 2);
  if (!config || !score || !digest ||
      strcmp((const char *)config, configuration) ||
      load_spectra(db, id, lmax, rows) ||
      result_hash((const char *)score, rows, (size_t)(lmax - 1) * 2, hash) ||
      strcmp((const char *)digest, hash))
    goto out_finalize;
  *scores = sqlite3_mprintf("%s", score);
  if (*scores)
    rc = 1;
out_finalize:
  sqlite3_finalize(stmt);
  return rc;
}

static int insert_spectra(sqlite3 *db, const char *id, int lmax,
			  const cmb_point_t *rows)
{
  sqlite3_stmt *stmt = NULL;
  int rc = 1;

  if (sqlite3_prepare_v2(db, "INSERT INTO cmb_spectra VALUES(?,?,?,?,?,?,?,?)",
			 -1, &stmt, NULL) != SQLITE_OK ||
      bind_text(stmt, 1, id))
    goto out_finalize;
  for (int solution = 0; solution < 2; ++solution) {
    if (bind_text(stmt, 2, solutions[solution]))
      goto out_finalize;
    for (int ell = 2; ell <= lmax; ++ell, ++rows) {
      if (sqlite3_bind_int(stmt, 3, ell) != SQLITE_OK ||
	  sqlite3_bind_double(stmt, 4, rows->tt) != SQLITE_OK ||
	  sqlite3_bind_double(stmt, 5, rows->ee) != SQLITE_OK ||
	  sqlite3_bind_double(stmt, 6, rows->bb) != SQLITE_OK ||
	  sqlite3_bind_double(stmt, 7, rows->te) != SQLITE_OK ||
	  sqlite3_bind_double(stmt, 8, rows->phi_phi) != SQLITE_OK ||
	  sqlite3_step(stmt) != SQLITE_DONE || sqlite3_reset(stmt) != SQLITE_OK)
	goto out_finalize;
    }
  }
  rc = 0;
out_finalize:
  sqlite3_finalize(stmt);
  return rc;
}

static int save_prediction(sqlite3 *db, const char *id, const char *source_run,
			   const char *primordial_name,
			   const char *configuration, const char *scores,
			   int lmax, const cmb_point_t *rows)
{
  sqlite3_stmt *stmt = NULL;
  char hash[SHA256_HEX_BUFFER];
  int rc = 1;

  if (result_hash(scores, rows, (size_t)(lmax - 1) * 2, hash) ||
      sqlite3_exec(db, "BEGIN IMMEDIATE", NULL, NULL, NULL) != SQLITE_OK)
    return 1;
  if (sqlite3_exec(db, CMB_SCHEMA_SQL, NULL, NULL, NULL) == SQLITE_OK &&
      sqlite3_prepare_v2(
	  db,
	  "INSERT INTO cmb_predictions("
	  "prediction_sha256,source_run,primordial_name,configuration_"
	  "json,"
	  "likelihood_json,result_sha256) VALUES(?,?,?,?,?,?)",
	  -1, &stmt, NULL) == SQLITE_OK &&
      !bind_text(stmt, 1, id) && !bind_text(stmt, 2, source_run) &&
      !bind_text(stmt, 3, primordial_name) &&
      !bind_text(stmt, 4, configuration) && !bind_text(stmt, 5, scores) &&
      !bind_text(stmt, 6, hash) && sqlite3_step(stmt) == SQLITE_DONE &&
      !insert_spectra(db, id, lmax, rows))
    rc = 0;
  sqlite3_finalize(stmt);
  if (!rc && sqlite3_exec(db, "COMMIT", NULL, NULL, NULL) == SQLITE_OK)
    return 0;
  fprintf(stderr, "Cannot save CMB prediction: %s\n", sqlite3_errmsg(db));
  sqlite3_exec(db, "ROLLBACK", NULL, NULL, NULL);
  return 1;
}

static int print_cmb_points(int lmax, const cmb_point_t *lqc,
			    const cmb_point_t *gr)
{
  const cmb_point_t *spectra[] = {lqc, gr};

  for (int solution = 0; solution < 2; ++solution) {
    const cmb_point_t *rows = spectra[solution];

    for (int ell = 2; ell <= lmax; ++ell, ++rows) {
      char *json =
	  sqlite3_mprintf("{\"event\":\"cmb_point\",\"solution\":\"%s\","
			  "\"ell\":%d,"
			  "\"tt\":%!.17g,\"ee\":%!.17g,\"bb\":%!.17g,"
			  "\"te\":%!.17g,\"phi_phi\":%!.17g}",
			  solutions[solution], ell, rows->tt, rows->ee,
			  rows->bb, rows->te, rows->phi_phi);
      if (!json)
	return 1;
      puts(json);
      sqlite3_free(json);
    }
  }
  return fflush(stdout) || ferror(stdout);
}

static int print_prediction(const char *id, const char *scores, int lmax,
			    const cmb_point_t *rows, int print_points)
{
  printf("{\"event\":\"cmb_prediction\",\"prediction_sha256\":\"%s\","
	 "\"rows\":%d,%s\n",
	 id, 2 * (lmax - 1), scores + 1);
  if (!print_points)
    return fflush(stdout) || ferror(stdout);
  return print_cmb_points(lmax, rows, rows + lmax - 1);
}

/** Populate an inclusive logarithmic grid of physical wavenumbers in Mpc^-1. */
static void cmb_log_k_grid(double k_min, double k_max, size_t count, double *k)
{
  double log_min = log(k_min), span = log(k_max) - log_min;

  for (size_t i = 0; i < count; ++i)
    k[i] = i == 0	    ? k_min
	   : i + 1 == count ? k_max
			    : exp(log_min + span * (double)i / (count - 1));
}

/* Use approximately uniform spacing in the Bessel phase k*chi_star
 * across the acoustic peaks. Logarithmic wings resolve large scales and
 * retain the short-wavelength lensing tail without extending that fine
 * phase spacing indefinitely. The mapping is independent of node count
 * so that doubling the number of intervals preserves all coarse nodes. */
static int acoustic_k_grid(double k_min, double k_max, size_t count,
			   double distance, int lmax, double *k)
{
  if (!(distance > 0.) || !isfinite(distance))
    return 1;
  const cmb_projection_policy_t *grid = &policy_constants.cmb_projection;
  double lower = fmin(k_max, fmax(k_min, grid->linear_start_phase / distance));
  double upper =
      fmax(lower, fmin(k_max, grid->linear_end_factor * lmax / distance));
  double left = grid->low_log_weight * log(lower / k_min);
  double middle = distance * (upper - lower);
  double right = grid->high_log_weight * log(k_max / upper);
  k[0] = k_min;
  for (size_t i = 1; i + 1 < count; ++i) {
    double phase = (left + middle + right) * ((double)i / (count - 1));
    if (phase < left)
      k[i] = k_min * exp(phase / grid->low_log_weight);
    else if (phase < left + middle)
      k[i] = lower + (phase - left) / distance;
    else
      k[i] = upper * exp((phase - left - middle) / grid->high_log_weight);
  }
  k[count - 1] = k_max;
  return 0;
}

/** Interpolate the supplied primordial spectra on a physical wavenumber grid. */
static int sample_primordial_grid(const derived_primordial_t *primordial,
				  size_t count, const double *k,
				  transfer_power_t *power, int tensors)
{
  const spectrum_point_t *rows = primordial->rows;
  size_t n = (size_t)primordial->node_count;
  double *values;
  size_t columns = tensors ? 5 : 3;
  camb_power_table_t *tables[4] = {0};
  int rc = 1;

  if (k[0] < rows[0].k || k[count - 1] > rows[n - 1].k ||
      n > SIZE_MAX / columns / sizeof *values)
    return 1;
  values = malloc(columns * n * sizeof *values);
  if (!values)
    return 1;
  for (size_t i = 0; i < n; ++i) {
    values[i] = rows[i].k;
    values[n + i] = rows[i].scalar;
    values[2 * n + i] = rows[i].gr_scalar;
    if (tensors) {
      values[3 * n + i] = rows[i].tensor;
      values[4 * n + i] = rows[i].gr_tensor;
    }
  }
  for (size_t i = 0; i + 1 < columns; ++i) {
    tables[i] = camb_power_table_create(values, values + (i + 1) * n, n, 0);
    if (!tables[i])
      goto out_free;
  }
  for (size_t i = 0; i < count; ++i) {
    power[i] = (transfer_power_t){0};
    if ((i && k[i] <= k[i - 1]) ||
	camb_power_table_value(tables[0], k[i], &power[i].scalar) ||
	camb_power_table_value(tables[1], k[i], &power[i].gr_scalar) ||
	(tensors &&
	 (camb_power_table_value(tables[2], k[i], &power[i].tensor) ||
	  camb_power_table_value(tables[3], k[i], &power[i].gr_tensor))))
      goto out_free;
  }
  rc = 0;
out_free:
  for (size_t i = 0; i + 1 < columns; ++i)
    camb_power_table_free(tables[i]);
  free(values);
  return rc;
}

static int c_scalar_grid(const derived_primordial_t *primordial, double k_min,
			 double k_max, size_t count, double *k,
			 transfer_power_t *power, int tensors)
{
  cmb_log_k_grid(k_min, k_max, count, k);
  return sample_primordial_grid(primordial, count, k, power, tensors);
}

static void add_angular_power(cmb_point_t *row, const angular_power_t *p,
			      double scale)
{
  row->tt += p->tt * scale;
  row->ee += p->ee * scale;
  row->bb += p->bb * scale;
  row->te += p->te * scale;
}

static int add_c_tensors(const cmb_cosmology_t *cosmology,
			 const cmb_history_t *history, const double *k,
			 const transfer_power_t *power, size_t k_count,
			 int lmax, cmb_point_t *lqc, cmb_point_t *gr)
{
  size_t count = (size_t)lmax - 1;
  int *ells = malloc(count * sizeof *ells);
  angular_result_t *spectra = malloc(count * sizeof *spectra);
  double scale =
      cosmology->temperature * accepted_constants.units.microkelvin_per_kelvin;
  int rc = 1;

  if (!ells || !spectra)
    goto out_free;
  scale *= scale;
  for (size_t i = 0; i < count; ++i)
    ells[i] = (int)i + 2;
  if (camb_tensor_spectra(cosmology, history, ells, count, k, power, k_count,
			  1. / cosmology->accuracy, spectra))
    goto out_free;
  for (size_t i = 0; i < count; ++i) {
    add_angular_power(lqc + ells[i], &spectra[i].lqc_cl, scale);
    add_angular_power(gr + ells[i], &spectra[i].gr_cl, scale);
  }
  rc = 0;
out_free:
  free(spectra);
  free(ells);
  return rc;
}

/* CAMB samples uniformly in redshift, including today. */
static int c_scalar_nonlinear_epochs(const cmb_history_t *history,
				     double accuracy, size_t *epochs,
				     size_t count)
{
  double maximum_redshift =
      accuracy >= policy_constants.cmb_history.nonlinear_high_accuracy_boost
	  ? policy_constants.cmb_history.nonlinear_high_accuracy_redshift
	  : policy_constants.cmb_history.nonlinear_start_redshift;
  size_t node = 0;

  if (count < 2 || count > history->count)
    return 1;
  for (size_t j = 0; j + 1 < count; ++j) {
    double redshift = maximum_redshift * (count - 1 - j) / count;
    double target = equation_scale_factor(redshift);
    size_t last_available = history->count - (count - j);

    while (node < last_available &&
	   fabs(history->background[node + 1].a - target) <
	       fabs(history->background[node].a - target))
      ++node;
    epochs[j] = node++;
  }
  epochs[count - 1] = history->count - 1;
  return 0;
}

/** Evaluate the analytic primordial spectrum at each physical wavenumber. */
static int sample_power_law_grid(const camb_initial_power_law_t *power_law,
				 size_t k_count, const double *k,
				 transfer_power_t *power)
{
  for (size_t i = 0; i < k_count; ++i) {
    double tensor;
    power[i] = (transfer_power_t){0};
    if (camb_initial_power_law(power_law, k[i], &power[i].scalar, &tensor))
      return 1;
    power[i].gr_scalar = power[i].scalar;
    power[i].tensor = power[i].gr_tensor = tensor;
  }

  return 0;
}

static int power_law_grid(const camb_initial_power_law_t *power_law,
			  double k_min, double k_max, size_t k_count, double *k,
			  transfer_power_t *power)
{
  cmb_log_k_grid(k_min, k_max, k_count, k);
  return sample_power_law_grid(power_law, k_count, k, power);
}

/** Find the full closed eigenmode range whose physical k lies in the band. */
static size_t closed_mode_range(double curvature, double k_min, double k_max,
				double eigenvalue_shift, int lmax,
				double *first_mode)
{
  double inverse_radius = sqrt(curvature);
  double offset = sqrt(eigenvalue_shift);
  double first = fmax(3., ceil(hypot(k_min / inverse_radius, offset)));
  double last = floor(hypot(k_max / inverse_radius, offset));
  double count = last - first + 1.;

  if (!(count >= 3. && count <= ANGULAR_GRID_MAX_NODES) || last <= lmax ||
      last >= 1. / DBL_EPSILON)
    return 0;
  *first_mode = first;
  return (size_t)count;
}

/** Sample tensor power on its own physical band, with k^2 = q^2 - 3K. */
static int add_curved_c_tensors(const cmb_options_t *options,
				const derived_primordial_t *primordial,
				const cmb_history_t *history, cmb_point_t *rows,
				cmb_point_t *gr)
{
  const cmb_c_projection_t *projection = options->c_projection;
  const camb_initial_power_law_t *power_law = projection->power_law;
  double curvature = history->spatial_curvature;
  double k_min = projection->k_min, k_max = projection->k_max;
  double first_mode = 0., q_min = 0., q_max = 0.;
  size_t count = projection->k_count;
  int rc = 1;

  if (curvature > 0.) {
    count = closed_mode_range(curvature, k_min, k_max, 3., options->lmax,
			      &first_mode);
    if (!count)
      return 1;
  } else {
    const double camb_minimum_q_eta = .1;
    double cutoff = sqrt(-3. * curvature);
    double today = history->background[history->count - 1].eta;

    if (k_max <= cutoff)
      return 1;
    q_min = camb_minimum_q_eta / (today * options->cosmology.accuracy);
    if (k_min > cutoff)
      q_min = fmax(q_min, sqrt(k_min - cutoff) * sqrt(k_min + cutoff));
    q_max = sqrt(k_max - cutoff) * sqrt(k_max + cutoff);
    if (!(q_max > q_min))
      return 1;
  }
  double *k = malloc(count * sizeof *k);
  transfer_power_t *power = malloc(count * sizeof *power);
  if (!k || !power)
    goto out_free;
  if (curvature > 0.) {
    for (size_t i = 0; i < count; ++i) {
      double nu = first_mode + (double)i;

      k[i] = sqrt(curvature) * sqrt(nu * nu - 3.);
    }
  } else {
    cmb_log_k_grid(q_min, q_max, count, k);
    double cutoff = sqrt(-3. * curvature);
    for (size_t i = 0; i < count; ++i)
      k[i] = fmin(k_max, fmax(k_min, hypot(k[i], cutoff)));
  }
  if (power_law) {
    camb_initial_power_law_t curved = *power_law;

    curved.curvature = curvature;
    if (sample_power_law_grid(&curved, count, k, power))
      goto out_free;
  } else if (sample_primordial_grid(primordial, count, k, power, 1)) {
    goto out_free;
  }
  rc = add_c_tensors(&options->cosmology, history, k, power, count,
		     options->lmax, rows, gr);
out_free:
  free(power);
  free(k);
  return rc;
}

/** Include the Gaussian window through eight standard deviations. */
static void line_window_range(const cmb_history_t *history,
			      const camb_gaussian_window_t *window,
			      size_t *first, size_t *last)
{
  double center = equation_scale_factor(window->redshift);
  *first = 0;
  while (*first + 1 < history->count &&
	 history->background[*first + 1].a < center - 8. * window->sigma)
    ++*first;
  *last = *first;
  while (*last + 1 < history->count &&
	 history->background[*last].a < center + 8. * window->sigma)
    ++*last;
}

/** Build the shared history used by the standalone spectra solvers. */
static int cmb_spectra_history(const cmb_options_t *options, double omk,
			       double w0, double wa, cmb_history_t *out)
{
  size_t count = policy_constants.cmb_history.standard_node_count;
  size_t prefix = policy_constants.cmb_history.early_prefix_count;
  double initial_a = policy_constants.cmb_history.minimum_initial_a;
  return camb_cmb_history_build_reionization(
      &options->cosmology, omk, w0, wa, count, initial_a, prefix,
      exponential_profile(options), options->tanh_reionization_width,
      options->fixed_reionization_redshift, options->omit_helium_second,
      options->helium_reionization, options->reionization_fraction, out);
}

int cmb_print_21cm(const cmb_options_t *options,
		   const derived_primordial_t *primordial,
		   const camb_initial_power_law_t *power_law,
		   const camb_gaussian_window_t *line,
		   const camb_gaussian_window_t *other, double k_min,
		   double k_max, size_t k_count, double w0, double wa,
		   unsigned line_terms)
{
  cmb_history_t history = {0};
  int rc = 1;
  if (!options || !line || (power_law && primordial) ||
      (!power_law &&
       (!primordial || !primordial->rows || primordial->node_count < 2)) ||
      !(line->redshift > 0.) || !(line->sigma > 0.) ||
      (other && (!(other->redshift > 0.) || !(other->sigma > 0.))) ||
      !(k_min > 0. && k_min < k_max) || !isfinite(k_max) || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES || options->lmax < 2 ||
      options->lmax > ANGULAR_GRID_MAX_ELL)
    return 1;
  size_t count = (size_t)options->lmax - 1;
  double *k = malloc(k_count * sizeof *k);
  transfer_power_t *power = malloc(k_count * sizeof *power);
  int *ells = malloc(count * sizeof *ells);
  camb_21cm_angular_power_t *spectra = malloc(count * sizeof *spectra);
  if (!k || !power || !ells || !spectra)
    goto out;
  for (size_t i = 0; i < count; ++i)
    ells[i] = (int)i + 2;
  if ((power_law
	   ? power_law_grid(power_law, k_min, k_max, k_count, k, power)
	   : c_scalar_grid(primordial, k_min, k_max, k_count, k, power, 0)) ||
      cmb_spectra_history(options, 0., w0, wa, &history))
    goto out;

  size_t first, last;
  line_window_range(&history, line, &first, &last);
  double step_scale = 1. / options->cosmology.accuracy;
  size_t other_first = 0, other_last = 0;
  if (other)
    line_window_range(&history, other, &other_first, &other_last);
  if (camb_21cm_gaussian_spectra_initial(
	  &options->cosmology, &history, line, first, last, other, other_first,
	  other_last, ells, count, k, power, k_count, step_scale, line_terms,
	  options->scalar_initial, spectra))
    goto out;
  const int fractional = (line_terms & CAMB_21CM_FRACTIONAL_POWER) != 0;
  const int polarized = (line_terms & CAMB_21CM_REIONIZATION_POLARIZATION) != 0;
  const char *unit = fractional ? "fractional" : "mk2";
  for (size_t i = 0; i < count; ++i) {
    const camb_21cm_angular_power_t *row = spectra + i;
    double lqc = fractional ? row->lqc_cl_fractional : row->lqc_cl_mk2;
    double gr = fractional ? row->gr_cl_fractional : row->gr_cl_mk2;
    char *json;
    if (polarized) {
      double lqc_ee = fractional ? row->ee_fractional : row->ee_mk2;
      double gr_ee = fractional ? row->gr_ee_fractional : row->gr_ee_mk2;
      double lqc_te = fractional ? row->te_fractional : row->te_mk2;
      double gr_te = fractional ? row->gr_te_fractional : row->gr_te_mk2;
      json =
	  sqlite3_mprintf("{\"event\":\"cmb_21cm\",\"ell\":%d,\"lqc_cl_%s\":%"
			  "!.17g,\"gr_cl_%s\":%!.17g,"
			  "\"lqc_ee_%s\":%!.17g,\"gr_ee_%s\":%!.17g,"
			  "\"lqc_te_%s\":%!.17g,\"gr_te_%s\":%!.17g}",
			  ells[i], unit, lqc, unit, gr, unit, lqc_ee, unit,
			  gr_ee, unit, lqc_te, unit, gr_te);
    } else {
      json = sqlite3_mprintf(
	  "{\"event\":\"%s\",\"ell\":%d,\"lqc_cl_%s\":%!.17g,"
	  "\"gr_cl_%s\":%!.17g}",
	  other ? "cmb_21cm_cross" : "cmb_21cm", ells[i], unit, lqc, unit, gr);
    }
    if (!json)
      goto out;
    puts(json);
    sqlite3_free(json);
  }
  rc = 0;
out:
  if (rc)
    fputs("Unable to compute 21 cm spectra on the requested window "
	  "and k grid\n",
	  stderr);
  free(spectra);
  free(ells);
  free(power);
  free(k);
  cmb_history_release(&history);
  return rc;
}

int cmb_print_windows(const cmb_options_t *options,
		      const derived_primordial_t *primordial,
		      const camb_initial_power_law_t *power_law,
		      const camb_source_window_t *counts,
		      const camb_source_window_t *lensing,
		      const camb_count_terms_t *terms, double k_min,
		      double k_max, size_t k_count, double w0, double wa)
{
  cmb_history_t history = {0};
  double *k = NULL;
  transfer_power_t *power = NULL;
  int *ells = NULL;
  camb_window_spectrum_t *spectra = NULL;
  int rc = 1;

  if (!options || !counts || !lensing || (power_law && primordial) ||
      (!power_law &&
       (!primordial || !primordial->rows || primordial->node_count < 2)) ||
      !(k_min > 0. && k_min < k_max) || !isfinite(k_max) || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES || options->lmax < 2 ||
      options->lmax > ANGULAR_GRID_MAX_ELL)
    return 1;
  size_t count = (size_t)options->lmax - 1;
  k = malloc(k_count * sizeof *k);
  power = malloc(k_count * sizeof *power);
  ells = malloc(count * sizeof *ells);
  spectra = malloc(count * sizeof *spectra);
  if (!k || !power || !ells || !spectra)
    goto out;
  for (size_t i = 0; i < count; ++i)
    ells[i] = (int)i + 2;
  if (power_law ? power_law_grid(power_law, k_min, k_max, k_count, k, power)
		: c_scalar_grid(primordial, k_min, k_max, k_count, k, power, 0))
    goto out;
  if (cmb_spectra_history(options, 0., w0, wa, &history) ||
      camb_source_window_spectra_initial(
	  &options->cosmology, &history, *counts, *lensing, terms, ells, count,
	  k, power, k_count, 1. / options->cosmology.accuracy,
	  options->scalar_initial, spectra))
    goto out;
  for (size_t i = 0; i < count; ++i) {
    const camb_window_spectrum_t *row = spectra + i;
    char *json = sqlite3_mprintf(
	"{\"event\":\"cmb_source_window\",\"ell\":%d,"
	"\"lqc\":{\"counts_counts\":%!.17g,\"potential_potential\":"
	"%!.17g,"
	"\"counts_potential\":%!.17g},"
	"\"gr\":{\"counts_counts\":%!.17g,\"potential_potential\":%"
	"!.17g,"
	"\"counts_potential\":%!.17g}}",
	ells[i], row->lqc.counts_counts, row->lqc.potential_potential,
	row->lqc.counts_potential, row->gr.counts_counts,
	row->gr.potential_potential, row->gr.counts_potential);
    if (!json)
      goto out;
    puts(json);
    sqlite3_free(json);
  }
  rc = 0;
out:
  if (rc)
    fputs("Unable to compute source-window spectra on the "
	  "requested k grid\n",
	  stderr);
  free(spectra);
  free(ells);
  free(power);
  free(k);
  cmb_history_release(&history);
  return rc;
}

/** Interpolate a positive power between the two neighboring epochs. */
static double interpolate_matter_power(double left, double right, double weight)
{
  if (left > 0. && right > 0.)
    return exp((1. - weight) * log(left) + weight * log(right));
  return (1. - weight) * left + weight * right;
}

/** Print the finite-band rms on the refined and nested k grids. */
static int print_matter_sigma(const double *k,
			      const camb_matter_power_t *linear, size_t count,
			      double z, double radius_h_mpc, double h)
{
  double result[2][2], growth[2][2];
  double *column = malloc(count * sizeof *column);
  if (!column)
    return 1;
  double radius_mpc = radius_h_mpc / h;
  for (int model = 0; model < 2; ++model) {
    for (size_t i = 0; i < count; ++i)
      column[i] = model ? linear[i].gr_total : linear[i].total;
    if (camb_sigma_r(k, column, count, radius_mpc, &result[model][0],
		     &result[model][1])) {
      free(column);
      return 1;
    }
    for (size_t i = 0; i < count; ++i)
      column[i] =
	  model ? linear[i].gr_density_velocity : linear[i].density_velocity;
    if (camb_tophat_covariance(k, column, count, radius_mpc, &growth[model][0],
			       &growth[model][1])) {
      free(column);
      return 1;
    }
    for (size_t i = 0; i < 2; ++i)
      growth[model][i] =
	  result[model][i] > 0. ? growth[model][i] / result[model][i] : 0.;
  }
  free(column);
  printf("{\"event\":\"cmb_matter_sigma\",\"z\":%.17g,"
	 "\"radius_mpc_over_h\":%.17g,\"k_min_mpc_inv\":%.17g,"
	 "\"k_max_mpc_inv\":%.17g,\"lqc_sigma\":%.17g,\"gr_sigma\":%.17g,"
	 "\"lqc_nested_sigma\":%.17g,\"gr_nested_sigma\":%.17g,"
	 "\"lqc_fsigma\":%.17g,\"gr_fsigma\":%.17g,"
	 "\"lqc_nested_fsigma\":%.17g,\"gr_nested_fsigma\":%.17g}\n",
	 z, radius_h_mpc, k[0], k[count - 1], result[0][0], result[1][0],
	 result[0][1], result[1][1], growth[0][0], growth[1][0], growth[0][1],
	 growth[1][1]);
  return 0;
}

/** Return the public label for the selected Halofit branch. */
static const char *halofit_label(camb_halofit_version_t version)
{
  switch (version) {
  case CAMB_HALOFIT_SMITH:
    return "halofit-smith";
  case CAMB_HALOFIT_BIRD:
    return "halofit-bird";
  case CAMB_HALOFIT_PEACOCK:
    return "halofit-peacock";
  case CAMB_HALOFIT_CASARINI:
    return "halofit-casarini";
  case CAMB_HALOFIT_TAKAHASHI:
    return "halofit-takahashi";
  case CAMB_HALOFIT_VANILLA:
    return "halofit-halomodel";
  case CAMB_HALOFIT_MEAD2015:
    return "halofit-mead2015";
  case CAMB_HALOFIT_MEAD2016:
    return "halofit-mead2016";
  case CAMB_HALOFIT_MEAD2020:
    return "halofit-mead2020";
  case CAMB_HALOFIT_MEAD2020_FEEDBACK:
    return "halofit-mead2020-feedback";
  default:
    return "linear";
  }
}

/* CAMB Transfer_GetTransfer uses k/h for the first column and divides
 * the twelve signed amplitudes by the physical k^2, including k^2 Weyl. */
static char *append_matter_transfers(char *json, double k, double h,
				     double weight,
				     const camb_matter_transfer_t *lo,
				     const camb_matter_transfer_t *hi)
{
#define TRANSFER(member)                                                       \
  ((lo->member + weight * (hi->member - lo->member)) / (k * k))
  char *result = sqlite3_mprintf(
      "%z,\"transfers\":{\"k_h_mpc_inv\":%!.17g,\"cdm\":%!.17g,\"baryon\":%!."
      "17g,"
      "\"photon\":%!.17g,\"nu\":%!.17g,\"mass_nu\":%!.17g,\"total\":%!.17g,"
      "\"no_nu\":%!.17g,\"total_de\":%!.17g,\"weyl\":%!.17g,\"v_cdm\":%!.17g,"
      "\"v_b\":%!.17g,\"v_b_minus_v_c\":%!.17g}",
      json, k / h, TRANSFER(cdm), TRANSFER(baryon), TRANSFER(photon),
      TRANSFER(massless), TRANSFER(massive), TRANSFER(total),
      TRANSFER(non_neutrino), TRANSFER(total_de), TRANSFER(k2_weyl),
      TRANSFER(newtonian_cdm_velocity), TRANSFER(newtonian_baryon_velocity),
      TRANSFER(baryon_cdm_velocity));
#undef TRANSFER
  return result;
}

int cmb_print_matter_power(const cmb_options_t *options,
			   const derived_primordial_t *primordial,
			   double redshift, int second_order,
			   double sigma_radius_h_mpc)
{
  if (!options || !options->c_projection || !(redshift >= 0.) ||
      !isfinite(redshift) || !(sigma_radius_h_mpc >= 0.) ||
      !isfinite(sigma_radius_h_mpc))
    return 1;
  const cmb_c_projection_t *projection = options->c_projection;
  const camb_initial_power_law_t *power_law = projection->power_law;
  const camb_external_nonlinear_t *external = projection->external_nonlinear;
  if ((external && (second_order || projection->halofit)) ||
      (second_order && projection->halofit))
    return 1;
  const cmb_cosmology_t *cosmology = &options->cosmology;
  size_t count = projection->k_count;
  double k_min = projection->k_min, k_max = projection->k_max;
  double first_mode = 0.;
  double h = cosmology->hubble / accepted_constants.units.hubble_100_km_s_mpc;
  double a = equation_scale_factor(redshift);
  if (!(h > 0.) || !isfinite(h) || count < 3 || !(count % 2) ||
      count > ANGULAR_GRID_MAX_NODES ||
      !(projection->k_min > 0. && projection->k_min < projection->k_max) ||
      !isfinite(projection->k_max) ||
      !(cosmology->accuracy >= CAMB_MIN_BOOST &&
	cosmology->accuracy <= CAMB_MAX_BOOST) ||
      (power_law ? primordial != NULL : (!primordial || !primordial->rows)))
    return 1;

  cmb_history_t history = {0};
  if (cmb_spectra_history(options, projection->omk, projection->w0,
			  projection->wa, &history))
    return 1;
  history.high_precision_transfer = 1;
  history.radiation = projection->full_radiation ? CAMB_RADIATION_FULL
						 : CAMB_RADIATION_TRANSFER;
  double curvature = history.spatial_curvature;
  if (curvature > 0.) {
    count = closed_mode_range(curvature, k_min, k_max, 1., 0, &first_mode);
    if (!count) {
      cmb_history_release(&history);
      return 1;
    }
  } else if (curvature < 0.) {
    k_min = fmax(k_min, nextafter(sqrt(-curvature), INFINITY));
    if (k_min >= k_max) {
      cmb_history_release(&history);
      return 1;
    }
  }
  double *k = malloc(count * sizeof *k);
  transfer_power_t *power = malloc(count * sizeof *power);
  camb_matter_power_t *linear = malloc(2 * count * sizeof *linear);
  camb_matter_transfer_t *transfers =
      projection->print_transfers ? malloc(2 * count * sizeof *transfers)
				  : NULL;
  double *input = NULL;
  camb_second_order_ratio_t *ratios = NULL;
  camb_matter_amplitude_t *halofit = NULL;
  int rc = 1;
  if (!k || !power || !linear || (projection->print_transfers && !transfers))
    goto out;
  if (curvature > 0.) {
    for (size_t i = 0; i < count; ++i) {
      double nu = first_mode + (double)i;

      k[i] = sqrt(curvature) * sqrt((nu - 1.) * (nu + 1.));
    }
  } else {
    cmb_log_k_grid(k_min, k_max, count, k);
  }
  if ((power_law ? sample_power_law_grid(power_law, count, k, power)
		 : sample_primordial_grid(primordial, count, k, power, 0)) ||
      a < history.background[0].a)
    goto out;
  size_t upper = 1;
  while (upper + 1 < history.count && history.background[upper].a < a)
    ++upper;
  const size_t epochs[] = {upper - 1, upper};
  if (camb_matter_grid(cosmology, &history, options->scalar_initial, epochs, 2,
		       k, power, count, 1. / cosmology->accuracy,
		       projection->workers, linear, transfers))
    goto out;

  double left = history.background[upper - 1].a;
  double weight = (a - left) / (history.background[upper].a - left);
  for (size_t i = 0; i < count; ++i) {
    camb_matter_power_t first = linear[i], last = linear[count + i];
    linear[i] = (camb_matter_power_t){
	interpolate_matter_power(first.total, last.total, weight),
	interpolate_matter_power(first.gr_total, last.gr_total, weight),
	interpolate_matter_power(first.non_neutrino, last.non_neutrino, weight),
	interpolate_matter_power(first.gr_non_neutrino, last.gr_non_neutrino,
				 weight),
	first.density_velocity +
	    weight * (last.density_velocity - first.density_velocity),
	first.gr_density_velocity +
	    weight * (last.gr_density_velocity - first.gr_density_velocity),
    };
  }
  if (projection->halofit) {
    halofit = malloc(count * sizeof *halofit);
    if (!halofit ||
	camb_matter_halofit_growth_at(
	    cosmology, &history, a, k, count, linear, projection->halofit,
	    power_law ? power_law->scalar_index
		      : camb_matter_primordial_index(k, power, count),
	    projection->feedback, halofit))
      goto out;
  }
  if (second_order) {
    /* CAMB applies the same Newtonian kernels to the curved matter spectrum. */
    size_t models = power_law ? 1 : 2;
    input = malloc(2 * count * sizeof *input);
    ratios = malloc(models * count * sizeof *ratios);
    if (!input || !ratios)
      goto out;
    double *power_h = input + count;
    double volume = h * h * h;
    for (size_t i = 0; i < count; ++i)
      input[i] = k[i] / h;
    for (size_t model = 0; model < models; ++model) {
      for (size_t i = 0; i < count; ++i)
	power_h[i] = volume * (model ? linear[i].gr_total : linear[i].total);
      if (camb_second_order_ratios(input, power_h, count,
				   ratios + model * count))
	goto out;
    }
  }
  for (size_t i = 0; i < count; ++i) {
    char *json = sqlite3_mprintf(
	"{\"event\":\"cmb_matter_power\",\"z\":%!.17g,\"k_mpc_inv\":%!.17g,"
	"\"lqc_linear_mpc3\":%!.17g,\"gr_linear_mpc3\":%!.17g,"
	"\"lqc_cb_mpc3\":%!.17g,\"gr_cb_mpc3\":%!.17g,"
	"\"lqc_density_velocity_mpc3\":%!.17g,\"gr_density_velocity_mpc3\":%!."
	"17g",
	redshift, k[i], linear[i].total, linear[i].gr_total,
	linear[i].non_neutrino, linear[i].gr_non_neutrino,
	linear[i].density_velocity, linear[i].gr_density_velocity);
    if (json && transfers)
      json = append_matter_transfers(json, k[i], h, weight, transfers + i,
				     transfers + count + i);
    if (!json)
      goto out;
    if (second_order) {
      const camb_second_order_ratio_t *lqc = ratios + i;
      const camb_second_order_ratio_t *gr = power_law ? lqc : lqc + count;
      json = sqlite3_mprintf(
	  "%z,\"lqc_second_order_mpc3\":%!.17g,\"gr_second_order_mpc3\":%!.17g,"
	  "\"lqc_velocity_ratio\":%!.17g,\"gr_velocity_ratio\":%!.17g,"
	  "\"lqc_density_velocity_ratio\":%!.17g,\"gr_density_velocity_ratio\":"
	  "%!.17g",
	  json, linear[i].total * lqc->density * lqc->density,
	  linear[i].gr_total * gr->density * gr->density, lqc->velocity,
	  gr->velocity, lqc->density_velocity, gr->density_velocity);
      if (!json)
	goto out;
    }
    if (halofit) {
      double lqc = (linear[i].total * halofit[i].lqc) * halofit[i].lqc;
      double gr = (linear[i].gr_total * halofit[i].gr) * halofit[i].gr;
      if (!isfinite(lqc) || !isfinite(gr)) {
	sqlite3_free(json);
	goto out;
      }
      json = sqlite3_mprintf("%z,\"nonlinear_model\":\"%s\",\"lqc_halofit_"
			     "mpc3\":%!.17g,\"gr_halofit_mpc3\":%!.17g",
			     json, halofit_label(projection->halofit), lqc, gr);
      if (!json)
	goto out;
    }
    if (external) {
      double ratio, lqc, gr;
      if (camb_external_nonlinear_ratio(external, k[i] / h, redshift, &ratio)) {
	sqlite3_free(json);
	goto out;
      }
      lqc = (linear[i].total * ratio) * ratio;
      gr = (linear[i].gr_total * ratio) * ratio;
      if (!isfinite(lqc) || !isfinite(gr)) {
	sqlite3_free(json);
	goto out;
      }
      json = sqlite3_mprintf(
	  "%z,\"external_amplitude_ratio\":%!.17g,"
	  "\"lqc_external_mpc3\":%!.17g,\"gr_external_mpc3\":%!.17g",
	  json, ratio, lqc, gr);
      if (!json)
	goto out;
    }
    if (projection->omk != 0.)
      json = sqlite3_mprintf("%z,\"omk\":%!.17g", json, projection->omk);
    if (!json)
      goto out;
    printf("%s}\n", json);
    sqlite3_free(json);
  }
  if (sigma_radius_h_mpc > 0. &&
      print_matter_sigma(k, linear, count, redshift, sigma_radius_h_mpc, h))
    goto out;
  rc = fflush(stdout) || ferror(stdout);
out:
  if (rc)
    fprintf(
	stderr,
	"Cannot compute matter power on the requested k and redshift grid\n");
  free(halofit);
  free(ratios);
  free(input);
  free(transfers);
  free(linear);
  free(power);
  free(k);
  cmb_history_release(&history);
  return rc;
}

/** Project CMB spectra and optionally return the number of integrated modes. */
static int project_c_scalar(const cmb_options_t *options,
			    const derived_primordial_t *primordial,
			    cmb_point_t *rows, cmb_point_t *gr,
			    size_t *mode_count, camb_lensing_cross_t *cross)
{
  if (!options || !options->c_projection)
    return 1;
  const cmb_cosmology_t *cosmology = &options->cosmology;
  const cmb_c_projection_t *projection = options->c_projection;
  double k_min = projection->k_min, k_max = projection->k_max;
  double curvature, first_mode = 0.;
  size_t k_count = projection->k_count;
  int input_lmax = projection->lens_lmax, output_lmax = options->lmax;
  int tensors = projection->tensors;
  const camb_initial_power_law_t *power_law = projection->power_law;
  const camb_external_nonlinear_t *external = projection->external_nonlinear;
  size_t nonlinear_epoch_count = 0;
  size_t *epochs = NULL;
  cmb_history_t history = {0};
  transfer_power_t *power = NULL;
  double *k = NULL;
  int rc = 1;

  if (!rows || !gr || (external && projection->halofit) ||
      (power_law ? primordial != NULL
		 : (!primordial || !primordial->rows ||
		    primordial->node_count < 2)) ||
      !(k_min > 0. && k_min < k_max) || !isfinite(k_max) || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES || output_lmax < 2 ||
      input_lmax <= output_lmax || input_lmax > ANGULAR_GRID_MAX_ELL ||
      !(cosmology->accuracy >= CAMB_MIN_BOOST &&
	cosmology->accuracy <= CAMB_MAX_BOOST))
    return 1;
  if (cmb_spectra_history(options, projection->omk, projection->w0,
			  projection->wa, &history))
    goto out_free;
  history.limber_phi_lmin = projection->limber_phi_lmin;
  history.radiation =
      projection->full_radiation ? CAMB_RADIATION_FULL : CAMB_RADIATION_CMB;
  if (history.limber_phi_lmin == 1 ||
      history.limber_phi_lmin > ANGULAR_GRID_MAX_ELL ||
      (projection->acoustic_grid && history.spatial_curvature != 0.))
    goto out_free;
  curvature = history.spatial_curvature;
  if (curvature > 0.) {
    k_count =
	closed_mode_range(curvature, k_min, k_max, 1., input_lmax, &first_mode);
    if (!k_count)
      goto out_free;
  } else if (curvature < 0.) {
    k_min = fmax(k_min, nextafter(sqrt(-curvature), INFINITY));
    if (k_min >= k_max)
      goto out_free;
  }
  if (projection->halofit || external)
    nonlinear_epoch_count =
	(size_t)lround(cosmology->accuracy *
		       policy_constants.cmb_history.nonlinear_epoch_count);
  k = malloc(k_count * sizeof *k);
  power = malloc(k_count * sizeof *power);
  if (nonlinear_epoch_count)
    epochs = malloc(nonlinear_epoch_count * sizeof *epochs);
  if (!k || !power || (nonlinear_epoch_count && !epochs))
    goto out_free;
  if (curvature > 0.) {
    for (size_t i = 0; i < k_count; ++i) {
      double nu = first_mode + (double)i;

      k[i] = sqrt(curvature) * sqrt((nu - 1.) * (nu + 1.));
    }
  } else if (projection->acoustic_grid) {
    if (acoustic_k_grid(k_min, k_max, k_count,
			history.recombination_distance_star_mpc, input_lmax, k))
      goto out_free;
  } else {
    cmb_log_k_grid(k_min, k_max, k_count, k);
  }
  if (power_law ? sample_power_law_grid(power_law, k_count, k, power)
		: sample_primordial_grid(primordial, k_count, k, power,
					 tensors && curvature == 0.))
    goto out_free;
  if (nonlinear_epoch_count &&
      c_scalar_nonlinear_epochs(&history, cosmology->accuracy, epochs,
				nonlinear_epoch_count))
    goto out_free;
  double step = 1. / cosmology->accuracy;
  int failed = camb_scalar_lensed_parallel(
      cosmology, &history, k, power, k_count, input_lmax, output_lmax, step, 0,
      projection->lensing_amplitude_set ? projection->lensing_amplitude : 1.,
      epochs, nonlinear_epoch_count, projection->halofit, projection->feedback,
      external, options->scalar_initial, rows, gr,
      (camb_scalar_run_t){.workers = projection->workers,
			  .cross = cross,
			  .lens_template = projection->lens_template});
  if (failed)
    goto out_free;
  if (tensors &&
      (curvature == 0.
	   ? add_c_tensors(cosmology, &history, k, power, k_count, output_lmax,
			   rows, gr)
	   : add_curved_c_tensors(options, primordial, &history, rows, gr)))
    goto out_free;
  if (mode_count)
    *mode_count = k_count;
  rc = 0;
out_free:
  cmb_history_release(&history);
  free(power);
  free(k);
  free(epochs);
  return rc;
}

int cmb_project_c_scalar(const cmb_options_t *options,
			 const derived_primordial_t *primordial,
			 cmb_point_t *rows, cmb_point_t *gr)
{
  return project_c_scalar(options, primordial, rows, gr, NULL, NULL);
}

int cmb_print_vectors(const cmb_options_t *options,
		      const derived_primordial_t *primordial, double shear,
		      double stress)
{
  if (!options || !options->c_projection || options->lmax < 2 ||
      options->lmax > ANGULAR_GRID_MAX_ELL ||
      options->cosmology.sum_mnu != 0. || !isfinite(shear) || !isfinite(stress))
    return 1;
  const cmb_c_projection_t *p = options->c_projection;
  size_t n = p->k_count, count = (size_t)options->lmax - 1;
  if (p->omk || p->w0 != -1. || p->wa || p->tensors || p->halofit ||
      p->external_nonlinear ||
      (primordial && (!primordial->rows || primordial->node_count < 2)) ||
      p->lensing_amplitude_set || options->scalar_initial ||
      options->planck_low || options->planck_lensing || options->planck_plik ||
      !!p->power_law == !!primordial || n < 3 || !(n % 2) ||
      n > ANGULAR_GRID_MAX_NODES || !(p->k_min > 0. && p->k_max > p->k_min))
    return 1;
  cmb_history_t history = {0};
  double *k = malloc(n * sizeof *k);
  transfer_power_t *power = malloc(n * sizeof *power);
  camb_vector_power_t *vectors = malloc(n * sizeof *vectors);
  int *ells = malloc(count * sizeof *ells);
  angular_result_t *spectra = malloc(count * sizeof *spectra);
  cmb_point_t *rows = calloc(2 * count, sizeof *rows);
  int rc = 1;
  if (!k || !power || !vectors || !ells || !spectra || !rows ||
      cmb_spectra_history(options, 0., p->w0, p->wa, &history))
    goto out;
  if (p->power_law
	  ? power_law_grid(p->power_law, p->k_min, p->k_max, n, k, power)
	  : c_scalar_grid(primordial, p->k_min, p->k_max, n, k, power, 0))
    goto out;
  /* GetInitPowerArrayVec in CAMB 1.6.6 uses ScalarPower(k). */
  for (size_t i = 0; i < n; ++i)
    vectors[i] = (camb_vector_power_t){power[i].scalar, power[i].gr_scalar};
  for (size_t i = 0; i < count; ++i)
    ells[i] = (int)i + 2;
  if (camb_vector_spectra(&options->cosmology, &history, ells, count, k,
			  vectors, n, shear, stress,
			  1. / options->cosmology.accuracy, spectra))
    goto out;
  double scale = options->cosmology.temperature *
		 accepted_constants.units.microkelvin_per_kelvin;
  for (size_t i = 0; i < count; ++i) {
    add_angular_power(rows + i, &spectra[i].lqc_cl, scale * scale);
    add_angular_power(rows + count + i, &spectra[i].gr_cl, scale * scale);
  }
  printf("{\"event\":\"cmb_vectors\",\"rows\":%d,\"lmax\":%d,\"k_nodes\":%d,"
	 "\"k_min_mpc_inv\":%.17g,\"k_max_mpc_inv\":%.17g,\"shear\":%.17g,"
	 "\"magnetic_stress\":%.17g,\"primordial_model\":\"%s\"}\n",
	 (int)(2 * count), options->lmax, (int)n, p->k_min, p->k_max, shear,
	 stress, p->power_law ? "power-law" : "checkpoint");
  rc = options->print_points
	   ? print_cmb_points(options->lmax, rows, rows + count)
	   : (fflush(stdout) || ferror(stdout));
out:
  if (rc)
    fprintf(stderr, "Cannot project compensated vector modes\n");
  free(rows);
  free(spectra);
  free(ells);
  free(vectors);
  free(power);
  free(k);
  cmb_history_release(&history);
  return rc;
}

int cmb_print_c_scalar(const cmb_options_t *options,
		       const derived_primordial_t *primordial)
{
  if (!options || !options->c_projection)
    return 1;
  const cmb_c_projection_t *projection = options->c_projection;
  int output_lmax = options->lmax;
  if (output_lmax < 2 || output_lmax >= ANGULAR_GRID_MAX_ELL)
    return 1;
  size_t count = (size_t)output_lmax + 1;
  cmb_point_t *rows = calloc(2 * count, sizeof *rows);
  if (!rows)
    return 1;
  cmb_point_t *gr = rows + count;
  size_t mode_count;
  camb_lensing_cross_t *cross = NULL;
  sqlite3 *db = NULL;
  char *scores = NULL, *nuisance = NULL;
  int rc = 1;
  if (options->planck_low || options->planck_lensing || options->planck_plik) {
    if (sqlite3_open(":memory:", &db) != SQLITE_OK)
      goto out_free;
  }
  if (projection->print_lens_cross) {
    cross = malloc(count * sizeof *cross);
    if (!cross)
      goto out_free;
  }
  if (project_c_scalar(options, primordial, rows, gr, &mode_count, cross)) {
    fprintf(stderr, "C scalar CMB projection failed for the supplied band\n");
    goto out_free;
  }
  if (db) {
    const cmb_point_t *spectra[] = {rows, gr};
    cmb_options_t settings = *options;
    nuisance = json_object(db, options->nuisance);
    if (!nuisance) {
      fprintf(stderr, "Expected a JSON object of Planck nuisance overrides\n");
      goto out_free;
    }
    settings.nuisance = nuisance;
    scores = planck_scores(db, &settings, spectra);
    if (!scores || (options->cancelled && options->cancelled()))
      goto out_free;
  }
  char *record = primordial
		     ? sqlite3_mprintf("\"%q\"", primordial->record_sha256)
		     : sqlite3_mprintf("null");
  if (!record)
    goto out_free;
  char *json;
  json = sqlite3_mprintf(
      "{\"event\":\"cmb_c_scalar\",\"rows\":%d,\"k_min_mpc_inv\":%!.17g,"
      "\"k_max_mpc_inv\":%!.17g,\"k_nodes\":%d,\"lens_lmax\":%d,\"lmax\":"
      "%d,\"acoustic_grid\":%d,\"limber_phi_lmin\":%d,\"lens_template\":%d,"
      "\"full_radiation\":%d,\"accuracy\":%!.17g,"
      "\"unlensed_tensors\":%s,\"lensing_model\":\"%s\",\"alens\":%!.17g,"
      "\"omk\":%!.17g,\"dark_energy_w0\":%!.17g,\"dark_energy_wa\":%!.17g,"
      "\"primordial_model\":\"%s\",\"primordial_record_sha256\":%s}",
      2 * (output_lmax - 1), projection->k_min, projection->k_max,
      (int)mode_count, projection->lens_lmax, output_lmax,
      projection->acoustic_grid, (int)projection->limber_phi_lmin,
      projection->lens_template, projection->full_radiation,
      options->cosmology.accuracy, projection->tensors ? "true" : "false",
      projection->external_nonlinear ? "external-ratio"
				     : halofit_label(projection->halofit),
      projection->lensing_amplitude_set ? projection->lensing_amplitude : 1.,
      projection->omk, projection->w0, projection->wa,
      projection->power_law ? "power-law" : "checkpoint", record);
  sqlite3_free(record);
  if (!json)
    goto out_free;
  puts(json);
  sqlite3_free(json);
  if (scores)
    puts(scores);
  if (cross)
    for (int ell = 2; ell <= output_lmax; ++ell)
      printf("{\"event\":\"cmb_lens_cross\",\"ell\":%d,"
	     "\"lqc_phi_t\":%.17g,\"lqc_phi_e\":%.17g,"
	     "\"gr_phi_t\":%.17g,\"gr_phi_e\":%.17g}\n",
	     ell, cross[ell].lqc_phi_t, cross[ell].lqc_phi_e,
	     cross[ell].gr_phi_t, cross[ell].gr_phi_e);
  rc = options->print_points ? print_cmb_points(output_lmax, rows + 2, gr + 2)
			     : (fflush(stdout) || ferror(stdout));
out_free:
  free(cross);
  sqlite3_free(scores);
  sqlite3_free(nuisance);
  sqlite3_close(db);
  free(rows);
  return rc;
}

static double canonical_zero(double value) { return value == 0. ? 0. : value; }

int cmb_evaluate(const char *dbpath, const char *source_run,
		 const derived_primordial_t *primordial,
		 const cmb_options_t *options)
{
  if (!options || !primordial || !options->c_projection ||
      options->c_projection->power_law)
    return 1;
  cmb_options_t settings = *options;
  sqlite3 *db = NULL;
  char *nuisance = NULL, *configuration = NULL, *scores = NULL;
  char id[SHA256_HEX_BUFFER];
  int rc = 1, cached, lmax = settings.lmax;
  size_t count = (size_t)lmax + 1;
  cmb_point_t *rows, *gr;
  const cmb_point_t *spectra[2];

  int min_ell = settings.planck_low ? PLANCK_LOW_MAX_MULTIPOLE : 2;
  if (lmax < min_ell || lmax > CMB_HIGH_MAX_ELL ||
      (settings.planck_lensing && lmax < PLANCK_PR3_LENSING_LMAX) ||
      (settings.planck_plik && lmax < CMB_HIGH_MIN_ELL))
    return 1;
  rows = calloc(count * 2, sizeof *rows);
  if (!rows)
    return 1;
  gr = rows + count;
  spectra[0] = rows;
  spectra[1] = gr;
  if (sqlite3_open_v2(dbpath, &db, SQLITE_OPEN_READWRITE, NULL) != SQLITE_OK ||
      sqlite3_busy_timeout(db, SQLITE_BUSY_TIMEOUT_MS) != SQLITE_OK ||
      sqlite3_exec(db, "PRAGMA foreign_keys=ON; PRAGMA synchronous=FULL", NULL,
		   NULL, NULL) != SQLITE_OK)
    goto out_close;
  nuisance = json_object(db, options->nuisance);
  if (!nuisance) {
    fprintf(stderr, "Expected a JSON object of Planck nuisance overrides\n");
    goto out_close;
  }
  settings.nuisance = nuisance;
  if (!source_run || !*source_run)
    goto out_close;
  configuration = configuration_json(source_run, primordial, &settings);
  if (!configuration)
    goto out_close;
  sha256_hex(configuration, strlen(configuration), id);
  cached = load_prediction(db, id, configuration, lmax, rows, &scores);
  if (cached < 0) {
    fprintf(stderr, "Stored CMB prediction failed verification\n");
    goto out_close;
  }
  if (!cached) {
    if (cmb_project_c_scalar(&settings, primordial, rows, gr)) {
      fprintf(stderr, "CMB projection did not produce both spectra\n");
      goto out_close;
    }
    scores = planck_scores(db, &settings, spectra);
    if (!scores || (settings.cancelled && settings.cancelled()))
      goto out_close;
    /* Remove the two unreported multipoles from each solution. */
    memmove(rows, rows + 2, (count - 2) * sizeof *rows);
    memmove(rows + count - 2, gr + 2, (count - 2) * sizeof *gr);
    for (size_t i = 0; i < 2 * (count - 2); ++i) {
      rows[i].tt = canonical_zero(rows[i].tt);
      rows[i].ee = canonical_zero(rows[i].ee);
      rows[i].bb = canonical_zero(rows[i].bb);
      rows[i].te = canonical_zero(rows[i].te);
      rows[i].phi_phi = canonical_zero(rows[i].phi_phi);
    }
    if (save_prediction(db, id, source_run, primordial->name, configuration,
			scores, lmax, rows))
      goto out_close;
  }
  rc = print_prediction(id, scores, lmax, rows, settings.print_points);
out_close:
  sqlite3_free(scores);
  sqlite3_free(configuration);
  sqlite3_free(nuisance);
  sqlite3_close(db);
  free(rows);
  return rc;
}
