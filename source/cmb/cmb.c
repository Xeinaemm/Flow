#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif
#include <flow_real_io.h>
#include <constants.h>
#include <equations.h>
#include <camb/camb_second_order.h>
#include <camb/camb_flat_projection.h>
#include <camb/camb_angular_transfer.h>
#include <camb/camb_matter.h>
#include <camb/camb_time_evolution.h>
#include <camb/camb_source_window.h>
#include <camb/camb_initial_power.h>
#include <camb/camb_scalar_evolution.h>
#include <camb/camb_tensor.h>
#include <camb/camb_vector.h>
#include <cmb/cmb.h>
#include <cmb/cmb_json.h>
#include <camb/camb_21cm.h>
#include <cmb/cmb_history.h>
#include <late_model.h>
#include <planck/planck_low.h>
#include <planck/planck_lensing.h>
#include <planck/planck_fits.h>
#include <planck/planck_plik.h>
#include <planck/planck_plik_lite.h>
#include <planck/planck_release.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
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

/* CAMB evolves short-wavelength transfer modes beyond the angular grid
 * for nonlinear lensing. For matter-only fits use the recommended minimum
 * support of the CAMB API. A specified endpoint reproduces a finite-band
 * reference calculation, including its high-k extrapolation. */
static real_t nonlinear_k_limit(const cmb_c_projection_t *projection,
				real_t accuracy, int lensing, real_t redshift)
{
  real_t limit = projection->k_max;
  if (projection->nonlinear_k_max != 0.)
    return projection->nonlinear_k_max;
  if (!projection->power_law || projection->omk < 0. ||
      projection->halofit < CAMB_HALOFIT_VANILLA)
    return limit;
  real_t target = policy_constants.cmb_history.nonlinear_k_max;
  if (lensing)
    target *= accuracy;
  else if (redshift > policy_constants.cmb_history.nonlinear_high_z)
    target = policy_constants.cmb_history.nonlinear_high_z_k_max;
  return limit < target
	     ? target * policy_constants.cmb_history.nonlinear_k_overshoot
	     : limit;
}

/** Report the same INI-convention inputs that the CLI accepts. */
static void print_recfast_options(const cmb_cosmology_t *cosmology)
{
  const camb_recfast_options_t defaults = camb_recfast_defaults();
  const camb_recfast_options_t *o =
      cosmology->recfast ? cosmology->recfast : &defaults;
  printf(",\"recfast\":{\"h_switch\":%d,\"he_switch\":%d,"
	 "\"fudge\":%s,\"fudge_he\":%s,"
	 "\"agauss1\":%s,\"zgauss1\":%s,\"wgauss1\":%s,"
	 "\"agauss2\":%s,\"zgauss2\":%s,\"wgauss2\":%s}",
	 o->hydrogen_correction, (int)o->helium_switch,
	 REAL_TEXT(o->hydrogen_fudge), REAL_TEXT(o->helium_fudge),
	 REAL_TEXT(o->amplitude[0]), REAL_TEXT(o->center[0]),
	 REAL_TEXT(o->width[0]), REAL_TEXT(o->amplitude[1]),
	 REAL_TEXT(o->center[1]), REAL_TEXT(o->width[1]));
}

int cmb_print_history(const cmb_options_t *options, real_t omk, real_t w0,
		      real_t wa, real_t bao_redshift)
{
  cmb_history_t history = {0};
  int rc;

  if (!options || !real_isfinite(bao_redshift) || bao_redshift < 0.)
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
  late_model_t model;
  if (late_model_init_neutrinos(&late, sizeof late, omk, w0, wa,
				cmb_neutrino_settings(cosmology), &model)) {
    cmb_history_release(&history);
    return 1;
  }
  camb_background_distances_t bao;
  if (bao_redshift > 0. &&
      (!(history.recombination_r_drag_mpc > 0.) ||
       late_model_distances(&model, omk, bao_redshift, &bao) ||
       !(bao.bao_volume_mpc > 0.))) {
    fprintf(stderr,
	    "Cannot compute BAO distance and drag horizon at this redshift\n");
    cmb_history_release(&history);
    return 1;
  }
  camb_matter_radiation_equality_t equality;
  real_t cosmomc_theta = 0.;
  late_model_cosmomc_theta(&model, omk, &cosmomc_theta);
  enum {
    equality_field_count = 6,
    equality_key_bytes = 128,
    equality_json_capacity = equality_key_bytes +
	equality_field_count * REAL_TEXT_CAPACITY
  };
  char equality_fields[equality_json_capacity] = "";
  real_t distance_star = history.recombination_distance_star_mpc;
  if (distance_star > 0. && !late_model_equality(&model, &equality))
    snprintf(equality_fields, sizeof equality_fields,
	     "\"z_eq\":%s,\"k_eq_mpc_inv\":%s,\"eta_eq_mpc\":%s,"
	     "\"r_eq_mpc\":%s,\"theta_eq_rad\":%s,\"theta_rs_eq_rad\":%s,",
	     REAL_TEXT(equality.redshift),
	     REAL_TEXT(equality.wavenumber_mpc_inv),
	     REAL_TEXT(equality.conformal_time_mpc),
	     REAL_TEXT(equality.sound_horizon_mpc),
	     REAL_TEXT(equality.conformal_time_mpc / distance_star),
	     REAL_TEXT(equality.sound_horizon_mpc / distance_star));
  printf("{\"event\":\"cmb_history\",\"nodes\":%zu,\"temperature_k\":%s,"
	 "\"hubble_km_s_mpc\":%s,\"massive_neutrinos\":%u,"
	 "\"nu_hierarchy\":\"%s\",\"nu_mass_eigenstates\":%u,"
	 "\"sum_mnu_ev\":%s,\"meff_sterile_ev\":%s,"
	 "\"omega_nu_massive_today\":%s,\"omega_nu_massless\":%s,"
	 "\"omk\":%s,\"w0\":%s,\"wa\":%s,"
	 "\"eta_today_mpc\":%s,\"reionization_model\":\"%s\","
	 "\"reionization_midpoint_z\":%s,"
	 "\"z_star\":%s,\"r_star_mpc\":%s,"
	 "\"z_drag\":%s,\"r_drag_mpc\":%s,"
	 "\"distance_star_comoving_mpc\":%s,\"theta_star_rad\":%s,"
	 "\"cosmomc_theta_rad\":%s,"
	 "\"k_d_mpc_inv\":%s,\"theta_d_rad\":%s,"
	 "%s"
	 "\"helium_second_reionization\":%s,"
	 "\"reionization_tau\":%s,\"tau_definition\":\"profile_without_"
	 "residual\","
	 "\"reionization_excess_tau\":%s",
	 history.count, REAL_TEXT(cosmology->temperature),
	 REAL_TEXT(cosmology->hubble), model.neutrinos.species,
	 camb_neutrino_hierarchy_name(cosmology->neutrino_hierarchy),
	 history.neutrino_count, REAL_TEXT(cosmology->sum_mnu),
	 REAL_TEXT(cosmology->sterile_mass_ev),
	 REAL_TEXT(history.summary.omega_nu_massive_today),
	 REAL_TEXT(history.summary.omega_nu_massless), REAL_TEXT(omk),
	 REAL_TEXT(w0), REAL_TEXT(wa),
	 REAL_TEXT(history.background[history.count - 1].eta),
	 profile ? "exponential" : "tanh",
	 REAL_TEXT(history.reionization_redshift),
	 REAL_TEXT(history.recombination_z_star),
	 REAL_TEXT(history.recombination_r_star_mpc),
	 REAL_TEXT(history.recombination_z_drag),
	 REAL_TEXT(history.recombination_r_drag_mpc),
	 REAL_TEXT(history.recombination_distance_star_mpc),
	 REAL_TEXT(history.recombination_theta_star), REAL_TEXT(cosmomc_theta),
	 REAL_TEXT(history.recombination_k_d_mpc_inv),
	 REAL_TEXT(history.recombination_theta_d), equality_fields,
	 options->omit_helium_second ? "false" : "true",
	 REAL_TEXT(history.reionization_tau),
	 REAL_TEXT(history.reionization_excess_tau));
  print_recfast_options(cosmology);
  puts("}");
  if (bao_redshift > 0.)
    printf("{\"event\":\"cmb_bao\",\"z\":%s,\"hubble_km_s_mpc\":%s,"
	   "\"angular_distance_mpc\":%s,\"bao_volume_mpc\":%s,"
	   "\"r_drag_mpc\":%s,\"r_drag_over_dv\":%s,"
	   "\"alcock_paczynski\":%s}\n",
	   REAL_TEXT(bao_redshift), REAL_TEXT(bao.hubble_km_s_mpc),
	   REAL_TEXT(bao.angular_diameter_mpc), REAL_TEXT(bao.bao_volume_mpc),
	   REAL_TEXT(history.recombination_r_drag_mpc),
	   REAL_TEXT(history.recombination_r_drag_mpc / bao.bao_volume_mpc),
	   REAL_TEXT(bao.transverse_mpc * bao.hubble_km_s_mpc /
		     accepted_constants.late.light_km_s));
  if (options->print_points) {
    for (size_t i = 0; i < history.count; ++i) {
      const late_point_t *background = history.background + i;
      const thermo_point_t *thermo = history.thermo + i;
      printf("{\"event\":\"cmb_history_point\",\"a\":%s,"
	     "\"eta_mpc\":%s,\"hubble\":%s,\"xe\":%s,"
	     "\"baryon_temperature_k\":%s,\"opacity_mpc_"
	     "inv\":%s,"
	     "\"tau\":%s,\"visibility_mpc_inv\":%s,"
	     "\"baryon_sound_speed2\":%s}\n",
	     REAL_TEXT(background->a), REAL_TEXT(background->eta),
	     REAL_TEXT(background->hubble), REAL_TEXT(thermo->xe),
	     REAL_TEXT(thermo->baryon_temperature),
	     REAL_TEXT(thermo->opacity_mpc_inv), REAL_TEXT(thermo->tau),
	     REAL_TEXT(thermo->visibility_mpc_inv),
	     REAL_TEXT(history.baryon_sound_speed2[i]));
    }
  }
  rc = fflush(stdout) || ferror(stdout);
  cmb_history_release(&history);
  return rc;
}

enum { solution_count = 2 };
enum {
  commander_score,
  simall_score,
  lensing_score,
  plik_score,
  component_count
};

typedef struct {
  const char *names[PLANCK_PLIK_NUISANCE_COUNT];
  int overridden[PLANCK_PLIK_NUISANCE_COUNT];
  real_t values[PLANCK_PLIK_NUISANCE_COUNT];
  int count;
} Nuisance;

static int nuisance_index(const Nuisance *nuisance, const char *name)
{
  for (int i = 0; i < nuisance->count; ++i)
    if (!strcmp(name, nuisance->names[i]))
      return i;
  return -1;
}

static int read_override(void *context, const char *key,
			 const cmb_json_value_t *field)
{
  Nuisance *nuisance = context;
  int i = nuisance_index(nuisance, key);
  if (i < 0 || nuisance->overridden[i] ||
      (field->kind != CMB_JSON_INTEGER && field->kind != CMB_JSON_NUMBER))
    return 1;
  nuisance->values[i] = field->number;
  nuisance->overridden[i] = 1;
  return 0;
}

static int nuisance_overrides(const char *json, Nuisance *nuisance)
{
  if (json && cmb_json_fields(json, read_override, nuisance)) {
    fprintf(stderr,
	    "Expected unique, known numeric Planck nuisance overrides\n");
    return 1;
  }
  return 0;
}

static const char *const solutions[] = {"lqc", "gr"};

static void print_score(real_t score)
{
  if (real_isfinite(score))
    printf("%s", REAL_TEXT(score));
  else
    fputs("null", stdout);
}

static FILE *open_planck_data(const char *root, const char *name)
{
  size_t root_length = strlen(root), length = strlen(name);
  if (root_length > SIZE_MAX - length - sizeof "/")
    return NULL;
  size_t size = root_length + length + sizeof "/";
  char *path = malloc(size);
  if (!path)
    return NULL;
  snprintf(path, size, "%s/%s", root, name);
  FILE *file = open_data(path);
  free(path);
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
			     const cmb_point_t *const spectra[solution_count],
			     real_t scores[solution_count][component_count])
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
  int failed = 0;
  for (size_t i = 0; i < solution_count && !failed; ++i)
    failed =
	planck_low_score(data, spectra[i], count, options->a_planck, scores[i]);
  planck_low_free(data);
  return failed;
}

static int
native_lensing_scores(const cmb_options_t *options, planck_product_t product,
		      const cmb_point_t *const spectra[solution_count],
		      real_t scores[solution_count][component_count])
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
  int failed = 0;
  for (size_t i = 0; i < solution_count && !failed; ++i)
    failed = planck_lensing_score(data, spectra[i], count, options->a_planck,
				  &scores[i][lensing_score]);
  planck_lensing_free(data);
  return failed;
}

static int native_lite_scores(const cmb_options_t *options,
			      planck_product_t product,
			      const cmb_point_t *const spectra[solution_count],
			      real_t scores[solution_count][component_count])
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
  int failed = 0;
  for (size_t i = 0; i < solution_count && !failed; ++i)
    failed = planck_plik_lite_score(data, spectra[i], count, options->a_planck,
				    &scores[i][plik_score]);
  planck_plik_lite_free(data);
  return failed;
}

/* The released check vector appends nuisance parameters to raw C_l. Read
 * only these defaults, then apply explicit calibration last. */
static int plik_parameters(const cmb_options_t *options, FILE *check,
			   Nuisance *nuisance)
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
      fseek(check, (long)spectra * PLANCK_BINARY64_BYTES, SEEK_CUR) ||
      planck_fits_read_f64(check, nuisance->values, nuisance->count) ||
      nuisance_overrides(options->nuisance, nuisance))
    return 1;
  if (options->a_planck_set)
    nuisance->values[nuisance->count - 1] = options->a_planck;
  return 0;
}

static int native_plik_scores(const cmb_options_t *options,
			      planck_product_t product,
			      const cmb_point_t *const spectra[solution_count],
			      Nuisance *nuisance,
			      real_t scores[solution_count][component_count])
{
  int tt = options->planck_plik == CMB_PLIK_TT;
  FILE *f[PLIK_FILE_COUNT];
  if (product.count != (tt ? PLIK_TT_FILE_COUNT : PLIK_FILE_COUNT) ||
      open_product(options->planck_root, product, f))
    return 1;
  size_t check = tt ? PLIK_TT_CHECK : PLIK_CHECK;
  planck_plik_t *data = NULL;
  int rc = 1;
  if (plik_parameters(options, f[check], nuisance))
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
				     nuisance->values, &scores[i][plik_score])
	   : planck_plik_evaluate(data, &foregrounds, spectra[i], count,
				  nuisance->values, &scores[i][plik_score]))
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

static int planck_components(const cmb_options_t *options,
			     const cmb_point_t *const spectra[solution_count],
			     real_t scores[solution_count][component_count],
			     Nuisance *nuisance, planck_release_t *release)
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
    if (native_plik_scores(options, release->plik, spectra, nuisance, scores))
      return 1;
    calibrated.a_planck = nuisance->values[nuisance->count - 1];
  } else {
    nuisance->count = 1;
    nuisance->names[0] = "A_planck";
    nuisance->values[0] = options->a_planck;
    if (nuisance_overrides(options->nuisance, nuisance))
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

typedef struct {
  real_t values[solution_count][component_count];
  Nuisance nuisance;
  planck_release_t release;
} planck_result_t;

static int evaluate_planck(const cmb_options_t *options, const cmb_point_t *lqc,
			   const cmb_point_t *gr, planck_result_t *result)
{
  const cmb_point_t *spectra[] = {lqc, gr};
  cmb_options_t settings = *options;
  if (!settings.a_planck_set && settings.a_planck == 0.)
    settings.a_planck = 1.;
  *result = (planck_result_t){0};
  return planck_components(&settings, spectra, result->values,
			   &result->nuisance, &result->release);
}

static real_t score_total(const real_t *s)
{
  return s[commander_score] + s[simall_score] + s[lensing_score] +
	 s[plik_score];
}

int cmb_planck_evaluate(const cmb_options_t *options, const cmb_point_t *lqc,
			const cmb_point_t *gr, size_t count,
			cmb_planck_loglike_t out[solution_count])
{
  planck_result_t result;
  if (!options || !lqc || !gr || !out || options->lmax < 2 ||
      count <= (size_t)options->lmax ||
      !(options->planck_low || options->planck_lensing ||
	options->planck_plik) ||
      evaluate_planck(options, lqc, gr, &result))
    return 1;
  for (size_t i = 0; i < solution_count; ++i) {
    const real_t *s = result.values[i];
    out[i] =
	(cmb_planck_loglike_t){s[commander_score], s[simall_score],
			       s[lensing_score], s[plik_score], score_total(s)};
  }
  return 0;
}

/* Labels and nuisance names come from the verified release, never from
 * user-supplied JSON. */
static void print_planck(const planck_result_t *result)
{
  static const char *const names[component_count] = {"commander", "simall",
						     "lensing", "plik"};
  const planck_release_t *release = &result->release;
  const Nuisance *nuisance = &result->nuisance;
  const int enabled[component_count] = {
      release->commander.count > 0, release->simall.count > 0,
      release->lensing.count > 0, release->plik.count > 0};
  printf("{\"likelihood_scope\":\"planck-pr3%s%s%s\",\"fixed_nuisance\":{",
	 release->plik_label, release->low_label, release->lensing_label);
  for (int i = 0; i < nuisance->count; ++i)
    printf("%s\"%s\":%s", i ? "," : "", nuisance->names[i],
	   REAL_TEXT(nuisance->values[i]));
  fputs("},\"log_likelihood\":{", stdout);
  for (size_t i = 0; i < solution_count; ++i) {
    const real_t *scores = result->values[i];
    printf("%s\"%s\":{\"components\":{", i ? "," : "", solutions[i]);
    const char *separator = "";
    for (size_t j = 0; j < component_count; ++j) {
      if (!enabled[j])
	continue;
      printf("%s\"%s\":", separator, names[j]);
      separator = ",";
      print_score(scores[j]);
    }
    fputs("},\"total\":", stdout);
    print_score(score_total(scores));
    putchar('}');
  }
  puts("}}");
}

enum cmb_field {
  field_event,
  field_solution,
  field_ell,
  field_tt,
  field_ee,
  field_bb,
  field_te,
  field_phi,
  field_count
};
struct spectrum_record {
  unsigned seen;
  int which, point, metadata, ell;
  real_t value[field_count];
};

static int read_member(void *context, const char *key,
		       const cmb_json_value_t *value)
{
  static const char *const keys[field_count] = {
      "event", "solution", "ell", "tt", "ee", "bb", "te", "phi_phi"};
  struct spectrum_record *record = context;
  if (!strcmp(key, "likelihood_scope"))
    record->metadata = 1;
  size_t i = 0;
  while (i < field_count && strcmp(key, keys[i]))
    ++i;
  if (i == field_count)
    return 0;
  if (record->seen & (1u << i))
    return 1;
  record->seen |= 1u << i;
  if (i == field_event || i == field_solution) {
    if (value->kind != CMB_JSON_STRING)
      return 1;
    const char *text = value->text;
    if (i == field_event) {
      record->point = !strcmp(text, "cmb_point");
      record->metadata = !strcmp(text, "cmb_c_scalar") ||
			 !strcmp(text, "cmb_lens_cross") ||
			 !strcmp(text, "cmb_vectors");
    } else {
      for (int j = 0; j < solution_count; ++j)
	if (!strcmp(text, solutions[j]))
	  record->which = j;
    }
  } else if (i == field_ell) {
    if (value->kind != CMB_JSON_INTEGER || value->number < 2 ||
	value->number > CMB_HIGH_MAX_ELL)
      return 1;
    record->ell = (int)value->number;
  } else {
    if (value->kind != CMB_JSON_NUMBER && value->kind != CMB_JSON_INTEGER)
      return 1;
    record->value[i] = value->number;
  }
  return 0;
}

/* Require consecutive multipoles in each solution. Ignore the run
 * summary, previous scores and optional cross spectra in a --points file. */
static int read_cmb_record(const char *line, cmb_point_t *rows[solution_count],
			   int next[solution_count])
{
  struct spectrum_record record = {.which = -1};
  if (cmb_json_fields(line, read_member, &record))
    return 1;
  if (!record.point)
    return !record.metadata;
  int which = record.which;
  if (record.seen != (1u << field_count) - 1 || which < 0 ||
      record.ell != next[which])
    return 1;
  const real_t *v = record.value;
  rows[which][next[which]++] = (cmb_point_t){
      v[field_tt], v[field_ee], v[field_bb], v[field_te], v[field_phi]};
  return 0;
}

int cmb_print_planck_file(const cmb_options_t *options, const char *path)
{
  if (!path || !options ||
      !(options->planck_low || options->planck_lensing || options->planck_plik))
    return 1;
  enum { capacity = CMB_HIGH_MAX_ELL + 1 };
  FILE *fp = open_data(path);
  char *line = malloc(CLI_FILE_READ_MAX + 1);
  cmb_point_t *points = calloc(solution_count * capacity, sizeof *points);
  int rc = 1, next[] = {2, 2};
  if (!fp || !line || !points)
    goto done;
  cmb_point_t *rows[] = {points, points + capacity};
  for (size_t number = 1;; ++number) {
    int c;
    size_t size = 0;
    while ((c = fgetc(fp)) != EOF && c != '\n') {
      if (!c || size == CLI_FILE_READ_MAX) {
	fprintf(stderr, "Invalid CMB record length or NUL at line %zu\n",
		number);
	goto done;
      }
      line[size++] = (char)c;
    }
    line[size] = '\0';
    if (strspn(line, " \t\r") != size && read_cmb_record(line, rows, next)) {
      fprintf(stderr, "Invalid CMB spectrum record at line %zu\n", number);
      goto done;
    }
    if (c == EOF)
      break;
  }
  if (ferror(fp) || next[0] != next[1] || next[0] <= 2)
    goto done;
  cmb_options_t settings = *options;
  settings.lmax = next[0] - 1;
  planck_result_t scores;
  if (evaluate_planck(&settings, rows[0], rows[1], &scores))
    goto done;
  print_planck(&scores);
  rc = fflush(stdout) || ferror(stdout);
done:
  if (rc)
    fprintf(stderr,
	    "Cannot score %s. Expected paired --points JSONL through "
	    "the last multipole of each selected product.\n",
	    path);
  if (fp)
    fclose(fp);
  free(line);
  free(points);
  return rc;
}

static int print_cmb_points(int lmax, const cmb_point_t *lqc,
			    const cmb_point_t *gr)
{
  const cmb_point_t *spectra[] = {lqc, gr};
  for (int solution = 0; solution < solution_count; ++solution) {
    const cmb_point_t *row = spectra[solution];
    for (int ell = 2; ell <= lmax; ++ell, ++row)
      printf("{\"event\":\"cmb_point\",\"solution\":\"%s\",\"ell\":%d,"
	     "\"tt\":%s,\"ee\":%s,\"bb\":%s,"
	     "\"te\":%s,\"phi_phi\":%s}\n",
	     solutions[solution], ell, REAL_TEXT(row->tt), REAL_TEXT(row->ee),
	     REAL_TEXT(row->bb), REAL_TEXT(row->te), REAL_TEXT(row->phi_phi));
  }
  return fflush(stdout) || ferror(stdout);
}

/** Populate an inclusive logarithmic grid of physical wavenumbers in Mpc^-1. */
static void cmb_log_k_grid(real_t k_min, real_t k_max, size_t count, real_t *k)
{
  real_t log_min = real_log(k_min), span = real_log(k_max) - log_min;

  for (size_t i = 0; i < count; ++i)
    k[i] = i == 0 ? k_min
	   : i + 1 == count
	       ? k_max
	       : real_exp(log_min + span * (real_t)i / (count - 1));
}

static size_t nonlinear_mode_count(const cmb_c_projection_t *projection,
				   real_t accuracy, int lensing, real_t limit,
				   size_t count)
{
  if (!real_isfinite(limit) || limit < projection->k_max)
    return 0;
  if (limit == projection->k_max)
    return count;
  if (!projection->halofit || projection->omk < 0.)
    return 0;
  real_t density =
      accuracy * policy_constants.cmb_history.nonlinear_high_k_density;
  if (!lensing)
    density *= policy_constants.cmb_history.nonlinear_transfer_boost;
  real_t extra = density * (real_log(limit) - real_log(projection->k_max));
  if (!(extra >= 0. && extra < ANGULAR_GRID_MAX_NODES))
    return 0;
  return count + (size_t)extra + 1;
}

static int sample_primordial_grid(const cmb_primordial_t *primordial,
				  size_t count, const real_t *k,
				  transfer_power_t *power, int tensors)
{
  const cmb_primordial_point_t *rows = primordial->rows;
  size_t n = (size_t)primordial->node_count;
  real_t *values;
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

static int c_scalar_grid(const cmb_primordial_t *primordial, real_t k_min,
			 real_t k_max, size_t count, real_t *k,
			 transfer_power_t *power, int tensors)
{
  cmb_log_k_grid(k_min, k_max, count, k);
  return sample_primordial_grid(primordial, count, k, power, tensors);
}

static void add_angular_power(cmb_point_t *row, const angular_power_t *p,
			      real_t scale)
{
  row->tt += p->tt * scale;
  row->ee += p->ee * scale;
  row->bb += p->bb * scale;
  row->te += p->te * scale;
}

static int add_c_tensors(const cmb_cosmology_t *cosmology,
			 const cmb_history_t *history, const real_t *k,
			 const transfer_power_t *power, size_t k_count,
			 int lmax, cmb_point_t *lqc, cmb_point_t *gr)
{
  if (lmax < 2 || lmax > ANGULAR_GRID_MAX_ELL)
    return 1;
  size_t count = (size_t)lmax - 1;
  int *ells = malloc(count * sizeof *ells);
  angular_result_t *spectra = malloc(count * sizeof *spectra);
  real_t scale = equation_cmb_microkelvin(cosmology->temperature);
  int rc = 1;

  if (!ells || !spectra)
    goto out_free;
  scale *= scale;
  for (size_t i = 0; i < count; ++i)
    ells[i] = (int)i + 2;
  if (camb_tensor_spectra(cosmology, history, ells, count, k, power, k_count,
			  REAL_C(1.) / cosmology->accuracy, spectra))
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
				     real_t accuracy, size_t *epochs,
				     size_t count)
{
  real_t maximum_redshift =
      accuracy >= policy_constants.cmb_history.nonlinear_high_accuracy_boost
	  ? policy_constants.cmb_history.nonlinear_high_accuracy_redshift
	  : policy_constants.cmb_history.nonlinear_start_redshift;
  size_t node = 0;

  if (count < 2 || count > history->count)
    return 1;
  for (size_t j = 0; j + 1 < count; ++j) {
    real_t redshift = maximum_redshift * (count - 1 - j) / count;
    real_t target = equation_scale_factor(redshift);
    size_t last_available = history->count - (count - j);

    while (node < last_available &&
	   real_fabs(history->background[node + 1].a - target) <
	       real_fabs(history->background[node].a - target))
      ++node;
    epochs[j] = node++;
  }
  epochs[count - 1] = history->count - 1;
  return 0;
}

/** Evaluate the analytic primordial spectrum at each physical wavenumber. */
static int sample_power_law_grid(const camb_initial_power_law_t *power_law,
				 size_t k_count, const real_t *k,
				 transfer_power_t *power)
{
  for (size_t i = 0; i < k_count; ++i) {
    real_t tensor;
    power[i] = (transfer_power_t){0};
    if (camb_initial_power_law(power_law, k[i], &power[i].scalar, &tensor))
      return 1;
    power[i].gr_scalar = power[i].scalar;
    power[i].tensor = power[i].gr_tensor = tensor;
  }

  return 0;
}

static int power_law_grid(const camb_initial_power_law_t *power_law,
			  real_t k_min, real_t k_max, size_t k_count, real_t *k,
			  transfer_power_t *power)
{
  cmb_log_k_grid(k_min, k_max, k_count, k);
  return sample_power_law_grid(power_law, k_count, k, power);
}

/** Find the full closed eigenmode range whose physical k lies in the band. */
static size_t closed_mode_range(real_t curvature, real_t k_min, real_t k_max,
				real_t eigenvalue_shift, int lmax,
				real_t *first_mode)
{
  real_t inverse_radius = real_sqrt(curvature);
  real_t offset = real_sqrt(eigenvalue_shift);
  real_t first =
      real_fmax(3., real_ceil(real_hypot(k_min / inverse_radius, offset)));
  real_t last = real_floor(real_hypot(k_max / inverse_radius, offset));
  real_t count = last - first + 1.;

  if (!(count >= 3. && count <= ANGULAR_GRID_MAX_NODES) || last <= lmax ||
      last >= REAL_C(1.) / REAL_EPSILON)
    return 0;
  *first_mode = first;
  return (size_t)count;
}

/** Sample tensor power on its own physical band, with k^2 = q^2 - 3K. */
static int add_curved_c_tensors(const cmb_options_t *options,
				const cmb_primordial_t *primordial,
				const cmb_history_t *history, cmb_point_t *rows,
				cmb_point_t *gr)
{
  const cmb_c_projection_t *projection = options->c_projection;
  const camb_initial_power_law_t *power_law = projection->power_law;
  real_t curvature = history->spatial_curvature;
  real_t k_min = projection->k_min, k_max = projection->k_max;
  real_t first_mode = 0., q_min = 0., q_max = 0.;
  size_t count = projection->k_count;
  int rc = 1;

  if (curvature > 0.) {
    count = closed_mode_range(curvature, k_min, k_max, 3., options->lmax,
			      &first_mode);
    if (!count)
      return 1;
  } else {
    real_t cutoff = real_sqrt(-3. * curvature);
    real_t today = history->background[history->count - 1].eta;

    if (k_max <= cutoff)
      return 1;
    q_min = policy_constants.camb_sampling.minimum_phase /
	    (today * options->cosmology.accuracy);
    if (k_min > cutoff)
      q_min = real_fmax(q_min, equation_root_difference(k_min, cutoff));
    q_max = equation_root_difference(k_max, cutoff);
    if (!(q_max > q_min))
      return 1;
  }
  real_t *k = malloc(count * sizeof *k);
  transfer_power_t *power = malloc(count * sizeof *power);
  if (!k || !power)
    goto out_free;
  if (curvature > 0.) {
    for (size_t i = 0; i < count; ++i) {
      real_t nu = first_mode + (real_t)i;

      k[i] = real_sqrt(curvature) * real_sqrt(nu * nu - 3.);
    }
  } else {
    cmb_log_k_grid(q_min, q_max, count, k);
    real_t cutoff = real_sqrt(-3. * curvature);
    for (size_t i = 0; i < count; ++i)
      k[i] = real_fmin(k_max, real_fmax(k_min, real_hypot(k[i], cutoff)));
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
  real_t center = equation_scale_factor(window->redshift);
  *first = 0;
  while (*first + 1 < history->count &&
	 history->background[*first + 1].a <
	     center - policy_constants.cmb_history.window_scan_sigmas *
			  window->sigma)
    ++*first;
  *last = *first;
  while (*last + 1 < history->count &&
	 history->background[*last].a <
	     center + policy_constants.cmb_history.window_scan_sigmas *
			  window->sigma)
    ++*last;
}

/** Build the shared history used by the standalone spectra solvers. */
static int cmb_spectra_history(const cmb_options_t *options, real_t omk,
			       real_t w0, real_t wa, cmb_history_t *out)
{
  size_t count = policy_constants.cmb_history.standard_node_count;
  size_t prefix = policy_constants.cmb_history.early_prefix_count;
  real_t initial_a = policy_constants.cmb_history.minimum_initial_a;
  return camb_cmb_history_build_reionization(
      &options->cosmology, omk, w0, wa, count, initial_a, prefix,
      exponential_profile(options), options->tanh_reionization_width,
      options->fixed_reionization_redshift, options->omit_helium_second,
      options->helium_reionization, options->reionization_fraction, out);
}

int cmb_print_21cm(const cmb_options_t *options,
		   const cmb_primordial_t *primordial,
		   const camb_initial_power_law_t *power_law,
		   const camb_gaussian_window_t *line,
		   const camb_gaussian_window_t *other, real_t k_min,
		   real_t k_max, size_t k_count, real_t w0, real_t wa,
		   unsigned line_terms)
{
  cmb_history_t history = {0};
  int rc = 1;
  if (!options || !line || (power_law && primordial) ||
      (!power_law &&
       (!primordial || !primordial->rows || primordial->node_count < 2)) ||
      !(line->redshift > 0.) || !(line->sigma > 0.) ||
      (other && (!(other->redshift > 0.) || !(other->sigma > 0.))) ||
      !(k_min > 0. && k_min < k_max) || !real_isfinite(k_max) || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES || options->lmax < 2 ||
      options->lmax > ANGULAR_GRID_MAX_ELL)
    return 1;
  size_t count = (size_t)options->lmax - 1;
  real_t *k = malloc(k_count * sizeof *k);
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
  real_t step_scale = REAL_C(1.) / options->cosmology.accuracy;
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
    real_t lqc = fractional ? row->lqc_cl_fractional : row->lqc_cl_mk2;
    real_t gr = fractional ? row->gr_cl_fractional : row->gr_cl_mk2;
    if (polarized) {
      real_t lqc_ee = fractional ? row->ee_fractional : row->ee_mk2;
      real_t gr_ee = fractional ? row->gr_ee_fractional : row->gr_ee_mk2;
      real_t lqc_te = fractional ? row->te_fractional : row->te_mk2;
      real_t gr_te = fractional ? row->gr_te_fractional : row->gr_te_mk2;
      printf(
	  "{\"event\":\"cmb_21cm\",\"ell\":%d,\"lqc_cl_%s\":%s,\"gr_cl_%s\":%s,"
	  "\"lqc_ee_%s\":%s,\"gr_ee_%s\":%s,"
	  "\"lqc_te_%s\":%s,\"gr_te_%s\":%s}",
	  ells[i], unit, REAL_TEXT(lqc), unit, REAL_TEXT(gr), unit,
	  REAL_TEXT(lqc_ee), unit, REAL_TEXT(gr_ee), unit, REAL_TEXT(lqc_te),
	  unit, REAL_TEXT(gr_te));
    } else {
      printf("{\"event\":\"%s\",\"ell\":%d,\"lqc_cl_%s\":%s,"
	     "\"gr_cl_%s\":%s}",
	     other ? "cmb_21cm_cross" : "cmb_21cm", ells[i], unit,
	     REAL_TEXT(lqc), unit, REAL_TEXT(gr));
    }
    putchar('\n');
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
		      const cmb_primordial_t *primordial,
		      const camb_initial_power_law_t *power_law,
		      const camb_source_window_t *counts,
		      const camb_source_window_t *lensing,
		      const camb_count_terms_t *terms, real_t k_min,
		      real_t k_max, size_t k_count, real_t w0, real_t wa)
{
  cmb_history_t history = {0};
  real_t *k = NULL;
  transfer_power_t *power = NULL;
  int *ells = NULL;
  camb_window_spectrum_t *spectra = NULL;
  int rc = 1;

  if (!options || !counts || !lensing || (power_law && primordial) ||
      (!power_law &&
       (!primordial || !primordial->rows || primordial->node_count < 2)) ||
      !(k_min > 0. && k_min < k_max) || !real_isfinite(k_max) || k_count < 3 ||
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
	  k, power, k_count, REAL_C(1.) / options->cosmology.accuracy,
	  options->scalar_initial, spectra))
    goto out;
  for (size_t i = 0; i < count; ++i) {
    const camb_window_spectrum_t *row = spectra + i;
    printf("{\"event\":\"cmb_source_window\",\"ell\":%d,"
	   "\"lqc\":{\"counts_counts\":%s,\"potential_potential\":"
	   "%s,"
	   "\"counts_potential\":%s},"
	   "\"gr\":{\"counts_counts\":%s,\"potential_potential\":%s,"
	   "\"counts_potential\":%s}}",
	   ells[i], REAL_TEXT(row->lqc.counts_counts),
	   REAL_TEXT(row->lqc.potential_potential),
	   REAL_TEXT(row->lqc.counts_potential),
	   REAL_TEXT(row->gr.counts_counts),
	   REAL_TEXT(row->gr.potential_potential),
	   REAL_TEXT(row->gr.counts_potential));
    putchar('\n');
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
static real_t interpolate_matter_power(real_t left, real_t right, real_t weight)
{
  if (left > 0. && right > 0.)
    return real_exp((1. - weight) * real_log(left) + weight * real_log(right));
  return (1. - weight) * left + weight * right;
}

/** Print the finite-band rms on the refined and nested k grids. */
static int print_matter_sigma(const real_t *k,
			      const camb_matter_power_t *linear, size_t count,
			      real_t z, real_t radius_h_mpc, real_t h)
{
  real_t result[2][2], growth[2][2];
  real_t *column = malloc(count * sizeof *column);
  if (!column)
    return 1;
  real_t radius_mpc = radius_h_mpc / h;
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
  printf("{\"event\":\"cmb_matter_sigma\",\"z\":%s,"
	 "\"radius_mpc_over_h\":%s,\"k_min_mpc_inv\":%s,"
	 "\"k_max_mpc_inv\":%s,\"lqc_sigma\":%s,\"gr_sigma\":%s,"
	 "\"lqc_nested_sigma\":%s,\"gr_nested_sigma\":%s,"
	 "\"lqc_fsigma\":%s,\"gr_fsigma\":%s,"
	 "\"lqc_nested_fsigma\":%s,\"gr_nested_fsigma\":%s}\n",
	 REAL_TEXT(z), REAL_TEXT(radius_h_mpc), REAL_TEXT(k[0]),
	 REAL_TEXT(k[count - 1]), REAL_TEXT(result[0][0]),
	 REAL_TEXT(result[1][0]), REAL_TEXT(result[0][1]),
	 REAL_TEXT(result[1][1]), REAL_TEXT(growth[0][0]),
	 REAL_TEXT(growth[1][0]), REAL_TEXT(growth[0][1]),
	 REAL_TEXT(growth[1][1]));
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
static void print_matter_transfers(real_t k, real_t h, real_t weight,
				   const camb_matter_transfer_t *lo,
				   const camb_matter_transfer_t *hi,
				   real_t divisor)
{
#define TRANSFER(member)                                                       \
  ((lo->member + weight * (hi->member - lo->member)) / divisor)
  printf(",\"transfers\":{\"k_h_mpc_inv\":%s,\"cdm\":%s,\"baryon\":%s,"
	 "\"photon\":%s,\"nu\":%s,\"mass_nu\":%s,\"total\":%s,"
	 "\"no_nu\":%s,\"total_de\":%s,\"weyl\":%s,\"v_cdm\":%s,"
	 "\"v_b\":%s,\"v_b_minus_v_c\":%s}",
	 REAL_TEXT(k / h), REAL_TEXT(TRANSFER(cdm)),
	 REAL_TEXT(TRANSFER(baryon)), REAL_TEXT(TRANSFER(photon)),
	 REAL_TEXT(TRANSFER(massless)), REAL_TEXT(TRANSFER(massive)),
	 REAL_TEXT(TRANSFER(total)), REAL_TEXT(TRANSFER(non_neutrino)),
	 REAL_TEXT(TRANSFER(total_de)), REAL_TEXT(TRANSFER(k2_weyl)),
	 REAL_TEXT(TRANSFER(newtonian_cdm_velocity)),
	 REAL_TEXT(TRANSFER(newtonian_baryon_velocity)),
	 REAL_TEXT(TRANSFER(baryon_cdm_velocity)));
#undef TRANSFER
}

static void print_time_sample(const camb_time_sample_t *sample, real_t k,
			      real_t h, const real_t *requested_z)
{
  printf("{\"event\":\"cmb_evolution_point\",\"k_mpc_inv\":%s,\"eta_mpc\":%s,"
	 "\"a\":%s,\"eta_k\":%s,\"conformal_hubble_mpc_inv\":%s,"
	 "\"growth\":",
	 REAL_TEXT(k), REAL_TEXT(sample->eta_mpc), REAL_TEXT(sample->a),
	 REAL_TEXT(sample->eta_k), REAL_TEXT(sample->conformal_hubble));
  printf("%s", REAL_TEXT(sample->growth));
  if (requested_z)
    printf(",\"requested_z\":%s", REAL_TEXT(*requested_z));
  printf(
      ",\"v_g\":%s,\"pi_g\":%s,\"E_2\":%s,\"v_r\":%s,"
      "\"dopacity\":%s,\"ddopacity\":%s,\"dvisibility\":%s,"
      "\"ddvisibility\":%s,\"T_source\":%s,\"E_source\":%s,"
      "\"phi_source\":%s,\"isw\":%s,\"monopole\":%s,"
      "\"doppler\":%s,\"quadrupole\":%s",
      REAL_TEXT(sample->photon_velocity), REAL_TEXT(sample->photon_quadrupole),
      REAL_TEXT(sample->polarization_e2), REAL_TEXT(sample->massless_velocity),
      REAL_TEXT(sample->opacity_dot), REAL_TEXT(sample->opacity_ddot),
      REAL_TEXT(sample->visibility_dot), REAL_TEXT(sample->visibility_ddot),
      REAL_TEXT(sample->temperature_source),
      REAL_TEXT(sample->polarization_source), REAL_TEXT(sample->lensing_source),
      REAL_TEXT(sample->isw), REAL_TEXT(sample->monopole),
      REAL_TEXT(sample->doppler), REAL_TEXT(sample->quadrupole));
  print_matter_transfers(k, h, 0., &sample->transfer, &sample->transfer, 1.);
  puts("}");
}

int cmb_print_time_evolution(const cmb_options_t *options, real_t omk,
			     real_t w0, real_t wa, real_t k, int full_radiation,
			     int integrate_massive)
{
  cmb_history_t history = {0};
  camb_time_sample_t *samples = NULL;
  int rc = 1;

  if (!options || !(k > 0.) || !real_isfinite(k) ||
      !(options->cosmology.accuracy >= CAMB_MIN_BOOST &&
	options->cosmology.accuracy <= CAMB_MAX_BOOST) ||
      cmb_spectra_history(options, omk, w0, wa, &history))
    return 1;
  history.radiation = full_radiation ? CAMB_RADIATION_FULL : CAMB_RADIATION_CMB;
  history.integrate_massive = integrate_massive;
  if (cmb_history_set_mode_range(&history, k, options->cosmology.accuracy))
    goto out_free;
  const camb_evolution_grid_t *grid = options->evolution_grid;
  size_t count = grid ? grid->count : history.count;
  if (!count || count > SIZE_MAX / sizeof *samples)
    goto out_free;
  samples = malloc(count * sizeof *samples);
  if (!samples)
    goto out_free;
  camb_time_sample_t present;
  real_t step = REAL_C(1.) / options->cosmology.accuracy;
  if (grid) {
    if (camb_scalar_evolution_samples(&options->cosmology, &history, k,
				      options->scalar_initial, step, grid,
				      samples, &present)) {
      fprintf(stderr,
	      "Cannot sample the scalar mode at the requested epochs\n");
      goto out_free;
    }
  } else {
    if (camb_scalar_time_evolution(&options->cosmology, &history, k,
				   options->scalar_initial, step, samples))
      goto out_free;
    present = samples[count - 1];
  }

  real_t h = equation_reduced_hubble(options->cosmology.hubble);
  size_t first = grid ? 0 : policy_constants.cmb_history.early_prefix_count;
  printf("{\"event\":\"cmb_evolution\",\"k_mpc_inv\":%s,\"count\":%zu,"
	 "\"eta_max_visibility_mpc\":%s,\"transfer_normalization\":\"raw\","
	 "\"full_radiation\":%d,\"integrate_massive\":%d",
	 REAL_TEXT(k), count - first,
	 REAL_TEXT(cmb_recombination_peak(&history)), full_radiation,
	 integrate_massive);
  if (grid)
    printf(",\"sampling\":\"%s\"",
	   grid->axis == CAMB_TIME_REDSHIFT ? "redshift" : "conformal_time");
  const camb_matter_transfer_t *today = &present.transfer;
  print_matter_transfers(k, h, 0., today, today, 1.);
  puts("}");
  if (grid || options->print_points)
    for (size_t i = first; i < count; ++i) {
      if (options->cancelled && options->cancelled())
	goto out_free;
      const real_t *z =
	  grid && grid->axis == CAMB_TIME_REDSHIFT ? grid->values + i : NULL;
      print_time_sample(samples + i, k, h, z);
    }
  rc = fflush(stdout) || ferror(stdout);

out_free:
  free(samples);
  cmb_history_release(&history);
  return rc;
}

int cmb_print_matter_power(const cmb_options_t *options,
			   const cmb_primordial_t *primordial, real_t redshift,
			   int second_order, real_t sigma_radius_h_mpc)
{
  if (!options || !options->c_projection || !(redshift >= 0.) ||
      !real_isfinite(redshift) || !(sigma_radius_h_mpc >= 0.) ||
      !real_isfinite(sigma_radius_h_mpc))
    return 1;
  const cmb_c_projection_t *projection = options->c_projection;
  const camb_initial_power_law_t *power_law = projection->power_law;
  const camb_external_nonlinear_t *external = projection->external_nonlinear;
  if ((external && (second_order || projection->halofit)) ||
      (second_order && projection->halofit))
    return 1;
  const cmb_cosmology_t *cosmology = &options->cosmology;
  size_t count = projection->k_count;
  real_t k_min = projection->k_min, k_max = projection->k_max;
  real_t first_mode = 0.;
  real_t h = equation_reduced_hubble(cosmology->hubble);
  real_t a = equation_scale_factor(redshift);
  if (!(h > 0.) || !real_isfinite(h) || count < 3 || !(count % 2) ||
      count > ANGULAR_GRID_MAX_NODES ||
      !(projection->k_min > 0. && projection->k_min < projection->k_max) ||
      !real_isfinite(projection->k_max) ||
      !(cosmology->accuracy >= CAMB_MIN_BOOST &&
	cosmology->accuracy <= CAMB_MAX_BOOST) ||
      (power_law ? primordial != NULL : (!primordial || !primordial->rows)))
    return 1;

  cmb_history_t history = {0};
  if (cmb_spectra_history(options, projection->omk, projection->w0,
			  projection->wa, &history))
    return 1;
  history.high_precision_transfer = 1;
  history.integrate_massive = projection->integrate_massive;
  history.radiation = projection->full_radiation ? CAMB_RADIATION_FULL
						 : CAMB_RADIATION_TRANSFER;
  real_t curvature = history.spatial_curvature;
  if (curvature > 0.) {
    count = closed_mode_range(curvature, k_min, k_max, 1., 0, &first_mode);
    if (!count) {
      cmb_history_release(&history);
      return 1;
    }
  } else if (curvature < 0.) {
    k_min = real_fmax(k_min, real_nextafter(real_sqrt(-curvature), INFINITY));
    if (k_min >= k_max) {
      cmb_history_release(&history);
      return 1;
    }
  }
  real_t limit =
      nonlinear_k_limit(projection, cosmology->accuracy, 0, redshift);
  size_t modes =
      nonlinear_mode_count(projection, cosmology->accuracy, 0, limit, count);
  if (!modes) {
    cmb_history_release(&history);
    return 1;
  }
  real_t *k = malloc(modes * sizeof *k);
  transfer_power_t *power = malloc(modes * sizeof *power);
  camb_matter_power_t *linear = malloc(2 * modes * sizeof *linear);
  camb_matter_transfer_t *transfers =
      projection->print_transfers ? malloc(2 * modes * sizeof *transfers)
				  : NULL;
  real_t *input = NULL;
  camb_second_order_ratio_t *ratios = NULL;
  camb_matter_amplitude_t *halofit = NULL;
  int rc = 1;
  if (!k || !power || !linear || (projection->print_transfers && !transfers))
    goto out;
  if (curvature > 0.) {
    for (size_t i = 0; i < count; ++i) {
      real_t nu = first_mode + (real_t)i;

      k[i] = real_sqrt(curvature) * real_sqrt((nu - 1.) * (nu + 1.));
    }
  } else {
    cmb_log_k_grid(k_min, k_max, count, k);
  }
  if (modes > count)
    cmb_log_k_grid(k_max, limit, modes - count + 1, k + count - 1);
  if (cmb_history_set_mode_range(&history, k[modes - 1], cosmology->accuracy))
    goto out;
  if ((power_law ? sample_power_law_grid(power_law, modes, k, power)
		 : sample_primordial_grid(primordial, modes, k, power, 0)) ||
      a < history.background[0].a)
    goto out;
  size_t upper = 1;
  while (upper + 1 < history.count && history.background[upper].a < a)
    ++upper;
  const size_t epochs[] = {upper - 1, upper};
  if (camb_matter_grid(cosmology, &history, options->scalar_initial, epochs, 2,
		       k, power, modes, REAL_C(1.) / cosmology->accuracy,
		       projection->workers, linear, transfers))
    goto out;

  real_t left = history.background[upper - 1].a;
  real_t weight = (a - left) / (history.background[upper].a - left);
  for (size_t i = 0; i < modes; ++i) {
    camb_matter_power_t first = linear[i], last = linear[modes + i];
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
    halofit = malloc(modes * sizeof *halofit);
    if (!halofit ||
	camb_matter_halofit_growth_at(
	    cosmology, &history, a, k, modes, linear, projection->halofit,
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
    real_t *power_h = input + count;
    real_t volume = h * h * h;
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
  unsigned massive_species = cmb_massive_species(cosmology);
  for (size_t i = 0; i < count; ++i) {
    printf("{\"event\":\"cmb_matter_power\",\"z\":%s,\"k_mpc_inv\":%s,"
	   "\"massive_neutrinos\":%u,\"nu_hierarchy\":\"%s\","
	   "\"sum_mnu_ev\":%s,\"meff_sterile_ev\":%s,"
	   "\"integrate_massive\":%d,\"full_radiation\":%d,"
	   "\"lqc_linear_mpc3\":%s,\"gr_linear_mpc3\":%s,"
	   "\"lqc_cb_mpc3\":%s,\"gr_cb_mpc3\":%s,"
	   "\"lqc_density_velocity_mpc3\":%s,\"gr_density_velocity_mpc3\":%s",
	   REAL_TEXT(redshift), REAL_TEXT(k[i]), massive_species,
	   camb_neutrino_hierarchy_name(cosmology->neutrino_hierarchy),
	   REAL_TEXT(cosmology->sum_mnu), REAL_TEXT(cosmology->sterile_mass_ev),
	   projection->integrate_massive, projection->full_radiation,
	   REAL_TEXT(linear[i].total), REAL_TEXT(linear[i].gr_total),
	   REAL_TEXT(linear[i].non_neutrino),
	   REAL_TEXT(linear[i].gr_non_neutrino),
	   REAL_TEXT(linear[i].density_velocity),
	   REAL_TEXT(linear[i].gr_density_velocity));
    if (transfers)
      print_matter_transfers(k[i], h, weight, transfers + i,
			     transfers + modes + i, k[i] * k[i]);

    if (second_order) {
      const camb_second_order_ratio_t *lqc = ratios + i;
      const camb_second_order_ratio_t *gr = power_law ? lqc : lqc + count;
      printf(",\"lqc_second_order_mpc3\":%s,\"gr_second_order_mpc3\":%s,"
	     "\"lqc_velocity_ratio\":%s,\"gr_velocity_ratio\":%s,"
	     "\"lqc_density_velocity_ratio\":%s,\"gr_density_velocity_ratio\":"
	     "%s",
	     REAL_TEXT(linear[i].total * lqc->density * lqc->density),
	     REAL_TEXT(linear[i].gr_total * gr->density * gr->density),
	     REAL_TEXT(lqc->velocity), REAL_TEXT(gr->velocity),
	     REAL_TEXT(lqc->density_velocity), REAL_TEXT(gr->density_velocity));
    }
    if (halofit) {
      real_t lqc = (linear[i].total * halofit[i].lqc) * halofit[i].lqc;
      real_t gr = (linear[i].gr_total * halofit[i].gr) * halofit[i].gr;
      if (!real_isfinite(lqc) || !real_isfinite(gr))
	goto out;
      printf(",\"nonlinear_k_max_mpc_inv\":%s,"
	     "\"nonlinear_model\":\"%s\",\"lqc_halofit_"
	     "mpc3\":%s,\"gr_halofit_mpc3\":%s",
	     REAL_TEXT(limit), halofit_label(projection->halofit),
	     REAL_TEXT(lqc), REAL_TEXT(gr));
    }
    if (external) {
      real_t ratio, lqc, gr;
      if (camb_external_nonlinear_ratio(external, k[i] / h, redshift, &ratio))
	goto out;
      lqc = (linear[i].total * ratio) * ratio;
      gr = (linear[i].gr_total * ratio) * ratio;
      if (!real_isfinite(lqc) || !real_isfinite(gr))
	goto out;
      printf(",\"external_amplitude_ratio\":%s,"
	     "\"lqc_external_mpc3\":%s,\"gr_external_mpc3\":%s",
	     REAL_TEXT(ratio), REAL_TEXT(lqc), REAL_TEXT(gr));
    }
    if (projection->omk != 0.)
      printf(",\"omk\":%s", REAL_TEXT(projection->omk));

    puts("}");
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

struct projection_report {
  size_t k_count, source_count, time_count, ell_count, matter_count;
  real_t k_min, k_max, nonlinear_k_max, maximum_phase;
  unsigned limber_phi_lmin;
};

/* CAMB extends the matter fit beyond the CMB transfer band. An explicit
 * user limit is an exact endpoint. A primordial table is never extrapolated. */
static int sampled_matter_grid(const cmb_c_projection_t *support,
			       const cmb_history_t *history,
			       const camb_scalar_sampling_t *grid,
			       real_t target, camb_axis_t *matter)
{
  const camb_axis_t *source = &grid->source_k;
  if (support->power_law && !support->nonlinear_k_max)
    return camb_matter_sampling(history, source, target, grid->accuracy, 0,
				matter);
  size_t modes =
      nonlinear_mode_count(support, grid->accuracy, 1, target, source->count);
  if (!modes || modes > ANGULAR_GRID_MAX_NODES)
    return 1;
  real_t *k = malloc(modes * sizeof *k);
  if (!k)
    return 1;
  if (modes > source->count)
    cmb_log_k_grid(support->k_max, target, modes - source->count + 1,
		   k + source->count - 1);
  memcpy(k, source->points, source->count * sizeof *k);
  *matter = (camb_axis_t){.count = modes, .points = k};
  return 0;
}

static int sample_scalar_power(const cmb_c_projection_t *projection,
			       const cmb_primordial_t *primordial,
			       const camb_axis_t *axis, transfer_power_t *out)
{
  if (projection->power_law)
    return sample_power_law_grid(projection->power_law, axis->count,
				 axis->points, out);
  return sample_primordial_grid(primordial, axis->count, axis->points, out, 0);
}

/* Unlike a nested k quadrature, the CAMB projection evolves a sparse set of
 * sources once, then interpolates them at each line-of-sight wavenumber. */
static int project_camb_grid(const cmb_options_t *options,
			     const cmb_primordial_t *primordial,
			     cmb_history_t *history, cmb_point_t *rows,
			     cmb_point_t *gr, struct projection_report *report,
			     camb_lensing_cross_t *cross)
{
  const cmb_c_projection_t *projection = options->c_projection;
  const cmb_cosmology_t *cosmology = &options->cosmology;
  int last = projection->lens_lmax;
  real_t requested = projection->camb_max_k_eta;
  if (projection->omk || projection->tensors || projection->acoustic_grid ||
      projection->k_count || projection->k_min || projection->k_max ||
      !(requested >= last &&
	requested <= policy_constants.camb_sampling.maximum_phase))
    return 1;
  real_t today = history->background[history->count - 1].eta;
  real_t phase = equation_camb_scalar_phase(last, requested);
  cmb_c_projection_t support = *projection;
  support.k_max = phase / today;
  int fit = projection->halofit != 0;
  int nonlinear = fit || projection->external_nonlinear;
  real_t target = support.k_max, limit = target;
  if (fit) {
    if (projection->nonlinear_k_max)
      limit = target = projection->nonlinear_k_max;
    else if (projection->power_law) {
      target =
	  real_fmax(target, cosmology->accuracy *
				policy_constants.cmb_history.nonlinear_k_max);
      limit = target * policy_constants.cmb_history.nonlinear_k_overshoot;
    }
  }
  if (!(limit >= support.k_max) || !real_isfinite(limit) ||
      cmb_history_set_mode_range(history, limit, cosmology->accuracy))
    return 1;
  camb_scalar_sampling_t grid = {0};
  if (camb_scalar_sampling(history, last, phase, cosmology->accuracy, &grid))
    return 1;
  camb_axis_t matter = {0};
  transfer_power_t *initial = NULL;
  const camb_axis_t *axis = &grid.integration_k;
  size_t n = axis->count;
  unsigned workers = projection->workers;
  int rc = 1;
  transfer_power_t *power = malloc(n * sizeof *power);
  camb_scalar_transfer_t *sources =
      malloc(grid.source_k.count * grid.time.count * sizeof *sources);
  camb_scalar_transfer_t *transfer =
      malloc(n * grid.ell_count * sizeof *transfer);
  angular_result_t *spectra = malloc((size_t)(last - 1) * sizeof *spectra);
  camb_lensing_power_t *lensing = malloc((size_t)(last - 1) * sizeof *lensing);
  real_t amplitude =
      projection->lensing_amplitude_set ? projection->lensing_amplitude : 1.;
  camb_scalar_run_t run = {.workers = workers,
			   .cross = cross,
			   .sampled_lensing = 1,
			   .accurate_bb = projection->accurate_bb};
  if (!power || !sources || !transfer || !spectra || !lensing ||
      sample_scalar_power(projection, primordial, axis, power))
    goto done;
  if (fit) {
    if (sampled_matter_grid(&support, history, &grid, target, &matter))
      goto done;
    initial = malloc(matter.count * sizeof *initial);
    if (!initial ||
	sample_scalar_power(projection, primordial, &matter, initial))
      goto done;
    limit = matter.points[matter.count - 1];
  }
  camb_source_growth_t growth = {.k = &matter,
				 .power = initial,
				 .version = projection->halofit,
				 .feedback = projection->feedback,
				 .external = projection->external_nonlinear};
  if (camb_nonlinear_source_table(cosmology, history, &grid,
				  options->scalar_initial, workers,
				  nonlinear ? &growth : NULL, sources) ||
      camb_sampled_transfers(&grid, sources, workers, transfer) ||
      camb_sampled_spectra(&grid, transfer, power, cosmology->temperature,
			   spectra, lensing) ||
      camb_scalar_remap(cosmology, spectra, lensing, last, options->lmax, 0,
			amplitude, rows, gr, run))
    goto done;
  if (report)
    *report =
	(struct projection_report){.k_count = n,
				   .source_count = grid.source_k.count,
				   .time_count = grid.time.count,
				   .ell_count = grid.ell_count,
				   .matter_count = matter.count,
				   .k_min = axis->points[0],
				   .k_max = axis->points[n - 1],
				   .nonlinear_k_max = limit,
				   .maximum_phase = grid.maximum_phase,
				   .limber_phi_lmin = grid.limber_phi_lmin};
  rc = 0;
done:
  free(lensing);
  free(spectra);
  free(transfer);
  free(sources);
  free(power);
  free(initial);
  camb_axis_release(&matter);
  camb_scalar_sampling_release(&grid);
  return rc;
}

/** Project CMB spectra and optionally report the actual integration grid. */
static int project_c_scalar(const cmb_options_t *options,
			    const cmb_primordial_t *primordial,
			    cmb_point_t *rows, cmb_point_t *gr,
			    struct projection_report *report,
			    camb_lensing_cross_t *cross)
{
  if (!options || !options->c_projection)
    return 1;
  const cmb_cosmology_t *cosmology = &options->cosmology;
  const cmb_c_projection_t *projection = options->c_projection;
  real_t k_min = projection->k_min, k_max = projection->k_max;
  real_t curvature, first_mode = 0.;
  size_t k_count = projection->k_count;
  int input_lmax = projection->lens_lmax, output_lmax = options->lmax;
  int tensors = projection->tensors;
  const camb_initial_power_law_t *power_law = projection->power_law;
  const camb_external_nonlinear_t *external = projection->external_nonlinear;
  size_t nonlinear_epoch_count = 0;
  size_t *epochs = NULL;
  cmb_history_t history = {0};
  transfer_power_t *power = NULL;
  real_t *k = NULL;
  int rc = 1;

  if (!rows || !gr || (external && projection->halofit) ||
      (power_law ? primordial != NULL
		 : (!primordial || !primordial->rows ||
		    primordial->node_count < 2)) ||
      (!projection->camb_max_k_eta &&
       (!(k_min > 0. && k_min < k_max) || !real_isfinite(k_max) ||
	k_count < 3 || !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES ||
	projection->accurate_bb)) ||
      output_lmax < 2 || input_lmax <= output_lmax ||
      input_lmax > ANGULAR_GRID_MAX_ELL ||
      !(cosmology->accuracy >= CAMB_MIN_BOOST &&
	cosmology->accuracy <= CAMB_MAX_BOOST))
    return 1;
  if (cmb_spectra_history(options, projection->omk, projection->w0,
			  projection->wa, &history))
    goto out_free;
  history.limber_phi_lmin = projection->limber_phi_lmin;
  if (projection->acoustic_grid && history.limber_phi_lmin)
    history.bessel_integral_boost = cosmology->accuracy;
  history.integrate_massive = projection->integrate_massive;
  history.radiation =
      projection->full_radiation ? CAMB_RADIATION_FULL : CAMB_RADIATION_CMB;
  if (history.limber_phi_lmin == 1 ||
      history.limber_phi_lmin > ANGULAR_GRID_MAX_ELL ||
      (projection->acoustic_grid && history.spatial_curvature != 0.))
    goto out_free;
  if (projection->camb_max_k_eta) {
    rc = project_camb_grid(options, primordial, &history, rows, gr, report,
			   cross);
    goto out_free;
  }
  curvature = history.spatial_curvature;
  if (curvature > 0.) {
    k_count =
	closed_mode_range(curvature, k_min, k_max, 1., input_lmax, &first_mode);
    if (!k_count)
      goto out_free;
  } else if (curvature < 0.) {
    k_min = real_fmax(k_min, real_nextafter(real_sqrt(-curvature), INFINITY));
    if (k_min >= k_max)
      goto out_free;
  }
  if (projection->halofit || external)
    nonlinear_epoch_count =
	(size_t)real_lround(cosmology->accuracy *
			    policy_constants.cmb_history.nonlinear_epoch_count);
  real_t limit = nonlinear_k_limit(projection, cosmology->accuracy, 1, 0.);
  size_t modes =
      nonlinear_mode_count(projection, cosmology->accuracy, 1, limit, k_count);
  if (!modes)
    goto out_free;
  k = malloc(modes * sizeof *k);
  power = malloc(modes * sizeof *power);
  if (nonlinear_epoch_count)
    epochs = malloc(nonlinear_epoch_count * sizeof *epochs);
  if (!k || !power || (nonlinear_epoch_count && !epochs))
    goto out_free;
  if (curvature > 0.) {
    for (size_t i = 0; i < k_count; ++i) {
      real_t nu = first_mode + (real_t)i;

      k[i] = real_sqrt(curvature) * real_sqrt((nu - 1.) * (nu + 1.));
    }
  } else if (projection->acoustic_grid) {
    if (camb_acoustic_grid(k_min, k_max, k_count,
			   history.recombination_distance_star_mpc, input_lmax,
			   k))
      goto out_free;
  } else {
    cmb_log_k_grid(k_min, k_max, k_count, k);
  }
  if (modes > k_count)
    cmb_log_k_grid(k_max, limit, modes - k_count + 1, k + k_count - 1);
  if (cmb_history_set_mode_range(&history, k[modes - 1], cosmology->accuracy))
    goto out_free;
  if (power_law ? sample_power_law_grid(power_law, modes, k, power)
		: sample_primordial_grid(primordial, modes, k, power,
					 tensors && curvature == 0.))
    goto out_free;
  if (nonlinear_epoch_count &&
      c_scalar_nonlinear_epochs(&history, cosmology->accuracy, epochs,
				nonlinear_epoch_count))
    goto out_free;
  real_t step = REAL_C(1.) / cosmology->accuracy;
  int failed = camb_scalar_lensed_parallel(
      cosmology, &history, k, power, k_count, input_lmax, output_lmax, step, 0,
      projection->lensing_amplitude_set ? projection->lensing_amplitude : 1.,
      epochs, nonlinear_epoch_count, projection->halofit, projection->feedback,
      external, options->scalar_initial, rows, gr,
      (camb_scalar_run_t){.workers = projection->workers,
			  .cross = cross,
			  .lens_template = projection->lens_template,
			  .matter_k_count = modes});
  if (failed)
    goto out_free;
  if (tensors &&
      (curvature == 0.
	   ? add_c_tensors(cosmology, &history, k, power, k_count, output_lmax,
			   rows, gr)
	   : add_curved_c_tensors(options, primordial, &history, rows, gr)))
    goto out_free;
  if (report)
    *report =
	(struct projection_report){.k_count = k_count,
				   .k_min = k[0],
				   .k_max = k[k_count - 1],
				   .nonlinear_k_max = limit,
				   .limber_phi_lmin = history.limber_phi_lmin};
  rc = 0;
out_free:
  cmb_history_release(&history);
  free(power);
  free(k);
  free(epochs);
  return rc;
}

int cmb_project_c_scalar(const cmb_options_t *options,
			 const cmb_primordial_t *primordial, cmb_point_t *rows,
			 cmb_point_t *gr)
{
  return project_c_scalar(options, primordial, rows, gr, NULL, NULL);
}

int cmb_print_vectors(const cmb_options_t *options,
		      const cmb_primordial_t *primordial, real_t shear,
		      real_t stress)
{
  if (!options || !options->c_projection || options->lmax < 2 ||
      options->lmax > ANGULAR_GRID_MAX_ELL ||
      options->cosmology.sum_mnu != 0. ||
      options->cosmology.sterile_mass_ev != 0. || !real_isfinite(shear) ||
      !real_isfinite(stress))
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
  real_t *k = malloc(n * sizeof *k);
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
			  REAL_C(1.) / options->cosmology.accuracy, spectra))
    goto out;
  real_t scale = equation_cmb_microkelvin(options->cosmology.temperature);
  for (size_t i = 0; i < count; ++i) {
    add_angular_power(rows + i, &spectra[i].lqc_cl, scale * scale);
    add_angular_power(rows + count + i, &spectra[i].gr_cl, scale * scale);
  }
  printf("{\"event\":\"cmb_vectors\",\"rows\":%d,\"lmax\":%d,\"k_nodes\":%d,"
	 "\"k_min_mpc_inv\":%s,\"k_max_mpc_inv\":%s,\"shear\":%s,"
	 "\"magnetic_stress\":%s,\"primordial_model\":\"%s\"}\n",
	 (int)(2 * count), options->lmax, (int)n, REAL_TEXT(p->k_min),
	 REAL_TEXT(p->k_max), REAL_TEXT(shear), REAL_TEXT(stress),
	 p->power_law ? "power-law" : "table");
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

/* Use the public spectra as the likelihood inputs, including when the user
 * omits --points. Otherwise binary128 guard digits can change the final
 * decimal of a component when --score-spectra reads the same calculation. */
static int round_for_replay(cmb_point_t *rows, int lmax)
{
  for (int ell = 2; ell <= lmax; ++ell) {
    cmb_point_t *p = &rows[ell];
    if (real_round_for_output(&p->tt) || real_round_for_output(&p->ee) ||
	real_round_for_output(&p->bb) || real_round_for_output(&p->te) ||
	real_round_for_output(&p->phi_phi))
      return 1;
  }
  return 0;
}

int cmb_print_c_scalar(const cmb_options_t *options,
		       const cmb_primordial_t *primordial)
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
  struct projection_report report = {0};
  camb_lensing_cross_t *cross = NULL;
  planck_result_t scores;
  const int score =
      options->planck_low || options->planck_lensing || options->planck_plik;
  int rc = 1;
  if (projection->print_lens_cross) {
    cross = malloc(count * sizeof *cross);
    if (!cross)
      goto out_free;
  }
  if (project_c_scalar(options, primordial, rows, gr, &report, cross)) {
    fprintf(stderr, "C scalar CMB projection failed for the supplied band\n");
    goto out_free;
  }
  if ((score && (round_for_replay(rows, output_lmax) ||
		 round_for_replay(gr, output_lmax) ||
		 evaluate_planck(options, rows, gr, &scores))) ||
      (options->cancelled && options->cancelled()))
    goto out_free;
  printf(
      "{\"event\":\"cmb_c_scalar\",\"rows\":%d,\"k_min_mpc_inv\":%s,"
      "\"k_max_mpc_inv\":%s,\"k_nodes\":%d,\"lens_lmax\":%d,\"lmax\":"
      "%d,\"acoustic_grid\":%d,\"limber_phi_lmin\":%d,\"lens_template\":%d,"
      "\"nonlinear_k_max_mpc_inv\":%s,"
      "\"full_radiation\":%d,\"integrate_massive\":%d,\"massive_neutrinos\":%u,"
      "\"nu_hierarchy\":\"%s\",\"sum_mnu_ev\":%s,\"meff_sterile_ev\":%s,"
      "\"accuracy\":%s,"
      "\"unlensed_tensors\":%s,\"lensing_model\":\"%s\",\"alens\":%s,"
      "\"omk\":%s,\"dark_energy_w0\":%s,\"dark_energy_wa\":%s,"
      "\"primordial_model\":\"%s\"",
      2 * (output_lmax - 1), REAL_TEXT(report.k_min), REAL_TEXT(report.k_max),
      (int)report.k_count, projection->lens_lmax, output_lmax,
      projection->acoustic_grid, (int)report.limber_phi_lmin,
      projection->lens_template || report.maximum_phase > 0.,
      REAL_TEXT(report.nonlinear_k_max), projection->full_radiation,
      projection->integrate_massive, cmb_massive_species(&options->cosmology),
      camb_neutrino_hierarchy_name(options->cosmology.neutrino_hierarchy),
      REAL_TEXT(options->cosmology.sum_mnu),
      REAL_TEXT(options->cosmology.sterile_mass_ev),
      REAL_TEXT(options->cosmology.accuracy),
      projection->tensors ? "true" : "false",
      projection->external_nonlinear ? "external-ratio"
				     : halofit_label(projection->halofit),
      REAL_TEXT(projection->lensing_amplitude_set
		    ? projection->lensing_amplitude
		    : 1.),
      REAL_TEXT(projection->omk), REAL_TEXT(projection->w0),
      REAL_TEXT(projection->wa), projection->power_law ? "power-law" : "table");
  printf(",\"camb_grid\":%d", report.maximum_phase > 0.);
  if (report.maximum_phase > 0.)
    printf(",\"max_k_eta\":%s,\"source_k_nodes\":%zu,\"source_time_nodes\":%zu,"
	   "\"ell_nodes\":%zu,\"matter_k_nodes\":%zu,\"accurate_bb\":%d",
	   REAL_TEXT(report.maximum_phase), report.source_count,
	   report.time_count, report.ell_count, report.matter_count,
	   projection->accurate_bb);
  print_recfast_options(&options->cosmology);
  puts("}");
  if (score)
    print_planck(&scores);
  if (cross)
    for (int ell = 2; ell <= output_lmax; ++ell)
      printf("{\"event\":\"cmb_lens_cross\",\"ell\":%d,"
	     "\"lqc_phi_t\":%s,\"lqc_phi_e\":%s,"
	     "\"gr_phi_t\":%s,\"gr_phi_e\":%s}\n",
	     ell, REAL_TEXT(cross[ell].lqc_phi_t),
	     REAL_TEXT(cross[ell].lqc_phi_e), REAL_TEXT(cross[ell].gr_phi_t),
	     REAL_TEXT(cross[ell].gr_phi_e));
  rc = options->print_points ? print_cmb_points(output_lmax, rows + 2, gr + 2)
			     : (fflush(stdout) || ferror(stdout));
out_free:
  free(cross);
  free(rows);
  return rc;
}
