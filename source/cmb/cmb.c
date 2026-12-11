#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif
#include <camb/camb_21cm.h>
#include <camb/camb_angular_transfer.h>
#include <camb/camb_flat_projection.h>
#include <camb/camb_initial_power.h>
#include <camb/camb_local_bispectrum.h>
#include <camb/camb_matter.h>
#include <camb/camb_quintessence.h>
#include <camb/camb_scalar_evolution.h>
#include <camb/camb_second_order.h>
#include <camb/camb_source_window.h>
#include <camb/camb_tensor.h>
#include <camb/camb_time_evolution.h>
#include <camb/camb_vector.h>
#include <camb/camb_window_projection.h>
#include <cmb/cmb.h>
#include <cmb/cmb_history.h>
#include <cmb/cmb_json.h>
#include <constants.h>
#include <equations.h>
#include <helpers/file.h>
#include <helpers/real_io.h>
#include <late_model.h>
#include <planck/planck_clik.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cmb/cmb_matter_output.h"

static const camb_exp_reionization_t default_exponential = CAMB_EXP_REIONIZATION_DEFAULTS;

/** Select the caller's exponential parameters or CAMB's default profile.
 * @param options Cosmology, numerical settings and output options.
 * @return Borrowed exponential profile or NULL if exponential reionization is disabled.
 */
static const camb_exp_reionization_t* exponential_profile(const cmb_options_t* options) {
  if (options->exponential_profile) return options->exponential_profile;
  return options->exponential_reionization ? &default_exponential : NULL;
}

/** CAMB evolves short-wavelength transfer modes beyond the angular grid
 * for nonlinear lensing. For matter-only fits use the recommended minimum
 * support of the CAMB API. A specified endpoint reproduces a finite-band
 * reference calculation, including its high-k extrapolation.
 * @param projection Scalar grid and nonlinear model settings.
 * @param accuracy CAMB accuracy boost.
 * @param lensing Nonzero for a lensing calculation, zero for matter only.
 * @param redshift Nonnegative redshift of the requested epoch.
 * @return Requested nonlinear support in inverse Mpc.
 */
static real_t nonlinear_k_limit(const cmb_c_projection_t* projection, real_t accuracy, int lensing, real_t redshift) {
  real_t limit = projection->k_max;
  if (projection->nonlinear_k_max != 0.) return projection->nonlinear_k_max;
  if (!projection->power_law || projection->omk < 0. || projection->halofit < CAMB_HALOFIT_VANILLA) return limit;
  real_t target = CAMB_NONLINEAR_K_MAX;
  if (lensing)
    target *= accuracy;
  else if (redshift > CAMB_NONLINEAR_HIGH_Z)
    target = CAMB_NONLINEAR_HIGH_Z_K_MAX;
  return limit < target ? target * CAMB_NONLINEAR_K_OVERSHOOT : limit;
}

/** Report the same INI-convention inputs that the CLI accepts.
 * @param cosmology Cosmological parameters for this evolution.
 */
static void print_recfast_options(const cmb_cosmology_t* cosmology) {
  const camb_recfast_options_t defaults = camb_recfast_defaults();
  const camb_recfast_options_t* o = cosmology->recfast ? cosmology->recfast : &defaults;
  printf(
      ",\"recfast\":{\"h_switch\":%d,\"he_switch\":%d,"
      "\"nz\":%d,\"he_rate_correction\":%d,\"fudge\":%s,\"fudge_he\":%s,"
      "\"agauss1\":%s,\"zgauss1\":%s,\"wgauss1\":%s,"
      "\"agauss2\":%s,\"zgauss2\":%s,\"wgauss2\":%s}",
      o->hydrogen_correction, (int)o->helium_switch, o->redshift_samples, o->helium_rate_correction,
      REAL_TEXT(o->hydrogen_fudge), REAL_TEXT(o->helium_fudge), REAL_TEXT(o->amplitude[0]), REAL_TEXT(o->center[0]),
      REAL_TEXT(o->width[0]), REAL_TEXT(o->amplitude[1]), REAL_TEXT(o->center[1]), REAL_TEXT(o->width[1]));
}

/** Append the dark energy prescription and its resolved parameters to a JSON record.
 * @param cosmology Original cosmology with the requested field settings.
 * @param dark Resolved model and any derived peak information.
 */
static void print_dark_energy(const cmb_cosmology_t* cosmology, const camb_dark_energy_t* dark) {
  printf(",\"dark_energy_model\":\"%s\",\"tabulated_w\":%s", camb_dark_energy_name(dark->kind),
         dark->table ? "true" : "false");
  if (dark->kind == CAMB_DE_QUINTESSENCE) {
    const camb_quintessence_options_t* q = &cosmology->dark_energy->quintessence;
    const camb_quintessence_summary_t* peak = &dark->peak;
    printf(
        ",\"quint_n\":%s,\"quint_f\":%s,\"quint_m\":%s,"
        "\"quint_theta_i\":%s,\"quint_lambda\":%s,"
        "\"quint_astart\":%s,\"quint_tol\":%s,"
        "\"quint_log_points\":%zu,\"quint_linear_points\":%zu",
        REAL_TEXT(q->n), REAL_TEXT(peak->f), REAL_TEXT(peak->m), REAL_TEXT(q->angle), REAL_TEXT(q->lambda_fraction),
        REAL_TEXT(q->initial_a), REAL_TEXT(q->tolerance), peak->log_points, peak->linear_points);
    if (peak->redshift >= 0.)
      printf(",\"quint_zc\":%s,\"quint_fde_zc\":%s", REAL_TEXT(peak->redshift), REAL_TEXT(peak->fraction));
    if (q->redshift > 0.)
      printf(",\"quint_target_zc\":%s,\"quint_target_fde_zc\":%s", REAL_TEXT(q->redshift), REAL_TEXT(q->fraction));
  } else if (dark->kind == CAMB_DE_AXION) {
    const camb_axion_options_t* axion = &cosmology->dark_energy->axion;
    printf(
        ",\"axion_w_n\":%s,\"axion_fde_zc\":%s,\"axion_zc\":%s,"
        "\"axion_theta_i\":%s,\"axion_frequency_mpc_inv\":%s",
        REAL_TEXT(axion->w_n), REAL_TEXT(axion->fraction), REAL_TEXT(axion->redshift), REAL_TEXT(axion->angle),
        REAL_TEXT(dark->axion.frequency_mpc_inv));
  } else if (dark->kind != CAMB_DE_LAMBDA)
    printf(",\"cs2_lam\":%s", REAL_TEXT(dark->sound_speed2));
}

/** Append the homogeneous quintessence field and velocity to the current record.
 * @param field Field sample at the reported epoch.
 */
static void print_field(camb_quintessence_sample_t field) {
  printf(",\"quint_phi\":%s,\"quint_phi_dot_mpc_inv\":%s", REAL_TEXT(field.phi), REAL_TEXT(field.phi_dot));
}

int cmb_print_history(const cmb_options_t* options, real_t omk, real_t w0, real_t wa, real_t bao_redshift) {
  cmb_history_t history = {0};
  int rc;

  if (!options || !real_isfinite(bao_redshift) || bao_redshift < 0.) return 1;
  const cmb_cosmology_t* cosmology = &options->cosmology;
  const camb_exp_reionization_t* profile = exponential_profile(options);
  size_t count = CMB_HISTORY_STANDARD_NODE_COUNT;
  int failed = camb_cmb_history_build_reionization(
      cosmology, omk, w0, wa, count, 0., 0, profile, options->tanh_reionization_width,
      options->fixed_reionization_redshift, options->omit_helium_second, options->helium_reionization,
      options->reionization_fraction, &history);
  if (failed) {
    fprintf(stderr,
            "Cannot build the CMB history for these inputs "
            "or reionization depth\n");
    return 1;
  }
  const late_cosmology_t late = {cosmology->hubble,      cosmology->omega_b, cosmology->omega_c,
                                 cosmology->temperature, cosmology->neff,    cosmology->sum_mnu};
  late_model_t model;
  if (late_model_init_resolved(&late, sizeof late, omk, cmb_neutrino_settings(cosmology), &history.dark_energy,
                               &model)) {
    cmb_history_release(&history);
    return 1;
  }
  camb_background_distances_t bao;
  if (bao_redshift > 0. && (!(history.recombination_r_drag_mpc > 0.) ||
                            late_model_distances(&model, omk, bao_redshift, &bao) || !(bao.bao_volume_mpc > 0.))) {
    fprintf(stderr, "Cannot compute BAO distance and drag horizon at this redshift\n");
    cmb_history_release(&history);
    return 1;
  }
  camb_matter_radiation_equality_t equality;
  real_t cosmomc_theta = 0.;
  late_model_cosmomc_theta(&model, omk, &cosmomc_theta);
  enum {
    equality_field_count = 6,
    equality_key_bytes = 128,
    equality_json_capacity = equality_key_bytes + equality_field_count * REAL_TEXT_CAPACITY
  };
  char equality_fields[equality_json_capacity] = "";
  real_t distance_star = history.recombination_distance_star_mpc;
  if (distance_star > 0. && !late_model_equality(&model, &equality))
    snprintf(equality_fields, sizeof equality_fields,
             "\"z_eq\":%s,\"k_eq_mpc_inv\":%s,\"eta_eq_mpc\":%s,"
             "\"r_eq_mpc\":%s,\"theta_eq_rad\":%s,\"theta_rs_eq_rad\":%s,",
             REAL_TEXT(equality.redshift), REAL_TEXT(equality.wavenumber_mpc_inv),
             REAL_TEXT(equality.conformal_time_mpc), REAL_TEXT(equality.sound_horizon_mpc),
             REAL_TEXT(equality.conformal_time_mpc / distance_star),
             REAL_TEXT(equality.sound_horizon_mpc / distance_star));
  printf(
      "{\"event\":\"cmb_history\",\"nodes\":%zu,\"temperature_k\":%s,"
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
      history.count, REAL_TEXT(cosmology->temperature), REAL_TEXT(cosmology->hubble), model.neutrinos.species,
      camb_neutrino_hierarchy_name(cosmology->neutrino_hierarchy), history.neutrino_count,
      REAL_TEXT(cosmology->sum_mnu), REAL_TEXT(cosmology->sterile_mass_ev),
      REAL_TEXT(history.summary.omega_nu_massive_today), REAL_TEXT(history.summary.omega_nu_massless), REAL_TEXT(omk),
      REAL_TEXT(model.dark_energy.w0), REAL_TEXT(model.dark_energy.wa),
      REAL_TEXT(history.background[history.count - 1].eta), profile ? "exponential" : "tanh",
      REAL_TEXT(history.reionization_redshift), REAL_TEXT(history.recombination_z_star),
      REAL_TEXT(history.recombination_r_star_mpc), REAL_TEXT(history.recombination_z_drag),
      REAL_TEXT(history.recombination_r_drag_mpc), REAL_TEXT(history.recombination_distance_star_mpc),
      REAL_TEXT(history.recombination_theta_star), REAL_TEXT(cosmomc_theta),
      REAL_TEXT(history.recombination_k_d_mpc_inv), REAL_TEXT(history.recombination_theta_d), equality_fields,
      options->omit_helium_second ? "false" : "true", REAL_TEXT(history.reionization_tau),
      REAL_TEXT(history.reionization_excess_tau));
  print_dark_energy(cosmology, &model.dark_energy);
  print_recfast_options(cosmology);
  puts("}");
  if (bao_redshift > 0.)
    printf(
        "{\"event\":\"cmb_bao\",\"z\":%s,\"hubble_km_s_mpc\":%s,"
        "\"angular_distance_mpc\":%s,\"bao_volume_mpc\":%s,"
        "\"r_drag_mpc\":%s,\"r_drag_over_dv\":%s,"
        "\"alcock_paczynski\":%s}\n",
        REAL_TEXT(bao_redshift), REAL_TEXT(bao.hubble_km_s_mpc), REAL_TEXT(bao.angular_diameter_mpc),
        REAL_TEXT(bao.bao_volume_mpc), REAL_TEXT(history.recombination_r_drag_mpc),
        REAL_TEXT(history.recombination_r_drag_mpc / bao.bao_volume_mpc),
        REAL_TEXT(bao.transverse_mpc * bao.hubble_km_s_mpc / LIGHT_SPEED_KM_S));
  if (options->print_points) {
    for (size_t i = 0; i < history.count; ++i) {
      const late_point_t* background = history.background + i;
      const thermo_point_t* thermo = history.thermo + i;
      camb_quintessence_sample_t field = {0};
      real_t w;
      if (model.dark_energy.field) {
        field = camb_quintessence_at(model.dark_energy.field, background->a);
        w = field.enthalpy - 1.;
      } else {
        w = camb_dark_energy_state(&model.dark_energy, background->a, 0.).w;
      }
      printf(
          "{\"event\":\"cmb_history_point\",\"a\":%s,"
          "\"eta_mpc\":%s,\"hubble\":%s,\"xe\":%s,"
          "\"baryon_temperature_k\":%s,\"opacity_mpc_"
          "inv\":%s,"
          "\"tau\":%s,\"visibility_mpc_inv\":%s,"
          "\"baryon_sound_speed2\":%s,\"w_de\":%s,\"rho_de\":%s",
          REAL_TEXT(background->a), REAL_TEXT(background->eta), REAL_TEXT(background->hubble), REAL_TEXT(thermo->xe),
          REAL_TEXT(thermo->baryon_temperature), REAL_TEXT(thermo->opacity_mpc_inv), REAL_TEXT(thermo->tau),
          REAL_TEXT(thermo->visibility_mpc_inv), REAL_TEXT(history.baryon_sound_speed2[i]), REAL_TEXT(w),
          REAL_TEXT(background->rho_lambda));
      if (model.dark_energy.field) print_field(field);
      puts("}");
    }
  }
  rc = fflush(stdout) || ferror(stdout);
  cmb_history_release(&history);
  return rc;
}

/** Number of spectra evaluated together, in LQC then GR order. */
enum { solution_count = 2 };
static const char* const solutions[] = {"lqc", "gr"};

/** Paired likelihoods, packed layout and fixed nuisance parameters for one Planck evaluation. */
typedef struct {
  cmb_planck_loglike_t values[solution_count];
  planck_clik_layout_t layout;
  real_t nuisance[PLANCK_PLIK_NUISANCE_COUNT];
} planck_result_t;

/** Evaluate the same fixed nuisance parameters and release products for both spectra.
 * @param options Cosmology, numerical settings and output options.
 * @param lqc LQC spectra indexed directly by multipole.
 * @param gr GR spectra indexed directly by multipole.
 * @param result Selected layout, nuisance values and paired likelihoods.
 * @return Zero on success and nonzero on failure.
 */
static int evaluate_planck(const cmb_options_t* options, const cmb_point_t* lqc, const cmb_point_t* gr,
                           planck_result_t* result) {
  if (!options || options->lmax < 2 || options->lmax > ANGULAR_GRID_MAX_ELL) return 1;
  planck_clik_t* handle = planck_clik_open(options);
  if (!handle) return 1;
  size_t count = (size_t)options->lmax + 1;
  result->layout = *planck_clik_info(handle);
  memcpy(result->nuisance, planck_clik_defaults(handle), result->layout.nuisance_count * sizeof *result->nuisance);
  int failed = planck_clik_score(handle, lqc, count, &result->values[0]) ||
               planck_clik_score(handle, gr, count, &result->values[1]);
  planck_clik_close(handle);
  return failed;
}

int cmb_planck_evaluate(const cmb_options_t* options, const cmb_point_t* lqc, const cmb_point_t* gr, size_t count,
                        cmb_planck_loglike_t out[solution_count]) {
  planck_result_t result;
  if (!options || !lqc || !gr || !out || count <= (size_t)options->lmax || evaluate_planck(options, lqc, gr, &result))
    return 1;
  memcpy(out, result.values, sizeof result.values);
  return 0;
}

/** Write a likelihood as a JSON number or null for a nonfinite value.
 * @param score Log likelihood to serialize.
 */
static void print_score(real_t score) {
  if (real_isfinite(score))
    printf("%s", REAL_TEXT(score));
  else
    fputs("null", stdout);
}

/** Write the enabled likelihood components and their total as a JSON object.
 * @param release Selected Planck products.
 * @param scores Component log likelihoods for one solution.
 */
static void print_components(const planck_release_t* release, const cmb_planck_loglike_t* scores) {
  const struct {
    const char* name;
    size_t enabled;
    real_t value;
  } components[] = {{"commander", release->commander.count, scores->commander},
                    {"simall", release->simall.count, scores->simall},
                    {"lensing", release->lensing.count, scores->lensing},
                    {"plik", release->plik.count, scores->plik}};
  fputs("{\"components\":{", stdout);
  const char* separator = "";
  for (size_t i = 0; i < sizeof components / sizeof components[0]; ++i) {
    if (!components[i].enabled) continue;
    printf("%s\"%s\":", separator, components[i].name);
    separator = ",";
    print_score(components[i].value);
  }
  fputs("},\"total\":", stdout);
  print_score(scores->total);
  putchar('}');
}

/** Open a likelihood record using the release's labels and nuisance names.
 * @param layout Selected PR3 layout.
 * @param nuisance Fixed nuisance values in layout order.
 */
static void print_likelihood_header(const planck_clik_layout_t* layout, const real_t* nuisance) {
  const planck_release_t* release = &layout->release;
  printf("{\"likelihood_scope\":\"planck-pr3%s%s%s\",\"fixed_nuisance\":{", release->plik_label, release->low_label,
         release->lensing_label);
  for (size_t i = 0; i < layout->nuisance_count; ++i)
    printf("%s\"%s\":%s", i ? "," : "", layout->names[i], REAL_TEXT(nuisance[i]));
  fputs("},\"log_likelihood\":", stdout);
}

/** Write the component and total likelihoods of both solutions to stdout.
 * @param result Completed Planck evaluation.
 */
static void print_planck(const planck_result_t* result) {
  print_likelihood_header(&result->layout, result->nuisance);
  putchar('{');
  for (size_t i = 0; i < solution_count; ++i) {
    printf("%s\"%s\":", i ? "," : "", solutions[i]);
    print_components(&result->layout.release, &result->values[i]);
  }
  puts("}}");
}

int cmb_print_planck_layout(const cmb_options_t* options) {
  static const char* const fields[PLANCK_CLIK_SPECTRA] = {"phi_phi", "tt", "ee", "bb", "te", "tb", "eb"};
  planck_clik_layout_t layout;
  if (planck_clik_layout(options, &layout)) return 1;
  printf("{\"event\":\"planck_layout\",\"vector_size\":%zu,\"spectra\":[", layout.vector_size);
  for (int i = 0; i < PLANCK_CLIK_SPECTRA; ++i) {
    if (layout.lmax[i] < 0) continue;
    printf("%s{\"field\":\"%s\",\"offset\":%zu,\"lmax\":%d}", layout.offset[i] ? "," : "", fields[i], layout.offset[i],
           layout.lmax[i]);
  }
  printf("],\"nuisance_offset\":%zu,\"nuisance\":[", layout.nuisance_offset);
  for (size_t i = 0; i < layout.nuisance_count; ++i) printf("%s\"%s\"", i ? "," : "", layout.names[i]);
  puts("]}");
  return fflush(stdout) || ferror(stdout);
}

int cmb_print_planck_vector(const cmb_options_t* options, const char* path) {
  planck_clik_t* handle = planck_clik_open(options);
  const planck_clik_layout_t* layout = planck_clik_info(handle);
  if (!layout) return 1;
  FILE* stream = open_input(path);
  size_t count = layout->vector_size;
  real_t* vector = malloc(count * sizeof *vector);
  cmb_planck_loglike_t result;
  int rc = 1;
  if (planck_clik_read(handle, stream, vector, count) || planck_clik_compute(handle, vector, count, &result)) {
    fprintf(stderr, "Expected %zu valid Planck vector entries in %s\n", count, path ? path : "(missing input)");
    goto done;
  }
  print_likelihood_header(layout, vector + layout->nuisance_offset);
  print_components(&layout->release, &result);
  puts("}");
  rc = fflush(stdout) || ferror(stdout);
done:
  if (stream) fclose(stream);
  free(vector);
  planck_clik_close(handle);
  return rc;
}

/** Field offsets and presence bits for a replayed spectrum record. */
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
/** Parsed point values and record identity used to enforce complete consecutive multipoles. */
struct spectrum_record {
  unsigned seen;
  int which, point, metadata, ell;
  real_t value[field_count];
};

/** Decode one member of a spectrum or metadata record, detecting duplicate fields.
 * @param context Record being assembled.
 * @param key JSON member name.
 * @param value Parsed member value.
 * @return Zero to continue parsing, one for an inconsistent field.
 */
static int read_member(void* context, const char* key, const cmb_json_value_t* value) {
  static const char* const keys[field_count] = {"event", "solution", "ell", "tt", "ee", "bb", "te", "phi_phi"};
  struct spectrum_record* record = context;
  if (!strcmp(key, "likelihood_scope")) record->metadata = 1;
  size_t i = 0;
  while (i < field_count && strcmp(key, keys[i])) ++i;
  if (i == field_count) return 0;
  if (record->seen & (1u << i)) return 1;
  record->seen |= 1u << i;
  if (i == field_event || i == field_solution) {
    if (value->kind != CMB_JSON_STRING) return 1;
    const char* text = value->text;
    if (i == field_event) {
      record->point = !strcmp(text, "cmb_point");
      record->metadata =
          !strcmp(text, "cmb_c_scalar") || !strcmp(text, "cmb_lens_cross") || !strcmp(text, "cmb_vectors");
    } else {
      for (int j = 0; j < solution_count; ++j)
        if (!strcmp(text, solutions[j])) record->which = j;
    }
  } else if (i == field_ell) {
    if (value->kind != CMB_JSON_INTEGER || value->number < 2 || value->number > ANGULAR_GRID_MAX_ELL) return 1;
    record->ell = (int)value->number;
  } else {
    if (value->kind != CMB_JSON_NUMBER && value->kind != CMB_JSON_INTEGER) return 1;
    record->value[i] = value->number;
  }
  return 0;
}

/** Require consecutive multipoles in each solution. Ignore the run
 * summary, previous scores and optional cross spectra in a --points file.
 * @param line One JSON Lines record.
 * @param rows LQC and GR buffers indexed by multipole.
 * @param next Expected multipole per solution, advanced for each accepted point.
 * @return Zero for an accepted or skipped row, one for malformed or out-of-order data.
 */
static int read_cmb_record(const char* line, cmb_point_t* rows[solution_count], int next[solution_count]) {
  struct spectrum_record record = {.which = -1};
  if (cmb_json_fields(line, read_member, &record)) return 1;
  if (!record.point) return !record.metadata;
  int which = record.which;
  if (record.seen != (1u << field_count) - 1 || which < 0 || record.ell != next[which]) return 1;
  const real_t* v = record.value;
  rows[which][next[which]++] = (cmb_point_t){v[field_tt], v[field_ee], v[field_bb], v[field_te], v[field_phi]};
  return 0;
}

int cmb_print_planck_file(const cmb_options_t* options, const char* path) {
  if (!path || !options || !(options->planck_low || options->planck_lensing || options->planck_plik)) return 1;
  enum { capacity = ANGULAR_GRID_MAX_ELL + 1 };
  FILE* fp = open_input(path);
  char* line = malloc(CLI_FILE_READ_MAX + 1);
  cmb_point_t* points = calloc(solution_count * capacity, sizeof *points);
  int rc = 1, next[] = {2, 2};
  if (!fp || !line || !points) goto done;
  cmb_point_t* rows[] = {points, points + capacity};
  for (size_t number = 1;; ++number) {
    int c;
    size_t size = 0;
    while ((c = fgetc(fp)) != EOF && c != '\n') {
      if (!c || size == CLI_FILE_READ_MAX) {
        fprintf(stderr, "Invalid CMB record length or NUL at line %zu\n", number);
        goto done;
      }
      line[size++] = (char)c;
    }
    line[size] = '\0';
    if (strspn(line, " \t\r") != size && read_cmb_record(line, rows, next)) {
      fprintf(stderr, "Invalid CMB spectrum record at line %zu\n", number);
      goto done;
    }
    if (c == EOF) break;
  }
  if (ferror(fp) || next[0] != next[1] || next[0] <= 2) goto done;
  cmb_options_t settings = *options;
  settings.lmax = next[0] - 1;
  planck_result_t scores;
  if (evaluate_planck(&settings, rows[0], rows[1], &scores)) goto done;
  print_planck(&scores);
  rc = fflush(stdout) || ferror(stdout);
done:
  if (rc)
    fprintf(stderr,
            "Cannot score %s. Expected paired --points JSONL through "
            "the last multipole of each selected product.\n",
            path);
  if (fp) fclose(fp);
  free(line);
  free(points);
  return rc;
}

/** Write raw LQC and GR spectra as replayable point records.
 * @param lmax Largest requested multipole, inclusive.
 * @param lqc LQC spectra indexed directly by multipole.
 * @param gr GR spectra indexed directly by multipole.
 * @return Zero after a successful flush, nonzero on output error.
 */
static int print_cmb_points(int lmax, const cmb_point_t* lqc, const cmb_point_t* gr) {
  const cmb_point_t* spectra[] = {lqc, gr};
  for (int solution = 0; solution < solution_count; ++solution) {
    const cmb_point_t* row = spectra[solution];
    for (int ell = 2; ell <= lmax; ++ell, ++row)
      printf(
          "{\"event\":\"cmb_point\",\"solution\":\"%s\",\"ell\":%d,"
          "\"tt\":%s,\"ee\":%s,\"bb\":%s,"
          "\"te\":%s,\"phi_phi\":%s}\n",
          solutions[solution], ell, REAL_TEXT(row->tt), REAL_TEXT(row->ee), REAL_TEXT(row->bb), REAL_TEXT(row->te),
          REAL_TEXT(row->phi_phi));
  }
  return fflush(stdout) || ferror(stdout);
}

/** Populate an inclusive logarithmic grid of physical wavenumbers in Mpc^-1.
 * @param k_min Positive lower wavenumber in inverse Mpc.
 * @param k_max Upper wavenumber in inverse Mpc, greater than @p k_min.
 * @param count Number of nodes including both endpoints.
 * @param k Destination for the sampled comoving wavenumbers.
 */
static void cmb_log_k_grid(real_t k_min, real_t k_max, size_t count, real_t* k) {
  real_t log_min = real_log(k_min), span = real_log(k_max) - log_min;

  for (size_t i = 0; i < count; ++i)
    k[i] = i == 0 ? k_min : i + 1 == count ? k_max : real_exp(log_min + span * ((real_t)i / (count - 1)));
}

/** Size the extended matter grid required by the nonlinear fit.
 * @param projection Scalar grid and nonlinear model settings.
 * @param accuracy CAMB accuracy boost.
 * @param lensing Nonzero for a lensing calculation, zero for matter only.
 * @param limit Requested upper limit in inverse Mpc.
 * @param count Original number of modes.
 * @return Total mode count including added support, or zero for an invalid extension.
 */
static size_t nonlinear_mode_count(const cmb_c_projection_t* projection, real_t accuracy, int lensing, real_t limit,
                                   size_t count) {
  if (!real_isfinite(limit) || limit < projection->k_max) return 0;
  if (limit == projection->k_max) return count;
  if (!projection->halofit || projection->omk < 0.) return 0;
  real_t density = accuracy * CAMB_NONLINEAR_HIGH_K_DENSITY;
  if (!lensing) density *= CAMB_NONLINEAR_TRANSFER_BOOST;
  real_t extra = density * (real_log(limit) - real_log(projection->k_max));
  if (!(extra >= 0. && extra < ANGULAR_GRID_MAX_NODES)) return 0;
  return count + (size_t)extra + 1;
}

/** Fit the original primordial table once for evaluations at arbitrary wavenumbers.
 * @param primordial Validated, increasing input samples.
 * @param tensors Include both tensor columns when nonzero.
 * @param tables Zeroed array of two scalar or four scalar and tensor pointers.
 *               The caller frees every returned table even on failure.
 * @return Zero on success, nonzero if any table cannot be fitted.
 */
static int primordial_splines(const cmb_primordial_t* primordial, int tensors, camb_power_table_t** tables) {
  const cmb_primordial_point_t* rows = primordial->rows;
  size_t n = (size_t)primordial->node_count;
  real_t* values;
  size_t columns = tensors ? 5 : 3;

  if (n > SIZE_MAX / columns / sizeof *values) return 1;
  values = malloc(columns * n * sizeof *values);
  if (!values) return 1;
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
    if (!tables[i]) {
      free(values);
      return 1;
    }
  }
  free(values);
  return 0;
}

/** Interpolate tabulated initial power without extrapolating beyond the supplied band.
 * @param primordial Input table covering the physical wavenumbers.
 * @param count Number of requested modes.
 * @param k Increasing physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param tensors Nonzero to include tensor power.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int sample_primordial_grid(const cmb_primordial_t* primordial, size_t count, const real_t* k,
                                  transfer_power_t* power, int tensors) {
  const cmb_primordial_point_t* rows = primordial->rows;
  size_t n = (size_t)primordial->node_count;
  camb_power_table_t* tables[4] = {0};
  int rc = 1;
  if (k[0] < rows[0].k || k[count - 1] > rows[n - 1].k) return 1;
  if (primordial_splines(primordial, tensors, tables)) goto out_free;
  for (size_t i = 0; i < count; ++i) {
    power[i] = (transfer_power_t){0};
    if ((i && k[i] <= k[i - 1]) || camb_power_table_value(tables[0], k[i], &power[i].scalar) ||
        camb_power_table_value(tables[1], k[i], &power[i].gr_scalar) ||
        (tensors && (camb_power_table_value(tables[2], k[i], &power[i].tensor) ||
                     camb_power_table_value(tables[3], k[i], &power[i].gr_tensor))))
      goto out_free;
  }
  rc = 0;
out_free:
  for (size_t i = 0; i < sizeof tables / sizeof *tables; ++i) camb_power_table_free(tables[i]);
  return rc;
}

/** Construct a logarithmic scalar grid and interpolate the tabulated primordial spectra.
 * @param primordial Primordial spectrum table.
 * @param k_min Positive lower wavenumber in inverse Mpc.
 * @param k_max Upper wavenumber in inverse Mpc, greater than @p k_min.
 * @param count Number of grid points.
 * @param k Destination wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param tensors Nonzero to include tensor power.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int c_scalar_grid(const cmb_primordial_t* primordial, real_t k_min, real_t k_max, size_t count, real_t* k,
                         transfer_power_t* power, int tensors) {
  cmb_log_k_grid(k_min, k_max, count, k);
  return sample_primordial_grid(primordial, count, k, power, tensors);
}

/** Accumulate temperature and polarization spectra without modifying the potential column.
 * @param row Raw spectra updated in place.
 * @param p Angular powers to add.
 * @param scale Multiplier converting fractional power to microkelvin squared.
 */
static void add_angular_power(cmb_point_t* row, const angular_power_t* p, real_t scale) {
  row->tt += p->tt * scale;
  row->ee += p->ee * scale;
  row->bb += p->bb * scale;
  row->te += p->te * scale;
}

/** Evolve tensor modes on the supplied grid and add them to the angular spectra.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Sampled background and thermal history.
 * @param k Increasing physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param k_count Number of modes.
 * @param lmax Largest requested multipole, inclusive.
 * @param lqc LQC spectra updated from order two through @p lmax.
 * @param gr GR spectra updated over the same band.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int add_c_tensors(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                         const transfer_power_t* power, size_t k_count, int lmax, cmb_point_t* lqc, cmb_point_t* gr) {
  if (lmax < 2 || lmax > ANGULAR_GRID_MAX_ELL) return 1;
  size_t count = (size_t)lmax - 1;
  int* ells = malloc(count * sizeof *ells);
  angular_result_t* spectra = malloc(count * sizeof *spectra);
  real_t scale = equation_cmb_microkelvin(cosmology->temperature);
  int rc = 1;

  if (!ells || !spectra) goto out_free;
  scale *= scale;
  for (size_t i = 0; i < count; ++i) ells[i] = (int)i + 2;
  if (camb_tensor_spectra(cosmology, history, ells, count, k, power, k_count, REAL_C(1.) / cosmology->accuracy,
                          spectra))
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

/** Select distinct history nodes at approximately uniform redshift spacing through today.
 * @param history Sampled background and thermal history.
 * @param accuracy CAMB accuracy boost.
 * @param epochs Destination for ordered history indices.
 * @param count Number of epochs, at least two.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int c_scalar_nonlinear_epochs(const cmb_history_t* history, real_t accuracy, size_t* epochs, size_t count) {
  real_t maximum_redshift = accuracy >= CAMB_NONLINEAR_HIGH_ACCURACY_BOOST ? CAMB_NONLINEAR_HIGH_ACCURACY_REDSHIFT
                                                                           : CAMB_NONLINEAR_START_REDSHIFT;
  size_t node = 0;

  if (count < 2 || count > history->count) return 1;
  for (size_t j = 0; j + 1 < count; ++j) {
    real_t redshift = maximum_redshift * (count - 1 - j) / count;
    real_t target = equation_scale_factor(redshift);
    size_t last_available = history->count - (count - j);

    while (node < last_available &&
           real_fabs(history->background[node + 1].a - target) < real_fabs(history->background[node].a - target))
      ++node;
    epochs[j] = node++;
  }
  epochs[count - 1] = history->count - 1;
  return 0;
}

/** Evaluate the analytic primordial spectrum at each physical wavenumber.
 * @param power_law Analytic primordial spectrum.
 * @param k_count Number of modes.
 * @param k Increasing physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int sample_power_law_grid(const camb_initial_power_law_t* power_law, size_t k_count, const real_t* k,
                                 transfer_power_t* power) {
  for (size_t i = 0; i < k_count; ++i) {
    real_t tensor;
    power[i] = (transfer_power_t){0};
    if (camb_initial_power_law(power_law, k[i], &power[i].scalar, &tensor)) return 1;
    power[i].gr_scalar = power[i].scalar;
    power[i].tensor = power[i].gr_tensor = tensor;
  }

  return 0;
}

/** Sample analytic initial power on an inclusive logarithmic grid.
 * @param power_law Analytic primordial spectrum.
 * @param k_min Positive lower wavenumber in inverse Mpc.
 * @param k_max Upper wavenumber in inverse Mpc, greater than @p k_min.
 * @param k_count Number of grid points.
 * @param k Destination wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int power_law_grid(const camb_initial_power_law_t* power_law, real_t k_min, real_t k_max, size_t k_count,
                          real_t* k, transfer_power_t* power) {
  cmb_log_k_grid(k_min, k_max, k_count, k);
  return sample_power_law_grid(power_law, k_count, k, power);
}

/** Find the full closed eigenmode range whose physical k lies in the band.
 * @param curvature Positive spatial curvature K in inverse square Mpc.
 * @param k_min Positive lower wavenumber in inverse Mpc.
 * @param k_max Upper wavenumber in inverse Mpc, greater than @p k_min.
 * @param eigenvalue_shift Curvature shift in k² for scalar or tensor harmonics.
 * @param lmax Largest requested multipole, inclusive.
 * @param first_mode First admissible integer harmonic order.
 * @return Number of admissible modes, or zero for an unusable band.
 */
static size_t closed_mode_range(real_t curvature, real_t k_min, real_t k_max, real_t eigenvalue_shift, int lmax,
                                real_t* first_mode) {
  real_t inverse_radius = real_sqrt(curvature);
  real_t offset = real_sqrt(eigenvalue_shift);
  real_t first = real_fmax(3., real_ceil(real_hypot(k_min / inverse_radius, offset)));
  real_t last = real_floor(real_hypot(k_max / inverse_radius, offset));
  real_t count = last - first + 1.;

  if (!(count >= 3. && count <= ANGULAR_GRID_MAX_NODES) || last <= lmax || last >= REAL_C(1.) / REAL_EPSILON) return 0;
  *first_mode = first;
  return (size_t)count;
}

/** Sample tensor power on its own physical band, with k^2 = q^2 - 3K.
 * @param options Cosmology, numerical settings and output options.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param history Sampled background and thermal history.
 * @param rows Directly indexed LQC spectra updated with the tensor power.
 * @param gr Directly indexed GR spectra updated with the tensor power.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int add_curved_c_tensors(const cmb_options_t* options, const cmb_primordial_t* primordial,
                                const cmb_history_t* history, cmb_point_t* rows, cmb_point_t* gr) {
  const cmb_c_projection_t* projection = options->c_projection;
  const camb_initial_power_law_t* power_law = projection->power_law;
  real_t curvature = history->spatial_curvature;
  real_t k_min = projection->k_min, k_max = projection->k_max;
  real_t first_mode = 0., q_min = 0., q_max = 0.;
  size_t count = projection->k_count;
  int rc = 1;

  if (curvature > 0.) {
    count = closed_mode_range(curvature, k_min, k_max, 3., options->lmax, &first_mode);
    if (!count) return 1;
  } else {
    real_t cutoff = MATH_SQRT_THREE * real_sqrt(-curvature);
    real_t today = history->background[history->count - 1].eta;

    if (k_max <= cutoff) return 1;
    q_min = CAMB_GRID_MINIMUM_PHASE / (today * options->cosmology.accuracy);
    if (k_min > cutoff) q_min = real_fmax(q_min, equation_root_difference(k_min, cutoff));
    q_max = equation_root_difference(k_max, cutoff);
    if (!(q_max > q_min)) return 1;
  }
  real_t* k = malloc(count * sizeof *k);
  transfer_power_t* power = malloc(count * sizeof *power);
  if (!k || !power) goto out_free;
  if (curvature > 0.) {
    for (size_t i = 0; i < count; ++i) {
      real_t nu = first_mode + (real_t)i;

      k[i] = real_sqrt(curvature) * real_sqrt(nu * nu - 3.);
    }
  } else {
    cmb_log_k_grid(q_min, q_max, count, k);
    real_t cutoff = MATH_SQRT_THREE * real_sqrt(-curvature);
    for (size_t i = 0; i < count; ++i) k[i] = real_fmin(k_max, real_fmax(k_min, real_hypot(k[i], cutoff)));
  }
  if (power_law) {
    camb_initial_power_law_t curved = *power_law;

    curved.curvature = curvature;
    if (sample_power_law_grid(&curved, count, k, power)) goto out_free;
  } else if (sample_primordial_grid(primordial, count, k, power, 1)) {
    goto out_free;
  }
  rc = add_c_tensors(&options->cosmology, history, k, power, count, options->lmax, rows, gr);
out_free:
  free(power);
  free(k);
  return rc;
}

/** Include the Gaussian window through eight standard deviations.
 * @param history Sampled background and thermal history.
 * @param window Gaussian 21 cm selection with width in scale factor.
 * @param first First included history index.
 * @param last Last included history index.
 */
static void line_window_range(const cmb_history_t* history, const camb_gaussian_window_t* window, size_t* first,
                              size_t* last) {
  real_t center = equation_scale_factor(window->redshift);
  *first = 0;
  while (*first + 1 < history->count &&
         history->background[*first + 1].a < center - CAMB_WINDOW_SCAN_SIGMAS * window->sigma)
    ++*first;
  *last = *first;
  while (*last + 1 < history->count && history->background[*last].a < center + CAMB_WINDOW_SCAN_SIGMAS * window->sigma)
    ++*last;
}

/** Build the shared history used by the standalone spectra solvers.
 * @param options Cosmology, numerical settings and output options.
 * @param omk Present curvature density fraction.
 * @param w0 Present dark energy equation of state.
 * @param wa Coefficient of 1 − a in the dark energy equation of state.
 * @param out Caller-owned history to release with cmb_history_release.
 * @return Zero on success and nonzero on failure.
 */
static int cmb_spectra_history(const cmb_options_t* options, real_t omk, real_t w0, real_t wa, cmb_history_t* out) {
  size_t count = CMB_HISTORY_STANDARD_NODE_COUNT;
  size_t prefix = CMB_HISTORY_EARLY_PREFIX_COUNT;
  real_t initial_a = CMB_HISTORY_MINIMUM_INITIAL_A;
  if (camb_cmb_history_build_reionization(&options->cosmology, omk, w0, wa, count, initial_a, prefix,
                                          exponential_profile(options), options->tanh_reionization_width,
                                          options->fixed_reionization_redshift, options->omit_helium_second,
                                          options->helium_reionization, options->reionization_fraction, out))
    return 1;
  const camb_scalar_initial_condition_t* condition = options->scalar_initial;
  out->nonadiabatic_transfer = condition && (condition->weights || condition->mode != CAMB_ADIABATIC);
  return 0;
}

int cmb_print_21cm(const cmb_options_t* options, const cmb_primordial_t* primordial,
                   const camb_initial_power_law_t* power_law, const camb_gaussian_window_t* line,
                   const camb_gaussian_window_t* other, real_t k_min, real_t k_max, size_t k_count, real_t w0,
                   real_t wa, unsigned line_terms) {
  cmb_history_t history = {0};
  int rc = 1;
  if (!options || !line || (power_law && primordial) ||
      (!power_law && (!primordial || !primordial->rows || primordial->node_count < 2)) || !(line->redshift > 0.) ||
      !(line->sigma > 0.) || (other && (!(other->redshift > 0.) || !(other->sigma > 0.))) ||
      !(k_min > 0. && k_min < k_max) || !real_isfinite(k_max) || k_count < 3 || !(k_count % 2) ||
      k_count > ANGULAR_GRID_MAX_NODES || options->lmax < 2 || options->lmax > ANGULAR_GRID_MAX_ELL)
    return 1;
  size_t count = (size_t)options->lmax - 1;
  real_t* k = malloc(k_count * sizeof *k);
  transfer_power_t* power = malloc(k_count * sizeof *power);
  int* ells = malloc(count * sizeof *ells);
  camb_21cm_angular_power_t* spectra = malloc(count * sizeof *spectra);
  if (!k || !power || !ells || !spectra) goto out;
  for (size_t i = 0; i < count; ++i) ells[i] = (int)i + 2;
  if ((power_law ? power_law_grid(power_law, k_min, k_max, k_count, k, power)
                 : c_scalar_grid(primordial, k_min, k_max, k_count, k, power, 0)) ||
      cmb_spectra_history(options, 0., w0, wa, &history))
    goto out;

  size_t first, last;
  line_window_range(&history, line, &first, &last);
  real_t step_scale = REAL_C(1.) / options->cosmology.accuracy;
  size_t other_first = 0, other_last = 0;
  if (other) line_window_range(&history, other, &other_first, &other_last);
  if (camb_21cm_gaussian_spectra_initial(&options->cosmology, &history, line, first, last, other, other_first,
                                         other_last, ells, count, k, power, k_count, step_scale, line_terms,
                                         options->scalar_initial, spectra))
    goto out;
  const int fractional = (line_terms & CAMB_21CM_FRACTIONAL_POWER) != 0;
  const int polarized = (line_terms & CAMB_21CM_REIONIZATION_POLARIZATION) != 0;
  const char* unit = fractional ? "fractional" : "mk2";
  for (size_t i = 0; i < count; ++i) {
    const camb_21cm_angular_power_t* row = spectra + i;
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
          ells[i], unit, REAL_TEXT(lqc), unit, REAL_TEXT(gr), unit, REAL_TEXT(lqc_ee), unit, REAL_TEXT(gr_ee), unit,
          REAL_TEXT(lqc_te), unit, REAL_TEXT(gr_te));
    } else {
      printf(
          "{\"event\":\"%s\",\"ell\":%d,\"lqc_cl_%s\":%s,"
          "\"gr_cl_%s\":%s}",
          other ? "cmb_21cm_cross" : "cmb_21cm", ells[i], unit, REAL_TEXT(lqc), unit, REAL_TEXT(gr));
    }
    putchar('\n');
  }
  rc = 0;
out:
  if (rc)
    fputs(
        "Unable to compute 21 cm spectra on the requested window "
        "and k grid\n",
        stderr);
  free(spectra);
  free(ells);
  free(power);
  free(k);
  cmb_history_release(&history);
  return rc;
}

int cmb_print_windows(const cmb_options_t* options, const cmb_primordial_t* primordial,
                      const camb_initial_power_law_t* power_law, const camb_source_window_t* counts,
                      const camb_source_window_t* lensing, const camb_count_terms_t* terms, real_t k_min, real_t k_max,
                      size_t k_count, real_t w0, real_t wa) {
  cmb_history_t history = {0};
  real_t* k = NULL;
  transfer_power_t* power = NULL;
  int* ells = NULL;
  camb_window_spectrum_t* spectra = NULL;
  int rc = 1;

  if (!options || !counts || !lensing || (power_law && primordial) ||
      (!power_law && (!primordial || !primordial->rows || primordial->node_count < 2)) ||
      !(k_min > 0. && k_min < k_max) || !real_isfinite(k_max) || k_count < 3 || !(k_count % 2) ||
      k_count > ANGULAR_GRID_MAX_NODES || options->lmax < 2 || options->lmax > ANGULAR_GRID_MAX_ELL)
    return 1;
  size_t count = (size_t)options->lmax - 1;
  k = malloc(k_count * sizeof *k);
  power = malloc(k_count * sizeof *power);
  ells = malloc(count * sizeof *ells);
  spectra = malloc(count * sizeof *spectra);
  if (!k || !power || !ells || !spectra) goto out;
  for (size_t i = 0; i < count; ++i) ells[i] = (int)i + 2;
  if (power_law ? power_law_grid(power_law, k_min, k_max, k_count, k, power)
                : c_scalar_grid(primordial, k_min, k_max, k_count, k, power, 0))
    goto out;
  if (cmb_spectra_history(options, 0., w0, wa, &history) ||
      camb_source_window_spectra_initial(&options->cosmology, &history, *counts, *lensing, terms, ells, count, k, power,
                                         k_count, REAL_C(1.) / options->cosmology.accuracy, options->scalar_initial,
                                         spectra))
    goto out;
  for (size_t i = 0; i < count; ++i) {
    const camb_window_spectrum_t* row = spectra + i;
    printf(
        "{\"event\":\"cmb_source_window\",\"ell\":%d,"
        "\"lqc\":{\"counts_counts\":%s,\"potential_potential\":"
        "%s,"
        "\"counts_potential\":%s},"
        "\"gr\":{\"counts_counts\":%s,\"potential_potential\":%s,"
        "\"counts_potential\":%s}}",
        ells[i], REAL_TEXT(row->lqc.counts_counts), REAL_TEXT(row->lqc.potential_potential),
        REAL_TEXT(row->lqc.counts_potential), REAL_TEXT(row->gr.counts_counts), REAL_TEXT(row->gr.potential_potential),
        REAL_TEXT(row->gr.counts_potential));
    putchar('\n');
  }
  rc = 0;
out:
  if (rc)
    fputs(
        "Unable to compute source-window spectra on the "
        "requested k grid\n",
        stderr);
  free(spectra);
  free(ells);
  free(power);
  free(k);
  cmb_history_release(&history);
  return rc;
}

/** Map a nonlinear model to its output label.
 * @param version Selected Halofit or HMcode version.
 * @return Static model label, defaulting to linear.
 */
static const char* halofit_label(camb_halofit_version_t version) {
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

int cmb_write_matter_mode(const cmb_options_t* options, const cmb_history_t* history, real_t redshift, real_t k,
                          const camb_matter_power_t* linear, camb_halofit_version_t model,
                          const camb_matter_amplitude_t* growth, real_t limit) {
  const cmb_cosmology_t* cosmology = &options->cosmology;
  const cmb_c_projection_t* projection = options->c_projection;
  unsigned massive_species = cmb_massive_species(cosmology);
  printf(
      "{\"event\":\"cmb_matter_power\",\"z\":%s,\"k_mpc_inv\":%s,"
      "\"massive_neutrinos\":%u,\"nu_hierarchy\":\"%s\","
      "\"sum_mnu_ev\":%s,\"meff_sterile_ev\":%s,"
      "\"integrate_massive\":%d,\"full_radiation\":%d,"
      "\"lqc_linear_mpc3\":%s,\"gr_linear_mpc3\":%s,"
      "\"lqc_cb_mpc3\":%s,\"gr_cb_mpc3\":%s,"
      "\"lqc_density_velocity_mpc3\":%s,\"gr_density_velocity_mpc3\":%s",
      REAL_TEXT(redshift), REAL_TEXT(k), massive_species, camb_neutrino_hierarchy_name(cosmology->neutrino_hierarchy),
      REAL_TEXT(cosmology->sum_mnu), REAL_TEXT(cosmology->sterile_mass_ev), projection->integrate_massive,
      projection->full_radiation, REAL_TEXT(linear->total), REAL_TEXT(linear->gr_total),
      REAL_TEXT(linear->non_neutrino), REAL_TEXT(linear->gr_non_neutrino), REAL_TEXT(linear->density_velocity),
      REAL_TEXT(linear->gr_density_velocity));
  print_dark_energy(cosmology, &history->dark_energy);
  if (growth) {
    real_t lqc = (linear->total * growth->lqc) * growth->lqc;
    real_t gr = (linear->gr_total * growth->gr) * growth->gr;
    if (!real_isfinite(lqc) || !real_isfinite(gr)) return 1;
    printf(
        ",\"nonlinear_k_max_mpc_inv\":%s,"
        "\"nonlinear_model\":\"%s\",\"lqc_halofit_"
        "mpc3\":%s,\"gr_halofit_mpc3\":%s",
        REAL_TEXT(limit), halofit_label(model), REAL_TEXT(lqc), REAL_TEXT(gr));
  }
  return 0;
}

/** Write one evolution point with transfers, sources and optional field data.
 * @param sample Evolved scalar perturbations.
 * @param k Physical mode wavenumber in inverse Mpc.
 * @param h Reduced Hubble parameter.
 * @param requested_z Original requested redshift, or NULL for a time sample.
 * @param cosmology Controls which gas perturbations are available.
 * @param field Optional quintessence background.
 */
static void print_time_sample(const camb_time_sample_t* sample, real_t k, real_t h, const real_t* requested_z,
                              const cmb_cosmology_t* cosmology, const camb_quintessence_t* field) {
  printf(
      "{\"event\":\"cmb_evolution_point\",\"k_mpc_inv\":%s,\"eta_mpc\":%s,"
      "\"a\":%s,\"eta_k\":%s,\"conformal_hubble_mpc_inv\":%s,"
      "\"growth\":",
      REAL_TEXT(k), REAL_TEXT(sample->eta_mpc), REAL_TEXT(sample->a), REAL_TEXT(sample->eta_k),
      REAL_TEXT(sample->conformal_hubble));
  printf("%s", REAL_TEXT(sample->growth));
  if (field) {
    print_field(camb_quintessence_at(field, sample->a));
    printf(",\"quint_delta_phi\":%s,\"quint_delta_phi_dot_mpc_inv\":%s", REAL_TEXT(sample->field_perturbation),
           REAL_TEXT(sample->field_perturbation_dot));
  }
  if (requested_z) printf(",\"requested_z\":%s", REAL_TEXT(*requested_z));
  if (cosmology->do_21cm || cosmology->evolve_delta_xe || cosmology->evolve_delta_ts)
    printf(",\"delta_tm\":%s", REAL_TEXT(sample->delta_tm));
  if (cosmology->evolve_delta_xe) printf(",\"delta_xe\":%s", REAL_TEXT(sample->delta_xe));
  if (cosmology->evolve_delta_ts) printf(",\"delta_ts\":%s", REAL_TEXT(sample->delta_ts));
  printf(
      ",\"v_g\":%s,\"pi_g\":%s,\"E_2\":%s,\"v_r\":%s,"
      "\"xe\":%s,\"baryon_temperature_k\":%s,\"baryon_sound_speed2\":%s,"
      "\"opacity\":%s,\"transmission\":%s,\"visibility\":%s,"
      "\"dopacity\":%s,\"ddopacity\":%s,\"dvisibility\":%s,"
      "\"ddvisibility\":%s,\"T_source\":%s,\"E_source\":%s,"
      "\"phi_source\":%s,\"isw\":%s,\"monopole\":%s,"
      "\"doppler\":%s,\"quadrupole\":%s",
      REAL_TEXT(sample->photon_velocity), REAL_TEXT(sample->photon_quadrupole), REAL_TEXT(sample->polarization_e2),
      REAL_TEXT(sample->massless_velocity), REAL_TEXT(sample->xe), REAL_TEXT(sample->baryon_temperature),
      REAL_TEXT(sample->baryon_sound_speed2), REAL_TEXT(sample->opacity), REAL_TEXT(sample->transmission),
      REAL_TEXT(sample->visibility), REAL_TEXT(sample->opacity_dot), REAL_TEXT(sample->opacity_ddot),
      REAL_TEXT(sample->visibility_dot), REAL_TEXT(sample->visibility_ddot), REAL_TEXT(sample->temperature_source),
      REAL_TEXT(sample->polarization_source), REAL_TEXT(sample->lensing_source), REAL_TEXT(sample->isw),
      REAL_TEXT(sample->monopole), REAL_TEXT(sample->doppler), REAL_TEXT(sample->quadrupole));
  cmb_print_transfer_columns(k, h, &sample->transfer, 1.);
  puts("}");
}

int cmb_print_time_evolution(const cmb_options_t* options, real_t omk, real_t w0, real_t wa, real_t k,
                             int full_radiation, int integrate_massive) {
  cmb_history_t history = {0};
  camb_time_sample_t* samples = NULL;
  int rc = 1;

  if (!options || !(k > 0.) || !real_isfinite(k) ||
      !(options->evolution_max_k_eta >= 0. && options->evolution_max_k_eta <= CAMB_GRID_MAXIMUM_PHASE) ||
      !(options->cosmology.accuracy >= CAMB_MIN_BOOST && options->cosmology.accuracy <= CAMB_MAX_BOOST) ||
      cmb_spectra_history(options, omk, w0, wa, &history))
    return 1;
  history.radiation = full_radiation ? CAMB_RADIATION_FULL : CAMB_RADIATION_CMB;
  history.integrate_massive = integrate_massive;
  /* CAMB retains the thermal history prepared for the full source grid
   * unless a requested mode needs an earlier starting time. */
  const real_t eta0 = history.background[history.count - 1].eta;
  const real_t thermal_max = real_fmax(k, options->evolution_max_k_eta / eta0);
  if (cmb_history_set_mode_range(&history, thermal_max, options->cosmology.accuracy)) goto out_free;
  const camb_evolution_grid_t* grid = options->evolution_grid;
  size_t count = grid ? grid->count : history.count;
  if (!count || count > SIZE_MAX / sizeof *samples) goto out_free;
  samples = malloc(count * sizeof *samples);
  if (!samples) goto out_free;
  camb_time_sample_t present;
  real_t step = REAL_C(1.) / options->cosmology.accuracy;
  if (grid) {
    if (camb_scalar_evolution_samples(&options->cosmology, &history, k, options->scalar_initial, step, grid, samples,
                                      &present)) {
      fprintf(stderr, "Cannot sample the scalar mode at the requested epochs\n");
      goto out_free;
    }
  } else {
    if (camb_scalar_time_evolution(&options->cosmology, &history, k, options->scalar_initial, step, samples))
      goto out_free;
    present = samples[count - 1];
  }

  real_t h = equation_reduced_hubble(options->cosmology.hubble);
  size_t first = grid ? 0 : CMB_HISTORY_EARLY_PREFIX_COUNT;
  printf(
      "{\"event\":\"cmb_evolution\",\"k_mpc_inv\":%s,\"count\":%zu,"
      "\"thermal_k_max_mpc_inv\":%s,"
      "\"eta_max_visibility_mpc\":%s,\"transfer_normalization\":\"raw\","
      "\"full_radiation\":%d,\"integrate_massive\":%d",
      REAL_TEXT(k), count - first, REAL_TEXT(thermal_max), REAL_TEXT(cmb_recombination_peak(&history)), full_radiation,
      integrate_massive);
  if (grid) printf(",\"sampling\":\"%s\"", grid->axis == CAMB_TIME_REDSHIFT ? "redshift" : "conformal_time");
  print_dark_energy(&options->cosmology, &history.dark_energy);
  const camb_matter_transfer_t* today = &present.transfer;
  cmb_print_transfer_columns(k, h, today, 1.);
  puts("}");
  if (grid || options->print_points)
    for (size_t i = first; i < count; ++i) {
      if (options->cancelled && options->cancelled()) goto out_free;
      const real_t* z = grid && grid->axis == CAMB_TIME_REDSHIFT ? grid->values + i : NULL;
      print_time_sample(samples + i, k, h, z, &options->cosmology, history.dark_energy.field);
    }
  rc = fflush(stdout) || ferror(stdout);

out_free:
  free(samples);
  cmb_history_release(&history);
  return rc;
}

/** Apply CAMB's transfer-only settings independently of the k grid.
 * @param options Private copy of the input model and transfer request.
 * @param history Receives the background, thermal history and hierarchy choices.
 * @return Zero for a prepared history, nonzero if the background failed.
 */
static int transfer_history(cmb_options_t* options, cmb_history_t* history) {
  const cmb_c_projection_t* p = options->c_projection;
  const camb_transfer_request_t* request = p->transfer;
  /* Transfer-only profiles retain late Thomson drag. CAMB disables
   * accurate polarization only for the lower precision transfer grid. */
  if (request && !p->high_precision_transfer) options->cosmology.fast_polarization = 1;
  if (cmb_spectra_history(options, p->omk, p->w0, p->wa, history)) return 1;
  history->high_precision_transfer = request ? p->high_precision_transfer : 1;
  history->accurate_massive_transfer = request ? request->accurate_massive : 1;
  history->transfer_only = 1;
  history->integrate_massive = p->integrate_massive;
  history->radiation = p->full_radiation ? CAMB_RADIATION_FULL : CAMB_RADIATION_TRANSFER;
  /* Independent finite bands may put most of the variance into one acoustic
   * mode. A transfer profile keeps its own hierarchy even on explicit nodes. */
  if (!request) history->minimum_radiation_boost = CAMB_HIERARCHY_MATTER_BAND_RADIATION_BOOST;
  return 0;
}

int cmb_print_matter_power(const cmb_options_t* options, const cmb_primordial_t* primordial, real_t redshift,
                           int second_order, real_t sigma_radius_h_mpc) {
  if (!options || !options->c_projection || !(redshift >= 0.) || !real_isfinite(redshift) ||
      !(sigma_radius_h_mpc >= 0.) || !real_isfinite(sigma_radius_h_mpc))
    return 1;
  const cmb_c_projection_t* projection = options->c_projection;
  const camb_initial_power_law_t* power_law = projection->power_law;
  const camb_external_nonlinear_t* external = projection->external_nonlinear;
  if ((external && (second_order || projection->halofit)) || (second_order && projection->halofit) ||
      (projection->transfer && (external || second_order || projection->halofit != projection->transfer->halofit)))
    return 1;
  cmb_options_t standalone = *options;
  const cmb_cosmology_t* cosmology = &standalone.cosmology;
  size_t count = projection->k_count;
  real_t k_min = projection->k_min, k_max = projection->k_max;
  real_t first_mode = 0.;
  real_t h = equation_reduced_hubble(cosmology->hubble);
  real_t a = equation_scale_factor(redshift);
  if (!(h > 0.) || !real_isfinite(h) || count < 3 || !(count % 2) || count > ANGULAR_GRID_MAX_NODES ||
      !(projection->k_min > 0. && projection->k_min < projection->k_max) || !real_isfinite(projection->k_max) ||
      !(cosmology->accuracy >= CAMB_MIN_BOOST && cosmology->accuracy <= CAMB_MAX_BOOST) ||
      (power_law ? primordial != NULL : (!primordial || !primordial->rows)))
    return 1;

  cmb_history_t history = {0};
  if (transfer_history(&standalone, &history)) return 1;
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
  real_t limit = nonlinear_k_limit(projection, cosmology->accuracy, 0, redshift);
  size_t modes = nonlinear_mode_count(projection, cosmology->accuracy, 0, limit, count);
  if (!modes) {
    cmb_history_release(&history);
    return 1;
  }
  real_t* k = malloc(modes * sizeof *k);
  transfer_power_t* power = malloc(modes * sizeof *power);
  camb_matter_power_t* linear = NULL;
  camb_matter_transfer_t* transfers = malloc(modes * sizeof *transfers);
  real_t* input = NULL;
  camb_second_order_ratio_t* ratios = NULL;
  camb_matter_amplitude_t* halofit = NULL;
  int rc = 1;
  if (!k || !power || !transfers) goto out;
  if (curvature > 0.) {
    for (size_t i = 0; i < count; ++i) {
      real_t nu = first_mode + (real_t)i;

      k[i] = equation_closed_scalar_k(nu, curvature);
    }
  } else {
    cmb_log_k_grid(k_min, k_max, count, k);
  }
  if (modes > count) cmb_log_k_grid(k_max, limit, modes - count + 1, k + count - 1);
  real_t thermal_max = k[modes - 1];
  if (projection->transfer) {
    const camb_transfer_request_t* request = projection->transfer;
    real_t profile_max = equation_transfer_thermal_limit(request->k_max_h_mpc * h, request->per_log);
    thermal_max = real_fmax(thermal_max, profile_max);
  }
  if (cmb_history_set_mode_range(&history, thermal_max, cosmology->accuracy)) goto out;
  /* Stop at the requested epoch, as in GetTransfer. Interpolating two powers
   * after the evolution loses the sign information in the line transfers. */
  const camb_axis_t axis = {.count = modes, .points = k};
  const camb_transfer_output_t output = {.k = &axis, .redshift = &redshift, .count = 1, .transfer = transfers};
  if (cmb_sample_scalar_power(projection, primordial, &axis, power) ||
      camb_scalar_source_outputs(cosmology, &history, NULL, options->scalar_initial, projection->workers, NULL, NULL,
                                 &output))
    goto out;
  if (projection->transfer) {
    rc = cmb_write_transfer_outputs(&standalone, primordial, &history, &output, power, count);
    goto out;
  }
  linear = malloc(modes * sizeof *linear);
  if (!linear) goto out;
  for (size_t i = 0; i < modes; ++i)
    if (camb_matter_linear_power(k[i], transfers + i, power + i, linear + i)) goto out;
  if (projection->halofit) {
    halofit = malloc(modes * sizeof *halofit);
    if (!halofit || camb_matter_halofit_growth_at(
                        cosmology, &history, a, k, modes, linear, projection->halofit,
                        power_law ? power_law->scalar_index : camb_matter_primordial_index(k, power, count),
                        projection->feedback, halofit))
      goto out;
  }
  if (second_order) {
    /* CAMB applies the same Newtonian kernels to the curved matter spectrum. */
    size_t models = power_law ? 1 : 2;
    input = malloc(2 * count * sizeof *input);
    ratios = malloc(models * count * sizeof *ratios);
    if (!input || !ratios) goto out;
    real_t* power_h = input + count;
    real_t volume = h * h * h;
    for (size_t i = 0; i < count; ++i) input[i] = k[i] / h;
    for (size_t model = 0; model < models; ++model) {
      for (size_t i = 0; i < count; ++i) power_h[i] = volume * (model ? linear[i].gr_total : linear[i].total);
      if (camb_second_order_ratios(input, power_h, count, ratios + model * count)) goto out;
    }
  }
  for (size_t i = 0; i < count; ++i) {
    if (cmb_write_matter_mode(options, &history, redshift, k[i], linear + i, projection->halofit,
                              halofit ? halofit + i : NULL, limit))
      goto out;
    if (projection->print_transfers) cmb_print_transfer_columns(k[i], h, transfers + i, k[i] * k[i]);

    if (second_order) {
      const camb_second_order_ratio_t* lqc = ratios + i;
      const camb_second_order_ratio_t* gr = power_law ? lqc : lqc + count;
      printf(
          ",\"lqc_second_order_mpc3\":%s,\"gr_second_order_mpc3\":%s,"
          "\"lqc_velocity_ratio\":%s,\"gr_velocity_ratio\":%s,"
          "\"lqc_density_velocity_ratio\":%s,\"gr_density_velocity_ratio\":"
          "%s",
          REAL_TEXT(linear[i].total * lqc->density * lqc->density),
          REAL_TEXT(linear[i].gr_total * gr->density * gr->density), REAL_TEXT(lqc->velocity), REAL_TEXT(gr->velocity),
          REAL_TEXT(lqc->density_velocity), REAL_TEXT(gr->density_velocity));
    }
    if (external) {
      real_t ratio, lqc, gr;
      if (camb_external_nonlinear_ratio(external, k[i] / h, redshift, &ratio)) goto out;
      lqc = (linear[i].total * ratio) * ratio;
      gr = (linear[i].gr_total * ratio) * ratio;
      if (!real_isfinite(lqc) || !real_isfinite(gr)) goto out;
      printf(
          ",\"external_amplitude_ratio\":%s,"
          "\"lqc_external_mpc3\":%s,\"gr_external_mpc3\":%s",
          REAL_TEXT(ratio), REAL_TEXT(lqc), REAL_TEXT(gr));
    }
    if (projection->omk != 0.) printf(",\"omk\":%s", REAL_TEXT(projection->omk));

    puts("}");
  }
  if (sigma_radius_h_mpc > 0. && cmb_print_matter_sigma(k, linear, count, redshift, sigma_radius_h_mpc, h)) goto out;
  rc = fflush(stdout) || ferror(stdout);
out:
  if (rc) fprintf(stderr, "Cannot compute matter power on the requested k and redshift grid\n");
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

/** Reporting can outlive the background. Only scalar metadata is needed.
 * @param model Resolved dark energy model.
 * @return Copy suitable for reporting after releasing the background.
 */
static camb_dark_energy_t dark_energy_report(camb_dark_energy_t model) {
  model.field = NULL;
  return model;
}

/** Actual tensor or vector sampling range, grid counts and multipole limit. */
struct spin_report {
  int lmax;
  size_t k_count, source_count, time_count, ell_count;
  real_t k_min, k_max, phase;
};

/** Resolved scalar and optional tensor projection grids and background metadata. */
struct projection_report {
  struct spin_report tensor;
  camb_dark_energy_t dark_energy;
  size_t k_count, source_count, time_count, ell_count, matter_count;
  real_t k_min, k_max, nonlinear_k_max, maximum_phase;
  unsigned limber_phi_lmin;
};

/** CAMB extends the matter fit beyond the CMB transfer band. An explicit
 * user limit is an exact endpoint. A primordial table is never extrapolated.
 * @param support Transfer spacing and nonlinear support settings.
 * @param history Sampled background and thermal history.
 * @param grid Sampled source axis to retain.
 * @param target Maximum requested wavenumber in inverse Mpc.
 * @param matter Owned matter grid to release with camb_axis_release.
 * @return Zero on success and nonzero on failure.
 */
static int sampled_matter_grid(const cmb_c_projection_t* support, const cmb_history_t* history,
                               const camb_sampling_t* grid, real_t target, camb_axis_t* matter) {
  const camb_axis_t* source = &grid->source_k;
  if (support->transfer || (support->power_law && !support->nonlinear_k_max))
    return camb_transfer_sampling(history, source, target, grid->accuracy, support->high_precision_transfer,
                                  support->transfer ? support->transfer->per_log : 0, matter);
  size_t modes = nonlinear_mode_count(support, grid->accuracy, 1, target, source->count);
  if (!modes || modes > ANGULAR_GRID_MAX_NODES) return 1;
  real_t* k = malloc(modes * sizeof *k);
  if (!k) return 1;
  if (modes > source->count) cmb_log_k_grid(support->k_max, target, modes - source->count + 1, k + source->count - 1);
  for (size_t i = 0; i < source->count; ++i)
    k[i] = equation_cmb_wavenumber(source->points[i], grid->spatial_curvature, 0);
  *matter = (camb_axis_t){.count = modes, .points = k};
  return 0;
}

int cmb_sample_scalar_power(const cmb_c_projection_t* projection, const cmb_primordial_t* primordial,
                            const camb_axis_t* axis, transfer_power_t* out) {
  if (projection->power_law) return sample_power_law_grid(projection->power_law, axis->count, axis->points, out);
  return sample_primordial_grid(primordial, axis->count, axis->points, out, 0);
}

/** Allocate matter transfers in redshift-major order. Both coordinate arrays remain borrowed.
 * @param request Requested redshift array.
 * @param axis Physical wavenumber grid.
 * @param output Output descriptor whose transfer array must be freed by the caller.
 * @return Zero on success and nonzero on failure.
 */
static int allocate_transfers(const camb_transfer_request_t* request, const camb_axis_t* axis,
                              camb_transfer_output_t* output) {
  if (!request || !request->count || request->count > CAMB_MAX_TRANSFER_REDSHIFTS || axis->count < 3 ||
      axis->count > ANGULAR_GRID_MAX_NODES || request->count > SIZE_MAX / axis->count / sizeof *output->transfer)
    return 1;
  *output = (camb_transfer_output_t){.k = axis, .redshift = request->redshift, .count = request->count};
  output->transfer = malloc(axis->count * request->count * sizeof *output->transfer);
  return !output->transfer;
}

int cmb_print_transfer_profile(const cmb_options_t* options, const cmb_primordial_t* primordial) {
  if (!options || !options->c_projection || !options->c_projection->transfer) return 1;
  const cmb_c_projection_t* p = options->c_projection;
  const camb_transfer_request_t* request = p->transfer;
  if (!!p->power_law == !!primordial) return 1;
  cmb_options_t standalone = *options;
  const cmb_cosmology_t* c = &standalone.cosmology;
  cmb_history_t history = {0};
  camb_axis_t axis = {0};
  camb_transfer_output_t output = {0};
  transfer_power_t* initial = NULL;
  int failed = 1;
  real_t maximum = request->k_max_h_mpc * equation_reduced_hubble(c->hubble);
  if (transfer_history(&standalone, &history)) goto done;
  real_t thermal_max = equation_transfer_thermal_limit(maximum, request->per_log);
  if (cmb_history_set_mode_range(&history, thermal_max, c->accuracy) ||
      camb_transfer_sampling(&history, NULL, maximum, c->accuracy, p->high_precision_transfer, request->per_log,
                             &axis) ||
      allocate_transfers(request, &axis, &output))
    goto done;
  initial = malloc(axis.count * sizeof *initial);
  if (!initial || cmb_sample_scalar_power(p, primordial, &axis, initial) ||
      camb_scalar_source_outputs(c, &history, NULL, options->scalar_initial, p->workers, NULL, NULL, &output) ||
      cmb_write_transfer_outputs(&standalone, primordial, &history, &output, initial, 0))
    goto done;
  failed = 0;
done:
  free(initial);
  free(output.transfer);
  camb_axis_release(&axis);
  cmb_history_release(&history);
  if (failed) fprintf(stderr, "Cannot compute CAMB matter transfer profile\n");
  return failed;
}

/** Collect the mode sampling settings, omitting the adiabatic template for other initial conditions.
 * @param options Cosmology, numerical settings and output options.
 * @return Sampling options for the current model.
 */
static camb_sampling_options_t sampling_options(const cmb_options_t* options) {
  const cmb_cosmology_t* c = &options->cosmology;
  const cmb_c_projection_t* p = options->c_projection;
  const camb_scalar_initial_condition_t* condition = options->scalar_initial;
  return (camb_sampling_options_t){
      .accuracy = c->accuracy,
      .sample_boost = p->sample_boost,
      .bispectrum = camb_bispectrum_enabled(&p->bispectrum),
      .primordial = p->bispectrum.primordial,
      .transfer_per_log = p->transfer ? p->transfer->per_log : 0,
      .primary_only = p->primary_only,
      .windows = p->windows,
      .lensing_method = p->lensing_method,
      .tensor_phase = p->tensors ? p->tensor_max_k_eta : 0.,
      .fast_polarization = c->fast_polarization,
      .fast_reionization = c->fast_reionization,
      .omit_cl_template =
          p->omit_cl_template || (condition && (condition->weights || condition->mode != CAMB_ADIABATIC))};
}

/** CAMB evolves and integrates on radial q. Primordial input, including a
 * user's tabulated spectrum, is always indexed by physical k.
 * @param projection Scalar grid and nonlinear model settings.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param grid Radial integration grid with mode and curvature.
 * @param power Caller-owned power pairs in integration-grid order.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int sample_angular_power(const cmb_c_projection_t* projection, const cmb_primordial_t* primordial,
                                const camb_sampling_t* grid, transfer_power_t* power) {
  const camb_axis_t* axis = &grid->integration_k;
  int tensor = grid->mode == CAMB_TENSOR;
  real_t* physical = NULL;
  const real_t* k = axis->points;
  if (grid->spatial_curvature != 0.) {
    physical = malloc(axis->count * sizeof *physical);
    if (!physical) return 1;
    for (size_t i = 0; i < axis->count; ++i)
      physical[i] = equation_cmb_wavenumber(k[i], grid->spatial_curvature, tensor);
    k = physical;
  }
  int failed;
  if (projection->power_law) {
    camb_initial_power_law_t model = *projection->power_law;
    /* Only the analytic tensor spectrum has the open-universe tanh factor. */
    model.curvature = tensor ? grid->spatial_curvature : 0.;
    failed = sample_power_law_grid(&model, axis->count, k, power);
  } else {
    failed = sample_primordial_grid(primordial, axis->count, k, power, tensor);
  }
  free(physical);
  return failed;
}

/** Project tensor or vector modes on an independent grid.
 * In a mixed model add unlensed tensor power after scalar remapping.
 * @param options Cosmology, numerical settings and output options.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param history History prepared for the selected mode.
 * @param mode Tensor or vector perturbation type.
 * @param last Largest source multipole.
 * @param requested Requested maximum phase k eta_0.
 * @param shear Initial vector shear amplitude.
 * @param stress Initial magnetic anisotropic stress in units of the photon density.
 * @param rows LQC destination starting at multipole two.
 * @param gr GR destination starting at multipole two.
 * @param report Optional record of actual grid sizes and limits.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int project_sampled_spin(const cmb_options_t* options, const cmb_primordial_t* primordial,
                                cmb_history_t* history, camb_angular_mode_t mode, int last, real_t requested,
                                real_t shear, real_t stress, cmb_point_t* rows, cmb_point_t* gr,
                                struct spin_report* report) {
  const cmb_c_projection_t* p = options->c_projection;
  const cmb_cosmology_t* c = &options->cosmology;
  int tensor = mode == CAMB_TENSOR;
  if (last < 2 || last > ANGULAR_GRID_MAX_ELL || !(requested >= last && requested <= CAMB_GRID_MAXIMUM_PHASE) ||
      p->k_count || p->k_min || p->k_max || (!tensor && p->omk) || p->acoustic_grid ||
      (!!p->power_law == !!primordial) || (primordial && (!primordial->rows || primordial->node_count < 2)))
    return 1;
  real_t today = history->background[history->count - 1].eta;
  real_t phase = tensor ? requested : equation_camb_vector_phase(requested);
  real_t distance = equation_transverse_distance(history->spatial_curvature, today);
  camb_sampling_t grid = {0};
  if (!(distance > 0.) || cmb_history_set_mode_range(history, phase / distance, c->accuracy) ||
      camb_sampling_configure(history, mode, last, phase, sampling_options(options), &grid))
    return 1;
  int failed = 1;
  const camb_axis_t* k = &grid.integration_k;
  size_t count = (size_t)last - 1;
  transfer_power_t* power = malloc(k->count * sizeof *power);
  camb_sampled_transfer_t* sources = malloc(grid.source_k.count * grid.time.count * sizeof *sources);
  angular_result_t* spectra = malloc(count * sizeof *spectra);
  if (!power || !sources || !spectra) goto done;
  if (sample_angular_power(p, primordial, &grid, power)) goto done;
  if (tensor ? camb_tensor_source_table(c, history, &grid, p->workers, sources)
             : camb_vector_source_table(c, history, &grid, shear, stress, p->workers, sources))
    goto done;
  if (camb_project_sampled_spectra(&grid, sources, power, c->temperature, p->workers, 0, spectra, NULL)) goto done;
  real_t scale = equation_cmb_microkelvin(c->temperature);
  /* --lmax may trim the printed prefix of a larger input grid. */
  const size_t output_count = (size_t)options->lmax - 1;
  for (size_t j = 0; j < count && j < output_count; ++j) {
    add_angular_power(rows + j, &spectra[j].lqc_cl, scale * scale);
    add_angular_power(gr + j, &spectra[j].gr_cl, scale * scale);
  }
  if (report)
    *report =
        (struct spin_report){.lmax = last,
                             .phase = phase,
                             .k_min = equation_cmb_wavenumber(k->points[0], grid.spatial_curvature, tensor),
                             .k_max = equation_cmb_wavenumber(k->points[k->count - 1], grid.spatial_curvature, tensor),
                             .k_count = k->count,
                             .source_count = grid.source_k.count,
                             .time_count = grid.time.count,
                             .ell_count = grid.ell_count};
  failed = 0;
done:
  free(spectra);
  free(sources);
  free(power);
  camb_sampling_release(&grid);
  return failed;
}

/** Stream a single scalar model in the COBE temperature convention of GetBispectrum.
 * CAMB uses its fixed monopole for all three fields, even if temp_cmb is overridden.
 * @param options Effective multipole limit and cosmology.
 * @param points Scalar lensed spectra in model-dependent microkelvin squared.
 * @param lensing Dimensionless cross-spectra indexed from order two.
 * @param amplitude Power multiplier applied to the lens potential.
 * @param gr Select the GR solution when nonzero.
 * @param sink Optional triangle consumer.
 * @return Zero on success or if no consumer is installed, nonzero on failure.
 */
static int stream_lensing_bispectrum(const cmb_options_t* options, const cmb_point_t* points,
                                     const camb_lensing_power_t* lensing, real_t amplitude, int gr,
                                     camb_bispectrum_sink_t sink) {
  if (!sink.write) return 0;
  const cmb_cosmology_t* c = &options->cosmology;
  const real_t reference = CMB_DEFAULT_TEMPERATURE_K;
  const real_t ratio = reference / c->temperature;
  const real_t power_scale = ratio * ratio;
  const real_t cross_scale = equation_cmb_microkelvin(reference) * real_sqrt(amplitude);
  camb_bispectrum_leg_t* spectra = malloc(((size_t)options->lmax + 1) * sizeof *spectra);
  if (!spectra) return 1;
  for (int l = 2; l <= options->lmax; ++l) {
    const camb_lensing_cross_t* cross = &lensing[l - 2].cross;
    spectra[l] = (camb_bispectrum_leg_t){.tt = points[l].tt * power_scale,
                                         .ee = points[l].ee * power_scale,
                                         .te = points[l].te * power_scale,
                                         .phi_t = cross_scale * (gr ? cross->gr_phi_t : cross->lqc_phi_t),
                                         .phi_e = cross_scale * (gr ? cross->gr_phi_e : cross->lqc_phi_e)};
  }
  int failed = camb_lensing_bispectrum(spectra, options->lmax, c->accuracy, &options->c_projection->bispectrum, sink);
  free(spectra);
  return failed;
}

/** Resolve the CMB deflection power amplitude, also used in the covariance matrix.
 * @param projection Scalar source and lensing settings.
 * @return Alens or its unit default.
 */
static real_t deflection_amplitude(const cmb_c_projection_t* projection) {
  return projection->lensing_amplitude_set ? projection->lensing_amplitude : 1.;
}

/** Resolve the amplitude applied to the CMB remapping.
 * @param projection Scalar source and lensing settings.
 * @return Zero when remapping is disabled, otherwise the deflection amplitude.
 */
static real_t scalar_lensing_amplitude(const cmb_c_projection_t* projection) {
  if (projection->primary_only || (projection->windows && projection->windows->omit_remapping)) return 0.;
  return deflection_amplitude(projection);
}

/** Evolve a sparse set of sources once, then interpolate at each line-of-sight wavenumber.
 * @param options Local settings receiving the sampled lensed endpoint.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param history History adjusted to the required phase range.
 * @param band Caller-owned LQC and GR spectra and optional cross and gradient arrays.
 * @param report Optional output describing the actual projection grids.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int project_camb_grid(cmb_options_t* options, const cmb_primordial_t* primordial, cmb_history_t* history,
                             cmb_scalar_band_t* band, struct projection_report* report) {
  const cmb_c_projection_t* projection = options->c_projection;
  const cmb_cosmology_t* cosmology = &options->cosmology;
  int last = projection->lens_lmax;
  real_t requested = projection->camb_max_k_eta;
  if (projection->acoustic_grid || projection->k_count || projection->k_min || projection->k_max ||
      !(requested >= last && requested <= CAMB_GRID_MAXIMUM_PHASE))
    return 1;
  real_t today = history->background[history->count - 1].eta;
  real_t phase = equation_camb_scalar_support(last, requested, projection->tensors ? projection->tensor_max_k_eta : 0.);
  phase = equation_camb_projection_phase(last, phase, projection->primary_only, projection->bispectrum.primordial,
                                         cosmology->accuracy);
  if (projection->windows) {
    real_t required = camb_window_phase(history, projection->windows, last, cosmology->accuracy);
    if (!real_isfinite(required) || required > CAMB_GRID_MAXIMUM_PHASE) return 1;
    phase = real_fmax(phase, required);
  }
  cmb_c_projection_t support = *projection;
  real_t distance = equation_transverse_distance(history->spatial_curvature, today);
  if (!(distance > 0.) || !real_isfinite(distance)) return 1;
  support.k_max = phase / distance;
  int fit = projection->halofit != 0;
  int nonlinear = fit || projection->external_nonlinear;
  const camb_transfer_request_t* request = projection->transfer;
  real_t target = support.k_max, limit = target;
  if (request) {
    target = request->k_max_h_mpc * equation_reduced_hubble(cosmology->hubble);
    limit = real_fmax(support.k_max, equation_transfer_thermal_limit(target, request->per_log));
    history->accurate_massive_transfer = request->accurate_massive;
  }
  history->high_precision_transfer = (request || fit) && projection->high_precision_transfer;
  if (fit) {
    if (projection->nonlinear_k_max)
      limit = target = projection->nonlinear_k_max;
    else if (projection->power_law) {
      /* A line uses the transfer support at its emission redshift. Retain
       * an explicit transfer grid, or use CAMB's narrow-band phase rule. */
      if (camb_windows_have_21cm(projection->windows)) {
        if (!request) target = phase / CAMB_21CM_NONLINEAR_DISTANCE_MPC;
        target = real_fmax(target, support.k_max);
      } else {
        real_t fit_limit = cosmology->accuracy * CAMB_NONLINEAR_K_MAX;
        target = real_fmax(real_fmax(target, support.k_max), fit_limit);
      }
      limit = equation_transfer_thermal_limit(target, request ? request->per_log : 0);
    }
  }
  if (!(limit >= support.k_max) || !real_isfinite(limit) ||
      cmb_history_set_mode_range(history, limit, cosmology->accuracy))
    return 1;
  camb_sampling_t grid = {0};
  if (camb_sampling_configure(history, CAMB_SCALAR, last, phase, sampling_options(options), &grid)) return 1;
  camb_axis_t matter = {0};
  camb_transfer_output_t output = {0};
  transfer_power_t* initial = NULL;
  camb_local_bispectrum_t* local = NULL;
  camb_window_sources_t windows = {0};
  camb_power_table_t* limber_tables[2] = {0};
  const camb_axis_t* axis = &grid.integration_k;
  size_t n = axis->count;
  unsigned workers = projection->workers;
  int rc = 1;
  transfer_power_t* power = malloc(n * sizeof *power);
  camb_sampled_transfer_t* sources = malloc(grid.source_k.count * grid.time.count * sizeof *sources);
  angular_result_t* spectra = malloc((size_t)(last - 1) * sizeof *spectra);
  camb_lensing_power_t* lensing = malloc((size_t)(last - 1) * sizeof *lensing);
  real_t amplitude = scalar_lensing_amplitude(projection);
  camb_scalar_run_t run = {.workers = workers,
                           .cross = band->cross,
                           .gradients = band->gradients,
                           .sampled_lensing = 1,
                           .harmonic_grid = projection->lensing_method == CAMB_LENS_HARMONIC ? &grid : NULL,
                           .lensing_method = projection->lensing_method,
                           .accurate_bb = projection->accurate_bb};
  if (!power || !sources || !spectra || !lensing || sample_angular_power(projection, primordial, &grid, power))
    goto done;
  if (projection->use_sampled_limit) {
    int endpoint = camb_sampling_lensed_endpoint(&grid);
    if (endpoint < 2 || endpoint > options->lmax) goto done;
    options->lmax = endpoint;
  } else if (run.harmonic_grid && amplitude > 0. && options->lmax > camb_sampling_lensed_endpoint(&grid)) {
    goto done;
  }
  if (projection->bispectrum.primordial && (band->lqc_bispectrum.write || band->gr_bispectrum.write ||
                                            band->lqc_bispectrum.radial || band->gr_bispectrum.radial)) {
    local = camb_local_bispectrum_create(&grid, power, options->lmax, &projection->bispectrum);
    if (!local) goto done;
  }
  if (fit || request) {
    support.k_max = equation_cmb_wavenumber(grid.source_k.points[grid.source_k.count - 1], grid.spatial_curvature, 0);
    if (sampled_matter_grid(&support, history, &grid, target, &matter) ||
        (request && allocate_transfers(request, &matter, &output)))
      goto done;
    initial = malloc(matter.count * sizeof *initial);
    if (!initial || cmb_sample_scalar_power(projection, primordial, &matter, initial)) goto done;
    limit = matter.points[matter.count - 1];
  }
  camb_source_growth_t growth = {.k = &matter,
                                 .power = initial,
                                 .version = projection->halofit,
                                 .feedback = projection->feedback,
                                 .external = projection->external_nonlinear};
  if (grid.windows && grid.windows->limber && !projection->power_law) {
    real_t qmax = grid.maximum_phase / grid.transverse_distance;
    if (qmax > primordial->rows[primordial->node_count - 1].k || primordial_splines(primordial, 0, limber_tables))
      goto done;
  }
  camb_window_request_t covariance = {.sources = &windows,
                                      .law = projection->power_law,
                                      .scalar = limber_tables[0],
                                      .gr_scalar = limber_tables[1],
                                      .amplitude = deflection_amplitude(projection),
                                      .sink = band->covariance};
  if ((grid.windows && camb_window_sources_init(history, &grid, nonlinear, &windows)) ||
      camb_scalar_window_sources(cosmology, history, &grid, options->scalar_initial, workers,
                                 nonlinear ? &growth : NULL, sources, request ? &output : NULL,
                                 grid.windows ? &windows : NULL) ||
      camb_project_window_covariance(&grid, sources, power, cosmology->temperature, workers, 0, spectra, lensing, local,
                                     grid.windows ? &covariance : NULL) ||
      camb_scalar_remap(cosmology, spectra, lensing, last, options->lmax, 0, amplitude, band->lqc, band->gr, run))
    goto done;
  if (local && (camb_local_bispectrum_write(local, 0, band->lqc_bispectrum) ||
                camb_local_bispectrum_write(local, 1, band->gr_bispectrum)))
    goto done;
  if (projection->bispectrum.lensing &&
      (stream_lensing_bispectrum(options, band->lqc, lensing, amplitude, 0, band->lqc_bispectrum) ||
       stream_lensing_bispectrum(options, band->gr, lensing, amplitude, 1, band->gr_bispectrum)))
    goto done;
  if (request && report && cmb_write_transfer_outputs(options, primordial, history, &output, initial, 0)) goto done;
  if (report)
    *report =
        (struct projection_report){.dark_energy = dark_energy_report(history->dark_energy),
                                   .k_count = n,
                                   .source_count = grid.source_k.count,
                                   .time_count = grid.time.count,
                                   .ell_count = grid.ell_count,
                                   .matter_count = matter.count,
                                   .k_min = equation_cmb_wavenumber(axis->points[0], grid.spatial_curvature, 0),
                                   .k_max = equation_cmb_wavenumber(axis->points[n - 1], grid.spatial_curvature, 0),
                                   .nonlinear_k_max = limit,
                                   .maximum_phase = grid.maximum_phase,
                                   .limber_phi_lmin = grid.limber_phi_lmin};
  rc = 0;
done:
  camb_power_table_free(limber_tables[0]);
  camb_power_table_free(limber_tables[1]);
  camb_window_sources_release(&windows);
  camb_local_bispectrum_free(local);
  free(lensing);
  free(spectra);
  free(sources);
  free(power);
  free(initial);
  free(output.transfer);
  camb_axis_release(&matter);
  camb_sampling_release(&grid);
  return rc;
}

/** Project CMB spectra and optionally report the actual integration grid.
 * @param options Local settings receiving the resolved endpoint.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param band Caller-owned LQC and GR spectra and optional cross and gradient arrays.
 * @param report Optional output describing the actual projection grids.
 * @param sweep Optional refinement schedule for nested linear grids.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int project_c_scalar(cmb_options_t* options, const cmb_primordial_t* primordial, cmb_scalar_band_t* band,
                            struct projection_report* report, const camb_scalar_refinement_t* sweep) {
  if (!options || !options->c_projection || !band) return 1;
  cmb_point_t *rows = band->lqc, *gr = band->gr;
  const cmb_cosmology_t* cosmology = &options->cosmology;
  const cmb_c_projection_t* projection = options->c_projection;
  real_t k_min = projection->k_min, k_max = projection->k_max;
  real_t curvature, first_mode = 0.;
  size_t k_count = projection->k_count;
  int input_lmax = projection->lens_lmax, output_lmax = options->lmax;
  int tensors = projection->tensors;
  const camb_initial_power_law_t* power_law = projection->power_law;
  const camb_external_nonlinear_t* external = projection->external_nonlinear;
  size_t nonlinear_epoch_count = 0;
  size_t* epochs = NULL;
  cmb_history_t history = {0};
  camb_sampling_t harmonic = {0};
  transfer_power_t* power = NULL;
  real_t* k = NULL;
  int rc = 1;

  const camb_bispectrum_options_t* bispectrum = &projection->bispectrum;
  if ((band->lqc_bispectrum.write || band->gr_bispectrum.write) && !camb_bispectrum_enabled(bispectrum)) return 1;
  if ((band->lqc_bispectrum.radial || band->gr_bispectrum.radial) && !bispectrum->primordial) return 1;
  if (bispectrum->primordial && projection->omk != 0.) return 1;
  if (band->covariance.write && !projection->windows) return 1;
  if (projection->windows && (projection->primary_only || !projection->camb_max_k_eta || projection->omk != 0.))
    return 1;
  if (projection->primary_only &&
      (!(projection->camb_max_k_eta > 0.) || projection->use_sampled_limit || projection->halofit || external ||
       projection->accurate_bb || projection->lens_template || projection->limber_phi_lmin || band->cross ||
       band->gradients || bispectrum->lensing ||
       (projection->lensing_amplitude_set && projection->lensing_amplitude != 0.)))
    return 1;
  if (camb_bispectrum_enabled(bispectrum) &&
      (!projection->camb_max_k_eta || camb_bispectrum_validate(&projection->bispectrum, output_lmax)))
    return 1;
  if (!rows || !gr || (external && projection->halofit) ||
      (sweep && (tensors || projection->omk || external || projection->camb_max_k_eta || projection->halofit)) ||
      (power_law ? primordial != NULL : (!primordial || !primordial->rows || primordial->node_count < 2)) ||
      (!projection->camb_max_k_eta && (!(k_min > 0. && k_min < k_max) || !real_isfinite(k_max) || k_count < 3 ||
                                       !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES ||
                                       (projection->accurate_bb && camb_lensing_curved(projection->lensing_method)))) ||
      output_lmax < 2 || input_lmax < output_lmax ||
      (input_lmax == output_lmax && scalar_lensing_amplitude(projection) != 0.) || input_lmax > ANGULAR_GRID_MAX_ELL ||
      !(cosmology->accuracy >= CAMB_MIN_BOOST && cosmology->accuracy <= CAMB_MAX_BOOST))
    return 1;
  if (cmb_spectra_history(options, projection->omk, projection->w0, projection->wa, &history)) goto out_free;
  history.limber_phi_lmin = projection->limber_phi_lmin;
  if (projection->acoustic_grid && history.limber_phi_lmin) history.bessel_integral_boost = cosmology->accuracy;
  history.integrate_massive = projection->integrate_massive;
  history.radiation = projection->full_radiation ? CAMB_RADIATION_FULL : CAMB_RADIATION_CMB;
  if (history.limber_phi_lmin == 1 || history.limber_phi_lmin > ANGULAR_GRID_MAX_ELL ||
      (projection->acoustic_grid && history.spatial_curvature != 0.))
    goto out_free;
  if (projection->camb_max_k_eta) {
    rc = project_camb_grid(options, primordial, &history, band, report);
    if (!rc && tensors) {
      int last = projection->spin_lmax;
      if (!last) {
        last = CAMB_GRID_TENSOR_DEFAULT_LMAX;
        if (last > options->lmax) last = options->lmax;
      }
      real_t phase = projection->tensor_max_k_eta;
      if (!phase) phase = equation_camb_tensor_phase(last);
      rc = project_sampled_spin(options, primordial, &history, CAMB_TENSOR, last, phase, 0., 0., rows + 2, gr + 2,
                                report ? &report->tensor : NULL);
    }
    goto out_free;
  }
  curvature = history.spatial_curvature;
  if (projection->lensing_method == CAMB_LENS_HARMONIC && scalar_lensing_amplitude(projection) > 0.) {
    real_t today = history.background[history.count - 1].eta;
    real_t scale = equation_transverse_distance(curvature, today) / today;
    if (camb_sampling_scalar_orders(input_lmax, curvature, scale, sampling_options(options), &harmonic) ||
        output_lmax > camb_sampling_lensed_endpoint(&harmonic))
      goto out_free;
  }
  if (curvature > 0.) {
    k_count = closed_mode_range(curvature, k_min, k_max, 1., input_lmax, &first_mode);
    if (!k_count) goto out_free;
  } else if (curvature < 0.) {
    k_min = real_fmax(k_min, real_nextafter(real_sqrt(-curvature), INFINITY));
    if (k_min >= k_max) goto out_free;
  }
  if (projection->halofit || external)
    nonlinear_epoch_count = (size_t)real_lround(cosmology->accuracy * CAMB_NONLINEAR_EPOCH_COUNT);
  real_t limit = nonlinear_k_limit(projection, cosmology->accuracy, 1, 0.);
  size_t modes = nonlinear_mode_count(projection, cosmology->accuracy, 1, limit, k_count);
  if (!modes) goto out_free;
  k = malloc(modes * sizeof *k);
  power = malloc(modes * sizeof *power);
  if (nonlinear_epoch_count) epochs = malloc(nonlinear_epoch_count * sizeof *epochs);
  if (!k || !power || (nonlinear_epoch_count && !epochs)) goto out_free;
  if (curvature > 0.) {
    for (size_t i = 0; i < k_count; ++i) {
      real_t nu = first_mode + (real_t)i;

      k[i] = equation_closed_scalar_k(nu, curvature);
    }
  } else if (projection->acoustic_grid) {
    if (camb_acoustic_grid(k_min, k_max, k_count, history.recombination_distance_star_mpc, input_lmax, k))
      goto out_free;
  } else {
    cmb_log_k_grid(k_min, k_max, k_count, k);
  }
  if (modes > k_count) cmb_log_k_grid(k_max, limit, modes - k_count + 1, k + k_count - 1);
  if (cmb_history_set_mode_range(&history, k[modes - 1], cosmology->accuracy)) goto out_free;
  if (power_law ? sample_power_law_grid(power_law, modes, k, power)
                : sample_primordial_grid(primordial, modes, k, power, tensors && curvature == 0.))
    goto out_free;
  if (nonlinear_epoch_count && c_scalar_nonlinear_epochs(&history, cosmology->accuracy, epochs, nonlinear_epoch_count))
    goto out_free;
  real_t step = REAL_C(1.) / cosmology->accuracy;
  if (report)
    *report = (struct projection_report){.dark_energy = dark_energy_report(history.dark_energy),
                                         .k_count = k_count,
                                         .k_min = k[0],
                                         .k_max = k[k_count - 1],
                                         .nonlinear_k_max = limit,
                                         .limber_phi_lmin = history.limber_phi_lmin};
  int failed = camb_scalar_lensed_parallel(cosmology, &history, k, power, k_count, input_lmax, output_lmax, step, 0,
                                           scalar_lensing_amplitude(projection), epochs, nonlinear_epoch_count,
                                           projection->halofit, projection->feedback, external, options->scalar_initial,
                                           rows, gr,
                                           (camb_scalar_run_t){.workers = projection->workers,
                                                               .cross = band->cross,
                                                               .gradients = band->gradients,
                                                               .lens_template = projection->lens_template,
                                                               .harmonic_grid = harmonic.ell ? &harmonic : NULL,
                                                               .lensing_method = projection->lensing_method,
                                                               .accurate_bb = projection->accurate_bb,
                                                               .matter_k_count = modes,
                                                               .refinement = sweep});
  if (failed) goto out_free;
  if (tensors && (curvature == 0. ? add_c_tensors(cosmology, &history, k, power, k_count, output_lmax, rows, gr)
                                  : add_curved_c_tensors(options, primordial, &history, rows, gr)))
    goto out_free;
  rc = 0;
out_free:
  camb_sampling_release(&harmonic);
  cmb_history_release(&history);
  free(power);
  free(k);
  free(epochs);
  return rc;
}

size_t cmb_scalar_capacity(const cmb_options_t* options) {
  if (!options || !options->c_projection) return 0;
  const cmb_c_projection_t* projection = options->c_projection;
  int limit = options->lmax;
  const int margin = camb_lensing_margin(projection->lensing_method);
  if (!margin || projection->lens_lmax > ANGULAR_GRID_MAX_ELL ||
      (projection->lens_template && !camb_lensing_curved(projection->lensing_method)))
    return 0;
  if (projection->use_sampled_limit) {
    if (!(projection->camb_max_k_eta > 0.) || projection->lens_lmax < margin + 2) return 0;
    limit = projection->lens_lmax - margin;
  }
  return limit >= 2 && limit <= projection->lens_lmax ? (size_t)limit + 1 : 0;
}

int cmb_project_c_scalar_band(const cmb_options_t* options, const cmb_primordial_t* primordial,
                              cmb_scalar_band_t* band) {
  size_t count = cmb_scalar_capacity(options);
  if (!count || !band || band->capacity < count || !band->lqc || !band->gr || band->lqc == band->gr) return 1;
  cmb_options_t effective = *options;
  effective.lmax = (int)count - 1;
  if (project_c_scalar(&effective, primordial, band, NULL, NULL)) return 1;
  band->lmax = effective.lmax;
  return 0;
}

int cmb_project_c_scalar(const cmb_options_t* options, const cmb_primordial_t* primordial, cmb_point_t* rows,
                         cmb_point_t* gr) {
  if (!options || !options->c_projection) return 1;
  /* The fixed-size API has no return slot for a sampled endpoint. */
  cmb_c_projection_t projection = *options->c_projection;
  projection.use_sampled_limit = 0;
  cmb_options_t fixed = *options;
  fixed.c_projection = &projection;
  cmb_scalar_band_t band = {.lqc = rows, .gr = gr, .capacity = cmb_scalar_capacity(&fixed)};
  return cmb_project_c_scalar_band(&fixed, primordial, &band);
}

/** Append the selected angular accuracy and interpolation settings to the current JSON record.
 * @param options Cosmology, numerical settings and output options.
 */
static void print_angular_accuracy(const cmb_options_t* options) {
  const cmb_cosmology_t* c = &options->cosmology;
  const cmb_c_projection_t* p = options->c_projection;
  printf(
      ",\"accurate_polarization\":%d,\"accurate_reionization\":%d,"
      "\"l_accuracy_boost\":%s,\"l_sample_boost\":%s",
      !c->fast_polarization, !c->fast_reionization,
      REAL_TEXT(equation_camb_angular_boost(c->accuracy, c->hierarchy_boost)),
      REAL_TEXT(camb_bispectrum_enabled(&p->bispectrum) ? CAMB_GRID_FULL_ELL_BOOST
                                                        : equation_camb_angular_boost(c->accuracy, p->sample_boost)));
}

/** Compute and print a standalone unlensed tensor or vector band.
 * @param options Cosmology, numerical settings and output options.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param mode Tensor or vector perturbation type.
 * @param shear Initial vector shear amplitude.
 * @param stress Initial magnetic anisotropic stress in units of the photon density.
 * @return Zero on success and nonzero if computation or output fails.
 */
static int print_sampled_spin(const cmb_options_t* options, const cmb_primordial_t* primordial,
                              camb_angular_mode_t mode, real_t shear, real_t stress) {
  const cmb_c_projection_t* p = options->c_projection;
  if ((p->omk && mode != CAMB_TENSOR) || p->halofit || p->external_nonlinear || !p->camb_max_k_eta || p->primary_only ||
      p->lensing_amplitude_set || p->print_lens_cross || p->print_lens_gradients ||
      camb_bispectrum_enabled(&p->bispectrum) || options->scalar_initial || options->planck_low ||
      options->planck_lensing || options->planck_plik)
    return 1;
  size_t count = (size_t)options->lmax - 1;
  cmb_point_t* rows = calloc(2 * count, sizeof *rows);
  cmb_history_t history = {0};
  struct spin_report report;
  int last = p->spin_lmax > options->lmax ? p->spin_lmax : options->lmax;
  int rc = 1;
  if (!rows || cmb_spectra_history(options, p->omk, p->w0, p->wa, &history) ||
      project_sampled_spin(options, primordial, &history, mode, last, p->camb_max_k_eta, shear, stress, rows,
                           rows + count, &report))
    goto done;
  printf(
      "{\"event\":\"%s\",\"rows\":%zu,\"lmax\":%d,\"k_nodes\":%zu,"
      "\"k_min_mpc_inv\":%s,\"k_max_mpc_inv\":%s,\"camb_grid\":1,"
      "\"max_k_eta\":%s,\"source_k_nodes\":%zu,\"source_time_nodes\":%zu,"
      "\"ell_nodes\":%zu,\"accuracy\":%s,\"primordial_model\":\"%s\"",
      mode == CAMB_TENSOR ? "cmb_tensors" : "cmb_vectors", 2 * count, options->lmax, report.k_count,
      REAL_TEXT(report.k_min), REAL_TEXT(report.k_max), REAL_TEXT(report.phase), report.source_count, report.time_count,
      report.ell_count, REAL_TEXT(options->cosmology.accuracy), p->power_law ? "power-law" : "table");
  print_angular_accuracy(options);
  printf(",\"spin_lmax\":%d,\"omk\":%s", report.lmax, REAL_TEXT(p->omk));
  if (mode == CAMB_VECTOR) printf(",\"shear\":%s,\"magnetic_stress\":%s", REAL_TEXT(shear), REAL_TEXT(stress));
  print_dark_energy(&options->cosmology, &history.dark_energy);
  print_recfast_options(&options->cosmology);
  puts("}");
  rc = options->print_points ? print_cmb_points(options->lmax, rows, rows + count) : (fflush(stdout) || ferror(stdout));
done:
  if (rc) fprintf(stderr, "Cannot project sampled %s modes\n", mode == CAMB_TENSOR ? "tensor" : "vector");
  cmb_history_release(&history);
  free(rows);
  return rc;
}

int cmb_print_tensors(const cmb_options_t* options, const cmb_primordial_t* primordial) {
  if (!options || !options->c_projection || options->lmax < 2 || options->lmax > ANGULAR_GRID_MAX_ELL) return 1;
  return print_sampled_spin(options, primordial, CAMB_TENSOR, 0., 0.);
}

int cmb_print_vectors(const cmb_options_t* options, const cmb_primordial_t* primordial, real_t shear, real_t stress) {
  if (!options || !options->c_projection || options->lmax < 2 || options->lmax > ANGULAR_GRID_MAX_ELL ||
      options->cosmology.sum_mnu != 0. || options->cosmology.sterile_mass_ev != 0. || !real_isfinite(shear) ||
      !real_isfinite(stress))
    return 1;
  const cmb_c_projection_t* p = options->c_projection;
  if (p->camb_max_k_eta) {
    if (p->w0 != -1. || p->wa || p->tensors) return 1;
    return print_sampled_spin(options, primordial, CAMB_VECTOR, shear, stress);
  }
  size_t n = p->k_count, count = (size_t)options->lmax - 1;
  if (p->omk || p->w0 != -1. || p->wa || p->tensors || p->halofit || p->external_nonlinear ||
      (primordial && (!primordial->rows || primordial->node_count < 2)) || p->primary_only ||
      p->lensing_amplitude_set || options->scalar_initial || options->planck_low || options->planck_lensing ||
      options->planck_plik || !!p->power_law == !!primordial || n < 3 || !(n % 2) || n > ANGULAR_GRID_MAX_NODES ||
      !(p->k_min > 0. && p->k_max > p->k_min))
    return 1;
  cmb_history_t history = {0};
  real_t* k = malloc(n * sizeof *k);
  transfer_power_t* power = malloc(n * sizeof *power);
  camb_vector_power_t* vectors = malloc(n * sizeof *vectors);
  int* ells = malloc(count * sizeof *ells);
  angular_result_t* spectra = malloc(count * sizeof *spectra);
  cmb_point_t* rows = calloc(2 * count, sizeof *rows);
  int rc = 1;
  if (!k || !power || !vectors || !ells || !spectra || !rows ||
      cmb_spectra_history(options, 0., p->w0, p->wa, &history))
    goto out;
  if (p->power_law ? power_law_grid(p->power_law, p->k_min, p->k_max, n, k, power)
                   : c_scalar_grid(primordial, p->k_min, p->k_max, n, k, power, 0))
    goto out;
  /* GetInitPowerArrayVec in CAMB uses ScalarPower(k). */
  for (size_t i = 0; i < n; ++i) vectors[i] = (camb_vector_power_t){power[i].scalar, power[i].gr_scalar};
  for (size_t i = 0; i < count; ++i) ells[i] = (int)i + 2;
  if (camb_vector_spectra(&options->cosmology, &history, ells, count, k, vectors, n, shear, stress,
                          REAL_C(1.) / options->cosmology.accuracy, spectra))
    goto out;
  real_t scale = equation_cmb_microkelvin(options->cosmology.temperature);
  for (size_t i = 0; i < count; ++i) {
    add_angular_power(rows + i, &spectra[i].lqc_cl, scale * scale);
    add_angular_power(rows + count + i, &spectra[i].gr_cl, scale * scale);
  }
  printf(
      "{\"event\":\"cmb_vectors\",\"rows\":%d,\"lmax\":%d,\"k_nodes\":%d,"
      "\"k_min_mpc_inv\":%s,\"k_max_mpc_inv\":%s,\"shear\":%s,"
      "\"magnetic_stress\":%s,\"primordial_model\":\"%s\"}\n",
      (int)(2 * count), options->lmax, (int)n, REAL_TEXT(p->k_min), REAL_TEXT(p->k_max), REAL_TEXT(shear),
      REAL_TEXT(stress), p->power_law ? "power-law" : "table");
  rc = options->print_points ? print_cmb_points(options->lmax, rows, rows + count) : (fflush(stdout) || ferror(stdout));
out:
  if (rc) fprintf(stderr, "Cannot project compensated vector modes\n");
  free(rows);
  free(spectra);
  free(ells);
  free(vectors);
  free(power);
  free(k);
  cmb_history_release(&history);
  return rc;
}

/** Exercise the same decimal round trip as --score-spectra before scoring,
 * including when no point rows are requested.
 * @param rows Directly indexed spectrum values updated in place.
 * @param lmax Largest requested multipole, inclusive.
 * @return Zero on a successful round trip, one on conversion failure.
 */
static int round_for_replay(cmb_point_t* rows, int lmax) {
  for (int ell = 2; ell <= lmax; ++ell) {
    cmb_point_t* p = &rows[ell];
    if (real_round_for_output(&p->tt) || real_round_for_output(&p->ee) || real_round_for_output(&p->bb) ||
        real_round_for_output(&p->te) || real_round_for_output(&p->phi_phi))
      return 1;
  }
  return 0;
}

/** Borrowed spectra and reporting context for a single grid or a sequence of nested grids. */
struct scalar_output {
  const cmb_options_t* options;
  cmb_scalar_band_t band;
  struct projection_report report;
};

/** Serialize one radial shell and angular order of the local primordial template.
 * @param context Borrowed solution label.
 * @param radius Comoving radius in Mpc.
 * @param width Radial integration weight in Mpc.
 * @param ell Angular order.
 * @param radial Alpha and beta functions in CAMB export units.
 * @return Zero on success, nonzero on output error.
 */
static int print_radial(void* context, real_t radius, real_t width, int ell, const camb_bispectrum_radial_t* radial) {
  printf(
      "{\"event\":\"cmb_bispectrum_radial\",\"solution\":\"%s\",\"ell\":%d,"
      "\"r_mpc\":%s,\"dr_mpc\":%s,\"alpha_t\":%s,\"beta_t\":%s,\"alpha_e\":%s,\"beta_e\":%s}\n",
      (const char*)context, ell, REAL_TEXT(radius), REAL_TEXT(width), REAL_TEXT(radial->alpha_t),
      REAL_TEXT(radial->beta_t), REAL_TEXT(radial->alpha_e), REAL_TEXT(radial->beta_e));
  return ferror(stdout);
}

/** Print one scalar field label for the window covariance stream.
 * @param field Field index in the covariance matrix.
 */
static void print_window_field(size_t field) {
  static const char* const names[] = {"T", "E", "P"};
  if (field < CAMB_FIRST_WINDOW)
    fputs(names[field], stdout);
  else
    printf("W%zu", field - CAMB_FIRST_WINDOW + 1);
}

/** Stream an upper-triangular entry in the dimensionless unlensed D_ell matrix.
 * @param context Unused callback context.
 * @param row Borrowed entry with the two solutions at one multipole.
 * @return Zero on success, nonzero on an output error.
 */
static int print_covariance(void* context, const camb_window_covariance_t* row) {
  (void)context;
  printf("{\"event\":\"cmb_window_covariance\",\"ell\":%d,\"first\":\"", row->ell);
  print_window_field(row->first);
  fputs("\",\"second\":\"", stdout);
  print_window_field(row->second);
  printf("\",\"lqc\":%s,\"gr\":%s}\n", REAL_TEXT(row->lqc), REAL_TEXT(row->gr));
  return ferror(stdout);
}

/** Serialize one parity-selected scalar bispectrum in microkelvin cubed.
 * @param context Borrowed solution label.
 * @param row Sorted angular triangle in CAMB field order.
 * @return Zero on success, nonzero on a standard output error.
 */
static int print_bispectrum(void* context, const camb_bispectrum_row_t* row) {
  static const char* const even[CAMB_BISPECTRUM_EVEN_CHANNELS] = {"ttt", "tte", "tet", "tee",
                                                                  "ett", "ete", "eet", "eee"};
  static const char* const odd[CAMB_BISPECTRUM_ODD_CHANNELS] = {"ttb", "teb", "tbt", "tbe", "etb", "eeb",
                                                                "ebt", "ebe", "btt", "bte", "bet", "bee"};
  int single_b = row->parity == CAMB_BISPECTRUM_ODD;
  const char* const* names = single_b ? odd : even;
  printf(
      "{\"event\":\"cmb_bispectrum\",\"kind\":\"%s\",\"solution\":\"%s\","
      "\"parity\":\"%s\",\"l1\":%d,\"l2\":%d,\"l3\":%d",
      row->kind == CAMB_BISPECTRUM_LOCAL ? "local" : "lensing", (const char*)context, single_b ? "odd" : "even",
      row->l1, row->l2, row->l3);
  for (int i = 0; i < row->count; ++i) printf(",\"%s\":%s", names[i], REAL_TEXT(row->value[i]));
  puts("}");
  return ferror(stdout);
}

/** Write raw flat-sky gradient spectra as named fields in CAMB column order.
 * @param power Gradient power for one scalar solution in microkelvin squared.
 * @param solution Solution label for the primordial input.
 * @param ell Current multipole.
 */
static void print_gradient(const camb_gradient_power_t* power, const char* solution, int ell) {
  static const char* const names[CAMB_GRADIENT_COUNT] = {[CAMB_T_GRAD_T] = "t_grad_t",
                                                         [CAMB_E_GRAD_E] = "e_grad_e",
                                                         [CAMB_B_GRAD_B] = "b_grad_b",
                                                         [CAMB_PP_PERP] = "pp_perp",
                                                         [CAMB_T_GRAD_E] = "t_grad_e",
                                                         [CAMB_TP_PERP] = "tp_perp",
                                                         [CAMB_GRAD_T_SQUARED] = "grad_t_squared",
                                                         [CAMB_GRAD_T_GRAD_T] = "grad_t_grad_t"};
  printf("{\"event\":\"cmb_lens_gradient\",\"solution\":\"%s\",\"ell\":%d", solution, ell);
  for (int i = 0; i < CAMB_GRADIENT_COUNT; ++i) printf(",\"%s\":%s", names[i], REAL_TEXT(power->value[i]));
  puts("}");
}

/** Print one grid's metadata, any selected likelihoods and optional spectra.
 * @param context Current scalar output buffers, projection report and options.
 * @param k_count Number of wavenumbers on the current grid.
 * @return Zero on success and nonzero if computation or output fails.
 */
static int write_scalar_grid(void* context, size_t k_count) {
  const struct scalar_output* output = context;
  const cmb_options_t* options = output->options;
  const cmb_c_projection_t* projection = options->c_projection;
  int output_lmax = options->lmax;
  cmb_point_t *rows = output->band.lqc, *gr = output->band.gr;
  const camb_lensing_cross_t* cross = output->band.cross;
  const camb_gradient_pair_t* gradients = output->band.gradients;
  struct projection_report report = output->report;
  report.k_count = k_count;
  planck_result_t scores;
  const int score = options->planck_low || options->planck_lensing || options->planck_plik;
  if ((score && (round_for_replay(rows, output_lmax) || round_for_replay(gr, output_lmax) ||
                 evaluate_planck(options, rows, gr, &scores))) ||
      (options->cancelled && options->cancelled()))
    return 1;
  printf(
      "{\"event\":\"cmb_c_scalar\",\"rows\":%d,\"k_min_mpc_inv\":%s,"
      "\"k_max_mpc_inv\":%s,\"k_nodes\":%d,\"lens_lmax\":%d,\"lmax\":"
      "%d,\"acoustic_grid\":%d,\"limber_phi_lmin\":%d,\"lensing_method\":\"%s\",\"lens_template\":%d,"
      "\"nonlinear_k_max_mpc_inv\":%s,"
      "\"full_radiation\":%d,\"integrate_massive\":%d,\"massive_neutrinos\":%u,"
      "\"nu_hierarchy\":\"%s\",\"sum_mnu_ev\":%s,\"meff_sterile_ev\":%s,"
      "\"accuracy\":%s,"
      "\"unlensed_tensors\":%s,\"lensing_model\":\"%s\",\"alens\":%s,"
      "\"omk\":%s,\"dark_energy_w0\":%s,\"dark_energy_wa\":%s,"
      "\"primordial_model\":\"%s\"",
      2 * (output_lmax - 1), REAL_TEXT(report.k_min), REAL_TEXT(report.k_max), (int)report.k_count,
      projection->lens_lmax, output_lmax, projection->acoustic_grid, (int)report.limber_phi_lmin,
      camb_lensing_method_name(projection->lensing_method),
      !projection->primary_only && !(projection->windows && projection->windows->omit_remapping) &&
          camb_lensing_curved(projection->lensing_method) && (projection->lens_template || report.maximum_phase > 0.),
      REAL_TEXT(report.nonlinear_k_max), projection->full_radiation, projection->integrate_massive,
      cmb_massive_species(&options->cosmology), camb_neutrino_hierarchy_name(options->cosmology.neutrino_hierarchy),
      REAL_TEXT(options->cosmology.sum_mnu), REAL_TEXT(options->cosmology.sterile_mass_ev),
      REAL_TEXT(options->cosmology.accuracy), projection->tensors ? "true" : "false",
      projection->external_nonlinear ? "external-ratio" : halofit_label(projection->halofit),
      REAL_TEXT(scalar_lensing_amplitude(projection)), REAL_TEXT(projection->omk), REAL_TEXT(report.dark_energy.w0),
      REAL_TEXT(report.dark_energy.wa), projection->power_law ? "power-law" : "table");
  printf(",\"camb_grid\":%d,\"primary_only\":%d", report.maximum_phase > 0., projection->primary_only);
  if (report.maximum_phase > 0.) {
    print_angular_accuracy(options);
    printf(",\"cl_spline_template\":%d", !sampling_options(options).omit_cl_template);
  }
  if (report.maximum_phase > 0.)
    printf(
        ",\"max_k_eta\":%s,\"source_k_nodes\":%zu,\"source_time_nodes\":%zu,"
        "\"ell_nodes\":%zu,\"matter_k_nodes\":%zu,\"accurate_bb\":%d",
        REAL_TEXT(report.maximum_phase), report.source_count, report.time_count, report.ell_count, report.matter_count,
        projection->accurate_bb);
  if (projection->windows) {
    printf(",\"window_count\":%zu,\"window_lmax\":%d,\"limber_windows\":%d,\"window_alens\":%s",
           projection->windows->count, projection->lens_lmax, projection->windows->limber,
           REAL_TEXT(deflection_amplitude(projection)));
    if (camb_windows_have_21cm(projection->windows)) {
      unsigned terms = projection->windows->line_terms;
      printf(",\"line_units\":\"%s\",\"window_e_field\":\"%s\"",
             terms & CAMB_21CM_FRACTIONAL_POWER ? "fractional" : "mK",
             terms & CAMB_21CM_REIONIZATION_POLARIZATION ? "21cm" : "cmb");
    }
  }
  if (gradients) printf(",\"gradient_rows\":%d", 2 * (output_lmax - 1));
  if (projection->bispectrum.lensing) printf(",\"lensing_bispectrum\":1");
  if (projection->bispectrum.primordial)
    printf(",\"primordial_bispectrum\":1,\"export_alpha_beta\":%d", projection->bispectrum.export_alpha_beta);
  if (report.tensor.lmax)
    printf(
        ",\"tensor_lmax\":%d,\"tensor_max_k_eta\":%s,\"tensor_k_nodes\":%zu,"
        "\"tensor_source_k_nodes\":%zu,\"tensor_source_time_nodes\":%zu,"
        "\"tensor_ell_nodes\":%zu",
        report.tensor.lmax, REAL_TEXT(report.tensor.phase), report.tensor.k_count, report.tensor.source_count,
        report.tensor.time_count, report.tensor.ell_count);
  print_dark_energy(&options->cosmology, &report.dark_energy);
  print_recfast_options(&options->cosmology);
  puts("}");
  if (score) print_planck(&scores);
  if (cross)
    for (int ell = 2; ell <= output_lmax; ++ell)
      printf(
          "{\"event\":\"cmb_lens_cross\",\"ell\":%d,"
          "\"lqc_phi_t\":%s,\"lqc_phi_e\":%s,"
          "\"gr_phi_t\":%s,\"gr_phi_e\":%s}\n",
          ell, REAL_TEXT(cross[ell].lqc_phi_t), REAL_TEXT(cross[ell].lqc_phi_e), REAL_TEXT(cross[ell].gr_phi_t),
          REAL_TEXT(cross[ell].gr_phi_e));
  if (gradients)
    for (int ell = 2; ell <= output_lmax; ++ell) {
      print_gradient(&gradients[ell].lqc, "lqc", ell);
      print_gradient(&gradients[ell].gr, "gr", ell);
    }
  return options->print_points ? print_cmb_points(output_lmax, rows + 2, gr + 2) : (fflush(stdout) || ferror(stdout));
}

int cmb_print_c_scalar_grids(const cmb_options_t* requested, const cmb_primordial_t* primordial, const size_t* coarse,
                             size_t levels) {
  if (!requested || !requested->c_projection) return 1;
  const cmb_c_projection_t* projection = requested->c_projection;
  /* The angular grid can move the last lensed knot in either direction.
   * Allocate the largest permitted band, then use the resolved limit for
   * remapping, scoring and serialization without changing caller options. */
  size_t count = cmb_scalar_capacity(requested);
  if (!count) return 1;
  cmb_options_t effective = *requested;
  effective.lmax = (int)count - 1;
  cmb_options_t* options = &effective;
  cmb_point_t* rows = calloc(2 * count, sizeof *rows);
  if (!rows) return 1;
  struct scalar_output output = {.options = options, .band = {.capacity = count, .lqc = rows, .gr = rows + count}};
  cmb_scalar_band_t* band = &output.band;
  int rc = 1;
  if (projection->windows) band->covariance.write = print_covariance;
  if (camb_bispectrum_enabled(&projection->bispectrum)) {
    band->lqc_bispectrum = (camb_bispectrum_sink_t){.write = print_bispectrum, .context = "lqc"};
    band->gr_bispectrum = (camb_bispectrum_sink_t){.write = print_bispectrum, .context = "gr"};
    if (projection->bispectrum.export_alpha_beta)
      band->lqc_bispectrum.radial = band->gr_bispectrum.radial = print_radial;
  }
  if (projection->print_lens_cross) {
    band->cross = malloc(count * sizeof *band->cross);
    if (!band->cross) goto out_free;
  }
  if (projection->print_lens_gradients) {
    band->gradients = malloc(count * sizeof *band->gradients);
    if (!band->gradients) goto out_free;
  }
  camb_scalar_refinement_t sweep = {coarse, levels, write_scalar_grid, &output};
  if (project_c_scalar(options, primordial, band, &output.report, levels ? &sweep : NULL)) {
    fprintf(stderr, "C scalar CMB projection failed for the supplied band\n");
    goto out_free;
  }
  rc = write_scalar_grid(&output, output.report.k_count);
out_free:
  free(band->gradients);
  free(band->cross);
  free(rows);
  return rc;
}

int cmb_print_c_scalar(const cmb_options_t* options, const cmb_primordial_t* primordial) {
  return cmb_print_c_scalar_grids(options, primordial, NULL, 0);
}
