/* Independent CAMB GetOutputEvolution and GetBackgroundThermalEvolution
 * samples from the linear model in tests/reference/camb.ini. The entire
 * set of wavenumbers was evolved on the same thermodynamic time grid. */
#include <camb/camb_time_evolution.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <helpers/test_camb_reference.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const cmb_cosmology_t reference_model = {.recfast = &camb_reference_recfast,
                                                .hubble = REAL_C(67.4),
                                                .omega_b = REAL_C(.0224),
                                                .omega_c = REAL_C(.12),
                                                .tau = REAL_C(.054),
                                                .sum_mnu = REAL_C(.06),
                                                .neff = REAL_C(3.046),
                                                .helium_y = REAL_C(.245),
                                                .temperature = REAL_C(2.7255),
                                                .accuracy = 2.};
static const real_t wave_numbers[] = {REAL_C(.001), REAL_C(.01), REAL_C(.03), REAL_C(.07), REAL_C(.12),
                                      REAL_C(.17),  REAL_C(.22), REAL_C(.35), .5};
static const size_t epochs[] = {630, 745, 800, 825, 850, 870, 880, 900, 930, 960, 1000, 1500, 2400, 2910};

enum {
  mode_count = sizeof wave_numbers / sizeof wave_numbers[0],
  epoch_count = sizeof epochs / sizeof epochs[0],
  reference_count = 4001,
  header_capacity = 512,
};

enum {
  eta,
  kh,
  cdm,
  baryon,
  photon,
  massless,
  massive,
  total,
  no_nu,
  total_de,
  weyl,
  v_cdm,
  v_b,
  v_bc,
  psi_n,
  phi_n,
  scale_factor,
  eta_k,
  hubble,
  growth,
  v_g,
  pi_g,
  electric,
  v_r,
  temperature,
  polarization,
  lensing,
  dopacity,
  ddopacity,
  dvis,
  ddvis,
  column_count
};

static const char* const names[column_count] = {
    "eta",      "k/h",       "cdm",   "baryon", "photon",        "nu",    "mass_nu",  "total",    "no_nu",
    "total_de", "Weyl",      "v_cdm", "v_b",    "v_b_minus_v_c", "psi_n", "phi_n",    "a",        "eta_k",
    "H",        "growth",    "v_g",   "pi_g",   "E_2",           "v_r",   "T_source", "E_source", "phi_source",
    "dopacity", "ddopacity", "dvis",  "ddvis"};

typedef struct {
  real_t squared_error, squared_reference;
} residual_t;

/* Use a relative L2 norm across time for each individual k and observable.
 * This keeps acoustic zeros well behaved without allowing a large-scale
 * mode to hide an error in the diffusion tail. */
static int compare_mode(FILE* file, real_t k, const camb_time_sample_t* samples) {
  residual_t errors[column_count] = {0};
  real_t h = equation_reduced_hubble(reference_model.hubble);
  for (size_t j = 0; j < epoch_count; ++j) {
    size_t index;
    real_t wave;
    if (fscanf(file, "%zu", &index) != 1 || real_read(file, &wave) || index != epochs[j] || index >= reference_count ||
        wave != k)
      return 1;
    const camb_time_sample_t* s = samples + index;
    const camb_matter_transfer_t* m = &s->transfer;
    const real_t values[column_count] = {s->eta_mpc,
                                         k / h,
                                         m->cdm,
                                         m->baryon,
                                         m->photon,
                                         m->massless,
                                         m->massive,
                                         m->total,
                                         m->non_neutrino,
                                         m->total_de,
                                         m->k2_weyl,
                                         m->newtonian_cdm_velocity,
                                         m->newtonian_baryon_velocity,
                                         m->baryon_cdm_velocity,
                                         m->k2_psi_n,
                                         m->k2_phi_n,
                                         s->a,
                                         s->eta_k,
                                         s->conformal_hubble,
                                         s->growth,
                                         s->photon_velocity,
                                         s->photon_quadrupole,
                                         s->polarization_e2,
                                         s->massless_velocity,
                                         s->temperature_source,
                                         s->polarization_source,
                                         s->lensing_source,
                                         s->opacity_dot,
                                         s->opacity_ddot,
                                         s->visibility_dot,
                                         s->visibility_ddot};
    for (size_t col = 0; col < column_count; ++col) {
      real_t reference;
      if (real_read(file, &reference) || !real_isfinite(values[col])) return 1;
      real_t diff = values[col] - reference;
      errors[col].squared_error += diff * diff;
      errors[col].squared_reference += reference * reference;
    }
  }
  const real_t transfer_tolerance = REAL_C(2.e-5);
  const real_t massless_density_tolerance = REAL_C(2.5e-4);
  const real_t opacity_curvature_tolerance = REAL_C(5.e-5);
  const real_t source_tolerance = REAL_C(1.e-5);
  const real_t time_tolerance = 8. * REAL_EPSILON;
  int failed = 0;
  for (size_t col = 0; col < column_count; ++col) {
    real_t tolerance = transfer_tolerance;
    if (col == massless)
      tolerance = massless_density_tolerance;
    else if (col == ddopacity)
      tolerance = opacity_curvature_tolerance;
    else if (col >= temperature && col <= lensing)
      tolerance = source_tolerance;
    else if (col == eta)
      tolerance = time_tolerance;
    real_t relative = real_sqrt(errors[col].squared_error / errors[col].squared_reference);
    if (!(relative <= tolerance)) {
      fprintf(stderr, "k=%s %s normalized RMS %s exceeds %s\n", REAL_TEXT(k), names[col], REAL_TEXT(relative),
              REAL_TEXT(tolerance));
      failed = 1;
    }
  }
  return failed;
}

static int check_evolution(FILE* file, FILE* axis) {
  const real_t step = REAL_C(1.) / reference_model.accuracy;
  const real_t maximum_k = wave_numbers[mode_count - 1];
  size_t count = CMB_HISTORY_STANDARD_NODE_COUNT;
  size_t prefix = CMB_HISTORY_EARLY_PREFIX_COUNT;
  cmb_history_t history = {0};
  char header[header_capacity], extra;
  int rc = 1;
  real_t times[reference_count];
  /* CAMB applies smallTime when switching hierarchies just after an
   * output epoch. Reproduce every original stop, including those between
   * the selected comparison rows, independently of our background grid. */
  for (size_t i = 0; i < reference_count; ++i)
    if (real_read(axis, times + i)) return 1;
  if (fscanf(axis, " %c", &extra) != EOF || ferror(axis)) return 1;

  if (!fgets(header, sizeof header, file) || !strstr(header, "T_source E_source phi_source") ||
      cmb_history_build_early(&reference_model, count, CMB_HISTORY_MINIMUM_INITIAL_A, prefix, &history))
    return 1;
  history.radiation = CAMB_RADIATION_CMB;
  size_t capacity = history.count > reference_count ? history.count : reference_count;
  camb_time_sample_t* samples = malloc(capacity * sizeof *samples);
  if (camb_reference_present(&times[reference_count - 1], history.background[history.count - 1].eta)) goto out;
  if (!samples || !cmb_history_set_mode_range(&history, 0., reference_model.accuracy) ||
      cmb_history_set_mode_range(&history, maximum_k, reference_model.accuracy) ||
      !camb_scalar_time_evolution(&reference_model, &history, maximum_k, NULL, step, NULL) ||
      !camb_scalar_time_evolution(&reference_model, &history, 0., NULL, step, samples))
    goto out;
  for (size_t i = 0; i < mode_count; ++i)
    if (camb_scalar_time_evolution_at(&reference_model, &history, wave_numbers[i], NULL, step, times, reference_count,
                                      samples) ||
        compare_mode(file, wave_numbers[i], samples))
      goto out;
  /* Exercise the separate full-history API through both endpoints. */
  if (camb_scalar_time_evolution(&reference_model, &history, maximum_k, NULL, step, samples)) goto out;
  const camb_time_sample_t* today = samples + history.count - 1;
  if (today->lensing_source != 0. || today->polarization_source != 0.) goto out;
  for (size_t j = 0; j < history.count; ++j)
    if (history.background[j].eta <= history.times.peak && samples[j].lensing_source != 0.) goto out;
  char trailing;
  rc = fscanf(file, " %c", &trailing) != EOF || ferror(file);
out:
  free(samples);
  cmb_history_release(&history);
  return rc;
}

int main(int argc, char** argv) {
  if (argc != 3) return 1;
  FILE* file = fopen(argv[1], "r");
  if (!file) return 1;
  FILE* axis = fopen(argv[2], "r");
  int rc = !axis || check_evolution(file, axis);
  if (axis) fclose(axis);
  fclose(file);
  return rc;
}
