/* Independent CAMB 1.6.6 GetOutputEvolution and GetBackgroundThermalEvolution
 * samples from the linear model in tests/reference/camb166.ini. The entire
 * set of wavenumbers was evolved on the same thermodynamic time grid. */
#include <flow_real_io.h>
#include <camb/camb_time_evolution.h>
#include <equations.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const cmb_cosmology_t reference_model = {.hubble = REAL_C(67.4),
						.omega_b = REAL_C(.0224),
						.omega_c = REAL_C(.12),
						.tau = REAL_C(.054),
						.sum_mnu = REAL_C(.06),
						.neff = REAL_C(3.046),
						.helium_y = REAL_C(.245),
						.temperature = REAL_C(2.7255),
						.accuracy = 2.};
static const real_t wave_numbers[] = {REAL_C(.001), REAL_C(.01), REAL_C(.03),
				      REAL_C(.07),  REAL_C(.12), REAL_C(.17),
				      REAL_C(.22),  REAL_C(.35), .5};
static const size_t epochs[] = {630, 745, 800, 825,  850,  870,	 880,
				900, 930, 960, 1000, 1500, 2400, 2910};

enum {
  mode_count = sizeof wave_numbers / sizeof wave_numbers[0],
  epoch_count = sizeof epochs / sizeof epochs[0],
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

static const char *const names[column_count] = {
    "eta",	"k/h",	     "cdm",	 "baryon",	  "photon",
    "nu",	"mass_nu",   "total",	 "no_nu",	  "total_de",
    "Weyl",	"v_cdm",     "v_b",	 "v_b_minus_v_c", "a",
    "eta_k",	"H",	     "growth",	 "v_g",		  "pi_g",
    "E_2",	"v_r",	     "T_source", "E_source",	  "phi_source",
    "dopacity", "ddopacity", "dvis",	 "ddvis"};

typedef struct {
  real_t squared_error, squared_reference;
} residual_t;

/* Use a relative L2 norm across time for each individual k and observable.
 * This keeps acoustic zeros well behaved without allowing a large-scale
 * mode to hide an error in the diffusion tail. */
static int compare_mode(FILE *file, const cmb_history_t *history, real_t k,
			const camb_time_sample_t *samples)
{
  residual_t errors[column_count] = {0};
  real_t h = equation_reduced_hubble(reference_model.hubble);
  for (size_t j = 0; j < epoch_count; ++j) {
    size_t index;
    real_t wave;
    if (fscanf(file, "%zu", &index) != 1 || real_read(file, &wave) ||
	index != epochs[j] || wave != k)
      return 1;
    size_t node = index + policy_constants.cmb_history.early_prefix_count;
    const camb_time_sample_t *s = samples + node;
    const camb_matter_transfer_t *m = &s->transfer;
    const real_t values[column_count] = {history->background[node].eta,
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
      real_t expected;
      if (real_read(file, &expected) || !real_isfinite(expected) ||
	  !real_isfinite(values[col]))
	return 1;
      real_t diff = values[col] - expected;
      errors[col].squared_error += diff * diff;
      errors[col].squared_reference += expected * expected;
    }
  }
  const real_t transfer_tolerance = REAL_C(2.e-5);
  const real_t massless_density_tolerance = REAL_C(2.5e-4);
  const real_t opacity_curvature_tolerance = REAL_C(5.e-5);
  const real_t source_tolerance = REAL_C(1.e-5);
  const real_t time_tolerance = REAL_C(1.e-10);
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
    real_t relative =
	real_sqrt(errors[col].squared_error / errors[col].squared_reference);
    if (!(relative <= tolerance)) {
      fprintf(stderr, "k=%s %s normalized RMS %s exceeds %s\n", REAL_TEXT(k),
	      names[col], REAL_TEXT(relative), REAL_TEXT(tolerance));
      failed = 1;
    }
  }
  return failed;
}

static int check_evolution(FILE *file)
{
  const real_t step = REAL_C(1.) / reference_model.accuracy;
  const real_t maximum_k = wave_numbers[mode_count - 1];
  size_t count = policy_constants.cmb_history.standard_node_count;
  size_t prefix = policy_constants.cmb_history.early_prefix_count;
  cmb_history_t history = {0};
  char header[header_capacity];
  int rc = 1;

  if (!fgets(header, sizeof header, file) ||
      !strstr(header, "T_source E_source phi_source") ||
      cmb_history_build_early(&reference_model, count,
			      policy_constants.cmb_history.minimum_initial_a,
			      prefix, &history))
    return 1;
  history.radiation = CAMB_RADIATION_CMB;
  camb_time_sample_t *samples = malloc(history.count * sizeof *samples);
  if (!samples ||
      !cmb_history_set_mode_range(&history, 0., reference_model.accuracy) ||
      cmb_history_set_mode_range(&history, maximum_k,
				 reference_model.accuracy) ||
      !camb_scalar_time_evolution(&reference_model, &history, maximum_k, NULL,
				  step, NULL) ||
      !camb_scalar_time_evolution(&reference_model, &history, 0., NULL, step,
				  samples))
    goto out;
  for (size_t i = 0; i < mode_count; ++i) {
    real_t k = wave_numbers[i];
    if (camb_scalar_time_evolution(&reference_model, &history, k, NULL, step,
				   samples) ||
	compare_mode(file, &history, k, samples))
      goto out;
    const camb_time_sample_t *today = samples + history.count - 1;
    if (today->lensing_source != 0. || today->polarization_source != 0.)
      goto out;
    for (size_t j = 0; j < history.count; ++j)
      if (history.background[j].eta <= history.times.peak &&
	  samples[j].lensing_source != 0.)
	goto out;
  }
  char trailing;
  rc = fscanf(file, " %c", &trailing) != EOF || ferror(file);
out:
  free(samples);
  cmb_history_release(&history);
  return rc;
}

int main(int argc, char **argv)
{
  FILE *file = argc == 2 ? fopen(argv[1], "r") : NULL;
  if (!file)
    return 1;
  int rc = check_evolution(file);
  fclose(file);
  return rc;
}
