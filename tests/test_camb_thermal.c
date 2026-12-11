/* CAMB GetOutputEvolution and GetBackgroundThermalEvolution at the
 * same times. A second mode fixes the thermal grid before either quantity
 * is sampled. The reference includes the end of hydrogen equilibrium, the
 * visibility peak, reionization and the final two source intervals. */
#include <camb/camb_time_evolution.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <helpers/test_camb_reference.h>
#include <stdlib.h>
#include <string.h>

enum { epochs = 1461, requests = epochs + 1, header_capacity = 512 };
enum {
  conformal_time,
  opacity,
  visibility,
  dopacity,
  ddopacity,
  dvisibility,
  ddvisibility,
  scale_factor,
  total,
  growth,
  t_source,
  e_source,
  phi_source,
  electrons,
  temperature,
  sound_speed2,
  columns
};

typedef struct {
  real_t expected[epochs][columns], times[requests];
  camb_time_sample_t samples[requests];
} thermal_comparison_t;

static const real_t mode = REAL_C(.12);
static const real_t maximum_k = REAL_C(1.272043824879235);
static const real_t step_scale = REAL_C(.5);

/* Absolute errors near a source zero are weighted using the norm of the
 * whole column. The curvature at the sharp Saha switch is particularly
 * sensitive to the phase of CAMB's log-time mesh. */
static const struct {
  const char* name;
  real_t tolerance;
} limits[columns] = {[conformal_time] = {"eta", REAL_C(1.e-30)},
                     [opacity] = {"opacity", REAL_C(1.e-6)},
                     [visibility] = {"visibility", REAL_C(3.e-8)},
                     [dopacity] = {"dopacity", REAL_C(2.e-4)},
                     [ddopacity] = {"ddopacity", REAL_C(3.e-2)},
                     [dvisibility] = {"dvisibility", REAL_C(3.e-8)},
                     [ddvisibility] = {"ddvisibility", REAL_C(2.e-7)},
                     [scale_factor] = {"a", REAL_C(1.e-8)},
                     [total] = {"total", REAL_C(5.e-6)},
                     [growth] = {"growth", REAL_C(1.e-6)},
                     [t_source] = {"T_source", REAL_C(1.e-5)},
                     [e_source] = {"E_source", REAL_C(1.e-5)},
                     [phi_source] = {"phi_source", REAL_C(5.e-6)},
                     [electrons] = {"xe", REAL_C(5.e-7)},
                     [temperature] = {"T_b", REAL_C(2.e-9)},
                     [sound_speed2] = {"cs2", REAL_C(3.e-7)}};

static int compare_epochs(const camb_time_sample_t* samples, const real_t expected[epochs][columns]) {
  real_t error[columns] = {0}, norm[columns] = {0};
  for (size_t j = 0; j < epochs; ++j) {
    const camb_time_sample_t* s = samples + j;
    const real_t values[columns] = {s->eta_mpc,
                                    s->opacity,
                                    s->visibility,
                                    s->opacity_dot,
                                    s->opacity_ddot,
                                    s->visibility_dot,
                                    s->visibility_ddot,
                                    s->a,
                                    s->transfer.total,
                                    s->growth,
                                    s->temperature_source,
                                    s->polarization_source,
                                    s->lensing_source,
                                    s->xe,
                                    s->baryon_temperature,
                                    s->baryon_sound_speed2};
    if (s->visibility != s->opacity * s->transmission || !(s->transmission >= 0. && s->transmission <= 1.)) return 1;
    for (size_t q = 0; q < columns; ++q) {
      real_t reference = expected[j][q], difference = values[q] - reference;
      error[q] += difference * difference;
      norm[q] += reference * reference;
    }
  }
  int failed = 0;
  for (size_t q = 0; q < columns; ++q) {
    real_t relative = real_sqrt(error[q] / norm[q]);
    if (!(relative <= limits[q].tolerance)) {
      fprintf(stderr, "%s normalized RMS %s exceeds %s\n", limits[q].name, REAL_TEXT(relative),
              REAL_TEXT(limits[q].tolerance));
      failed = 1;
    }
  }
  return failed;
}

static int check_requests(const cmb_cosmology_t* c, cmb_history_t* history, FILE* file,
                          thermal_comparison_t* comparison) {
  real_t(*expected)[columns] = comparison->expected;
  real_t* times = comparison->times;
  camb_time_sample_t *samples = comparison->samples, today;
  char header[header_capacity], trailing;
  if (!fgets(header, sizeof header, file) || !strstr(header, "ddopacity")) return 1;
  /* Ask for the epochs in reverse order and repeat the latest one. */
  for (size_t i = epochs; i-- > 0;) {
    for (size_t j = 0; j < columns; ++j)
      if (real_read(file, &expected[i][j])) return 1;
    times[i] = expected[i][conformal_time];
  }
  if (camb_reference_present(&times[0], history->background[history->count - 1].eta)) return 1;
  expected[0][conformal_time] = times[0];
  times[epochs] = times[0];
  const camb_evolution_grid_t grid = {CAMB_TIME_CONFORMAL_MPC, requests, times};
  if (fscanf(file, " %c", &trailing) != EOF || ferror(file) ||
      camb_scalar_evolution_samples(c, history, mode, NULL, step_scale, &grid, samples, &today) ||
      samples[epochs].eta_mpc != samples[0].eta_mpc ||
      samples[epochs].temperature_source != samples[0].temperature_source ||
      today.eta_mpc != history->background[history->count - 1].eta || today.transmission != 1. ||
      today.lensing_source != 0. || compare_epochs(samples, expected))
    return 1;
  return 0;
}

static int check_boundaries(const cmb_cosmology_t* c, cmb_history_t* history) {
  const real_t invalid[] = {-1., NAN, INFINITY, REAL_C(1.e500)};
  camb_time_sample_t sample;
  for (size_t i = 0; i < sizeof invalid / sizeof *invalid; ++i) {
    camb_evolution_grid_t grid = {CAMB_TIME_CONFORMAL_MPC, 1, &invalid[i]};
    if (!camb_scalar_evolution_samples(c, history, mode, NULL, step_scale, &grid, &sample, NULL)) return 1;
    grid.axis = CAMB_TIME_REDSHIFT;
    if (!camb_scalar_evolution_samples(c, history, mode, NULL, step_scale, &grid, &sample, NULL)) return 1;
  }
  cmb_ionization_t ion;
  const real_t first = history->times.first;
  const real_t today = history->background[history->count - 1].eta;
  return !cmb_ionization_at(history, real_nextafter(first, 0.), &ion) ||
         !cmb_ionization_at(history, real_nextafter(today, INFINITY), &ion) ||
         cmb_ionization_at(history, first, &ion) || !(ion.opacity > 0.) || cmb_ionization_at(history, today, &ion) ||
         ion.transmission != 1.;
}

int main(int argc, char** argv) {
  FILE* file = argc == 2 ? fopen(argv[1], "r") : NULL;
  if (!file) return 1;
  cmb_cosmology_t c = camb_reference_cosmology(REAL_C(.054), REAL_C(.06));
  cmb_history_t history = {0};
  c.accuracy = 2.;
  int rc = cmb_history_build_early(&c, CMB_HISTORY_STANDARD_NODE_COUNT, CMB_HISTORY_MINIMUM_INITIAL_A,
                                   CMB_HISTORY_EARLY_PREFIX_COUNT, &history);
  history.radiation = CAMB_RADIATION_CMB;
  thermal_comparison_t* comparison = malloc(sizeof *comparison);
  rc = rc || !comparison || cmb_history_set_mode_range(&history, maximum_k, c.accuracy) ||
       check_boundaries(&c, &history) || check_requests(&c, &history, file, comparison);
  free(comparison);
  cmb_history_release(&history);
  fclose(file);
  return rc;
}
