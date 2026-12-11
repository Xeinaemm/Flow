/* CAMB evolution for the same three Fourier modes in each model.
 * Input rows contain raw synchronous transfers, before the k^-2 rescaling
 * in CAMB matter-power output. */
#include <camb/camb_quintessence.h>
#include <camb/camb_time_evolution.h>
#include <helpers/real_io.h>
#include <helpers/test_camb_reference.h>
#include <stdlib.h>
#include <string.h>

enum { modes = 3, epochs = 5, header_capacity = 256 };
enum { scale_factor, hubble, cdm, baryon, total, total_de, weyl, growth, t_source, e_source, phi_source, columns };

typedef struct {
  const char* name;
  real_t w0, wa;
  camb_dark_energy_options_t options;
  camb_dark_energy_kind_t expected_kind;
} scenario_t;

#define FLUID_CPL -REAL_C(.8), REAL_C(.15)
#define SLOW_SOUND REAL_C(.08)
static const scenario_t cases[] = {
    {"cold", FLUID_CPL, {.kind = CAMB_DE_FLUID, .sound_speed2 = 0.}, CAMB_DE_FLUID},
    {"sound", FLUID_CPL, {.kind = CAMB_DE_FLUID, .sound_speed2 = SLOW_SOUND}, CAMB_DE_FLUID},
    {"ppf", FLUID_CPL, {.kind = CAMB_DE_PPF, .sound_speed2 = 1.}, CAMB_DE_PPF},
    {"table", -1., 0., {.kind = CAMB_DE_AUTO, .sound_speed2 = SLOW_SOUND}, CAMB_DE_FLUID},
    {"cross", -1., 0., {.kind = CAMB_DE_AUTO, .sound_speed2 = 1.}, CAMB_DE_PPF},
    {"axion",
     -1.,
     0.,
     {.kind = CAMB_DE_AXION,
      .axion = {.w_n = REAL_C(.5), .fraction = REAL_C(.05), .redshift = 3000., .angle = REAL_C(2.5)}},
     CAMB_DE_AXION},
};

/* InitVars now selects k_eta_max_scalar from the active input, including
 * background-only construction before the time evolution request. */
static const real_t background_max_phase = 18000.;
static const real_t accuracy = 2.;

typedef struct {
  real_t k, eta[epochs], expected[epochs][columns];
} mode_data_t;

static int read_cases(FILE* input, const char* name, mode_data_t* data) {
  char line[header_capacity], label[32];
  if (!fgets(line, sizeof line, input)) return 1;
  size_t count = 0;
  while (fscanf(input, "%31s", label) == 1) {
    real_t k, time, values[columns];
    if (real_read(input, &k) || real_read(input, &time)) return 1;
    for (int i = 0; i < columns; ++i)
      if (real_read(input, values + i)) return 1;
    if (strcmp(label, name)) continue;
    if (count >= modes * epochs) return 1;
    mode_data_t* group = data + count / epochs;
    size_t index = count % epochs;
    if (!index) group->k = k;
    if (group->k != k || (index && time <= group->eta[index - 1])) return 1;
    group->eta[index] = time;
    memcpy(group->expected[index], values, sizeof values);
    ++count;
  }
  return count != modes * epochs || ferror(input);
}

/* These knots include the first peak, the log-to-uniform transition
 * and the final two time steps. The f and m of fitted models were read
 * back from CAMB, so integration and peak fitting are tested separately. */
enum { field_knots = 20 };
typedef struct {
  camb_quintessence_options_t inputs;
  camb_quintessence_summary_t peak;
  real_t a[field_knots], phi[field_knots], velocity[field_knots];
} field_reference_t;

static int read_field(FILE* stream, const char* name, field_reference_t* out) {
  char line[header_capacity], label[32];
  if (!fgets(line, sizeof line, stream)) return 1;
  while (fscanf(stream, "%31s", label) == 1) {
    camb_quintessence_options_t* q = &out->inputs;
    camb_quintessence_summary_t* peak = &out->peak;
    *q = (camb_quintessence_options_t)CAMB_QUINTESSENCE_DEFAULTS;
    if (real_read(stream, &q->n) || real_read(stream, &q->f) || real_read(stream, &q->m) ||
        real_read(stream, &q->angle) || real_read(stream, &peak->redshift) || real_read(stream, &peak->fraction) ||
        fscanf(stream, "%zu %zu", &peak->log_points, &peak->linear_points) != 2)
      return 1;
    for (size_t j = 0; j < field_knots; ++j)
      if (real_read(stream, out->a + j) || real_read(stream, out->phi + j) || real_read(stream, out->velocity + j))
        return 1;
    if (!strcmp(label, name)) return 0;
  }
  return 1;
}

static int check_field(const field_reference_t* ref, const camb_dark_energy_t* de) {
  const real_t peak_tolerance = REAL_C(1.e-8);
  const real_t field_tolerance = REAL_C(1.e-9);
  const real_t velocity_tolerance = REAL_C(1.e-11);
  if (!de->field || de->peak.log_points != ref->peak.log_points || de->peak.linear_points != ref->peak.linear_points ||
      !(real_fabs(de->peak.redshift / ref->peak.redshift - 1.) <= peak_tolerance) ||
      !(real_fabs(de->peak.fraction / ref->peak.fraction - 1.) <= peak_tolerance)) {
    fprintf(stderr, "Peak z=%s f=%s knots=(%zu,%zu)\n", REAL_TEXT(de->peak.redshift), REAL_TEXT(de->peak.fraction),
            de->peak.log_points, de->peak.linear_points);
    return 1;
  }
  for (size_t j = 0; j < field_knots; ++j) {
    camb_quintessence_sample_t s = camb_quintessence_at(de->field, ref->a[j]);
    if (!(real_fabs(s.phi - ref->phi[j]) <= field_tolerance &&
          real_fabs(s.phi_dot - ref->velocity[j]) <= velocity_tolerance)) {
      fprintf(stderr, "At a=%s field=%s velocity=%s, expected %s %s\n", REAL_TEXT(ref->a[j]), REAL_TEXT(s.phi),
              REAL_TEXT(s.phi_dot), REAL_TEXT(ref->phi[j]), REAL_TEXT(ref->velocity[j]));
      return 1;
    }
  }
  return 0;
}

/* Check individual samples and the norm across all modes and times.
 * The polarization source becomes very small between the two scattering
 * peaks, so its pointwise relative error has a separate bound. */
typedef struct {
  const char* name;
  real_t max_error, rms_error;
} error_limit_t;

static const error_limit_t limits[columns] = {
    [scale_factor] = {"a", REAL_C(2.e-9), REAL_C(2.e-10)}, [hubble] = {"H", REAL_C(2.e-9), REAL_C(2.e-10)},
    [cdm] = {"cdm", REAL_C(2.e-6), REAL_C(1.e-6)},         [baryon] = {"baryon", REAL_C(2.e-6), REAL_C(1.e-6)},
    [total] = {"total", REAL_C(2.e-6), REAL_C(1.e-6)},     [total_de] = {"total_de", REAL_C(2.e-6), REAL_C(1.e-6)},
    [weyl] = {"k2_weyl", REAL_C(2.e-6), REAL_C(1.e-6)},    [growth] = {"growth", REAL_C(2.e-7), REAL_C(1.e-7)},
    [t_source] = {"T", REAL_C(5.e-6), REAL_C(1.e-6)},      [e_source] = {"E", REAL_C(2.e-4), REAL_C(1.e-6)},
    [phi_source] = {"phi", REAL_C(2.e-6), REAL_C(1.e-6)},
};

/* In the more rapidly oscillating field models the temperature
 * source can be small at late times. Bound the pointwise relative error
 * and the norm over all 15 samples. */
static const error_limit_t field_limits[columns] = {
    [scale_factor] = {"a", REAL_C(2.e-9), REAL_C(2.e-10)}, [hubble] = {"H", REAL_C(5.e-9), REAL_C(5.e-9)},
    [cdm] = {"cdm", REAL_C(8.e-6), REAL_C(4.e-6)},         [baryon] = {"baryon", REAL_C(8.e-6), REAL_C(4.e-6)},
    [total] = {"total", REAL_C(8.e-6), REAL_C(4.e-6)},     [total_de] = {"total_de", REAL_C(8.e-6), REAL_C(4.e-6)},
    [weyl] = {"k2_weyl", REAL_C(8.e-6), REAL_C(4.e-6)},    [growth] = {"growth", REAL_C(3.e-6), REAL_C(1.e-6)},
    [t_source] = {"T", REAL_C(6.e-3), REAL_C(4.e-6)},      [e_source] = {"E", REAL_C(4.e-4), REAL_C(1.e-5)},
    [phi_source] = {"phi", REAL_C(8.e-6), REAL_C(6.e-6)},
};

static int compare(const scenario_t* test, const mode_data_t* data, const cmb_cosmology_t* c,
                   const cmb_history_t* history) {
  const error_limit_t* bounds = test->expected_kind == CAMB_DE_QUINTESSENCE ? field_limits : limits;
  real_t squared[columns] = {0}, norm[columns] = {0};
  int failed = 0;
  if (history->dark_energy.kind != test->expected_kind) return 1;
  for (size_t j = 0; j < modes; ++j) {
    camb_time_sample_t samples[epochs];
    const mode_data_t* mode = data + j;
    if (camb_scalar_time_evolution_at(c, history, mode->k, NULL, 1. / accuracy, mode->eta, epochs, samples)) return 1;
    for (size_t s = 0; s < epochs; ++s) {
      const camb_time_sample_t* r = samples + s;
      const camb_matter_transfer_t* t = &r->transfer;
      real_t actual[columns] = {r->a,
                                r->conformal_hubble,
                                t->cdm,
                                t->baryon,
                                t->total,
                                t->total_de,
                                t->k2_weyl,
                                r->growth,
                                r->temperature_source,
                                r->polarization_source,
                                r->lensing_source};
      for (size_t i = 0; i < columns; ++i) {
        real_t ref = mode->expected[s][i], diff = actual[i] - ref;
        squared[i] += diff * diff;
        norm[i] += ref * ref;
        if (!(real_fabs(diff) <= real_fabs(ref) * bounds[i].max_error)) {
          fprintf(stderr, "%s %s k=%s eta=%s: %s vs CAMB %s\n", test->name, bounds[i].name, REAL_TEXT(mode->k),
                  REAL_TEXT(mode->eta[s]), REAL_TEXT(actual[i]), REAL_TEXT(ref));
          failed = 1;
        }
      }
    }
  }
  for (size_t i = 0; i < columns; ++i) {
    real_t error = real_sqrt(squared[i] / norm[i]);
    if (!(error <= bounds[i].rms_error)) {
      fprintf(stderr, "%s %s relative RMS %s\n", test->name, bounds[i].name, REAL_TEXT(error));
      failed = 1;
    }
  }
  return failed;
}

static int run(scenario_t test, const mode_data_t* dataset, const char* table_path, const field_reference_t* field) {
  cmb_cosmology_t c = camb_reference_cosmology(REAL_C(.054), REAL_C(.06));
  cmb_history_t history = {0};
  camb_dark_energy_table_t* table = NULL;
  int rc = 1;
  if (table_path) {
    FILE* stream = fopen(table_path, "r");
    if (!stream) return 1;
    table = camb_dark_energy_table_read(stream);
    fclose(stream);
    if (!table) return 1;
    test.options.table = table;
  }
  c.dark_energy = &test.options;
  c.accuracy = accuracy;
  if (camb_cmb_history_build_cpl(&c, test.w0, test.wa, CMB_HISTORY_STANDARD_NODE_COUNT, CMB_HISTORY_MINIMUM_INITIAL_A,
                                 CMB_HISTORY_EARLY_PREFIX_COUNT, &history))
    goto done;
  if (field && check_field(field, &history.dark_energy)) goto done;
  history.radiation = CAMB_RADIATION_CMB;
  real_t today = history.background[history.count - 1].eta;
  if (!cmb_history_set_mode_range(&history, background_max_phase / today, c.accuracy))
    rc = compare(&test, dataset, &c, &history);
done:
  cmb_history_release(&history);
  camb_dark_energy_table_free(table);
  return rc;
}

int main(int argc, char** argv) {
  if (argc != 3 && argc != 4) return EXIT_FAILURE;
  mode_data_t data[modes];
  FILE* input = fopen(argv[1], "r");
  if (!input) return EXIT_FAILURE;
  int rc = read_cases(input, argv[2], data);
  fclose(input);
  if (rc) return EXIT_FAILURE;
  for (size_t i = 0; i < sizeof cases / sizeof *cases; ++i)
    if (!strcmp(cases[i].name, argv[2])) return run(cases[i], data, argc == 4 ? argv[3] : NULL, NULL);

  if (argc != 4) return EXIT_FAILURE;
  field_reference_t field;
  input = fopen(argv[3], "r");
  if (!input) return EXIT_FAILURE;
  rc = read_field(input, argv[2], &field);
  fclose(input);
  if (rc) return EXIT_FAILURE;
  scenario_t test = {.name = argv[2],
                     .w0 = -1.,
                     .expected_kind = CAMB_DE_QUINTESSENCE,
                     .options = {.kind = CAMB_DE_QUINTESSENCE, .quintessence = field.inputs}};
  return run(test, data, NULL, &field);
}
