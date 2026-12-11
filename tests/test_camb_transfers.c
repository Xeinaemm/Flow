#include <camb/camb_matter.h>
#include <helpers/real_io.h>
#include <stdio.h>
#include <stdlib.h>

/* Column order in tests/reference/camb166_matter.dat. Test all transfers,
 * including the relative velocity which is small compared with either
 * Newtonian velocity and is tabulated separately by CAMB. */
enum {
  species,
  mass_ev,
  redshift,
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
  power_h,
  columns
};

typedef struct {
  real_t field[columns];
} reference_row_t;

static const char* const names[columns] = {"species", "sum_mnu_ev", "z",       "k/h",           "cdm",   "baryon",
                                           "photon",  "nu",         "mass_nu", "total",         "no_nu", "total_de",
                                           "weyl",    "v_cdm",      "v_b",     "v_b_minus_v_c", "P(k)"};

/* Include modes on both sides of the radiation and massive-fluid switches,
 * the largest acoustic residual in the old solver, and a short wavelength. */
static const size_t selected[] = {1, 100, 126, 150, 180, 195, 220, 250};
enum {
  selected_count = sizeof selected / sizeof selected[0],
  modes_per_block = 271,
  line_capacity = 512,
  test_workers = 2,
};

static int compare_row(const reference_row_t* ref, real_t k, real_t h, const camb_matter_transfer_t* transfer,
                       const camb_matter_power_t* power) {
  const real_t transfer_tolerance = REAL_C(4.e-5);
  const real_t relative_velocity_tolerance = REAL_C(8.e-4);
  const real_t power_tolerance = REAL_C(6.e-5);
  real_t values[columns] = {[kh] = k / h,
                            [cdm] = transfer->cdm,
                            [baryon] = transfer->baryon,
                            [photon] = transfer->photon,
                            [massless] = transfer->massless,
                            [massive] = transfer->massive,
                            [total] = transfer->total,
                            [no_nu] = transfer->non_neutrino,
                            [total_de] = transfer->total_de,
                            [weyl] = transfer->k2_weyl,
                            [v_cdm] = transfer->newtonian_cdm_velocity,
                            [v_b] = transfer->newtonian_baryon_velocity,
                            [v_bc] = transfer->baryon_cdm_velocity,
                            [power_h] = power->gr_total * h * h * h};
  for (int j = kh; j < columns; ++j) {
    real_t tolerance = j == v_bc ? relative_velocity_tolerance : j == power_h ? power_tolerance : transfer_tolerance;
    real_t actual = values[j], expected = ref->field[j];
    if (j > kh && j < power_h) actual /= k * k;
    if (!(real_fabs(actual - expected) <= tolerance * real_fabs(expected))) {
      fprintf(stderr, "mnu=%s k=%s %s %s, CAMB %s\n", REAL_TEXT(ref->field[mass_ev]), REAL_TEXT(k), names[j],
              REAL_TEXT(actual), REAL_TEXT(expected));
      return 1;
    }
  }
  return power->gr_total != power->total || power->non_neutrino != power->gr_non_neutrino;
}

static int check_model(const reference_row_t* ref) {
  /* Fixed inputs from camb166_matter.ini, independent of production defaults.
   */
  const cmb_cosmology_t c = {.hubble = REAL_C(67.4),
                             .omega_b = REAL_C(.0224),
                             .omega_c = REAL_C(.12),
                             .tau = 0.,
                             .sum_mnu = ref->field[mass_ev],
                             .neff = REAL_C(3.046),
                             .helium_y = REAL_C(.245),
                             .temperature = REAL_C(2.7255),
                             .accuracy = 2.,
                             .massive_neutrinos = (unsigned)ref->field[species]};
  const real_t h = c.hubble / data.units.hubble_100_km_s_mpc;
  const real_t amplitude = REAL_C(2.1e-9), scalar_index = REAL_C(.965), pivot_mpc_inv = REAL_C(.05);
  real_t k[selected_count];
  transfer_power_t initial[selected_count];
  camb_matter_transfer_t transfers[selected_count];
  camb_matter_power_t powers[selected_count];
  for (size_t i = 0; i < selected_count; ++i) {
    k[i] = ref[i].field[kh] * h;
    real_t p = amplitude * real_pow(k[i] / pivot_mpc_inv, scalar_index - 1.);
    initial[i] = (transfer_power_t){.scalar = p, .gr_scalar = p};
  }
  cmb_history_t history = {0};
  if (cmb_history_build_early(&c, data.cmb_history.standard_node_count, data.cmb_history.minimum_initial_a,
                              data.cmb_history.early_prefix_count, &history))
    return 1;
  history.high_precision_transfer = 1;
  history.accurate_massive_transfer = 1;
  history.transfer_only = 1;
  history.radiation = CAMB_RADIATION_TRANSFER;
  const size_t today = history.count - 1;
  int failed = camb_matter_grid(&c, &history, NULL, &today, 1, k, initial, selected_count, REAL_C(1.) / c.accuracy,
                                test_workers, powers, transfers);
  for (size_t i = 0; !failed && i < selected_count; ++i)
    failed = compare_row(ref + i, k[i], h, transfers + i, powers + i);
  /* A transfer-only request needs no primordial spectrum. */
  camb_matter_transfer_t first;
  if (!failed)
    failed = camb_matter_grid(&c, &history, NULL, &today, 1, k, NULL, 1, REAL_C(1.) / c.accuracy, 1, NULL, &first) ||
             compare_row(ref, k[0], h, &first, powers);
  cmb_history_release(&history);
  return failed;
}

static int check_table(FILE* file) {
  enum { expected_models = 3 };
  reference_row_t sample[selected_count];
  char line[line_capacity];
  if (!fgets(line, sizeof line, file)) return 1;
  size_t mode = 0, count = 0, tested = 0;
  while (fgets(line, sizeof line, file)) {
    ++mode;
    if (count < selected_count && mode == selected[count]) {
      char* p = line;
      for (int i = 0; i < columns; ++i) {
        char* end;
        sample[count].field[i] = real_parse(p, &end);
        if (p == end || !real_isfinite(sample[count].field[i])) return 1;
        p = end;
      }
      ++count;
    }
    if (mode == modes_per_block) {
      if (count != selected_count) return 1;
      if (sample[0].field[redshift] == 0.) {
        if (check_model(sample)) return 1;
        ++tested;
      }
      mode = count = 0;
    }
  }
  return mode || ferror(file) || tested != expected_models;
}

int main(int argc, char** argv) {
  FILE* file = argc == 2 ? fopen(argv[1], "r") : NULL;
  if (!file) return 1;
  int failed = check_table(file);
  fclose(file);
  return failed;
}
