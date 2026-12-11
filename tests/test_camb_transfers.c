#include <camb/camb_matter.h>
#include <helpers/real_io.h>
#include <helpers/test_camb_reference.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Common columns of camb_matter.dat and camb_hierarchy.dat. Test all transfers,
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
  psi_n,
  phi_n,
  power_h,
  columns
};

typedef struct {
  camb_neutrino_hierarchy_t hierarchy;
  real_t sterile_mass_ev, neff;
  real_t field[columns];
} reference_row_t;

static const char* const names[columns] = {"species", "sum_mnu_ev",    "z",     "k/h",   "cdm",      "baryon", "photon",
                                           "nu",      "mass_nu",       "total", "no_nu", "total_de", "weyl",   "v_cdm",
                                           "v_b",     "v_b_minus_v_c", "psi_n", "phi_n", "P(k)"};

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
                            [psi_n] = transfer->k2_psi_n,
                            [phi_n] = transfer->k2_phi_n,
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
  /* Fixed inputs from camb_matter.ini, independent of production defaults.
   */
  cmb_cosmology_t c = camb_reference_cosmology(REAL_C(.054), ref->field[mass_ev]);
  c.neutrino_hierarchy = ref->hierarchy;
  if (ref->hierarchy == CAMB_NU_DEGENERATE) {
    c.massive_neutrinos = (unsigned)ref->field[species];
  } else {
    c.sterile_mass_ev = ref->sterile_mass_ev;
    c.neff = ref->neff;
  }
  c.accuracy = 2.;
  const real_t h = c.hubble / HUBBLE_100_KM_S_MPC;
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
  if (cmb_history_build_early(&c, CMB_HISTORY_STANDARD_NODE_COUNT, CMB_HISTORY_MINIMUM_INITIAL_A,
                              CMB_HISTORY_EARLY_PREFIX_COUNT, &history))
    return 1;
  const real_t k_limit_h_mpc = 4.;
  const unsigned samples_per_log = 20;
  if (cmb_history_set_mode_range(&history, equation_transfer_thermal_limit(k_limit_h_mpc * h, samples_per_log),
                                 c.accuracy)) {
    cmb_history_release(&history);
    return 1;
  }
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

/** Read a numeric column and advance the cursor past it.
 * @param cursor Position in the current table row.
 * @param value Parsed binary128 value.
 * @return Nonzero for a missing or non-finite value.
 */
static int read_value(char** cursor, real_t* value) {
  char* start = *cursor;
  *value = real_parse(start, cursor);
  return *cursor == start || !real_isfinite(*value);
}

/** Parse an optional hierarchy prefix and the shared transfer columns.
 * @param line Text row from a CAMB matter control.
 * @param ordered Whether a mass ordering, sterile mass and effective count precede the transfers.
 * @param row Destination for this mode and redshift.
 * @return Zero for a recognized complete row.
 */
static int read_row(char* line, int ordered, reference_row_t* row) {
  *row = (reference_row_t){.hierarchy = CAMB_NU_DEGENERATE};
  if (ordered) {
    if (!strncmp(line, "normal ", strlen("normal ")))
      row->hierarchy = CAMB_NU_NORMAL;
    else if (!strncmp(line, "inverted ", strlen("inverted ")))
      row->hierarchy = CAMB_NU_INVERTED;
    else
      return 1;
    line = strchr(line, ' ');
    if (read_value(&line, &row->sterile_mass_ev) || read_value(&line, &row->neff)) return 1;
  }
  for (size_t i = 0; i < columns; ++i)
    if (read_value(&line, &row->field[i])) return 1;
  return line[strspn(line, " \t\r\n")] != '\0';
}

static int check_table(FILE* file) {
  enum { expected_models = 3 };
  reference_row_t sample[selected_count];
  char line[line_capacity];
  if (!fgets(line, sizeof line, file)) return 1;
  int ordered = !strncmp(line, "hierarchy ", strlen("hierarchy "));
  size_t mode = 0, count = 0, tested = 0;
  while (fgets(line, sizeof line, file)) {
    ++mode;
    if (count < selected_count && mode == selected[count]) {
      if (read_row(line, ordered, &sample[count])) return 1;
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
