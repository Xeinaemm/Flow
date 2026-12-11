#include <camb/camb_recfast.h>
#include <cmb/cmb_history.h>
#include <helpers/real_io.h>
#include <helpers/test_camb_reference.h>
#include <helpers/test_cases.h>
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
enum { history_samples = 4001 };

static int mismatch(size_t node, const char* name, real_t actual, real_t reference, real_t tolerance) {
  real_t error = real_fabs(actual / reference - 1.);
  if (real_isfinite(error) && error <= tolerance) return 0;
  fprintf(stderr, "node %zu %s expected %s, got %s (relative error %s)\n", node, name, REAL_TEXT(reference),
          REAL_TEXT(actual), REAL_TEXT(error));
  return 1;
}

/** Compare a profile at fixed conformal times from the retained evolution axis.
 * @param file CAMB thermal history table at the next profile.
 * @param name Expected profile label.
 * @param options Recombination model being checked.
 * @return Zero for a complete match.
 */
static int compare_gas(FILE* file, const char* name, const camb_recfast_options_t* options) {
  enum { rows = 18, label_size = 24 };
  const real_t thermal_tolerance = REAL_C(2.e-6);
  const real_t phase_limit = 18000.; /* k_eta_max_scalar in camb.ini */
  cmb_cosmology_t model = reference_model;
  model.recfast = options;
  cmb_history_t history = {0};
  if (cmb_history_build_early(&model, history_samples, CMB_HISTORY_MINIMUM_INITIAL_A, CMB_HISTORY_EARLY_PREFIX_COUNT,
                              &history))
    return 1;
  real_t maximum_k = phase_limit / history.background[history.count - 1].eta;
  int failure = cmb_history_set_mode_range(&history, maximum_k, model.accuracy);
  size_t previous = 0;
  for (size_t j = 0; j < rows && !failure; ++j) {
    char label[label_size];
    size_t index;
    real_t eta, xe, opacity, visibility, sound_speed2, temperature;
    cmb_ionization_t point;
    failure = fscanf(file, "%23s %zu", label, &index) != 2 || strcmp(label, name) || (j && index <= previous) ||
              index >= history_samples || real_read(file, &eta) || real_read(file, &xe) || real_read(file, &opacity) ||
              real_read(file, &visibility) || real_read(file, &sound_speed2) || real_read(file, &temperature) ||
              cmb_ionization_at(&history, eta, &point) || mismatch(index, "xe", point.xe, xe, thermal_tolerance) ||
              mismatch(index, "opacity", point.opacity, opacity, thermal_tolerance) ||
              mismatch(index, "visibility", point.opacity * point.transmission, visibility, thermal_tolerance) ||
              mismatch(index, "sound speed squared", point.baryon_sound_speed2, sound_speed2, thermal_tolerance) ||
              mismatch(index, "gas temperature", point.baryon_temperature, temperature, thermal_tolerance);
    if (!failure) previous = index;
  }
  if (failure) fprintf(stderr, "RECFAST profile %s failed\n", name);
  cmb_history_release(&history);
  return failure;
}

static int thermal_history(void) {
  enum { header_length = 128 };
  char header[header_length], extra;
  FILE* file = fopen(CAMB_RECFAST_INPUT, "r");
  if (!file) return 1;
  camb_recfast_options_t uncorrected = camb_reference_recfast, refined = camb_reference_recfast;
  uncorrected.helium_rate_correction = 0;
  refined.redshift_samples *= 2;
  int failed = !fgets(header, sizeof header, file) || !strstr(header, "xe opacity visibility cs2 T_b_K") ||
               compare_gas(file, "standard", &camb_reference_recfast) ||
               compare_gas(file, "uncorrected", &uncorrected) || compare_gas(file, "refined", &refined) ||
               fscanf(file, " %c", &extra) != EOF || ferror(file);
  fclose(file);
  return failed;
}

static int helium_channels(void) {
  /* CAMB master fixes Heswitch at six. Exercise Flow's additional channel
   * combinations by comparing their effect during helium recombination. */
  /* The singlet and triplet continuum channels open at different
   * neutral hydrogen fractions. Sample both sides of the transitions. */
  const real_t redshifts[] = {2300., 2000., 1800., 1600.};
  enum { samples = sizeof redshifts / sizeof *redshifts };
  real_t electrons[CAMB_HE_BOTH_CONTINUUM + 1][samples];
  for (size_t channel = CAMB_HE_PEEBLES; channel <= CAMB_HE_BOTH_CONTINUUM; ++channel) {
    camb_recfast_options_t options = camb_recfast_defaults();
    options.helium_switch = (camb_recfast_helium_t)channel;
    cmb_cosmology_t cosmology = reference_model;
    cosmology.recfast = &options;
    cmb_history_t history = {0};
    if (cmb_history_build(&cosmology, history_samples, &history)) {
      fprintf(stderr, "RECFAST helium channel %zu failed to integrate\n", channel);
      return 1;
    }
    const real_t maximum = 1. + helium_to_hydrogen_number_ratio(cosmology.helium_y);
    int failed = 0;
    for (size_t j = 0; j < samples; ++j) {
      real_t temperature;
      if (camb_recfast_gas_at(history.recfast_opacity, equation_scale_factor(redshifts[j]), &electrons[channel][j],
                              &temperature) ||
          !(electrons[channel][j] > 0. && electrons[channel][j] < maximum)) {
        fprintf(stderr, "Invalid ionization in helium channel %zu at z=%s\n", channel, REAL_TEXT(redshifts[j]));
        failed = 1;
        break;
      }
    }
    cmb_history_release(&history);
    if (failed || !(electrons[channel][0] > 1.)) return 1;
    for (size_t previous = 0; previous < channel; ++previous) {
      size_t j = 0;
      while (j < samples && electrons[previous][j] == electrons[channel][j]) ++j;
      if (j == samples) {
        fprintf(stderr, "Indistinguishable helium channels %zu and %zu\n", previous, channel);
        return 1;
      }
    }
  }
  return 0;
}

static int epochs(void) {
  /* CAMB derived parameters for the massless-neutrino reference.
   * In particular, changing the output grid and adding reionization must
   * leave the pre-reionization epochs unchanged. */
  const size_t sparse_nodes = 401;
  enum { header_length = 128 };
  char header[header_length], extra;
  real_t reference_z_star, reference_z_drag, reference_r_star, reference_r_drag;
  real_t reference_theta_star, reference_k_d, reference_eta;
  FILE* file = fopen(CAMB_RECFAST_EPOCHS_INPUT, "r");
  if (!file) return 1;
  int invalid = !fgets(header, sizeof header, file) || !strstr(header, "z_star z_drag") ||
                real_read(file, &reference_z_star) || real_read(file, &reference_z_drag) ||
                real_read(file, &reference_r_star) || real_read(file, &reference_r_drag) ||
                real_read(file, &reference_theta_star) || real_read(file, &reference_k_d) ||
                real_read(file, &reference_eta) || fscanf(file, " %c", &extra) != EOF || ferror(file);
  fclose(file);
  if (invalid) return 1;
  const real_t epoch_tolerance = REAL_C(5.e-7), angle_tolerance = REAL_C(5.e-8);
  cmb_cosmology_t model = reference_model;
  cmb_history_t sparse = {0}, dense = {0};
  int rc = 1;
  model.sum_mnu = 0.;
  model.tau = 0.;
  if (cmb_history_build(&model, sparse_nodes, &sparse)) goto done;
  model.tau = reference_model.tau;
  if (cmb_history_build(&model, history_samples, &dense)) goto done;
  if (dense.recombination_z_star != sparse.recombination_z_star ||
      dense.recombination_z_drag != sparse.recombination_z_drag ||
      dense.recombination_theta_star != sparse.recombination_theta_star ||
      dense.recombination_k_d_mpc_inv != sparse.recombination_k_d_mpc_inv)
    goto done;
  rc = mismatch(history_samples, "eta0", dense.background[dense.count - 1].eta, reference_eta, angle_tolerance) ||
       mismatch(history_samples, "z_star", dense.recombination_z_star, reference_z_star, epoch_tolerance) ||
       mismatch(history_samples, "z_drag", dense.recombination_z_drag, reference_z_drag, epoch_tolerance) ||
       mismatch(history_samples, "r_star", dense.recombination_r_star_mpc, reference_r_star, epoch_tolerance) ||
       mismatch(history_samples, "r_drag", dense.recombination_r_drag_mpc, reference_r_drag, epoch_tolerance) ||
       mismatch(history_samples, "theta_star", dense.recombination_theta_star, reference_theta_star, angle_tolerance) ||
       mismatch(history_samples, "k_d", dense.recombination_k_d_mpc_inv, reference_k_d, epoch_tolerance);
done:
  cmb_history_release(&sparse);
  cmb_history_release(&dense);
  return rc;
}

static int pure_hydrogen(void) {
  cmb_cosmology_t cosmology = reference_model;
  cosmology.helium_y = 0.;
  cosmology.tau = 0.;
  cmb_history_t history = {0};
  if (cmb_history_build(&cosmology, history_samples, &history)) return 1;
  int failed = history.thermo[0].xe != 1.;
  for (size_t i = 0; i < history.count; ++i) failed |= !(history.thermo[i].xe > 0. && history.thermo[i].xe <= 1.);
  cmb_history_release(&history);
  return failed;
}

static int invalid_inputs(void) {
  camb_recfast_options_t options = camb_recfast_defaults();
  if (camb_recfast_options_valid(NULL) || !camb_recfast_options_valid(&options)) return 1;
  options.width[0] = 0.;
  if (camb_recfast_options_valid(&options)) return 1;
  options = camb_recfast_defaults();
  options.hydrogen_fudge = 0.;
  if (camb_recfast_options_valid(&options)) return 1;
  options = camb_recfast_defaults();
  options.helium_switch = (camb_recfast_helium_t)(CAMB_HE_BOTH_CONTINUUM + 1);
  if (camb_recfast_options_valid(&options)) return 1;
  options = camb_recfast_defaults();
  options.redshift_samples = 1;
  if (camb_recfast_options_valid(&options)) return 1;
  options = camb_recfast_defaults();
  options.helium_rate_correction = -1;
  if (camb_recfast_options_valid(&options)) return 1;
  options = camb_recfast_defaults();
  options.amplitude[1] = NAN;
  return camb_recfast_options_valid(&options);
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {TEST_CASE(thermal_history), TEST_CASE(helium_channels), TEST_CASE(pure_hydrogen),
                               TEST_CASE(epochs), TEST_CASE(invalid_inputs)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
