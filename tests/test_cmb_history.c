#include <cmb/cmb_history.h>
#include <helpers/real_io.h>
#include <helpers/test_camb_reference.h>
#include <helpers/test_cases.h>
#include <stdio.h>
#include <string.h>

static const camb_exp_reionization_t default_exponential = CAMB_EXP_REIONIZATION_DEFAULTS;

/** Validate CAMB's actual optical depth at the fitted midpoint.
 * @param profile Row name in the shared history controls.
 * @param history Integrated Flow history for the same cosmology.
 * @return Zero for a unique matching profile within both absolute tolerances.
 */
static int check_reionization(const char* profile, const cmb_history_t* history) {
  const real_t redshift_tolerance = REAL_C(1.e-6), tau_tolerance = REAL_C(1.e-8);
  char name[32], header[128];
  FILE* file = fopen(CAMB_REIONIZATION_INPUT, "r");
  if (!file) return 1;
  int invalid = !fgets(header, sizeof header, file) || !strstr(header, "midpoint_z integrated_tau");
  int found = 0;
  while (!invalid && fscanf(file, "%31s", name) == 1) {
    real_t midpoint, depth;
    invalid = real_read(file, &midpoint) || real_read(file, &depth);
    if (invalid || strcmp(name, profile)) continue;
    if (found || !(real_fabs(history->reionization_redshift - midpoint) <= redshift_tolerance) ||
        !(real_fabs(history->reionization_tau - depth) <= tau_tolerance)) {
      fprintf(stderr, "%s z=%s (CAMB %s), tau=%s (CAMB %s)\n", profile, REAL_TEXT(history->reionization_redshift),
              REAL_TEXT(midpoint), REAL_TEXT(history->reionization_tau), REAL_TEXT(depth));
      invalid = 1;
    }
    found = 1;
  }
  invalid = invalid || !found || ferror(file);
  fclose(file);
  return invalid;
}

static int cpl_history(void) {
  const cmb_cosmology_t cosmology = camb_reference_cosmology(REAL_C(.054), REAL_C(.06));
  cmb_history_t lambda = {0}, cpl = {0};
  int rc = 1;

  if (cmb_history_build_early(&cosmology, 1201, REAL_C(1e-8), 200, &lambda) ||
      camb_cmb_history_build_cpl(&cosmology, -REAL_C(.85), REAL_C(.3), 1201, REAL_C(1e-8), 200, &cpl))
    goto out_free;
  if (!cpl.dynamical_dark_energy || check_reionization("cpl", &cpl) ||
      !(cpl.reionization_redshift > lambda.reionization_redshift) ||
      !(cpl.background[cpl.count - 1].eta < lambda.background[lambda.count - 1].eta) ||
      cpl.thermo[cpl.count - 1].tau != 0. || cpl.thermo[0].transmission != CMB_HISTORY_OPAQUE_TRANSMISSION)
    goto out_free;
  rc = 0;
out_free:
  cmb_history_release(&cpl);
  cmb_history_release(&lambda);
  return rc;
}

static int exponential_history(void) {
  cmb_cosmology_t model = camb_reference_cosmology(REAL_C(.054), REAL_C(.06));
  const camb_exp_reionization_t* profile = &default_exponential;
  cmb_history_t history = {0}, dense = {0};
  int rc = 1;

  if (camb_cmb_history_build_exponential(&model, -1., 0., 2001, 0., 0, profile, &history) ||
      camb_cmb_history_build_exponential(&model, -1., 0., 4001, 0., 0, profile, &dense))
    goto out;
  if (check_reionization("exponential", &history) ||
      real_fabs(history.reionization_redshift - dense.reionization_redshift) > REAL_C(.005) ||
      !(history.reionization_redshift > profile->completion_redshift) ||
      history.thermo[history.count - 1].xe < REAL_C(1.15))
    goto out;
  printf("C exponential reionization: z=%s tau=%s\n", REAL_TEXT(history.reionization_redshift),
         REAL_TEXT(history.reionization_tau));
  cmb_history_release(&dense);
  model.tau = REAL_C(.001);
  if (!camb_cmb_history_build_exponential(&model, -1., 0., 2001, 0., 0, profile, &dense)) goto out;
  rc = 0;
out:
  cmb_history_release(&dense);
  cmb_history_release(&history);
  return rc;
}

static int reionization_history(void) {
  cmb_cosmology_t model = camb_reference_cosmology(0., REAL_C(.06));
  cmb_history_t base = {0}, reionized = {0}, dense = {0}, early = {0};
  const real_t atomic_mass_ratio = REAL_C(3.971425883512839);
  size_t count = 2001, prefix = 600;
  int rc = 1;

  if (cmb_history_build(&model, count, &base)) goto out_free;
  /* The excess over the residual electron history is smaller than the
   * fitted depth by the residual optical depth across the same window. */
  const real_t target_tau = REAL_C(.054), residual_tau = REAL_C(9.e-6);
  const real_t excess_tolerance = REAL_C(5e-7);
  model.tau = target_tau;
  if (cmb_history_build(&model, count, &reionized) || cmb_history_build(&model, 4001, &dense) ||
      cmb_history_build_early(&model, count, REAL_C(1e-8), prefix, &early))
    goto out_free;
  if (early.count != count + prefix || early.background[0].a != REAL_C(1e-8) ||
      early.background[0].eta * 1. > REAL_C(.1) || early.thermo[0].transmission != CMB_HISTORY_OPAQUE_TRANSMISSION ||
      real_fabs(early.thermo[0].xe - (1. + 2. * model.helium_y / (atomic_mass_ratio * (1. - model.helium_y)))) >
          REAL_C(1e-15) ||
      early.reionization_redshift != reionized.reionization_redshift ||
      early.reionization_tau != reionized.reionization_tau)
    goto out_free;
  if (check_reionization("tanh", &reionized) ||
      real_fabs(reionized.reionization_tau - reionized.reionization_excess_tau - residual_tau) > excess_tolerance ||
      real_fabs(reionized.reionization_redshift - dense.reionization_redshift) > REAL_C(.001) ||
      real_fabs(reionized.thermo[count / 2].tau - base.thermo[count / 2].tau - reionized.reionization_excess_tau) >
          REAL_C(1e-8) ||
      reionized.thermo[count - 1].tau != 0. || reionized.thermo[count - 1].xe < REAL_C(1.15))
    goto out_free;
  for (size_t i = 0; i < count; ++i) {
    const thermo_point_t* point = reionized.thermo + i;
    const thermo_point_t* extended = early.thermo + prefix + i;

    if (extended->a != point->a || extended->xe != point->xe || real_fabs(extended->tau - point->tau) > REAL_C(1e-10) ||
        real_fabs(early.background[prefix + i].eta - reionized.background[i].eta) > REAL_C(1e-8) ||
        point->a != reionized.background[i].a ||
        point->visibility_mpc_inv != point->opacity_mpc_inv * point->transmission ||
        (i &&
         (point->tau > reionized.thermo[i - 1].tau || reionized.background[i].eta <= reionized.background[i - 1].eta)))
      goto out_free;
    if (i <= count / 2 &&
        (point->xe != base.thermo[i].xe ||
         real_fabs(point->tau - base.thermo[i].tau - reionized.reionization_excess_tau) > REAL_C(2e-8)))
      goto out_free;
  }
  printf(
      "Shared C history: reionization midpoint z=%s, profile "
      "tau=%s\n",
      REAL_TEXT(reionized.reionization_redshift), REAL_TEXT(reionized.reionization_tau));
  rc = 0;
out_free:
  if (rc) fprintf(stderr, "Shared C history verification failed\n");
  cmb_history_release(&dense);
  cmb_history_release(&early);
  cmb_history_release(&reionized);
  cmb_history_release(&base);
  return rc;
}

static int neutrino_heating(void) {
  /* Match tests/reference/camb.ini. The thermally broadened distribution
   * must have the specified density today and N_eff in the radiation era. */
  cmb_cosmology_t model = camb_reference_cosmology(REAL_C(.054), REAL_C(.06));
  cmb_history_t h = {0};
  if (cmb_history_build_early(&model, 1201, REAL_C(1e-8), 200, &h)) return 1;
  const real_t f = .875 * real_pow(REAL_C(4.) / 11., REAL_C(4.) / 3.);
  const late_point_t *first = h.background, *last = first + h.count - 1;
  int failed = !(
      real_fabs(h.massive_per_photon / f - REAL_C(3.044) / 3.) < REAL_C(1e-12) &&
      real_fabs(h.summary.omega_nu_massless / (h.summary.omega_gamma * f) - REAL_C(2.0313333333333)) < REAL_C(1e-12) &&
      real_fabs(h.summary.omega_nu_massive_today - REAL_C(.00064486657)) < REAL_C(1e-11) &&
      real_fabs(first->rho_nu / first->rho_gamma - model.neff * f) < REAL_C(1e-10) &&
      real_fabs(last->rho_nu - h.summary.omega_nu_massless - h.summary.omega_nu_massive_today) < REAL_C(1e-14) &&
      h.neutrino_count == 1 && h.neutrinos[0].mass_ratio > 350. && h.neutrinos[0].mass_ratio < 360.);
  cmb_history_release(&h);
  model.sum_mnu = REAL_C(1e-5);
  if (cmb_history_build(&model, 1201, &h)) return 1;
  failed |= h.neutrino_count != 0 || h.massive_per_photon != 0. || h.summary.omega_nu_massive_today != 0. ||
            real_fabs(h.summary.omega_nu_massless / h.summary.omega_gamma - model.neff * f) > REAL_C(1e-13);
  cmb_history_release(&h);
  return failed;
}

static int curved_history(void) {
  const cmb_cosmology_t cosmology = {.hubble = REAL_C(67.4),
                                     .omega_b = REAL_C(.0224),
                                     .omega_c = REAL_C(.12),
                                     .tau = REAL_C(.054),
                                     .neff = REAL_C(3.046),
                                     .helium_y = REAL_C(.245),
                                     .temperature = REAL_C(2.7255)};
  cmb_history_t history = {0};
  if (camb_cmb_history_build_curved(&cosmology, REAL_C(.05), -REAL_C(.9), REAL_C(.15), 4001, NULL, &history)) return 1;
  /* CAMB reference conformal age for the same open CPL model. */
  int failure = real_fabs(history.background[history.count - 1].eta - REAL_C(13834.223262727119)) > REAL_C(1e-4) ||
                !(history.spatial_curvature < 0.) || check_reionization("open", &history) ||
                !history.dynamical_dark_energy;
  cmb_history_release(&history);
  return failure;
}
int main(int argc, char** argv) {
  const test_case_t cases[] = {
      TEST_CASE(reionization_history), TEST_CASE(cpl_history),      TEST_CASE(exponential_history),
      TEST_CASE(curved_history),       TEST_CASE(neutrino_heating),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
