#include "test_cases.h"
#include <cmb/cmb_history.h>
#include <math.h>
#include <stdio.h>

static int cpl_history(void)
{
  const cmb_cosmology_t cosmology = {67.4,  .0224, .120,   .054, .06,
				     3.046, .245,  2.7255, 1.};
  cmb_history_t lambda = {0}, cpl = {0};
  int rc = 1;

  if (cmb_history_build_early(&cosmology, 1201, 1e-8, 200, &lambda) ||
      camb_cmb_history_build_cpl(&cosmology, -.85, .3, 1201, 1e-8, 200, &cpl))
    goto out_free;
  if (!cpl.dynamical_dark_energy ||
      fabs(cpl.reionization_tau - cosmology.tau) > 1e-8 ||
      !(cpl.reionization_redshift > lambda.reionization_redshift) ||
      !(cpl.background[cpl.count - 1].eta <
	lambda.background[lambda.count - 1].eta) ||
      cpl.thermo[cpl.count - 1].tau != 0. || cpl.thermo[0].transmission != 0.)
    goto out_free;
  rc = 0;
out_free:
  cmb_history_release(&cpl);
  cmb_history_release(&lambda);
  return rc;
}

static int exponential_history(void)
{
  cmb_cosmology_t model = {67.4,  .0224, .120,	 .054, .06,
			   3.046, .245,	 2.7255, 1.};
  const camb_exp_reionization_t *profile = &camb_exp_reionization_defaults;
  cmb_history_t history = {0}, dense = {0};
  int rc = 1;

  if (camb_cmb_history_build_exponential(&model, -1., 0., 2001, 0., 0, profile,
					 &history) ||
      camb_cmb_history_build_exponential(&model, -1., 0., 4001, 0., 0, profile,
					 &dense))
    goto out;
  /* CAMB 1.6.6 TExpReionization at tau=0.054 with the same cosmology. */
  if (fabs(history.reionization_redshift - 7.11014975) > .003 ||
      fabs(history.reionization_tau - model.tau) > 1e-8 ||
      fabs(history.reionization_redshift - dense.reionization_redshift) >
	  .005 ||
      !(history.reionization_redshift > profile->completion_redshift) ||
      history.thermo[history.count - 1].xe < 1.15)
    goto out;
  printf("C exponential reionization: z=%.8g tau=%.10g\n",
	 history.reionization_redshift, history.reionization_tau);
  cmb_history_release(&dense);
  model.tau = .001;
  if (!camb_cmb_history_build_exponential(&model, -1., 0., 2001, 0., 0, profile,
					  &dense))
    goto out;
  rc = 0;
out:
  cmb_history_release(&dense);
  cmb_history_release(&history);
  return rc;
}

static int reionization_history(void)
{
  cmb_cosmology_t model = {67.4, .0224, .120, 0., .06, 3.046, .245, 2.7255, 1.};
  cmb_history_t base = {0}, reionized = {0}, dense = {0}, early = {0};
  size_t count = 2001, prefix = 600;
  int rc = 1;

  if (cmb_history_build(&model, count, &base))
    goto out_free;
  model.tau = .054;
  if (cmb_history_build(&model, count, &reionized) ||
      cmb_history_build(&model, 4001, &dense) ||
      cmb_history_build_early(&model, count, 1e-8, prefix, &early))
    goto out_free;
  if (early.count != count + prefix || early.background[0].a != 1e-8 ||
      early.background[0].eta * 1. > .1 || early.thermo[0].transmission != 0. ||
      fabs(early.thermo[0].xe -
	   (1. + model.helium_y / (2. * (1. - model.helium_y)))) > 1e-15 ||
      early.reionization_redshift != reionized.reionization_redshift ||
      early.reionization_tau != reionized.reionization_tau)
    goto out_free;
  if (reionized.reionization_redshift < 6. ||
      reionized.reionization_redshift > 10. ||
      fabs(reionized.reionization_tau - .054) > 1e-8 ||
      fabs(reionized.reionization_redshift - dense.reionization_redshift) >
	  .001 ||
      fabs(reionized.thermo[count / 2].tau - base.thermo[count / 2].tau -
	   .054) > 1e-8 ||
      reionized.thermo[count - 1].tau != 0. ||
      reionized.thermo[count - 1].xe < 1.15)
    goto out_free;
  for (size_t i = 0; i < count; ++i) {
    const thermo_point_t *point = reionized.thermo + i;
    const thermo_point_t *extended = early.thermo + prefix + i;

    if (extended->a != point->a || extended->xe != point->xe ||
	fabs(extended->tau - point->tau) > 1e-10 ||
	fabs(early.background[prefix + i].eta - reionized.background[i].eta) >
	    1e-8 ||
	point->a != reionized.background[i].a ||
	point->visibility_mpc_inv !=
	    point->opacity_mpc_inv * point->transmission ||
	(i && (point->tau > reionized.thermo[i - 1].tau ||
	       reionized.background[i].eta <= reionized.background[i - 1].eta)))
      goto out_free;
    if (i <= count / 2 && (point->xe != base.thermo[i].xe ||
			   fabs(point->tau - base.thermo[i].tau - .054) > 2e-8))
      goto out_free;
  }
  printf("Shared C history: reionization midpoint z=%.8g, excess "
	 "tau=%.10g\n",
	 reionized.reionization_redshift, reionized.reionization_tau);
  rc = 0;
out_free:
  if (rc)
    fprintf(stderr, "Shared C history verification failed\n");
  cmb_history_release(&dense);
  cmb_history_release(&early);
  cmb_history_release(&reionized);
  cmb_history_release(&base);
  return rc;
}

static int neutrino_heating(void)
{
  /* Match tests/reference/camb166.ini. The thermally broadened distribution
   * must have the specified density today and N_eff in the radiation era. */
  cmb_cosmology_t model = {67.4,  .0224, .12,	 .054, .06,
			   3.046, .245,	 2.7255, 1.};
  cmb_history_t h = {0};
  if (cmb_history_build_early(&model, 1201, 1e-8, 200, &h))
    return 1;
  const double f = .875 * pow(4. / 11., 4. / 3.);
  const late_point_t *first = h.background, *last = first + h.count - 1;
  int failed =
      !(fabs(h.massive_per_photon / f - 3.044 / 3.) < 1e-12 &&
	fabs(h.summary.omega_nu_massless / (h.summary.omega_gamma * f) -
	     2.0313333333333) < 1e-12 &&
	fabs(h.summary.omega_nu_massive_today - .00064486657) < 1e-11 &&
	fabs(first->rho_nu / first->rho_gamma - model.neff * f) < 1e-10 &&
	fabs(last->rho_nu - h.summary.omega_nu_massless -
	     h.summary.omega_nu_massive_today) < 1e-14 &&
	h.neutrino_mass_ratio > 350. && h.neutrino_mass_ratio < 360.);
  cmb_history_release(&h);
  model.sum_mnu = 1e-5;
  if (cmb_history_build(&model, 1201, &h))
    return 1;
  failed |= h.neutrino_mass_ratio != 0. || h.massive_per_photon != 0. ||
	    h.summary.omega_nu_massive_today != 0. ||
	    fabs(h.summary.omega_nu_massless / h.summary.omega_gamma -
		 model.neff * f) > 1e-13;
  cmb_history_release(&h);
  return failed;
}

static int curved_history(void)
{
  const cmb_cosmology_t cosmology = {.hubble = 67.4,
				     .omega_b = .0224,
				     .omega_c = .12,
				     .tau = .054,
				     .neff = 3.046,
				     .helium_y = .245,
				     .temperature = 2.7255};
  cmb_history_t history = {0};
  if (camb_cmb_history_build_curved(&cosmology, .05, -.9, .15, 4001, NULL,
				    &history))
    return 1;
  /* CAMB 1.6.6 reference conformal age for the same open CPL model. */
  int failure = fabs(history.background[history.count - 1].eta -
		     13834.223262727119) > 1e-4 ||
		!(history.spatial_curvature < 0.) ||
		fabs(history.reionization_tau - .054) > 1e-8 ||
		!history.dynamical_dark_energy;
  cmb_history_release(&history);
  return failure;
}
int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(reionization_history), TEST_CASE(cpl_history),
      TEST_CASE(exponential_history),  TEST_CASE(curved_history),
      TEST_CASE(neutrino_heating),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
