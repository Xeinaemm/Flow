#include "test_cases.h"
#include <camb/camb_neutrino.h>
#include <math.h>
#include <stdio.h>

static int thermal_background(void)
{
  /* ThermalNuBackground%rho_P and %drho(am, 1) from CAMB 1.6.6. */
  static const struct {
    double am, density, pressure, derivative;
  } reference[] = {
      {0., 1., .33333333333333333, 0.},
      {.001, 1.000000072372274, .33333330920924203, 1.447433643454098e-7},
      {.01, 1.0000072366853572, .33333092142977611, 1.4466656735804399e-5},
      {.35, 1.0086091034370432, .33058988339228684, .014670369982737238},
      {.351, 1.0086586443068726, .33057224228805815, .016939415832809598},
      {1., 1.0639597056058299, .31533475773954267, .11795543262826198},
      {10., 3.3657793579489201, .12135915242267552, 3.001701900722141},
      {62.9, 19.991934037336122, .021675845194080955, 19.926906501740056},
      {63., 20.023801746650506, .021640824032249210, 19.958689314286495},
      {63.1, 20.055482588429442, .021606793039470888, 19.990662209311029},
      {350., 111.06851882332143, .0039099493474442039, 111.05678897527910},
  };
  camb_neutrino_background_t *table = camb_neutrino_background_create();
  int rc = 1;

  if (!table)
    return 1;
  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    camb_neutrino_thermal_t result;

    if (camb_neutrino_thermal(table, reference[i].am, &result) ||
	fabs(result.density - reference[i].density) >
	    1e-12 * reference[i].density ||
	fabs(result.pressure - reference[i].pressure) >
	    1e-12 * reference[i].pressure ||
	fabs(result.density_log_a_derivative - reference[i].derivative) >
	    1e-11 * fmax(1., reference[i].derivative)) {
      fprintf(stderr, "CAMB thermal neutrinos differ at am=%g\n",
	      reference[i].am);
      goto out_free;
    }
  }
  rc = 0;
out_free:
  camb_neutrino_background_free(table);
  return rc;
}

static int perturbation_stress(void)
{
  const camb_neutrino_node_t nodes[] = {{1.5, .25}, {2., .75}};
  const camb_neutrino_multipoles_t resolved = {2., 3., 4., 5.};
  const camb_neutrino_multipoles_t massless = {6., 8., 10., 12.};
  const camb_neutrino_multipoles_t correction = {2., 2., 2., 2.};
  camb_neutrino_stress_t result;

  /* Speeds are 3/5 and 1/sqrt(2). The correction adds 1 to each
	 * of the unevolved multipoles at the second momentum.
	 */
  if (camb_neutrino_stress(nodes, 2, &resolved, 1, &massless, &correction, 2.,
			   1., .125, &result) ||
      fabs(result.density - 8.257954535792082) > 1e-13 ||
      fabs(result.flux - 7.5) > 1e-13 ||
      fabs(result.pressure - 1.3374368670764583) > 1e-13 ||
      fabs(result.shear - 6.433630944789016) > 1e-13 ||
      fabs(result.shear_dot - 7.231689182519524) > 1e-13)
    return 1;
  /* The relativistic limit has unit speed and no velocity derivative. */
  if (camb_neutrino_stress(nodes, 2, NULL, 0, &massless, &correction, 0., 1.,
			   .125, &result) ||
      result.density != 6. || result.flux != 8. || result.pressure != 2. ||
      result.shear != 10. || result.shear_dot != 12.)
    return 1;
  return 0;
}

static int hierarchy_rhs(void)
{
  const camb_neutrino_mode_t mode = {.2, -.01, .125};
  const double moments[] = {1., 2., 3., 4., 5.};
  const double correction[] = {5., 4., 3., 2., 1.};
  const double resolved_rhs[] = {-.28, -.3166666666666667, -.5973333333333333,
				 -1.2285714285714286, -2.725};
  const double correction_rhs[] = {-.7, -.2083333333333333, -.08,
				   .3285714285714286, -.425};
  double actual[5], corrected[5];

  if (camb_neutrino_rhs(&mode, .5, .3, .4, moments, 5, actual) ||
      camb_neutrino_correction_rhs(&mode, .5, moments, correction, 5,
				   corrected))
    return 1;
  for (size_t ell = 0; ell < 5; ++ell) {
    if (fabs(actual[ell] - resolved_rhs[ell]) > 1e-14 ||
	fabs(corrected[ell] - correction_rhs[ell]) > 1e-14)
      return 1;
  }
  if (camb_neutrino_rhs(&mode, .5, .3, .4, moments, 3, actual) ||
      fabs(actual[2] + .845) > 1e-14)
    return 1;
  return 0;
}

static int fluid_approximation(void)
{
  const camb_neutrino_mode_t mode = {.2, -.01, .125};
  const camb_neutrino_node_t node = {1.5, .5};
  const double moments[] = {2., 3., 4., 5.};
  camb_neutrino_fluid_t fluid, rhs;
  camb_neutrino_closure_t closure;

  /* At the switch q/E=3/5 and a^3=1/8. */
  if (camb_neutrino_fluid_start(&node, 1, moments, 4, 4., .5, 2., &fluid,
				&closure) ||
      fabs(fluid.density - 5. / 6.) > 1e-14 ||
      fabs(fluid.pressure - .1) > 1e-14 || fabs(fluid.flux - .75) > 1e-14 ||
      fabs(fluid.shear - .6) > 1e-14 ||
      fabs(closure.g11_scaled - .03375) > 1e-14 ||
      fabs(closure.g30_scaled - .05625) > 1e-14)
    return 1;
  if (camb_neutrino_fluid_rhs(&mode, &fluid, &closure, .5, .1, .125, .3, .4,
			      &rhs) ||
      fabs(rhs.density + .22225) > 1e-14 ||
      fabs(rhs.pressure + .04925) > 1e-14 || fabs(rhs.flux + .185625) > 1e-14 ||
      fabs(rhs.shear + .2519) > 1e-14)
    return 1;
  if (camb_neutrino_fluid_start(&node, 1, moments, 3, 4., .5, 2., &fluid,
				&closure) ||
      closure.g30_scaled != 0.)
    return 1;
  return 0;
}

static int quadrature(void)
{
  /* TNuPerturbations%init output from the CAMB 1.6.6 bridge build. */
  static const struct {
    double accuracy;
    size_t count;
    double first_q, last_q, first_weight, last_weight, total;
  } reference[] = {
      {1., 3, .9132009744644165, 7.791840076446533, .01209671150427738,
       .40461637375004095, .99999977932361617},
      {2., 4, .69999998807907104, 12., .0035241827483472755,
       .050935758365556159, 1.000000890578133},
      {3., 5, .58316498994827271, 13., .0014290423311270823,
       .022318304593484533, 1.000001226085212},
      {3.25, 33, .27272728085517883, 17.727273255586624, .000032582606324238512,
       .000047412525273915977, .99991179091187032},
  };
  camb_neutrino_node_t nodes[33];

  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    double accuracy = reference[i].accuracy, total = 0.;
    size_t count = camb_neutrino_count(accuracy);

    if (count != reference[i].count || camb_neutrino_rule(accuracy, nodes, 33))
      return 1;
    for (size_t j = 0; j < count; ++j) {
      if (nodes[j].weight <= 0. || (j && nodes[j].q <= nodes[j - 1].q))
	return 1;
      total += nodes[j].weight;
    }
    if (fabs(nodes[0].q - reference[i].first_q) > 1e-14 ||
	fabs(nodes[count - 1].q - reference[i].last_q) > 1e-14 ||
	fabs(nodes[0].weight - reference[i].first_weight) > 1e-14 ||
	fabs(nodes[count - 1].weight - reference[i].last_weight) > 1e-14 ||
	fabs(total - reference[i].total) > 1e-14) {
      fprintf(stderr, "CAMB neutrino rule differs at accuracy %g\n", accuracy);
      return 1;
    }
  }
  nodes[0].q = -1.;
  if (!camb_neutrino_rule(3.25, nodes, 32) || nodes[0].q != -1. ||
      camb_neutrino_count(INFINITY) || camb_neutrino_count(0.))
    return 1;
  return 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(quadrature),	      TEST_CASE(thermal_background),
      TEST_CASE(perturbation_stress), TEST_CASE(hierarchy_rhs),
      TEST_CASE(fluid_approximation),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
