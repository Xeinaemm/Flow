#include <flow_real_io.h>
#include "test_cases.h"
#include <camb/camb_neutrino.h>
#include <stdio.h>

static int thermal_background(void)
{
  /* ThermalNuBackground%rho_P and %drho(am, 1) from CAMB 1.6.6. */
  static const struct {
    real_t am, density, pressure, derivative;
  } reference[] = {
      {0., 1., REAL_C(.33333333333333333), 0.},
      {REAL_C(.001), REAL_C(1.000000072372274), REAL_C(.33333330920924203),
       REAL_C(1.447433643454098e-7)},
      {REAL_C(.01), REAL_C(1.0000072366853572), REAL_C(.33333092142977611),
       REAL_C(1.4466656735804399e-5)},
      {REAL_C(.35), REAL_C(1.0086091034370432), REAL_C(.33058988339228684),
       REAL_C(.014670369982737238)},
      {REAL_C(.351), REAL_C(1.0086586443068726), REAL_C(.33057224228805815),
       REAL_C(.016939415832809598)},
      {1., REAL_C(1.0639597056058299), REAL_C(.31533475773954267),
       REAL_C(.11795543262826198)},
      {10., REAL_C(3.3657793579489201), REAL_C(.12135915242267552),
       REAL_C(3.001701900722141)},
      {REAL_C(62.9), REAL_C(19.991934037336122), REAL_C(.021675845194080955),
       REAL_C(19.926906501740056)},
      {63., REAL_C(20.023801746650506), REAL_C(.021640824032249210),
       REAL_C(19.958689314286495)},
      {REAL_C(63.1), REAL_C(20.055482588429442), REAL_C(.021606793039470888),
       REAL_C(19.990662209311029)},
      {350., REAL_C(111.06851882332143), REAL_C(.0039099493474442039),
       REAL_C(111.05678897527910)},
  };
  camb_neutrino_background_t *table = camb_neutrino_background_create();
  int rc = 1;

  if (!table)
    return 1;
  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    camb_neutrino_thermal_t result;

    if (camb_neutrino_thermal(table, reference[i].am, &result) ||
	real_fabs(result.density - reference[i].density) >
	    REAL_C(1e-12) * reference[i].density ||
	real_fabs(result.pressure - reference[i].pressure) >
	    REAL_C(1e-12) * reference[i].pressure ||
	real_fabs(result.density_log_a_derivative - reference[i].derivative) >
	    REAL_C(1e-11) * real_fmax(1., reference[i].derivative)) {
      fprintf(stderr, "CAMB thermal neutrinos differ at am=%s\n",
	      REAL_TEXT(reference[i].am));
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
      real_fabs(result.density - REAL_C(8.257954535792082)) > REAL_C(1e-13) ||
      real_fabs(result.flux - 7.5) > REAL_C(1e-13) ||
      real_fabs(result.pressure - REAL_C(1.3374368670764583)) > REAL_C(1e-13) ||
      real_fabs(result.shear - REAL_C(6.433630944789016)) > REAL_C(1e-13) ||
      real_fabs(result.shear_dot - REAL_C(7.231689182519524)) > REAL_C(1e-13))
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
  const camb_neutrino_mode_t mode = {REAL_C(.2), -REAL_C(.01), .125};
  const real_t moments[] = {1., 2., 3., 4., 5.};
  const real_t correction[] = {5., 4., 3., 2., 1.};
  const real_t resolved_rhs[] = {-REAL_C(.28), -REAL_C(.3166666666666667),
				 -REAL_C(.5973333333333333),
				 -REAL_C(1.2285714285714286), -REAL_C(2.725)};
  const real_t correction_rhs[] = {-REAL_C(.7), -REAL_C(.2083333333333333),
				   -REAL_C(.08), REAL_C(.3285714285714286),
				   -REAL_C(.425)};
  real_t actual[5], corrected[5];

  if (camb_neutrino_rhs(&mode, .5, REAL_C(.3), REAL_C(.4), moments, 5,
			actual) ||
      camb_neutrino_correction_rhs(&mode, .5, moments, correction, 5,
				   corrected))
    return 1;
  for (size_t ell = 0; ell < 5; ++ell) {
    if (real_fabs(actual[ell] - resolved_rhs[ell]) > REAL_C(1e-14) ||
	real_fabs(corrected[ell] - correction_rhs[ell]) > REAL_C(1e-14))
      return 1;
  }
  if (camb_neutrino_rhs(&mode, .5, REAL_C(.3), REAL_C(.4), moments, 3,
			actual) ||
      real_fabs(actual[2] + REAL_C(.845)) > REAL_C(1e-14))
    return 1;
  return 0;
}

static int fluid_approximation(void)
{
  const camb_neutrino_mode_t mode = {REAL_C(.2), -REAL_C(.01), .125};
  const camb_neutrino_node_t node = {1.5, .5};
  const real_t moments[] = {2., 3., 4., 5.};
  camb_neutrino_fluid_t fluid, rhs;
  camb_neutrino_closure_t closure;

  /* At the switch q/E=3/5 and a^3=1/8. */
  if (camb_neutrino_fluid_start(&node, 1, moments, 4, 4., .5, 2., &fluid,
				&closure) ||
      real_fabs(fluid.density - REAL_C(5.) / 6.) > REAL_C(1e-14) ||
      real_fabs(fluid.pressure - REAL_C(.1)) > REAL_C(1e-14) ||
      real_fabs(fluid.flux - .75) > REAL_C(1e-14) ||
      real_fabs(fluid.shear - REAL_C(.6)) > REAL_C(1e-14) ||
      real_fabs(closure.g11_scaled - REAL_C(.03375)) > REAL_C(1e-14) ||
      real_fabs(closure.g30_scaled - REAL_C(.05625)) > REAL_C(1e-14))
    return 1;
  if (camb_neutrino_fluid_rhs(&mode, &fluid, &closure, .5, REAL_C(.1), .125,
			      REAL_C(.3), REAL_C(.4), &rhs) ||
      real_fabs(rhs.density + REAL_C(.22225)) > REAL_C(1e-14) ||
      real_fabs(rhs.pressure + REAL_C(.04925)) > REAL_C(1e-14) ||
      real_fabs(rhs.flux + REAL_C(.185625)) > REAL_C(1e-14) ||
      real_fabs(rhs.shear + REAL_C(.2519)) > REAL_C(1e-14))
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
    real_t accuracy;
    size_t count;
    real_t first_q, last_q, first_weight, last_weight, total;
  } reference[] = {
      {1., 3, REAL_C(.9132009744644165), REAL_C(7.791840076446533),
       REAL_C(.01209671150427738), REAL_C(.40461637375004095),
       REAL_C(.99999977932361617)},
      {2., 4, REAL_C(.69999998807907104), 12., REAL_C(.0035241827483472755),
       REAL_C(.050935758365556159), REAL_C(1.000000890578133)},
      {3., 5, REAL_C(.58316498994827271), 13., REAL_C(.0014290423311270823),
       REAL_C(.022318304593484533), REAL_C(1.000001226085212)},
      /* Independent Fermi-Dirac quadrature, exact spacing 18/33. */
      {3.25, 33, REAL_C(0.272727272727272727272727272727272727272727),
       REAL_C(17.7272727272727272727272727272727272727273),
       REAL_C(3.25826015049430141974907984473766386566405e-5),
       REAL_C(4.74125432575976456296083453497570073884820e-5),
       REAL_C(0.999911790874372037665991654400197441097088)},
  };
  camb_neutrino_node_t nodes[33];

  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    real_t accuracy = reference[i].accuracy, total = 0.;
    size_t count = camb_neutrino_count(accuracy);

    if (count != reference[i].count || camb_neutrino_rule(accuracy, nodes, 33))
      return 1;
    for (size_t j = 0; j < count; ++j) {
      if (nodes[j].weight <= 0. || (j && nodes[j].q <= nodes[j - 1].q))
	return 1;
      total += nodes[j].weight;
    }
    real_t tolerance = REAL_C(1e-14);
    if (count == 33)
      tolerance = 64. * REAL_EPSILON;
    if (real_fabs(nodes[0].q - reference[i].first_q) > tolerance ||
	real_fabs(nodes[count - 1].q - reference[i].last_q) > tolerance ||
	real_fabs(nodes[0].weight - reference[i].first_weight) > tolerance ||
	real_fabs(nodes[count - 1].weight - reference[i].last_weight) >
	    tolerance ||
	real_fabs(total - reference[i].total) > tolerance) {
      fprintf(stderr, "CAMB neutrino rule differs at accuracy %s\n",
	      REAL_TEXT(accuracy));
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
