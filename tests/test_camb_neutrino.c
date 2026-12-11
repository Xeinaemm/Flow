#include <camb/camb_neutrino.h>
#include <cmb/cmb_history.h>
#include <helpers/real_io.h>
#include <helpers/test_cases.h>
#include <stdio.h>
#include <string.h>

static int thermal_background(void) {
  enum { samples = 20, header_capacity = 128 };
  const real_t tolerance = REAL_C(1.e-12);
  const real_t root_tolerance = REAL_C(2.e-6); /* CAMB brackets the intermediate root to 1e-6. */
  camb_neutrino_thermal_t gas;
  if (camb_neutrino_thermal(0., &gas) || gas.density != 1. || gas.pressure != REAL_RATIO(1, 3) ||
      gas.density_log_a_derivative != 0. || camb_neutrino_mass_ratio(1.) != 0. || !camb_neutrino_thermal(-1., &gas) ||
      !camb_neutrino_thermal(NAN, &gas) || !camb_neutrino_thermal(1., NULL))
    return 1;

  FILE* file = fopen(CAMB_NEUTRINO_INPUT, "r");
  char header[header_capacity], trailing;
  int rc = 1;
  if (!file) return 1;
  if (!fgets(header, sizeof header, file) || !strstr(header, "am rho pressure drho_dln_a inverse_am")) goto done;
  for (size_t i = 0; i < samples; ++i) {
    real_t am, density, pressure, derivative, inverse;
    if (real_read(file, &am) || real_read(file, &density) || real_read(file, &pressure) ||
        real_read(file, &derivative) || real_read(file, &inverse))
      goto done;
    if (camb_neutrino_thermal(am, &gas) || real_fabs(gas.density / density - 1.) > tolerance ||
        real_fabs(gas.pressure / pressure - 1.) > tolerance ||
        real_fabs(gas.density_log_a_derivative / derivative - 1.) > tolerance ||
        real_fabs(camb_neutrino_mass_ratio(density) - inverse) > root_tolerance) {
      fprintf(stderr, "CAMB thermal neutrinos differ at am=%s\n", REAL_TEXT(am));
      goto done;
    }
  }
  rc = fscanf(file, " %c", &trailing) != EOF || ferror(file);
done:
  fclose(file);
  return rc;
}

static int perturbation_stress(void) {
  const camb_neutrino_node_t nodes[] = {{1.5, .25}, {2., .75}};
  const camb_neutrino_multipoles_t resolved = {2., 3., 4., 5.};
  const camb_neutrino_multipoles_t massless = {6., 8., 10., 12.};
  const camb_neutrino_multipoles_t correction = {2., 2., 2., 2.};
  camb_neutrino_stress_t result;

  /* Speeds are 3/5 and 1/sqrt(2). The correction adds 1 to each
   * of the unevolved multipoles at the second momentum.
   */
  if (camb_neutrino_stress(nodes, 2, &resolved, 1, &massless, &correction, 2., 1., .125, &result) ||
      real_fabs(result.density - REAL_C(8.257954535792082)) > REAL_C(1e-13) ||
      real_fabs(result.flux - 7.5) > REAL_C(1e-13) ||
      real_fabs(result.pressure - REAL_C(1.3374368670764583)) > REAL_C(1e-13) ||
      real_fabs(result.shear - REAL_C(6.433630944789016)) > REAL_C(1e-13) ||
      real_fabs(result.shear_dot - REAL_C(7.231689182519524)) > REAL_C(1e-13))
    return 1;
  /* The relativistic limit has unit speed and no velocity derivative. */
  if (camb_neutrino_stress(nodes, 2, NULL, 0, &massless, &correction, 0., 1., .125, &result) || result.density != 6. ||
      result.flux != 8. || result.pressure != 2. || result.shear != 10. || result.shear_dot != 12.)
    return 1;
  return 0;
}

static int hierarchy_rhs(void) {
  const camb_hierarchy_mode_t mode = {.k = REAL_C(.2), .curvature = -REAL_C(.01), .radial_inverse = .125};
  const real_t moments[] = {1., 2., 3., 4., 5.};
  const real_t correction[] = {5., 4., 3., 2., 1.};
  const real_t resolved_rhs[] = {-REAL_C(.28), -REAL_C(.3166666666666667), -REAL_C(.5973333333333333),
                                 -REAL_C(1.2285714285714286), -REAL_C(2.725)};
  const real_t correction_rhs[] = {-REAL_C(.7), -REAL_C(.2083333333333333), -REAL_C(.08), REAL_C(.3285714285714286),
                                   -REAL_C(.425)};
  real_t actual[5], corrected[5];

  if (camb_neutrino_rhs(&mode, .5, REAL_C(.3), REAL_C(.4), moments, 5, actual) ||
      camb_neutrino_correction_rhs(&mode, .5, moments, correction, 5, corrected))
    return 1;
  for (size_t ell = 0; ell < 5; ++ell) {
    if (real_fabs(actual[ell] - resolved_rhs[ell]) > REAL_C(1e-14) ||
        real_fabs(corrected[ell] - correction_rhs[ell]) > REAL_C(1e-14))
      return 1;
  }
  if (camb_neutrino_rhs(&mode, .5, REAL_C(.3), REAL_C(.4), moments, 3, actual) ||
      real_fabs(actual[2] + REAL_C(.845)) > REAL_C(1e-14))
    return 1;
  return 0;
}

static int fluid_approximation(void) {
  const camb_hierarchy_mode_t mode = {.k = REAL_C(.2), .curvature = -REAL_C(.01), .radial_inverse = .125};
  const camb_neutrino_node_t node = {1.5, .5};
  const camb_neutrino_multipoles_t moments = {2., 3., 4., 0.};
  camb_neutrino_stress_t stress;
  camb_neutrino_fluid_t fluid, rhs;
  camb_neutrino_fluid_stage_t stage = {.am = 2.,
                                       .w = REAL_C(.1),
                                       .hubble = .125,
                                       .z = REAL_C(.3),
                                       .shear = REAL_C(.4),
                                       .eta_k = REAL_C(.02),
                                       .omega_m = REAL_C(.31),
                                       .rate_limit = 50.};
  const real_t tolerance = REAL_C(1.e-14);

  /* At the switch q/E = 3/5. Integrated pressure already includes 1/3. */
  if (camb_neutrino_stress(&node, 1, &moments, 1, NULL, NULL, 4., .5, stage.hubble, &stress) ||
      camb_neutrino_fluid_start(&stress, 2., &fluid) || real_fabs(fluid.density - REAL_C(5.) / 6.) > tolerance ||
      real_fabs(fluid.pressure - REAL_C(.1)) > tolerance || real_fabs(fluid.flux - .75) > tolerance ||
      real_fabs(fluid.shear - REAL_C(.6)) > tolerance)
    return 1;
  if (camb_neutrino_fluid_rhs(&mode, &fluid, &stage, &rhs) || real_fabs(rhs.density + REAL_C(.22225)) > tolerance ||
      real_fabs(rhs.pressure + REAL_C(.04933519780622134)) > tolerance ||
      real_fabs(rhs.flux + REAL_C(.185625)) > tolerance || real_fabs(rhs.shear + REAL_C(.1109153646602862)) > tolerance)
    return 1;

  /* For the same mode, reducing H activates the lagged static solution
   * only after photons have been removed from the evolution. */
  stage.hubble = REAL_C(.001);
  if (camb_neutrino_fluid_rhs(&mode, &fluid, &stage, &rhs) ||
      real_fabs(rhs.density + REAL_C(.08510817464405901)) > tolerance ||
      real_fabs(rhs.pressure + REAL_C(.011028383634188385)) > tolerance ||
      real_fabs(rhs.flux + REAL_C(.08139296150040391)) > tolerance ||
      real_fabs(rhs.shear + REAL_C(.028623814084617297)) > tolerance)
    return 1;
  stage.rate_limit = 0.;
  if (camb_neutrino_fluid_rhs(&mode, &fluid, &stage, &rhs) || real_fabs(rhs.density + REAL_C(.21605)) > tolerance ||
      real_fabs(rhs.pressure + REAL_C(.023663353743333445)) > tolerance ||
      real_fabs(rhs.flux + REAL_C(.120525)) > tolerance || real_fabs(rhs.shear + REAL_C(.0229001646602862)) > tolerance)
    return 1;
  stage.w = -1.;
  return !camb_neutrino_fluid_rhs(&mode, &fluid, &stage, &rhs) || !camb_neutrino_fluid_start(&stress, 0., &fluid);
}

static int quadrature(void) {
  /* TNuPerturbations%init output from the CAMB bridge build. */
  static const struct {
    real_t accuracy;
    size_t count;
    real_t first_q, last_q, first_weight, last_weight;
  } reference[] = {
      {1., 3, REAL_C(.9132009744644165), REAL_C(7.791840076446533), REAL_C(.01209671417373652),
       REAL_C(.4046164630393388)},
      {2., 4, REAL_C(.5802007037903776), REAL_C(9.65253759848097), REAL_C(.001445205219492321),
       REAL_C(.15447798470091334)},
      {3., 5, REAL_C(.4620995950854295), REAL_C(13.2665914595911080), REAL_C(.0004742250644776892),
       REAL_C(.020452624843812956)},
      /* Independent Fermi-Dirac quadrature, exact spacing 18/33. */
      {3.25, 33, REAL_C(0.272727272727272727272727272727272727272727),
       REAL_C(17.7272727272727272727272727272727272727273), REAL_C(3.258547584127514416830619328782750207345e-5),
       REAL_C(4.741672584552462015935154859537358452170e-5)},
  };
  camb_neutrino_node_t nodes[33];

  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    real_t accuracy = reference[i].accuracy, total = 0.;
    size_t count = camb_neutrino_count(accuracy);

    if (count != reference[i].count || camb_neutrino_rule(accuracy, nodes, 33)) return 1;
    for (size_t j = 0; j < count; ++j) {
      if (nodes[j].weight <= 0. || (j && nodes[j].q <= nodes[j - 1].q)) return 1;
      total += nodes[j].weight;
    }
    real_t tolerance = REAL_C(1e-14);
    if (count == 33) tolerance = 64. * REAL_EPSILON;
    if (real_fabs(nodes[0].q - reference[i].first_q) > tolerance ||
        real_fabs(nodes[count - 1].q - reference[i].last_q) > tolerance ||
        real_fabs(nodes[0].weight - reference[i].first_weight) > tolerance ||
        real_fabs(nodes[count - 1].weight - reference[i].last_weight) > tolerance ||
        real_fabs(total - 1.) > count * REAL_EPSILON) {
      fprintf(stderr, "CAMB neutrino rule differs at accuracy %s\n", REAL_TEXT(accuracy));
      return 1;
    }
  }
  cmb_history_t history = {.neutrino_count = 2};
  history.neutrinos[0].mass_ratio = CAMB_NEUTRINO_FOUR_NODE_MASS;
  if (cmb_history_neutrino_rule(&history, 1., nodes) != 3) return 1;
  history.neutrinos[1].mass_ratio = CAMB_NEUTRINO_FIVE_NODE_MASS;
  if (cmb_history_neutrino_rule(&history, 1., nodes) != 4 || cmb_history_neutrino_rule(&history, 3., nodes) != 5)
    return 1;
  history.neutrinos[0].mass_ratio = real_nextafter(CAMB_NEUTRINO_FIVE_NODE_MASS, INFINITY);
  if (cmb_history_neutrino_rule(&history, 1., nodes) != 5) return 1;
  nodes[0].q = -1.;
  if (!camb_neutrino_rule(3.25, nodes, 32) || nodes[0].q != -1. || camb_neutrino_count(INFINITY) ||
      camb_neutrino_count(0.))
    return 1;
  return 0;
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {
      TEST_CASE(quadrature),    TEST_CASE(thermal_background),  TEST_CASE(perturbation_stress),
      TEST_CASE(hierarchy_rhs), TEST_CASE(fluid_approximation),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
