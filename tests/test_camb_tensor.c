#include "test_cases.h"
#include <camb/camb_tensor.h>
#include <math.h>
#include <stdlib.h>

static int integrated_tensor(void)
{
  const cmb_cosmology_t cosmology = {67.4,  .0224, .12,	   .054, .06,
				     3.046, .245,  2.7255, 1.};
  const double k[] = {.001, .0015, .002};
  const transfer_power_t powers[] = {
      {0., 2e-10, 0., 1e-10},
      {0., 2e-10, 0., 1e-10},
      {0., 2e-10, 0., 1e-10},
  };
  const int ells[] = {4, 8};
  cmb_history_t history = {0};
  angular_result_t coarse[2], fine[2];
  int rc = 1;

  if (cmb_history_build(&cosmology, 1001, &history) ||
      camb_tensor_spectra(&cosmology, &history, ells, 2, k, powers, 3, 1.,
			  coarse) ||
      camb_tensor_spectra(&cosmology, &history, ells, 2, k, powers, 3, .5,
			  fine))
    goto out_free;
  for (size_t i = 0; i < 2; ++i) {
    angular_power_t gr = fine[i].gr_cl, lqc = fine[i].lqc_cl;

    if (!(gr.tt > 0.) || !(gr.ee > 0.) || !(gr.bb > 0.) || gr.te == 0. ||
	fabs(coarse[i].gr_cl.tt / gr.tt - 1.) > 1e-3 ||
	fabs(coarse[i].gr_cl.bb / gr.bb - 1.) > 1e-3 ||
	fabs(lqc.tt / gr.tt - 2.) > 1e-13 ||
	fabs(lqc.ee / gr.ee - 2.) > 1e-13 ||
	fabs(lqc.bb / gr.bb - 2.) > 1e-13 || fabs(lqc.te / gr.te - 2.) > 1e-13)
      goto out_free;
  }
  rc = 0;
out_free:
  cmb_history_release(&history);
  return rc;
}

static int curved_tensor_evolution(void)
{
  const cmb_cosmology_t cosmology = {67.4,  .0224, .12,	   .054, .06,
				     3.046, .245,  2.7255, 1.};
  enum { count = 1001 };
  camb_tensor_source_t *samples = calloc(count, sizeof *samples);
  int failure = 0;

  if (!samples)
    return 1;
  for (int sign = -1; sign <= 1; sign += 2) {
    cmb_history_t history = {0};
    double omk = sign * .05;

    if (camb_cmb_history_build_curved(&cosmology, omk, -1., 0., count, NULL,
				      &history)) {
      failure = 1;
      break;
    }

    double inverse_radius = sqrt(fabs(history.spatial_curvature));
    /* The lowest closed eigenmode has nu=3 and evolves only the quadrupole. */
    double k = (omk < 0. ? sqrt(6.) : 2.) * inverse_radius;
    double invalid_k = 1.5 * inverse_radius;

    if (!camb_tensor_evolve(&cosmology, &history, invalid_k, .5, samples) ||
	camb_tensor_evolve(&cosmology, &history, k, .5, samples) ||
	!(samples[0].shear > 0.) || !(samples[0].polter > 0.) ||
	!isfinite(samples[count - 1].shear) ||
	samples[count - 1].shear == samples[0].shear) {
      failure = 1;
    } else {
      double fine = samples[count - 1].shear;

      if (camb_tensor_evolve(&cosmology, &history, k, 1., samples) ||
	  fabs(samples[count - 1].shear - fine) > 1e-4 * fabs(fine))
	failure = 1;
    }
    cmb_history_release(&history);
  }
  free(samples);
  return failure;
}

static int camb_transfer_reference(void)
{
  /* CAMB 1.6.6 CTransTens, accuracy and lAccuracyBoost=2, with
	 * massless neutrinos. Both solvers disable reionization.
	 * CAMB raw transfers are normalized to the shared C angular convention.
	 */
  static const struct {
    unsigned ell;
    double k, t, e, b;
  } reference[] = {
      {4, .00098976336834141645, -.0010685597548318623, -9.2555088101678931e-6,
       -1.1221241035262246e-6},
      {4, .0029848130934611106, 9.0430876438073442e-5, 1.4108177047721281e-5,
       -1.9202871473151726e-5},
      {12, .0080018393569382951, -2.3551703116315576e-5, 3.6682697910951875e-5,
       2.9032288328514959e-6},
  };
  const cmb_cosmology_t cosmology = {67.4,  .0224, .12,	   0., 0.,
				     3.046, .245,  2.7255, 1.};
  cmb_history_t history = {0};
  camb_tensor_source_t *samples = NULL;
  int rc = 1;

  if (cmb_history_build_early(&cosmology, 4001, 1e-8, 800, &history))
    goto out_free;
  samples = calloc(history.count, sizeof *samples);
  if (!samples)
    goto out_free;
  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    transfer_node_t transfer = {0};

    if (camb_tensor_evolve(&cosmology, &history, reference[i].k, .5, samples) ||
	camb_tensor_transfer(reference[i].ell, reference[i].k, &history,
			     samples, history.count, &transfer) ||
	fabs(transfer.tensor_t - reference[i].t) > 2e-5 ||
	fabs(transfer.tensor_e - reference[i].e) > 4e-7 ||
	fabs(transfer.tensor_b - reference[i].b) > 5e-7)
      goto out_free;
  }
  rc = 0;
out_free:
  free(samples);
  cmb_history_release(&history);
  return rc;
}

static int curved_transfer_reference(void)
{
  /* CAMB 1.6.6 raw CTransTens with both accuracy boosts set to 2.
   * The open quadrupole uses boost 3 interpolated at the specified q.
   */
  static const double reference[][6] = {
      {.05, 2, .00019665956793330595, .03425935979552575, -1.969519122236103e-6,
       6.47424517881266e-6},
      {.05, 4, .0010200306875200176, 2.5009743957764822e-5,
       -3.2375453008203094e-5, -1.5687448752516494e-5},
      {.05, 12, .0079966438123258033, 3.7484780490159275e-7,
       5.0843257856066998e-5, -1.2811917119117909e-4},
      {-.05, 2, .00020108708896670894, .035382859950103575,
       -2.0724988605291556e-6, 7.3064525515616758e-6},
      {-.05, 4, .0010054354448335446, -3.3282503084180452e-6,
       -3.7642554670056538e-5, -1.5465333979274017e-5},
      {-.05, 12, .0079932117864266808, -7.4793855136742177e-7,
       5.4255129887204204e-5, 1.4859676528605764e-4},
  };
  const cmb_cosmology_t cosmology = {67.4,  .0224, .12,	   0., 0.,
				     3.046, .245,  2.7255, 1.};
  int failure = 0;

  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    const double *expected = reference[i];
    unsigned ell = (unsigned)expected[1];
    double q = expected[2];
    double norm = sqrt((ell - 1.) * ell * (ell + 1.) * (ell + 2.));
    cmb_history_t history = {0};
    transfer_node_t transfer = {0};

    if (camb_cmb_history_build_curved_early(&cosmology, expected[0], -1., 0.,
					    4001, 1e-8, 800, NULL, &history))
      return 1;
    camb_tensor_source_t *samples = calloc(history.count, sizeof *samples);
    double curvature = history.spatial_curvature;
    double k = sqrt(q * q - 3. * curvature);

    if (!samples || camb_tensor_evolve(&cosmology, &history, k, .5, samples) ||
	camb_tensor_transfer_curved(ell, q, curvature, &history, samples,
				    history.count, &transfer)) {
      failure = 1;
    } else {
      double raw_t = 4. * transfer.tensor_t / norm;
      double raw_e = 4. * transfer.tensor_e;
      double raw_b = 4. * transfer.tensor_b;

      printf("Curved tensor omk=%g ell=%u raw T/E/B %.10g %.10g %.10g\n",
	     expected[0], ell, raw_t, raw_e, raw_b);
      if (fabs(raw_t - expected[3]) > fmax(3e-7, .02 * fabs(expected[3])) ||
	  fabs(raw_e - expected[4]) > fmax(3e-7, .02 * fabs(expected[4])) ||
	  fabs(raw_b - expected[5]) > fmax(3e-7, .02 * fabs(expected[5])))
	failure = 1;
    }
    free(samples);
    cmb_history_release(&history);
  }
  return failure;
}

static int hierarchy_and_projection(void)
{
  const camb_neutrino_mode_t mode = {.3, 0., .1};
  const camb_tensor_background_t background = {.2, .5, .04, .02, .001};
  const camb_tensor_metric_t state = {.5, .1};
  const double photon[] = {.04, .01}, e[] = {.02, .03}, b[] = {.01, -.01};
  const double massless[] = {.05, .01};
  const camb_tensor_hierarchy_t hierarchy = {photon, e, b, massless, 2, 2, 2};
  double photon_dot[2], e_dot[2], b_dot[2], massless_dot[2], initial_nu[2];
  camb_tensor_metric_t initial, metric_dot;
  camb_tensor_source_t source;
  const camb_tensor_derivatives_t dot = {photon_dot, e_dot, b_dot,
					 massless_dot};

  if (camb_tensor_initial(&mode, .1, 0., &initial, initial_nu) ||
      initial.metric != 1. || fabs(initial.shear - .01) > 1e-14 ||
      fabs(initial_nu[0] - .00008) > 1e-14)
    return 1;
  if (camb_tensor_rhs(&mode, &background, &state, &hierarchy, 0, &metric_dot,
		      &dot, &source) ||
      fabs(metric_dot.metric + .03) > 1e-14 ||
      fabs(metric_dot.shear - .098) > 1e-14 ||
      fabs(source.polter - .016) > 1e-14 ||
      fabs(photon_dot[0] - .003) > 1e-14 ||
      fabs(photon_dot[1] - .025) > 1e-14 ||
      fabs(e_dot[0] + .0016666666666666667) > 1e-14 ||
      fabs(b_dot[0] + .008444444444444444) > 1e-14 ||
      fabs(massless_dot[0] - .015) > 1e-14)
    return 1;
  if (camb_tensor_neutrino_rhs(&mode, .5, state.shear, massless, 2,
			       massless_dot) ||
      fabs(massless_dot[0] - .0155) > 1e-14 ||
      fabs(massless_dot[1] - .0165) > 1e-14)
    return 1;

  /* Only the observer sample has a source. The tensor ell=2 limits are
	 * j_2/x^2=1/15, the E kernel=4/5, and the B kernel=0.
	 */
  late_point_t axis[2] = {{.eta = 1.}, {.eta = 3.}};
  thermo_point_t thermo[2] = {{0},
			      {.transmission = 1., .visibility_mpc_inv = 1.}};
  cmb_history_t history = {.count = 2, .background = axis, .thermo = thermo};
  const camb_tensor_source_t samples[] = {{0}, {.shear = .5, .polter = .4}};
  transfer_node_t transfer = {.scalar_t = 1.};

  if (camb_tensor_transfer(2, 1., &history, samples, 2, &transfer) ||
      fabs(transfer.tensor_t - sqrt(24.) / 48.) > 1e-14 ||
      fabs(transfer.tensor_e - .15) > 1e-14 || transfer.tensor_b != 0. ||
      transfer.scalar_t != 1.)
    return 1;
  return 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(hierarchy_and_projection), TEST_CASE(integrated_tensor),
      TEST_CASE(curved_tensor_evolution),  TEST_CASE(curved_transfer_reference),
      TEST_CASE(camb_transfer_reference),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
