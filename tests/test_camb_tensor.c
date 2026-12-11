#include "camb_reference.h"
#include <flow_real_io.h>
#include "test_cases.h"
#include <camb/camb_tensor.h>
#include <stdlib.h>

static int integrated_tensor(void)
{
  const cmb_cosmology_t cosmology =
      camb_reference_cosmology(REAL_C(.054), REAL_C(.06));
  const real_t k[] = {REAL_C(.001), REAL_C(.0015), REAL_C(.002)};
  const transfer_power_t powers[] = {
      {0., REAL_C(2e-10), 0., REAL_C(1e-10)},
      {0., REAL_C(2e-10), 0., REAL_C(1e-10)},
      {0., REAL_C(2e-10), 0., REAL_C(1e-10)},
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
	real_fabs(coarse[i].gr_cl.tt / gr.tt - 1.) > REAL_C(1e-3) ||
	real_fabs(coarse[i].gr_cl.bb / gr.bb - 1.) > REAL_C(1e-3) ||
	real_fabs(lqc.tt / gr.tt - 2.) > REAL_C(1e-13) ||
	real_fabs(lqc.ee / gr.ee - 2.) > REAL_C(1e-13) ||
	real_fabs(lqc.bb / gr.bb - 2.) > REAL_C(1e-13) ||
	real_fabs(lqc.te / gr.te - 2.) > REAL_C(1e-13))
      goto out_free;
  }
  rc = 0;
out_free:
  cmb_history_release(&history);
  return rc;
}

static int curved_tensor_evolution(void)
{
  const cmb_cosmology_t cosmology =
      camb_reference_cosmology(REAL_C(.054), REAL_C(.06));
  enum { count = 1001 };
  camb_tensor_source_t *samples = calloc(count, sizeof *samples);
  int failure = 0;

  if (!samples)
    return 1;
  for (int sign = -1; sign <= 1; sign += 2) {
    cmb_history_t history = {0};
    real_t omk = sign * REAL_C(.05);

    if (camb_cmb_history_build_curved(&cosmology, omk, -1., 0., count, NULL,
				      &history)) {
      failure = 1;
      break;
    }

    real_t inverse_radius = real_sqrt(real_fabs(history.spatial_curvature));
    /* The lowest closed eigenmode has nu=3 and evolves only the quadrupole. */
    real_t k = (omk < 0. ? real_sqrt(6.) : 2.) * inverse_radius;
    real_t invalid_k = 1.5 * inverse_radius;

    if (!camb_tensor_evolve(&cosmology, &history, invalid_k, .5, samples) ||
	camb_tensor_evolve(&cosmology, &history, k, .5, samples) ||
	!(samples[0].shear > 0.) || !(samples[0].polter > 0.) ||
	!real_isfinite(samples[count - 1].shear) ||
	samples[count - 1].shear == samples[0].shear) {
      failure = 1;
    } else {
      real_t fine = samples[count - 1].shear;

      if (camb_tensor_evolve(&cosmology, &history, k, 1., samples) ||
	  real_fabs(samples[count - 1].shear - fine) >
	      REAL_C(1e-4) * real_fabs(fine))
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
    real_t k, t, e, b;
  } reference[] = {
      {4, REAL_C(.00098976336834141645), -REAL_C(.0010685597548318623),
       -REAL_C(9.2555088101678931e-6), -REAL_C(1.1221241035262246e-6)},
      {4, REAL_C(.0029848130934611106), REAL_C(9.0430876438073442e-5),
       REAL_C(1.4108177047721281e-5), -REAL_C(1.9202871473151726e-5)},
      {12, REAL_C(.0080018393569382951), -REAL_C(2.3551703116315576e-5),
       REAL_C(3.6682697910951875e-5), REAL_C(2.9032288328514959e-6)},
  };
  const cmb_cosmology_t cosmology = camb_reference_cosmology(0., 0.);
  cmb_history_t history = {0};
  camb_tensor_source_t *samples = NULL;
  int rc = 1;

  if (cmb_history_build_early(&cosmology, 4001, REAL_C(1e-8), 800, &history))
    goto out_free;
  samples = calloc(history.count, sizeof *samples);
  if (!samples)
    goto out_free;
  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    camb_mode_transfer_t transfer = {0};

    if (camb_tensor_evolve(&cosmology, &history, reference[i].k, .5, samples) ||
	camb_tensor_transfer(reference[i].ell, reference[i].k, &history,
			     samples, history.count, &transfer) ||
	real_fabs(transfer.t - reference[i].t) > REAL_C(2e-5) ||
	real_fabs(transfer.e - reference[i].e) > REAL_C(4e-7) ||
	real_fabs(transfer.b - reference[i].b) > REAL_C(5e-7))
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
  static const real_t reference[][6] = {
      {REAL_C(.05), 2, REAL_C(.00019665956793330595),
       REAL_C(.03425935979552575), -REAL_C(1.969519122236103e-6),
       REAL_C(6.47424517881266e-6)},
      {REAL_C(.05), 4, REAL_C(.0010200306875200176),
       REAL_C(2.5009743957764822e-5), -REAL_C(3.2375453008203094e-5),
       -REAL_C(1.5687448752516494e-5)},
      {REAL_C(.05), 12, REAL_C(.0079966438123258033),
       REAL_C(3.7484780490159275e-7), REAL_C(5.0843257856066998e-5),
       -REAL_C(1.2811917119117909e-4)},
      {-REAL_C(.05), 2, REAL_C(.00020108708896670894),
       REAL_C(.035382859950103575), -REAL_C(2.0724988605291556e-6),
       REAL_C(7.3064525515616758e-6)},
      {-REAL_C(.05), 4, REAL_C(.0010054354448335446),
       -REAL_C(3.3282503084180452e-6), -REAL_C(3.7642554670056538e-5),
       -REAL_C(1.5465333979274017e-5)},
      {-REAL_C(.05), 12, REAL_C(.0079932117864266808),
       -REAL_C(7.4793855136742177e-7), REAL_C(5.4255129887204204e-5),
       REAL_C(1.4859676528605764e-4)},
  };
  const cmb_cosmology_t cosmology = camb_reference_cosmology(0., 0.);
  int failure = 0;

  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    const real_t *expected = reference[i];
    unsigned ell = (unsigned)expected[1];
    real_t q = expected[2];
    real_t norm = real_sqrt((ell - REAL_C(1.)) * ell * (ell + REAL_C(1.)) *
			    (ell + REAL_C(2.)));
    cmb_history_t history = {0};
    camb_mode_transfer_t transfer = {0};

    if (camb_cmb_history_build_curved_early(&cosmology, expected[0], -1., 0.,
					    4001, REAL_C(1e-8), 800, NULL,
					    &history))
      return 1;
    camb_tensor_source_t *samples = calloc(history.count, sizeof *samples);
    real_t curvature = history.spatial_curvature;
    if (curvature > 0.) {
      /* Snap the archived binary64 q to its integer harmonic and check
       * consistency with the exported value independently. */
      real_t unit = real_sqrt(curvature);
      q = unit * real_round(q / unit);
      if (real_fabs(q / expected[2] - 1.) > REAL_C(1e-14))
	failure = 1;
    }
    real_t k = real_sqrt(q * q - 3. * curvature);

    if (!samples || camb_tensor_evolve(&cosmology, &history, k, .5, samples) ||
	camb_tensor_transfer_curved(ell, q, curvature, &history, samples,
				    history.count, &transfer)) {
      failure = 1;
    } else {
      real_t raw_t = 4. * transfer.t / norm;
      real_t raw_e = 4. * transfer.e;
      real_t raw_b = 4. * transfer.b;

      printf("Curved tensor omk=%s ell=%u raw T/E/B %s %s %s\n",
	     REAL_TEXT(expected[0]), ell, REAL_TEXT(raw_t), REAL_TEXT(raw_e),
	     REAL_TEXT(raw_b));
      if (real_fabs(raw_t - expected[3]) >
	      real_fmax(REAL_C(3e-7), REAL_C(.02) * real_fabs(expected[3])) ||
	  real_fabs(raw_e - expected[4]) >
	      real_fmax(REAL_C(3e-7), REAL_C(.02) * real_fabs(expected[4])) ||
	  real_fabs(raw_b - expected[5]) >
	      real_fmax(REAL_C(3e-7), REAL_C(.02) * real_fabs(expected[5])))
	failure = 1;
    }
    free(samples);
    cmb_history_release(&history);
  }
  return failure;
}

static int hierarchy_and_projection(void)
{
  const camb_neutrino_mode_t mode = {REAL_C(.3), 0., REAL_C(.1)};
  const camb_tensor_background_t background = {REAL_C(.2), .5, REAL_C(.04),
					       REAL_C(.02), REAL_C(.001)};
  const camb_tensor_metric_t state = {.5, REAL_C(.1)};
  const real_t photon[] = {REAL_C(.04), REAL_C(.01)},
	       e[] = {REAL_C(.02), REAL_C(.03)},
	       b[] = {REAL_C(.01), -REAL_C(.01)};
  const real_t massless[] = {REAL_C(.05), REAL_C(.01)};
  const camb_tensor_hierarchy_t hierarchy = {photon, e, b, massless, 2, 2, 2};
  real_t photon_dot[2], e_dot[2], b_dot[2], massless_dot[2], initial_nu[2];
  camb_tensor_metric_t initial, metric_dot;
  camb_tensor_source_t source;
  const camb_tensor_derivatives_t dot = {photon_dot, e_dot, b_dot,
					 massless_dot};

  if (camb_tensor_initial(&mode, REAL_C(.1), 0., &initial, initial_nu) ||
      initial.metric != 1. ||
      real_fabs(initial.shear - REAL_C(.01)) > REAL_C(1e-14) ||
      real_fabs(initial_nu[0] - REAL_C(.00008)) > REAL_C(1e-14))
    return 1;
  if (camb_tensor_rhs(&mode, &background, &state, &hierarchy, 0, &metric_dot,
		      &dot, &source) ||
      real_fabs(metric_dot.metric + REAL_C(.03)) > REAL_C(1e-14) ||
      real_fabs(metric_dot.shear - REAL_C(.098)) > REAL_C(1e-14) ||
      real_fabs(source.polter - REAL_C(.016)) > REAL_C(1e-14) ||
      real_fabs(photon_dot[0] - REAL_C(.003)) > REAL_C(1e-14) ||
      real_fabs(photon_dot[1] - REAL_C(.025)) > REAL_C(1e-14) ||
      real_fabs(e_dot[0] + REAL_C(.0016666666666666667)) > REAL_C(1e-14) ||
      real_fabs(b_dot[0] + REAL_C(.008444444444444444)) > REAL_C(1e-14) ||
      real_fabs(massless_dot[0] - REAL_C(.015)) > REAL_C(1e-14))
    return 1;
  if (camb_tensor_neutrino_rhs(&mode, .5, state.shear, massless, 2,
			       massless_dot) ||
      real_fabs(massless_dot[0] - REAL_C(.0155)) > REAL_C(1e-14) ||
      real_fabs(massless_dot[1] - REAL_C(.0165)) > REAL_C(1e-14))
    return 1;

  /* Only the observer sample has a source. The tensor ell=2 limits are
	 * j_2/x^2=1/15, the E kernel=4/5, and the B kernel=0.
	 */
  late_point_t axis[2] = {{.eta = 1.}, {.eta = 3.}};
  thermo_point_t thermo[2] = {{0},
			      {.transmission = 1., .visibility_mpc_inv = 1.}};
  cmb_history_t history = {.count = 2, .background = axis, .thermo = thermo};
  const camb_tensor_source_t samples[] = {{0},
					  {.shear = .5, .polter = REAL_C(.4)}};
  camb_mode_transfer_t transfer = {0};

  if (camb_tensor_transfer(2, 1., &history, samples, 2, &transfer) ||
      real_fabs(transfer.t - real_sqrt(24.) / 48.) > REAL_C(1e-14) ||
      real_fabs(transfer.e - REAL_C(.15)) > REAL_C(1e-14) || transfer.b != 0.)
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
