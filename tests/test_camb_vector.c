#include "camb_reference.h"
#include "test_cases.h"
#include <camb/camb_vector.h>
#include <flow_real.h>
#include <stdlib.h>

static int integrated_vector(void)
{
  /* CAMB 1.6.6 CTransVec, accuracy and lAccuracyBoost=2. Both solvers
	 * use massless neutrinos, zero magnetic stress and no reionization.
	 */
  static const struct {
    unsigned ell;
    real_t k, t, e, b;
  } reference[] = {
      {4, REAL_C(.00098976336834141645), REAL_C(.026781672654230555),
       -REAL_C(3.0645195188336707e-5), -REAL_C(1.1708007674909557e-4)},
      {12, REAL_C(.0029848130934611106), -REAL_C(.0048978874130335007),
       REAL_C(7.4459848360934426e-5), REAL_C(7.6168088034035838e-5)},
      {19, REAL_C(.0080018393569382951), REAL_C(.0021100702635738792),
       REAL_C(2.4150249932554674e-5), -REAL_C(4.8352308750675234e-5)},
  };
  const cmb_cosmology_t model = camb_reference_cosmology(0., 0.);
  const real_t k[] = {REAL_C(.001), REAL_C(.0015), REAL_C(.002)};
  const int ells[] = {4};
  const camb_vector_power_t powers[] = {{REAL_C(2e-10), REAL_C(1e-10)},
					{REAL_C(2e-10), REAL_C(1e-10)},
					{REAL_C(2e-10), REAL_C(1e-10)}};
  cmb_history_t history = {0};
  camb_vector_source_t *samples = NULL;
  angular_result_t spectra;
  int rc = 1;

  if (cmb_history_build_early(&model, 4001, REAL_C(1e-8), 800, &history))
    goto out_free;
  samples = calloc(history.count, sizeof *samples);
  if (!samples)
    goto out_free;
  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    camb_vector_transfer_t out;

    if (camb_vector_evolve(&model, &history, reference[i].k, 1., 0., .5,
			   samples) ||
	camb_vector_transfer(reference[i].ell, reference[i].k, &history,
			     samples, history.count, &out) ||
	real_fabs(out.t / reference[i].t - 1.) > REAL_C(.004) ||
	real_fabs(out.e / reference[i].e - 1.) > REAL_C(.025) ||
	real_fabs(out.b / reference[i].b - 1.) > REAL_C(.025))
      goto out_free;
  }
  if (camb_vector_spectra(&model, &history, ells, 1, k, powers, 3, 1., 0., 1.,
			  &spectra) ||
      !(spectra.gr_cl.tt > 0.) || !(spectra.gr_cl.ee > 0.) ||
      !(spectra.gr_cl.bb > 0.) || spectra.gr_cl.te == 0. ||
      real_fabs(spectra.lqc_cl.tt / spectra.gr_cl.tt - 2.) > REAL_C(1e-13) ||
      real_fabs(spectra.lqc_cl.ee / spectra.gr_cl.ee - 2.) > REAL_C(1e-13) ||
      real_fabs(spectra.lqc_cl.bb / spectra.gr_cl.bb - 2.) > REAL_C(1e-13) ||
      real_fabs(spectra.lqc_cl.te / spectra.gr_cl.te - 2.) > REAL_C(1e-13))
    goto out_free;
  rc = 0;
out_free:
  free(samples);
  cmb_history_release(&history);
  return rc;
}

static int hierarchy_and_projection(void)
{
  const camb_vector_background_t bg = {REAL_C(.2),  .5,		 REAL_C(.08),
				       REAL_C(.04), REAL_C(.02), REAL_C(.02)};
  const camb_vector_matter_t matter = {REAL_C(.2), REAL_C(.1), REAL_C(.1)};
  const real_t photon[] = {REAL_C(.04), REAL_C(.01)},
	       e[] = {REAL_C(.02), REAL_C(.03)},
	       b[] = {REAL_C(.01), -REAL_C(.01)};
  const real_t massless[] = {REAL_C(.08), REAL_C(.06), REAL_C(.015)};
  const camb_vector_hierarchy_t hierarchy = {photon, e, b, massless, 2, 2, 3};
  real_t photon_dot[2], e_dot[2], b_dot[2], neutrino_dot[3];
  const camb_vector_derivatives_t dot = {photon_dot, e_dot, b_dot,
					 neutrino_dot};
  camb_vector_matter_t matter_dot;
  camb_vector_initial_t initial;
  camb_vector_source_t source;

  if (camb_vector_initial(REAL_C(.3), REAL_C(.1), 0., REAL_C(.4), REAL_C(.8),
			  1., REAL_C(.03), &initial) ||
      real_fabs(initial.matter.baryon_velocity -
		.75 * initial.matter.photon_flux) > REAL_C(1e-14) ||
      real_fabs(REAL_C(.6) * initial.matter.photon_flux +
		REAL_C(.4) * initial.massless[0] - REAL_C(.00015)) >
	  REAL_C(1e-14) ||
      real_fabs(initial.massless[1] + REAL_C(.095)) > REAL_C(1e-14))
    return 1;
  if (camb_vector_rhs(REAL_C(.3), 10., REAL_C(.03), &bg, &matter, &hierarchy, 0,
		      &matter_dot, &dot, &source) ||
      real_fabs(matter_dot.shear + REAL_C(.09333333333333333)) >
	  REAL_C(1e-14) ||
      real_fabs(source.polter - REAL_C(.016)) > REAL_C(1e-14) ||
      real_fabs(photon_dot[0] - REAL_C(.0304)) > REAL_C(1e-14) ||
      real_fabs(neutrino_dot[1] - REAL_C(.0392)) > REAL_C(1e-14) ||
      real_fabs(e_dot[0] + REAL_C(.0036666666666666667)) > REAL_C(1e-14) ||
      real_fabs(b_dot[0] + REAL_C(.006111111111111111)) > REAL_C(1e-14))
    return 1;
  if (camb_vector_rhs(REAL_C(.3), 10., REAL_C(.03), &bg, &matter, &hierarchy, 1,
		      &matter_dot, &dot, &source) ||
      real_fabs(source.polter - REAL_C(.032)) > REAL_C(1e-14) ||
      real_fabs(source.velocity_plus_shear - REAL_C(.3)) > REAL_C(1e-14))
    return 1;

  /* At x=0, j_2/x vanishes and (j_2'/x,j_2/x^2) tend to (2/15,1/15). */
  late_point_t axis[2] = {{.eta = 1.}, {.eta = 3.}};
  thermo_point_t thermo[2] = {{0}, {.visibility_mpc_inv = 1.}};
  cmb_history_t history = {.count = 2, .background = axis, .thermo = thermo};
  const camb_vector_source_t samples[] = {{0}, {.polter = REAL_C(.4)}};
  camb_vector_transfer_t out;

  if (camb_vector_transfer(2, 1., &history, samples, 2, &out) ||
      real_fabs(out.t - REAL_C(.2) * real_sqrt(REAL_C(6.) / 32.)) >
	  REAL_C(1e-14) ||
      real_fabs(out.e - REAL_C(.6) * real_sqrt(REAL_C(4.) / 32.)) >
	  REAL_C(1e-14) ||
      out.b != 0.)
    return 1;
  return 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(hierarchy_and_projection),
      TEST_CASE(integrated_vector),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
