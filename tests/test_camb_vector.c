#include "test_cases.h"
#include <camb/camb_vector.h>
#include <math.h>
#include <stdlib.h>

static int integrated_vector(void)
{
  /* CAMB 1.6.6 CTransVec, accuracy and lAccuracyBoost=2. Both solvers
	 * use massless neutrinos, zero magnetic stress and no reionization.
	 */
  static const struct {
    unsigned ell;
    double k, t, e, b;
  } reference[] = {
      {4, .00098976336834141645, .026781672654230555, -3.0645195188336707e-5,
       -1.1708007674909557e-4},
      {12, .0029848130934611106, -.0048978874130335007, 7.4459848360934426e-5,
       7.6168088034035838e-5},
      {19, .0080018393569382951, .0021100702635738792, 2.4150249932554674e-5,
       -4.8352308750675234e-5},
  };
  const cmb_cosmology_t model = {67.4,	.0224, .12,    0., 0.,
				 3.046, .245,  2.7255, 1.};
  const double k[] = {.001, .0015, .002};
  const int ells[] = {4};
  const camb_vector_power_t powers[] = {
      {2e-10, 1e-10}, {2e-10, 1e-10}, {2e-10, 1e-10}};
  cmb_history_t history = {0};
  camb_vector_source_t *samples = NULL;
  angular_result_t spectra;
  int rc = 1;

  if (cmb_history_build_early(&model, 4001, 1e-8, 800, &history))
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
	fabs(out.t / reference[i].t - 1.) > .004 ||
	fabs(out.e / reference[i].e - 1.) > .025 ||
	fabs(out.b / reference[i].b - 1.) > .025)
      goto out_free;
  }
  if (camb_vector_spectra(&model, &history, ells, 1, k, powers, 3, 1., 0., 1.,
			  &spectra) ||
      !(spectra.gr_cl.tt > 0.) || !(spectra.gr_cl.ee > 0.) ||
      !(spectra.gr_cl.bb > 0.) || spectra.gr_cl.te == 0. ||
      fabs(spectra.lqc_cl.tt / spectra.gr_cl.tt - 2.) > 1e-13 ||
      fabs(spectra.lqc_cl.ee / spectra.gr_cl.ee - 2.) > 1e-13 ||
      fabs(spectra.lqc_cl.bb / spectra.gr_cl.bb - 2.) > 1e-13 ||
      fabs(spectra.lqc_cl.te / spectra.gr_cl.te - 2.) > 1e-13)
    goto out_free;
  rc = 0;
out_free:
  free(samples);
  cmb_history_release(&history);
  return rc;
}

static int hierarchy_and_projection(void)
{
  const camb_vector_background_t bg = {.2, .5, .08, .04, .02, .02};
  const camb_vector_matter_t matter = {.2, .1, .1};
  const double photon[] = {.04, .01}, e[] = {.02, .03}, b[] = {.01, -.01};
  const double massless[] = {.08, .06, .015};
  const camb_vector_hierarchy_t hierarchy = {photon, e, b, massless, 2, 2, 3};
  double photon_dot[2], e_dot[2], b_dot[2], neutrino_dot[3];
  const camb_vector_derivatives_t dot = {photon_dot, e_dot, b_dot,
					 neutrino_dot};
  camb_vector_matter_t matter_dot;
  camb_vector_initial_t initial;
  camb_vector_source_t source;

  if (camb_vector_initial(.3, .1, 0., .4, .8, 1., .03, &initial) ||
      fabs(initial.matter.baryon_velocity - .75 * initial.matter.photon_flux) >
	  1e-14 ||
      fabs(.6 * initial.matter.photon_flux + .4 * initial.massless[0] -
	   .00015) > 1e-14 ||
      fabs(initial.massless[1] + .095) > 1e-14)
    return 1;
  if (camb_vector_rhs(.3, 10., .03, &bg, &matter, &hierarchy, 0, &matter_dot,
		      &dot, &source) ||
      fabs(matter_dot.shear + .09333333333333333) > 1e-14 ||
      fabs(source.polter - .016) > 1e-14 ||
      fabs(photon_dot[0] - .0304) > 1e-14 ||
      fabs(neutrino_dot[1] - .0392) > 1e-14 ||
      fabs(e_dot[0] + .0036666666666666667) > 1e-14 ||
      fabs(b_dot[0] + .006111111111111111) > 1e-14)
    return 1;
  if (camb_vector_rhs(.3, 10., .03, &bg, &matter, &hierarchy, 1, &matter_dot,
		      &dot, &source) ||
      fabs(source.polter - .032) > 1e-14 ||
      fabs(source.velocity_plus_shear - .3) > 1e-14)
    return 1;

  /* At x=0, j_2/x vanishes and (j_2'/x,j_2/x^2) tend to (2/15,1/15). */
  late_point_t axis[2] = {{.eta = 1.}, {.eta = 3.}};
  thermo_point_t thermo[2] = {{0}, {.visibility_mpc_inv = 1.}};
  cmb_history_t history = {.count = 2, .background = axis, .thermo = thermo};
  const camb_vector_source_t samples[] = {{0}, {.polter = .4}};
  camb_vector_transfer_t out;

  if (camb_vector_transfer(2, 1., &history, samples, 2, &out) ||
      fabs(out.t - .2 * sqrt(6. / 32.)) > 1e-14 ||
      fabs(out.e - .6 * sqrt(4. / 32.)) > 1e-14 || out.b != 0.)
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
