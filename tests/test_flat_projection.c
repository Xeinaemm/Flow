#include <flow_real_io.h>
#include "test_cases.h"
#include <camb/camb_flat_projection.h>
#include <equations.h>

static int nested_grid(void)
{
  enum { coarse_count = 129, fine_count = 2 * coarse_count - 1 };
  const real_t distance = 13880.;
  const cmb_projection_policy_t *grid = &policy_constants.cmb_projection;
  real_t low = grid->k_min_mpc_inv, high = grid->k_max_mpc_inv;
  real_t coarse[coarse_count], fine[fine_count];
  int lmax = (int)grid->lens_lmax;
  if (camb_acoustic_grid(low, high, coarse_count, distance, lmax, coarse) ||
      camb_acoustic_grid(low, high, fine_count, distance, lmax, fine) ||
      fine[0] != low || fine[fine_count - 1] != high)
    return 1;
  for (size_t i = 0; i < coarse_count; ++i)
    if (coarse[i] != fine[2 * i])
      return 1;
  for (size_t i = 1; i < fine_count; ++i)
    if (!(fine[i] > fine[i - 1]))
      return 1;
  return !camb_acoustic_grid(low, low, fine_count, distance, lmax, fine) ||
	 !camb_acoustic_grid(low, high, fine_count, 0., lmax, fine) ||
	 !camb_acoustic_grid(low, high, 1, distance, lmax, fine) ||
	 !camb_acoustic_grid(low, real_nextafter(low, high), fine_count,
			     distance, lmax, fine);
}

/* Check the adjacent-order evaluation independently with j_(ell-1)
 * and the spherical Bessel differential equation. Include an anchor
 * near a zero of j0, a turning point and a downward rescaling. */
static int adjacent_orders(void)
{
  const struct {
    unsigned ell;
    real_t x;
  } cases[] = {{2, .125},     {2, .5},	    {2, pi},  {3, 5.},
	       {12, 12.},     {17, 17.25},  {90, 2.}, {183, 160.},
	       {1000, 1000.}, {2508, 3200.}};
  const real_t tolerance = 2048. * REAL_EPSILON;
  for (size_t i = 0; i < sizeof cases / sizeof *cases; ++i) {
    real_t j, dj, ddj, lower;
    unsigned ell = cases[i].ell;
    real_t x = cases[i].x;
    if (cmb_bessel_derivatives(ell, x, &j, &dj, &ddj) ||
	cmb_spherical_bessel(ell - 1, x, &lower))
      return 1;
    real_t slope = lower - (ell + REAL_C(1.)) * j / x;
    real_t curvature =
	(ell * (ell + REAL_C(1.)) / (x * x) - 1.) * j - REAL_C(2.) * slope / x;
    real_t scale = real_fabs(lower) + real_fabs(j) + real_fabs(curvature);
    if (!(real_fabs(dj - slope) <= tolerance * scale &&
	  real_fabs(ddj - curvature) <= tolerance * scale)) {
      fprintf(stderr, "Bessel derivatives at ell=%u x=%s\n", ell, REAL_TEXT(x));
      return 1;
    }
  }
  return 0;
}

/* k eta_0 = 4000 is above the direct low-ell cutoff at unit boost
 * and below it at double boost. Keep the sources near the observer
 * so that the time window contains all their nonzero terms. */
static int bessel_cutoff(void)
{
  enum { ell = 2, sample_count = 5 };
  const real_t scattering = 10., k = 4., tolerance = REAL_C(1.e-12);
  late_point_t axis[sample_count] = {{.eta = 1.},
				     {.eta = 998.},
				     {.eta = 999.},
				     {.eta = 999.5},
				     {.eta = 1000.}};
  thermo_point_t gas[sample_count] = {[2] = {.visibility_mpc_inv = 1.}};
  const scalar_temperature_terms_t source[sample_count] = {
      [2] = {.monopole = 1., .dipole = .25}};
  const real_t polter[sample_count] = {[2] = .5};
  const real_t weyl[sample_count] = {[2] = -REAL_C(.2), [3] = -REAL_C(.1)};
  cmb_history_t history = {.count = sample_count,
			   .background = axis,
			   .thermo = gas,
			   .limber_phi_lmin = equation_cmb_limber_start(1.),
			   .bessel_integral_boost = 1.};
  camb_mode_transfer_t node = {0};
  camb_matter_amplitude_t lens = {0};
  real_t limber, exact, t, e;
  cmb_history_t approximate = history;
  approximate.limber_phi_lmin = ell;
  if (cmb_lensing_transfer(ell, k, &approximate, scattering, weyl, sample_count,
			   &limber) ||
      cmb_lensing_transfer(ell, k, &history, scattering, weyl, sample_count,
			   &exact) ||
      cmb_temperature_transfer(ell, k, &history, source, sample_count, &t) ||
      cmb_polarization_transfer(ell, k, &history, polter, sample_count, &e) ||
      !(real_fabs(limber - exact) > tolerance && real_fabs(t) > tolerance &&
	real_fabs(e) > tolerance))
    return 1;
  if (camb_project_flat_band(&history, k, source, polter, weyl, scattering, ell,
			     &node, &lens, 1, 0) ||
      node.t != 0. || node.e != 0. || lens.lqc != limber)
    return 1;
  history.bessel_integral_boost = 2.;
  if (camb_project_flat_band(&history, k, source, polter, weyl, scattering, ell,
			     &node, &lens, 1, 1))
    return 1;
  return !(real_fabs(node.t - t) < tolerance &&
	   real_fabs(node.e - e) < tolerance &&
	   real_fabs(lens.gr - exact) < tolerance);
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {TEST_CASE(nested_grid),
			       TEST_CASE(adjacent_orders),
			       TEST_CASE(bessel_cutoff)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
