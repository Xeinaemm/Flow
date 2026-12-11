#include "test_cases.h"
#include <cmb/cmb_projection.h>
#include <math.h>
#include <stdio.h>

static int limber_source(void)
{
  late_point_t axis[] = {{.eta = 1.}, {.eta = 4.}, {.eta = 6.}, {.eta = 10.}};
  cmb_history_t history = {.count = 4, .background = axis};
  double weyl[] = {0., -2., -1., 0.};
  double exact, below, result;
  if (cmb_lensing_transfer(9, 2.1, &history, 2., weyl, 4, &exact))
    return 1;
  history.limber_phi_lmin = 10;
  /* At ell=10 the Limber distance is 5 Mpc. The source at eta=5
   * interpolates between 4*2/(8*6) and 2*4/(8*4). */
  double expected = .5 * (1. / 6. + .25) * sqrt(acos(-1.) / 21.) / 2.1;
  if (cmb_lensing_transfer(9, 2.1, &history, 2., weyl, 4, &below) ||
      below != exact ||
      cmb_lensing_transfer(10, 2.1, &history, 2., weyl, 4, &result) ||
      fabs(result / expected - 1.) > 1e-14 ||
      cmb_lensing_transfer(20, 2.1, &history, 2., weyl, 4, &result) ||
      result != 0.)
    return 1;
  /* Choose a radial mode for which chi=5 in both curvature signs. */
  for (int sign = -1; sign <= 1; sign += 2) {
    double angle = sign > 0 ? asin(10.5 / 21.) : asinh(10.5 / 21.);
    double inverse = angle / 5., q = 21. * inverse;
    double source = sign > 0 ? sin(8. * inverse) : sinh(8. * inverse);
    double a = sign > 0 ? sin(2. * inverse) / sin(6. * inverse)
			: sinh(2. * inverse) / sinh(6. * inverse);
    double jacobian = sqrt(1. - sign * 100. / 441.);
    double curved = .5 * (4. * a + 2.) * inverse / source *
		    sqrt(acos(-1.) / (21. * jacobian)) / q;
    if (cmb_lensing_transfer_curved(10, q, sign * inverse * inverse, &history,
				    2., weyl, 4, &result) ||
	fabs(result / curved - 1.) > 1e-13)
      return 1;
  }
  return 0;
}

static int temperature_sources(void)
{
  const cosmology_t cosmology = {67.4,	.0224, .120,   .054,  .06,
				 3.046, 0.,    2.1e-9, 2.7255};
  const double k[] = {.1, .2, .4};
  const transfer_power_t powers[] = {
      {2e-9, 1e-10, 1e-9, 1e-10},
      {2e-9, 1e-10, 1e-9, 1e-10},
      {2e-9, 1e-10, 1e-9, 1e-10},
  };
  late_point_t background[] = {{.eta = 0.}, {.eta = 2.}};
  thermo_point_t thermo[] = {
      {.visibility_mpc_inv = 1., .transmission = .5},
      {.visibility_mpc_inv = 1., .transmission = 1.},
  };
  cmb_history_t history = {
      .count = 2, .background = background, .thermo = thermo};
  scalar_temperature_terms_t terms[] = {
      {0}, {.quadrupole = -.5}, {0}, {.quadrupole = -.5},
      {0}, {.quadrupole = -.5},
  };
  double value, j, temperature = cosmology.temperature * 1e6;
  double expected =
      4. * acos(-1.) * 1e-9 * .01 * log(4.) * temperature * temperature;
  scalar_tt_t pair;

  /* At the observer j_2 = j'_2 = 0 and j''_2 = 2/15. */
  if (cmb_temperature_transfer(2, 1., &history, terms, 2, &value) ||
      fabs(value - .1) > 1e-14)
    return 1;
  if (cmb_temperature_tt(&cosmology, 2, &history, k, powers, 3, terms, &pair) ||
      fabs(pair.gr_tt / expected - 1.) > 1e-13 ||
      fabs(pair.lqc_tt / expected - 2.) > 1e-13)
    return 1;
  terms[0].integrated_potential = 2.;
  terms[1].quadrupole = 0.;
  if (cmb_temperature_transfer(2, 1., &history, terms, 2, &value) ||
      cmb_spherical_bessel(2, 2., &j) || fabs(value - j) > 1e-14)
    return 1;
  return 0;
}

static int lensing_source(void)
{
  enum { count = 1025 };
  const double source_time = 2.003, today = 10., k = 1e-5;
  const double distance = today - source_time, cut = .1;
  late_point_t axis[count] = {{0}};
  double weyl[count], projection;
  cmb_history_t history = {.background = axis, .count = count};

  for (size_t i = 0; i < count; ++i) {
    axis[i].eta = today * i / (count - 1);
    weyl[i] = -.5;
  }
  /* With constant Weyl and j_2(x) ~ x^2/15, the kernel reduces
	 * to k^2 chi(1-chi/distance)/15 between cut and distance.
	 */
  double expected = (k * k / 15.) * (distance * distance / 6. - cut * cut / 2. +
				     cut * cut * cut / (3. * distance));

  if (cmb_lensing_transfer(2, k, &history, source_time, weyl, count,
			   &projection) ||
      fabs(projection / expected - 1.) > 4e-6)
    return 1;
  /* Independent hyperspherical quadrature with constant Weyl potential
   * and the observer cutoff at chi=0.1 Mpc.
   */
  if (cmb_lensing_transfer_curved(2, .3, .01, &history, 2., weyl, count,
				  &projection) ||
      fabs(projection - .04699755350061834) > 2e-7 ||
      cmb_lensing_transfer_curved(2, .5, -.01, &history, 2., weyl, count,
				  &projection) ||
      fabs(projection - .12238142818458829) > 2e-7)
    return 1;
  return 0;
}

static int curved_radial_functions(void)
{
  /* Independent high-precision hypergeometric form used as the reference. */
  static const struct {
    int curvature;
    unsigned ell;
    double nu, chi, expected;
  } cases[] = {
      {-1, 2, 5., .3, .135982496159166105},
      {-1, 7, 5., 2., -.0261515885452090431},
      {-1, 50, 2.1, .6, 1.39101623446196372e-27},
      {1, 7, 8., .2, 2.43647247369836366e-6},
      {1, 5, 8., 2.1, .179687360508686741},
      {1, 5, 21., .9, -.0506443914279113964},
      {1, 14, 21., .2, 1.73103494751797152e-8},
      {1, 100, 128., 1.3, -.00875753180744637301},
  };
  double radial, flat;
  for (size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    if (cmb_hyperspherical_bessel(cases[i].ell, cases[i].curvature, cases[i].nu,
				  cases[i].chi, &radial) ||
	fabs(radial / cases[i].expected - 1.) > 1e-10)
      return 1;
  }
  if (cmb_hyperspherical_bessel(2, 1, 2., .1, &radial) == 0 ||
      cmb_hyperspherical_bessel(0, -1, 5., 0., &radial) || radial != 1. ||
      cmb_hyperspherical_bessel(5, -1, 1e6, 3e-6, &radial) ||
      cmb_spherical_bessel(5, 3., &flat) || fabs(radial / flat - 1.) > 1e-10)
    return 1;
  return 0;
}
static int curved_source_projection(void)
{
  enum { count = 4097 };
  double eta[count], source[count], result;
  double pi = acos(-1.);
  double today = 10. * pi;

  for (size_t i = 0; i < count; ++i) {
    eta[i] = today * ((double)i / (count - 1));
    source[i] = 1.;
  }
  /* For nu=3, ell=2 the closed radial function is sqrt(40)/15 sin^2(chi). */
  double expected = sqrt(40.) / 15. * today / 2.;
  if (cmb_project_source_curved(2, .3, .01, today, eta, source, count,
				&result) ||
      fabs(result / expected - 1.) > 1e-13)
    return 1;
  double saved = result;
  if (!cmb_project_source_curved(2, .31, .01, today, eta, source, count,
				 &result) ||
      result != saved)
    return 1;

  today = 10.;
  for (size_t i = 0; i < count; ++i)
    eta[i] = today * ((double)i / (count - 1));
  /* Independent quadrature of sin(0.5 chi)/(5 sinh(0.1 chi)). */
  if (cmb_project_source_curved(0, .5, -.01, today, eta, source, count,
				&result) ||
      fabs(result - 3.1262537842687737) > 2e-7)
    return 1;
  return 0;
}
static int bessel_projection(void)
{
  static const struct {
    unsigned ell;
    double x, expected;
  } reference[] = {
      {0, 0., 1.},
      {1, 0., 0.},
      {2, .49, .015733976546340955},
      {20, 19., .02523614941563504},
      {32, 3.141592653589793, 1.0317527082756382e-30},
      {100, 50., 1.0190122629310622e-22},
      {100, 100., .010880477011438348},
      {2500, 2499., .0007427998836896923},
      {2500, 2600., .00023034980511248701},
  };
  double eta[1025], source[1025], value;
  size_t count = sizeof eta / sizeof eta[0];

  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    double expected = reference[i].expected;

    if (cmb_spherical_bessel(reference[i].ell, reference[i].x, &value) ||
	fabs(value - expected) > 2e-11 * fabs(expected)) {
      fprintf(stderr,
	      "Spherical Bessel reference failed at ell=%u, "
	      "x=%g\n",
	      reference[i].ell, reference[i].x);
      return 1;
    }
  }
  for (size_t i = 0; i < count; ++i) {
    eta[i] = 2. * i / (count - 1);
    source[i] = 2. - eta[i];
  }
  if (cmb_project_source(0, 1., 2., eta, source, count, &value) ||
      fabs(value - (1. - cos(2.))) > 5e-7)
    return 1;
  {
    const cosmology_t cosmology = {67.4,  .0224, .120,	 .054,	.06,
				   3.046, 0.,	 2.1e-9, 2.7255};
    const double times[] = {0., 1., 2.}, k[] = {.1, .2, .4};
    const double sources[] = {1., 1., 1., 1., 1., 1., 1., 1., 1.};
    const transfer_power_t powers[] = {
	{2e-9, 1e-10, 1e-9, 1e-10},
	{2e-9, 1e-10, 1e-9, 1e-10},
	{2e-9, 1e-10, 1e-9, 1e-10},
    };
    scalar_tt_t pair;

    if (cmb_scalar_tt(&cosmology, 2, times, 3, k, powers, 3, sources, &pair) ||
	!(pair.gr_tt > 0.) || fabs(pair.lqc_tt / pair.gr_tt - 2.) > 1e-13)
      return 1;
  }
  eta[1] = eta[0];
  if (!cmb_project_source(0, 1., 2., eta, source, count, &value))
    return 1;
  puts("Pure-C spherical Bessel and scalar projection checks passed");
  return 0;
}

static int curved_polarization(void)
{
  late_point_t axis[] = {{.eta = 0.}, {.eta = 3.}, {.eta = 8.}};
  thermo_point_t thermo[] = {{.visibility_mpc_inv = 1.},
			     {.visibility_mpc_inv = 1.},
			     {.visibility_mpc_inv = 1.}};
  const double polter[] = {1., 1., 1.};
  const cmb_history_t history = {
      .count = 3, .background = axis, .thermo = thermo};
  double result;
  /* At nu=3 and ell=2 the ratio Phi_2/(k f_K)^2 is constant,
   * including its finite observer limit.
   */
  double expected = (15. / 8.) * sqrt(24.) * sqrt(40.) / 15.;
  if (cmb_polarization_transfer_curved(2, .3, .01, &history, polter, 3,
				       &result) ||
      fabs(result / expected - 1.) > 1e-13)
    return 1;
  return 0;
}
static int curved_temperature(void)
{
  late_point_t axis[] = {{.eta = 0.}, {.eta = 3.}, {.eta = 8.}};
  thermo_point_t thermo[] = {{.visibility_mpc_inv = 1.},
			     {.visibility_mpc_inv = 1.},
			     {.visibility_mpc_inv = 1.}};
  const scalar_temperature_terms_t source[] = {
      {.monopole = 1., .dipole = .3, .quadrupole = -.4},
      {.monopole = 1., .dipole = .3, .quadrupole = -.4},
      {.monopole = 1., .dipole = .3, .quadrupole = -.4},
  };
  const cmb_history_t history = {
      .count = 3, .background = axis, .thermo = thermo};
  const double weights[] = {1.5, 4., 2.5};
  double expected = 0., result;

  /* Differentiate the closed ell=2, nu=3 solution A sin^2(chi). */
  for (size_t i = 0; i < 3; ++i) {
    double chi = .1 * (8. - axis[i].eta), amplitude = sqrt(40.) / 15.;
    double radial = amplitude * sin(chi) * sin(chi);
    double first = amplitude * sin(2. * chi) / sqrt(8.);
    double second = amplitude * cos(2. * chi) / 4.;
    expected +=
	weights[i] * (radial - .3 * first + .2 * (radial + 3. * second));
  }
  if (cmb_temperature_transfer_curved(2, .3, .01, &history, source, 3,
				      &result) ||
      fabs(result - expected) > 1e-13)
    return 1;
  return 0;
}
int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(bessel_projection),	   TEST_CASE(curved_radial_functions),
      TEST_CASE(curved_source_projection), TEST_CASE(temperature_sources),
      TEST_CASE(lensing_source),	   TEST_CASE(curved_polarization),
      TEST_CASE(curved_temperature),	   TEST_CASE(limber_source),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
