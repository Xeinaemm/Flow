#include <cmb/cmb_projection.h>
#include <constants.h>
#include <helpers/real_io.h>
#include <helpers/test_cases.h>
#include <stdio.h>

static int limber_source(void) {
  late_point_t axis[] = {{.eta = 1.}, {.eta = 4.}, {.eta = 6.}, {.eta = 10.}};
  cmb_history_t history = {.count = 4, .background = axis};
  real_t weyl[] = {0., -2., -1., 0.};
  real_t exact, below, result;
  if (cmb_lensing_transfer(9, REAL_C(2.1), &history, 2., weyl, 4, &exact)) return 1;
  history.limber_phi_lmin = 10;
  /* At ell=10 the Limber distance is 5 Mpc. The source at eta=5
   * interpolates between 4*2/(8*6) and 2*4/(8*4). */
  real_t expected = .5 * (REAL_C(1.) / 6. + .25) * real_sqrt(real_acos(-1.) / 21.) / REAL_C(2.1);
  if (cmb_lensing_transfer(9, REAL_C(2.1), &history, 2., weyl, 4, &below) || below != exact ||
      cmb_lensing_transfer(10, REAL_C(2.1), &history, 2., weyl, 4, &result) ||
      real_fabs(result / expected - 1.) > REAL_C(1e-14) ||
      cmb_lensing_transfer(20, REAL_C(2.1), &history, 2., weyl, 4, &result) || result != 0.)
    return 1;
  /* Choose a radial mode for which chi=5 in both curvature signs. */
  for (int sign = -1; sign <= 1; sign += 2) {
    real_t angle = sign > 0 ? real_asin(REAL_C(10.5) / 21.) : real_asinh(REAL_C(10.5) / 21.);
    real_t inverse = angle / 5., q = 21. * inverse;
    real_t source = sign > 0 ? real_sin(8. * inverse) : real_sinh(8. * inverse);
    real_t a =
        sign > 0 ? real_sin(2. * inverse) / real_sin(6. * inverse) : real_sinh(2. * inverse) / real_sinh(6. * inverse);
    real_t jacobian = real_sqrt(1. - sign * REAL_C(100.) / 441.);
    real_t curved = .5 * (4. * a + 2.) * inverse / source * real_sqrt(real_acos(-1.) / (21. * jacobian)) / q;
    if (cmb_lensing_transfer_curved(10, q, sign * inverse * inverse, &history, 2., weyl, 4, &result) ||
        real_fabs(result / curved - 1.) > REAL_C(1e-13))
      return 1;
  }
  return 0;
}

static int temperature_sources(void) {
  const cmb_cosmology_t cosmology = {.hubble = REAL_C(67.4),
                                     .omega_b = REAL_C(.0224),
                                     .omega_c = REAL_C(.12),
                                     .tau = REAL_C(.054),
                                     .sum_mnu = REAL_C(.06),
                                     .neff = REAL_C(3.046),
                                     .helium_y = REAL_C(.245),
                                     .temperature = REAL_C(2.7255),
                                     .accuracy = 1.};
  const real_t k[] = {REAL_C(.1), REAL_C(.2), REAL_C(.4)};
  const transfer_power_t powers[] = {
      {REAL_C(2e-9), REAL_C(1e-10), REAL_C(1e-9), REAL_C(1e-10)},
      {REAL_C(2e-9), REAL_C(1e-10), REAL_C(1e-9), REAL_C(1e-10)},
      {REAL_C(2e-9), REAL_C(1e-10), REAL_C(1e-9), REAL_C(1e-10)},
  };
  late_point_t background[] = {{.eta = 0.}, {.eta = 2.}};
  thermo_point_t thermo[] = {
      {.visibility_mpc_inv = 1., .transmission = .5},
      {.visibility_mpc_inv = 1., .transmission = 1.},
  };
  cmb_history_t history = {.count = 2, .background = background, .thermo = thermo};
  scalar_temperature_terms_t terms[6] = {
      [1].quadrupole = -.5,
      [3].quadrupole = -.5,
      [5].quadrupole = -.5,
  };
  real_t value, j, temperature = cosmology.temperature * 1e6;
  real_t expected = 4. * real_acos(-1.) * REAL_C(1e-9) * REAL_C(.01) * real_log(4.) * temperature * temperature;
  scalar_tt_t pair;

  /* At the observer j_2 = j'_2 = 0 and j''_2 = 2/15. */
  if (cmb_temperature_transfer(2, 1., &history, terms, 2, &value) || real_fabs(value - REAL_C(.1)) > REAL_C(1e-14))
    return 1;
  if (cmb_temperature_tt(&cosmology, 2, &history, k, powers, 3, terms, &pair) ||
      real_fabs(pair.gr_tt / expected - 1.) > REAL_C(1e-13) || real_fabs(pair.lqc_tt / expected - 2.) > REAL_C(1e-13))
    return 1;
  terms[0].integrated_potential = 2.;
  terms[1].quadrupole = 0.;
  if (cmb_temperature_transfer(2, 1., &history, terms, 2, &value) || cmb_spherical_bessel(2, 2., &j) ||
      real_fabs(value - j) > REAL_C(1e-14))
    return 1;
  return 0;
}

static int lensing_source(void) {
  enum { count = 1025 };
  const real_t source_time = REAL_C(2.003), today = 10., k = REAL_C(1e-5);
  const real_t distance = today - source_time, cut = REAL_C(.1);
  late_point_t axis[count] = {{0}};
  real_t weyl[count], projection;
  cmb_history_t history = {.background = axis, .count = count};

  for (size_t i = 0; i < count; ++i) {
    axis[i].eta = today * i / (count - 1);
    weyl[i] = -.5;
  }
  /* With constant Weyl and j_2(x) ~ x^2/15, the kernel reduces
   * to k^2 chi(1-chi/distance)/15 between cut and distance.
   */
  real_t expected = (k * k / 15.) * (distance * distance / 6. - cut * cut / 2. + cut * cut * cut / (3. * distance));

  if (cmb_lensing_transfer(2, k, &history, source_time, weyl, count, &projection) ||
      real_fabs(projection / expected - 1.) > REAL_C(4e-6))
    return 1;
  /* Independent hyperspherical quadrature with constant Weyl potential
   * and the observer cutoff at chi=0.1 Mpc.
   */
  if (cmb_lensing_transfer_curved(2, REAL_C(.3), REAL_C(.01), &history, 2., weyl, count, &projection) ||
      real_fabs(projection - REAL_C(.04699755350061834)) > REAL_C(2e-7) ||
      cmb_lensing_transfer_curved(2, .5, -REAL_C(.01), &history, 2., weyl, count, &projection) ||
      real_fabs(projection - REAL_C(.12238142818458829)) > REAL_C(2e-7))
    return 1;
  return 0;
}

static int curved_radial_functions(void) {
  /* Independent high-precision hypergeometric form used as the reference. */
  static const struct {
    int curvature;
    unsigned ell;
    real_t nu, chi, expected;
  } cases[] = {
      {-1, 2, 5., REAL_C(.3), REAL_C(.135982496159166105)},
      {-1, 7, 5., 2., -REAL_C(.0261515885452090431)},
      {-1, 50, REAL_C(2.1), REAL_C(.6), REAL_C(1.39101623446196372e-27)},
      {1, 7, 8., REAL_C(.2), REAL_C(2.43647247369836366e-6)},
      {1, 5, 8., REAL_C(2.1), REAL_C(.179687360508686741)},
      {1, 5, 21., REAL_C(.9), -REAL_C(.0506443914279113964)},
      {1, 14, 21., REAL_C(.2), REAL_C(1.73103494751797152e-8)},
      {1, 100, 128., REAL_C(1.3), -REAL_C(.00875753180744637301)},
  };
  real_t radial, flat;
  for (size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    const real_t difference_step = REAL_C(1e-12), slope_tolerance = REAL_C(5e-17);
    real_t phi, slope, left, right;
    if (cmb_hyperspherical_bessel(cases[i].ell, cases[i].curvature, cases[i].nu, cases[i].chi, &radial) ||
        real_fabs(radial / cases[i].expected - 1.) > REAL_C(1e-10) ||
        cmb_hyperspherical_derivative(cases[i].ell, cases[i].curvature, cases[i].nu, cases[i].chi, &phi, &slope) ||
        phi != radial ||
        cmb_hyperspherical_bessel(cases[i].ell, cases[i].curvature, cases[i].nu, cases[i].chi - difference_step,
                                  &left) ||
        cmb_hyperspherical_bessel(cases[i].ell, cases[i].curvature, cases[i].nu, cases[i].chi + difference_step,
                                  &right) ||
        real_fabs((right - left) / (2. * difference_step * slope) - 1.) > slope_tolerance)
      return 1;
  }
  real_t slope;
  if (cmb_hyperspherical_derivative(2, 1, 3., data.math.pi, &radial, &slope) || radial || slope ||
      cmb_hyperspherical_derivative(2, -1, 3., 0., &radial, &slope) || radial || slope ||
      !cmb_hyperspherical_derivative(1, 1, 3., 1., &radial, &slope) ||
      !cmb_hyperspherical_derivative(2, 1, 3., 1., &radial, &radial) ||
      cmb_hyperspherical_bessel(2, 1, 2., REAL_C(.1), &radial) == 0 ||
      cmb_hyperspherical_bessel(0, -1, 5., 0., &radial) || radial != 1. ||
      cmb_hyperspherical_bessel(5, -1, 1e6, REAL_C(3e-6), &radial) || cmb_spherical_bessel(5, 3., &flat) ||
      real_fabs(radial / flat - 1.) > REAL_C(1e-10))
    return 1;
  return 0;
}
static int curved_source_projection(void) {
  enum { count = 4097 };
  real_t eta[count], source[count], result;
  real_t pi = real_acos(-1.);
  real_t today = 10. * pi;

  for (size_t i = 0; i < count; ++i) {
    eta[i] = today * ((real_t)i / (count - 1));
    source[i] = 1.;
  }
  /* For nu=3, ell=2 the closed radial function is sqrt(40)/15 sin^2(chi). */
  real_t expected = real_sqrt(40.) / 15. * today / 2.;
  if (cmb_project_source_curved(2, REAL_C(.3), REAL_C(.01), today, eta, source, count, &result) ||
      real_fabs(result / expected - 1.) > REAL_C(1e-13))
    return 1;
  real_t saved = result;
  if (!cmb_project_source_curved(2, REAL_C(.31), REAL_C(.01), today, eta, source, count, &result) || result != saved)
    return 1;

  today = 10.;
  for (size_t i = 0; i < count; ++i) eta[i] = today * ((real_t)i / (count - 1));
  /* Independent quadrature of sin(0.5 chi)/(5 sinh(0.1 chi)). */
  if (cmb_project_source_curved(0, .5, -REAL_C(.01), today, eta, source, count, &result) ||
      real_fabs(result - REAL_C(3.1262537842687737)) > REAL_C(2e-7))
    return 1;
  return 0;
}
static int bessel_projection(void) {
  static const struct {
    unsigned ell;
    real_t x, expected;
  } reference[] = {
      {0, 0., 1.},
      {1, 0., 0.},
      {2, REAL_C(.49), REAL_C(.015733976546340955)},
      {20, 19., REAL_C(.02523614941563504)},
      {32, REAL_C(3.141592653589793), REAL_C(1.0317527082756382e-30)},
      {100, 50., REAL_C(1.0190122629310622e-22)},
      {100, 100., REAL_C(.010880477011438348)},
      {2500, 2499., REAL_C(.0007427998836896923)},
      {2500, 2600., REAL_C(.00023034980511248701)},
  };
  real_t eta[1025], source[1025], value;
  size_t count = sizeof eta / sizeof eta[0];

  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    real_t expected = reference[i].expected;

    if (cmb_spherical_bessel(reference[i].ell, reference[i].x, &value) ||
        real_fabs(value - expected) > REAL_C(2e-11) * real_fabs(expected)) {
      fprintf(stderr,
              "Spherical Bessel reference failed at ell=%u, "
              "x=%s\n",
              reference[i].ell, REAL_TEXT(reference[i].x));
      return 1;
    }
  }
  for (size_t i = 0; i < count; ++i) {
    eta[i] = REAL_C(2.) * i / (count - 1);
    source[i] = 2. - eta[i];
  }
  if (cmb_project_source(0, 1., 2., eta, source, count, &value) ||
      real_fabs(value - (1. - real_cos(2.))) > REAL_C(5e-7))
    return 1;
  {
    const cmb_cosmology_t cosmology = {.hubble = REAL_C(67.4),
                                       .omega_b = REAL_C(.0224),
                                       .omega_c = REAL_C(.12),
                                       .tau = REAL_C(.054),
                                       .sum_mnu = REAL_C(.06),
                                       .neff = REAL_C(3.046),
                                       .helium_y = REAL_C(.245),
                                       .temperature = REAL_C(2.7255),
                                       .accuracy = 1.};
    const real_t times[] = {0., 1., 2.}, k[] = {REAL_C(.1), REAL_C(.2), REAL_C(.4)};
    const real_t sources[] = {1., 1., 1., 1., 1., 1., 1., 1., 1.};
    const transfer_power_t powers[] = {
        {REAL_C(2e-9), REAL_C(1e-10), REAL_C(1e-9), REAL_C(1e-10)},
        {REAL_C(2e-9), REAL_C(1e-10), REAL_C(1e-9), REAL_C(1e-10)},
        {REAL_C(2e-9), REAL_C(1e-10), REAL_C(1e-9), REAL_C(1e-10)},
    };
    scalar_tt_t pair;

    if (cmb_scalar_tt(&cosmology, 2, times, 3, k, powers, 3, sources, &pair) || !(pair.gr_tt > 0.) ||
        real_fabs(pair.lqc_tt / pair.gr_tt - 2.) > REAL_C(1e-13))
      return 1;
  }
  eta[1] = eta[0];
  if (!cmb_project_source(0, 1., 2., eta, source, count, &value)) return 1;
  puts("Pure-C spherical Bessel and scalar projection checks passed");
  return 0;
}

static int curved_polarization(void) {
  late_point_t axis[] = {{.eta = 0.}, {.eta = 3.}, {.eta = 8.}};
  thermo_point_t thermo[] = {{.visibility_mpc_inv = 1.}, {.visibility_mpc_inv = 1.}, {.visibility_mpc_inv = 1.}};
  const real_t polter[] = {1., 1., 1.};
  const cmb_history_t history = {.count = 3, .background = axis, .thermo = thermo};
  real_t result;
  /* At nu=3 and ell=2 the ratio Phi_2/(k f_K)^2 is constant,
   * including its finite observer limit.
   */
  real_t expected = (REAL_C(15.) / 8.) * real_sqrt(24.) * real_sqrt(40.) / 15.;
  if (cmb_polarization_transfer_curved(2, REAL_C(.3), REAL_C(.01), &history, polter, 3, &result) ||
      real_fabs(result / expected - 1.) > REAL_C(1e-13))
    return 1;
  return 0;
}
static int curved_temperature(void) {
  late_point_t axis[] = {{.eta = 0.}, {.eta = 3.}, {.eta = 8.}};
  thermo_point_t thermo[] = {{.visibility_mpc_inv = 1.}, {.visibility_mpc_inv = 1.}, {.visibility_mpc_inv = 1.}};
  const scalar_temperature_terms_t source[] = {
      {.monopole = 1., .dipole = REAL_C(.3), .quadrupole = -REAL_C(.4)},
      {.monopole = 1., .dipole = REAL_C(.3), .quadrupole = -REAL_C(.4)},
      {.monopole = 1., .dipole = REAL_C(.3), .quadrupole = -REAL_C(.4)},
  };
  const cmb_history_t history = {.count = 3, .background = axis, .thermo = thermo};
  const real_t weights[] = {1.5, 4., 2.5};
  real_t expected = 0., result;

  /* Differentiate the closed ell=2, nu=3 solution A sin^2(chi). */
  for (size_t i = 0; i < 3; ++i) {
    real_t chi = REAL_C(.1) * (8. - axis[i].eta), amplitude = real_sqrt(40.) / 15.;
    real_t radial = amplitude * real_sin(chi) * real_sin(chi);
    real_t first = amplitude * real_sin(2. * chi) / real_sqrt(8.);
    real_t second = amplitude * real_cos(2. * chi) / 4.;
    expected += weights[i] * (radial - REAL_C(.3) * first + REAL_C(.2) * (radial + 3. * second));
  }
  if (cmb_temperature_transfer_curved(2, REAL_C(.3), REAL_C(.01), &history, source, 3, &result) ||
      real_fabs(result - expected) > REAL_C(1e-13))
    return 1;
  return 0;
}
int main(int argc, char** argv) {
  const test_case_t cases[] = {
      TEST_CASE(bessel_projection),   TEST_CASE(curved_radial_functions), TEST_CASE(curved_source_projection),
      TEST_CASE(temperature_sources), TEST_CASE(lensing_source),          TEST_CASE(curved_polarization),
      TEST_CASE(curved_temperature),  TEST_CASE(limber_source),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
