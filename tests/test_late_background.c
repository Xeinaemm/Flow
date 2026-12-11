#include "test_cases.h"
#include <late_background.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
static unsigned count = 0;
#define CHECK(x)                                                               \
  do {                                                                         \
    ++count;                                                                   \
    if (!(x)) {                                                                \
      fprintf(stderr, "Late background failure line %d\n", __LINE__);          \
      return 1;                                                                \
    }                                                                          \
  } while (0)
static double relative(double x, double y) { return fabs(x - y) / fabs(y); }
static int cpl_background(void)
{
  const late_cosmology_t model = {67.4, .0224, .12, 2.7255, 3.046, 0.};
  const double a[] = {.1, .5, 1.};
  late_summary_t summary, reference;
  late_point_t dynamic[3], legacy[3];

  if (camb_late_background_cpl(&model, -.9, .2, a, 3, &summary, dynamic) ||
      late_background(&model, sizeof model, a, 3, &reference, sizeof reference,
		      legacy, sizeof *legacy))
    return 1;
  for (size_t i = 0; i < 3; ++i) {
    const late_point_t *p = dynamic + i;
    double dark =
	reference.omega_lambda * pow(a[i], -.9) * exp(-.6 * (1. - a[i]));
    double hubble =
	100. * sqrt(p->rho_gamma + p->rho_b + p->rho_c + p->rho_nu + dark);

    if (fabs(p->rho_lambda / dark - 1.) > 1e-14 ||
	fabs(p->hubble / hubble - 1.) > 1e-14)
      return 1;
  }
  if (!(dynamic[0].chi < legacy[0].chi) ||
      camb_late_background_cpl(&model, -1., 0., a, 3, &summary, dynamic) ||
      dynamic[0].chi != legacy[0].chi || dynamic[2].hubble != legacy[2].hubble)
    return 1;
  return 0;
}

static int flat_background(void)
{
  double err, terr, merr;
  CHECK(late_abi() == 1);
  CHECK(!late_check(&err, &terr, &merr));
  CHECK(err < 1e-11);
  CHECK(terr < 1e-9);
  CHECK(merr < 2e-9);
  enum { N = 101 };
  double a[N], xe[N], tb[N];
  late_point_t p[N];
  thermo_point_t th[N];
  late_summary_t s;
  late_cosmology_t c = {67.4, .0224, .12, 2.7255, 3.046, .06};
  for (int i = 0; i < N; ++i) {
    a[i] = pow(10., -10. + .1 * i);
    xe[i] = 1. / (1. + pow(a[i] / .001, 8));
    tb[i] = c.temperature / a[i];
  }
  a[N - 1] = 1.;
  CHECK(!late_background(&c, sizeof c, a, N, &s, sizeof s, p, sizeof *p));
  CHECK(relative(p[N - 1].hubble, c.hubble) < 1e-14);
  CHECK(s.omega_lambda > 0.);
  CHECK(s.omega_gamma > 2.47e-5 && s.omega_gamma < 2.48e-5);
  CHECK(p[N - 1].age_gyr > 13.7 && p[N - 1].age_gyr < 13.9);
  CHECK(p[N - 1].eta > 14000 && p[N - 1].eta < 14300);
  CHECK(p[N - 1].chi == 0. && p[N - 1].angular_distance == 0.);
  CHECK(relative(p[0].p_nu / p[0].rho_nu, 1. / 3.) < 1e-12);
  for (int i = 1; i < N; ++i) {
    CHECK(p[i].eta > p[i - 1].eta);
    CHECK(p[i].age_gyr > p[i - 1].age_gyr);
    CHECK(p[i].sound_horizon > p[i - 1].sound_horizon);
    CHECK(p[i].chi < p[i - 1].chi);
    CHECK(p[i].p_nu >= 0. && p[i].p_nu <= p[i].rho_nu / 3. * (1. + 1e-14));
  }
  CHECK(!late_thermodynamics(&c, sizeof c, .245, a, xe, tb, N, th, sizeof *th));
  CHECK(th[N - 1].tau == 0. && th[N - 1].transmission == 1.);
  CHECK(th[0].transmission == 0.);
  for (int i = 1; i < N; ++i) {
    CHECK(th[i].tau <= th[i - 1].tau);
    CHECK(th[i].transmission >= th[i - 1].transmission);
    CHECK(th[i].visibility_mpc_inv >= 0.);
  }
  double fine = p[N - 1].eta;
  double coarse[3] = {1e-10, .001, 1.};
  late_point_t small[3];
  CHECK(!late_background(&c, sizeof c, coarse, 3, &s, sizeof s, small,
			 sizeof *small));
  CHECK(relative(small[2].eta, fine) < 1e-12);
  cosmology_t t = {67.4, .0224, .12, .054, .06, 3.046, 0., 2.1e-9, 2.7255};
  late_cosmology_t copy;
  CHECK(!late_from_transfer(&t, sizeof t, &copy, sizeof copy));
  CHECK(copy.sum_mnu == c.sum_mnu && copy.neff == c.neff);
  t.curvature = .01;
  CHECK(late_from_transfer(&t, sizeof t, &copy, sizeof copy));
  a[1] = a[0];
  CHECK(late_background(&c, sizeof c, a, N, &s, sizeof s, p, sizeof *p));
  CHECK(late_thermodynamics(&c, sizeof c, .245, a, xe, tb, N, th, sizeof *th));
  a[1] = pow(10., -9.9);
  a[N - 1] = .9;
  CHECK(late_background(&c, sizeof c, a, N, &s, sizeof s, p, sizeof *p));
  a[N - 1] = 1.;
  CHECK(late_background(&c, sizeof c - 1, a, N, &s, sizeof s, p, sizeof *p));
  CHECK(late_background(&c, sizeof c, a, N, &s, sizeof s, p, sizeof *p - 1));
  xe[20] = 2.;
  CHECK(late_thermodynamics(&c, sizeof c, .245, a, xe, tb, N, th, sizeof *th));
  xe[20] = 1.;
  tb[20] = 0.;
  CHECK(late_thermodynamics(&c, sizeof c, .245, a, xe, tb, N, th, sizeof *th));
  tb[20] = 1.;
  CHECK(late_thermodynamics(&c, sizeof c, .9, a, xe, tb, N, th, sizeof *th));
  c.neff = .5;
  CHECK(late_background(&c, sizeof c, a, N, &s, sizeof s, p, sizeof *p));
  c.neff = 3.046;
  c.omega_c = 1.;
  CHECK(late_background(&c, sizeof c, a, N, &s, sizeof s, p, sizeof *p));
  printf("Late background C: %u checks passed; analytic %.17g, "
	 "thermodynamic %.17g, massive reference %.17g\n",
	 count, err, terr, merr);
  return 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(flat_background),
      TEST_CASE(cpl_background),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
