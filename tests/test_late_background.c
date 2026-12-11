#include <flow_real_io.h>
#include "test_cases.h"
#include <late_background.h>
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
static real_t relative(real_t x, real_t y)
{
  return real_fabs(x - y) / real_fabs(y);
}
static int cpl_background(void)
{
  const late_cosmology_t model = {REAL_C(67.4),	  REAL_C(.0224), REAL_C(.12),
				  REAL_C(2.7255), REAL_C(3.046), 0.};
  const real_t a[] = {REAL_C(.1), .5, 1.};
  late_summary_t summary, reference;
  late_point_t dynamic[3], lcdm[3];

  if (camb_late_background_cpl(&model, -REAL_C(.9), REAL_C(.2), a, 3, &summary,
			       dynamic) ||
      late_background(&model, sizeof model, a, 3, &reference, sizeof reference,
		      lcdm, sizeof *lcdm))
    return 1;
  for (size_t i = 0; i < 3; ++i) {
    const late_point_t *p = dynamic + i;
    real_t dark = reference.omega_lambda * real_pow(a[i], -REAL_C(.9)) *
		  real_exp(-REAL_C(.6) * (1. - a[i]));
    real_t hubble =
	100. * real_sqrt(p->rho_gamma + p->rho_b + p->rho_c + p->rho_nu + dark);

    if (real_fabs(p->rho_lambda / dark - 1.) > REAL_C(1e-14) ||
	real_fabs(p->hubble / hubble - 1.) > REAL_C(1e-14))
      return 1;
  }
  if (!(dynamic[0].chi < lcdm[0].chi) ||
      camb_late_background_cpl(&model, -1., 0., a, 3, &summary, dynamic) ||
      dynamic[0].chi != lcdm[0].chi || dynamic[2].hubble != lcdm[2].hubble)
    return 1;
  return 0;
}

static int flat_background(void)
{
  real_t err, terr, merr;
  CHECK(!late_check(&err, &terr, &merr));
  CHECK(err < REAL_C(1e-11));
  CHECK(terr < REAL_C(1e-9));
  CHECK(merr < REAL_C(2e-9));
  enum { N = 101 };
  real_t a[N], xe[N], tb[N];
  late_point_t p[N];
  thermo_point_t th[N];
  late_summary_t s;
  late_cosmology_t c = {REAL_C(67.4),	REAL_C(.0224), REAL_C(.12),
			REAL_C(2.7255), REAL_C(3.046), REAL_C(.06)};
  for (int i = 0; i < N; ++i) {
    a[i] = real_pow(10., -10. + REAL_C(.1) * i);
    xe[i] = REAL_C(1.) / (1. + real_pow(a[i] / REAL_C(.001), 8));
    tb[i] = c.temperature / a[i];
  }
  a[N - 1] = 1.;
  CHECK(!late_background(&c, sizeof c, a, N, &s, sizeof s, p, sizeof *p));
  CHECK(relative(p[N - 1].hubble, c.hubble) < REAL_C(1e-14));
  CHECK(s.omega_lambda > 0.);
  CHECK(s.omega_gamma > REAL_C(2.47e-5) && s.omega_gamma < REAL_C(2.48e-5));
  CHECK(p[N - 1].age_gyr > REAL_C(13.7) && p[N - 1].age_gyr < REAL_C(13.9));
  CHECK(p[N - 1].eta > 14000 && p[N - 1].eta < 14300);
  CHECK(p[N - 1].chi == 0. && p[N - 1].angular_distance == 0.);
  CHECK(relative(p[0].p_nu / p[0].rho_nu, REAL_C(1.) / 3.) < REAL_C(1e-12));
  for (int i = 1; i < N; ++i) {
    CHECK(p[i].eta > p[i - 1].eta);
    CHECK(p[i].age_gyr > p[i - 1].age_gyr);
    CHECK(p[i].sound_horizon > p[i - 1].sound_horizon);
    CHECK(p[i].chi < p[i - 1].chi);
    CHECK(p[i].p_nu >= 0. &&
	  p[i].p_nu <= p[i].rho_nu / 3. * (1. + REAL_C(1e-14)));
  }
  CHECK(!late_thermodynamics(&c, sizeof c, REAL_C(.245), a, xe, tb, N, th,
			     sizeof *th));
  CHECK(th[N - 1].tau == 0. && th[N - 1].transmission == 1.);
  CHECK(th[0].transmission == 0.);
  for (int i = 1; i < N; ++i) {
    CHECK(th[i].tau <= th[i - 1].tau);
    CHECK(th[i].transmission >= th[i - 1].transmission);
    CHECK(th[i].visibility_mpc_inv >= 0.);
  }
  real_t fine = p[N - 1].eta;
  real_t coarse[3] = {REAL_C(1e-10), REAL_C(.001), 1.};
  late_point_t small[3];
  CHECK(!late_background(&c, sizeof c, coarse, 3, &s, sizeof s, small,
			 sizeof *small));
  CHECK(relative(small[2].eta, fine) < REAL_C(1e-12));
  a[1] = a[0];
  CHECK(late_background(&c, sizeof c, a, N, &s, sizeof s, p, sizeof *p));
  CHECK(late_thermodynamics(&c, sizeof c, REAL_C(.245), a, xe, tb, N, th,
			    sizeof *th));
  a[1] = real_pow(10., -REAL_C(9.9));
  a[N - 1] = REAL_C(.9);
  CHECK(late_background(&c, sizeof c, a, N, &s, sizeof s, p, sizeof *p));
  a[N - 1] = 1.;
  CHECK(late_background(&c, sizeof c - 1, a, N, &s, sizeof s, p, sizeof *p));
  CHECK(late_background(&c, sizeof c, a, N, &s, sizeof s, p, sizeof *p - 1));
  xe[20] = 2.;
  CHECK(late_thermodynamics(&c, sizeof c, REAL_C(.245), a, xe, tb, N, th,
			    sizeof *th));
  xe[20] = 1.;
  tb[20] = 0.;
  CHECK(late_thermodynamics(&c, sizeof c, REAL_C(.245), a, xe, tb, N, th,
			    sizeof *th));
  tb[20] = 1.;
  CHECK(late_thermodynamics(&c, sizeof c, REAL_C(.9), a, xe, tb, N, th,
			    sizeof *th));
  c.neff = .5;
  CHECK(late_background(&c, sizeof c, a, N, &s, sizeof s, p, sizeof *p));
  c.neff = REAL_C(3.046);
  c.omega_c = 1.;
  CHECK(late_background(&c, sizeof c, a, N, &s, sizeof s, p, sizeof *p));
  printf("Late background C: %u checks passed; analytic %s, "
	 "thermodynamic %s, massive reference %s\n",
	 count, REAL_TEXT(err), REAL_TEXT(terr), REAL_TEXT(merr));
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
