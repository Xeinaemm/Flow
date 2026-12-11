#include "test_cases.h"
#include <camb/camb_lensing.h>
#include <math.h>
#include <stdio.h>

enum { input_max = 80, output_max = 40 };

static void unlensed_input(angular_power_t input[input_max + 1])
{
  for (int ell = 2; ell <= input_max; ++ell) {
    double y = ell * (ell + 1.);

    input[ell] = (angular_power_t){100. / y, 10. / y, 0., -15. / y};
  }
}

static int zero_potential(void)
{
  angular_power_t input[input_max + 1] = {{0}};
  angular_power_t coarse[output_max + 1];
  double phi[input_max + 1] = {0};
  unlensed_input(input);
  if (camb_lens_scalar(input, phi, input_max, output_max, 0, coarse))
    return 1;
  for (int ell = 2; ell <= output_max; ++ell)
    if (coarse[ell].tt != input[ell].tt || coarse[ell].ee != input[ell].ee ||
	coarse[ell].te != input[ell].te || coarse[ell].bb != 0.)
      return 1;
  return 0;
}
static int quadrature_reference(void)
{
  /* CAMB 1.6.6 lensClsWithSpectrum, AccurateBB, 1024 theta points. */
  static const struct {
    int ell;
    angular_power_t power;
  } reference[] = {
      {3,
       {8.333354357570670, .8333337699234482, 2.929786729522664e-6,
	-1.2499962892882743}},
      {12,
       {.6410338350585528, .06410187997490376, 1.515076106465157e-6,
	-.09615173759707117}},
      {21,
       {.2164538327075797, .02164440809457716, 9.713525458141450e-7,
	-.03246619476370618}},
      {30,
       {.1075281086705471, .01075214243529702, 6.650686128886670e-7,
	-.01612807329758410}},
      {39,
       {.06410214502743947, .006409747683877298, 4.648580217854320e-7,
	-.009614610065838731}},
  };
  angular_power_t input[input_max + 1] = {{0}};
  angular_power_t coarse[output_max + 1], fine[output_max + 1];
  double phi[input_max + 1] = {0};
  unlensed_input(input);
  for (int ell = 2; ell <= input_max; ++ell) {
    double y = ell * (ell + 1.);

    phi[ell] = 2e-6 * exp(-ell / 40.) / (y * y);
  }
  if (camb_lens_scalar(input, phi, input_max, output_max, 512, coarse) ||
      camb_lens_scalar(input, phi, input_max, output_max, 1024, fine))
    return 1;
  for (int ell = 3; ell <= output_max; ++ell) {
    if (!(fine[ell].bb > 0.) ||
	fabs(coarse[ell].tt - fine[ell].tt) > 2e-7 * fine[ell].tt ||
	fabs(coarse[ell].bb - fine[ell].bb) > 5e-4 * fine[ell].bb) {
      fprintf(stderr, "Lensing quadrature failed at ell=%d\n", ell);
      return 1;
    }
  }
  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    angular_power_t have = fine[reference[i].ell];
    angular_power_t want = reference[i].power;

    if (fabs(have.tt / want.tt - 1.) > 1e-10 ||
	fabs(have.ee / want.ee - 1.) > 1e-10 ||
	fabs(have.bb / want.bb - 1.) > 1e-8 ||
	fabs(have.te / want.te - 1.) > 1e-10)
      return 1;
  }
  return 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(zero_potential),
      TEST_CASE(quadrature_reference),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
