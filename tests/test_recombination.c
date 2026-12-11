#include "test_cases.h"
#include <math.h>
#include <recombination.h>
#include <saha.h>
#include <stdio.h>
#include <stdlib.h>

#define CHECK(condition)                                                       \
  do {                                                                         \
    if (!(condition)) {                                                        \
      fprintf(stderr, "Recombination test failed at %d: %s\n", __LINE__,       \
	      #condition);                                                     \
      goto out_free;                                                           \
    }                                                                          \
  } while (0)

static const double first_sample = 1e-4;

static int visibility(void)
{
  const late_cosmology_t c = {67.4, .0224, .12, 2.7255, 3.046, 0.};
  const double y = .245;
  const size_t count = 12001;
  thermo_point_t *history = calloc(count, sizeof *history);
  late_point_t *background = calloc(count, sizeof *background);
  double *a = calloc(count, sizeof *a);
  late_summary_t summary;
  saha_state_t saha;
  double integral = 0.;
  size_t peak = 0;
  int rc = 1;

  CHECK(history && background && a);
  for (size_t i = 0; i < count; ++i)
    a[i] = exp(log(first_sample) * (1. - (double)i / (count - 1)));
  a[0] = first_sample;
  a[count - 1] = 1.;
  CHECK(!late_background(&c, sizeof c, a, count, &summary, sizeof summary,
			 background, sizeof *background));
  CHECK(!recombination(&c, y, a, count, 2e-7, history));

  CHECK(!saha_equilibrium(c.temperature / a[0],
			  summary.hydrogen_density_factor_m3 * (1. - y) /
			      (a[0] * a[0] * a[0]),
			  y, &saha));
  CHECK(fabs(history[0].xe - saha.xe) < 1e-14);
  for (size_t i = 0; i < count; ++i) {
    const thermo_point_t *p = history + i;

    CHECK(p->xe > 0. && p->xe <= 1. + y / (2. * (1. - y)));
    CHECK(p->baryon_temperature > 0. &&
	  p->baryon_temperature <= c.temperature / a[i]);
    CHECK(p->tau >= 0. && p->visibility_mpc_inv >= 0.);
    if (!i)
      continue;
    CHECK(p->tau <= history[i - 1].tau);
    integral += .5 *
		(p->visibility_mpc_inv + history[i - 1].visibility_mpc_inv) *
		(background[i].eta - background[i - 1].eta);
    if (p->visibility_mpc_inv > history[peak].visibility_mpc_inv)
      peak = i;
  }
  CHECK(history[count - 1].tau == 0.);
  CHECK(history[count - 1].transmission == 1.);
  CHECK(fabs(integral - (1. - history[0].transmission)) < 1e-5);
  CHECK(fabs(1. / a[peak] - 1. - 1089.1) < 1.);
  rc = 0;
  puts("Recombination and visibility checks passed");
out_free:
  free(a);
  free(background);
  free(history);
  return rc;
}

static int ion_species(void)
{
  const late_cosmology_t c = {67.4, .0224, .12, 2.7255, 3.046, 0.};
  const double y = .245;
  const double f_he = y / (4. * (1. - y));
  const double fixed[] = {first_sample, 1. / 3001., 1. / 2501., 1. / 2201.,
			  1. / 2001.,	1. / 1801., 1. / 1501., 1. / 1101.,
			  1. / 801.,	1. / 101.,  1.};
  thermo_point_t sample[sizeof fixed / sizeof fixed[0]];
  thermo_point_t coarse[sizeof fixed / sizeof fixed[0]];
  recombination_species_t sample_ions[sizeof fixed / sizeof fixed[0]];
  CHECK(!recombination_with_species(
      &c, y, fixed, sizeof fixed / sizeof fixed[0], 1e-8, sample, sample_ions));
  CHECK(!recombination(&c, y, fixed, sizeof fixed / sizeof fixed[0], 5e-8,
		       coarse));
  for (size_t i = 0; i < sizeof sample / sizeof sample[0]; ++i) {
    CHECK(fabs(sample[i].xe / coarse[i].xe - 1.) < 1e-4);
    CHECK(fabs(sample[i].baryon_temperature / coarse[i].baryon_temperature -
	       1.) < 2e-5);
  }
  CHECK(sample_ions[2].he_ii > .8 && sample_ions[2].he_ii < 1.);
  CHECK(sample_ions[4].he_ii > .3 && sample_ions[4].he_ii < .6);
  CHECK(sample_ions[5].he_ii < .1);
  for (size_t i = 0; i < sizeof sample / sizeof sample[0]; ++i) {
    const recombination_species_t *ions = sample_ions + i;
    double charge = ions->h_ii + f_he * (ions->he_ii + 2. * ions->he_iii);

    CHECK(ions->h_ii >= 0. && ions->h_ii <= 1.);
    CHECK(ions->he_ii >= 0. && ions->he_iii >= 0.);
    CHECK(ions->he_ii + ions->he_iii <= 1. + 1e-14);
    CHECK(fabs(sample[i].xe - charge) < 1e-14);
  }
  CHECK(sample_ions[0].he_iii > .9);
  CHECK(f_he * sample_ions[sizeof fixed / sizeof fixed[0] - 1].he_ii <= 1e-10);

  CHECK(!recombination_with_species(&c, 0., fixed,
				    sizeof fixed / sizeof fixed[0], 1e-8,
				    sample, sample_ions));
  for (size_t i = 0; i < sizeof sample / sizeof sample[0]; ++i) {
    CHECK(sample_ions[i].he_ii == 0. && sample_ions[i].he_iii == 0.);
    CHECK(sample[i].xe == sample_ions[i].h_ii);
  }
  return 0;
out_free:
  return 1;
}

static int invalid_inputs(void)
{
  const late_cosmology_t c = {67.4, .0224, .12, 2.7255, 3.046, 0.};
  const double y = .245;
  thermo_point_t history[6];
  const double a[] = {first_sample, first_sample, 1.};
  const double fixed[] = {first_sample, 1. / 3001., 1. / 2501.,
			  1. / 2201.,	1. / 2001., 1. / 1801.};
  CHECK(recombination(&c, y, a, 3, 2e-7, history));
  CHECK(recombination(&c, .6, fixed, 6, 2e-7, history));
  CHECK(recombination(&c, y, fixed, 6, 0., history));
  return 0;
out_free:
  return 1;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(visibility),
      TEST_CASE(ion_species),
      TEST_CASE(invalid_inputs),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
