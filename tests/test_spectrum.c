#include "test_cases.h"
/* Standalone interpolation and assembly tests, using synthetic powers only. */
#include <constants.h>
#include <math.h>
#include <spectrum.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static unsigned checks, failures;
#define CHECK(x)                                                               \
  do {                                                                         \
    ++checks;                                                                  \
    if (!(x)) {                                                                \
      ++failures;                                                              \
      fprintf(stderr, "FAIL %d: %s\n", __LINE__, #x);                          \
    }                                                                          \
  } while (0)
static double scalar(double k) { return 2.e-9 * pow(k / .05, -.04); }
static double tensor(double k) { return 4.e-13 * pow(k / .05, -.001); }
static double suppression(double k, double factor)
{
  return .2 + .8 * k * factor / (k * factor + .001);
}
static int interpolation(void)
{
  const double k[] = {1., 2., 4., 8.}, p[] = {1., 4., 16., 64.},
	       q[] = {1., 1.5, 2., 3., 5., 8.};
  double out[6], d[6];
  CHECK(spectrum_abi() == 1);
  CHECK(spectrum_selection_check() == 0);
  CHECK(spectrum_pchip(k, p, 4, q, 6, out, d) == 0);
  for (int i = 0; i < 6; ++i) {
    CHECK(fabs(out[i] / (q[i] * q[i]) - 1.) < 2e-14);
    CHECK(fabs(d[i] - 2.) < 2e-14);
  }
  const double below[] = {.99}, above[] = {8.01}, bad_k[] = {1., 2., 2., 8.},
	       bad_p[] = {1., 0., 16., 64.};
  CHECK(spectrum_pchip(k, p, 4, below, 1, out, NULL) != 0);
  CHECK(spectrum_pchip(k, p, 4, above, 1, out, NULL) != 0);
  CHECK(spectrum_pchip(bad_k, p, 4, q, 6, out, NULL) != 0);
  CHECK(spectrum_pchip(k, bad_p, 4, q, 6, out, NULL) != 0);
  const double invalid_tail[] = {1., 8.01};

  CHECK(spectrum_pchip(k, p, 4, invalid_tail, 2, out, d) != 0);
  /* Discard the partial result and reuse the buffers for a valid call. */
  CHECK(spectrum_pchip(k, p, 2, q, 3, out, d) == 0);
  CHECK(fabs(out[1] / 2.25 - 1.) < 1e-14);
  return failures != 0;
}

static int assembly(void)
{
  spectrum_archive_t a = {0};
  a.count = 197 * 6 + 53 * 4 * 2;
  a.samples = calloc(a.count, sizeof *a.samples);
  spectrum_point_t *points = calloc(SPECTRUM_GRID_NODES, sizeof *points);
  spectrum_summary_t summary;
  char error[512];
  CHECK(a.samples && points);
  if (!a.samples || !points)
    return 1;
  double grid[197];
  for (size_t i = 0; i < 197; ++i)
    grid[i] = i == 0 ? 1e-7
	      : i == 196
		  ? 100.
		  : exp(log(1e-7) + (log(100.) - log(1e-7)) * (double)i / 196.);
  size_t pi = 0;
  while (pi + 1 < 197 && grid[pi + 1] < .05)
    ++pi;
  grid[pi] = .05;
  size_t n = 0;
  for (size_t i = 0; i < 197; ++i)
    for (int ti = 0; ti < 2; ++ti)
      for (int di = 0; di < 3; ++di) {
	spectrum_sample_t *s = &a.samples[n++];
	s->entry.item.task.kind = TASK_GR;
	s->entry.k_mpc = grid[i];
	s->entry.item.task.payload.gr = (gr_task_t){
	    54., grid[i] / .05, 100. * (1 << di),
	    policy_constants.ranges.production_tolerances[ti].background,
	    policy_constants.ranges.production_tolerances[ti].mode};
	s->result.row_count = 3;
	for (int f = 0; f < 3; ++f)
	  s->result.payload.gr.rows[f] =
	      (gr_result_t){7. + 2. * f, scalar(grid[i]), tensor(grid[i])};
      }
  for (int fi = 1; fi <= 2; ++fi)
    for (size_t i = 44; i < 97; ++i)
      for (int ti = 0; ti < 2; ++ti)
	for (int sec = 0; sec < 2; ++sec) {
	  spectrum_sample_t *s = &a.samples[n++];
	  s->entry.item.task.kind = TASK_LQC;
	  s->entry.k_mpc = grid[i];
	  s->entry.factor = fi;
	  s->entry.item.task.payload.mode = (perturbation_task_t){
	      16.,
	      policy_constants.ranges.production_tolerances[ti].background,
	      policy_constants.ranges.production_tolerances[ti].mode,
	      grid[i],
	      sec,
	      PROFILE_PRODUCTION};
	  s->result.row_count = 6;
	  for (int j = 0; j < 6; ++j)
	    s->result.payload.mode.rows[j].power =
		(sec ? scalar(grid[i]) : tensor(grid[i])) *
		suppression(grid[i], fi);
	}
  CHECK(n == a.count);
  a.completed = n;
  CHECK(spectrum_construct(&a, 0, 1., 1., points, SPECTRUM_GRID_NODES, &summary,
			   error, sizeof error) == 0);
  CHECK(summary.gr_modes == 197 && summary.modes == 53);
  CHECK(fabs(summary.normalization - 1.05) < 1e-14);
  CHECK(fabs(summary.tilt - .96) < 1e-12);
  CHECK(summary.lower_factor == 1. && summary.upper_factor == 1.);
  CHECK(points[0].k == 1e-7 && points[SPECTRUM_GRID_NODES - 1].k == 100.);
  CHECK(fabs(points[0].scalar /
		 (1.05 * scalar(grid[44]) * suppression(grid[44], 1.) *
		  pow(1e-7 / grid[44], 3)) -
	     1.) < 1e-13);
  for (size_t i = 0; i < SPECTRUM_GRID_NODES; ++i) {
    CHECK(points[i].scalar > 0. && points[i].tensor > 0.);
    if (i)
      CHECK(points[i].k > points[i - 1].k);
    if (points[i].k > grid[96])
      CHECK(points[i].scalar == points[i].gr_scalar &&
	    points[i].tensor == points[i].gr_tensor);
  }
  CHECK(spectrum_construct(&a, 0, 1.5, .75, points, SPECTRUM_GRID_NODES,
			   &summary, error, sizeof error) == 0);
  CHECK(summary.lower_factor == 1. && summary.upper_factor == 2.);
  CHECK(spectrum_construct(&a, 0, .9, .75, points, SPECTRUM_GRID_NODES,
			   &summary, error, sizeof error) != 0);
  CHECK(spectrum_construct(&a, 0, 3., .75, points, SPECTRUM_GRID_NODES,
			   &summary, error, sizeof error) != 0);
  CHECK(spectrum_construct(&a, 1, 1., .75, points, SPECTRUM_GRID_NODES,
			   &summary, error, sizeof error) != 0);
  a.samples[0].pending = 1;
  CHECK(spectrum_construct(&a, 0, 1., 1., points, SPECTRUM_GRID_NODES, &summary,
			   error, sizeof error) != 0);
  a.samples[0].pending = 0;
  a.samples[4].result.payload.gr.rows[2].scalar_power *= 2.;
  CHECK(spectrum_construct(&a, 0, 1., 1., points, SPECTRUM_GRID_NODES, &summary,
			   error, sizeof error) != 0);
  a.samples[4].result.payload.gr.rows[2].scalar_power *= .5;
  a.samples[197 * 6].result.payload.mode.rows[0].power *= 2.;
  CHECK(spectrum_construct(&a, 0, 1., 1., points, SPECTRUM_GRID_NODES, &summary,
			   error, sizeof error) != 0);
  free(a.samples);
  free(points);
  return failures != 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(interpolation),
      TEST_CASE(assembly),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
