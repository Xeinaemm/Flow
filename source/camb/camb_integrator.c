#include <camb/camb_integrator.h>
#include <constants.h>
#include <math.h>

int camb_rk4_cell(camb_cell_rhs_t rhs, const void *context, size_t index,
		  double span, double maximum_step, size_t count, double *y,
		  double *scratch)
{
  double requested = ceil(span / maximum_step);
  double *trial = scratch + 4 * count;
  double *stages[] = {scratch, scratch + count, scratch + 2 * count,
		      scratch + 3 * count};

  if (!(requested >= 1. &&
	requested <= (double)policy_constants.camb_numerical.max_rk4_steps))
    return 1;
  size_t steps = (size_t)requested;
  double step = span / steps;

  for (size_t i = 0; i < steps; ++i) {
    if (rhs(context, index, (double)i / steps, y, stages[0]))
      return 1;
    for (size_t stage = 1; stage < 4; ++stage) {
      double fraction = stage == 3 ? 1. : .5;
      for (size_t j = 0; j < count; ++j)
	trial[j] = y[j] + step * fraction * stages[stage - 1][j];
      if (rhs(context, index, (i + fraction) / steps, trial, stages[stage]))
	return 1;
    }
    for (size_t j = 0; j < count; ++j)
      y[j] += (step / 6.) * (stages[0][j] + 2. * stages[1][j] +
			     2. * stages[2][j] + stages[3][j]);
  }
  return 0;
}
double camb_tophat_window(double x)
{
  double x2 = x * x;

  if (x < policy_constants.camb_numerical.matter_window_series_transition)
    return 1. + x2 * (-.1 + x2 * (1. / 280. - x2 / 15120.));
  return 3. * ((sin(x) / x - cos(x)) / x) / x;
}
