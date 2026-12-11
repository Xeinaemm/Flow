#include "test_cases.h"
#include <camb/camb_initial_power.h>
#include <math.h>
static int power_law(void)
{
  /* CAMB 1.6.6 TInitialPowerLaw and TSplinedInitialPower reference calls.
	 */
  const double expected_tensor[] = {
      2.0249554111828132e-10, 2.1025865148103836e-10, 3.6159918056835951e-10};
  camb_initial_power_law_t law = {
      .scalar_pivot = .05,
      .tensor_pivot = .02,
      .scalar_amplitude = 2.1e-9,
      .scalar_index = .965,
      .scalar_running = .012,
      .scalar_second_running = -.004,
      .tensor_index = -.03,
      .tensor_running = .007,
      .tensor_ratio = .08,
      .tensor_amplitude = 3e-10,
  };
  double scalar, tensor;
  law.curvature = -.2 * (67.4 / 299792.458) * (67.4 / 299792.458);
  for (size_t i = 0; i < 3; ++i) {
    law.tensor_normalization = (camb_tensor_normalization_t)(i + 1);
    if (camb_initial_power_law(&law, .0003, &scalar, &tensor) ||
	fabs(scalar / 3.2133255296129583e-9 - 1.) > 1e-13 ||
	fabs(tensor / expected_tensor[i] - 1.) > 1e-13)
      return 1;
  }
  if (!camb_initial_power_law(&law, .0001, &scalar, &tensor))
    return 1;
  law.curvature = 0.;
  law.tensor_ratio = 0.;
  law.tensor_normalization = CAMB_TENSOR_RATIO_AT_PIVOT;
  if (camb_initial_power_law(&law, .05, &scalar, &tensor) ||
      scalar != law.scalar_amplitude || tensor != 0.)
    return 1;
  return 0;
}

static int splined_power(void)
{
  const double k[] = {.01, .02, .04, .08}, values[] = {2., 4., 1., 3.};
  camb_power_table_t *linear = NULL, *logarithmic = NULL;
  double value;
  int rc = 1;
  linear = camb_power_table_create(k, values, 4, 0);
  logarithmic = camb_power_table_create(k, values, 4, 1);
  if (!linear || !logarithmic || camb_power_table_value(linear, .03, &value) ||
      fabs(value - 3.0955882352941182) > 1e-13 ||
      camb_power_table_value(logarithmic, .03, &value) ||
      fabs(value - 2.1763547891077621) > 1e-13 ||
      camb_power_table_value(linear, .001, &value) || value != 2. ||
      camb_power_table_value(logarithmic, .1, &value) || value != 3.)
    goto out_free;
  rc = 0;
out_free:
  camb_power_table_free(logarithmic);
  camb_power_table_free(linear);
  return rc;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(power_law),
      TEST_CASE(splined_power),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
