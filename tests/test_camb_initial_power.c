#include <camb/camb_initial_power.h>
#include <helpers/real.h>
#include <helpers/test_cases.h>
static int power_law(void) {
  /* CAMB 1.6.6 TInitialPowerLaw and TSplinedInitialPower reference calls.
   */
  const real_t expected_tensor[] = {REAL_C(2.0249554111828132e-10), REAL_C(2.1025865148103836e-10),
                                    REAL_C(3.6159918056835951e-10)};
  camb_initial_power_law_t law = {
      .scalar_pivot = REAL_C(.05),
      .tensor_pivot = REAL_C(.02),
      .scalar_amplitude = REAL_C(2.1e-9),
      .scalar_index = REAL_C(.965),
      .scalar_running = REAL_C(.012),
      .scalar_second_running = -REAL_C(.004),
      .tensor_index = -REAL_C(.03),
      .tensor_running = REAL_C(.007),
      .tensor_ratio = REAL_C(.08),
      .tensor_amplitude = REAL_C(3e-10),
  };
  real_t scalar, tensor;
  law.curvature = -REAL_C(.2) * (REAL_C(67.4) / REAL_C(299792.458)) * (REAL_C(67.4) / REAL_C(299792.458));
  for (size_t i = 0; i < 3; ++i) {
    law.tensor_normalization = (camb_tensor_normalization_t)(i + 1);
    if (camb_initial_power_law(&law, REAL_C(.0003), &scalar, &tensor) ||
        real_fabs(scalar / REAL_C(3.2133255296129583e-9) - 1.) > REAL_C(1e-13) ||
        real_fabs(tensor / expected_tensor[i] - 1.) > REAL_C(1e-13))
      return 1;
  }
  if (!camb_initial_power_law(&law, REAL_C(.0001), &scalar, &tensor)) return 1;
  law.curvature = 0.;
  law.tensor_ratio = 0.;
  law.tensor_normalization = CAMB_TENSOR_RATIO_AT_PIVOT;
  if (camb_initial_power_law(&law, REAL_C(.05), &scalar, &tensor) || scalar != law.scalar_amplitude || tensor != 0.)
    return 1;
  return 0;
}

static int splined_power(void) {
  const real_t k[] = {REAL_C(.01), REAL_C(.02), REAL_C(.04), REAL_C(.08)}, values[] = {2., 4., 1., 3.};
  camb_power_table_t *linear = NULL, *logarithmic = NULL;
  real_t value;
  int rc = 1;
  linear = camb_power_table_create(k, values, 4, 0);
  logarithmic = camb_power_table_create(k, values, 4, 1);
  if (!linear || !logarithmic || camb_power_table_value(linear, REAL_C(.03), &value) ||
      real_fabs(value - REAL_C(3.0955882352941182)) > REAL_C(1e-13) ||
      camb_power_table_value(logarithmic, REAL_C(.03), &value) ||
      real_fabs(value - REAL_C(2.1763547891077621)) > REAL_C(1e-13) ||
      camb_power_table_value(linear, REAL_C(.001), &value) || value != 2. ||
      camb_power_table_value(logarithmic, REAL_C(.1), &value) || value != 3.)
    goto out_free;
  rc = 0;
out_free:
  camb_power_table_free(logarithmic);
  camb_power_table_free(linear);
  return rc;
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {
      TEST_CASE(power_law),
      TEST_CASE(splined_power),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
