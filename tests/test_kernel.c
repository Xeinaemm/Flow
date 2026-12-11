#include "test_cases.h"
#include <kernel_api.h>
#include <flow_real.h>

static const real_t relative_tolerance = REAL_C(1.e-11);
static const real_t absolute_tolerance = REAL_C(1.e-13);
static const real_t interpolation_error = REAL_C(5.e-10);

/** With a vanishing potential and unit critical density, the massless
 * scalar solution has a^6 = 1 + 3t^2. The regularized expansion variable
 * first reaches 1/2 at proper time 1/3. */
static int massless_bounce(void)
{
  const real_t critical_density = 1., amplitude = 1., steepness = 0.;
  const real_t initial[LQC_BOUNCE_STATE_DIM] = {0., 0., real_sqrt(2.), 0., 0.};
  const real_t max_step = REAL_C(.1), event_level = .5,
	       expected_time = REAL_C(1.) / 3.;
  real_t tolerances[LQC_BOUNCE_STATE_DIM], state[LQC_BOUNCE_STATE_DIM];
  real_t *records = NULL, crossing;
  size_t count, rejected, evaluations;
  for (size_t j = 0; j < LQC_BOUNCE_STATE_DIM; ++j)
    tolerances[j] = absolute_tolerance;
  int status = background_integrate(
      BACKGROUND_BOUNCE, critical_density, amplitude, steepness, 0., 1.,
      relative_tolerance, max_step, event_level, initial, tolerances, &records,
      &count, &rejected, &evaluations, &crossing);
  if (status != DOP853_OK || !count || !records || !real_isfinite(crossing) ||
      !(crossing > 0. && crossing < expected_time) || !evaluations) {
    dop853_free(records);
    return 1;
  }
  records_sample(count, LQC_BOUNCE_STATE_DIM, records, 1, &crossing, state);
  dop853_free(records);
  const real_t volume_squared = 1. + 3. * expected_time * expected_time;
  const real_t expected[] = {
      real_log(volume_squared) / 6.,
      real_sqrt(REAL_C(2.) / 3.) * real_asinh(real_sqrt(3.) * expected_time),
      real_sqrt(REAL_C(2.) / volume_squared), event_level, expected_time};
  for (size_t j = 0; j < LQC_BOUNCE_STATE_DIM; ++j)
    if (!(real_fabs(state[j] - expected[j]) < interpolation_error))
      return 1;
  return 0;
}

/** A constant supplied background with rho = p = a = 1 gives
 * m_tensor^2 = 1/3. Choose k^2 = 2/3 for unit oscillator frequency. */
static int oscillator(int packed)
{
  enum {
    dimension = LQC_PRE_INFLATION_STATE_DIM,
    intervals = 1,
    record_width = LQC_RECORD_HEADER_DOUBLES +
	LQC_DENSE_COEFFS_PER_DIM * dimension
  };
  const real_t epoch[] = {0., two_pi}, span = two_pi,
	       k = real_sqrt(REAL_C(2.) / 3.);
  const real_t critical_density = 2., amplitude = 1., steepness = 0.,
	       max_step = REAL_C(.2);
  const real_t fixed[dimension] = {0., 0., real_sqrt(2.), 0.};
  const real_t initial[LQC_MODE_STATE_DIM] = {1., 0., 0., 1.};
  const real_t times[] = {0., REAL_C(.123), pi / 2., pi, two_pi};
  const real_t coefficients[DOP853_INTERPOLATION_TERMS * dimension] = {0.};
  real_t record[record_width] = {0., two_pi};
  size_t count, rejected, evaluations;
  real_t *records = NULL;
  memcpy(record + LQC_RECORD_HEADER_DOUBLES, fixed, sizeof fixed);
  memcpy(record + LQC_RECORD_HEADER_DOUBLES + dimension, fixed, sizeof fixed);
  int status = dop853_integrate(
      intervals, dimension, packed ? record : epoch, packed ? NULL : epoch,
      packed ? NULL : &span, packed ? NULL : coefficients,
      packed ? NULL : fixed, MODE_PRE_INFLATION, 0, k, critical_density,
      amplitude, steepness, 0., span, relative_tolerance, absolute_tolerance,
      max_step, initial, &records, &count, &rejected, &evaluations);
  if (status != DOP853_OK || !records || !count || !evaluations) {
    dop853_free(records);
    return 1;
  }
  enum { samples = sizeof times / sizeof *times };
  real_t out[samples][LQC_MODE_STATE_DIM];
  dop853_sample(count, records, samples, times, out[0]);
  dop853_free(records);
  for (size_t i = 0; i < samples; ++i) {
    const real_t *y = out[i];
    real_t t = times[i], wronskian = y[0] * y[3] - y[1] * y[2];
    if (!(real_fabs(y[0] - real_cos(t)) < interpolation_error &&
	  real_fabs(y[1] + real_sin(t)) < interpolation_error &&
	  real_fabs(y[2] - real_sin(t)) < interpolation_error &&
	  real_fabs(y[3] - real_cos(t)) < interpolation_error &&
	  real_fabs(wronskian - 1.) < interpolation_error))
      return 1;
  }
  return 0;
}

static int dense_oscillator(void) { return oscillator(1) || oscillator(0); }

/** Trial C = 0, D = 1 has a constant amplitude for this canonical pair.
 * Use an incomplete final reduction block to exercise the scalar tail. */
static int vacuum(void)
{
  enum { count = 2 * VACUUM_REDUCTION_BLOCK + 3, trials = 2 };
  real_t f[LQC_MODE_STATE_DIM * count], weights[count], terms[count];
  real_t *a = f, *ad = a + count, *b = ad + count, *bd = b + count;
  const real_t c[trials] = {0., REAL_C(.2)}, d[trials] = {1., 1.5};
  for (size_t i = 0; i < count; ++i) {
    real_t phase = two_pi * i / count;
    a[i] = bd[i] = real_cos(phase);
    b[i] = real_sin(phase);
    ad[i] = -b[i];
    weights[i] = REAL_C(1.) / count;
  }
  real_t result[trials];
  if (vacuum_reduce_batch(count, f, weights, trials, c, d, result) ||
      result[0] != 0. || !(result[1] > 0.))
    return 1;
  vacuum_summands(count, a, ad, b, bd, weights, 1, 1, c[1], d[1], terms);
  if (vacuum_sum(count, terms) != result[1])
    return 1;
  real_t starts[] = {c[0], real_log(d[0]), c[1], real_log(d[1])}, best[4];
  size_t evaluations, successes, passes, groups;
  return vacuum_minimize(count, f, weights, trials, starts, best, &evaluations,
			 &successes, &passes, &groups) ||
	 !successes || !evaluations || !passes || !groups || best[0] != 0. ||
	 best[1] != 0. || best[2] != 0. || best[3] != 1.;
}

static int invalid_inputs(void)
{
  const real_t invalid_frequency = 0., value = 1.;
  real_t *records = NULL, result = 1., crossing;
  size_t count, rejected, evaluations;
  if (!vacuum_reduce_batch(1, &value, &value, 1, &value, &invalid_frequency,
			   &result) ||
      result != 1. ||
      !real_isnan(vacuum_reduce(1, &value, &value, value, invalid_frequency)))
    return 1;
  return background_integrate(BACKGROUND_INFLATION, 1., 1., 1., 0., 1.,
			      relative_tolerance, 1., 1., NULL, NULL, &records,
			      &count, &rejected, &evaluations,
			      &crossing) != DOP853_INVALID ||
	 records != NULL;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {TEST_CASE(massless_bounce),
			       TEST_CASE(dense_oscillator), TEST_CASE(vacuum),
			       TEST_CASE(invalid_inputs)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
