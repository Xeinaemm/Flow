#include <constants.h>
#include <helpers/real_io.h>
#include <helpers/test_cases.h>
#include <numerics/numerics_airy.h>
#include <numerics/numerics_dop853.h>
#include <numerics/numerics_reduction.h>
#include <numerics/numerics_wigner.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/** Two fundamental oscillator solutions. Their Wronskian is unity. */
enum { cosine, cosine_slope, sine, sine_slope, variables };
static const real_t tolerance = REAL_C(1.e-19);
static const real_t absolute[variables] = {REAL_C(1.e-21), REAL_C(1.e-21), REAL_C(1.e-21), REAL_C(1.e-21)};
static const real_t identity[variables] = {1., 0., 0., 1.};

static int oscillator(const void* context, real_t x, const real_t* y, real_t* dy) {
  (void)context;
  (void)x;
  dy[cosine] = y[cosine_slope];
  dy[cosine_slope] = -y[cosine];
  dy[sine] = y[sine_slope];
  dy[sine_slope] = -y[sine];
  return 0;
}

/** All integrations start with the same error control. */
static dop853_system_t problem(void) {
  return (dop853_system_t){.dimension = variables,
                           .rhs = oscillator,
                           .maximum_step = REAL_C(.25),
                           .relative_tolerance = tolerance,
                           .absolute_tolerance = absolute};
}

static int matches_rotation(const real_t* y, real_t x) {
  const real_t error = REAL_C(4.e-17);
  real_t determinant = y[cosine] * y[sine_slope] - y[sine] * y[cosine_slope];
  return real_fabs(y[cosine] - real_cos(x)) < error && real_fabs(y[cosine_slope] + real_sin(x)) < error &&
         real_fabs(y[sine] - real_sin(x)) < error && real_fabs(y[sine_slope] - real_cos(x)) < error &&
         real_fabs(determinant - 1.) < error;
}

/** Sample at repeated knots, off-step times, and both endpoints. */
static int dense_oscillator(void) {
  const real_t times[] = {0., 0., REAL_C(.123), MATH_PI / 2., MATH_PI, MATH_PI, MATH_TWO_PI};
  enum { rows = sizeof times / sizeof *times };
  real_t values[rows * variables], y[variables], direct[variables];
  dop853_system_t system = problem();
  dop853_result_t result, other;
  const dop853_samples_t samples = {rows, times, values};
  memcpy(y, identity, sizeof y);
  memcpy(direct, identity, sizeof direct);
  if (dop853_solve(&system, 0., MATH_TWO_PI, y, &samples, &result) ||
      dop853_solve(&system, 0., MATH_TWO_PI, direct, NULL, &other) || !result.accepted || result.x != MATH_TWO_PI ||
      result.event_found || result.accepted != other.accepted || result.rejected != other.rejected ||
      result.evaluations <= other.evaluations || result.sampled != rows || other.sampled || memcmp(y, direct, sizeof y))
    return 1;
  for (size_t i = 0; i < rows; ++i)
    if (!matches_rotation(values + i * variables, times[i])) return 1;
  return 0;
}

/** The first rising crossing of -cos(x) occurs at pi/2. */
static real_t crossing(const void* context, real_t x, const real_t* state) {
  (void)context;
  (void)x;
  return -state[cosine];
}

static real_t time_event(const void* context, real_t x, const real_t* state) {
  (void)state;
  return x - *(const real_t*)context;
}

static int terminal_event(void) {
  const real_t times[] = {0., .5, 1., 2., MATH_PI};
  enum { rows = sizeof times / sizeof *times, before_crossing = 3 };
  const real_t untouched = -42., event_error = REAL_C(4.e-17);
  real_t values[rows * variables], y[variables];
  dop853_system_t system = problem();
  dop853_result_t result;
  const dop853_samples_t samples = {rows, times, values};
  memcpy(y, identity, sizeof y);
  for (size_t i = 0; i < rows * variables; ++i) values[i] = untouched;
  system.event = crossing;
  if (dop853_solve(&system, 0., MATH_PI, y, &samples, &result) || !result.event_found ||
      result.sampled != before_crossing || !(real_fabs(result.x - MATH_PI / 2.) < event_error) ||
      !matches_rotation(y, MATH_PI / 2.))
    return 1;
  for (size_t i = 0; i < before_crossing; ++i)
    if (!matches_rotation(values + i * variables, times[i])) return 1;
  for (size_t i = before_crossing * variables; i < rows * variables; ++i)
    if (values[i] != untouched) return 1;
  /* Exact roots at either boundary, and a target beyond the interval. */
  system.event = time_event;
  const real_t targets[] = {0., MATH_PI, MATH_TWO_PI};
  for (size_t i = 0; i < sizeof targets / sizeof *targets; ++i) {
    system.context = targets + i;
    memcpy(y, identity, sizeof y);
    if (dop853_solve(&system, 0., MATH_PI, y, &samples, &result) || result.event_found != (targets[i] <= MATH_PI) ||
        result.x != real_fmin(targets[i], MATH_PI) || result.sampled != (targets[i] == 0. ? 1 : rows) ||
        !matches_rotation(y, result.x))
      return 1;
  }
  return 0;
}

/** A failing trial must leave the last accepted state available for retry. */
static int restricted(const void* context, real_t x, const real_t* y, real_t* dy) {
  if (x > *(const real_t*)context) return 1;
  return oscillator(context, x, y, dy);
}

static int failed_step(void) {
  real_t y[variables];
  const real_t limit = .5, end = 1.;
  dop853_system_t system = problem();
  dop853_result_t result;
  system.rhs = restricted;
  system.context = &limit;
  memcpy(y, identity, sizeof y);
  if (dop853_solve(&system, 0., end, y, NULL, &result) != DOP853_DOMAIN || !result.accepted ||
      !(result.x > 0. && result.x <= limit) || !matches_rotation(y, result.x))
    return 1;
  system.rhs = oscillator;
  if (dop853_solve(&system, result.x, end, y, NULL, &result) || !matches_rotation(y, end)) return 1;
  system.maximum_step = REAL_EPSILON / 2.;
  return dop853_solve(&system, end, end + 1., y, NULL, &result) != DOP853_STEP_UNDERFLOW || result.accepted ||
         result.x != end || !matches_rotation(y, end);
}

/** Dimension-independent dense output must preserve even the low bits of
 * a constant slope. This system exceeds the small cosmological state sizes. */
static int constant_slope(const void* context, real_t x, const real_t* y, real_t* dy) {
  (void)x;
  (void)y;
  size_t count = *(const size_t*)context;
  for (size_t i = 0; i < count; ++i) dy[i] = (i + 1) * REAL_C(1.e-30);
  return 0;
}

static int wide_state(void) {
  enum { width = 23 };
  const size_t count = width;
  real_t y[width], values[width], atol[width];
  const real_t coordinate = .5;
  for (size_t i = 0; i < count; ++i) {
    y[i] = 1.;
    atol[i] = REAL_C(1.e-33);
  }
  const dop853_system_t system = {.dimension = count,
                                  .rhs = constant_slope,
                                  .context = &count,
                                  .relative_tolerance = REAL_C(1.e-30),
                                  .absolute_tolerance = atol,
                                  .maximum_step = 1.};
  const dop853_samples_t samples = {1, &coordinate, values};
  dop853_result_t result;
  const real_t rounding = 8. * REAL_EPSILON;
  if (dop853_solve(&system, 0., 1., y, &samples, &result) || result.sampled != 1 || result.rejected) return 1;
  for (size_t i = 0; i < count; ++i) {
    real_t change = (i + 1) * REAL_C(1.e-30);
    if (!(real_fabs(y[i] - (1. + change)) <= rounding && real_fabs(values[i] - (1. + coordinate * change)) <= rounding))
      return 1;
  }
  return 0;
}

/** Reject malformed requests before computing or publishing any rows. */
static int invalid_inputs(void) {
  const real_t untouched = -7.;
  real_t y[variables], values[2 * variables] = {untouched};
  real_t times[] = {.5, .25};
  dop853_samples_t samples = {2, times, values};
  dop853_system_t system = problem();
  dop853_result_t result = {.x = untouched};
  memcpy(y, identity, sizeof y);
  if (dop853_solve(&system, 0., 1., y, &samples, &result) != DOP853_INVALID) return 1;
  times[1] = NAN;
  if (dop853_solve(&system, 0., 1., y, &samples, &result) != DOP853_INVALID) return 1;
  times[1] = 2.;
  if (dop853_solve(&system, 0., 1., y, &samples, &result) != DOP853_INVALID) return 1;
  samples.count = SIZE_MAX;
  if (dop853_solve(&system, 0., 1., y, &samples, &result) != DOP853_INVALID) return 1;
  system.dimension = SIZE_MAX;
  if (dop853_solve(&system, 0., 1., y, NULL, &result) != DOP853_INVALID) return 1;
  system = problem();
  system.relative_tolerance = -1.;
  if (dop853_solve(&system, 0., 1., y, NULL, &result) != DOP853_INVALID || values[0] != untouched ||
      result.x != untouched || memcmp(y, identity, sizeof y))
    return 1;
  system = problem();
  return dop853_solve(&system, 0., 0., y, NULL, &result) || result.evaluations || result.accepted || result.x != 0. ||
         memcmp(y, identity, sizeof y);
}

/** Check every prefix, including partial blocks at both sides of a split.
 * Exact integer products isolate indexing errors from reduction rounding. */
static int pairwise_dot_test(void) {
  enum { count = 517 };
  real_t a[count], b[count], sum = 0., norm = 0.;
  if (pairwise_dot(NULL, NULL, 0) != 0. || !real_isnan(pairwise_dot(NULL, b, 1)) ||
      !real_isnan(pairwise_dot(a, b, SIZE_MAX)))
    return 1;
  for (size_t i = 0; i < count; ++i) {
    a[i] = i + 1;
    b[i] = i % 2 ? -a[i] : a[i];
    sum += a[i] * b[i];
    norm += a[i] * a[i];
    if (pairwise_dot(a, b, i + 1) != sum || pairwise_dot(a, a, i + 1) != norm) return 1;
  }
  /* Preserve all of the low-order terms between two opposite large
   * contributions. Serial accumulation would discard them one by one. */
  enum { size = 16, midpoint = size / 2 };
  const real_t large = real_ldexp(1., REAL_MANT_DIG + 1);
  for (size_t i = 0; i < size; ++i) a[i] = b[i] = 1.;
  a[0] = large;
  a[midpoint] = -large;
  return pairwise_dot(a, b, size) != size - 2;
}

/* Independent MPFR Ai values, including the tail transition and zeros. */
static int airy_function(void) {
  static const struct {
    real_t argument, expected;
  } cases[] = {
      {-REAL_C(1000.), REAL_C(5.597189577301991884219182675613447470377979e-02)},
      {-REAL_C(87.5), -REAL_C(3.546911506283659951729367935385714621016913e-02)},
      {-REAL_C(17.00001), -REAL_C(1.052728870472428644473536034512189959740539e-01)},
      {-REAL_C(17.), -REAL_C(1.052623002909523902321130354512978868434768e-01)},
      {-REAL_C(16.99999), -REAL_C(1.052517133557160055458396004146458101717649e-01)},
      {-REAL_C(11.375), REAL_C(2.891287672566384447773031270751001683627081e-01)},
      {-REAL_C(4.0879), -REAL_C(3.970914367906526846504383928890276944291484e-05)},
      {-REAL_C(2.3381), REAL_C(5.196294589872443960316367724951091132189806e-06)},
      {-REAL_C(1.), REAL_C(5.355608832923521187995165656388747074669309e-01)},
      {-REAL_C(.125), REAL_C(3.872596524083957721445812672825316616868292e-01)},
      {REAL_C(0.005), REAL_C(3.537339642517908480949756657850653659727229e-01)},
      {REAL_C(1.), REAL_C(1.352924163128814155241474235154663061749441e-01)},
      {REAL_C(3.75), REAL_C(1.580071717921013257845719138246103806532844e-03)},
      {REAL_C(5.5), REAL_C(3.368531190859981442528973405694337028275491e-05)},
      {REAL_C(10.25), REAL_C(4.956294758320720558785060474062948934081906e-11)},
      {REAL_C(15.), REAL_C(2.164962520737992298989454038808459772579067e-18)},
      {REAL_C(16.99999), REAL_C(7.050489019203293055775750723255774565349718e-22)},
      {REAL_C(17.), REAL_C(7.050197298388614542441447162869847179008453e-22)},
      {REAL_C(17.00001), REAL_C(7.049905589559271438017091703762778100111177e-22)},
      {REAL_C(25.), REAL_C(8.116026824691386683758343296410234497191177e-38)},
      {REAL_C(100.), REAL_C(2.634482152088184489550552569526498156135770e-291)},
  };
  const real_t relative_tolerance = REAL_C(2.e-29);
  for (size_t i = 0; i < sizeof cases / sizeof *cases; ++i) {
    real_t value = numerics_airy_ai(cases[i].argument);
    if (!real_isfinite(value) || real_fabs(value / cases[i].expected - 1.) > relative_tolerance) return 1;
  }
  return real_isfinite(numerics_airy_ai(NAN)) || real_isfinite(numerics_airy_ai(INFINITY));
}

/* The pinned table was exported independently using MathUtils.GetThreeJs.
 * Include the two end regions and the interior of every long sequence. */
static int wigner_reference(void) {
  enum { columns = 6, line_capacity = 192, rows = 104, capacity = 2 * ANGULAR_GRID_MAX_ELL + 1 };
  const real_t reference_tolerance = REAL_C(2.e-12), zero_tolerance = REAL_C(5.e-16);
  static real_t values[capacity];
  FILE* file = fopen(CAMB_WIGNER_INPUT, "r");
  if (!file) return 1;
  char line[line_capacity];
  int seen = 0;
  while (fgets(line, sizeof line, file)) {
    real_t r[columns];
    int n = real_read_row(line, r, columns);
    if (!n) continue;
    if (n != columns) break;
    int l2 = (int)r[0], l3 = (int)r[1], m2 = (int)r[2], m3 = (int)r[3], l1 = (int)r[4];
    int first = abs(l2 - l3);
    if (first < abs(m2 + m3)) first = abs(m2 + m3);
    if (l1 < first || l1 > l2 + l3 || numerics_wigner_3j(l2, l3, m2, m3, values, capacity)) break;
    real_t actual = values[l1 - first];
    if (!(real_fabs(actual - r[5]) <= zero_tolerance + reference_tolerance * real_fabs(r[5]))) {
      fprintf(stderr, "3j mismatch at (%d,%d,%d;%d,%d,%d): %s versus %s\n", l1, l2, l3, -m2 - m3, m2, m3,
              REAL_TEXT(actual), REAL_TEXT(r[5]));
      break;
    }
    ++seen;
  }
  int complete = feof(file) && !ferror(file) && seen == rows;
  fclose(file);
  return !complete;
}

static int wigner_symmetry(void) {
  enum {
    order = 71,
    second = 59,
    m2 = -13,
    m3 = 29,
    first = m2 + m3,
    last = order + second,
    count = last - first + 1,
    high = ANGULAR_GRID_MAX_ELL,
    capacity = 2 * high + 1
  };
  const real_t roundoff = REAL_C(2.e-30);
  static real_t high_values[capacity];
  real_t values[count], exchanged[count], reversed[count], orthogonal[count];
  if (numerics_wigner_3j(order, second, m2, m3, values, count) ||
      numerics_wigner_3j(second, order, m3, m2, exchanged, count) ||
      numerics_wigner_3j(order, second, -m2, -m3, reversed, count) ||
      numerics_wigner_3j(order, second, m2 + 1, m3 - 1, orthogonal, count))
    return 1;
  real_t norm = 0., cross = 0.;
  for (int i = 0; i < count; ++i) {
    int l = first + i, sign = (l + order + second) % 2 ? -1 : 1;
    if (real_fabs(values[i] - sign * exchanged[i]) > roundoff || real_fabs(values[i] - sign * reversed[i]) > roundoff)
      return 1;
    norm += (2 * l + 1) * values[i] * values[i];
    cross += (2 * l + 1) * values[i] * orthogonal[i];
  }
  if (!(real_fabs(norm - 1.) < roundoff && real_fabs(cross) < roundoff)) return 1;
  /* The highest-weight pair forces repeated rescaling. Its first symbol
   * is analytic and its last one is tiny but representable in binary128. */
  if (numerics_wigner_3j(high, high, high, -high, high_values, capacity) ||
      !(real_fabs(high_values[0] * real_sqrt(2 * high + 1) - 1.) < roundoff) || !(high_values[capacity - 1] > 0.))
    return 1;
  return !numerics_wigner_3j(order, second, m2, m3, values, count - 1) ||
         !numerics_wigner_3j(order, second, m2, m3, NULL, count) ||
         !numerics_wigner_3j(-1, second, m2, m3, values, count) ||
         !numerics_wigner_3j(high + 1, second, m2, m3, values, count) ||
         !numerics_wigner_3j(order, second, order + 1, m3, values, count) ||
         !numerics_wigner_3j(order, second, m2, -second - 1, values, count);
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {TEST_CASE(dense_oscillator), TEST_CASE(terminal_event),   TEST_CASE(failed_step),
                               TEST_CASE(wide_state),       TEST_CASE(invalid_inputs),   TEST_CASE(pairwise_dot_test),
                               TEST_CASE(airy_function),    TEST_CASE(wigner_reference), TEST_CASE(wigner_symmetry)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
