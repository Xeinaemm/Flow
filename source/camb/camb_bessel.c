/* Spherical Bessel approximations in CAMB bessels.f90 and the uniform
 * Airy fits in MathUtils.f90. See LICENSE-CAMB. */
#include <camb/camb_bessel.h>
#include <camb/camb_parallel.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <helpers/real.h>
#include <string.h>

static const real_t camb_bessel_small_argument[CAMB_BESSEL_LOW_ORDERS] = CAMB_BESSEL_SMALL_ARGUMENT_VALUES;
static const real_t camb_bessel_turning_correction[5][5] = CAMB_BESSEL_TURNING_CORRECTION_VALUES;
static const real_t camb_bessel_debye_phase[2] = CAMB_BESSEL_DEBYE_PHASE_VALUES;
static const real_t camb_bessel_debye_amplitude[2] = CAMB_BESSEL_DEBYE_AMPLITUDE_VALUES;
static const real_t camb_bessel_debye_phase_high[4] = CAMB_BESSEL_DEBYE_PHASE_HIGH_VALUES;
static const real_t camb_bessel_debye_amplitude_high[4] = CAMB_BESSEL_DEBYE_AMPLITUDE_HIGH_VALUES;

/** Compute the regular solution directly at low and moderate orders.
 * @param ell Nonnegative multipole.
 * @param x Nonnegative finite argument.
 * @return Spherical Bessel function by regular series or upward recurrence.
 */
static real_t regular(int ell, real_t x) {
  enum { small_series_terms = 3 };
  if (ell < CAMB_BESSEL_LOW_ORDERS && x < camb_bessel_small_argument[ell])
    return equation_bessel_series((unsigned)ell, x, small_series_terms);
  /* For x below the order, cancellation in the upward recurrence grows
   * rapidly. Sum the regular series to the working precision instead. */
  if (x <= ell) return equation_bessel_series((unsigned)ell, x, REAL_MANT_DIG);
  real_t previous = real_sin(x) / x;
  if (!ell) return previous;
  real_t current = (previous - real_cos(x)) / x;
  for (int l = 1; l < ell; ++l) {
    real_t next = equation_bessel_step(l, x, current, previous);
    previous = current;
    current = next;
  }
  return current;
}

/** Evaluate `j_ell(x)` in the small-argument regime using a logarithmic Stirling
 * expansion of the odd double factorial and three series correction terms.
 * @param ell Multipole order.
 * @param nu Effective order `ell + 1/2`.
 * @param x Positive argument.
 * @return Approximate value of `j_ell(x)`.
 */
static real_t small_argument(real_t ell, real_t nu, real_t x) {
  const real_t stirling[] = {REAL_C(1.) / 12., -REAL_C(1.) / 360., REAL_C(3.5) / 360.};
  enum { stirling_degree = 2, corrections = 3 };
  real_t log_leading = ell * real_log(x / nu) - MATH_LN_TWO + nu * (1. - MATH_LN_TWO) -
                       equation_polynomial(stirling, stirling_degree, REAL_C(1.) / (nu * nu)) / nu;
  real_t series = 1.;
  for (int i = corrections; i > 0; --i) series = 1. - x * x * series / (REAL_C(4.) * i * (nu + i));
  return real_exp(log_leading) * series / nu;
}

/** Evaluate `j_ell(x)` in the large-argument regime using five alternating
 * inverse-power corrections to the asymptotic cosine and sine terms.
 * @param ell Multipole order.
 * @param nu Effective order `ell + 1/2`.
 * @param x Positive argument.
 * @return Approximate value of `j_ell(x)`.
 */
static real_t large_argument(real_t ell, real_t nu, real_t x) {
  enum { corrections = 5 };
  real_t phase = x - MATH_HALF_PI * (ell + 1.);
  real_t cosine = 1., sine = 0., term = 1.;
  for (int i = 1; i <= corrections; ++i) {
    real_t order = i - REAL_C(.5);
    term *= (nu * nu - order * order) / (REAL_C(2.) * i * x);
    if (!(i % 2)) term = -term;
    if (i % 2)
      sine += term;
    else
      cosine += term;
  }
  return (real_cos(phase) * cosine - real_sin(phase) * sine) / x;
}

/** Evaluate `j_ell(x)` near the turning point `x ~= nu` via Airy-type expansions.
 * @param nu Effective order `ell + 1/2`.
 * @param x Positive argument within the turning-point band.
 * @return Approximate value of `j_ell(x)`.
 */
static real_t turning_point(real_t nu, real_t x) {
  real_t offset = x - nu, beta = offset * offset;
  real_t scale = CAMB_BESSEL_TURNING_SCALE / x, root = real_cbrt(scale);
  real_t first = CAMB_BESSEL_GAMMA_ONE_THIRD * root, second = CAMB_BESSEL_GAMMA_TWO_THIRDS * root * root;
  const real_t(*c)[5] = camb_bessel_turning_correction;
  real_t result = first + offset * second;
  result += scale * (offset * first * equation_polynomial(c[0], 1, beta) + second * equation_polynomial(c[1], 2, beta));
  result += scale * scale *
            (first * equation_polynomial(c[2], 3, beta) + offset * second * equation_polynomial(c[3], 3, beta));
  result += scale * scale * scale * offset * first * equation_polynomial(c[4], 4, beta);
  return result * real_sqrt(scale) / CAMB_BESSEL_TURNING_NORMALIZATION;
}

/** Evaluate the exponentially decaying Debye expansion before the first peak.
 * @param nu Effective order `ell + 1/2`.
 * @param x Positive argument below the Airy transition.
 * @return Approximate value of `j_ell(x)`.
 */
static real_t prepeak(real_t nu, real_t x) {
  real_t wave = real_sqrt(nu * nu - x * x);
  real_t cosine = nu / x, cotangent = nu / wave;
  real_t cube = cotangent * cotangent * cotangent, sixth = cube * cube;
  real_t secant2 = (x / nu) * (x / nu);
  real_t phase = equation_polynomial(camb_bessel_debye_phase, 1, secant2) * cube;
  real_t amplitude = equation_polynomial(camb_bessel_debye_amplitude, 1, secant2) * secant2 * sixth;
  real_t phase_high = equation_polynomial(camb_bessel_debye_phase_high, 3, secant2) * cube * sixth;
  real_t amplitude_high = equation_polynomial(camb_bessel_debye_amplitude_high, 3, secant2) * secant2 * sixth * sixth;
  real_t norm = real_sqrt(cotangent * cosine) / nu;
  real_t correction = (phase - (amplitude + (phase_high + amplitude_high / nu) / nu) / nu) / nu;
  return .5 * norm * real_exp(wave - nu * real_acosh(cosine) - correction);
}

/** Evaluate the oscillatory Debye expansion after the first peak.
 * @param nu Order ell + 1/2.
 * @param x Positive argument beyond the Airy transition.
 * @return Spherical Bessel function in the oscillatory region.
 */
static real_t postpeak(real_t nu, real_t x) {
  static const real_t asin_fit[] = CAMB_BESSEL_POSTPEAK_ASIN;
  static const real_t asin_tail[] = CAMB_BESSEL_POSTPEAK_TAIL;
  static const real_t phase_correction[] = CAMB_BESSEL_POSTPEAK_PHASE;
  static const real_t damping_correction[] = CAMB_BESSEL_POSTPEAK_DAMPING;
  real_t wave = real_sqrt(x * x - nu * nu);
  real_t cosine = nu / x, s = cosine * cosine;
  int tail = nu > CAMB_BESSEL_RECURRENCE_MAX_ORDER + .5 && x >= CAMB_BESSEL_TAIL_RATIO * nu;
  real_t angle;
  if (tail || s < CAMB_BESSEL_ASIN_LIMIT) {
    real_t p = tail ? equation_polynomial(asin_tail, sizeof asin_tail / sizeof *asin_tail - 1, s)
                    : equation_polynomial(asin_fit, sizeof asin_fit / sizeof *asin_fit - 1, s);
    angle = wave + nu * (cosine * p - MATH_HALF_PI);
  } else {
    angle = wave - nu * real_acos(cosine);
  }

  real_t inverse = 1. / wave, cotangent = nu * inverse, w = cotangent * cotangent;
  angle -= MATH_QUARTER_PI + inverse * (3. + 5. * w) / 24.;
  real_t amplitude = 1. / real_sqrt(wave * x);
  if (tail) return amplitude * real_cos(angle);

  real_t inverse2 = inverse * inverse;
  angle += inverse * inverse2 * equation_polynomial(phase_correction, 3, w);
  real_t damping =
      inverse2 * (1. + w) * ((1. + 5. * w) / 16. - inverse2 * equation_polynomial(damping_correction, 3, w));
  return (1. - damping * (1. - .5 * damping)) * amplitude * real_cos(angle);
}

/** Coefficients on one interval of the uniform Bessel expansion's Airy argument. */
struct airy_fit {
  real_t upper, shift, scale;
  unsigned degree, derivative_degree;
  real_t value[CAMB_BESSEL_AIRY_COEFFICIENTS], derivative[CAMB_BESSEL_AIRY_COEFFICIENTS];
};

/** Approximate the spherical Bessel function on either shoulder of the turning point.
 * The transition limits keep tau inside the fitted interval [-6.5, 6.5].
 * @param nu Order ell + 1/2.
 * @param x Positive argument.
 * @param nu23 Order raised to the two-thirds power.
 * @return Uniform Airy approximation including the first two corrections.
 */
static real_t uniform_airy(real_t nu, real_t x, real_t nu23) {
  static const real_t transform[] = CAMB_BESSEL_AIRY_TRANSFORM;
  static const real_t correction[][6] = CAMB_BESSEL_AIRY_CORRECTIONS;
  static const struct airy_fit fits[] = CAMB_BESSEL_AIRY_FITS;
  real_t u = x / nu - 1.;
  real_t pu = equation_polynomial(transform, sizeof transform / sizeof *transform - 1, u);
  real_t tau = nu23 * u * pu;
  const struct airy_fit* fit = fits;
  const struct airy_fit* last = fits + sizeof fits / sizeof *fits - 1;
  while (fit < last && (tau > fit->upper || (tau == fit->upper && fit < last - 1))) ++fit;
  real_t y = (tau + fit->shift) * fit->scale;
  real_t ai = equation_polynomial(fit->value, fit->degree, y);
  real_t aip = equation_polynomial(fit->derivative, fit->derivative_degree, y);
  real_t eps = 1. / nu23;
  real_t p = equation_polynomial(correction[0], 5, tau) + eps * equation_polynomial(correction[2], 5, tau);
  real_t q = equation_polynomial(correction[1], 5, tau) + eps * equation_polynomial(correction[3], 5, tau);
  real_t prefactor = real_sqrt(MATH_HALF_PI / (x * nu23) * real_sqrt(-4. * pu / (2. + u)));
  return prefactor * (ai * (1. + eps * p) + aip * eps * q);
}

real_t camb_bessel_j(int ell, real_t x) {
  if (ell < 0 || !real_isfinite(x)) return NAN;
  if (x < 0.) return (ell % 2 ? -1. : 1.) * camb_bessel_j(ell, -x);
  if (ell < CAMB_BESSEL_LOW_ORDERS) return regular(ell, x);
  real_t nu = ell + REAL_C(.5);
  if (x < CAMB_BESSEL_NEGLIGIBLE_ARGUMENT) return 0.;
  if (x * x / ell < CAMB_BESSEL_SERIES_RATIO) return small_argument(ell, nu, x);
  if ((real_t)ell * ell / x < CAMB_BESSEL_LARGE_RATIO) return large_argument(ell, nu, x);
  if (ell > CAMB_BESSEL_RECURRENCE_MAX_ORDER && x > nu * (1. + CAMB_BESSEL_AIRY_RIGHT)) return postpeak(nu, x);

  real_t width = real_cbrt(nu), eta = (x - nu) / width;
  if (ell <= CAMB_BESSEL_RECURRENCE_MAX_ORDER && eta >= CAMB_BESSEL_RECURRENCE_LOW &&
      eta <= CAMB_BESSEL_RECURRENCE_HIGH)
    return regular(ell, x);
  if (real_fabs(eta) <= CAMB_BESSEL_PEAK_WIDTH) return turning_point(nu, x);
  real_t nu23 = width * width;
  if (eta < real_fmax(CAMB_BESSEL_AIRY_LOW, -CAMB_BESSEL_AIRY_LEFT * nu23)) return prepeak(nu, x);
  if (eta > real_fmin(CAMB_BESSEL_AIRY_HIGH, CAMB_BESSEL_AIRY_RIGHT * nu23)) return postpeak(nu, x);
  return uniform_airy(nu, x, nu23);
}

real_t camb_bessel_cutoff(int ell) { return real_fmax(0., ell - CAMB_BESSEL_PREPEAK_FACTOR * real_cbrt(ell)); }

/** Start the spline one interval before the retained pre-peak phase.
 * @param ell Nonnegative multipole.
 * @param axis Increasing argument grid starting at zero.
 * @return First index that requires a Bessel evaluation.
 */
static size_t first_knot(int ell, const camb_axis_t* axis) {
  static const real_t floors[] = CAMB_BESSEL_PREPEAK_FLOORS;
  if (ell <= 1) return 0;
  size_t count = sizeof floors / sizeof *floors;
  size_t order = (size_t)ell < count ? (size_t)ell : count;
  real_t start = real_fmax(camb_bessel_cutoff(ell) - CAMB_BESSEL_PREPEAK_MARGIN, floors[order - 1]);
  size_t left = 0, right = axis->count - 1;
  while (left + 1 < right) {
    size_t mid = left + (right - left) / 2;
    if (axis->points[mid] <= start)
      left = mid;
    else
      right = mid;
  }
  return left ? left - 1 : 0;
}

/** Shared inputs and output buffers for parallel Bessel table generation. */
struct bessel_job {
  const camb_sampling_t* grid;
  real_t *values, *second;
};

/** Worker callback evaluating truncated Bessel rows with analytic endpoint derivatives.
 * @param context Pointer to `struct bessel_job`.
 * @param first Initial multipole index for this worker.
 * @param stride Index step between multipoles assigned to this worker.
 * @return Zero on success, or one on cancellation or spline failure.
 */
static int compute_orders(const void* context, size_t first, size_t stride) {
  const struct bessel_job* job = context;
  const camb_axis_t* axis = &job->grid->bessel;
  for (size_t j = first; j < job->grid->ell_count; j = camb_stage_next(j, stride)) {
    if (camb_cancelled()) return 1;
    int ell = job->grid->ell[j];
    size_t begin = first_knot(ell, axis), last = axis->count - 1;
    real_t* row = job->values + j * axis->count;
    memset(row, 0, begin * sizeof *row);
    for (size_t i = begin; i <= last; ++i) row[i] = camb_bessel_j(ell, axis->points[i]);
    real_t x = axis->points[last];
    real_t left = ell == 1 ? REAL_RATIO(1, 3) : 0.;
    real_t right = ell ? camb_bessel_j(ell - 1, x) - (ell + 1.) * row[last] / x : -camb_bessel_j(1, x);
    if (camb_clamped_spline(axis->points, row, axis->count, left, right, job->second + j * axis->count)) return 1;
  }
  return 0;
}

int camb_bessel_table(const camb_sampling_t* sampling, unsigned workers, real_t* values, real_t* second) {
  if (!sampling || !sampling->ell || !sampling->bessel.points || sampling->bessel.count < 2 || !values || !second ||
      second == values || sampling->ell_count > SIZE_MAX / sampling->bessel.count / sizeof *values)
    return 1;
  struct bessel_job job = {sampling, values, second};
  return camb_parallel_named("Bessel orders", &job, workers, sampling->ell_count, compute_orders);
}
