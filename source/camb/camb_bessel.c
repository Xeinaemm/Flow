/* Spherical Bessel approximation in CAMB 1.6.6 bessels.f90, BJL,
 * modified by Z.-Q. Huang. See LICENSE-CAMB. */
#include <camb/camb_bessel.h>
#include <camb/camb_parallel.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <flow_real.h>

static real_t low_order(int ell, real_t x)
{
  enum { small_series_terms = 3 };
  if (x < policy_constants.camb_bessel.small_argument[ell])
    return equation_bessel_series((unsigned)ell, x, small_series_terms);
  /* For x below the order, cancellation in the upward recurrence grows
   * rapidly. Sum the regular series to the working precision instead. */
  if (x <= ell)
    return equation_bessel_series((unsigned)ell, x, REAL_MANT_DIG);
  real_t previous = real_sin(x) / x;
  if (!ell)
    return previous;
  real_t current = (previous - real_cos(x)) / x;
  for (int l = 1; l < ell; ++l) {
    real_t next = equation_bessel_step(l, x, current, previous);
    previous = current;
    current = next;
  }
  return current;
}

/* Logarithmic Stirling expansion of x^ell / (2 ell + 1)!!, followed
 * by three corrections from the regular series. */
static real_t small_argument(real_t ell, real_t nu, real_t x)
{
  const real_t stirling[] = {REAL_C(1.) / 12., -REAL_C(1.) / 360.,
			     REAL_C(3.5) / 360.};
  enum { stirling_degree = 2, corrections = 3 };
  real_t log_leading =
      ell * real_log(x / nu) - real_log(2.) + nu * (1. - real_log(2.)) -
      equation_polynomial(stirling, stirling_degree, REAL_C(1.) / (nu * nu)) /
	  nu;
  real_t series = 1.;
  for (int i = corrections; i > 0; --i)
    series = 1. - x * x * series / (REAL_C(4.) * i * (nu + i));
  return real_exp(log_leading) * series / nu;
}

/* The five inverse-power corrections alternate between cosine and sine. */
static real_t large_argument(real_t ell, real_t nu, real_t x)
{
  enum { corrections = 5 };
  real_t phase = x - .5 * pi * (ell + 1.);
  real_t cosine = 1., sine = 0., term = 1.;
  for (int i = 1; i <= corrections; ++i) {
    real_t order = i - REAL_C(.5);
    term *= (nu * nu - order * order) / (REAL_C(2.) * i * x);
    if (!(i % 2))
      term = -term;
    if (i % 2)
      sine += term;
    else
      cosine += term;
  }
  return (real_cos(phase) * cosine - real_sin(phase) * sine) / x;
}

static real_t turning_point(real_t nu, real_t x)
{
  const camb_bessel_policy_t *p = &policy_constants.camb_bessel;
  real_t offset = x - nu, beta = offset * offset;
  real_t scale = p->turning_scale / x, root = real_cbrt(scale);
  real_t first = p->gamma_one_third * root,
	 second = p->gamma_two_thirds * root * root;
  const real_t(*c)[5] = p->turning_correction;
  real_t result = first + offset * second;
  result += scale * (offset * first * equation_polynomial(c[0], 1, beta) +
		     second * equation_polynomial(c[1], 2, beta));
  result += scale * scale *
	    (first * equation_polynomial(c[2], 3, beta) +
	     offset * second * equation_polynomial(c[3], 3, beta));
  result += scale * scale * scale * offset * first *
	    equation_polynomial(c[4], 4, beta);
  return result * real_sqrt(scale) / p->turning_normalization;
}

/* Debye phase and amplitude outside the turning region. The same
 * polynomials describe the decaying and oscillating branches. */
static real_t debye(real_t nu, real_t x)
{
  const camb_bessel_policy_t *p = &policy_constants.camb_bessel;
  real_t wave = real_sqrt(real_fabs(nu * nu - x * x));
  real_t cosine = nu / x, cotangent = nu / wave;
  real_t cube = cotangent * cotangent * cotangent, sixth = cube * cube;
  real_t secant2 = (x / nu) * (x / nu);
  real_t phase = equation_polynomial(p->debye_phase, 1, secant2) * cube;
  real_t amplitude =
      equation_polynomial(p->debye_amplitude, 1, secant2) * secant2 * sixth;
  real_t phase_high =
      equation_polynomial(p->debye_phase_high, 3, secant2) * cube * sixth;
  real_t amplitude_high =
      equation_polynomial(p->debye_amplitude_high, 3, secant2) * secant2 *
      sixth * sixth;
  real_t norm = real_sqrt(cotangent * cosine) / nu;
  if (x < nu) {
    real_t correction =
	(phase - (amplitude + (phase_high + amplitude_high / nu) / nu) / nu) /
	nu;
    return .5 * norm * real_exp(wave - nu * real_acosh(cosine) - correction);
  }
  real_t angle = wave - nu * real_acos(cosine) - pi / 4. -
		 (phase + phase_high / (nu * nu)) / nu;
  real_t damping = (amplitude - amplitude_high / (nu * nu)) / (nu * nu);
  return norm * real_exp(-damping) * real_cos(angle);
}

real_t camb_bessel_j(int ell, real_t x)
{
  if (ell < 0 || !real_isfinite(x))
    return NAN;
  if (x < 0.)
    return (ell % 2 ? -1. : 1.) * camb_bessel_j(ell, -x);
  if (ell < CAMB_BESSEL_LOW_ORDERS)
    return low_order(ell, x);
  const camb_bessel_policy_t *p = &policy_constants.camb_bessel;
  real_t nu = ell + REAL_C(.5);
  if (x < p->negligible_argument)
    return 0.;
  if (x * x / ell < p->series_ratio)
    return small_argument(ell, nu, x);
  if ((real_t)ell * ell / x < p->series_ratio)
    return large_argument(ell, nu, x);
  real_t width = real_pow(nu, p->turning_exponent);
  if (x < nu - p->turning_lower * width || x > nu + p->turning_upper * width)
    return debye(nu, x);
  return turning_point(nu, x);
}

real_t camb_bessel_cutoff(int ell)
{
  const camb_sampling_policy_t *p = &policy_constants.camb_sampling;
  return ell -
	 real_fmax(p->bessel_relative_cutoff * ell, p->bessel_absolute_cutoff);
}

struct bessel_job {
  const camb_scalar_sampling_t *grid;
  real_t *values, *second;
};

static int compute_orders(const void *context, size_t first, size_t stride)
{
  const struct bessel_job *job = context;
  const camb_bessel_policy_t *p = &policy_constants.camb_bessel;
  const camb_axis_t *axis = &job->grid->bessel;
  for (size_t j = first; j < job->grid->ell_count; j += stride) {
    int ell = job->grid->ell[j];
    real_t cutoff = camb_bessel_cutoff(ell);
    real_t *row = job->values + j * axis->count;
    for (size_t i = 0; i < axis->count; ++i) {
      real_t x = axis->points[i];
      if (x <= cutoff || (ell == 3 && x <= p->table_octupole_min) ||
	  (ell > 3 && x < p->table_higher_min) ||
	  (ell > 5 && x < p->table_tail_min))
	row[i] = 0.;
      else
	row[i] = camb_bessel_j(ell, x);
    }
    if (camb_natural_spline(axis->points, row, axis->count,
			    job->second + j * axis->count))
      return 1;
  }
  return 0;
}

int camb_bessel_table(const camb_scalar_sampling_t *sampling, unsigned workers,
		      real_t *values, real_t *second)
{
  if (!sampling || !sampling->ell || !sampling->bessel.points ||
      sampling->bessel.count < 2 || !values || !second || second == values ||
      sampling->ell_count > SIZE_MAX / sampling->bessel.count / sizeof *values)
    return 1;
  struct bessel_job job = {sampling, values, second};
  return camb_parallel_stage(&job, workers, sampling->ell_count,
			     compute_orders);
}
