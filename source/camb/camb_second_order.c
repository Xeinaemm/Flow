/* CAMB 1.6.6 SecondOrderPK.f90 and MathUtils.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_second_order.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

enum second_order_channel {
  density,
  velocity,
  density_velocity,
  channel_count
};

typedef struct {
  size_t count;
  const double *axis, *power, *second;
  double k, pk, minimum, maximum, epsilon, normalization;
  enum second_order_channel channel;
} loop_integral_t;

typedef struct {
  const loop_integral_t *loop;
  double r;
} angular_integral_t;

/** Integrate with CAMB's trapezoidal refinement and five Richardson levels. */
static double romberg(double (*integrand)(const void *, double),
		      const void *context, double lo, double hi,
		      double tolerance, unsigned maximum_iterations,
		      int absolute)
{
  double half_step = .5 * (hi - lo);
  double previous =
      half_step * (integrand(context, lo) + integrand(context, hi));
  double column[CAMB_SECOND_ORDER_ROMBERG_COLS] = {previous};
  size_t intervals = 1;

  if (lo == hi)
    return 0.;
  for (unsigned iteration = 1; iteration <= maximum_iterations; ++iteration) {
    double sum = 0.;
    for (size_t j = 0; j < intervals; ++j)
      sum += integrand(context, lo + (2. * j + 1.) * half_step);
    double value = .5 * column[0] + half_step * sum;
    half_step *= .5;
    intervals *= 2;
    unsigned order = iteration < CAMB_SECOND_ORDER_ROMBERG_ORDER
			 ? iteration
			 : CAMB_SECOND_ORDER_ROMBERG_ORDER;
    double factor = 1.;
    for (unsigned j = 0; j < order; ++j) {
      factor *= 4.;
      double extrapolated = value + (value - column[j]) / (factor - 1.);
      column[j] = value;
      value = extrapolated;
    }
    column[order] = value;
    double error = absolute		     ? previous - value
		   : fabs(value) > tolerance ? 1. - previous / value
					     : previous;
    previous = value;
    if (!isfinite(value) || (iteration >= CAMB_SECOND_ORDER_ROMBERG_ORDER &&
			     fabs(error) < tolerance))
      break;
  }
  return previous;
}

/** CAMB splines log P on log k/h and uses linear continuation at the ends. */
static double linear_power(const loop_integral_t *loop, double kh)
{
  double x = log(kh);
  size_t last = loop->count - 1;
  if (x >= loop->axis[0] && x <= loop->axis[last])
    return exp(camb_spline_value(loop->axis, loop->power, loop->second,
				 loop->count, x));
  size_t i = x < loop->axis[0] ? 0 : last - 1;
  double slope = (loop->power[i + 1] - loop->power[i]) /
		 (loop->axis[i + 1] - loop->axis[i]);
  return exp(loop->power[i] + slope * (x - loop->axis[i]));
}

/** Angular P22 integrand for density, velocity or their cross spectrum. */
static double angular_term(const void *context, double x)
{
  const angular_integral_t *angular = context;
  const loop_integral_t *loop = angular->loop;
  double r = angular->r, r_difference = r - 1.;
  double length_squared = r_difference * r_difference + 2. * r * (1. - x);
  double kh = loop->k * sqrt(length_squared);
  if (!(kh > loop->minimum && kh < loop->maximum))
    return 0.;
  double d = (3. * r + x * (7. - 10. * r * x)) / length_squared;
  double v = (x * (7. - 6. * r * x) - r) / length_squared;
  double kernel = loop->channel == density    ? d * d
		  : loop->channel == velocity ? v * v
					      : d * v;
  return kernel * linear_power(loop, kh);
}

/** Combine P13 with the angular P22 integral for one radial node. */
static double radial_term(const void *context, double r)
{
  const loop_integral_t *loop = context;
  const camb_second_order_loop_coefficients_t *c =
      &accepted_constants.camb_second_order_fits
	   .loop_coefficients[loop->channel];
  double r2 = r * r;
  double kernel = c->inverse_square / r2 + c->constant +
		  r2 * (c->quadratic + c->quartic * r2);
  if (fabs(r - 1.) > 1e-6) {
    double d = r2 - 1.;
    double logarithm = log1p(2. * fmin(1., r) / fabs(1. - r));
    kernel += 3. / (r2 * r) * d * d * d *
	      (c->log_quadratic * r2 + c->log_constant) * logarithm;
  }
  double upper = 1., weight = 1.;
  if (r < loop->epsilon)
    weight = 2.;
  else if (fabs(r - 1.) <= loop->epsilon)
    upper =
	1. + ((r - 1.) * (r - 1.) - loop->epsilon * loop->epsilon) / (2. * r);
  angular_integral_t angular = {loop, r};
  double p22 = weight *
	       romberg(angular_term, &angular, -1., upper,
		       policy_constants.camb_numerical.second_order_angular_tol,
		       CAMB_SECOND_ORDER_ROMBERG_MAX, 0) /
	       policy_constants.camb_numerical.second_order_angular_norm;
  double p13 = kernel * loop->pk / c->denominator;
  return (p13 + p22) * loop->normalization * linear_power(loop, r * loop->k);
}

static double log_radial_term(const void *context, double log_r)
{
  double r = exp(log_r);
  return r * radial_term(context, r);
}

static double small_momentum_term(const void *context, double log_r)
{
  const loop_integral_t *loop = context;
  double r = exp(log_r);
  return r * r * r * loop->pk * loop->normalization *
	 linear_power(loop, r * loop->k);
}

/** Integrate the low-r series and the three radial regions of CAMB's loop. */
static double channel_ratio(const loop_integral_t *loop, size_t index)
{
  const camb_second_order_loop_coefficients_t *c =
      &accepted_constants.camb_second_order_fits
	   .loop_coefficients[loop->channel];
  const double series_limit =
      policy_constants.camb_numerical.second_order_series_limit;
  double min_r = loop->minimum / loop->k, max_r = loop->maximum / loop->k;
  double tolerance =
	     policy_constants.camb_numerical.second_order_rel_tol * loop->pk,
	 epsilon = loop->epsilon;
  double correction = 0.;

  if (min_r < series_limit) {
    size_t i = index + 1 < loop->count ? index : index - 1;
    double width = loop->axis[i + 1] - loop->axis[i];
    double slope = (loop->power[i + 1] - loop->power[i]) / width;
    slope += i == index
		 ? -width * (2. * loop->second[i] + loop->second[i + 1]) / 6.
		 : width * (loop->second[i] + 2. * loop->second[i + 1]) / 6.;
    correction =
	c->series_scale * romberg(small_momentum_term, loop, log(min_r),
				  log(series_limit), tolerance,
				  CAMB_SECOND_ORDER_ROMBERG_MAX, 1);
    correction *= 1. - c->series_slope * slope +
		  c->series_curvature * (loop->second[index] + slope * slope);
    min_r = series_limit;
  }
  if (min_r < epsilon)
    correction += romberg(
	log_radial_term, loop, log(min_r), log(epsilon), tolerance,
	policy_constants.camb_numerical.second_order_mid_romberg_steps, 1);
  correction += romberg(radial_term, loop, epsilon, 1. - epsilon, tolerance,
			CAMB_SECOND_ORDER_ROMBERG_MAX, 1);
  correction += romberg(radial_term, loop, 1. + epsilon, 1. + 2. * epsilon,
			tolerance, CAMB_SECOND_ORDER_ROMBERG_MAX, 1);
  if (max_r > 1. + 2. * epsilon)
    correction += romberg(radial_term, loop, 1. + 2. * epsilon, max_r,
			  tolerance, CAMB_SECOND_ORDER_ROMBERG_MAX, 1);
  correction += romberg(radial_term, loop, 1. - epsilon, 1. + epsilon,
			tolerance, CAMB_SECOND_ORDER_ROMBERG_MAX, 1);
  return sqrt(fabs(1. + correction / loop->pk));
}

int camb_second_order_ratios(const double *kh, const double *linear,
			     size_t count, camb_second_order_ratio_t *out)
{
  if (!kh || !linear || !out || count < 2 ||
      count > SIZE_MAX / 3 / sizeof(double))
    return 1;
  double *axis = calloc(3 * count, sizeof *axis);
  if (!axis)
    return 1;
  double *power = axis + count, *second = power + count;
  int rc = 1;
  for (size_t i = 0; i < count; ++i) {
    if (!(kh[i] > 0.) || !isfinite(kh[i]) || !(linear[i] > 0.) ||
	!isfinite(linear[i]))
      goto out_free;
    axis[i] = log(kh[i]);
    power[i] = log(linear[i]);
    if (i && !(axis[i] > axis[i - 1]))
      goto out_free;
  }
  if (camb_natural_spline(axis, power, count, second))
    goto out_free;
  for (size_t i = 0; i < count; ++i) {
    if (kh[i] <= policy_constants.camb_numerical.second_order_low_k_cutoff) {
      out[i] = (camb_second_order_ratio_t){1., 1., 1.};
      continue;
    }
    loop_integral_t loop = {
	.count = count,
	.axis = axis,
	.power = power,
	.second = second,
	.k = kh[i],
	.pk = linear[i],
	.minimum = kh[0],
	.maximum =
	    fmin(kh[count - 1],
		 policy_constants.camb_numerical.second_order_k_window_factor *
		     kh[i]),
	.epsilon = fmax(kh[0] / kh[i], .4),
	.normalization = (kh[i] / (2. * pi)) * (kh[i] / (2. * pi)) * kh[i],
    };
    if (!(loop.epsilon <
	  policy_constants.camb_numerical.second_order_max_epsilon))
      goto out_free;
    double ratio[channel_count];
    for (int j = 0; j < channel_count; ++j) {
      loop.channel = (enum second_order_channel)j;
      ratio[j] = channel_ratio(&loop, i);
      if (!isfinite(ratio[j]))
	goto out_free;
    }
    out[i] = (camb_second_order_ratio_t){ratio[density], ratio[velocity],
					 ratio[density_velocity]};
  }
  rc = 0;
out_free:
  free(axis);
  return rc;
}
