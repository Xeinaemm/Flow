#include <angular_transfer.h>
#include <equations.h>
#include <constants.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

int angular_abi(void) { return ANGULAR_ABI; }

static int positive(double x) { return isfinite(x) && x > 0.; }

int cosmology_validate(const cosmology_t *c, size_t size)
{
  return !c || size != sizeof *c || !positive(c->hubble) ||
	 !positive(c->baryon_density) || !positive(c->dark_matter_density) ||
	 !isfinite(c->optical_depth) || c->optical_depth < 0. ||
	 !isfinite(c->neutrino_mass) || c->neutrino_mass < 0. ||
	 !isfinite(c->neutrino_number) || c->neutrino_number < 0. ||
	 c->curvature != 0. || !positive(c->scalar_amplitude) ||
	 !positive(c->temperature);
}

/* Compensated sum for signed TE and positive auto powers. */
static void accumulate(double *sum, double *correction, double v)
{
  double y = v - *correction, t = *sum + y;
  *correction = (t - *sum) - y;
  *sum = t;
}

static int node_values(const transfer_power_t *p, const transfer_node_t *v,
		       double f[ANGULAR_CHANNEL_COMPONENTS])
{
  const double powers[4] = {p->scalar, p->tensor, p->gr_scalar, p->gr_tensor};
  for (int j = 0; j < 4; ++j)
    if (!positive(powers[j]) && !(j % 2 && powers[j] == 0.))
      return 1;
  if (!isfinite(v->scalar_t) || !isfinite(v->scalar_e) ||
      !isfinite(v->tensor_t) || !isfinite(v->tensor_e) ||
      !isfinite(v->tensor_b))
    return 1;
  for (int m = 0; m < 2; ++m) {
    /* sqrt(P) scaling avoids premature overflow in squared transfer
		 * amplitudes. */
    double a = sqrt(powers[2 * m]), b = sqrt(powers[2 * m + 1]);
    double st = a * v->scalar_t, se = a * v->scalar_e, tt = b * v->tensor_t,
	   te = b * v->tensor_e, tb = b * v->tensor_b;
    f[4 * m] = st * st + tt * tt;
    f[4 * m + 1] = se * se + te * te;
    f[4 * m + 2] = tb * tb;
    f[4 * m + 3] = st * se + tt * te;
    for (int j = 0; j < 4; ++j)
      if (!isfinite(f[4 * m + j]))
	return 1;
  }
  return 0;
}

static int integral(const double *k, const transfer_power_t *p,
		    const transfer_node_t *v, size_t n, size_t stride,
		    double out[ANGULAR_CHANNEL_COMPONENTS])
{
  double previous[ANGULAR_CHANNEL_COMPONENTS],
      current[ANGULAR_CHANNEL_COMPONENTS],
      corr[ANGULAR_CHANNEL_COMPONENTS] = {0};
  memset(out, 0, ANGULAR_CHANNEL_COMPONENTS * sizeof *out);
  if (node_values(p, v, previous))
    return 1;
  for (size_t i = stride; i < n; i += stride) {
    double h = log(k[i]) - log(k[i - stride]);
    if (!positive(h) || node_values(p + i, v + i, current))
      return 1;
    for (int j = 0; j < ANGULAR_CHANNEL_COMPONENTS; ++j) {
      accumulate(out + j, corr + j, h * (.5 * previous[j] + .5 * current[j]));
      previous[j] = current[j];
    }
  }
  for (int j = 0; j < ANGULAR_CHANNEL_COMPONENTS; ++j) {
    out[j] *= 4. * pi;
    if (!isfinite(out[j]) || (j % 4 != 3 && out[j] < 0.))
      return 1;
  }
  return 0;
}

static angular_power_t row(const double *v, double f)
{
  return (angular_power_t){v[0] * f, v[1] * f, v[2] * f, v[3] * f};
}

/** Validate the T/E covariance and clip only rounding-level excess. */
static int valid_row(angular_power_t *row, double underflow_error)
{
  angular_power_t r = *row;

  if (!isfinite(r.tt) || !isfinite(r.ee) || !isfinite(r.bb) ||
      !isfinite(r.te) || r.tt < 0. || r.ee < 0. || r.bb < 0.)
    return 0;
  double scale = sqrt(r.tt) * sqrt(r.ee);

  if (!isfinite(scale))
    return 0;
  if (fabs(r.te) <= scale)
    return 1;
  /* Products can round before integration when the autos are subnormal. */
  double bound = sqrt(r.tt + underflow_error) * sqrt(r.ee + underflow_error);

  if (fabs(r.te) - bound > 32. * DBL_EPSILON * scale + underflow_error)
    return 0;
  row->te = copysign(scale, r.te);
  return 1;
}
static double difference(const double *newer, const double *old)
{
  double d = 0.;
  for (int i = 0; i < 4; ++i) {
    double denom = i == 3 ? sqrt(old[0]) * sqrt(old[1]) : fabs(old[i]);
    double delta = fabs(newer[i] - old[i]);
    if (denom == 0.) {
      if (delta >= DBL_MIN)
	return INFINITY;
      d = fmax(d, delta / DBL_MIN);
      continue;
    }
    double change = delta / denom;
    if (change > d)
      d = change;
  }
  return d;
}

int angular_integrate(const cosmology_t *c, size_t csize, int ell,
		      const double *k, const transfer_power_t *p,
		      const transfer_node_t *v, size_t n, angular_result_t *out,
		      size_t outsize)
{
  if (!out || outsize != sizeof *out)
    return 1;
  memset(out, 0, sizeof *out);
  if (cosmology_validate(c, csize) || ell < 2 || ell > ANGULAR_GRID_MAX_ELL ||
      !k || !p || !v || n < 3 || n > ANGULAR_GRID_MAX_NODES || !(n % 2))
    return 1;
  for (size_t i = 0; i < n; ++i)
    if (!positive(k[i]) || (i && k[i] <= k[i - 1]))
      return 1;
  double fine[ANGULAR_CHANNEL_COMPONENTS], coarse[ANGULAR_CHANNEL_COMPONENTS];
  if (integral(k, p, v, n, 1, fine) || integral(k, p, v, n, 2, coarse))
    return 1;
  double conversion =
      equation_temperature_dl_factor((double)ell, c->temperature);
  angular_result_t r = {0};
  r.ell = ell;
  r.lqc_cl = row(fine, 1.);
  r.gr_cl = row(fine + 4, 1.);
  double underflow_error =
      32. * DBL_TRUE_MIN * (1. + 4. * pi * (log(k[n - 1]) - log(k[0])));
  if (!valid_row(&r.lqc_cl, underflow_error) ||
      !valid_row(&r.gr_cl, underflow_error))
    return 1;
  r.lqc_dl = row(fine, conversion);
  r.gr_dl = row(fine + 4, conversion);
  r.lqc_dl.te = r.lqc_cl.te * conversion;
  r.gr_dl.te = r.gr_cl.te * conversion;
  r.grid_change = difference(coarse, fine);
  r.gr_grid_change = difference(coarse + 4, fine + 4);
  r.model_change = difference(fine, fine + 4);
  if (!valid_row(&r.lqc_dl, underflow_error * conversion) ||
      !valid_row(&r.gr_dl, underflow_error * conversion) ||
      !isfinite(r.grid_change) || !isfinite(r.gr_grid_change) ||
      !isfinite(r.model_change))
    return 1;
  *out = r;
  return 0;
}

static int integrate_curved_modes(int ell, double curvature, const double *q,
				  const double *dq,
				  const transfer_power_t *power,
				  const transfer_node_t *nodes, size_t count,
				  int tensor, angular_power_t out[2])
{
  double sum[ANGULAR_CHANNEL_COMPONENTS] = {0},
	 correction[ANGULAR_CHANNEL_COMPONENTS] = {0};
  double inverse_radius = sqrt(fabs(curvature));

  if (!out || !q || !dq || !power || !nodes || !count ||
      count > ANGULAR_GRID_MAX_NODES || ell < 2 || ell > ANGULAR_GRID_MAX_ELL ||
      !isfinite(curvature))
    return 1;

  for (size_t i = 0; i < count; ++i) {
    double k, weight, integrand[ANGULAR_CHANNEL_COMPONENTS];

    if (!positive(q[i]) || !positive(dq[i]) || (i && q[i] <= q[i - 1]))
      return 1;
    if (curvature > 0.) {
      double nu = q[i] / inverse_radius, integer = round(nu);
      if (!isfinite(nu) || integer < 1. ||
	  fabs(nu - integer) > 4. * DBL_EPSILON * integer)
	return 1;
      /* CAMB excludes modes without a regular radial function at this ell. */
      if (integer <= ell)
	continue;
      k = sqrt(q[i] - inverse_radius) * sqrt(q[i] + inverse_radius);
    } else {
      k = hypot(q[i], inverse_radius);
    }
    /* CAMB samples the dimensionless primordial spectrum at k, with
     * dlog(k) = q dq / k^2.
     */
    weight = (q[i] / k) * (dq[i] / k);
    if (tensor)
      weight = (dq[i] / q[i]) * (1. - 2. * (curvature / k) / k);
    if (!positive(k) || !positive(weight) ||
	node_values(power + i, nodes + i, integrand))
      return 1;
    for (size_t j = 0; j < ANGULAR_CHANNEL_COMPONENTS; ++j)
      accumulate(sum + j, correction + j, weight * integrand[j]);
  }
  angular_power_t lqc = row(sum, 4. * pi);
  angular_power_t gr = row(sum + 4, 4. * pi);
  if (!valid_row(&lqc, 0.) || !valid_row(&gr, 0.))
    return 1;
  out[0] = lqc;
  out[1] = gr;
  return 0;
}

int angular_integrate_modes(int ell, double curvature, const double *q,
			    const double *dq, const transfer_power_t *power,
			    const transfer_node_t *nodes, size_t count,
			    angular_power_t out[2])
{
  return integrate_curved_modes(ell, curvature, q, dq, power, nodes, count, 0,
				out);
}

int angular_integrate_tensor_modes(int ell, double curvature, const double *q,
				   const double *dq,
				   const transfer_power_t *power,
				   const transfer_node_t *nodes, size_t count,
				   angular_power_t out[2])
{
  return integrate_curved_modes(ell, curvature, q, dq, power, nodes, count, 1,
				out);
}

int observation_gaussian(const double *observed, const double *predicted,
			 const double *lower, size_t n, double *out)
{
  if (!observed || !predicted || !lower || !out || !n ||
      n > ANGULAR_COVARIANCE_MAX_DIM)
    return 1;
  double *z = malloc(n * sizeof *z), sum = 0., corr = 0., det = 0., dc = 0.;
  if (!z)
    return 1;
  int rc = 1;
  for (size_t i = 0; i < n; ++i) {
    double x = observed[i] - predicted[i], diag = lower[i * n + i];
    if (!isfinite(x) || !positive(diag))
      goto end;
    for (size_t j = 0; j < i; ++j) {
      double v = lower[i * n + j];
      if (!isfinite(v))
	goto end;
      x -= v * z[j];
    }
    z[i] = x / diag;
    if (!isfinite(z[i]) || !isfinite(z[i] * z[i]))
      goto end;
    accumulate(&sum, &corr, z[i] * z[i]);
    accumulate(&det, &dc, log(diag));
  }
  double result = -.5 * (sum + 2. * det + (double)n * log(2. * pi));
  if (!isfinite(result))
    goto end;
  *out = result;
  rc = 0;
end:
  free(z);
  return rc;
}

int observation_calibration(const double *scores, size_t count, int stride,
			    double *out)
{
  if (!scores || !out ||
      count != ANGULAR_CALIBRATION_NODES * ANGULAR_CALIBRATION_COMPONENTS ||
      (stride != 1 && stride != 2))
    return 1;
  for (size_t i = 0; i < count; ++i)
    if (isnan(scores[i]) || scores[i] == INFINITY)
      return 1;
  double values[ANGULAR_CALIBRATION_NODES], maximum = -INFINITY;
  for (size_t i = 0; i < ANGULAR_CALIBRATION_NODES; i += (size_t)stride) {
    double x = policy_constants.spectrum.calibration_min +
	       policy_constants.spectrum.calibration_step * (double)i,
	   v = 0.;
    for (size_t j = 0; j < ANGULAR_CALIBRATION_COMPONENTS; ++j)
      v += scores[ANGULAR_CALIBRATION_COMPONENTS * i + j];
    v -= .5 * x * x + .5 * log(2. * pi);
    if (i == 0 || i == 200)
      v += log(.5);
    if (isnan(v) || v == INFINITY)
      return 1;
    values[i] = v;
    if (v > maximum)
      maximum = v;
  }
  if (maximum == -INFINITY) {
    *out = -INFINITY;
    return 0;
  }
  double sum = 0., corr = 0.;
  for (size_t i = 0; i < ANGULAR_CALIBRATION_NODES; i += (size_t)stride)
    accumulate(&sum, &corr, exp(values[i] - maximum));
  double result = maximum + log(sum) +
		  log(policy_constants.spectrum.calibration_step * stride);
  if (!isfinite(result))
    return 1;
  *out = result;
  return 0;
}
