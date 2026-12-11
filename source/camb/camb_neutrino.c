/* Port of CAMB 1.6.6 massive_neutrinos.f90, its uniform-grid spline helpers,
 * and the massive-neutrino stress integrals in equations.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_neutrino.h>
#include <constants.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

size_t camb_neutrino_count(double accuracy)
{
  if (!isfinite(accuracy) || accuracy <= 0. ||
      accuracy * 10. >= (double)INT_MAX + .5)
    return 0;
  if (accuracy <= 1.)
    return 3;
  if (accuracy <= 2.)
    return 4;
  if (accuracy <= 3.)
    return 5;
  return (size_t)round(accuracy * 10.);
}

int camb_neutrino_rule(double accuracy, camb_neutrino_node_t *nodes,
		       size_t capacity)
{
  size_t count = camb_neutrino_count(accuracy);

  if (!nodes || !count || capacity < count)
    return 1;
  if (count <= 5) {
    size_t row = count - 3;

    for (size_t i = 0; i < count; ++i) {
      nodes[i].q = accepted_constants.camb_neutrino_fits.optimized_q[row][i];
      nodes[i].weight =
	  accepted_constants.camb_neutrino_fits.optimized_weight[row][i] /
	  accepted_constants.camb_neutrino.fermi_dirac_integral;
    }
    return 0;
  }

  /* Preserve the integer division and single-precision spacing in CAMB.
	 */
  double step = (float)(12 + count / 5) / (float)count;

  for (size_t i = 0; i < count; ++i) {
    double q = (i + .5) * step;
    double derivative = q / (1. + exp(-q));

    nodes[i].q = q;
    nodes[i].weight = step * q * q * q / (exp(q) + 1.) * (.25 * derivative) /
		      accepted_constants.camb_neutrino.fermi_dirac_integral;
  }
  return 0;
}

struct camb_neutrino_background_t {
  double *density, *pressure;
  double *density_slope, *pressure_slope;
  double *density_curvature;
};

static double momentum_integral(const double *y, size_t steps, double step)
{
  const size_t last = steps;
  double end_slope = (11. * y[last] - 18. * y[last - 1] + 9. * y[last - 2] -
		      2. * y[last - 3]) /
		     6.;
  double sum = .5 * y[last] - end_slope / 12.;

  for (size_t i = 1; i < last; ++i)
    sum += y[i];
  /* CAMB approximates the exponential tail beyond q=30 by the last
	 * integrand value divided by the grid spacing.
	 */
  return (sum + y[last] / step) /
	 accepted_constants.camb_neutrino.fermi_dirac_integral;
}

static void thermal_sample(double am, size_t steps, double step, double *rho,
			   double *p, double *density, double *pressure)
{
  for (size_t i = 1; i <= steps; ++i) {
    double q = step * i, ratio = am / q;
    double speed = 1. / sqrt(1. + ratio * ratio);
    double weighted = step * q * q * q / (exp(q) + 1.);

    rho[i] = weighted / speed;
    p[i] = weighted * speed;
  }
  *density = momentum_integral(rho, steps, step);
  *pressure = momentum_integral(p, steps, step) / 3.;
}

/* Spline derivatives with respect to the uniformly spaced grid index. */
static void thermal_slopes(const double *y, double *slope, const double *g,
			   size_t count)
{
  const size_t last = count - 1;

  slope[0] = (-10. * y[0] + 15. * y[1] - 6. * y[2] + y[3]) / 6.;
  slope[last] =
      (10. * y[last] - 15. * y[last - 1] + 6. * y[last - 2] - y[last - 3]) / 6.;
  for (size_t i = 1; i < last; ++i)
    slope[i] = g[i] * (3. * (y[i + 1] - y[i - 1]) - slope[i - 1]);
  for (size_t i = last; i > 0; --i)
    slope[i - 1] -= g[i - 1] * slope[i];
}

camb_neutrino_background_t *camb_neutrino_background_create(void)
{
  const size_t thermal_nodes =
      policy_constants.camb_neutrino.thermal_node_count;
  const size_t momentum_steps =
      policy_constants.camb_neutrino.momentum_step_count;
  const double momentum_step =
      policy_constants.camb_neutrino.momentum_grid_step;
  camb_neutrino_background_t *table;
  double *g, *scratch;

  if (thermal_nodes < 4 || momentum_steps < 3 ||
      thermal_nodes > SIZE_MAX / sizeof(double) ||
      momentum_steps > SIZE_MAX / (2 * sizeof(double)) - 1)
    return NULL;
  table = calloc(1, sizeof *table);
  if (!table)
    return NULL;
  table->density = malloc(thermal_nodes * sizeof *table->density);
  table->pressure = malloc(thermal_nodes * sizeof *table->pressure);
  table->density_slope = malloc(thermal_nodes * sizeof *table->density_slope);
  table->pressure_slope = malloc(thermal_nodes * sizeof *table->pressure_slope);
  table->density_curvature =
      malloc(thermal_nodes * sizeof *table->density_curvature);
  g = calloc(thermal_nodes, sizeof *g);
  scratch = malloc(2 * (momentum_steps + 1) * sizeof *scratch);
  if (!table->density || !table->pressure || !table->density_slope ||
      !table->pressure_slope || !table->density_curvature || !g || !scratch) {
    free(g);
    free(scratch);
    camb_neutrino_background_free(table);
    return NULL;
  }
  double *rho = scratch, *p = scratch + momentum_steps + 1;
  for (size_t i = 0; i < thermal_nodes; ++i) {
    if (i)
      g[i] = 1. / (4. - g[i - 1]);
    thermal_sample(policy_constants.camb_neutrino.thermal_grid_min +
		       i * policy_constants.camb_neutrino.thermal_grid_step,
		   momentum_steps, momentum_step, rho, p, &table->density[i],
		   &table->pressure[i]);
  }
  thermal_slopes(table->density, table->density_slope, g, thermal_nodes);
  thermal_slopes(table->pressure, table->pressure_slope, g, thermal_nodes);
  thermal_slopes(table->density_slope, table->density_curvature, g,
		 thermal_nodes);
  free(g);
  free(scratch);
  return table;
}

void camb_neutrino_background_free(camb_neutrino_background_t *table)
{
  if (!table)
    return;
  free(table->density);
  free(table->pressure);
  free(table->density_slope);
  free(table->pressure_slope);
  free(table->density_curvature);
  free(table);
}

static double interpolate(const double *y, const double *slope, size_t i,
			  double t)
{
  double delta = y[i + 1] - y[i];

  return y[i] +
	 t * (slope[i] + t * (3. * delta - 2. * slope[i] - slope[i + 1] +
			      t * (slope[i] + slope[i + 1] - 2. * delta)));
}

static void thermal_relativistic(double am, camb_neutrino_thermal_t *result)
{
  const double correction =
      accepted_constants.camb_neutrino_fits.rel_w_base_coeff; /* 5/(7 pi^2) */
  double am2 = am * am;

  result->density = 1. + correction * am2;
  result->pressure = (2. - result->density) / 3.;
  result->density_log_a_derivative = 0.;
  if (am > 0.) {
    double log_am = log(am);

    result->density_log_a_derivative =
	am2 *
	(2. * correction +
	 am2 * (accepted_constants.camb_neutrino_fits.rel_p_log_coeff * log_am +
		accepted_constants.camb_neutrino_fits.rel_p_const_coeff -
		accepted_constants.camb_neutrino_fits.rel_p_lin_coeff * am));
    if (am >= policy_constants.camb_numerical.neutrino_mass_series_transition) {
      result->density +=
	  am2 * am2 *
	  (accepted_constants.camb_neutrino_fits.rel_q_log_coeff * log_am -
	   accepted_constants.camb_neutrino_fits.rel_q_const_coeff -
	   accepted_constants.camb_neutrino_fits.rel_q_lin_coeff * am);
      result->pressure =
	  (1. +
	   am2 *
	       (-correction +
		am2 * (-accepted_constants.camb_neutrino_fits.rel_w_log_coeff *
			   log_am -
		       accepted_constants.camb_neutrino_fits.rel_w_const_coeff +
		       accepted_constants.camb_neutrino_fits.rel_w_lin_coeff *
			   am))) /
	  3.;
    }
  }
}

static void thermal_nonrelativistic(double am, camb_neutrino_thermal_t *result)
{
  double inverse = 1. / am, inverse2 = inverse * inverse;
  double norm = accepted_constants.camb_neutrino_fits.nr_energy_coeff /
		accepted_constants.camb_neutrino.fermi_dirac_integral;
  double leading = accepted_constants.camb_neutrino.zeta3 * am;
  double kinetic = accepted_constants.camb_neutrino_fits.nr_kinetic_coeff *
		   accepted_constants.camb_neutrino.zeta5,
	 higher = accepted_constants.camb_neutrino_fits.nr_higher_coeff *
		  accepted_constants.camb_neutrino.zeta7 * inverse2;

  result->density = norm * (leading + (kinetic - higher) * inverse);
  result->pressure =
      (accepted_constants.camb_neutrino_fits.nr_kinetic_coeff /
       accepted_constants.camb_neutrino.fermi_dirac_integral) *
      (accepted_constants.camb_neutrino.zeta5 -
       accepted_constants.camb_neutrino_fits.nr_pressure_higher_coeff *
	   accepted_constants.camb_neutrino.zeta7 * inverse2) *
      inverse;
  result->density_log_a_derivative =
      norm * (leading + (-kinetic + 3. * higher) * inverse);
}

int camb_neutrino_thermal(const camb_neutrino_background_t *table, double am,
			  camb_neutrino_thermal_t *out)
{
  camb_neutrino_thermal_t result;

  if (!table || !out || !isfinite(am) || am < 0.)
    return 1;
  if (am < policy_constants.camb_neutrino.relativistic_series_limit) {
    thermal_relativistic(am, &result);
  } else if (am > policy_constants.camb_neutrino.nonrelativistic_series_limit) {
    thermal_nonrelativistic(am, &result);
  } else {
    double position = (am - policy_constants.camb_neutrino.thermal_grid_min) /
		      policy_constants.camb_neutrino.thermal_grid_step;
    size_t i = (size_t)position;
    double t = position - i;

    result.density = interpolate(table->density, table->density_slope, i, t);
    result.pressure = interpolate(table->pressure, table->pressure_slope, i, t);
    result.density_log_a_derivative =
	(am / policy_constants.camb_neutrino.thermal_grid_step) *
	interpolate(table->density_slope, table->density_curvature, i, t);
    /* CAMB uses different inequalities for the derivative at the
		 * seams. */
    if (am == policy_constants.camb_neutrino.relativistic_series_limit ||
	am == policy_constants.camb_neutrino.nonrelativistic_series_limit) {
      camb_neutrino_thermal_t limit;
      if (am == policy_constants.camb_neutrino.relativistic_series_limit)
	thermal_relativistic(am, &limit);
      else
	thermal_nonrelativistic(am, &limit);
      result.density = limit.density;
      result.pressure = limit.pressure;
    }
  }
  *out = result;
  return 0;
}

int camb_neutrino_stress(const camb_neutrino_node_t *nodes, size_t count,
			 const camb_neutrino_multipoles_t *resolved,
			 size_t resolved_count,
			 const camb_neutrino_multipoles_t *massless,
			 const camb_neutrino_multipoles_t *correction,
			 double mass, double a, double conformal_hubble,
			 camb_neutrino_stress_t *out)
{
  camb_neutrino_stress_t stress = {0};

  if (!out || !nodes || !count || resolved_count > count ||
      (resolved_count && !resolved) ||
      (resolved_count < count && (!massless || !correction)) ||
      !isfinite(mass) || mass < 0. || !isfinite(a) || a < 0. ||
      !isfinite(conformal_hubble))
    return 1;
  for (size_t i = 0; i < count; ++i) {
    camb_neutrino_multipoles_t multipoles;
    double q = nodes[i].q, weight = nodes[i].weight;
    double ratio, speed, speed_dot;

    if (!isfinite(q) || q <= 0. || !isfinite(weight) || weight < 0.)
      return 1;
    ratio = (a * mass) / q;
    speed = 1. / hypot(1., ratio);
    speed_dot = -speed * (1. - speed * speed) * conformal_hubble;
    if (i < resolved_count) {
      multipoles = resolved[i];
    } else {
      double mass_ratio = mass / q;
      double scale = .5 * mass_ratio * mass_ratio;
      multipoles.monopole = massless->monopole + scale * correction->monopole;
      multipoles.dipole = massless->dipole + scale * correction->dipole;
      multipoles.quadrupole =
	  massless->quadrupole + scale * correction->quadrupole;
      multipoles.quadrupole_dot =
	  massless->quadrupole_dot + scale * correction->quadrupole_dot;
    }
    stress.density += weight * multipoles.monopole / speed;
    stress.flux += weight * multipoles.dipole;
    stress.pressure += weight * multipoles.monopole * speed;
    stress.shear += weight * multipoles.quadrupole * speed;
    stress.shear_dot += weight * (multipoles.quadrupole_dot * speed +
				  multipoles.quadrupole * speed_dot);
  }
  stress.pressure /= 3.;
  if (!isfinite(stress.density) || !isfinite(stress.flux) ||
      !isfinite(stress.pressure) || !isfinite(stress.shear) ||
      !isfinite(stress.shear_dot))
    return 1;
  *out = stress;
  return 0;
}

static int hierarchy_valid(const camb_neutrino_mode_t *mode,
			   const double *moments, size_t count,
			   const double *derivatives)
{
  return mode && mode->k > 0. && isfinite(mode->k) &&
	 isfinite(mode->curvature) && isfinite(mode->radial_inverse) &&
	 moments && derivatives && count >= 3;
}

static double streaming(const camb_neutrino_mode_t *mode, size_t index,
			const double *moments)
{
  double ell = (double)index;
  double curvature_ratio = (mode->curvature / mode->k) / mode->k;
  double upper_factor = 1. - curvature_ratio * ell * (ell + 2.);

  return mode->k / (2. * ell + 1.) *
	 (ell * moments[index - 1] -
	  (ell + 1.) * upper_factor * moments[index + 1]);
}

int camb_neutrino_rhs(const camb_neutrino_mode_t *mode, double speed, double z,
		      double shear, const double *moments, size_t count,
		      double *derivatives)
{
  if (!hierarchy_valid(mode, moments, count, derivatives) ||
      !(speed > 0. && speed <= 1.) || !isfinite(z) || !isfinite(shear))
    return 1;
  derivatives[0] = -mode->k * (4. / 3. * z + speed * moments[1]);
  derivatives[1] = speed * streaming(mode, 1, moments);
  if (count == 3) {
    /* CAMB's special closure when the quadrupole is the last
		 * moment. */
    derivatives[2] = -derivatives[0] - 3. * mode->radial_inverse * moments[2];
    return 0;
  }
  derivatives[2] =
      speed * streaming(mode, 2, moments) + mode->k * (8. / 15.) * shear;
  for (size_t ell = 3; ell < count - 1; ++ell)
    derivatives[ell] = speed * streaming(mode, ell, moments);
  derivatives[count - 1] = mode->k * speed * moments[count - 2] -
			   count * mode->radial_inverse * moments[count - 1];
  return 0;
}

int camb_neutrino_correction_rhs(const camb_neutrino_mode_t *mode, double a,
				 const double *massless,
				 const double *correction, size_t count,
				 double *derivatives)
{
  if (!hierarchy_valid(mode, correction, count, derivatives) || !massless ||
      !(a >= 0. && a <= 1.))
    return 1;

  double a2 = a * a;

  derivatives[0] = mode->k * (a2 * massless[1] - correction[1]);
  for (size_t ell = 1; ell < count - 1; ++ell)
    derivatives[ell] =
	streaming(mode, ell, correction) - a2 * streaming(mode, ell, massless);
  derivatives[count - 1] =
      mode->k * (correction[count - 2] - a2 * massless[count - 2]) -
      count * mode->radial_inverse * correction[count - 1];
  return 0;
}

static int fluid_finite(const camb_neutrino_fluid_t *fluid)
{
  return isfinite(fluid->density) && isfinite(fluid->pressure) &&
	 isfinite(fluid->flux) && isfinite(fluid->shear);
}

int camb_neutrino_fluid_start(const camb_neutrino_node_t *nodes, size_t count,
			      const double *moments, size_t stride, double mass,
			      double a, double density,
			      camb_neutrino_fluid_t *fluid,
			      camb_neutrino_closure_t *closure)
{
  camb_neutrino_fluid_t initial = {0};
  camb_neutrino_closure_t scaled = {0};

  if (!nodes || !moments || !fluid || !closure || !count || stride < 3 ||
      count > SIZE_MAX / sizeof *moments / stride || !isfinite(mass) ||
      mass < 0. || !isfinite(a) || a <= 0. || !isfinite(density) ||
      density <= 0.)
    return 1;
  for (size_t i = 0; i < count; ++i) {
    const double *multipoles = moments + i * stride;
    double q = nodes[i].q, weight = nodes[i].weight;
    double speed, weight_speed2;

    if (!isfinite(q) || q <= 0. || !isfinite(weight) || weight < 0.)
      return 1;
    speed = 1. / hypot(1., a * mass / q);
    weight_speed2 = weight * speed * speed;
    initial.density += weight * multipoles[0] / speed;
    initial.pressure += weight * speed * multipoles[0];
    initial.flux += weight * multipoles[1];
    initial.shear += weight * speed * multipoles[2];
    scaled.g11_scaled += weight_speed2 * multipoles[1];
    if (stride > 3)
      scaled.g30_scaled += weight_speed2 * multipoles[3];
  }
  initial.density /= density;
  initial.pressure /= 3. * density;
  initial.flux /= density;
  initial.shear /= density;
  scaled.g11_scaled *= a * a * a / density;
  scaled.g30_scaled *= a * a * a / density;
  if (!fluid_finite(&initial) || !isfinite(scaled.g11_scaled) ||
      !isfinite(scaled.g30_scaled))
    return 1;
  *fluid = initial;
  *closure = scaled;
  return 0;
}

int camb_neutrino_fluid_rhs(const camb_neutrino_mode_t *mode,
			    const camb_neutrino_fluid_t *fluid,
			    const camb_neutrino_closure_t *closure, double a,
			    double w, double conformal_hubble, double z,
			    double shear, camb_neutrino_fluid_t *derivatives)
{
  camb_neutrino_fluid_t rhs;
  double k, curvature_ratio, kf1, kf2, a3, g11, g30;

  if (!mode || !fluid || !closure || !derivatives || !isfinite(mode->k) ||
      mode->k <= 0. || !isfinite(mode->curvature) || !isfinite(a) || a <= 0. ||
      !isfinite(w) || w < 0. || w > 1. / 3. || !isfinite(conformal_hubble) ||
      !isfinite(z) || !isfinite(shear))
    return 1;
  k = mode->k;
  curvature_ratio = (mode->curvature / k) / k;
  kf1 = 1. - 3. * curvature_ratio;
  kf2 = 1. - 8. * curvature_ratio;
  a3 = a * a * a;
  g11 = closure->g11_scaled / a3;
  g30 = closure->g30_scaled / a3;

  rhs.density = -k * z * (1. + w) +
		3. * conformal_hubble * (w * fluid->density - fluid->pressure) -
		k * fluid->flux;
  rhs.pressure = (3. * w - 2.) * conformal_hubble * fluid->pressure -
		 (5. / 3.) * k * z * w - (k / 3.) * g11;
  rhs.flux = (3. * w - 1.) * conformal_hubble * fluid->flux -
	     k * ((2. / 3.) * kf1 * fluid->shear - fluid->pressure);
  rhs.shear = (3. * w - 2.) * conformal_hubble * fluid->shear +
	      2. * w * k * shear - (k / 5.) * (3. * kf2 * g30 - 2. * g11);
  if (!fluid_finite(&rhs))
    return 1;
  *derivatives = rhs;
  return 0;
}
