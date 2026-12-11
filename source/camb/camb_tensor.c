/* Port of CAMB 1.6.6 initialt and derivst from equations.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_tensor.h>
#include <math.h>

static int tensor_mode_valid(const camb_neutrino_mode_t *mode)
{
  return mode && isfinite(mode->k) && mode->k > 0. &&
	 isfinite(mode->curvature) && isfinite(mode->radial_inverse);
}

int camb_tensor_initial(const camb_neutrino_mode_t *mode, double eta,
			double relativistic_neutrino_fraction,
			camb_tensor_metric_t *metric, double massless[2])
{
  double rv = relativistic_neutrino_fraction;
  double ratio, electric_weyl, x;

  if (!tensor_mode_valid(mode) || !isfinite(eta) || eta <= 0. ||
      !(rv >= 0. && rv <= 1.) || !metric || !massless)
    return 1;
  x = mode->k * eta;
  ratio = (mode->curvature / mode->k) / mode->k;
  electric_weyl = -(1. + 2. * ratio) * (2. * rv + 10.) / (4. * rv + 15.);
  metric->metric = 1.;
  metric->shear = -2.5 / (rv + 5.) * x * electric_weyl;
  massless[0] = -(2. / 3.) / (rv + 5.) * x * x * electric_weyl;
  massless[1] = -(2. / 21.) / (rv + 5.) * x * x * x * electric_weyl;
  return 0;
}

static double upward(double k, double curvature, double ell)
{
  double spin = (ell + 3.) * (ell - 1.) / (ell + 1.);
  double kf = 1. - curvature * ((ell + 1.) * (ell + 1.) - 3.);

  return k / (2. * ell + 1.) * spin * kf;
}

static void intensity_rhs(const camb_neutrino_mode_t *mode, double curvature,
			  double speed, double shear, double opacity,
			  double polter, const double *y, size_t count,
			  double *out)
{
  double k = mode->k;

  out[0] = (8. / 15.) * k * shear - opacity * (y[0] - polter);
  if (count == 1)
    return;
  out[0] -= speed * upward(k, curvature, 2.) * y[1];
  for (size_t i = 1; i + 1 < count; ++i) {
    double ell = (double)i + 2.;

    out[i] = speed * (k * ell / (2. * ell + 1.) * y[i - 1] -
		      upward(k, curvature, ell) * y[i + 1]) -
	     opacity * y[i];
  }
  double ell = (double)count + 1.;

  out[count - 1] = k * speed * ell / (ell - 2.) * y[count - 2] -
		   ((ell + 3.) * mode->radial_inverse + opacity) * y[count - 1];
}

int camb_tensor_neutrino_rhs(const camb_neutrino_mode_t *mode, double speed,
			     double shear, const double *moments, size_t count,
			     double *out)
{
  if (!tensor_mode_valid(mode) || !(speed > 0. && speed <= 1.) ||
      !isfinite(shear) || !moments || !count || !out)
    return 1;
  double curvature = (mode->curvature / mode->k) / mode->k;

  intensity_rhs(mode, curvature, speed, shear, 0., 0., moments, count, out);
  return 0;
}

static void polarization_rhs(double k, double curvature, double opacity,
			     double polter,
			     const camb_tensor_hierarchy_t *hierarchy,
			     const camb_tensor_derivatives_t *dot)
{
  double auxiliary = sqrt(1. + 3. * curvature);
  const double *electric = hierarchy->electric, *magnetic = hierarchy->magnetic;
  size_t count = hierarchy->polarization;

  for (size_t i = 0; i < count; ++i) {
    double ell = (double)i + 2.;
    double spin = (ell + 3.) * (ell - 1.) / (ell + 1.);
    double mix = 4. * k / (ell * (ell + 1.)) * auxiliary;
    double lower = k * ell / (2. * ell + 1.);
    double upper = upward(k, curvature, ell) * spin / (ell + 1.);

    dot->electric[i] = -opacity * electric[i] + mix * magnetic[i];
    dot->magnetic[i] = -opacity * magnetic[i] - mix * electric[i];
    if (i) {
      dot->electric[i] += lower * electric[i - 1];
      dot->magnetic[i] += lower * magnetic[i - 1];
    } else {
      dot->electric[i] += opacity * polter;
    }
    if (i + 1 < count) {
      dot->electric[i] -= upper * electric[i + 1];
      dot->magnetic[i] -= upper * magnetic[i + 1];
    }
  }
}

int camb_tensor_rhs(const camb_neutrino_mode_t *mode,
		    const camb_tensor_background_t *background,
		    const camb_tensor_metric_t *metric,
		    const camb_tensor_hierarchy_t *hierarchy,
		    int tight_coupling, camb_tensor_metric_t *metric_dot,
		    const camb_tensor_derivatives_t *derivatives,
		    camb_tensor_source_t *source)
{
  double k, curvature, pig, polter, stress;

  if (!tensor_mode_valid(mode) || !background || !metric || !hierarchy ||
      !metric_dot || !derivatives || !source || !isfinite(metric->metric) ||
      !isfinite(metric->shear) || !isfinite(background->opacity) ||
      background->opacity < 0. || !isfinite(background->conformal_hubble) ||
      (tight_coupling && background->opacity == 0.) ||
      (hierarchy->neutrinos &&
       (!hierarchy->massless || !derivatives->massless)))
    return 1;
  k = mode->k;
  curvature = (mode->curvature / k) / k;
  if (!(1. + 3. * curvature >= 0.))
    return 1;
  if (tight_coupling) {
    pig = (32. / 45.) * (k / background->opacity) * metric->shear;
    polter = .25 * pig;
  } else {
    if (!hierarchy->photons || !hierarchy->temperature ||
	!derivatives->temperature || !hierarchy->polarization ||
	!hierarchy->electric || !hierarchy->magnetic ||
	!derivatives->electric || !derivatives->magnetic)
      return 1;
    pig = hierarchy->temperature[0];
    polter = .1 * pig + .6 * hierarchy->electric[0];
    intensity_rhs(mode, curvature, 1., metric->shear, background->opacity,
		  polter, hierarchy->temperature, hierarchy->photons,
		  derivatives->temperature);
    polarization_rhs(k, curvature, background->opacity, polter, hierarchy,
		     derivatives);
  }
  stress = background->photon_density * pig + background->massive_shear;
  if (hierarchy->neutrinos) {
    stress += background->massless_density * hierarchy->massless[0];
    intensity_rhs(mode, curvature, 1., metric->shear, 0., 0.,
		  hierarchy->massless, hierarchy->neutrinos,
		  derivatives->massless);
  }
  metric_dot->metric = -k * metric->shear;
  metric_dot->shear = -2. * background->conformal_hubble * metric->shear +
		      k * metric->metric * (1. + 2. * curvature) - stress / k;
  *source = (camb_tensor_source_t){metric->shear, polter};
  return !isfinite(metric_dot->shear);
}
