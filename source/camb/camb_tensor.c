/* Port of CAMB initialt and derivst from equations.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_tensor.h>
#include <equations.h>
#include <helpers/real.h>

/** Validate that a tensor mode descriptor has positive finite k and finite geometry fields.
 * @param mode Wave mode parameters to check.
 * @return Nonzero if valid, zero otherwise.
 */
static int tensor_mode_valid(const camb_hierarchy_mode_t* mode) {
  return mode && real_isfinite(mode->k) && mode->k > 0. && real_isfinite(mode->curvature) &&
         real_isfinite(mode->radial_inverse);
}

/* Compute early-time tensor initial conditions for unit initial metric amplitude.
 * Tensor k is sqrt(q^2 - 3K). The massless array receives the seeded
 * quadrupole and octupole, in that order.
 */
int camb_tensor_initial(const camb_hierarchy_mode_t* mode, real_t eta, real_t relativistic_neutrino_fraction,
                        camb_tensor_metric_t* metric, real_t massless[2]) {
  real_t rv = relativistic_neutrino_fraction;
  real_t ratio, electric_weyl, x;

  if (!tensor_mode_valid(mode) || !real_isfinite(eta) || eta <= 0. || !(rv >= 0. && rv <= 1.) || !metric || !massless)
    return 1;
  x = mode->k * eta;
  ratio = (mode->curvature / mode->k) / mode->k;
  electric_weyl = -(1. + 2. * ratio) * (2. * rv + 10.) / (4. * rv + 15.);
  metric->metric = 1.;
  metric->shear = -REAL_C(2.5) / (rv + 5.) * x * electric_weyl;
  massless[0] = -(REAL_C(2.) / 3.) / (rv + 5.) * x * x * electric_weyl;
  massless[1] = -(REAL_C(2.) / 21.) / (rv + 5.) * x * x * x * electric_weyl;
  return 0;
}

/** Compute the upward multipole coupling coefficient for tensor intensity equations.
 * @param k Physical tensor wavenumber in Mpc^-1.
 * @param curvature Dimensionless curvature parameter K / k^2.
 * @param ell Multipole order (>= 2).
 * @return Upward streaming coupling coefficient in Mpc^-1.
 */
static real_t upward(real_t k, real_t curvature, real_t ell) {
  real_t spin = (ell + 3.) * (ell - 1.) / (ell + 1.);
  real_t kf = equation_tensor_coupling(curvature, ell);

  return k / (2. * ell + 1.) * spin * kf;
}

/** Evaluate tensor intensity hierarchy derivatives starting at ell=2.
 * @param mode Wave mode parameters.
 * @param curvature Dimensionless curvature parameter K / k^2.
 * @param speed Particle speed v/c (1 for massless species and photons).
 * @param shear Tensor metric shear h'.
 * @param opacity Thomson scattering opacity in Mpc^-1 (0 for neutrinos).
 * @param polter Quadrupole polarization source term P (0 for neutrinos).
 * @param y Input multipoles starting at ell=2 with count entries.
 * @param count Number of multipoles (at least 1).
 * @param out Output derivatives with count entries.
 */
static void intensity_rhs(const camb_hierarchy_mode_t* mode, real_t curvature, real_t speed, real_t shear,
                          real_t opacity, real_t polter, const real_t* y, size_t count, real_t* out) {
  real_t k = mode->k;

  out[0] = (REAL_C(8.) / 15.) * k * shear - opacity * (y[0] - polter);
  if (count == 1) return;
  out[0] -= speed * upward(k, curvature, 2.) * y[1];
  for (size_t i = 1; i + 1 < count; ++i) {
    real_t ell = (real_t)i + 2.;

    out[i] = speed * (k * ell / (2. * ell + 1.) * y[i - 1] - upward(k, curvature, ell) * y[i + 1]) - opacity * y[i];
  }
  real_t ell = (real_t)count + 1.;

  out[count - 1] =
      k * speed * ell / (ell - 2.) * y[count - 2] - ((ell + 3.) * mode->radial_inverse + opacity) * y[count - 1];
}

int camb_tensor_neutrino_rhs(const camb_hierarchy_mode_t* mode, real_t speed, real_t shear, const real_t* moments,
                             size_t count, real_t* out) {
  if (!tensor_mode_valid(mode) || !(speed > 0. && speed <= 1.) || !real_isfinite(shear) || !moments || !count || !out)
    return 1;
  real_t curvature = (mode->curvature / mode->k) / mode->k;

  intensity_rhs(mode, curvature, speed, shear, 0., 0., moments, count, out);
  return 0;
}

/** Evaluate coupled tensor E- and B-mode polarization derivatives starting at ell=2.
 * @param k Physical tensor wavenumber in Mpc^-1.
 * @param curvature Dimensionless curvature parameter K / k^2.
 * @param opacity Thomson scattering opacity in Mpc^-1.
 * @param polter Quadrupole polarization source term P.
 * @param hierarchy Input E- and B-mode multipole slices.
 * @param dot Output E- and B-mode derivative slices.
 */
static void polarization_rhs(real_t k, real_t curvature, real_t opacity, real_t polter,
                             const camb_tensor_hierarchy_t* hierarchy, const camb_tensor_derivatives_t* dot) {
  real_t auxiliary = real_sqrt(1. + 3. * curvature);
  const real_t *electric = hierarchy->electric, *magnetic = hierarchy->magnetic;
  size_t count = hierarchy->polarization;

  for (size_t i = 0; i < count; ++i) {
    real_t ell = (real_t)i + 2.;
    real_t spin = (ell + 3.) * (ell - 1.) / (ell + 1.);
    real_t mix = 4. * k / (equation_ell_factor(ell)) * auxiliary;
    real_t lower = k * ell / (2. * ell + 1.);
    real_t upper = upward(k, curvature, ell) * spin / (ell + 1.);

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

int camb_tensor_rhs(const camb_hierarchy_mode_t* mode, const camb_tensor_background_t* background,
                    const camb_tensor_metric_t* metric, const camb_tensor_hierarchy_t* hierarchy, int tight_coupling,
                    camb_tensor_metric_t* metric_dot, const camb_tensor_derivatives_t* derivatives,
                    camb_tensor_source_t* source) {
  real_t k, curvature, pig, polter, stress;

  if (!tensor_mode_valid(mode) || !background || !metric || !hierarchy || !metric_dot || !derivatives || !source ||
      !real_isfinite(metric->metric) || !real_isfinite(metric->shear) || !real_isfinite(background->opacity) ||
      background->opacity < 0. || !real_isfinite(background->conformal_hubble) ||
      (tight_coupling && background->opacity == 0.) ||
      (hierarchy->neutrinos && (!hierarchy->massless || !derivatives->massless)))
    return 1;
  k = mode->k;
  curvature = (mode->curvature / k) / k;
  if (!(1. + 3. * curvature >= 0.)) return 1;
  if (tight_coupling) {
    pig = (REAL_C(32.) / 45.) * (k / background->opacity) * metric->shear;
    polter = .25 * pig;
  } else {
    if (!hierarchy->photons || !hierarchy->temperature || !derivatives->temperature || !hierarchy->polarization ||
        !hierarchy->electric || !hierarchy->magnetic || !derivatives->electric || !derivatives->magnetic)
      return 1;
    pig = hierarchy->temperature[0];
    polter = equation_polarization_source(pig, hierarchy->electric[0]);
    intensity_rhs(mode, curvature, 1., metric->shear, background->opacity, polter, hierarchy->temperature,
                  hierarchy->photons, derivatives->temperature);
    polarization_rhs(k, curvature, background->opacity, polter, hierarchy, derivatives);
  }
  stress = background->photon_density * pig + background->massive_shear;
  if (hierarchy->neutrinos) {
    stress += background->massless_density * hierarchy->massless[0];
    intensity_rhs(mode, curvature, 1., metric->shear, 0., 0., hierarchy->massless, hierarchy->neutrinos,
                  derivatives->massless);
  }
  metric_dot->metric = -k * metric->shear;
  metric_dot->shear =
      -2. * background->conformal_hubble * metric->shear + k * metric->metric * (1. + 2. * curvature) - stress / k;
  *source = (camb_tensor_source_t){metric->shear, polter};
  return !real_isfinite(metric_dot->shear);
}
