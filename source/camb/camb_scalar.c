/* Scalar Einstein constraints and species equations from CAMB.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_21cm.h>
#include <camb/camb_scalar.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>

/** Advance the radiation temperature multipole RHS starting at ell=2.
 * @param mode Wave mode parameters (physical wavenumber and radial inverse).
 * @param curvature Dimensionless curvature parameter K / k^2.
 * @param shear Scalar metric shear sigma.
 * @param opacity Thomson scattering opacity in Mpc^-1.
 * @param polarization_source Quadrupole polarization source term P.
 * @param modes Active fitted intensity modes, zero for explicit multipoles.
 * @param y Input multipole array starting at ell=0 with count entries.
 * @param count Number of multipoles in y and dot (at least 3).
 * @param dot Output derivative array with entries 2..count-1 written.
 * @return Zero for a valid hierarchy, one for an inconsistent fit.
 */
static int radiation_rhs(const camb_hierarchy_mode_t* mode, real_t curvature, real_t shear, real_t opacity,
                         real_t polarization_source, unsigned modes, const real_t* y, size_t count, real_t* dot) {
  real_t k = mode->k;

  dot[2] = equation_scalar_streaming(k, curvature, 2., y[1], count > 3 ? y[3] : 0.) +
           CAMB_PHOTON_QUADRUPOLE_SCALAR_COUPLING * k * shear - opacity * (y[2] - polarization_source);
  if (modes && count > 3) {
    if (count != CAMB_HIERARCHY_TAIL_FIRST + 2 * modes) return 1;
    return camb_hierarchy_tail(modes, 0, k, curvature, opacity, y + 2, count - 2, dot + 2);
  }
  for (size_t ell = 3; ell + 1 < count; ++ell)
    dot[ell] = equation_scalar_streaming(k, curvature, (real_t)ell, y[ell - 1], y[ell + 1]) - opacity * y[ell];
  if (count > 3) {
    real_t ell = (real_t)(count - 1);
    dot[count - 1] = equation_scalar_closed_end(curvature, ell)
                         ? k * ell / (2. * ell + 1.) * y[count - 2] - opacity * y[count - 1]
                         : k * y[count - 2] - (count * mode->radial_inverse + opacity) * y[count - 1];
  }
  return 0;
}

/** Advance the E-mode polarization multipole RHS starting at ell=2.
 * @param mode Wave mode parameters (physical wavenumber and radial inverse).
 * @param curvature Dimensionless curvature parameter K / k^2.
 * @param opacity Thomson scattering opacity in Mpc^-1.
 * @param source Quadrupole polarization source term P.
 * @param y Input polarization multipoles starting at ell=2 with count entries.
 * @param count Number of polarization multipoles (at least 1).
 * @param dot Output derivative array with count entries.
 * @return Zero for a valid hierarchy, one for an inconsistent fit.
 */
static int polarization_rhs(const camb_hierarchy_mode_t* mode, real_t curvature, real_t opacity, real_t source,
                            const real_t* y, size_t count, real_t* dot) {
  real_t k = mode->k;

  dot[0] = -opacity * (y[0] - source);
  if (count == 1) return 0;
  dot[0] -= (k / 3.) * equation_scalar_curvature_factor(curvature, 2.) * y[1];
  unsigned modes = mode->tails.polarization;
  if (modes) {
    if (camb_hierarchy_tail(modes, 1, k, curvature, opacity, y, count, dot)) return 1;
    /* A line hierarchy reserves as many E slots as intensity slots. */
    for (size_t i = 2 + 2 * modes; i < count; ++i) dot[i] = 0.;
    return 0;
  }
  for (size_t i = 1; i + 1 < count; ++i) {
    real_t ell = (real_t)i + 2.;
    real_t e_factor = (ell + 3.) * (ell - 1.) / (ell + 1.);

    dot[i] = k / (2. * ell + 1.) *
                 (ell * y[i - 1] - e_factor * equation_scalar_curvature_factor(curvature, ell) * y[i + 1]) -
             opacity * y[i];
  }
  real_t ell = (real_t)count + 1.;

  dot[count - 1] =
      equation_scalar_closed_end(curvature, ell)
          ? k * ell / (2. * ell + 1.) * y[count - 2] - opacity * y[count - 1]
          : k * ell / (ell - 2.) * y[count - 2] - (opacity + (ell + 3.) * mode->radial_inverse) * y[count - 1];
  return 0;
}

int camb_21cm_hierarchy_rhs(real_t k, real_t eta, real_t opacity, real_t polarization_closure,
                            const camb_21cm_hierarchy_source_t* source, const real_t* photon, const real_t* intensity,
                            const real_t* polarization, size_t count, real_t* intensity_dot, real_t* polarization_dot) {
  if (!(k > 0.) || !real_isfinite(k) || !(eta > 0.) || !real_isfinite(eta) || !(opacity >= 0.) ||
      !real_isfinite(opacity) || !(polarization_closure > 0.) || !real_isfinite(polarization_closure) || !source ||
      !photon || !intensity || !polarization || count < 4 || !intensity_dot || !polarization_dot)
    return 1;
  const camb_hierarchy_mode_t mode = {.k = k, .radial_inverse = REAL_C(1.) / eta, .tails = source->tails};
  real_t scatter = equation_polarization_source(intensity[2], polarization[0]);
  real_t radiation_weight = source->radiation_window;
  real_t velocity_weight = source->velocity_window;
  intensity_dot[0] = -k * intensity[1] + source->brightness_window * source->density +
                     radiation_weight * source->spin_source + (k / 3.) * source->expansion * velocity_weight;
  intensity_dot[1] = equation_scalar_streaming(k, 0., 1., intensity[0], intensity[2]) - opacity * intensity[1] -
                     radiation_weight * (photon[1] / 4. - source->baryon_velocity / 3.);
  if (radiation_rhs(&mode, 0., 0., opacity, scatter, mode.tails.temperature, intensity, count, intensity_dot)) return 1;
  intensity_dot[2] -= (REAL_C(2.) / 15.) * k * source->shear * velocity_weight;
  for (size_t ell = 2; ell < count; ++ell) intensity_dot[ell] -= radiation_weight * photon[ell] / 4.;

  size_t polar_count = count - 2;
  if (polarization_rhs(&mode, 0., opacity, scatter, polarization, polar_count, polarization_dot)) return 1;
  real_t ell_max = (real_t)(count - 1);
  /* CAMB closes the line hierarchy using the photon E closure factor. */
  if (!mode.tails.polarization)
    polarization_dot[polar_count - 1] +=
        k * (polarization_closure - ell_max / (ell_max - 2.)) * polarization[polar_count - 2];

  for (size_t ell = 0; ell < count; ++ell)
    if (!real_isfinite(intensity_dot[ell])) return 1;
  for (size_t i_pol = 0; i_pol < polar_count; ++i_pol)
    if (!real_isfinite(polarization_dot[i_pol])) return 1;
  return 0;
}

/** Resolve photon-baryon slip when the scattering time is short.
 * The quadrupole hierarchy can already be free while drag still makes
 * the velocity difference stiff. In that interval use the evolved
 * quadrupole and damp departures from the expanded slip solution.
 * @param mode Wavenumber and spatial curvature.
 * @param b Background rates, inertia and pressure.
 * @param matter Synchronous matter perturbations.
 * @param photon Photon density and momentum.
 * @param neutrino_stress Massless neutrino quadrupole.
 * @param photon_dot Derivative of the photon density contrast.
 * @param tight Order of the tight expansion, or zero with a free hierarchy.
 * @param dot Matter derivatives, with the baryon force before photon drag on entry.
 * @param metric Input shear and free quadrupole, updated with tight moments when required.
 */
static void expand_slip(const camb_hierarchy_mode_t* mode, const camb_scalar_background_t* b,
                        const camb_scalar_matter_t* matter, const real_t* photon, real_t neutrino_stress,
                        real_t photon_dot, int tight, camb_scalar_matter_t* dot, camb_scalar_metric_t* metric) {
  const real_t k = mode->k, k2 = k * k, h = b->conformal_hubble;
  const real_t kf1 = equation_scalar_curvature_factor(mode->curvature / k2, 1.);
  const real_t ratio = (REAL_C(4.) / 3.) * b->photon_density / b->baryon_density;
  const real_t baryon = 1. / (1. + ratio), radiation = ratio * baryon;
  const real_t collision_time = 1. / b->opacity, slip_time = collision_time * baryon;
  const real_t collision_slope = -b->opacity_dot * collision_time;
  const real_t slip_slope = collision_slope + h * radiation;
  const real_t slip_factor = collision_slope - 2. * h * baryon;
  const real_t acceleration = (h * h - mode->curvature - b->total_pressure) / 2.;
  const real_t force = dot->baryon_velocity - k * photon[0] / 4.;
  const real_t common = dot->baryon_velocity * baryon + k * radiation * photon[0] / 4.;
  real_t slip = slip_time * (slip_factor * force - acceleration * matter->baryon_velocity - k * h * photon[0] / 2. +
                             k * (b->baryon_sound_speed2 * dot->baryon_contrast - photon_dot / 4.));
  real_t quadrupole = metric->photon_quadrupole;
  real_t quadrupole_dot = metric->photon_quadrupole_dot;
  real_t shear_driver = 0., shear_slope = 0.;
  const real_t viscosity = CAMB_PHOTON_TIGHT_COUPLING_LEADING * k * collision_time;
  if (tight) {
    shear_driver = metric->shear + (tight == 1 ? matter->baryon_velocity : .75 * photon[1]);
    quadrupole = viscosity * shear_driver;
    real_t photon_acceleration = common - k * radiation * kf1 * quadrupole / 2. - baryon * slip;
    real_t stress = b->photon_density * quadrupole + b->massless_density * neutrino_stress;
    shear_slope = -2. * h * metric->shear - stress / k + matter->eta_k / kf1 + photon_acceleration;
    quadrupole_dot = viscosity * (shear_slope + collision_slope * shear_driver);
  }

  /* Refine the acceleration before using the higher-order quadrupole. */
  real_t photon_acceleration = common - k * radiation * kf1 * quadrupole / 2. - baryon * slip;
  slip += slip_time * (k * kf1 / 2. * (quadrupole_dot + (2. * h + slip_factor) * quadrupole) -
                       (2. * slip_slope + 2. * h + slip_factor) * slip - slip_time * k2 * photon_acceleration / 3.);
  if (!tight) {
    real_t equilibrium = slip_time * (force + k * kf1 * quadrupole / 2. - slip);
    slip -= k * (matter->baryon_velocity - .75 * photon[1] - equilibrium);
  } else if (tight == 2) {
    real_t kf2 = equation_scalar_curvature_factor(mode->curvature / k2, 2.);
    real_t shear_change =
        collision_slope * (3. * shear_slope + 2. * collision_slope * shear_driver) + radiation * k * photon_dot / 4.;
    quadrupole +=
        -CAMB_PHOTON_TIGHT_COUPLING_CORRECTION * collision_time * quadrupole_dot +
        viscosity * collision_time * collision_time *
            (CAMB_TIGHT_SHEAR_FEEDBACK * shear_change - CAMB_TIGHT_OCTUPOLE_FEEDBACK * k2 * kf2 * shear_driver);
  }
  metric->photon_quadrupole = quadrupole;
  metric->photon_quadrupole_dot = quadrupole_dot;
  dot->baryon_velocity = common + radiation * (slip - k * kf1 * quadrupole / 2.);
}

int camb_scalar_rhs(const camb_hierarchy_mode_t* mode, const camb_scalar_background_t* background,
                    const camb_scalar_matter_t* matter, const camb_scalar_stress_t* additional, const real_t* photon,
                    size_t photon_count, const real_t* polarization, size_t polarization_count, const real_t* massless,
                    size_t massless_count, int tight_coupling, int neutrino_fluid, camb_scalar_matter_t* matter_dot,
                    camb_scalar_metric_t* metric, real_t* photon_dot, real_t* polarization_dot, real_t* massless_dot) {
  real_t k, curvature, kf1, hubble, density, flux, z, shear;
  real_t opacity, photon_baryon, ratio, pressure;

  if (!mode || !background || !matter || !additional || !metric || !matter_dot || !photon || !photon_dot || !massless ||
      !massless_dot || massless_count < 3 || !real_isfinite(mode->k) || mode->k <= 0. ||
      !real_isfinite(mode->curvature) || !real_isfinite(mode->radial_inverse) || !(background->baryon_density > 0.) ||
      !(background->photon_density > 0.) || !(background->conformal_hubble > 0.) || !(background->opacity >= 0.))
    return 1;
  if (tight_coupling) {
    if (photon_count != 2 || polarization_count || background->opacity == 0.) return 1;
  } else if (photon_count < 3 || !polarization_count || !polarization || !polarization_dot) {
    return 1;
  }
  k = mode->k;
  curvature = (mode->curvature / k) / k;
  kf1 = equation_scalar_curvature_factor(curvature, 1.);
  if (kf1 == 0.) return 1;
  hubble = background->conformal_hubble;
  opacity = background->opacity;
  density = background->cdm_density * matter->cdm_contrast + background->baryon_density * matter->baryon_contrast +
            background->photon_density * photon[0] + background->massless_density * massless[0] + additional->density;
  flux = background->baryon_density * matter->baryon_velocity + background->photon_density * photon[1] +
         background->massless_density * massless[1] + additional->flux;
  z = (.5 * density / k + matter->eta_k) / hubble;
  shear = (z + 1.5 * (flux / k) / k) / kf1;
  matter_dot->eta_k = .5 * flux + mode->curvature * z;
  matter_dot->cdm_contrast = -k * z;
  matter_dot->baryon_contrast = -k * (z + matter->baryon_velocity);
  photon_dot[0] = -k * (REAL_C(4.) / 3. * z + photon[1]);
  massless_dot[0] = -k * (REAL_C(4.) / 3. * z + massless[1]);
  massless_dot[1] = equation_scalar_streaming(k, curvature, 1., massless[0], massless[2]);
  if (neutrino_fluid) {
    massless_dot[2] = -3. * mode->radial_inverse * massless[2] - massless_dot[0];
    for (size_t ell = 3; ell < massless_count; ++ell) massless_dot[ell] = 0.;
  } else {
    if (radiation_rhs(mode, curvature, shear, 0., 0., mode->tails.neutrino, massless, massless_count, massless_dot))
      return 1;
  }

  photon_baryon = background->photon_density / background->baryon_density;
  ratio = (REAL_C(4.) / 3.) * photon_baryon;
  pressure = background->baryon_sound_speed2 * matter->baryon_contrast + background->baryon_pressure_correction;
  real_t force = -hubble * matter->baryon_velocity + k * pressure;
  matter_dot->baryon_velocity = force;
  *metric = (camb_scalar_metric_t){.expansion = z, .shear = shear};
  if (!tight_coupling) {
    real_t source = equation_polarization_source(photon[2], polarization[0]);
    if (radiation_rhs(mode, curvature, shear, opacity, source, mode->tails.temperature, photon, photon_count,
                      photon_dot) ||
        polarization_rhs(mode, curvature, opacity, source, polarization, polarization_count, polarization_dot))
      return 1;
    metric->photon_quadrupole = photon[2];
    metric->photon_quadrupole_dot = photon_dot[2];
  }
  if (tight_coupling || k < background->slip_limit * opacity * (1. + ratio)) {
    expand_slip(mode, background, matter, photon, massless[2], photon_dot[0], tight_coupling, matter_dot, metric);
  } else {
    matter_dot->baryon_velocity -= ratio * opacity * (matter->baryon_velocity - .75 * photon[1]);
  }
  /* Use the opposite drag for the photon dipole in every regime. */
  photon_dot[1] = (force - matter_dot->baryon_velocity) / photon_baryon +
                  equation_scalar_streaming(k, curvature, 1., photon[0], metric->photon_quadrupole);
  return 0;
}

/** Slot indices for CAMB's early-time scalar initial-condition basis vectors.
 * The CAMB basis stores a metric variable that is -2 eta_s, with eta_s
 * the synchronous curvature perturbation. Convert after combining modes.
 */
enum initial_component {
  initial_photon,
  initial_neutrino,
  initial_cdm,
  initial_baryon,
  initial_photon_flux,
  initial_neutrino_flux,
  initial_neutrino_shear,
  initial_metric,
  initial_octupole,
  initial_components,
};

int camb_scalar_initial(const camb_hierarchy_mode_t* mode, real_t eta, real_t matter_time, real_t neutrino_fraction,
                        real_t cdm_fraction, camb_scalar_initial_mode_t initial_mode, const real_t* weights,
                        camb_scalar_initial_t* out) {
  real_t basis[CAMB_SCALAR_INITIAL_COUNT][initial_components] = {{0}};
  real_t initial[initial_components] = {0};
  real_t* adiabatic = basis[CAMB_ADIABATIC];
  real_t* cdm = basis[CAMB_CDM_ISOCURVATURE];
  real_t* baryon = basis[CAMB_BARYON_ISOCURVATURE];
  real_t* density = basis[CAMB_NEUTRINO_DENSITY_ISOCURVATURE];
  real_t* velocity = basis[CAMB_NEUTRINO_VELOCITY_ISOCURVATURE];
  real_t x, x2, x3, m, rv, rg, rc, rb, norm, kf1;
  camb_scalar_initial_t result;

  if (!mode || !out || !(mode->k > 0.) || !real_isfinite(mode->k) || !real_isfinite(mode->curvature) || !(eta > 0.) ||
      !real_isfinite(eta) || !(matter_time >= 0.) || !real_isfinite(matter_time) ||
      !(neutrino_fraction >= 0. && neutrino_fraction < 1.) || !(cdm_fraction >= 0. && cdm_fraction <= 1.) ||
      (!weights && ((unsigned)initial_mode >= CAMB_SCALAR_INITIAL_COUNT)))
    return 1;

  x = mode->k * eta;
  x2 = x * x;
  x3 = x2 * x;
  m = matter_time;
  rv = neutrino_fraction;
  rg = 1. - rv;
  rc = cdm_fraction;
  rb = 1. - rc;
  norm = 4. * rv + 15.;
  kf1 = equation_scalar_curvature_factor((mode->curvature / mode->k) / mode->k, 1.);

  adiabatic[initial_photon] = -kf1 / 3. * x2 * (1. - m / 5.);
  adiabatic[initial_neutrino] = adiabatic[initial_photon];
  adiabatic[initial_baryon] = .75 * adiabatic[initial_photon];
  adiabatic[initial_cdm] = adiabatic[initial_baryon];
  adiabatic[initial_photon_flux] = adiabatic[initial_photon] * x / 9.;
  adiabatic[initial_neutrino_flux] = -kf1 * (4. * rv + 23.) / norm * x3 / 27.;
  adiabatic[initial_neutrino_shear] = (REAL_C(4.) / 3.) * x2 / norm * (1. + m / 4. * (4. * rv - 5.) / (2. * rv + 15.));
  adiabatic[initial_octupole] = (REAL_C(4.) / 21.) * x3 / norm;
  adiabatic[initial_metric] = -2. * kf1 * (1. - x2 / 12. * (kf1 - REAL_C(10.) / norm));

  if (weights || initial_mode != CAMB_ADIABATIC) {
    real_t m_mode[] = {m * (-REAL_C(2.) / 3. + m / 4.), -m * x / 9., -m * x2 / (3. * (2. * rv + 15.)),
                       m * (REAL_C(1.) / 3. - m / 8.) * kf1};
    real_t ratio = rv / rg;
    real_t norm_velocity = 4. * rv + 5.;

    cdm[initial_photon] = rc * m_mode[0];
    cdm[initial_neutrino] = cdm[initial_photon];
    cdm[initial_baryon] = .75 * cdm[initial_photon];
    cdm[initial_cdm] = 1. + cdm[initial_baryon];
    cdm[initial_photon_flux] = cdm[initial_neutrino_flux] = rc * m_mode[1];
    cdm[initial_neutrino_shear] = rc * m_mode[2];
    cdm[initial_metric] = rc * m_mode[3];

    baryon[initial_photon] = rb * m_mode[0];
    baryon[initial_neutrino] = baryon[initial_photon];
    baryon[initial_cdm] = .75 * baryon[initial_photon];
    baryon[initial_baryon] = 1. + baryon[initial_cdm];
    baryon[initial_photon_flux] = baryon[initial_neutrino_flux] = rb * m_mode[1];
    baryon[initial_neutrino_shear] = rb * m_mode[2];
    baryon[initial_metric] = rb * m_mode[3];

    density[initial_photon] = ratio * (-1. + x2 / 6.);
    density[initial_neutrino] = 1. - x2 / 6.;
    density[initial_cdm] = -m * x2 / 80. * ratio * rb;
    density[initial_baryon] = ratio * x2 / 8.;
    density[initial_photon_flux] = -ratio * (x / 3. - rb / (4. * rg) * m * x);
    density[initial_neutrino_flux] = x / 3.;
    density[initial_neutrino_shear] = x2 / norm;
    density[initial_metric] = kf1 * rv * x2 / (3. * norm);

    velocity[initial_photon] = ratio * x - x * m / 8. * rb * (2. + rg) / (rg * rg);
    velocity[initial_neutrino] = -x - 3. * x * m * rb / (16. * rg);
    velocity[initial_cdm] = -9. * m * x / 64. * ratio * rb;
    velocity[initial_baryon] = .75 * ratio * x - 9. * m * x / 64. * rb * (2. + rg) / (rg * rg);
    velocity[initial_photon_flux] =
        ratio * (-1. + 3. * rb * m / (4. * rg) + x2 / 6. + 3. * m * m / 16. * rb / (rg * rg) * (rg - 3. * rb));
    velocity[initial_neutrino_flux] = 1. - x2 / 6. * (1. + 4. * kf1 / norm_velocity);
    velocity[initial_neutrino_shear] = 2. * x / norm_velocity + 6. * m * x / (norm * norm_velocity);
    velocity[initial_metric] = 2. * kf1 * x * rv / norm_velocity +
                               3. * m * x * kf1 * rv / 32. * (rb / rg - REAL_C(80.) / (norm * norm_velocity));
    velocity[initial_octupole] = (REAL_C(3.) / 7.) * x2 / norm_velocity;
  }

  for (size_t j = 0; j < initial_components; ++j) {
    if (weights) {
      for (size_t i = 0; i < CAMB_SCALAR_INITIAL_COUNT; ++i) initial[j] += weights[i] * basis[i][j];
    } else {
      initial[j] = basis[initial_mode][j] * (initial_mode == CAMB_ADIABATIC ? -1. : 1.);
    }
    if (!real_isfinite(initial[j])) return 1;
  }
  result.matter = (camb_scalar_matter_t){-.5 * initial[initial_metric] * mode->k, initial[initial_cdm],
                                         initial[initial_baryon], .75 * initial[initial_photon_flux]};
  result.photon[0] = initial[initial_photon];
  result.photon[1] = initial[initial_photon_flux];
  result.massless[0] = initial[initial_neutrino];
  result.massless[1] = initial[initial_neutrino_flux];
  result.massless[2] = initial[initial_neutrino_shear];
  result.massless[3] = initial[initial_octupole];
  if (!real_isfinite(result.matter.eta_k)) return 1;
  *out = result;
  return 0;
}
