/* Scalar Einstein constraints and species equations from CAMB 1.6.6.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_scalar.h>
#include <camb/camb_21cm.h>
#include <constants.h>
#include <math.h>

static double curvature_factor(double ratio, double ell)
{
  return 1. - ratio * ell * (ell + 2.);
}

static double streaming(double k, double curvature, double ell, double lower,
			double upper)
{
  return k / (2. * ell + 1.) *
	 (ell * lower - (ell + 1.) * curvature_factor(curvature, ell) * upper);
}

static void radiation_rhs(const camb_neutrino_mode_t *mode, double curvature,
			  double shear, double opacity,
			  double polarization_source, const double *y,
			  size_t count, double *dot)
{
  double k = mode->k;

  dot[2] = streaming(k, curvature, 2., y[1], count > 3 ? y[3] : 0.) +
	   accepted_constants.cosmology.photon_quadrupole_scalar_coupling * k *
	       shear -
	   opacity * (y[2] - polarization_source);
  for (size_t ell = 3; ell + 1 < count; ++ell)
    dot[ell] = streaming(k, curvature, (double)ell, y[ell - 1], y[ell + 1]) -
	       opacity * y[ell];
  if (count > 3)
    dot[count - 1] = k * y[count - 2] -
		     (count * mode->radial_inverse + opacity) * y[count - 1];
}

static void polarization_rhs(const camb_neutrino_mode_t *mode, double curvature,
			     double opacity, double source, const double *y,
			     size_t count, double *dot)
{
  double k = mode->k;

  dot[0] = -opacity * (y[0] - source);
  if (count == 1)
    return;
  dot[0] -= (k / 3.) * y[1];
  for (size_t i = 1; i + 1 < count; ++i) {
    double ell = (double)i + 2.;
    double e_factor = (ell + 3.) * (ell - 1.) / (ell + 1.);

    dot[i] = k / (2. * ell + 1.) *
		 (ell * y[i - 1] -
		  e_factor * curvature_factor(curvature, ell) * y[i + 1]) -
	     opacity * y[i];
  }
  double ell = (double)count + 1.;

  dot[count - 1] = k * ell / (ell - 2.) * y[count - 2] -
		   (opacity + (ell + 3.) * mode->radial_inverse) * y[count - 1];
}

int camb_21cm_hierarchy_rhs(double k, double eta, double opacity,
			    double polarization_closure,
			    const camb_21cm_hierarchy_source_t *source,
			    const double *photon, const double *intensity,
			    const double *polarization, size_t count,
			    double *intensity_dot, double *polarization_dot)
{
  if (!(k > 0.) || !isfinite(k) || !(eta > 0.) || !isfinite(eta) ||
      !(opacity >= 0.) || !isfinite(opacity) || !(polarization_closure > 0.) ||
      !isfinite(polarization_closure) || !source || !photon || !intensity ||
      !polarization || count < 4 || !intensity_dot || !polarization_dot)
    return 1;
  const camb_neutrino_mode_t mode = {.k = k, .radial_inverse = 1. / eta};
  double scatter =
      intensity[2] * accepted_constants.cosmology.photon_quadrupole_pol_scale +
      accepted_constants.cosmology.photon_quadrupole_e_coupling *
	  polarization[0];
  double radiation_weight = source->radiation_window;
  double velocity_weight = source->velocity_window;
  intensity_dot[0] = -k * intensity[1] +
		     source->brightness_window * source->density +
		     radiation_weight * source->spin_source +
		     (k / 3.) * source->expansion * velocity_weight;
  intensity_dot[1] =
      streaming(k, 0., 1., intensity[0], intensity[2]) -
      opacity * intensity[1] -
      radiation_weight * (photon[1] / 4. - source->baryon_velocity / 3.);
  radiation_rhs(&mode, 0., 0., opacity, scatter, intensity, count,
		intensity_dot);
  intensity_dot[2] -= (2. / 15.) * k * source->shear * velocity_weight;
  for (size_t ell = 2; ell < count; ++ell)
    intensity_dot[ell] -= radiation_weight * photon[ell] / 4.;

  size_t polar_count = count - 2;
  polarization_rhs(&mode, 0., opacity, scatter, polarization, polar_count,
		   polarization_dot);
  double ell_max = (double)(count - 1);
  /* CAMB closes the line hierarchy using the photon E closure factor. */
  polarization_dot[polar_count - 1] +=
      k * (polarization_closure - ell_max / (ell_max - 2.)) *
      polarization[polar_count - 2];

  for (size_t ell = 0; ell < count; ++ell)
    if (!isfinite(intensity_dot[ell]))
      return 1;
  for (size_t i_pol = 0; i_pol < polar_count; ++i_pol)
    if (!isfinite(polarization_dot[i_pol]))
      return 1;
  return 0;
}

int camb_scalar_rhs(const camb_neutrino_mode_t *mode,
		    const camb_scalar_background_t *background,
		    const camb_scalar_matter_t *matter,
		    const camb_scalar_stress_t *additional,
		    const double *photon, size_t photon_count,
		    const double *polarization, size_t polarization_count,
		    const double *massless, size_t massless_count,
		    int tight_coupling, int neutrino_fluid,
		    camb_scalar_matter_t *matter_dot,
		    camb_scalar_metric_t *metric, double *photon_dot,
		    double *polarization_dot, double *massless_dot)
{
  double k, curvature, kf1, hubble, density, flux, z, shear;
  double opacity, photon_baryon, ratio, pressure, quadrupole, velocity_dot;
  double quadrupole_dot = 0.;

  if (!mode || !background || !matter || !additional || !metric ||
      !matter_dot || !photon || !photon_dot || !massless || !massless_dot ||
      massless_count < 3 || !isfinite(mode->k) || mode->k <= 0. ||
      !isfinite(mode->curvature) || !isfinite(mode->radial_inverse) ||
      !(background->baryon_density > 0.) ||
      !(background->photon_density > 0.) ||
      !(background->conformal_hubble > 0.) || !(background->opacity >= 0.))
    return 1;
  if (tight_coupling) {
    if (photon_count != 2 || polarization_count || background->opacity == 0.)
      return 1;
  } else if (photon_count < 3 || !polarization_count || !polarization ||
	     !polarization_dot) {
    return 1;
  }
  k = mode->k;
  curvature = (mode->curvature / k) / k;
  kf1 = curvature_factor(curvature, 1.);
  if (kf1 == 0.)
    return 1;
  hubble = background->conformal_hubble;
  opacity = background->opacity;
  density = background->cdm_density * matter->cdm_contrast +
	    background->baryon_density * matter->baryon_contrast +
	    background->photon_density * photon[0] +
	    background->massless_density * massless[0] + additional->density;
  flux = background->baryon_density * matter->baryon_velocity +
	 background->photon_density * photon[1] +
	 background->massless_density * massless[1] + additional->flux;
  z = (.5 * density / k + matter->eta_k) / hubble;
  shear = (z + 1.5 * (flux / k) / k) / kf1;
  matter_dot->eta_k = .5 * flux + mode->curvature * z;
  matter_dot->cdm_contrast = -k * z;
  matter_dot->baryon_contrast = -k * (z + matter->baryon_velocity);
  photon_dot[0] = -k * (4. / 3. * z + photon[1]);
  massless_dot[0] = -k * (4. / 3. * z + massless[1]);
  massless_dot[1] = streaming(k, curvature, 1., massless[0], massless[2]);
  if (neutrino_fluid) {
    massless_dot[2] =
	-3. * mode->radial_inverse * massless[2] - massless_dot[0];
    for (size_t ell = 3; ell < massless_count; ++ell)
      massless_dot[ell] = 0.;
  } else {
    radiation_rhs(mode, curvature, shear, 0., 0., massless, massless_count,
		  massless_dot);
  }

  photon_baryon = background->photon_density / background->baryon_density;
  ratio = (4. / 3.) * photon_baryon;
  pressure = background->baryon_sound_speed2 * matter->baryon_contrast;
  velocity_dot = -hubble * matter->baryon_velocity + k * pressure;
  if (tight_coupling) {
    double accel = (hubble * hubble - background->total_pressure) / 2.;
    double slip =
	-(2. * hubble / (1. + ratio) + background->opacity_dot / opacity) *
	    (matter->baryon_velocity - .75 * photon[1]) +
	(-accel * matter->baryon_velocity - .5 * k * hubble * photon[0] +
	 k * (background->baryon_sound_speed2 * matter_dot->baryon_contrast -
	      photon_dot[0] / 4.)) /
	    (opacity * (1. + ratio));

    quadrupole = accepted_constants.cosmology.photon_tight_coupling_leading *
		 (k / opacity) * (shear + matter->baryon_velocity);
    if (tight_coupling ==
	2) { /* CAMB uses flat shear evolution for this correction. */
      double stress = background->photon_density * quadrupole +
		      background->massless_density * massless[2];
      double shear_dot = -2. * hubble * shear - stress / k + matter->eta_k;
      double flux_dot = k * (photon[0] / 4. - quadrupole / 2.) + opacity * slip;
      double opacity_change = (background->opacity_dot / opacity) / opacity;
      double leading =
	  accepted_constants.cosmology.photon_tight_coupling_leading *
	  (k / opacity) * (shear + .75 * photon[1]);
      double driver_dot =
	  accepted_constants.cosmology.photon_tight_coupling_leading *
	  (k / opacity) * (shear_dot + .75 * flux_dot);
      double correction =
	  1. + accepted_constants.cosmology.photon_tight_coupling_correction *
		   opacity_change;
      quadrupole =
	  leading * correction -
	  accepted_constants.cosmology.photon_tight_coupling_correction *
	      driver_dot / opacity;
      quadrupole_dot =
	  (driver_dot - leading * (background->opacity_dot / opacity)) *
	  correction;
    }
    velocity_dot =
	(velocity_dot + k * ratio / 4. * (photon[0] - 2. * kf1 * quadrupole) +
	 ratio * slip) /
	(1. + ratio);
    photon_dot[1] =
	(-velocity_dot - hubble * matter->baryon_velocity + pressure * k) /
	    photon_baryon +
	streaming(k, curvature, 1., photon[0], quadrupole);
  } else {
    double source =
	photon[2] * accepted_constants.cosmology.photon_quadrupole_pol_scale +
	accepted_constants.cosmology.photon_tight_coupling_pol_source *
	    polarization[0];

    quadrupole = photon[2];
    velocity_dot -= photon_baryon * opacity *
		    (4. / 3. * matter->baryon_velocity - photon[1]);
    photon_dot[1] = opacity * (4. / 3. * matter->baryon_velocity - photon[1]) +
		    streaming(k, curvature, 1., photon[0], quadrupole);
    radiation_rhs(mode, curvature, shear, opacity, source, photon, photon_count,
		  photon_dot);
    polarization_rhs(mode, curvature, opacity, source, polarization,
		     polarization_count, polarization_dot);
  }
  matter_dot->baryon_velocity = velocity_dot;
  *metric = (camb_scalar_metric_t){z, shear, quadrupole, quadrupole_dot};
  return 0;
}

/* The CAMB basis stores a metric variable that is -2 eta_s, with eta_s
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

int camb_scalar_initial(const camb_neutrino_mode_t *mode, double eta,
			double matter_time, double neutrino_fraction,
			double cdm_fraction,
			camb_scalar_initial_mode_t initial_mode,
			const double *weights, camb_scalar_initial_t *out)
{
  double basis[CAMB_SCALAR_INITIAL_COUNT][initial_components] = {{0}};
  double initial[initial_components] = {0};
  double *adiabatic = basis[CAMB_ADIABATIC];
  double *cdm = basis[CAMB_CDM_ISOCURVATURE];
  double *baryon = basis[CAMB_BARYON_ISOCURVATURE];
  double *density = basis[CAMB_NEUTRINO_DENSITY_ISOCURVATURE];
  double *velocity = basis[CAMB_NEUTRINO_VELOCITY_ISOCURVATURE];
  double x, x2, x3, m, rv, rg, rc, rb, norm, kf1;
  camb_scalar_initial_t result;

  if (!mode || !out || !(mode->k > 0.) || !isfinite(mode->k) ||
      !isfinite(mode->curvature) || !(eta > 0.) || !isfinite(eta) ||
      !(matter_time >= 0.) || !isfinite(matter_time) ||
      !(neutrino_fraction >= 0. && neutrino_fraction < 1.) ||
      !(cdm_fraction >= 0. && cdm_fraction <= 1.) ||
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
  kf1 = curvature_factor((mode->curvature / mode->k) / mode->k, 1.);

  adiabatic[initial_photon] = -kf1 / 3. * x2 * (1. - m / 5.);
  adiabatic[initial_neutrino] = adiabatic[initial_photon];
  adiabatic[initial_baryon] = .75 * adiabatic[initial_photon];
  adiabatic[initial_cdm] = adiabatic[initial_baryon];
  adiabatic[initial_photon_flux] = adiabatic[initial_photon] * x / 9.;
  adiabatic[initial_neutrino_flux] = -kf1 * (4. * rv + 23.) / norm * x3 / 27.;
  adiabatic[initial_neutrino_shear] =
      (4. / 3.) * x2 / norm * (1. + m / 4. * (4. * rv - 5.) / (2. * rv + 15.));
  adiabatic[initial_octupole] = (4. / 21.) * x3 / norm;
  adiabatic[initial_metric] = -2. * kf1 * (1. - x2 / 12. * (kf1 - 10. / norm));

  if (weights || initial_mode != CAMB_ADIABATIC) {
    double m_mode[] = {m * (-2. / 3. + m / 4.), -m * x / 9.,
		       -m * x2 / (3. * (2. * rv + 15.)),
		       m * (1. / 3. - m / 8.) * kf1};
    double ratio = rv / rg;
    double norm_velocity = 4. * rv + 5.;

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
    baryon[initial_photon_flux] = baryon[initial_neutrino_flux] =
	rb * m_mode[1];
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

    velocity[initial_photon] =
	ratio * x - x * m / 8. * rb * (2. + rg) / (rg * rg);
    velocity[initial_neutrino] = -x - 3. * x * m * rb / (16. * rg);
    velocity[initial_cdm] = -9. * m * x / 64. * ratio * rb;
    velocity[initial_baryon] =
	.75 * ratio * x - 9. * m * x / 64. * rb * (2. + rg) / (rg * rg);
    velocity[initial_photon_flux] =
	ratio * (-1. + 3. * rb * m / (4. * rg) + x2 / 6. +
		 3. * m * m / 16. * rb / (rg * rg) * (rg - 3. * rb));
    velocity[initial_neutrino_flux] =
	1. - x2 / 6. * (1. + 4. * kf1 / norm_velocity);
    velocity[initial_neutrino_shear] =
	2. * x / norm_velocity + 6. * m * x / (norm * norm_velocity);
    velocity[initial_metric] =
	2. * kf1 * x * rv / norm_velocity +
	3. * m * x * kf1 * rv / 32. * (rb / rg - 80. / (norm * norm_velocity));
    velocity[initial_octupole] = (3. / 7.) * x2 / norm_velocity;
  }

  for (size_t j = 0; j < initial_components; ++j) {
    if (weights) {
      for (size_t i = 0; i < CAMB_SCALAR_INITIAL_COUNT; ++i)
	initial[j] += weights[i] * basis[i][j];
    } else {
      initial[j] =
	  basis[initial_mode][j] * (initial_mode == CAMB_ADIABATIC ? -1. : 1.);
    }
    if (!isfinite(initial[j]))
      return 1;
  }
  result.matter = (camb_scalar_matter_t){
      -.5 * initial[initial_metric] * mode->k, initial[initial_cdm],
      initial[initial_baryon], .75 * initial[initial_photon_flux]};
  result.photon[0] = initial[initial_photon];
  result.photon[1] = initial[initial_photon_flux];
  result.massless[0] = initial[initial_neutrino];
  result.massless[1] = initial[initial_neutrino_flux];
  result.massless[2] = initial[initial_neutrino_shear];
  result.massless[3] = initial[initial_octupole];
  if (!isfinite(result.matter.eta_k))
    return 1;
  *out = result;
  return 0;
}
