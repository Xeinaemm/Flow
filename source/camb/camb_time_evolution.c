/* CAMB 1.6.6 equations.f90 (derivs) and camb_python.f90
 * (GetOutputEvolutionFork). Copyright 2000-2025 Antony Lewis and
 * Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_scalar_hierarchy.h>
#include <camb/camb_integrator.h>
#include <camb/camb_time_evolution.h>
#include <constants.h>
#include <equations.h>
#include <flow_real.h>

/* Differentiate the intensity and E quadrupole equations once. Combining
 * them before applying the collision term avoids a cancellation between
 * their separate opacity derivatives during tight coupling. */
static real_t polarization_acceleration(real_t k, real_t curvature,
					real_t shear_dot, real_t flux_dot,
					real_t octupole_dot, real_t e3_dot,
					real_t opacity, real_t opacity_dot,
					real_t polter, real_t polter_dot)
{
  real_t curvature_ratio = curvature / (k * k);
  real_t kf2 = equation_scalar_curvature_factor(curvature_ratio, 2.);
  real_t intensity =
      equation_scalar_streaming(k, curvature_ratio, 2., flux_dot,
				octupole_dot) +
      accepted_constants.cosmology.photon_quadrupole_scalar_coupling * k *
	  shear_dot;
  real_t electric = -(k / 3.) * kf2 * e3_dot;
  real_t damping = 1. - equation_polarization_source(1., 1.);
  return equation_polarization_source(intensity, electric) -
	 damping * (opacity_dot * polter + opacity * polter_dot);
}

int camb_scalar_time_output(const camb_scalar_state_t *state, size_t index,
			    real_t fraction, const camb_scalar_background_t *b,
			    const camb_scalar_sample_t *sample,
			    const real_t *dy, real_t stress, real_t flux_dot,
			    camb_time_sample_t *out)
{
  const cmb_history_t *history = state->history;
  const late_point_t *left = history->background + index;
  real_t dt = left[1].eta - left[0].eta;
  real_t depth = cmb_depth_at(history, index, fraction, b->opacity);
  real_t transmission = equation_camb_transmission(depth);
  const real_t *dd = history->opacity_ddot ? history->opacity_ddot
					   : history->opacity_curvature;
  const real_t *second = history->opacity_ddot_curvature;
  real_t acceleration =
      second ? equation_spline_value(dt, fraction, dd[index], dd[index + 1],
				     second[index], second[index + 1])
	     : equation_linear(dd[index], dd[index + 1], fraction);
  const camb_scalar_metric_t *metric = &sample->metric;
  real_t k = state->k, k2 = k * k;
  real_t eta = equation_linear(left[0].eta, left[1].eta, fraction);
  real_t today = history->background[history->count - 1].eta;
  real_t curvature = history->spatial_curvature;
  real_t distance = equation_transverse_distance(curvature, today - eta);
  real_t h = b->conformal_hubble;
  real_t contrast = b->cdm_density * sample->matter.cdm_contrast +
		    b->baryon_density * sample->matter.baryon_contrast;
  real_t contrast_dot =
      b->cdm_density * dy[SCALAR_CDM] + b->baryon_density * dy[SCALAR_BARYON];
  real_t shear_dot = -h * metric->shear - .5 * stress / k + k * sample->weyl;
  real_t pig = metric->photon_quadrupole;
  real_t pig_dot = dy[SCALAR_PHOTON + 2];
  size_t electric = SCALAR_PHOTON + state->photons;
  real_t e2 = sample->polarization_e2, e2_dot = dy[electric];
  real_t octupole_dot = 0., e3_dot = 0.;

  *out = (camb_time_sample_t){
      .a = camb_expansion_at(left, fraction).a,
      .eta_k = sample->matter.eta_k,
      .conformal_hubble = h,
      .growth = contrast != 0. ? contrast_dot / (h * contrast) : NAN,
      .massless_velocity = state->no_massless ? 0. : sample->massless[1],
      .opacity_dot = b->opacity_dot,
      .opacity_ddot = acceleration};
  if (camb_matter_transfer_at(history, index, fraction, k, sample,
			      &out->transfer))
    return 1;

  if (!state->no_photons) {
    out->photon_velocity = sample->photon[1];
    out->photon_quadrupole = pig;
    out->polarization_e2 = e2;
    if (state->tight) {
      /* CAMB reports the leading E2 to callers, but uses its next order
       * in the source and still higher terms to initialize free streaming. */
      pig_dot = metric->photon_quadrupole_dot;
      out->polarization_e2 =
	  accepted_constants.cosmology.tight_e2_leading * pig;
      e2 = out->polarization_e2 -
	   accepted_constants.cosmology.tight_e2_derivative * pig_dot /
	       b->opacity;
      e2_dot = accepted_constants.cosmology.tight_e2_leading * pig_dot *
	       (1. + accepted_constants.cosmology.tight_e3_opacity *
			 (b->opacity_dot / b->opacity) / b->opacity);
    } else {
      if (state->photons > 3)
	octupole_dot = dy[SCALAR_PHOTON + 3];
      if (state->polarization > 1)
	e3_dot = dy[electric + 1];
    }
  }

  real_t polter = equation_polarization_source(pig, e2);
  real_t polter_dot = equation_polarization_source(pig_dot, e2_dot);
  real_t polter_ddot = polarization_acceleration(
      k, curvature, shear_dot, flux_dot, octupole_dot, e3_dot, b->opacity,
      b->opacity_dot, polter, polter_dot);
  real_t visibility = b->opacity * transmission;
  out->visibility_dot =
      transmission * equation_visibility_slope(b->opacity, b->opacity_dot);
  out->visibility_ddot =
      transmission * equation_visibility_curvature(b->opacity, b->opacity_dot,
						   out->opacity_ddot);
  out->isw = 2. * sample->weyl_dot * transmission;
  out->monopole =
      visibility * equation_scalar_monopole(k, curvature, out->eta_k,
					    sample->weyl, sample->photon[0]);
  out->doppler =
      ((metric->shear + sample->matter.baryon_velocity) * out->visibility_dot +
       (shear_dot + dy[SCALAR_BARYON_VELOCITY]) * visibility) /
      k;
  out->quadrupole = .5 *
		    accepted_constants.cosmology.photon_los_quadrupole_factor *
		    (3. * polter * out->visibility_ddot +
		     6. * polter_dot * out->visibility_dot +
		     (k2 * polter + 3. * polter_ddot) * visibility) /
		    k2;
  out->temperature_source =
      out->isw + out->doppler + out->monopole + out->quadrupole;
  if (eta < today)
    out->polarization_source =
	accepted_constants.cosmology.photon_polarization_normalization *
	visibility * polter / (distance * distance * k2);
  if (eta > state->last_scattering &&
      today - eta > policy_constants.camb_numerical.projection_today_margin)
    out->lensing_source = equation_lensing_source(
	sample->weyl,
	equation_transverse_distance(curvature, eta - state->last_scattering),
	equation_transverse_distance(curvature, today - state->last_scattering),
	distance);
  return !(real_isfinite(out->temperature_source) &&
	   real_isfinite(out->polarization_source) &&
	   real_isfinite(out->lensing_source) &&
	   (contrast == 0. || real_isfinite(out->growth)) &&
	   real_isfinite(out->visibility_ddot) &&
	   real_isfinite(out->visibility_dot));
}
