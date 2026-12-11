/* CAMB equations.f90 (derivs) and camb_python.f90
 * (GetOutputEvolutionFork). Copyright 2000-2025 Antony Lewis and
 * Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_integrator.h>
#include <camb/camb_scalar_hierarchy.h>
#include <camb/camb_time_evolution.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdlib.h>

/** Differentiate the intensity and E quadrupole equations once. Combining
 * them before applying the collision term avoids a cancellation between
 * their separate opacity derivatives during tight coupling.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param curvature Spatial curvature K in inverse square Mpc.
 * @param shear_dot Metric shear derivative.
 * @param flux_dot Photon flux derivative.
 * @param octupole_dot Intensity octupole derivative.
 * @param e3_dot Polarization octupole derivative.
 * @param opacity Thomson opacity in inverse Mpc.
 * @param opacity_dot Conformal-time derivative of opacity.
 * @param polter Polarization source.
 * @param polter_dot First conformal-time derivative of the polarization source.
 * @return Second conformal-time derivative of the Thomson polarization source.
 */
static real_t polarization_acceleration(real_t k, real_t curvature, real_t shear_dot, real_t flux_dot,
                                        real_t octupole_dot, real_t e3_dot, real_t opacity, real_t opacity_dot,
                                        real_t polter, real_t polter_dot) {
  real_t curvature_ratio = curvature / (k * k);
  real_t kf2 = equation_scalar_curvature_factor(curvature_ratio, 2.);
  real_t intensity = equation_scalar_streaming(k, curvature_ratio, 2., flux_dot, octupole_dot) +
                     CAMB_PHOTON_QUADRUPOLE_SCALAR_COUPLING * k * shear_dot;
  real_t electric = -(k / 3.) * kf2 * e3_dot;
  real_t damping = 1. - equation_polarization_source(1., 1.);
  return equation_polarization_source(intensity, electric) - damping * (opacity_dot * polter + opacity * polter_dot);
}

int camb_scalar_time_output(const camb_scalar_state_t* state, size_t index, real_t fraction,
                            const camb_scalar_background_t* b, const camb_scalar_sample_t* sample, const real_t* dy,
                            real_t flux_dot, camb_time_sample_t* out) {
  const cmb_history_t* history = state->history;
  const late_point_t* left = history->background + index;
  real_t eta = equation_linear(left[0].eta, left[1].eta, fraction);
  cmb_ionization_t ion;
  if (cmb_ionization_at(history, eta, &ion)) {
    /* Callers may supply an independent history without a log-time grid. */
    const real_t* dd = history->opacity_ddot ? history->opacity_ddot : history->opacity_curvature;
    const real_t* second = history->opacity_ddot_curvature;
    real_t dt = left[1].eta - left[0].eta;
    const thermo_point_t* gas = history->thermo + index;
    ion.xe = equation_linear(gas[0].xe, gas[1].xe, fraction);
    ion.baryon_temperature = equation_linear(gas[0].baryon_temperature, gas[1].baryon_temperature, fraction);
    ion.baryon_sound_speed2 = b->baryon_sound_speed2;
    ion.opacity = b->opacity;
    ion.derivative = b->opacity_dot;
    ion.second = second
                     ? equation_spline_value(dt, fraction, dd[index], dd[index + 1], second[index], second[index + 1])
                     : equation_linear(dd[index], dd[index + 1], fraction);
    ion.transmission = equation_camb_transmission(cmb_depth_at(history, index, fraction, b->opacity));
  }
  real_t transmission = ion.transmission;
  const camb_scalar_metric_t* metric = &sample->metric;
  real_t k = state->k, k2 = k * k;
  real_t today = history->background[history->count - 1].eta;
  real_t curvature = history->spatial_curvature;
  real_t distance = equation_transverse_distance(curvature, today - eta);
  real_t h = b->conformal_hubble;
  real_t contrast = b->cdm_density * sample->matter.cdm_contrast + b->baryon_density * sample->matter.baryon_contrast;
  real_t contrast_dot = b->cdm_density * dy[SCALAR_CDM] + b->baryon_density * dy[SCALAR_BARYON];
  /* The late truncated radiation hierarchies share the asymptotic flux. */
  real_t late_flux = 4. * dy[SCALAR_CDM] / (3. * k);
  real_t pig = metric->photon_quadrupole;
  real_t pig_dot = dy[SCALAR_PHOTON + 2];
  size_t electric = SCALAR_PHOTON + state->photons;
  real_t e2 = sample->polarization_e2, e2_dot = dy[electric];
  real_t octupole_dot = 0., e3_dot = 0.;

  *out = (camb_time_sample_t){.a = camb_expansion_at(left, fraction).a,
                              .eta_mpc = eta,
                              .eta_k = sample->matter.eta_k,
                              .shear = metric->shear,
                              .eta_k_dot = dy[SCALAR_ETA_K],
                              .weyl_dot = sample->weyl_dot,
                              .total_pressure = b->total_pressure,
                              .field_perturbation = sample->field_perturbation,
                              .field_perturbation_dot = sample->field_perturbation_dot,
                              .conformal_hubble = h,
                              .growth = contrast != 0. ? contrast_dot / (h * contrast) : NAN,
                              .massless_velocity = state->no_massless ? late_flux : sample->massless[1],
                              .xe = ion.xe,
                              .baryon_temperature = ion.baryon_temperature,
                              .baryon_sound_speed2 = ion.baryon_sound_speed2,
                              .opacity = ion.opacity,
                              .transmission = transmission,
                              .visibility = ion.opacity * transmission,
                              .opacity_dot = ion.derivative,
                              .opacity_ddot = ion.second};
  if (camb_matter_transfer_at(history, index, fraction, k, sample, &out->transfer)) return 1;
  real_t shear_dot = -h * metric->shear + out->transfer.k2_psi_n / k;

  if (state->no_photons) {
    out->photon_velocity = late_flux;
  } else {
    out->photon_velocity = sample->photon[1];
    out->photon_quadrupole = pig;
    out->polarization_e2 = e2;
    if (state->tight) {
      pig_dot = metric->photon_quadrupole_dot;
      e2_dot = CAMB_TIGHT_E2_LEADING * pig_dot;
    } else {
      if (state->photons > 3) octupole_dot = dy[SCALAR_PHOTON + 3];
      if (state->polarization > 1) e3_dot = dy[electric + 1];
    }
  }

  real_t polter = equation_polarization_source(pig, e2);
  real_t polter_dot = equation_polarization_source(pig_dot, e2_dot);
  real_t polter_ddot = polarization_acceleration(k, curvature, shear_dot, flux_dot, octupole_dot, e3_dot, ion.opacity,
                                                 ion.derivative, polter, polter_dot);
  real_t visibility = out->visibility;
  out->visibility_dot = transmission * equation_visibility_slope(ion.opacity, ion.derivative);
  out->visibility_ddot = transmission * equation_visibility_curvature(ion.opacity, ion.derivative, out->opacity_ddot);
  out->isw = 2. * sample->weyl_dot * transmission;
  out->monopole = visibility * equation_scalar_monopole(k, curvature, out->eta_k, sample->weyl, sample->photon[0]);
  out->doppler = ((metric->shear + sample->matter.baryon_velocity) * out->visibility_dot +
                  (shear_dot + dy[SCALAR_BARYON_VELOCITY]) * visibility) /
                 k;
  out->quadrupole = .5 * CAMB_PHOTON_LOS_QUADRUPOLE_FACTOR *
                    (3. * polter * out->visibility_ddot + 6. * polter_dot * out->visibility_dot +
                     (k2 * polter + 3. * polter_ddot) * visibility) /
                    k2;
  out->temperature_source = out->isw + out->doppler + out->monopole + out->quadrupole;
  if (eta < today)
    out->polarization_source =
        CAMB_PHOTON_POLARIZATION_NORMALIZATION * visibility * polter / (distance * distance * k2);
  if (eta > state->last_scattering && today - eta > CAMB_PROJECTION_TODAY_MARGIN)
    out->lensing_source =
        equation_lensing_source(sample->weyl, equation_transverse_distance(curvature, eta - state->last_scattering),
                                equation_transverse_distance(curvature, today - state->last_scattering), distance);
  return !(real_isfinite(out->temperature_source) && real_isfinite(out->polarization_source) &&
           real_isfinite(out->lensing_source) && (contrast == 0. || real_isfinite(out->growth)) &&
           real_isfinite(out->visibility_ddot) && real_isfinite(out->visibility_dot));
}

/** Requested time in Mpc and its original index before chronological sorting. */
typedef struct {
  real_t eta;
  size_t index;
} requested_epoch_t;

/** Order requested samples by increasing conformal time for integration.
 * @param a First requested epoch.
 * @param b Second requested epoch.
 * @return Negative, zero or positive according to the time ordering.
 */
static int compare_epochs(const void* a, const void* b) {
  const requested_epoch_t *left = a, *right = b;
  return (left->eta > right->eta) - (left->eta < right->eta);
}

/** Convert an epoch to conformal time without clamping to history endpoints.
 * @param history Sampled background.
 * @param axis Conformal-time or redshift coordinate type.
 * @param value Requested coordinate in Mpc or dimensionless redshift.
 * @return Conformal time in Mpc or NaN outside the history.
 */
static real_t epoch_time(const cmb_history_t* history, camb_time_axis_t axis, real_t value) {
  const late_point_t* first = history->background;
  const late_point_t* last = first + history->count - 1;
  if (!real_isfinite(value)) return NAN;
  if (axis == CAMB_TIME_CONFORMAL_MPC) return value >= first->eta && value <= last->eta ? value : NAN;
  if (axis != CAMB_TIME_REDSHIFT || value < 0.) return NAN;
  real_t a = equation_scale_factor(value);
  return a >= first->a && a <= last->a ? cmb_history_age_at(history, a) : NAN;
}

int camb_scalar_evolution_samples(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                                  const camb_scalar_initial_condition_t* condition, real_t step_scale,
                                  const camb_evolution_grid_t* grid, camb_time_sample_t* out,
                                  camb_time_sample_t* today) {
  if (!history || !history->background || history->count < 2 || !grid || !grid->values || !grid->count || !out ||
      grid->count >= SIZE_MAX / sizeof *out)
    return 1;

  size_t capacity = grid->count + (today != NULL);
  requested_epoch_t* epochs = malloc(grid->count * sizeof *epochs);
  real_t* times = malloc(capacity * sizeof *times);
  camb_time_sample_t* samples = malloc(capacity * sizeof *samples);
  int rc = 1;
  if (!epochs || !times || !samples) goto done;

  for (size_t i = 0; i < grid->count; ++i) {
    real_t eta = epoch_time(history, grid->axis, grid->values[i]);
    if (!real_isfinite(eta)) goto done;
    epochs[i] = (requested_epoch_t){eta, i};
  }
  qsort(epochs, grid->count, sizeof *epochs, compare_epochs);

  /* Evolve once, in chronological order, then restore the caller's order. */
  size_t count = 0;
  for (size_t i = 0; i < grid->count; ++i)
    if (!count || epochs[i].eta != times[count - 1]) times[count++] = epochs[i].eta;
  real_t present = history->background[history->count - 1].eta;
  if (today && times[count - 1] < present) times[count++] = present;
  if (camb_scalar_time_evolution_at(cosmology, history, k, condition, step_scale, times, count, samples)) goto done;
  for (size_t i = 0, j = 0; i < grid->count; ++i) {
    if (epochs[i].eta != times[j]) ++j;
    out[epochs[i].index] = samples[j];
  }
  if (today) *today = samples[count - 1];
  rc = 0;
done:
  free(samples);
  free(times);
  free(epochs);
  return rc;
}
