/* CAMB equations.f90, scalar line hierarchy and output_window_sources.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_21cm.h>
#include <camb/camb_line_scattering.h>
#include <constants.h>
#include <equations.h>

/** Evaluate the local spin response at the integration stage.
 * @param state Current mode and packed scalar layout.
 * @param mode Scalar perturbations and residual gas.
 * @param source Emission weights, density, expansion and baryon velocity.
 * @return Zero on success, nonzero for invalid gas.
 */
static int spin_response(const camb_scalar_state_t* state, const camb_line_mode_t* mode,
                         camb_21cm_hierarchy_source_t* source) {
  const camb_gas_point_t* gas = mode->gas;
  real_t spin = camb_recfast_spin_at(state->history->recfast_opacity, gas->a);
  if (!(spin > 0.)) return 1;
  camb_21cm_perturbations_t delta = {
      .density = source->density,
      .radiation_temperature = mode->photon[0] / BLACKBODY_TEMPERATURE_EXPONENT,
      .matter_temperature = mode->delta_tm,
      .electron_fraction = mode->delta_xe,
      .velocity = state->k * (source->expansion + source->baryon_velocity) / (3. * mode->hubble)};
  return camb_21cm_spin_source(gas->matter, gas->radiation, spin, gas->density, gas->expansion, gas->xe, &delta,
                               &source->spin_source);
}

int camb_line_scattering_rhs(const camb_scalar_state_t* state, const camb_line_mode_t* mode, const real_t* y,
                             real_t* dy) {
  if (!state || !state->history || !mode || !y || !dy || !state->lines || !mode->gas || !mode->metric ||
      !mode->photon || state->line_lmax < 3 || state->line_lmax > SCALAR_MAX_LINE_ELL ||
      state->line_offset > state->state_size || 2 * state->line_lmax > state->state_size - state->line_offset)
    return 1;
  camb_line_emission_t w;
  if (!camb_line_emission_at(state->lines, mode->eta, &w)) return 0;
  camb_21cm_hierarchy_source_t source = {.brightness_window = w.brightness,
                                         .radiation_window = w.radiation,
                                         .velocity_window = w.velocity,
                                         .density = y[SCALAR_BARYON],
                                         .baryon_velocity = y[SCALAR_BARYON_VELOCITY],
                                         .expansion = mode->metric->expansion,
                                         .shear = mode->metric->shear,
                                         .tails = state->tails};
  if (w.radiation != 0. && spin_response(state, mode, &source)) return 1;

  size_t count = state->line_lmax + 1;
  /* CAMB retains incident photons throughout line rescattering. Tight
   * coupling supplies the algebraic quadrupole but no higher moments. */
  if (state->no_photons || count > state->photons) return 1;
  real_t tight[SCALAR_MAX_LINE_ELL + 1] = {mode->photon[0], mode->photon[1], mode->metric->photon_quadrupole};
  const real_t* photon = state->tight ? tight : mode->photon;
  size_t intensity = state->line_offset, polarization = intensity + count;
  return camb_21cm_hierarchy_rhs(state->k, mode->eta, mode->opacity, state->line_closure, &source, photon,
                                 y + intensity, y + polarization, count, dy + intensity, dy + polarization);
}

int camb_line_scattering_output(const camb_scalar_state_t* state, const real_t* y, const real_t* dy,
                                camb_time_sample_t* s) {
  if (!state || !state->lines || !state->history || !s || !y || !dy || state->line_lmax < 3 ||
      state->line_lmax > SCALAR_MAX_LINE_ELL || state->line_offset > state->state_size ||
      2 * state->line_lmax > state->state_size - state->line_offset)
    return 1;
  s->polarization_source = 0.;
  s->line_scattering = 0.;
  camb_line_emission_t w;
  if (!camb_line_emission_at(state->lines, s->eta_mpc, &w)) return 0;
  real_t k = state->k, h = s->conformal_hubble;
  real_t distance = state->history->background[state->history->count - 1].eta - s->eta_mpc;
  const real_t *intensity = y + state->line_offset, *derivative = dy + state->line_offset;
  const real_t* electric = intensity + state->line_lmax + 1;
  real_t visibility = s->visibility, slope = s->visibility_dot, opacity = s->opacity;
  real_t quadrupole = equation_polarization_source(intensity[2], electric[0]);
  real_t x = k * distance;
  if (x > 0.)
    s->polarization_source = CAMB_PHOTON_POLARIZATION_NORMALIZATION * CAMB_21CM_LINE_POLARIZATION_SCALE * visibility *
                             quadrupole / (x * x * w.normalization);

  /* Apply the angular streaming recurrence and Thomson collision operator
   * to the visibility-weighted quadrupole before radial projection. */
  const real_t monopole = CAMB_PHOTON_QUADRUPOLE_POL_SCALE;
  const real_t coupling = CAMB_PHOTON_QUADRUPOLE_E_COUPLING;
  const real_t damping = 1. - monopole;
  real_t slip = intensity[2] - quadrupole;
  real_t relaxation = damping * slip + coupling * (quadrupole - electric[0]);
  real_t streaming =
      (slope - .5 * damping * visibility * opacity) * (coupling * intensity[1] - damping * intensity[3]) +
      .5 * visibility * (coupling * derivative[1] - damping * derivative[2]) -
      .25 * coupling * visibility * opacity * electric[1];
  real_t velocity = visibility * w.velocity_dot * s->baryon_velocity +
                    w.velocity * (slope * s->baryon_velocity + visibility * s->baryon_velocity_dot);
  real_t metric =
      monopole * ((2. * h * visibility + damping * visibility * opacity - 2. * slope) * s->shear * w.velocity -
                  visibility * (s->eta_k * w.velocity + s->shear * w.velocity_dot));
  real_t scattering = monopole * visibility * w.velocity * s->stress +
                      REAL_RATIO(3, 4) * (s->visibility_ddot * intensity[2] -
                                          (2. * slope * opacity + visibility * s->opacity_dot) * slip +
                                          visibility * opacity * opacity * relaxation);
  s->line_scattering =
      visibility * (intensity[0] + .25 * intensity[2]) + (streaming + velocity + metric + scattering / k) / k;
  return !real_isfinite(s->line_scattering) || !real_isfinite(s->polarization_source);
}
