/* CAMB results.f90 (Thermo_Init, SetTimeStepWindows) and equations.f90
 * (output). Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 * See LICENSE-CAMB. */
#include <camb/camb_line_history.h>
#include <camb/camb_line_sources.h>
#include <camb/camb_source_window.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <equations.h>
#include <stdint.h>
#include <stdlib.h>

/** Mean emission, spin response and finite optical depth of a hydrogen line. */
struct line_weight {
  real_t brightness, slope, curvature;
  real_t radiation, radiation_slope, radiation_curvature, absorption;
  real_t velocity, velocity_slope, velocity_curvature;
};

struct camb_line_grid {
  size_t fields, times;
  unsigned terms;
  const real_t* time;
  real_t temperature;
  real_t start, normalization[CAMB_MAX_WINDOWS];
  struct line_weight* band[CAMB_MAX_WINDOWS];
  camb_line_epoch_t epoch[];
};

/** Tabulate the line brightness and its conformal derivatives on the source mesh.
 * @param lines Shared gas and sampling data.
 * @param support Analytic line selection and its time limits.
 * @param kernel Zero-initialized weights for this window.
 * @param normalization Output brightness factor for the requested units.
 * @return Zero for a resolved line, nonzero on invalid data or spline failure.
 */
static int line_weights(const camb_line_grid_t* lines, const camb_window_support_t* support, struct line_weight* kernel,
                        real_t* normalization) {
  const size_t n = lines->times;
  const unsigned terms = lines->terms;
  const real_t* time = lines->time;
  enum { arrays = 4 };
  real_t* brightness = calloc(arrays * n, sizeof *brightness);
  if (!brightness) return 1;
  real_t *second = brightness + n, *slopes = second + n, *integral = slopes + n;
  int failed = 1;
  for (size_t j = 0; j < n; ++j) {
    if (time[j] < support->start) continue;
    const camb_line_epoch_t* epoch = lines->epoch + j;
    const camb_21cm_background_t line = epoch->line;
    real_t selection;
    if (camb_gaussian_window_a(&support->field.selection, epoch->gas.a, 1, &selection)) goto done;
    if (selection == 0.) continue;
    struct line_weight* w = kernel + j;
    real_t depth = line.optical_depth;
    real_t absorbed = equation_absorbed_fraction(depth);
    if (!(absorbed > 0.)) goto done;
    /* Window_f_a already contains the first factor of a from d a / d eta. */
    real_t rate = epoch->hubble * selection;
    brightness[j] = rate * line.brightness_millikelvin;
    w->radiation = rate * absorbed * lines->temperature * MILLIKELVIN_PER_KELVIN;
    w->absorption = brightness[j] * (1. - equation_absorption_log_derivative(depth, absorbed));
    w->velocity = epoch->brightness_rate * epoch->gas.a * selection;
  }
  if (camb_spline_weights(time, brightness, n, second, slopes, integral)) goto done;
  /* During absorption the mean is negative. Its sign matters for cross spectra. */
  real_t mean = integral[n - 1];
  if (!real_isfinite(mean) || mean == 0.) goto done;
  *normalization = terms & CAMB_21CM_FRACTIONAL_POWER ? mean : 1.;
  for (size_t j = 0; j < n; ++j) {
    struct line_weight* w = kernel + j;
    w->brightness = brightness[j];
    w->slope = slopes[j];
    w->curvature = second[j];
  }
  if (terms & (CAMB_21CM_PHOTON_DIPOLE | CAMB_21CM_PHOTON_QUADRUPOLE | CAMB_21CM_REIONIZATION_POLARIZATION)) {
    for (size_t j = 0; j < n; ++j) brightness[j] = kernel[j].radiation;
    if (camb_spline_weights(time, brightness, n, second, slopes, NULL)) goto done;
    for (size_t j = 0; j < n; ++j) {
      kernel[j].radiation_slope = slopes[j];
      kernel[j].radiation_curvature = second[j];
    }
  }
  if (terms & (CAMB_21CM_EXTRA | CAMB_21CM_REIONIZATION_POLARIZATION)) {
    /* Integrate a W(a) d(T_b/a) before adding the local optical-depth
     * response. The integral continues beyond the Gaussian selection. */
    for (size_t j = 0; j < n; ++j) brightness[j] = kernel[j].velocity;
    if (camb_spline_weights(time, brightness, n, second, NULL, integral)) goto done;
    for (size_t j = 0; j < n; ++j) {
      const struct line_weight* w = kernel + j;
      brightness[j] = integral[j] - (w->brightness - w->absorption) / lines->epoch[j].hubble;
    }
    if (camb_spline_weights(time, brightness, n, second, slopes, NULL)) goto done;
    for (size_t j = 0; j < n; ++j) {
      kernel[j].velocity = brightness[j];
      kernel[j].velocity_slope = slopes[j];
      kernel[j].velocity_curvature = second[j];
    }
  }
  failed = 0;
done:
  free(brightness);
  return failed;
}

void camb_line_grid_free(camb_line_grid_t* lines) {
  if (!lines) return;
  for (size_t i = 0; i < lines->fields; ++i) free(lines->band[i]);
  free(lines);
}

camb_line_grid_t* camb_line_grid_create(const cmb_history_t* history, const camb_sampling_t* grid) {
  if (!history || !history->recfast_opacity || !history->background || history->count < 2 || !grid ||
      !grid->time.points || !camb_window_layout_valid(grid->windows) || !grid->windows->has_21cm ||
      grid->time.count < 2 || grid->windows->first_time >= grid->time.count - 1)
    return NULL;
  const camb_window_grid_t* windows = grid->windows;
  size_t count = grid->time.count - windows->first_time;
  if (count > (SIZE_MAX - sizeof(camb_line_grid_t)) / sizeof(camb_line_epoch_t)) return NULL;
  camb_line_grid_t* lines = calloc(1, sizeof *lines + count * sizeof *lines->epoch);
  if (!lines) return NULL;
  lines->fields = windows->count;
  lines->terms = windows->line_terms;
  lines->times = count;
  lines->time = grid->time.points + windows->first_time;
  lines->temperature = history->cmb_today_k;
  lines->start = windows->support[0].start;
  int velocity = lines->terms & (CAMB_21CM_EXTRA | CAMB_21CM_REIONIZATION_POLARIZATION);
  if (camb_line_history(history, lines->time, count, velocity, lines->epoch)) goto fail;
  for (size_t i = 0; i < windows->count; ++i) {
    const camb_window_support_t* support = windows->support + i;
    if (support->field.kind != CAMB_WINDOW_21CM) continue;
    lines->band[i] = calloc(count, sizeof *lines->band[i]);
    if (!lines->band[i] || line_weights(lines, support, lines->band[i], lines->normalization + i)) goto fail;
  }
  return lines;
fail:
  camb_line_grid_free(lines);
  return NULL;
}

int camb_line_emission_at(const camb_line_grid_t* lines, real_t eta, camb_line_emission_t* emission) {
  if (!lines || lines->fields != 1 || !lines->band[0] || !emission ||
      !(eta > lines->start && eta >= lines->time[0] && eta < lines->time[lines->times - 1]))
    return 0;
  size_t i = camb_spline_interval(lines->time, lines->times, eta);
  real_t width = lines->time[i + 1] - lines->time[i];
  real_t f = (eta - lines->time[i]) / width;
  const struct line_weight *l = lines->band[0] + i, *r = l + 1;
  *emission = (camb_line_emission_t){
      .brightness = equation_spline_value(width, f, l->brightness, r->brightness, l->curvature, r->curvature),
      .radiation =
          equation_spline_value(width, f, l->radiation, r->radiation, l->radiation_curvature, r->radiation_curvature),
      .velocity =
          equation_spline_value(width, f, l->velocity, r->velocity, l->velocity_curvature, r->velocity_curvature),
      .velocity_dot =
          equation_spline_derivative(width, f, l->velocity, r->velocity, l->velocity_curvature, r->velocity_curvature),
      .normalization = lines->normalization[0]};
  return 1;
}

/** Incident photon dipole and quadrupole after integration by parts.
 * @param terms Requested line components.
 * @param w Radiation selection and its derivatives at this time.
 * @param s Scalar solution including photon and polarization multipoles.
 * @param k Physical wavenumber in inverse Mpc.
 * @return Scattered contribution to the line source per conformal Mpc.
 */
static real_t incident_photons(unsigned terms, const struct line_weight* w, const camb_time_sample_t* s, real_t k) {
  real_t value = s->transmission * w->radiation;
  real_t slope = s->transmission * w->radiation_slope + s->visibility * w->radiation;
  real_t monopole = s->transfer.photon / BLACKBODY_TEMPERATURE_EXPONENT;
  real_t pi = s->photon_quadrupole, slip = s->photon_slip, opacity = s->opacity;
  real_t source = 0.;
  if (terms & CAMB_21CM_PHOTON_DIPOLE)
    source += (.5 * pi - monopole) * value + ((s->baryon_velocity_dot - opacity * slip) * value + slip * slope) / k;
  if (terms & CAMB_21CM_PHOTON_QUADRUPOLE) {
    const real_t octupole_weight = REAL_RATIO(9, 8), scattering = REAL_RATIO(27, 16);
    const real_t projection = CAMB_21CM_RADIATION_QUADRUPOLE_FACTOR;
    real_t curvature = s->transmission * w->radiation_curvature + 2. * s->visibility * w->radiation_slope +
                       s->visibility_dot * w->radiation;
    real_t e2 = s->polarization_e2, pol = equation_polarization_source(pi, e2);
    real_t pi_dot = s->photon_quadrupole_dot;
    real_t angular = -s->shear + octupole_weight * s->photon_octupole + slip - s->baryon_velocity;
    real_t metric = 2. * s->conformal_hubble * s->shear - s->eta_k - opacity * slip +
                    octupole_weight * (s->photon_octupole_dot + opacity * s->polarization_e3 / 3.);
    real_t collision = scattering * pi - octupole_weight * e2;
    real_t collision_dot =
        s->opacity_dot * collision + opacity * (scattering * pi_dot + octupole_weight * opacity * (e2 - pol));
    source += ((.5 - projection) * pi - monopole) * value + (angular * slope + metric * value) / k +
              ((collision_dot + s->stress) * value + opacity * collision * slope -
               3. * projection * (pi_dot * slope + pi * curvature)) /
                  (k * k);
  }
  return source;
}

/** Relativistic line velocity, potential and anisotropic stress terms.
 * The flat density constraint cancels eta_k from the leading velocity.
 * Grouping derivatives of transmission times the velocity window keeps
 * the visibility terms paired with their source.
 * @param w Emission, velocity and optical-depth weights at one time.
 * @param s Evolved scalar and metric perturbations.
 * @param k Physical wavenumber in inverse Mpc.
 * @return Full velocity and metric contribution per conformal Mpc.
 */
static real_t line_velocity(const struct line_weight* w, const camb_time_sample_t* s, real_t k) {
  real_t h = s->conformal_hubble, sigma = s->shear;
  real_t value = s->transmission * w->velocity;
  real_t slope = s->transmission * w->velocity_slope + s->visibility * w->velocity;
  real_t curvature = s->transmission * w->velocity_curvature + 2. * s->visibility * w->velocity_slope +
                     s->visibility_dot * w->velocity;
  real_t drag = w->brightness + w->velocity_slope;
  real_t drag_dot = w->slope + w->velocity_curvature;
  real_t baryon = s->transmission * drag * s->baryon_velocity_dot +
                  (s->transmission * drag_dot + s->visibility * drag) * s->baryon_velocity;
  real_t metric = (2. * h * s->eta_k - (s->total_pressure + 5. * h * h) * sigma) * value +
                  (4. * h * sigma - 2. * s->eta_k) * slope - sigma * curvature;
  real_t stress = 2. * slope * s->stress + value * s->stress_dot;
  return (2. * k / 3.) * value * (s->expansion - sigma) + (metric - baryon + stress / k) / k;
}

/** Collect the incident radiation and local gas response of a sampled mode.
 * @param s Scalar solution including the streaming limit after truncation.
 * @param k Physical wavenumber in inverse Mpc.
 * @return Perturbations shared by a narrow transfer and a finite band.
 */
static camb_21cm_perturbations_t line_perturbations(const camb_time_sample_t* s, real_t k) {
  return (camb_21cm_perturbations_t){.density = s->transfer.baryon,
                                     .radiation_temperature = s->transfer.photon / BLACKBODY_TEMPERATURE_EXPONENT,
                                     .matter_temperature = s->delta_tm,
                                     .electron_fraction = s->delta_xe,
                                     .velocity = k * (s->expansion + s->baryon_velocity) / (3. * s->conformal_hubble)};
}

int camb_line_transfer(const cmb_history_t* history, const camb_time_sample_t* s, real_t k, unsigned terms,
                       camb_21cm_brightness_transfer_t* out) {
  if (!history || !s || !out || !(k > 0.) || !real_isfinite(k)) return 1;
  camb_gas_point_t gas;
  camb_21cm_background_t line;
  real_t spin = camb_recfast_spin_at(history->recfast_opacity, s->a);
  if (!(spin > 0.) || camb_gas_at(history, s->a, s->conformal_hubble, &gas) ||
      camb_21cm_gas_background(&gas, spin, &line))
    return 1;
  camb_21cm_perturbations_t delta = line_perturbations(s, k);
  real_t source, gradient = k * (s->baryon_velocity + s->shear) / s->conformal_hubble;
  if (camb_21cm_spin_source(gas.matter, gas.radiation, spin, gas.density, gas.expansion, gas.xe, &delta, &source) ||
      camb_21cm_brightness_transfer(s->a, gas.radiation, &line, &delta, source, gradient, out))
    return 1;
  if (terms & CAMB_21CM_FRACTIONAL_POWER) {
    real_t mean = line.brightness_millikelvin;
    if (mean == 0.) return 1;
    out->monopole /= mean;
    out->velocity_gradient /= mean;
    out->matter_temperature /= mean;
  }
  return !real_isfinite(out->monopole) || !real_isfinite(out->velocity_gradient) ||
         !real_isfinite(out->matter_temperature);
}

real_t camb_line_source(const camb_line_grid_t* lines, size_t field, size_t offset, const camb_time_sample_t* s,
                        real_t k) {
  if (!lines || !s || field >= lines->fields || !lines->band[field] || offset >= lines->times || !(k > 0.)) return NAN;
  const struct line_weight* w = lines->band[field] + offset;
  const camb_line_epoch_t* epoch = lines->epoch + offset;
  unsigned terms = lines->terms;
  const int extra = (terms & CAMB_21CM_EXTRA) != 0;
  const int distortions = (terms & CAMB_21CM_VELOCITY_DISTORTION) != 0;
  real_t h = s->conformal_hubble, source = 0.;
  real_t vb = s->baryon_velocity, sigma = s->shear;
  if (!(terms & CAMB_21CM_OMIT_BASIC) && w->radiation != 0.) {
    const camb_gas_point_t* gas = &epoch->gas;
    camb_21cm_perturbations_t delta = line_perturbations(s, k);
    real_t spin;
    if (camb_21cm_spin_source(gas->matter, gas->radiation, epoch->line.spin_kelvin, gas->density, gas->expansion,
                              gas->xe, &delta, &spin))
      return NAN;
    source = s->transmission * (w->brightness * delta.density + w->radiation * spin);
    if (!extra || !distortions)
      source -= s->transmission * w->absorption * (delta.density - spin - delta.radiation_temperature);
  }
  if (extra) source += line_velocity(w, s, k);
  /* The extra term alone is the difference of the full velocity source
   * and the ordinary distortion. With both enabled only the full one remains. */
  if (distortions != extra) {
    /* Differentiate the product of transmission and brightness. The density
     * constraint eliminates delta rho in favor of z in the first term. */
    real_t value = s->transmission * w->brightness;
    real_t slope = s->transmission * w->slope + s->visibility * w->brightness;
    real_t curvature =
        s->transmission * w->curvature + 2. * s->visibility * w->slope + s->visibility_dot * w->brightness;
    real_t distortion = k * value * (sigma - s->expansion) / (3. * h) +
                        (value * ((3. * sigma + .5 * vb) * h - s->eta_k) -
                         slope * (3. * sigma + vb - 2. * s->eta_k / h) + curvature * (sigma + vb) / h) /
                            k;
    source += extra ? -distortion : distortion;
  }
  if (terms & (CAMB_21CM_PHOTON_DIPOLE | CAMB_21CM_PHOTON_QUADRUPOLE)) source += incident_photons(terms, w, s, k);
  if (terms & CAMB_21CM_REIONIZATION_POLARIZATION) source += s->line_scattering;
  return source / lines->normalization[field];
}
