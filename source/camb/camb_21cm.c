/* Dark-age collision and equilibrium spin-temperature equations from
 * CAMB. Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_21cm.h>
#include <camb/camb_gas.h>
#include <camb/camb_integrator.h>
#include <camb/camb_source_window.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <late_model.h>
#include <stdint.h>
#include <stdlib.h>

static const real_t camb_21cm_hh_collision_kelvin[CAMB_21CM_RATE_TABLE_COUNT] = CAMB_21CM_HH_COLLISION_KELVIN_VALUES;
static const real_t camb_21cm_hh_collision_rates_cm3_s[CAMB_21CM_RATE_TABLE_COUNT] =
    CAMB_21CM_HH_COLLISION_RATES_CM3_S_VALUES;
static const real_t camb_21cm_eh_fit_coefficients[CAMB_21CM_ELEC_FIT_COEFFS] = CAMB_21CM_EH_FIT_COEFFICIENTS_VALUES;

/** Temperature-independent part of the logarithmic H-H interpolation. */
struct hydrogen_rate_table {
  real_t x[CAMB_21CM_RATE_TABLE_COUNT], y[CAMB_21CM_RATE_TABLE_COUNT], second[CAMB_21CM_RATE_TABLE_COUNT];
  int ready;
};

/** Evaluate the H-H collisional rate and logarithmic temperature slope.
 * Uses a log-log natural cubic spline clamped at table endpoints with zero slope.
 * @param temperature Gas kinetic temperature in kelvin.
 * @param rate Output rate coefficient in m^3 s^-1.
 * @param slope Output d(ln rate) / d(ln T).
 * @return Zero on success, or one if spline setup fails.
 */
static int hydrogen_rate(real_t temperature, real_t* rate, real_t* slope) {
  const real_t* kelvin = camb_21cm_hh_collision_kelvin;
  const real_t* coefficients = camb_21cm_hh_collision_rates_cm3_s;
  if (temperature <= kelvin[0] || temperature >= kelvin[CAMB_21CM_RATE_TABLE_COUNT - 1]) {
    *rate = temperature <= kelvin[0] ? CAMB_21CM_HH_COLD_M3_S : CAMB_21CM_HH_HOT_M3_S;
    *slope = 0.;
    return 0;
  }

  /* Fitting depends only on the atomic data. One spline per worker
   * avoids rebuilding the table at each RK stage or sharing a lock. */
  static _Thread_local struct hydrogen_rate_table table;
  real_t *x = table.x, *y = table.y, *second = table.second;
  if (!table.ready) {
    for (size_t i = 0; i < CAMB_21CM_RATE_TABLE_COUNT; ++i) {
      x[i] = real_log(kelvin[i]);
      y[i] = real_log(coefficients[i] * CAMB_21CM_COLLISION_SCALE);
    }
    if (camb_natural_spline(x, y, CAMB_21CM_RATE_TABLE_COUNT, second)) return 1;
    table.ready = 1;
  }
  real_t point = real_log(temperature);
  size_t hi = 1;
  while (temperature >= kelvin[hi]) ++hi;
  size_t lo = hi - 1;
  real_t width = x[hi] - x[lo];
  real_t a = (x[hi] - point) / width, b = 1. - a;
  *rate = real_exp(camb_spline_value(x, y, second, CAMB_21CM_RATE_TABLE_COUNT, point));
  *slope = (y[hi] - y[lo]) / width + ((3. * b * b - 1.) * second[hi] - (3. * a * a - 1.) * second[lo]) * width / 6.;
  return 0;
}

int camb_21cm_collision_rates(real_t temperature, camb_21cm_collision_rates_t* out) {
  const real_t* fit = camb_21cm_eh_fit_coefficients;
  if (!out || !real_isfinite(temperature) || temperature <= 0.) return 1;
  real_t x = real_log(temperature), polynomial = fit[0], derivative = 0.;
  for (size_t i = 1; i < CAMB_21CM_ELEC_FIT_COEFFS; ++i) {
    derivative = derivative * x + polynomial;
    polynomial = polynomial * x + fit[i];
  }
  camb_21cm_collision_rates_t rates = {
      .electron_rate = real_exp(polynomial) * CAMB_21CM_COLLISION_SCALE,
      .electron_log_slope = derivative,
  };
  if (!real_isfinite(rates.electron_rate) ||
      hydrogen_rate(temperature, &rates.hydrogen_rate, &rates.hydrogen_log_slope))
    return 1;
  *out = rates;
  return 0;
}

/**
 * Advance a linear relaxation equation with a constant driving term.
 * @param value Value at the start of the step.
 * @param depth Step duration times the interval-averaged damping rate.
 * @param step Step duration in conformal Mpc.
 * @param driver Interval-averaged source per conformal Mpc.
 *
 * @return Value at the end of the step, including the zero-damping limit.
 */
static real_t relax_with_constant_source(real_t value, real_t depth, real_t step, real_t driver) {
  real_t response = depth == 0. ? 1. : equation_absorbed_fraction(depth) / depth;

  return real_exp(-depth) * value + (step * response) * driver;
}

/** Compute the physical optical depth multiplied by spin temperature, in kelvin.
 * @param density Physical hydrogen number density in m^-3.
 * @param expansion Hubble expansion rate in s^-1.
 * @return Product of optical depth and spin temperature in kelvin.
 */
static real_t optical_depth_times_spin(real_t density, real_t expansion) {
  const real_t light = LIGHT_SPEED_M_S;
  const real_t wavelength = light / CAMB_21CM_LINE_FREQUENCY_HZ;
  const real_t planck_over_boltzmann = PLANCK_CONSTANT_J_S / BOLTZMANN_J_K;
  return CAMB_21CM_SPIN_EXCHANGE_PREFACTOR * wavelength * wavelength * light * planck_over_boltzmann *
         CAMB_21CM_TRANSITION_RATE_S_INV * (density / expansion);
}

int camb_21cm_spin_temperature(real_t matter, real_t radiation, real_t density, real_t expansion, real_t ionized,
                               real_t electrons, real_t* out) {
  camb_21cm_collision_rates_t rates;
  if (!out || !(radiation > 0.) || !real_isfinite(radiation) || !(density >= 0.) || !real_isfinite(density) ||
      !(expansion > 0.) || !real_isfinite(expansion) || !(ionized >= 0. && ionized <= 1.) || !(electrons >= 0.) ||
      !real_isfinite(electrons) || camb_21cm_collision_rates(matter, &rates))
    return 1;
  real_t collision = density * ((1. - ionized) * rates.hydrogen_rate + electrons * rates.electron_rate);
  real_t coupling = collision * CAMB_21CM_LINE_TEMPERATURE_K / CAMB_21CM_TRANSITION_RATE_S_INV;
  real_t gas = 1. + coupling / matter, photons = 1. + coupling / radiation;
  real_t depth_spin = optical_depth_times_spin(density, expansion);
  real_t spin = radiation * photons / gas + .5 * depth_spin * (REAL_C(1.) / gas - REAL_C(1.) / photons);
  if (!real_isfinite(spin) || !(spin > 0.)) return 1;
  *out = spin;
  return 0;
}

int camb_21cm_spin_source(real_t matter, real_t radiation, real_t spin, real_t density, real_t expansion,
                          real_t electrons, const camb_21cm_perturbations_t* delta, real_t* out) {
  camb_21cm_collision_rates_t rates;
  if (!delta || !out || !(radiation > 0.) || !real_isfinite(radiation) || !(spin > 0.) || !real_isfinite(spin) ||
      !(density >= 0.) || !real_isfinite(density) || !(expansion > 0.) || !real_isfinite(expansion) ||
      !(electrons >= 0. && electrons <= 1.) || camb_21cm_collision_rates(matter, &rates))
    return 1;

  real_t hydrogen = density * (1. - electrons) * rates.hydrogen_rate;
  real_t electron = density * electrons * rates.electron_rate;
  real_t collision = hydrogen + electron;
  real_t delta_collision =
      collision * delta->density +
      (hydrogen * rates.hydrogen_log_slope + electron * rates.electron_log_slope) * delta->matter_temperature +
      density * electrons * (rates.electron_rate - rates.hydrogen_rate) * delta->electron_fraction;
  real_t radiative_rate = CAMB_21CM_TRANSITION_RATE_S_INV / CAMB_21CM_LINE_TEMPERATURE_K;
  real_t response_gamma = REAL_C(1.) / (collision + radiative_rate * radiation);
  real_t response_matter = REAL_C(1.) / (collision + radiative_rate * matter);
  real_t source =
      delta_collision * (response_gamma - response_matter) +
      collision * (response_matter * delta->matter_temperature - response_gamma * delta->radiation_temperature);

  /* Cancel both removable singularities before applying the depth
   * correction. */
  real_t coupling = collision / radiative_rate;
  real_t gas = 1. + coupling / matter, photons = 1. + coupling / radiation;
  real_t contrast = (matter - radiation) / matter / radiation / gas / photons;
  real_t depth_source =
      coupling * contrast *
      (delta->density - delta->velocity +
       2. * (-response_gamma * delta_collision + delta->radiation_temperature * (collision * response_gamma - 1.)));
  depth_source += contrast * delta_collision / radiative_rate;
  depth_source += coupling / matter / gas / photons * (delta->matter_temperature - delta->radiation_temperature);
  source += .5 * optical_depth_times_spin(density, expansion) / spin * depth_source;
  if (!real_isfinite(source)) return 1;
  *out = source;
  return 0;
}
/** Compute the physical hydrogen number density at scale factor `a`.
 * @param cosmology Cosmology parameters supplying the helium mass fraction.
 * @param history Background and thermal history providing the density factor.
 * @param a Scale factor.
 * @return Physical hydrogen number density in m^-3.
 */
static real_t hydrogen_density(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t a) {
  real_t density_today = history->summary.hydrogen_density_factor_m3 * hydrogen_mass_fraction(cosmology->helium_y);

  return equation_number_density(density_today, a);
}

int camb_21cm_gas_background(const camb_gas_point_t* gas, real_t spin, camb_21cm_background_t* out) {
  if (!gas || !out || !(gas->a > 0. && gas->a <= 1.) || !(gas->expansion > 0.) ||
      !(gas->density >= 0. && gas->radiation > 0.) || !(spin >= 0.) || !real_isfinite(spin))
    return 1;
  camb_21cm_background_t background = {.spin_kelvin = spin};
  if (spin == 0. && camb_21cm_spin_temperature(gas->matter, gas->radiation, gas->density, gas->expansion, gas->xe,
                                               gas->xe, &background.spin_kelvin))
    return 1;
  background.optical_depth = optical_depth_times_spin(gas->density, gas->expansion) / background.spin_kelvin;
  background.brightness_millikelvin = equation_absorbed_fraction(background.optical_depth) * gas->a *
                                      (background.spin_kelvin - gas->radiation) * MILLIKELVIN_PER_KELVIN;
  if (!real_isfinite(background.optical_depth) || !real_isfinite(background.brightness_millikelvin)) return 1;
  *out = background;
  return 0;
}

/** Evaluate the dark-age 21 cm background at one history node.
 * @param cosmology Cosmology parameters (negligible helium ionization assumed).
 * @param history Background and thermal history.
 * @param node Index into `history->background` and `history->thermo`.
 * @param spin Spin temperature in kelvin, or zero to evaluate equilibrium.
 * @param out Output spin temperature, optical depth, and brightness in mK.
 * @return Zero on success, or one on invalid input or nonfinite output.
 */
static int background_at_spin(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t node, real_t spin,
                              camb_21cm_background_t* out) {
  if (!cosmology || !history || !history->background || !history->thermo || node >= history->count || !out ||
      !(cosmology->helium_y >= 0. && cosmology->helium_y < 1.))
    return 1;
  const late_point_t* point = history->background + node;
  const thermo_point_t* thermo = history->thermo + node;
  real_t a = point->a;
  if (!(a > 0. && a <= 1.) || thermo->a != a) return 1;

  const camb_gas_point_t gas = {.a = a,
                                .matter = thermo->baryon_temperature,
                                .radiation = cosmology->temperature / a,
                                .xe = thermo->xe,
                                .density = hydrogen_density(cosmology, history, a),
                                .expansion = equation_hubble_per_second(point->hubble)};
  return camb_21cm_gas_background(&gas, spin, out);
}

int camb_21cm_background(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t node,
                         camb_21cm_background_t* out) {
  return background_at_spin(cosmology, history, node, 0., out);
}

int camb_21cm_brightness_transfer(real_t a, real_t radiation, const camb_21cm_background_t* background,
                                  const camb_21cm_perturbations_t* delta, real_t spin_source, real_t newtonian_gradient,
                                  camb_21cm_brightness_transfer_t* out) {
  if (!background || !delta || !out || !(a > 0. && a <= 1.) || !(radiation > 0.) || !real_isfinite(radiation) ||
      !(background->spin_kelvin > 0.) || !real_isfinite(background->spin_kelvin) ||
      !(background->optical_depth >= 0.) || !real_isfinite(background->optical_depth))
    return 1;

  real_t depth = background->optical_depth;
  real_t absorbed = equation_absorbed_fraction(depth);
  real_t response = equation_absorption_log_derivative(depth, absorbed);
  real_t window = MILLIKELVIN_PER_KELVIN * a * absorbed;
  real_t brightness = window * (background->spin_kelvin - radiation);
  /* Multiply by the mean brightness before cancelling the temperature
   * contrast, so the result is regular at spin_kelvin == radiation. */
  camb_21cm_brightness_transfer_t result = {
      .monopole = brightness * (delta->density +
                                (response - 1.) * (delta->density - spin_source - delta->radiation_temperature)) +
                  window * radiation * spin_source,
      .velocity_gradient = brightness * response * newtonian_gradient,
      .matter_temperature = brightness * delta->matter_temperature,
  };
  if (!real_isfinite(result.monopole) || !real_isfinite(result.velocity_gradient) ||
      !real_isfinite(result.matter_temperature))
    return 1;
  *out = result;
  return 0;
}

/** Coefficients of the linear matter-temperature perturbation ODE per conformal Mpc. */
typedef struct {
  real_t driver, damping, ionization;
} temperature_equation_t;

/** Evaluate the matter-temperature perturbation equation coefficients at one node.
 * @param cosmology Cosmology parameters supplying present CMB temperature.
 * @param point Background point at the node.
 * @param gas Thermal state at the node.
 * @param sample Synchronous-gauge scalar perturbation sample at the node.
 * @param k Physical wavenumber in Mpc^-1.
 * @param helium Helium-to-hydrogen number ratio.
 * @param out Output equation coefficients per conformal Mpc.
 * @return Zero on success, or one on invalid state or nonfinite coefficients.
 */
static int temperature_equation(const cmb_cosmology_t* cosmology, const late_point_t* point, const thermo_point_t* gas,
                                const camb_scalar_sample_t* sample, real_t k, real_t helium,
                                temperature_equation_t* out) {
  real_t a = point->a;
  if (!(a > 0. && a <= 1.) || gas->a != a || !(gas->xe >= 0.) || !(gas->baryon_temperature > 0.) ||
      !real_isfinite(gas->baryon_temperature) || !real_isfinite(point->eta))
    return 1;
  real_t radiation = cosmology->temperature / a;
  real_t ratio = radiation / gas->baryon_temperature;
  real_t abundance = 1. + helium + gas->xe;
  real_t exchange = equation_compton_exchange(a, radiation, gas->xe, helium);
  real_t photon = sample->photon[0] / BLACKBODY_TEMPERATURE_EXPONENT;
  real_t damping = exchange * ratio;
  real_t compression =
      -GAS_ADIABATIC_TEMPERATURE_INDEX * k * (sample->metric.expansion + sample->matter.baryon_velocity);
  real_t driver = compression + damping * photon - exchange * (1. - ratio) * BLACKBODY_TEMPERATURE_EXPONENT * photon;
  real_t ionization = -exchange * (1. - ratio) * (1. + helium) / abundance;
  if (!real_isfinite(driver) || !real_isfinite(damping) || !real_isfinite(ionization)) return 1;
  *out = (temperature_equation_t){driver, damping, ionization};
  return 0;
}

int camb_21cm_evolve_matter_temperature(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                        const camb_scalar_sample_t* samples, const real_t* ionization_delta,
                                        size_t first, real_t k, real_t initial, real_t* out) {
  if (!cosmology || !(cosmology->temperature > 0.) || !(cosmology->helium_y >= 0. && cosmology->helium_y < 1.) ||
      !history || !history->background || !history->thermo || first >= history->count || !samples || !out ||
      !(k > 0.) || !real_isfinite(k) || !real_isfinite(initial))
    return 1;

  real_t helium = helium_to_hydrogen_number_ratio(cosmology->helium_y);
  real_t previous_driver = 0., previous_damping = 0., temperature = initial;
  for (size_t i = first; i < history->count; ++i) {
    const late_point_t* point = history->background + i;
    const thermo_point_t* gas = history->thermo + i;
    temperature_equation_t equation;
    if (temperature_equation(cosmology, point, gas, samples + i, k, helium, &equation)) return 1;
    real_t damping = equation.damping;
    real_t driver = equation.driver + equation.ionization * (ionization_delta ? ionization_delta[i] : 0.);
    if (!real_isfinite(driver)) return 1;
    if (i > first) {
      real_t step = point->eta - point[-1].eta;
      if (!(step > 0.) || !real_isfinite(step))
        return 1; /* Integrate the linear relaxation with coefficients *
                     averaged over the interval. This also handles stiff *
                     Compton coupling. */
      real_t depth = step * (.5 * previous_damping + .5 * damping);
      temperature = relax_with_constant_source(temperature, depth, step, .5 * previous_driver + .5 * driver);
      if (!real_isfinite(temperature)) return 1;
    }
    out[i] = temperature;
    previous_driver = driver;
    previous_damping = damping;
  }
  return 0;
}

/** Build 21 cm background, perturbations, and spin source at one history node.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param node History node index.
 * @param sample Synchronous-gauge scalar sample at `node`.
 * @param k Physical wavenumber in Mpc^-1 (finite and positive).
 * @param matter_delta Fractional matter-temperature perturbation at `node`.
 * @param electron_delta Fractional free-electron perturbation at `node`.
 * @param spin Spin temperature in kelvin, or zero for equilibrium.
 * @param background Output background state.
 * @param delta Output local perturbation bundle.
 * @param spin_source Output dimensionless spin source response.
 * @return Zero on success, or one on invalid input or evaluation failure.
 */
static int line_mode_source(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t node,
                            const camb_scalar_sample_t* sample, real_t k, real_t matter_delta, real_t electron_delta,
                            real_t spin, camb_21cm_background_t* background, camb_21cm_perturbations_t* delta,
                            real_t* spin_source) {
  if (!sample || !(k > 0.) || !real_isfinite(k) || background_at_spin(cosmology, history, node, spin, background))
    return 1;
  const late_point_t* point = history->background + node;
  const thermo_point_t* gas = history->thermo + node;
  real_t h = point->conformal_hubble;
  if (!(h > 0.) || !real_isfinite(h)) return 1;
  real_t radiation = cosmology->temperature / point->a;
  *delta = (camb_21cm_perturbations_t){
      .density = sample->matter.baryon_contrast,
      .radiation_temperature = sample->photon[0] / BLACKBODY_TEMPERATURE_EXPONENT,
      .matter_temperature = matter_delta,
      .electron_fraction = electron_delta,
      .velocity = (k / h) * (sample->metric.expansion + sample->matter.baryon_velocity) / 3.,
  };
  return camb_21cm_spin_source(gas->baryon_temperature, radiation, background->spin_kelvin,
                               hydrogen_density(cosmology, history, point->a),
                               equation_hubble_per_second(point->hubble), gas->xe, delta, spin_source);
}

/** Evaluate local 21 cm brightness transfers at one node and spin temperature.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param node History node index.
 * @param sample Synchronous-gauge scalar sample at `node`.
 * @param k Physical wavenumber in Mpc^-1.
 * @param matter_delta Fractional matter-temperature perturbation at `node`.
 * @param electron_delta Fractional free-electron perturbation at `node`.
 * @param spin Spin temperature in kelvin, or zero for equilibrium.
 * @param line_background Optional output for the background state, or NULL.
 * @param out Output brightness transfer components in mK.
 * @return Zero on success, or one on invalid input or evaluation failure.
 */
static int mode_transfer_at_spin(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t node,
                                 const camb_scalar_sample_t* sample, real_t k, real_t matter_delta,
                                 real_t electron_delta, real_t spin, camb_21cm_background_t* line_background,
                                 camb_21cm_brightness_transfer_t* out) {
  camb_21cm_background_t background;
  camb_21cm_perturbations_t delta;
  real_t spin_source;
  if (!out || line_mode_source(cosmology, history, node, sample, k, matter_delta, electron_delta, spin, &background,
                               &delta, &spin_source))
    return 1;
  if (line_background) *line_background = background;
  const late_point_t* point = history->background + node;
  real_t gradient = (k / point->conformal_hubble) * (sample->matter.baryon_velocity + sample->metric.shear);
  return camb_21cm_brightness_transfer(point->a, cosmology->temperature / point->a, &background, &delta, spin_source,
                                       gradient, out);
}

int camb_21cm_mode_transfer(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t node,
                            const camb_scalar_sample_t* sample, real_t k, real_t matter_delta, real_t electron_delta,
                            camb_21cm_brightness_transfer_t* out) {
  return mode_transfer_at_spin(cosmology, history, node, sample, k, matter_delta, electron_delta, 0., NULL, out);
}

/** Project flat-space 21 cm transfers through a Gaussian frequency window.
 * Integrates over `[first, last]` using trapezoidal quadrature in conformal time.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param window Gaussian window whose width is in scale factor.
 * @param samples Scalar samples indexed by history node.
 * @param matter_delta Fractional matter-temperature perturbations by node.
 * @param electron_delta Optional fractional electron perturbations, or NULL.
 * @param first First inclusive history node index.
 * @param last Last inclusive history node index (`last > first`).
 * @param ell Multipole order in `[2, ANGULAR_GRID_MAX_ELL]`.
 * @param k Physical wavenumber in Mpc^-1 (finite and positive).
 * @param line_terms Bitmask of `CAMB_21CM_*` projection flags.
 * @param spin Optional evolved spin temperatures in kelvin, or NULL for equilibrium.
 * @param out Output projected transfer amplitude in mK.
 * @return Zero on success, or one on invalid input or evaluation failure.
 */
static int project_gaussian(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                            const camb_gaussian_window_t* window, const camb_scalar_sample_t* samples,
                            const real_t* matter_delta, const real_t* electron_delta, size_t first, size_t last,
                            unsigned ell, real_t k, unsigned line_terms, const real_t* spin, real_t* out) {
  if (!cosmology || !history || !history->background || !history->thermo || first >= last || last >= history->count ||
      !window || !samples || !matter_delta || !out || ell < 2 || ell > ANGULAR_GRID_MAX_ELL || !(k > 0.) ||
      !real_isfinite(k))
    return 1;
  real_t today = history->background[history->count - 1].eta;
  real_t integral = 0., previous = 0.;
  for (size_t i = first; i <= last; ++i) {
    const late_point_t* point = history->background + i;
    real_t selection, radial, first_derivative = 0., second_derivative = 0.;
    real_t argument = k * (today - point->eta);
    camb_21cm_brightness_transfer_t transfer;
    camb_21cm_background_t line_background;
    if (!real_isfinite(point->eta) || point->eta < 0. || point->eta > today ||
        (i > first && !(point->eta > point[-1].eta)) || camb_gaussian_window_a(window, point->a, 1, &selection) ||
        mode_transfer_at_spin(cosmology, history, i, samples + i, k, matter_delta[i],
                              electron_delta ? electron_delta[i] : 0., spin ? spin[i] : 0., &line_background,
                              &transfer))
      return 1;
    if (line_terms & (CAMB_21CM_VELOCITY_DISTORTION | CAMB_21CM_PHOTON_DIPOLE | CAMB_21CM_PHOTON_QUADRUPOLE)) {
      if (cmb_bessel_derivatives(ell, argument, &radial, &first_derivative, &second_derivative)) return 1;
    } else if (cmb_spherical_bessel(ell, argument, &radial)) {
      return 1;
    }
    /* Convert the frequency window to a conformal-time integral and
     * retain the Thomson transmission from the emitter to the
     * observer. */
    real_t transmission = history->thermo[i].transmission;
    if (!(transmission >= 0. && transmission <= 1.)) return 1;
    real_t brightness = (line_terms & CAMB_21CM_OMIT_BASIC) ? 0. : transfer.monopole * radial;
    if (line_terms & CAMB_21CM_VELOCITY_DISTORTION) { /* The angular distortion uses the
                                                         brightness window * directly. The
                                                         local velocity transfer uses *
                                                         tau/(exp(tau)-1) as well. */
      real_t velocity = samples[i].matter.baryon_velocity + samples[i].metric.shear;
      brightness +=
          line_background.brightness_millikelvin * (k / point->conformal_hubble) * velocity * second_derivative;
    }
    real_t radiation_weight =
        MILLIKELVIN_PER_KELVIN * cosmology->temperature * equation_absorbed_fraction(line_background.optical_depth);
    if (line_terms & CAMB_21CM_PHOTON_DIPOLE) { /* The CAMB dipole is a time derivative of
                                                   the window * times baryon-photon slip.
                                                   Integration by parts * transfers it to j'.
                                                 */
      real_t slip = samples[i].matter.baryon_velocity - CAMB_21CM_RADIATION_DIPOLE_FACTOR * samples[i].photon[1];
      brightness += radiation_weight * slip * first_derivative;
    }
    if (line_terms & CAMB_21CM_PHOTON_QUADRUPOLE) { /* The flat photon hierarchy reduces
                                                       CAMB's * differentiated quadrupole
                                                       source to the radial kernel * for
                                                       P_2(mu). */
      brightness -= CAMB_21CM_RADIATION_QUADRUPOLE_FACTOR * radiation_weight * samples[i].photon[2] *
                    (radial + 3. * second_derivative);
    }
    real_t value = point->conformal_hubble * selection * transmission * brightness;
    if (!real_isfinite(value)) return 1;
    if (i > first) integral += .5 * (point->eta - point[-1].eta) * (previous + value);
    previous = value;
  }
  if (!real_isfinite(integral)) return 1;
  *out = integral;
  return 0;
}

int camb_21cm_project_gaussian(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               const camb_gaussian_window_t* window, const camb_scalar_sample_t* samples,
                               const real_t* matter_delta, const real_t* electron_delta, size_t first, size_t last,
                               unsigned ell, real_t k, unsigned line_terms, real_t* out) {
  return project_gaussian(cosmology, history, window, samples, matter_delta, electron_delta, first, last, ell, k,
                          line_terms, NULL, out);
}

/** Integrate CAMB's unattenuated mean brightness window Fq over `[first, last]`.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param window Gaussian observing window.
 * @param first First inclusive history node index.
 * @param last Last inclusive history node index.
 * @param spin Optional evolved spin temperatures in kelvin, or NULL for equilibrium.
 * @param out Output mean window brightness in mK (nonzero).
 * @return Zero on success, or one on invalid input, zero mean, or nonfinite result.
 */
static int window_mean_brightness(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                  const camb_gaussian_window_t* window, size_t first, size_t last, const real_t* spin,
                                  real_t* out) {
  real_t integral = 0., previous = 0.;
  for (size_t i = first; i <= last; ++i) {
    const late_point_t* point = history->background + i;
    camb_21cm_background_t line;
    real_t selection;
    if (background_at_spin(cosmology, history, i, spin ? spin[i] : 0., &line) ||
        camb_gaussian_window_a(window, point->a, 1, &selection) || !(point->conformal_hubble > 0.) ||
        !real_isfinite(point->conformal_hubble))
      return 1;
    real_t weight = point->conformal_hubble * selection * line.brightness_millikelvin;
    if (i > first) {
      real_t step = point->eta - point[-1].eta;
      if (!(step > 0.) || !real_isfinite(step)) return 1;
      integral += .5 * step * (previous + weight);
    }
    previous = weight;
  }
  if (!real_isfinite(integral) || integral == 0.) return 1;
  *out = integral;
  return 0;
}

int camb_21cm_gaussian_spectra_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                       const camb_gaussian_window_t* window, size_t first, size_t last,
                                       const camb_gaussian_window_t* other, size_t other_first, size_t other_last,
                                       const int* ells, size_t ell_count, const real_t* k,
                                       const transfer_power_t* power, size_t k_count, real_t step_scale,
                                       unsigned line_terms, const camb_scalar_initial_condition_t* condition,
                                       camb_21cm_angular_power_t* out) {
  if (!cosmology || !history || !history->thermo || !history->background || first >= last || last >= history->count ||
      (other && (other_first >= other_last || other_last >= history->count)) || history->count > BACKGROUND_MAX_NODES ||
      !window || !ells || !ell_count || ell_count >= ANGULAR_GRID_MAX_ELL || !k || !power || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES ||
      ell_count > SIZE_MAX / k_count / sizeof(camb_mode_transfer_t) || !(step_scale > 0. && step_scale <= 1.) ||
      (line_terms & ~(CAMB_21CM_VELOCITY_DISTORTION | CAMB_21CM_EVOLVE_IONIZATION | CAMB_21CM_EVOLVE_SPIN |
                      CAMB_21CM_PHOTON_DIPOLE | CAMB_21CM_PHOTON_QUADRUPOLE | CAMB_21CM_OMIT_BASIC |
                      CAMB_21CM_FRACTIONAL_POWER | CAMB_21CM_REIONIZATION_POLARIZATION)) ||
      !out)
    return 1;
  if (!camb_spectra_inputs_valid(cosmology, ells, ell_count)) return 1;
  int reionization = (line_terms & CAMB_21CM_REIONIZATION_POLARIZATION) != 0;
  if (reionization && other) return 1;
  size_t evolution_first = other && other_first < first ? other_first : first;
  size_t evolution_last = other && other_last > last ? other_last : last;
  int evolve_ionization = (line_terms & CAMB_21CM_EVOLVE_IONIZATION) != 0;
  size_t ionization_start = 0;
  if (evolve_ionization) {
    while (ionization_start < evolution_first &&
           history->thermo[ionization_start].xe > RECFAST_HYDROGEN_ESCAPE_FRACTION)
      ++ionization_start;
    if (!(history->thermo[ionization_start].xe > 0. &&
          history->thermo[ionization_start].xe <= RECFAST_HYDROGEN_ESCAPE_FRACTION))
      return 1;
  }
  camb_scalar_sample_t* samples = malloc(history->count * sizeof *samples);
  real_t* temperature = malloc(history->count * sizeof *temperature);
  camb_mode_transfer_t* nodes = calloc(ell_count * k_count, sizeof *nodes);
  camb_power_grid_t grid = {0};
  camb_21cm_thermal_mode_t* thermal = evolve_ionization ? malloc(history->count * sizeof *thermal) : NULL;
  real_t* electron = evolve_ionization ? malloc(history->count * sizeof *electron) : NULL;
  real_t* spin = NULL;
  const size_t multipoles = CAMB_PHOTON_MULTIPOLE_COUNT;
  real_t* photon = reionization ? malloc(history->count * multipoles * sizeof *photon) : NULL;
  camb_21cm_hierarchy_source_t* emission = reionization ? malloc(history->count * sizeof *emission) : NULL;
  camb_21cm_hierarchy_sample_t* scattered = reionization ? malloc(history->count * sizeof *scattered) : NULL;
  int rc = 1;
  if (line_terms & CAMB_21CM_EVOLVE_SPIN) {
    size_t start = 0;
    while (start < evolution_last && history->background[start].a < CAMB_21CM_SPIN_EVOLUTION_START_A) ++start;
    if (history->background[start].a >= CAMB_21CM_SPIN_EVOLUTION_START_A) {
      camb_21cm_background_t initial;
      spin = calloc(history->count, sizeof *spin);
      if (!spin || camb_21cm_background(cosmology, history, start, &initial) ||
          camb_21cm_evolve_spin_temperature(cosmology, history, start, evolution_last, initial.spin_kelvin, spin))
        goto out;
    }
  }
  if (!samples || !temperature || !nodes || camb_scalar_power_grid(0., k, power, k_count, &grid) ||
      (reionization && (!photon || !emission || !scattered)) || (evolve_ionization && (!thermal || !electron)))
    goto out;
  real_t mean = 1., other_mean = 1.;
  if ((line_terms & CAMB_21CM_FRACTIONAL_POWER) &&
      window_mean_brightness(cosmology, history, window, first, last, spin, &mean))
    goto out;
  if (line_terms & CAMB_21CM_FRACTIONAL_POWER) {
    other_mean = mean;
    if (other && window_mean_brightness(cosmology, history, other, other_first, other_last, spin, &other_mean))
      goto out;
  }
  for (size_t i = 0; i < k_count; ++i) {
    int evolve_failed = reionization
                            ? camb_scalar_evolve_photons_initial(cosmology, history, k[i], condition, step_scale,
                                                                 samples, multipoles, photon)
                            : camb_scalar_evolve_initial(cosmology, history, k[i], condition, step_scale, samples);
    if (evolve_failed) goto out;
    if (evolve_ionization) {
      const camb_scalar_sample_t* at = samples + ionization_start;
      real_t xe = history->thermo[ionization_start].xe;
      real_t a = history->background[ionization_start].a;
      real_t radiation = cosmology->temperature / a;
      real_t photon = at->photon[0] / BLACKBODY_TEMPERATURE_EXPONENT;
      camb_21cm_thermal_mode_t initial = {
          photon,
          equation_saha_perturbation(xe, radiation, at->matter.baryon_contrast, photon),
      };
      if (camb_21cm_evolve_thermal_mode(cosmology, history, samples, ionization_start, evolution_last, k[i], initial,
                                        thermal))
        goto out;
      for (size_t j = evolution_first; j <= evolution_last; ++j) {
        temperature[j] = thermal[j].matter_temperature;
        electron[j] = thermal[j].electron_fraction;
      }
    } else if (camb_21cm_evolve_matter_temperature(cosmology, history, samples, NULL, 0, k[i],
                                                   samples[0].photon[0] / 4., temperature)) {
      goto out;
    }
    if (reionization) {
      real_t ell_max = (real_t)multipoles - 1.;
      if (camb_21cm_hierarchy_sources(cosmology, history, window, samples, temperature, electron, spin, first, last,
                                      k[i], emission) ||
          camb_21cm_evolve_hierarchy(history, emission, photon, multipoles, first, history->count - 1, k[i],
                                     ell_max / (ell_max - 2.), step_scale, scattered))
        goto out;
    }
    for (size_t j = 0; j < ell_count; ++j) {
      camb_mode_transfer_t* node = nodes + j * k_count + i;
      if (project_gaussian(cosmology, history, window, samples, temperature, electron, first, last, (unsigned)ells[j],
                           k[i], line_terms, spin, &node->t) ||
          (other && project_gaussian(cosmology, history, other, samples, temperature, electron, other_first, other_last,
                                     (unsigned)ells[j], k[i], line_terms, spin, &node->e)))
        goto out;
      if (reionization) {
        real_t rescattered;
        if (camb_21cm_project_reionization_temperature(history, scattered, first, (unsigned)ells[j], k[i],
                                                       &rescattered) ||
            camb_21cm_project_reionization_e(history, scattered, first, (unsigned)ells[j], k[i], &node->e))
          goto out;
        node->t += rescattered;
      }
    }
  }
  for (size_t j = 0; j < ell_count; ++j) {
    angular_result_t result;
    /* Both window transfers carry the original brightness units. */
    if (camb_integrate_spectra(&grid, ells[j], cosmology->temperature, nodes + j * k_count, NULL, &result, NULL))
      goto out;
    camb_21cm_angular_power_t row = {
        .lqc_cl_mk2 = other ? result.lqc_cl.te : result.lqc_cl.tt,
        .gr_cl_mk2 = other ? result.gr_cl.te : result.gr_cl.tt,
    };
    if (reionization) {
      row.ee_mk2 = result.lqc_cl.ee;
      row.gr_ee_mk2 = result.gr_cl.ee;
      row.te_mk2 = result.lqc_cl.te;
      row.gr_te_mk2 = result.gr_cl.te;
    }
    if (line_terms & CAMB_21CM_FRACTIONAL_POWER) {
      row.lqc_cl_fractional = (row.lqc_cl_mk2 / mean) / other_mean;
      row.gr_cl_fractional = (row.gr_cl_mk2 / mean) / other_mean;
      row.ee_fractional = (row.ee_mk2 / mean) / mean;
      row.gr_ee_fractional = (row.gr_ee_mk2 / mean) / mean;
      row.te_fractional = (row.te_mk2 / mean) / mean;
      row.gr_te_fractional = (row.gr_te_mk2 / mean) / mean;
      if (!real_isfinite(row.lqc_cl_fractional) || !real_isfinite(row.gr_cl_fractional) ||
          !real_isfinite(row.ee_fractional) || !real_isfinite(row.gr_ee_fractional) ||
          !real_isfinite(row.te_fractional) || !real_isfinite(row.gr_te_fractional))
        goto out;
    }
    out[j] = row;
  }
  rc = 0;
out:
  free(scattered);
  free(emission);
  free(photon);
  free(spin);
  free(electron);
  free(thermal);
  camb_power_grid_release(&grid);
  free(nodes);
  free(temperature);
  free(samples);
  return rc;
}

/* Compute finite-band, basic flat-space 21 cm auto-spectra.
 * Evolves adiabatic modes and gas temperature; optional `CAMB_21CM_*` flags
 * enable ionization evolution, spin evolution, fractional normalization, and
 * reionization EE/TE polarization.
 */
int camb_21cm_gaussian_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               const camb_gaussian_window_t* window, size_t first, size_t last, const int* ells,
                               size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                               real_t step_scale, unsigned line_terms, camb_21cm_angular_power_t* out) {
  return camb_21cm_gaussian_spectra_initial(cosmology, history, window, first, last, NULL, 0, 0, ells, ell_count, k,
                                            power, k_count, step_scale, line_terms, NULL, out);
}

int camb_21cm_gaussian_cross_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                     const camb_gaussian_window_t* window, size_t first, size_t last,
                                     const camb_gaussian_window_t* other, size_t other_first, size_t other_last,
                                     const int* ells, size_t ell_count, const real_t* k, const transfer_power_t* power,
                                     size_t k_count, real_t step_scale, unsigned line_terms,
                                     camb_21cm_angular_power_t* out) {
  if (!other) return 1;
  return camb_21cm_gaussian_spectra_initial(cosmology, history, window, first, last, other, other_first, other_last,
                                            ells, ell_count, k, power, k_count, step_scale, line_terms, NULL, out);
}

int camb_21cm_ionization_derivative(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t node,
                                    const camb_21cm_perturbations_t* delta, real_t* out) {
  if (!cosmology || !(cosmology->helium_y >= 0. && cosmology->helium_y < 1.) || !history || !history->background ||
      !history->thermo || node >= history->count || !delta || !out)
    return 1;
  const late_point_t* point = history->background + node;
  const thermo_point_t* gas = history->thermo + node;
  if (gas->a != point->a) return 1;
  camb_gas_point_t state = {.a = point->a,
                            .matter = gas->baryon_temperature,
                            .xe = gas->xe,
                            .density = hydrogen_density(cosmology, history, point->a),
                            .expansion = equation_hubble_per_second(point->hubble)};
  real_t value = camb_gas_ionization_rhs(&state, delta->density, delta->matter_temperature, delta->electron_fraction,
                                         delta->velocity);
  if (!real_isfinite(value)) return 1;
  *out = value;
  return 0;
}

/** Linearized coefficients of the coupled matter-temperature and electron equations. */
typedef struct {
  temperature_equation_t temperature;
  real_t electron_driver, electron_temperature, electron_self;
} thermal_equation_t;

/** Evaluate the coupled temperature and ionization ODE coefficients at one node.
 * @param cosmology Cosmology parameters.
 * @param history Background and thermal history.
 * @param node History node index.
 * @param sample Scalar perturbation sample at `node`.
 * @param k Physical wavenumber in Mpc^-1.
 * @param helium Helium-to-hydrogen number ratio.
 * @param out Output coupled ODE coefficients.
 * @return Zero on success, or one on invalid state or evaluation failure.
 */
static int thermal_equation(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t node,
                            const camb_scalar_sample_t* sample, real_t k, real_t helium, thermal_equation_t* out) {
  const late_point_t* point = history->background + node;
  real_t h = point->conformal_hubble;
  if (!(h > 0.) || !real_isfinite(h) ||
      temperature_equation(cosmology, point, history->thermo + node, sample, k, helium, &out->temperature))
    return 1;
  camb_21cm_perturbations_t delta = {
      .density = sample->matter.baryon_contrast,
      .velocity = (k / h) * (sample->metric.expansion + sample->matter.baryon_velocity) / 3.,
  };
  const camb_21cm_perturbations_t unit_temperature = {.matter_temperature = 1.};
  const camb_21cm_perturbations_t unit_electron = {.electron_fraction = 1.};
  return camb_21cm_ionization_derivative(cosmology, history, node, &delta, &out->electron_driver) ||
         camb_21cm_ionization_derivative(cosmology, history, node, &unit_temperature, &out->electron_temperature) ||
         camb_21cm_ionization_derivative(cosmology, history, node, &unit_electron, &out->electron_self);
}

int camb_21cm_evolve_thermal_mode(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                  const camb_scalar_sample_t* samples, size_t first, size_t last, real_t k,
                                  camb_21cm_thermal_mode_t initial, camb_21cm_thermal_mode_t* out) {
  if (!cosmology || !(cosmology->temperature > 0.) || !(cosmology->helium_y >= 0. && cosmology->helium_y < 1.) ||
      !history || !history->background || !history->thermo || first > last || last >= history->count || !samples ||
      !out || !(k > 0.) || !real_isfinite(k) || !real_isfinite(initial.matter_temperature) ||
      !real_isfinite(initial.electron_fraction))
    return 1;
  real_t helium = helium_to_hydrogen_number_ratio(cosmology->helium_y);
  thermal_equation_t previous;
  if (thermal_equation(cosmology, history, first, samples + first, k, helium, &previous)) return 1;
  out[first] = initial;
  for (size_t i = first + 1; i <= last; ++i) {
    real_t step = history->background[i].eta - history->background[i - 1].eta;
    thermal_equation_t current;
    if (!(step > 0.) || !real_isfinite(step) ||
        thermal_equation(cosmology, history, i, samples + i, k, helium, &current))
      return 1;

    /* Averaged coefficients and an implicit midpoint update for the
     * two coupled linear equations. */
    real_t p = -.25 * step * (previous.temperature.damping + current.temperature.damping);
    real_t q = .25 * step * (previous.temperature.ionization + current.temperature.ionization);
    real_t r = .25 * step * (previous.electron_temperature + current.electron_temperature);
    real_t s = .25 * step * (previous.electron_self + current.electron_self);
    real_t thermal_rhs = (1. + p) * initial.matter_temperature + q * initial.electron_fraction +
                         .5 * step * (previous.temperature.driver + current.temperature.driver);
    real_t electron_rhs = r * initial.matter_temperature + (1. + s) * initial.electron_fraction +
                          .5 * step * (previous.electron_driver + current.electron_driver);
    real_t determinant = (1. - p) * (1. - s) - q * r;
    if (!real_isfinite(determinant) || determinant == 0.) return 1;
    initial = (camb_21cm_thermal_mode_t){
        ((1. - s) * thermal_rhs + q * electron_rhs) / determinant,
        (r * thermal_rhs + (1. - p) * electron_rhs) / determinant,
    };
    if (!real_isfinite(initial.matter_temperature) || !real_isfinite(initial.electron_fraction)) return 1;
    out[i] = initial;
    previous = current;
  }
  return 0;
}

int camb_21cm_evolve_spin_temperature(const cmb_cosmology_t* cosmology, const cmb_history_t* history, size_t first,
                                      size_t last, real_t initial, real_t* out) {
  if (!cosmology || !(cosmology->temperature > 0.) || !(cosmology->helium_y >= 0. && cosmology->helium_y < 1.) ||
      !history || !history->background || !history->thermo || first > last || last >= history->count || !out ||
      !(initial > 0.) || !real_isfinite(initial))
    return 1;

  real_t previous_driver = 0., previous_damping = 0., inverse = 0.;
  for (size_t i = first; i <= last; ++i) {
    const late_point_t* point = history->background + i;
    const thermo_point_t* gas = history->thermo + i;
    real_t a = point->a, neutral = 1. - gas->xe;
    camb_21cm_collision_rates_t rates;
    if (!(a > 0. && a <= 1.) || gas->a != a || !real_isfinite(point->eta) || !(gas->xe >= 0. && gas->xe < 1.) ||
        camb_21cm_collision_rates(gas->baryon_temperature, &rates))
      return 1;
    real_t density = hydrogen_density(cosmology, history, a);
    real_t radiation = cosmology->temperature / a;
    real_t collision = density * (neutral * rates.hydrogen_rate + gas->xe * rates.electron_rate);
    real_t coupling = CAMB_21CM_TRANSITION_RATE_S_INV / CAMB_21CM_LINE_TEMPERATURE_K;

    /* Evolve (1 - x_H)/T_s so the neutral-fraction derivative
     * cancels. The reciprocal-temperature equation is then linear
     * and stiff-safe. */
    real_t conversion = CAMB_21CM_SPIN_RELAXATION_FACTOR * a * SECONDS_PER_MPC;
    real_t driver = conversion * neutral * (collision / gas->baryon_temperature + coupling);
    real_t damping = conversion * (collision + radiation * coupling);
    if (!real_isfinite(driver) || !real_isfinite(damping) || !(density >= 0.)) return 1;
    if (i == first) {
      inverse = neutral / initial;
      out[i] = initial;
    } else {
      real_t step = point->eta - point[-1].eta;
      if (!(step > 0.) || !real_isfinite(step)) return 1;
      real_t depth = step * (.5 * previous_damping + .5 * damping);
      inverse = relax_with_constant_source(inverse, depth, step, .5 * previous_driver + .5 * driver);
      real_t spin = neutral / inverse;
      if (!(spin > 0.) || !real_isfinite(spin)) return 1;
      out[i] = spin;
    }
    previous_driver = driver;
    previous_damping = damping;
  }
  return 0;
}

int camb_21cm_spin_drive(const camb_gas_point_t* gas, real_t spin, const camb_21cm_perturbations_t* delta,
                         camb_spin_drive_t* out) {
  camb_21cm_collision_rates_t rates;
  if (!gas || !delta || !out || !(gas->a > 0. && gas->a <= 1.) || !(spin > 0.) || !(gas->radiation > 0.) ||
      !(gas->density >= 0.) || !(gas->xe >= 0. && gas->xe <= 1.) || camb_21cm_collision_rates(gas->matter, &rates))
    return 1;
  real_t hydrogen = gas->density * (1. - gas->xe) * rates.hydrogen_rate;
  real_t electron = gas->density * gas->xe * rates.electron_rate;
  real_t collision = hydrogen + electron;
  real_t delta_collision =
      collision * delta->density +
      (hydrogen * rates.hydrogen_log_slope + electron * rates.electron_log_slope) * delta->matter_temperature;
  real_t ratio = spin / gas->matter;
  real_t radiative = CAMB_21CM_TRANSITION_RATE_S_INV / CAMB_21CM_LINE_TEMPERATURE_K;
  real_t damping = ratio * collision + spin * radiative;
  real_t driver = ratio * collision * delta->matter_temperature + (1. - ratio) * delta_collision +
                  gas->radiation * delta->radiation_temperature * radiative;
  if (!(damping > 0.)) return 1;
  /* CAMB limits the relaxation rate without changing the equilibrium solution. */
  if (!(gas->expansion > 0.) || !real_isfinite(gas->expansion)) return 1;
  const real_t rate = CAMB_21CM_SPIN_RELAXATION_FACTOR * damping;
  out->rate = gas->a * SECONDS_PER_MPC * real_fmin(rate, CAMB_21CM_SPIN_MAX_HUBBLE_RATE * gas->expansion);
  out->equilibrium = driver / damping;
  return !(out->rate > 0.) || !real_isfinite(out->rate) || !real_isfinite(out->equilibrium);
}

int camb_21cm_evolve_spin_perturbation(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                       const camb_scalar_sample_t* samples, const real_t* matter_delta,
                                       const real_t* spin_kelvin, size_t first, size_t last, real_t initial,
                                       real_t* out) {
  if (!cosmology || !(cosmology->temperature > 0.) || !(cosmology->helium_y >= 0. && cosmology->helium_y < 1.) ||
      !history || !history->background || !history->thermo || first > last || last >= history->count || !samples ||
      !matter_delta || !spin_kelvin || !out || !real_isfinite(initial))
    return 1;

  camb_spin_drive_t previous = {0};
  real_t perturbation = initial;
  for (size_t i = first; i <= last; ++i) {
    const late_point_t* point = history->background + i;
    const thermo_point_t* thermal = history->thermo + i;
    real_t a = point->a;
    if (!(a > 0. && a <= 1.) || thermal->a != a || !real_isfinite(point->eta)) return 1;
    camb_gas_point_t gas = {.a = a,
                            .expansion = equation_hubble_per_second(point->hubble),
                            .matter = thermal->baryon_temperature,
                            .xe = thermal->xe,
                            .radiation = cosmology->temperature / a,
                            .density = hydrogen_density(cosmology, history, a)};
    camb_21cm_perturbations_t delta = {.density = samples[i].matter.baryon_contrast,
                                       .matter_temperature = matter_delta[i],
                                       .radiation_temperature = samples[i].photon[0] / BLACKBODY_TEMPERATURE_EXPONENT};
    camb_spin_drive_t current;
    if (camb_21cm_spin_drive(&gas, spin_kelvin[i], &delta, &current)) return 1;
    if (i > first) {
      real_t step = point->eta - point[-1].eta;
      if (!(step > 0.) || !real_isfinite(step)) return 1;
      real_t depth = .5 * step * (previous.rate + current.rate);
      perturbation = equation_linear_relaxation(perturbation, depth, previous.equilibrium, current.equilibrium);
      if (!real_isfinite(perturbation)) return 1;
    }
    out[i] = perturbation;
    previous = current;
  }
  return 0;
}

/** Borrowed history, source arrays, and scratch buffer for RK4 hierarchy stepping. */
typedef struct {
  const cmb_history_t* history;
  const camb_21cm_hierarchy_source_t* sources;
  const real_t* photons;
  real_t* photon_at_stage;
  size_t count;
  real_t k, polarization_closure;
} LineHierarchyEvolution;

/** Linearly interpolate between adjacent node values.
 * @param left Value at `fraction == 0`.
 * @param right Value at `fraction == 1`.
 * @param fraction Normalized cell coordinate.
 * @return Interpolated value.
 */
static real_t interpolate_line(real_t left, real_t right, real_t fraction) { return left + fraction * (right - left); }

/** Evaluate the rescattering hierarchy RHS inside one history interval.
 * @param context Pointer to `LineHierarchyEvolution`.
 * @param index Lower history node index of the cell.
 * @param fraction Normalized position within `[index, index + 1]`.
 * @param state Current intensity and polarization multipoles.
 * @param derivative Output time derivatives per conformal Mpc.
 * @return Zero on success, or nonzero if `camb_21cm_hierarchy_rhs` fails.
 */
static int line_hierarchy_cell(const void* context, size_t index, real_t fraction, const real_t* state,
                               real_t* derivative) {
  const LineHierarchyEvolution* e = context;
  const camb_21cm_hierarchy_source_t* left = e->sources + index;
  const camb_21cm_hierarchy_source_t* right = left + 1;
  const late_point_t* axis = e->history->background + index;
  const thermo_point_t* gas = e->history->thermo + index;
  camb_21cm_hierarchy_source_t source = {
      .brightness_window = interpolate_line(left->brightness_window, right->brightness_window, fraction),
      .radiation_window = interpolate_line(left->radiation_window, right->radiation_window, fraction),
      .velocity_window = interpolate_line(left->velocity_window, right->velocity_window, fraction),
      .density = interpolate_line(left->density, right->density, fraction),
      .spin_source = interpolate_line(left->spin_source, right->spin_source, fraction),
      .baryon_velocity = interpolate_line(left->baryon_velocity, right->baryon_velocity, fraction),
      .expansion = interpolate_line(left->expansion, right->expansion, fraction),
      .shear = interpolate_line(left->shear, right->shear, fraction),
  };
  const real_t* photons = e->photons + index * e->count;
  for (size_t ell = 0; ell < e->count; ++ell)
    e->photon_at_stage[ell] = interpolate_line(photons[ell], photons[e->count + ell], fraction);
  return camb_21cm_hierarchy_rhs(e->k, interpolate_line(axis[0].eta, axis[1].eta, fraction),
                                 interpolate_line(gas[0].opacity_mpc_inv, gas[1].opacity_mpc_inv, fraction),
                                 e->polarization_closure, &source, e->photon_at_stage, state, state + e->count,
                                 e->count, derivative, derivative + e->count);
}

int camb_21cm_evolve_hierarchy(const cmb_history_t* history, const camb_21cm_hierarchy_source_t* sources,
                               const real_t* photon, size_t count, size_t first, size_t last, real_t k,
                               real_t polarization_closure, real_t step_scale, camb_21cm_hierarchy_sample_t* out) {
  if (!history || !history->background || !history->thermo || !sources || !photon || count < 4 ||
      count > SIZE_MAX / CAMB_21CM_SOURCE_COMPONENTS / sizeof(real_t) || first >= last || last >= history->count ||
      history->count > SIZE_MAX / count / sizeof(real_t) || !(k > 0.) || !real_isfinite(k) ||
      !(polarization_closure > 0.) || !real_isfinite(polarization_closure) || !(step_scale > 0. && step_scale <= 1.) ||
      !out)
    return 1;
  size_t state_size = 2 * count - 2;
  real_t* state = calloc(CAMB_21CM_LINE_WORK_BLOCKS * state_size + count, sizeof *state);
  if (!state) return 1;
  LineHierarchyEvolution evolution = {
      history, sources, photon, state + CAMB_21CM_LINE_WORK_BLOCKS * state_size, count, k, polarization_closure,
  };
  int rc = 1;
  out[first] = (camb_21cm_hierarchy_sample_t){0};
  for (size_t i = first; i < last; ++i) {
    real_t eta = history->background[i].eta;
    real_t span = history->background[i + 1].eta - eta;
    real_t opacity = real_fmax(history->thermo[i].opacity_mpc_inv, history->thermo[i + 1].opacity_mpc_inv);
    if (!(eta > 0.) || !real_isfinite(eta) || !(span > 0.) || !real_isfinite(span) || !(opacity >= 0.) ||
        !real_isfinite(opacity))
      goto out;
    /* Bound the RK4 step by streaming, Thomson scattering, and
     * closure. */
    real_t step = CAMB_21CM_HIERARCHY_STEP_FRACTION * step_scale / (k + opacity + (count + REAL_C(2.)) / eta);
    if (camb_rk4_cell(line_hierarchy_cell, &evolution, i, span, step, state_size, state, state + state_size)) goto out;
    out[i + 1] = (camb_21cm_hierarchy_sample_t){state[2], state[count], state[0]};
  }
  rc = 0;
out:
  free(state);
  return rc;
}

int camb_21cm_project_reionization_e(const cmb_history_t* history, const camb_21cm_hierarchy_sample_t* samples,
                                     size_t first, unsigned ell, real_t k, real_t* out) {
  if (!history || history->count < 2 || history->count > BACKGROUND_MAX_NODES || first >= history->count || !samples ||
      !out)
    return 1;
  real_t* polarization = calloc(history->count, sizeof *polarization);
  if (!polarization) return 1;
  /* CAMB's line source uses 15/2 where the scalar CMB source uses 15/8.
   */
  for (size_t i = first; i < history->count; ++i)
    polarization[i] =
        CAMB_21CM_LINE_POLARIZATION_SCALE *
        (equation_polarization_source(samples[i].intensity_quadrupole, samples[i].polarization_quadrupole));
  int rc = cmb_polarization_transfer(ell, k, history, polarization, history->count, out);
  free(polarization);
  return rc;
}

int camb_21cm_hierarchy_sources(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                const camb_gaussian_window_t* window, const camb_scalar_sample_t* samples,
                                const real_t* matter_delta, const real_t* electron_delta, const real_t* spin_kelvin,
                                size_t first, size_t last, real_t k, camb_21cm_hierarchy_source_t* out) {
  if (!cosmology || !history || !history->background || !history->thermo || first > last || last >= history->count ||
      history->count > BACKGROUND_MAX_NODES || !window || !samples || !matter_delta || !out)
    return 1;
  real_t integrated_velocity = 0.;
  real_t previous_brightness_over_a = 0.;
  real_t previous_window = 0.;
  for (size_t i = 0; i < history->count; ++i) {
    if (i < first || i > last) {
      out[i] = (camb_21cm_hierarchy_source_t){0};
      if (integrated_velocity != 0.) {
        out[i].velocity_window = integrated_velocity;
        out[i].expansion = samples[i].metric.expansion;
        out[i].shear = samples[i].metric.shear;
      }
      continue;
    }
    const late_point_t* point = history->background + i;
    camb_21cm_background_t line;
    camb_21cm_perturbations_t delta;
    real_t spin_source, window_a;
    if (line_mode_source(cosmology, history, i, samples + i, k, matter_delta[i],
                         electron_delta ? electron_delta[i] : 0., spin_kelvin ? spin_kelvin[i] : 0., &line, &delta,
                         &spin_source) ||
        camb_gaussian_window_a(window, point->a, 1, &window_a))
      return 1;
    real_t depth = line.optical_depth;
    real_t absorbed = equation_absorbed_fraction(depth);
    real_t response = equation_absorption_log_derivative(depth, absorbed);
    real_t weight = line.brightness_millikelvin * window_a;
    /* CAMB adds the integral of a W(a) d(T_b/a) to the local velocity
     * window. Integrate in brightness difference form on each cell.
     */
    real_t brightness_over_a = line.brightness_millikelvin / point->a;
    real_t velocity_selection = point->a * window_a;
    if (i > first)
      integrated_velocity +=
          .5 * (velocity_selection + previous_window) * (brightness_over_a - previous_brightness_over_a);
    previous_brightness_over_a = brightness_over_a;
    previous_window = velocity_selection;
    camb_21cm_hierarchy_source_t source = {
        .brightness_window = point->conformal_hubble * weight,
        .radiation_window =
            point->conformal_hubble * window_a * MILLIKELVIN_PER_KELVIN * cosmology->temperature * absorbed,
        .velocity_window = integrated_velocity - response * weight,
        .density = delta.density,
        .spin_source = spin_source,
        .baryon_velocity = samples[i].matter.baryon_velocity,
        .expansion = samples[i].metric.expansion,
        .shear = samples[i].metric.shear,
    };
    if (!real_isfinite(source.brightness_window) || !real_isfinite(source.radiation_window) ||
        !real_isfinite(source.velocity_window))
      return 1;
    out[i] = source;
  }
  return 0;
}

int camb_21cm_project_reionization_temperature(const cmb_history_t* history,
                                               const camb_21cm_hierarchy_sample_t* samples, size_t first, unsigned ell,
                                               real_t k, real_t* out) {
  if (!history || !history->background || !history->thermo || first >= history->count || !samples || !out || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || !(k > 0.) || !real_isfinite(k))
    return 1;
  real_t today = history->background[history->count - 1].eta;
  real_t sum = 0., previous = 0.;
  for (size_t i = first; i < history->count; ++i) {
    const late_point_t* point = history->background + i;
    real_t radial, first_derivative, second_derivative;
    real_t span = i ? point->eta - point[-1].eta : 0.;
    if (!real_isfinite(point->eta) || point->eta < 0. || (i && !(span > 0.)) ||
        cmb_bessel_derivatives(ell, k * (today - point->eta), &radial, &first_derivative, &second_derivative))
      return 1;
    real_t scatter = equation_polarization_source(samples[i].intensity_quadrupole, samples[i].polarization_quadrupole);
    /* In the flat hierarchy the quadrupole angular source is
     * -5 polter P_2. Its radial projection is (5/2)(j + 3j''). */
    real_t value = history->thermo[i].visibility_mpc_inv *
                   (samples[i].intensity_monopole * radial +
                    CAMB_21CM_SCATTERING_QUADRUPOLE_PROJECTION * scatter * (radial + 3. * second_derivative));
    if (!real_isfinite(value)) return 1;
    sum += .5 * span * (previous + value);
    previous = value;
  }
  if (!real_isfinite(sum)) return 1;
  *out = sum;
  return 0;
}
