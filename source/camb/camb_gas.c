/* CAMB recfast.f90, TRecfast_dDeltaxe_dtau.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_gas.h>
#include <constants.h>
#include <equations.h>

int camb_gas_at(const cmb_history_t* history, real_t a, real_t hubble, camb_gas_point_t* point) {
  if (!history || !point || !(hubble > 0.) || !real_isfinite(hubble) ||
      camb_recfast_gas_at(history->recfast_opacity, a, &point->xe, &point->matter))
    return 1;
  real_t today = history->summary.hydrogen_density_factor_m3 * hydrogen_mass_fraction(history->helium_y);
  point->a = a;
  point->radiation = history->cmb_today_k / a;
  point->density = equation_number_density(today, a);
  point->expansion = hubble / (a * SECONDS_PER_MPC);
  return !(point->density > 0. && point->radiation > 0. && real_isfinite(point->density) &&
           real_isfinite(point->expansion) && real_isfinite(point->radiation));
}

real_t camb_gas_ionization_rhs(const camb_gas_point_t* gas, real_t baryon, real_t temperature, real_t electron,
                               real_t velocity) {
  if (!gas) return NAN;
  const real_t a = gas->a, matter = gas->matter, xe = gas->xe, density = gas->density, expansion = gas->expansion;
  if (!(a > 0. && a <= 1. && matter > 0. && xe > 0. && xe < 1. && density > 0. && expansion > 0.)) return NAN;
  const real_t wavelength = REAL_C(1.) / ATOMIC_LYMAN_ALPHA_WAVENUMBER_M_INV;
  real_t ground = equation_wavenumber_kelvin(ATOMIC_RYDBERG_WAVENUMBER_M_INV);
  real_t excitation = equation_wavenumber_kelvin(ATOMIC_LYMAN_ALPHA_WAVENUMBER_M_INV);
  real_t threshold = ground - excitation;
  real_t phase = ELECTRON_SAHA_M_INV2_K_INV * matter;
  real_t scaled = matter / HYDROGEN_RATES_ALPHA_TEMPERATURE_K;
  real_t correction = HYDROGEN_RATES_ALPHA_C * real_pow(scaled, HYDROGEN_RATES_ALPHA_D);
  real_t capture = RECFAST_PERTURBATION_CAPTURE_FACTOR * HYDROGEN_RATES_ALPHA_M3_S *
                   real_pow(scaled, HYDROGEN_RATES_ALPHA_B) / (1. + correction);
  real_t photo = capture * phase * real_sqrt(phase) * real_exp(-threshold / matter);
  real_t ground_photo = photo * real_exp(-excitation / matter);
  real_t escape_density = wavelength * wavelength * wavelength * density / (MATH_EIGHT_PI * expansion);
  real_t neutral = 1. - xe;
  real_t decay = 1. + escape_density * HYDROGEN_RATES_TWO_PHOTON_S * neutral;
  real_t denominator = decay + escape_density * photo * neutral;
  real_t rescue = (a * SECONDS_PER_MPC) * decay / denominator;
  real_t capture_per_electron = xe * density * capture;
  real_t xe_log_dot = -rescue * (capture_per_electron - ground_photo * neutral / xe);
  real_t alpha_delta = (HYDROGEN_RATES_ALPHA_B - HYDROGEN_RATES_ALPHA_D * correction / (1. + correction)) * temperature;
  real_t beta_delta = alpha_delta + (ATOMIC_SAHA_TEMPERATURE_POWER + threshold / matter) * temperature;
  real_t rescue_delta = -photo * escape_density * ((baryon - velocity + beta_delta * decay) * neutral - xe * electron) /
                        (denominator * decay);
  real_t value = xe_log_dot * (rescue_delta + alpha_delta - electron) -
                 rescue * ((2. * electron + baryon) * capture_per_electron +
                           (electron - (ATOMIC_SAHA_TEMPERATURE_POWER + ground / matter) * neutral / xe * temperature) *
                               ground_photo);
  return real_isfinite(value) ? value : NAN;
}
