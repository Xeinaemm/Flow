#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <saha.h>

/*
 * Write S_i = (mu_i k_B T / (2 pi hbar^2))^(3/2)
 *  * (2 g_ion/g_atom) exp(-E_i / (k_B T)) / n_H.
 * Adjacent ionic abundances obey n_next/n_prev = S_i / x_e.
 * Reduce the electron mass against a proton or a 4-proton-mass ion.
 */
static saha_ratios_t saha_ratios(real_t temperature, real_t n_h, real_t y) {
  real_t mass_ratio = data.atomic.electron_mass_kg / data.late.proton_mass_kg;
  real_t log_phase = data.atomic.saha_temperature_power *
                         (real_log(data.atomic.electron_mass_kg) + real_log(data.late.boltzmann_j_k) +
                          real_log(temperature) - data.math.ln_two_pi - 2. * real_log(data.late.hbar_j_s)) -
                     real_log(n_h);
  real_t h_phase = log_phase - data.atomic.saha_temperature_power * real_log1p(mass_ratio);
  real_t he_phase =
      log_phase - data.atomic.saha_temperature_power * real_log1p(mass_ratio / data.atomic.helium_mass_number);
  real_t ev_to_k = data.late.electronvolt_j / data.late.boltzmann_j_k;

  return (saha_ratios_t){
      .hydrogen = h_phase - data.atomic.hydrogen_ev * ev_to_k / temperature,
      .helium_first = he_phase + real_log(data.atomic.helium_first_saha_weight) -
                      data.atomic.helium_first_ev * ev_to_k / temperature,
      .helium_second = he_phase - data.atomic.helium_second_ev * ev_to_k / temperature,
      .helium_abundance = helium_to_hydrogen_number_ratio(y),
  };
}

static saha_state_t saha_populations(const saha_ratios_t* ratios, real_t log_xe) {
  real_t h_ii = ratios->hydrogen - log_xe;
  real_t he_ii = ratios->helium_first - log_xe;
  real_t he_iii = he_ii + (ratios->helium_second - log_xe);
  real_t h_shift = real_fmax(0., h_ii);
  real_t he_shift = real_fmax(0., real_fmax(he_ii, he_iii));
  saha_state_t state;
  real_t h_norm, he_norm;

  /* Normalize after subtracting the largest log weight. */
  state.h_i = real_exp(-h_shift);
  state.h_ii = real_exp(h_ii - h_shift);
  h_norm = state.h_i + state.h_ii;
  state.h_i /= h_norm;
  state.h_ii /= h_norm;

  state.he_i = real_exp(-he_shift);
  state.he_ii = real_exp(he_ii - he_shift);
  state.he_iii = real_exp(he_iii - he_shift);
  he_norm = state.he_i + state.he_ii + state.he_iii;
  state.he_i /= he_norm;
  state.he_ii /= he_norm;
  state.he_iii /= he_norm;
  state.xe = state.h_ii + ratios->helium_abundance * (state.he_ii + 2. * state.he_iii);
  return state;
}

int saha_equilibrium(real_t temperature, real_t n_h, real_t y, saha_state_t* out) {
  /* Smallest positive representable value, including subnormals. */
  real_t lo = (REAL_MIN_EXP - REAL_MANT_DIG) * data.math.ln_two;
  saha_ratios_t ratios;
  real_t hi;

  if (!out || !real_isfinite(temperature) || temperature <= 0. || !real_isfinite(n_h) || n_h <= 0. ||
      !real_isfinite(y) || y < 0. || y >= 1.)
    return 1;
  ratios = saha_ratios(temperature, n_h, y);
  hi = real_log1p(2. * ratios.helium_abundance);

  /*
   * Ion charge decreases with trial x_e, so neutrality has one root.
   * Bisect in log x_e to resolve the weak-ionization tail. The configured
   * iteration count spans the log-density bracket, including cold underflow.
   */
  for (size_t step = 0; step < data.saha.bisection_iterations; ++step) {
    real_t mid = lo + .5 * (hi - lo);
    saha_state_t state;

    if (mid == lo || mid == hi) break;
    state = saha_populations(&ratios, mid);
    if (state.xe > real_exp(mid))
      lo = mid;
    else
      hi = mid;
  }
  *out = saha_populations(&ratios, lo + .5 * (hi - lo));
  return 0;
}
