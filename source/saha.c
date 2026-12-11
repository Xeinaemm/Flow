#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <saha.h>

/**
 * Compute logarithmic Saha ionization ratios for H and He.
 * Writes S_i = (mu_i k_B T / (2 pi hbar^2))^(3/2)
 *  * (2 g_ion/g_atom) exp(-E_i / (k_B T)) / n_H.
 * Adjacent ionic abundances obey n_next/n_prev = S_i / x_e.
 * Reduces the electron mass against a proton or a 4-proton-mass ion.
 * @param temperature Gas temperature in K.
 * @param n_h Total hydrogen number density in m^-3.
 * @param y Helium mass fraction in [0, 1).
 * @return Logarithmic Saha ratios and helium-to-hydrogen number abundance.
 */
static saha_ratios_t saha_ratios(real_t temperature, real_t n_h, real_t y) {
  real_t mass_ratio = ATOMIC_ELECTRON_MASS_KG / PROTON_MASS_KG;
  real_t log_phase = ATOMIC_SAHA_TEMPERATURE_POWER *
                         (real_log(ATOMIC_ELECTRON_MASS_KG) + real_log(BOLTZMANN_J_K) + real_log(temperature) -
                          MATH_LN_TWO_PI - 2. * real_log(REDUCED_PLANCK_CONSTANT_J_S)) -
                     real_log(n_h);
  real_t h_phase = log_phase - ATOMIC_SAHA_TEMPERATURE_POWER * real_log1p(mass_ratio);
  real_t he_phase = log_phase - ATOMIC_SAHA_TEMPERATURE_POWER * real_log1p(mass_ratio / ATOMIC_HELIUM_MASS_NUMBER);
  real_t ev_to_k = ELECTRONVOLT_J / BOLTZMANN_J_K;

  return (saha_ratios_t){
      .hydrogen = h_phase - ATOMIC_HYDROGEN_EV * ev_to_k / temperature,
      .helium_first =
          he_phase + real_log(ATOMIC_HELIUM_FIRST_SAHA_WEIGHT) - ATOMIC_HELIUM_FIRST_EV * ev_to_k / temperature,
      .helium_second = he_phase - ATOMIC_HELIUM_SECOND_EV * ev_to_k / temperature,
      .helium_abundance = helium_to_hydrogen_number_ratio(y),
  };
}

/**
 * Evaluate normalized H and He ionic populations at a trial log electron fraction.
 * @param ratios Precomputed logarithmic Saha ratios and helium abundance.
 * @param log_xe Natural logarithm of the trial electron fraction x_e.
 * @return Normalized ionic fractions and resulting free-electron fraction x_e.
 */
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
  real_t lo = (REAL_MIN_EXP - REAL_MANT_DIG) * MATH_LN_TWO;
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
  for (size_t step = 0; step < SAHA_BISECTION_ITERATIONS; ++step) {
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
