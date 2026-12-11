#include <constants.h>
#include <equations.h>
#include <float.h>
#include <math.h>
#include <saha.h>

/*
 * Write S_i = (mu_i k_B T / (2 pi hbar^2))^(3/2)
 *  * (2 g_ion/g_atom) exp(-E_i / (k_B T)) / n_H.
 * Adjacent ionic abundances obey n_next/n_prev = S_i / x_e.
 * Reduce the electron mass against a proton or a 4-proton-mass ion.
 */
static saha_ratios_t saha_ratios(double temperature, double n_h, double y)
{
  const accepted_constants_t *accepted = &accepted_constants;
  double mass_ratio =
      accepted->atomic.electron_mass_kg / accepted->late.proton_mass_kg;
  double log_phase = accepted->atomic.saha_temperature_power *
			 (log(accepted->atomic.electron_mass_kg) +
			  log(accepted->late.boltzmann_j_k) + log(temperature) -
			  log(2. * pi) - 2. * log(accepted->late.hbar_j_s)) -
		     log(n_h);
  double h_phase =
      log_phase - accepted->atomic.saha_temperature_power * log1p(mass_ratio);
  double he_phase =
      log_phase -
      accepted->atomic.saha_temperature_power *
	  log1p(mass_ratio / accepted->atomic.helium_to_hydrogen_mass_ratio);
  double ev_to_k = accepted->late.electronvolt_j / accepted->late.boltzmann_j_k;

  return (saha_ratios_t){
      .hydrogen =
	  h_phase - accepted->atomic.hydrogen_ev * ev_to_k / temperature,
      .helium_first = he_phase +
		      log(accepted->atomic.helium_first_saha_weight) -
		      accepted->atomic.helium_first_ev * ev_to_k / temperature,
      .helium_second =
	  he_phase - accepted->atomic.helium_second_ev * ev_to_k / temperature,
      .helium_abundance = helium_to_hydrogen_number_ratio(y),
  };
}

static saha_state_t saha_populations(const saha_ratios_t *ratios, double log_xe)
{
  double h_ii = ratios->hydrogen - log_xe;
  double he_ii = ratios->helium_first - log_xe;
  double he_iii = he_ii + (ratios->helium_second - log_xe);
  double h_shift = fmax(0., h_ii);
  double he_shift = fmax(0., fmax(he_ii, he_iii));
  saha_state_t state;
  double h_norm, he_norm;

  /* Normalize after subtracting the largest log weight. */
  state.h_i = exp(-h_shift);
  state.h_ii = exp(h_ii - h_shift);
  h_norm = state.h_i + state.h_ii;
  state.h_i /= h_norm;
  state.h_ii /= h_norm;

  state.he_i = exp(-he_shift);
  state.he_ii = exp(he_ii - he_shift);
  state.he_iii = exp(he_iii - he_shift);
  he_norm = state.he_i + state.he_ii + state.he_iii;
  state.he_i /= he_norm;
  state.he_ii /= he_norm;
  state.he_iii /= he_norm;
  state.xe =
      state.h_ii + ratios->helium_abundance * (state.he_ii + 2. * state.he_iii);
  return state;
}

int saha_equilibrium(double temperature, double n_h, double y,
		     saha_state_t *out)
{
  /* Smallest positive binary64 value, including subnormals. */
  double lo = log(DBL_MIN) + log(DBL_EPSILON);
  saha_ratios_t ratios;
  double hi;

  if (!out || !isfinite(temperature) || temperature <= 0. || !isfinite(n_h) ||
      n_h <= 0. || !isfinite(y) || y < 0. || y >= 1.)
    return 1;
  ratios = saha_ratios(temperature, n_h, y);
  hi = log1p(2. * ratios.helium_abundance);

  /*
	 * Ion charge decreases with trial x_e, so neutrality has one root.
	 * Bisect in log x_e to resolve the weak-ionization tail. The configured
	 * iteration count spans the binary64 bracket, including cold underflow.
	 */
  for (size_t step = 0; step < policy_constants.saha.bisection_iterations;
       ++step) {
    double mid = lo + .5 * (hi - lo);
    saha_state_t state;

    if (mid == lo || mid == hi)
      break;
    state = saha_populations(&ratios, mid);
    if (state.xe > exp(mid))
      lo = mid;
    else
      hi = mid;
  }
  *out = saha_populations(&ratios, lo + .5 * (hi - lo));
  return 0;
}
