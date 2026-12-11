/* C implementation of CAMB recfast.f90.
 * Based on Seager, Sasselov & Scott (1999, 2000) and Wong, Moss & Scott
 * (2008), with CAMB's escape and temperature corrections.
 * RECFAST was developed by Douglas Scott. See LICENSE-CAMB.
 */
#include <camb/camb_21cm.h>
#include <camb/camb_integrator.h>
#include <camb/camb_recfast.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>

/** Hydrogen and helium ion fractions and a times gas temperature. */
enum { hydrogen, helium, gas_temperature, variables };
/** Helium line indices for the two recombination channels. */
enum { singlet, triplet, line_count };
/** Uniform redshift nodes and cubic splines of xe, a T_b and optionally a T_s. */
struct camb_recfast_opacity {
  size_t count;
  real_t *redshift, *electrons, *curvature;
  real_t *temperature, *temperature_curvature;
  real_t *spin, *spin_curvature;
  real_t maximum_electrons, opacity_today, temperature_today, saha_end;
  real_t storage[];
};

/** Model-specific atomic rates and derived coefficients for pre-reionization evolution. */
typedef struct {
  const late_model_t* model;
  camb_recfast_options_t options;
  real_t helium_ratio, hydrogen_today;
  int coupled, hydrogen_saha;
  real_t fudge;
  real_t hydrogen_ground, hydrogen_lyman, hydrogen_binding;
  real_t helium_ground, helium_second, triplet_binding;
  real_t excitation[line_count], splitting[line_count], hydrogen_escape;
} recfast_t;

camb_recfast_options_t camb_recfast_defaults(void) {
  return (camb_recfast_options_t){.redshift_samples = CAMB_RECFAST_SAMPLES,
                                  .helium_rate_correction = 1,
                                  .hydrogen_correction = 1,
                                  .helium_switch = CAMB_HE_BOTH_CONTINUUM,
                                  .hydrogen_fudge = RECFAST_NOMINAL_HYDROGEN_FUDGE,
                                  .helium_fudge = RECFAST_HELIUM_FUDGE,
                                  .amplitude = {-RECFAST_BUMP_1_AMPLITUDE, RECFAST_BUMP_2_AMPLITUDE},
                                  .center = {RECFAST_BUMP_1_CENTER, RECFAST_BUMP_2_CENTER},
                                  .width = {RECFAST_BUMP_1_WIDTH, RECFAST_BUMP_2_WIDTH}};
}

/** The INI fudge is specified before the switch-dependent rate offset.
 * @param o RECFAST switch and input rate multiplier.
 * @return Adjusted hydrogen recombination multiplier.
 */
static real_t effective_hydrogen_fudge(const camb_recfast_options_t* o) {
  real_t fudge = o->hydrogen_fudge;
  if (o->hydrogen_correction) fudge -= RECFAST_NOMINAL_HYDROGEN_FUDGE - RECFAST_HYDROGEN_FUDGE;
  return fudge;
}

int camb_recfast_options_valid(const camb_recfast_options_t* o) {
  if (!o || o->redshift_samples < CAMB_RECFAST_MIN_SAMPLES ||
      (o->helium_rate_correction != 0 && o->helium_rate_correction != 1))
    return 0;
  real_t fudge = effective_hydrogen_fudge(o);
  if (!(fudge > 0.) || !real_isfinite(fudge) || !(o->helium_fudge > 0.) || !real_isfinite(o->helium_fudge) ||
      (o->spin_temperature != 0 && o->spin_temperature != 1) ||
      (o->hydrogen_correction != 0 && o->hydrogen_correction != 1) || o->helium_switch < CAMB_HE_PEEBLES ||
      o->helium_switch > CAMB_HE_BOTH_CONTINUUM)
    return 0;
  for (size_t j = 0; j < sizeof o->width / sizeof *o->width; ++j)
    if (!(o->width[j] > 0.) || !real_isfinite(o->width[j]) || !real_isfinite(o->center[j]) ||
        !real_isfinite(o->amplitude[j]))
      return 0;
  return 1;
}

/** Derive reaction rates and temperature scales for one recombination history.
 * @param r Destination for the derived RECFAST data.
 * @param model Background model and photon temperature.
 * @param helium_y Primordial helium mass fraction.
 * @param options RECFAST configuration, or NULL for CAMB defaults.
 * @return Zero on success and nonzero on failure.
 */
static int initialize(recfast_t* r, const late_model_t* model, real_t helium_y, const camb_recfast_options_t* options) {
  r->model = model;
  r->options = options ? *options : camb_recfast_defaults();
  const camb_recfast_options_t* o = &r->options;
  if (!camb_recfast_options_valid(o)) return 1;
  r->fudge = effective_hydrogen_fudge(o);
  r->helium_ratio = helium_to_hydrogen_number_ratio(helium_y);
  r->hydrogen_today = equation_hydrogen_density_today(model->c.omega_b, helium_y);
  r->hydrogen_ground = equation_wavenumber_kelvin(ATOMIC_RYDBERG_WAVENUMBER_M_INV);
  r->hydrogen_lyman = equation_wavenumber_kelvin(ATOMIC_LYMAN_ALPHA_WAVENUMBER_M_INV);
  r->hydrogen_binding = r->hydrogen_ground - r->hydrogen_lyman;
  r->helium_ground = equation_wavenumber_kelvin(RECFAST_HELIUM_IONIZATION_M_INV);
  r->helium_second = equation_wavenumber_kelvin(RECFAST_HELIUM_SECOND_M_INV);
  r->triplet_binding = equation_wavenumber_kelvin(RECFAST_TRIPLET_IONIZATION_M_INV);
  for (size_t i = 0; i < line_count; ++i) {
    real_t metastable = helium_lines[i].metastable_m_inv;
    r->excitation[i] = equation_wavenumber_kelvin(metastable);
    r->splitting[i] = equation_wavenumber_kelvin(helium_lines[i].resonance_m_inv - metastable);
  }
  real_t wavelength = REAL_C(1.) / ATOMIC_LYMAN_ALPHA_WAVENUMBER_M_INV;
  r->hydrogen_escape = wavelength * wavelength * wavelength / MATH_EIGHT_PI;
  return 0;
}

/** Calculate the net hydrogen recombination rate with gas-temperature detailed balance.
 * @param r Initialized RECFAST data.
 * @param ion Fraction of hydrogen nuclei that are ionized.
 * @param xe Free electrons per hydrogen nucleus.
 * @param n Hydrogen nuclei per cubic metre.
 * @param gas Gas temperature in kelvin.
 * @param radiation Photon temperature in kelvin.
 * @param phase Electron thermal phase-space density in inverse cubic metres.
 * @param hubble Physical Hubble rate in inverse seconds.
 * @return H (1 + z) times the derivative of the hydrogen ion fraction with respect to redshift.
 */
static real_t hydrogen_rate(const recfast_t* r, real_t ion, real_t xe, real_t n, real_t gas, real_t radiation,
                            real_t phase, real_t hubble) {
  real_t capture = equation_hydrogen_capture(gas);
  real_t photo = capture * phase * real_exp(-r->hydrogen_binding / gas);
  real_t change = xe * ion * n * capture - photo * (1. - ion) * real_exp(-r->hydrogen_lyman / gas);
  real_t escape = r->hydrogen_escape / hubble;
  if (r->options.hydrogen_correction) {
    const camb_recfast_options_t* o = &r->options;
    real_t log_temperature = real_log(radiation / RECFAST_LOG_TEMP_PIVOT_K);
    real_t correction = 1.;
    for (size_t j = 0; j < sizeof o->width / sizeof *o->width; ++j) {
      real_t z = (log_temperature - o->center[j]) / o->width[j];
      correction += o->amplitude[j] * real_exp(-z * z);
    }
    escape *= correction;
  }
  real_t depth = escape * n * real_fmax(0., 1. - ion);
  real_t decay = 1. + depth * RECFAST_TWO_PHOTON_S;
  return change * decay / (decay / r->fudge + depth * photo);
}

/** Decay rate with Sobolev escape and optional absorption by neutral H.
 * The triplet channel has an extra statistical weight in its continuum
 * term. The singlet continuum exponent is a RECFAST input.
 * @param r Initialized RECFAST data.
 * @param line Singlet or triplet line index.
 * @param neutral_he Neutral helium atoms per cubic metre.
 * @param neutral_h Neutral hydrogen atoms per cubic metre.
 * @param gas Gas temperature in kelvin.
 * @param hubble Physical Hubble rate in inverse seconds.
 * @param continuum Nonzero to include neutral hydrogen continuum absorption.
 * @return Effective radiative decay rate in inverse seconds.
 */
static real_t helium_escape(const recfast_t* r, size_t line, real_t neutral_he, real_t neutral_h, real_t gas,
                            real_t hubble, int continuum) {
  real_t wave = REAL_C(1.) / helium_lines[line].resonance_m_inv;
  real_t decay = helium_lines[line].resonance_decay_s;
  real_t area = wave * wave / MATH_EIGHT_PI;
  real_t optical_depth = 3. * decay * area * wave * neutral_he / hubble;
  real_t probability = -real_expm1(-optical_depth) / optical_depth;
  if (continuum) {
    real_t doppler = real_sqrt(2. * BOLTZMANN_J_K * gas / ATOMIC_HELIUM4_ATOM_MASS_KG) / wave;
    real_t gamma = 3. * decay * area * neutral_he /
                   (MATH_SQRT_PI * helium_lines[line].hydrogen_cross_section_m2 * doppler * neutral_h);
    real_t exponent = line == singlet ? r->options.helium_fudge : helium_lines[line].continuum_power;
    real_t absorption = REAL_C(1.) / (1. + helium_lines[line].continuum_scale * real_pow(gamma, exponent));
    probability += line == singlet ? absorption : absorption / 3.;
  }
  return decay * probability;
}

/** Combine the helium singlet and optional triplet recombination channels.
 * @param r Initialized RECFAST data.
 * @param ion_h Ionized hydrogen fraction.
 * @param ion_he Singly ionized helium fraction.
 * @param xe Free electrons per hydrogen nucleus.
 * @param n Hydrogen nuclei per cubic metre.
 * @param gas Gas temperature in kelvin.
 * @param phase Electron thermal phase-space density in inverse cubic metres.
 * @param hubble Physical Hubble rate in inverse seconds.
 * @return H (1 + z) times the derivative of the helium ion fraction with respect to redshift.
 */
static real_t helium_rate(const recfast_t* r, real_t ion_h, real_t ion_he, real_t xe, real_t n, real_t gas,
                          real_t phase, real_t hubble) {
  if (ion_he < RECFAST_HELIUM_FREEZE_FRACTION || r->helium_ratio == 0.) return 0.;
  camb_recfast_helium_t channel = r->options.helium_switch;
  if (ion_he > RECFAST_HELIUM_ESCAPE_MAX) channel = CAMB_HE_PEEBLES;
  real_t neutral = 1. - ion_he, neutral_he = r->helium_ratio * n * real_fmax(0., neutral);
  real_t capture = equation_helium_capture(singlet, gas);
  real_t photo =
      ATOMIC_HELIUM_FIRST_SAHA_WEIGHT * capture * phase * real_exp(-(r->helium_ground - r->excitation[singlet]) / gas);
  real_t escape;
  if (channel == CAMB_HE_PEEBLES) {
    real_t wave = REAL_C(1.) / helium_lines[singlet].resonance_m_inv;
    escape = wave * wave * wave / (MATH_EIGHT_PI * hubble);
  } else {
    int continuum = (channel == CAMB_HE_SINGLET_CONTINUUM || channel >= CAMB_HE_BOTH_SINGLET_CONTINUUM) &&
                    ion_h < RECFAST_HYDROGEN_SINGLET_LIMIT;
    real_t rate = helium_escape(r, singlet, neutral_he, n * (1. - ion_h), gas, hubble, continuum);
    escape = REAL_C(1.) / (3. * rate * neutral_he);
  }
  real_t boltzmann = real_exp(real_fmin(RECFAST_BOLTZMANN_LOG_LIMIT, r->splitting[singlet] / gas));
  real_t depth = escape * neutral_he * boltzmann;
  real_t factor = (1. + depth * HELIUM_TWO_PHOTON_S) / (1. + depth * (HELIUM_TWO_PHOTON_S + photo));
  real_t change = (xe * ion_he * n * capture - photo * neutral * real_exp(-r->excitation[singlet] / gas)) * factor;
  if (channel >= CAMB_HE_TRIPLET) {
    int continuum = (channel == CAMB_HE_TRIPLET_CONTINUUM || channel == CAMB_HE_BOTH_CONTINUUM) &&
                    ion_h <= RECFAST_HYDROGEN_TRIPLET_LIMIT;
    real_t rate = helium_escape(r, triplet, neutral_he, n * (1. - ion_h), gas, hubble, continuum);
    rate *= real_exp(-r->splitting[triplet] / gas);
    capture = equation_helium_capture(triplet, gas);
    photo = capture * phase * (ATOMIC_HELIUM_FIRST_SAHA_WEIGHT / 3.) * real_exp(-r->triplet_binding / gas);
    change += (xe * ion_he * n * capture - 3. * photo * neutral * real_exp(-r->excitation[triplet] / gas)) * rate /
              (rate + photo);
  }
  return change;
}

/** Saha ionization ratio evaluated at the photon temperature.
 * @param r RECFAST density and temperature data.
 * @param u One plus redshift.
 * @param binding Ground-state ionization energy in kelvin.
 * @return Ratio per hydrogen nucleus before statistical weights.
 */
static real_t saha_ratio(const recfast_t* r, real_t u, real_t binding) {
  const real_t t = r->model->c.temperature;
  return real_exp(ATOMIC_SAHA_TEMPERATURE_POWER * real_log(ELECTRON_SAHA_M_INV2_K_INV * t / u) - binding / (t * u)) /
         r->hydrogen_today;
}

/** Positive root of the Saha charge-balance equation.
 * @param ratio Saha ratio including the statistical weight.
 * @param base Electrons contributed by other species per hydrogen nucleus.
 * @param abundance Number of atoms of this species per hydrogen nucleus.
 * @return Equilibrium ionized fraction.
 */
static real_t equilibrium_ion(real_t ratio, real_t base, real_t abundance) {
  if (ratio <= 0.) return 0.;
  const real_t b = base + ratio;
  return 2. * ratio / (real_sqrt(b * b + 4. * abundance * ratio) + b);
}

/** Ratio of the Compton temperature relaxation rate to the expansion rate.
 * @param r RECFAST abundance data.
 * @param radiation Radiation temperature in kelvin.
 * @param xe Free electrons per hydrogen nucleus.
 * @param hubble Expansion rate in inverse seconds.
 * @return Dimensionless coupling strength.
 */
static real_t compton_coupling(const recfast_t* r, real_t radiation, real_t xe, real_t hubble) {
  const real_t square = radiation * radiation;
  return COMPTON_TEMPERATURE_S_INV_K4 * square * square * xe / (hubble * (1. + xe + r->helium_ratio));
}

/** Matter temperature times scale factor in the tightly coupled limit.
 * @param today Photon temperature today in kelvin.
 * @param coupling Compton relaxation rate in Hubble units.
 * @return Scaled temperature with the leading expansion lag.
 */
static real_t coupled_temperature(real_t today, real_t coupling) { return today * (1. - REAL_C(1.) / (coupling + 2.)); }

/** Evaluate the redshift derivatives used for integration and Saha lag estimates.
 * @param r Atomic rates and active equilibrium regimes.
 * @param u One plus redshift.
 * @param y Ion fractions and scaled matter temperature.
 * @param full_hydrogen Evaluate the hydrogen rate at the supplied ion fraction.
 * @param dy Derivatives with respect to redshift.
 * @return Zero on success, CAMB_ODE_RETRY for an inadmissible trial.
 */
static int ionization_rates(const recfast_t* r, real_t u, const real_t* y, int full_hydrogen, real_t* dy) {
  if (!(u > 0.)) return CAMB_ODE_RETRY;
  const real_t today = r->model->c.temperature;
  const real_t helium_electrons = r->helium_ratio * y[helium];
  const real_t ion_h =
      full_hydrogen ? y[hydrogen] : equilibrium_ion(saha_ratio(r, u, r->hydrogen_ground), helium_electrons, 1.);
  const real_t xe = ion_h + helium_electrons;
  const real_t radiation = today * u;
  const real_t hubble = late_hubble_s(r->model, REAL_C(1.) / u);
  const real_t coupling = compton_coupling(r, radiation, xe, hubble);
  const real_t scaled = r->coupled ? coupled_temperature(today, coupling) : y[gas_temperature];
  const real_t gas = u * scaled;
  if (!(xe > 0.) || !(gas > 0.) || !(hubble > 0.)) return CAMB_ODE_RETRY;
  const real_t n = r->hydrogen_today * u * u * u;
  real_t phase = ELECTRON_SAHA_M_INV2_K_INV * gas;
  phase *= real_sqrt(phase);
  dy[hydrogen] = full_hydrogen ? hydrogen_rate(r, ion_h, xe, n, gas, radiation, phase, hubble) / (hubble * u) : 0.;
  dy[helium] = helium_rate(r, ion_h, y[helium], xe, n, gas, phase, hubble) / (hubble * u);
  const real_t z = radiation / RECFAST_LOG_TEMP_PIVOT_K - 1.;
  if (r->options.helium_rate_correction && y[helium] <= RECFAST_HELIUM_ESCAPE_MAX && z > RECFAST_HE_RATE_Z_MIN &&
      z < RECFAST_HE_RATE_Z_MAX) {
    const real_t x = (z - RECFAST_HE_RATE_CENTER) / RECFAST_HE_RATE_WIDTH, x2 = x * x;
    dy[helium] *= 1. + (RECFAST_HE_RATE_A0 + RECFAST_HE_RATE_A1 * x + RECFAST_HE_RATE_A2 * x2) /
                           (1. + x2 * (RECFAST_HE_RATE_D2 + RECFAST_HE_RATE_D4 * x2));
  }
  dy[gas_temperature] = r->coupled ? 0. : (coupling * (scaled - today) + scaled) / u;
  return 0;
}

/** Advance RECFAST in increasing negative redshift.
 * @param context Borrowed RECFAST state.
 * @param minus_z Negative redshift.
 * @param y Current hydrogen, helium and scaled temperature variables.
 * @param dy Derivatives with respect to negative redshift.
 * @return Zero on success or the rate evaluation status.
 */
static int ionization_rhs(const void* context, real_t minus_z, const real_t* y, real_t* dy) {
  const recfast_t* r = context;
  int status = ionization_rates(r, 1. - minus_z, y, !r->hydrogen_saha, dy);
  if (!status)
    for (size_t j = 0; j < variables; ++j) dy[j] = -dy[j];
  return status;
}

/** Correct the Saha solution for the finite relaxation time of one species.
 * @param r Initialized recombination data.
 * @param u One plus redshift.
 * @param ratio Saha ratio including the statistical weight.
 * @param species Hydrogen or helium state index.
 * @param y State with the equilibrium fraction to update in place.
 * @return Zero on success or one if a rate evaluation failed.
 */
static int saha_lag(const recfast_t* r, real_t u, real_t ratio, size_t species, real_t* y) {
  const real_t fraction = y[species];
  if (!(fraction > 0.)) return 0;
  const real_t step = -RECFAST_RATE_PERTURBATION * fraction;
  real_t shifted[variables] = {y[hydrogen], y[helium], y[gas_temperature]};
  real_t rates[variables], perturbed[variables];
  shifted[species] += step;
  if (ionization_rates(r, u, y, 1, rates) || ionization_rates(r, u, shifted, 1, perturbed)) return 1;
  const real_t slope = (perturbed[species] - rates[species]) / step;
  if (slope > 0.) {
    const real_t binding = species == hydrogen ? r->hydrogen_ground : r->helium_ground;
    const real_t abundance = species == hydrogen ? 1. : r->helium_ratio;
    const real_t base = species == hydrogen ? r->helium_ratio * y[helium] : 1.;
    const real_t base_slope = species == hydrogen ? r->helium_ratio * rates[helium] : 0.;
    const real_t log_slope = (binding / (r->model->c.temperature * u) - ATOMIC_SAHA_TEMPERATURE_POWER) / u;
    const real_t equilibrium_slope = fraction * ((base + abundance * fraction) * log_slope - base_slope) /
                                     (base + 2. * abundance * fraction + ratio);
    const real_t lag = (equilibrium_slope - rates[species]) / slope;
    y[species] += real_fmin(.5 * (1. - fraction), real_fmax(-.5 * fraction, lag));
  }
  return 0;
}

/** Build ascending splines while evolving from high to low redshift.
 * @param r Initialized rates, updated at the hydrogen and matter-temperature transitions.
 * @param profile Destination table for electrons and scaled temperatures.
 * @return Zero on success and nonzero on failure.
 */
static int tabulate(recfast_t* r, camb_recfast_opacity_t* profile) {
  const real_t f = r->helium_ratio, today = r->model->c.temperature;
  const real_t dz = CAMB_RECFAST_INITIAL_Z / profile->count;
  real_t y[variables] = {1., 1., today}, helium_equilibrium = 1.;
  real_t work[CAMB_RK75_WORK_ROWS * variables];
  camb_rk75_t solver = {
      .x = -CAMB_RECFAST_INITIAL_Z, .max_step = RECFAST_STEP_ROWS * dz, .error_floor = RECFAST_INTEGRATION_FLOOR};
  r->coupled = 1;
  r->hydrogen_saha = 1;
  profile->saha_end = NAN;
  for (size_t j = profile->count; j-- > 0;) {
    const real_t z = j * dz, u = 1. + z, a = REAL_C(1.) / u;
    const real_t scaled_z = today * u / RECFAST_LOG_TEMP_PIVOT_K - 1.;
    real_t xe;
    if (scaled_z > RECFAST_HELIUM_SAHA_Z || helium_equilibrium > RECFAST_HELIUM_SAHA_END) {
      y[hydrogen] = 1.;
      y[helium] = 1.;
      if (scaled_z > RECFAST_FULLY_IONIZED_Z) {
        xe = 1. + ATOMIC_HELIUM_NUCLEAR_CHARGE * f;
      } else if (scaled_z > RECFAST_HELIUM_SAHA_Z) {
        const real_t second = equilibrium_ion(saha_ratio(r, u, r->helium_second), 1. + f, f);
        xe = 1. + f * (1. + second);
      } else {
        const real_t ratio = ATOMIC_HELIUM_FIRST_SAHA_WEIGHT * saha_ratio(r, u, r->helium_ground);
        helium_equilibrium = equilibrium_ion(ratio, 1., f);
        y[helium] = helium_equilibrium;
        if (f > 0. && helium_equilibrium < RECFAST_HELIUM_LAG_START && saha_lag(r, u, ratio, helium, y)) return 1;
        xe = 1. + f * y[helium];
      }
      solver.x = -z;
    } else {
      if (camb_rk75_advance(&solver, ionization_rhs, r, -z, RECFAST_INTEGRATION_TOLERANCE, variables, y, work,
                            sizeof work / sizeof *work))
        return 1;
      if (r->hydrogen_saha) {
        const real_t ratio = saha_ratio(r, u, r->hydrogen_ground);
        y[hydrogen] = equilibrium_ion(ratio, f * y[helium], 1.);
        if (y[hydrogen] <= RECFAST_HYDROGEN_LAG_START && saha_lag(r, u, ratio, hydrogen, y)) return 1;
        if (y[hydrogen] <= RECFAST_HYDROGEN_SAHA_END) {
          r->hydrogen_saha = 0;
          camb_rk75_restart(&solver);
        }
      }
      xe = y[hydrogen] + f * y[helium];
    }
    if (y[hydrogen] > RECFAST_HYDROGEN_ESCAPE_FRACTION) profile->saha_end = a;
    if (r->coupled) {
      const real_t coupling = compton_coupling(r, today * u, xe, late_hubble_s(r->model, a));
      y[gas_temperature] = coupled_temperature(today, coupling);
      if (helium_equilibrium <= RECFAST_HELIUM_SAHA_END && RECFAST_THERMAL_HANDOVER * coupling <= 1.) {
        r->coupled = 0;
        solver.step = real_fmin(solver.step, 2. * RECFAST_THERMAL_HANDOVER * u);
        camb_rk75_restart(&solver);
      }
    }
    profile->redshift[j] = z;
    profile->electrons[j] = xe;
    profile->temperature[j] = y[gas_temperature];
    if (profile->spin) {
      real_t density = equation_number_density(r->hydrogen_today, a), spin;
      if (camb_21cm_spin_temperature(y[gas_temperature] * u, today * u, density, late_hubble_s(r->model, a),
                                     y[hydrogen], xe, &spin))
        return 1;
      profile->spin[j] = spin / u;
    }
    if (!(xe >= 0.) || !real_isfinite(xe) || !(y[gas_temperature] > 0.) || !real_isfinite(y[gas_temperature])) return 1;
  }
  return 0;
}

/** Expansion and opacity inputs for drag, decoupling and photon diffusion integrals. */
typedef struct {
  const late_model_t* model;
  const camb_recfast_opacity_t* opacity;
  real_t loading_today;
} optical_history_t;

/** Integrate the natural spline of d tau/dz, then invert the final cell.
 * @param n Number of uniform redshift samples.
 * @param z RECFAST redshift grid.
 * @param rate Optical depth derivative per redshift.
 * @param second Spline curvature workspace on the redshift grid.
 * @param result Redshift at optical depth one.
 * @return Zero at a resolved unit crossing, one on failure.
 */
static int unit_depth(size_t n, const real_t* z, const real_t* rate, real_t* second, real_t* result) {
  if (camb_natural_spline(z, rate, n, second)) return 1;
  real_t depth = 0.;
  for (size_t j = 1; j < n; ++j) {
    real_t width = z[j] - z[j - 1];
    real_t increment = equation_spline_integral(width, rate[j - 1], rate[j], second[j - 1], second[j]);
    if (!(increment >= 0.) || !real_isfinite(increment)) return 1;
    if (depth + increment >= 1.) {
      real_t lo = 0., hi = 1.;
      while (width * (hi - lo) > CAMB_TRANSFER_EPOCH_REDSHIFT_TOLERANCE) {
        real_t t = .5 * (lo + hi);
        real_t value = equation_spline_value(width, t, rate[j - 1], rate[j], second[j - 1], second[j]);
        real_t curvature = equation_linear(second[j - 1], second[j], t);
        real_t part = equation_spline_integral(width * t, rate[j - 1], value, second[j - 1], curvature);
        if (depth + part < 1.)
          lo = t;
        else
          hi = t;
      }
      *result = equation_linear(z[j - 1], z[j], .5 * (lo + hi));
      return 0;
    }
    depth += increment;
  }
  return 1;
}

/** Sample the ionization history with a cap at the fully ionized plateau.
 * @param profile RECFAST electron spline.
 * @param z Redshift.
 * @return Electrons per hydrogen nucleus, or NaN on interpolation failure.
 */
static real_t electrons_at(const camb_recfast_opacity_t* profile, real_t z) {
  const size_t n = profile->count;
  if (z >= profile->redshift[n - 1]) return profile->electrons[n - 1];
  real_t xe = camb_spline_value(profile->redshift, profile->electrons, profile->curvature, n, z);
  /* Suppress spline roundoff in the fully ionized plateau. */
  return real_isfinite(xe) ? real_fmin(xe, profile->maximum_electrons) : NAN;
}

real_t camb_recfast_saha_end(const camb_recfast_opacity_t* profile) { return profile ? profile->saha_end : NAN; }

int camb_recfast_gas_at(const camb_recfast_opacity_t* profile, real_t a, real_t* xe, real_t* temperature_k) {
  if (!profile || !xe || !temperature_k || !(a > 0. && a <= 1.)) return 1;
  const size_t n = profile->count;
  real_t z = equation_redshift(a);
  real_t electrons = electrons_at(profile, z);
  real_t temperature = z >= profile->redshift[n - 1] ? profile->temperature_today
                                                     : camb_spline_value(profile->redshift, profile->temperature,
                                                                         profile->temperature_curvature, n, z);
  if (!real_isfinite(electrons) || !real_isfinite(temperature) || electrons < 0. || temperature <= 0.) return 1;
  *xe = electrons;
  *temperature_k = temperature / a;
  return 0;
}

real_t camb_recfast_spin_at(const camb_recfast_opacity_t* profile, real_t a) {
  if (!profile || !profile->spin || !(a > 0. && a <= 1.)) return NAN;
  const size_t n = profile->count;
  real_t z = equation_redshift(a);
  if (z >= profile->redshift[n - 1]) return profile->spin[n - 1] / a;
  return camb_spline_value(profile->redshift, profile->spin, profile->spin_curvature, n, z) / a;
}

real_t camb_recfast_opacity_at(const camb_recfast_opacity_t* profile, real_t a) {
  if (!profile || !(a > 0. && a <= 1.)) return NAN;
  return profile->opacity_today * electrons_at(profile, equation_redshift(a)) / (a * a);
}

void camb_recfast_opacity_free(camb_recfast_opacity_t* profile) { free(profile); }

/** CAMB results.f90 ddamping_da. The diffusion scale is evaluated before
 * applying the low-redshift electron excess from reionization.
 * @param context Pre-reionization expansion and opacity profile.
 * @param a Scale factor normalized to one today.
 * @return Derivative of the squared diffusion length in Mpc² with respect to scale factor.
 */
static real_t diffusion_variance_da(const void* context, real_t a) {
  const optical_history_t* h = context;
  real_t opacity = camb_recfast_opacity_at(h->opacity, a);
  return equation_photon_diffusion_rate(h->loading_today * a, opacity) * late_deta_da(h->model, a);
}

/** Find the photon decoupling and baryon drag epochs and the diffusion scale.
 * @param h Pre-reionization expansion and opacity profile.
 * @param rate Optical-depth rate workspace on the RECFAST grid.
 * @param second Spline curvature workspace.
 * @param out Derived redshifts and length scales.
 * @return Zero on success and nonzero on failure.
 */
static int recombination_epochs(const optical_history_t* h, real_t* rate, real_t* second, camb_recfast_epochs_t* out) {
  camb_recfast_epochs_t epochs = {0};
  const size_t n = h->opacity->count;
  for (size_t j = 0; j < n; ++j) {
    real_t a = equation_scale_factor(h->opacity->redshift[j]);
    rate[j] = h->opacity->electrons[j] * h->opacity->opacity_today * late_deta_da(h->model, a);
  }
  if (unit_depth(n, h->opacity->redshift, rate, second, &epochs.z_star)) return 1;
  for (size_t j = 0; j < n; ++j) rate[j] /= h->loading_today * equation_scale_factor(h->opacity->redshift[j]);
  if (unit_depth(n, h->opacity->redshift, rate, second, &epochs.z_drag)) return 1;
  real_t variance =
      camb_romberg(diffusion_variance_da, h, CMB_HISTORY_MINIMUM_INITIAL_A, equation_scale_factor(epochs.z_star),
                   CMB_HISTORY_DIFFUSION_TOLERANCE, CAMB_ROMBERG_MAX, 0);
  if (!(variance > 0.) || !real_isfinite(variance)) return 1;
  epochs.k_d_mpc_inv = REAL_C(1.) / real_sqrt(variance);
  *out = epochs;
  return 0;
}

int camb_recfast_with_opacity(const late_model_t* model, real_t helium_y, const camb_recfast_options_t* options,
                              const real_t* a, size_t count, const late_point_t* background, thermo_point_t* out,
                              camb_recfast_epochs_t* epochs, camb_recfast_opacity_t** opacity) {
  recfast_t r;
  if (!model || !out || !(model->c.omega_b > 0.) || !(helium_y >= 0. && helium_y <= BACKGROUND_MAX_HELIUM_Y) ||
      late_axis_invalid(a, count) || initialize(&r, model, helium_y, options))
    return 1;
  const int spin = opacity && r.options.spin_temperature;
  const size_t n = (size_t)r.options.redshift_samples;
  enum { basic_columns = 5, spin_columns = 2 };
  const size_t columns = basic_columns + (spin ? spin_columns : 0);
  if (n > (SIZE_MAX - sizeof(camb_recfast_opacity_t)) / sizeof(real_t) / columns ||
      count > SIZE_MAX / sizeof(real_t) / 2)
    return 1;
  camb_recfast_opacity_t* profile = malloc(sizeof *profile + columns * n * sizeof(real_t));
  size_t workspace = epochs && n > count ? n : count;
  real_t* work = malloc(2 * workspace * sizeof *work);
  int rc = 1;
  if (!profile || !work) goto done;
  profile->count = n;
  profile->redshift = profile->storage;
  profile->electrons = profile->redshift + n;
  profile->curvature = profile->electrons + n;
  profile->temperature = profile->curvature + n;
  profile->temperature_curvature = profile->temperature + n;
  profile->spin = spin ? profile->temperature_curvature + n : NULL;
  profile->spin_curvature = spin ? profile->spin + n : NULL;
  real_t *axis = profile->redshift, *x = profile->electrons;
  real_t *t = profile->temperature, *tt = profile->temperature_curvature;
  real_t *xe = work, *tb = work + workspace;
  profile->temperature_today = model->c.temperature;
  profile->maximum_electrons = 1. + ATOMIC_HELIUM_NUCLEAR_CHARGE * r.helium_ratio;
  profile->opacity_today = equation_thomson_opacity_today(r.hydrogen_today);
  if (tabulate(&r, profile) || camb_natural_spline(axis, x, n, profile->curvature) ||
      camb_left_clamped_spline(axis, t, n, t[0], tt) ||
      (spin && camb_natural_spline(axis, profile->spin, n, profile->spin_curvature)))
    goto done;
  for (size_t i = 0; i < count; ++i)
    if (camb_recfast_gas_at(profile, a[i], xe + i, tb + i)) goto done;
  rc = camb_late_thermodynamics_model(model, helium_y, a, xe, tb, count, background, out);
  if (!rc && epochs) {
    const optical_history_t h = {.model = model,
                                 .opacity = profile,
                                 .loading_today = equation_baryon_loading(model->c.omega_b, model->s.omega_gamma, 1.)};
    /* Interpolated temperatures are in out. Reuse the two scratch columns. */
    rc = recombination_epochs(&h, xe, tb, epochs);
  }
  if (!rc && opacity) {
    *opacity = profile;
    profile = NULL;
  }
done:
  free(work);
  free(profile);
  return rc;
}

int camb_recfast_calculate(const late_model_t* model, real_t helium_y, const camb_recfast_options_t* options,
                           const real_t* a, size_t count, const late_point_t* background, thermo_point_t* out,
                           camb_recfast_epochs_t* epochs) {
  return camb_recfast_with_opacity(model, helium_y, options, a, count, background, out, epochs, NULL);
}

int camb_recfast_history(const late_model_t* model, real_t helium_y, const camb_recfast_options_t* options,
                         const real_t* a, size_t count, const late_point_t* background, thermo_point_t* out) {
  return camb_recfast_calculate(model, helium_y, options, a, count, background, out, NULL);
}
