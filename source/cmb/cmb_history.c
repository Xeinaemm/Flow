#include <camb/camb_integrator.h>
#include <camb/camb_spline.h>
#include <cmb/cmb_history.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <late_model.h>
#include <recombination.h>
#include <stdlib.h>

size_t cmb_history_position(const cmb_history_t* history, real_t eta, real_t* fraction) {
  if (!history || !history->background || history->count < 2 || !fraction) return SIZE_MAX;
  const late_point_t* axis = history->background;
  size_t lo = 0, hi = history->count - 1;
  if (!(eta >= axis[lo].eta && eta <= axis[hi].eta)) return SIZE_MAX;
  while (hi > lo + 1) {
    size_t mid = lo + (hi - lo) / 2;
    if (axis[mid].eta <= eta)
      lo = mid;
    else
      hi = mid;
  }
  *fraction = (eta - axis[lo].eta) / (axis[hi].eta - axis[lo].eta);
  return lo;
}

real_t cmb_history_age_at(const cmb_history_t* history, real_t a) {
  if (!history || !history->background || !history->count || !real_isfinite(a)) return NAN;
  const late_point_t* axis = history->background;
  size_t lo = 0, hi = history->count - 1;
  if (a >= axis[hi].a) return axis[hi].eta;
  if (a <= axis[lo].a) return axis[lo].eta;
  while (hi > lo + 1) {
    size_t mid = lo + (hi - lo) / 2;
    if (axis[mid].a < a)
      lo = mid;
    else
      hi = mid;
  }
  real_t f = (a - axis[lo].a) / (axis[hi].a - axis[lo].a);
  return equation_hermite(axis[hi].a - axis[lo].a, f, axis[lo].eta, axis[hi].eta,
                          REAL_C(1.) / (axis[lo].a * axis[lo].conformal_hubble),
                          REAL_C(1.) / (axis[hi].a * axis[hi].conformal_hubble));
}

/** Evaluate the sign-determining visibility derivative factor (g'/exp(-tau)) inside a cell.
 * @param history Built CMB history.
 * @param i Left background cell index.
 * @param fraction Fractional offset within cell @p i.
 * @return Visibility slope divided by transmission. */
static real_t visibility_slope(const cmb_history_t* history, size_t i, real_t fraction) {
  real_t derivative;
  real_t opacity = cmb_opacity_at(history, i, fraction, &derivative);
  return equation_visibility_slope(opacity, derivative);
}

real_t cmb_recombination_peak(const cmb_history_t* history) {
  real_t peak = 0.;
  size_t best = 0;

  if (!history || !history->background || !history->thermo) return 0.;
  if (history->times.peak > 0.) return history->times.peak;
  for (size_t i = 0; i < history->count; ++i) {
    const thermo_point_t* point = history->thermo + i;
    if (point->a > CAMB_REIONIZATION_START_A) break;
    if (point->visibility_mpc_inv > peak) {
      peak = point->visibility_mpc_inv;
      best = i;
    }
  }
  if (peak == 0.) return 0.;
  real_t eta = history->background[best].eta;
  if (!history->opacity_curvature || !best || best + 1 == history->count) return eta;

  /* The transmission is positive here. Divide it out before finding g'=0. */
  size_t i = visibility_slope(history, best, 0.) < 0. ? best - 1 : best;
  if (visibility_slope(history, i, 0.) < 0. || visibility_slope(history, i, 1.) > 0.) return eta;
  real_t lo = 0., hi = 1.;
  for (size_t j = 0; j < CMB_HISTORY_EVENT_BISECTIONS; ++j) {
    real_t mid = .5 * (lo + hi);
    if (visibility_slope(history, i, mid) > 0.)
      lo = mid;
    else
      hi = mid;
  }
  return equation_linear(history->background[i].eta, history->background[i + 1].eta, .5 * (lo + hi));
}

/** Fill the two-segment logarithmic scale-factor grid covering recombination and late times.
 * @param a Destination scale-factor array of length @p count.
 * @param count Total number of nodes (at least 3).
 * @param split Index placed at @c reionization_start_a. */
static void history_grid(real_t* a, size_t count, size_t split) {
  const real_t initial_a = CMB_HISTORY_INITIAL_RECOMBINATION_A;
  real_t first = real_log(initial_a);
  real_t start = real_log(CAMB_REIONIZATION_START_A);

  for (size_t i = 1; i < split; ++i) a[i] = real_exp(first + (start - first) * (real_t)i / (real_t)split);
  for (size_t i = split + 1; i + 1 < count; ++i)
    a[i] = real_exp(start * (real_t)(count - 1 - i) / (real_t)(count - 1 - split));
  a[0] = initial_a;
  a[split] = CAMB_REIONIZATION_START_A;
  a[count - 1] = 1.;
}

/** Fixed cosmological parameters for acoustic-angle root finding over H0. */
struct recombination_angle_context {
  const cmb_cosmology_t* cosmology;
  real_t omk, w0, wa;
};

/** Evaluate the thermal-history acoustic angle at trial H0.
 * @param context Pointer to @c struct @c recombination_angle_context.
 * @param hubble Trial H0 in km/s/Mpc.
 * @param angle Output acoustic angle theta_* in radians.
 * @return Zero on success, or 1 if history construction or @p angle is invalid. */
static int recombination_angle_at_hubble(const void* context, real_t hubble, real_t* angle) {
  const struct recombination_angle_context* params = context;
  cmb_cosmology_t trial = *params->cosmology;
  cmb_history_t history = {0};

  trial.hubble = hubble;
  trial.tau = 0.;
  if (camb_cmb_history_build_curved(&trial, params->omk, params->w0, params->wa, CMB_HISTORY_STANDARD_NODE_COUNT, NULL,
                                    &history))
    return 1;
  *angle = history.recombination_theta_star;
  cmb_history_release(&history);
  return !real_isfinite(*angle) || !(*angle > 0.);
}

int camb_hubble_from_theta_star(const cmb_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, real_t theta,
                                real_t* hubble) {
  if (!cosmology) return 1;
  const struct recombination_angle_context context = {cosmology, omk, w0, wa};

  return camb_hubble_from_angle(recombination_angle_at_hubble, &context, theta, hubble);
}

/** Return the additional electron fraction per helium atom.
 * @param z Redshift.
 * @param profile Optional second-helium reionization profile, or NULL when disabled.
 * @return Electron fraction in [0, 1] per helium nucleus. */
static real_t second_helium_fraction(real_t z, const camb_helium_reionization_t* profile) {
  if (!profile || z >= profile->start_redshift) return 0.;
  return .5 * (1. + real_tanh((profile->redshift - z) / profile->width));
}

/** Integrand context for computing the reionization optical depth over redshift. */
typedef struct {
  const late_model_t* model;
  const cmb_reionization_window_t* window;
  real_t opacity_today, target, tolerance;
} reionization_integral_t;

/** Locate the start of the exponential profile including its smoothing.
 * Newton steps in log(dz) keep the redshift increment positive.
 * @param profile Exponent, smoothing width and completion redshift.
 * @param width Midpoint redshift minus the completion redshift.
 * @return Initial redshift, or NaN if the tail solve fails.
 */
static real_t exponential_start(const camb_exp_reionization_t* profile, real_t width) {
  if (!(width > 0.)) return profile->completion_redshift;
  const real_t power = profile->power, smoothing = profile->smoothing_width;
  const real_t log_extent = real_log(-real_log(CAMB_REIONIZATION_EXP_START_FRACTION) / MATH_LN_TWO);
  const real_t log_tail = real_log(width) + log_extent / power;
  real_t log_offset = log_tail;
  for (size_t step = 0; step < CAMB_REIONIZATION_EXP_MAX_ITERATIONS; ++step) {
    real_t distance2 = real_exp(2. * log_offset);
    if (!(distance2 > 0.) || !real_isfinite(distance2)) return NAN;
    real_t residual = power * (log_tail - log_offset) + real_log(1. + smoothing / distance2);
    log_offset += residual / (power + 2. * smoothing / (distance2 + smoothing));
    if (real_fabs(residual) < CAMB_REIONIZATION_EXP_LOG_TOLERANCE)
      return profile->completion_redshift + real_exp(log_offset);
  }
  return NAN;
}

/** Populate window center, width, and starting redshift for a trial midpoint.
 * CAMB's tanh uses y=(1+z)^(3/2), exponential uses z directly.
 * @param window Reionization window parameters to update in place.
 * @param redshift Midpoint redshift. */
static void reionization_window(cmb_reionization_window_t* window, real_t redshift) {
  const camb_exp_reionization_t* profile = window->uses_exponential ? &window->exponential : NULL;
  window->midpoint = redshift;
  if (profile) {
    window->center = profile->completion_redshift;
    window->width = redshift - window->center;
    window->start = exponential_start(profile, window->width);
  } else {
    real_t root = real_sqrt(1. + redshift);
    window->center = root * root * root;
    window->width = CAMB_REIONIZATION_WIDTH_FACTOR * root * window->tanh_width;
    window->start = equation_reionization_start_z(redshift, window->tanh_width);
  }
}

real_t cmb_reionization_electrons(const cmb_reionization_window_t* window, real_t z, real_t residual) {
  const camb_exp_reionization_t* profile = window->uses_exponential ? &window->exponential : NULL;
  real_t hydrogen = 1.;
  if (profile) {
    real_t dz = z - window->center;
    if (dz > CAMB_REIONIZATION_EXP_OFFSET_MIN) {
      real_t smoothing = dz * dz / (dz * dz + profile->smoothing_width);
      real_t fraction =
          window->width > 0. ? real_exp(-MATH_LN_TWO * real_pow(dz / window->width, profile->power) * smoothing) : 0.;
      /* CAMB tapers both the value and the slope to zero at the early edge. */
      hydrogen = 0.;
      if (fraction > CAMB_REIONIZATION_EXP_START_FRACTION) {
        real_t ratio = CAMB_REIONIZATION_EXP_START_FRACTION / fraction;
        real_t taper = 1. - ratio * ratio;
        hydrogen = fraction * taper * taper;
      }
    }
  } else {
    real_t u = 1. + z;
    hydrogen = .5 * (1. + real_tanh((window->center - u * real_sqrt(u)) / window->width));
  }
  return residual + hydrogen * (window->fraction - residual) +
         window->helium_ratio * second_helium_fraction(z, window->helium_second ? &window->helium : NULL);
}

/** Evaluate d(tau)/dz for the zero-residual reionization profile.
 * @param context Pointer to @c reionization_integral_t.
 * @param z Redshift.
 * @return Optical-depth integrand per unit redshift. */
static real_t reionization_depth_dz(const void* context, real_t z) {
  const reionization_integral_t* integral = context;
  return cmb_reionization_electrons(integral->window, z, 0.) * integral->opacity_today *
         late_deta_da(integral->model, equation_scale_factor(z));
}

/** Optical-depth difference for a trial midpoint.
 * @param context Profile, target depth and quadrature precision.
 * @param redshift Trial midpoint.
 * @return Integrated depth minus requested depth, or NaN for an invalid profile.
 */
static real_t reionization_residual(const void* context, real_t redshift) {
  reionization_integral_t integral = *(const reionization_integral_t*)context;
  cmb_reionization_window_t trial = *integral.window;
  reionization_window(&trial, redshift);
  if (!real_isfinite(trial.start)) return NAN;
  integral.window = &trial;
  return camb_romberg(reionization_depth_dz, &integral, 0., trial.start, integral.tolerance, CAMB_ROMBERG_MAX, 0) -
         integral.target;
}

/** Solve for the reionization midpoint or evaluate a fixed profile.
 * @param model Background cosmology model.
 * @param history Destination for the chosen window and the resulting optical depth.
 * @param cosmology Source of requested depth and quadrature accuracy.
 * @param fixed_redshift Fixed midpoint redshift when positive, or zero to match optical depth.
 * @return Zero on success, one for an incompatible profile or failed root.
 */
static int solve_reionization(const late_model_t* model, cmb_history_t* history, const cmb_cosmology_t* cosmology,
                              real_t fixed_redshift) {
  cmb_reionization_window_t* window = &history->reionization;
  const real_t accuracy = real_fmax(CAMB_MIN_BOOST, cosmology->accuracy);
  const real_t tolerance = CAMB_REIONIZATION_REDSHIFT_TOLERANCE;
  const reionization_integral_t integral = {model, window, history->opacity_today, cosmology->tau,
                                            CAMB_REIONIZATION_INTEGRAL_TOLERANCE / accuracy};
  real_t midpoint = fixed_redshift;
  if (!(midpoint > 0.)) {
    const real_t completion = window->uses_exponential ? window->exponential.completion_redshift : 0.;
    const real_t low = completion > 0. ? real_fmin(completion + tolerance, CAMB_REIONIZATION_MAX_Z) : 0.;
    midpoint = camb_brent(reionization_residual, &integral, low, CAMB_REIONIZATION_MAX_Z, tolerance);
    if (!real_isfinite(midpoint)) return 1;
  }
  const real_t error = reionization_residual(&integral, midpoint);
  if (!real_isfinite(error) || (!(fixed_redshift > 0.) && real_fabs(error) > CAMB_REIONIZATION_TAU_TOLERANCE)) return 1;
  reionization_window(window, midpoint);
  history->reionization_tau = integral.target + error;
  return !(history->reionization_tau >= 0.);
}

/** Replace free electrons in the reionization window and recompute optical depth and visibility.
 * The pre-reionization gas pressure and the independently derived photon
 * decoupling and drag epochs stay fixed.
 * @param model Background cosmology model.
 * @param a Scale-factor grid aligned with @p history.
 * @param history History updated in place with reionized thermodynamics and metadata.
 * @return Zero on success, or 1 on allocation, window-range, or thermodynamics failure. */
static int apply_reionization(const late_model_t* model, const real_t* a, cmb_history_t* history) {
  const cmb_reionization_window_t* window = &history->reionization;
  size_t count = history->count, start = 0;
  thermo_point_t* thermo = history->thermo;
  real_t start_a = equation_scale_factor(window->start);
  while (start < count && a[start] <= start_a) ++start;
  if (!start || start >= count) return 1;
  real_t residual = thermo[start - 1].xe;
  real_t weight = (start_a - a[start - 1]) / (a[start] - a[start - 1]);
  residual += weight * (thermo[start].xe - residual);

  real_t* values = malloc(2 * count * sizeof *values);
  if (!values) return 1;
  real_t *xe = values, *tb = values + count;
  for (size_t i = 0; i < count; ++i) {
    xe[i] = i < start ? thermo[i].xe : cmb_reionization_electrons(window, equation_redshift(a[i]), residual);
    tb[i] = thermo[i].baryon_temperature;
  }
  real_t initial_depth = thermo[start - 1].tau;
  int rc = camb_late_thermodynamics_model(model, history->helium_y, a, xe, tb, count, history->background, thermo);
  free(values);
  if (!rc) {
    history->reionization_start_tau = thermo[start - 1].tau;
    real_t end_z = window->uses_exponential ? window->center : real_fmax(0., 2. * window->midpoint - window->start);
    history->reionization_start_eta = cmb_history_age_at(history, start_a);
    history->reionization_end_eta = cmb_history_age_at(history, equation_scale_factor(end_z));
    history->reionization_redshift = window->midpoint;
    history->reionization_excess_tau = thermo[start - 1].tau - initial_depth;
  }
  return rc;
}

/** Evaluate both sound horizons and the transverse distance at the
 * continuous RECFAST redshifts, independent of the requested output grid.
 * @param history History updated with z_*, z_drag, r_*, r_drag, D_M, k_d, theta_d, and theta_*.
 * @param model Background cosmology model.
 * @param omk Curvature density parameter today.
 * @param epochs Recombination and drag epochs from RECFAST.
 * @return Zero on success, or 1 if distance evaluation fails. */
static int recombination_scales(cmb_history_t* history, const late_model_t* model, real_t omk,
                                const camb_recfast_epochs_t* epochs) {
  camb_background_distances_t star, drag;
  if (late_model_distances(model, omk, epochs->z_star, &star) ||
      late_model_distances(model, omk, epochs->z_drag, &drag) || !(star.transverse_mpc > 0.))
    return 1;
  history->recombination_z_star = epochs->z_star;
  history->recombination_z_drag = epochs->z_drag;
  history->recombination_r_star_mpc = star.sound_horizon_mpc;
  history->recombination_r_drag_mpc = drag.sound_horizon_mpc;
  history->recombination_distance_star_mpc = star.transverse_mpc;
  history->recombination_k_d_mpc_inv = epochs->k_d_mpc_inv;
  history->recombination_theta_d = MATH_PI / (epochs->k_d_mpc_inv * star.transverse_mpc);
  history->recombination_theta_star = star.sound_horizon_mpc / star.transverse_mpc;
  return 0;
}

/** Populate Compton constants, present-day Thomson opacity, and pre-reionization baryon sound speed squared.
 * CAMB ThermoData forms the adiabatic baryon pressure perturbation from
 * the residual (pre-reionization) ionization fraction. A late reionization
 * profile changes Thomson drag, but does not instantaneously heat this gas.
 * @param cosmology Input cosmological parameters.
 * @param history History updated with thermal constants and @c baryon_sound_speed2.
 * @return Zero on success, or 1 if any sound speed squared is negative or non-finite. */
static int baryon_pressure(const cmb_cosmology_t* cosmology, cmb_history_t* history) {
  history->helium_y = cosmology->helium_y;
  history->cmb_today_k = cosmology->temperature;
  history->compton_today_s =
      COMPTON_TEMPERATURE_S_INV_K4 * real_pow(cosmology->temperature, BLACKBODY_TEMPERATURE_EXPONENT);
  history->opacity_today =
      equation_thomson_opacity_today(equation_hydrogen_density_today(cosmology->omega_b, cosmology->helium_y));
  for (size_t i = 0; i < history->count; ++i) {
    const thermo_point_t* gas = history->thermo + i;
    const late_point_t* point = history->background + i;
    real_t cs2 =
        equation_baryon_sound_speed2(history->helium_y, history->cmb_today_k, history->compton_today_s, point->a,
                                     equation_hubble_per_second(point->hubble), gas->xe, gas->baryon_temperature);
    if (!real_isfinite(cs2) || cs2 < 0.) return 1;
    history->baryon_sound_speed2[i] = cs2;
  }
  return 0;
}

/** Fit thermodynamic coefficients once for all wavenumbers. The pressure
 * spline uses pre-reionization electrons, opacity includes reionization.
 * @param history History whose opacity, sound-speed, and opacity_ddot spline buffers are allocated and fitted.
 * @return Zero on success, or 1 on allocation or spline failure. */
static int thermal_splines(cmb_history_t* history) {
  const size_t count = history->count;
  history->opacity_curvature = malloc(count * sizeof *history->opacity_curvature);
  history->sound_curvature = malloc(count * sizeof *history->sound_curvature);
  history->opacity_ddot = malloc(count * sizeof *history->opacity_ddot);
  history->opacity_ddot_curvature = malloc(count * sizeof *history->opacity_ddot_curvature);
  if (!history->opacity_curvature || !history->sound_curvature || !history->opacity_ddot ||
      !history->opacity_ddot_curvature)
    return 1;
  real_t* eta = malloc(3 * count * sizeof *eta);
  if (!eta) return 1;
  real_t* opacity = eta + count;
  for (size_t i = 0; i < count; ++i) {
    eta[i] = history->background[i].eta;
    opacity[i] = history->thermo[i].opacity_mpc_inv;
  }
  int rc = camb_natural_spline(eta, opacity, count, history->opacity_curvature) ||
           camb_natural_spline(eta, history->baryon_sound_speed2, count, history->sound_curvature);
  /* CAMB's splder is applied twice to dotmu. Directly using the fitted
   * curvatures here gives only second-order accuracy in the quadrupole. */
  if (!rc) {
    real_t* slope = opacity + count;
    camb_spline_slopes(eta, opacity, history->opacity_curvature, count, slope);
    rc = camb_natural_spline(eta, slope, count, opacity);
    if (!rc) {
      camb_spline_slopes(eta, slope, opacity, count, history->opacity_ddot);
      rc = camb_natural_spline(eta, history->opacity_ddot, count, history->opacity_ddot_curvature);
    }
  }
  free(eta);
  return rc;
}

size_t cmb_history_neutrino_rule(const cmb_history_t* history, real_t accuracy, camb_neutrino_node_t* nodes) {
  if (!history || history->neutrino_count > CAMB_MAX_NU_STATES || !real_isfinite(accuracy)) return 0;
  real_t heaviest = 0.;
  for (unsigned i = 0; i < history->neutrino_count; ++i)
    heaviest = real_fmax(heaviest, history->neutrinos[i].mass_ratio);
  const real_t four_node_tier = 2., five_node_tier = 3.;
  real_t boost = real_fmax(CAMB_MIN_BOOST, accuracy);
  if (heaviest > CAMB_NEUTRINO_FIVE_NODE_MASS)
    boost = real_fmax(boost, five_node_tier);
  else if (heaviest > CAMB_NEUTRINO_FOUR_NODE_MASS)
    boost = real_fmax(boost, four_node_tier);
  if (camb_neutrino_rule(boost, nodes, CAMB_NEUTRINO_MAX_BINS)) return 0;
  return camb_neutrino_count(boost);
}

cmb_massive_thermal_t cmb_massive_background(const cmb_history_t* history, real_t a, cmb_massive_thermal_t* groups) {
  cmb_massive_thermal_t total = {0};
  for (unsigned i = 0; i < history->neutrino_count; ++i) {
    const cmb_massive_state_t* group = &history->neutrinos[i];
    cmb_massive_thermal_t state;
    camb_neutrino_density_pressure(a * group->mass_ratio, &state.density, &state.pressure);
    total.density += group->weight * state.density;
    total.pressure += group->weight * state.pressure;
    if (groups) groups[i] = state;
  }
  return total;
}

/** Record the mass and relativistic weight of each massive-neutrino population.
 * @param model Background model supplying species densities and mass ratios.
 * @param history Destination for the normalized group weights and mass ratios.
 */
static void neutrino_history(const late_model_t* model, cmb_history_t* history) {
  real_t total = 0.;
  history->neutrino_count = model->neutrinos.count;
  for (unsigned i = 0; i < history->neutrino_count; ++i) total += model->relativistic_density[i];
  history->massive_per_photon = total / model->s.omega_gamma;
  for (unsigned i = 0; i < history->neutrino_count; ++i) {
    cmb_massive_state_t* group = &history->neutrinos[i];
    group->mass_ratio = model->mass_ratio[i];
    group->weight = model->relativistic_density[i] / total;
  }
}

/** Build a full background, neutrino, recombination, reionization, and spline history.
 * @param cosmology Input cosmological parameters.
 * @param omk Curvature density parameter today.
 * @param w0 CPL dark-energy equation of state today.
 * @param wa CPL dark-energy equation-of-state slope.
 * @param count Standard recombination/late-time node count.
 * @param initial_a Starting scale factor for optional early prefix.
 * @param early_count Number of prepended early-era nodes (0 omits the prefix).
 * @param profile Optional exponential hydrogen reionization profile (NULL selects tanh).
 * @param tanh_width Tanh transition width in redshift, or zero to use the default.
 * @param fixed_redshift Fixed reionization midpoint when positive, else solve from @c cosmology->tau.
 * @param omit_helium_second Nonzero to disable second helium reionization.
 * @param helium_profile Optional second-helium profile (NULL uses defaults unless omitted).
 * @param ionized_fraction Optional late electron fraction per H before second helium (NULL uses 1 + f_He).
 * @param out Destination history populated on success (caller owns allocations).
 * @return Zero on success, or 1 on invalid input or build failure. */
static int build_history(const cmb_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, size_t count,
                         real_t initial_a, size_t early_count, const camb_exp_reionization_t* profile,
                         real_t tanh_width, real_t fixed_redshift, int omit_helium_second,
                         const camb_helium_reionization_t* helium_profile, const real_t* ionized_fraction,
                         cmb_history_t* out) {
  const real_t helium_center = CAMB_REIONIZATION_HELIUM_MIDPOINT_Z;
  const real_t helium_width = CAMB_REIONIZATION_HELIUM_WIDTH;
  const camb_helium_reionization_t default_helium = {
      helium_center, helium_width, helium_center + CAMB_REIONIZATION_HELIUM_WINDOW_SIGMAS * helium_width};
  if (omit_helium_second)
    helium_profile = NULL;
  else if (!helium_profile)
    helium_profile = &default_helium;
  cmb_history_t history = {0};
  late_cosmology_t late;
  late_model_t model;
  camb_recfast_epochs_t epochs;
  size_t total;
  real_t* a;
  int rc = 1;

  if (!out || !cosmology || count < 3 || !real_isfinite(omk) || count > BACKGROUND_MAX_NODES ||
      early_count > BACKGROUND_MAX_NODES - count || !(cosmology->tau >= 0. && cosmology->tau < 1.) ||
      !real_isfinite(w0) || !real_isfinite(wa) ||
      (early_count && !(initial_a >= CMB_HISTORY_MINIMUM_INITIAL_A && initial_a < CMB_HISTORY_INITIAL_RECOMBINATION_A)))
    return 1;
  total = count + early_count;
  late = (late_cosmology_t){
      cosmology->hubble,      cosmology->omega_b, cosmology->omega_c,
      cosmology->temperature, cosmology->neff,    cosmology->sum_mnu,
  };
  if (late_model_init_neutrinos(&late, sizeof late, omk, w0, wa, cmb_neutrino_settings(cosmology),
                                cosmology->dark_energy, &model))
    return 1;
  history.spatial_curvature = equation_spatial_curvature(cosmology->hubble, omk);
  /* The history takes ownership of the field trajectory. The local model
   * borrows it for the rest of the background and recombination solve. */
  history.dark_energy = model.dark_energy;
  history.dynamical_dark_energy = model.dark_energy.kind != CAMB_DE_LAMBDA;
  history.count = total;
  history.background = calloc(total, sizeof *history.background);
  history.thermo = calloc(total, sizeof *history.thermo);
  history.baryon_sound_speed2 = malloc(total * sizeof *history.baryon_sound_speed2);
  a = malloc(total * sizeof *a);
  if (!a || !history.background || !history.thermo || !history.baryon_sound_speed2) goto out_free;
  history_grid(a + early_count, count, count / 2);
  if (early_count) {
    real_t log_start = real_log(initial_a);
    real_t log_span = real_log(CMB_HISTORY_INITIAL_RECOMBINATION_A / initial_a);

    a[0] = initial_a;
    for (size_t i = 1; i < early_count; ++i) a[i] = real_exp(log_start + log_span * (real_t)i / early_count);
  }
  camb_recfast_options_t recfast = cosmology->recfast ? *cosmology->recfast : camb_recfast_defaults();
  recfast.spin_temperature |= cosmology->do_21cm || cosmology->evolve_delta_ts;
  neutrino_history(&model, &history);
  if (late_model_background(&model, omk, a, total, &history.summary, history.background) ||
      camb_recfast_with_opacity(&model, cosmology->helium_y, &recfast, a, total, history.background, history.thermo,
                                &epochs, &history.recfast_opacity) ||
      recombination_scales(&history, &model, omk, &epochs))
    goto out_free;
  if (baryon_pressure(cosmology, &history)) goto out_free;
  if (cosmology->tau > 0. || fixed_redshift > 0.) {
    real_t f_he = helium_to_hydrogen_number_ratio(cosmology->helium_y);
    history.reionization =
        (cmb_reionization_window_t){.uses_exponential = profile != NULL,
                                    .helium_second = helium_profile != NULL,
                                    .helium_ratio = f_he,
                                    .fraction = ionized_fraction ? *ionized_fraction : 1. + f_he,
                                    .tanh_width = tanh_width ? tanh_width : CAMB_REIONIZATION_DEFAULT_TANH_WIDTH};
    if (profile) history.reionization.exponential = *profile;
    if (helium_profile) history.reionization.helium = *helium_profile;
    if (solve_reionization(&model, &history, cosmology, fixed_redshift) || apply_reionization(&model, a, &history))
      goto out_free;
  }
  if (thermal_splines(&history)) goto out_free;
  *out = history;
  rc = 0;
out_free:
  free(a);
  if (rc) cmb_history_release(&history);
  return rc;
}

int cmb_history_build(const cmb_cosmology_t* cosmology, size_t count, cmb_history_t* out) {
  return build_history(cosmology, 0., -1., 0., count, 0., 0, NULL, 0., 0., 0, NULL, NULL, out);
}

int cmb_history_build_early(const cmb_cosmology_t* cosmology, size_t count, real_t initial_a, size_t early_count,
                            cmb_history_t* out) {
  if (!(initial_a >= CMB_HISTORY_MINIMUM_INITIAL_A && initial_a < CMB_HISTORY_INITIAL_RECOMBINATION_A) || !early_count)
    return 1;
  return build_history(cosmology, 0., -1., 0., count, initial_a, early_count, NULL, 0., 0., 0, NULL, NULL, out);
}

int camb_cmb_history_build_cpl(const cmb_cosmology_t* cosmology, real_t w0, real_t wa, size_t count, real_t initial_a,
                               size_t early_count, cmb_history_t* out) {
  return build_history(cosmology, 0., w0, wa, count, initial_a, early_count, NULL, 0., 0., 0, NULL, NULL, out);
}

int camb_cmb_history_build_curved(const cmb_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, size_t count,
                                  const camb_exp_reionization_t* profile, cmb_history_t* out) {
  return camb_cmb_history_build_curved_early(cosmology, omk, w0, wa, count, 0., 0, profile, out);
}

int camb_cmb_history_build_curved_early(const cmb_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa,
                                        size_t count, real_t initial_a, size_t early_count,
                                        const camb_exp_reionization_t* profile, cmb_history_t* out) {
  return camb_cmb_history_build_reionization(cosmology, omk, w0, wa, count, initial_a, early_count, profile, 0., 0., 0,
                                             NULL, NULL, out);
}

int camb_exponential_reionization_valid(const camb_exp_reionization_t* profile, real_t redshift) {
  return profile && profile->completion_redshift >= 0. && profile->completion_redshift < CAMB_REIONIZATION_MAX_Z &&
         profile->power > 0. && real_isfinite(profile->power) && profile->smoothing_width >= 0. &&
         real_isfinite(profile->smoothing_width) &&
         (redshift == 0. || (redshift > profile->completion_redshift && redshift <= CAMB_REIONIZATION_MAX_Z));
}

int camb_cmb_history_build_reionization(const cmb_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa,
                                        size_t count, real_t initial_a, size_t early_count,
                                        const camb_exp_reionization_t* profile, real_t tanh_width,
                                        real_t fixed_redshift, int omit_helium_second,
                                        const camb_helium_reionization_t* helium_profile,
                                        const real_t* ionized_fraction, cmb_history_t* out) {
  if (ionized_fraction && !(*ionized_fraction >= 0. && *ionized_fraction <= CAMB_REIONIZATION_MAX_IONIZED_FRACTION))
    return 1;
  if (helium_profile &&
      (!(helium_profile->redshift >= 0.) || !(helium_profile->width > 0.) || !real_isfinite(helium_profile->width) ||
       !(helium_profile->start_redshift >= helium_profile->redshift) || !real_isfinite(helium_profile->start_redshift)))
    return 1;
  if (tanh_width &&
      (profile || !(tanh_width >= CAMB_REIONIZATION_MIN_TANH_WIDTH && tanh_width <= CAMB_REIONIZATION_MAX_TANH_WIDTH)))
    return 1;
  if (!(fixed_redshift >= 0. && fixed_redshift <= CAMB_REIONIZATION_MAX_Z) ||
      (profile && !camb_exponential_reionization_valid(profile, fixed_redshift)))
    return 1;
  return build_history(cosmology, omk, w0, wa, count, initial_a, early_count, profile, tanh_width, fixed_redshift,
                       omit_helium_second, helium_profile, ionized_fraction, out);
}

int camb_cmb_history_build_exponential(const cmb_cosmology_t* cosmology, real_t w0, real_t wa, size_t count,
                                       real_t initial_a, size_t early_count, const camb_exp_reionization_t* profile,
                                       cmb_history_t* out) {
  if (!camb_exponential_reionization_valid(profile, 0.)) return 1;
  return build_history(cosmology, 0., w0, wa, count, initial_a, early_count, profile, 0., 0., 0, NULL, NULL, out);
}

void cmb_history_release(cmb_history_t* history) {
  camb_dark_energy_release(&history->dark_energy);
  free(history->ionization);
  camb_recfast_opacity_free(history->recfast_opacity);
  free(history->opacity_ddot_curvature);
  free(history->opacity_ddot);
  free(history->sound_curvature);
  free(history->opacity_curvature);
  free(history->baryon_sound_speed2);
  free(history->thermo);
  free(history->background);
  *history = (cmb_history_t){0};
}
