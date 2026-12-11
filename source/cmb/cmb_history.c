#include <camb/camb_integrator.h>
#include <camb/camb_spline.h>
#include <cmb/cmb_history.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <late_model.h>
#include <recombination.h>
#include <stdlib.h>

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
    if (point->a > data.cmb_history.reionization_start_a) break;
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
  for (size_t j = 0; j < data.cmb_history.event_bisections; ++j) {
    real_t mid = .5 * (lo + hi);
    if (visibility_slope(history, i, mid) > 0.)
      lo = mid;
    else
      hi = mid;
  }
  return equation_linear(history->background[i].eta, history->background[i + 1].eta, .5 * (lo + hi));
}

static void history_grid(real_t* a, size_t count, size_t split) {
  const real_t initial_a = data.cmb_history.initial_recombination_a;
  real_t first = real_log(initial_a);
  real_t start = real_log(data.cmb_history.reionization_start_a);

  for (size_t i = 1; i < split; ++i) a[i] = real_exp(first + (start - first) * (real_t)i / (real_t)split);
  for (size_t i = split + 1; i + 1 < count; ++i)
    a[i] = real_exp(start * (real_t)(count - 1 - i) / (real_t)(count - 1 - split));
  a[0] = initial_a;
  a[split] = data.cmb_history.reionization_start_a;
  a[count - 1] = 1.;
}

struct recombination_angle_context {
  const cmb_cosmology_t* cosmology;
  real_t omk, w0, wa;
};

/** Evaluate the thermal-history acoustic angle at trial H0. */
static int recombination_angle_at_hubble(const void* context, real_t hubble, real_t* angle) {
  const struct recombination_angle_context* params = context;
  cmb_cosmology_t trial = *params->cosmology;
  cmb_history_t history = {0};

  trial.hubble = hubble;
  trial.tau = 0.;
  if (camb_cmb_history_build_curved(&trial, params->omk, params->w0, params->wa, data.cmb_history.standard_node_count,
                                    NULL, &history))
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

/** Return the additional electron fraction per helium atom. */
static real_t second_helium_fraction(real_t z, const camb_helium_reionization_t* profile) {
  if (!profile || z >= profile->start_redshift) return 0.;
  return .5 * (1. + real_tanh((profile->redshift - z) / profile->width));
}

typedef struct {
  const late_model_t* model;
  const cmb_reionization_window_t* window;
  real_t opacity_today;
} reionization_integral_t;

/* CAMB's tanh uses y=(1+z)^(3/2), exponential uses z directly. */
static void reionization_window(cmb_reionization_window_t* window, real_t redshift) {
  const camb_exp_reionization_t* profile = window->uses_exponential ? &window->exponential : NULL;
  window->midpoint = redshift;
  if (profile) {
    real_t tail = real_log(data.cmb_history.exp_reionization_extent_norm);
    window->center = profile->completion_redshift;
    window->width = redshift - window->center;
    window->start = window->width > 0. ? window->center + window->width * real_pow(tail / data.math.ln_two,
                                                                                   REAL_C(1.) / profile->power)
                                       : window->center;
  } else {
    real_t root = real_sqrt(1. + redshift);
    window->center = root * root * root;
    window->width = data.cmb_history.reionization_width_factor * root * window->tanh_width;
    window->start = equation_reionization_start_z(redshift, window->tanh_width);
  }
}

/** TBaseTauWithHeReionization.x_e, including the second helium electron.
 * CAMB passes zero residual for its optical-depth solve and the nonzero
 * recombination value at the start of the window for the actual history. */
real_t cmb_reionization_electrons(const cmb_reionization_window_t* window, real_t z, real_t residual) {
  const camb_exp_reionization_t* profile = window->uses_exponential ? &window->exponential : NULL;
  real_t hydrogen = 1.;
  if (profile) {
    real_t dz = z - window->center;
    if (dz > data.cmb_history.exp_reionization_offset_min) {
      real_t smoothing = dz * dz / (dz * dz + profile->smoothing_width);
      hydrogen = window->width > 0.
                     ? real_exp(-data.math.ln_two * real_pow(dz / window->width, profile->power) * smoothing)
                     : 0.;
    }
  } else {
    real_t u = 1. + z;
    hydrogen = .5 * (1. + real_tanh((window->center - u * real_sqrt(u)) / window->width));
  }
  return residual + hydrogen * (window->fraction - residual) +
         window->helium_ratio * second_helium_fraction(z, window->helium_second ? &window->helium : NULL);
}

static real_t reionization_depth_dz(const void* context, real_t z) {
  const reionization_integral_t* integral = context;
  return cmb_reionization_electrons(integral->window, z, 0.) * integral->opacity_today *
         late_deta_da(integral->model, equation_scale_factor(z));
}

static int solve_reionization(const late_model_t* model, cmb_history_t* history, real_t target, real_t fixed_redshift) {
  cmb_reionization_window_t* window = &history->reionization;
  const reionization_integral_t integral = {model, window, history->opacity_today};
  real_t low = window->uses_exponential ? window->exponential.completion_redshift : 0.;
  real_t high = data.cmb_history.reionization_max_z;
  for (size_t iteration = 0; iteration < data.cmb_history.reionization_iterations; ++iteration) {
    real_t z = fixed_redshift > 0. ? fixed_redshift : .5 * (low + high);
    reionization_window(window, z);
    if (!real_isfinite(window->start)) return 1;
    real_t depth = camb_romberg(reionization_depth_dz, &integral, 0., window->start,
                                data.cmb_history.reionization_integral_tolerance, CAMB_ROMBERG_MAX, 0);
    if (!real_isfinite(depth) || depth < 0.) return 1;
    if (fixed_redshift > 0. || real_fabs(depth - target) <= data.cmb_history.reionization_tau_tolerance) {
      history->reionization_tau = depth;
      return 0;
    }
    if (depth < target)
      low = z;
    else
      high = z;
  }
  return 1;
}

/** Replace only the free electrons. The pre-reionization gas pressure and
 * the independently derived photon decoupling and drag epochs stay fixed. */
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
 * continuous RECFAST redshifts, independent of the requested output grid. */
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
  history->recombination_theta_d = data.math.pi / (epochs->k_d_mpc_inv * star.transverse_mpc);
  history->recombination_theta_star = star.sound_horizon_mpc / star.transverse_mpc;
  return 0;
}

/* CAMB ThermoData forms the adiabatic baryon pressure perturbation from
 * the residual (pre-reionization) ionization fraction. A late reionization
 * profile changes Thomson drag, but does not instantaneously heat this gas. */
static int baryon_pressure(const cmb_cosmology_t* cosmology, cmb_history_t* history) {
  history->helium_y = cosmology->helium_y;
  history->cmb_today_k = cosmology->temperature;
  history->compton_today_s = equation_compton_temperature_prefactor() *
                             real_pow(cosmology->temperature, data.cosmology.blackbody_energy_temperature_power);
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
 * spline uses pre-reionization electrons, opacity includes reionization. */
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

/* Keep the density and pressure of each thermal population for its
 * own fluid transition. A single total rho_nu does not fix those ratios. */
static int neutrino_history(const late_model_t* model, const real_t* a, cmb_history_t* history) {
  real_t total = 0.;
  history->neutrino_count = model->neutrinos.count;
  for (unsigned i = 0; i < history->neutrino_count; ++i) total += model->relativistic_density[i];
  history->massive_per_photon = total / model->s.omega_gamma;
  for (unsigned i = 0; i < history->neutrino_count; ++i) {
    cmb_massive_state_t* group = &history->neutrinos[i];
    group->mass_ratio = model->mass_ratio[i];
    group->weight = model->relativistic_density[i] / total;
    group->thermal = calloc(history->count, sizeof *group->thermal);
    if (!group->thermal) return 1;
    for (size_t j = 0; j < history->count; ++j) {
      cmb_massive_thermal_t* entry = &group->thermal[j];
      late_neutrino_thermal(model, a[j] * group->mass_ratio, &entry->density, &entry->pressure);
    }
  }
  return 0;
}

static int build_history(const cmb_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, size_t count,
                         real_t initial_a, size_t early_count, const camb_exp_reionization_t* profile,
                         real_t tanh_width, real_t fixed_redshift, int omit_helium_second,
                         const camb_helium_reionization_t* helium_profile, const real_t* ionized_fraction,
                         cmb_history_t* out) {
  const real_t helium_center = data.cmb_history.helium_second_transition_z;
  const real_t helium_width = data.cmb_history.helium_second_transition_width;
  const camb_helium_reionization_t default_helium = {
      helium_center, helium_width, helium_center + data.cmb_history.helium_window_sigmas * helium_width};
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

  if (!out || !cosmology || count < 3 || !real_isfinite(omk) || count > LATE_BG_MAX_NODES ||
      early_count > LATE_BG_MAX_NODES - count || !(cosmology->tau >= 0. && cosmology->tau < 1.) || !real_isfinite(w0) ||
      !real_isfinite(wa) ||
      (early_count &&
       !(initial_a >= data.cmb_history.minimum_initial_a && initial_a < data.cmb_history.initial_recombination_a)))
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
    real_t log_span = real_log(data.cmb_history.initial_recombination_a / initial_a);

    a[0] = initial_a;
    for (size_t i = 1; i < early_count; ++i) a[i] = real_exp(log_start + log_span * (real_t)i / early_count);
  }
  if (neutrino_history(&model, a, &history) ||
      late_model_background(&model, omk, a, total, &history.summary, history.background) ||
      camb_recfast_with_opacity(&model, cosmology->helium_y, cosmology->recfast, a, total, history.background,
                                history.thermo, &epochs, &history.recfast_opacity) ||
      recombination_scales(&history, &model, omk, &epochs))
    goto out_free;
  if (baryon_pressure(cosmology, &history)) goto out_free;
  if (cosmology->tau > 0. || fixed_redshift > 0.) {
    real_t f_he = helium_to_hydrogen_number_ratio(cosmology->helium_y);
    history.reionization = (cmb_reionization_window_t){.uses_exponential = profile != NULL,
                                                       .helium_second = helium_profile != NULL,
                                                       .helium_ratio = f_he,
                                                       .fraction = ionized_fraction ? *ionized_fraction : 1. + f_he,
                                                       .tanh_width = tanh_width};
    if (profile) history.reionization.exponential = *profile;
    if (helium_profile) history.reionization.helium = *helium_profile;
    if (solve_reionization(&model, &history, cosmology->tau, fixed_redshift) || apply_reionization(&model, a, &history))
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
  return build_history(cosmology, 0., -1., 0., count, data.cmb_history.initial_recombination_a, 0, NULL,
                       data.cmb_history.default_tanh_width, 0., 0, NULL, NULL, out);
}

int cmb_history_build_early(const cmb_cosmology_t* cosmology, size_t count, real_t initial_a, size_t early_count,
                            cmb_history_t* out) {
  if (!(initial_a >= data.cmb_history.minimum_initial_a && initial_a < data.cmb_history.initial_recombination_a) ||
      !early_count)
    return 1;
  return build_history(cosmology, 0., -1., 0., count, initial_a, early_count, NULL, data.cmb_history.default_tanh_width,
                       0., 0, NULL, NULL, out);
}

int camb_cmb_history_build_cpl(const cmb_cosmology_t* cosmology, real_t w0, real_t wa, size_t count, real_t initial_a,
                               size_t early_count, cmb_history_t* out) {
  return build_history(cosmology, 0., w0, wa, count, initial_a, early_count, NULL, data.cmb_history.default_tanh_width,
                       0., 0, NULL, NULL, out);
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

int camb_cmb_history_build_reionization(const cmb_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa,
                                        size_t count, real_t initial_a, size_t early_count,
                                        const camb_exp_reionization_t* profile, real_t tanh_width,
                                        real_t fixed_redshift, int omit_helium_second,
                                        const camb_helium_reionization_t* helium_profile,
                                        const real_t* ionized_fraction, cmb_history_t* out) {
  if (ionized_fraction && !(*ionized_fraction >= 0. && *ionized_fraction <= data.cmb_history.max_ionized_fraction))
    return 1;
  if (helium_profile &&
      (!(helium_profile->redshift >= 0.) || !(helium_profile->width > 0.) || !real_isfinite(helium_profile->width) ||
       !(helium_profile->start_redshift >= helium_profile->redshift) || !real_isfinite(helium_profile->start_redshift)))
    return 1;
  if (tanh_width == 0.)
    tanh_width = data.cmb_history.default_tanh_width;
  else if (profile || !(tanh_width >= data.cmb_history.min_tanh_width && tanh_width <= data.cmb_history.max_tanh_width))
    return 1;
  if (profile &&
      (!(profile->completion_redshift >= 0. && profile->completion_redshift < data.cmb_history.reionization_max_z) ||
       !(profile->power > 0.) || !real_isfinite(profile->power) || !(profile->smoothing_width >= 0.) ||
       !real_isfinite(profile->smoothing_width)))
    return 1;
  if (!(fixed_redshift >= 0. && fixed_redshift <= data.cmb_history.reionization_max_z) ||
      (profile && fixed_redshift > 0. && fixed_redshift < profile->completion_redshift))
    return 1;
  return build_history(cosmology, omk, w0, wa, count, initial_a, early_count, profile, tanh_width, fixed_redshift,
                       omit_helium_second, helium_profile, ionized_fraction, out);
}

int camb_cmb_history_build_exponential(const cmb_cosmology_t* cosmology, real_t w0, real_t wa, size_t count,
                                       real_t initial_a, size_t early_count, const camb_exp_reionization_t* profile,
                                       cmb_history_t* out) {
  if (!profile ||
      !(profile->completion_redshift >= 0. && profile->completion_redshift < data.cmb_history.reionization_max_z) ||
      !(profile->power > 0.) || !real_isfinite(profile->power) || !(profile->smoothing_width >= 0.) ||
      !real_isfinite(profile->smoothing_width))
    return 1;
  return build_history(cosmology, 0., w0, wa, count, initial_a, early_count, profile,
                       data.cmb_history.default_tanh_width, 0., 0, NULL, NULL, out);
}

void cmb_history_release(cmb_history_t* history) {
  for (unsigned i = 0; i < history->neutrino_count; ++i) free(history->neutrinos[i].thermal);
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
