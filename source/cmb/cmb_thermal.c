/* CAMB 1.6.6 results.f90, TThermoData and IonizationFunctionsAtTime.
 * The derivative splines are uniform in log(eta), while the optical
 * depth is integrated in physical conformal time. See LICENSE-CAMB. */
#include <camb/camb_integrator.h>
#include <camb/camb_spline.h>
#include <cmb/cmb_history.h>
#include <equations.h>
#include <stdint.h>
#include <stdlib.h>

enum {
  opacity_field,
  curvature_field,
  transmission_field,
  electron_field,
  temperature_field,
  sound_field,
  field_count
};

typedef struct {
  real_t *value, *slope;
} thermal_field_t;

struct cmb_ionization_grid {
  size_t count;
  size_t horizon_release; /* First point past the horizon mean free path bound. */
  thermal_field_t field[field_count];
  real_t values[];
};

/* Interpolate the original RECFAST splines directly. Resampling through
 * the much sparser history smooths the end of hydrogen equilibrium enough
 * to change even the sign of the second opacity derivative. */
static int sample_gas(const cmb_history_t* history, const camb_thermal_times_t* times, real_t* eta,
                      struct cmb_ionization_grid* grid) {
  const late_point_t* axis = history->background;
  size_t last = history->count - 1, i = 0;
  real_t residual = 0.;
  grid->horizon_release = grid->count;
  for (size_t j = 0; j < grid->count; ++j) {
    eta[j] = j + 1 == grid->count ? axis[last].eta : times->first * real_exp(j * times->log_step);
    real_t a, hubble_s;
    if (eta[j] < axis[0].eta) {
      /* Radiation era, with a proportional to eta and H proportional to a^-2.
       */
      real_t ratio = eta[j] / axis[0].eta;
      a = axis[0].a * ratio;
      hubble_s = equation_hubble_per_second(axis[0].hubble) / (ratio * ratio);
    } else {
      while (i + 1 < last && axis[i + 1].eta < eta[j]) ++i;
      real_t u = (eta[j] - axis[i].eta) / (axis[i + 1].eta - axis[i].eta);
      camb_expansion_t expansion = camb_expansion_at(axis + i, u);
      a = expansion.a;
      hubble_s = equation_hubble_per_second(data.late.light_km_s * expansion.conformal_hubble / a);
    }
    real_t xe, temperature;
    if (camb_recfast_gas_at(history->recfast_opacity, a, &xe, &temperature)) return 1;
    /* CAMB uses the unmodified residual for pressure but includes
     * reionization when computing the Thomson scattering rate. */
    real_t cs2 = equation_baryon_sound_speed2(history->helium_y, history->cmb_today_k, history->compton_today_s, a,
                                              hubble_s, xe, temperature);
    if (!j) {
      real_t particles =
          equation_neutral_particles_per_nucleon(history->helium_y) + hydrogen_mass_fraction(history->helium_y) * xe;
      cs2 = (REAL_C(4.) / 3.) * equation_baryon_thermal_factor() * particles * temperature;
    }
    if (history->reionization_start_eta > 0. && eta[j] > history->reionization_start_eta)
      xe = cmb_reionization_electrons(&history->reionization, equation_redshift(a), residual);
    else
      residual = xe;
    real_t opacity = history->opacity_today * xe / (a * a);
    if (!real_isfinite(opacity) || opacity < 0. || !real_isfinite(cs2) || cs2 < 0.) return 1;
    if (grid->horizon_release == grid->count && eta[j] * opacity < data.camb_numerical.tight_coupling_eta_factor)
      grid->horizon_release = j;
    grid->field[opacity_field].value[j] = opacity;
    grid->field[electron_field].value[j] = xe;
    grid->field[temperature_field].value[j] = temperature;
    grid->field[sound_field].value[j] = cs2;
  }
  return 0;
}

static int optical_depth(const real_t* eta, struct cmb_ionization_grid* grid, real_t* second) {
  size_t n = grid->count;
  const real_t* opacity = grid->field[opacity_field].value;
  real_t* transmission = grid->field[transmission_field].value;
  if (camb_natural_spline(eta, opacity, n, second)) return 1;
  real_t depth = 0.;
  transmission[n - 1] = 1.;
  for (size_t i = n - 1; i > 0; --i) {
    depth += equation_spline_integral(eta[i] - eta[i - 1], opacity[i - 1], opacity[i], second[i - 1], second[i]);
    if (depth < 0. || !real_isfinite(depth)) return 1;
    transmission[i - 1] = equation_camb_transmission(depth);
  }
  return 0;
}

/* Track the recombination visibility window on the same grid used for
 * optical depth. Exclude the late peak created by reionization. */
static int visibility_window(const cmb_history_t* history, const real_t* eta, const struct cmb_ionization_grid* grid,
                             real_t accuracy, camb_thermal_times_t* times) {
  real_t peak = 0., integral = 0.;
  real_t undo_reionization = real_exp(history->reionization_start_tau);
  real_t limit = cmb_history_age_at(history, data.cmb_history.reionization_start_a);
  for (size_t j = 0; j < grid->count && eta[j] <= limit; ++j) {
    real_t visibility =
        grid->field[opacity_field].value[j] * grid->field[transmission_field].value[j] * undo_reionization;
    integral += visibility * eta[j] * times->log_step;
    if (!times->start && integral > data.camb_sampling.start_visibility_fraction / accuracy)
      times->start = data.camb_sampling.start_margin * eta[j];
    if (visibility > peak) {
      peak = visibility;
      times->peak = eta[j];
    }
    if (integral > data.camb_hierarchy.end_visibility_fraction) {
      times->end = eta[j];
      break;
    }
  }
  return !(times->start > 0. && times->peak > times->start && times->end > times->peak);
}

static struct cmb_ionization_grid* build_grid(const cmb_history_t* history, camb_thermal_times_t* times, size_t n,
                                              real_t accuracy) {
  struct cmb_ionization_grid* grid;
  enum { columns = 2 * field_count };
  if (n > (SIZE_MAX - sizeof *grid) / columns / sizeof(real_t)) return NULL;
  grid = malloc(sizeof *grid + columns * n * sizeof(real_t));
  if (!grid) return NULL;
  grid->count = n;
  for (size_t j = 0; j < field_count; ++j) {
    grid->field[j].value = grid->values + 2 * j * n;
    grid->field[j].slope = grid->field[j].value + n;
  }

  /* Use the curvature columns as scratch until the physical-time
   * optical depth is complete. All slopes below are in log-time steps. */
  thermal_field_t* curvature = &grid->field[curvature_field];
  real_t* eta = curvature->slope;
  real_t* factors = malloc(n * sizeof *factors);
  if (!factors || sample_gas(history, times, eta, grid) || optical_depth(eta, grid, curvature->value) ||
      visibility_window(history, eta, grid, accuracy, times) || camb_uniform_factors(factors, n))
    goto fail;
  for (size_t j = 0; j < field_count; ++j) {
    thermal_field_t f = grid->field[j];
    if (j == curvature_field && camb_uniform_slopes(grid->field[opacity_field].slope, f.value, factors, n)) goto fail;
    if (camb_uniform_slopes(f.value, f.slope, factors, n)) goto fail;
  }
  free(factors);
  return grid;
fail:
  free(grid);
  free(factors);
  return NULL;
}

static real_t interpolate(thermal_field_t f, size_t i, real_t u) {
  return equation_hermite(1., u, f.value[i], f.value[i + 1], f.slope[i], f.slope[i + 1]);
}

static size_t thermal_position(const cmb_history_t* history, real_t eta, real_t* u) {
  const size_t last = history->ionization->count - 1;
  real_t position = real_log(eta / history->times.first) / history->times.log_step;
  size_t i = (size_t)position;
  if (i >= last || eta == history->background[history->count - 1].eta) {
    *u = 1.;
    return last - 1;
  }
  *u = position - i;
  return i;
}

static real_t opacity_slope(const thermal_field_t* fields, size_t i, real_t u, real_t eta, real_t step) {
  thermal_field_t slope = {fields[opacity_field].slope, fields[curvature_field].value};
  return interpolate(slope, i, u) / (eta * step);
}

real_t cmb_scattering_at(const cmb_history_t* history, size_t i, real_t fraction, real_t* derivative,
                         real_t* sound_speed2) {
  const late_point_t* cell = history->background + i;
  real_t eta = equation_linear(cell[0].eta, cell[1].eta, fraction);
  if (history->ionization && eta >= history->times.first) {
    const thermal_field_t* fields = history->ionization->field;
    real_t u;
    size_t j = thermal_position(history, eta, &u);
    if (derivative) *derivative = opacity_slope(fields, j, u, eta, history->times.log_step);
    if (sound_speed2) *sound_speed2 = interpolate(fields[sound_field], j, u);
    return interpolate(fields[opacity_field], j, u);
  }
  if (sound_speed2) {
    const real_t* sound = history->baryon_sound_speed2;
    *sound_speed2 =
        sound ? cmb_thermal_value(history, i, fraction, sound[i], sound[i + 1], history->sound_curvature, NULL) : 0.;
  }
  return cmb_thermal_value(history, i, fraction, history->thermo[i].opacity_mpc_inv,
                           history->thermo[i + 1].opacity_mpc_inv, history->opacity_curvature, derivative);
}

real_t cmb_tight_release(const cmb_history_t* history, real_t threshold) {
  /* CAMB's OpacityToTime returns the first thermal grid node at or
   * below the specified opacity. Reionization occurs after tight_tau. */
  const struct cmb_ionization_grid* grid = history->ionization;
  if (grid) {
    const real_t* opacity = grid->field[opacity_field].value;
    size_t left = 0, right = grid->horizon_release;
    while (left < right) {
      size_t mid = left + (right - left) / 2;
      if (opacity[mid] > threshold)
        left = mid + 1;
      else
        right = mid;
    }
    if (left == grid->count) return REAL_MAX;
    real_t release = history->times.first * real_exp(left * history->times.log_step);
    return real_fmax(history->background[0].eta, release);
  }
  /* A separately supplied history has no CAMB grid. Locate the
   * crossing in the original opacity spline instead. */
  real_t horizon = data.camb_numerical.tight_coupling_eta_factor;
  size_t lo = 0, hi = history->count - 1;
  real_t first = history->background[0].eta;
  if (history->thermo[0].opacity_mpc_inv <= real_fmax(threshold, horizon / first)) return first;
  while (hi > lo + 1) {
    size_t i = lo + (hi - lo) / 2;
    real_t eta = history->background[i].eta;
    if (history->thermo[i].opacity_mpc_inv > real_fmax(threshold, horizon / eta))
      lo = i;
    else
      hi = i;
  }
  real_t left = history->background[lo].eta, right = history->background[hi].eta;
  if (history->thermo[hi].opacity_mpc_inv > real_fmax(threshold, horizon / right)) return REAL_MAX;
  real_t low = 0., high = 1.;
  for (size_t j = 0; j < data.cmb_history.event_bisections; ++j) {
    real_t mid = .5 * (low + high);
    real_t eta = equation_linear(left, right, mid);
    if (cmb_opacity_at(history, lo, mid, NULL) > real_fmax(threshold, horizon / eta))
      low = mid;
    else
      high = mid;
  }
  return equation_linear(left, right, high);
}

int cmb_ionization_at(const cmb_history_t* history, real_t eta, cmb_ionization_t* out) {
  if (!history || !history->ionization || !out ||
      !(eta >= history->times.first && eta <= history->background[history->count - 1].eta))
    return 1;
  real_t step = history->times.log_step, u;
  size_t i = thermal_position(history, eta, &u);
  const thermal_field_t* fields = history->ionization->field;
  real_t derivative = opacity_slope(fields, i, u, eta, step);
  real_t curvature = interpolate(fields[curvature_field], i, u);
  *out = (cmb_ionization_t){.opacity = interpolate(fields[opacity_field], i, u),
                            .derivative = derivative,
                            .second = equation_log_time_curvature(eta, step, derivative, curvature),
                            .transmission = interpolate(fields[transmission_field], i, u),
                            .xe = interpolate(fields[electron_field], i, u),
                            .baryon_temperature = interpolate(fields[temperature_field], i, u),
                            .baryon_sound_speed2 = interpolate(fields[sound_field], i, u)};
  return 0;
}

real_t cmb_mode_start(const cmb_history_t* history, real_t k) {
  if (!history || history->neutrino_count > CAMB_MAX_NU_STATES || !(k > 0.) || !real_isfinite(k)) return NAN;
  real_t start = real_fmin(data.cmb_history.initial_eta_limit, data.cmb_history.initial_k_eta / k);
  real_t radiation =
      history->summary.omega_gamma * (1. + history->massive_per_photon) + history->summary.omega_nu_massless;
  real_t a_dot = equation_hubble100_over_c() * real_sqrt(radiation);
  for (unsigned i = 0; i < history->neutrino_count; ++i)
    start = real_fmin(start, data.cmb_history.initial_mass_temperature / (a_dot * history->neutrinos[i].mass_ratio));
  return start;
}

/* CAMB GetTauStart fixes the log grid using the largest physical mode. */
int cmb_history_set_mode_range(cmb_history_t* history, real_t k_max, real_t accuracy) {
  if (!history || history->count < 2 || !history->background || !history->recfast_opacity ||
      history->neutrino_count > CAMB_MAX_NU_STATES || !(accuracy >= CAMB_MIN_BOOST && accuracy <= CAMB_MAX_BOOST) ||
      !real_isfinite(k_max) || !(k_max > 0.))
    return 1;
  real_t start = cmb_mode_start(history, k_max);
  real_t reference = data.cmb_history.thermal_reference_today;
  real_t nominal = data.cmb_history.thermal_reference_start;
  real_t first = data.cmb_history.thermal_start_margin * start;
  real_t today = history->background[history->count - 1].eta;
  if (!(first > 0. && today > first && history->background[0].eta > 0.)) return 1;
  real_t nodes = real_round(data.cmb_history.thermal_reference_count * real_log(reference / start) /
                            real_log(reference / nominal) * accuracy);
  if (!(real_isfinite(nodes) && nodes > 1. && nodes <= SIZE_MAX)) return 1;
  camb_thermal_times_t times = {.first = first, .log_step = real_log(today / first) / (nodes - 1.)};
  struct cmb_ionization_grid* grid = build_grid(history, &times, (size_t)nodes, accuracy);
  if (!grid) return 1;
  free(history->ionization);
  history->ionization = grid;
  history->times = times;
  return 0;
}
