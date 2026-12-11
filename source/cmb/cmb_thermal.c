/* CAMB results.f90, TThermoData and IonizationFunctionsAtTime.
 * The derivative splines are uniform in log(eta), while the optical
 * depth is integrated in physical conformal time. See LICENSE-CAMB. */
#include <camb/camb_integrator.h>
#include <camb/camb_spline.h>
#include <cmb/cmb_history.h>
#include <equations.h>
#include <stdint.h>
#include <stdlib.h>

/** Column indices within @c cmb_ionization_grid storage. */
enum {
  opacity_field,
  curvature_field,
  transmission_field,
  electron_field,
  temperature_field,
  sound_field,
  field_count
};

/** Value and log-conformal-time slope arrays for one tabulated thermal field. */
typedef struct {
  real_t *value, *slope;
} thermal_field_t;

/** Uniform log-conformal-time thermal interpolation table. */
struct cmb_ionization_grid {
  size_t count;
  size_t horizon_release; /**< First point past the horizon mean free path bound. */
  real_t* diffusion;      /**< Cumulative photon diffusion length squared in Mpc². */
  thermal_field_t field[field_count];
  real_t values[];
};

/** Sample gas thermodynamics on the log-conformal-time grid.
 * Interpolate the original RECFAST splines directly. Resampling through
 * the much sparser history smooths the end of hydrogen equilibrium enough
 * to change even the sign of the second opacity derivative.
 * @param history History supplying background, RECFAST splines, and reionization window.
 * @param times Grid start time and log step.
 * @param accuracy Boost for the mean-free-path release criterion.
 * @param eta Output conformal times in Mpc, length @c grid->count.
 * @param grid Destination table populated with opacity, xe, gas temperature, and sound speed squared.
 * @return Zero on success, or 1 on RECFAST evaluation error or invalid thermal values. */
static int sample_gas(const cmb_history_t* history, const camb_thermal_times_t* times, real_t accuracy, real_t* eta,
                      struct cmb_ionization_grid* grid) {
  const late_point_t* axis = history->background;
  size_t last = history->count - 1, i = 0;
  real_t residual = 0.;
  const real_t horizon = CAMB_TIGHT_COUPLING_ETA_FACTOR * real_fmax(1., accuracy);
  const real_t loading_today = .75 * axis[last].rho_b / axis[last].rho_gamma;
  grid->horizon_release = grid->count;
  grid->diffusion[0] = 0.;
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
      hubble_s = equation_hubble_per_second(LIGHT_SPEED_KM_S * expansion.conformal_hubble / a);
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
      cs2 = (REAL_C(4.) / 3.) * BARYON_THERMAL_FACTOR_K_INV * particles * temperature;
    }
    if (history->reionization_start_eta > 0. && eta[j] > history->reionization_start_eta)
      xe = cmb_reionization_electrons(&history->reionization, equation_redshift(a), residual);
    else
      residual = xe;
    real_t opacity = history->opacity_today * xe / (a * a);
    if (!real_isfinite(opacity) || opacity < 0. || !real_isfinite(cs2) || cs2 < 0.) return 1;
    if (grid->horizon_release == grid->count && eta[j] * opacity < horizon) grid->horizon_release = j;
    /* CAMB's damping switch uses a right-endpoint sum on the log-time
     * grid, distinct from the integral for the reported k_D at decoupling. */
    if (j) {
      grid->diffusion[j] = opacity > 0. && grid->diffusion[j - 1] < REAL_MAX
                               ? grid->diffusion[j - 1] + times->log_step * eta[j] *
                                                              equation_photon_diffusion_rate(a * loading_today, opacity)
                               : REAL_MAX;
    }
    grid->field[opacity_field].value[j] = opacity;
    grid->field[electron_field].value[j] = xe;
    grid->field[temperature_field].value[j] = temperature;
    grid->field[sound_field].value[j] = cs2;
  }
  return 0;
}

/** Integrate optical depth backwards in physical conformal time to fill @c exp(-tau).
 * @param eta Strictly increasing conformal times in Mpc.
 * @param grid Thermal grid supplying opacity and receiving transmission.
 * @param second Scratch buffer for opacity natural-spline second derivatives.
 * @return Zero on success, or 1 on spline error or negative/non-finite depth. */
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

/** Locate recombination visibility start, peak, and end times in Mpc.
 * Track the recombination visibility window on the same grid used for
 * optical depth. Exclude the late peak created by reionization.
 * @param history History supplying reionization optical depth and start epoch.
 * @param eta Conformal times in Mpc.
 * @param grid Thermal grid with opacity and transmission populated.
 * @param accuracy Accuracy boost scaling the start visibility threshold.
 * @param times Grid metadata updated with start, peak, and end times.
 * @return Zero on success, or 1 if a valid ordered window is not found. */
static int visibility_window(const cmb_history_t* history, const real_t* eta, const struct cmb_ionization_grid* grid,
                             real_t accuracy, camb_thermal_times_t* times) {
  real_t peak = 0., integral = 0.;
  size_t best = 0;
  real_t undo_reionization = real_exp(history->reionization_start_tau);
  real_t limit = cmb_history_age_at(history, CAMB_REIONIZATION_START_A);
  for (size_t j = 0; j < grid->count && eta[j] <= limit; ++j) {
    real_t visibility =
        grid->field[opacity_field].value[j] * grid->field[transmission_field].value[j] * undo_reionization;
    integral += visibility * eta[j] * times->log_step;
    if (!times->start && integral > CAMB_GRID_START_VISIBILITY_FRACTION / accuracy)
      times->start = CAMB_GRID_START_MARGIN * eta[j];
    if (visibility > peak) {
      peak = visibility;
      best = j;
    }
    if (integral > CAMB_HIERARCHY_END_VISIBILITY_FRACTION) {
      times->end = eta[j];
      break;
    }
  }
  /* Fit the vertex of visibility on the uniform log(eta) grid. Its
   * normalization cancels, including the optical depth of reionization. */
  if (best == 0 || best + 1 >= grid->count) return 1;
  const real_t* opacity = grid->field[opacity_field].value + best;
  const real_t* transmission = grid->field[transmission_field].value + best;
  real_t left = opacity[-1] * transmission[-1], right = opacity[1] * transmission[1];
  real_t curvature = left - 2. * opacity[0] * transmission[0] + right;
  if (!(curvature < 0.)) return 1;
  times->peak = eta[best] * real_exp(times->log_step * (left - right) / (2. * curvature));
  return !(times->start > 0. && times->peak > times->start && times->end > times->peak);
}

/** Allocate and populate the uniform log-conformal-time ionization grid.
 * @param history History supplying background, RECFAST splines, and reionization state.
 * @param times Grid start time and log step; updated with visibility window times.
 * @param n Number of grid nodes.
 * @param accuracy Accuracy boost forwarded to visibility-window detection.
 * @return Newly allocated grid, or NULL on allocation or build failure. */
static struct cmb_ionization_grid* build_grid(const cmb_history_t* history, camb_thermal_times_t* times, size_t n,
                                              real_t accuracy) {
  struct cmb_ionization_grid* grid;
  enum { columns = 2 * field_count + 1 };
  if (n > (SIZE_MAX - sizeof *grid) / columns / sizeof(real_t)) return NULL;
  grid = malloc(sizeof *grid + columns * n * sizeof(real_t));
  if (!grid) return NULL;
  grid->count = n;
  grid->diffusion = grid->values + 2 * field_count * n;
  for (size_t j = 0; j < field_count; ++j) {
    grid->field[j].value = grid->values + 2 * j * n;
    grid->field[j].slope = grid->field[j].value + n;
  }

  /* Use the curvature columns as scratch until the physical-time
   * optical depth is complete. All slopes below are in log-time steps. */
  thermal_field_t* curvature = &grid->field[curvature_field];
  real_t* eta = curvature->slope;
  real_t* factors = malloc(n * sizeof *factors);
  if (!factors || sample_gas(history, times, accuracy, eta, grid) || optical_depth(eta, grid, curvature->value) ||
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

/** Evaluate cubic Hermite interpolation on a unit log-time cell.
 * @param f Tabulated field values and per-step log-time slopes.
 * @param i Left node index.
 * @param u Fractional offset in [0, 1].
 * @return Interpolated field value. */
static real_t interpolate(thermal_field_t f, size_t i, real_t u) {
  return equation_hermite(1., u, f.value[i], f.value[i + 1], f.slope[i], f.slope[i + 1]);
}

/** Map conformal time to a cell index and fractional offset on the log-time grid.
 * @param history History holding the ionization grid and timing metadata.
 * @param eta Conformal time in Mpc.
 * @param u Output fractional offset within the returned cell.
 * @return Left cell index, clamped to @c count - 2 at the upper end. */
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

/** Evaluate d(opacity)/d(eta) in Mpc^-2 from the log-time slope table.
 * @param fields Ionization grid field array.
 * @param i Left cell index.
 * @param u Fractional offset within cell @p i.
 * @param eta Conformal time in Mpc.
 * @param step Uniform log-time spacing.
 * @return Conformal-time derivative of opacity in Mpc^-2. */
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

real_t cmb_photon_diffusion_time(const cmb_history_t* history, real_t variance) {
  if (!history || !history->ionization || !(variance >= 0.)) return REAL_MAX;
  const struct cmb_ionization_grid* grid = history->ionization;
  const real_t* diffusion = grid->diffusion;
  size_t lo = 0, hi = grid->count - 1;
  if (!(variance < diffusion[hi])) return REAL_MAX;
  while (hi > lo + 1) {
    size_t mid = lo + (hi - lo) / 2;
    if (diffusion[mid] > variance)
      hi = mid;
    else
      lo = mid;
  }
  real_t fraction = (variance - diffusion[lo]) / (diffusion[hi] - diffusion[lo]);
  return history->times.first * real_exp((lo + fraction) * history->times.log_step);
}

real_t cmb_tight_release(const cmb_history_t* history, real_t threshold) {
  if (!history || !history->background || !history->thermo || history->count < 2) return REAL_MAX;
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
  real_t horizon = CAMB_TIGHT_COUPLING_ETA_FACTOR;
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
  for (size_t j = 0; j < CMB_HISTORY_EVENT_BISECTIONS; ++j) {
    real_t mid = .5 * (low + high);
    real_t eta = equation_linear(left, right, mid);
    if (cmb_opacity_at(history, lo, mid, NULL) > real_fmax(threshold, horizon / eta))
      low = mid;
    else
      high = mid;
  }
  return equation_linear(left, right, high);
}

real_t cmb_transmission_after(const cmb_history_t* history, real_t eta) {
  if (!history || !history->ionization || !history->count || !history->background ||
      !(eta >= history->times.first && eta <= history->background[history->count - 1].eta))
    return NAN;
  real_t fraction;
  size_t cell = thermal_position(history, eta, &fraction);
  return history->ionization->field[transmission_field].value[cell + 1];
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
  real_t start = real_fmin(CMB_HISTORY_INITIAL_ETA_LIMIT, CMB_HISTORY_INITIAL_K_ETA / k);
  real_t radiation =
      history->summary.omega_gamma * (1. + history->massive_per_photon) + history->summary.omega_nu_massless;
  real_t a_dot = HUBBLE100_OVER_C_MPC_INV * real_sqrt(radiation);
  for (unsigned i = 0; i < history->neutrino_count; ++i)
    start = real_fmin(start, CMB_HISTORY_INITIAL_MASS_TEMPERATURE / (a_dot * history->neutrinos[i].mass_ratio));
  return start;
}

int cmb_history_set_mode_range(cmb_history_t* history, real_t k_max, real_t accuracy) {
  if (!history || history->count < 2 || !history->background || !history->recfast_opacity ||
      history->neutrino_count > CAMB_MAX_NU_STATES || !(accuracy >= CAMB_MIN_BOOST && accuracy <= CAMB_MAX_BOOST) ||
      !real_isfinite(k_max) || !(k_max > 0.))
    return 1;
  real_t start = cmb_mode_start(history, k_max);
  real_t reference = CMB_HISTORY_THERMAL_REFERENCE_TODAY;
  real_t nominal = CMB_HISTORY_THERMAL_REFERENCE_START;
  real_t first = CMB_HISTORY_THERMAL_START_MARGIN * start;
  real_t today = history->background[history->count - 1].eta;
  if (!(first > 0. && today > first && history->background[0].eta > 0.)) return 1;
  real_t nodes = real_round(CMB_HISTORY_THERMAL_REFERENCE_COUNT * real_log(reference / start) /
                            real_log(reference / nominal) * accuracy);
  if (!(real_isfinite(nodes) && nodes > 1. && nodes <= SIZE_MAX)) return 1;
  camb_thermal_times_t times = {
      .first = first, .log_step = real_log(today / first) / (nodes - 1.), .count = (size_t)nodes};
  struct cmb_ionization_grid* grid = build_grid(history, &times, (size_t)nodes, accuracy);
  if (!grid) return 1;
  free(history->ionization);
  history->ionization = grid;
  history->times = times;
  return 0;
}
