/* CAMB 1.6.6 results.f90, TThermoData and IonizationFunctionsAtTime.
 * The derivative splines are uniform in log(eta), while the optical
 * depth is integrated in physical conformal time. See LICENSE-CAMB. */
#include <cmb/cmb_history.h>
#include <camb/camb_integrator.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <stdint.h>
#include <stdlib.h>

enum {
  opacity_column,
  slope_column,
  curvature_column,
  third_column,
  transmission_column,
  transmission_slope_column,
  column_count
};

struct cmb_ionization_grid {
  size_t count;
  real_t *opacity, *slope, *curvature, *third;
  real_t *transmission, *transmission_slope;
  real_t values[];
};

/* Interpolate the original RECFAST electron fraction directly. Resampling
 * it through the much sparser history first smooths the end of hydrogen
 * equilibrium enough to change even the sign of the second derivative. */
static real_t node_opacity(const cmb_history_t *history, size_t i, real_t u,
			   real_t eta)
{
  if (history->recfast_opacity && (!history->reionization_start_eta ||
				   eta < history->reionization_start_eta)) {
    real_t a = camb_expansion_at(history->background + i, u).a;
    return camb_recfast_opacity_at(history->recfast_opacity, a);
  }
  return cmb_opacity_at(history, i, u, NULL);
}

static int sample_opacity(const cmb_history_t *history, real_t first,
			  real_t step, real_t *eta, real_t *opacity, size_t n)
{
  const late_point_t *axis = history->background;
  size_t last = history->count - 1, i = 0;
  for (size_t j = 0; j < n; ++j) {
    eta[j] = j + 1 == n ? axis[last].eta : first * real_exp(j * step);
    if (eta[j] < axis[0].eta) {
      /* Before the first background point a is proportional to eta and
       * the gas is fully ionized. Extend opacity as a^-2. */
      real_t ratio = axis[0].eta / eta[j];
      opacity[j] = history->thermo[0].opacity_mpc_inv * ratio * ratio;
    } else {
      while (i + 1 < last && axis[i + 1].eta < eta[j])
	++i;
      real_t u = (eta[j] - axis[i].eta) / (axis[i + 1].eta - axis[i].eta);
      opacity[j] = node_opacity(history, i, u, eta[j]);
    }
    if (!real_isfinite(opacity[j]) || opacity[j] < 0.)
      return 1;
  }
  return 0;
}

static int optical_depth(const real_t *eta, struct cmb_ionization_grid *grid,
			 real_t *second)
{
  size_t n = grid->count;
  const real_t *opacity = grid->opacity;
  if (camb_natural_spline(eta, opacity, n, second))
    return 1;
  real_t depth = 0.;
  grid->transmission[n - 1] = 1.;
  for (size_t i = n - 1; i > 0; --i) {
    depth += equation_spline_integral(eta[i] - eta[i - 1], opacity[i - 1],
				      opacity[i], second[i - 1], second[i]);
    if (depth < 0. || !real_isfinite(depth))
      return 1;
    grid->transmission[i - 1] = equation_camb_transmission(depth);
  }
  return 0;
}

static struct cmb_ionization_grid *build_grid(const cmb_history_t *history,
					      const camb_thermal_times_t *times,
					      size_t n)
{
  struct cmb_ionization_grid *grid;
  if (n > (SIZE_MAX - sizeof *grid) / column_count / sizeof(real_t))
    return NULL;
  grid = malloc(sizeof *grid + column_count * n * sizeof(real_t));
  if (!grid)
    return NULL;
  grid->count = n;
  grid->opacity = grid->values + opacity_column * n;
  grid->slope = grid->values + slope_column * n;
  grid->curvature = grid->values + curvature_column * n;
  grid->third = grid->values + third_column * n;
  grid->transmission = grid->values + transmission_column * n;
  grid->transmission_slope = grid->values + transmission_slope_column * n;

  /* The physical axis and second derivatives are scratch columns until
   * the optical depth integral is complete. */
  real_t *eta = grid->third;
  real_t *factors = malloc(n * sizeof *factors);
  if (!factors ||
      sample_opacity(history, times->first, times->log_step, eta, grid->opacity,
		     n) ||
      optical_depth(eta, grid, grid->curvature) ||
      camb_uniform_factors(factors, n) ||
      camb_uniform_slopes(grid->opacity, grid->slope, factors, n) ||
      camb_uniform_slopes(grid->slope, grid->curvature, factors, n) ||
      camb_uniform_slopes(grid->curvature, grid->third, factors, n) ||
      camb_uniform_slopes(grid->transmission, grid->transmission_slope, factors,
			  n)) {
    free(grid);
    grid = NULL;
  }
  free(factors);
  return grid;
}

static real_t interpolate(const real_t *y, const real_t *slope, size_t i,
			  real_t u)
{
  return equation_hermite(1., u, y[i], y[i + 1], slope[i], slope[i + 1]);
}

int cmb_ionization_at(const cmb_history_t *history, real_t eta,
		      cmb_ionization_t *out)
{
  if (!history || !history->ionization || !out ||
      !(eta >= history->times.first &&
	eta <= history->background[history->count - 1].eta))
    return 1;
  const struct cmb_ionization_grid *grid = history->ionization;
  real_t step = history->times.log_step;
  real_t position = real_log(eta / history->times.first) / step;
  size_t i = (size_t)position;
  if (i >= grid->count - 1)
    i = grid->count - 2;
  real_t u = real_fmin(1., position - i);
  real_t derivative =
      interpolate(grid->slope, grid->curvature, i, u) / (eta * step);
  real_t curvature = interpolate(grid->curvature, grid->third, i, u);
  *out = (cmb_ionization_t){
      .opacity = interpolate(grid->opacity, grid->slope, i, u),
      .derivative = derivative,
      .second = equation_log_time_curvature(eta, step, derivative, curvature),
      .transmission =
	  interpolate(grid->transmission, grid->transmission_slope, i, u)};
  return 0;
}

/* CAMB GetTauStart fixes the log grid using the largest physical mode. */
int cmb_history_set_mode_range(cmb_history_t *history, real_t k_max,
			       real_t accuracy)
{
  if (!history || history->count < 2 || !history->background ||
      !history->thermo || !history->opacity_curvature ||
      history->neutrino_count > CAMB_MAX_NU_STATES ||
      !(accuracy >= CAMB_MIN_BOOST && accuracy <= CAMB_MAX_BOOST) ||
      !real_isfinite(k_max) || !(k_max > 0.))
    return 1;
  real_t start = real_fmin(policy_constants.cmb_history.initial_eta_limit,
			   policy_constants.cmb_history.initial_k_eta / k_max);
  real_t radiation =
      history->summary.omega_gamma * (1. + history->massive_per_photon) +
      history->summary.omega_nu_massless;
  real_t a_dot = equation_hubble100_over_c() * real_sqrt(radiation);
  for (unsigned i = 0; i < history->neutrino_count; ++i)
    start =
	real_fmin(start, policy_constants.cmb_history.initial_mass_temperature /
			     (a_dot * history->neutrinos[i].mass_ratio));
  real_t reference = policy_constants.cmb_history.thermal_reference_today;
  real_t nominal = policy_constants.cmb_history.thermal_reference_start;
  real_t first = policy_constants.cmb_history.thermal_start_margin * start;
  real_t today = history->background[history->count - 1].eta;
  if (!(first > 0. && today > first && history->background[0].eta > 0.))
    return 1;
  real_t nodes = real_round(
      policy_constants.cmb_history.thermal_reference_count *
      real_log(reference / start) / real_log(reference / nominal) * accuracy);
  if (!(real_isfinite(nodes) && nodes > 1.))
    return 1;
  camb_thermal_times_t times = {
      .first = first, .log_step = real_log(today / first) / (nodes - 1.)};
  struct cmb_ionization_grid *grid = build_grid(history, &times, (size_t)nodes);
  if (!grid)
    return 1;
  real_t peak = 0., integral = 0.;
  real_t undo_reionization = real_exp(history->reionization_start_tau);
  size_t cell = 0;
  for (size_t j = 0; j < (size_t)nodes; ++j) {
    real_t eta = first * real_exp(j * times.log_step);
    if (eta < history->background[0].eta)
      continue;
    while (cell + 1 < history->count && history->background[cell + 1].eta < eta)
      ++cell;
    if (cell + 1 == history->count ||
	history->background[cell].a >
	    policy_constants.cmb_history.reionization_start_a)
      break;
    real_t visibility =
	grid->opacity[j] * grid->transmission[j] * undo_reionization;
    integral += visibility * eta * times.log_step;
    if (!times.start &&
	integral >
	    policy_constants.camb_sampling.start_visibility_fraction / accuracy)
      times.start = policy_constants.camb_sampling.start_margin * eta;
    if (visibility > peak) {
      peak = visibility;
      times.peak = eta;
    }
    if (integral > policy_constants.camb_hierarchy.end_visibility_fraction) {
      times.end = eta;
      break;
    }
  }
  if (!(times.peak > 0. && times.end > times.peak)) {
    free(grid);
    return 1;
  }
  free(history->ionization);
  history->ionization = grid;
  history->times = times;
  return 0;
}
