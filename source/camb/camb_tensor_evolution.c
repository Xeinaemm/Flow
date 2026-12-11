#include <camb/camb_integrator.h>
#include <equations.h>
#include <camb/camb_tensor.h>
#include <constants.h>
#include <flow_real.h>
#include <stdint.h>
#include <stdlib.h>

enum {
  moments = CAMB_TENSOR_DEFAULT_MOMENTS,
  photon_ix = 2,
  electric_ix = photon_ix + moments,
  magnetic_ix = electric_ix + moments,
  massless_ix = magnetic_ix + moments,
  massive_ix = massless_ix + moments,
  tensor_state_size = massive_ix +
      CAMB_MAX_NU_STATES * CAMB_NEUTRINO_MAX_BINS * moments,
};

struct tensor_evolution {
  const cmb_history_t *history;
  real_t k, density_factor, massless_per_photon;
  real_t curvature, inverse_radius;
  size_t active_moments, bins, state_size;
  camb_neutrino_node_t nodes[CAMB_NEUTRINO_MAX_BINS];
  int tight;
};

static int tensor_rhs(const struct tensor_evolution *e, size_t index,
		      real_t fraction, const real_t *y, real_t *dy,
		      camb_tensor_source_t *sample)
{
  const late_point_t *left = e->history->background + index;
  const late_point_t *right = left + 1;
  real_t eta = equation_linear(left->eta, right->eta, fraction);
  camb_expansion_t expansion = camb_expansion_at(left, fraction);
  real_t a = expansion.a;
  real_t photons = e->density_factor * left->a * left->a * expansion.ratio *
		   expansion.ratio * left->rho_gamma;
  camb_tensor_background_t background = {
      .conformal_hubble = expansion.conformal_hubble,
      .opacity = cmb_opacity_at(e->history, index, fraction, NULL),
      .photon_density = photons,
      .massless_density = e->massless_per_photon * photons,
  };
  real_t radial_inverse = equation_radial_inverse(e->curvature, eta);
  camb_neutrino_mode_t mode = {e->k, e->curvature, radial_inverse};
  camb_tensor_metric_t metric = {y[0], y[1]}, metric_dot;
  camb_tensor_source_t source;
  const camb_tensor_hierarchy_t hierarchy = {
      y + photon_ix,	 y + electric_ix,   y + magnetic_ix,  y + massless_ix,
      e->active_moments, e->active_moments, e->active_moments};
  const camb_tensor_derivatives_t dot = {dy + photon_ix, dy + electric_ix,
					 dy + magnetic_ix, dy + massless_ix};

  for (size_t j = 0; j < e->state_size; ++j)
    dy[j] = 0.;
  for (unsigned i = 0; i < e->history->neutrino_count; ++i) {
    const cmb_massive_state_t *group = &e->history->neutrinos[i];
    real_t shear = 0.;

    for (size_t q = 0; q < e->bins; ++q) {
      size_t offset = massive_ix + (i * e->bins + q) * moments;
      real_t speed =
	  equation_neutrino_speed(a, group->mass_ratio, e->nodes[q].q);
      shear += e->nodes[q].weight * speed * y[offset];
      if (camb_tensor_neutrino_rhs(&mode, speed, metric.shear, y + offset,
				   e->active_moments, dy + offset))
	return 1;
    }
    background.massive_shear +=
	shear * group->weight * e->history->massive_per_photon * photons;
  }
  if (camb_tensor_rhs(&mode, &background, &metric, &hierarchy, e->tight,
		      &metric_dot, &dot, &source))
    return 1;
  dy[0] = metric_dot.metric;
  dy[1] = metric_dot.shear;
  for (size_t j = 0; j < e->state_size; ++j)
    if (!real_isfinite(dy[j]))
      return 1;
  if (sample)
    *sample = source;
  return 0;
}

static int cell_rhs(const void *e, size_t index, real_t fraction,
		    const real_t *y, real_t *dy)
{
  return tensor_rhs(e, index, fraction, y, dy, NULL);
}

int camb_tensor_evolve(const cmb_cosmology_t *cosmology,
		       const cmb_history_t *history, real_t k,
		       real_t step_scale, camb_tensor_source_t *source)
{
  struct tensor_evolution e = {
      .history = history, .k = k, .active_moments = moments, .tight = 1};
  real_t y[tensor_state_size] = {0}, scratch[5 * tensor_state_size];
  real_t eta0, today, tight_ratio, relativistic;
  camb_neutrino_mode_t mode = {k, 0., 0.};
  camb_tensor_metric_t initial;

  if (!cosmology || !history || !history->background || !history->thermo ||
      history->count < 2 || !source || !real_isfinite(k) || k <= 0. ||
      !(step_scale > 0. && step_scale <= 1.) || !(cosmology->sum_mnu >= 0.) ||
      !(history->summary.omega_gamma > 0.))
    return 1;
  eta0 = history->background[0].eta;
  today = history->background[history->count - 1].eta;
  if (!(eta0 > 0.) ||
      k * eta0 > policy_constants.camb_numerical.max_today_k_eta ||
      !real_isfinite(today))
    return 1;
  e.curvature = mode.curvature = history->spatial_curvature;
  if (!real_isfinite(e.curvature))
    return 1;
  e.inverse_radius = real_sqrt(real_fabs(e.curvature));
  real_t nu;
  if (!real_isfinite(equation_cmb_radial_mode(k, e.curvature, 1, &nu)) ||
      (e.curvature > 0. && today * e.inverse_radius >= pi))
    return 1;
  if (nu < moments + 2.)
    e.active_moments = (size_t)nu - 2;
  e.density_factor = equation_density_factor();
  e.massless_per_photon =
      history->summary.omega_nu_massless / history->summary.omega_gamma;
  if (history->neutrino_count > CAMB_MAX_NU_STATES)
    return 1;
  if (history->neutrino_count) {
    real_t boost = real_fmax(CAMB_MIN_BOOST, cosmology->accuracy);
    e.bins = camb_neutrino_count(boost);
    if (camb_neutrino_rule(boost, e.nodes, CAMB_NEUTRINO_MAX_BINS))
      return 1;
  }
  e.state_size = massive_ix + history->neutrino_count * e.bins * moments;
  relativistic = e.massless_per_photon + history->massive_per_photon;
  if (camb_tensor_initial(&mode, eta0, relativistic / (1. + relativistic),
			  &initial, y + massless_ix))
    return 1;
  y[0] = initial.metric;
  y[1] = initial.shear;
  tight_ratio =
      k > policy_constants.camb_numerical.tight_coupling_k_factor / today
	  ? policy_constants.camb_numerical.tight_coupling_ratio_fast
	  : policy_constants.camb_numerical.tight_coupling_ratio_slow;
  for (size_t i = 0; i + 1 < history->count; ++i) {
    real_t eta = history->background[i].eta;
    real_t span = history->background[i + 1].eta - eta;
    real_t opacity = history->thermo[i].opacity_mpc_inv;
    real_t rate =
	real_fmax(real_hypot(k, e.inverse_radius * moments), REAL_C(1.) / eta);
    if (e.curvature > 0.) {
      real_t to_antipode = pi / e.inverse_radius - (eta + span);

      rate = real_fmax(rate, REAL_C(1.) / to_antipode);
    }

    if (!(span > 0.) || tensor_rhs(&e, i, 0., y, scratch, source + i))
      return 1;
    if (e.tight &&
	opacity <
	    real_fmax(
		k / tight_ratio,
		policy_constants.camb_numerical.tight_coupling_eta_factor /
		    eta)) {
      y[photon_ix] = 4. * source[i].polter;
      y[electric_ix] = source[i].polter;
      e.tight = 0;
    }
    if (!e.tight)
      rate = real_fmax(
	  rate, real_fmax(opacity, history->thermo[i + 1].opacity_mpc_inv));
    if (camb_rk4_cell(cell_rhs, &e, i, span,
		      policy_constants.camb_numerical.rk4_step_fraction *
			  step_scale / rate,
		      e.state_size, y, scratch))
      return 1;
  }
  return tensor_rhs(&e, history->count - 2, 1., y, scratch,
		    source + history->count - 1);
}

int camb_tensor_spectra(const cmb_cosmology_t *cosmology,
			const cmb_history_t *history, const int *ells,
			size_t ell_count, const real_t *k,
			const transfer_power_t *power, size_t k_count,
			real_t step_scale, angular_result_t *out)
{
  camb_tensor_source_t *source = NULL;
  camb_mode_transfer_t *nodes = NULL;
  camb_power_grid_t grid = {0};
  int rc = 1;

  if (!cosmology || !history || !real_isfinite(history->spatial_curvature) ||
      history->count < 2 || history->count > LATE_BG_MAX_NODES || !ells ||
      !ell_count || ell_count > ANGULAR_GRID_MAX_ELL - 1 || !k || !power ||
      !out || k_count < 3 || k_count > ANGULAR_GRID_MAX_NODES ||
      ell_count > SIZE_MAX / k_count / sizeof *nodes)
    return 1;
  real_t curvature = history->spatial_curvature;
  if (!camb_spectra_inputs_valid(cosmology, ells, ell_count) ||
      camb_tensor_power_grid(curvature, k, power, k_count, &grid))
    return 1;
  source = calloc(history->count, sizeof *source);
  nodes = calloc(ell_count * k_count, sizeof *nodes);
  if (!source || !nodes)
    goto out_free;
  for (size_t i = 0; i < k_count; ++i) {
    if (camb_tensor_evolve(cosmology, history, k[i], step_scale, source))
      goto out_free;
    for (size_t j = 0; j < ell_count; ++j) {
      if (grid.modes[i].nu <= ells[j])
	continue;
      if (camb_tensor_transfer_curved((unsigned)ells[j], grid.modes[i].q,
				      curvature, history, source,
				      history->count, nodes + j * k_count + i))
	goto out_free;
    }
  }
  for (size_t j = 0; j < ell_count; ++j)
    if (camb_integrate_spectra(&grid, ells[j], cosmology->temperature,
			       nodes + j * k_count, NULL, out + j, NULL))
      goto out_free;
  rc = 0;
out_free:
  camb_power_grid_release(&grid);
  free(nodes);
  free(source);
  return rc;
}
