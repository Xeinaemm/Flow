#include <camb/camb_integrator.h>
#include <camb/camb_vector.h>
#include <constants.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

enum {
  moments = CAMB_VECTOR_DEFAULT_MOMENTS,
  photon_ix = 3,
  electric_ix = photon_ix + moments,
  magnetic_ix = electric_ix + moments,
  massless_ix = magnetic_ix + moments,
  vector_state_size = massless_ix + moments + 1,
};

struct vector_evolution {
  const cmb_history_t *history;
  double k, magnetic, density_factor;
  int tight;
};

static double interpolate(double a, double b, double fraction)
{
  return a + fraction * (b - a);
}

static int vector_rhs(const struct vector_evolution *e, size_t index,
		      double fraction, const double *y, double *dy,
		      camb_vector_source_t *sample)
{
  const late_point_t *left = e->history->background + index;
  const late_point_t *right = left + 1;
  const thermo_point_t *thermo = e->history->thermo + index;
  double eta = interpolate(left->eta, right->eta, fraction);
  camb_expansion_t expansion = camb_expansion_at(left, fraction);
  double a = expansion.a;
  double scale = e->density_factor * a * a;
  double matter_factor =
      e->density_factor * left->a * left->a * expansion.ratio;
  double photons = matter_factor * expansion.ratio * left->rho_gamma;
  double neutrinos = matter_factor * expansion.ratio * left->rho_nu;
  camb_vector_background_t bg = {
      .conformal_hubble = expansion.conformal_hubble,
      .opacity = interpolate(thermo[0].opacity_mpc_inv,
			     thermo[1].opacity_mpc_inv, fraction),
      .baryon_density = matter_factor * left->rho_b,
      .photon_density = photons,
      .massless_density = neutrinos,
      .total_pressure =
	  (photons + neutrinos) / 3. -
	  scale * interpolate(left->rho_lambda, right->rho_lambda, fraction),
  };
  camb_vector_matter_t matter = {y[0], y[1], y[2]}, matter_dot;
  camb_vector_source_t source;
  const camb_vector_hierarchy_t hierarchy = {
      y + photon_ix, y + electric_ix, y + magnetic_ix, y + massless_ix,
      moments,	     moments,	      moments + 1};
  const camb_vector_derivatives_t dot = {dy + photon_ix, dy + electric_ix,
					 dy + magnetic_ix, dy + massless_ix};

  for (size_t j = 0; j < vector_state_size; ++j)
    dy[j] = 0.;
  if (camb_vector_rhs(e->k, eta, e->magnetic, &bg, &matter, &hierarchy,
		      e->tight, &matter_dot, &dot, &source))
    return 1;
  dy[0] = matter_dot.shear;
  dy[1] = matter_dot.baryon_velocity;
  dy[2] = matter_dot.photon_flux;
  for (size_t j = 0; j < vector_state_size; ++j)
    if (!isfinite(dy[j]))
      return 1;
  if (sample)
    *sample = source;
  return 0;
}

static int cell_rhs(const void *e, size_t index, double fraction,
		    const double *y, double *dy)
{
  return vector_rhs(e, index, fraction, y, dy, NULL);
}

int camb_vector_evolve(const cmb_cosmology_t *cosmology,
		       const cmb_history_t *history, double k,
		       double shear_seed, double magnetic_stress,
		       double step_scale, camb_vector_source_t *source)
{
  struct vector_evolution e = {
      .history = history, .k = k, .magnetic = magnetic_stress, .tight = 1};
  double y[vector_state_size] = {0}, scratch[5 * vector_state_size];
  double eta0, today, tight_ratio, radiation, matter;
  double hubble_unit = accepted_constants.units.hubble_100_km_s_mpc /
		       accepted_constants.late.light_km_s;
  camb_vector_initial_t initial;

  if (!cosmology || cosmology->sum_mnu != 0. || !history ||
      history->spatial_curvature != 0. || history->dynamical_dark_energy ||
      !history->background || !history->thermo || history->count < 2 ||
      !source || !isfinite(k) || k <= 0. ||
      !(step_scale > 0. && step_scale <= 1.) ||
      !(history->summary.omega_gamma > 0.))
    return 1;
  eta0 = history->background[0].eta;
  today = history->background[history->count - 1].eta;
  if (!(eta0 > 0.) ||
      k * eta0 > policy_constants.camb_numerical.max_today_k_eta ||
      !isfinite(today))
    return 1;
  e.density_factor = 3. * hubble_unit * hubble_unit;
  radiation = history->summary.omega_gamma + history->summary.omega_nu_massless;
  matter = cosmology->omega_b + cosmology->omega_c;
  if (!(radiation > 0. && matter > 0.) ||
      camb_vector_initial(
	  k, eta0, hubble_unit * matter * eta0 / sqrt(radiation),
	  history->summary.omega_nu_massless / radiation,
	  cosmology->omega_c / matter, shear_seed, magnetic_stress, &initial))
    return 1;
  y[0] = initial.matter.shear;
  y[1] = initial.matter.baryon_velocity;
  y[2] = initial.matter.photon_flux;
  for (size_t j = 0; j < 3; ++j)
    y[massless_ix + j] = initial.massless[j];
  tight_ratio =
      k > policy_constants.camb_numerical.tight_coupling_k_factor / today
	  ? policy_constants.camb_numerical.tight_coupling_ratio_fast
	  : policy_constants.camb_numerical.tight_coupling_ratio_slow;
  for (size_t i = 0; i + 1 < history->count; ++i) {
    const late_point_t *point = history->background + i;
    double eta = point->eta, span = point[1].eta - eta;
    double opacity = history->thermo[i].opacity_mpc_inv;
    double rate = fmax(k, 1. / eta);

    if (!(span > 0.) || vector_rhs(&e, i, 0., y, scratch, source + i))
      return 1;
    if (e.tight &&
	(opacity < k / tight_ratio ||
	 (opacity < 1. / (tight_ratio * eta) &&
	  opacity <
	      policy_constants.camb_numerical.tight_coupling_release_k_factor *
		  k))) {
      y[photon_ix] = 4. * source[i].polter;
      y[electric_ix] = source[i].polter;
      e.tight = 0;
    }
    if (!e.tight) {
      double inertia = 1. + (4. / 3.) * point->rho_gamma / point->rho_b;
      rate = fmax(rate, inertia * fmax(opacity,
				       history->thermo[i + 1].opacity_mpc_inv));
    }
    if (camb_rk4_cell(cell_rhs, &e, i, span,
		      policy_constants.camb_numerical.rk4_step_fraction *
			  step_scale / rate,
		      vector_state_size, y, scratch))
      return 1;
  }
  return vector_rhs(&e, history->count - 2, 1., y, scratch,
		    source + history->count - 1);
}

int camb_vector_spectra(const cmb_cosmology_t *cosmology,
			const cmb_history_t *history, const int *ells,
			size_t ell_count, const double *k,
			const camb_vector_power_t *power, size_t k_count,
			double shear_seed, double magnetic_stress,
			double step_scale, angular_result_t *out)
{
  camb_vector_source_t *source = NULL;
  transfer_node_t *nodes = NULL;
  transfer_power_t *quadrature = NULL;
  cosmology_t angular;
  int rc = 1;

  if (!cosmology || !history || history->count < 2 ||
      history->count > LATE_BG_MAX_NODES || !ells || !ell_count ||
      ell_count > ANGULAR_GRID_MAX_ELL - 1 || !k || !power || !out ||
      k_count < 3 || !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES ||
      ell_count > SIZE_MAX / k_count / sizeof *nodes)
    return 1;
  angular = (cosmology_t){cosmology->hubble,
			  cosmology->omega_b,
			  cosmology->omega_c,
			  cosmology->tau,
			  cosmology->sum_mnu,
			  cosmology->neff,
			  0.,
			  1.,
			  cosmology->temperature};
  if (cosmology_validate(&angular, sizeof angular))
    return 1;
  for (size_t j = 0; j < ell_count; ++j)
    if (ells[j] < 2 || ells[j] > ANGULAR_GRID_MAX_ELL ||
	(j && ells[j] <= ells[j - 1]))
      return 1;
  for (size_t i = 0; i < k_count; ++i)
    if (!isfinite(k[i]) || k[i] <= 0. || (i && k[i] <= k[i - 1]) ||
	!isfinite(power[i].lqc) || power[i].lqc < 0. ||
	!isfinite(power[i].gr) || power[i].gr < 0.)
      return 1;
  source = calloc(history->count, sizeof *source);
  nodes = calloc(ell_count * k_count, sizeof *nodes);
  quadrature = calloc(k_count, sizeof *quadrature);
  if (!source || !nodes || !quadrature)
    goto out_free;
  for (size_t i = 0; i < k_count; ++i) {
    /* The three-spin slots of this quadrature carry vector T/E/B.
		 * Scalar transfers are zero in all these rows.
		 */
    quadrature[i] = (transfer_power_t){1., power[i].lqc, 1., power[i].gr};
    if (camb_vector_evolve(cosmology, history, k[i], shear_seed,
			   magnetic_stress, step_scale, source))
      goto out_free;
    for (size_t j = 0; j < ell_count; ++j) {
      camb_vector_transfer_t v;
      if (camb_vector_transfer((unsigned)ells[j], k[i], history, source,
			       history->count, &v))
	goto out_free;
      nodes[j * k_count + i] =
	  (transfer_node_t){.tensor_t = v.t, .tensor_e = v.e, .tensor_b = v.b};
    }
  }
  for (size_t j = 0; j < ell_count; ++j)
    if (angular_integrate(&angular, sizeof angular, ells[j], k, quadrature,
			  nodes + j * k_count, k_count, out + j, sizeof *out))
      goto out_free;
  rc = 0;
out_free:
  free(quadrature);
  free(nodes);
  free(source);
  return rc;
}
