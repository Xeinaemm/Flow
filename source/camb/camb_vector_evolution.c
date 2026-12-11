#include <camb/camb_integrator.h>
#include <camb/camb_vector.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>

/** Fixed-size flat vector evolution state layout (neutrinos start at ell=1). */
enum {
  moments = CAMB_VECTOR_DEFAULT_MOMENTS,
  photon_ix = 3,
  electric_ix = photon_ix + moments,
  magnetic_ix = electric_ix + moments,
  massless_ix = magnetic_ix + moments,
  vector_state_size = massless_ix + moments + 1,
};

/** Internal parameters for integrating one flat vector mode across a history. */
struct vector_evolution {
  const cmb_history_t* history;
  real_t k, magnetic;
  int tight;
};

/** Evaluate vector state derivatives and optionally record the line-of-sight source.
 * @param e Vector evolution parameters.
 * @param index Left history cell index.
 * @param fraction Conformal-time fraction in [index, index+1].
 * @param y Packed state vector.
 * @param dy Output derivative vector.
 * @param sample Optional output vector source sample, or NULL.
 * @return Zero on success, one on failure or non-finite derivatives.
 */
static int vector_rhs(const struct vector_evolution* e, size_t index, real_t fraction, const real_t* y, real_t* dy,
                      camb_vector_source_t* sample) {
  const late_point_t* left = e->history->background + index;
  const late_point_t* right = left + 1;
  real_t eta = equation_linear(left->eta, right->eta, fraction);
  camb_expansion_t expansion = camb_expansion_at(left, fraction);
  real_t a = expansion.a;
  real_t scale = GRAVITATIONAL_DENSITY_FACTOR_MPC_INV2 * a * a;
  real_t matter_factor = GRAVITATIONAL_DENSITY_FACTOR_MPC_INV2 * left->a * left->a * expansion.ratio;
  real_t photons = matter_factor * expansion.ratio * left->rho_gamma;
  real_t neutrinos = matter_factor * expansion.ratio * left->rho_nu;
  camb_vector_background_t bg = {
      .conformal_hubble = expansion.conformal_hubble,
      .opacity = cmb_opacity_at(e->history, index, fraction, NULL),
      .baryon_density = matter_factor * left->rho_b,
      .photon_density = photons,
      .massless_density = neutrinos,
      .total_pressure =
          (photons + neutrinos) / 3. - scale * equation_linear(left->rho_lambda, right->rho_lambda, fraction),
  };
  camb_vector_matter_t matter = {y[0], y[1], y[2]}, matter_dot;
  camb_vector_source_t source;
  const camb_vector_hierarchy_t hierarchy = {y + photon_ix, y + electric_ix, y + magnetic_ix, y + massless_ix,
                                             moments,       moments,         moments + 1};
  const camb_vector_derivatives_t dot = {dy + photon_ix, dy + electric_ix, dy + magnetic_ix, dy + massless_ix};

  for (size_t j = 0; j < vector_state_size; ++j) dy[j] = 0.;
  if (camb_vector_rhs(e->k, eta, e->magnetic, &bg, &matter, &hierarchy, e->tight, &matter_dot, &dot, &source)) return 1;
  dy[0] = matter_dot.shear;
  dy[1] = matter_dot.baryon_velocity;
  dy[2] = matter_dot.photon_flux;
  for (size_t j = 0; j < vector_state_size; ++j)
    if (!real_isfinite(dy[j])) return 1;
  if (sample) *sample = source;
  return 0;
}

/** RK4 callback adapting vector_rhs without recording a source sample.
 * @param e Pointer to struct vector_evolution.
 * @param index Left history cell index.
 * @param fraction Conformal-time fraction in [index, index+1].
 * @param y Packed state vector.
 * @param dy Output derivative vector.
 * @return Zero on success, one on failure.
 */
static int cell_rhs(const void* e, size_t index, real_t fraction, const real_t* y, real_t* dy) {
  return vector_rhs(e, index, fraction, y, dy, NULL);
}

int camb_vector_evolve(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k, real_t shear_seed,
                       real_t magnetic_stress, real_t step_scale, camb_vector_source_t* source) {
  struct vector_evolution e = {.history = history, .k = k, .magnetic = magnetic_stress, .tight = 1};
  real_t y[vector_state_size] = {0}, scratch[5 * vector_state_size];
  real_t eta0, today, tight_ratio, radiation, matter;
  camb_vector_initial_t initial;

  if (!cosmology || cosmology->sum_mnu != 0. || cosmology->sterile_mass_ev != 0. || !history ||
      history->spatial_curvature != 0. || history->dynamical_dark_energy || !history->background || !history->thermo ||
      history->count < 2 || !source || !real_isfinite(k) || k <= 0. || !(step_scale > 0. && step_scale <= 1.) ||
      !(history->summary.omega_gamma > 0.))
    return 1;
  eta0 = history->background[0].eta;
  today = history->background[history->count - 1].eta;
  if (!(eta0 > 0.) || k * eta0 > CAMB_SOURCE_MAX_TODAY_K_ETA || !real_isfinite(today)) return 1;
  radiation = history->summary.omega_gamma + history->summary.omega_nu_massless;
  matter = cosmology->omega_b + cosmology->omega_c;
  if (!(radiation > 0. && matter > 0.) ||
      camb_vector_initial(k, eta0, equation_early_matter_parameter(matter, radiation, eta0),
                          history->summary.omega_nu_massless / radiation, cosmology->omega_c / matter, shear_seed,
                          magnetic_stress, &initial))
    return 1;
  y[0] = initial.matter.shear;
  y[1] = initial.matter.baryon_velocity;
  y[2] = initial.matter.photon_flux;
  for (size_t j = 0; j < 3; ++j) y[massless_ix + j] = initial.massless[j];
  tight_ratio = equation_spin_tight_ratio(k, today);
  for (size_t i = 0; i + 1 < history->count; ++i) {
    const late_point_t* point = history->background + i;
    real_t eta = point->eta, span = point[1].eta - eta;
    real_t opacity = history->thermo[i].opacity_mpc_inv;
    real_t rate = real_fmax(k, REAL_C(1.) / eta);

    if (!(span > 0.) || vector_rhs(&e, i, 0., y, scratch, source + i)) return 1;
    if (e.tight && equation_vector_free_streaming(k, eta, opacity, tight_ratio)) {
      y[photon_ix] = 4. * source[i].polter;
      y[electric_ix] = source[i].polter;
      e.tight = 0;
    }
    if (!e.tight) {
      real_t inertia = 1. + (REAL_C(4.) / 3.) * point->rho_gamma / point->rho_b;
      rate = real_fmax(rate, inertia * real_fmax(opacity, history->thermo[i + 1].opacity_mpc_inv));
    }
    if (camb_rk4_cell(cell_rhs, &e, i, span, RK4_STEP_FRACTION * step_scale / rate, vector_state_size, y, scratch))
      return 1;
  }
  return vector_rhs(&e, history->count - 2, 1., y, scratch, source + history->count - 1);
}

int camb_vector_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                        size_t ell_count, const real_t* k, const camb_vector_power_t* power, size_t k_count,
                        real_t shear_seed, real_t magnetic_stress, real_t step_scale, angular_result_t* out) {
  camb_vector_source_t* source = NULL;
  camb_mode_transfer_t* nodes = NULL;
  camb_power_grid_t grid = {0};
  int rc = 1;

  if (!cosmology || !history || history->count < 2 || history->count > BACKGROUND_MAX_NODES || !ells || !ell_count ||
      ell_count > ANGULAR_GRID_MAX_ELL - 1 || !k || !power || !out || k_count < 3 || !(k_count % 2) ||
      k_count > ANGULAR_GRID_MAX_NODES || ell_count > SIZE_MAX / k_count / sizeof *nodes)
    return 1;
  if (!camb_spectra_inputs_valid(cosmology, ells, ell_count) || camb_vector_power_grid(k, power, k_count, &grid))
    return 1;
  source = calloc(history->count, sizeof *source);
  nodes = calloc(ell_count * k_count, sizeof *nodes);
  if (!source || !nodes) goto out_free;
  for (size_t i = 0; i < k_count; ++i) {
    if (camb_vector_evolve(cosmology, history, k[i], shear_seed, magnetic_stress, step_scale, source)) goto out_free;
    for (size_t j = 0; j < ell_count; ++j)
      if (camb_vector_transfer((unsigned)ells[j], k[i], history, source, history->count, nodes + j * k_count + i))
        goto out_free;
  }
  for (size_t j = 0; j < ell_count; ++j)
    if (camb_integrate_spectra(&grid, ells[j], cosmology->temperature, nodes + j * k_count, NULL, out + j, NULL))
      goto out_free;
  rc = 0;
out_free:
  camb_power_grid_release(&grid);
  free(nodes);
  free(source);
  return rc;
}
