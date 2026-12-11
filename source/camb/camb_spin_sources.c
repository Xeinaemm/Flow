/* Sampled tensor and flat vector sources for CAMB.
 * The hierarchy kernels also serve the explicit curved and fixed-k grids.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_angular_transfer.h>
#include <camb/camb_integrator.h>
#include <camb/camb_parallel.h>
#include <camb/camb_tensor.h>
#include <camb/camb_vector.h>
#include <equations.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/** Place the neutrinos before the photons so a tight-coupling solve only
 * needs a prefix of the full state. The first photon and polarization
 * moments are quadrupoles. Vector neutrinos start with the dipole.
 */
enum { first_tensor_ell = 2 };
/** Fixed offsets of the metric and first neutrino moment in a tensor state. */
enum tensor_index { tensor_amplitude, tensor_shear, tensor_neutrinos };
/** Fixed offsets of the vector shear, baryon and photon variables and first neutrino moment. */
enum vector_index { vector_shear, baryon_velocity, photon_flux, vector_neutrinos };

/** Shared spin source grid and species layout copied locally for closed-mode truncation. */
struct spin_job {
  const cmb_cosmology_t* cosmology;
  const cmb_history_t* history;
  const camb_sampling_t* grid;
  camb_sampled_transfer_t* sources;
  real_t today, tolerance, photon_density, massless_per_photon;
  real_t shear_seed, magnetic_stress;
  size_t intensity_count, polarization_count, neutrino_count;
  size_t temperature, electric, magnetic, variables;
  size_t massive_offset[CAMB_MAX_NU_STATES], bins;
  camb_neutrino_node_t nodes[CAMB_NEUTRINO_MAX_BINS];
};

/** Wavenumbers and coupling state for a single tensor or vector integration. */
struct mode {
  const struct spin_job* job;
  real_t q, k, scalar_k, threshold; /* Radial, physical and scalar wavenumbers in inverse Mpc. */
  int tight;
};

/** Interpolated expansion and scattering state used for spin evolution. */
struct epoch {
  real_t a, hubble, photons;
  cmb_ionization_t gas;
};

/** Visibility function and its first two conformal-time derivatives. */
struct visibility {
  real_t value, slope, curvature;
};

/** Evaluate visibility and its derivatives using a common transmission factor.
 * @param gas Thomson opacity, derivatives and transmission.
 * @return Visibility and its first two conformal-time derivatives.
 */
static struct visibility visibility_at(const cmb_ionization_t* gas) {
  return (struct visibility){
      gas->transmission * gas->opacity, gas->transmission * equation_visibility_slope(gas->opacity, gas->derivative),
      gas->transmission * equation_visibility_curvature(gas->opacity, gas->derivative, gas->second)};
}

/** DVERK may retry an earlier time. Locate each trial independently and
 * reconstruct the radiation density from a, even before the first knot.
 * @param job Shared background, sampling grids and hierarchy sizes.
 * @param eta Conformal time in Mpc.
 * @param out Expansion, photon density and gas state for this stage.
 * @return Zero on success and nonzero on failure.
 */
static int epoch_at(const struct spin_job* job, real_t eta, struct epoch* out) {
  const cmb_history_t* h = job->history;
  const late_point_t* axis = h->background;
  if (cmb_ionization_at(h, eta, &out->gas)) return 1;
  if (eta < axis[0].eta) {
    out->a = axis[0].a * eta / axis[0].eta;
    out->hubble = REAL_C(1.) / eta;
  } else {
    real_t u;
    size_t i = cmb_history_position(h, eta, &u);
    if (i == SIZE_MAX) return 1;
    camb_expansion_t expansion = camb_expansion_at(axis + i, u);
    out->a = expansion.a;
    out->hubble = expansion.conformal_hubble;
  }
  out->photons = job->photon_density / (out->a * out->a);
  return !(out->a > 0. && out->hubble > 0.);
}

/** For relativistic massive species CAMB reuses the massless quadrupole.
 * Resolve momentum bins only when the transition is early enough to
 * change the anisotropic stress near the visibility peak.
 * @param job Tensor configuration receiving species offsets and hierarchy sizes.
 * @return Zero on success and nonzero on failure.
 */
static int tensor_layout(struct spin_job* job) {
  const cmb_history_t* history = job->history;
  real_t evolution = job->grid->accuracy;
  real_t boost = equation_camb_angular_boost(evolution, job->cosmology->hierarchy_boost);
  job->intensity_count = (size_t)real_round(CAMB_TENSOR_INTENSITY_LMAX * boost) - 1;
  job->polarization_count = (size_t)real_round(CAMB_TENSOR_POLARIZATION_LMAX * boost) - 1;
  job->neutrino_count = (size_t)real_round(CAMB_TENSOR_NEUTRINO_LMAX * boost) - 1;
  job->temperature = tensor_neutrinos + job->neutrino_count;
  real_t early = CAMB_TENSOR_MASSIVE_FRACTION * history->times.peak * evolution;
  for (unsigned i = 0; i < history->neutrino_count; ++i) {
    const cmb_massive_state_t* group = history->neutrinos + i;
    real_t transition = CAMB_HIERARCHY_NONRELATIVISTIC_AM * evolution / group->mass_ratio;
    if (transition > 1. || cmb_history_age_at(history, transition) >= early) {
      job->massless_per_photon += history->massive_per_photon * group->weight;
      continue;
    }
    if (!job->bins) {
      job->bins = cmb_history_neutrino_rule(history, evolution, job->nodes);
      if (!job->bins) return 1;
    }
    job->massive_offset[i] = job->temperature;
    job->temperature += job->bins * job->neutrino_count;
  }
  return 0;
}

/** Choose vector intensity, polarization and neutrino orders for the requested accuracy.
 * @param job Vector configuration receiving hierarchy sizes.
 */
static void vector_layout(struct spin_job* job) {
  const real_t minimum_intensity = 10., minimum_polarization = 5.;
  real_t boost = equation_camb_angular_boost(job->grid->accuracy, job->cosmology->hierarchy_boost);
  job->intensity_count = (size_t)real_fmax(minimum_intensity, real_round(CAMB_VECTOR_INTENSITY_LMAX * boost)) - 1;
  job->polarization_count =
      (size_t)real_fmax(minimum_polarization, real_round(CAMB_VECTOR_POLARIZATION_LMAX * boost)) - 1;
  job->neutrino_count = (size_t)real_round(CAMB_VECTOR_NEUTRINO_LMAX * boost);
  job->temperature = vector_neutrinos + job->neutrino_count;
  job->tolerance *= CAMB_VECTOR_TOLERANCE_FACTOR;
}

/** Assign photon offsets after any curvature-dependent truncation.
 * @param job Mode layout receiving the intensity and polarization offsets.
 */
static void photon_offsets(struct spin_job* job) {
  job->electric = job->temperature + job->intensity_count;
  job->magnetic = job->electric + job->polarization_count;
  job->variables = job->magnetic + job->polarization_count;
}

/** A closed harmonic of order nu carries only ell=2,...,nu-1. Repack
 * each resolved species as well as the photon multipoles in the local
 * copy. Workers never mutate the common layout or grow the allocation.
 * @param job Private mode layout to truncate and repack.
 * @param q Radial wavenumber in inverse Mpc.
 * @return Zero on success and nonzero on failure.
 */
static int closed_layout(struct spin_job* job, real_t q) {
  real_t nu = equation_closed_harmonic(q / real_sqrt(job->grid->spatial_curvature));
  if (!real_isfinite(nu)) return 1;
  real_t count = nu - first_tensor_ell;
  if (count < job->intensity_count) job->intensity_count = (size_t)count;
  if (count < job->polarization_count) job->polarization_count = (size_t)count;
  if (count < job->neutrino_count) job->neutrino_count = (size_t)count;
  job->temperature = tensor_neutrinos + job->neutrino_count;
  for (unsigned i = 0; i < job->history->neutrino_count; ++i) {
    if (!job->massive_offset[i]) continue;
    job->massive_offset[i] = job->temperature;
    job->temperature += job->bins * job->neutrino_count;
  }
  photon_offsets(job);
  return 0;
}

/** Set the regular early-time tensor or compensated vector solution.
 * @param mode Physical and radial wavenumbers and active hierarchy.
 * @param eta Conformal time in Mpc.
 * @param y Destination for the initial hierarchy state.
 * @return Zero on success and nonzero on failure.
 */
static int initial_state(const struct mode* mode, real_t eta, real_t* y) {
  const struct spin_job* job = mode->job;
  const cmb_history_t* h = job->history;
  real_t neutrinos = h->summary.omega_nu_massless + h->summary.omega_gamma * h->massive_per_photon;
  real_t radiation = neutrinos + h->summary.omega_gamma;
  memset(y, 0, job->variables * sizeof *y);
  if (job->grid->mode == CAMB_TENSOR) {
    camb_tensor_metric_t metric;
    camb_hierarchy_mode_t wave = {.k = mode->k, .curvature = h->spatial_curvature};
    real_t seed[2];
    if (camb_tensor_initial(&wave, eta, neutrinos / radiation, &metric, seed)) return 1;
    y[tensor_neutrinos] = seed[0];
    if (job->neutrino_count > 1) y[tensor_neutrinos + 1] = seed[1];
    y[tensor_amplitude] = metric.metric;
    y[tensor_shear] = metric.shear;
  } else {
    camb_vector_initial_t seed;
    real_t cdm = job->cosmology->omega_c;
    real_t matter = cdm + job->cosmology->omega_b;
    if (camb_vector_initial(mode->k, eta, equation_early_matter_parameter(matter, radiation, eta),
                            neutrinos / radiation, cdm / matter, job->shear_seed, job->magnetic_stress, &seed))
      return 1;
    y[vector_shear] = seed.matter.shear;
    y[baryon_velocity] = seed.matter.baryon_velocity;
    y[photon_flux] = seed.matter.photon_flux;
    memcpy(y + vector_neutrinos, seed.massless, sizeof seed.massless);
  }
  return 0;
}

/** In the line-of-sight solution the tensor E source contains two time
 * derivatives of visibility times the polarization quadrupole. Evaluate
 * the derivative of the hierarchy itself to avoid differencing samples.
 * @param mode Physical and radial wavenumbers and active hierarchy.
 * @param at Background and gas evaluated at this epoch.
 * @param eta Conformal time in Mpc.
 * @param y Packed metric and species multipoles.
 * @param dy Thomson polarization source.
 * @param polter Temperature, E and B sources at the requested time.
 * @param out Optional temperature, E and B sources.
 */
static void tensor_output(const struct mode* mode, const struct epoch* at, real_t eta, const real_t* y,
                          const real_t* dy, real_t polter, camb_sampled_transfer_t* out) {
  const struct spin_job* job = mode->job;
  const cmb_ionization_t* gas = &at->gas;
  real_t k = mode->k, shear = y[tensor_shear], shear_dot = dy[tensor_shear];
  real_t pig, pig_dot, electric, electric_dot, oct_dot, e3_dot, b2_dot;
  if (mode->tight) {
    pig = 4. * polter;
    pig_dot = CAMB_PHOTON_TIGHT_COUPLING_LEADING * k / gas->opacity * (2. * at->hubble * shear + shear_dot);
    electric = polter;
    electric_dot = pig_dot / 4.;
    oct_dot = e3_dot = b2_dot = 0.;
  } else {
    pig = y[job->temperature];
    pig_dot = dy[job->temperature];
    oct_dot = job->intensity_count > 1 ? dy[job->temperature + 1] : 0.;
    electric = y[job->electric];
    electric_dot = dy[job->electric];
    e3_dot = job->polarization_count > 1 ? dy[job->electric + 1] : 0.;
    b2_dot = dy[job->magnetic];
  }
  real_t geometry = job->grid->spatial_curvature;
  real_t coupling = equation_tensor_coupling((geometry / k) / k, first_tensor_ell);
  real_t polter_dot = equation_polarization_source(pig_dot, electric_dot);
  real_t pig_ddot = k * (8. * shear_dot / 15. - oct_dot * coupling / 3.) - gas->derivative * (pig - polter) -
                    gas->opacity * (pig_dot - polter_dot);
  real_t electric_ddot = k * (2. * b2_dot / 3. * (mode->q / k) - 5. * e3_dot * coupling / 27.) -
                         gas->derivative * (electric - polter) - gas->opacity * (electric_dot - polter_dot);
  real_t polter_ddot = equation_polarization_source(pig_ddot, electric_ddot);
  struct visibility g = visibility_at(gas);
  real_t weighted = g.value * polter;
  real_t slope = g.slope * polter + g.value * polter_dot;
  real_t curvature = g.curvature * polter + 2. * g.slope * polter_dot + g.value * polter_ddot;
  real_t radial = REAL_C(1.) / equation_transverse_distance(geometry, job->today - eta);
  real_t inverse = geometry == 0. ? radial : equation_radial_inverse(geometry, job->today - eta);
  const real_t polarization = REAL_C(15.) / 8.;
  out->temperature = (shear * gas->transmission + polarization * weighted / k) * radial * radial / mode->scalar_k;
  out->electric = polarization / (k * mode->scalar_k) *
                  (curvature + 4. * inverse * slope - (k * k - 6. * inverse * inverse) * weighted);
  out->magnetic = 2. * polarization / k * (mode->q / mode->scalar_k) * (2. * inverse * weighted + slope);
}

/** In CAMB derivst packs each momentum row starting at ell=2,
 * whereas Nu_pi samples the stress at intervals of lmaxnut+1. Keep that
 * read stride separate from the packed evolution stride lmaxnut-1.
 * Independently chosen accuracy boosts can put a sample past the end
 * of this species. Unstored moments contribute zero, never data from
 * another species or from the photon hierarchy.
 * @param job Shared background, sampling grids and hierarchy sizes.
 * @param species Start of the species' packed multipoles.
 * @param bin Momentum bin index.
 * @return Quadrupole selected for the stress integral, or zero outside the stored species.
 */
static real_t tensor_stress_moment(const struct spin_job* job, const real_t* species, size_t bin) {
  size_t stress_stride = job->neutrino_count + first_tensor_ell;
  size_t index = bin * stress_stride;
  return index < job->bins * job->neutrino_count ? species[index] : 0.;
}

/** Evaluate tensor metric, radiation and massive-neutrino derivatives and optional sources.
 * @param mode Physical and radial wavenumbers and active hierarchy.
 * @param at Background and gas evaluated at this epoch.
 * @param eta Conformal time in Mpc.
 * @param y Packed metric and species multipoles.
 * @param dy Conformal-time derivatives in hierarchy order.
 * @param out Optional temperature, E and B sources.
 * @return Zero on success and nonzero on failure.
 */
static int tensor_step(const struct mode* mode, const struct epoch* at, real_t eta, const real_t* y, real_t* dy,
                       camb_sampled_transfer_t* out) {
  const struct spin_job* job = mode->job;
  const cmb_history_t* history = job->history;
  camb_tensor_background_t bg = {.conformal_hubble = at->hubble,
                                 .opacity = at->gas.opacity,
                                 .photon_density = at->photons,
                                 .massless_density = job->massless_per_photon * at->photons};
  camb_hierarchy_mode_t wave = {.k = mode->k,
                                .curvature = history->spatial_curvature,
                                .radial_inverse = equation_radial_inverse(history->spatial_curvature, eta)};
  camb_tensor_metric_t metric = {y[tensor_amplitude], y[tensor_shear]}, metric_dot;
  for (unsigned i = 0; i < history->neutrino_count; ++i) {
    if (!job->massive_offset[i]) continue;
    const cmb_massive_state_t* group = history->neutrinos + i;
    const real_t* species = y + job->massive_offset[i];
    real_t shear = 0.;
    for (size_t j = 0; j < job->bins; ++j) {
      size_t offset = job->massive_offset[i] + j * job->neutrino_count;
      real_t v = equation_neutrino_speed(at->a, group->mass_ratio, job->nodes[j].q);
      shear += v * job->nodes[j].weight * tensor_stress_moment(job, species, j);
      if (camb_tensor_neutrino_rhs(&wave, v, metric.shear, y + offset, job->neutrino_count, dy + offset)) return 1;
    }
    bg.massive_shear += shear * group->weight * history->massive_per_photon * at->photons;
  }
  const camb_tensor_hierarchy_t hierarchy = {y + job->temperature, y + job->electric,    y + job->magnetic,
                                             y + tensor_neutrinos, job->intensity_count, job->polarization_count,
                                             job->neutrino_count};
  const camb_tensor_derivatives_t dot = {dy + job->temperature, dy + job->electric, dy + job->magnetic,
                                         dy + tensor_neutrinos};
  camb_tensor_source_t source;
  if (camb_tensor_rhs(&wave, &bg, &metric, &hierarchy, mode->tight, &metric_dot, &dot, &source)) return 1;
  dy[tensor_amplitude] = metric_dot.metric;
  dy[tensor_shear] = metric_dot.shear;
  if (out) tensor_output(mode, at, eta, y, dy, source.polter, out);
  return 0;
}

/** Evaluate the compensated vector mode and any requested line-of-sight sources.
 * @param mode Physical and radial wavenumbers and active hierarchy.
 * @param at Background and gas evaluated at this epoch.
 * @param eta Conformal time in Mpc.
 * @param y Packed metric and species multipoles.
 * @param dy Conformal-time derivatives in hierarchy order.
 * @param out Optional temperature, E and B sources.
 * @return Zero on success and nonzero on failure.
 */
static int vector_step(const struct mode* mode, const struct epoch* at, real_t eta, const real_t* y, real_t* dy,
                       camb_sampled_transfer_t* out) {
  const struct spin_job* job = mode->job;
  real_t neutrinos = job->massless_per_photon * at->photons;
  const camb_vector_background_t bg = {
      .conformal_hubble = at->hubble,
      .opacity = at->gas.opacity,
      .baryon_density = GRAVITATIONAL_DENSITY_FACTOR_MPC_INV2 * job->cosmology->omega_b / at->a,
      .photon_density = at->photons,
      .massless_density = neutrinos,
      .total_pressure = (at->photons + neutrinos) / 3. -
                        GRAVITATIONAL_DENSITY_FACTOR_MPC_INV2 * at->a * at->a * job->history->summary.omega_lambda};
  const camb_vector_hierarchy_t hierarchy = {y + job->temperature, y + job->electric,    y + job->magnetic,
                                             y + vector_neutrinos, job->intensity_count, job->polarization_count,
                                             job->neutrino_count};
  const camb_vector_derivatives_t dot = {dy + job->temperature, dy + job->electric, dy + job->magnetic,
                                         dy + vector_neutrinos};
  camb_vector_matter_t matter = {y[vector_shear], y[baryon_velocity], y[photon_flux]}, change;
  camb_vector_source_t source;
  int tight = !equation_vector_free_streaming(mode->k, eta, at->gas.opacity, mode->threshold);
  if (tight) memset(dy + job->temperature, 0, (job->variables - job->temperature) * sizeof *dy);
  if (camb_vector_rhs(mode->k, eta, job->magnetic_stress, &bg, &matter, &hierarchy, tight, &change, &dot, &source))
    return 1;
  dy[vector_shear] = change.shear;
  dy[baryon_velocity] = change.baryon_velocity;
  dy[photon_flux] = change.photon_flux;
  if (out) {
    real_t x = mode->k * (job->today - eta);
    real_t polter_dot = tight ? 0. : equation_polarization_source(dy[job->temperature], dy[job->electric]);
    struct visibility g = visibility_at(&at->gas);
    const real_t polarization = REAL_C(15.) / 2.;
    real_t value = polarization * g.value * source.polter / x;
    real_t slope = polarization * (g.slope * source.polter + g.value * polter_dot) / (mode->k * x);
    out->temperature = 4. * (source.velocity_plus_shear * g.value + at->gas.transmission * change.shear) / x + slope;
    out->electric = 2. * value / x + slope;
    out->magnetic = -value;
  }
  return 0;
}

/** Interpolate the background and dispatch a single tensor or vector evaluation.
 * @param mode Physical and radial wavenumbers and active hierarchy.
 * @param eta Conformal time in Mpc.
 * @param y Packed metric and species multipoles.
 * @param dy Conformal-time derivatives in hierarchy order.
 * @param out Optional temperature, E and B sources.
 * @return Zero on success and nonzero on failure.
 */
static int evaluate(const struct mode* mode, real_t eta, const real_t* y, real_t* dy, camb_sampled_transfer_t* out) {
  struct epoch at;
  if (epoch_at(mode->job, eta, &at)) return 1;
  if (mode->job->grid->mode == CAMB_TENSOR) return tensor_step(mode, &at, eta, y, dy, out);
  return vector_step(mode, &at, eta, y, dy, out);
}

/** Evaluate a DVERK trial without collecting observable sources.
 * @param context Current tensor or vector mode.
 * @param eta Conformal time in Mpc.
 * @param y Packed metric and species multipoles.
 * @param dy Conformal-time derivatives in hierarchy order.
 * @return Zero on success and nonzero on failure.
 */
static int rhs(const void* context, real_t eta, const real_t* y, real_t* dy) {
  return evaluate(context, eta, y, dy, NULL);
}

/** CAMB derivsv sets the photon quadrupoles algebraically at the start
 * of each tight-coupling step. A trial stage may already be on the free
 * side of the transition. It must see the previous step's quadrupoles.
 * @param context Current vector mode.
 * @param eta Conformal time in Mpc.
 * @param y Hierarchy whose tightly coupled moments are projected in place.
 * @return Zero on success and nonzero on failure.
 */
static int vector_constraint(const void* context, real_t eta, real_t* y) {
  const struct mode* mode = context;
  const struct spin_job* job = mode->job;
  cmb_ionization_t gas;
  if (cmb_ionization_at(job->history, eta, &gas)) return 1;
  if (!equation_vector_free_streaming(mode->k, eta, gas.opacity, mode->threshold)) {
    y[job->temperature] =
        CAMB_PHOTON_TIGHT_COUPLING_LEADING * mode->k / gas.opacity * (y[vector_shear] + y[baryon_velocity]);
    y[job->electric] = y[job->temperature] / 4.;
  }
  return 0;
}

/** Evolve one mode over the sampled time axis, splitting the integration at coupling transitions.
 * @param job Shared background, sampling grids and hierarchy sizes.
 * @param q Radial wavenumber in inverse Mpc.
 * @param y Hierarchy workspace for one mode.
 * @param work DVERK stage and derivative workspace.
 * @param row Caller-owned row with one source sample per time knot.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int evolve(const struct spin_job* job, real_t q, real_t* y, real_t* work, camb_sampled_transfer_t* row) {
  const camb_axis_t* time = &job->grid->time;
  const cmb_history_t* history = job->history;
  int tensor = job->grid->mode == CAMB_TENSOR;
  real_t curvature = history->spatial_curvature;
  struct spin_job local;
  if (curvature > 0.) {
    local = *job;
    if (closed_layout(&local, q)) return 1;
    job = &local;
  }
  real_t k = equation_cmb_wavenumber(q, curvature, tensor);
  struct mode mode = {.job = job,
                      .k = k,
                      .q = q,
                      .scalar_k = equation_scalar_wavenumber(q, curvature),
                      .tight = tensor,
                      .threshold = equation_spin_tight_ratio(k, job->today)};
  camb_dverk_t solver = {.x = cmb_mode_start(history, q)};
  if (!(solver.x > 0. && solver.x < time->points[1]) || initial_state(&mode, solver.x, y)) return 1;
  size_t capacity = CAMB_DVERK_WORK_ROWS * job->variables;
  real_t release = tensor ? cmb_tight_release(history, k / mode.threshold) : REAL_MAX;
  memset(row, 0, time->count * sizeof *row);
  for (size_t j = 1; j + 1 < time->count; ++j) {
    real_t eta = time->points[j];
    if (q * eta > job->grid->source_cutoff) break;
    if (!real_isfinite(release)) return 1;
    if (mode.tight && eta > release) {
      if (release > solver.x &&
          camb_dverk_advance(&solver, rhs, &mode, release, job->tolerance, job->temperature, y, work, capacity))
        return 1;
      cmb_ionization_t gas;
      if (cmb_ionization_at(history, solver.x, &gas) || !(gas.opacity > 0.)) return 1;
      y[job->temperature] = CAMB_PHOTON_TIGHT_COUPLING_LEADING * k / gas.opacity * y[tensor_shear];
      y[job->electric] = y[job->temperature] / 4.;
      mode.tight = 0;
    }
    size_t variables = mode.tight ? job->temperature : job->variables;
    if (camb_dverk_constrained(&solver, rhs, tensor ? NULL : vector_constraint, &mode, eta, job->tolerance, variables,
                               y, work, capacity))
      return 1;
    if (q * equation_transverse_distance(curvature, job->today - eta) <= CAMB_GRID_PROJECTION_MINIMUM_PHASE) continue;
    if (evaluate(&mode, eta, y, work, row + j) || !real_isfinite(row[j].temperature) ||
        !real_isfinite(row[j].electric) || !real_isfinite(row[j].magnetic))
      return 1;
  }
  return 0;
}

/** Fill the strided subset of tensor or vector modes assigned to one worker.
 * @param context Shared source job and destination table.
 * @param first First radial wavenumber index.
 * @param stride Distance between successive indices assigned to this worker.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int source_modes(const void* context, size_t first, size_t stride) {
  const struct spin_job* job = context;
  const camb_sampling_t* grid = job->grid;
  real_t* y = malloc((1 + CAMB_DVERK_WORK_ROWS) * job->variables * sizeof *y);
  if (!y) return 1;
  int failed = 0;
  for (size_t i = first; i < grid->source_k.count; i = camb_stage_next(i, stride)) {
    if (camb_cancelled() ||
        evolve(job, grid->source_k.points[i], y, y + job->variables, job->sources + i * grid->time.count)) {
      failed = 1;
      break;
    }
  }
  free(y);
  return failed;
}

/** Validate a spin source request and distribute its independent wavenumbers across workers.
 * @param job Source request receiving the common hierarchy layout.
 * @param wanted Expected tensor or vector mode type.
 * @param workers Requested worker count, with zero selecting serial execution.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int source_table(struct spin_job* job, camb_angular_mode_t wanted, unsigned workers) {
  const cmb_history_t* history = job->history;
  const camb_sampling_t* grid = job->grid;
  if (!job->cosmology || !job->sources || !history || !history->background || history->count < 2 ||
      !history->ionization || history->neutrino_count > CAMB_MAX_NU_STATES || !(history->summary.omega_gamma > 0.) ||
      !camb_source_grid_valid(grid) || grid->mode != wanted || history->spatial_curvature != grid->spatial_curvature ||
      (wanted == CAMB_VECTOR && grid->spatial_curvature != 0.) ||
      grid->source_k.count > SIZE_MAX / grid->time.count / sizeof *job->sources)
    return 1;
  real_t hierarchy = equation_camb_angular_boost(grid->accuracy, job->cosmology->hierarchy_boost);
  if (!(hierarchy >= CAMB_MIN_BOOST && hierarchy <= CAMB_MAX_BOOST)) return 1;
  job->today = history->background[history->count - 1].eta;
  if (grid->time.points[grid->time.count - 1] != job->today) return 1;
  job->tolerance = equation_camb_mode_tolerance(grid->accuracy);
  job->photon_density = GRAVITATIONAL_DENSITY_FACTOR_MPC_INV2 * history->summary.omega_gamma;
  job->massless_per_photon = history->summary.omega_nu_massless / history->summary.omega_gamma;
  if (wanted == CAMB_TENSOR) {
    if (tensor_layout(job)) return 1;
  } else {
    if (history->neutrino_count || history->dynamical_dark_energy || !real_isfinite(job->shear_seed) ||
        !real_isfinite(job->magnetic_stress))
      return 1;
    vector_layout(job);
  }
  photon_offsets(job);
  const char* name = wanted == CAMB_TENSOR ? "Tensor sources" : "Vector sources";
  return camb_parallel_named(name, job, workers, grid->source_k.count, source_modes);
}

int camb_tensor_source_table(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                             const camb_sampling_t* sampling, unsigned workers, camb_sampled_transfer_t* sources) {
  struct spin_job job = {.cosmology = cosmology, .history = history, .grid = sampling, .sources = sources};
  return source_table(&job, CAMB_TENSOR, workers);
}

int camb_vector_source_table(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                             const camb_sampling_t* sampling, real_t shear, real_t stress, unsigned workers,
                             camb_sampled_transfer_t* sources) {
  struct spin_job job = {.cosmology = cosmology,
                         .history = history,
                         .grid = sampling,
                         .sources = sources,
                         .shear_seed = shear,
                         .magnetic_stress = stress};
  return source_table(&job, CAMB_VECTOR, workers);
}
