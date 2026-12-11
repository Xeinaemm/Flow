/* Matter transfer and variance conventions from CAMB results.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_flat_projection.h>
#include <camb/camb_hmcode.h>
#include <camb/camb_initial_power.h>
#include <camb/camb_integrator.h>
#include <camb/camb_matter.h>
#include <camb/camb_parallel.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>

int camb_matter_transfer(const cmb_history_t* history, size_t index, real_t k, const camb_scalar_sample_t* sample,
                         camb_matter_transfer_t* out) {
  return camb_matter_transfer_at(history, index, 0., k, sample, out);
}

int camb_matter_transfer_at(const cmb_history_t* history, size_t index, real_t fraction, real_t k,
                            const camb_scalar_sample_t* sample, camb_matter_transfer_t* out) {
  const late_point_t* point;
  late_point_t between;
  real_t ordinary, contrast, massive_density, massive_perturbation = 0.;
  real_t velocity_scale;
  camb_matter_transfer_t result;

  if (!history || !history->background || index >= history->count || !sample || !out || !real_isfinite(k) || k <= 0. ||
      !(history->summary.omega_gamma > 0.))
    return 1;
  if (!(fraction >= 0. && fraction <= 1.) || (fraction && index + 1 >= history->count)) return 1;
  point = history->background + index;
  if (fraction == 1.)
    ++point;
  else if (fraction) {
    camb_expansion_t expansion = camb_expansion_at(point, fraction);
    real_t scale = expansion.ratio;
    real_t matter = scale * scale * scale;
    cmb_massive_thermal_t massive = cmb_massive_background(history, expansion.a, NULL);
    real_t relative = history->summary.omega_nu_massless / history->summary.omega_gamma +
                      history->massive_per_photon * massive.density;
    between = (late_point_t){.conformal_hubble = expansion.conformal_hubble,
                             .rho_c = point->rho_c * matter,
                             .rho_b = point->rho_b * matter,
                             .rho_gamma = point->rho_gamma * matter * scale};
    between.rho_nu = between.rho_gamma * relative;
    point = &between;
  }
  ordinary = point->rho_b + point->rho_c;
  if (!(ordinary > 0.) || !(point->conformal_hubble > 0.)) return 1;
  contrast = point->rho_c * sample->matter.cdm_contrast + point->rho_b * sample->matter.baryon_contrast;
  massive_density = 0.;
  if (history->summary.omega_nu_massive_today > 0.) {
    real_t massless = point->rho_gamma * history->summary.omega_nu_massless / history->summary.omega_gamma;
    real_t relativistic_massive = point->rho_gamma * history->massive_per_photon;

    massive_density = point->rho_nu - massless;
    if (!(massive_density > 0.) || !(relativistic_massive > 0.)) return 1;
    massive_perturbation = relativistic_massive * sample->massive.density;
  }
  const real_t k2_weyl = k * k * sample->weyl;
  velocity_scale = -k / point->conformal_hubble;
  result = (camb_matter_transfer_t){
      .cdm = sample->matter.cdm_contrast,
      .baryon = sample->matter.baryon_contrast,
      .photon = sample->photon[0],
      .massless = sample->massless[0],
      .massive = massive_density > 0. ? massive_perturbation / massive_density : 0.,
      .total = (contrast + massive_perturbation) / (ordinary + massive_density),
      .non_neutrino = contrast / ordinary,
      .total_de = sample->total_density_perturbation / (ordinary + massive_density),
      .k2_weyl = k2_weyl,
      .k2_psi_n = equation_newtonian_psi(k2_weyl, sample->anisotropic_stress),
      .k2_phi_n = equation_newtonian_phi(k2_weyl, sample->anisotropic_stress),
      .newtonian_cdm_velocity = velocity_scale * sample->metric.shear,
      .newtonian_baryon_velocity = velocity_scale * (sample->metric.shear + sample->matter.baryon_velocity),
      .baryon_cdm_velocity = sample->matter.baryon_velocity,
  };
  if (!real_isfinite(result.cdm) || !real_isfinite(result.baryon) || !real_isfinite(result.photon) ||
      !real_isfinite(result.massless) || !real_isfinite(result.massive) || !real_isfinite(result.total) ||
      !real_isfinite(result.non_neutrino) || !real_isfinite(result.total_de) || !real_isfinite(result.k2_weyl) ||
      !real_isfinite(result.k2_psi_n) || !real_isfinite(result.k2_phi_n) ||
      !real_isfinite(result.newtonian_cdm_velocity) || !real_isfinite(result.newtonian_baryon_velocity) ||
      !real_isfinite(result.baryon_cdm_velocity))
    return 1;
  *out = result;
  return 0;
}

/* Compute paired linear scalar matter power in Mpc^3 for adiabatic initial conditions.
 * Output layout is [epoch_count][k_count]; discard on failure.
 */
int camb_matter_power(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const size_t* epochs,
                      size_t epoch_count, const real_t* k, const transfer_power_t* primordial, size_t k_count,
                      real_t step_scale, camb_matter_power_t* out) {
  return camb_matter_power_initial(cosmology, history, NULL, epochs, epoch_count, k, primordial, k_count, step_scale,
                                   out);
}

int camb_matter_linear_power(real_t k, const camb_matter_transfer_t* transfer, const transfer_power_t* primordial,
                             camb_matter_power_t* out) {
  if (!transfer || !primordial || !out || !(k > 0.) || !real_isfinite(k) || !(primordial->scalar >= 0.) ||
      !(primordial->gr_scalar >= 0.))
    return 1;
  real_t total = equation_matter_cross_factor(k, transfer->total, transfer->total);
  real_t ordinary = equation_matter_cross_factor(k, transfer->non_neutrino, transfer->non_neutrino);
  real_t cross = equation_matter_cross_factor(k, transfer->total, transfer->newtonian_cdm_velocity);
  real_t initial = primordial->scalar, gr = primordial->gr_scalar;
  camb_matter_power_t power = {total * initial, total * gr,      ordinary * initial,
                               ordinary * gr,   cross * initial, cross * gr};
  if (!real_isfinite(power.total) || !real_isfinite(power.gr_total) || !real_isfinite(power.non_neutrino) ||
      !real_isfinite(power.gr_non_neutrino) || !real_isfinite(power.density_velocity) ||
      !real_isfinite(power.gr_density_velocity))
    return 1;
  *out = power;
  return 0;
}

/** Shared read-only parameters and output pointers for parallel mode evolution. */
struct matter_job {
  const cmb_cosmology_t* cosmology;
  const cmb_history_t* history;
  const camb_scalar_initial_condition_t* condition;
  const size_t* epochs;
  const real_t* k;
  const transfer_power_t* primordial;
  size_t epoch_count, k_count;
  real_t step_scale;
  camb_matter_power_t* power;
  camb_matter_transfer_t* transfers;
};

/** Evolve assigned wavenumbers and populate requested transfer and power rows.
 * @param context Pointer to struct matter_job.
 * @param first First wavenumber index assigned to this worker.
 * @param stride Stride between assigned wavenumber indices.
 * @return Zero on success, one on error or cancellation. */
static int matter_modes(const void* context, size_t first, size_t stride) {
  const struct matter_job* job = context;
  camb_scalar_sample_t* samples = calloc(job->epoch_count, sizeof *samples);
  if (!samples) return 1;
  int rc = 1;
  for (size_t i = first; i < job->k_count; i = camb_stage_next(i, stride)) {
    if (camb_cancelled()) goto out_free;
    real_t k = job->k[i];
    if (camb_scalar_evolve_epochs(job->cosmology, job->history, k, job->condition, job->step_scale, job->epochs,
                                  job->epoch_count, samples))
      goto out_free;
    for (size_t j = 0; j < job->epoch_count; ++j) {
      size_t epoch = job->epochs[j], index = j * job->k_count + i;
      camb_matter_transfer_t t;
      if (camb_matter_transfer(job->history, epoch, k, samples + j, &t)) goto out_free;
      if (job->transfers) job->transfers[index] = t;
      if (job->power && camb_matter_linear_power(k, &t, job->primordial + i, job->power + index)) goto out_free;
    }
  }
  rc = 0;
out_free:
  free(samples);
  return rc;
}

int camb_matter_grid(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                     const camb_scalar_initial_condition_t* condition, const size_t* epochs, size_t epoch_count,
                     const real_t* k, const transfer_power_t* primordial, size_t k_count, real_t step_scale,
                     unsigned workers, camb_matter_power_t* out, camb_matter_transfer_t* transfers) {
  if (!cosmology || !history || !history->background || !history->thermo || history->count < 2 ||
      history->count > BACKGROUND_MAX_NODES || !epochs || !epoch_count || epoch_count > history->count || !k ||
      !k_count || (!out && !transfers) || (out && (!primordial || epoch_count > SIZE_MAX / k_count / sizeof *out)) ||
      (transfers && epoch_count > SIZE_MAX / k_count / sizeof *transfers) || !(step_scale > 0. && step_scale <= 1.))
    return 1;
  for (size_t j = 0; j < epoch_count; ++j)
    if (epochs[j] >= history->count || (j && epochs[j] <= epochs[j - 1])) return 1;
  for (size_t i = 0; i < k_count; ++i) {
    if (!real_isfinite(k[i]) || k[i] <= 0. || (i && k[i] <= k[i - 1])) return 1;
    if (out && (!real_isfinite(primordial[i].scalar) || primordial[i].scalar < 0. ||
                !real_isfinite(primordial[i].gr_scalar) || primordial[i].gr_scalar < 0.))
      return 1;
  }
  const struct matter_job job = {cosmology,   history, condition,  epochs, k,        primordial,
                                 epoch_count, k_count, step_scale, out,    transfers};
  return camb_parallel_named("Matter modes", &job, workers, k_count, matter_modes);
}

int camb_matter_power_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                              const camb_scalar_initial_condition_t* condition, const size_t* epochs,
                              size_t epoch_count, const real_t* k, const transfer_power_t* primordial, size_t k_count,
                              real_t step_scale, camb_matter_power_t* out) {
  return camb_matter_grid(cosmology, history, condition, epochs, epoch_count, k, primordial, k_count, step_scale, 1,
                          out, NULL);
}

/** Locate CAMB's last-scattering epoch at recombination optical depth one.
 * @param history Cosmology history with optional recombination_z_star and thermo table.
 * @return Scale factor at optical depth one, or zero if unavailable. */
static real_t recombination_scale_factor(const cmb_history_t* history) {
  if (history->recombination_z_star > 0.) return equation_scale_factor(history->recombination_z_star);
  if (!history->thermo) return 0.;
  real_t target = 1. + history->reionization_excess_tau;
  for (size_t i = 1; i < history->count; ++i) {
    real_t left = history->thermo[i - 1].tau;
    real_t right = history->thermo[i].tau;
    if (left > target && right <= target) {
      real_t fraction = (left - target) / (left - right);
      real_t a = history->background[i - 1].a;
      return a + fraction * (history->background[i].a - a);
    }
  }
  return 0.;
}

real_t camb_matter_primordial_index(const real_t* k, const transfer_power_t* power, size_t count) {
  const real_t pivot = PLANCK_PIVOT_MPC;
  if (!k || !power || count < 2) return NAN;
  size_t right = 1;
  while (right + 1 < count && k[right] < pivot) ++right;
  real_t left_power = power[right - 1].gr_scalar;
  real_t right_power = power[right].gr_scalar;
  if (!(left_power > 0.) || !(right_power > 0.)) return NAN;
  return 1. + (real_log(right_power) - real_log(left_power)) / (real_log(k[right]) - real_log(k[right - 1]));
}

/** Convert the linear spectra to HMcode units and evaluate nonlinear ratios for one epoch.
 * @param fit Halofit/HMcode cosmology at the target epoch.
 * @param cosmology Background cosmological parameters.
 * @param scalar_index Primordial scalar spectral index n_s.
 * @param minimum_k Lower physical mode bound in h Mpc^-1.
 * @param k Wavenumbers in Mpc^-1.
 * @param linear Paired linear matter power rows at this epoch.
 * @param count Number of wavenumbers.
 * @param gr Nonzero to evaluate the GR column, zero for LQC.
 * @param scratch Workspace of at least 3 * count elements; ratios written at scratch + 2 * count.
 * @return Zero on success, one on failure. */
static int matter_hmcode(const camb_halofit_cosmology_t* fit, const cmb_cosmology_t* cosmology, real_t scalar_index,
                         real_t minimum_k, const real_t* k, const camb_matter_power_t* linear, size_t count, int gr,
                         real_t* scratch) {
  static const camb_hmcode_variant_t variants[] = {CAMB_HMCODE_VANILLA, CAMB_HMCODE_2015, CAMB_HMCODE_2016,
                                                   CAMB_HMCODE_2020, CAMB_HMCODE_FEEDBACK};
  real_t h = fit->h, measure = h * h * h;
  real_t *kh = scratch, *total = scratch + count;
  camb_power_table_t *total_table, *cold_table;
  unsigned species = cmb_massive_species(cosmology);
  int rc;

  for (size_t i = 0; i < count; ++i) {
    kh[i] = k[i] / h;
    total[i] = measure * (gr ? linear[i].gr_total : linear[i].total);
  }

  /* CAMB continues log P with the outer secant. A short user-supplied
   * band may end on a slope >= -1, for which the displacement integral
   * diverges. Only in that case use the matched CDM continuation. */
  size_t end = count - 1;
  int divergent = total[end] * kh[end] >= total[end - 1] * kh[end - 1];
  camb_power_table_t* input = divergent ? camb_hmcode_power_table_create(kh, total, count, scalar_index, 0.)
                                        : camb_log_power_table_create(kh, total, count);
  rc = camb_hmcode_rebin(fit, species, cosmology->temperature, input, minimum_k, &total_table, &cold_table);
  camb_power_table_free(input);
  if (rc) return 1;
  rc = camb_hmcode_ratios(fit, variants[fit->version - CAMB_HALOFIT_VANILLA],
                          cosmology->omega_b / (fit->omega_m0 * h * h), cosmology->temperature, scalar_index,
                          total_table, cold_table, kh, count, scratch + 2 * count);
  camb_power_table_free(cold_table);
  camb_power_table_free(total_table);
  return rc;
}

/** Evaluate sqrt(P_nonlinear / P_linear) for either selected epochs or a single scale factor.
 * @param cosmology Cosmological parameters.
 * @param history Background history.
 * @param epochs Strictly increasing node indices, or NULL to evaluate at a.
 * @param epoch_count Number of epochs (must be 1 when epochs is NULL).
 * @param a Target scale factor in (0, 1] used when epochs is NULL.
 * @param k Wavenumbers in Mpc^-1 (length k_count >= 2).
 * @param k_count Number of wavenumbers.
 * @param linear Paired linear power [epoch_count][k_count].
 * @param version Halofit or HMcode model version.
 * @param scalar_index Primordial scalar spectral index n_s.
 * @param feedback HMcode feedback parameters.
 * @param out Output nonlinear amplitude ratios [epoch_count][k_count].
 * @return Zero on success, one on failure. */
static int matter_halofit_growth(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const size_t* epochs,
                                 size_t epoch_count, real_t a, const real_t* k, size_t k_count,
                                 const camb_matter_power_t* linear, camb_halofit_version_t version, real_t scalar_index,
                                 camb_hmcode_feedback_t feedback, camb_matter_amplitude_t* out) {
  camb_halofit_cosmology_t fit = {.w = -1., .version = version, .feedback = feedback};
  real_t h2, matter, *power;
  int rc = 1;
  int hmcode = version >= CAMB_HALOFIT_VANILLA;
  size_t columns = hmcode ? 3 : 2;

  if (!cosmology || !history || !history->background || (!epochs && (!(a > 0. && a <= 1.) || epoch_count != 1)) ||
      !epoch_count || epoch_count > history->count || !k || k_count < 2 || !linear || !out ||
      version > CAMB_HALOFIT_MEAD2020_FEEDBACK || k_count > SIZE_MAX / columns / sizeof *power ||
      epoch_count > SIZE_MAX / k_count / sizeof *linear)
    return 1;
  fit.h = equation_reduced_hubble(cosmology->hubble);
  h2 = fit.h * fit.h;
  matter = cosmology->omega_b + cosmology->omega_c + history->summary.omega_nu_massive_today;
  if (!(h2 > 0.) || !(matter > 0.)) return 1;
  /* The open scalar spectrum is supported only for k^2 + K >= 0. */
  real_t minimum_k = history->spatial_curvature < 0. ? real_sqrt(-history->spatial_curvature) / fit.h : 0.;
  fit.omega_m0 = matter / h2;
  fit.omega_de0 = history->summary.omega_lambda / h2;
  if (history->dynamical_dark_energy) {
    fit.w = history->dark_energy.w0;
    fit.wa = history->dark_energy.wa;
  }
  fit.neutrino_fraction = history->summary.omega_nu_massive_today / matter;
  for (size_t j = 0; j < epoch_count; ++j)
    if (epochs && (epochs[j] >= history->count || (j && epochs[j] <= epochs[j - 1]))) return 1;

  int casarini = version == CAMB_HALOFIT_CASARINI && fit.wa != 0.;
  real_t last_scattering_a = casarini ? recombination_scale_factor(history) : 0.;
  real_t radiation = (history->summary.omega_gamma + history->summary.omega_nu_massless) / h2;
  if (version == CAMB_HALOFIT_CASARINI) fit.version = CAMB_HALOFIT_TAKAHASHI;
  power = malloc(columns * k_count * sizeof *power);
  if (!power) return 1;
  for (size_t j = 0; j < epoch_count; ++j) {
    fit.a = epochs ? history->background[epochs[j]].a : a;
    camb_halofit_cosmology_t epoch_fit = fit;
    if (casarini) {
      if (camb_casarini_equivalent_w(&fit, radiation, last_scattering_a, &epoch_fit.w)) goto out_free;
      epoch_fit.wa = 0.;
    }
    const camb_matter_power_t* epoch_power = linear + j * k_count;
    int identical = 1;
    for (size_t i = 0; i < k_count; ++i) {
      const camb_matter_power_t* row = epoch_power + i;
      if (row->total != row->gr_total) {
        identical = 0;
        break;
      }
    }
    for (int gr = 0; gr < (identical ? 1 : 2); ++gr) {
      if (hmcode) {
        if (matter_hmcode(&epoch_fit, cosmology, scalar_index, minimum_k, k, epoch_power, k_count, gr, power))
          goto out_free;
      } else {
        camb_halofit_scale_t scale;
        for (size_t i = 0; i < k_count; ++i) {
          const camb_matter_power_t* row = epoch_power + i;
          power[i] = gr ? row->gr_total : row->total;
        }
        if (camb_halofit(&epoch_fit, k, power, k_count, power + k_count, &scale)) goto out_free;
      }
      for (size_t i = 0; i < k_count; ++i) {
        camb_matter_amplitude_t* row = out + j * k_count + i;
        real_t ratio = hmcode ? power[2 * k_count + i] : real_sqrt(power[k_count + i]) / real_sqrt(power[i]);
        if (!(ratio > 0.) || !real_isfinite(ratio)) goto out_free;
        if (!gr) row->lqc = ratio;
        if (gr || identical) row->gr = ratio;
      }
    }
  }
  rc = 0;
out_free:
  free(power);
  return rc;
}

int camb_matter_lensing_growth(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const size_t* epochs,
                               size_t epoch_count, const real_t* k, size_t k_count, const camb_matter_power_t* linear,
                               camb_halofit_version_t version, real_t scalar_index, camb_hmcode_feedback_t feedback,
                               camb_matter_amplitude_t* out) {
  return matter_halofit_growth(cosmology, history, epochs, epoch_count, 0., k, k_count, linear, version, scalar_index,
                               feedback, out);
}

int camb_matter_halofit_growth_at(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t a,
                                  const real_t* k, size_t count, const camb_matter_power_t* linear,
                                  camb_halofit_version_t version, real_t scalar_index, camb_hmcode_feedback_t feedback,
                                  camb_matter_amplitude_t* out) {
  return matter_halofit_growth(cosmology, history, NULL, 1, a, k, count, linear, version, scalar_index, feedback, out);
}

int camb_project_nonlinear_weyl_grid(const cmb_history_t* history, const int* ells, size_t ell_count, real_t k,
                                     real_t last_scattering, const real_t* weyl, const size_t* epochs,
                                     const camb_matter_amplitude_t* growth, size_t epoch_count,
                                     camb_matter_amplitude_t* out, size_t stride) {
  real_t *values, *scaling, *scaled_weyl;
  real_t curvature, q, nu = 0.;

  int rc = 1, identical = 1;

  if (!history || !history->background || !weyl || !epochs || !growth || !out || !ells || !ell_count || !stride ||
      ell_count - 1 > (SIZE_MAX / sizeof *out - 1) / stride || epoch_count < 2 || epoch_count > history->count ||
      history->count > BACKGROUND_MAX_NODES || !(k > 0.) || !real_isfinite(k))
    return 1;
  curvature = history->spatial_curvature;
  if (!real_isfinite(curvature)) return 1;
  q = equation_cmb_radial_mode(k, curvature, 0, &nu);
  if (!real_isfinite(q)) return 1;
  for (size_t j = 0; j < epoch_count; ++j) {
    if (epochs[j] >= history->count || (j && epochs[j] <= epochs[j - 1]) || !(growth[j].lqc > 0.) ||
        !(growth[j].gr > 0.))
      return 1;
    identical &= growth[j].lqc == growth[j].gr;
  }
  /* For a few orders the per-ell recurrence is cheaper and retains the
   * single-transfer summation order. */
  int flat_band = curvature == 0. && ell_count >= 8 && ell_count < ANGULAR_GRID_MAX_ELL;
  for (size_t j = 0; j < ell_count; ++j) {
    if (ells[j] < 2 || ells[j] > ANGULAR_GRID_MAX_ELL) return 1;
    flat_band &= (size_t)ells[j] == j + 2;
  }
  values = malloc((2 * epoch_count + history->count) * sizeof *values);
  if (!values) return 1;
  scaling = values + epoch_count;
  scaled_weyl = scaling + epoch_count;
  for (size_t j = 0; j < epoch_count; ++j) values[j] = history->background[epochs[j]].eta;
  for (int gr = 0; gr < (identical ? 1 : 2); ++gr) {
    camb_power_table_t* spline;
    int failed = 0;

    for (size_t j = 0; j < epoch_count; ++j) scaling[j] = gr ? growth[j].gr : growth[j].lqc;
    spline = camb_power_table_create(values, scaling, epoch_count, 0);
    if (!spline) goto out_free;
    for (size_t i = 0; i < history->count; ++i) {
      real_t factor = 1.;
      /* CAMB leaves the source linear before the first * transfer time. */
      if (i >= epochs[0] && (camb_power_table_value(spline, history->background[i].eta, &factor) || !(factor > 0.))) {
        failed = 1;
        break;
      }
      scaled_weyl[i] = factor * weyl[i];
    }
    camb_power_table_free(spline);
    if (failed) goto out_free;
    if (flat_band) {
      if (camb_project_flat_band(history, k, NULL, NULL, scaled_weyl, last_scattering, ells[ell_count - 1], NULL, out,
                                 stride, gr))
        goto out_free;
      if (identical)
        for (size_t j = 0; j < ell_count; ++j) out[j * stride].gr = out[j * stride].lqc;
      continue;
    }
    for (size_t j = 0; j < ell_count; ++j) {
      camb_matter_amplitude_t* row = out + j * stride;
      if (curvature > 0. && nu <= ells[j]) {
        *row = (camb_matter_amplitude_t){0};
        continue;
      }
      if (cmb_lensing_transfer_curved((unsigned)ells[j], q, curvature, history, last_scattering, scaled_weyl,
                                      history->count, gr ? &row->gr : &row->lqc))
        goto out_free;
      if (identical) row->gr = row->lqc;
    }
  }
  rc = 0;
out_free:
  free(values);
  return rc;
}

int camb_project_nonlinear_weyl(const cmb_history_t* history, unsigned ell, real_t k, real_t last_scattering,
                                const real_t* weyl, const size_t* epochs, const camb_matter_amplitude_t* growth,
                                size_t epoch_count, camb_matter_amplitude_t* out) {
  if (ell > INT_MAX) return 1;
  int multipole = (int)ell;
  camb_matter_amplitude_t projected;
  if (!out || camb_project_nonlinear_weyl_grid(history, &multipole, 1, k, last_scattering, weyl, epochs, growth,
                                               epoch_count, &projected, 1))
    return 1;
  *out = projected;
  return 0;
}

/** Running trapezoidal sum in log(k) with identical weights for full and nested grids. */
struct band_sum {
  real_t integral, previous, log_previous;
};

/** Accumulate one trapezoidal segment in log(k) into sum.
 * @param sum Running accumulator.
 * @param log_k Natural logarithm of the new wavenumber.
 * @param value Integrand value at log_k. */
static void add_trapezoid(struct band_sum* sum, real_t log_k, real_t value) {
  sum->integral += (sum->previous + value) * (log_k - sum->log_previous) / 2.;
  sum->previous = value;
  sum->log_previous = log_k;
}

int camb_transfer_covariance(const real_t* k, const camb_matter_transfer_t* transfer, const transfer_power_t* initial,
                             size_t count, camb_transfer_field_t first, camb_transfer_field_t second, real_t radius,
                             camb_matter_amplitude_t* refined, camb_matter_amplitude_t* nested) {
  /* Transfer_Get_SigmaR starts with zero power half a log unit below
   * the first sample. The independent finite-band integrator starts at k[0]. */
  const real_t initial_log_step = REAL_C(.5);
  if (!k || !transfer || !initial || count < 2 || !refined || !nested || refined == nested || !(radius > 0.) ||
      !real_isfinite(radius))
    return 1;

  struct band_sum full[2] = {0}, coarse[2] = {0};
  for (size_t i = 0; i < count; ++i) {
    real_t x = k[i] * radius;
    if (!(x > 0.) || !real_isfinite(x) || (i && k[i] <= k[i - 1]) || !(initial[i].scalar >= 0.) ||
        !(initial[i].gr_scalar >= 0.))
      return 1;
    real_t window = equation_tophat_window(x);
    real_t a = camb_transfer_field(transfer + i, first);
    real_t b = camb_transfer_field(transfer + i, second);
    real_t factor = (window * a) * (window * b);
    real_t log_k = real_log(k[i]);
    real_t value[] = {factor * initial[i].scalar, factor * initial[i].gr_scalar};
    for (size_t j = 0; j < 2; ++j) {
      if (!i) full[j].log_previous = coarse[j].log_previous = log_k - initial_log_step;
      add_trapezoid(full + j, log_k, value[j]);
      if (!(i % 2) || i == count - 1) add_trapezoid(coarse + j, log_k, value[j]);
    }
  }
  for (size_t j = 0; j < 2; ++j)
    if (!real_isfinite(full[j].integral) || !real_isfinite(coarse[j].integral)) return 1;
  *refined = (camb_matter_amplitude_t){full[0].integral, full[1].integral};
  *nested = (camb_matter_amplitude_t){coarse[0].integral, coarse[1].integral};
  return 0;
}

/** Integrate a finite-band spherical top-hat variance or cross-covariance in log(k).
 * @param k Strictly increasing positive wavenumbers in Mpc^-1.
 * @param power Power spectrum values in Mpc^3 (nonnegative if auto_power is nonzero).
 * @param count Number of nodes, at least three.
 * @param auto_power Nonzero to reject negative spectrum values.
 * @param radius Positive top-hat radius in Mpc.
 * @param refined Output full-grid integral; must not alias nested.
 * @param nested Output nested-grid integral; must not alias refined.
 * @return Zero on success, one on invalid input or nonfinite result. */
static int tophat_integral(const real_t* k, const real_t* power, size_t count, int auto_power, real_t radius,
                           real_t* refined, real_t* nested) {
  struct band_sum full = {0}, coarse = {0};

  if (!k || !power || count < 3 || !real_isfinite(radius) || radius <= 0. || !refined || !nested || refined == nested)
    return 1;
  for (size_t i = 0; i < count; ++i) {
    real_t x = k[i] * radius, w, value, log_k;

    if (!real_isfinite(k[i]) || k[i] <= 0. || !real_isfinite(x) || (i && k[i] <= k[i - 1]) ||
        !real_isfinite(power[i]) || (auto_power && power[i] < 0.))
      return 1;
    w = equation_tophat_window(x);
    value = ((power[i] * k[i]) * (k[i] * w) * (k[i] * w)) / MATH_TWO_PI_SQUARED;
    log_k = real_log(k[i]);
    if (!i) full.log_previous = coarse.log_previous = log_k;
    add_trapezoid(&full, log_k, value);
    if (!(i % 2) || i == count - 1) add_trapezoid(&coarse, log_k, value);
  }
  if (!real_isfinite(full.integral) || !real_isfinite(coarse.integral)) return 1;
  *refined = full.integral;
  *nested = coarse.integral;
  return 0;
}

int camb_tophat_covariance(const real_t* k, const real_t* cross_power, size_t count, real_t radius, real_t* refined,
                           real_t* nested) {
  return tophat_integral(k, cross_power, count, 0, radius, refined, nested);
}

int camb_sigma_r(const real_t* k, const real_t* power, size_t count, real_t radius, real_t* refined, real_t* nested) {
  if (tophat_integral(k, power, count, 1, radius, refined, nested)) return 1;
  *refined = real_sqrt(*refined);
  *nested = real_sqrt(*nested);
  return 0;
}
