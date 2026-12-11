#ifndef CAMB_MATTER_H
#define CAMB_MATTER_H

#include <camb/camb_halofit.h>
#include <camb/camb_scalar_evolution.h>
#include <camb/camb_transfer.h>
#include <helpers/real.h>

typedef struct {
  real_t cdm, baryon, photon, massless, massive, total, non_neutrino;
  real_t k2_weyl, newtonian_cdm_velocity, newtonian_baryon_velocity;
  real_t baryon_cdm_velocity;
  real_t total_de; /* All density perturbations divided by matter density. */
} camb_matter_transfer_t;

/* Raw CAMB scalar transfers per unit primordial curvature. Unlike the
 * public CAMB matter table these columns have not been divided by k^2.
 */
int camb_matter_transfer(const cmb_history_t* history, size_t index, real_t k, const camb_scalar_sample_t* sample,
                         camb_matter_transfer_t* out);

/** Raw transfers of a mode sampled inside a history cell. The fraction
 * runs from zero to one in conformal time between index and index+1. */
int camb_matter_transfer_at(const cmb_history_t* history, size_t index, real_t fraction, real_t k,
                            const camb_scalar_sample_t* sample, camb_matter_transfer_t* out);

typedef struct {
  real_t total, gr_total, non_neutrino, gr_non_neutrino;
  real_t density_velocity, gr_density_velocity;
} camb_matter_power_t;

/** Convert one raw transfer pair at k (Mpc^-1) into linear power in Mpc^3.
 * Includes matter, cold matter plus baryons, and density-velocity cross power.
 */
int camb_matter_linear_power(real_t k, const camb_matter_transfer_t* transfer, const transfer_power_t* primordial,
                             camb_matter_power_t* out);

/** Select an unscaled field by its CAMB column number. Coordinates and
 * invalid fields yield NaN. */
real_t camb_transfer_field(const camb_matter_transfer_t* transfer, camb_transfer_field_t field);

/** Smoothed linear covariance for two CAMB columns. Supply count raw modes
 * with k in Mpc^-1, dimensionless initial powers and radius in Mpc. The
 * CAMB transfer grid includes its initial half-step. The nested estimate
 * keeps every other sample and both endpoints. No square root is taken. */
int camb_transfer_covariance(const real_t* k, const camb_matter_transfer_t* transfer, const transfer_power_t* initial,
                             size_t count, camb_transfer_field_t first, camb_transfer_field_t second, real_t radius,
                             camb_matter_amplitude_t* refined, camb_matter_amplitude_t* nested);

/** A logarithmically spaced output grid, k in inverse Mpc. */
typedef struct {
  real_t k_min, log_step, reduced_hubble;
  size_t count;
  camb_transfer_field_t first, second;
} camb_matter_output_grid_t;

/** Regular power-law grid used by CAMB's matter output writer. The spacing
 * is in log(k/h). Set both fields to the requested auto spectrum. */
int camb_matter_output_grid(real_t k_max, real_t reduced_hubble, camb_transfer_field_t field,
                            camb_matter_output_grid_t* grid);

/** Interpolate two raw matter fields at a single epoch. Inputs k (Mpc^-1),
 * transfer and optional nonlinear amplitude ratios have length count.
 * Supply primordial power at the output grid, after interpolation. Write
 * grid->count paired powers in Mpc^3. Discard output on error. */
int camb_interpolate_matter_power(const real_t* k, const camb_matter_transfer_t* transfer,
                                  const camb_matter_amplitude_t* growth, size_t count,
                                  const camb_matter_output_grid_t* grid, const transfer_power_t* primordial,
                                  camb_matter_amplitude_t* out);

/** Evolve a grid once and return raw transfer rows, paired power, or both.
 * The output layout is [epoch_count][k_count]. Provide primordial power
 * when requesting power. Zero workers selects the serial path. */
int camb_matter_grid(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                     const camb_scalar_initial_condition_t* condition, const size_t* epochs, size_t epoch_count,
                     const real_t* k, const transfer_power_t* primordial, size_t k_count, real_t step_scale,
                     unsigned workers, camb_matter_power_t* out, camb_matter_transfer_t* transfers);

/* Paired linear scalar power in Mpc^3. Output is [epoch_count][k_count].
 * Each epoch index selects a history node. k and epoch indices increase.
 * The caller owns the power array and discards it on failure.
 */
int camb_matter_power(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const size_t* epochs,
                      size_t epoch_count, const real_t* k, const transfer_power_t* primordial, size_t k_count,
                      real_t step_scale, camb_matter_power_t* out);

/** Compute matter power for a named or coherent scalar initial condition.
 * The primordial power multiplies the squared combined transfer. A NULL
 * condition selects adiabatic initial conditions. Output follows
 * camb_matter_power.
 */
int camb_matter_power_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                              const camb_scalar_initial_condition_t* condition, const size_t* epochs,
                              size_t epoch_count, const real_t* k, const transfer_power_t* primordial, size_t k_count,
                              real_t step_scale, camb_matter_power_t* out);

/* Finite-band spherical top-hat rms for an auto power in Mpc^3.
 * k is in Mpc^-1, radius in Mpc. Supply at least three increasing nodes.
 * The nested grid retains every other node and both band endpoints.
 */
int camb_sigma_r(const real_t* k, const real_t* power, size_t count, real_t radius, real_t* refined, real_t* nested);

/** Integrate signed cross power through the spherical top-hat.
 * Grid, radius and nested quadrature follow camb_sigma_r; outputs are
 * covariances without a square root.
 */
int camb_tophat_covariance(const real_t* k, const real_t* cross_power, size_t count, real_t radius, real_t* refined,
                           real_t* nested);

/* Estimate the scalar index at the conventional 0.05 Mpc^-1 pivot. */
real_t camb_matter_primordial_index(const real_t* k, const transfer_power_t* power, size_t count);

/* Build sqrt(P_nonlinear/P_linear) for the Weyl source of each model.
 * The arrays are [epoch_count][k_count], matching camb_matter_power.
 */
int camb_matter_lensing_growth(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const size_t* epochs,
                               size_t epoch_count, const real_t* k, size_t k_count, const camb_matter_power_t* linear,
                               camb_halofit_version_t version, real_t scalar_index, camb_hmcode_feedback_t feedback,
                               camb_matter_amplitude_t* out);

/** Apply one Halofit epoch at scale factor a to paired linear matter power.
 * The output contains one amplitude ratio per wavenumber in Mpc^-1.
 */
int camb_matter_halofit_growth_at(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t a,
                                  const real_t* k, size_t count, const camb_matter_power_t* linear,
                                  camb_halofit_version_t version, real_t scalar_index, camb_hmcode_feedback_t feedback,
                                  camb_matter_amplitude_t* out);

/** Project one k mode with separate nonlinear amplitudes for LQC and GR.
 * @param history Shared conformal-time grid.
 * @param ell Lensing multipole, at least two.
 * @param k Physical wavenumber in inverse Mpc.
 * @param last_scattering Conformal time of peak recombination visibility.
 * @param weyl Linear Weyl potential, one sample per history node.
 * @param epochs Strictly increasing indices of nonlinear correction samples.
 * @param growth One pair of positive amplitudes per selected epoch.
 * @param epoch_count Number of correction samples, at least two.
 * @param out Paired dimensionless lensing transfer amplitudes.
 * @return Zero on success, one on failure. On error out is unchanged.
 */
int camb_project_nonlinear_weyl(const cmb_history_t* history, unsigned ell, real_t k, real_t last_scattering,
                                const real_t* weyl, const size_t* epochs, const camb_matter_amplitude_t* growth,
                                size_t epoch_count, camb_matter_amplitude_t* out);

/**
 * Project multiple multipoles for one k, reusing the rescaled Weyl histories.
 * Arguments follow camb_project_nonlinear_weyl. Each output is at j*stride.
 * Discard output rows on error.
 */
int camb_project_nonlinear_weyl_grid(const cmb_history_t* history, const int* ells, size_t ell_count, real_t k,
                                     real_t last_scattering, const real_t* weyl, const size_t* epochs,
                                     const camb_matter_amplitude_t* growth, size_t epoch_count,
                                     camb_matter_amplitude_t* out, size_t stride);

#endif
