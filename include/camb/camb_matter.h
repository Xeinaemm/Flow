#ifndef CAMB_MATTER_H
#define CAMB_MATTER_H

#include <camb/camb_halofit.h>
#include <camb/camb_scalar_evolution.h>

typedef struct {
  double cdm, baryon, photon, massless, massive, total, non_neutrino;
  double k2_weyl, newtonian_cdm_velocity, newtonian_baryon_velocity;
  double baryon_cdm_velocity;
  double total_de; /* All density perturbations divided by matter density. */
} camb_matter_transfer_t;

/* Raw CAMB scalar transfers per unit primordial curvature. Unlike the
 * public CAMB matter table these columns have not been divided by k^2.
 */
int camb_matter_transfer(const cmb_history_t *history, size_t index, double k,
			 const camb_scalar_sample_t *sample,
			 camb_matter_transfer_t *out);

typedef struct {
  double total, gr_total, non_neutrino, gr_non_neutrino;
  double density_velocity, gr_density_velocity;
} camb_matter_power_t;

/** Evolve a grid once and return raw transfer rows, paired power, or both.
 * The output layout is [epoch_count][k_count]. Provide primordial power
 * when requesting power. Zero workers selects the serial path. */
int camb_matter_grid(const cmb_cosmology_t *cosmology,
		     const cmb_history_t *history,
		     const camb_scalar_initial_condition_t *condition,
		     const size_t *epochs, size_t epoch_count, const double *k,
		     const transfer_power_t *primordial, size_t k_count,
		     double step_scale, unsigned workers,
		     camb_matter_power_t *out,
		     camb_matter_transfer_t *transfers);

/* Paired linear scalar power in Mpc^3. Output is [epoch_count][k_count].
 * Each epoch index selects a history node. k and epoch indices increase.
 * The caller owns the power array and discards it on failure.
 */
int camb_matter_power(const cmb_cosmology_t *cosmology,
		      const cmb_history_t *history, const size_t *epochs,
		      size_t epoch_count, const double *k,
		      const transfer_power_t *primordial, size_t k_count,
		      double step_scale, camb_matter_power_t *out);

/** Compute matter power for a named or coherent scalar initial condition.
 * The primordial power multiplies the squared combined transfer. A NULL
 * condition selects adiabatic initial conditions. Output follows
 * camb_matter_power.
 */
int camb_matter_power_initial(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const camb_scalar_initial_condition_t *condition, const size_t *epochs,
    size_t epoch_count, const double *k, const transfer_power_t *primordial,
    size_t k_count, double step_scale, camb_matter_power_t *out);

/* Finite-band spherical top-hat rms for an auto power in Mpc^3.
 * k is in Mpc^-1, radius in Mpc. Supply at least three increasing nodes.
 * The nested grid retains every other node and both band endpoints.
 */
int camb_sigma_r(const double *k, const double *power, size_t count,
		 double radius, double *refined, double *nested);

typedef struct {
  double lqc, gr;
} camb_matter_amplitude_t;

/** Integrate signed cross power through the spherical top-hat.
 * Grid, radius and nested quadrature follow camb_sigma_r; outputs are
 * covariances without a square root.
 */
int camb_tophat_covariance(const double *k, const double *cross_power,
			   size_t count, double radius, double *refined,
			   double *nested);

/* Estimate the scalar index at the conventional 0.05 Mpc^-1 pivot. */
double camb_matter_primordial_index(const double *k,
				    const transfer_power_t *power,
				    size_t count);

/* Build sqrt(P_nonlinear/P_linear) for the Weyl source of each model.
 * The arrays are [epoch_count][k_count], matching camb_matter_power.
 */
int camb_matter_lensing_growth(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const size_t *epochs, size_t epoch_count, const double *k, size_t k_count,
    const camb_matter_power_t *linear, camb_halofit_version_t version,
    double scalar_index, camb_hmcode_feedback_t feedback,
    camb_matter_amplitude_t *out);

/** Apply one Halofit epoch at scale factor a to paired linear matter power.
 * The output contains one amplitude ratio per wavenumber in Mpc^-1.
 */
int camb_matter_halofit_growth_at(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history, double a,
    const double *k, size_t count, const camb_matter_power_t *linear,
    camb_halofit_version_t version, double scalar_index,
    camb_hmcode_feedback_t feedback, camb_matter_amplitude_t *out);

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
int camb_project_nonlinear_weyl(const cmb_history_t *history, unsigned ell,
				double k, double last_scattering,
				const double *weyl, const size_t *epochs,
				const camb_matter_amplitude_t *growth,
				size_t epoch_count,
				camb_matter_amplitude_t *out);

/**
 * Project multiple multipoles for one k, reusing the rescaled Weyl histories.
 * Arguments follow camb_project_nonlinear_weyl. Each output is at j*stride.
 * Discard output rows on error.
 */
int camb_project_nonlinear_weyl_grid(
    const cmb_history_t *history, const int *ells, size_t ell_count, double k,
    double last_scattering, const double *weyl, const size_t *epochs,
    const camb_matter_amplitude_t *growth, size_t epoch_count,
    camb_matter_amplitude_t *out, size_t stride);

#endif
