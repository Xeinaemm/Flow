#ifndef CAMB_SCALAR_EVOLUTION_H
#define CAMB_SCALAR_EVOLUTION_H
#include <camb/camb_external_nonlinear.h>
#include <camb/camb_halofit.h>
#include <camb/camb_lensing_method.h>
#include <camb/camb_sampling.h>
#include <camb/camb_scalar.h>
#include <camb/camb_spectra.h>
#include <cmb/cmb_history.h>
#include <cmb/cmb_projection.h>
#include <constants.h>
#include <helpers/real.h>

/** Scalar metric, fluid, field and leading radiation moments at a history node. */
typedef struct {
  camb_scalar_matter_t matter;
  camb_scalar_metric_t metric;
  real_t photon[3], polarization_e2, massless[3], weyl;
  camb_neutrino_stress_t massive;
  real_t dark_energy_contrast, dark_energy_velocity; /**< Axion uses (1+w)v. */
  real_t dark_energy_gamma;                          /**< PPF closure variable for crossing models. */
  real_t field_perturbation, field_perturbation_dot; /**< delta phi and its conformal derivative. */
  real_t anisotropic_stress;                         /**< Total anisotropic stress scaled by 8 pi G a², in Mpc⁻². */
  real_t weyl_dot;                                   /**< Conformal-time derivative per Mpc for integrated sources. */
  int has_weyl_dot;                                  /**< External samples may supply only potential values. */
  real_t total_density_perturbation;                 /**< All species in rho_crit(h=1) units. */
} camb_scalar_sample_t;

/** Evolve one scalar mode to selected matter transfer epochs.
 * @param cosmology Model parameters and numerical accuracy settings.
 * @param history Background and thermal history for @p cosmology.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param condition Initial perturbation mode or NULL for adiabatic.
 * @param step_scale Relative integration step size in (0, 1].
 * @param epochs Strictly increasing background indices of length @p count.
 * @param count Number of requested epochs.
 * @param samples Caller-owned output array of @p count perturbation samples.
 * @return Zero on success, one on invalid input, integration failure or cancellation.
 */
int camb_scalar_evolve_epochs(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                              const camb_scalar_initial_condition_t* condition, real_t step_scale, const size_t* epochs,
                              size_t count, camb_scalar_sample_t* samples);

/** Evolve one scalar mode including the configured massive eigenstates.
 * The history must begin at k times conformal time no greater than 0.1.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param initial_mode Named scalar perturbation mode.
 * @param step_scale Relative integration step size in (0, 1].
 * @param samples Caller-owned array of history->count perturbation samples.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_evolve(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                       camb_scalar_initial_mode_t initial_mode, real_t step_scale, camb_scalar_sample_t* samples);

/** Evolve a named mode or coherent initial vector on the grid of camb_scalar_evolve.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param step_scale Relative integration step size in (0, 1].
 * @param samples Caller-owned array of history->count perturbation samples.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_evolve_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                               const camb_scalar_initial_condition_t* condition, real_t step_scale,
                               camb_scalar_sample_t* samples);

/** Retain photon temperature multipoles at each history node.
 * Tight coupling reconstructs the quadrupole and sets higher orders to zero.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param initial_mode Named scalar perturbation mode.
 * @param step_scale Relative integration step size in (0, 1].
 * @param samples Caller-owned array of history->count perturbation samples.
 * @param count Number of photon multipoles retained per node, starting at zero.
 * @param photon Caller-owned [history node][multipole] temperature array.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_evolve_photons(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                               camb_scalar_initial_mode_t initial_mode, real_t step_scale,
                               camb_scalar_sample_t* samples, size_t count, real_t* photon);

/** Retain photon multipoles for a named or coherent scalar initial condition.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param step_scale Relative integration step size in (0, 1].
 * @param samples Caller-owned array of history->count perturbation samples.
 * @param count Number of photon multipoles retained per node, starting at zero.
 * @param photon Caller-owned [history node][multipole] temperature array.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_evolve_photons_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                                       const camb_scalar_initial_condition_t* condition, real_t step_scale,
                                       camb_scalar_sample_t* samples, size_t count, real_t* photon);

/** Convert CAMB-gauge perturbations into flat-space sources.
 * Twice the Weyl derivative supplies the integrated temperature source.
 * @param history Grid on which the perturbations were sampled.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param samples Scalar perturbations at each history node.
 * @param temperature Temperature source at each node.
 * @param polter Polarization source combination at each node.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_sources(const cmb_history_t* history, real_t k, const camb_scalar_sample_t* samples,
                        scalar_temperature_terms_t* temperature, real_t* polter);

/** Share each evolved mode across the requested multipoles and both primordial spectra.
 * The angular result contains dimensionless raw power and scaled power in microkelvin squared.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param ells Increasing multipoles to project.
 * @param ell_count Number of requested multipoles.
 * @param k Ordered physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param k_count Number of wavenumbers in the projection band.
 * @param step_scale Relative integration step size in (0, 1].
 * @param out Caller-owned array of @p ell_count primary spectra.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                        size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                        real_t step_scale, angular_result_t* out);

/** Project primary spectra and optionally the linear lensing potential.
 * For closed models use consecutive modes k = sqrt(K) sqrt(nu² − 1) with integer nu ≥ 3.
 * For open models k must exceed sqrt(−K). Curved grids have no nested error estimate
 * and report NaN in the grid-change fields.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param ells Increasing multipoles to project.
 * @param ell_count Number of requested multipoles.
 * @param k Ordered physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param k_count Number of wavenumbers in the projection band.
 * @param step_scale Relative integration step size in (0, 1].
 * @param out Caller-owned array of @p ell_count primary spectra.
 * @param lensing Potential power for each requested multipole, or NULL to omit it.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_spectra_lensing(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                real_t step_scale, angular_result_t* out, camb_lensing_power_t* lensing);

/** Evolve and remap both scalar spectra. Include high-multipole support in the input band.
 * Output rows zero and one vanish. CMB power is raw in microkelvin squared and
 * potential power is dimensionless.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param k Ordered physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param k_count Number of wavenumbers in the projection band.
 * @param input_lmax Largest input order, including convolution support.
 * @param output_lmax Last output order, below @p input_lmax when lensing is active.
 * @param step_scale Relative integration step size in (0, 1].
 * @param angular_steps Number of angular intervals, or zero for automatic sampling.
 * @param lqc LQC output indexed from zero through @p output_lmax.
 * @param gr Separate GR output indexed from zero through @p output_lmax.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_lensed(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                       const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                       real_t step_scale, size_t angular_steps, cmb_point_t* lqc, cmb_point_t* gr);

/** Compute primary spectra and nonlinear lensing power.
 * Spline the Halofit corrections in conformal time after the first selected epoch.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param ells Increasing multipoles to project.
 * @param ell_count Number of requested multipoles.
 * @param k Ordered physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param k_count Number of wavenumbers in the projection band.
 * @param step_scale Relative integration step size in (0, 1].
 * @param epochs Increasing history indices for the nonlinear correction.
 * @param epoch_count Number of selected epochs, at least two for nonlinear growth.
 * @param version Halofit prescription for nonlinear growth.
 * @param out Caller-owned array of @p ell_count primary spectra.
 * @param lensing Caller-owned array of @p ell_count nonlinear potential spectra.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_spectra_halofit(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                real_t step_scale, const size_t* epochs, size_t epoch_count,
                                camb_halofit_version_t version, angular_result_t* out, camb_lensing_power_t* lensing);

/** Remap both scalar spectra with Halofit. Units and layout follow camb_scalar_lensed.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param k Ordered physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param k_count Number of wavenumbers in the projection band.
 * @param input_lmax Largest input order, including convolution support.
 * @param output_lmax Last output order, below @p input_lmax when lensing is active.
 * @param step_scale Relative integration step size in (0, 1].
 * @param angular_steps Number of angular intervals, or zero for automatic sampling.
 * @param epochs Increasing history indices for the nonlinear correction.
 * @param epoch_count Number of selected epochs, at least two for nonlinear growth.
 * @param version Halofit prescription for nonlinear growth.
 * @param lqc LQC output indexed from zero through @p output_lmax.
 * @param gr Separate GR output indexed from zero through @p output_lmax.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_lensed_halofit(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                               const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                               real_t step_scale, size_t angular_steps, const size_t* epochs, size_t epoch_count,
                               camb_halofit_version_t version, cmb_point_t* lqc, cmb_point_t* gr);

/** Apply external amplitude ratios to both Weyl transfers, keeping the primary spectra linear.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param ells Increasing multipoles to project.
 * @param ell_count Number of requested multipoles.
 * @param k Ordered physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param k_count Number of wavenumbers in the projection band.
 * @param step_scale Relative integration step size in (0, 1].
 * @param epochs Increasing history indices for the nonlinear correction.
 * @param epoch_count Number of selected epochs, at least two for nonlinear growth.
 * @param external Borrowed grid of nonlinear amplitude ratios.
 * @param out Caller-owned array of @p ell_count primary spectra.
 * @param lensing Caller-owned array of @p ell_count nonlinear potential spectra.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_spectra_external(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                 size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                 real_t step_scale, const size_t* epochs, size_t epoch_count,
                                 const camb_external_nonlinear_t* external, angular_result_t* out,
                                 camb_lensing_power_t* lensing);

/** Remap both scalar spectra using external nonlinear ratios. Units follow camb_scalar_lensed.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param k Ordered physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param k_count Number of wavenumbers in the projection band.
 * @param input_lmax Largest input order, including convolution support.
 * @param output_lmax Last output order, below @p input_lmax when lensing is active.
 * @param step_scale Relative integration step size in (0, 1].
 * @param angular_steps Number of angular intervals, or zero for automatic sampling.
 * @param epochs Increasing history indices for the nonlinear correction.
 * @param epoch_count Number of selected epochs, at least two for nonlinear growth.
 * @param external Borrowed grid of nonlinear amplitude ratios.
 * @param lqc LQC output indexed from zero through @p output_lmax.
 * @param gr Separate GR output indexed from zero through @p output_lmax.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_lensed_external(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                                const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                                real_t step_scale, size_t angular_steps, const size_t* epochs, size_t epoch_count,
                                const camb_external_nonlinear_t* external, cmb_point_t* lqc, cmb_point_t* gr);

/** Project one scalar initial condition, with optional linear lensing power.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param ells Increasing multipoles to project.
 * @param ell_count Number of requested multipoles.
 * @param k Ordered physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param k_count Number of wavenumbers in the projection band.
 * @param step_scale Relative integration step size in (0, 1].
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param out Caller-owned array of @p ell_count primary spectra.
 * @param lensing Potential power for each requested multipole, or NULL to omit it.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_spectra_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                real_t step_scale, const camb_scalar_initial_condition_t* condition,
                                angular_result_t* out, camb_lensing_power_t* lensing);

/** Remap a scalar initial condition. At selected epochs external ratios take precedence over Halofit.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param k Ordered physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param k_count Number of wavenumbers in the projection band.
 * @param input_lmax Largest input order, including convolution support.
 * @param output_lmax Last output order, below @p input_lmax when lensing is active.
 * @param step_scale Relative integration step size in (0, 1].
 * @param angular_steps Number of angular intervals, or zero for automatic sampling.
 * @param lensing_amplitude Nonnegative potential power multiplier A_L.
 * @param epochs Increasing history indices, or NULL for linear lensing.
 * @param epoch_count Number of selected epochs, at least two for nonlinear growth.
 * @param version Halofit prescription for nonlinear growth.
 * @param feedback HMcode baryonic feedback settings.
 * @param external Optional external amplitude grid in place of Halofit.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param lqc LQC output indexed from zero through @p output_lmax.
 * @param gr Separate GR output indexed from zero through @p output_lmax.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_lensed_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                               const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                               real_t step_scale, size_t angular_steps, real_t lensing_amplitude, const size_t* epochs,
                               size_t epoch_count, camb_halofit_version_t version, camb_hmcode_feedback_t feedback,
                               const camb_external_nonlinear_t* external,
                               const camb_scalar_initial_condition_t* condition, cmb_point_t* lqc, cmb_point_t* gr);

/** Nested flat linear spectra. Each coarser node count must select an
 * equally spaced subset of the next grid, endpoints included. The final
 * count is k_count and is omitted from this list. After remapping a coarse
 * grid, visit can read the usual output buffers until it returns. Returning
 * nonzero aborts the sweep. All pointers are borrowed for one call. */
typedef struct {
  const size_t* coarse;
  size_t count;
  /** Inspect the completed coarse-grid spectra before their buffers are reused.
   * @param context Caller data for the visit.
   * @param k_count Number of wavenumbers in the current projection.
   * @return Zero to continue refinement, nonzero to abort.
   */
  int (*visit)(void* context, size_t k_count);
  void* context;
} camb_scalar_refinement_t;

/** Worker budget, optional output buffers, lensing settings and nested-grid controls for a scalar run. */
typedef struct {
  unsigned workers;
  int lens_template;
  const camb_sampling_t* harmonic_grid; /**< Borrowed grid for the first-order harmonic remapping, or NULL. */
  camb_lensing_method_t lensing_method; /**< Scalar remapping applied after projection. */
  camb_lensing_cross_t* cross;          /**< Optional potential cross-spectra through output_lmax. */
  camb_gradient_pair_t* gradients; /**< Optional scalar gradient spectra through output_lmax, in microkelvin squared. */
  /* Length of k and power including any trailing matter-only nodes for the
   * nonlinear fit. Zero uses the angular grid alone. */
  size_t matter_k_count;
  int sampled_lensing; /**< Use CAMB angle sampling and high-L continuation. */
  int accurate_bb;     /**< Full integration range with sampled_lensing. */
  const camb_scalar_refinement_t* refinement;
} camb_scalar_run_t;

/** Remap existing spectra starting at multipole two into directly indexed raw CMB and potential spectra.
 * @param cosmology CMB temperature and sampling accuracy.
 * @param spectra Primary spectra, input_lmax − 1 rows or output_lmax − 1 when A_L is zero.
 * @param lensing Matching potential and cross-spectra, optional for zero A_L.
 * @param input_lmax Largest input order, including convolution support.
 * @param output_lmax Last output order, below @p input_lmax when lensing is active.
 * @param angular_steps Number of angular intervals, or zero for automatic sampling.
 * @param lensing_amplitude Nonnegative potential power multiplier A_L.
 * @param lqc LQC output indexed from zero through @p output_lmax.
 * @param gr Separate GR output indexed from zero through @p output_lmax.
 * @param run Worker, sampling, refinement and optional cross-spectrum and gradient outputs.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_remap(const cmb_cosmology_t* cosmology, const angular_result_t* spectra,
                      const camb_lensing_power_t* lensing, int input_lmax, int output_lmax, size_t angular_steps,
                      real_t lensing_amplitude, cmb_point_t* lqc, cmb_point_t* gr, camb_scalar_run_t run);

/** Remap a scalar initial condition with deterministic quadrature and private worker histories.
 * Optional cross-spectra contain phi-T and phi-E in microkelvin, including sqrt(A_L),
 * before remapping the primary fields.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Background and thermal history for @p cosmology.
 * @param k Ordered physical wavenumbers in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param k_count Number of wavenumbers in the projection band.
 * @param input_lmax Largest input order, including convolution support.
 * @param output_lmax Last output order, below @p input_lmax when lensing is active.
 * @param step_scale Relative integration step size in (0, 1].
 * @param angular_steps Number of angular intervals, or zero for automatic sampling.
 * @param lensing_amplitude Nonnegative potential power multiplier A_L.
 * @param epochs Increasing history indices, or NULL for linear lensing.
 * @param epoch_count Number of selected epochs, at least two for nonlinear growth.
 * @param version Halofit prescription for nonlinear growth.
 * @param feedback HMcode baryonic feedback settings.
 * @param external Optional external amplitude grid in place of Halofit.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param lqc LQC output indexed from zero through @p output_lmax.
 * @param gr Separate GR output indexed from zero through @p output_lmax.
 * @param run Worker, sampling, refinement and optional cross-spectrum and gradient outputs.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_lensed_parallel(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                                const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                                real_t step_scale, size_t angular_steps, real_t lensing_amplitude, const size_t* epochs,
                                size_t epoch_count, camb_halofit_version_t version, camb_hmcode_feedback_t feedback,
                                const camb_external_nonlinear_t* external,
                                const camb_scalar_initial_condition_t* condition, cmb_point_t* lqc, cmb_point_t* gr,
                                camb_scalar_run_t run);

#endif
