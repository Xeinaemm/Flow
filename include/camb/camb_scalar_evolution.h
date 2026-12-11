#ifndef CAMB_SCALAR_EVOLUTION_H
#define CAMB_SCALAR_EVOLUTION_H
#include <camb/camb_external_nonlinear.h>
#include <camb/camb_halofit.h>
#include <camb/camb_scalar.h>
#include <camb/camb_spectra.h>
#include <cmb/cmb_history.h>
#include <cmb/cmb_projection.h>
#include <constants.h>
#include <helpers/real.h>

typedef struct {
  camb_scalar_matter_t matter;
  camb_scalar_metric_t metric;
  real_t photon[3], polarization_e2, massless[3], weyl;
  camb_neutrino_stress_t massive;
  real_t dark_energy_contrast, dark_energy_velocity; /* Axion uses (1+w)v. */
  real_t dark_energy_gamma;                          /* PPF closure variable for crossing models. */
  real_t field_perturbation, field_perturbation_dot; /* delta phi and its conformal derivative. */
  real_t weyl_dot;                                   /* Conformal-time derivative per Mpc for integrated sources. */
  int has_weyl_dot;                                  /* External samples may supply only potential values. */
  real_t total_density_perturbation;                 /* All species in rho_crit(h=1) units. */
} camb_scalar_sample_t;

/* Evolve one scalar mode on a shared history, including the configured
 * massive eigenstates. The history must begin at k*eta <= 0.1.
 * The caller owns history->count output samples and discards them on failure.
 * step_scale in (0,1] scales the maximum RK4 step for convergence checks.
 */
int camb_scalar_evolve(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                       camb_scalar_initial_mode_t initial_mode, real_t step_scale, camb_scalar_sample_t* samples);

/** Evolve a named mode or a coherent CAMB initial-condition vector.
 * A NULL condition selects the standard adiabatic mode.
 * History, output ownership and step scaling follow camb_scalar_evolve.
 */
int camb_scalar_evolve_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                               const camb_scalar_initial_condition_t* condition, real_t step_scale,
                               camb_scalar_sample_t* samples);

/** Also retain photon temperature multipoles at each history node.
 * photon has count entries per node, starts at ell=0 and varies fastest.
 * Tight coupling supplies the reconstructed quadrupole and zeros above it.
 */
int camb_scalar_evolve_photons(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                               camb_scalar_initial_mode_t initial_mode, real_t step_scale,
                               camb_scalar_sample_t* samples, size_t count, real_t* photon);

/** Retain photon multipoles for a named or coherent scalar condition. */
int camb_scalar_evolve_photons_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                                       const camb_scalar_initial_condition_t* condition, real_t step_scale,
                                       camb_scalar_sample_t* samples, size_t count, real_t* photon);

/* Convert sampled CAMB-gauge perturbations into the flat-space angular
 * source convention in cmb_projection.h. Each output has history->count
 * elements. Twice the Weyl derivative supplies the integrated source.
 */
int camb_scalar_sources(const cmb_history_t* history, real_t k, const camb_scalar_sample_t* samples,
                        scalar_temperature_terms_t* temperature, real_t* polter);

/* Paired unlensed scalar TT, TE and EE over the supplied k band. Each
 * wavenumber is evolved once and shared across multipoles and both models.
 * The angular result supplies dimensionless C_l and D_l in microkelvin squared.
 * The caller owns ell_count outputs and discards them on failure.
 */
int camb_scalar_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                        size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                        real_t step_scale, angular_result_t* out);

/** Project the primary spectra and optionally the linear lensing potential.
 * The k array contains physical wavenumbers in Mpc^-1. For a closed history
 * supply consecutive eigenmodes k=sqrt(K)*sqrt(nu^2-1), with integer nu >= 3.
 * For an open history all k must exceed sqrt(-K). The curved quadrature has
 * no nested-grid estimate, so its grid-change diagnostics are NaN.
 * The lensing array has ell_count elements. Pass NULL to omit lensing power.
 */
int camb_scalar_spectra_lensing(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                real_t step_scale, angular_result_t* out, camb_lensing_power_t* lensing);

/* Evolve and remap both scalar spectra. The k band and input_lmax include
 * the high-multipole support needed by the requested output. The caller
 * owns the output_lmax+1 rows in each array and discards them on failure.
 * Output CMB spectra are raw C_l in microkelvin squared, phi_phi is
 * dimensionless, and multipoles zero and one are zero.
 */
int camb_scalar_lensed(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                       const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                       real_t step_scale, size_t angular_steps, cmb_point_t* lqc, cmb_point_t* gr);

/** Compute paired unlensed spectra and nonlinear lensing-potential power.
 * The supplied epoch indices select where Halofit is evaluated. Their
 * corrections are splined in conformal time after the first epoch.
 * All other arguments follow camb_scalar_spectra_lensing.
 * Returns zero on success. Discard both output arrays after failure.
 */
int camb_scalar_spectra_halofit(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                real_t step_scale, const size_t* epochs, size_t epoch_count,
                                camb_halofit_version_t version, angular_result_t* out, camb_lensing_power_t* lensing);

/** Remap both scalar spectra with Halofit. Supply at least two increasing
 * history-node indices for the nonlinear calculation. Other arguments and
 * return values follow camb_scalar_lensed.
 */
int camb_scalar_lensed_halofit(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                               const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                               real_t step_scale, size_t angular_steps, const size_t* epochs, size_t epoch_count,
                               camb_halofit_version_t version, cmb_point_t* lqc, cmb_point_t* gr);

/** Apply CAMB external nonlinear ratios to both Weyl transfers at the supplied
 * ordered history epochs. The primary spectra remain linear. Argument units,
 * output sizes and failure behavior follow camb_scalar_spectra_halofit.
 */
int camb_scalar_spectra_external(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                 size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                 real_t step_scale, const size_t* epochs, size_t epoch_count,
                                 const camb_external_nonlinear_t* external, angular_result_t* out,
                                 camb_lensing_power_t* lensing);

/** Remap both scalar spectra with an external nonlinear ratio grid.
 * Epoch selection follows camb_scalar_spectra_external. Output follows
 * camb_scalar_lensed.
 */
int camb_scalar_lensed_external(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                                const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                                real_t step_scale, size_t angular_steps, const size_t* epochs, size_t epoch_count,
                                const camb_external_nonlinear_t* external, cmb_point_t* lqc, cmb_point_t* gr);

/** Compute unlensed spectra and optional linear lensing with one scalar
 * condition. A NULL condition selects the standard adiabatic mode.
 * Output follows camb_scalar_spectra_lensing.
 */
int camb_scalar_spectra_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                real_t step_scale, const camb_scalar_initial_condition_t* condition,
                                angular_result_t* out, camb_lensing_power_t* lensing);

/** Remap spectra from a scalar condition with optional nonlinear lensing.
 * A NULL epoch array selects linear lensing. With epochs, use external
 * ratios when supplied, or the requested Halofit version otherwise.
 * Output follows camb_scalar_lensed.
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
  int (*visit)(void* context, size_t k_count);
  void* context;
} camb_scalar_refinement_t;

typedef struct {
  unsigned workers;
  int lens_template;
  camb_lensing_cross_t* cross;
  /* Length of k and power including any trailing matter-only nodes for the
   * nonlinear fit. Zero uses the angular grid alone. */
  size_t matter_k_count;
  int sampled_lensing; /* Use CAMB angle sampling and high-L continuation. */
  int accurate_bb;     /* Full integration range with sampled_lensing. */
  const camb_scalar_refinement_t* refinement;
} camb_scalar_run_t;

/** Remap an existing pair of spectra indexed from ell=2. Supply input_lmax-1
 * rows, or output_lmax-1 if A_L is zero, in which case lensing may be NULL.
 * Output arrays use direct ell indices through output_lmax and raw uK^2 C_ell.
 * Optional run.cross holds the potential cross spectra in uK. */
int camb_scalar_remap(const cmb_cosmology_t* cosmology, const angular_result_t* spectra,
                      const camb_lensing_power_t* lensing, int input_lmax, int output_lmax, size_t angular_steps,
                      real_t lensing_amplitude, cmb_point_t* lqc, cmb_point_t* gr, camb_scalar_run_t run);

/** Parallel version, with the same deterministic k quadrature. Zero or one
 * selects serial execution. Workers own independent perturbation histories.
 * Optional cross[0..output_lmax] receives raw phi-T and phi-E C_l in
 * microkelvin, including sqrt(A_L), before remapping the primary fields. */
int camb_scalar_lensed_parallel(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                                const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                                real_t step_scale, size_t angular_steps, real_t lensing_amplitude, const size_t* epochs,
                                size_t epoch_count, camb_halofit_version_t version, camb_hmcode_feedback_t feedback,
                                const camb_external_nonlinear_t* external,
                                const camb_scalar_initial_condition_t* condition, cmb_point_t* lqc, cmb_point_t* gr,
                                camb_scalar_run_t run);

#endif
