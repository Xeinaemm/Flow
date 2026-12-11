#ifndef CMB_H
#define CMB_H

#include <camb/camb_background_options.h>
#include <camb/camb_bispectrum.h>
#include <camb/camb_dark_energy.h>
#include <camb/camb_halofit.h>
#include <camb/camb_initial_power.h>
#include <camb/camb_lensing_method.h>
#include <camb/camb_neutrino.h>
#include <camb/camb_recfast.h>
#include <camb/camb_transfer.h>
#include <camb/camb_windows.h>
#include <constants.h>
#include <helpers/real.h>
#include <stdio.h>

/** Cosmological inputs and precision settings for one CMB model.
 * Hubble rates use km/s/Mpc, matter densities use Omega h², masses use eV and temperatures use kelvin.
 */
typedef struct {
  real_t hubble, omega_b, omega_c, tau;
  real_t sum_mnu, neff, helium_y, temperature, accuracy;
  unsigned massive_neutrinos; /**< Equal-mass species. Zero selects the default. */
  camb_neutrino_hierarchy_t neutrino_hierarchy;
  real_t sterile_mass_ev;                              /**< Effective sterile mass, excluded from sum_mnu. */
  const camb_recfast_options_t* recfast;               /**< NULL selects CAMB defaults. */
  const camb_dark_energy_options_t* dark_energy;       /**< Optional fluid, PPF or axion settings. */
  const camb_neutrino_partition_t* neutrino_partition; /**< Borrowed, explicit groups. */
  real_t hierarchy_boost;                              /**< lAccuracyBoost, zero follows accuracy. */
  int fast_polarization, fast_reionization;            /**< Invert CAMB's accurate_* defaults. */
  int do_21cm;         /**< Use the hydrogen-line hierarchy and perturb the baryon pressure. */
  unsigned line_terms; /**< CAMB_21CM flags affecting the radiation hierarchy. */
  int evolve_delta_xe; /**< Evolve the electron perturbation after the Saha handoff. */
  int evolve_delta_ts; /**< Evolve the fractional hydrogen spin-temperature perturbation. */
} cmb_cosmology_t;

/** Collect mass ordering and species settings for the neutrino partition.
 * @param c Cosmology supplying neutrino parameters.
 * @return Settings borrowing the cosmology's explicit partition, if present.
 */
static inline camb_neutrino_settings_t cmb_neutrino_settings(const cmb_cosmology_t* c) {
  return (camb_neutrino_settings_t){c->neutrino_hierarchy, c->massive_neutrinos, c->sterile_mass_ev,
                                    c->neutrino_partition};
}

/** Resolve the number of massive neutrinos, including any sterile species.
 * @param c Cosmology supplying neutrino parameters.
 * @return Number of massive species, or zero for no massive species or an invalid partition.
 */
static inline unsigned cmb_massive_species(const cmb_cosmology_t* c) {
  camb_neutrino_partition_t partition;
  return camb_neutrino_partition(cmb_neutrino_settings(c), c->sum_mnu, c->neff, &partition) ? 0 : partition.species;
}

/** Raw spectra at one multipole. CMB entries are in microkelvin squared and phi_phi is dimensionless. */
typedef struct {
  real_t tt, ee, bb, te, phi_phi;
} cmb_point_t;

/** Dimensionless primordial spectra. k is measured in inverse Mpc. */
typedef struct {
  real_t k, scalar, tensor, gr_scalar, gr_tensor;
} cmb_primordial_point_t;

/** Tabulated primordial spectra on an ordered physical wavenumber grid. */
typedef struct {
  size_t node_count;
  cmb_primordial_point_t* rows;
} cmb_primordial_t;

/** Read ascending whitespace-separated k, scalar, optional tensor and an
 * optional second scalar/tensor pair. Both solutions share a single pair
 * when only two or three columns are supplied. Release loaded rows with
 * cmb_primordial_release. On error the empty output is unchanged.
 * @param stream Open input stream to read to EOF.
 * @param out Empty destination table populated on success.
 * @return Zero on success, or 1 on invalid input, I/O error, or fewer than two rows.
 */
int cmb_primordial_read(FILE* stream, cmb_primordial_t* out);
/** Free loaded primordial table rows and reset the structure to empty.
 * @param table Table to release; NULL is ignored.
 */
void cmb_primordial_release(cmb_primordial_t* table);

struct camb_external_nonlinear_t;
struct camb_scalar_initial_condition_t;
struct camb_evolution_grid;
struct camb_lensing_cross_t;
struct camb_gradient_pair_t;

/** Scalar or spin projection band, grid selection, lensing and nonlinear growth settings. */
typedef struct {
  real_t k_min, k_max, w0, wa, omk;
  real_t lensing_amplitude;
  int lensing_amplitude_set;
  int primary_only; /**< Use the primary-only scalar cutoff when no late-time fields are requested. */
  camb_hmcode_feedback_t feedback;
  size_t k_count;
  int lens_lmax, tensors;
  int use_sampled_limit; /**< Resolve the lensed INI endpoint on the angular grid. */
  camb_halofit_version_t halofit;
  const struct camb_external_nonlinear_t* external_nonlinear;
  const camb_initial_power_law_t* power_law;
  unsigned workers;
  unsigned limber_phi_lmin;
  int acoustic_grid;
  real_t camb_max_k_eta;                /**< Positive selects CAMB sampling. */
  int spin_lmax;                        /**< Source limit for tensors or vectors, before output trimming. */
  real_t tensor_max_k_eta;              /**< Zero selects the tensor phase limit from lmax. */
  int accurate_bb;                      /**< Full-sky integration with CAMB sampling. */
  const camb_window_options_t* windows; /**< Optional redshift distributions on the scalar source grid. */
  camb_bispectrum_options_t bispectrum; /**< Optional scalar bispectra using the dense CAMB grid. */
  int print_lens_cross;
  int print_lens_gradients; /**< Emit the eight flat-sky gradient spectra for each scalar solution. */
  int print_transfers;
  int high_precision_transfer;             /**< CAMB transfer_high_precision. */
  const camb_transfer_request_t* transfer; /**< Optional matter outputs. */
  int full_radiation;
  int integrate_massive; /**< CAMB Nu_int, without the late massive fluid switch. */
  int lens_template;
  camb_lensing_method_t lensing_method; /**< Scalar remapping, independent of background curvature. */
  int omit_cl_template;                 /**< Do not subtract the adiabatic Cl spline template. */
  real_t nonlinear_k_max;               /**< Mpc^-1, zero uses the model's automatic support. */
  real_t sample_boost;                  /**< lSampleBoost, zero follows accuracy. */
} cmb_c_projection_t;

/** Low-multipole likelihood choices. The first selects both Commander TT and SimAll EE. */
enum { CMB_LOW_TT_EE = 1, CMB_LOW_TT, CMB_LOW_EE, CMB_LOW_BB, CMB_LOW_EEBB, CMB_LOW_TT_BB, CMB_LOW_TT_EEBB };
/** Full or CMB-marginalized PR3 lensing likelihood. */
enum { CMB_LENSING_FULL = 1, CMB_LENSING_MARGINAL };
/** Full or compressed Plik likelihood, with or without polarization. */
enum { CMB_PLIK_TTTEEE = 1, CMB_PLIK_TT, CMB_PLIK_LITE_TTTEEE, CMB_PLIK_LITE_TT };

/** Top-level calculation, reionization, output and Planck likelihood settings. */
typedef struct {
  const cmb_c_projection_t* c_projection;
  const struct camb_scalar_initial_condition_t* scalar_initial;
  const char* planck_root;
  const char* nuisance;
  /** Optionally check whether the caller has interrupted the calculation.
   * @return Nonzero to cancel, zero to continue.
   */
  int (*cancelled)(void);
  cmb_cosmology_t cosmology;
  real_t a_planck;
  int lmax, print_points;
  /* Zero disables a family. Otherwise use the corresponding selection above. */
  int planck_low, planck_lensing, planck_plik;
  int a_planck_set, exponential_reionization;
  const camb_exp_reionization_t* exponential_profile;
  real_t tanh_reionization_width;
  real_t fixed_reionization_redshift;
  const real_t* reionization_fraction;
  int omit_helium_second;
  const camb_helium_reionization_t* helium_reionization;
  const struct camb_evolution_grid* evolution_grid;
  /* Set the thermal grid from a parent spectrum with this k_max * eta_0.
   * Zero samples the requested mode in isolation. */
  real_t evolution_max_k_eta;
} cmb_options_t;

/** Natural log likelihood of each enabled PR3 component and their sum. */
typedef struct {
  real_t commander, simall, lensing, plik, total;
} cmb_planck_loglike_t;

/** Evaluate the selected Planck PR3 likelihoods. Unselected components are zero.
 * @param options Includes the extracted plc_3.0 root and optional nuisance JSON.
 * @param lqc Raw LQC spectra indexed by multipole.
 * @param gr Corresponding raw GR spectra.
 * @param count Rows per array, at least options->lmax + 1.
 * @param out Log likelihoods in LQC, GR order.
 * @return Zero on success, one on failure. Failure leaves both results unchanged.
 */
int cmb_planck_evaluate(const cmb_options_t* options, const cmb_point_t* lqc, const cmb_point_t* gr, size_t count,
                        cmb_planck_loglike_t out[2]);

/** Print the selected PR3 channel blocks and nuisance names.
 * @param options Selection of PR3 components and path to their extracted data.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_planck_layout(const cmb_options_t* options);
/** Read a packed prediction vector and print its Planck likelihood.
 * @param options PR3 likelihood selection and extracted data path.
 * @param path Text or FITS input accepted by planck_clik_read.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_planck_vector(const cmb_options_t* options, const char* path);

/** Recompute PR3 likelihoods from paired spectra starting at multipole two.
 * @param options PR3 likelihood selection, data root and nuisance parameters.
 * @param path Flow JSON Lines file produced with --points.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_planck_file(const cmb_options_t* options, const char* path);

/** Print raw scalar transfers today and any requested evolution samples.
 * @param options Includes an optional epoch grid or a request for all history nodes.
 * @param omk Present curvature density fraction.
 * @param w0 Present dark energy equation of state.
 * @param wa Coefficient of 1 − a in the dark energy equation of state.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param full_radiation Nonzero to retain the full radiation hierarchy.
 * @param integrate_massive Nonzero to keep integrating the massive neutrino momentum bins.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_time_evolution(const cmb_options_t* options, real_t omk, real_t w0, real_t wa, real_t k,
                             int full_radiation, int integrate_massive);

/** Print the background and thermal history, optionally including BAO distances.
 * @param options Cosmology, numerical settings and output options.
 * @param omk Present curvature density fraction.
 * @param w0 Present dark energy equation of state.
 * @param wa Coefficient of 1 − a in the dark energy equation of state.
 * @param bao_redshift Positive redshift for a BAO row, or zero to omit it.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_history(const cmb_options_t* options, real_t omk, real_t w0, real_t wa, real_t bao_redshift);
struct camb_source_window_t;
struct camb_count_terms_t;

struct camb_gaussian_window_t;

/** Print the angular 21 cm auto-spectra and optional cross-spectra.
 * @param options Cosmology, numerical settings and output options.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param power_law Analytic primordial spectrum, or NULL when using @p primordial.
 * @param line Gaussian emission window.
 * @param other Second Gaussian emission window, or NULL for a single shell.
 * @param k_min Positive lower wavenumber in inverse Mpc.
 * @param k_max Upper wavenumber in inverse Mpc, greater than @p k_min.
 * @param k_count Odd number of logarithmic samples, at least three.
 * @param w0 Present dark energy equation of state.
 * @param wa Coefficient of 1 − a in the dark energy equation of state.
 * @param line_terms Bit mask selecting line sources, normalization and polarization.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_21cm(const cmb_options_t* options, const cmb_primordial_t* primordial,
                   const camb_initial_power_law_t* power_law, const struct camb_gaussian_window_t* line,
                   const struct camb_gaussian_window_t* other, real_t k_min, real_t k_max, size_t k_count, real_t w0,
                   real_t wa, unsigned line_terms);

/** Print the number count and lensing auto- and cross-spectra.
 * @param options Cosmology, numerical settings and output options.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param power_law Analytic primordial spectrum, or NULL when using @p primordial.
 * @param counts Galaxy number count window.
 * @param lensing Source distribution for weak lensing.
 * @param terms Contributions to include in the count transfer.
 * @param k_min Positive lower wavenumber in inverse Mpc.
 * @param k_max Upper wavenumber in inverse Mpc, greater than @p k_min.
 * @param k_count Odd number of logarithmic samples, at least three.
 * @param w0 Present dark energy equation of state.
 * @param wa Coefficient of 1 − a in the dark energy equation of state.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_windows(const cmb_options_t* options, const cmb_primordial_t* primordial,
                      const camb_initial_power_law_t* power_law, const struct camb_source_window_t* counts,
                      const struct camb_source_window_t* lensing, const struct camb_count_terms_t* terms, real_t k_min,
                      real_t k_max, size_t k_count, real_t w0, real_t wa);

/** Caller-owned scalar output arrays, indexed directly by ell. All arrays
 * have capacity rows. Supply cross for the optional phi-T and phi-E
 * spectra in microkelvin and gradients for the eight scalar gradient
 * spectra in microkelvin squared. The returned lmax is the last populated order.
 */
typedef struct {
  size_t capacity;
  cmb_point_t *lqc, *gr;
  struct camb_lensing_cross_t* cross;
  struct camb_gradient_pair_t* gradients;
  int lmax;
  camb_window_sink_t covariance; /**< Optional upper-triangle receiver at ell 2 through lens_lmax, including the scalar
                                    padding band. */
  camb_bispectrum_sink_t lqc_bispectrum,
      gr_bispectrum; /**< Optional scalar streams delivered before tensor addition. */
} cmb_scalar_band_t;

/** Size each output buffer for cmb_project_c_scalar_band, including multipoles zero and one.
 * @param options Requested multipole and scalar projection limits.
 * @return Row count, an upper bound for automatic INI limits, or zero for invalid bounds.
 */
size_t cmb_scalar_capacity(const cmb_options_t* options);

/** Project scalar spectra without changing the requested options.
 * Use rows 2 through band->lmax after success. Raw CMB power is in microkelvin squared and
 * lensing potential power is dimensionless.
 * @param options Cosmology, numerical settings and output options.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param band Distinct caller-owned buffers of cmb_scalar_capacity() rows and the resulting limit.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int cmb_project_c_scalar_band(const cmb_options_t* options, const cmb_primordial_t* primordial,
                              cmb_scalar_band_t* band);

/** Project a fixed band through options->lmax. Use cmb_project_c_scalar_band for automatic limits or cross-spectra.
 * @param options Cosmology, numerical settings and output options.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param rows LQC output of options->lmax + 1 rows in the units of cmb_project_c_scalar_band.
 * @param gr Separate GR output of the same size.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int cmb_project_c_scalar(const cmb_options_t* options, const cmb_primordial_t* primordial, cmb_point_t* rows,
                         cmb_point_t* gr);

/** Compute and print the scalar spectra and requested auxiliary observables.
 * @param options Cosmology, numerical settings and output options.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_c_scalar(const cmb_options_t* options, const cmb_primordial_t* primordial);
/** Print the scalar solution on each nested grid and the final grid.
 * For flat linear runs each interval count must divide the next, including the final k_count − 1.
 * @param options Cosmology, numerical settings and output options.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param coarse Increasing odd sample counts, or NULL for only the final grid.
 * @param levels Number of entries in @p coarse.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_c_scalar_grids(const cmb_options_t* options, const cmb_primordial_t* primordial, const size_t* coarse,
                             size_t levels);

/** Print unlensed tensor spectra on an independent CAMB grid.
 * @param options Includes the geometry, source limit and positive phase limit.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_tensors(const cmb_options_t* options, const cmb_primordial_t* primordial);

/** Print unlensed compensated vector spectra with scalar primordial weighting.
 * @param options Cosmology, numerical settings and output options.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param shear Initial vector shear amplitude.
 * @param stress Initial magnetic anisotropic stress in units of the photon density.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_vectors(const cmb_options_t* options, const cmb_primordial_t* primordial, real_t shear, real_t stress);
/** Print matter transfer columns and finite-band sigma8 at the requested redshifts.
 * @param options Includes the CAMB matter grid and requested epochs.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_transfer_profile(const cmb_options_t* options, const cmb_primordial_t* primordial);

/** Print paired matter power spectra on the specified wavenumber grid.
 * Evolve to the requested redshift directly. When a transfer request is
 * present, use its field, sharp-band flag and radius on this grid.
 * @param options Includes the projection grid and optional nonlinear model.
 * @param primordial Tabulated primordial spectra, or NULL for the configured power law.
 * @param redshift Nonnegative redshift of the requested epoch.
 * @param second_order Nonzero to report second-order amplitude ratios.
 * @param sigma_radius_h_mpc Top-hat radius in Mpc/h, or zero to omit the rms.
 * @return Zero on success and nonzero if computation or output fails.
 */
int cmb_print_matter_power(const cmb_options_t* options, const cmb_primordial_t* primordial, real_t redshift,
                           int second_order, real_t sigma_radius_h_mpc);

#endif
