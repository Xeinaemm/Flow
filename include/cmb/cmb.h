#ifndef CMB_H
#define CMB_H

#include <camb/camb_dark_energy.h>
#include <camb/camb_halofit.h>
#include <camb/camb_initial_power.h>
#include <camb/camb_neutrino.h>
#include <camb/camb_recfast.h>
#include <camb/camb_transfer.h>
#include <constants.h>
#include <helpers/real.h>
#include <stdio.h>

typedef struct {
  real_t hubble, omega_b, omega_c, tau;
  real_t sum_mnu, neff, helium_y, temperature, accuracy;
  unsigned massive_neutrinos; /* Equal-mass species. Zero selects the default. */
  camb_neutrino_hierarchy_t neutrino_hierarchy;
  real_t sterile_mass_ev;                              /* Effective sterile mass, excluded from sum_mnu. */
  const camb_recfast_options_t* recfast;               /* NULL selects CAMB defaults. */
  const camb_dark_energy_options_t* dark_energy;       /* Optional fluid, PPF or axion settings. */
  const camb_neutrino_partition_t* neutrino_partition; /* Borrowed, explicit groups. */
  real_t hierarchy_boost;                              /* lAccuracyBoost, zero follows accuracy. */
  int fast_polarization, fast_reionization;            /* Invert CAMB's accurate_* defaults. */
} cmb_cosmology_t;

static inline camb_neutrino_settings_t cmb_neutrino_settings(const cmb_cosmology_t* c) {
  return (camb_neutrino_settings_t){c->neutrino_hierarchy, c->massive_neutrinos, c->sterile_mass_ev,
                                    c->neutrino_partition};
}

static inline unsigned cmb_massive_species(const cmb_cosmology_t* c) {
  camb_neutrino_partition_t partition;
  return camb_neutrino_partition(cmb_neutrino_settings(c), c->sum_mnu, c->neff, &partition) ? 0 : partition.species;
}

typedef struct {
  real_t tt, ee, bb, te, phi_phi;
} cmb_point_t;

/* Dimensionless primordial spectra. k is measured in inverse Mpc. */
typedef struct {
  real_t k, scalar, tensor, gr_scalar, gr_tensor;
} cmb_primordial_point_t;

typedef struct {
  size_t node_count;
  cmb_primordial_point_t* rows;
} cmb_primordial_t;

/** Read ascending whitespace-separated k, scalar, optional tensor and an
 * optional second scalar/tensor pair. Both solutions share a single pair
 * when only two or three columns are supplied. Release loaded rows with
 * cmb_primordial_release. On error the empty output is unchanged. */
int cmb_primordial_read(FILE* stream, cmb_primordial_t* out);
void cmb_primordial_release(cmb_primordial_t* table);

struct camb_external_nonlinear_t;
struct camb_scalar_initial_condition_t;
struct camb_evolution_grid;
struct camb_lensing_cross_t;

typedef struct {
  real_t k_min, k_max, w0, wa, omk;
  real_t lensing_amplitude;
  int lensing_amplitude_set;
  camb_hmcode_feedback_t feedback;
  size_t k_count;
  int lens_lmax, tensors;
  int use_sampled_limit; /* Resolve the lensed INI endpoint on the angular grid. */
  camb_halofit_version_t halofit;
  const struct camb_external_nonlinear_t* external_nonlinear;
  const camb_initial_power_law_t* power_law;
  unsigned workers;
  unsigned limber_phi_lmin;
  int acoustic_grid;
  real_t camb_max_k_eta;   /* Positive selects CAMB sampling. */
  int spin_lmax;           /* Source limit for tensors or vectors, before output trimming.
                            */
  real_t tensor_max_k_eta; /* Zero selects the tensor phase limit from lmax. */
  int accurate_bb;         /* Full-sky integration with CAMB sampling. */
  int print_lens_cross;
  int print_transfers;
  int high_precision_transfer;             /* CAMB transfer_high_precision. */
  const camb_transfer_request_t* transfer; /* Optional matter outputs. */
  int full_radiation;
  int integrate_massive; /* CAMB Nu_int, without the late massive fluid switch.
                          */
  int lens_template;
  int omit_cl_template;   /* Do not subtract the adiabatic Cl spline template. */
  real_t nonlinear_k_max; /* Mpc^-1, zero uses the model's automatic support. */
  real_t sample_boost;    /* lSampleBoost, zero follows accuracy. */
} cmb_c_projection_t;

/* Value 1 retains the original baseline selection in every family. */
enum { CMB_LOW_TT_EE = 1, CMB_LOW_TT, CMB_LOW_EE, CMB_LOW_BB, CMB_LOW_EEBB, CMB_LOW_TT_BB, CMB_LOW_TT_EEBB };
enum { CMB_LENSING_FULL = 1, CMB_LENSING_MARGINAL };
enum { CMB_PLIK_TTTEEE = 1, CMB_PLIK_TT, CMB_PLIK_LITE_TTTEEE, CMB_PLIK_LITE_TT };

typedef struct {
  const cmb_c_projection_t* c_projection;
  const struct camb_scalar_initial_condition_t* scalar_initial;
  const char* planck_root;
  const char* nuisance;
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

typedef struct {
  real_t commander, simall, lensing, plik, total;
} cmb_planck_loglike_t;

/** Evaluate the selected PR3 products on two sets of raw C_l, indexed by
 * ell up to options->lmax inclusive. Each spectrum has count rows. Supply
 * the extracted plc_3.0 root and optional nuisance JSON via options.
 * Unselected components are zero. On failure neither output is changed. */
int cmb_planck_evaluate(const cmb_options_t* options, const cmb_point_t* lqc, const cmb_point_t* gr, size_t count,
                        cmb_planck_loglike_t out[2]);

/** Print the selected PR3 channel blocks and nuisance names, or evaluate
 * a single packed text/FITS vector as described by planck_clik_read. */
int cmb_print_planck_layout(const cmb_options_t* options);
int cmb_print_planck_vector(const cmb_options_t* options, const char* path);

/** Re-evaluate the selected PR3 products on a paired Flow --points JSONL
 * stream. Both solutions must cover the same complete range from ell=2. */
int cmb_print_planck_file(const cmb_options_t* options, const char* path);

/** Print the present-day raw transfers of a scalar k mode (Mpc^-1).
 * An evolution_grid selects individual epochs in the requested order.
 * Otherwise print_points enables the standard grid and its sources. */
int cmb_print_time_evolution(const cmb_options_t* options, real_t omk, real_t w0, real_t wa, real_t k,
                             int full_radiation, int integrate_massive);

/** Print the CMB history and an optional BAO row at positive bao_redshift.
 * A zero bao_redshift omits the BAO row. Returns nonzero on failure.
 */
int cmb_print_history(const cmb_options_t* options, real_t omk, real_t w0, real_t wa, real_t bao_redshift);
struct camb_source_window_t;
struct camb_count_terms_t;

struct camb_gaussian_window_t;

int cmb_print_21cm(const cmb_options_t* options, const cmb_primordial_t* primordial,
                   const camb_initial_power_law_t* power_law, const struct camb_gaussian_window_t* line,
                   const struct camb_gaussian_window_t* other, real_t k_min, real_t k_max, size_t k_count, real_t w0,
                   real_t wa, unsigned line_terms);

int cmb_print_windows(const cmb_options_t* options, const cmb_primordial_t* primordial,
                      const camb_initial_power_law_t* power_law, const struct camb_source_window_t* counts,
                      const struct camb_source_window_t* lensing, const struct camb_count_terms_t* terms, real_t k_min,
                      real_t k_max, size_t k_count, real_t w0, real_t wa);

/** Caller-owned scalar output arrays, indexed directly by ell. All arrays
 * have capacity rows. Supply cross for the optional phi-T and phi-E
 * spectra in microkelvin. The returned lmax is the last populated order.
 */
typedef struct {
  size_t capacity;
  cmb_point_t *lqc, *gr;
  struct camb_lensing_cross_t* cross;
  int lmax;
} cmb_scalar_band_t;

/** Number of rows to allocate per output for cmb_project_c_scalar_band.
 * Includes ell=0 and 1. For a sampled INI limit this is an upper bound
 * before the angular grid is known. Returns zero for invalid bounds. */
size_t cmb_scalar_capacity(const cmb_options_t* options);

/** Project scalar spectra without changing the requested options.
 * Set primordial to NULL for an analytic power law. Supply separate buffers
 * of at least cmb_scalar_capacity(options) rows. On success, use orders
 * 2 through band->lmax. Raw CMB power is in microkelvin squared and
 * potential power is dimensionless. On failure discard all output rows.
 * Returns zero on success and nonzero on failure. */
int cmb_project_c_scalar_band(const cmb_options_t* options, const cmb_primordial_t* primordial,
                              cmb_scalar_band_t* band);

/** Project a fixed band through options->lmax into two distinct arrays
 * of options->lmax + 1 rows each. For automatic INI endpoints or lens
 * cross spectra use cmb_project_c_scalar_band. Units and status match it.
 */
int cmb_project_c_scalar(const cmb_options_t* options, const cmb_primordial_t* primordial, cmb_point_t* rows,
                         cmb_point_t* gr);

int cmb_print_c_scalar(const cmb_options_t* options, const cmb_primordial_t* primordial);
/** Print one full scalar result per grid, including the final projection.
 * For flat linear spectra, coarse[0..levels) lists increasing odd sizes.
 * Each interval count divides the next, including the final k_count - 1.
 * Passing NULL and zero is equivalent to cmb_print_c_scalar. */
int cmb_print_c_scalar_grids(const cmb_options_t* options, const cmb_primordial_t* primordial, const size_t* coarse,
                             size_t levels);

/** Print unlensed tensor spectra on an independent flat CAMB grid.
 * Supply a positive camb_max_k_eta, the same as for standalone vectors. */
int cmb_print_tensors(const cmb_options_t* options, const cmb_primordial_t* primordial);

/** Unlensed, compensated vector mode with CAMB's scalar primordial spectrum. */
int cmb_print_vectors(const cmb_options_t* options, const cmb_primordial_t* primordial, real_t shear, real_t stress);
/** Use CAMB's matter grid and requested redshifts without projecting
 * angular spectra. Output native transfer columns and finite-band sigma8. */
int cmb_print_transfer_profile(const cmb_options_t* options, const cmb_primordial_t* primordial);

/** Print paired linear matter power at redshift, with optional CAMB
 * second-order amplitude ratios. Supply the k grid and optional power law
 * through options->c_projection. Returns zero on success.
 */
int cmb_print_matter_power(const cmb_options_t* options, const cmb_primordial_t* primordial, real_t redshift,
                           int second_order, real_t sigma_radius_h_mpc);

#endif
