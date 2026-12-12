#ifndef CMB_H
#define CMB_H

#include <constants.h>
#include <camb/camb_initial_power.h>
#include <camb/camb_halofit.h>
#include <derived_store.h>

typedef struct {
  double hubble, omega_b, omega_c, tau;
  double sum_mnu, neff, helium_y, temperature, accuracy;
} cmb_cosmology_t;

typedef struct {
  double tt, ee, bb, te, phi_phi;
} cmb_point_t;

struct camb_external_nonlinear_t;
struct camb_scalar_initial_condition_t;

typedef struct {
  double k_min, k_max, w0, wa, omk;
  double lensing_amplitude;
  int lensing_amplitude_set;
  camb_hmcode_feedback_t feedback;
  size_t k_count;
  int lens_lmax, tensors;
  camb_halofit_version_t halofit;
  const struct camb_external_nonlinear_t *external_nonlinear;
  const camb_initial_power_law_t *power_law;
  unsigned workers;
  unsigned limber_phi_lmin;
  int acoustic_grid;
  int print_lens_cross;
  int print_transfers;
  int full_radiation;
  int lens_template;
} cmb_c_projection_t;

/* Value 1 retains the original baseline selection in every family. */
enum {
  CMB_LOW_TT_EE = 1,
  CMB_LOW_TT,
  CMB_LOW_EE,
  CMB_LOW_BB,
  CMB_LOW_EEBB,
  CMB_LOW_TT_BB,
  CMB_LOW_TT_EEBB
};
enum { CMB_LENSING_FULL = 1, CMB_LENSING_MARGINAL };
enum {
  CMB_PLIK_TTTEEE = 1,
  CMB_PLIK_TT,
  CMB_PLIK_LITE_TTTEEE,
  CMB_PLIK_LITE_TT
};

typedef struct {
  const cmb_c_projection_t *c_projection;
  const struct camb_scalar_initial_condition_t *scalar_initial;
  const char *planck_root;
  const char *planck_sha256;
  const char *nuisance;
  int (*cancelled)(void);
  cmb_cosmology_t cosmology;
  double a_planck;
  int lmax, print_points;
  /* Zero disables a family. Otherwise use the corresponding selection above. */
  int planck_low, planck_lensing, planck_plik;
  int a_planck_set, exponential_reionization;
  const camb_exp_reionization_t *exponential_profile;
  double tanh_reionization_width;
  double fixed_reionization_redshift;
  const double *reionization_fraction;
  int omit_helium_second;
  const camb_helium_reionization_t *helium_reionization;
} cmb_options_t;

typedef struct {
  double commander, simall, lensing, plik, total;
} cmb_planck_loglike_t;

/** Evaluate the selected PR3 products on two sets of raw C_l, indexed by
 * ell up to options->lmax inclusive. Each spectrum has count rows. Supply
 * the extracted plc_3.0 root and optional nuisance JSON via options.
 * Unselected components are zero. On failure neither output is changed. */
int cmb_planck_evaluate(const cmb_options_t *options, const cmb_point_t *lqc,
			const cmb_point_t *gr, size_t count,
			cmb_planck_loglike_t out[2]);

/** Re-evaluate the selected PR3 products on a paired Flow --points JSONL
 * stream. Both solutions must cover the same complete range from ell=2. */
int cmb_print_planck_file(const cmb_options_t *options, const char *path);

/** Print the CMB history and an optional BAO row at positive bao_redshift.
 * A zero bao_redshift omits the BAO row. Returns nonzero on failure.
 */
int cmb_print_history(const cmb_options_t *options, double omk, double w0,
		      double wa, double bao_redshift);
struct camb_source_window_t;
struct camb_count_terms_t;

struct camb_gaussian_window_t;

int cmb_print_21cm(const cmb_options_t *options,
		   const derived_primordial_t *primordial,
		   const camb_initial_power_law_t *power_law,
		   const struct camb_gaussian_window_t *line,
		   const struct camb_gaussian_window_t *other, double k_min,
		   double k_max, size_t k_count, double w0, double wa,
		   unsigned line_terms);

int cmb_print_windows(const cmb_options_t *options,
		      const derived_primordial_t *primordial,
		      const camb_initial_power_law_t *power_law,
		      const struct camb_source_window_t *counts,
		      const struct camb_source_window_t *lensing,
		      const struct camb_count_terms_t *terms, double k_min,
		      double k_max, size_t k_count, double w0, double wa);

/** Project paired C spectra into caller-owned arrays of output_lmax + 1 rows.
 * The spectra use raw microkelvin squared, with dimensionless phi-phi.
 * Returns zero on success. Discard both arrays on failure.
 */
int cmb_project_c_scalar(const cmb_options_t *options,
			 const derived_primordial_t *primordial,
			 cmb_point_t *rows, cmb_point_t *gr);

int cmb_print_c_scalar(const cmb_options_t *options,
		       const derived_primordial_t *primordial);
/** Unlensed, compensated vector mode with CAMB's scalar primordial spectrum. */
int cmb_print_vectors(const cmb_options_t *options,
		      const derived_primordial_t *primordial, double shear,
		      double stress);
/* Caller holds the cooperative database lock and has verified primordial. */
int cmb_evaluate(const char *dbpath, const char *source_run,
		 const derived_primordial_t *primordial,
		 const cmb_options_t *options);

/** Print paired linear matter power at redshift, with optional CAMB
 * second-order amplitude ratios. Supply the k grid and optional power law
 * through options->c_projection. Returns zero on success.
 */
int cmb_print_matter_power(const cmb_options_t *options,
			   const derived_primordial_t *primordial,
			   double redshift, int second_order,
			   double sigma_radius_h_mpc);

#endif
