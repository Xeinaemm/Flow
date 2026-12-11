#ifndef CAMB_HMCODE_H
#define CAMB_HMCODE_H

#include <constants.h>
#include <camb/camb_halofit.h>
#include <camb/camb_initial_power.h>

typedef struct {
  double linear_threshold;
  double virial_overdensity;
} camb_hmcode_collapse_t;

/**
 * Evaluate the Mead (2017) spherical-collapse fits used by HMcode 2020.
 * a is the scale factor, growth is the linear growing mode normalized to a
 * in matter domination, and accumulated_growth is its integral over log(a).
 * omega_m is the matter density fraction at a and neutrino_fraction is the
 * present massive-neutrino fraction of matter. Both outputs are dimensionless.
 * Return zero on success or one on invalid input, leaving out untouched.
 */
int camb_hmcode_collapse(double a, double growth, double accumulated_growth,
			 double omega_m, double neutrino_fraction,
			 camb_hmcode_collapse_t *out);

typedef struct {
  double growth;
  double accumulated_growth;
  double omega_m;
} camb_hmcode_growth_t;

/**
 * Evolve HMcode's scale-independent total-matter growing mode to model->a.
 * Uses the present matter and dark energy fractions and CPL w and wa.
 * The epoch must be in [1e-4, 1]. Return zero on success or one on failure,
 * leaving out untouched. All returned quantities are dimensionless.
 */
int camb_hmcode_growth(const camb_halofit_cosmology_t *model,
		       camb_hmcode_growth_t *out);

/**
 * Return the mass-normalized Fourier transform of a truncated NFW halo.
 * kr is wavenumber times the virial radius, and concentration is the ratio
 * of virial radius to scale radius. Invalid arguments produce NaN.
 */
double camb_hmcode_nfw_window(double kr, double concentration);

/**
 * Return the CAMB Sheth–Tormen mass density per unit peak height nu.
 * Peak height is the positive collapse threshold divided by the RMS density.
 * Invalid arguments produce NaN.
 */
double camb_hmcode_mass_function(double nu);

typedef struct {
  double peak_height;
  double mass;
  double virial_radius;
  double concentration;
} camb_hmcode_halo_t;

typedef enum {
  CAMB_HMCODE_VANILLA,
  CAMB_HMCODE_2015,
  CAMB_HMCODE_2016,
  CAMB_HMCODE_2020,
  CAMB_HMCODE_FEEDBACK_BASELINE,
  CAMB_HMCODE_FEEDBACK
} camb_hmcode_variant_t;

typedef struct {
  camb_hmcode_variant_t variant;
  double mean_density;
  double bloating;
  double damping_k;
  double neutrino_fraction;
  double baryon_fraction;
  double redshift;
  double log_agn_temperature;
} camb_hmcode_one_halo_t;

/**
 * Integrate the one-halo power on a caller-owned, ascending peak-height grid.
 * k and damping_k are in h/Mpc, radii in Mpc/h, masses in solar masses/h,
 * and mean_density uses the corresponding mass and volume units.
 * Return dimensionless Delta^2, or NaN on invalid inputs. The 2020 feedback
 * branch uses a baryon fraction of total matter and log10(AGN temperature/K).
 */
double camb_hmcode_one_halo(const camb_hmcode_one_halo_t *model,
			    const camb_hmcode_halo_t *halo, size_t count,
			    double k);

typedef struct {
  double sigma8;
  double sigma8_cold;
  double displacement;
  double displacement_100;
  double effective_index;
} camb_hmcode_power_moments_t;

/**
 * Combine a dimensionless one-halo term with CAMB's damped two-halo term.
 * k is in h/Mpc and displacements are in Mpc/h. linear is Delta^2 at the
 * requested epoch. wiggle is the signed oscillatory component of linear at
 * the same epoch. Return dimensionless total power or NaN on invalid input.
 */
double camb_hmcode_halo_power(camb_hmcode_variant_t variant,
			      const camb_hmcode_power_moments_t *moments,
			      double k, double linear, double wiggle,
			      double one_halo);

typedef struct {
  double rms;
  double effective_index;
} camb_hmcode_variance_t;

/**
 * Calculate the top-hat density RMS and local spectral index from an epoch's
 * dimensional linear spectrum. k is tabulated in h/Mpc, power in (Mpc/h)^3,
 * and radius is in Mpc/h. Returns one on invalid input or failed convergence,
 * leaving out untouched.
 */
int camb_hmcode_variance(const camb_power_table_t *power, double radius,
			 camb_hmcode_variance_t *out);

/**
 * Calculate the one-dimensional displacement RMS in Mpc/h. Use the same
 * spectrum units as for density variance. Radius zero selects the unfiltered
 * displacement. Returns one on invalid input or failed convergence.
 */
int camb_hmcode_displacement(const camb_power_table_t *power, double radius,
			     double *out);

/**
 * Build CAMB's log-mass halo grid from the variant's linear spectrum at model->a.
 * Spectrum units follow camb_hmcode_variance. Older fits require total-matter
 * sigma8 and a positive baryon_concentration. The feedback numerator uses
 * log_agn_temperature. The caller owns the fixed-size output and must discard
 * it on failure. Returns zero on success or one on failure.
 */
int camb_hmcode_halo_table(
    const camb_halofit_cosmology_t *model, camb_hmcode_variant_t variant,
    const camb_power_table_t *cold_power, double sigma8,
    double baryon_concentration, double log_agn_temperature,
    camb_hmcode_halo_t halo[CAMB_HMCODE_HALO_GRID_COUNT]);

typedef struct {
  double residual[CAMB_HMCODE_WIGGLE_GRID_COUNT];
} camb_hmcode_wiggles_t;

/**
 * Extract the dimensionless acoustic residual at the supplied spectrum epoch.
 * The total-matter spectrum is in (Mpc/h)^3 at k in h/Mpc. Inputs give h,
 * present matter and baryon fractions, CMB temperature in kelvin, and tilt.
 * Returns zero on success or one on failure, leaving out untouched.
 */
int camb_hmcode_wiggles(const camb_power_table_t *power, double h,
			double omega_m, double omega_b, double temperature,
			double scalar_index, camb_hmcode_wiggles_t *out);

/** Interpolate the signed Delta^2 residual at k in h/Mpc. */
double camb_hmcode_wiggle_at(const camb_hmcode_wiggles_t *wiggles, double k);

/**
 * Compute nonlinear amplitude ratios on k in h/Mpc for one epoch.
 * total_power and cold_power are dimensional linear spectra in (Mpc/h)^3.
 * Baryon fraction is relative to all matter and temperature is in kelvin.
 * Reads the feedback settings from model. Caller discards ratios on failure.
 */
int camb_hmcode_ratios(const camb_halofit_cosmology_t *model,
		       camb_hmcode_variant_t variant, double baryon_fraction,
		       double temperature, double scalar_index,
		       const camb_power_table_t *total_power,
		       const camb_power_table_t *cold_power, const double *k,
		       size_t count, double *ratios);

#endif
