#ifndef LATE_BACKGROUND_H
#define LATE_BACKGROUND_H
#include <constants.h>
#include <angular_transfer.h>
#define LATE_ABI 1
/* Post-annihilation radiation. For positive sum_mnu, use CAMB's single
 * heated massive species and assign the residual N_eff to massless species.
 * Masses too small to resolve above the radiation floor remain massless. */
typedef struct {
  double hubble, omega_b, omega_c, temperature, neff, sum_mnu;
} late_cosmology_t;

typedef struct {
  double omega_gamma, omega_nu_massless, omega_nu_massive_today, omega_lambda;
  double neutrino_temperature_ev, hydrogen_density_factor_m3;
} late_summary_t;

/* Densities and pressure in units of rho_crit(h=1)c^2; eta and sound
 * horizon in Mpc, H in km/s/Mpc, age in Gyr. */
typedef struct {
  double a, hubble, conformal_hubble, eta, age_gyr, sound_horizon, chi,
      angular_distance;
  double rho_gamma, rho_b, rho_c, rho_nu, p_nu, rho_lambda, sound_speed_over_c;
} late_point_t;

typedef struct {
  double a, xe, baryon_temperature, electron_density_m3, opacity_mpc_inv;
  double tau, transmission, visibility_mpc_inv;
} thermo_point_t;

EXPORT_API int late_abi(void);
EXPORT_API int late_from_transfer(const cosmology_t *in, size_t size,
				  late_cosmology_t *out, size_t outsize);
/* a strictly increasing, >=1e-12 and <=1; final node exactly 1.
 * Caller owns arrays. No I/O. Failed calls must discard outputs. */
EXPORT_API int late_background(const late_cosmology_t *c, size_t size,
			       const double *a, size_t n,
			       late_summary_t *summary, size_t summarysize,
			       late_point_t *out, size_t outsize);
/* Supplied x_e=n_e/n_H and T_b in kelvin on the same axis. Interpolate x_e
 * linearly in log(a); integrate tau to today. Y is helium mass fraction.
 * Caller owns all arrays and must discard out after a failed call.
 * The supplied history controls the optical depth. */
EXPORT_API int late_thermodynamics(const late_cosmology_t *c, size_t size,
				   double Y, const double *a, const double *xe,
				   const double *tb, size_t n,
				   thermo_point_t *out, size_t outsize);
/** Compute a flat background with w(a)=w0+wa*(1-a). Arguments and
 * return values follow late_background. The rho_lambda column gives
 * the time-dependent dark energy density and omega_lambda its value today.
 */
int camb_late_background_cpl(const late_cosmology_t *cosmology, double w0,
			     double wa, const double *a, size_t count,
			     late_summary_t *summary, late_point_t *out);

/** Evaluate a CPL background with present curvature density fraction omk.
 * chi is radial comoving distance. angular_distance includes spatial curvature.
 * The array constraints and error behavior match late_background.
 */
int camb_late_background_curved(const late_cosmology_t *cosmology, double omk,
				double w0, double wa, const double *a,
				size_t count, late_summary_t *summary,
				late_point_t *out);

/** Return the physical angular diameter distance in Mpc between redshifts.
 * Both redshifts must be nonnegative and within the supported scale-factor
 * domain. CAMB returns zero when source_z is less than observer_z + 1e-4.
 * Returns zero on success or one on failure. Failure leaves distance unchanged.
 */
int camb_angular_diameter_distance_between(const late_cosmology_t *cosmology,
					   double omk, double w0, double wa,
					   double observer_z, double source_z,
					   double *distance);

/** Signed times from source to observer, and physical angular diameter distance. */
typedef struct {
  double conformal_time_mpc, elapsed_gyr, angular_diameter_mpc;
} camb_background_interval_t;

/** Evaluate the interval between nonnegative redshifts. Reversing the
 * endpoints negates both times. Angular distance follows CAMB's source cutoff.
 * Returns one on failure and leaves out unchanged.
 */
int camb_background_interval(const late_cosmology_t *cosmology, double omk,
			     double w0, double wa, double observer_z,
			     double source_z, camb_background_interval_t *out);

/** Expansion and observer-to-source distances at one redshift. */
typedef struct {
  double hubble_km_s_mpc;
  double radial_mpc, transverse_mpc, angular_diameter_mpc, luminosity_mpc;
  double bao_volume_mpc;
  double conformal_time_mpc, age_gyr, sound_horizon_mpc;
} camb_background_distances_t;

/** Evaluate CAMB's distances for z >= 0. Return one on failure and leave out unchanged. */
int camb_background_distances(const late_cosmology_t *cosmology, double omk,
			      double w0, double wa, double z,
			      camb_background_distances_t *out);

/** Invert conformal time in Mpc from the minimum supported scale factor to
 * today. Returns one on failure and leaves redshift unchanged.
 */
int camb_redshift_at_conformal_time(const late_cosmology_t *cosmology,
				    double omk, double w0, double wa,
				    double eta, double *redshift);

/** Matter–radiation equality with massive neutrinos counted as relativistic
 * in the equality condition. Units are Mpc and inverse Mpc.
 */
typedef struct {
  double redshift, wavenumber_mpc_inv, conformal_time_mpc, sound_horizon_mpc;
} camb_matter_radiation_equality_t;

/** Return zero on success or one on failure. Failure leaves out unchanged. */
int camb_matter_radiation_equality(const late_cosmology_t *cosmology,
				   double omk, double w0, double wa,
				   camb_matter_radiation_equality_t *out);

/** Compute CAMB's CosmoMC acoustic scale approximation in radians.
 * Returns zero on success or one on failure. Failure leaves theta unchanged.
 */
int camb_cosmomc_theta(const late_cosmology_t *cosmology, double omk, double w0,
		       double wa, double *theta);
/** Solve for H0 in km/s/Mpc using CAMB's default 10–100 search interval.
 * The input cosmology supplies the physical densities and temperature.
 * Returns one on failure and leaves hubble unchanged.
 */
int camb_hubble_from_cosmomc_theta(const late_cosmology_t *cosmology,
				   double omk, double w0, double wa,
				   double theta, double *hubble);

EXPORT_API int late_check(double *max_analytic_relative_error,
			  double *max_thermo_relative_error,
			  double *max_massive_limit_relative_error);
#endif
