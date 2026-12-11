#ifndef LATE_BACKGROUND_H
#define LATE_BACKGROUND_H
#include <constants.h>
#include <helpers/real.h>
/** Post-annihilation radiation. For positive sum_mnu, use CAMB's single
 * heated massive species and assign the residual N_eff to massless species.
 * Masses too small to resolve above the radiation floor remain massless.
 */
typedef struct {
  real_t hubble, omega_b, omega_c, temperature, neff, sum_mnu;
} late_cosmology_t;

/** Present physical densities, neutrino temperature in eV and hydrogen density normalization. */
typedef struct {
  real_t omega_gamma, omega_nu_massless, omega_nu_massive_today, omega_lambda;
  real_t neutrino_temperature_ev, hydrogen_density_factor_m3;
} late_summary_t;

/** One expansion sample. Densities and pressure use rho_crit(h=1)c².
 * Conformal time and distances are in Mpc, H in km/s/Mpc and age in Gyr.
 */
typedef struct {
  real_t a, hubble, conformal_hubble, eta, age_gyr, sound_horizon, chi, angular_distance;
  real_t rho_gamma, rho_b, rho_c, rho_nu, p_nu, rho_lambda, sound_speed_over_c;
} late_point_t;

/** Ionization, baryon temperature in kelvin and Thomson scattering at one scale factor. */
typedef struct {
  real_t a, xe, baryon_temperature, electron_density_m3, opacity_mpc_inv;
  real_t tau, transmission, visibility_mpc_inv;
} thermo_point_t;

/** a strictly increasing, >=1e-12 and <=1; final node exactly 1.
 * Caller owns arrays. No I/O. Failed calls must discard outputs.
 * @param c Late cosmology parameters.
 * @param size Expected byte size of `*c` (`sizeof(late_cosmology_t)`).
 * @param a Scale-factor grid.
 * @param n Number of nodes in `a`.
 * @param summary Output present-day density summary.
 * @param summarysize Expected byte size of `*summary` (`sizeof(late_summary_t)`).
 * @param out Caller-owned background point array of length `n`.
 * @param outsize Expected byte size of `out[0]` (`sizeof(late_point_t)`).
 * @return 0 on success, 1 on failure.
 */
int late_background(const late_cosmology_t* c, size_t size, const real_t* a, size_t n, late_summary_t* summary,
                    size_t summarysize, late_point_t* out, size_t outsize);

/** Supplied x_e=n_e/n_H and T_b in kelvin on the same axis. Interpolate x_e
 * linearly in log(a); integrate tau to today. Y is helium mass fraction.
 * Caller owns all arrays and must discard out after a failed call.
 * The supplied history controls the optical depth.
 * @param c Late cosmology parameters.
 * @param size Expected byte size of `*c` (`sizeof(late_cosmology_t)`).
 * @param Y Helium mass fraction.
 * @param a Strictly increasing scale-factor grid ending at 1.
 * @param xe Free-electron fraction `n_e / n_H` at each node.
 * @param tb Positive baryon temperature in K at each node.
 * @param n Number of grid nodes.
 * @param out Caller-owned thermodynamics output array of length `n`.
 * @param outsize Expected byte size of `out[0]` (`sizeof(thermo_point_t)`).
 * @return 0 on success, 1 on failure.
 */
int late_thermodynamics(const late_cosmology_t* c, size_t size, real_t Y, const real_t* a, const real_t* xe,
                        const real_t* tb, size_t n, thermo_point_t* out, size_t outsize);

/** Compute a flat background with w(a)=w0+wa*(1-a). Arguments and
 * return values follow late_background. The rho_lambda column gives
 * the time-dependent dark energy density and omega_lambda its value today.
 * @param cosmology Late cosmology parameters.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param a Strictly increasing scale-factor grid ending at 1.
 * @param count Number of nodes in `a`.
 * @param summary Output present-day density summary.
 * @param out Caller-owned background point array of length `count`.
 * @return 0 on success, 1 on failure.
 */
int camb_late_background_cpl(const late_cosmology_t* cosmology, real_t w0, real_t wa, const real_t* a, size_t count,
                             late_summary_t* summary, late_point_t* out);

/** Evaluate a CPL background with present curvature density fraction omk.
 * chi is radial comoving distance. angular_distance includes spatial curvature.
 * The array constraints and error behavior match late_background.
 * @param cosmology Late cosmology parameters.
 * @param omk Present curvature density fraction.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param a Strictly increasing scale-factor grid ending at 1.
 * @param count Number of nodes in `a`.
 * @param summary Output present-day density summary.
 * @param out Caller-owned background point array of length `count`.
 * @return 0 on success, 1 on failure.
 */
int camb_late_background_curved(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, const real_t* a,
                                size_t count, late_summary_t* summary, late_point_t* out);

/** Return the physical angular diameter distance in Mpc between redshifts.
 * Both redshifts must be nonnegative and within the supported scale-factor
 * domain. CAMB returns zero when source_z is less than observer_z + 1e-4.
 * Returns zero on success or one on failure. Failure leaves distance unchanged.
 * @param cosmology Late cosmology parameters.
 * @param omk Present curvature density fraction.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param observer_z Nonnegative observer redshift.
 * @param source_z Nonnegative source redshift.
 * @param distance Output physical angular diameter distance in Mpc.
 * @return 0 on success, 1 on failure.
 */
int camb_angular_diameter_distance_between(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa,
                                           real_t observer_z, real_t source_z, real_t* distance);

/** Signed times from source to observer, and physical angular diameter
 * distance. */
typedef struct {
  real_t conformal_time_mpc, elapsed_gyr, angular_diameter_mpc;
} camb_background_interval_t;

/** Evaluate the interval between nonnegative redshifts. Reversing the
 * endpoints negates both times. Angular distance follows CAMB's source cutoff.
 * Returns one on failure and leaves out unchanged.
 * @param cosmology Late cosmology parameters.
 * @param omk Present curvature density fraction.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param observer_z Nonnegative observer redshift.
 * @param source_z Nonnegative source redshift.
 * @param out Output interval structure.
 * @return 0 on success, 1 on failure.
 */
int camb_background_interval(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, real_t observer_z,
                             real_t source_z, camb_background_interval_t* out);

/** Expansion and observer-to-source distances at one redshift. */
typedef struct {
  real_t hubble_km_s_mpc;
  real_t radial_mpc, transverse_mpc, angular_diameter_mpc, luminosity_mpc;
  real_t bao_volume_mpc;
  real_t conformal_time_mpc, age_gyr, sound_horizon_mpc;
} camb_background_distances_t;

/** Evaluate CAMB's distances for z >= 0. Return one on failure and leave out
 * unchanged.
 * @param cosmology Late cosmology parameters.
 * @param omk Present curvature density fraction.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param z Nonnegative redshift.
 * @param out Output distances structure.
 * @return 0 on success, 1 on failure.
 */
int camb_background_distances(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, real_t z,
                              camb_background_distances_t* out);

/** Invert conformal time in Mpc from the minimum supported scale factor to
 * today. Returns one on failure and leaves redshift unchanged.
 * @param cosmology Late cosmology parameters.
 * @param omk Present curvature density fraction.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param eta Positive conformal time in Mpc within the supported scale-factor domain.
 * @param redshift Output redshift corresponding to `eta`.
 * @return 0 on success, 1 on failure.
 */
int camb_redshift_at_conformal_time(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, real_t eta,
                                    real_t* redshift);

/** Matter–radiation equality with massive neutrinos counted as relativistic
 * in the equality condition. Units are Mpc and inverse Mpc.
 */
typedef struct {
  real_t redshift, wavenumber_mpc_inv, conformal_time_mpc, sound_horizon_mpc;
} camb_matter_radiation_equality_t;

/** Compute matter-radiation equality quantities counting all neutrinos as relativistic.
 * Failure leaves out unchanged.
 * @param cosmology Late cosmology parameters.
 * @param omk Present curvature density fraction.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param out Output equality epoch, horizon wavenumber, conformal time, and sound horizon.
 * @return 0 on success, 1 on failure.
 */
int camb_matter_radiation_equality(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa,
                                   camb_matter_radiation_equality_t* out);

/** Compute CAMB's CosmoMC acoustic scale approximation in radians.
 * Returns zero on success or one on failure. Failure leaves theta unchanged.
 * @param cosmology Late cosmology parameters.
 * @param omk Present curvature density fraction.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param theta Output acoustic angle in radians.
 * @return 0 on success, 1 on failure.
 */
int camb_cosmomc_theta(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, real_t* theta);
/** Solve for H0 in km/s/Mpc using CAMB's default 10–100 search interval.
 * The input cosmology supplies the physical densities and temperature.
 * Returns one on failure and leaves hubble unchanged.
 * @param cosmology Base cosmology parameters.
 * @param omk Present curvature density fraction.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param theta Target CosmoMC acoustic angle in radians.
 * @param hubble Output H0 in km/s/Mpc.
 * @return 0 on success, 1 on failure.
 */
int camb_hubble_from_cosmomc_theta(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, real_t theta,
                                   real_t* hubble);

/** Run analytic background, optical-depth, and massive-neutrino limit self-checks.
 * @param max_analytic_relative_error Output maximum relative analytic distance error.
 * @param max_thermo_relative_error Output maximum relative thermodynamics optical-depth error.
 * @param max_massive_limit_relative_error Output maximum massive-neutrino limit relative error.
 * @return 0 if all self-checks pass within tolerances, 1 on failure or NULL output.
 */
int late_check(real_t* max_analytic_relative_error, real_t* max_thermo_relative_error,
               real_t* max_massive_limit_relative_error);
#endif
