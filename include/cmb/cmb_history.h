#ifndef CMB_HISTORY_H
#define CMB_HISTORY_H

#include <camb/camb_neutrino.h>
#include <cmb/cmb.h>
#include <equations.h>
#include <helpers/real.h>
#include <late_background.h>

/** Late-time radiation treatment for CMB sources, matter transfer or full evolution. */
typedef enum { CAMB_RADIATION_FULL, CAMB_RADIATION_CMB, CAMB_RADIATION_TRANSFER } camb_radiation_t;

/** Density and pressure of a massive neutrino group relative to its massless limit. */
typedef struct {
  real_t density, pressure; /**< Relative to this group's massless limit. */
} cmb_massive_thermal_t;

/** Mass and statistical weight of a thermal neutrino group. */
typedef struct {
  real_t mass_ratio; /**< m c^2 / (k_B T_nu0). */
  real_t weight;     /**< Fraction of the early massive neutrino energy density. */
} cmb_massive_state_t;

/** CAMB log-conformal-time grid shared by every k in an evolution. */
typedef struct {
  real_t first, log_step;
  size_t count;            /**< Number of thermal samples including today. */
  real_t start, peak, end; /**< Visibility maximum and end of recombination, Mpc. */
} camb_thermal_times_t;

/** Copy the solved window so rebuilding the thermal grid never depends on
 * the lifetime of the input options or on a coarse opacity interpolant. */
typedef struct {
  int uses_exponential, helium_second;
  camb_exp_reionization_t exponential;
  camb_helium_reionization_t helium;
  real_t helium_ratio, fraction, tanh_width;
  real_t midpoint, start, center, width;
} cmb_reionization_window_t;

/** Owned expansion, recombination and reionization arrays on a shared conformal-time axis.
 * Release the completed history with cmb_history_release.
 */
typedef struct {
  size_t count;
  late_summary_t summary;
  late_point_t* background;
  thermo_point_t* thermo;
  real_t* baryon_sound_speed2;                 /**< Pre-reionization adiabatic sound speed squared in units of c^2. */
  real_t *opacity_curvature, *sound_curvature; /**< Second conformal-time derivatives. */
  real_t* opacity_ddot;                        /**< Spline derivative of opacity_dot for time sources. */
  real_t* opacity_ddot_curvature;              /**< Cubic interpolation of the time-source second derivative. */
  camb_thermal_times_t times;
  camb_recfast_opacity_t* recfast_opacity; /**< Electron, gas and optional spin-temperature splines. */
  real_t helium_y, cmb_today_k, compton_today_s, opacity_today;
  cmb_reionization_window_t reionization;
  struct cmb_ionization_grid* ionization; /**< Read-only after mode setup. */
  real_t reionization_start_tau;          /**< Optical depth at the start of the ionization window. */
  real_t reionization_start_eta, reionization_end_eta;
  real_t reionization_redshift;
  real_t reionization_tau;        /**< CAMB profile integral without residual xe. */
  real_t reionization_excess_tau; /**< Extra attenuation of recombination photons. */
  real_t recombination_z_star, recombination_z_drag;
  real_t recombination_r_star_mpc, recombination_r_drag_mpc;
  real_t recombination_k_d_mpc_inv, recombination_theta_d;
  real_t recombination_theta_star, recombination_distance_star_mpc;
  int dynamical_dark_energy;
  camb_dark_energy_t dark_energy; /**< Borrows the caller's optional w(a) spline. */
  real_t spatial_curvature;       /**< Spatial K in Mpc^-2. */
  real_t bessel_integral_boost;   /**< Positive enables CAMB scalar k and time cutoffs. */
  unsigned limber_phi_lmin;       /**< Zero keeps exact radial lensing projection. */
  camb_radiation_t radiation;     /**< Late-time radiation streaming approximation. */
  real_t minimum_radiation_boost; /**< Zero uses the input hierarchy and time boosts unchanged. */
  int high_precision_transfer;    /**< Resolve matter features on the shared scalar source grid. */
  int nonadiabatic_transfer;      /**< Use the full large-scale transfer density for isocurvature modes. */
  int accurate_massive_transfer;  /**< Keep more high-k massive moments. */
  int transfer_only;              /**< No angular sources required for these k values. */
  int integrate_massive;          /**< Continue exact momentum integration into the cold regime. */
  unsigned neutrino_count;
  cmb_massive_state_t neutrinos[CAMB_MAX_NU_STATES];
  real_t massive_per_photon; /**< Relativistic energy density relative to photons. */
} cmb_history_t;

/** Evaluate the massive-neutrino background at a scalar integration stage.
 * @param history Initialized background with present-day mass ratios and weights.
 * @param a Scale factor at the stage.
 * @param groups Optional per-species results, one per massive group.
 * @return Total density and pressure relative to the combined massless limit.
 */
cmb_massive_thermal_t cmb_massive_background(const cmb_history_t* history, real_t a, cmb_massive_thermal_t* groups);

/** Select the common perturbation quadrature required by the heaviest species.
 * @param history Initialized background with present-day mass ratios.
 * @param accuracy Requested perturbation accuracy.
 * @param nodes Caller-owned array of CAMB_NEUTRINO_MAX_BINS nodes.
 * @return Number of populated nodes, or zero on invalid input or unsupported size.
 */
size_t cmb_history_neutrino_rule(const cmb_history_t* history, real_t accuracy, camb_neutrino_node_t* nodes);

/** Interpolate along one interval of the conformal-time history. Use the
 * secant on sparse histories lacking curvatures or when a cubic overshoots
 * below zero. The optional time derivative comes from the same polynomial.
 * @param history Background and thermal grid.
 * @param i Index of the left endpoint.
 * @param fraction Fractional conformal-time position in [0, 1].
 * @param left Left endpoint value.
 * @param right Right endpoint value.
 * @param second Optional second derivatives at all history nodes.
 * @param derivative Optional first derivative with respect to conformal time.
 * @return Interpolated nonnegative thermal quantity.
 */
static inline real_t cmb_thermal_value(const cmb_history_t* history, size_t i, real_t fraction, real_t left,
                                       real_t right, const real_t* second, real_t* derivative) {
  real_t dt = history->background[i + 1].eta - history->background[i].eta;
  if (second) {
    real_t value = equation_spline_value(dt, fraction, left, right, second[i], second[i + 1]);
    if (value >= 0.) {
      if (derivative) *derivative = equation_spline_derivative(dt, fraction, left, right, second[i], second[i + 1]);
      return value;
    }
  }
  if (derivative) *derivative = (right - left) / dt;
  return equation_linear(left, right, fraction);
}

/** Thomson scattering rate in one background cell.
 * Optional outputs use the same log-time interpolation as the scalar sources.
 * Independent histories without a thermal grid use the original cell data.
 * @param history Background and thermal history.
 * @param i Left background cell index.
 * @param fraction Fractional conformal-time offset in [0, 1].
 * @param derivative Optional output for d(opacity)/d(eta) in Mpc^-2.
 * @param sound_speed2 Optional output for baryon adiabatic sound speed squared (in c^2).
 * @return Thomson scattering opacity in Mpc^-1.
 */
real_t cmb_scattering_at(const cmb_history_t* history, size_t i, real_t fraction, real_t* derivative,
                         real_t* sound_speed2);

/** Sample the Thomson opacity within one history interval.
 * @param history Background and thermal grid.
 * @param i Index of the left endpoint.
 * @param fraction Fractional conformal-time position in [0, 1].
 * @param derivative Optional conformal-time derivative in inverse square Mpc.
 * @return Differential opacity in inverse Mpc.
 */
static inline real_t cmb_opacity_at(const cmb_history_t* history, size_t i, real_t fraction, real_t* derivative) {
  return cmb_scattering_at(history, i, fraction, derivative, NULL);
}

/** First crossing of the wavelength or horizon tight-coupling bound.
 * @param history Background and thermal history.
 * @param opacity_bound Maximum opacity threshold in Mpc^-1.
 * @return Conformal time of release in Mpc, or @c REAL_MAX if not reached.
 */
real_t cmb_tight_release(const cmb_history_t* history, real_t opacity_bound);

/** Locate a photon diffusion variance on the thermal grid.
 * @param history History prepared with cmb_history_set_mode_range().
 * @param variance Target comoving diffusion length squared in Mpc².
 * @return Conformal time in Mpc, or REAL_MAX if unavailable or never reached.
 */
real_t cmb_photon_diffusion_time(const cmb_history_t* history, real_t variance);

/** Optical depth inside a conformal time cell from the same cubic used
 * for the scattering coefficient. Supply its value at the requested time.
 * @param history Background and thermal grid.
 * @param i Index of the left endpoint.
 * @param fraction Fractional conformal-time position in [0, 1].
 * @param opacity Interpolated differential opacity in inverse Mpc.
 * @return Dimensionless optical depth to the observer.
 */
static inline real_t cmb_depth_at(const cmb_history_t* history, size_t i, real_t fraction, real_t opacity) {
  if (fraction == 1.) return history->thermo[i + 1].tau;
  real_t offset = fraction * (history->background[i + 1].eta - history->background[i].eta);
  const real_t* second = history->opacity_curvature;
  real_t curvature = second ? equation_linear(second[i], second[i + 1], fraction) : 0.;
  return history->thermo[i].tau - equation_spline_integral(offset, history->thermo[i].opacity_mpc_inv, opacity,
                                                           second ? second[i] : 0., curvature);
}

/** Electrons per H nucleus in a solved window at redshift z, including
 * the RECFAST residual at the last grid point before the window.
 * Follows TBaseTauWithHeReionization.x_e with the second helium electron.
 * CAMB passes zero residual for its optical-depth solve and the nonzero
 * recombination value at the start of the window for the actual history.
 * @param window Solved reionization window parameters.
 * @param z Redshift.
 * @param residual Pre-reionization electron fraction per H nucleus.
 * @return Free-electron fraction per hydrogen nucleus.
 */
real_t cmb_reionization_electrons(const cmb_reionization_window_t* window, real_t z, real_t residual);

/** Opacity in Mpc^-1, its first and second time derivatives and exp(-tau). */
typedef struct {
  real_t opacity, derivative, second, transmission;
  real_t xe, baryon_temperature, baryon_sound_speed2;
} cmb_ionization_t;

/** Sample the log-time grid built by cmb_history_set_mode_range.
 * Return nonzero for times outside that grid, leaving the output unchanged.
 * @param history History with an initialized ionization grid.
 * @param eta Conformal time in Mpc.
 * @param out Destination thermal quantities.
 * @return Zero on success, or 1 on invalid arguments or out-of-range @p eta.
 */
int cmb_ionization_at(const cmb_history_t* history, real_t eta, cmb_ionization_t* out);

/** Transmission at the first thermal knot strictly later than emission.
 * CAMB uses this discrete value for sharp 21 cm transfer spectra.
 * @param history Initialized ionization grid and log-time axis.
 * @param eta Conformal emission time in Mpc.
 * @return exp(-tau) at the next knot, or NaN outside the history.
 */
real_t cmb_transmission_after(const cmb_history_t* history, real_t eta);

/** Conformal age at a scale factor, clamped to the available history.
 * @param history Built CMB history.
 * @param a Scale factor.
 * @return Conformal time in Mpc, or @c NAN on invalid input.
 */
real_t cmb_history_age_at(const cmb_history_t* history, real_t a);

/** Locate a conformal time between successive background nodes.
 * @param history Strictly ordered expansion history with at least two nodes.
 * @param eta Conformal time in Mpc, including either endpoint.
 * @param fraction Output fraction in the selected cell, one at the last node.
 * @return Index of the left node, or SIZE_MAX for invalid inputs or an out-of-range time.
 */
size_t cmb_history_position(const cmb_history_t* history, real_t eta, real_t* fraction);

/** Start the radiation-era series at the most restrictive of the
 * absolute, horizon-entry and relativistic neutrino limits.
 * @param history Built CMB history with neutrino state.
 * @param k Physical wavenumber in Mpc^-1.
 * @return Starting conformal time in Mpc, or @c NAN on invalid input.
 */
real_t cmb_mode_start(const cmb_history_t* history, real_t k);

/** Set CAMB's time grid for a band of physical wavenumbers in Mpc^-1.
 * Call after building the history and before sharing it between workers.
 * Histories without this optional step retain continuous event times.
 * CAMB GetTauStart fixes the log grid using the largest physical mode.
 * @param history Built CMB history with RECFAST opacity splines.
 * @param k_max Largest physical wavenumber in Mpc^-1.
 * @param accuracy Accuracy boost in [CAMB_MIN_BOOST, CAMB_MAX_BOOST].
 * @return Zero on success, or 1 on invalid input or grid build failure.
 */
int cmb_history_set_mode_range(cmb_history_t* history, real_t k_max, real_t accuracy);

/** Conformal time of peak recombination visibility in Mpc, or zero when
 * no peak is available. Tabulated histories without splines use their nodes.
 * @param history Built CMB history.
 * @return Peak recombination conformal time in Mpc, or 0 if unavailable.
 */
real_t cmb_recombination_peak(const cmb_history_t* history);

/* The shared default grid size is
 * CMB_HISTORY_STANDARD_NODE_COUNT. */
/** Build a shared history for a flat cosmology.
 * The requested tau is the integral of the ionization profile with zero
 * residual, as in CAMB. Positive targets outside the fixed tanh model's
 * range fail. The caller supplies an empty record and owns all arrays on
 * success. The shared default grid size is @c CMB_HISTORY_STANDARD_NODE_COUNT.
 * @param cosmology Input cosmological parameters.
 * @param count Number of grid nodes.
 * @param out Destination history populated on success.
 * @return Zero on success, or 1 on failure.
 */
int cmb_history_build(const cmb_cosmology_t* cosmology, size_t count, cmb_history_t* out);

/** Preserve the standard recombination and reionization grid and prepend
 * early_count fully ionized samples, beginning at initial_a in [1e-8,1e-4).
 * Total output count is count + early_count and is bounded by the late grid.
 * @param cosmology Input cosmological parameters.
 * @param count Standard grid node count.
 * @param initial_a Starting scale factor in [1e-8, 1e-4).
 * @param early_count Number of prepended early-era nodes (must be positive).
 * @param out Destination history populated on success.
 * @return Zero on success, or 1 on failure.
 */
int cmb_history_build_early(const cmb_cosmology_t* cosmology, size_t count, real_t initial_a, size_t early_count,
                            cmb_history_t* out);
/** Release all allocations owned by a CMB history and zero the struct.
 * @param history History record to release.
 */
void cmb_history_release(cmb_history_t* history);

/** Build the CMB history with a common CPL expansion for all stages.
 * The early prefix follows cmb_history_build_early. With early_count
 * zero, initial_a is ignored and the standard recombination grid is used.
 * The caller owns the arrays on success. Returns one on invalid input.
 * @param cosmology Input cosmological parameters.
 * @param w0 CPL dark-energy equation of state today.
 * @param wa CPL dark-energy equation-of-state slope.
 * @param count Standard grid node count.
 * @param initial_a Starting scale factor when @p early_count is nonzero.
 * @param early_count Number of prepended early-era nodes.
 * @param out Destination history populated on success.
 * @return Zero on success, or 1 on invalid input or build failure.
 */
int camb_cmb_history_build_cpl(const cmb_cosmology_t* cosmology, real_t w0, real_t wa, size_t count, real_t initial_a,
                               size_t early_count, cmb_history_t* out);

/** Build a CPL history using exponential hydrogen reionization and solve for
 * the model redshift at the requested profile optical depth. Array ownership
 * and the early prefix follow camb_cmb_history_build_cpl.
 * @param cosmology Input cosmological parameters.
 * @param w0 CPL dark-energy equation of state today.
 * @param wa CPL dark-energy equation-of-state slope.
 * @param count Standard grid node count.
 * @param initial_a Starting scale factor when @p early_count is nonzero.
 * @param early_count Number of prepended early-era nodes.
 * @param reionization Required exponential hydrogen reionization profile.
 * @param out Destination history populated on success.
 * @return Zero on success, or 1 on invalid profile or build failure.
 */
int camb_cmb_history_build_exponential(const cmb_cosmology_t* cosmology, real_t w0, real_t wa, size_t count,
                                       real_t initial_a, size_t early_count,
                                       const camb_exp_reionization_t* reionization, cmb_history_t* out);

/** Build a curved CPL history on the standard grid.
 * A null profile selects tanh reionization. Array ownership follows
 * camb_cmb_history_build_cpl.
 * @param cosmology Input cosmological parameters.
 * @param omk Curvature density parameter today.
 * @param w0 CPL dark-energy equation of state today.
 * @param wa CPL dark-energy equation-of-state slope.
 * @param count Standard grid node count.
 * @param profile Optional exponential hydrogen reionization profile.
 * @param out Destination history populated on success.
 * @return Zero on success, or 1 on failure.
 */
int camb_cmb_history_build_curved(const cmb_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, size_t count,
                                  const camb_exp_reionization_t* profile, cmb_history_t* out);
/** Build a curved history including the early evolution before recombination.
 * @param cosmology Input cosmological parameters.
 * @param omk Curvature density parameter today.
 * @param w0 CPL dark-energy equation of state today.
 * @param wa CPL dark-energy equation-of-state slope.
 * @param count Standard grid node count.
 * @param initial_a Starting scale factor when @p early_count is nonzero.
 * @param early_count Number of prepended early-era nodes.
 * @param profile Optional exponential hydrogen reionization profile.
 * @param out Destination history populated on success.
 * @return Zero on success, or 1 on failure.
 */
int camb_cmb_history_build_curved_early(const cmb_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa,
                                        size_t count, real_t initial_a, size_t early_count,
                                        const camb_exp_reionization_t* profile, cmb_history_t* out);

/** Validate the exponential reionization profile and a fixed midpoint.
 * @param profile Exponential history settings.
 * @param redshift Zero to solve from optical depth, or a fixed midpoint.
 * @return Nonzero for finite, physically ordered parameters.
 */
int camb_exponential_reionization_valid(const camb_exp_reionization_t* profile, real_t redshift);

/** Build a history with a tunable tanh redshift width, or an exponential
 * profile. Supply zero for the default tanh width of 0.5.
 * A positive fixed_redshift sets the midpoint and derives optical depth.
 * A zero fixed_redshift uses the cosmology's optical depth.
 * Set omit_helium_second to skip the second helium ionization stage.
 * A null helium profile uses the default transition. Other arguments and
 * ownership follow camb_cmb_history_build_curved_early.
 * ionized_fraction sets the late electron count per hydrogen nucleus
 * before the second helium contribution. A null value selects CAMB's default.
 * @param cosmology Input cosmological parameters.
 * @param omk Curvature density parameter today.
 * @param w0 CPL dark-energy equation of state today.
 * @param wa CPL dark-energy equation-of-state slope.
 * @param count Standard grid node count.
 * @param initial_a Starting scale factor when @p early_count is nonzero.
 * @param early_count Number of prepended early-era nodes.
 * @param profile Optional exponential hydrogen reionization profile.
 * @param tanh_width Tanh transition width, or 0 for default.
 * @param fixed_redshift Fixed midpoint redshift when positive, or 0 to match tau.
 * @param omit_helium_second Nonzero to disable second helium reionization.
 * @param helium Optional second-helium profile (NULL uses defaults).
 * @param ionized_fraction Optional late electron fraction per H nucleus (NULL uses 1 + f_He).
 * @param out Destination history populated on success.
 * @return Zero on success, or 1 on invalid input or build failure.
 */
int camb_cmb_history_build_reionization(const cmb_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa,
                                        size_t count, real_t initial_a, size_t early_count,
                                        const camb_exp_reionization_t* profile, real_t tanh_width,
                                        real_t fixed_redshift, int omit_helium_second,
                                        const camb_helium_reionization_t* helium, const real_t* ionized_fraction,
                                        cmb_history_t* out);

/** Solve for H0 in km/s/Mpc using r_s/D_M at optical depth unity.
 * Excludes reionization. Returns one on failure and leaves H0 untouched.
 * @param cosmology Input cosmology (hubble and tau are overridden during search).
 * @param omk Curvature density parameter today.
 * @param w0 CPL dark-energy equation of state today.
 * @param wa CPL dark-energy equation-of-state slope.
 * @param theta Target acoustic angle theta_* in radians.
 * @param hubble Output H0 in km/s/Mpc.
 * @return Zero on success, or 1 on failure.
 */
int camb_hubble_from_theta_star(const cmb_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, real_t theta,
                                real_t* hubble);

#endif
