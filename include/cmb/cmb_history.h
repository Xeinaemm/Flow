#ifndef CMB_HISTORY_H
#define CMB_HISTORY_H

#include <cmb/cmb.h>
#include <late_background.h>

typedef enum {
  CAMB_RADIATION_FULL,
  CAMB_RADIATION_CMB,
  CAMB_RADIATION_TRANSFER
} camb_radiation_t;

typedef struct {
  size_t count;
  late_summary_t summary;
  late_point_t *background;
  thermo_point_t *thermo;
  double reionization_redshift;
  double reionization_tau;
  double recombination_z_star, recombination_z_drag;
  double recombination_r_star_mpc, recombination_r_drag_mpc;
  double recombination_k_d_mpc_inv, recombination_theta_d;
  double recombination_theta_star, recombination_distance_star_mpc;
  int dynamical_dark_energy;
  double dark_energy_w0, dark_energy_wa;
  double spatial_curvature; /* Spatial K in Mpc^-2. */
  unsigned limber_phi_lmin; /* Zero keeps exact radial lensing projection. */
  camb_radiation_t radiation; /* Late-time radiation streaming approximation. */
  int high_precision_transfer;
  int integrate_massive; /* Continue exact momentum integration into the cold regime. */
  double neutrino_mass_ratio; /* Mass in units of today's thermal energy. */
  double
      massive_per_photon; /* Relativistic energy density relative to photons. */
} cmb_history_t;

/* The shared default grid size is
 * policy_constant_values.cmb_history.standard_node_count. */
/* Build a shared history for a flat cosmology. The requested tau is the
 * additional optical depth from reionization over the residual ionization
 * history. Positive targets outside the fixed tanh model's range fail.
 * The caller supplies an empty record and owns both arrays on success.
 */
int cmb_history_build(const cmb_cosmology_t *cosmology, size_t count,
		      cmb_history_t *out);

/* Preserve the standard recombination and reionization grid and prepend
 * early_count fully ionized samples, beginning at initial_a in [1e-8,1e-4).
 * Total output count is count + early_count and is bounded by the late grid.
 */
int cmb_history_build_early(const cmb_cosmology_t *cosmology, size_t count,
			    double initial_a, size_t early_count,
			    cmb_history_t *out);
void cmb_history_release(cmb_history_t *history);

/** Build the CMB history with a common CPL expansion for all stages.
 * The early prefix follows cmb_history_build_early. With early_count
 * zero, initial_a is ignored and the standard recombination grid is used.
 * The caller owns the arrays on success. Returns one on invalid input.
 */
int camb_cmb_history_build_cpl(const cmb_cosmology_t *cosmology, double w0,
			       double wa, size_t count, double initial_a,
			       size_t early_count, cmb_history_t *out);

/** Build a CPL history using exponential hydrogen reionization and solve for
 * the model redshift at the requested excess optical depth. Array ownership
 * and the early prefix follow camb_cmb_history_build_cpl.
 */
int camb_cmb_history_build_exponential(
    const cmb_cosmology_t *cosmology, double w0, double wa, size_t count,
    double initial_a, size_t early_count,
    const camb_exp_reionization_t *reionization, cmb_history_t *out);

/** Build a curved CPL history on the standard grid. A null profile selects
 * tanh reionization. Array ownership follows camb_cmb_history_build_cpl.
 */
int camb_cmb_history_build_curved(const cmb_cosmology_t *cosmology, double omk,
				  double w0, double wa, size_t count,
				  const camb_exp_reionization_t *profile,
				  cmb_history_t *out);
/** Build a curved history including the early evolution before recombination. */
int camb_cmb_history_build_curved_early(const cmb_cosmology_t *cosmology,
					double omk, double w0, double wa,
					size_t count, double initial_a,
					size_t early_count,
					const camb_exp_reionization_t *profile,
					cmb_history_t *out);

/** Build a history with a tunable tanh redshift width, or an exponential
 * profile. Supply zero for the default tanh width of 0.5.
 * A positive fixed_redshift sets the midpoint and derives optical depth.
 * A zero fixed_redshift uses the cosmology's optical depth.
 * Set omit_helium_second to skip the second helium ionization stage.
 * A null helium profile uses the default transition. Other arguments and
 * ownership follow camb_cmb_history_build_curved_early.
 * ionized_fraction sets the late electron count per hydrogen nucleus
 * before the second helium contribution. A null value selects CAMB's default.
 */
int camb_cmb_history_build_reionization(
    const cmb_cosmology_t *cosmology, double omk, double w0, double wa,
    size_t count, double initial_a, size_t early_count,
    const camb_exp_reionization_t *profile, double tanh_width,
    double fixed_redshift, int omit_helium_second,
    const camb_helium_reionization_t *helium, const double *ionized_fraction,
    cmb_history_t *out);

/** Solve for H0 in km/s/Mpc using r_s/D_M at optical depth unity.
 * Excludes reionization. Returns one on failure and leaves H0 untouched.
 */
int camb_hubble_from_theta_star(const cmb_cosmology_t *cosmology, double omk,
				double w0, double wa, double theta,
				double *hubble);

#endif
