#ifndef CAMB_VECTOR_H
#define CAMB_VECTOR_H

#include <camb/camb_spectra.h>
#include <cmb/cmb_history.h>
#include <helpers/real.h>

/** Vector shear, baryon velocity and photon momentum in CAMB normalization. */
typedef struct {
  real_t shear, baryon_velocity, photon_flux;
} camb_vector_matter_t;

/** Compensated vector solution with the leading massless-neutrino moments. */
typedef struct {
  camb_vector_matter_t matter;
  real_t massless[3]; /**< Dipole, quadrupole, octupole. */
} camb_vector_initial_t;

/** Expansion, opacity and species densities at a vector evolution stage. */
typedef struct {
  real_t conformal_hubble, opacity;
  real_t baryon_density, photon_density, massless_density, total_pressure;
} camb_vector_background_t;

/** Borrowed intensity, E, B and massless-neutrino multipoles for a vector mode. */
typedef struct {
  const real_t *temperature, *electric, *magnetic, *massless;
  size_t photons, polarization, neutrinos;
} camb_vector_hierarchy_t;

/** Writable conformal-time derivatives matching the active vector multipoles. */
typedef struct {
  real_t *temperature, *electric, *magnetic, *massless;
} camb_vector_derivatives_t;

/** Vector Doppler, shear and polarization combinations for line-of-sight projection. */
typedef struct {
  real_t velocity_plus_shear, shear_dot, polter;
} camb_vector_source_t;

typedef camb_mode_transfer_t camb_vector_transfer_t;

/** Flat-space CAMB compensated vector mode. magnetic_stress is normalized
 * to photon density. matter_time is CAMB's omtau.
 * @param k Physical wavenumber in Mpc^-1 (positive and finite).
 * @param eta Initial conformal time in Mpc (positive and finite).
 * @param matter_time CAMB's early matter-radiation parameter omtau (nonnegative).
 * @param neutrino_fraction Relativistic neutrino fraction of radiation in (0, 1).
 * @param cdm_fraction CDM fraction of total matter in [0, 1].
 * @param shear_seed Initial vector metric shear seed.
 * @param magnetic_stress Magnetic anisotropic stress relative to photon density.
 * @param out Output initial matter and massless neutrino (ell=1..3) amplitudes.
 * @return Zero on success, one on invalid input.
 */
int camb_vector_initial(real_t k, real_t eta, real_t matter_time, real_t neutrino_fraction, real_t cdm_fraction,
                        real_t shear_seed, real_t magnetic_stress, camb_vector_initial_t* out);

/** Evaluate flat-space vector metric, fluid, photon, and neutrino RHS equations.
 * Photon temperature and E/B rows begin at ell=2, neutrinos at ell=1.
 * The tight-coupling branch uses the analytic photon quadrupole and may
 * omit the three photon rows. Densities and pressure include 8 pi G a^2.
 * @param k Physical wavenumber in Mpc^-1 (positive and finite).
 * @param eta Conformal time in Mpc (positive and finite).
 * @param magnetic_stress Magnetic anisotropic stress relative to photon density.
 * @param background Background Hubble rate, opacity, densities, and pressure (8 pi G a^2 units).
 * @param matter Current shear, baryon velocity, and photon dipole flux.
 * @param hierarchy Input hierarchy slices (neutrinos length >= 3; photons/pol >= 2 when not tight).
 * @param tight_coupling Nonzero to use the algebraic tight-coupling photon quadrupole.
 * @param matter_dot Output derivatives of shear, baryon velocity, and photon flux.
 * @param dot Output hierarchy derivative pointers.
 * @param source Output vector line-of-sight source terms.
 * @return Zero on success, one on invalid input or non-finite matter derivatives.
 */
int camb_vector_rhs(real_t k, real_t eta, real_t magnetic_stress, const camb_vector_background_t* background,
                    const camb_vector_matter_t* matter, const camb_vector_hierarchy_t* hierarchy, int tight_coupling,
                    camb_vector_matter_t* matter_dot, const camb_vector_derivatives_t* dot,
                    camb_vector_source_t* source);

/** Project flat-space vector line-of-sight sources into T, E, and B transfers.
 * @param ell Multipole order in [2, ANGULAR_GRID_MAX_ELL].
 * @param k Physical wavenumber in Mpc^-1 (positive and finite).
 * @param history Background and thermodynamics history of length count.
 * @param source Vector source samples of length count.
 * @param count Number of history nodes (at least 2, matching history->count).
 * @param out Output normalized T, E, and B vector transfer amplitudes.
 * @return Zero on success, one on invalid input or non-finite result.
 */
int camb_vector_transfer(unsigned ell, real_t k, const cmb_history_t* history, const camb_vector_source_t* source,
                         size_t count, camb_vector_transfer_t* out);

/** Evolve the flat CAMB vector equations on a massless-neutrino background.
 * The caller supplies history->count output rows and discards them on error.
 * @param cosmology Cosmological parameters (must have zero neutrino masses).
 * @param history Flat background and thermodynamics history with static dark energy.
 * @param k Physical wavenumber in Mpc^-1 (positive, k*eta0 <= max_today_k_eta).
 * @param shear_seed Initial vector metric shear seed.
 * @param magnetic_stress Magnetic anisotropic stress relative to photon density.
 * @param step_scale RK4 step multiplier in (0, 1].
 * @param source Output vector sources with history->count entries.
 * @return Zero on success, one on error.
 */
int camb_vector_evolve(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k, real_t shear_seed,
                       real_t magnetic_stress, real_t step_scale, camb_vector_source_t* source);

/** Compute paired vector-only angular spectra over a flat odd-node k grid.
 * @param cosmology Cosmological parameters.
 * @param history Flat massless-neutrino background and thermodynamics history.
 * @param ells Strictly increasing multipoles starting at ell >= 2.
 * @param ell_count Number of multipoles.
 * @param k Strictly increasing physical wavenumbers in Mpc^-1.
 * @param power Primordial vector power table of length k_count.
 * @param k_count Odd number of wavenumbers (at least 3).
 * @param shear_seed Initial vector metric shear seed.
 * @param magnetic_stress Magnetic anisotropic stress relative to photon density.
 * @param step_scale RK4 step multiplier in (0, 1].
 * @param out Caller-owned array of ell_count angular spectrum results.
 * @return Zero on success, one on error.
 */
int camb_vector_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                        size_t ell_count, const real_t* k, const camb_vector_power_t* power, size_t k_count,
                        real_t shear_seed, real_t magnetic_stress, real_t step_scale, angular_result_t* out);

#endif
