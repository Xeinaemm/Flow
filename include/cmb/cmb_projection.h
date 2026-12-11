#ifndef CMB_PROJECTION_H
#define CMB_PROJECTION_H

#include <camb/camb_spectra.h>
#include <cmb/cmb_history.h>
#include <helpers/real.h>
#include <stddef.h>

/* Nonnegative order, finite x >= 0. Output is dimensionless. */
/** Evaluate j_ell and its first two argument derivatives for ell >= 2.
 * Nonnegative order, finite x >= 0. Output is dimensionless.
 * @param ell Multipole order (at least 2).
 * @param x Nonnegative finite argument.
 * @param j Output value j_ell(x).
 * @param dj Output first derivative j'_ell(x).
 * @param d2j Output second derivative j''_ell(x).
 * @return Zero on success, or 1 on invalid input or evaluation error.
 */
int cmb_bessel_derivatives(unsigned ell, real_t x, real_t* j, real_t* dj, real_t* d2j);

/** Evaluate the spherical Bessel function j_ell(x).
 * Nonnegative order, finite x >= 0. Output is dimensionless.
 * @param ell Nonnegative multipole order.
 * @param x Nonnegative finite argument.
 * @param out Output value for j_ell(x).
 * @return Zero on success, or 1 on invalid input or non-finite result.
 */
int cmb_spherical_bessel(unsigned ell, real_t x, real_t* out);

/** Evaluate the regular hyperspherical radial function for unit curvature sign.
 * nu is the dimensionless radial eigenvalue and chi is in curvature-radius
 * units. Closed modes require integer nu >= ell+1 and 0 <= chi <= pi.
 * Use cmb_spherical_bessel for flat geometry.
 * @param ell Multipole order.
 * @param curvature Unit curvature sign (+1 closed, -1 open).
 * @param nu Dimensionless radial eigenvalue.
 * @param chi Radial distance in curvature-radius units.
 * @param out Output value for Phi_ell(chi).
 * @return Zero on success, or 1 on invalid input or non-finite result.
 */
int cmb_hyperspherical_bessel(unsigned ell, int curvature, real_t nu, real_t chi, real_t* out);

/** Evaluate Phi_ell and dPhi_ell/dchi in one recurrence for ell >= 2.
 * Supply distinct output locations. Geometry and units are as above.
 * @param ell Multipole order (at least 2).
 * @param curvature Unit curvature sign (+1 closed, -1 open).
 * @param nu Dimensionless radial eigenvalue.
 * @param chi Radial distance in curvature-radius units.
 * @param value Output value for Phi_ell(chi).
 * @param slope Output derivative dPhi_ell/dchi (distinct from @p value).
 * @return Zero on success, or 1 on invalid input or non-finite result.
 */
int cmb_hyperspherical_derivative(unsigned ell, int curvature, real_t nu, real_t chi, real_t* value, real_t* slope);

/** Scalar line-of-sight projection using trapezoidal integration on a supplied
 * strictly increasing conformal-time grid in Mpc, ending at or before today.
 * k is in inverse Mpc. The caller supplies the source and controls resolution.
 * @param ell Multipole order.
 * @param k Physical wavenumber in Mpc^-1.
 * @param today Present-day conformal time in Mpc.
 * @param eta Strictly increasing conformal-time grid in Mpc.
 * @param source Source samples aligned with @p eta.
 * @param count Number of samples (at least 2).
 * @param out Output line-of-sight integral (unchanged on failure).
 * @return Zero on success, or 1 on failure.
 */
int cmb_project_source(unsigned ell, real_t k, real_t today, const real_t* eta, const real_t* source, size_t count,
                       real_t* out);

/** Integrate a sampled scalar source with hyperspherical radial functions.
 * q is the radial eigenvalue in inverse Mpc, and curvature K is in inverse
 * Mpc squared. In closed geometry q/sqrt(K) is an integer greater than ell.
 * With K=0, q is the flat Fourier wavenumber. eta is radial conformal time.
 * Returns zero on success or one on failure. out is unchanged on failure.
 * @param ell Multipole order.
 * @param q Radial eigenvalue in Mpc^-1.
 * @param curvature Spatial curvature K in Mpc^-2.
 * @param today Present-day conformal time in Mpc.
 * @param eta Strictly increasing conformal-time grid in Mpc.
 * @param source Source samples aligned with @p eta.
 * @param count Number of samples (at least 2).
 * @param out Output line-of-sight integral (unchanged on failure).
 * @return Zero on success, or 1 on failure.
 */
int cmb_project_source_curved(unsigned ell, real_t q, real_t curvature, real_t today, const real_t* eta,
                              const real_t* source, size_t count, real_t* out);

/** Paired scalar temperature powers and changes on a coarser integration grid. */
typedef struct {
  real_t lqc_tt, gr_tt;
  real_t grid_change, gr_grid_change;
} scalar_tt_t;

/** Unlensed scalar TT C_l in microkelvin squared.
 * sources is row-major [k_count][eta_count] and sampled on the supplied
 * common eta grid. The existing angular quadrature checks the nested odd k grid.
 * @param cosmology Cosmological parameters.
 * @param ell Multipole order in [2, ANGULAR_GRID_MAX_ELL].
 * @param eta Common conformal-time grid in Mpc.
 * @param eta_count Number of time samples (at least 2).
 * @param k Physical wavenumbers in Mpc^-1.
 * @param power Primordial power table aligned with @p k.
 * @param k_count Odd number of wavenumbers in [3, ANGULAR_GRID_MAX_NODES].
 * @param sources Row-major source array [k_count][eta_count].
 * @param out Destination paired TT power and grid-change diagnostics.
 * @return Zero on success, or 1 on failure.
 */
int cmb_scalar_tt(const cmb_cosmology_t* cosmology, int ell, const real_t* eta, size_t eta_count, const real_t* k,
                  const transfer_power_t* power, size_t k_count, const real_t* sources, scalar_tt_t* out);

/** Temperature source terms per unit primordial curvature on the same grid
 * as history. In the e^{-i k mu (eta0-eta)} convention, the visibility-
 * weighted angular source is monopole + i*mu*dipole + P2(mu)*quadrupole.
 * The integrated gravitational term has units of inverse Mpc and is
 * weighted by the transmission. Other terms are dimensionless.
 */
typedef struct {
  real_t monopole, dipole, quadrupole, integrated_potential;
} scalar_temperature_terms_t;

/** Project flat scalar temperature source terms into a transfer coefficient.
 * In the e^{-i k mu (eta0-eta)} convention, the visibility-weighted angular
 * source is monopole + i*mu*dipole + P2(mu)*quadrupole; the integrated
 * gravitational term (Mpc^-1) is weighted by transmission.
 * @param ell Multipole order in [2, ANGULAR_GRID_MAX_ELL].
 * @param k Physical wavenumber in Mpc^-1.
 * @param history Built CMB history aligned with @p terms.
 * @param terms Temperature source terms per unit primordial curvature.
 * @param count Number of time nodes (must equal @c history->count, at least 2).
 * @param out Output dimensionless temperature transfer.
 * @return Zero on success, or 1 on failure.
 */
int cmb_temperature_transfer(unsigned ell, real_t k, const cmb_history_t* history,
                             const scalar_temperature_terms_t* terms, size_t count, real_t* out);

/** Project curved scalar temperature terms in the same convention as the
 * flat transfer. q is the radial eigenvalue and k^2=q^2-K normalizes the
 * radial derivatives. The closed line of sight must precede the antipode.
 * @param ell Multipole order in [2, ANGULAR_GRID_MAX_ELL].
 * @param q Radial eigenvalue in Mpc^-1.
 * @param curvature Spatial curvature K in Mpc^-2.
 * @param history Built CMB history aligned with @p terms.
 * @param terms Temperature source terms per unit primordial curvature.
 * @param count Number of time nodes (must equal @c history->count, at least 2).
 * @param out Output dimensionless temperature transfer.
 * @return Zero on success, or 1 on failure.
 */
int cmb_temperature_transfer_curved(unsigned ell, real_t q, real_t curvature, const cmb_history_t* history,
                                    const scalar_temperature_terms_t* terms, size_t count, real_t* out);

/** The input is CAMB's polter = photon_shear/10 + 3*E2/5, sampled on the
 * history grid. Output is the dimensionless unlensed scalar E transfer.
 * @param ell Multipole order in [2, ANGULAR_GRID_MAX_ELL].
 * @param k Physical wavenumber in Mpc^-1.
 * @param history Built CMB history aligned with @p polter.
 * @param polter Polarization source samples.
 * @param count Number of time nodes (must equal @c history->count, at least 2).
 * @param out Output dimensionless unlensed E transfer.
 * @return Zero on success, or 1 on failure.
 */
int cmb_polarization_transfer(unsigned ell, real_t k, const cmb_history_t* history, const real_t* polter, size_t count,
                              real_t* out);

/** Flat-space scalar lensing-potential transfer.
 * last_scattering is the conformal time at peak recombination visibility,
 * in Mpc. CAMB omits lenses within 0.1 Mpc of the observer.
 * @param ell Multipole order in [2, ANGULAR_GRID_MAX_ELL].
 * @param k Physical wavenumber in Mpc^-1.
 * @param history Built CMB history aligned with @p weyl.
 * @param last_scattering Conformal time at peak recombination visibility in Mpc.
 * @param weyl Weyl potential samples aligned with @p history.
 * @param count Number of time nodes (must equal @c history->count, at least 2).
 * @param out Output dimensionless lensing-potential transfer.
 * @return Zero on success, or 1 on failure.
 */
int cmb_lensing_transfer(unsigned ell, real_t k, const cmb_history_t* history, real_t last_scattering,
                         const real_t* weyl, size_t count, real_t* out);

/** Project Weyl lensing with curved transverse distances and radial modes.
 * q and curvature use the cmb_project_source_curved convention.
 * The last-scattering distance in closed space must precede the antipode.
 * @param ell Multipole order in [2, ANGULAR_GRID_MAX_ELL].
 * @param q Radial eigenvalue in Mpc^-1.
 * @param curvature Spatial curvature K in Mpc^-2.
 * @param history Built CMB history aligned with @p weyl.
 * @param last_scattering Conformal time at peak recombination visibility in Mpc.
 * @param weyl Weyl potential samples aligned with @p history.
 * @param count Number of time nodes (must equal @c history->count, at least 2).
 * @param out Output dimensionless lensing-potential transfer.
 * @return Zero on success, or 1 on failure.
 */
int cmb_lensing_transfer_curved(unsigned ell, real_t q, real_t curvature, const cmb_history_t* history,
                                real_t last_scattering, const real_t* weyl, size_t count, real_t* out);

/** Project scalar E polarization with the curved CAMB polter source.
 * q and curvature follow cmb_project_source_curved. The source denominator
 * is k^2 f_K(chi)^2, with k^2=q^2-K.
 * @param ell Multipole order in [2, ANGULAR_GRID_MAX_ELL].
 * @param q Radial eigenvalue in Mpc^-1.
 * @param curvature Spatial curvature K in Mpc^-2.
 * @param history Built CMB history aligned with @p polter.
 * @param polter Polarization source photon_shear/10 + 3*E2/5.
 * @param count Number of time nodes (must equal @c history->count, at least 2).
 * @param out Output dimensionless unlensed E transfer.
 * @return Zero on success, or 1 on failure.
 */
int cmb_polarization_transfer_curved(unsigned ell, real_t q, real_t curvature, const cmb_history_t* history,
                                     const real_t* polter, size_t count, real_t* out);

/** Paired unlensed scalar TT C_l in microkelvin squared.
 * Supply one row of temperature terms per k, with history->count samples in
 * each row.
 * @param cosmology Cosmological parameters.
 * @param ell Multipole order in [2, ANGULAR_GRID_MAX_ELL].
 * @param history Built CMB history.
 * @param k Physical wavenumbers in Mpc^-1.
 * @param power Primordial power table aligned with @p k.
 * @param k_count Odd number of wavenumbers in [3, ANGULAR_GRID_MAX_NODES].
 * @param terms Row-major temperature source terms [k_count][history->count].
 * @param out Destination paired TT power and grid-change diagnostics.
 * @return Zero on success, or 1 on failure.
 */
int cmb_temperature_tt(const cmb_cosmology_t* cosmology, int ell, const cmb_history_t* history, const real_t* k,
                       const transfer_power_t* power, size_t k_count, const scalar_temperature_terms_t* terms,
                       scalar_tt_t* out);

#endif
