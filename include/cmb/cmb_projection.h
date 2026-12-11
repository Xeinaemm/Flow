#ifndef CMB_PROJECTION_H
#define CMB_PROJECTION_H

#include <angular_transfer.h>
#include <cmb/cmb_history.h>
#include <stddef.h>

/* Nonnegative order, finite x >= 0. Output is dimensionless. */
/** Evaluate j_ell and its first two argument derivatives for ell >= 2. */
int cmb_bessel_derivatives(unsigned ell, double x, double *j, double *dj,
			   double *d2j);

int cmb_spherical_bessel(unsigned ell, double x, double *out);

/**
 * Evaluate the regular hyperspherical radial function for unit curvature sign.
 * nu is the dimensionless radial eigenvalue and chi is in curvature-radius
 * units. Closed modes require integer nu >= ell+1 and 0 <= chi <= pi.
 * Use cmb_spherical_bessel for flat geometry.
 */
int cmb_hyperspherical_bessel(unsigned ell, int curvature, double nu,
			      double chi, double *out);

/* Scalar line-of-sight projection using trapezoidal integration on a supplied
 * strictly increasing conformal-time grid in Mpc, ending at or before today.
 * k is in inverse Mpc. The caller supplies the source and controls resolution.
 */
int cmb_project_source(unsigned ell, double k, double today, const double *eta,
		       const double *source, size_t count, double *out);

/** Integrate a sampled scalar source with hyperspherical radial functions.
 * q is the radial eigenvalue in inverse Mpc, and curvature K is in inverse
 * Mpc squared. In closed geometry q/sqrt(K) is an integer greater than ell.
 * With K=0, q is the flat Fourier wavenumber. eta is radial conformal time.
 * Returns zero on success or one on failure. out is unchanged on failure.
 */
int cmb_project_source_curved(unsigned ell, double q, double curvature,
			      double today, const double *eta,
			      const double *source, size_t count, double *out);

typedef struct {
  double lqc_tt, gr_tt;
  double grid_change, gr_grid_change;
} scalar_tt_t;

/* Unlensed scalar TT C_l in microkelvin squared. sources is row-major
 * [k_count][eta_count] and sampled on the supplied common eta grid.
 * The existing angular quadrature checks the nested odd k grid.
 */
int cmb_scalar_tt(const cosmology_t *cosmology, int ell, const double *eta,
		  size_t eta_count, const double *k,
		  const transfer_power_t *power, size_t k_count,
		  const double *sources, scalar_tt_t *out);

/* Temperature source terms per unit primordial curvature on the same grid
 * as history. In the e^{-i k mu (eta0-eta)} convention, the visibility-
 * weighted angular source is monopole + i*mu*dipole + P2(mu)*quadrupole.
 * The integrated gravitational term has units of inverse Mpc and is
 * weighted by the transmission. Other terms are dimensionless.
 */
typedef struct {
  double monopole, dipole, quadrupole, integrated_potential;
} scalar_temperature_terms_t;

int cmb_temperature_transfer(unsigned ell, double k,
			     const cmb_history_t *history,
			     const scalar_temperature_terms_t *terms,
			     size_t count, double *out);

/** Project curved scalar temperature terms in the same convention as the
 * flat transfer. q is the radial eigenvalue and k^2=q^2-K normalizes the
 * radial derivatives. The closed line of sight must precede the antipode.
 */
int cmb_temperature_transfer_curved(unsigned ell, double q, double curvature,
				    const cmb_history_t *history,
				    const scalar_temperature_terms_t *terms,
				    size_t count, double *out);

/* The input is CAMB's polter = photon_shear/10 + 3*E2/5, sampled on the
 * history grid. Output is the dimensionless unlensed scalar E transfer.
 */
int cmb_polarization_transfer(unsigned ell, double k,
			      const cmb_history_t *history,
			      const double *polter, size_t count, double *out);

/* Flat-space scalar lensing-potential transfer. last_scattering is the
 * conformal time at peak recombination visibility, in Mpc. CAMB omits
 * lenses within 0.1 Mpc of the observer.
 */
int cmb_lensing_transfer(unsigned ell, double k, const cmb_history_t *history,
			 double last_scattering, const double *weyl,
			 size_t count, double *out);

/** Project Weyl lensing with curved transverse distances and radial modes.
 * q and curvature use the cmb_project_source_curved convention.
 * The last-scattering distance in closed space must precede the antipode.
 */
int cmb_lensing_transfer_curved(unsigned ell, double q, double curvature,
				const cmb_history_t *history,
				double last_scattering, const double *weyl,
				size_t count, double *out);

/** Project scalar E polarization with the curved CAMB polter source.
 * q and curvature follow cmb_project_source_curved. The source denominator
 * is k^2 f_K(chi)^2, with k^2=q^2-K.
 */
int cmb_polarization_transfer_curved(unsigned ell, double q, double curvature,
				     const cmb_history_t *history,
				     const double *polter, size_t count,
				     double *out);

/* Paired unlensed scalar TT C_l in microkelvin squared. Supply one row of
 * temperature terms per k, with history->count samples in each row.
 */
int cmb_temperature_tt(const cosmology_t *cosmology, int ell,
		       const cmb_history_t *history, const double *k,
		       const transfer_power_t *power, size_t k_count,
		       const scalar_temperature_terms_t *terms,
		       scalar_tt_t *out);

#endif
