#ifndef ANGULAR_TRANSFER_H
#define ANGULAR_TRANSFER_H
#include <constants.h>
#include <equations.h>
#define ANGULAR_ABI 1
/* H0 in km/s/Mpc, densities omega_b and omega_c, neutrino mass in eV,
 * curvature Omega_k, scalar amplitude at the pivot, Tcmb in kelvin.
 * Metadata describes the supplied transfer model, not a cosmology solver. */
typedef struct {
  double hubble, baryon_density, dark_matter_density, optical_depth;
  double neutrino_mass, neutrino_number, curvature, scalar_amplitude,
      temperature;
} cosmology_t;
/* Dimensionless real transfer amplitudes for fractional temperature and
 * polarization. Tensor coefficients multiply TOTAL primordial tensor power;
 * any helicity/convention conversion is the provider's responsibility.
 * Parity symmetric, uncorrelated scalar and tensor, linear and UNLENSED. */
typedef struct {
  double scalar_t, scalar_e, tensor_t, tensor_e, tensor_b;
} transfer_node_t;
typedef struct {
  double scalar, tensor, gr_scalar, gr_tensor;
} transfer_power_t;
/* TT, EE, BB, TE (signed); Cl dimensionless and Dl in microkelvin squared. */
typedef struct {
  double tt, ee, bb, te;
} angular_power_t;
typedef struct {
  int ell;
  angular_power_t lqc_cl, gr_cl, lqc_dl, gr_dl;
  double grid_change, gr_grid_change, model_change;
} angular_result_t;
EXPORT_API int angular_abi(void);
EXPORT_API int cosmology_validate(const cosmology_t *c, size_t size);
/* Common strictly increasing k axis in Mpc^-1, odd count >=3.
 * Tensor primordial power may be zero. Trapezoid in
 * log k; nested every-other-node comparison. Finite supplied band only.
 * Grid change is diagnostic, not a certified integration/tail error bound. */
EXPORT_API int angular_integrate(const cosmology_t *c, size_t csize, int ell,
				 const double *k, const transfer_power_t *power,
				 const transfer_node_t *nodes, size_t n,
				 angular_result_t *out, size_t outsize);
/** Integrate supplied modes using CAMB's curved-space measure q dq/k^2.
 * curvature K is in Mpc^-2. q and quadrature widths dq are in Mpc^-1.
 * Primordial powers must be evaluated at k=sqrt(q^2-K). Closed eigenvalues
 * q/sqrt(K) must be integers. Supply dq=sqrt(K) for a direct closed-mode sum.
 * Output rows are dimensionless LQC and GR C_l respectively.
 * Returns zero on success or one on failure, leaving out unchanged.
 */
int angular_integrate_modes(int ell, double curvature, const double *q,
			    const double *dq, const transfer_power_t *power,
			    const transfer_node_t *nodes, size_t count,
			    angular_power_t out[2]);
/** Integrate tensor-only rows with CAMB's measure (dq/q)(q^2-3K)/(q^2-K).
 * Primordial tensor power is sampled at k=sqrt(q^2-3K). Units, closed mode
 * widths, output ordering, and failure behavior follow angular_integrate_modes.
 */
int angular_integrate_tensor_modes(int ell, double curvature, const double *q,
				   const double *dq,
				   const transfer_power_t *power,
				   const transfer_node_t *nodes, size_t count,
				   angular_power_t out[2]);

/* Generic Gaussian data interface, supplied row-major lower Cholesky factor
 * of covariance, not inverse covariance. Return normalized log likelihood.
 * This is not a Planck likelihood implementation. */
EXPORT_API int observation_gaussian(const double *observed,
				    const double *predicted,
				    const double *lower, size_t n,
				    double *log_likelihood);
/* Same standardized +/-5 sigma Gaussian-prior trapezoid as observations.py.
 * 201 nodes x four supplied joint log likelihood components; -inf allowed.
 * No evaluation of the underlying observational likelihoods. */
EXPORT_API int observation_calibration(const double *scores, size_t count,
				       int stride, double *out);
#endif
