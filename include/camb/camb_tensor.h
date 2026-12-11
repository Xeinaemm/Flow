#ifndef CAMB_TENSOR_H
#define CAMB_TENSOR_H

#include <camb/camb_neutrino.h>
#include <cmb/cmb_projection.h>
#include <helpers/real.h>

/** Tensor metric perturbation and shear of a gravitational wave mode. */
typedef struct {
  real_t metric, shear;
} camb_tensor_metric_t;

/** Expansion, scattering and radiation densities at a tensor evolution stage. */
typedef struct {
  real_t conformal_hubble, opacity;
  real_t photon_density, massless_density; /**< 8 pi G a^2 rho in Mpc^-2 */
  real_t massive_shear;                    /**< Additive weighted stress in the same units. */
} camb_tensor_background_t;

/** Borrowed tensor intensity, E, B and neutrino multipoles beginning at order two. */
typedef struct {
  const real_t *temperature, *electric, *magnetic, *massless;
  size_t photons, polarization, neutrinos;
} camb_tensor_hierarchy_t;

/** Writable conformal-time derivatives matching the active tensor multipoles. */
typedef struct {
  real_t *temperature, *electric, *magnetic, *massless;
} camb_tensor_derivatives_t;

/** Tensor shear and polarization combination used to form the observable sources. */
typedef struct {
  real_t shear, polter;
} camb_tensor_source_t;

/** Tensor k is sqrt(q^2-3K). Unit initial tensor amplitude. The massless
 * array contains the seeded quadrupole and octupole, in that order.
 * @param mode Tensor wave mode parameters (k in Mpc^-1, curvature in Mpc^-2).
 * @param eta Initial conformal time in Mpc (positive and finite).
 * @param relativistic_neutrino_fraction Relativistic neutrino fraction of radiation in [0, 1].
 * @param metric Output initial tensor metric amplitude and shear.
 * @param massless Output array receiving seeded massless neutrino ell=2 and ell=3 moments.
 * @return Zero on success, one on invalid input.
 */
int camb_tensor_initial(const camb_hierarchy_mode_t* mode, real_t eta, real_t relativistic_neutrino_fraction,
                        camb_tensor_metric_t* metric, real_t massless[2]);

/** Evaluate tensor metric, photon, polarization, and massless neutrino RHS equations.
 * Every hierarchy row begins at ell=2. During tight coupling, photon
 * and polarization rows may be omitted. Inputs and outputs do not overlap.
 * @param mode Tensor wave mode parameters (k^2 = q^2 - 3K).
 * @param background Background Hubble rate, opacity, densities, and additive massive shear (8 pi G a^2 units).
 * @param metric Current tensor metric amplitude and shear.
 * @param hierarchy Input multipole arrays starting at ell=2.
 * @param tight_coupling Nonzero to use the algebraic tight-coupling photon quadrupole.
 * @param metric_dot Output metric amplitude and shear derivatives.
 * @param derivatives Output hierarchy derivative pointers.
 * @param source Output tensor line-of-sight shear and polarization source.
 * @return Zero on success, one on invalid input or non-finite shear derivative.
 */
int camb_tensor_rhs(const camb_hierarchy_mode_t* mode, const camb_tensor_background_t* background,
                    const camb_tensor_metric_t* metric, const camb_tensor_hierarchy_t* hierarchy, int tight_coupling,
                    camb_tensor_metric_t* metric_dot, const camb_tensor_derivatives_t* derivatives,
                    camb_tensor_source_t* source);

/** Evaluate RHS derivatives for a tensor neutrino momentum bin starting at ell=2.
 * Pass speed=1 for a massless neutrino row.
 * @param mode Tensor wave mode parameters.
 * @param speed Particle speed v/c in (0, 1].
 * @param shear Tensor metric shear.
 * @param moments Input neutrino multipoles starting at ell=2.
 * @param count Number of multipoles (at least 1).
 * @param out Output derivatives with count entries.
 * @return Zero on success, one on invalid input.
 */
int camb_tensor_neutrino_rhs(const camb_hierarchy_mode_t* mode, real_t speed, real_t shear, const real_t* moments,
                             size_t count, real_t* out);

/** Project flat-space tensor sources to T/E/B coefficients including
 * CAMB normalization for the total primordial tensor power.
 * @param ell Multipole order in [2, ANGULAR_GRID_MAX_ELL].
 * @param k Physical wavenumber in Mpc^-1.
 * @param history Built CMB history aligned with @p source.
 * @param source Tensor shear and polarization sources of length @p count.
 * @param count Number of time nodes (must equal @c history->count, at least 2).
 * @param out Output T/E/B transfer coefficients.
 * @return Zero on success, or 1 on failure.
 */
int camb_tensor_transfer(unsigned ell, real_t k, const cmb_history_t* history, const camb_tensor_source_t* source,
                         size_t count, camb_mode_transfer_t* out);
/** Project tensor sources with radial wavenumber q in Mpc^-1 and curvature K
 * in Mpc^-2. The source rows must have been evolved at k^2 = q^2 - 3K.
 * Returns zero on success or one on failure.
 * @param ell Multipole order in [2, ANGULAR_GRID_MAX_ELL].
 * @param q Radial wavenumber in Mpc^-1.
 * @param curvature Spatial curvature K in Mpc^-2.
 * @param history Built CMB history aligned with @p source.
 * @param source Tensor shear and polarization sources of length @p count.
 * @param count Number of time nodes (must equal @c history->count, at least 2).
 * @param out Output T/E/B transfer coefficients.
 * @return Zero on success, or 1 on failure.
 */
int camb_tensor_transfer_curved(unsigned ell, real_t q, real_t curvature, const cmb_history_t* history,
                                const camb_tensor_source_t* source, size_t count, camb_mode_transfer_t* out);

/** Evolve a unit tensor on the supplied background. The caller supplies
 * history->count output rows. The earliest time must satisfy k*eta <= 0.1.
 * The physical wavenumber k is in Mpc^-1 and must satisfy k^2 = q^2 - 3K.
 * Open modes require q > 0. Closed modes require integer q/sqrt(K) >= 3.
 * @param cosmology Cosmological parameters.
 * @param history Shared background and thermodynamics history.
 * @param k Physical tensor wavenumber in Mpc^-1.
 * @param step_scale RK4 step multiplier in (0, 1].
 * @param source Output tensor sources with history->count entries.
 * @return Zero on success, one on error.
 */
int camb_tensor_evolve(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k, real_t step_scale,
                       camb_tensor_source_t* source);

/** Paired tensor-only spectra over the requested physical k band.
 * Only the two tensor columns of power are used. Supply consecutive
 * eigenmodes in a closed history and open-model primordial powers already
 * evaluated at the specified k. Caller owns ell_count output rows.
 * Curved grid-change diagnostics are NaN.
 * @param cosmology Cosmological parameters.
 * @param history Shared background and thermodynamics history.
 * @param ells Strictly increasing multipoles starting at ell >= 2.
 * @param ell_count Number of multipoles.
 * @param k Strictly increasing physical tensor wavenumbers in Mpc^-1.
 * @param power Primordial power table of length k_count (tensor columns used).
 * @param k_count Number of wavenumbers (at least 3).
 * @param step_scale RK4 step multiplier in (0, 1].
 * @param out Caller-owned array of ell_count angular spectrum results.
 * @return Zero on success, one on error.
 */
int camb_tensor_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                        size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                        real_t step_scale, angular_result_t* out);

#endif
