#ifndef CAMB_SPECTRA_H
#define CAMB_SPECTRA_H

#include <cmb/cmb.h>
#include <helpers/real.h>
#include <stddef.h>

/** Dimensionless primordial powers evaluated at physical k. */
typedef struct {
  real_t scalar, tensor, gr_scalar, gr_tensor;
} transfer_power_t;

/** Signed TE, dimensionless C_ell and D_ell in microkelvin squared. */
typedef struct {
  real_t tt, ee, bb, te;
} angular_power_t;
/** Paired raw and scaled angular powers at one multipole with grid and model comparisons. */
typedef struct {
  int ell;
  angular_power_t lqc_cl, gr_cl, lqc_dl, gr_dl;
  real_t grid_change, gr_grid_change, model_change;
} angular_result_t;
/** Potential correlations with temperature and E polarization for both primordial spectra. */
typedef struct camb_lensing_cross_t {
  real_t lqc_phi_t, lqc_phi_e, gr_phi_t, gr_phi_e;
} camb_lensing_cross_t;

/** Flat-sky lensed gradient spectra in CAMB GetFlatSkyCgrads column order. */
typedef enum {
  CAMB_T_GRAD_T,       /**< Temperature correlated with its gradient. */
  CAMB_E_GRAD_E,       /**< E polarization gradient. */
  CAMB_B_GRAD_B,       /**< B polarization gradient. */
  CAMB_PP_PERP,        /**< Perpendicular polarization response. */
  CAMB_T_GRAD_E,       /**< Temperature correlated with the E gradient. */
  CAMB_TP_PERP,        /**< Perpendicular temperature-polarization response. */
  CAMB_GRAD_T_SQUARED, /**< Trace of the temperature gradient correlation. */
  CAMB_GRAD_T_GRAD_T,  /**< Trace-free temperature gradient correlation. */
  CAMB_GRADIENT_COUNT  /**< Number of gradient spectra. */
} camb_gradient_channel_t;

/** Eight raw scalar gradient spectra at one multipole, indexed by camb_gradient_channel_t. */
typedef struct {
  real_t value[CAMB_GRADIENT_COUNT];
} camb_gradient_power_t;

/** Paired gradient spectra in microkelvin squared for the two primordial spectra. */
typedef struct camb_gradient_pair_t {
  camb_gradient_power_t lqc, gr;
} camb_gradient_pair_t;

/** Raw dimensionless potential power, cross-spectra and nested quadrature changes. */
typedef struct {
  real_t lqc_phi_phi, gr_phi_phi; /**< Dimensionless C_L of the potential. */
  real_t grid_change, gr_grid_change;
  camb_lensing_cross_t cross; /**< Dimensionless, before applying A_L. */
} camb_lensing_power_t;

/** T, E and B transfers for one scalar, tensor or vector mode. The scalar
 * B coefficient vanishes. Two scalar windows may use t and e for the
 * first and second window, preserving their units in the raw spectra. */
typedef struct {
  real_t t, e, b;
} camb_mode_transfer_t;

/** Dimensionless primordial vector powers at the same physical wavenumber. */
typedef struct {
  real_t lqc, gr; /**< Dimensionless primordial vector power. */
} camb_vector_power_t;

/** Paired Weyl transfer amplitudes or nonlinear amplitude ratios for one mode. */
typedef struct {
  real_t lqc, gr; /**< Paired Weyl amplitudes or nonlinear growth factors. */
} camb_matter_amplitude_t;

/** A radial wavenumber q, its closed-universe order or infinity, and the
 * full and nested integration weights. Square roots of each primordial
 * power are cached so a band of multipoles can reuse this quadrature. */
typedef struct {
  real_t q, nu, weight, nested_weight;
  real_t root_lqc, root_gr;
} camb_mode_weight_t;

/** Reusable radial quadrature with optional weights for a nested convergence estimate. */
typedef struct {
  size_t count;
  camb_mode_weight_t* modes;
  int nested;
} camb_power_grid_t;

/** Check the native cosmology fields and an ordered multipole list before
 * evolving any modes. Returns one for valid input.
 * @param cosmology Cosmological parameters.
 * @param ells Strictly increasing multipoles in [2, ANGULAR_GRID_MAX_ELL].
 * @param count Number of multipoles in [1, ANGULAR_GRID_MAX_ELL - 1].
 * @return One for valid input, zero otherwise.
 */
int camb_spectra_inputs_valid(const cmb_cosmology_t* cosmology, const int* ells, size_t count);

/** Prepare one integration grid from increasing physical k in Mpc^-1.
 * Curvature K is in Mpc^-2. For K>0 supply consecutive eigenvalues starting
 * at nu>=3. For K=0 use an odd number of points for nested log-k integration.
 * Only the selected primordial channel is read. The caller supplies empty
 * storage and releases the result with camb_power_grid_release.
 * @param curvature Spatial curvature K in Mpc^-2.
 * @param k Strictly increasing physical wavenumbers in Mpc^-1.
 * @param power Primordial power table of length count.
 * @param count Number of modes (at least 3, odd for flat grids).
 * @param grid Output quadrature grid.
 * @return Zero on success, one on failure.
 */
int camb_scalar_power_grid(real_t curvature, const real_t* k, const transfer_power_t* power, size_t count,
                           camb_power_grid_t* grid);
/** Prepare a tensor integration grid from increasing physical k in Mpc^-1.
 * Curvature K is in Mpc^-2. For K>0 supply consecutive eigenvalues starting
 * at nu>=3. For K=0 use an odd number of points for nested log-k integration.
 * Only the tensor primordial columns are read. Release with camb_power_grid_release.
 * @param curvature Spatial curvature K in Mpc^-2.
 * @param k Strictly increasing physical wavenumbers in Mpc^-1.
 * @param power Primordial power table of length count.
 * @param count Number of modes (at least 3, odd for flat grids).
 * @param grid Output quadrature grid.
 * @return Zero on success, one on failure.
 */
int camb_tensor_power_grid(real_t curvature, const real_t* k, const transfer_power_t* power, size_t count,
                           camb_power_grid_t* grid);
/** Prepare a flat vector integration grid from increasing physical k in Mpc^-1.
 * Uses an odd number of points for nested log-k integration. Release with
 * camb_power_grid_release.
 * @param k Strictly increasing physical wavenumbers in Mpc^-1.
 * @param power Primordial vector power table of length count.
 * @param count Odd number of modes (at least 3).
 * @param grid Output quadrature grid.
 * @return Zero on success, one on failure.
 */
int camb_vector_power_grid(const real_t* k, const camb_vector_power_t* power, size_t count, camb_power_grid_t* grid);
/** Release storage owned by a quadrature grid and reset it to empty.
 * @param grid Quadrature grid to release, or NULL.
 */
void camb_power_grid_release(camb_power_grid_t* grid);

/** Integrate one multipole with the given CMB temperature in kelvin.
 * The transfer and optional potential arrays have grid->count entries.
 * Supply both potential and lensing or neither. Cross spectra are evaluated
 * before applying A_L. The grid diagnostics are NaN for curved geometries.
 * Returns zero on success and leaves both outputs unchanged on failure.
 * @param grid Prepared quadrature grid from camb_*_power_grid.
 * @param ell Multipole in [2, ANGULAR_GRID_MAX_ELL].
 * @param temperature CMB monopole temperature in kelvin (positive and finite).
 * @param transfer Mode transfer array with grid->count entries.
 * @param potential Optional paired lensing potential transfers (grid->count entries), or NULL.
 * @param primary Output paired C_ell and D_ell (unchanged on failure).
 * @param lensing Optional paired lensing auto and cross spectra (unchanged on failure), or NULL.
 * @return Zero on success, one on failure.
 */
int camb_integrate_spectra(const camb_power_grid_t* grid, int ell, real_t temperature,
                           const camb_mode_transfer_t* transfer, const camb_matter_amplitude_t* potential,
                           angular_result_t* primary, camb_lensing_power_t* lensing);

#endif
