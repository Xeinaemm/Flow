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
typedef struct {
  int ell;
  angular_power_t lqc_cl, gr_cl, lqc_dl, gr_dl;
  real_t grid_change, gr_grid_change, model_change;
} angular_result_t;
typedef struct camb_lensing_cross_t {
  real_t lqc_phi_t, lqc_phi_e, gr_phi_t, gr_phi_e;
} camb_lensing_cross_t;

typedef struct {
  real_t lqc_phi_phi, gr_phi_phi; /* Dimensionless C_L of the potential. */
  real_t grid_change, gr_grid_change;
  camb_lensing_cross_t cross; /* Dimensionless, before applying A_L. */
} camb_lensing_power_t;

/** T, E and B transfers for one scalar, tensor or vector mode. The scalar
 * B coefficient vanishes. Two scalar windows may use t and e for the
 * first and second window, preserving their units in the raw spectra. */
typedef struct {
  real_t t, e, b;
} camb_mode_transfer_t;

typedef struct {
  real_t lqc, gr; /* Dimensionless primordial vector power. */
} camb_vector_power_t;

typedef struct {
  real_t lqc, gr; /* Paired Weyl amplitudes or nonlinear growth factors. */
} camb_matter_amplitude_t;

/** A radial wavenumber q, its closed-universe order or infinity, and the
 * full and nested integration weights. Square roots of each primordial
 * power are cached so a band of multipoles can reuse this quadrature. */
typedef struct {
  real_t q, nu, weight, nested_weight;
  real_t root_lqc, root_gr;
} camb_mode_weight_t;

typedef struct {
  size_t count;
  camb_mode_weight_t* modes;
  int nested;
} camb_power_grid_t;

/** Check the native cosmology fields and an ordered multipole list before
 * evolving any modes. Returns one for valid input. */
int camb_spectra_inputs_valid(const cmb_cosmology_t* cosmology, const int* ells, size_t count);

/** Prepare one integration grid from increasing physical k in Mpc^-1.
 * Curvature K is in Mpc^-2. For K>0 supply consecutive eigenvalues starting
 * at nu>=3. For K=0 use an odd number of points for nested log-k integration.
 * Only the selected primordial channel is read. The caller supplies empty
 * storage and releases the result with camb_power_grid_release. */
int camb_scalar_power_grid(real_t curvature, const real_t* k, const transfer_power_t* power, size_t count,
                           camb_power_grid_t* grid);
int camb_tensor_power_grid(real_t curvature, const real_t* k, const transfer_power_t* power, size_t count,
                           camb_power_grid_t* grid);
int camb_vector_power_grid(const real_t* k, const camb_vector_power_t* power, size_t count, camb_power_grid_t* grid);
void camb_power_grid_release(camb_power_grid_t* grid);

/** Integrate one multipole with the given CMB temperature in kelvin.
 * The transfer and optional potential arrays have grid->count entries.
 * Supply both potential and lensing or neither. Cross spectra are evaluated
 * before applying A_L. The grid diagnostics are NaN for curved geometries.
 * Returns zero on success and leaves both outputs unchanged on failure. */
int camb_integrate_spectra(const camb_power_grid_t* grid, int ell, real_t temperature,
                           const camb_mode_transfer_t* transfer, const camb_matter_amplitude_t* potential,
                           angular_result_t* primary, camb_lensing_power_t* lensing);

#endif
