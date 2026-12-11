#ifndef CAMB_LINE_POWER_H
#define CAMB_LINE_POWER_H

#include <camb/camb_matter.h>
#include <camb/camb_sampling.h>

/** Propagation from a single emission redshift, without a band selection function. */
typedef struct {
  real_t distance_mpc; /**< Conformal time today minus the conformal emission time. */
  real_t transmission; /**< Thomson exp(-tau) from the emission shell to today. */
  real_t accuracy;     /**< CAMB AccuracyBoost, used for both integration limits and tolerance. */
  unsigned workers;    /**< Number of independent angular integrations, zero for serial. */
} camb_line_shell_t;

/** One narrow 21 cm auto spectrum in mK squared or fractional brightness squared. */
typedef struct {
  int ell;        /**< Distinct integer order selected by rounding k times the radial distance. */
  real_t k;       /**< First transfer node selecting this order, in inverse Mpc. */
  real_t lqc, gr; /**< D_ell = ell(ell+1) C_ell / (2 pi) including Thomson attenuation. */
} camb_line_multipole_t;

/** Project the linear density and velocity-gradient spectra of a sharp 21 cm shell.
 * The last transfer node bounds the integral. The preceding nodes select distinct
 * multipoles starting at the quadrupole. An unresolved shell returns zero rows.
 * @param shell Radial geometry, attenuation and integration settings.
 * @param k Strictly increasing physical transfer wavenumbers in inverse Mpc.
 * @param row Raw transfers with 21 cm amplitudes for each k.
 * @param initial Finite nonnegative primordial power for each k, in the same order.
 * An identically zero spectrum yields zero at every selected multipole.
 * @param out Caller-owned storage for at least k->count - 1 multipoles.
 * @param count Number of complete rows on success, zero on failure.
 * @return Zero for a completed projection, nonzero for invalid inputs or integration failure.
 */
int camb_line_spectra(const camb_line_shell_t* shell, const camb_axis_t* k, const camb_matter_transfer_t* row,
                      const transfer_power_t* initial, camb_line_multipole_t* out, size_t* count);

#endif
