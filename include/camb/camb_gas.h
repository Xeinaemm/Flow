#ifndef CAMB_GAS_H
#define CAMB_GAS_H

#include <cmb/cmb_history.h>

/** Residual gas before late-time reionization, evaluated at one scalar time. */
typedef struct {
  real_t a, matter, radiation; /**< Scale factor and temperatures in kelvin. */
  real_t xe, density;          /**< Electrons per H atom and H density in m^-3. */
  real_t expansion;            /**< Physical Hubble rate in s^-1. */
} camb_gas_point_t;

/** Sample the unperturbed gas, retaining RECFAST's residual ionization.
 * @param history Prepared expansion and thermal history.
 * @param a Scale factor normalized to one today.
 * @param hubble Conformal Hubble rate in inverse Mpc.
 * @param point Destination for the gas state.
 * @return Zero for a physical gas sample, nonzero on invalid data.
 */
int camb_gas_at(const cmb_history_t* history, real_t a, real_t hubble, camb_gas_point_t* point);

/** Perturb the hydrogen recombination equation after the Saha handoff.
 * @param gas Gas state at the integration stage.
 * @param baryon Fractional baryon density perturbation.
 * @param temperature Fractional gas temperature perturbation.
 * @param electron Fractional perturbation of the free-electron abundance.
 * @param velocity Perturbation of the local expansion, k(z+vb)/(3H) with conformal H.
 * @return Conformal derivative of the electron perturbation in inverse Mpc, or NaN on invalid input.
 */
real_t camb_gas_ionization_rhs(const camb_gas_point_t* gas, real_t baryon, real_t temperature, real_t electron,
                               real_t velocity);

#endif
