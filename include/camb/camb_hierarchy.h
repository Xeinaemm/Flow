#ifndef CAMB_HIERARCHY_H
#define CAMB_HIERARCHY_H

#include <helpers/real.h>
#include <stddef.h>

/** Number of complex modes replacing multipoles above the octupole.
 * A zero entry selects the explicit angular hierarchy for that species.
 */
typedef struct {
  unsigned temperature, polarization, neutrino;
} camb_hierarchy_tails_t;

/** Physical mode and radial closure settings for Boltzmann hierarchies. */
typedef struct {
  real_t k;                     /**< CAMB wavenumber in inverse Mpc. */
  real_t curvature;             /**< Spatial curvature K in inverse Mpc squared. */
  real_t radial_inverse;        /**< cothxor, equal to 1/eta in the flat case. */
  camb_hierarchy_tails_t tails; /**< Scalar free-streaming fits, zero for explicit multipoles. */
} camb_hierarchy_mode_t;

/** Select the fitted scalar hierarchies for one physical mode.
 * @param q Radial wavenumber in inverse Mpc.
 * @param curvature Spatial curvature in inverse Mpc squared.
 * @param boost Positive angular hierarchy accuracy factor.
 * @param early_output Nonzero for direct time samples before the end of recombination.
 * @return Number of modes for each species, or zeros when curvature requires explicit multipoles.
 */
camb_hierarchy_tails_t camb_hierarchy_tails(real_t q, real_t curvature, real_t boost, int early_output);

/** Evolve the scalar octupole and fitted modes starting from the quadrupole.
 * @param modes Number of complex modes in the fitted tail.
 * @param electric Nonzero for the E polarization hierarchy.
 * @param kv Streaming rate k times speed in inverse Mpc.
 * @param curvature Dimensionless ratio K/k² using physical k, independent of speed.
 * @param opacity Thomson opacity in inverse Mpc, zero for neutrinos.
 * @param y Quadrupole, octupole, then real and imaginary parts of each mode.
 * @param count Available entries in each array, at least 2 + 2*modes.
 * @param dot Derivatives in the same layout. The quadrupole derivative is left unchanged.
 * @return Zero on success, one for an unsupported mode count or missing storage.
 */
int camb_hierarchy_tail(unsigned modes, int electric, real_t kv, real_t curvature, real_t opacity, const real_t* y,
                        size_t count, real_t* dot);

#endif
