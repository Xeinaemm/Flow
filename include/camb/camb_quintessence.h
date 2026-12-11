#ifndef CAMB_QUINTESSENCE_H
#define CAMB_QUINTESSENCE_H

#include <camb/camb_dark_energy.h>

/** Scalar field in reduced Planck units. Primes denote conformal-time
 * derivatives in Mpc, and potential derivatives are with respect to phi. */
typedef struct {
  real_t phi, phi_dot;
  real_t a2_gradient, a2_mass_squared; /* a^2 dV/dphi and a^2 d^2V/dphi^2. */
  real_t density, enthalpy;            /* a^4 rho / rho_DE,0 and 1 + w. */
} camb_quintessence_sample_t;

int camb_quintessence_valid(const camb_quintessence_options_t* options);

/** Integrate the homogeneous field, optionally fitting f and m to a
 * specified first peak. The returned history owns its spline data and is
 * immutable. The background callback is never retained. */
camb_quintessence_t* camb_quintessence_create(const camb_quintessence_options_t* options,
                                              const camb_dark_energy_background_t* background,
                                              camb_quintessence_summary_t* summary);
void camb_quintessence_free(camb_quintessence_t* field);

/** Evaluate the background and coefficients of the perturbed Klein-Gordon
 * equation at a scale factor in [0, 1]. Before the first sample the field
 * is frozen and its background stress is omitted, as in CAMB 1.6.6. */
camb_quintessence_sample_t camb_quintessence_at(const camb_quintessence_t* field, real_t a);

#endif
