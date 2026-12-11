#ifndef CAMB_HALOFIT_H
#define CAMB_HALOFIT_H

#include <helpers/real.h>
#include <stddef.h>

typedef enum {
  CAMB_HALOFIT_SMITH = 1,
  CAMB_HALOFIT_BIRD,
  CAMB_HALOFIT_PEACOCK,
  CAMB_HALOFIT_TAKAHASHI,
  CAMB_HALOFIT_CASARINI, /* Requires the distance match before fitting. */
  CAMB_HALOFIT_VANILLA,
  CAMB_HALOFIT_MEAD2015,
  CAMB_HALOFIT_MEAD2016,
  CAMB_HALOFIT_MEAD2020,
  CAMB_HALOFIT_MEAD2020_FEEDBACK,
} camb_halofit_version_t;

typedef struct {
  real_t log_agn_temperature;  /* log10(T_AGN/K), zero selects the default. */
  real_t baryon_concentration; /* Zero selects the default. */
  real_t baryon_eta;
  int baryon_eta_set;
  real_t min_kh; /* Classical Halofit cutoff in h/Mpc. */
  int min_kh_set;
} camb_hmcode_feedback_t;

typedef struct {
  real_t h, omega_m0, omega_de0, neutrino_fraction;
  real_t a, w, wa;
  camb_hmcode_feedback_t feedback;
  camb_halofit_version_t version;
} camb_halofit_cosmology_t;

typedef struct {
  real_t k_nonlinear, effective_index, curvature; /* k in Mpc^-1 */
} camb_halofit_scale_t;

/* Original CAMB Halofit branches. Input k is in Mpc^-1 and linear and
 * nonlinear power are in Mpc^3. In-place power is supported. Below the
 * configured linear-transition scale the output is linear. A zero
 * k_nonlinear means no nonlinear scale crossed the search interval. Caller
 * discards outputs on failure.
 */
int camb_halofit(const camb_halofit_cosmology_t* cosmology, const real_t* k, const real_t* linear, size_t count,
                 real_t* nonlinear, camb_halofit_scale_t* scale);

/** Find the constant w with the same comoving distance from last scattering.
 * The fit uses the supplied matter and dark energy densities, omega_r0,
 * and the implied curvature. last_scattering_a and cosmology->a bound
 * the distance integral. Returns one if no finite solution can be found.
 */
int camb_casarini_equivalent_w(const camb_halofit_cosmology_t* cosmology, real_t omega_r0, real_t last_scattering_a,
                               real_t* equivalent_w);

/** Apply Takahashi Halofit at the Casarini equivalent constant w.
 * The supplied linear power and epoch are those of the original model.
 * Returns zero on success or one if either the distance fit or Halofit fails.
 */
int camb_halofit_casarini(const camb_halofit_cosmology_t* cosmology, real_t omega_r0, real_t last_scattering_a,
                          const real_t* k, const real_t* linear, size_t count, real_t* nonlinear,
                          camb_halofit_scale_t* scale);

#endif
