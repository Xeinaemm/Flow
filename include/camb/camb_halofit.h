#ifndef CAMB_HALOFIT_H
#define CAMB_HALOFIT_H

#include <helpers/real.h>
#include <stddef.h>

/** CAMB nonlinear power model identifiers for Halofit and the halo model variants. */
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

/** Baryon concentration, halo bloating and AGN heating settings. */
typedef struct {
  real_t log_agn_temperature;  /**< log10(T_AGN/K), zero selects the default. */
  real_t baryon_concentration; /**< Zero selects the default. */
  real_t baryon_eta;
  int baryon_eta_set;
  real_t min_kh; /**< Classical Halofit cutoff in h/Mpc. */
  int min_kh_set;
} camb_hmcode_feedback_t;

/** Expansion history, neutrino fraction and model parameters for a nonlinear power evaluation. */
typedef struct {
  real_t h, omega_m0, omega_de0, neutrino_fraction;
  real_t a, w, wa;
  camb_hmcode_feedback_t feedback;
  camb_halofit_version_t version;
} camb_halofit_cosmology_t;

/** Unit-variance wavenumber in inverse Mpc and the local spectral slope and curvature. */
typedef struct {
  real_t k_nonlinear, effective_index, curvature; /**< k in Mpc^-1 */
} camb_halofit_scale_t;

/** Apply a CAMB Halofit fit. Power below the linear transition is unchanged.
 * A zero k_nonlinear means no crossing occurred within the search interval.
 * @param cosmology Original cosmology and evaluation epoch.
 * @param k Increasing physical wavenumbers in inverse Mpc.
 * @param linear Linear powers of the original model in cubic Mpc.
 * @param count Number of samples.
 * @param nonlinear Corrected powers in cubic Mpc. May alias @p linear.
 * @param scale Nonlinear scale, local index and curvature.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_halofit(const camb_halofit_cosmology_t* cosmology, const real_t* k, const real_t* linear, size_t count,
                 real_t* nonlinear, camb_halofit_scale_t* scale);

/** Match the comoving distance between last scattering and the model epoch.
 * Matter, dark energy and radiation fractions determine the curvature.
 * @param cosmology Original cosmology and evaluation epoch.
 * @param omega_r0 Present radiation density fraction.
 * @param last_scattering_a Scale factor at last scattering.
 * @param equivalent_w Fitted constant equation of state.
 * @return Zero on success, one when no finite solution is found.
 */
int camb_casarini_equivalent_w(const camb_halofit_cosmology_t* cosmology, real_t omega_r0, real_t last_scattering_a,
                               real_t* equivalent_w);

/** Apply Takahashi Halofit at the Casarini equivalent constant equation of state.
 * @param cosmology Original cosmology and evaluation epoch.
 * @param omega_r0 Present radiation density fraction.
 * @param last_scattering_a Scale factor at last scattering.
 * @param k Increasing physical wavenumbers in inverse Mpc.
 * @param linear Linear powers of the original model in cubic Mpc.
 * @param count Number of samples.
 * @param nonlinear Corrected powers in cubic Mpc. May alias @p linear.
 * @param scale Nonlinear scale, local index and curvature.
 * @return Zero on success, one if either fit fails. Discard both outputs on failure.
 */
int camb_halofit_casarini(const camb_halofit_cosmology_t* cosmology, real_t omega_r0, real_t last_scattering_a,
                          const real_t* k, const real_t* linear, size_t count, real_t* nonlinear,
                          camb_halofit_scale_t* scale);

#endif
