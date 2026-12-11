#ifndef CAMB_SOURCE_WINDOW_H
#define CAMB_SOURCE_WINDOW_H

#include <camb/camb_scalar_evolution.h>
#include <helpers/real.h>

typedef struct camb_gaussian_window_t {
  real_t redshift, sigma, bias;
} camb_gaussian_window_t;

typedef struct CambSplinedWindow CambSplinedWindow;

/** Copy increasing redshifts and a nonnegative selection with a positive peak.
 * Optional bias_z supplies one bias per node, otherwise use constant_bias.
 */
CambSplinedWindow* camb_splined_window_create(const real_t* z, const real_t* selection, const real_t* bias_z,
                                              size_t count, real_t constant_bias);
/** Copy a CAMB bias grid in k-major order, with z varying fastest.
 * Each axis must contain at least two nodes. Wavenumbers are in Mpc^-1.
 */
CambSplinedWindow* camb_splined_window_create_bias_grid(const real_t* z, const real_t* selection, size_t z_count,
                                                        const real_t* k, size_t k_count, const real_t* bias_zk);

/** Evaluate a scale-dependent bias using CAMB's Akima interpolation.
 * Outside the k grid, use its linear tangent extrapolation.
 */
int camb_splined_window_bias(const CambSplinedWindow* window, real_t z, real_t k, real_t* bias);

void camb_splined_window_free(CambSplinedWindow* window);

/** Evaluate the selection and optional bias. Tabulated functions vanish
 * outside the input redshift interval. Output selection is per unit redshift.
 */
int camb_splined_window_z(const CambSplinedWindow* window, real_t z, real_t* selection, real_t* bias);

/** Evaluate the redshift selection converted to per-unit scale factor. */
int camb_splined_window_a(const CambSplinedWindow* window, real_t a, real_t* selection, real_t* bias);

/** Evaluate CAMB's observed Gaussian redshift number density. */
int camb_gaussian_window_z(const camb_gaussian_window_t* window, real_t z, real_t* out);

/** Evaluate the selection in scale factor. For 21 cm, sigma is in scale
 * factor and the returned window contains CAMB's extra frequency factor a.
 */
int camb_gaussian_window_a(const camb_gaussian_window_t* window, real_t a, int line_21cm, real_t* out);

/** Project the number-count density term for one mode. Samples and optional
 * comoving_density_rate are indexed by history node. A NULL rate gives
 * zero comoving density evolution. The rate is in inverse Mpc.
 * Output is the raw transfer per primordial curvature. Returns one on error.
 */
int camb_gaussian_counts_density(const camb_gaussian_window_t* window, const cmb_history_t* history,
                                 const camb_scalar_sample_t* samples, const real_t* comoving_density_rate, unsigned ell,
                                 real_t k, real_t* out);

enum {
  CAMB_COUNT_REDSHIFT_DISTORTION = 1,
  CAMB_COUNT_RADIAL_VELOCITY = 2,
  CAMB_COUNT_TIME_DELAY = 4,
  CAMB_COUNT_ISW = 8,
  CAMB_COUNT_POTENTIAL = 16,
  CAMB_COUNT_DOPPLER = 32,
  CAMB_COUNT_OMIT_DENSITY = 64,
};

/** Project flat-space counts with optional velocity, time-delay,
 * gravitational-potential, and magnification terms. Combine CAMB_COUNT_* flags
 * in source_terms, or pass zero for density only. Pass the normalized lensing
 * kernel for the same count window to enable magnification. count_slope is d
 * log10(N) / dm. Optional terms require ell >= 2.
 */
int camb_gaussian_counts_transfer(const camb_gaussian_window_t* window, const cmb_history_t* history,
                                  const camb_scalar_sample_t* samples, const real_t* comoving_density_rate,
                                  unsigned source_terms, const real_t* magnification_kernel, real_t count_slope,
                                  unsigned ell, real_t k, real_t* out);

/** Build the normalized flat-space lensing kernel on the history grid.
 * The output has history->count entries in inverse Mpc. CAMB omits
 * source distances within 2 Mpc of the observer.
 */
int camb_gaussian_lensing_kernel(const camb_gaussian_window_t* window, const cmb_history_t* history, real_t* kernel);

/** Project -2 times the Weyl potential against a precomputed window kernel.
 * Kernel and samples each have history->count entries. The result is a
 * dimensionless potential transfer. Returns one on invalid input.
 */
int camb_window_lensing_transfer(const cmb_history_t* history, const real_t* kernel,
                                 const camb_scalar_sample_t* samples, unsigned ell, real_t k, real_t* out);

typedef struct {
  real_t counts_counts, potential_potential, counts_potential;
} camb_window_angular_power_t;

typedef struct {
  camb_window_angular_power_t lqc, gr;
  real_t grid_change, gr_grid_change;
} camb_window_spectrum_t;

/** Project paired dimensionless count-density and lensing-potential spectra
 * over a common finite k band. Multipoles must be strictly increasing and
 * the k grid must contain an odd number of at least three nodes. Tensor
 * power is unused. Output has ell_count entries. Returns one on error.
 */
int camb_gaussian_window_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                 const camb_gaussian_window_t* counts, const camb_gaussian_window_t* lensing,
                                 const real_t* comoving_density_rate, const int* ells, size_t ell_count,
                                 const real_t* k, const transfer_power_t* power, size_t k_count, real_t step_scale,
                                 camb_window_spectrum_t* out);

typedef struct camb_count_terms_t {
  const real_t* comoving_density_rate;
  int redshift_distortion;
  int radial_velocity;
  int time_delay;
  int isw;
  int potential;
  int doppler;
  int omit_density;
  int magnification;
  real_t count_slope;
} camb_count_terms_t;

/** Project count and lensing spectra with optional count contributions.
 * A NULL terms pointer selects density with zero comoving evolution.
 * Magnification uses the count sample's own normalized lensing kernel.
 */
int camb_gaussian_window_spectra_with_counts(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                             const camb_gaussian_window_t* counts,
                                             const camb_gaussian_window_t* lensing, const camb_count_terms_t* terms,
                                             const int* ells, size_t ell_count, const real_t* k,
                                             const transfer_power_t* power, size_t k_count, real_t step_scale,
                                             camb_window_spectrum_t* out);

/** Select exactly one window representation for each projected sample. */
typedef struct camb_source_window_t {
  const camb_gaussian_window_t* gaussian;
  const CambSplinedWindow* splined;
} camb_source_window_t;

/** Project either window representation with the same count contributions
 * and finite-band quadrature as camb_gaussian_window_spectra_with_counts.
 */
int camb_source_window_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               camb_source_window_t counts, camb_source_window_t lensing,
                               const camb_count_terms_t* terms, const int* ells, size_t ell_count, const real_t* k,
                               const transfer_power_t* power, size_t k_count, real_t step_scale,
                               camb_window_spectrum_t* out);

/** Project source windows from a named or coherent scalar condition.
 * A NULL condition selects adiabatic initial conditions. Input and output
 * arrays follow camb_source_window_spectra.
 */
int camb_source_window_spectra_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                                       camb_source_window_t counts, camb_source_window_t lensing,
                                       const camb_count_terms_t* terms, const int* ells, size_t ell_count,
                                       const real_t* k, const transfer_power_t* power, size_t k_count,
                                       real_t step_scale, const camb_scalar_initial_condition_t* condition,
                                       camb_window_spectrum_t* out);

#endif
