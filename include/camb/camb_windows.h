#ifndef CAMB_WINDOWS_H
#define CAMB_WINDOWS_H

#include <constants.h>
#include <helpers/real.h>
#include <stddef.h>

/** Gaussian selection centered at a redshift, with width in redshift or in scale factor for 21 cm. */
typedef struct camb_gaussian_window_t {
  real_t redshift, sigma, bias;
} camb_gaussian_window_t;

/** Density evolution and optional velocity, metric and magnification terms for number counts. */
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

/** Flags for line sources, thermal evolution, polarization and power normalization. */
enum {
  CAMB_21CM_VELOCITY_DISTORTION = 1,
  CAMB_21CM_EVOLVE_IONIZATION = 2,
  CAMB_21CM_EVOLVE_SPIN = 4,
  CAMB_21CM_PHOTON_DIPOLE = 8,
  CAMB_21CM_PHOTON_QUADRUPOLE = 16,
  CAMB_21CM_OMIT_BASIC = 32,
  CAMB_21CM_FRACTIONAL_POWER = 64,
  CAMB_21CM_REIONIZATION_POLARIZATION = 128,
  CAMB_21CM_EXTRA = 256,
};

/** Observable obtained by projecting one redshift distribution. */
typedef enum { CAMB_WINDOW_COUNTS, CAMB_WINDOW_LENSING, CAMB_WINDOW_21CM } camb_window_kind_t;

typedef struct CambSplinedWindow CambSplinedWindow;

/** One indexed redshift selection. A borrowed spline replaces the Gaussian
 * parameters for both the observed distribution and the tracer bias. */
typedef struct {
  camb_window_kind_t kind;
  camb_gaussian_window_t selection;
  real_t count_slope;               /**< d log10(N) / dm, specific to this counts sample. */
  const CambSplinedWindow* splined; /**< Optional table, kept alive through the projection. */
} camb_redshift_window_t;

/** Covariance fields are temperature, E, CMB deflection and then the
 * configured windows in input order. */
enum { CAMB_FIELD_T, CAMB_FIELD_E, CAMB_FIELD_P, CAMB_FIRST_WINDOW };

/** Redshift selections and shared source terms for the sampled scalar solver.
 * The comoving density rate is derived on the time grid when evolve_counts
 * is set. The per-window slope overrides the common count slope. */
typedef struct {
  const camb_redshift_window_t* items; /**< Borrowed array with count entries. */
  size_t count;
  camb_count_terms_t counts;
  unsigned line_terms; /**< CAMB_21CM flags shared by all line selections. */
  int evolve_counts, limber;
  int omit_cmb, omit_cmb_lensing;
  int omit_remapping; /**< Retain deflection cross spectra when do_lensing is false. */
  unsigned limber_phi_lmin;
  real_t kmax_boost; /**< Positive multiplier for window wavenumber support, zero uses one. */
} camb_window_options_t;

/** Test for line sources before choosing the thermal and perturbation grids.
 * @param options Optional redshift distributions.
 * @return Nonzero if a selection measures redshifted hydrogen emission.
 */
static inline int camb_windows_have_21cm(const camb_window_options_t* options) {
  if (!options || !options->items || options->count > CAMB_MAX_WINDOWS) return 0;
  for (size_t i = 0; i < options->count; ++i)
    if (options->items[i].kind == CAMB_WINDOW_21CM) return 1;
  return 0;
}

/** One upper-triangular entry in the unlensed D_ell matrix.
 * T and E are dimensionless. Hydrogen line fields are in mK or fractional brightness.
 * P includes sqrt(ell*(ell+1)), and lensing windows are convergence maps. */
typedef struct {
  int ell;
  size_t first, second;
  real_t lqc, gr;
} camb_window_covariance_t;

/** Consume one borrowed covariance entry.
 * @param context State supplied by the receiver.
 * @param row Upper-triangular element, valid during this call.
 * @return Zero to continue or nonzero to abort.
 */
typedef int (*camb_window_writer_t)(void* context, const camb_window_covariance_t* row);

/** Optional receiver for the scalar source covariance matrix. */
typedef struct {
  camb_window_writer_t write;
  void* context;
} camb_window_sink_t;

#endif
