#ifndef CAMB_BISPECTRUM_H
#define CAMB_BISPECTRUM_H

#include <constants.h>
#include <helpers/real.h>

/** Scalar bispectrum sampling and output selection. A zero base selects the full
 * CAMB table. Otherwise each delta selects l3 = l2 + delta at l1 = base. */
typedef struct {
  int lensing;           /**< Enable the lensing bispectrum and its denser scalar projection. */
  int primordial;        /**< Enable the local primordial template at unit f_NL. */
  int export_alpha_beta; /**< Request the radial temperature and polarization kernels. */
  int fields;            /**< One for temperature only, two or zero for temperature and E polarization. */
  int parity_odd;        /**< Include single-B slices when the sum of orders is odd. */
  int base, ndelta, delta[CAMB_BISPECTRUM_MAX_DELTAS];
  int full;   /**< Include the full table in addition to the selected slices. */
  int sparse; /**< Keep only sampled second orders in the full table. */
} camb_bispectrum_options_t;

/** Check if a calculation needs the bispectrum projection grids.
 * @param options Selected scalar bispectrum templates.
 * @return Nonzero for any enabled template.
 */
static inline int camb_bispectrum_enabled(const camb_bispectrum_options_t* options) {
  return options && (options->lensing || options->primordial);
}

/** One multipole of scalar lensed C_ell in microkelvin squared and
 * potential cross-spectra with unlensed T and E in microkelvin.
 * The reference monopole is CMB_DEFAULT_TEMPERATURE_K. */
typedef struct {
  real_t tt, ee, te;
  real_t phi_t, phi_e;
} camb_bispectrum_leg_t;

/** Even triangles contain the reduced bispectrum. Odd triangles contain
 * the real coefficient of the angle-averaged single-B signal used by CAMB. */
typedef enum { CAMB_BISPECTRUM_EVEN, CAMB_BISPECTRUM_ODD } camb_bispectrum_parity_t;

/** Scalar template attached to one result. */
typedef enum { CAMB_BISPECTRUM_LENSING, CAMB_BISPECTRUM_LOCAL } camb_bispectrum_kind_t;

/** One sorted triangle in microkelvin cubed. Read the first count columns.
 * Even order is TTT, TTE, TET, TEE, ETT, ETE, EET, EEE.
 * Odd order is TTB, TEB, TBT, TBE, ETB, EEB, EBT, EBE, BTT, BTE, BET, BEE. */
typedef struct {
  int l1, l2, l3;
  camb_bispectrum_parity_t parity;
  camb_bispectrum_kind_t kind;
  int count;
  real_t value[CAMB_BISPECTRUM_ODD_CHANNELS];
} camb_bispectrum_row_t;

/** Consume one borrowed triangle. Copy it before returning to retain it.
 * @param context State supplied by the caller.
 * @param row Sorted triangle with its nonzero-parity columns.
 * @return Zero to continue or nonzero to abort the stream.
 */
typedef int (*camb_bispectrum_writer_t)(void* context, const camb_bispectrum_row_t* row);

/** Alpha in inverse cubic Mpc and beta scaled by CAMB's InternalScale. */
typedef struct {
  real_t alpha_t, beta_t, alpha_e, beta_e;
} camb_bispectrum_radial_t;

/** Consume a borrowed radial sample of the primordial local template.
 * @param context State supplied by the caller.
 * @param radius Comoving radius in Mpc, in ascending order.
 * @param width Radial quadrature width in Mpc.
 * @param ell Multipole for this sample, starting at two.
 * @param radial T and E kernels. E is zero in temperature-only calculations.
 * @return Zero to continue or nonzero to stop.
 */
typedef int (*camb_bispectrum_radial_writer_t)(void* context, real_t radius, real_t width, int ell,
                                               const camb_bispectrum_radial_t* radial);

/** Optional output receivers and the state forwarded to both writers. */
typedef struct {
  camb_bispectrum_writer_t write;
  void* context;
  camb_bispectrum_radial_writer_t radial;
} camb_bispectrum_sink_t;

/** Check the field count, slice geometry, parity and requested band.
 * @param options Bispectrum selection.
 * @param lmax Last available scalar multipole.
 * @return Zero for a supported selection or nonzero for invalid input.
 */
int camb_bispectrum_validate(const camb_bispectrum_options_t* options, int lmax);

/** Evaluate a single sorted triangle, including both temperature and polarization.
 * @param spectra Array indexed by multipole from 2 through lmax.
 * @param lmax Last available scalar multipole.
 * @param l1 First order, at least two.
 * @param l2 Second order, at least l1.
 * @param l3 Third order, between l2 and the smaller of lmax and l1 + l2.
 * @param row Destination for all columns of the triangle's parity.
 * @return Zero on success, nonzero on invalid input or numerical failure.
 */
int camb_lensing_triangle(const camb_bispectrum_leg_t* spectra, int lmax, int l1, int l2, int l3,
                          camb_bispectrum_row_t* row);

/** Stream CAMB's sampled scalar lensing bispectrum without storing a triangle cube.
 * @param spectra Raw scalar spectra indexed from 2 through lmax.
 * @param lmax Last available scalar multipole.
 * @param accuracy CAMB AccuracyBoost for sampling the first order.
 * @param options Selection of fields and triangles, with lensing enabled.
 * @param sink Required synchronous receiver. A failed stream may have delivered earlier rows.
 * @return Zero on completion, nonzero on invalid input, allocation failure, cancellation or writer failure.
 */
int camb_lensing_bispectrum(const camb_bispectrum_leg_t* spectra, int lmax, real_t accuracy,
                            const camb_bispectrum_options_t* options, camb_bispectrum_sink_t sink);

#endif
