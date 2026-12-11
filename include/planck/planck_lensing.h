#ifndef PLANCK_LENSING_H
#define PLANCK_LENSING_H

#include <cmb/cmb.h>
#include <helpers/real.h>
#include <stdio.h>

#define PLANCK_PR3_LENSING                                             \
  "lensing/smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8.clik_lensing/" \
  "clik_lensing"
#define PLANCK_PR3_LENSING_MARGINAL                                      \
  "lensing/"                                                             \
  "smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8_CMBmarged.clik_lensing/" \
  "clik_lensing"
/** Maximum theoretical multipole read by the Planck PR3 lensing response. */
enum { PLANCK_PR3_LENSING_LMAX = 2500 };

typedef struct planck_lensing_t planck_lensing_t;

/** Read the baseline PR3 lensing products. Streams remain owned by the caller.
 * @param bins Bandpower window stream.
 * @param response First-order response matrix stream.
 * @param offset Linearization offset stream.
 * @param observed Measured bandpower stream.
 * @param precision Inverse covariance stream.
 * @return Newly allocated lensing handle owned by the caller, or NULL on error.
 */
planck_lensing_t* planck_lensing_load(FILE* bins, FILE* response, FILE* offset, FILE* observed, FILE* precision);
/** Read the CMB-marginalized PR3 lensing products.
 * Streams remain owned by the caller.
 * @param bins Bandpower window stream.
 * @param response First-order response matrix stream.
 * @param offset Linearization offset stream.
 * @param observed Measured bandpower stream.
 * @param precision Inverse covariance stream.
 * @return Newly allocated lensing handle owned by the caller, or NULL on error.
 */
planck_lensing_t* planck_lensing_load_marginal(FILE* bins, FILE* response, FILE* offset, FILE* observed,
                                               FILE* precision);
/** Release a handle returned by planck_lensing_load() or planck_lensing_load_marginal().
 * @param data Handle to free, or NULL.
 */
void planck_lensing_free(planck_lensing_t* data);

/** Evaluate raw C_l through L=2500, with CMB spectra in microkelvin squared.
 * The lensing potential spectrum is dimensionless. Returns one on invalid
 * input and leaves @p log_likelihood untouched.
 * @param data Loaded lensing handle.
 * @param spectra Raw spectra indexed directly by multipole ell.
 * @param count Number of entries in @p spectra (must be at least L=2501).
 * @param a_planck Positive finite overall Planck map calibration factor.
 * @param log_likelihood Output receiving -0.5 * chi_squared on success.
 * @return Zero on success, one on invalid input or invalid chi_squared.
 */
int planck_lensing_score(const planck_lensing_t* data, const cmb_point_t* spectra, size_t count, real_t a_planck,
                         real_t* log_likelihood);

#endif
