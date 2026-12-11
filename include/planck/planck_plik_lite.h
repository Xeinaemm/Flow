#ifndef PLANCK_PLIK_LITE_H
#define PLANCK_PLIK_LITE_H

#include <cmb/cmb.h>
#include <helpers/real.h>
#include <stdio.h>

#define PLANCK_PLIK_LITE_TT "hi_l/plik_lite/plik_lite_v22_TT.clik/clik"
#define PLANCK_PLIK_LITE_TTTEEE "hi_l/plik_lite/plik_lite_v22_TTTEEE.clik/clik"

typedef struct planck_plik_lite_t planck_plik_lite_t;

/** Read blmin.dat, blmax.dat, bweight.dat, cl_cmb_plik_v22.dat, and
 * c_matrix_plik_v22.dat from the release. Streams remain caller-owned.
 * @param lower Bin lower-index text stream (blmin.dat).
 * @param upper Bin upper-index text stream (blmax.dat).
 * @param weights Multipole weight text stream (bweight.dat).
 * @param observed Bandpower data text stream (cl_cmb_plik_v22.dat).
 * @param covariance Fortran binary covariance stream (c_matrix_plik_v22.dat).
 * @param polarization Nonzero for TTTEEE, zero for TT-only.
 * @return Caller-owned Plik-lite handle, or NULL on invalid input or load error.
 */
planck_plik_lite_t* planck_plik_lite_load(FILE* lower, FILE* upper, FILE* weights, FILE* observed, FILE* covariance,
                                          int polarization);
/** Free a handle returned by planck_plik_lite_load().
 * @param data Handle to free, or NULL.
 */
void planck_plik_lite_free(planck_plik_lite_t* data);

/** Score raw C_l in microkelvin squared, indexed by multipole.
 * @param data Loaded Plik-lite handle.
 * @param spectra Raw C_l in microkelvin squared indexed directly by ell.
 * @param count Number of entries in @p spectra (must exceed CMB_HIGH_MIN_ELL).
 * @param a_planck Positive finite overall Planck map calibration factor.
 * @param score Output receiving -0.5 * chi_squared on success.
 * @return Zero on success, one on invalid input or nonfinite chi_squared.
 */
int planck_plik_lite_score(const planck_plik_lite_t* data, const cmb_point_t* spectra, size_t count, real_t a_planck,
                           real_t* score);

#endif
