#ifndef PLANCK_CLIK_H
#define PLANCK_CLIK_H

#include <cmb/cmb.h>
#include <planck/planck_plik.h>
#include <planck/planck_release.h>

/** Spectrum order in the PR3 clik parameter vector. PP is present for
 * lensing only. The baseline products never request TB or EB. */
typedef enum {
  PLANCK_CLIK_PP,
  PLANCK_CLIK_TT,
  PLANCK_CLIK_EE,
  PLANCK_CLIK_BB,
  PLANCK_CLIK_TE,
  PLANCK_CLIK_TB,
  PLANCK_CLIK_EB,
  PLANCK_CLIK_SPECTRA
} planck_clik_field_t;

/** Offsets and inclusive multipole limits of the packed Clik spectra and nuisance parameters. */
typedef struct {
  int lmax[PLANCK_CLIK_SPECTRA];      /**< -1 when absent, otherwise inclusive. */
  size_t offset[PLANCK_CLIK_SPECTRA]; /**< Starting index for each used block. */
  int maximum_ell;
  size_t nuisance_offset, nuisance_count, vector_size;
  const char* names[PLANCK_PLIK_NUISANCE_COUNT];
  planck_release_t release;
} planck_clik_layout_t;

typedef struct planck_clik planck_clik_t;

/** Resolve the selected PR3 products without opening data.
 * Combined products use one block per spectrum through the highest requested
 * multipole and share a single A_planck. Names and release paths have static
 * lifetime.
 * @param options Product selection options.
 * @param out Output layout populated on success.
 * @return Zero on success, one if @p out is NULL, selection is invalid, or no
 * product is enabled.
 */
int planck_clik_layout(const cmb_options_t* options, planck_clik_layout_t* out);

/** Load a reusable native PR3 likelihood. Only planck_root, the product
 * selections and nuisance/calibration settings are used. Paths and input
 * JSON are not retained. Use one handle per thread. Returns NULL on error.
 * @param options Likelihood selection, root path, and optional overrides.
 * @return Newly allocated handle owned by the caller, or NULL on error.
 */
planck_clik_t* planck_clik_open(const cmb_options_t* options);
/** Close all sub-likelihoods and retained streams and free @p handle.
 * @param handle Handle returned by planck_clik_open(), or NULL.
 */
void planck_clik_close(planck_clik_t* handle);

/** Borrow the active layout until planck_clik_close().
 * @param handle Open likelihood handle.
 * @return Borrowed layout pointer, or NULL if @p handle is NULL.
 */
const planck_clik_layout_t* planck_clik_info(const planck_clik_t* handle);
/** Borrow the active nuisance defaults until planck_clik_close().
 * @param handle Open likelihood handle.
 * @return Borrowed array of @c info->nuisance_count defaults, or NULL if @p handle is NULL.
 */
const real_t* planck_clik_defaults(const planck_clik_t* handle);

/** Evaluate raw C_l indexed directly by ell with the selected defaults.
 * Use microkelvin squared for TT, EE, BB and TE and dimensionless PP.
 * Unselected components are zero. On error the score remains unchanged.
 * @param handle Open likelihood handle.
 * @param spectra Raw spectra indexed directly by multipole ell.
 * @param count Number of entries in @p spectra (must exceed @c maximum_ell).
 * @param out Output log-likelihood breakdown updated only on success.
 * @return Zero on success, one on error.
 */
int planck_clik_score(planck_clik_t* handle, const cmb_point_t* spectra, size_t count, cmb_planck_loglike_t* out);

/** Pack a raw spectrum and the active nuisance defaults for independent
 * evaluation. The output must hold exactly info->vector_size values.
 * @param handle Open likelihood handle.
 * @param spectra Raw spectra indexed directly by multipole ell.
 * @param count Number of entries in @p spectra (must exceed @c maximum_ell).
 * @param vector Output buffer of size @p length.
 * @param length Exact required vector size (@c info->vector_size).
 * @return Zero on success, one on invalid arguments or nonfinite output values.
 */
int planck_clik_pack(const planck_clik_t* handle, const cmb_point_t* spectra, size_t count, real_t* vector,
                     size_t length);

/** Evaluate one clik vector, including ell 0 and 1 of each active block,
 * followed by all nuisance parameters in release order. Vector parameters
 * override the handle defaults for this call only.
 * @param handle Open likelihood handle.
 * @param vector Packed spectrum and nuisance vector.
 * @param length Exact required vector size (@c info->vector_size).
 * @param out Output log-likelihood breakdown updated only on success.
 * @return Zero on success, one on invalid arguments, nonfinite values, allocation failure, or scorer error.
 */
int planck_clik_compute(planck_clik_t* handle, const real_t* vector, size_t length, cmb_planck_loglike_t* out);

/** Read a full whitespace-delimited vector or a binary64 FITS check_param.
 * A lensing-only cl_fid FITS image omits A_planck and uses unit calibration.
 * The caller owns the stream and vector. Discard @p vector on failure.
 * @param handle Open likelihood handle.
 * @param stream Open input stream positioned at the text vector or FITS header.
 * @param vector Caller-owned output buffer.
 * @param length Exact required vector size (@c info->vector_size).
 * @return Zero on success, one on invalid input, parse/FITS error, trailing tokens, or nonfinite values.
 */
int planck_clik_read(const planck_clik_t* handle, FILE* stream, real_t* vector, size_t length);

#endif
