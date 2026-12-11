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

typedef struct {
  int lmax[PLANCK_CLIK_SPECTRA];      /* -1 when absent, otherwise inclusive. */
  size_t offset[PLANCK_CLIK_SPECTRA]; /* Starting index for each used block. */
  int maximum_ell;
  size_t nuisance_offset, nuisance_count, vector_size;
  const char* names[PLANCK_PLIK_NUISANCE_COUNT];
  planck_release_t release;
} planck_clik_layout_t;

typedef struct planck_clik planck_clik_t;

/** Resolve the selected PR3 products without opening data. Combined products
 * use one block per spectrum through the highest requested multipole and
 * share a single A_planck. Names and release paths have static lifetime. */
int planck_clik_layout(const cmb_options_t* options, planck_clik_layout_t* out);

/** Load a reusable native PR3 likelihood. Only planck_root, the product
 * selections and nuisance/calibration settings are used. Paths and input
 * JSON are not retained. Use one handle per thread. Returns NULL on error. */
planck_clik_t* planck_clik_open(const cmb_options_t* options);
void planck_clik_close(planck_clik_t* handle);

/** Borrow the active layout and nuisance defaults until close. */
const planck_clik_layout_t* planck_clik_info(const planck_clik_t* handle);
const real_t* planck_clik_defaults(const planck_clik_t* handle);

/** Evaluate raw C_l indexed directly by ell with the selected defaults.
 * Use microkelvin squared for TT, EE, BB and TE and dimensionless PP.
 * Unselected components are zero. On error the score remains unchanged. */
int planck_clik_score(planck_clik_t* handle, const cmb_point_t* spectra, size_t count, cmb_planck_loglike_t* out);

/** Pack a raw spectrum and the active nuisance defaults for independent
 * evaluation. The output must hold exactly info->vector_size values. */
int planck_clik_pack(const planck_clik_t* handle, const cmb_point_t* spectra, size_t count, real_t* vector,
                     size_t length);

/** Evaluate one clik vector, including ell 0 and 1 of each active block,
 * followed by all nuisance parameters in release order. Vector parameters
 * override the handle defaults for this call only. */
int planck_clik_compute(planck_clik_t* handle, const real_t* vector, size_t length, cmb_planck_loglike_t* out);

/** Read a full whitespace-delimited vector or a binary64 FITS check_param.
 * A lensing-only cl_fid FITS image omits A_planck and uses unit calibration.
 * The caller owns the stream and vector. Discard vector on failure. */
int planck_clik_read(const planck_clik_t* handle, FILE* stream, real_t* vector, size_t length);

#endif
