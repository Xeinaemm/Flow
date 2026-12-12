#ifndef PLANCK_RELEASE_H
#define PLANCK_RELEASE_H

#include <cmb/cmb.h>

/* File positions in each PR3 product. The TT-only Plik release omits the
 * EE noise template. Check parameters follow the foreground templates. */
enum { SIMALL_EE, SIMALL_BB, SIMALL_FILE_COUNT };
enum {
  LENS_BINS,
  LENS_RESPONSE,
  LENS_OFFSET,
  LENS_OBSERVED,
  LENS_PRECISION,
  LENS_FILE_COUNT
};
enum {
  LITE_MIN,
  LITE_MAX,
  LITE_WEIGHTS,
  LITE_OBSERVED,
  LITE_COVARIANCE,
  LITE_FILE_COUNT
};
enum {
  PLIK_BIN_MIN,
  PLIK_BIN_MAX,
  PLIK_WEIGHTS,
  PLIK_MIXING,
  PLIK_MASK,
  PLIK_ORDER,
  PLIK_OBSERVED,
  PLIK_PRECISION,
  PLIK_CAL_MAPS,
  PLIK_CAL_WEIGHTS,
  PLIK_CAL_PAIRS,
  PLIK_CIB,
  PLIK_CIB_SZ,
  PLIK_THERMAL_SZ,
  PLIK_KINETIC_SZ,
  PLIK_DUST_TT,
  PLIK_LEAKAGE,
  PLIK_NOISE_EE,
  PLIK_SUBPIXEL,
  PLIK_CHECK,
  PLIK_FILE_COUNT,
  PLIK_TT_SUBPIXEL = PLIK_NOISE_EE,
  PLIK_TT_CHECK,
  PLIK_TT_FILE_COUNT
};

/* A release file is relative to the extracted plc_3.0 directory. Scoring
 * and the CLI's preflight checks use the same ordered lists of inputs. */
typedef struct {
  const char *path, *sha256;
} planck_input_t;

typedef struct {
  const planck_input_t *files;
  size_t count;
} planck_product_t;

typedef struct {
  planck_product_t commander, simall, lensing, plik;
  const char *low_label, *lensing_label, *plik_label;
} planck_release_t;

/** Resolve a PR3 product combination. No data are opened. */
int planck_release_select(const cmb_options_t *options, planck_release_t *out);

#endif
