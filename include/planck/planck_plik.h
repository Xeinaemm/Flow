#ifndef PLANCK_PLIK_H
#define PLANCK_PLIK_H

#include <cmb/cmb.h>
#include <constants.h>
#include <helpers/real.h>
#include <stdio.h>

#define PLANCK_PR3_PLIK "hi_l/plik/plik_rd12_HM_v22b_TTTEEE.clik/clik/lkl_0"
#define PLANCK_PR3_PLIK_TT "hi_l/plik/plik_rd12_HM_v22_TT.clik/clik/lkl_0"

enum {
  PLANCK_PLIK_MAPS = 6,
  PLANCK_PLIK_RELATIVE_GAINS = 5,
};

typedef struct planck_plik_t planck_plik_t;
typedef struct {
  real_t band[PLANCK_PLIK_BANDS][PLANCK_PLIK_MAPS][PLANCK_PLIK_MAPS];
} planck_plik_model_t;

typedef struct {
  FILE *bin_min, *bin_max, *weights, *mixing;
  FILE *mask, *order, *observed, *precision;
  FILE *calibration_maps, *calibration_weights, *calibration_pairs;
} planck_plik_products_t;

enum { PLANCK_PLIK_NUISANCE_COUNT = 47, PLANCK_PLIK_TT_NUISANCE_COUNT = 20 };

typedef struct {
  FILE *cib, *cib_sz, *thermal_sz, *kinetic_sz;
  FILE *dust_tt, *leakage, *noise_ee, *subpixel;
} planck_plik_foregrounds_t;

/** nuisance_t parameter names in the released check-vector order. */
extern const char* const planck_plik_nuisance_names[PLANCK_PLIK_NUISANCE_COUNT];
const char* planck_plik_tt_nuisance_name(size_t index);

/** Score the baseline PR3 TTTEEE likelihood with all released components.
 * Input spectra are raw C_l through multipole 2508. The caller owns the
 * template streams, which must be positioned at their FITS headers.
 */
int planck_plik_evaluate(const planck_plik_t* dataset, const planck_plik_foregrounds_t* foregrounds,
                         const cmb_point_t* spectra, size_t count, const real_t nuisance[PLANCK_PLIK_NUISANCE_COUNT],
                         real_t* log_likelihood);
int planck_plik_evaluate_tt(const planck_plik_t* dataset, const planck_plik_foregrounds_t* foregrounds,
                            const cmb_point_t* spectra, size_t count,
                            const real_t nuisance[PLANCK_PLIK_TT_NUISANCE_COUNT], real_t* log_likelihood);

/** Read the baseline TTTEEE Gaussian products. The caller owns all streams. */
planck_plik_t* planck_plik_load(const planck_plik_products_t* products);
planck_plik_t* planck_plik_load_tt(const planck_plik_products_t* products);
void planck_plik_free(planck_plik_t* dataset);

/** Bin raw CMB C_l in microkelvin squared into the six-map model.
 * Foreground, noise and calibration components can then modify the model.
 */
int planck_plik_bin_cmb(const planck_plik_t* dataset, const cmb_point_t* spectra, size_t count,
                        planck_plik_model_t* model);

/** Add a released cnoise-format template to the binned model.
 * The upper-triangle amplitudes and optional color factors use map order
 * 100T, 143T, 217T, 100E, 143E, 217E. At a positive pivot, amplitudes
 * specify D_l at that multipole. A zero pivot applies the raw template
 * normalization. The caller owns the stream.
 */
int planck_plik_add_template(const planck_plik_t* dataset, FILE* image,
                             const real_t amplitude[PLANCK_PLIK_MAPS][PLANCK_PLIK_MAPS],
                             const real_t color[PLANCK_PLIK_MAPS], int pivot, planck_plik_model_t* model);

/** Add a separable foreground with C_l proportional to (ell/pivot)^index.
 * Upper-triangle amplitudes specify D_l at the pivot in the six-map order
 * used by planck_plik_add_template. Use index zero for Poisson point sources.
 */
int planck_plik_add_power_law(const planck_plik_t* dataset, const real_t amplitude[PLANCK_PLIK_MAPS][PLANCK_PLIK_MAPS],
                              real_t pivot, real_t index, planck_plik_model_t* model);

/** Add the released kinetic SZ template to temperature pairs.
 * Amplitude specifies D_3000, and the caller owns the template stream.
 */
int planck_plik_add_ksz(const planck_plik_t* dataset, FILE* image, real_t amplitude, planck_plik_model_t* model);

/** Add the baseline CIB, thermal SZ, and CIB-SZ cross-spectrum.
 * The CIB and SZ amplitudes specify D_3000 at 217 and 143 GHz respectively.
 * The caller owns the three release template streams.
 */
int planck_plik_add_cib_sz(const planck_plik_t* dataset, FILE* cib, FILE* thermal_sz, FILE* cross, real_t a_cib,
                           real_t cib_index, real_t a_sz, real_t correlation, planck_plik_model_t* model);

/** Calibrate a binned map model after adding foreground and noise.
 * Relative power gains follow the release order: 100T, 217T, 100P, 143P,
 * 217P. The reference temperature map has unit relative gain. Returns one
 * on invalid calibration parameters and leaves the model untouched.
 */
int planck_plik_calibrate(const planck_plik_t* dataset, const real_t relative[PLANCK_PLIK_RELATIVE_GAINS], real_t a_pol,
                          real_t a_planck, planck_plik_model_t* model);

/** Score a complete binned map model with the release mask and precision. */
int planck_plik_score(const planck_plik_t* dataset, const planck_plik_model_t* model, real_t* log_likelihood);

#endif
