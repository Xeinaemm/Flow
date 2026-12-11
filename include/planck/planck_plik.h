#ifndef PLANCK_PLIK_H
#define PLANCK_PLIK_H

#include <cmb/cmb.h>
#include <constants.h>
#include <helpers/real.h>
#include <stdio.h>

#define PLANCK_PR3_PLIK "hi_l/plik/plik_rd12_HM_v22b_TTTEEE.clik/clik/lkl_0"
#define PLANCK_PR3_PLIK_TT "hi_l/plik/plik_rd12_HM_v22_TT.clik/clik/lkl_0"

/** Map count and independent relative gains in the full Plik calibration model. */
enum {
  PLANCK_PLIK_MAPS = 6,
  PLANCK_PLIK_RELATIVE_GAINS = 5,
};

typedef struct planck_plik_t planck_plik_t;
/** Predicted auto- and cross-spectra indexed by multipole band and pair of maps. */
typedef struct {
  real_t band[PLANCK_PLIK_BANDS][PLANCK_PLIK_MAPS][PLANCK_PLIK_MAPS];
} planck_plik_model_t;

/** Open data streams for Plik binning, map selection, measured spectra and precision. */
typedef struct {
  FILE *bin_min, *bin_max, *weights, *mixing;
  FILE *mask, *order, *observed, *precision;
  FILE *calibration_maps, *calibration_weights, *calibration_pairs;
} planck_plik_products_t;

/** Packed nuisance vector lengths for the full and temperature-only likelihoods. */
enum { PLANCK_PLIK_NUISANCE_COUNT = 47, PLANCK_PLIK_TT_NUISANCE_COUNT = 20 };

/** Foreground, beam leakage and noise template streams for the selected Plik release. */
typedef struct {
  FILE *cib, *cib_sz, *thermal_sz, *kinetic_sz;
  FILE *dust_tt, *leakage, *noise_ee, *subpixel;
} planck_plik_foregrounds_t;

/** nuisance_t parameter names in the released check-vector order. */
extern const char* const planck_plik_nuisance_names[PLANCK_PLIK_NUISANCE_COUNT];
/** Return the nuisance parameter name at @p index in Plik TT-only order.
 * @param index Parameter index in 0..PLANCK_PLIK_TT_NUISANCE_COUNT-1.
 * @return Static parameter name string, or NULL if @p index is out of range.
 */
const char* planck_plik_tt_nuisance_name(size_t index);

/** Score the baseline PR3 TTTEEE likelihood with all released components.
 * Input spectra are raw C_l through multipole 2508. The caller owns the
 * template streams, which must be positioned at their FITS headers.
 * @param dataset Loaded Plik TTTEEE handle.
 * @param foregrounds Caller-owned foreground template streams.
 * @param spectra Raw C_l in microkelvin squared indexed directly by ell.
 * @param count Number of entries in @p spectra.
 * @param nuisance Nuisance vector in released check-vector order.
 * @param log_likelihood Output receiving -0.5 * chi_squared on success.
 * @return Zero on success, one on error.
 */
int planck_plik_evaluate(const planck_plik_t* dataset, const planck_plik_foregrounds_t* foregrounds,
                         const cmb_point_t* spectra, size_t count, const real_t nuisance[PLANCK_PLIK_NUISANCE_COUNT],
                         real_t* log_likelihood);
/** Score the baseline PR3 Plik TT-only likelihood with its 20 nuisance parameters.
 * Expands @p nuisance into the shared foreground model with A_pol fixed to 1
 * and skips polarization templates.
 * @param dataset Loaded Plik TT-only handle.
 * @param foregrounds Caller-owned template streams positioned at their FITS headers.
 * @param spectra Raw C_l in microkelvin squared through multipole 2508.
 * @param count Number of entries in @p spectra.
 * @param nuisance TT-only nuisance vector in released check-vector order.
 * @param log_likelihood Output receiving -0.5 * chi_squared on success.
 * @return Zero on success, one if @p nuisance is NULL or evaluation fails.
 */
int planck_plik_evaluate_tt(const planck_plik_t* dataset, const planck_plik_foregrounds_t* foregrounds,
                            const cmb_point_t* spectra, size_t count,
                            const real_t nuisance[PLANCK_PLIK_TT_NUISANCE_COUNT], real_t* log_likelihood);

/** Read the baseline TTTEEE Gaussian products. The caller owns all streams.
 * @param products Caller-owned FITS streams for the TTTEEE products.
 * @return Caller-owned Plik handle, or NULL on error.
 */
planck_plik_t* planck_plik_load(const planck_plik_products_t* products);
/** Read the baseline TT-only Gaussian products. The caller owns all streams.
 * @param products Caller-owned FITS streams for the TT-only products.
 * @return Caller-owned Plik handle, or NULL on error.
 */
planck_plik_t* planck_plik_load_tt(const planck_plik_products_t* products);
/** Free a handle returned by planck_plik_load() or planck_plik_load_tt().
 * @param dataset Handle to free, or NULL.
 */
void planck_plik_free(planck_plik_t* dataset);

/** Bin raw CMB C_l in microkelvin squared into the six-map model.
 * Foreground, noise and calibration components can then modify the model.
 * @param dataset Loaded Plik handle.
 * @param spectra Raw C_l indexed directly by multipole ell.
 * @param count Number of entries in @p spectra (must exceed CMB_HIGH_MIN_ELL).
 * @param model Output six-map bandpower model.
 * @return Zero on success, one on invalid input or nonfinite binned power.
 */
int planck_plik_bin_cmb(const planck_plik_t* dataset, const cmb_point_t* spectra, size_t count,
                        planck_plik_model_t* model);

/** Add a released cnoise-format template to the binned model.
 * The upper-triangle amplitudes and optional color factors use map order
 * 100T, 143T, 217T, 100E, 143E, 217E. At a positive pivot, amplitudes
 * specify D_l at that multipole. A zero pivot applies the raw template
 * normalization. The caller owns the stream.
 * @param dataset Loaded Plik handle.
 * @param image Caller-owned FITS template stream positioned at its header.
 * @param amplitude Upper-triangle map-pair amplitudes.
 * @param color Optional per-map color factors, or NULL.
 * @param pivot Normalization multipole in 0..TEMPLATE_MULTIPOLES-1 (0 for raw).
 * @param model Model updated only on success.
 * @return Zero on success, one on invalid input, allocation/read error, or nonfinite value.
 */
int planck_plik_add_template(const planck_plik_t* dataset, FILE* image,
                             const real_t amplitude[PLANCK_PLIK_MAPS][PLANCK_PLIK_MAPS],
                             const real_t color[PLANCK_PLIK_MAPS], int pivot, planck_plik_model_t* model);

/** Add a separable foreground with C_l proportional to (ell/pivot)^index.
 * Upper-triangle amplitudes specify D_l at the pivot in the six-map order
 * used by planck_plik_add_template. Use index zero for Poisson point sources.
 * @param dataset Loaded Plik handle.
 * @param amplitude Upper-triangle map-pair amplitudes at @p pivot.
 * @param pivot Positive finite pivot multipole.
 * @param index Finite power-law index in C_l.
 * @param model Model updated only on success.
 * @return Zero on success, one on invalid input or nonfinite bandpower.
 */
int planck_plik_add_power_law(const planck_plik_t* dataset, const real_t amplitude[PLANCK_PLIK_MAPS][PLANCK_PLIK_MAPS],
                              real_t pivot, real_t index, planck_plik_model_t* model);

/** Add the released kinetic SZ template to temperature pairs.
 * Amplitude specifies D_3000, and the caller owns the template stream.
 * @param dataset Loaded Plik handle.
 * @param image Caller-owned kSZ template FITS stream positioned at its header.
 * @param amplitude Finite D_3000 normalization.
 * @param model Model updated only on success.
 * @return Zero on success, one on invalid input, read error, zero pivot, or nonfinite value.
 */
int planck_plik_add_ksz(const planck_plik_t* dataset, FILE* image, real_t amplitude, planck_plik_model_t* model);

/** Add the baseline CIB, thermal SZ, and CIB-SZ cross-spectrum.
 * The CIB and SZ amplitudes specify D_3000 at 217 and 143 GHz respectively.
 * The caller owns the three release template streams.
 * @param dataset Loaded Plik handle.
 * @param cib Caller-owned CIB template FITS stream.
 * @param thermal_sz Caller-owned thermal SZ template FITS stream.
 * @param cross Caller-owned CIB-SZ cross template FITS stream.
 * @param a_cib Nonnegative finite CIB amplitude at 217 GHz (D_3000).
 * @param cib_index Finite CIB spectral index.
 * @param a_sz Nonnegative finite thermal SZ amplitude at 143 GHz (D_3000).
 * @param correlation Finite CIB-SZ correlation parameter (xi_sz_cib).
 * @param model Model updated only on success.
 * @return Zero on success, one on invalid input, allocation/read error, zero pivot, or nonfinite value.
 */
int planck_plik_add_cib_sz(const planck_plik_t* dataset, FILE* cib, FILE* thermal_sz, FILE* cross, real_t a_cib,
                           real_t cib_index, real_t a_sz, real_t correlation, planck_plik_model_t* model);

/** Calibrate a binned map model after adding foreground and noise.
 * Relative power gains follow the release order: 100T, 217T, 100P, 143P,
 * 217P. The reference temperature map has unit relative gain. Returns one
 * on invalid calibration parameters and leaves the model untouched.
 * @param dataset Loaded Plik handle.
 * @param relative Positive finite relative power gains in release order.
 * @param a_pol Positive finite polarization calibration factor.
 * @param a_planck Positive finite overall Planck map calibration factor.
 * @param model Model scaled in place on success.
 * @return Zero on success, one on invalid calibration parameters or nonfinite scale.
 */
int planck_plik_calibrate(const planck_plik_t* dataset, const real_t relative[PLANCK_PLIK_RELATIVE_GAINS], real_t a_pol,
                          real_t a_planck, planck_plik_model_t* model);

/** Score a complete binned map model with the release mask and precision.
 * @param dataset Loaded Plik handle.
 * @param model Complete calibrated map-pair bandpower model.
 * @param log_likelihood Output receiving -0.5 * chi_squared on success.
 * @return Zero on success, one on invalid input or invalid chi_squared.
 */
int planck_plik_score(const planck_plik_t* dataset, const planck_plik_model_t* model, real_t* log_likelihood);

#endif
