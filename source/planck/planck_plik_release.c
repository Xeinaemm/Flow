/* Assemble the baseline Planck PR3 Plik TTTEEE components.
 * Parameter order follows the public PLC baseline release.
 */
#include <constants.h>
#include <helpers/real.h>
#include <planck/planck_plik.h>
#include <stdlib.h>

/** Expand the ordered list of Plik nuisance parameters.
 * @param X Macro accepting the packed index symbol and the public parameter name.
 */
#define PLIK_NUISANCE(X)                                \
  X(A_CIB_217, "A_cib_217")                             \
  X(CIB_INDEX, "cib_index")                             \
  X(XI_SZ_CIB, "xi_sz_cib")                             \
  X(A_SZ, "A_sz")                                       \
  X(PS_A_100_100, "ps_A_100_100")                       \
  X(PS_A_143_143, "ps_A_143_143")                       \
  X(PS_A_143_217, "ps_A_143_217")                       \
  X(PS_A_217_217, "ps_A_217_217")                       \
  X(KSZ_NORM, "ksz_norm")                               \
  X(GAL545_A_100, "gal545_A_100")                       \
  X(GAL545_A_143, "gal545_A_143")                       \
  X(GAL545_A_143_217, "gal545_A_143_217")               \
  X(GAL545_A_217, "gal545_A_217")                       \
  X(GALF_EE_A_100, "galf_EE_A_100")                     \
  X(GALF_EE_A_100_143, "galf_EE_A_100_143")             \
  X(GALF_EE_A_100_217, "galf_EE_A_100_217")             \
  X(GALF_EE_A_143, "galf_EE_A_143")                     \
  X(GALF_EE_A_143_217, "galf_EE_A_143_217")             \
  X(GALF_EE_A_217, "galf_EE_A_217")                     \
  X(GALF_EE_INDEX, "galf_EE_index")                     \
  X(GALF_TE_A_100, "galf_TE_A_100")                     \
  X(GALF_TE_A_100_143, "galf_TE_A_100_143")             \
  X(GALF_TE_A_100_217, "galf_TE_A_100_217")             \
  X(GALF_TE_A_143, "galf_TE_A_143")                     \
  X(GALF_TE_A_143_217, "galf_TE_A_143_217")             \
  X(GALF_TE_A_217, "galf_TE_A_217")                     \
  X(GALF_TE_INDEX, "galf_TE_index")                     \
  X(A_CNOISE_E2E_100_100_EE, "A_cnoise_e2e_100_100_EE") \
  X(A_CNOISE_E2E_143_143_EE, "A_cnoise_e2e_143_143_EE") \
  X(A_CNOISE_E2E_217_217_EE, "A_cnoise_e2e_217_217_EE") \
  X(A_SBPX_100_100_TT, "A_sbpx_100_100_TT")             \
  X(A_SBPX_143_143_TT, "A_sbpx_143_143_TT")             \
  X(A_SBPX_143_217_TT, "A_sbpx_143_217_TT")             \
  X(A_SBPX_217_217_TT, "A_sbpx_217_217_TT")             \
  X(A_SBPX_100_100_EE, "A_sbpx_100_100_EE")             \
  X(A_SBPX_100_143_EE, "A_sbpx_100_143_EE")             \
  X(A_SBPX_100_217_EE, "A_sbpx_100_217_EE")             \
  X(A_SBPX_143_143_EE, "A_sbpx_143_143_EE")             \
  X(A_SBPX_143_217_EE, "A_sbpx_143_217_EE")             \
  X(A_SBPX_217_217_EE, "A_sbpx_217_217_EE")             \
  X(CALIB_100T, "calib_100T")                           \
  X(CALIB_217T, "calib_217T")                           \
  X(CALIB_100P, "calib_100P")                           \
  X(CALIB_143P, "calib_143P")                           \
  X(CALIB_217P, "calib_217P")                           \
  X(A_POL, "A_pol")                                     \
  X(A_PLANCK, "A_planck")

/** Indices of the Plik TTTEEE nuisance parameters in release check-vector order. */
/** Emit an enumerator for a Plik nuisance parameter.
 * @param key Packed index symbol.
 * @param name Corresponding public name, unused in this expansion.
 */
#define PLIK_INDEX(key, name) key,
/** Packed indices generated in the same order as the Plik nuisance parameter names. */
enum { PLIK_NUISANCE(PLIK_INDEX) };
#undef PLIK_INDEX

/** Nuisance parameter names in the released Plik TTTEEE check-vector order. */
/** Emit an indexed name in the Plik nuisance table.
 * @param key Packed index symbol.
 * @param name Public parameter name.
 */
#define PLIK_NAME(key, name) [key] = name,
const char* const planck_plik_nuisance_names[PLANCK_PLIK_NUISANCE_COUNT] = {PLIK_NUISANCE(PLIK_NAME)};
#undef PLIK_NAME
#undef PLIK_NUISANCE

/** Evaluate the full Plik TTTEEE or TT-only foreground model and likelihood.
 * @param dataset Loaded Plik handle.
 * @param foregrounds Caller-owned template streams positioned at their FITS headers.
 * @param spectra Raw C_l in microkelvin squared through multipole CMB_HIGH_MIN_ELL.
 * @param count Number of entries in @p spectra.
 * @param nuisance Full 47-element nuisance vector in release order.
 * @param temperature_only Nonzero to skip EE/TE dust and EE noise templates.
 * @param log_likelihood Output receiving -0.5 * chi_squared on success.
 * @return Zero on success, one on invalid/nonfinite input, allocation failure, or component error. */
static int evaluate_plik(const planck_plik_t* dataset, const planck_plik_foregrounds_t* foregrounds,
                         const cmb_point_t* spectra, size_t count, const real_t nuisance[PLANCK_PLIK_NUISANCE_COUNT],
                         int temperature_only, real_t* log_likelihood) {
  if (!dataset || !foregrounds || !spectra || !nuisance || !log_likelihood) return 1;
  for (size_t i = 0; i < PLANCK_PLIK_NUISANCE_COUNT; ++i)
    if (!real_isfinite(nuisance[i])) return 1;

  enum { t100, t143, t217, e100, e143, e217, M };
  static_assert((int)M == PLANCK_PLIK_MAPS, "Plik frequency ordering");
  enum { raw_template = 0 };
  const real_t poisson_index = 0.;
  const int source_pivot = PLANCK_PLIK_EXTRAGALACTIC_PIVOT;
  const int dust_tt_pivot = PLANCK_PLIK_DUST_TT_PIVOT;
  const int dust_pol_pivot = PLANCK_PLIK_DUST_POL_PIVOT;
  const real_t sources[M][M] = {
      [t100][t100] = nuisance[PS_A_100_100],
      [t143][t143] = nuisance[PS_A_143_143],
      [t143][t217] = nuisance[PS_A_143_217],
      [t217][t217] = nuisance[PS_A_217_217],
  };
  const real_t dust_tt[M][M] = {
      [t100][t100] = nuisance[GAL545_A_100],
      [t143][t143] = nuisance[GAL545_A_143],
      [t143][t217] = nuisance[GAL545_A_143_217],
      [t217][t217] = nuisance[GAL545_A_217],
  };
  const real_t dust_ee[M][M] = {
      [e100][e100] = nuisance[GALF_EE_A_100],     [e100][e143] = nuisance[GALF_EE_A_100_143],
      [e100][e217] = nuisance[GALF_EE_A_100_217], [e143][e143] = nuisance[GALF_EE_A_143],
      [e143][e217] = nuisance[GALF_EE_A_143_217], [e217][e217] = nuisance[GALF_EE_A_217],
  };
  const real_t dust_te[M][M] = {
      [t100][e100] = nuisance[GALF_TE_A_100],     [t100][e143] = nuisance[GALF_TE_A_100_143],
      [t100][e217] = nuisance[GALF_TE_A_100_217], [t143][e100] = nuisance[GALF_TE_A_100_143],
      [t143][e143] = nuisance[GALF_TE_A_143],     [t143][e217] = nuisance[GALF_TE_A_143_217],
      [t217][e100] = nuisance[GALF_TE_A_100_217], [t217][e143] = nuisance[GALF_TE_A_143_217],
      [t217][e217] = nuisance[GALF_TE_A_217],
  };
  const real_t leakage[M][M] = {
      {1., 1., 1., 1., 1., 1.}, {0., 1., 1., 1., 1., 1.}, {0., 0., 1., 1., 1., 1.},
      {0., 0., 0., 1., 1., 1.}, {0., 0., 0., 0., 1., 1.}, {0., 0., 0., 0., 0., 1.},
  };
  const real_t noise[M][M] = {
      [e100][e100] = nuisance[A_CNOISE_E2E_100_100_EE],
      [e143][e143] = nuisance[A_CNOISE_E2E_143_143_EE],
      [e217][e217] = nuisance[A_CNOISE_E2E_217_217_EE],
  };
  const real_t subpixel[M][M] = {
      {nuisance[A_SBPX_100_100_TT], 1., 1., 1., 1., 1.},
      {0., nuisance[A_SBPX_143_143_TT], nuisance[A_SBPX_143_217_TT], 1., 1., 1.},
      {0., 0., nuisance[A_SBPX_217_217_TT], 1., 1., 1.},
      {0., 0., 0., nuisance[A_SBPX_100_100_EE], nuisance[A_SBPX_100_143_EE], nuisance[A_SBPX_100_217_EE]},
      {0., 0., 0., 0., nuisance[A_SBPX_143_143_EE], nuisance[A_SBPX_143_217_EE]},
      {0., 0., 0., 0., 0., nuisance[A_SBPX_217_217_EE]},
  };
  const real_t relative[] = {
      nuisance[CALIB_100T], nuisance[CALIB_217T], nuisance[CALIB_100P], nuisance[CALIB_143P], nuisance[CALIB_217P],
  };
  planck_plik_model_t* model = malloc(sizeof *model);

  if (!model) return 1;
  int failed =
      planck_plik_bin_cmb(dataset, spectra, count, model) ||
      planck_plik_add_cib_sz(dataset, foregrounds->cib, foregrounds->thermal_sz, foregrounds->cib_sz,
                             nuisance[A_CIB_217], nuisance[CIB_INDEX], nuisance[A_SZ], nuisance[XI_SZ_CIB], model) ||
      planck_plik_add_power_law(dataset, sources, source_pivot, poisson_index, model) ||
      planck_plik_add_ksz(dataset, foregrounds->kinetic_sz, nuisance[KSZ_NORM], model) ||
      planck_plik_add_template(dataset, foregrounds->dust_tt, dust_tt, NULL, dust_tt_pivot, model) ||
      (!temperature_only &&
       (planck_plik_add_power_law(dataset, dust_ee, dust_pol_pivot, nuisance[GALF_EE_INDEX], model) ||
        planck_plik_add_power_law(dataset, dust_te, dust_pol_pivot, nuisance[GALF_TE_INDEX], model))) ||
      planck_plik_add_template(dataset, foregrounds->leakage, leakage, NULL, raw_template, model) ||
      (!temperature_only &&
       planck_plik_add_template(dataset, foregrounds->noise_ee, noise, NULL, raw_template, model)) ||
      planck_plik_add_template(dataset, foregrounds->subpixel, subpixel, NULL, raw_template, model) ||
      planck_plik_calibrate(dataset, relative, nuisance[A_POL], nuisance[A_PLANCK], model) ||
      planck_plik_score(dataset, model, log_likelihood);

  free(model);
  return failed;
}

int planck_plik_evaluate(const planck_plik_t* data, const planck_plik_foregrounds_t* foregrounds,
                         const cmb_point_t* spectra, size_t count, const real_t nuisance[PLANCK_PLIK_NUISANCE_COUNT],
                         real_t* log_likelihood) {
  return evaluate_plik(data, foregrounds, spectra, count, nuisance, 0, log_likelihood);
}

/** Map TT-only nuisance indices into the shared TTTEEE nuisance layout.
 * TT has a shorter check vector; this table drives its names, overrides,
 * and expansion to the shared foreground model. */
static const int tt_index[] = {A_CIB_217,         CIB_INDEX,         XI_SZ_CIB,         A_SZ,
                               PS_A_100_100,      PS_A_143_143,      PS_A_143_217,      PS_A_217_217,
                               KSZ_NORM,          GAL545_A_100,      GAL545_A_143,      GAL545_A_143_217,
                               GAL545_A_217,      A_SBPX_100_100_TT, A_SBPX_143_143_TT, A_SBPX_143_217_TT,
                               A_SBPX_217_217_TT, CALIB_100T,        CALIB_217T,        A_PLANCK};
_Static_assert(sizeof tt_index / sizeof tt_index[0] == PLANCK_PLIK_TT_NUISANCE_COUNT, "Unexpected TT nuisance vector");

const char* planck_plik_tt_nuisance_name(size_t index) {
  return index < PLANCK_PLIK_TT_NUISANCE_COUNT ? planck_plik_nuisance_names[tt_index[index]] : NULL;
}

int planck_plik_evaluate_tt(const planck_plik_t* data, const planck_plik_foregrounds_t* foregrounds,
                            const cmb_point_t* spectra, size_t count,
                            const real_t nuisance[PLANCK_PLIK_TT_NUISANCE_COUNT], real_t* log_likelihood) {
  if (!nuisance) return 1;
  real_t values[PLANCK_PLIK_NUISANCE_COUNT] = {0};
  for (size_t i = 0; i < PLANCK_PLIK_TT_NUISANCE_COUNT; ++i) values[tt_index[i]] = nuisance[i];
  values[A_POL] = 1.;
  return evaluate_plik(data, foregrounds, spectra, count, values, 1, log_likelihood);
}
