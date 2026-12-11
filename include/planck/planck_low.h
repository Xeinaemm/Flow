#ifndef PLANCK_LOW_H
#define PLANCK_LOW_H

#include <cmb/cmb.h>
#include <constants.h>
#include <helpers/real.h>
#include <stdio.h>

#define PLANCK_COMMANDER "low_l/commander/commander_dx12_v3_2_29.clik/clik"
#define PLANCK_SIMALL "low_l/simall/simall_100x143_offlike5_EE_Aplanck_B.clik/clik"
#define PLANCK_SIMALL_BB "low_l/simall/simall_100x143_offlike5_BB_Aplanck_B.clik/clik"
#define PLANCK_SIMALL_EEBB "low_l/simall/simall_100x143_offlike5_EEBB_Aplanck_B.clik/clik"

typedef struct planck_low_t planck_low_t;

/** Read the PR3 Commander sigma image and SimAll EE probability image.
 * The caller owns the streams. The returned object is owned by the caller.
 * @param commander Commander sigma.fits stream.
 * @param simall SimAll EE probability stream.
 * @return Caller-owned handle, or NULL if either stream is NULL or loading fails.
 */
planck_low_t* planck_low_load(FILE* commander, FILE* simall);
/** Load any non-empty selection of Commander TT, SimAll EE and SimAll BB.
 * A null stream omits that component. Use the paired release for EE+BB.
 * Streams remain owned by the caller.
 * @param commander Optional Commander sigma.fits stream.
 * @param ee Optional SimAll EE probability stream.
 * @param bb Optional SimAll BB probability stream.
 * @return Caller-owned handle, or NULL if no stream is given or loading fails.
 */
planck_low_t* planck_low_load_selected(FILE* commander, FILE* ee, FILE* bb);
/** Free a handle returned by planck_low_load() or planck_low_load_selected().
 * @param data Handle to free, or NULL.
 */
void planck_low_free(planck_low_t* data);

/** Score the loaded low-ell likelihoods at raw TT, EE and BB C_l.
 * Input is raw TT, EE and BB C_l in microkelvin squared, indexed by ell.
 * The two scores are Commander and the sum of the selected SimAll channels.
 * Negative infinity represents power outside the released likelihood domain.
 * @param data Loaded low-ell handle.
 * @param spectra Raw C_l in microkelvin squared indexed directly by ell.
 * @param count Number of entries in @p spectra (must exceed PLANCK_LOW_MAX_MULTIPOLE).
 * @param a_planck Positive finite overall Planck map calibration factor.
 * @param scores Output pair receiving {Commander, SimAll} log-likelihoods on success.
 * @return Zero on success, one on invalid input, nonfinite TT, NaN score, or +INFINITY SimAll sum.
 */
int planck_low_score(const planck_low_t* data, const cmb_point_t* spectra, size_t count, real_t a_planck,
                     real_t scores[2]);

/** Score the supplied SimAll EE and/or BB probability images at raw C_l.
 * The streams must be positioned at their FITS headers. When both streams
 * are supplied, return the EE+BB likelihood.
 * @param ee Optional SimAll EE probability stream.
 * @param bb Optional SimAll BB probability stream.
 * @param spectra Raw C_l in microkelvin squared indexed directly by ell.
 * @param count Number of entries in @p spectra (must exceed PLANCK_LOW_MAX_MULTIPOLE).
 * @param a_planck Positive finite overall Planck map calibration factor.
 * @param score Output receiving the summed SimAll log-likelihood on success.
 * @return Zero on success, one on invalid input or load/score error.
 */
int planck_simall_score(FILE* ee, FILE* bb, const cmb_point_t* spectra, size_t count, real_t a_planck, real_t* score);

#endif
