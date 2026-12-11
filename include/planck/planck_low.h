#ifndef PLANCK_LOW_H
#define PLANCK_LOW_H

#include <flow_real.h>
#include <cmb/cmb.h>
#include <stdio.h>

#include <constants.h>

#define PLANCK_COMMANDER "low_l/commander/commander_dx12_v3_2_29.clik/clik"
#define PLANCK_SIMALL                                                          \
  "low_l/simall/simall_100x143_offlike5_EE_Aplanck_B.clik/clik"
#define PLANCK_SIMALL_BB                                                       \
  "low_l/simall/simall_100x143_offlike5_BB_Aplanck_B.clik/clik"
#define PLANCK_SIMALL_EEBB                                                     \
  "low_l/simall/simall_100x143_offlike5_EEBB_Aplanck_B.clik/clik"

typedef struct planck_low_t planck_low_t;

/* Read the PR3 Commander sigma image and SimAll EE probability image.
 * The caller owns the streams. The returned object is owned by the caller.
 */
planck_low_t *planck_low_load(FILE *commander, FILE *simall);
/** Load any non-empty selection of Commander TT, SimAll EE and SimAll BB.
 * A null stream omits that component. Use the paired release for EE+BB. */
planck_low_t *planck_low_load_selected(FILE *commander, FILE *ee, FILE *bb);
void planck_low_free(planck_low_t *data);

/* Input is raw TT, EE and BB C_l in microkelvin squared, indexed by ell.
 * The two scores are Commander and the sum of the selected SimAll channels.
 * Negative infinity represents power outside the released likelihood domain.
 */
int planck_low_score(const planck_low_t *data, const cmb_point_t *spectra,
		     size_t count, real_t a_planck, real_t scores[2]);

/* Score the supplied SimAll EE and/or BB probability images at raw C_l.
 * The streams must be positioned at their FITS headers. When both streams
 * are supplied, return the EE+BB likelihood.
 */
int planck_simall_score(FILE *ee, FILE *bb, const cmb_point_t *spectra,
			size_t count, real_t a_planck, real_t *score);

#endif
