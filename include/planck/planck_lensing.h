#ifndef PLANCK_LENSING_H
#define PLANCK_LENSING_H

#include <flow_real.h>
#include <cmb/cmb.h>
#include <stdio.h>

#define PLANCK_PR3_LENSING                                                     \
  "lensing/smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8.clik_lensing/"         \
  "clik_lensing"
#define PLANCK_PR3_LENSING_MARGINAL                                            \
  "lensing/"                                                                   \
  "smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8_CMBmarged.clik_lensing/"       \
  "clik_lensing"
enum { PLANCK_PR3_LENSING_LMAX = 2500 };

typedef struct planck_lensing_t planck_lensing_t;

/** Read the baseline PR3 lensing products. Streams remain owned by the caller. */
planck_lensing_t *planck_lensing_load(FILE *bins, FILE *response, FILE *offset,
				      FILE *observed, FILE *precision);
/** Read the CMB-marginalized PR3 lensing products. */
planck_lensing_t *planck_lensing_load_marginal(FILE *bins, FILE *response,
					       FILE *offset, FILE *observed,
					       FILE *precision);
void planck_lensing_free(planck_lensing_t *data);

/** Evaluate raw C_l through L=2500, with CMB spectra in microkelvin squared.
 * The lensing potential spectrum is dimensionless. Returns one on invalid
 * input and leaves log_likelihood untouched.
 */
int planck_lensing_score(const planck_lensing_t *data,
			 const cmb_point_t *spectra, size_t count,
			 real_t a_planck, real_t *log_likelihood);

#endif
