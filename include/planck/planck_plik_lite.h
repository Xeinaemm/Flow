#ifndef PLANCK_PLIK_LITE_H
#define PLANCK_PLIK_LITE_H

#include <cmb/cmb.h>
#include <helpers/real.h>
#include <stdio.h>

#define PLANCK_PLIK_LITE_TT "hi_l/plik_lite/plik_lite_v22_TT.clik/clik"
#define PLANCK_PLIK_LITE_TTTEEE "hi_l/plik_lite/plik_lite_v22_TTTEEE.clik/clik"

typedef struct planck_plik_lite_t planck_plik_lite_t;

/* Read blmin.dat, blmax.dat, bweight.dat, cl_cmb_plik_v22.dat, and
 * c_matrix_plik_v22.dat from the release. Streams remain caller-owned.
 */
planck_plik_lite_t* planck_plik_lite_load(FILE* lower, FILE* upper, FILE* weights, FILE* observed, FILE* covariance,
                                          int polarization);
void planck_plik_lite_free(planck_plik_lite_t* data);

/* Score raw C_l in microkelvin squared, indexed by multipole. */
int planck_plik_lite_score(const planck_plik_lite_t* data, const cmb_point_t* spectra, size_t count, real_t a_planck,
                           real_t* score);

#endif
