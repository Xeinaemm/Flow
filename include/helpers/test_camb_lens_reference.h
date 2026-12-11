#ifndef TEST_CAMB_LENS_REFERENCE_H
#define TEST_CAMB_LENS_REFERENCE_H

#include <helpers/real.h>

/** Recover the two finite single-precision factors used by CAMB_SetLensPotentialCls.
 * The test keeps all arithmetic in binary128 and rounds only at the two export steps.
 * @param value Positive, normal factor in the lensing export.
 * @return Value rounded to the binary32 significand width.
 */
static inline real_t camb_export_round(real_t value) {
  enum { significand_bits = 24 };
  int exponent;
  real_t mantissa = real_frexp(value, &exponent);
  return real_ldexp(real_rint(real_ldexp(mantissa, significand_bits)), exponent - significand_bits);
}

/** Return the factor multiplying the internal power of ell before the 2 pi division.
 * @param ell Multipole of the stored power.
 * @param cross Nonzero for phi-T or phi-E, zero for phi-phi.
 * @return CAMB's rounded (1 + 1/ell) raised to 3/2 or 2.
 */
static inline real_t camb_lens_export_factor(int ell, int cross) {
  const real_t ratio = camb_export_round(REAL_RATIO(ell + 1, ell));
  return camb_export_round(ratio * (cross ? real_sqrt(ratio) : ratio));
}

#endif
