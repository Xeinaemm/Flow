#ifndef NUMERICS_AIRY_H
#define NUMERICS_AIRY_H

#include <helpers/real.h>

/** Airy Ai(x), the decaying solution of y'' = x y. Negative arguments
 * oscillate. Phase accuracy is limited by the precision of |x|^(3/2).
 * Returns NaN for nonfinite input or an unrepresentable negative phase.
 * @param x Evaluation point.
 * @return Airy Ai(@p x), or NaN for nonfinite input or an unrepresentable
 * negative phase.
 */
real_t numerics_airy_ai(real_t x);

#endif
