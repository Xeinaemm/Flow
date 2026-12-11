#ifndef NUMERICS_WIGNER_H
#define NUMERICS_WIGNER_H

#include <helpers/real.h>
#include <stddef.h>

/** Generate Wigner 3j symbols (l1 l2 l3; m1 m2 m3) for integer angular
 * momenta and m1 = -m2-m3, in ascending order of l1. The first l1 is
 * max(|l2-l3|, |m1|) and the last is l2+l3. The sum of the squares
 * weighted by 2*l1+1 is unity. The caller owns the output buffer.
 * @param l2 Second angular order in [0, ANGULAR_GRID_MAX_ELL].
 * @param l3 Third angular order in [0, ANGULAR_GRID_MAX_ELL].
 * @param m2 Second projection, with absolute value at most l2.
 * @param m3 Third projection, with absolute value at most l3.
 * @param values Destination for the complete sequence, starting at index zero.
 * @param capacity Available elements in @p values.
 * @return Zero on success, one for invalid orders, inadequate storage or a failed recurrence.
 */
int numerics_wigner_3j(int l2, int l3, int m2, int m3, real_t* values, size_t capacity);

#endif
