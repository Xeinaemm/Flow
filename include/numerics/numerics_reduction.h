#ifndef NUMERICS_REDUCTION_H
#define NUMERICS_REDUCTION_H

#include <helpers/real.h>
#include <stddef.h>

/** Dot product of count contiguous entries, in deterministic pairwise
 * order. The vectors may alias. An empty product is zero, even for null
 * inputs. A missing nonempty vector or unrepresentable size returns NaN.
 * @param left First input vector.
 * @param right Second input vector.
 * @param count Number of contiguous entries to combine.
 * @return Dot product, or NaN for a missing nonempty vector or unrepresentable size.
 */
real_t pairwise_dot(const real_t* left, const real_t* right, size_t count);

#endif
