#ifndef NUMERICS_REDUCTION_H
#define NUMERICS_REDUCTION_H

#include <helpers/real.h>
#include <stddef.h>

/** Dot product of count contiguous entries, in deterministic pairwise
 * order. The vectors may alias. An empty product is zero, even for null
 * inputs. A missing nonempty vector or unrepresentable size returns NaN. */
real_t pairwise_dot(const real_t* left, const real_t* right, size_t count);

#endif
