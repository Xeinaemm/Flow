#include <numerics/numerics_reduction.h>
#include <stdint.h>

/** Balance the long signed sums in a precision matrix row or a lensing
 * response. Split on a lane boundary so the tree depends only on length. */
enum { lanes = 8, block_size = 128 };

/** Evaluate a subtree without allocating a vector of products.
 * @param left First input vector.
 * @param right Second input vector.
 * @param count Number of elements to combine.
 * @return Deterministic pairwise dot product. */
static real_t dot(const real_t* left, const real_t* right, size_t count) {
  if (count > block_size) {
    size_t middle = count / 2;
    middle -= middle % lanes;
    return dot(left, right, middle) + dot(left + middle, right + middle, count - middle);
  }
  real_t partial[lanes] = {0.};
  size_t end = count - count % lanes;
  for (size_t i = 0; i < end; i += lanes)
    for (size_t j = 0; j < lanes; ++j) partial[j] += left[i + j] * right[i + j];
  for (size_t stride = 1; stride < lanes; stride *= 2)
    for (size_t j = 0; j < lanes; j += 2 * stride) partial[j] += partial[j + stride];
  real_t total = partial[0];
  for (size_t i = end; i < count; ++i) total += left[i] * right[i];
  return total;
}

real_t pairwise_dot(const real_t* left, const real_t* right, size_t count) {
  if (count && (!left || !right || count > SIZE_MAX / sizeof *left)) return NAN;
  return dot(left, right, count);
}
