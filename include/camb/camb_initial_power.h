#ifndef CAMB_INITIAL_POWER_H
#define CAMB_INITIAL_POWER_H

#include <helpers/real.h>
#include <stddef.h>

/** Tensor normalization and pivot conventions of the initial power law. */
typedef enum {
  CAMB_TENSOR_INDEPENDENT_TILT = 1,
  CAMB_TENSOR_RATIO_AT_PIVOT,
  CAMB_TENSOR_AMPLITUDE,
} camb_tensor_normalization_t;

/** Scalar and tensor amplitudes, tilts, running and pivot wavenumbers in inverse Mpc. */
typedef struct {
  real_t scalar_pivot, tensor_pivot; /**< Mpc^-1 */
  real_t scalar_amplitude, scalar_index, scalar_running, scalar_second_running;
  real_t tensor_index, tensor_running, tensor_ratio, tensor_amplitude;
  real_t curvature; /**< K in Mpc^-2 */
  camb_tensor_normalization_t tensor_normalization;
} camb_initial_power_law_t;

/** Evaluate dimensionless scalar power and total tensor power at k.
 * @param model Initial power-law parameters with curvature in Mpc^-2.
 * @param k Positive wavenumber in Mpc^-1.
 * @param scalar Output scalar power; must not alias tensor.
 * @param tensor Output total tensor power; must not alias scalar.
 * @return Zero on success, one on invalid input or nonfinite/negative power.
 */
int camb_initial_power_law(const camb_initial_power_law_t* model, real_t k, real_t* scalar, real_t* tensor);

typedef struct camb_power_table_t camb_power_table_t;

/** Copies positive increasing k and finite nonnegative power. Use log_k for
 * the log-regular CAMB table convention. Natural spline in k or log(k),
 * constant outside the tabulated range.
 * @param k Strictly increasing positive wavenumbers.
 * @param power Finite nonnegative power values.
 * @param count Number of samples, at least two.
 * @param log_k Nonzero for the log-regular CAMB table convention.
 * @return Owned table to free with camb_power_table_free, or NULL on failure.
 */
camb_power_table_t* camb_power_table_create(const real_t* k, const real_t* power, size_t count, int log_k);
/** Release a power table created by camb_*power_table_create.
 * @param table Table handle, or NULL.
 */
void camb_power_table_free(camb_power_table_t* table);
/** CAMB matter-power interpolation uses a spline in log k, log P
 * and power-law continuation from the two outer nodes at each end.
 * @param k Strictly increasing positive wavenumbers.
 * @param power Strictly positive finite power values.
 * @param count Number of samples, at least two.
 * @return Owned table to free with camb_power_table_free, or NULL on failure.
 */
camb_power_table_t* camb_log_power_table_create(const real_t* k, const real_t* power, size_t count);
/** Make a log-power table with an HMcode short-band continuation at high k.
 * The tail matches the final secant and approaches the CDM asymptotic slope
 * scalar_index - 4. Minimum k is the lower edge of the physical mode support
 * in the same units as k. Use zero for an unbounded spectrum.
 * @param k Strictly increasing positive wavenumbers.
 * @param power Strictly positive finite power values.
 * @param count Number of samples, at least two.
 * @param scalar_index Primordial scalar spectral index n_s.
 * @param minimum_k Lower edge of physical mode support in k units (zero if unbounded).
 * @return Owned table to free with camb_power_table_free, or NULL on failure.
 */
camb_power_table_t* camb_hmcode_power_table_create(const real_t* k, const real_t* power, size_t count,
                                                   real_t scalar_index, real_t minimum_k);
/** Linear interpolation and continuation in log P on a uniform log k grid.
 * Enforce the physical mode floor only when evaluating the resulting table.
 * @param log_k_min Natural logarithm of the first wavenumber.
 * @param log_k_step Positive uniform spacing in log(k).
 * @param power Strictly positive finite power values.
 * @param count Number of samples, at least two.
 * @param minimum_k Lower edge of physical mode support in k units (zero if unbounded).
 * @return Owned table to free with camb_power_table_free, or NULL on failure.
 */
camb_power_table_t* camb_log_linear_power_table_create(real_t log_k_min, real_t log_k_step, const real_t* power,
                                                       size_t count, real_t minimum_k);
/** Return the lower edge of the physical mode support of a power table.
 * @param table Valid power table handle.
 * @return Minimum supported wavenumber in the table's k units.
 */
real_t camb_power_table_minimum_k(const camb_power_table_t* table);
/** Evaluate a power table at positive wavenumber k.
 * Returns zero power when k is below the table's minimum_k floor.
 * @param table Power table handle.
 * @param k Positive finite wavenumber in the table's units.
 * @param out Output power value.
 * @return Zero on success, one on invalid input or nonfinite result.
 */
int camb_power_table_value(const camb_power_table_t* table, real_t k, real_t* out);

#endif
