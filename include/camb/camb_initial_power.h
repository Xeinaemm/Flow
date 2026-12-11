#ifndef CAMB_INITIAL_POWER_H
#define CAMB_INITIAL_POWER_H

#include <stddef.h>

typedef enum {
  CAMB_TENSOR_INDEPENDENT_TILT = 1,
  CAMB_TENSOR_RATIO_AT_PIVOT,
  CAMB_TENSOR_AMPLITUDE,
} camb_tensor_normalization_t;

typedef struct {
  double scalar_pivot, tensor_pivot; /* Mpc^-1 */
  double scalar_amplitude, scalar_index, scalar_running, scalar_second_running;
  double tensor_index, tensor_running, tensor_ratio, tensor_amplitude;
  double curvature; /* K in Mpc^-2 */
  camb_tensor_normalization_t tensor_normalization;
} camb_initial_power_law_t;

/* Returns dimensionless scalar power and total tensor power. */
int camb_initial_power_law(const camb_initial_power_law_t *model, double k,
			   double *scalar, double *tensor);

typedef struct camb_power_table_t camb_power_table_t;

/* Copies positive increasing k and finite nonnegative power. Use log_k for
 * the log-regular CAMB table convention. Natural spline in k or log(k),
 * constant outside the tabulated range.
 */
camb_power_table_t *camb_power_table_create(const double *k,
					    const double *power, size_t count,
					    int log_k);
void camb_power_table_free(camb_power_table_t *table);
/* CAMB matter-power interpolation uses a spline in log k, log P
 * and power-law continuation from the two outer nodes at each end.
 */
camb_power_table_t *
camb_log_power_table_create(const double *k, const double *power, size_t count);
/**
 * Make a log-power table with an HMcode short-band continuation at high k.
 * The tail matches the final secant and approaches the CDM asymptotic slope
 * scalar_index - 4. Minimum k is the lower edge of the physical mode support
 * in the same units as k. Use zero for an unbounded spectrum.
 */
camb_power_table_t *camb_hmcode_power_table_create(const double *k,
						   const double *power,
						   size_t count,
						   double scalar_index,
						   double minimum_k);
/** Return the lower edge of the physical mode support of a power table. */
double camb_power_table_minimum_k(const camb_power_table_t *table);
int camb_power_table_value(const camb_power_table_t *table, double k,
			   double *out);

#endif
