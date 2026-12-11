/* External nonlinear ratio from CAMB ExternalNonLinearRatio.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_bias_grid.h>
#include <camb/camb_external_nonlinear.h>
#include <constants.h>
#include <helpers/real.h>
#include <helpers/sha256.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/** Owned coordinate arrays, nonlinear amplitude ratios and interpolation data in one allocation. */
struct camb_external_nonlinear_t {
  size_t k_count, z_count;
  real_t data[];
};

/** Check coordinates before fitting the external nonlinear grid.
 * @param axis Coordinates to check.
 * @param count Number of coordinates.
 * @return Nonzero for a finite strictly increasing sequence, zero otherwise.
 */
static int increasing_axis(const real_t* axis, size_t count) {
  for (size_t i = 0; i < count; ++i)
    if (!real_isfinite(axis[i]) || (i && !(axis[i] > axis[i - 1]))) return 0;
  return 1;
}

camb_external_nonlinear_t* camb_external_nonlinear_create(const real_t* kh, size_t k_count, const real_t* redshift,
                                                          size_t z_count, const real_t* ratio) {
  if (!kh || !redshift || !ratio || k_count < 2 || z_count < 2 || k_count > SIZE_MAX / z_count) return NULL;
  size_t cells = k_count * z_count;
  size_t limit = (SIZE_MAX - sizeof(camb_external_nonlinear_t)) / sizeof(real_t);
  if (cells > limit / 5 || !(kh[0] > 0.) || redshift[0] < 0. || !increasing_axis(kh, k_count) ||
      !increasing_axis(redshift, z_count))
    return NULL;
  for (size_t i = 0; i < cells; ++i)
    if (!(ratio[i] >= 0.) || !real_isfinite(ratio[i])) return NULL;

  /* For both counts >= 2, the two axis lengths sum to at most cells. */
  size_t size = k_count + z_count + 4 * cells;
  camb_external_nonlinear_t* grid = malloc(sizeof *grid + size * sizeof(real_t));
  if (!grid) return NULL;
  grid->k_count = k_count;
  grid->z_count = z_count;
  real_t* values = grid->data + k_count + z_count;
  memcpy(grid->data, kh, k_count * sizeof(real_t));
  memcpy(grid->data + k_count, redshift, z_count * sizeof(real_t));
  memcpy(values, ratio, cells * sizeof(real_t));
  if (camb_bias_grid_derivatives(grid->data, k_count, grid->data + k_count, z_count, values, values + cells)) {
    free(grid);
    return NULL;
  }
  return grid;
}

void camb_external_nonlinear_free(camb_external_nonlinear_t* grid) { free(grid); }

int camb_external_nonlinear_ratio(const camb_external_nonlinear_t* grid, real_t kh, real_t redshift, real_t* out) {
  if (!grid || !out || !real_isfinite(kh) || !real_isfinite(redshift)) return 1;
  const real_t* k_axis = grid->data;
  const real_t* z_axis = k_axis + grid->k_count;
  const real_t* values = z_axis + grid->z_count;
  const real_t* derivatives = values + grid->k_count * grid->z_count;
  kh = real_fmax(k_axis[0], real_fmin(k_axis[grid->k_count - 1], kh));
  redshift = real_fmax(z_axis[0], real_fmin(z_axis[grid->z_count - 1], redshift));
  real_t value = camb_bias_grid_value(k_axis, grid->k_count, z_axis, grid->z_count, values, derivatives, kh, redshift);
  if (!real_isfinite(value)) return 1;
  *out = value;
  return 0;
}

int camb_external_nonlinear_power(const camb_external_nonlinear_t* grid, real_t h, real_t redshift, const real_t* k,
                                  const real_t* linear, size_t count, real_t* nonlinear) {
  if (!grid || !(h > 0.) || !real_isfinite(h) || !real_isfinite(redshift) || !k || !linear || !nonlinear) return 1;
  for (size_t i = 0; i < count; ++i) {
    real_t ratio;
    if (!(k[i] > 0.) || !(linear[i] >= 0.) || !real_isfinite(linear[i]) ||
        camb_external_nonlinear_ratio(grid, k[i] / h, redshift, &ratio))
      return 1;
    real_t power = (linear[i] * ratio) * ratio;
    if (!real_isfinite(power)) return 1;
    nonlinear[i] = power;
  }
  return 0;
}

void camb_external_nonlinear_digest(const camb_external_nonlinear_t* grid, char out[SHA256_HEX_BUFFER]) {
  static const char hex[] = "0123456789abcdef";
  unsigned char record[48], digest[SHA256_DIGEST_BYTES];
  uint64_t nk = grid->k_count, nz = grid->z_count;
  size_t count = grid->k_count + grid->z_count + grid->k_count * grid->z_count;

  sha256((const unsigned char*)grid->data, count * sizeof(real_t), record + 16);
  for (size_t i = 0; i < 8; ++i) {
    record[i] = (unsigned char)(nk >> (8 * i));
    record[8 + i] = (unsigned char)(nz >> (8 * i));
  }
  sha256(record, sizeof record, digest);
  for (size_t i = 0; i < sizeof digest; ++i) {
    out[2 * i] = hex[digest[i] >> 4];
    out[2 * i + 1] = hex[digest[i] & 15];
  }
  out[SHA256_HEX_LENGTH] = 0;
}
