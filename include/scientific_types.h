#ifndef SCIENTIFIC_TYPES_H
#define SCIENTIFIC_TYPES_H
#include <stddef.h>
#include <stdint.h>
#ifdef _WIN32
#define EXPORT_API __declspec(dllexport)
#else
#define EXPORT_API __attribute__((visibility("default")))
#endif
/* ABI uses doubles, fixed-width identifiers and caller-owned buffers.
 * Do not pass C structs by value across ctypes or serialize padding to SQL. */
#define SCIENCE_ABI 2

typedef double real_t;
typedef struct {
  double re, im;
} complex_t;
/* Matches the scalar boolean in the existing fused mode ABI. */
typedef enum { SECTOR_TENSOR = 0, SECTOR_SCALAR = 1 } sector_t;
typedef enum { HISTORY_INSTANT = 0, HISTORY_MATTER = 1 } history_t;
typedef enum { PROFILE_SMOKE = 0, PROFILE_PRODUCTION = 1 } profile_t;
typedef enum { STATUS_OK = 0, STATUS_INVALID = 1, STATUS_DOMAIN = 2 } status_t;
typedef struct {
  double background, mode;
} tolerance_t;
typedef struct {
  int32_t history;
  double factor, tolerance;
} background_task_t;
typedef struct {
  double bounce_field, bounce_velocity, onset_efolds, end_efolds;
  double pivot_remaining, simulation_pivot, pivot_hubble;
  double temperature, reheating_efolds, end_density, onset_conformal;
  double constraint_error, pivot_residual;
} background_result_t;
typedef struct {
  double pivot_remaining, pivot_ratio, depth, background_tolerance,
      mode_tolerance;
} gr_task_t;
typedef struct {
  double freeze_efolds, scalar_power, tensor_power;
} gr_result_t;
typedef struct {
  double field, background_tolerance, mode_tolerance, wavenumber;
  int32_t sector, profile;
} perturbation_task_t;
typedef struct {
  double window;
  int32_t level;
  double vacuum_real, vacuum_frequency, objective;
  int32_t successes;
  uint64_t nodes;
  double power, freeze_power, wronskian, initial_efolds, final_efolds;
} perturbation_result_t;
/* Dense records own C allocations; ownership remains with the existing
 * dop853_free ABI. This is a view, not a second allocator. */
typedef struct {
  const double *records;
  size_t count, dimension;
  int32_t complex_state;
} dense_view_t;
#endif
