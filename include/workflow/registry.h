#ifndef REGISTRY_H
#define REGISTRY_H
#include <workflow/scheduling.h>
#define REGISTRY_ABI 1
#define REGISTRY_BACKGROUND 1u
#define REGISTRY_MODES 2u
#define REGISTRY_GR 4u
/* Parent-only read-only snapshot. Null filters mean the registered default. */
typedef struct {
  uint32_t families;
  int32_t smoke_only, all_gr_modes;
  const double *factors, *modes;
  size_t factor_count, mode_count;
  uint32_t histories; /* 0=all, bit 0=instant, bit 1=matter */
} registry_options_t;
typedef struct {
  schedule_item_t item;
  double k_mpc, conformal_duration, factor;
  int64_t setting_id;
  int32_t history;
} registry_entry_t;
typedef struct registry_design_t registry_design_t;
/* Verified calibration results are detached from SQLite before task planning.
 */
typedef struct {
  uint64_t task_id;
  int64_t setting_id;
  background_task_t task;
  background_result_t result;
  char result_sha256[65];
} calibration_input_t;
EXPORT_API int registry_load_calibrated(const char *path,
					const char *reference_sha,
					const registry_options_t *options,
					size_t options_size, int all_modes,
					const calibration_input_t *calibrations,
					size_t count, registry_design_t **out,
					char *error, size_t error_size);
EXPORT_API int registry_abi(void);
/* On failure no output owner is published; error is caller-owned UTF-8. */
EXPORT_API int registry_load(const char *path, const char *reference_sha,
			     const registry_options_t *options,
			     size_t options_size, registry_design_t **out,
			     char *error, size_t error_size);
EXPORT_API int registry_load_production(const char *path,
					const char *reference_sha,
					const registry_options_t *options,
					size_t options_size, int all_modes,
					registry_design_t **out, char *error,
					size_t error_size);
EXPORT_API size_t registry_count(const registry_design_t *design);
EXPORT_API int registry_profile(const registry_design_t *design);
EXPORT_API int registry_get(const registry_design_t *design, size_t index,
			    registry_entry_t *out, size_t size);
EXPORT_API void registry_release(registry_design_t **design);
#endif
