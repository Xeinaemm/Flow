#ifndef BACKGROUND_H
#define BACKGROUND_H
#include <kernel_api.h>
#define BACKGROUND_ABI 1
/* Each segment owns records allocated by the integrator. A successful build
 * transfers ownership to the caller; free the whole object or detach records.
 * Output storage must be new or previously released; do not overwrite a live
 * owning object. On failure (with a correct-sized output) it is cleared. */
typedef struct {
  double *records;
  size_t count, rejected, nfev, dimension;
  double event_time;
  double end_state[5];
} background_segment_t;
typedef struct {
  background_segment_t bounce, preinflation, inflation, late;
  double onset_efolds, end_efolds, constraint_error;
} background_t;
enum {
  BG_EVENT = 10,
  BG_CONSTRAINT = 11,
  BG_ROOT = 12,
  BG_THERMAL = 13,
  BG_DOMAIN = 14
};
EXPORT_API int background_abi(void);
EXPORT_API int background_build(double field, double tolerance, int late,
				background_t *out, size_t size);
EXPORT_API void background_release(background_t *bg);
EXPORT_API int background_expanding(double field, double velocity,
				    int classical, double *out);
EXPORT_API int background_conformal(size_t count, const double *records,
				    double event_time, double efolds,
				    double *out);
EXPORT_API int background_thermal_state(double field, double velocity,
					int history, double *out);
EXPORT_API int background_thermal(const background_t *bg, int history,
				  double *out);
EXPORT_API int background_calibrate(int history, double factor,
				    double tolerance, background_result_t *out,
				    size_t size);
#endif
