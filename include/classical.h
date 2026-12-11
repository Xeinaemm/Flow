#ifndef CLASSICAL_H
#define CLASSICAL_H
#include <constants.h>
#include <background.h>
#define CLASSICAL_ABI 1
/* Owned dense GR background: field and velocity, e-fold time. */
typedef struct {
  background_segment_t segment;
  double tolerance;
} classical_background_t;

typedef struct {
  double end_efolds, pivot_efolds, initial_efolds, crossing_efolds;
  double pivot_hubble, wavenumber, initial_ratio, crossing_ratio;
  uint64_t accepted, rejected, rhs_evaluations;
} gr_diagnostics_t;

typedef struct {
  double a, h, epsilon, log_derivative, potential, velocity;
} gr_values_t;

typedef struct {
  size_t n;
  const double *records;
  double pivot, k;
} gr_context_t;

enum {
  GR_EVENT = 30,
  GR_ROOT = 31,
  GR_WKB = 32,
  GR_FREEZE = 33,
  GR_POWER = 34
};
EXPORT_API int classical_abi(void);
int gr_task_valid(const gr_task_t *task, size_t size);
/* Output must be new or released. Failed builds leave an empty owner. */
EXPORT_API int classical_build(double tolerance, classical_background_t *out,
			       size_t size);
EXPORT_API void classical_release(classical_background_t *bg);
/* Borrow an existing background with exactly matching tolerance. */
EXPORT_API int classical_on_background(const classical_background_t *bg,
				       const gr_task_t *task, size_t task_size,
				       gr_result_t *rows, size_t rows_size,
				       gr_diagnostics_t *diag,
				       size_t diag_size);
EXPORT_API int classical_calculate(const gr_task_t *task, size_t task_size,
				   gr_result_t *rows, size_t rows_size,
				   gr_diagnostics_t *diag, size_t diag_size);
/* Internal C-to-C interfaces shared with the adaptive integrator. */
int gr_background_rhs(const double *y, double *out);
int gr_mode_rhs(size_t n, const double *records, double pivot, double k,
		double t, const double *y, double *out);
int gr_background_integrate(double tol, const double *initial, double **records,
			    size_t *count, size_t *rejected, size_t *nfev,
			    double *event_time);
int gr_mode_integrate(size_t n, const double *bg, double pivot, double k,
		      double start, double end, double tol,
		      const double *initial, double **records, size_t *count,
		      size_t *rejected, size_t *nfev);
#endif
