#ifndef DERIVED_STORE_H
#define DERIVED_STORE_H
#include <transfer_bank.h>
#define DERIVED_ABI 1
/* Parent-only. Caller holds the cooperative database lock and supplies a
 * validated archive. All loaded buffers are caller-owned, release before reuse.
 * Names are immutable; exact repeat saves are idempotent. */
typedef struct {
  int64_t abi;
  char name[129];
  char source_run[321];
  int64_t run_id;
  int64_t build_id;
  char design_sha256[65];
  char writer_sha256[65];
  char worker_sha256[65];
  char writer_source_sha256[65];
  char writer_system[321];
  char catalog_sha256[65];
  char reader_sha256[65];
  char reader_source_sha256[65];
  int64_t spectrum_abi;
  int64_t history;
  double factor;
  double window;
  double lower_factor;
  double upper_factor;
  double normalization;
  double tilt;
  double raw_scalar_pivot;
  double raw_tensor_pivot;
  double quadrature_change;
  double tolerance_change;
  double depth_change;
  int64_t gr_modes;
  int64_t modes;
  int64_t node_count;
  int64_t dependency_count;
  char dependency_sha256[65];
  char data_sha256[65];
  char record_sha256[65];
  spectrum_point_t *rows;
} derived_primordial_t;

typedef struct {
  int64_t abi;
  char name[129];
  char primordial_name[129];
  char primordial_record_sha256[65];
  char primordial_data_sha256[65];
  int64_t transfer_id;
  char bank_sha256[65];
  char origin[9];
  char producer[129];
  char provider_source_sha256[65];
  char reader_sha256[65];
  char reader_source_sha256[65];
  int64_t angular_abi;
  int64_t bank_abi;
  char convention[64];
  int64_t ell_max;
  int64_t node_count;
  double k_min;
  double k_max;
  double hubble;
  double baryon_density;
  double dark_matter_density;
  double optical_depth;
  double neutrino_mass;
  double neutrino_number;
  double curvature;
  double scalar_amplitude;
  double temperature;
  double max_grid_change;
  char data_sha256[65];
  char record_sha256[65];
  angular_result_t *rows;
} derived_angular_t;

typedef struct {
  size_t offset, size;
  int type;
} field_t;

typedef struct {
  int installing;
} guard_t;

EXPORT_API int derived_abi(void);
/*
 * Save/load output records must start without owned rows. A successful call
 * gives the caller ownership of rows. Release them with the matching release
 * function before reusing the record. With valid output arguments, failure
 * leaves an empty record and, for save, sets *created to zero.
 */
EXPORT_API int derived_save_primordial(
    const char *path, const char *name, const char *source_name,
    const spectrum_archive_t *archive, int history, double factor,
    double window, const spectrum_summary_t *summary,
    const spectrum_point_t *points, const char *reader,
    const char *reader_source, derived_primordial_t *out, int *created,
    char *error, size_t error_size, transfer_cancel_t cancelled);
EXPORT_API int derived_load_primordial(const char *path, const char *name,
				       derived_primordial_t *out, char *error,
				       size_t error_size);
EXPORT_API int derived_restore_selection(const char *path, const char *name,
					 const char *reference,
					 spectrum_archive_t *archive);
EXPORT_API int derived_verify_source(const derived_primordial_t *p,
				     const spectrum_archive_t *archive);
EXPORT_API int derived_save_angular(
    const char *path, const char *name, const derived_primordial_t *p,
    const transfer_bank_result_t *bank, const char *reader,
    const char *reader_source, derived_angular_t *out, int *created,
    char *error, size_t error_size, transfer_cancel_t cancelled);
EXPORT_API int derived_load_angular(const char *path, const char *name,
				    derived_angular_t *out, char *error,
				    size_t error_size);
EXPORT_API void derived_primordial_release(derived_primordial_t *p);
EXPORT_API void derived_angular_release(derived_angular_t *a);
EXPORT_API int derived_check(void);
#endif
