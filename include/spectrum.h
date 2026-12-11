#ifndef SPECTRUM_H
#define SPECTRUM_H
#include <checkpoint_store.h>
#include <workflow/registry.h>
#define SPECTRUM_ABI 1
/* Reconstruction ABI unchanged; archive layout v2 requires recompilation. */
#define SPECTRUM_ARCHIVE_ABI 2
/* An immutable, validated production-run snapshot. The registry metadata
 * are current labels, not independently authenticated historical metadata. */
typedef struct {
  int64_t child_run;
  char name[321], manifest[65];
  execution_result_t finest;
} spectrum_selection_t;

typedef struct {
  registry_entry_t entry;
  execution_result_t result;
  int pending;
  char result_sha256[65];
  spectrum_selection_t selection;
} spectrum_sample_t;

typedef struct {
  spectrum_sample_t *samples;
  size_t count, completed;
  int64_t run_id, build_id;
  char design[65], source[65], parent[65], worker[65];
} spectrum_archive_t;

typedef struct {
  double k;
  const spectrum_sample_t *samples[6];
} group_t;

EXPORT_API int spectrum_archive_create(checkpoint_t *db, const char *name,
				       const char *reference,
				       const registry_design_t *registry,
				       spectrum_archive_t *out);
/* The caller must revalidate source manifest and reconstruct the binding
 * fingerprint from returned archive entries before consuming linked results. */
EXPORT_API int spectrum_archive_linked(checkpoint_t *db, const char *name,
				       const char *reference,
				       const registry_design_t *registry,
				       const calibration_lineage_t *lineage,
				       spectrum_archive_t *out);
/* Caller holds the parent lock and has validated the nominal archive. */
EXPORT_API int spectrum_select_refinement(checkpoint_t *db, const char *name,
					  const char *reference,
					  spectrum_archive_t *archive);
EXPORT_API int spectrum_selection_scope(const spectrum_archive_t *archive,
					int history, double lower,
					double upper);
EXPORT_API void spectrum_archive_release(spectrum_archive_t *archive);
typedef struct {
  double k, scalar, tensor, gr_scalar, gr_tensor;
} spectrum_point_t;
typedef struct {
  double normalization, tilt, raw_scalar_pivot, raw_tensor_pivot;
  double quadrature_change, tolerance_change, depth_change;
  double lower_factor, upper_factor;
  size_t gr_modes, modes;
} spectrum_summary_t;
EXPORT_API int spectrum_abi(void);
EXPORT_API int spectrum_selection_check(void);
/*
 * Log-log PCHIP over the knot interval. The optional derivative is
 * d log P / d log k. A nonzero return can leave either output partially
 * written. Discard both output arrays after a failure.
 */
EXPORT_API int spectrum_pchip(const double *k, const double *power, size_t n,
			      const double *evaluation, size_t count,
			      double *output, double *derivative);
/* Construct an exact anchor or interpolate its two bracketing anchors. Caller
 * supplies a validated archive; all relevant convergence groups must exist.
 * No factor extrapolation and no incomplete-anchor fallback. */
EXPORT_API int spectrum_construct(const spectrum_archive_t *archive,
				  int history, double factor, double window,
				  spectrum_point_t *points, size_t count,
				  spectrum_summary_t *summary, char *error,
				  size_t error_size);
#endif
