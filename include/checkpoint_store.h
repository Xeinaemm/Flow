#ifndef CHECKPOINT_STORE_H
#define CHECKPOINT_STORE_H
#include <constants.h>
#include <workflow/ipc.h>
#include <workflow/scheduling.h>
/* Parent-only SQLite owner. No database API is linked into worker_main. */
#define CHECKPOINT_ABI 2

typedef struct checkpoint_t checkpoint_t;
typedef struct {
  const char *catalog_sha256, *source_sha256, *library_sha256, *worker_sha256;
  int32_t provenance_abi, science_abi, background_abi, perturbation_abi,
      classical_abi;
  int32_t execution_abi, scheduling_abi, dispatch_abi, worker_abi, ipc_abi,
      simd_width;
  const char *system, *machine, *cpu;
} checkpoint_build_t;

/* Additive lineage extension; the existing checkpoint schema/ABI is retained.
 * Digests bind the complete source calibration archive and derived task labels.
 * The caller must validate the source archive under the exclusive parent lock.
 */
typedef struct {
  int64_t source_run;
  char source_name[321], source_manifest[65], bindings[65];
} calibration_lineage_t;

typedef struct {
  int64_t source_run;
  int32_t source_kind;
  uint64_t source_task;
  char source_result[65], source_manifest[65];
} refinement_link_t;

/* Hash the ordinary task design together with the immutable source linkage. */
EXPORT_API int checkpoint_linked_design(char *design, size_t size,
					const calibration_lineage_t *lineage);
EXPORT_API int checkpoint_lineage(checkpoint_t *db, const char *name,
				  calibration_lineage_t *out);
EXPORT_API int checkpoint_find_run_linked(
    checkpoint_t *db, const char *name, const checkpoint_build_t *build,
    size_t build_size, const char *profile, const char *resolution,
    const schedule_item_t *items, size_t n, size_t item_size, int create,
    const calibration_lineage_t *lineage, int64_t *run, char *design,
    size_t design_size);
EXPORT_API int checkpoint_abi(void);
EXPORT_API const char *checkpoint_sqlite_version(void);
EXPORT_API const char *checkpoint_error(const checkpoint_t *db);
EXPORT_API int checkpoint_open(const char *path, int readonly,
			       checkpoint_t **out);
EXPORT_API void checkpoint_close(checkpoint_t **db);
EXPORT_API int checkpoint_schema(checkpoint_t *db);
EXPORT_API int checkpoint_find_run_resolution(
    checkpoint_t *db, const char *name, const checkpoint_build_t *build,
    size_t build_size, const char *profile, const char *resolution,
    const schedule_item_t *items, size_t n, size_t item_size, int create,
    int64_t *run, char *design, size_t design_size);
EXPORT_API int checkpoint_find_run(checkpoint_t *db, const char *name,
				   const checkpoint_build_t *build,
				   size_t build_size, const char *profile,
				   const schedule_item_t *items, size_t n,
				   size_t item_size, int create, int64_t *run,
				   char *design, size_t design_size);
EXPORT_API int checkpoint_pending(checkpoint_t *db, int64_t run,
				  const schedule_item_t *items, size_t n,
				  size_t item_size, unsigned char *pending,
				  size_t pending_size);
EXPORT_API int checkpoint_start(checkpoint_t *db, int64_t run,
				const resource_policy_t *policy,
				size_t policy_size, int64_t *session);
EXPORT_API int checkpoint_end(checkpoint_t *db, int64_t session, int success);
EXPORT_API int checkpoint_reconcile(checkpoint_t *db, int64_t run);
EXPORT_API int checkpoint_commit(checkpoint_t *db, int64_t run, int64_t session,
				 const execution_task_t *task, size_t task_size,
				 const execution_result_t *result,
				 size_t result_size, const worker_meta_t *meta,
				 size_t meta_size, char *digest,
				 size_t digest_size);
/* Refinement studies retain the original registered task as an immutable
 * parent. A new run owns four derived stages; stage IDs are local to that run.
 */
EXPORT_API int
checkpoint_refinement_source(checkpoint_t *db, int64_t source_run, int kind,
			     uint64_t task_id, const char *expected_result,
			     refinement_link_t *link, execution_task_t *task,
			     execution_result_t *result);
EXPORT_API int checkpoint_find_run_refined(
    checkpoint_t *db, const char *name, const checkpoint_build_t *build,
    size_t build_size, const schedule_item_t *items, size_t n, size_t item_size,
    int create, const refinement_link_t *link, int64_t *run, char *design,
    size_t design_size);
EXPORT_API int checkpoint_refinement_results(checkpoint_t *db, int64_t run,
					     const schedule_item_t *items,
					     size_t n,
					     execution_result_t *results,
					     unsigned char *pending);
#endif
