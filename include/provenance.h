#ifndef PROVENANCE_H
#define PROVENANCE_H
#include <workflow/ipc.h>
#define PROVENANCE_ABI 1
/* Canonical fieldwise frames for parent-side SHA-256. No file or SQL access.
 * Task identity preserves exact FP64 input bits. Scientific result identity
 * excludes timing, PID, memory and cache state, and canonicalizes signed zero
 * because SQLite REAL does not preserve its sign. */
EXPORT_API int provenance_abi(void);
EXPORT_API const char *provenance_build_source(void);
EXPORT_API int provenance_task(const execution_task_t *task, size_t size,
			       unsigned char *out, size_t out_size);
EXPORT_API int provenance_result(const execution_task_t *task, size_t task_size,
				 const execution_result_t *result,
				 size_t result_size, unsigned char *out,
				 size_t out_size);
#endif
