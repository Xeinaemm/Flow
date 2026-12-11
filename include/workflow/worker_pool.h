#ifndef WORKER_POOL_H
#define WORKER_POOL_H
#include <workflow/ipc.h>
#define WORKER_POOL_ABI 1
/* Parent-only process handles; no scientific or database file access. */
typedef struct worker_pool worker_pool;
EXPORT_API int worker_pool_abi(void);
/* Absolute UTF-8 executable path, 64-character DLL build fingerprint.
 * Worker limit, Windows job priority, task deadline: see README.
 * -9: invalid/unavailable resource policy; -10: task watchdog deadline. */
EXPORT_API int worker_pool_create(const char *path, const char *build_id,
				  size_t count, worker_pool **out);
EXPORT_API uint64_t worker_pool_pid(const worker_pool *pool, size_t lane);
/* One outstanding request per lane. Return 0 on success, negative on failure.
 */
EXPORT_API int worker_pool_send(worker_pool *pool, size_t lane,
				const execution_task_t *task, size_t task_size);
/* Return 1 completion, 0 timeout, negative transport/protocol error. */
EXPORT_API int worker_pool_poll(worker_pool *pool, unsigned timeout_ms,
				size_t *lane, execution_result_t *result,
				size_t result_size, worker_meta_t *meta,
				size_t meta_size);
/* Close input, attempt bounded reaping; abort immediately if requested or busy.
 * Returns nonzero on unexpected exit or forced shutdown of an idle worker. */
EXPORT_API int worker_pool_destroy(worker_pool **pool, int abort);
#endif
