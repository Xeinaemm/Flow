#ifndef IPC_H
#define IPC_H
#include <workflow/execution.h>
/* Versioned, fixed-size little-endian frames. No structure padding, pointers,
 * database identifiers other than opaque task IDs, or scientific file paths. */
#define IPC_ABI 3
#define IPC_HELLO 1
#define IPC_TASK 2
#define IPC_RESULT 3
/* Worker-local timestamps, PID and memory counters (zero = unavailable). */
typedef struct {
  uint64_t pid, peak_rss_bytes, rss_bytes, private_bytes;
  double start_clock, end_clock;
} worker_meta_t;
EXPORT_API int ipc_abi(void);
int ipc_hello(unsigned char *frame, const char *build_id);
int ipc_check_hello(const unsigned char *frame, const char *build_id);
int ipc_encode_task(unsigned char *frame, const execution_task_t *task);
int ipc_decode_task(const unsigned char *frame, execution_task_t *task);
int ipc_encode_result(unsigned char *frame, const execution_result_t *result,
		      const worker_meta_t *meta);
int ipc_decode_result(const unsigned char *frame, execution_result_t *result,
		      worker_meta_t *meta);
#endif
