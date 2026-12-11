#ifndef CAMB_PARALLEL_H
#define CAMB_PARALLEL_H

#include <stddef.h>

/** Split independent modes or epochs across worker threads. A worker owns
 * first, first + stride, ... up to count. The caller performs reductions
 * after all workers return, in the same order as in a serial solve. */
typedef int (*camb_stage_fn)(const void *context, size_t first, size_t stride);
int camb_parallel_stage(const void *context, unsigned workers, size_t count,
			camb_stage_fn stage);

#endif
