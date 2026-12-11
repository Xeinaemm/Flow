#ifndef REGISTRY_INIT_H
#define REGISTRY_INIT_H
#include <scientific_types.h>
/* Fresh production registry only, using an ordinary filesystem path.
 * Reject SQLite special names and URI filenames before reserving a file.
 * Never overwrite an existing path. On failure after path reservation, the
 * caller owns the reserved file and must inspect it before removing it.
 * Error text is written into the caller's optional bounded buffer. */
EXPORT_API int registry_init(const char *path, const char *reference_sha,
			     char *error, size_t error_size);
#endif
