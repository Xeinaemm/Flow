#ifndef FILE_H
#define FILE_H

#include <stdio.h>

/** Open a binary input by its UTF-8 path. The caller closes the stream.
 * @param path NUL-terminated UTF-8 path to open for binary reading.
 * @return Open stream owned by the caller, or NULL on invalid path or open failure.
 */
FILE* open_input(const char* path);

#endif
