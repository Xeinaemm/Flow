#ifndef FILE_H
#define FILE_H

#include <stdio.h>

/** Open a binary input by its UTF-8 path. The caller closes the stream. */
FILE* open_input(const char* path);

#endif
