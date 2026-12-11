#ifndef CHECKPOINT_SHA_H
#define CHECKPOINT_SHA_H
#include <stddef.h>
#include <stdint.h>
/* FIPS 180-4 SHA-256, parent-side only. */
void sha256(const unsigned char *data, size_t n, unsigned char out[32]);
#endif
