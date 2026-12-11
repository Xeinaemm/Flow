#ifndef FLOW_SHA256_H
#define FLOW_SHA256_H
#include <constants.h>
#include <stddef.h>
#include <stdint.h>
/* FIPS 180-4 SHA-256 for the release manifest and build check. */
void sha256(const unsigned char *data, size_t n,
	    unsigned char out[SHA256_DIGEST_BYTES]);
#endif
