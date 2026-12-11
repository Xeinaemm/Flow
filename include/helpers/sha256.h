#ifndef SHA256_H
#define SHA256_H
#include <constants.h>
#include <stddef.h>
#include <stdint.h>
/** Compute the FIPS 180-4 SHA-256 digest of a byte buffer.
 * @param data Input byte buffer (may be NULL only when @p n is zero).
 * @param n Input length in bytes.
 * @param out Caller-owned buffer receiving the SHA256_DIGEST_BYTES digest.
 */
void sha256(const unsigned char* data, size_t n, unsigned char out[SHA256_DIGEST_BYTES]);
#endif
