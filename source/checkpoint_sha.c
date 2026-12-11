#include <checkpoint_sha.h>
#include <constants.h>
#include <string.h>

static uint32_t ror(uint32_t x, unsigned n)
{
  return (x >> n) | (x << (32 - n));
}
static void block(uint32_t h[SHA256_STATE_WORDS], const unsigned char *p)
{
  uint32_t w[SHA256_ROUND_COUNT];
  for (unsigned i = 0; i < SHA256_BLOCK_BYTES / sizeof(uint32_t); ++i) {
    w[i] = ((uint32_t)p[4 * i] << 24) | ((uint32_t)p[4 * i + 1] << 16) |
	   ((uint32_t)p[4 * i + 2] << 8) | p[4 * i + 3];
  }
  for (unsigned i = SHA256_BLOCK_BYTES / sizeof(uint32_t);
       i < SHA256_ROUND_COUNT; ++i) {
    uint32_t x = w[i - 15], y = w[i - 2];
    w[i] = w[i - 16] + (ror(x, 7) ^ ror(x, 18) ^ (x >> 3)) + w[i - 7] +
	   (ror(y, 17) ^ ror(y, 19) ^ (y >> 10));
  }
  uint32_t a = h[0], b = h[1], c = h[2], d = h[3], e = h[4], f = h[5], g = h[6],
	   z = h[7];
  for (unsigned i = 0; i < SHA256_ROUND_COUNT; ++i) {
    uint32_t t = z + (ror(e, 6) ^ ror(e, 11) ^ ror(e, 25)) +
		 ((e & f) ^ (~e & g)) + sha256_round_constants[i] + w[i];
    uint32_t u =
	(ror(a, 2) ^ ror(a, 13) ^ ror(a, 22)) + ((a & b) ^ (a & c) ^ (b & c));
    z = g;
    g = f;
    f = e;
    e = d + t;
    d = c;
    c = b;
    b = a;
    a = t + u;
  }
  h[0] += a;
  h[1] += b;
  h[2] += c;
  h[3] += d;
  h[4] += e;
  h[5] += f;
  h[6] += g;
  h[7] += z;
}
void sha256(const unsigned char *p, size_t n,
	    unsigned char out[SHA256_DIGEST_BYTES])
{
  uint32_t h[SHA256_STATE_WORDS];
  memcpy(h, sha256_initial_hash, sizeof h);
  uint64_t bits = (uint64_t)n * 8;
  while (n >= SHA256_BLOCK_BYTES) {
    block(h, p);
    p += SHA256_BLOCK_BYTES;
    n -= SHA256_BLOCK_BYTES;
  }
  unsigned char tail[SHA256_TAIL_BUFFER] = {0};
  if (n)
    memcpy(tail, p, n);
  tail[n] = 0x80;
  size_t end =
      n < SHA256_LENGTH_OFFSET ? SHA256_BLOCK_BYTES : SHA256_TAIL_BUFFER;
  for (unsigned i = 0; i < sizeof bits; ++i)
    tail[end - 1 - i] = (unsigned char)(bits >> (8 * i));
  block(h, tail);
  if (end == SHA256_TAIL_BUFFER)
    block(h, tail + SHA256_BLOCK_BYTES);
  for (unsigned i = 0; i < SHA256_DIGEST_BYTES; ++i)
    out[i] = (unsigned char)(h[i / 4] >> (24 - 8 * (i % 4)));
}
