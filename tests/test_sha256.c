#include <sha256.h>
#include <stdio.h>
#include <string.h>

#define CHECK(condition)                                                       \
  do {                                                                         \
    if (!(condition))                                                          \
      return 1;                                                                \
  } while (0)

static int hash_eq(const unsigned char *data, size_t n, const char *expected)
{
  unsigned char hash[SHA256_DIGEST_BYTES];
  char actual[SHA256_HEX_BUFFER];
  sha256(data, n, hash);
  for (size_t i = 0; i < SHA256_DIGEST_BYTES; ++i)
    snprintf(actual + 2 * i, 3, "%02x", (unsigned)hash[i]);
  return !strcmp(actual, expected);
}
int main(void)
{
  CHECK(hash_eq((const unsigned char *)"", 0,
		"e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b"
		"7852b855"));
  CHECK(hash_eq((const unsigned char *)"abc", 3,
		"ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61"
		"f20015ad"));
  const char multi[] =
      "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq";
  CHECK(hash_eq((const unsigned char *)multi, strlen(multi),
		"248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd4"
		"19db06c1"));
  return 0;
}
