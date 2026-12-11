#include <constants.h>
#include <planck/planck_fits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/** Validate the header and leave the stream at the first pixel.
 * @param file Open FITS stream positioned at the start of an HDU header.
 * @param type Required FITS BITPIX value (for example -64 or 64).
 * @param dimensions Required axis count (1..3).
 * @param axes Expected length along each axis.
 * @return Zero on success, one on invalid arguments, missing END card, or header mismatch. */
static int image_header(FILE* file, int type, int dimensions, const int* axes) {
  unsigned char block[PLANCK_FITS_BLOCK_BYTES];
  int bitpix = 0, rank = 0, sizes[3] = {0};
  int blocks = 0;

  if (!file || !axes || dimensions < 1 || dimensions > 3) return 1;
  while (++blocks <= PLANCK_FITS_MAX_HEADER_BLOCKS && fread(block, 1, sizeof block, file) == sizeof block) {
    for (size_t i = 0; i < sizeof block; i += PLANCK_FITS_CARD_BYTES) {
      char card[PLANCK_FITS_CARD_BYTES + 1];
      const unsigned char* field = block + i;
      if (!memcmp(field, "END     ", 8)) {
        if (bitpix != type || rank != dimensions) return 1;
        for (int axis = 0; axis < dimensions; ++axis)
          if (sizes[axis] != axes[axis]) return 1;
        return 0;
      }
      memcpy(card, field, PLANCK_FITS_CARD_BYTES);
      card[PLANCK_FITS_CARD_BYTES] = 0;
      if (!memcmp(card, "BITPIX  =", 9)) bitpix = (int)strtol(card + 9, NULL, 10);
      if (!memcmp(card, "NAXIS   =", 9)) rank = (int)strtol(card + 9, NULL, 10);
      if (!memcmp(card, "NAXIS", 5) && card[5] >= '1' && card[5] <= '3' && card[8] == '=')
        sizes[card[5] - '1'] = (int)strtol(card + 9, NULL, 10);
    }
  }
  return 1;
}

int planck_fits_image_header(FILE* file, int dimensions, const int* axes) {
  return image_header(file, PLANCK_FITS_BINARY64_BITPIX, dimensions, axes);
}

/** Read one big-endian 64-bit FITS word into host byte order.
 * @param file Open FITS stream positioned at the word.
 * @param word Output receiving the decoded 64-bit word.
 * @return Zero on success, one on short read or I/O error. */
static int read_word(FILE* file, uint64_t* word) {
  unsigned char bytes[PLANCK_BINARY64_BYTES];

  if (fread(bytes, 1, sizeof bytes, file) != sizeof bytes) return 1;
  *word = 0;
  for (size_t j = 0; j < sizeof bytes; ++j) *word = (*word << 8) | bytes[j];
  return 0;
}

int planck_fits_read_f64(FILE* file, real_t* out, size_t count) {
  _Static_assert(sizeof(double) == PLANCK_BINARY64_BYTES, "PR3 requires IEEE binary64");
  for (size_t i = 0; i < count; ++i) {
    uint64_t word;

    if (read_word(file, &word)) return 1;
    double stored;
    memcpy(&stored, &word, sizeof stored);
    out[i] = stored;
  }
  return 0;
}

int planck_fits_read_i64_vector(FILE* file, int64_t* out, int count) {
  if (!out || count < 0 || image_header(file, 64, 1, &count)) return 1;
  for (int i = 0; i < count; ++i) {
    uint64_t word;

    if (read_word(file, &word)) return 1;
    memcpy(out + i, &word, sizeof word);
  }
  return 0;
}
