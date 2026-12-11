#include <cmb/cmb.h>
#include <helpers/real_io.h>
#include <stdlib.h>
#include <string.h>

/** Supported primordial table column counts and initial row allocation capacity. */
enum { scalar_columns = 2, tensor_columns = 3, paired_columns = 5, initial_capacity = 128 };

/** Parse one primordial-spectrum table row.
 * A hash starts a comment, including after the last column.
 * @param p NUL-terminated input line.
 * @param columns Established column count (updated on the first data row when zero).
 * @param row Output primordial row (k in Mpc^-1, dimensionless spectra).
 * @return 1 when a data row is parsed, 0 for blank/comment lines, or -1 on invalid input. */
static int read_row(const char* p, size_t* columns, cmb_primordial_point_t* row) {
  real_t field[paired_columns];
  int count = real_read_row(p, field, paired_columns);
  for (int i = 0; i < count; ++i)
    if (field[i] < 0.) return -1;
  if (!count) return 0;
  if ((count != scalar_columns && count != tensor_columns && count != paired_columns) ||
      (*columns && (size_t)count != *columns) || !(field[0] > 0.) || !(field[1] > 0.) ||
      (count == paired_columns && !(field[3] > 0.)))
    return -1;
  real_t tensor = count >= tensor_columns ? field[2] : 0.;
  *row = (cmb_primordial_point_t){.k = field[0],
                                  .scalar = field[1],
                                  .tensor = tensor,
                                  .gr_scalar = count == paired_columns ? field[3] : field[1],
                                  .gr_tensor = count == paired_columns ? field[4] : tensor};
  *columns = count;
  return 1;
}

int cmb_primordial_read(FILE* stream, cmb_primordial_t* out) {
  if (!stream || !out || out->rows || out->node_count) return 1;
  cmb_primordial_point_t* rows = NULL;
  size_t count = 0, capacity = 0, columns = 0;
  char line[PRIMORDIAL_LINE_CAPACITY];
  int first = 1;
  for (;;) {
    int c;
    size_t n = 0;
    while ((c = fgetc(stream)) != EOF && c != '\n') {
      if (!c || n + 1 >= sizeof line) goto fail;
      line[n++] = (char)c;
    }
    line[n] = '\0';
    static const char bom[] = "\xef\xbb\xbf";
    size_t offset = first && !strncmp(line, bom, sizeof bom - 1) ? sizeof bom - 1 : 0;
    first = 0;
    cmb_primordial_point_t row;
    int data = read_row(line + offset, &columns, &row);
    if (data < 0) goto fail;
    if (data) {
      if (count && !(row.k > rows[count - 1].k)) goto fail;
      if (capacity == count) {
        if (capacity > SIZE_MAX / 2 / sizeof *rows) goto fail;
        capacity = capacity ? 2 * capacity : initial_capacity;
        cmb_primordial_point_t* larger = realloc(rows, capacity * sizeof *rows);
        if (!larger) goto fail;
        rows = larger;
      }
      rows[count++] = row;
    }
    if (c == EOF) break;
  }
  if (ferror(stream) || count < 2) goto fail;
  *out = (cmb_primordial_t){count, rows};
  return 0;
fail:
  free(rows);
  return 1;
}

void cmb_primordial_release(cmb_primordial_t* table) {
  if (table) {
    free(table->rows);
    *table = (cmb_primordial_t){0};
  }
}
