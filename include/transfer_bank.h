#ifndef TRANSFER_BANK_H
#define TRANSFER_BANK_H
#include <angular_transfer.h>
#include <spectrum.h>
#define TRANSFER_BANK_ABI 1
/* Reader-owned output. Initialize to zero and release before reuse.
 * No SQLite handles escape, no writes. */
typedef struct {
  int64_t transfer_id;
  int ell_max;
  size_t nodes;
  cosmology_t cosmology;
  double k_min, k_max;
  char origin[9], producer[129], source_sha256[65], bank_sha256[65],
      primordial_sha256[65];
  angular_result_t *rows;
  double max_grid_change;
} transfer_bank_result_t;
EXPORT_API int transfer_bank_abi(void);
/* Read complete bank from existing DB in a read transaction. Resample dense
 * positive primordial powers log-linearly on the common bank k grid.
 * Caller holds the cooperative parent lock and has validated the archive. */
typedef int (*transfer_cancel_t)(void);
EXPORT_API int transfer_bank_integrate(const char *path, int64_t transfer_id,
				       const spectrum_point_t *points,
				       size_t count,
				       transfer_bank_result_t *out, char *error,
				       size_t error_size);
/* Optional cancellation check, once per multipole and axis validation. */
EXPORT_API int transfer_bank_integrate_cancelable(
    const char *path, int64_t transfer_id, const spectrum_point_t *points,
    size_t count, transfer_bank_result_t *out, char *error, size_t error_size,
    transfer_cancel_t cancelled);
EXPORT_API void transfer_bank_release(transfer_bank_result_t *out);
#endif
