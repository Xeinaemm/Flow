#ifndef CAMB_LOCAL_BISPECTRUM_H
#define CAMB_LOCAL_BISPECTRUM_H

#include <camb/camb_angular_transfer.h>
#include <camb/camb_bispectrum.h>

/** Owned unweighted alpha and primordial-power-weighted beta radial kernels.
 * All angular transfer blocks are consumed in order. A table can then supply
 * either primordial solution without repeating the line-of-sight projection. */
typedef struct camb_local_bispectrum_t camb_local_bispectrum_t;

/** Allocate radial tables for the flat-space local template at unit f_NL.
 * @param grid Dense flat scalar grid with bispectrum enabled. Keep its axes alive through projection.
 * @param power Paired primordial powers indexed by the integration modes. Copied into the quadrature weights.
 * @param lmax Last reported order, at most grid->lmax.
 * @param options Selected fields and triangle set with primordial enabled.
 * @return Owned empty table, or NULL for invalid input or allocation failure.
 */
camb_local_bispectrum_t* camb_local_bispectrum_create(const camb_sampling_t* grid, const transfer_power_t* power,
                                                      int lmax, const camb_bispectrum_options_t* options);

/** Integrate one contiguous angular block using CAMB's spherical Bessel splines.
 * Blocks begin at order two. Orders beyond the report band are ignored.
 * @param table Table initialized for the full sampling.
 * @param block Multipole subset sharing the original radial axes.
 * @param transfers Unnormalized temperature and E transfers in [mode][order] layout.
 * @param bessel Truncated spherical Bessel functions in [order][phase] layout.
 * @param second Spline second derivatives with the same layout as bessel.
 * @param workers Worker limit, or zero for serial execution.
 * @return Zero on success, nonzero on invalid data, numerical failure or cancellation.
 */
int camb_local_bispectrum_block(camb_local_bispectrum_t* table, const camb_sampling_t* block,
                                const camb_sampled_transfer_t* transfers, const real_t* bessel, const real_t* second,
                                unsigned workers);

/** Emit local reduced bispectra and optional alpha and beta samples for one solution.
 * @param table Completed radial table.
 * @param gr Select GR if nonzero or the first primordial spectrum otherwise.
 * @param sink Synchronous output receivers. A null writer skips the corresponding stream.
 * @return Zero on completion, nonzero on an incomplete table, cancellation or output failure.
 */
int camb_local_bispectrum_write(const camb_local_bispectrum_t* table, int gr, camb_bispectrum_sink_t sink);

/** Release radial kernels and quadrature axes.
 * @param table Owned local template table, or NULL.
 */
void camb_local_bispectrum_free(camb_local_bispectrum_t* table);

#endif
