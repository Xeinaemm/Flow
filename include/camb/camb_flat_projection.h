#ifndef CAMB_FLAT_PROJECTION_H
#define CAMB_FLAT_PROJECTION_H
#include <camb/camb_matter.h>
#include <cmb/cmb_projection.h>
#include <helpers/real.h>

/** Build a nested wavenumber grid for projecting flat spectra.
 * @param k_min Positive lower wavenumber in inverse Mpc.
 * @param k_max Upper wavenumber in inverse Mpc, greater than @p k_min.
 * @param count Number of nodes including endpoints, at least two.
 * @param distance Comoving distance to last scattering in Mpc.
 * @param lmax Largest requested multipole, inclusive.
 * @param k Caller-owned array of @p count wavenumbers in inverse Mpc.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_acoustic_grid(real_t k_min, real_t k_max, size_t count, real_t distance, int lmax, real_t* k);

/** Project one mode over multipoles two through @p lmax. Supply at least one output array.
 * @param history Validated flat background and thermal history.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param terms Temperature source terms per history node when computing @p nodes.
 * @param polter Polarization sources per history node when computing @p nodes.
 * @param weyl Weyl potential at each history node when computing @p lens.
 * @param scattering Conformal time of last scattering in Mpc.
 * @param lmax Largest requested multipole, inclusive.
 * @param nodes Optional temperature and E-mode output starting at order two.
 * @param lens Optional potential transfer output starting at order two.
 * @param stride Positive spacing in elements between consecutive output orders.
 * @param gr Nonzero to write the GR member of @p lens, zero for LQC.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
int camb_project_flat_band(const cmb_history_t* history, real_t k, const scalar_temperature_terms_t* terms,
                           const real_t* polter, const real_t* weyl, real_t scattering, int lmax,
                           camb_mode_transfer_t* nodes, camb_matter_amplitude_t* lens, size_t stride, int gr);
#endif
