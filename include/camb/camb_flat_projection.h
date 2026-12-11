#ifndef CAMB_FLAT_PROJECTION_H
#define CAMB_FLAT_PROJECTION_H
#include <camb/camb_matter.h>
#include <cmb/cmb_projection.h>
#include <helpers/real.h>

/** Nested k grid for flat spectra. Supply the comoving distance to last
 * scattering in Mpc and positive endpoints in inverse Mpc. */
int camb_acoustic_grid(real_t k_min, real_t k_max, size_t count, real_t distance, int lmax, real_t* k);

/* Internal projection for contiguous ell=2..lmax. Either output can be
 * omitted. The caller validates the history, multipole range and stride. */
int camb_project_flat_band(const cmb_history_t* history, real_t k, const scalar_temperature_terms_t* terms,
                           const real_t* polter, const real_t* weyl, real_t scattering, int lmax,
                           camb_mode_transfer_t* nodes, camb_matter_amplitude_t* lens, size_t stride, int gr);
#endif
