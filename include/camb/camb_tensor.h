#ifndef CAMB_TENSOR_H
#define CAMB_TENSOR_H

#include <camb/camb_neutrino.h>
#include <cmb/cmb_projection.h>
#include <helpers/real.h>

typedef struct {
  real_t metric, shear;
} camb_tensor_metric_t;

typedef struct {
  real_t conformal_hubble, opacity;
  real_t photon_density, massless_density; /* 8 pi G a^2 rho in Mpc^-2 */
  real_t massive_shear;                    /* Additive weighted stress in the same units. */
} camb_tensor_background_t;

typedef struct {
  const real_t *temperature, *electric, *magnetic, *massless;
  size_t photons, polarization, neutrinos;
} camb_tensor_hierarchy_t;

typedef struct {
  real_t *temperature, *electric, *magnetic, *massless;
} camb_tensor_derivatives_t;

typedef struct {
  real_t shear, polter;
} camb_tensor_source_t;

/* Tensor k is sqrt(q^2-3K). Unit initial tensor amplitude. The massless
 * array contains the seeded quadrupole and octupole, in that order.
 */
int camb_tensor_initial(const camb_neutrino_mode_t* mode, real_t eta, real_t relativistic_neutrino_fraction,
                        camb_tensor_metric_t* metric, real_t massless[2]);

/* Every hierarchy row begins at ell=2. During tight coupling, photon
 * and polarization rows may be omitted. Inputs and outputs do not overlap.
 */
int camb_tensor_rhs(const camb_neutrino_mode_t* mode, const camb_tensor_background_t* background,
                    const camb_tensor_metric_t* metric, const camb_tensor_hierarchy_t* hierarchy, int tight_coupling,
                    camb_tensor_metric_t* metric_dot, const camb_tensor_derivatives_t* derivatives,
                    camb_tensor_source_t* source);

/* A resolved massive-neutrino momentum bin, or a massless row at speed=1. */
int camb_tensor_neutrino_rhs(const camb_neutrino_mode_t* mode, real_t speed, real_t shear, const real_t* moments,
                             size_t count, real_t* out);

/** Project flat-space tensor sources to T/E/B coefficients including
 * CAMB normalization for the total primordial tensor power. */
int camb_tensor_transfer(unsigned ell, real_t k, const cmb_history_t* history, const camb_tensor_source_t* source,
                         size_t count, camb_mode_transfer_t* out);
/** Project tensor sources with radial wavenumber q in Mpc^-1 and curvature K
 * in Mpc^-2. The source rows must have been evolved at k^2 = q^2 - 3K.
 * Returns zero on success or one on failure.
 */
int camb_tensor_transfer_curved(unsigned ell, real_t q, real_t curvature, const cmb_history_t* history,
                                const camb_tensor_source_t* source, size_t count, camb_mode_transfer_t* out);

/** Evolve a unit tensor on the supplied background. The caller supplies
 * history->count output rows. The earliest time must satisfy k*eta <= 0.1.
 * The physical wavenumber k is in Mpc^-1 and must satisfy k^2 = q^2 - 3K.
 * Open modes require q > 0. Closed modes require integer q/sqrt(K) >= 3.
 */
int camb_tensor_evolve(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k, real_t step_scale,
                       camb_tensor_source_t* source);

/** Paired tensor-only spectra over the requested physical k band.
 * Only the two tensor columns of power are used. Supply consecutive
 * eigenmodes in a closed history and open-model primordial powers already
 * evaluated at the specified k. Caller owns ell_count output rows.
 * Curved grid-change diagnostics are NaN.
 */
int camb_tensor_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                        size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                        real_t step_scale, angular_result_t* out);

#endif
