#ifndef CAMB_FLAT_PROJECTION_H
#define CAMB_FLAT_PROJECTION_H
#include <camb/camb_matter.h>
#include <cmb/cmb_projection.h>

/* Internal projection for contiguous ell=2..lmax. Either output can be
 * omitted. The caller validates the history, multipole range and stride. */
int camb_project_flat_band(const cmb_history_t *history, double k,
			   const scalar_temperature_terms_t *terms,
			   const double *polter, const double *weyl,
			   double scattering, int lmax, transfer_node_t *nodes,
			   camb_matter_amplitude_t *lens, size_t stride,
			   int gr);
#endif
