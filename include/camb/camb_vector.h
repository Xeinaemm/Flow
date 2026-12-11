#ifndef CAMB_VECTOR_H
#define CAMB_VECTOR_H

#include <cmb/cmb_history.h>

typedef struct {
  double shear, baryon_velocity, photon_flux;
} camb_vector_matter_t;

typedef struct {
  camb_vector_matter_t matter;
  double massless[3]; /* Dipole, quadrupole, octupole. */
} camb_vector_initial_t;

typedef struct {
  double conformal_hubble, opacity;
  double baryon_density, photon_density, massless_density, total_pressure;
} camb_vector_background_t;

typedef struct {
  const double *temperature, *electric, *magnetic, *massless;
  size_t photons, polarization, neutrinos;
} camb_vector_hierarchy_t;

typedef struct {
  double *temperature, *electric, *magnetic, *massless;
} camb_vector_derivatives_t;

typedef struct {
  double velocity_plus_shear, shear_dot, polter;
} camb_vector_source_t;

typedef struct {
  double t, e, b;
} camb_vector_transfer_t;

/* Flat-space CAMB compensated vector mode. magnetic_stress is normalized
 * to photon density. matter_time is CAMB's omtau.
 */
int camb_vector_initial(double k, double eta, double matter_time,
			double neutrino_fraction, double cdm_fraction,
			double shear_seed, double magnetic_stress,
			camb_vector_initial_t *out);

/* Photon temperature and E/B rows begin at ell=2, neutrinos at ell=1.
 * The tight-coupling branch uses the analytic photon quadrupole and may
 * omit the three photon rows. Densities and pressure include 8 pi G a^2.
 */
int camb_vector_rhs(double k, double eta, double magnetic_stress,
		    const camb_vector_background_t *background,
		    const camb_vector_matter_t *matter,
		    const camb_vector_hierarchy_t *hierarchy,
		    int tight_coupling, camb_vector_matter_t *matter_dot,
		    const camb_vector_derivatives_t *dot,
		    camb_vector_source_t *source);

int camb_vector_transfer(unsigned ell, double k, const cmb_history_t *history,
			 const camb_vector_source_t *source, size_t count,
			 camb_vector_transfer_t *out);

/* Evolve the flat CAMB vector equations on a massless-neutrino background.
 * The caller supplies history->count output rows and discards them on error.
 */
int camb_vector_evolve(const cmb_cosmology_t *cosmology,
		       const cmb_history_t *history, double k,
		       double shear_seed, double magnetic_stress,
		       double step_scale, camb_vector_source_t *source);

typedef struct {
  double lqc, gr; /* Dimensionless primordial vector power. */
} camb_vector_power_t;

/* Paired vector-only angular spectra. Caller owns ell_count output rows. */
int camb_vector_spectra(const cmb_cosmology_t *cosmology,
			const cmb_history_t *history, const int *ells,
			size_t ell_count, const double *k,
			const camb_vector_power_t *power, size_t k_count,
			double shear_seed, double magnetic_stress,
			double step_scale, angular_result_t *out);

#endif
