#ifndef CAMB_NEUTRINO_H
#define CAMB_NEUTRINO_H

#include <stddef.h>

typedef struct {
  double q; /* Comoving momentum in units of k_B T_nu0 / c. */
  double weight; /* Perturbation weight normalized by relativistic density. */
} camb_neutrino_node_t;

/* Returns zero for invalid or unrepresentable accuracy. */
size_t camb_neutrino_count(double accuracy);

/* Writes exactly camb_neutrino_count(accuracy) caller-owned nodes.
 * Returns 1 for invalid arguments and leaves the array untouched.
 */
int camb_neutrino_rule(double accuracy, camb_neutrino_node_t *nodes,
		       size_t capacity);

typedef struct camb_neutrino_background_t camb_neutrino_background_t;

/* The returned table is immutable and must be released by the caller. */
camb_neutrino_background_t *camb_neutrino_background_create(void);
void camb_neutrino_background_free(camb_neutrino_background_t *table);

typedef struct {
  double density, pressure;
  double density_log_a_derivative;
} camb_neutrino_thermal_t;

/* am is a*m*c^2/(k_B T_nu0). Outputs are relative to the contemporaneous
 * density of one massless eigenstate. The derivative acts on that ratio.
 */
int camb_neutrino_thermal(const camb_neutrino_background_t *table, double am,
			  camb_neutrino_thermal_t *out);

typedef struct {
  double monopole, dipole, quadrupole, quadrupole_dot;
} camb_neutrino_multipoles_t;

typedef struct {
  double density, flux, pressure, shear, shear_dot;
} camb_neutrino_stress_t;

/* Moments of one mass eigenstate relative to one massless eigenstate.
 * The first resolved_count nodes use resolved multipoles. The rest use
 * massless + (mass/q)^2 * correction/2. mass = m*c^2/(k_B T_nu0).
 * Dots and conformal_hubble use conformal time in Mpc.
 */
int camb_neutrino_stress(const camb_neutrino_node_t *nodes, size_t count,
			 const camb_neutrino_multipoles_t *resolved,
			 size_t resolved_count,
			 const camb_neutrino_multipoles_t *massless,
			 const camb_neutrino_multipoles_t *correction,
			 double mass, double a, double conformal_hubble,
			 camb_neutrino_stress_t *out);

typedef struct {
  double k; /* CAMB wavenumber in inverse Mpc. */
  double curvature; /* Spatial curvature K in inverse Mpc squared. */
  double radial_inverse; /* cothxor, equal to 1/eta in the flat case. */
} camb_neutrino_mode_t;

/* RHS of the scalar hierarchy at one resolved momentum. speed is q/E;
 * z and shear are the synchronous-gauge metric sources used by CAMB.
 * The arrays contain multipoles 0 through count-1 and do not overlap.
 */
int camb_neutrino_rhs(const camb_neutrino_mode_t *mode, double speed, double z,
		      double shear, const double *moments, size_t count,
		      double *derivatives);

/* RHS of CAMB's relativistic mass correction. The massless and correction
 * arrays have the same layout as the resolved hierarchy. Arrays do not overlap.
 */
int camb_neutrino_correction_rhs(const camb_neutrino_mode_t *mode, double a,
				 const double *massless,
				 const double *correction, size_t count,
				 double *derivatives);

typedef struct {
  double density, pressure, flux, shear;
} camb_neutrino_fluid_t;

typedef struct {
  double g11_scaled, g30_scaled; /* Conserved a^3 times velocity moments. */
} camb_neutrino_closure_t;

/* Convert fully resolved [node][ell] multipoles to the fluid variables.
 * The fluid and closure variables are normalized to the massive density.
 */
int camb_neutrino_fluid_start(const camb_neutrino_node_t *nodes, size_t count,
			      const double *moments, size_t stride, double mass,
			      double a, double density,
			      camb_neutrino_fluid_t *fluid,
			      camb_neutrino_closure_t *closure);

int camb_neutrino_fluid_rhs(const camb_neutrino_mode_t *mode,
			    const camb_neutrino_fluid_t *fluid,
			    const camb_neutrino_closure_t *closure, double a,
			    double w, double conformal_hubble, double z,
			    double shear, camb_neutrino_fluid_t *derivatives);

#endif
