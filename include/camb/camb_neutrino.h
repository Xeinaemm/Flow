#ifndef CAMB_NEUTRINO_H
#define CAMB_NEUTRINO_H

#include <constants.h>
#include <helpers/real.h>
#include <stddef.h>

typedef enum { CAMB_NU_DEGENERATE, CAMB_NU_NORMAL, CAMB_NU_INVERTED, CAMB_NU_EXPLICIT } camb_neutrino_hierarchy_t;

typedef struct {
  unsigned species;
  real_t degeneracy;      /* Relativistic energy density in massless units. */
  real_t density_mass_ev; /* Effective mass including temperature cubed. */
} camb_neutrino_group_t;

typedef struct {
  unsigned count, species;
  real_t massless_neff;
  camb_neutrino_group_t group[CAMB_MAX_NU_STATES];
} camb_neutrino_partition_t;

typedef struct {
  camb_neutrino_hierarchy_t hierarchy;
  unsigned massive_species; /* Degenerate case only. Zero selects one. */
  real_t sterile_mass_ev;
  const camb_neutrino_partition_t* partition; /* Borrowed, explicit groups only. */
} camb_neutrino_settings_t;

/** CAMB's physical-density input. Each fraction is a fraction of omega_nu
 * for the whole group. Shared heating overrides the individual degeneracies. */
typedef struct {
  real_t omega_nu; /* Omega_nu h^2 */
  real_t massless;
  int share_delta_neff;
  unsigned count;
  struct {
    unsigned species;
    real_t degeneracy;
    real_t fraction;
  } group[CAMB_MAX_NU_STATES];
} camb_neutrino_density_t;

/** Resolve a physical density and return its thermal mass sum and N_eff.
 * Temperature is T_CMB in kelvin. All output storage belongs to the caller
 * and is left unchanged on failure. */
int camb_neutrino_from_density(const camb_neutrino_density_t* density, real_t temperature,
                               camb_neutrino_partition_t* out, real_t* sum_ev, real_t* neff);

/** Resolve CAMB's active hierarchy and optional sterile state. sum_ev is
 * the active mass sum. Write the caller's partition only on success. */
int camb_neutrino_partition(camb_neutrino_settings_t settings, real_t sum_ev, real_t neff,
                            camb_neutrino_partition_t* out);
const char* camb_neutrino_hierarchy_name(camb_neutrino_hierarchy_t hierarchy);

typedef struct {
  real_t q;      /* Comoving momentum in units of k_B T_nu0 / c. */
  real_t weight; /* Perturbation weight normalized by relativistic density. */
} camb_neutrino_node_t;

/* Returns zero for invalid or unrepresentable accuracy. */
size_t camb_neutrino_count(real_t accuracy);

/* Writes exactly camb_neutrino_count(accuracy) caller-owned nodes.
 * Returns 1 for invalid arguments and leaves the array untouched.
 */
int camb_neutrino_rule(real_t accuracy, camb_neutrino_node_t* nodes, size_t capacity);

typedef struct camb_neutrino_background_t camb_neutrino_background_t;

/* The returned table is immutable and must be released by the caller. */
camb_neutrino_background_t* camb_neutrino_background_create(void);
void camb_neutrino_background_free(camb_neutrino_background_t* table);

/** Immutable CAMB thermal table shared across cosmologies and threads.
 * Returns NULL on allocation failure. The table has process lifetime and
 * the caller must not free it. */
const camb_neutrino_background_t* camb_neutrino_background_shared(void);

typedef struct {
  real_t density, pressure;
  real_t density_log_a_derivative;
} camb_neutrino_thermal_t;

/* am is a*m*c^2/(k_B T_nu0). Outputs are relative to the contemporaneous
 * density of one massless eigenstate. The derivative acts on that ratio.
 */
int camb_neutrino_thermal(const camb_neutrino_background_t* table, real_t am, camb_neutrino_thermal_t* out);

typedef struct {
  real_t monopole, dipole, quadrupole, quadrupole_dot;
} camb_neutrino_multipoles_t;

typedef struct {
  real_t density, flux, pressure, shear, shear_dot;
} camb_neutrino_stress_t;

/* Moments of one mass eigenstate relative to one massless eigenstate.
 * The first resolved_count nodes use resolved multipoles. The rest use
 * massless + (mass/q)^2 * correction/2. mass = m*c^2/(k_B T_nu0).
 * Dots and conformal_hubble use conformal time in Mpc.
 */
int camb_neutrino_stress(const camb_neutrino_node_t* nodes, size_t count, const camb_neutrino_multipoles_t* resolved,
                         size_t resolved_count, const camb_neutrino_multipoles_t* massless,
                         const camb_neutrino_multipoles_t* correction, real_t mass, real_t a, real_t conformal_hubble,
                         camb_neutrino_stress_t* out);

typedef struct {
  real_t k;              /* CAMB wavenumber in inverse Mpc. */
  real_t curvature;      /* Spatial curvature K in inverse Mpc squared. */
  real_t radial_inverse; /* cothxor, equal to 1/eta in the flat case. */
} camb_neutrino_mode_t;

/* RHS of the scalar hierarchy at one resolved momentum. speed is q/E;
 * z and shear are the synchronous-gauge metric sources used by CAMB.
 * The arrays contain multipoles 0 through count-1 and do not overlap.
 */
int camb_neutrino_rhs(const camb_neutrino_mode_t* mode, real_t speed, real_t z, real_t shear, const real_t* moments,
                      size_t count, real_t* derivatives);

/* RHS of CAMB's relativistic mass correction. The massless and correction
 * arrays have the same layout as the resolved hierarchy. Arrays do not overlap.
 */
int camb_neutrino_correction_rhs(const camb_neutrino_mode_t* mode, real_t a, const real_t* massless,
                                 const real_t* correction, size_t count, real_t* derivatives);

typedef struct {
  real_t density, pressure, flux, shear;
} camb_neutrino_fluid_t;

typedef struct {
  real_t g11_scaled, g30_scaled; /* Conserved a^3 times velocity moments. */
} camb_neutrino_closure_t;

/* Convert fully resolved [node][ell] multipoles to the fluid variables.
 * The fluid and closure variables are normalized to the massive density.
 */
int camb_neutrino_fluid_start(const camb_neutrino_node_t* nodes, size_t count, const real_t* moments, size_t stride,
                              real_t mass, real_t a, real_t density, camb_neutrino_fluid_t* fluid,
                              camb_neutrino_closure_t* closure);

int camb_neutrino_fluid_rhs(const camb_neutrino_mode_t* mode, const camb_neutrino_fluid_t* fluid,
                            const camb_neutrino_closure_t* closure, real_t a, real_t w, real_t conformal_hubble,
                            real_t z, real_t shear, camb_neutrino_fluid_t* derivatives);

#endif
