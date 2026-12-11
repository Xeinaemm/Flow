#ifndef CAMB_NEUTRINO_H
#define CAMB_NEUTRINO_H

#include <camb/camb_hierarchy.h>
#include <constants.h>
#include <helpers/real.h>
#include <stddef.h>

/** Choice of active mass ordering or explicit partition into thermal groups. */
typedef enum { CAMB_NU_DEGENERATE, CAMB_NU_NORMAL, CAMB_NU_INVERTED, CAMB_NU_EXPLICIT } camb_neutrino_hierarchy_t;

/** Degenerate massive species sharing a temperature and density assignment. */
typedef struct {
  unsigned species;
  real_t degeneracy;      /**< Relativistic energy density in massless units. */
  real_t density_mass_ev; /**< Effective mass including temperature cubed. */
} camb_neutrino_group_t;

/** Resolved massive groups and residual massless radiation in effective-species units. */
typedef struct {
  unsigned count, species;
  real_t massless_neff;
  camb_neutrino_group_t group[CAMB_MAX_NU_STATES];
} camb_neutrino_partition_t;

/** Mass hierarchy input with an optional sterile species or a borrowed explicit partition. */
typedef struct {
  camb_neutrino_hierarchy_t hierarchy;
  unsigned massive_species; /**< Degenerate case only. Zero selects one. */
  real_t sterile_mass_ev;
  const camb_neutrino_partition_t* partition; /**< Borrowed, explicit groups only. */
} camb_neutrino_settings_t;

/** CAMB's physical-density input. Each fraction is a fraction of omega_nu
 * for the whole group. Shared heating overrides the individual degeneracies. */
typedef struct {
  real_t omega_nu; /**< Omega_nu h^2 */
  real_t massless;
  int share_delta_neff;
  unsigned count;
  struct {
    unsigned species;
    real_t degeneracy;
    real_t fraction;
  } group[CAMB_MAX_NU_STATES];
} camb_neutrino_density_t;

/** Resolve CAMB physical-density inputs. All three outputs remain unchanged on failure.
 * @param density Physical density, mass fractions and heating settings.
 * @param temperature CMB temperature today in kelvin.
 * @param out Resulting mass groups and massless component.
 * @param sum_ev Thermal mass sum in eV.
 * @param neff Total effective relativistic species count.
 * @return Zero on success and nonzero on failure.
 */
int camb_neutrino_from_density(const camb_neutrino_density_t* density, real_t temperature,
                               camb_neutrino_partition_t* out, real_t* sum_ev, real_t* neff);

/** Resolve the active hierarchy and any sterile component.
 * @param settings Hierarchy, species count and optional sterile mass.
 * @param sum_ev Sum of active masses in eV.
 * @param neff Effective relativistic species count.
 * @param out Caller-owned partition, changed only on success.
 * @return Zero on success and nonzero on failure.
 */
int camb_neutrino_partition(camb_neutrino_settings_t settings, real_t sum_ev, real_t neff,
                            camb_neutrino_partition_t* out);
/** Look up the configuration name of a neutrino hierarchy.
 * @param hierarchy Mass ordering or explicit partition selection.
 * @return Static name, or NULL for an unknown hierarchy.
 */
const char* camb_neutrino_hierarchy_name(camb_neutrino_hierarchy_t hierarchy);

/** Comoving momentum in thermal units and its quadrature weight. */
typedef struct {
  real_t q;      /**< Comoving momentum in units of k_B T_nu0 / c. */
  real_t weight; /**< Perturbation weight. All nodes sum to unity. */
} camb_neutrino_node_t;

/** Size the CAMB neutrino momentum quadrature.
 * @param accuracy Neutrino momentum accuracy boost.
 * @return Number of nodes, or zero for invalid or unrepresentable accuracy.
 */
size_t camb_neutrino_count(real_t accuracy);

/** Construct the momentum quadrature selected by camb_neutrino_count.
 * @param accuracy Neutrino momentum accuracy boost.
 * @param nodes Caller-owned array for the momenta and weights.
 * @param capacity Allocated nodes, at least camb_neutrino_count(accuracy).
 * @return Zero on success, one on failure with the destination unchanged.
 */
int camb_neutrino_rule(real_t accuracy, camb_neutrino_node_t* nodes, size_t capacity);

/** Density, pressure and logarithmic density-ratio derivative relative to one massless species. */
typedef struct {
  real_t density, pressure;
  real_t density_log_a_derivative;
} camb_neutrino_thermal_t;

/** Evaluate density and pressure relative to one contemporaneous massless eigenstate.
 * This path omits the independent derivative fit for background quadratures.
 * @param am Nonnegative dimensionless mass a m c² / (k_B T_nu0).
 * @param density Output normalized density.
 * @param pressure Output normalized pressure.
 */
void camb_neutrino_density_pressure(real_t am, real_t* density, real_t* pressure);

/** Evaluate all three thermal moments of a decoupled massive species.
 * @param am Dimensionless mass a m c² / (k_B T_nu0).
 * @param out Caller-owned moments with the derivative taken with respect to ln a.
 * @return Zero on success, one for an invalid mass or output.
 */
int camb_neutrino_thermal(real_t am, camb_neutrino_thermal_t* out);

/** Invert CAMB's present-day density ratio, allowing for kinetic energy.
 * @param density Density relative to a massless species of the same degeneracy.
 * @return Present-day mass-to-temperature ratio, zero at or below the radiation floor.
 */
real_t camb_neutrino_mass_ratio(real_t density);

/** Leading moments of a neutrino momentum bin and the derivative of its quadrupole. */
typedef struct {
  real_t monopole, dipole, quadrupole, quadrupole_dot;
} camb_neutrino_multipoles_t;

/** Integrated density, momentum, pressure and anisotropic stress perturbations. */
typedef struct {
  real_t density, flux, pressure, shear, shear_dot;
} camb_neutrino_stress_t;

/** Integrate one eigenstate's stress relative to a massless species.
 * Unresolved nodes use the massless moments plus half the correction times (mass/q)².
 * @param nodes Ordered quadrature momenta and weights.
 * @param count Number of momentum nodes.
 * @param resolved Multipole sets at the first resolved_count nodes.
 * @param resolved_count Number of fully resolved momentum nodes.
 * @param massless Massless moments for unresolved nodes, otherwise optional.
 * @param correction Relativistic correction for unresolved nodes, otherwise optional.
 * @param mass Dimensionless mass m c² / (k_B T_nu0).
 * @param a Scale factor normalized to one today.
 * @param conformal_hubble Conformal Hubble rate in inverse Mpc.
 * @param out Stress moments and conformal-time derivatives.
 * @return Zero on success and nonzero on failure.
 */
int camb_neutrino_stress(const camb_neutrino_node_t* nodes, size_t count, const camb_neutrino_multipoles_t* resolved,
                         size_t resolved_count, const camb_neutrino_multipoles_t* massless,
                         const camb_neutrino_multipoles_t* correction, real_t mass, real_t a, real_t conformal_hubble,
                         camb_neutrino_stress_t* out);

/** Evaluate the scalar hierarchy at one resolved momentum node.
 * @param mode Wavenumber, curvature and hierarchy closure settings.
 * @param speed Physical speed q/E in units of c.
 * @param z Synchronous-gauge metric expansion.
 * @param shear Synchronous-gauge metric shear.
 * @param moments Multipoles from order zero, with fitted modes above the octupole when selected.
 * @param count Number of real variables, including two per complex mode.
 * @param derivatives Separate buffer for @p count conformal-time derivatives.
 * @return Zero on success and nonzero on failure.
 */
int camb_neutrino_rhs(const camb_hierarchy_mode_t* mode, real_t speed, real_t z, real_t shear, const real_t* moments,
                      size_t count, real_t* derivatives);

/** Evaluate CAMB's relativistic mass correction. The three arrays must be disjoint.
 * @param mode Wavenumber, curvature and hierarchy closure settings.
 * @param a Scale factor normalized to one today.
 * @param massless Massless hierarchy starting at the monopole.
 * @param correction Correction multipoles in the same order.
 * @param count Number of multipoles in each array.
 * @param derivatives Conformal-time derivatives of the correction.
 * @return Zero on success and nonzero on failure.
 */
int camb_neutrino_correction_rhs(const camb_hierarchy_mode_t* mode, real_t a, const real_t* massless,
                                 const real_t* correction, size_t count, real_t* derivatives);

/** Density, pressure, flux and shear variables after the massive fluid switch. */
typedef struct {
  real_t density, pressure, flux, shear;
} camb_neutrino_fluid_t;

/** Background and metric at a massive-neutrino fluid integration stage. */
typedef struct {
  real_t am, w;      /**< Scale factor times m/T today and the current pressure-to-density ratio. */
  real_t hubble;     /**< Conformal Hubble rate in inverse Mpc. */
  real_t z, shear;   /**< Synchronous expansion and shear. */
  real_t eta_k;      /**< Synchronous curvature multiplied by k, in inverse Mpc. */
  real_t omega_m;    /**< Matter fraction including all massive species. */
  real_t rate_limit; /**< Relaxation rate cap in Hubble units, zero while photons are evolved. */
} camb_neutrino_fluid_stage_t;

/** Normalize integrated stress moments at the transition to a massive fluid.
 * @param stress Integrated moments including any unresolved momentum bins.
 * @param density Positive background density relative to the massless limit.
 * @param fluid Fluid variables normalized to the evolving background density.
 * @return Zero on success, one on invalid input without modifying the output.
 */
int camb_neutrino_fluid_start(const camb_neutrino_stress_t* stress, real_t density, camb_neutrino_fluid_t* fluid);

/** Evolve density, pressure, flux and shear using CAMB's massive-neutrino closure.
 * @param mode Physical wavenumber and background spatial curvature.
 * @param fluid Current normalized perturbations.
 * @param stage Background and scalar metric at the requested time.
 * @param derivatives Conformal-time derivatives in inverse Mpc.
 * @return Zero on success, one on invalid input without modifying the output.
 */
int camb_neutrino_fluid_rhs(const camb_hierarchy_mode_t* mode, const camb_neutrino_fluid_t* fluid,
                            const camb_neutrino_fluid_stage_t* stage, camb_neutrino_fluid_t* derivatives);

#endif
