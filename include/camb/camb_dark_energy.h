#ifndef CAMB_DARK_ENERGY_H
#define CAMB_DARK_ENERGY_H

#include <camb/camb_background_options.h>
#include <constants.h>
#include <stddef.h>
#include <stdio.h>

/** Dark energy perturbation closure or scalar field prescription. */
typedef enum {
  CAMB_DE_AUTO, /* Fluid unless the equation of state requires PPF. */
  CAMB_DE_FLUID,
  CAMB_DE_PPF,
  CAMB_DE_AXION,
  CAMB_DE_QUINTESSENCE,
  CAMB_DE_LAMBDA /* Resolved cosmological constant. */
} camb_dark_energy_kind_t;

typedef struct camb_dark_energy_table camb_dark_energy_table_t;
typedef struct camb_quintessence camb_quintessence_t;

/** Densities in critical units at h = 1. other_scaled returns a^4 times
 * everything except dark energy, including curvature and massive neutrinos.
 * The callback and context are only borrowed during initialization. */
typedef struct {
  real_t omega_de, omega_gamma;
  /** Evaluate the background contribution excluding dark energy.
   * @param context Borrowed background data.
   * @param a Requested scale factor.
   * @return Density scaled by a⁴ in critical units at h = 1, including curvature.
   */
  real_t (*other_scaled)(const void* context, real_t a);
  const void* context;
} camb_dark_energy_background_t;

/** Final potential parameters, first peak and sizes of the two field integration grids. */
typedef struct {
  real_t f, m;
  real_t redshift, fraction; /**< Negative redshift when no first peak exists. */
  size_t log_points, linear_points;
} camb_quintessence_summary_t;

/** Late equation of state, transition fraction and redshift and initial axion angle. */
typedef struct {
  real_t w_n;                /**< Equation of state after the onset of oscillations. */
  real_t fraction, redshift; /**< Early fraction at the critical redshift. */
  real_t angle;              /**< Initial displacement in radians. */
} camb_axion_options_t;

/** Closure, sound speed and optional tabulated or field parameters for dark energy. */
typedef struct {
  camb_dark_energy_kind_t kind;
  real_t sound_speed2; /**< Rest-frame c_s^2 in units of c^2 for a fluid. */
  const camb_dark_energy_table_t* table;
  camb_axion_options_t axion;
  camb_quintessence_options_t quintessence;
} camb_dark_energy_options_t;

/** Expansion and perturbations share this resolved model. The table, if
 * present, is borrowed for the lifetime of the background and history. */
typedef struct {
  camb_dark_energy_kind_t kind;
  const camb_dark_energy_table_t* table;
  real_t w0, wa, sound_speed2;
  real_t table_step_mpc; /**< Conformal step bound from the curvature of a tabulated w(log a). */
  struct {
    real_t w_n, exponent, transition_power, fraction_today;
    real_t index, frequency_mpc_inv;
  } axion;
  camb_quintessence_t* field;
  camb_quintessence_summary_t peak;
} camb_dark_energy_t;

/** Pressure ratio, enthalpy factor, sound speed squared and equation-of-state derivative. */
typedef struct {
  real_t w, enthalpy, sound_speed2;
  /* d w / d ln a for a fluid. For an axion the state variable is (1+w)v,
   * so its equation instead uses d ln(1+w) / d ln a. */
  real_t derivative;
} camb_dark_energy_state_t;

/** Copy the equation of state and fit CAMB splines for w and log(a⁴ rho) versus log a.
 * @param a Positive increasing scale factors ending at one.
 * @param w Pressure-to-density ratios at the same nodes.
 * @param count Number of nodes, at least two.
 * @return Owned table to release with camb_dark_energy_table_free, or NULL on failure.
 */
camb_dark_energy_table_t* camb_dark_energy_table_create(const real_t* a, const real_t* w, size_t count);
/** Read two whitespace-separated columns of scale factor and equation of state.
 * @param stream Readable stream that remains open and owned by the caller.
 * @return Owned table to release with camb_dark_energy_table_free, or NULL on failure.
 */
camb_dark_energy_table_t* camb_dark_energy_table_read(FILE* stream);
/** Free a tabulated equation of state and its splines.
 * @param table Owned table, or NULL.
 */
void camb_dark_energy_table_free(camb_dark_energy_table_t* table);

/** Validate inputs and choose the perturbation closure.
 * Axion and scalar field backgrounds still require camb_dark_energy_init.
 * @param options Closure and sound speed, or NULL for automatic selection and unit sound speed.
 * @param w0 Present dark energy equation of state.
 * @param wa Coefficient of 1 − a in the dark energy equation of state.
 * @param out Selected model with any supplied equation-of-state table borrowed.
 * @return Zero on success and nonzero on failure.
 */
int camb_dark_energy_select(const camb_dark_energy_options_t* options, real_t w0, real_t wa, camb_dark_energy_t* out);

/** Resolve the dark energy background. Release the result with camb_dark_energy_release.
 * @param options Closure and sound speed, or NULL for automatic selection and unit sound speed.
 * @param w0 Present dark energy equation of state.
 * @param wa Coefficient of 1 − a in the dark energy equation of state.
 * @param background Other background densities, required for axions and quintessence.
 * @param out Initialized model. Keep any supplied table alive for its lifetime.
 * @return Zero on success and nonzero on failure.
 */
int camb_dark_energy_init(const camb_dark_energy_options_t* options, real_t w0, real_t wa,
                          const camb_dark_energy_background_t* background, camb_dark_energy_t* out);
/** Release the model's field history while leaving any borrowed table with the caller.
 * @param model Initialized model to clear, or NULL.
 */
void camb_dark_energy_release(camb_dark_energy_t* model);

/** Evaluate the scaled background density. Quintessence can retain residual energy today.
 * @param model Initialized dark energy model.
 * @param a Scale factor in [0, 1].
 * @return a⁴ rho_DE(a) divided by the nominal density today, or NaN on invalid input.
 */
real_t camb_dark_energy_density(const camb_dark_energy_t* model, real_t a);

/** Evaluate the pressure ratio and perturbation coefficients for a physical mode.
 * @param model Initialized dark energy model.
 * @param a Scale factor in (0, 1].
 * @param k Nonnegative wavenumber in inverse Mpc.
 * @return Instantaneous state with NaN fields on invalid input.
 */
camb_dark_energy_state_t camb_dark_energy_state(const camb_dark_energy_t* model, real_t a, real_t k);

/** Evaluate the synchronous-gauge fluid equations.
 * @param kind Fluid or effective axion prescription.
 * @param state Instantaneous background and sound speed.
 * @param hubble Conformal Hubble rate in inverse Mpc.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param z Synchronous-gauge metric expansion.
 * @param delta Dark energy density contrast.
 * @param velocity Velocity v, or momentum (1 + w)v for axions.
 * @param delta_dot Conformal-time derivative of the contrast in inverse Mpc.
 * @param velocity_dot Conformal-time derivative of the velocity or momentum in inverse Mpc.
 */
void camb_dark_energy_fluid_rhs(camb_dark_energy_kind_t kind, const camb_dark_energy_state_t* state, real_t hubble,
                                real_t k, real_t z, real_t delta, real_t velocity, real_t* delta_dot,
                                real_t* velocity_dot);

/** Look up the configuration name of a dark energy prescription.
 * @param kind Dark energy prescription.
 * @return Static name, or the string "unknown" for an unrecognized value.
 */
const char* camb_dark_energy_name(camb_dark_energy_kind_t kind);

#endif
