#ifndef CAMB_DARK_ENERGY_H
#define CAMB_DARK_ENERGY_H

#include <constants.h>
#include <stddef.h>
#include <stdio.h>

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
  real_t (*other_scaled)(const void* context, real_t a);
  const void* context;
} camb_dark_energy_background_t;

typedef struct {
  real_t f, m;
  real_t redshift, fraction; /* Negative redshift when no first peak exists. */
  size_t log_points, linear_points;
} camb_quintessence_summary_t;

typedef struct {
  real_t w_n;                /* Equation of state after the onset of oscillations. */
  real_t fraction, redshift; /* Early fraction at the critical redshift. */
  real_t angle;              /* Initial displacement in radians. */
} camb_axion_options_t;

typedef struct {
  camb_dark_energy_kind_t kind;
  real_t sound_speed2; /* Rest-frame c_s^2 in units of c^2 for a fluid. */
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
  struct {
    real_t w_n, exponent, transition_power, fraction_today;
    real_t index, frequency_mpc_inv;
  } axion;
  camb_quintessence_t* field;
  camb_quintessence_summary_t peak;
} camb_dark_energy_t;

typedef struct {
  real_t w, enthalpy, sound_speed2;
  /* d w / d ln a for a fluid. For an axion the state variable is (1+w)v,
   * so its equation instead uses d ln(1+w) / d ln a. */
  real_t derivative;
} camb_dark_energy_state_t;

/** Fit w(log a) and the normalized log(a^4 rho) spline of CAMB 1.6.6.
 * The input is copied. Use positive, increasing scale factors ending at
 * unity. Free the result with camb_dark_energy_table_free. */
camb_dark_energy_table_t* camb_dark_energy_table_create(const real_t* a, const real_t* w, size_t count);
/** Read two whitespace-separated columns, a and w. Caller owns the stream. */
camb_dark_energy_table_t* camb_dark_energy_table_read(FILE* stream);
void camb_dark_energy_table_free(camb_dark_energy_table_t* table);

/** Validate inputs and select a closure before building a background.
 * Use camb_dark_energy_init before evaluating an axion or scalar field.
 * Both require the other components of the background. */
int camb_dark_energy_select(const camb_dark_energy_options_t* options, real_t w0, real_t wa, camb_dark_energy_t* out);

/** Resolve the background. NULL options select automatic closure and unit
 * sound speed. Only axion and quintessence models need background densities.
 * Release the initialized model with camb_dark_energy_release. */
int camb_dark_energy_init(const camb_dark_energy_options_t* options, real_t w0, real_t wa,
                          const camb_dark_energy_background_t* background, camb_dark_energy_t* out);
void camb_dark_energy_release(camb_dark_energy_t* model);

/** Dimensionless a^4 rho_DE(a) divided by the nominal density today.
 * A quintessence field can retain a small residual energy at a = 1. */
real_t camb_dark_energy_density(const camb_dark_energy_t* model, real_t a);

/** Instantaneous pressure ratio and coefficients for physical k in Mpc^-1. */
camb_dark_energy_state_t camb_dark_energy_state(const camb_dark_energy_t* model, real_t a, real_t k);

/** Synchronous fluid equations for density contrast and velocity. With
 * CAMB_DE_AXION the second perturbation is the momentum (1+w)v.
 * Supply H = a'/a and metric expansion z. Derivatives are per Mpc. */
void camb_dark_energy_fluid_rhs(camb_dark_energy_kind_t kind, const camb_dark_energy_state_t* state, real_t hubble,
                                real_t k, real_t z, real_t delta, real_t velocity, real_t* delta_dot,
                                real_t* velocity_dot);

const char* camb_dark_energy_name(camb_dark_energy_kind_t kind);

#endif
