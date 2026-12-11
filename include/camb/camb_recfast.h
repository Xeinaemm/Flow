#ifndef CAMB_RECFAST_H
#define CAMB_RECFAST_H

#include <helpers/real.h>
#include <late_model.h>

/* RECFAST_Heswitch from CAMB. Triplet-only refers to which channel
 * receives the neutral-hydrogen continuum escape correction. */
typedef enum {
  CAMB_HE_PEEBLES,
  CAMB_HE_SINGLET,
  CAMB_HE_SINGLET_CONTINUUM,
  CAMB_HE_TRIPLET,
  CAMB_HE_TRIPLET_CONTINUUM,
  CAMB_HE_BOTH_SINGLET_CONTINUUM,
  CAMB_HE_BOTH_CONTINUUM
} camb_recfast_helium_t;

typedef struct {
  int hydrogen_correction; /* RECFAST_Hswitch. */
  camb_recfast_helium_t helium_switch;
  real_t hydrogen_fudge;                    /* INI convention, before the Hswitch offset. */
  real_t helium_fudge;                      /* Singlet hydrogen continuum exponent. */
  real_t amplitude[2], center[2], width[2]; /* Gaussian fits in log(T/T0). */
} camb_recfast_options_t;

/** RECFAST 1.5.2 defaults as interpreted by the CAMB INI reader. */
camb_recfast_options_t camb_recfast_defaults(void);
/** Nonzero for finite rates, positive widths and supported switches. */
int camb_recfast_options_valid(const camb_recfast_options_t* options);

typedef struct {
  real_t z_star, z_drag; /* Unit Thomson and baryon drag depths. */
  real_t k_d_mpc_inv;    /* Photon diffusion wavenumber at z_star. */
} camb_recfast_epochs_t;

typedef struct camb_recfast_opacity camb_recfast_opacity_t;

/** Keep the original electron and temperature splines for later interpolation
 * on CAMB's log-time grid. On success the caller owns *opacity and releases it
 * with camb_recfast_opacity_free. Other arguments match camb_recfast_calculate.
 */
int camb_recfast_with_opacity(const late_model_t* model, real_t helium_y, const camb_recfast_options_t* options,
                              const real_t* a, size_t count, const late_point_t* background, thermo_point_t* out,
                              camb_recfast_epochs_t* epochs, camb_recfast_opacity_t** opacity);

/** Free electrons per hydrogen nucleus and baryon temperature in K before
 * reionization. Interpolate directly on RECFAST's redshift axis for 0 < a <= 1.
 */
int camb_recfast_gas_at(const camb_recfast_opacity_t* profile, real_t a, real_t* xe, real_t* temperature_k);

/** Thomson opacity in inverse Mpc before reionization, at 0 < a <= 1. */
real_t camb_recfast_opacity_at(const camb_recfast_opacity_t* opacity, real_t a);
void camb_recfast_opacity_free(camb_recfast_opacity_t* opacity);

/** Compute pre-reionization thermodynamics on ascending scale factors
 * ending at a = 1. NULL options select CAMB 1.6.6 RECFAST 1.5.2 defaults.
 * The optional background supplies conformal times on this axis.
 * Caller owns count output records and discards them on failure. */
int camb_recfast_calculate(const late_model_t* model, real_t helium_y, const camb_recfast_options_t* options,
                           const real_t* a, size_t count, const late_point_t* background, thermo_point_t* out,
                           camb_recfast_epochs_t* epochs);

/** Same history without evaluating optional decoupling and diffusion scales. */
int camb_recfast_history(const late_model_t* model, real_t helium_y, const camb_recfast_options_t* options,
                         const real_t* a, size_t count, const late_point_t* background, thermo_point_t* out);

#endif
