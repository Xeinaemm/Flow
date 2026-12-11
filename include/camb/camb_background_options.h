#ifndef CAMB_BACKGROUND_OPTIONS_H
#define CAMB_BACKGROUND_OPTIONS_H

#include <helpers/real.h>
#include <stddef.h>

/** Completion redshift, smoothing width and power of the exponential ionization profile. */
typedef struct {
  real_t completion_redshift;
  real_t smoothing_width;
  real_t power;
} camb_exp_reionization_t;

/** Redshift, width and upper cutoff for the second helium ionization step. */
typedef struct {
  real_t redshift, width, start_redshift;
} camb_helium_reionization_t;

/** Scalar potential, initial field angle, integration grid and optional peak target. */
typedef struct {
  real_t n, f, m;                /**< Potential exponent, decay constant and mass in reduced Planck units. */
  real_t angle, lambda_fraction; /**< Initial phi/f and constant fraction of present dark energy. */
  real_t redshift, fraction;     /**< Peak redshift and fraction. Both zero select fixed f,m. */
  real_t initial_a, tolerance;   /**< Start of the field solve and DVERK tolerance. */
  size_t points, steps_per_oscillation;
} camb_quintessence_options_t;

#endif
