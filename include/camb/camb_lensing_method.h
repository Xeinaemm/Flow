#ifndef CAMB_LENSING_METHOD_H
#define CAMB_LENSING_METHOD_H

/** Scalar lensing prescriptions. Zero-initialized C settings use CAMB's default curved sky. */
typedef enum {
  CAMB_LENS_DEFAULT = 0,
  CAMB_LENS_CURVED_SKY = 1,
  CAMB_LENS_FLAT_SKY = 2,
  CAMB_LENS_HARMONIC = 3
} camb_lensing_method_t;

/** Identify both spellings of the default curved-sky prescription.
 * @param method Selected lensing algorithm.
 * @return Nonzero for the curved-sky correlation method, zero otherwise.
 */
static inline int camb_lensing_curved(camb_lensing_method_t method) {
  return method == CAMB_LENS_DEFAULT || method == CAMB_LENS_CURVED_SKY;
}

/** Report the lensing prescription in command-line spelling.
 * @param method Selected lensing algorithm.
 * @return Static method name, or NULL for an unknown selection.
 */
const char* camb_lensing_method_name(camb_lensing_method_t method);

/** Determine how much high-order support to reserve when locating CAMB's last lensed sample.
 * @param method Selected lensing algorithm.
 * @return Number of multipoles to reserve, or zero for an unknown method.
 */
int camb_lensing_margin(camb_lensing_method_t method);

#endif
