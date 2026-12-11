/* Scalar hierarchy closure from CAMB equations.f90 and equations_scalar_nu.f90.
 * Copyright Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_hierarchy.h>
#include <constants.h>
#include <equations.h>

/** Pole and residue of one complex mode driven by the octupole. */
struct streaming_mode {
  real_t damping, frequency, drive_real, drive_imaginary;
};

camb_hierarchy_tails_t camb_hierarchy_tails(real_t q, real_t curvature, real_t boost, int early_output) {
  if (!(boost > 0.) || !real_isfinite(boost) || !real_isfinite(q) || !real_isfinite(curvature) ||
      (curvature != 0. && q <= CAMB_HIERARCHY_TAIL_RADIUS * boost * real_sqrt(real_fabs(curvature))))
    return (camb_hierarchy_tails_t){0};
  real_t extra = real_round(CAMB_HIERARCHY_TAIL_PER_OCTAVE * real_log(boost) / MATH_LN_TWO);
  return (camb_hierarchy_tails_t){
      .temperature = (unsigned)real_fmin(CAMB_HIERARCHY_TAIL_T_MAX,
                                         real_fmax(CAMB_HIERARCHY_TAIL_MIN, CAMB_HIERARCHY_TAIL_T + extra)),
      .polarization = (unsigned)real_fmin(CAMB_HIERARCHY_TAIL_E_MAX,
                                          real_fmax(CAMB_HIERARCHY_TAIL_MIN, CAMB_HIERARCHY_TAIL_E + extra)),
      .neutrino = early_output
                      ? CAMB_HIERARCHY_TAIL_T_MAX
                      : (unsigned)real_fmin(CAMB_HIERARCHY_TAIL_T_MAX,
                                            real_fmax(CAMB_HIERARCHY_TAIL_MIN, CAMB_HIERARCHY_TAIL_NU + extra)),
  };
}

int camb_hierarchy_tail(unsigned modes, int electric, real_t kv, real_t curvature, real_t opacity, const real_t* y,
                        size_t count, real_t* dot) {
  static const struct streaming_mode intensity[] = CAMB_HIERARCHY_TEMPERATURE_MODES;
  static const struct streaming_mode polarization[] = CAMB_HIERARCHY_POLARIZATION_MODES;
  if (modes < CAMB_HIERARCHY_TAIL_MIN || modes > (electric ? CAMB_HIERARCHY_TAIL_E_MAX : CAMB_HIERARCHY_TAIL_T_MAX) ||
      !y || !dot || count < 2 + 2 * modes)
    return 1;

  /* Group sizes 2, 3, ... omit the single-mode fit from the triangular sum. */
  const struct streaming_mode* fit = (electric ? polarization : intensity) + modes * (modes - 1) / 2 - 1;
  real_t fourth = 0., driving = kv * y[1];
  for (unsigned j = 0; j < modes; ++j) {
    size_t i = 2 + 2 * j;
    real_t damping = kv * fit[j].damping - opacity;
    real_t frequency = kv * fit[j].frequency;
    fourth += y[i];
    dot[i] = damping * y[i] - frequency * y[i + 1] + fit[j].drive_real * driving;
    dot[i + 1] = damping * y[i + 1] + frequency * y[i] + fit[j].drive_imaginary * driving;
  }
  /* The upward coupling at ell=3 is 3/7 for E, 4/7 otherwise. */
  const real_t upper = electric ? 3. : 4.;
  dot[1] = kv / 7. * (3. * y[0] - upper * equation_scalar_curvature_factor(curvature, 3.) * fourth) - opacity * y[1];
  return 0;
}
