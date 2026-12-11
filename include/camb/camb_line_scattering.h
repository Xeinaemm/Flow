#ifndef CAMB_LINE_SCATTERING_H
#define CAMB_LINE_SCATTERING_H

#include <camb/camb_gas.h>
#include <camb/camb_scalar_hierarchy.h>

/** Local scalar drivers for the hydrogen radiation hierarchy. */
typedef struct {
  real_t eta, hubble, opacity; /**< Conformal time in Mpc and rates in inverse Mpc. */
  real_t delta_tm, delta_xe;
  const camb_gas_point_t* gas;
  const camb_scalar_metric_t* metric;
  const real_t* photon; /**< Incident intensity multipoles, or reconstructed streaming moments. */
} camb_line_mode_t;

/** Evolve line intensity and polarization during a scalar Runge-Kutta stage.
 * @param state Active hierarchy layout and line window.
 * @param mode Scalar perturbations and gas at the stage.
 * @param y Current scalar state, including the line hierarchy.
 * @param dy Destination for derivatives of the line hierarchy.
 * @return Zero for valid derivatives or nonzero on invalid data.
 */
int camb_line_scattering_rhs(const camb_scalar_state_t* state, const camb_line_mode_t* mode, const real_t* y,
                             real_t* dy);

/** Form the rescattered brightness source and replace the E field with line polarization.
 * @param state Scalar layout with one observing band.
 * @param y Evolved scalar and line multipoles.
 * @param dy Conformal-time derivatives in state order.
 * @param sample Scalar source sample at the requested time.
 * @return Zero for finite sources, nonzero on invalid input.
 */
int camb_line_scattering_output(const camb_scalar_state_t* state, const real_t* y, const real_t* dy,
                                camb_time_sample_t* sample);

#endif
