#ifndef CAMB_LINE_HISTORY_H
#define CAMB_LINE_HISTORY_H

#include <camb/camb_21cm.h>

/** Residual gas and line background shared across observing bands at one time. */
typedef struct {
  camb_gas_point_t gas;
  camb_21cm_background_t line;
  real_t hubble;          /**< Conformal Hubble rate in inverse Mpc. */
  real_t brightness_rate; /**< Conformal derivative of brightness divided by a, in mK per Mpc. */
} camb_line_epoch_t;

/** Sample the RECFAST spin-temperature spline and line brightness.
 * @param history Flat scalar history with the thermal log-time mesh and RECFAST spin spline.
 * @param time Increasing conformal times in Mpc.
 * @param count Number of source times.
 * @param velocity Nonzero to compute the brightness derivative needed by the velocity window.
 * @param epochs Caller-owned array of count entries.
 * @return Zero for valid gas and line samples, nonzero on invalid data or allocation failure.
 */
int camb_line_history(const cmb_history_t* history, const real_t* time, size_t count, int velocity,
                      camb_line_epoch_t* epochs);

#endif
