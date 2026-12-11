#ifndef TEST_CAMB_REFERENCE_H
#define TEST_CAMB_REFERENCE_H

#include <cmb/cmb.h>

/** Explicit rates inherited from tests/reference/camb.ini and camb_matter.ini.
 * CAMB's current defaults differ from these retained test inputs. */
static const camb_recfast_options_t camb_reference_recfast = {
    .redshift_samples = CAMB_RECFAST_SAMPLES,
    .hydrogen_correction = 1,
    .helium_rate_correction = 1,
    .helium_switch = CAMB_HE_BOTH_CONTINUUM,
    .hydrogen_fudge = REAL_C(1.14),
    .helium_fudge = REAL_C(.86),
    .amplitude = {REAL_C(-.14), REAL_C(.079)},
    .center = {REAL_C(7.28), REAL_C(6.73)},
    .width = {REAL_C(.18), REAL_C(.33)},
};

/** Match the last retained output time to the independently integrated present day.
 * Only the final timestamp can differ by the conformal age quadrature error.
 * @param eta Saved present-day time, updated to the solver endpoint on success.
 * @param today Integrated conformal age in Mpc.
 * @return Zero for matching ages and one for incompatible time grids.
 */
static inline int camb_reference_present(real_t* eta, real_t today) {
  const real_t age_tolerance = REAL_C(1.e-9);
  if (!(today > 0.) || !(real_fabs(*eta / today - 1.) <= age_tolerance)) return 1;
  *eta = today;
  return 0;
}

/** Keep the reference inputs independent of the CLI defaults. Some module
 * tests turn off reionization or neutrino mass to isolate a single effect.
 * @param optical_depth Thomson optical depth for the test.
 * @param neutrino_sum_ev Active neutrino mass sum in eV.
 * @return Reference cosmology with unit accuracy boost.
 */
static inline cmb_cosmology_t camb_reference_cosmology(real_t optical_depth, real_t neutrino_sum_ev) {
  return (cmb_cosmology_t){
      .hubble = REAL_C(67.4),
      .omega_b = REAL_C(.0224),
      .omega_c = REAL_C(.12),
      .tau = optical_depth,
      .sum_mnu = neutrino_sum_ev,
      .neff = REAL_C(3.046),
      .helium_y = REAL_C(.245),
      .temperature = REAL_C(2.7255),
      .accuracy = 1.,
      .recfast = &camb_reference_recfast,
  };
}

#endif
