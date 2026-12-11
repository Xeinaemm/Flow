#ifndef FLOW_TEST_CAMB_REFERENCE_H
#define FLOW_TEST_CAMB_REFERENCE_H

#include <cmb/cmb.h>

/* Keep the reference inputs independent of the CLI defaults. Some module
 * tests turn off reionization or neutrino mass to isolate a single effect. */
static inline cmb_cosmology_t camb_reference_cosmology(real_t optical_depth,
						       real_t neutrino_sum_ev)
{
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
  };
}

#endif
