#include "test_cases.h"
#include <constants.h>
#include <flow_real.h>
#include <saha.h>
#include <stdio.h>

/* CAMB 1.6.6 neutral atom masses for converting a mass fraction. */
static const real_t atomic_mass_ratio =
    REAL_C(3.97142588351283928117951092720672811197586);

#define CHECK(condition)                                                       \
  do {                                                                         \
    if (!(condition)) {                                                        \
      fprintf(stderr, "Saha test failed at %d: %s\n", __LINE__, #condition);   \
      return 1;                                                                \
    }                                                                          \
  } while (0)

static int relative_match(real_t actual, real_t expected)
{
  return real_fabs(actual / expected - 1.) < REAL_C(3e-13);
}

static real_t saha_ratio(real_t temperature, real_t n_e, real_t ion_mass,
			 real_t ionization_ev, real_t statistical_weight)
{
  const accepted_constants_t *accepted = &accepted_constants;
  real_t electron = accepted->atomic.electron_mass_kg;
  real_t reduced_mass = electron * ion_mass / (electron + ion_mass);
  real_t thermal_energy = accepted->late.boltzmann_j_k * temperature;
  real_t planck = 2. * pi * accepted->late.hbar_j_s;
  real_t phase = 2. * pi * reduced_mass * thermal_energy / (planck * planck);

  return statistical_weight * phase * real_sqrt(phase) *
	 real_exp(-ionization_ev * accepted->late.electronvolt_j /
		  thermal_energy) /
	 n_e;
}

static int ion_balance(void)
{
  const real_t y = REAL_C(.245);
  const real_t helium = y / (atomic_mass_ratio * (1. - y));
  const accepted_constants_t *accepted = &accepted_constants;
  const real_t proton = accepted->late.proton_mass_kg;
  const struct {
    real_t temperature, n_h;
  } fixture[] = {
      {REAL_C(3818.4255), 5.2e8},
      {REAL_C(6816.4755), 3.0e9},
      {REAL_C(16355.7255), 4.1e10},
  };
  saha_state_t state;
  real_t expected_charge;

  for (size_t i = 0; i < sizeof fixture / sizeof fixture[0]; ++i) {
    real_t temperature = fixture[i].temperature;
    real_t n_e;

    CHECK(!saha_equilibrium(temperature, fixture[i].n_h, y, &state));
    n_e = fixture[i].n_h * state.xe;
    CHECK(relative_match(state.h_ii / state.h_i,
			 saha_ratio(temperature, n_e, proton,
				    accepted->atomic.hydrogen_ev, 1.)));
    CHECK(relative_match(state.he_ii / state.he_i,
			 saha_ratio(temperature, n_e, 4. * proton,
				    accepted->atomic.helium_first_ev, 4.)));
    CHECK(relative_match(state.he_iii / state.he_ii,
			 saha_ratio(temperature, n_e, 4. * proton,
				    accepted->atomic.helium_second_ev, 1.)));
    CHECK(state.h_i >= 0. && state.h_ii >= 0.);
    CHECK(state.he_i >= 0. && state.he_ii >= 0. && state.he_iii >= 0.);
    CHECK(real_fabs(state.h_i + state.h_ii - 1.) < 8. * REAL_EPSILON);
    CHECK(real_fabs(state.he_i + state.he_ii + state.he_iii - 1.) <
	  8. * REAL_EPSILON);
    expected_charge = state.h_ii + helium * (state.he_ii + 2. * state.he_iii);
    CHECK(real_fabs(state.xe - expected_charge) < 8. * REAL_EPSILON);
  }

  return 0;
}

static int limits(void)
{
  const real_t y = REAL_C(.245), helium = y / (atomic_mass_ratio * (1. - y));
  saha_state_t state, dilute, dense;
  CHECK(!saha_equilibrium(REAL_C(3818.4255), 1e5, y, &dilute));
  CHECK(!saha_equilibrium(REAL_C(3818.4255), 1e12, y, &dense));
  CHECK(dilute.xe > dense.xe);
  CHECK(!saha_equilibrium(REAL_C(3818.4255), 1e9, 0., &state));
  CHECK(state.xe == state.h_ii);
  CHECK(!saha_equilibrium(REAL_C(2.7255), REAL_C(0.2), y, &state));
  CHECK(state.xe == 0. && state.h_i == 1. && state.he_i == 1.);
  CHECK(!saha_equilibrium(1e6, 1e9, y, &state));
  /* At finite density the residual neutral and singly ionized fractions
   * are resolved in binary128. Check the physical deficit explicitly. */
  const real_t saturated = 1. + 2. * helium;
  real_t deficit = state.h_i + helium * (2. * state.he_i + state.he_ii);
  CHECK(real_fabs(state.xe + deficit - saturated) < 8. * REAL_EPSILON);
  const real_t dilute_density = REAL_C(1e-10);
  CHECK(!saha_equilibrium(1e6, dilute_density, y, &state));
  CHECK(real_fabs(state.xe - saturated) < 8. * REAL_EPSILON);
  return 0;
}
static int invalid_inputs(void)
{
  const real_t y = REAL_C(.245);
  saha_state_t state;
  state.xe = 37.;
  CHECK(saha_equilibrium(0., 1e9, y, &state));
  CHECK(saha_equilibrium(6000., 0., y, &state));
  CHECK(saha_equilibrium(6000., 1e9, 1., &state));
  CHECK(saha_equilibrium(NAN, 1e9, y, &state));
  CHECK(saha_equilibrium(6000., 1e9, y, NULL));
  CHECK(state.xe == 37.);
  return 0;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(ion_balance),
      TEST_CASE(limits),
      TEST_CASE(invalid_inputs),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
