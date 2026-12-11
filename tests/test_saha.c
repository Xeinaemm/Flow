#include "test_cases.h"
#include <constants.h>
#include <float.h>
#include <math.h>
#include <saha.h>
#include <stdio.h>

#define CHECK(condition)                                                       \
  do {                                                                         \
    if (!(condition)) {                                                        \
      fprintf(stderr, "Saha test failed at %d: %s\n", __LINE__, #condition);   \
      return 1;                                                                \
    }                                                                          \
  } while (0)

static int relative_match(double actual, double expected)
{
  return fabs(actual / expected - 1.) < 3e-13;
}

static double saha_ratio(double temperature, double n_e, double ion_mass,
			 double ionization_ev, double statistical_weight)
{
  const accepted_constants_t *accepted = &accepted_constants;
  double electron = accepted->atomic.electron_mass_kg;
  double reduced_mass = electron * ion_mass / (electron + ion_mass);
  double thermal_energy = accepted->late.boltzmann_j_k * temperature;
  double planck = 2. * pi * accepted->late.hbar_j_s;
  double phase = 2. * pi * reduced_mass * thermal_energy / (planck * planck);

  return statistical_weight * phase * sqrt(phase) *
	 exp(-ionization_ev * accepted->late.electronvolt_j / thermal_energy) /
	 n_e;
}

static int ion_balance(void)
{
  const double y = .245;
  const double helium = y / (4. * (1. - y));
  const accepted_constants_t *accepted = &accepted_constants;
  const double proton = accepted->late.proton_mass_kg;
  const struct {
    double temperature, n_h;
  } fixture[] = {
      {3818.4255, 5.2e8},
      {6816.4755, 3.0e9},
      {16355.7255, 4.1e10},
  };
  saha_state_t state;
  double expected_charge;

  for (size_t i = 0; i < sizeof fixture / sizeof fixture[0]; ++i) {
    double temperature = fixture[i].temperature;
    double n_e;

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
    CHECK(fabs(state.h_i + state.h_ii - 1.) < 8. * DBL_EPSILON);
    CHECK(fabs(state.he_i + state.he_ii + state.he_iii - 1.) <
	  8. * DBL_EPSILON);
    expected_charge = state.h_ii + helium * (state.he_ii + 2. * state.he_iii);
    CHECK(fabs(state.xe - expected_charge) < 8. * DBL_EPSILON);
  }

  return 0;
}

static int limits(void)
{
  const double y = .245, helium = y / (4. * (1. - y));
  saha_state_t state, dilute, dense;
  CHECK(!saha_equilibrium(3818.4255, 1e5, y, &dilute));
  CHECK(!saha_equilibrium(3818.4255, 1e12, y, &dense));
  CHECK(dilute.xe > dense.xe);
  CHECK(!saha_equilibrium(3818.4255, 1e9, 0., &state));
  CHECK(state.xe == state.h_ii);
  CHECK(!saha_equilibrium(2.7255, 0.2, y, &state));
  CHECK(state.xe == 0. && state.h_i == 1. && state.he_i == 1.);
  CHECK(!saha_equilibrium(1e6, 1e9, y, &state));
  CHECK(fabs(state.xe - (1. + 2. * helium)) < 8. * DBL_EPSILON);
  return 0;
}
static int invalid_inputs(void)
{
  const double y = .245;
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
