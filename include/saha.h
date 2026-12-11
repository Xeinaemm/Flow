#ifndef SAHA_H
#define SAHA_H

#include <kernel_api.h>

typedef struct {
  double xe; /* Free electrons per hydrogen nucleus. */
  double h_i, h_ii; /* Fractions of hydrogen nuclei. */
  double he_i, he_ii, he_iii; /* Fractions of helium nuclei. */
} saha_state_t;

typedef struct {
  double hydrogen, helium_first, helium_second, helium_abundance;
} saha_ratios_t;

/*
 * Ground-state Saha equilibrium in a dilute, nonrelativistic H/He gas.
 * Supply a positive common temperature in K and physical H nuclei/m^3.
 * Y is the helium mass fraction in [0, 1), with m_He/m_H approximated by 4.
 * At Y = 0 the helium fractions describe an infinitesimal test population.
 * Return 0 on success. On failure the caller-owned output is untouched.
 */
EXPORT_API int saha_equilibrium(double temperature_k,
				double hydrogen_density_m3,
				double helium_mass_fraction, saha_state_t *out);

#endif
