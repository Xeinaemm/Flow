#ifndef SAHA_H
#define SAHA_H

#include <constants.h>
#include <helpers/real.h>

/** Equilibrium free electrons per hydrogen nucleus and hydrogen and helium ion fractions. */
typedef struct {
  real_t xe;                  /**< Free electrons per hydrogen nucleus. */
  real_t h_i, h_ii;           /**< Fractions of hydrogen nuclei. */
  real_t he_i, he_ii, he_iii; /**< Fractions of helium nuclei. */
} saha_state_t;

/** Equilibrium ratios for the hydrogen and two helium ionizations and the helium number abundance. */
typedef struct {
  real_t hydrogen, helium_first, helium_second, helium_abundance;
} saha_ratios_t;

/** Ground-state Saha equilibrium in a dilute, nonrelativistic H/He gas.
 * Supply a positive common temperature in K and physical H nuclei/m^3.
 * Y is the helium mass fraction in [0, 1), using mean hydrogen and helium-4
 * masses. At Y = 0 the helium fractions describe an infinitesimal test
 * population. Return 0 on success. On failure the caller-owned output is
 * untouched.
 * @param temperature_k Positive common gas temperature in K.
 * @param hydrogen_density_m3 Positive physical hydrogen nuclei number density in m^-3.
 * @param helium_mass_fraction Helium mass fraction in [0, 1), using mean hydrogen and helium-4 masses.
 * @param out Caller-owned equilibrium state output.
 * @return 0 on success, 1 on invalid input or NULL out.
 */
int saha_equilibrium(real_t temperature_k, real_t hydrogen_density_m3, real_t helium_mass_fraction, saha_state_t* out);

#endif
