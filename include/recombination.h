#ifndef RECOMBINATION_H
#define RECOMBINATION_H

#include <helpers/real.h>
#include <late_background.h>
#include <late_model.h>

/** Evaluate a primordial history on an increasing scale-factor grid ending
 * at one. Y is the helium mass fraction in [0, 0.5]. The early branch is
 * Saha equilibrium. After handoff, evolve the H and He I effective-atom
 * rates with Compton exchange and adiabatic cooling.
 *
 * Caller owns the buffers and must discard out on failure. rtol controls
 * local rate integration. The opacity quadrature uses the supplied grid
 * and its own interpolation. The call fails if the model's Saha
 * initialization criteria or its integration error control cannot be met.
 * @param c Cosmological parameters.
 * @param helium_y Helium mass fraction in [0, 0.5].
 * @param a Strictly increasing scale-factor grid ending at 1.
 * @param count Number of nodes in a and out.
 * @param rtol Local rate-integration relative tolerance.
 * @param out Caller-owned thermodynamics output of length count.
 * @return 0 on success, 1 on failure.
 */
int recombination(const late_cosmology_t* c, real_t helium_y, const real_t* a, size_t count, real_t rtol,
                  thermo_point_t* out);

/** Ionized fractions relative to all nuclei of each element. */
typedef struct {
  real_t h_ii;          /**< Fraction of hydrogen nuclei. */
  real_t he_ii, he_iii; /**< Fractions of helium nuclei. */
} recombination_species_t;

/** Expansion, present number densities and atomic coefficients for the effective-atom equations. */
typedef struct {
  late_model_t expansion;
  real_t n_h0, helium;
  real_t alpha_wavelength_m, ionization_k, electron_phase;
  real_t helium_phase, helium_ionization_k;
  int evolve_helium;
} recombination_model_t;

/** Integrated H II and He II fractions and the matter-to-radiation temperature ratio. */
typedef struct {
  real_t proton, helium_ion, theta; /**< H II, He II, T_m/T_gamma. */
} recombination_state_t;

/** Escape, continuum opacity and photoionization terms of one helium transition. */
typedef struct {
  real_t sobolev, continuum, boltzmann;
  real_t photoionization, ground_photoionization;
} helium_line_rates_t;

/** Temperature-dependent hydrogen, helium and Compton rates at one integration stage. */
typedef struct {
  real_t temperature, compton, density_over_hubble;
  real_t escape_density, photoionization, ground_photoionization;
  helium_line_rates_t helium[2];
} recombination_rates_t;

/** Same history with an optional count-element ionic-population output.
 * At zero helium abundance both helium fractions are zero.
 * @param c Cosmological parameters.
 * @param helium_y Helium mass fraction in [0, 0.5].
 * @param a Strictly increasing scale-factor grid ending at 1.
 * @param count Number of nodes in a and output arrays.
 * @param rtol Local rate-integration relative tolerance.
 * @param out Caller-owned thermodynamics output of length count.
 * @param species Optional caller-owned ionic-population output of length count, or NULL.
 * @return 0 on success, 1 on failure.
 */
int recombination_with_species(const late_cosmology_t* c, real_t helium_y, const real_t* a, size_t count, real_t rtol,
                               thermo_point_t* out, recombination_species_t* species);

/** Evolve recombination and optical depth in a curved CPL background.
 * Caller owns the buffers and must discard out on failure.
 * @param c Cosmological parameters.
 * @param omk Present curvature density fraction.
 * @param w0 CPL dark-energy parameter w0.
 * @param wa CPL dark-energy parameter wa.
 * @param helium_y Helium mass fraction in [0, 0.5].
 * @param a Strictly increasing scale-factor grid ending at 1.
 * @param count Number of nodes in a and output arrays.
 * @param rtol Local rate-integration relative tolerance.
 * @param out Caller-owned thermodynamics output of length count.
 * @param species Optional caller-owned ionic-population output of length count, or NULL.
 * @return 0 on success, 1 on failure.
 */
int camb_recombination_curved(const late_cosmology_t* c, real_t omk, real_t w0, real_t wa, real_t helium_y,
                              const real_t* a, size_t count, real_t rtol, thermo_point_t* out,
                              recombination_species_t* species);

#endif
