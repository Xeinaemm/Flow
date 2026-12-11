#ifndef RECOMBINATION_H
#define RECOMBINATION_H

#include <helpers/real.h>
#include <late_background.h>
#include <late_model.h>

/*
 * Evaluate a primordial history on an increasing scale-factor grid ending
 * at one. Y is the helium mass fraction in [0, 0.5]. The early branch is
 * Saha equilibrium. After handoff, evolve the H and He I effective-atom
 * rates with Compton exchange and adiabatic cooling.
 *
 * Caller owns the buffers and must discard out on failure. rtol controls
 * local rate integration. The opacity quadrature uses the supplied grid
 * and its own interpolation. The call fails if the model's Saha
 * initialization criteria or its integration error control cannot be met.
 */
int recombination(const late_cosmology_t* c, real_t helium_y, const real_t* a, size_t count, real_t rtol,
                  thermo_point_t* out);

typedef struct {
  real_t h_ii;          /* Fraction of hydrogen nuclei. */
  real_t he_ii, he_iii; /* Fractions of helium nuclei. */
} recombination_species_t;

typedef struct {
  late_model_t expansion;
  real_t n_h0, helium;
  real_t alpha_wavelength_m, ionization_k, electron_phase;
  real_t helium_phase, helium_ionization_k, compton_prefactor;
  int evolve_helium;
} recombination_model_t;

typedef struct {
  real_t proton, helium_ion, theta; /* H II, He II, T_m/T_gamma. */
} recombination_state_t;

typedef struct {
  real_t sobolev, continuum, boltzmann;
  real_t photoionization, ground_photoionization;
} helium_line_rates_t;

typedef struct {
  real_t temperature, compton, density_over_hubble;
  real_t escape_density, photoionization, ground_photoionization;
  helium_line_rates_t helium[2];
} recombination_rates_t;

/* Same history with an optional count-element ionic-population output.
 * At zero helium abundance both helium fractions are zero. */
int recombination_with_species(const late_cosmology_t* c, real_t helium_y, const real_t* a, size_t count, real_t rtol,
                               thermo_point_t* out, recombination_species_t* species);

/** Evolve recombination and optical depth in a curved CPL background. */
int camb_recombination_curved(const late_cosmology_t* c, real_t omk, real_t w0, real_t wa, real_t helium_y,
                              const real_t* a, size_t count, real_t rtol, thermo_point_t* out,
                              recombination_species_t* species);

#endif
