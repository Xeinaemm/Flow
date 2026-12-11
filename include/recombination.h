#ifndef RECOMBINATION_H
#define RECOMBINATION_H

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
EXPORT_API int recombination(const late_cosmology_t *c, double helium_y,
			     const double *a, size_t count, double rtol,
			     thermo_point_t *out);

typedef struct {
  double h_ii; /* Fraction of hydrogen nuclei. */
  double he_ii, he_iii; /* Fractions of helium nuclei. */
} recombination_species_t;

typedef struct {
  late_model_t expansion;
  double n_h0, helium;
  double alpha_wavelength_m, ionization_k, electron_phase;
  double helium_phase, helium_ionization_k, compton_prefactor;
  int evolve_helium, recfast_hydrogen;
} recombination_model_t;

typedef struct {
  double proton, helium_ion, theta; /* H II, He II, T_m/T_gamma. */
} recombination_state_t;

typedef struct {
  double sobolev, continuum, boltzmann;
  double photoionization, ground_photoionization;
} helium_line_rates_t;

typedef struct {
  double temperature, compton, density_over_hubble;
  double escape_density, photoionization, ground_photoionization;
  double hydrogen_fudge, electron_phase, ionization_k, hubble;
  helium_line_rates_t helium[2];
} recombination_rates_t;

/* Same history with an optional count-element ionic-population output.
 * At zero helium abundance both helium fractions are zero. */
EXPORT_API int recombination_with_species(const late_cosmology_t *c,
					  double helium_y, const double *a,
					  size_t count, double rtol,
					  thermo_point_t *out,
					  recombination_species_t *species);

/** Evolve recombination and optical depth in a curved CPL background. */
int camb_recombination_curved(const late_cosmology_t *c, double omk, double w0,
			      double wa, double helium_y, const double *a,
			      size_t count, double rtol, thermo_point_t *out,
			      recombination_species_t *species);

#endif
