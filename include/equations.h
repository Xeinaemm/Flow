#ifndef EQUATIONS_H
#define EQUATIONS_H

#include <constants.h>
#include <flow_real.h>

/** Evaluate c[0] + x*c[1] + ... + x^degree*c[degree]. */
static inline real_t equation_polynomial(const real_t *c, size_t degree,
					 real_t x)
{
  real_t result = c[degree];
  while (degree)
    result = result * x + c[--degree];
  return result;
}

static inline real_t equation_linear(real_t left, real_t right, real_t fraction)
{
  return left + fraction * (right - left);
}

/** Cubic Hermite interpolant with endpoint derivatives in axis units. */
static inline real_t equation_hermite(real_t width, real_t fraction,
				      real_t left, real_t right,
				      real_t slope_left, real_t slope_right)
{
  real_t secant = (right - left) / width;
  return equation_linear(left, right, fraction) +
	 width * fraction * (1. - fraction) *
	     ((1. - fraction) * (slope_left - secant) -
	      fraction * (slope_right - secant));
}

/** Cubic between two spline knots, with t the fraction towards the right. */
static inline real_t equation_spline_value(real_t width, real_t t, real_t left,
					   real_t right, real_t d2_left,
					   real_t d2_right)
{
  real_t u = 1. - t;
  return u * left + t * right +
	 width * width / 6. *
	     ((u * u * u - u) * d2_left + (t * t * t - t) * d2_right);
}

/** First derivative with respect to the abscissa, not its cell fraction. */
static inline real_t equation_spline_derivative(real_t width, real_t t,
						real_t left, real_t right,
						real_t d2_left, real_t d2_right)
{
  real_t u = 1. - t;
  return (right - left) / width +
	 width / 6. *
	     ((1. - 3. * u * u) * d2_left + (3. * t * t - 1.) * d2_right);
}

/** Exact integral of one cubic segment given its endpoint curvatures. */
static inline real_t equation_spline_integral(real_t width, real_t left,
					      real_t right, real_t d2_left,
					      real_t d2_right)
{
  return width *
	 (.5 * (left + right) - width * width / 24. * (d2_left + d2_right));
}

/* Unit conversions and background expansion. Densities denoted by omega
 * are physical densities Omega h^2. Conformal distances are in Mpc. */
static inline real_t equation_light_speed_si(void)
{
  return accepted_constants.units.meters_per_km *
	 accepted_constants.late.light_km_s;
}

static inline real_t equation_seconds_per_mpc(void)
{
  return accepted_constants.megaparsec_km / accepted_constants.late.light_km_s;
}

static inline real_t equation_reduced_hubble(real_t hubble_km_s_mpc)
{
  return hubble_km_s_mpc / accepted_constants.units.hubble_100_km_s_mpc;
}

static inline real_t equation_hubble100_over_c(void)
{
  return accepted_constants.units.hubble_100_km_s_mpc /
	 accepted_constants.late.light_km_s;
}

/** K in Mpc^-2, positive for a closed universe. */
static inline real_t equation_spatial_curvature(real_t hubble_km_s_mpc,
						real_t omega_k)
{
  const real_t inverse_distance =
      hubble_km_s_mpc / accepted_constants.late.light_km_s;
  return -omega_k * inverse_distance * inverse_distance;
}

/** Stable evaluation of sqrt(x^2-y^2) for x >= y >= 0. */
static inline real_t equation_root_difference(real_t x, real_t y)
{
  return real_sqrt(x - y) * real_sqrt(x + y);
}

/** Return the nearest admissible closed harmonic, or NaN off the lattice. */
static inline real_t equation_closed_harmonic(real_t order)
{
  real_t nearest = real_round(order);
  real_t tolerance = policy_constants.cmb_projection.mode_tolerance_eps *
		     REAL_EPSILON * nearest;
  return real_isfinite(order) && nearest >= CAMB_FIRST_CLOSED_MODE &&
		 real_fabs(order - nearest) <= tolerance
	     ? nearest
	     : NAN;
}

/** Convert the physical wavenumber to the hyperspherical radial mode.
 * Scalar q^2=k^2+K, tensor q^2=k^2+3K. Only closed harmonics have a
 * finite upper bound on ell. Reject a mode off the integer lattice. */
static inline real_t equation_cmb_radial_mode(real_t k, real_t curvature,
					      int tensor, real_t *nu)
{
  *nu = INFINITY;
  if (curvature == 0.)
    return k;
  real_t inverse_radius = real_sqrt(real_fabs(curvature));
  real_t cutoff = tensor ? real_sqrt(3.) * inverse_radius : inverse_radius;
  if (curvature < 0.)
    return k > cutoff ? equation_root_difference(k, cutoff) : NAN;
  real_t order = real_hypot(k, cutoff) / inverse_radius;
  *nu = equation_closed_harmonic(order);
  return *nu * inverse_radius;
}

/** CAMB's curved-space scalar and tensor primordial integration measures.
 * q and dq are radial wavenumbers in Mpc^-1. The scalar eigenvalue k_s^2
 * is q^2-K, including in the denominator of the tensor measure. */
static inline real_t equation_cmb_mode_weight(real_t q, real_t dq,
					      real_t curvature, int tensor)
{
  if (curvature == 0.)
    return dq / q;
  real_t inverse_radius = real_sqrt(real_fabs(curvature));
  real_t scalar_k = curvature > 0. ? equation_root_difference(q, inverse_radius)
				   : real_hypot(q, inverse_radius);
  if (tensor)
    return (dq / q) * (1. - 2. * (curvature / scalar_k) / scalar_k);
  return (q / scalar_k) * (dq / scalar_k);
}

/** Node weight of a trapezoid rule including half-width endpoint cells. */
static inline real_t equation_trapezoid_width(const real_t *x, size_t count,
					      size_t i, size_t stride)
{
  size_t lo = i < stride ? i : i - stride;
  size_t hi = count - i <= stride ? i : i + stride;
  return .5 * (x[hi] - x[lo]);
}

/** Kahan accumulation for oscillatory cross spectra. */
static inline void equation_compensated_add(real_t value, real_t *sum,
					    real_t *correction)
{
  real_t y = value - *correction;
  real_t next = *sum + y;
  *correction = (next - *sum) - y;
  *sum = next;
}

/** Transverse comoving distance S_K(chi) in Mpc, for K in Mpc^-2. */
static inline real_t equation_transverse_distance(real_t curvature,
						  real_t distance)
{
  if (curvature == 0.)
    return distance;
  real_t inverse_radius = real_sqrt(real_fabs(curvature));
  real_t angle = inverse_radius * distance;
  return (curvature > 0. ? real_sin(angle) : real_sinh(angle)) / inverse_radius;
}

/** Logarithmic radial derivative S_K'(eta)/S_K(eta) in the hierarchy closure. */
static inline real_t equation_radial_inverse(real_t curvature, real_t eta)
{
  if (curvature == 0.)
    return REAL_C(1.) / eta;
  real_t inverse_radius = real_sqrt(real_fabs(curvature));
  real_t chi = inverse_radius * eta;
  return inverse_radius / (curvature < 0. ? real_tanh(chi) : real_tan(chi));
}

/** Factor converting omega_i/a^n to 8 pi G rho_i/c^2 in Mpc^-2. */
static inline real_t equation_density_factor(void)
{
  const real_t h100 = equation_hubble100_over_c();
  return 3. * h100 * h100;
}

/** Mass of a neutrino triplet in eV for a trial first mass.
 * A negative atmospheric splitting selects the inverted hierarchy. */
static inline real_t equation_neutrino_mass_sum(real_t first_ev,
						real_t signed_delta31_ev2)
{
  real_t squared = first_ev * first_ev;
  return first_ev +
	 real_sqrt(squared +
		   accepted_constants.cosmology.neutrino_delta21_ev2) +
	 real_sqrt(real_fmax(0., squared + signed_delta31_ev2));
}

/** Temperature in units of the instantaneous-decoupling value, given the
 * radiation density in massless-species units and particle multiplicity. */
static inline real_t equation_neutrino_heating(real_t degeneracy,
					       unsigned species)
{
  return real_pow(
      degeneracy / species,
      REAL_C(1.) /
	  accepted_constants.cosmology.blackbody_energy_temperature_power);
}

/** Physical speed divided by c at comoving momentum q in thermal units. */
static inline real_t equation_neutrino_speed(real_t a, real_t mass_ratio,
					     real_t q)
{
  return REAL_C(1.) / real_hypot(1., a * mass_ratio / q);
}

/** Radiation-era expansion parameter used in the initial mode series. */
static inline real_t equation_early_matter_parameter(real_t omega_m,
						     real_t omega_r, real_t eta)
{
  return equation_hubble100_over_c() * omega_m * eta / real_sqrt(omega_r);
}

/** Ratio of baryon to photon inertia R = 3 rho_b / (4 rho_gamma). */
static inline real_t equation_baryon_loading(real_t omega_b, real_t omega_gamma,
					     real_t a)
{
  return accepted_constants.cosmology.baryon_photon_sound_factor * omega_b * a /
	 omega_gamma;
}

static inline real_t equation_photon_baryon_sound_speed(real_t loading)
{
  return REAL_C(1.) / real_sqrt(3. * (1. + loading));
}

/** Isothermal pressure factor per kelvin and per particle per nucleon. */
static inline real_t equation_baryon_thermal_factor(void)
{
  const real_t c = equation_light_speed_si();
  return accepted_constants.late.boltzmann_j_k /
	 (accepted_constants.late.proton_mass_kg * c * c);
}

static inline real_t equation_neutral_particles_per_nucleon(real_t helium_y)
{
  return 1. -
	 accepted_constants.cosmology.helium_electron_nucleon_factor * helium_y;
}

static inline real_t equation_critical_density_si(real_t hubble_s,
						  real_t gravitation_si)
{
  return 3. * hubble_s * hubble_s /
	 (accepted_constants.cosmology.friedmann_eight_pi_g_factor * pi *
	  gravitation_si);
}

/**
 * hydrogen_mass_fraction - Hydrogen mass fraction in a primordial H/He gas.
 * @helium_y: Helium mass fraction.
 *
 * Return the hydrogen share of the total gas mass.
 */
static inline real_t hydrogen_mass_fraction(real_t helium_y)
{
  return 1. - helium_y;
}

/**
 * helium_to_hydrogen_number_ratio - Helium nuclei per hydrogen nucleus.
 * @helium_y: Helium mass fraction in [0, 1).
 *
 * Use the mean hydrogen atom and helium-4 masses as in CAMB.
 */
static inline real_t helium_to_hydrogen_number_ratio(real_t helium_y)
{
  real_t ratio = accepted_constants.atomic.helium4_atom_mass_kg /
		 accepted_constants.atomic.hydrogen_atom_mass_kg;
  return helium_y / (ratio * hydrogen_mass_fraction(helium_y));
}

/** H case-B and He I recombination coefficients in m^3 s^-1. */
static inline real_t equation_hydrogen_capture(real_t temperature)
{
  real_t t =
      temperature / accepted_constants.hydrogen_rates.alpha_temperature_k;

  return accepted_constants.hydrogen_rates.alpha_m3_s *
	 real_pow(t, accepted_constants.hydrogen_rates.alpha_b) /
	 (1. + accepted_constants.hydrogen_rates.alpha_c *
		   real_pow(t, accepted_constants.hydrogen_rates.alpha_d));
}

static inline real_t equation_helium_capture(size_t line_index,
					     real_t temperature)
{
  real_t s =
      real_sqrt(temperature / accepted_constants.helium_fit_temperatures_k[0]);
  real_t t =
      real_sqrt(temperature / accepted_constants.helium_fit_temperatures_k[1]);
  real_t p = accepted_constants.helium_lines[line_index].alpha_power;

  return accepted_constants.helium_lines[line_index].alpha_m3_s /
	 (s * real_pow(1. + s, 1. - p) * real_pow(1. + t, 1. + p));
}

/** Convert a spectroscopic wavenumber in m^-1 to h c / (lambda k_B). */
static inline real_t equation_wavenumber_kelvin(real_t inverse_m)
{
  return accepted_constants.late.planck_j_s * equation_light_speed_si() *
	 inverse_m / accepted_constants.late.boltzmann_j_k;
}

/** Return redshift for a positive scale factor @a, with today at a = 1. */
static inline real_t equation_redshift(real_t a) { return REAL_C(1.) / a - 1.; }

/** Return the scale factor at @redshift, with today at a = 1. */
static inline real_t equation_scale_factor(real_t redshift)
{
  return REAL_C(1.) / (1. + redshift);
}

/** Return H in s^-1 from @hubble_km_s_mpc in km s^-1 Mpc^-1. */
static inline real_t equation_hubble_per_second(real_t hubble_km_s_mpc)
{
  return hubble_km_s_mpc / accepted_constants.megaparsec_km;
}

/** Hu–Sugiyama fitting formula for the decoupling redshift used by
 * CAMB's CosmoMC angular-scale approximation. Both inputs are Omega h^2. */
static inline real_t equation_decoupling_redshift(real_t baryons, real_t matter)
{
  const hu_sugiyama_fit_t *fit = &accepted_constants.hu_sugiyama;
  real_t g1 =
      fit->g1_scale * real_pow(baryons, fit->g1_power) /
      (1. + fit->g1_correction * real_pow(baryons, fit->g1_correction_power));
  real_t g2 = fit->g2_scale /
	      (1. + fit->g2_correction * real_pow(baryons, fit->g2_power));
  return fit->redshift_scale *
	 (1. + fit->baryon_correction * real_pow(baryons, fit->baryon_power)) *
	 (1. + g1 * real_pow(matter, g2));
}

/** Curvature factor Kf_ell = 1 - ell (ell + 2) K / k^2 in scalar hierarchies. */
static inline real_t equation_scalar_curvature_factor(real_t curvature_over_k2,
						      real_t ell)
{
  return 1. - curvature_over_k2 * ell * (ell + 2.);
}

/** Free streaming between adjacent scalar multipoles, with curvature K/k^2. */
static inline real_t equation_scalar_streaming(real_t k, real_t curvature,
					       real_t ell, real_t lower,
					       real_t upper)
{
  return k / (2. * ell + 1.) *
	 (ell * lower - (ell + 1.) *
			    equation_scalar_curvature_factor(curvature, ell) *
			    upper);
}

/** Temperature monopole in the CDM frame, before visibility weighting. */
static inline real_t equation_scalar_monopole(real_t k, real_t curvature,
					      real_t eta_k, real_t weyl,
					      real_t photon_density)
{
  real_t kf1 = equation_scalar_curvature_factor((curvature / k) / k, 1.);
  return -eta_k / (k * kf1) + 2. * weyl + photon_density / 4.;
}

/** Chain rule for uniformly spaced samples in log conformal time.
 * Given d(opacity)/d(eta) and d²(opacity)/d(index)², return d²/d(eta)². */
static inline real_t equation_log_time_curvature(real_t eta, real_t log_step,
						 real_t derivative,
						 real_t index_curvature)
{
  real_t interval = eta * log_step;
  return (index_curvature - log_step * interval * derivative) /
	 (interval * interval);
}

/** Derivatives of g = opacity exp(-tau), with tau' = -opacity. */
static inline real_t equation_visibility_slope(real_t opacity, real_t slope)
{
  return slope + opacity * opacity;
}

static inline real_t equation_visibility_curvature(real_t opacity, real_t slope,
						   real_t second)
{
  return second + opacity * (3. * slope + opacity * opacity);
}

/** Thomson-scattering polarization source in CAMB's hierarchy convention. */
static inline real_t equation_polarization_source(real_t intensity_quadrupole,
						  real_t electric_quadrupole)
{
  return accepted_constants.cosmology.photon_quadrupole_pol_scale *
	     intensity_quadrupole +
	 accepted_constants.cosmology.photon_quadrupole_e_coupling *
	     electric_quadrupole;
}

/** Rate of change of the diffusion variance 1/k_D^2 per conformal Mpc.
 * The two contributions describe heat conduction and photon viscosity. */
static inline real_t equation_photon_diffusion_rate(real_t loading,
						    real_t opacity)
{
  const real_t viscosity_factor = REAL_C(16.) / 15.;
  const real_t diffusion_denominator = 6.;
  real_t ratio = loading / (1. + loading);
  real_t viscosity = viscosity_factor / (1. + loading);
  return (ratio * ratio + viscosity) / (diffusion_denominator * opacity);
}

/** CAMB ThermoData holds exp(-tau) finite in the optically thick tail. */
static inline real_t equation_camb_transmission(real_t tau)
{
  return tau > policy_constants.cmb_history.transmission_tau_cut
	     ? policy_constants.cmb_history.opaque_transmission
	     : real_exp(-tau);
}

/** Present Thomson opacity in inverse Mpc per electron per hydrogen atom. */
static inline real_t equation_thomson_opacity_today(real_t hydrogen_m3)
{
  return hydrogen_m3 * accepted_constants.late.thomson_area_m2 *
	 (accepted_constants.megaparsec_km *
	  accepted_constants.units.meters_per_km);
}

/** Start the tanh ionization profile at a fixed number of widths above
 * the central redshift, joining the residual recombination history. */
static inline real_t equation_reionization_start_z(real_t midpoint,
						   real_t width)
{
  return midpoint + policy_constants.cmb_history.tanh_extent_widths * width;
}

/** Fourier transform of a unit spherical top hat at x = kR.
 * At small x use the analytic even series of 3 j_1(x)/x. */
static inline real_t equation_tophat_window(real_t x)
{
  if (real_fabs(x) <
      policy_constants.camb_numerical.matter_window_series_transition) {
    real_t x2 = x * x;
    const tophat_series_t *series = &accepted_constants.tophat;
    return 1. + x2 * (series->quadratic +
		      x2 * (series->quartic + x2 * series->sextic));
  }
  return 3. * ((real_sin(x) / x - real_cos(x)) / x) / x;
}

/** Return x W'(x) for the spherical top hat, given W(x). */
static inline real_t equation_tophat_log_derivative(real_t x, real_t window)
{
  if (real_fabs(x) <
      policy_constants.camb_numerical.matter_window_series_transition) {
    real_t x2 = x * x;
    const tophat_series_t *series = &accepted_constants.tophat;
    return x2 * (2. * series->quadratic +
		 x2 * (4. * series->quartic + 6. * x2 * series->sextic));
  }
  return 3. * (real_sin(x) / x - window);
}

/** Critical mass density at H = 100 km s^-1 Mpc^-1, in kg m^-3. */
static inline real_t equation_critical_density100_si(void)
{
  const real_t hubble =
      equation_hubble_per_second(accepted_constants.units.hubble_100_km_s_mpc);
  return equation_critical_density_si(hubble,
				      accepted_constants.late.gravitation_si);
}

/** Photon blackbody energy density in J m^-3. */
static inline real_t equation_photon_energy_density_si(real_t temperature)
{
  const accepted_constants_t *si = &accepted_constants;
  return si->cosmology.stefan_boltzmann_prefactor *
	 real_pow(si->late.boltzmann_j_k * temperature,
		  si->cosmology.blackbody_energy_temperature_power) /
	 real_pow(equation_light_speed_si() * si->late.hbar_j_s, 3.);
}

static inline real_t equation_omega_photon(real_t temperature)
{
  const real_t c = equation_light_speed_si();
  return equation_photon_energy_density_si(temperature) / (c * c) /
	 equation_critical_density100_si();
}

/** Return the physical number density at @a from today's @density_today. */
static inline real_t equation_number_density(real_t density_today, real_t a)
{
  return density_today / (a * a * a);
}

/** Return P(k) / Delta^2(k) for positive @k in Mpc^-1. */
static inline real_t equation_dimensional_power_factor(real_t k)
{
  return (2. * pi * pi) / k / k / k;
}

/* All angular spectra are raw C_ell unless explicitly weighted. */
static inline real_t equation_cmb_microkelvin(real_t temperature)
{
  return temperature * accepted_constants.units.microkelvin_per_kelvin;
}

/** Magnitude of the scalar angular Laplacian eigenvalue. */
static inline real_t equation_ell_factor(real_t ell)
{
  return ell * (ell + 1.);
}

static inline real_t equation_spin_two_factor(real_t ell)
{
  return (ell - 1.) * (ell + 2.);
}

/** Square root of (ell+2)!/(ell-2)! for ell >= 2. */
static inline real_t equation_spin_two_norm(real_t ell)
{
  return real_sqrt(equation_spin_two_factor(ell) * equation_ell_factor(ell));
}

static inline real_t equation_cl_to_dl(real_t ell)
{
  return equation_ell_factor(ell) / two_pi;
}

static inline real_t equation_dl_to_cl(real_t ell)
{
  return (two_pi / ell) / (ell + 1.);
}

/** Weight applied to raw C_ell^(phi phi) by CAMB and the PR3 lensing likelihood. */
static inline real_t equation_lens_potential_weight(real_t ell)
{
  const real_t factor = equation_ell_factor(ell);
  return factor * factor / two_pi;
}

/** Return the factor converting fractional-temperature C_ell to D_ell in uK^2.
 * @ell: Angular multipole.
 * @temperature: Present CMB temperature in kelvin.
 */
static inline real_t equation_temperature_dl_factor(real_t ell,
						    real_t temperature)
{
  const real_t microkelvin = equation_cmb_microkelvin(temperature);

  return microkelvin * microkelvin * equation_cl_to_dl(ell);
}

/** Return a^4 rho_DE(a) / rho_DE(1) for the CPL equation of state.
 * @a: Positive scale factor.
 * @w0: Present dark-energy equation of state.
 * @wa: CPL evolution coefficient, with w(a) = w0 + wa (1 - a).
 */
static inline real_t equation_cpl_density_scaled_a4(real_t a, real_t w0,
						    real_t wa)
{
  return real_exp((1. - 3. * (w0 + wa)) * real_log(a) - 3. * wa * (1. - a));
}

/** Return the energy density of one relativistic neutrino species per photon. */
static inline real_t equation_neutrino_photon_density_ratio(void)
{
  return accepted_constants.cosmology.fermion_boson_stat_factor *
	 real_pow(accepted_constants.cosmology.neutrino_temp_ratio_4_11,
		  REAL_C(4.) / 3.);
}

/** Neutral hydrogen density in m^-3 at a = 1. */
static inline real_t equation_hydrogen_density_today(real_t omega_b,
						     real_t helium_y)
{
  return equation_critical_density100_si() * omega_b *
	 hydrogen_mass_fraction(helium_y) /
	 accepted_constants.atomic.hydrogen_atom_mass_kg;
}

/** Return the SI Compton temperature exchange coefficient in s^-1 K^-4.
 * Multiply by T_gamma^4 and the electron-to-particle ratio for the rate.
 */
static inline real_t equation_compton_temperature_prefactor(void)
{
  const accepted_constants_t *si = &accepted_constants;
  const real_t light = equation_light_speed_si();
  const real_t radiation = equation_photon_energy_density_si(1.);

  return 8. * si->late.thomson_area_m2 * radiation /
	 (3. * si->atomic.electron_mass_kg * light);
}

/** Regular small-x expansion of j_ell with a caller-supplied term limit. */
static inline real_t equation_bessel_series(unsigned ell, real_t x,
					    size_t terms)
{
  real_t leading = 1., term = 1., sum = 1.;

  for (unsigned order = 1; order <= ell; ++order)
    leading *= x / (REAL_C(2.) * order + REAL_C(1.));
  for (size_t i = 1; i < terms; ++i) {
    term *= -x * x /
	    (REAL_C(2.) * i * (REAL_C(2.) * ell + REAL_C(2.) * i + REAL_C(1.)));
    sum += term;
    if (real_fabs(term) <= REAL_EPSILON * real_fabs(sum))
      break;
  }
  return leading * sum;
}

/** Adjacent spherical Bessel orders for finite, positive x.
 * The same three-term relation steps either upward or downward. */
static inline real_t equation_bessel_step(real_t ell, real_t x, real_t current,
					  real_t neighbor)
{
  return ((2. * ell + 1.) / x) * current - neighbor;
}

/** Radial derivatives from j_ell and j_(ell+1), away from x = 0. */
static inline void equation_bessel_derivatives(real_t ell, real_t x, real_t j,
					       real_t next, real_t *first,
					       real_t *second)
{
  const real_t ratio = ell / x;
  *first = ratio * j - next;
  *second = (ratio * ((ell - 1.) / x) - 1.) * j + 2. * next / x;
}

/** CAMB_GetResults enforces minimum scalar support before SetParams
 * takes the larger of the scalar cutoff and the default tensor cutoff. */
static inline real_t equation_camb_scalar_phase(int lmax, real_t requested)
{
  const camb_sampling_policy_t *p = &policy_constants.camb_sampling;
  real_t floor_phase =
      p->scalar_phase_floor * real_fmin(lmax, p->scalar_floor_end);
  return real_fmax(requested, real_fmax(p->tensor_phase_floor, floor_phase));
}

/** First Limber multipole in CAMB's CMB-only UseLimber branch.
 * Without redshift windows the inequality is strict. LimberBoost = 1. */
static inline unsigned equation_cmb_limber_start(real_t accuracy)
{
  real_t threshold =
      policy_constants.cmb_projection.limber_ell_scale * real_sqrt(accuracy);
  return (unsigned)real_floor(threshold) + 1;
}

/** Lensing-potential source between last scattering and the observer.
 * Supply comoving transverse distances in Mpc, in the same curvature geometry. */
static inline real_t equation_lensing_source(real_t weyl, real_t separation,
					     real_t source_distance,
					     real_t observer_distance)
{
  return -2. * weyl * (separation / source_distance) / observer_distance;
}

/* Effective flat-FLRW hybrid LQC; reduced Planck units, a_B = 1.
 * Hybrid masses: Universe 8 (2022), 463, eqs. (5), (7).
 * Background: Ashtekar & Singh, arXiv:1108.0893.
 * v = dphi/dt, H = expansion rate, N = ln(a), primes = conformal time.
 * C/D are NO vacuum coordinates (D > 0). Complex outputs are real/imaginary
 * pairs, in the order specified by each API. No Starobinsky potential.
 */
static inline real_t equation_sech2(real_t x)
{
  const real_t e = real_exp(-2.0 * real_fabs(x)), den = 1.0 + e;
  return 4.0 * e / (den * den);
}

static inline real_t equation_potential_p(real_t field, real_t amplitude,
					  real_t steepness)
{
  const real_t t = real_tanh(steepness * field);
  return amplitude * (t * t);
}

static inline real_t equation_v1_p(real_t field, real_t amplitude,
				   real_t steepness)
{
  const real_t x = steepness * field;
  return 2.0 * steepness * amplitude * real_tanh(x) * equation_sech2(x);
}

static inline real_t equation_v2_p(real_t field, real_t amplitude,
				   real_t steepness)
{
  const real_t x = steepness * field, t = real_tanh(x);
  return 2.0 * (steepness * steepness) * amplitude * equation_sech2(x) *
	 (1.0 - 3.0 * (t * t));
}

/* Share the transcendental results in a fused RHS, not across unrelated states. */
static inline void equation_potential_and_slope_p(real_t field,
						  real_t amplitude,
						  real_t steepness, real_t *v,
						  real_t *v1)
{
  const real_t arg = steepness * field, th = real_tanh(arg);
  *v = amplitude * (th * th);
  *v1 = 2.0 * steepness * amplitude * th * equation_sech2(arg);
}

static inline real_t equation_scalar_potential_p(real_t field, real_t velocity,
						 real_t hubble, real_t density,
						 real_t amplitude,
						 real_t steepness, real_t v)
{
  const real_t arg = steepness * field, t = real_tanh(arg),
	       sech2_value = equation_sech2(arg);
  const real_t v1 = 2.0 * steepness * amplitude * t * sech2_value;
  const real_t v2 = 2.0 * (steepness * steepness) * amplitude * sech2_value *
		    (1.0 - 3.0 * (t * t));
  return v2 + 6.0 * v - 6.0 * (v * v) / density +
	 6.0 * hubble * velocity * v1 / density;
}

static inline real_t equation_friedmann_p(real_t rho, real_t critical)
{
  return rho / 3.0 * (1.0 - rho / critical);
}

static inline real_t equation_hdot_p(real_t velocity, real_t density,
				     real_t critical)
{
  return -(velocity * velocity) / 2.0 * (1.0 - 2.0 * density / critical);
}

static inline real_t equation_mass_p(real_t density, real_t velocity, real_t u,
				     real_t h, real_t critical)
{
  return ((density / critical) * (velocity * velocity - 2.0 * density / 3.0) +
	  u) /
	 (h * h);
}

static inline real_t equation_acceleration_p(real_t field, real_t velocity,
					     real_t hubble, real_t amplitude,
					     real_t steepness)
{
  return -3.0 * hubble * velocity - equation_v1_p(field, amplitude, steepness);
}

static inline real_t equation_vacuum_amplitude(real_t a, real_t ad, real_t b,
					       real_t bd, real_t c, real_t d)
{
  return (a - c * b) * (ad - c * bd) / d + (d * b) * bd;
}

/* Scalar functions return real_t values. Complex functions use output arrays,
 * never implementation-specific complex-number calling conventions. */
/* Return sech(argument)**2 without subtracting nearly equal numbers. */
static inline real_t equation_squared_hyperbolic_secant(real_t x)
{
  return equation_sech2(x);
}

/* Homogeneous scalar energy density rho = phi_dot²/2 + V. */
static inline real_t equation_energy_density(real_t potential, real_t v)
{
  return v * v / 2.0 + potential;
}

/* Homogeneous scalar pressure P = phi_dot²/2 - V. */
static inline real_t equation_pressure(real_t potential, real_t v)
{
  return v * v / 2.0 - potential;
}

/* Flat classical GR Friedmann equation for H². */
static inline real_t equation_gr_friedmann_squared(real_t rho)
{
  return rho / 3.0;
}

/* Classical Raychaudhuri equation dH/dt. */
static inline real_t equation_gr_hubble_derivative(real_t v)
{
  return -(v * v) / 2.0;
}

/* Recover signed H from b=H/sqrt(rho/3). */
static inline real_t equation_regularized_hubble(real_t rho, real_t b)
{
  return real_sqrt(rho / 3.0) * b;
}

/* First Hubble slow-roll parameter, valid away from H=0. */
static inline real_t equation_epsilon_hubble(real_t h, real_t hdot)
{
  return -hdot / (h * h);
}

/* Thermal radiation energy density in GeV^4. */
static inline real_t equation_radiation_density(real_t t, real_t g)
{
  return accepted_constants.cosmology.thermal_density_prefactor * g *
	 real_pow(t, 4.0);
}

/* Invert the thermal radiation density equation. */
static inline real_t equation_radiation_temperature(real_t rho, real_t g)
{
  return real_pow(
      rho / (accepted_constants.cosmology.thermal_density_prefactor * g), .25);
}

/* a_reh/a_today from conserved comoving entropy. */
static inline real_t equation_entropy_scale_ratio(real_t t)
{
  return accepted_constants.cmb_temperature_kelvin *
	 accepted_constants.boltzmann_gev_per_kelvin / t *
	 real_pow(accepted_constants.entropy_degrees_today /
		      accepted_constants.entropy_degrees_reheating,
		  REAL_C(1.0) / 3.0);
}

/* Convert the fixed present comoving pivot from inverse Mpc to GeV. */
static inline real_t equation_physical_pivot_in_gev(void)
{
  return accepted_constants.physical_pivot_mpc *
	 accepted_constants.hbar_c_gev_m /
	 (accepted_constants.megaparsec_km *
	  accepted_constants.units.meters_per_km);
}

/* Pivot in bounce units, using a_B=1 and the specified thermal history. */
static inline real_t equation_simulation_pivot(real_t n, real_t reh, real_t t)
{
  return real_exp(n - (-reh + real_log(equation_entropy_scale_ratio(t)))) *
	 equation_physical_pivot_in_gev() /
	 accepted_constants.reduced_planck_mass_gev;
}

/* Map a present comoving wavenumber in Mpc^-1 into bounce units. */
static inline real_t equation_simulation_wavenumber(real_t k, real_t pivot)
{
  return k * pivot / accepted_constants.physical_pivot_mpc;
}

/* Hybrid-LQC tensor effective mass s_T, Universe 8 (2022), 463 eq. (5). */
static inline real_t equation_hybrid_tensor_mass(real_t a, real_t rho, real_t p)
{
  return -(a * a) * (rho - 3.0 * p) / 6.0;
}

/* Scalar effective mass s_S = s_T + a² U_S. */
static inline real_t equation_hybrid_scalar_mass(real_t a, real_t t, real_t u)
{
  return t + (a * a) * u;
}

/* Canonical Mukhanov–Sasaki oscillator frequency squared. */
static inline real_t equation_mode_frequency_squared(real_t k, real_t m)
{
  return k * k + m;
}

/* Conformal-time oscillator acceleration u''=-omega² u. */
static inline real_t equation_canonical_mode_acceleration(real_t u,
							  real_t omega2)
{
  return -omega2 * u;
}

/* Dimensionless ratio k/(aH). */
static inline real_t equation_horizon_ratio(real_t k, real_t a, real_t h)
{
  return k / (a * h);
}

/* GR frequency omega/k at finite subhorizon depth, including effective mass. */
static inline real_t equation_adiabatic_frequency_ratio(real_t eps, real_t u,
							real_t h, real_t r)
{
  return real_sqrt(1.0 + (-(2.0 - eps) + u / (h * h)) / (r * r));
}

/* Absolute residual of u u*' - u* u' = i. */
static inline real_t equation_wronskian_error(real_t ur, real_t ui, real_t vr,
					      real_t vi)
{
  return real_fabs(2.0 * (ui * vr - ur * vi) - 1.0);
}

/* Dimensionless curvature power per log wavenumber. */
static inline real_t equation_scalar_power(real_t k, real_t ur, real_t ui)
{
  return (k * k * k) / (2.0 * (pi * pi)) * real_pow(real_hypot(ur, ui), 2.0);
}

/* Dimensionless tensor power, both polarizations in adopted convention. */
static inline real_t equation_tensor_power(real_t k, real_t ur, real_t ui)
{
  return 4.0 * (k * k * k) / (pi * pi) * real_pow(real_hypot(ur, ui), 2.0);
}

/* Expansion for constant mean reheating equation of state; require
 * rho_reh<=rho_end. */
static inline int equation_reheating_efolds(real_t end, real_t thermal,
					    real_t eos, real_t *out)
{
  const real_t density_roundoff = REAL_C(1.e-12);
  enum { domain_error = 2 };
  if (!out || !(end > 0.0) || !(thermal > 0.0) || !(eos > -1.0) ||
      thermal > end * (1.0 + density_roundoff))
    return domain_error;
  *out = real_fmax(0.0, real_log(end / thermal) / (3.0 * (1.0 + eos)));
  return 0;
}

/* Return (u,u') with NO bounce parameters C and positive D. */
static inline void equation_canonical_mode_from_fundamentals(const real_t *f,
							     real_t c, real_t d,
							     real_t *out)
{
  const real_t norm = real_sqrt(2.0 * d);
  out[0] = (f[0] - c * f[2]) / norm;
  out[1] = (-d * f[2]) / norm;
  out[2] = (f[1] - c * f[3]) / norm;
  out[3] = (-d * f[3]) / norm;
}

/* d|u|²/deta for a normalized Gaussian state, the NO objective integrand before
 * abs. */
static inline void equation_no_amplitude_derivative(size_t n, const real_t *f,
						    real_t c, real_t d,
						    real_t *out)
{
  for (size_t i = 0; i < n; ++i)
    out[i] = equation_vacuum_amplitude(f[i], f[n + i], f[2 * n + i],
				       f[3 * n + i], c, d);
}

/* Transform (u,u') to (q,q_N) where q=u/a. */
static inline void equation_rescaled_mode_state(real_t ur, real_t ui, real_t vr,
						real_t vi, real_t a, real_t h,
						real_t *out)
{
  const real_t den = a * a * h;
  out[0] = ur / a;
  out[1] = ui / a;
  out[2] = vr / den - out[0];
  out[3] = vi / den - out[1];
}

/* Second e-fold derivative of q in the hybrid or tensor GR equation. */
static inline void equation_rescaled_mode_acceleration(real_t ur, real_t ui,
						       real_t vr, real_t vi,
						       real_t e, real_t r,
						       real_t m, real_t *out)
{
  const real_t damping = -(3.0 - e), frequency = r * r + m;
  out[0] = damping * vr - frequency * ur;
  out[1] = damping * vi - frequency * ui;
}

/* Comoving curvature perturbation R=q_S H/phi_dot, away from phi_dot=0. */
static inline void equation_curvature_perturbation(real_t ur, real_t ui,
						   real_t h, real_t v,
						   real_t *out)
{
  out[0] = ur * h / v;
  out[1] = ui * h / v;
}

/* Classical curvature equation in e-fold time. */
static inline void equation_gr_curvature_acceleration(real_t ur, real_t ui,
						      real_t vr, real_t vi,
						      real_t e, real_t l,
						      real_t r, real_t *out)
{
  const real_t damping = -(3.0 - e + 2.0 * l), frequency = r * r;
  out[0] = damping * vr - frequency * ur;
  out[1] = damping * vi - frequency * ui;
}

/* First-order WKB state in scaled R or q variables, including amplitude
 * derivative. */
static inline void equation_scaled_adiabatic_state(real_t f, real_t fd,
						   real_t r, real_t l,
						   real_t *out)
{
  const real_t amplitude = REAL_C(1.0) / real_sqrt(f);
  out[0] = amplitude;
  out[1] = (-1.0 - l - .5 * fd / f) * amplitude;
  out[2] = (-r * f) * amplitude;
}

#endif
