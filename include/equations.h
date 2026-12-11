#ifndef EQUATIONS_H
#define EQUATIONS_H

#include <constants.h>
#include <helpers/real.h>

/** Evaluate c[0] + x*c[1] + ... + x^degree*c[degree]. */
static inline real_t equation_polynomial(const real_t* c, size_t degree, real_t x) {
  real_t result = c[degree];
  while (degree) result = result * x + c[--degree];
  return result;
}

static inline real_t equation_linear(real_t left, real_t right, real_t fraction) {
  return left + fraction * (right - left);
}

/** Cubic Hermite interpolant with endpoint derivatives in axis units. */
static inline real_t equation_hermite(real_t width, real_t fraction, real_t left, real_t right, real_t slope_left,
                                      real_t slope_right) {
  real_t secant = (right - left) / width;
  return equation_linear(left, right, fraction) +
         width * fraction * (1. - fraction) *
             ((1. - fraction) * (slope_left - secant) - fraction * (slope_right - secant));
}

/** Cubic between two spline knots, with t the fraction towards the right. */
static inline real_t equation_spline_value(real_t width, real_t t, real_t left, real_t right, real_t d2_left,
                                           real_t d2_right) {
  real_t u = 1. - t;
  return u * left + t * right + width * width / 6. * ((u * u * u - u) * d2_left + (t * t * t - t) * d2_right);
}

/** First derivative with respect to the abscissa, not its cell fraction. */
static inline real_t equation_spline_derivative(real_t width, real_t t, real_t left, real_t right, real_t d2_left,
                                                real_t d2_right) {
  real_t u = 1. - t;
  return (right - left) / width + width / 6. * ((1. - 3. * u * u) * d2_left + (3. * t * t - 1.) * d2_right);
}

/** Exact integral of one cubic segment given its endpoint curvatures. */
static inline real_t equation_spline_integral(real_t width, real_t left, real_t right, real_t d2_left,
                                              real_t d2_right) {
  return width * (.5 * (left + right) - width * width / 24. * (d2_left + d2_right));
}

/* Unit conversions and background expansion. Densities denoted by omega
 * are physical densities Omega h^2. Conformal distances are in Mpc. */
static inline real_t equation_light_speed_si(void) { return data.units.meters_per_km * data.late.light_km_s; }

static inline real_t equation_seconds_per_mpc(void) { return data.units.megaparsec_km / data.late.light_km_s; }

/** Reduced Planck mass in Mpc^-1. CAMB quotes scalar field masses in
 * reduced Planck units, using sqrt(8 pi G hbar / c^5) as the unit of time. */
static inline real_t equation_reduced_planck_mass_mpc_inv(void) {
  const real_t c = equation_light_speed_si(), c2 = c * c;
  const real_t kappa = data.math.eight_pi * data.late.gravitation_si;
  return equation_seconds_per_mpc() * real_sqrt(c2 * c2 * c / (kappa * data.late.hbar_j_s));
}

static inline real_t equation_reduced_hubble(real_t hubble_km_s_mpc) {
  return hubble_km_s_mpc / data.units.hubble_100_km_s_mpc;
}

static inline real_t equation_hubble100_over_c(void) { return data.units.hubble_100_km_s_mpc / data.late.light_km_s; }

/** K in Mpc^-2, positive for a closed universe. */
static inline real_t equation_spatial_curvature(real_t hubble_km_s_mpc, real_t omega_k) {
  const real_t inverse_distance = hubble_km_s_mpc / data.late.light_km_s;
  return -omega_k * inverse_distance * inverse_distance;
}

/** Stable evaluation of sqrt(x^2-y^2) for x >= y >= 0. */
static inline real_t equation_root_difference(real_t x, real_t y) { return real_sqrt(x - y) * real_sqrt(x + y); }

/** Return the nearest admissible closed harmonic, or NaN off the lattice. */
static inline real_t equation_closed_harmonic(real_t order) {
  real_t nearest = real_round(order);
  real_t tolerance = data.cmb_projection.mode_tolerance_eps * REAL_EPSILON * nearest;
  return real_isfinite(order) && nearest >= CAMB_FIRST_CLOSED_MODE && real_fabs(order - nearest) <= tolerance ? nearest
                                                                                                              : NAN;
}

/** Convert the physical wavenumber to the hyperspherical radial mode.
 * Scalar q^2=k^2+K, tensor q^2=k^2+3K. Only closed harmonics have a
 * finite upper bound on ell. Reject a mode off the integer lattice. */
static inline real_t equation_cmb_radial_mode(real_t k, real_t curvature, int tensor, real_t* nu) {
  *nu = INFINITY;
  if (curvature == 0.) return k;
  real_t inverse_radius = real_sqrt(real_fabs(curvature));
  real_t cutoff = tensor ? data.math.sqrt_three * inverse_radius : inverse_radius;
  if (curvature < 0.) return k > cutoff ? equation_root_difference(k, cutoff) : NAN;
  real_t order = real_hypot(k, cutoff) / inverse_radius;
  *nu = equation_closed_harmonic(order);
  return *nu * inverse_radius;
}

/** Convert a radial eigenvalue q to physical scalar k without subtracting
 * nearly equal squares. For closed modes the input lies on q = nu sqrt(K). */
static inline real_t equation_scalar_wavenumber(real_t q, real_t curvature) {
  if (curvature == 0.) return q;
  real_t inverse_radius = real_sqrt(real_fabs(curvature));
  return curvature > 0. ? equation_root_difference(q, inverse_radius) : real_hypot(q, inverse_radius);
}

/** Physical wavenumber of a closed scalar harmonic of integer order nu. */
static inline real_t equation_closed_scalar_k(real_t nu, real_t curvature) {
  return real_sqrt(curvature) * real_sqrt((nu - 1.) * (nu + 1.));
}

/** Physical k for the radial eigenvalue used in the angular transfer.
 * A tensor wave carries two more powers of the curvature shift than a
 * scalar. In either case q, not k, sets the projection phase. */
static inline real_t equation_cmb_wavenumber(real_t q, real_t curvature, int tensor) {
  if (curvature > 0. && !tensor) {
    real_t nu = equation_closed_harmonic(q / real_sqrt(curvature));
    return equation_closed_scalar_k(nu, curvature);
  }
  return equation_scalar_wavenumber(q, tensor ? 3. * curvature : curvature);
}

/** Curvature coupling to the next tensor multipole in CAMB's Kft.
 * The ratio is K/k^2. The coupling vanishes at ell = nu - 1 in closed space. */
static inline real_t equation_tensor_coupling(real_t ratio, real_t ell) {
  return 1. - ratio * ((ell + 1.) * (ell + 1.) - 3.);
}

/** CAMB's curved-space scalar and tensor primordial integration measures.
 * q and dq are radial wavenumbers in Mpc^-1. The scalar eigenvalue k_s^2
 * is q^2-K, including in the denominator of the tensor measure. */
static inline real_t equation_cmb_mode_weight(real_t q, real_t dq, real_t curvature, int tensor) {
  if (curvature == 0.) return dq / q;
  real_t scalar_k = equation_scalar_wavenumber(q, curvature);
  if (tensor) return (dq / q) * (1. - 2. * (curvature / scalar_k) / scalar_k);
  return (q / scalar_k) * (dq / scalar_k);
}

/** Node weight of a trapezoid rule including half-width endpoint cells. */
static inline real_t equation_trapezoid_width(const real_t* x, size_t count, size_t i, size_t stride) {
  size_t lo = i < stride ? i : i - stride;
  size_t hi = count - i <= stride ? i : i + stride;
  return .5 * (x[hi] - x[lo]);
}

/** Scalar field energy density, kinetic plus potential. With a conformal
 * velocity phi' and a^2 V this returns a^2 rho in the same units. */
static inline real_t equation_scalar_field_energy(real_t velocity, real_t potential) {
  return .5 * velocity * velocity + potential;
}

/** Kahan accumulation for oscillatory cross spectra and likelihoods. */
static inline void equation_compensated_add(real_t value, real_t* sum, real_t* correction) {
  real_t y = value - *correction;
  real_t next = *sum + y;
  *correction = (next - *sum) - y;
  *sum = next;
}

/** Transverse comoving distance S_K(chi) in Mpc, for K in Mpc^-2. */
static inline real_t equation_transverse_distance(real_t curvature, real_t distance) {
  if (curvature == 0.) return distance;
  real_t inverse_radius = real_sqrt(real_fabs(curvature));
  real_t angle = inverse_radius * distance;
  return (curvature > 0. ? real_sin(angle) : real_sinh(angle)) / inverse_radius;
}

/** Principal inverse of the dimensionless transverse radius. The sign
 * is +1 for closed space, -1 for open space and zero for flat space. */
static inline real_t equation_radial_angle(int sign, real_t radius) {
  if (sign == 0) return radius;
  return sign > 0 ? real_asin(radius) : real_asinh(radius);
}

/** Logarithmic radial derivative S_K'(eta)/S_K(eta) in the hierarchy closure.
 */
static inline real_t equation_radial_inverse(real_t curvature, real_t eta) {
  if (curvature == 0.) return REAL_C(1.) / eta;
  real_t inverse_radius = real_sqrt(real_fabs(curvature));
  real_t chi = inverse_radius * eta;
  return inverse_radius / (curvature < 0. ? real_tanh(chi) : real_tan(chi));
}

/** Factor converting omega_i/a^n to 8 pi G rho_i/c^2 in Mpc^-2. */
static inline real_t equation_density_factor(void) {
  const real_t h100 = equation_hubble100_over_c();
  return 3. * h100 * h100;
}

/** Mass of a neutrino triplet in eV for a trial first mass.
 * A negative atmospheric splitting selects the inverted hierarchy. */
static inline real_t equation_neutrino_mass_sum(real_t first_ev, real_t signed_delta31_ev2) {
  real_t squared = first_ev * first_ev;
  return first_ev + real_sqrt(squared + data.cosmology.neutrino_delta21_ev2) +
         real_sqrt(real_fmax(0., squared + signed_delta31_ev2));
}

/** Temperature in units of the instantaneous-decoupling value, given the
 * radiation density in massless-species units and particle multiplicity. */
static inline real_t equation_neutrino_heating(real_t degeneracy, unsigned species) {
  return real_pow(degeneracy / species, REAL_C(1.) / data.cosmology.blackbody_energy_temperature_power);
}

/** Physical speed divided by c at comoving momentum q in thermal units. */
static inline real_t equation_neutrino_speed(real_t a, real_t mass_ratio, real_t q) {
  return REAL_C(1.) / real_hypot(1., a * mass_ratio / q);
}

/** Radiation-era expansion parameter used in the initial mode series. */
static inline real_t equation_early_matter_parameter(real_t omega_m, real_t omega_r, real_t eta) {
  return equation_hubble100_over_c() * omega_m * eta / real_sqrt(omega_r);
}

/** Ratio of baryon to photon inertia R = 3 rho_b / (4 rho_gamma). */
static inline real_t equation_baryon_loading(real_t omega_b, real_t omega_gamma, real_t a) {
  return data.cosmology.baryon_photon_sound_factor * omega_b * a / omega_gamma;
}

static inline real_t equation_photon_baryon_sound_speed(real_t loading) {
  return REAL_C(1.) / real_sqrt(3. * (1. + loading));
}

/** Isothermal pressure factor per kelvin and per particle per nucleon. */
static inline real_t equation_baryon_thermal_factor(void) {
  const real_t c = equation_light_speed_si();
  return data.late.boltzmann_j_k / (data.late.proton_mass_kg * c * c);
}

static inline real_t equation_neutral_particles_per_nucleon(real_t helium_y) {
  return 1. - data.cosmology.helium_electron_nucleon_factor * helium_y;
}

static inline real_t equation_critical_density_si(real_t hubble_s, real_t gravitation_si) {
  return 3. * hubble_s * hubble_s / (data.math.eight_pi * gravitation_si);
}

/** Hydrogen share of a primordial hydrogen and helium mixture.
 * @param helium_y Helium mass fraction in [0, 1].
 */
static inline real_t hydrogen_mass_fraction(real_t helium_y) { return 1. - helium_y; }

/**
 * Helium nuclei per hydrogen nucleus, using the CAMB atomic masses.
 * @param helium_y Helium mass fraction in [0, 1).
 */
static inline real_t helium_to_hydrogen_number_ratio(real_t helium_y) {
  real_t ratio = data.atomic.helium4_atom_mass_kg / data.atomic.hydrogen_atom_mass_kg;
  return helium_y / (ratio * hydrogen_mass_fraction(helium_y));
}

/** H case-B and He I recombination coefficients in m^3 s^-1. */
static inline real_t equation_hydrogen_capture(real_t temperature) {
  real_t t = temperature / data.hydrogen_rates.alpha_temperature_k;

  return data.hydrogen_rates.alpha_m3_s * real_pow(t, data.hydrogen_rates.alpha_b) /
         (1. + data.hydrogen_rates.alpha_c * real_pow(t, data.hydrogen_rates.alpha_d));
}

static inline real_t equation_helium_capture(size_t line_index, real_t temperature) {
  real_t s = real_sqrt(temperature / data.helium.fit_temperatures_k[0]);
  real_t t = real_sqrt(temperature / data.helium.fit_temperatures_k[1]);
  real_t p = data.helium.lines[line_index].alpha_power;

  return data.helium.lines[line_index].alpha_m3_s / (s * real_pow(1. + s, 1. - p) * real_pow(1. + t, 1. + p));
}

/** Convert a spectroscopic wavenumber in m^-1 to h c / (lambda k_B). */
static inline real_t equation_wavenumber_kelvin(real_t inverse_m) {
  return data.late.planck_j_s * equation_light_speed_si() * inverse_m / data.late.boltzmann_j_k;
}

/** Return redshift for a positive scale factor `a`, with a = 1 today. */
static inline real_t equation_redshift(real_t a) { return REAL_C(1.) / a - 1.; }

/** Return the scale factor at `redshift`, with a = 1 today. */
static inline real_t equation_scale_factor(real_t redshift) { return REAL_C(1.) / (1. + redshift); }

/** Return H in s^-1 from `hubble_km_s_mpc` in km s^-1 Mpc^-1. */
static inline real_t equation_hubble_per_second(real_t hubble_km_s_mpc) {
  return hubble_km_s_mpc / data.units.megaparsec_km;
}

/** Hu–Sugiyama fitting formula for the decoupling redshift used by
 * CAMB's CosmoMC angular-scale approximation. Both inputs are Omega h^2. */
static inline real_t equation_decoupling_redshift(real_t baryons, real_t matter) {
  real_t g1 = data.hu_sugiyama.g1_scale * real_pow(baryons, data.hu_sugiyama.g1_power) /
              (1. + data.hu_sugiyama.g1_correction * real_pow(baryons, data.hu_sugiyama.g1_correction_power));
  real_t g2 =
      data.hu_sugiyama.g2_scale / (1. + data.hu_sugiyama.g2_correction * real_pow(baryons, data.hu_sugiyama.g2_power));
  return data.hu_sugiyama.redshift_scale *
         (1. + data.hu_sugiyama.baryon_correction * real_pow(baryons, data.hu_sugiyama.baryon_power)) *
         (1. + g1 * real_pow(matter, g2));
}

/** Curvature factor Kf_ell = 1 - ell (ell + 2) K / k^2 in scalar hierarchies.
 */
static inline real_t equation_scalar_curvature_factor(real_t curvature_over_k2, real_t ell) {
  return 1. - curvature_over_k2 * ell * (ell + 2.);
}

/** Free streaming between adjacent scalar multipoles, with curvature K/k^2. */
static inline real_t equation_scalar_streaming(real_t k, real_t curvature, real_t ell, real_t lower, real_t upper) {
  return k / (2. * ell + 1.) * (ell * lower - (ell + 1.) * equation_scalar_curvature_factor(curvature, ell) * upper);
}

/** Temperature monopole in the CDM frame, before visibility weighting. */
static inline real_t equation_scalar_monopole(real_t k, real_t curvature, real_t eta_k, real_t weyl,
                                              real_t photon_density) {
  real_t kf1 = equation_scalar_curvature_factor((curvature / k) / k, 1.);
  return -eta_k / (k * kf1) + 2. * weyl + photon_density / 4.;
}

/** Chain rule for uniformly spaced samples in log conformal time.
 * Given d(opacity)/d(eta) and d²(opacity)/d(index)², return d²/d(eta)². */
static inline real_t equation_log_time_curvature(real_t eta, real_t log_step, real_t derivative,
                                                 real_t index_curvature) {
  real_t interval = eta * log_step;
  return (index_curvature - log_step * interval * derivative) / (interval * interval);
}

/** Derivatives of g = opacity exp(-tau), with tau' = -opacity. */
static inline real_t equation_visibility_slope(real_t opacity, real_t slope) { return slope + opacity * opacity; }

static inline real_t equation_visibility_curvature(real_t opacity, real_t slope, real_t second) {
  return second + opacity * (3. * slope + opacity * opacity);
}

/** Thomson-scattering polarization source in CAMB's hierarchy convention. */
static inline real_t equation_polarization_source(real_t intensity_quadrupole, real_t electric_quadrupole) {
  return data.cosmology.photon_quadrupole_pol_scale * intensity_quadrupole +
         data.cosmology.photon_quadrupole_e_coupling * electric_quadrupole;
}

/** Rate of change of the diffusion variance 1/k_D^2 per conformal Mpc.
 * The two contributions describe heat conduction and photon viscosity. */
static inline real_t equation_photon_diffusion_rate(real_t loading, real_t opacity) {
  const real_t viscosity_factor = REAL_C(16.) / 15.;
  const real_t diffusion_denominator = 6.;
  real_t ratio = loading / (1. + loading);
  real_t viscosity = viscosity_factor / (1. + loading);
  return (ratio * ratio + viscosity) / (diffusion_denominator * opacity);
}

/** CAMB ThermoData holds exp(-tau) finite in the optically thick tail. */
static inline real_t equation_camb_transmission(real_t tau) {
  return tau > data.cmb_history.transmission_tau_cut ? data.cmb_history.opaque_transmission : real_exp(-tau);
}

/** Present Thomson opacity in inverse Mpc per electron per hydrogen atom. */
static inline real_t equation_thomson_opacity_today(real_t hydrogen_m3) {
  return hydrogen_m3 * data.late.thomson_area_m2 * (data.units.megaparsec_km * data.units.meters_per_km);
}

/** Start the tanh ionization profile at a fixed number of widths above
 * the central redshift, joining the residual recombination history. */
static inline real_t equation_reionization_start_z(real_t midpoint, real_t width) {
  return midpoint + data.cmb_history.tanh_extent_widths * width;
}

/** Fourier transform of a unit spherical top hat at x = kR.
 * At small x use the analytic even series of 3 j_1(x)/x. */
static inline real_t equation_tophat_window(real_t x) {
  if (real_fabs(x) < data.camb_numerical.matter_window_series_transition) {
    real_t x2 = x * x;
    const tophat_series_t* series = &data.tophat;
    return 1. + x2 * (series->quadratic + x2 * (series->quartic + x2 * series->sextic));
  }
  return 3. * ((real_sin(x) / x - real_cos(x)) / x) / x;
}

/** Return x W'(x) for the spherical top hat, given W(x). */
static inline real_t equation_tophat_log_derivative(real_t x, real_t window) {
  if (real_fabs(x) < data.camb_numerical.matter_window_series_transition) {
    real_t x2 = x * x;
    const tophat_series_t* series = &data.tophat;
    return x2 * (2. * series->quadratic + x2 * (4. * series->quartic + 6. * x2 * series->sextic));
  }
  return 3. * (real_sin(x) / x - window);
}

/** Critical mass density at H = 100 km s^-1 Mpc^-1, in kg m^-3. */
static inline real_t equation_critical_density100_si(void) {
  const real_t hubble = equation_hubble_per_second(data.units.hubble_100_km_s_mpc);
  return equation_critical_density_si(hubble, data.late.gravitation_si);
}

/** Photon blackbody energy density in J m^-3. */
static inline real_t equation_photon_energy_density_si(real_t temperature) {
  return data.cosmology.stefan_boltzmann_prefactor *
         real_pow(data.late.boltzmann_j_k * temperature, data.cosmology.blackbody_energy_temperature_power) /
         real_pow(equation_light_speed_si() * data.late.hbar_j_s, 3.);
}

static inline real_t equation_omega_photon(real_t temperature) {
  const real_t c = equation_light_speed_si();
  return equation_photon_energy_density_si(temperature) / (c * c) / equation_critical_density100_si();
}

/** Return the physical number density at scale factor `a` given `density_today`. */
static inline real_t equation_number_density(real_t density_today, real_t a) { return density_today / (a * a * a); }

/** Return P(k) / Delta^2(k) for positive `k` in Mpc^-1. */
static inline real_t equation_dimensional_power_factor(real_t k) { return data.math.two_pi_squared / k / k / k; }

/** Dimensional power per unit primordial curvature power. The field
 * transfers are raw CAMB amplitudes, before division by k squared. */
static inline real_t equation_matter_cross_factor(real_t k, real_t first, real_t second) {
  return equation_dimensional_power_factor(k) * first * second;
}

static inline real_t equation_log_grid_point(real_t first, real_t step, size_t i) {
  return first * real_exp((real_t)i * step);
}

/* All angular spectra are raw C_ell unless explicitly weighted. */
static inline real_t equation_cmb_microkelvin(real_t temperature) {
  return temperature * data.units.microkelvin_per_kelvin;
}

/** Magnitude of the scalar angular Laplacian eigenvalue. */
static inline real_t equation_ell_factor(real_t ell) { return ell * (ell + 1.); }

static inline real_t equation_spin_two_factor(real_t ell) { return (ell - 1.) * (ell + 2.); }

/** Square root of (ell+2)!/(ell-2)! for ell >= 2. */
static inline real_t equation_spin_two_norm(real_t ell) {
  return real_sqrt(equation_spin_two_factor(ell) * equation_ell_factor(ell));
}

static inline real_t equation_cl_to_dl(real_t ell) { return equation_ell_factor(ell) / data.math.two_pi; }

static inline real_t equation_dl_to_cl(real_t ell) { return (data.math.two_pi / ell) / (ell + 1.); }

/** Weight applied to raw C_ell^(phi phi) by CAMB and the PR3 lensing
 * likelihood. */
static inline real_t equation_lens_potential_weight(real_t ell) {
  const real_t factor = equation_ell_factor(ell);
  return factor * factor / data.math.two_pi;
}

/** Return the factor converting fractional-temperature C_ell to D_ell in uK^2.
 * @param ell Angular multipole.
 * @param temperature Present CMB temperature in kelvin.
 */
static inline real_t equation_temperature_dl_factor(real_t ell, real_t temperature) {
  const real_t microkelvin = equation_cmb_microkelvin(temperature);

  return microkelvin * microkelvin * equation_cl_to_dl(ell);
}

/** Pressure-to-density ratio of a CPL component. */
static inline real_t equation_cpl_w(real_t a, real_t w0, real_t wa) { return w0 + wa * (1. - a); }

/** Axion effective sound speed with scale = 2 a^(2-6 w_n) frequency^2. */
static inline real_t equation_axion_sound_speed2(real_t n, real_t scale, real_t k) {
  return (scale * (n - 1.) + k * k) / (scale * (n + 1.) + k * k);
}

/** Return a^4 rho_DE(a) / rho_DE(1) for the CPL equation of state.
 * @param a Positive scale factor.
 * @param w0 Present dark-energy equation of state.
 * @param wa CPL evolution coefficient, with w(a) = w0 + wa (1 - a).
 */
static inline real_t equation_cpl_density_scaled_a4(real_t a, real_t w0, real_t wa) {
  return real_exp((1. - 3. * (w0 + wa)) * real_log(a) - 3. * wa * (1. - a));
}

/** Return the energy density of one relativistic neutrino species per photon.
 */
static inline real_t equation_neutrino_photon_density_ratio(void) {
  return data.cosmology.fermion_boson_stat_factor * data.cosmology.neutrino_temp_ratio_four_thirds;
}

/** Instantaneous-decoupling neutrino temperature k_B T_nu in eV. */
static inline real_t equation_neutrino_temperature_ev(real_t temperature) {
  const real_t ratio = data.cosmology.neutrino_temp_ratio_cbrt;
  return data.late.boltzmann_j_k * temperature * ratio / data.late.electronvolt_j;
}

/** Invert the nonrelativistic Fermi density for a specified Omega_nu h^2.
 * This is the effective mass sum, including the cube of the heating factor. */
static inline real_t equation_neutrino_density_mass_ev(real_t temperature, real_t omega_nu) {
  const real_t relativistic = equation_omega_photon(temperature) * equation_neutrino_photon_density_ratio();
  const real_t i2 = data.cosmology.neutrino_number_integral_i2;
  const real_t i3 = data.camb_neutrino.fermi_dirac_integral;
  return omega_nu * equation_neutrino_temperature_ev(temperature) * i3 / (relativistic * i2);
}

/** Neutral hydrogen density in m^-3 at a = 1. */
static inline real_t equation_hydrogen_density_today(real_t omega_b, real_t helium_y) {
  return equation_critical_density100_si() * omega_b * hydrogen_mass_fraction(helium_y) /
         data.atomic.hydrogen_atom_mass_kg;
}

/** Return the SI Compton temperature exchange coefficient in s^-1 K^-4.
 * Multiply by T_gamma^4 and the electron-to-particle ratio for the rate.
 */
static inline real_t equation_compton_temperature_prefactor(void) {
  const real_t light = equation_light_speed_si();
  const real_t radiation = equation_photon_energy_density_si(1.);

  return 8. * data.late.thomson_area_m2 * radiation / (3. * data.atomic.electron_mass_kg * light);
}

/** CAMB baryon pressure closure before reionization. Use the temperature
 * lag only where Compton exchange is resolved. H and the present Compton
 * coefficient are in s^-1 and the result is in units of c^2. */
static inline real_t equation_baryon_sound_speed2(real_t helium_y, real_t cmb_today_k, real_t compton_today_s, real_t a,
                                                  real_t hubble_s, real_t xe, real_t temperature_k) {
  real_t electrons = hydrogen_mass_fraction(helium_y) * xe;
  real_t particles = equation_neutral_particles_per_nucleon(helium_y) + electrons;
  real_t lag = cmb_today_k - a * temperature_k;
  real_t derivative = -2. * temperature_k;
  if (lag > data.cmb_history.gas_temperature_lag_k) {
    real_t a2 = a * a;
    real_t coupling = compton_today_s * (electrons / particles) / (a2 * a2 * hubble_s);
    derivative += coupling * (lag / a);
  }
  return equation_baryon_thermal_factor() * particles * (temperature_k - derivative / 3.);
}

/** Regular small-x expansion of j_ell with a caller-supplied term limit. */
static inline real_t equation_bessel_series(unsigned ell, real_t x, size_t terms) {
  real_t leading = 1., term = 1., sum = 1.;

  for (unsigned order = 1; order <= ell; ++order) leading *= x / (REAL_C(2.) * order + REAL_C(1.));
  for (size_t i = 1; i < terms; ++i) {
    term *= -x * x / (REAL_C(2.) * i * (REAL_C(2.) * ell + REAL_C(2.) * i + REAL_C(1.)));
    sum += term;
    if (real_fabs(term) <= REAL_EPSILON * real_fabs(sum)) break;
  }
  return leading * sum;
}

/** Adjacent spherical Bessel orders for finite, positive x.
 * The same three-term relation steps either upward or downward. */
static inline real_t equation_bessel_step(real_t ell, real_t x, real_t current, real_t neighbor) {
  return ((2. * ell + 1.) / x) * current - neighbor;
}

/** Multiple orders at one radius share 1/x. */
static inline real_t equation_bessel_step_inverse(int ell, real_t inverse_x, real_t current, real_t neighbor) {
  return (2 * ell + 1) * inverse_x * current - neighbor;
}

/** Write the temperature integral as A(l) j_l + B j_(l+1).
 * Substituting j'_l and j''_l in M j_l - D j'_l - Q (j_l + 3 j''_l)
 * leaves only the first coefficient dependent on the multipole. */
typedef struct {
  real_t constant, linear, quadratic, adjacent;
} equation_temperature_weights_t;

static inline equation_temperature_weights_t equation_temperature_weights(real_t monopole, real_t dipole, real_t quad,
                                                                          real_t inverse_x) {
  real_t anisotropy = 3. * quad * inverse_x;
  return (equation_temperature_weights_t){.constant = monopole + 2. * quad,
                                          .linear = dipole * inverse_x,
                                          .quadratic = anisotropy * inverse_x,
                                          .adjacent = dipole - 2. * anisotropy};
}

static inline real_t equation_temperature_radial(equation_temperature_weights_t w, int ell, real_t j, real_t next) {
  real_t coefficient = w.constant - ell * (w.linear + (ell - 1) * w.quadratic);
  return coefficient * j + w.adjacent * next;
}

/** Radial derivatives from j_ell and j_(ell+1), away from x = 0. */
static inline void equation_bessel_derivatives(real_t ell, real_t x, real_t j, real_t next, real_t* first,
                                               real_t* second) {
  const real_t ratio = ell / x;
  *first = ratio * j - next;
  *second = (ratio * ((ell - 1.) / x) - 1.) * j + 2. * next / x;
}

/** Reproduce a discrete CAMB 1.6.6 mesh decision. Its binary64 grid
 * coordinates can straddle an integer after a reciprocal. Round the
 * coordinate in binary128 before testing the integer boundary, and keep
 * all integration points, weights and physical quantities at full precision. */
static inline real_t equation_camb_grid_coordinate(real_t x) {
  enum { reference_significand_bits = 53 };
  int exponent;
  real_t fraction = real_frexp(x, &exponent);
  real_t significand = real_rint(real_ldexp(fraction, reference_significand_bits));
  return real_ldexp(significand, exponent - reference_significand_bits);
}

/** Unless explicitly assigned, angular resolution follows the evolution
 * boost. Zero-initialized C callers use the baseline resolution. */
static inline real_t equation_camb_angular_boost(real_t global, real_t angular) {
  return angular != 0. ? angular : real_fmax(CAMB_MIN_BOOST, global);
}

/** Highest wavenumber that can enter a transfer run. Initialize the
 * thermodynamic splines for a full extra log interval on a regular grid,
 * or for the allowed high-k margin on the acoustic grid. */
static inline real_t equation_transfer_thermal_limit(real_t maximum, unsigned per_log) {
  real_t margin = per_log ? real_exp(REAL_C(1.) / per_log) : data.cmb_history.nonlinear_k_overshoot;
  return maximum * margin;
}

/** CAMB_GetResults raises the scalar cutoff before SetParams combines it
 * with the tensor cutoff. Use the implicit tensor support only in a run
 * without an explicit tensor grid. */
static inline real_t equation_camb_scalar_support(int lmax, real_t requested, real_t tensor_phase) {
  real_t floor_phase = data.camb_sampling.scalar_phase_floor * real_fmin(lmax, data.camb_sampling.scalar_floor_end);
  return real_fmax(requested,
                   real_fmax(tensor_phase > 0. ? tensor_phase : data.camb_sampling.tensor_phase_floor, floor_phase));
}

static inline real_t equation_camb_scalar_phase(int lmax, real_t requested) {
  return equation_camb_scalar_support(lmax, requested, 0.);
}

/** Vector sources use the scalar phase input, without the scalar-only
 * projection floor. CAMB still applies the default tensor support. */
static inline real_t equation_camb_vector_phase(real_t requested) {
  return real_fmax(data.camb_sampling.tensor_phase_floor, requested);
}

/** Photon mean-free-path threshold shared by vector and tensor modes. */
static inline real_t equation_spin_tight_ratio(real_t k, real_t today) {
  return k > data.camb_numerical.tight_coupling_k_factor / today ? data.camb_numerical.tight_coupling_ratio_fast
                                                                 : data.camb_numerical.tight_coupling_ratio_slow;
}

static inline int equation_vector_free_streaming(real_t k, real_t eta, real_t opacity, real_t threshold) {
  return opacity < k / threshold || (opacity < REAL_C(1.) / (threshold * eta) &&
                                     opacity < data.camb_numerical.tight_coupling_release_k_factor * k);
}

/** Default k eta_0 cutoff in CAMB parameter files for tensor spectra. */
static inline real_t equation_camb_tensor_phase(int lmax) {
  return real_fmax(data.camb_sampling.tensor_min_phase, data.camb_sampling.tensor_phase_per_ell * lmax);
}

/** End of tensor or vector time evolution at fixed wavenumber. */
static inline real_t equation_camb_spin_cutoff(real_t phase, real_t boost, int tensor) {
  if (tensor) return boost * phase / data.camb_sampling.tensor_source_divisor;
  real_t limit =
      boost * real_fmax(data.camb_sampling.vector_min_phase, phase) / data.camb_sampling.vector_source_divisor;
  if (phase < data.camb_sampling.vector_phase_limit && boost < data.camb_sampling.vector_boost_limit)
    limit *= data.camb_sampling.vector_low_phase_factor;
  return limit;
}

/** CAMB's IntTolBoost = 1 default for time source evolution. */
static inline real_t equation_camb_mode_tolerance(real_t boost) {
  return data.camb_hierarchy.mode_tolerance / real_exp(boost - 1.);
}

/** First Limber multipole in CAMB's CMB-only UseLimber branch.
 * Without redshift windows the inequality is strict. LimberBoost = 1. */
static inline unsigned equation_cmb_limber_start(real_t accuracy) {
  real_t threshold = data.cmb_projection.limber_ell_scale * real_sqrt(accuracy);
  return (unsigned)real_floor(threshold) + 1;
}

/** Lensing-potential source between last scattering and the observer.
 * Supply comoving transverse distances in Mpc, in the same curvature geometry.
 */
static inline real_t equation_lensing_source(real_t weyl, real_t separation, real_t source_distance,
                                             real_t observer_distance) {
  return -2. * weyl * (separation / source_distance) / observer_distance;
}

#endif
