#ifndef EQUATIONS_H
#define EQUATIONS_H

#include <constants.h>
#include <helpers/real.h>

static const real_t helium_fit_temperatures_k[2] = HELIUM_FIT_TEMPERATURES_K_VALUES;
static const helium_lines_t helium_lines[2] = HELIUM_LINES_VALUES;

/** Evaluate a polynomial by Horner's rule.
 * @param c Coefficients in ascending powers, including the constant.
 * @param degree Highest power present.
 * @param x Evaluation point.
 * @return Polynomial value at @p x.
 */
static inline real_t equation_polynomial(const real_t* c, size_t degree, real_t x) {
  real_t result = c[degree];
  while (degree) result = result * x + c[--degree];
  return result;
}

/** Interpolate between two endpoint values.
 * @param left Value at the left endpoint.
 * @param right Value at the right endpoint.
 * @param fraction Fractional position from left to right.
 * @return Weighted value, equal to @p left at zero and @p right at one.
 */
static inline real_t equation_linear(real_t left, real_t right, real_t fraction) {
  return left + fraction * (right - left);
}

/** Cubic Hermite interpolant with endpoint derivatives in axis units.
 * @param width Positive interval width in axis units.
 * @param fraction Fractional position from left to right.
 * @param left Value at the left endpoint.
 * @param right Value at the right endpoint.
 * @param slope_left First derivative at the left endpoint.
 * @param slope_right First derivative at the right endpoint.
 * @return Cubic value at the requested position.
 */
static inline real_t equation_hermite(real_t width, real_t fraction, real_t left, real_t right, real_t slope_left,
                                      real_t slope_right) {
  real_t secant = (right - left) / width;
  return equation_linear(left, right, fraction) +
         width * fraction * (1. - fraction) *
             ((1. - fraction) * (slope_left - secant) - fraction * (slope_right - secant));
}

/** Cubic between two spline knots, with t the fraction towards the right.
 * @param width Positive interval width in axis units.
 * @param t Fractional position from left to right.
 * @param left Value at the left endpoint.
 * @param right Value at the right endpoint.
 * @param d2_left Second derivative at the left endpoint.
 * @param d2_right Second derivative at the right endpoint.
 * @return Interpolated value of the spline.
 */
static inline real_t equation_spline_value(real_t width, real_t t, real_t left, real_t right, real_t d2_left,
                                           real_t d2_right) {
  real_t u = 1. - t;
  return u * left + t * right + width * width / 6. * ((u * u * u - u) * d2_left + (t * t * t - t) * d2_right);
}

/** Value and second-derivative weights shared by all orders on one spline interval. */
typedef struct {
  real_t left, right, curvature_left, curvature_right;
} spline_weights_t;

/** Combine cubic interpolation and a quadrature weight.
 * @param width Positive distance between the bracketing knots.
 * @param left Linear weight at the left knot, one minus the fractional position.
 * @param measure Integration weight, or unity for pure interpolation.
 * @return Coefficients applied to values and curvatures at both knots.
 */
static inline spline_weights_t equation_spline_weights(real_t width, real_t left, real_t measure) {
  real_t right = 1. - left;
  spline_weights_t weights = {.left = left * measure, .right = right * measure};
  weights.curvature_left = (left * left - 1.) * weights.left * width * width / 6.;
  weights.curvature_right = (right * right - 1.) * weights.right * width * width / 6.;
  return weights;
}

/** Apply reusable interpolation weights to one pair of adjacent knots.
 * @param weights Coefficients from equation_spline_weights.
 * @param values Values at the left and right knots.
 * @param second Corresponding second derivatives.
 * @return Weighted cubic interpolation.
 */
static inline real_t equation_apply_spline(const spline_weights_t* weights, const real_t* values,
                                           const real_t* second) {
  return weights->left * values[0] + weights->right * values[1] + weights->curvature_left * second[0] +
         weights->curvature_right * second[1];
}

/** Differentiate one cubic spline segment.
 * @param width Positive interval width in axis units.
 * @param t Fractional position from left to right.
 * @param left Value at the left endpoint.
 * @param right Value at the right endpoint.
 * @param d2_left Second derivative at the left endpoint.
 * @param d2_right Second derivative at the right endpoint.
 * @return First derivative with respect to the original axis.
 */
static inline real_t equation_spline_derivative(real_t width, real_t t, real_t left, real_t right, real_t d2_left,
                                                real_t d2_right) {
  real_t u = 1. - t;
  return (right - left) / width + width / 6. * ((1. - 3. * u * u) * d2_left + (3. * t * t - 1.) * d2_right);
}

/** Integrate a cubic spline segment from its endpoint curvatures.
 * @param width Positive interval width in axis units.
 * @param left Value at the left endpoint.
 * @param right Value at the right endpoint.
 * @param d2_left Second derivative at the left endpoint.
 * @param d2_right Second derivative at the right endpoint.
 * @return Exact integral over the interval.
 */
static inline real_t equation_spline_integral(real_t width, real_t left, real_t right, real_t d2_left,
                                              real_t d2_right) {
  return width * (.5 * (left + right) - width * width / 24. * (d2_left + d2_right));
}

/** Sum a cubic spline segment at unit spacing, giving each endpoint half
 * weight. The curvature correction follows by summing the cubic basis.
 * @param width Positive integer number of unit intervals.
 * @param left Value at the left endpoint.
 * @param right Value at the right endpoint.
 * @param d2_left Second derivative at the left endpoint.
 * @param d2_right Second derivative at the right endpoint.
 * @return Discrete segment sum with trapezoidal endpoint weights.
 */
static inline real_t equation_spline_unit_sum(real_t width, real_t left, real_t right, real_t d2_left,
                                              real_t d2_right) {
  return width * (.5 * (left + right) - (width * width - 1.) / 24. * (d2_left + d2_right));
}

/* Unit conversions and background expansion. Densities denoted by omega
 * are physical densities Omega h^2. Conformal distances are in Mpc. */

/** Normalize the Hubble rate by the conventional H100 scale.
 * @param hubble_km_s_mpc Hubble rate in km/s/Mpc.
 * @return Dimensionless Hubble parameter h.
 */
static inline real_t equation_reduced_hubble(real_t hubble_km_s_mpc) { return hubble_km_s_mpc / HUBBLE_100_KM_S_MPC; }

/** Convert a present-day curvature fraction to geometric curvature.
 * @param hubble_km_s_mpc Present Hubble rate in km/s/Mpc.
 * @param omega_k Present curvature fraction Omega_K.
 * @return K in inverse square Mpc, positive for closed models.
 */
static inline real_t equation_spatial_curvature(real_t hubble_km_s_mpc, real_t omega_k) {
  const real_t inverse_distance = hubble_km_s_mpc / LIGHT_SPEED_KM_S;
  return -omega_k * inverse_distance * inverse_distance;
}

/** Stable evaluation of sqrt(x^2-y^2) for x >= y >= 0.
 * @param x Larger nonnegative magnitude.
 * @param y Smaller nonnegative magnitude.
 * @return Nonnegative square root of the difference of squares.
 */
static inline real_t equation_root_difference(real_t x, real_t y) { return real_sqrt(x - y) * real_sqrt(x + y); }

/** Check the closed-universe harmonic lattice allowing for rounding.
 * @param order Dimensionless candidate order.
 * @return Nearest admissible integer order, or NaN off the lattice.
 */
static inline real_t equation_closed_harmonic(real_t order) {
  real_t nearest = real_round(order);
  real_t tolerance = CMB_PROJECTION_MODE_TOLERANCE_EPS * REAL_EPSILON * nearest;
  return real_isfinite(order) && nearest >= CAMB_FIRST_CLOSED_MODE && real_fabs(order - nearest) <= tolerance ? nearest
                                                                                                              : NAN;
}

/** Convert the physical wavenumber to the hyperspherical radial mode.
 * Scalar q^2 = k^2 + K, tensor q^2 = k^2 + 3 K. Only closed harmonics have a
 * finite upper bound on ell. Rejects a mode off the integer lattice.
 * @param k Physical wavenumber in Mpc^-1.
 * @param curvature Spatial curvature K in Mpc^-2 (positive for closed models).
 * @param tensor Nonzero for tensor modes, zero for scalar modes.
 * @param nu Output integer closed harmonic order, or INFINITY when not closed.
 * @return Radial wavenumber q in Mpc^-1, or NAN if invalid. */
static inline real_t equation_cmb_radial_mode(real_t k, real_t curvature, int tensor, real_t* nu) {
  *nu = INFINITY;
  if (curvature == 0.) return k;
  real_t inverse_radius = real_sqrt(real_fabs(curvature));
  real_t cutoff = tensor ? MATH_SQRT_THREE * inverse_radius : inverse_radius;
  if (curvature < 0.) return k > cutoff ? equation_root_difference(k, cutoff) : NAN;
  real_t order = real_hypot(k, cutoff) / inverse_radius;
  *nu = equation_closed_harmonic(order);
  return *nu * inverse_radius;
}

/** Convert a radial eigenvalue q to physical scalar k without subtracting
 * nearly equal squares. For closed modes the input lies on q = nu sqrt(K).
 * @param q Radial wavenumber in inverse Mpc.
 * @param curvature Spatial curvature K in inverse square Mpc.
 * @return Physical scalar wavenumber in inverse Mpc.
 */
static inline real_t equation_scalar_wavenumber(real_t q, real_t curvature) {
  if (curvature == 0.) return q;
  real_t inverse_radius = real_sqrt(real_fabs(curvature));
  return curvature > 0. ? equation_root_difference(q, inverse_radius) : real_hypot(q, inverse_radius);
}

/** Evaluate a discrete closed scalar mode.
 * @param nu Integer harmonic order, at least three.
 * @param curvature Positive curvature in inverse square Mpc.
 * @return Physical wavenumber in inverse Mpc.
 */
static inline real_t equation_closed_scalar_k(real_t nu, real_t curvature) {
  return real_sqrt(curvature) * real_sqrt((nu - 1.) * (nu + 1.));
}

/** Physical k for the radial eigenvalue used in the angular transfer.
 * A tensor wave carries two more powers of the curvature shift than a
 * scalar. In either case q, not k, sets the projection phase.
 * @param q Radial wavenumber in inverse Mpc.
 * @param curvature Spatial curvature K in inverse square Mpc.
 * @param tensor Nonzero for tensor modes, zero for scalar modes.
 * @return Physical wavenumber in inverse Mpc.
 */
static inline real_t equation_cmb_wavenumber(real_t q, real_t curvature, int tensor) {
  if (curvature > 0. && !tensor) {
    real_t nu = equation_closed_harmonic(q / real_sqrt(curvature));
    return equation_closed_scalar_k(nu, curvature);
  }
  return equation_scalar_wavenumber(q, tensor ? 3. * curvature : curvature);
}

/** Curvature coupling to the next tensor multipole in CAMB's Kft.
 * The ratio is K/k^2. The coupling vanishes at ell = nu - 1 in closed space.
 * @param ratio Ratio K/k².
 * @param ell Angular multipole.
 * @return Dimensionless coupling to the next angular order.
 */
static inline real_t equation_tensor_coupling(real_t ratio, real_t ell) {
  return 1. - ratio * ((ell + 1.) * (ell + 1.) - 3.);
}

/** CAMB's curved-space scalar and tensor primordial integration measures.
 * q and dq are radial wavenumbers in Mpc^-1. The scalar eigenvalue k_s^2
 * is q^2-K, including in the denominator of the tensor measure.
 * @param q Radial wavenumber in inverse Mpc.
 * @param dq Radial cell width in inverse Mpc.
 * @param curvature Spatial curvature K in inverse square Mpc.
 * @param tensor Nonzero for tensor modes, zero for scalar modes.
 * @return Dimensionless integration weight for the primordial power.
 */
static inline real_t equation_cmb_mode_weight(real_t q, real_t dq, real_t curvature, int tensor) {
  if (curvature == 0.) return dq / q;
  real_t scalar_k = equation_scalar_wavenumber(q, curvature);
  if (tensor) return (dq / q) * (1. - 2. * (curvature / scalar_k) / scalar_k);
  return (q / scalar_k) * (dq / scalar_k);
}

/** Node weight of a trapezoid rule including half-width endpoint cells.
 * @param x Increasing grid coordinates.
 * @param count Number of coordinates.
 * @param i Index of the current node.
 * @param stride Positive index spacing between integration nodes.
 * @return Effective interval width at the selected node.
 */
static inline real_t equation_trapezoid_width(const real_t* x, size_t count, size_t i, size_t stride) {
  size_t lo = i < stride ? i : i - stride;
  size_t hi = count - i <= stride ? i : i + stride;
  return .5 * (x[hi] - x[lo]);
}

/** Scalar field energy density, kinetic plus potential. With a conformal
 * velocity phi' and a^2 V this returns a^2 rho in the same units.
 * @param velocity Field derivative in the chosen time coordinate.
 * @param potential Potential energy with matching time normalization.
 * @return Kinetic plus potential energy density in the supplied normalization.
 */
static inline real_t equation_scalar_field_energy(real_t velocity, real_t potential) {
  return .5 * velocity * velocity + potential;
}

/** Kahan accumulation for oscillatory cross spectra and likelihoods.
 * @param value Term to accumulate.
 * @param sum Running sum updated in place.
 * @param correction Rounding correction updated in place, initially zero.
 */
static inline void equation_compensated_add(real_t value, real_t* sum, real_t* correction) {
  real_t y = value - *correction;
  real_t next = *sum + y;
  *correction = (next - *sum) - y;
  *sum = next;
}

/** Map line-of-sight distance to transverse distance in a constant-curvature space.
 * @param curvature Spatial curvature K in inverse square Mpc.
 * @param distance Radial comoving distance in Mpc.
 * @return Transverse comoving distance in Mpc.
 */
static inline real_t equation_transverse_distance(real_t curvature, real_t distance) {
  if (curvature == 0.) return distance;
  real_t inverse_radius = real_sqrt(real_fabs(curvature));
  real_t angle = inverse_radius * distance;
  return (curvature > 0. ? real_sin(angle) : real_sinh(angle)) / inverse_radius;
}

/** Invert the dimensionless transverse radius on its principal branch.
 * @param sign Positive for closed, negative for open and zero for flat geometry.
 * @param radius Transverse radius in curvature units.
 * @return Dimensionless radial distance.
 */
static inline real_t equation_radial_angle(int sign, real_t radius) {
  if (sign == 0) return radius;
  return sign > 0 ? real_asin(radius) : real_asinh(radius);
}

/** Logarithmic radial derivative S_K'(eta)/S_K(eta) in the hierarchy closure.
 * @param curvature Spatial curvature K in inverse square Mpc.
 * @param eta Conformal time in Mpc.
 * @return Logarithmic derivative in inverse Mpc.
 */
static inline real_t equation_radial_inverse(real_t curvature, real_t eta) {
  if (curvature == 0.) return REAL_C(1.) / eta;
  real_t inverse_radius = real_sqrt(real_fabs(curvature));
  real_t chi = inverse_radius * eta;
  return inverse_radius / (curvature < 0. ? real_tanh(chi) : real_tan(chi));
}

/** Compute the isolated third mass for a trial lightest eigenstate.
 * @param lightest_ev Lightest mass in eV (m1 for normal, m3 for inverted ordering).
 * @param inverted Nonzero for inverted mass ordering.
 * @return Third mass eigenvalue in eV.
 */
static inline real_t equation_neutrino_third_mass(real_t lightest_ev, int inverted) {
  return inverted ? lightest_ev : real_sqrt(lightest_ev * lightest_ev + NEUTRINO_DELTA31_EV2);
}

/** Sum the three distinct mass eigenvalues before combining the solar pair.
 * @param lightest_ev Lightest mass in eV.
 * @param inverted Nonzero for inverted mass ordering.
 * @return Total mass in eV.
 */
static inline real_t equation_neutrino_mass_sum(real_t lightest_ev, int inverted) {
  real_t first_squared = lightest_ev * lightest_ev + (inverted ? NEUTRINO_DELTA31_EV2 : 0.);
  real_t first = inverted ? real_sqrt(first_squared) : lightest_ev;
  return first + real_sqrt(first_squared + NEUTRINO_DELTA21_EV2) + equation_neutrino_third_mass(lightest_ev, inverted);
}

/** Infer neutrino heating from the relativistic density.
 * @param degeneracy Radiation density in massless-species units.
 * @param species Positive number of particles sharing the heating.
 * @return Temperature relative to instantaneous decoupling.
 */
static inline real_t equation_neutrino_heating(real_t degeneracy, unsigned species) {
  return real_pow(degeneracy / species, REAL_C(1.) / BLACKBODY_TEMPERATURE_EXPONENT);
}

/** Evaluate the velocity of a thermal momentum bin.
 * @param a Scale factor normalized to one today.
 * @param mass_ratio Rest energy divided by today's neutrino thermal energy.
 * @param q Comoving momentum in thermal units.
 * @return Speed in units of c.
 */
static inline real_t equation_neutrino_speed(real_t a, real_t mass_ratio, real_t q) {
  return REAL_C(1.) / real_hypot(1., a * mass_ratio / q);
}

/** Logarithmic pressure response for the integrated massive-neutrino fluid.
 * @param am Dimensionless product of scale factor and present mass-to-temperature ratio.
 * @param w Background pressure divided by energy density.
 * @return Minus the logarithmic scale-factor derivative of pressure divided by density.
 */
static inline real_t equation_neutrino_pressure_response(real_t am, real_t w) {
  real_t correction = CAMB_NEUTRINO_PRESSURE_SCALE * am * am * (am + CAMB_NEUTRINO_PRESSURE_NUMERATOR) /
                      (am + CAMB_NEUTRINO_PRESSURE_DENOMINATOR);
  return w * (5. - 1. / (1. + correction));
}

/** Static neutrino density response to a Newtonian potential.
 * @param am Dimensionless product of scale factor and present mass-to-temperature ratio.
 * @return Effective squared sound speed in units of c².
 */
static inline real_t equation_neutrino_static_sound2(real_t am) {
  real_t fit = CAMB_NEUTRINO_SOUND_NUMERATOR / (am * (am + CAMB_NEUTRINO_SOUND_LINEAR) + CAMB_NEUTRINO_SOUND_OFFSET);
  return REAL_C(1.) / (3. + am * am * (CAMB_NEUTRINO_INVERSE_MOMENTUM2 - fit));
}

/** Radiation-era expansion parameter used in the initial mode series.
 * @param omega_m Physical matter density Omega_m h².
 * @param omega_r Physical radiation density Omega_r h².
 * @param eta Conformal time in Mpc.
 * @return Dimensionless matter correction in the radiation-era series.
 */
static inline real_t equation_early_matter_parameter(real_t omega_m, real_t omega_r, real_t eta) {
  return HUBBLE100_OVER_C_MPC_INV * omega_m * eta / real_sqrt(omega_r);
}

/** Ratio of baryon to photon inertia R = 3 rho_b / (4 rho_gamma).
 * @param omega_b Physical baryon density Omega_b h².
 * @param omega_gamma Physical photon density Omega_gamma h².
 * @param a Scale factor normalized to one today.
 * @return Dimensionless inertia ratio R.
 */
static inline real_t equation_baryon_loading(real_t omega_b, real_t omega_gamma, real_t a) {
  return BARYON_PHOTON_SOUND_FACTOR * omega_b * a / omega_gamma;
}

/** Evaluate the sound speed in the tightly coupled photon-baryon fluid.
 * @param loading Baryon-to-photon inertia ratio R.
 * @return Sound speed in units of c.
 */
static inline real_t equation_photon_baryon_sound_speed(real_t loading) {
  return REAL_C(1.) / real_sqrt(3. * (1. + loading));
}

/** Count neutral atoms in a hydrogen and helium mixture.
 * @param helium_y Primordial helium mass fraction.
 * @return Number of particles per nucleon.
 */
static inline real_t equation_neutral_particles_per_nucleon(real_t helium_y) {
  return 1. - HELIUM_ELECTRON_NUCLEON_FACTOR * helium_y;
}

/** Hydrogen share of a primordial hydrogen and helium mixture.
 * @param helium_y Helium mass fraction in [0, 1].
 * @return Fraction of the mass in hydrogen.
 */
static inline real_t hydrogen_mass_fraction(real_t helium_y) { return 1. - helium_y; }

/** Helium nuclei per hydrogen nucleus, using the CAMB atomic masses.
 * @param helium_y Helium mass fraction in [0, 1).
 * @return Number ratio of helium to hydrogen.
 */
static inline real_t helium_to_hydrogen_number_ratio(real_t helium_y) {
  return helium_y / (HELIUM_HYDROGEN_MASS_RATIO * hydrogen_mass_fraction(helium_y));
}

/** Evaluate the hydrogen case-B recombination fit.
 * @param temperature Gas temperature in kelvin.
 * @return Capture coefficient in cubic metres per second.
 */
static inline real_t equation_hydrogen_capture(real_t temperature) {
  real_t t = temperature / HYDROGEN_RATES_ALPHA_TEMPERATURE_K;

  return HYDROGEN_RATES_ALPHA_M3_S * real_pow(t, HYDROGEN_RATES_ALPHA_B) /
         (1. + HYDROGEN_RATES_ALPHA_C * real_pow(t, HYDROGEN_RATES_ALPHA_D));
}

/** Evaluate a neutral helium recombination fit.
 * @param line_index Index of the helium line in the atomic rate table.
 * @param temperature Gas temperature in kelvin.
 * @return Capture coefficient in cubic metres per second.
 */
static inline real_t equation_helium_capture(size_t line_index, real_t temperature) {
  real_t s = real_sqrt(temperature / helium_fit_temperatures_k[0]);
  real_t t = real_sqrt(temperature / helium_fit_temperatures_k[1]);
  real_t p = helium_lines[line_index].alpha_power;

  return helium_lines[line_index].alpha_m3_s / (s * real_pow(1. + s, 1. - p) * real_pow(1. + t, 1. + p));
}

/** Express a photon energy as a thermal temperature.
 * @param inverse_m Spectroscopic wavenumber in inverse metres.
 * @return Equivalent temperature in kelvin.
 */
static inline real_t equation_wavenumber_kelvin(real_t inverse_m) { return WAVENUMBER_TO_K_M * inverse_m; }

/** Return the fraction absorbed at `optical_depth`, including the thin limit.
 * @param optical_depth Line optical depth.
 * @return Absorbed fraction `1 - exp(-optical_depth)`.
 */
static inline real_t equation_absorbed_fraction(real_t optical_depth) { return -real_expm1(-optical_depth); }

/** Integrate dy/ds = equilibrium(s) - y exactly for a linear equilibrium.
 * @param value Initial perturbation.
 * @param depth Integrated nonnegative relaxation rate over the time step.
 * @param left Equilibrium at the start of the interval.
 * @param right Equilibrium at the end of the interval.
 * @return Final perturbation, including the zero-rate and stiff limits.
 */
static inline real_t equation_linear_relaxation(real_t value, real_t depth, real_t left, real_t right) {
  if (depth == 0.) return value;
  real_t absorbed = equation_absorbed_fraction(depth);
  if (depth >= 1.) return right + (value - left) * real_exp(-depth) - (right - left) * (absorbed / depth);
  /* At low optical depth, form the weight of the moving equilibrium
   * without subtracting two nearly equal numbers. */
  real_t weight = depth / 2., term = weight;
  for (unsigned order = 3; real_fabs(term) > REAL_EPSILON * weight; ++order) {
    term *= -depth / order;
    weight += term;
  }
  return value + (left - value) * absorbed + (right - left) * weight;
}

/** Return the fractional response of absorption to a change in optical depth.
 * @param depth Optical depth.
 * @param absorbed Fraction of incident radiation absorbed at that depth.
 * @return Logarithmic derivative `d(ln absorbed) / d(ln depth)`, or one at zero depth.
 */
static inline real_t equation_absorption_log_derivative(real_t depth, real_t absorbed) {
  return depth == 0. ? 1. : depth * real_exp(-depth) / absorbed;
}

/** Convert a 21 cm observing bandwidth to a scale-factor width.
 * @param bandwidth_mhz Standard deviation of observed frequency in MHz.
 * @return Standard deviation in scale factor.
 */
static inline real_t equation_21cm_width(real_t bandwidth_mhz) { return bandwidth_mhz / CAMB_21CM_LINE_FREQUENCY_MHZ; }

/** Perturb the Saha electron abundance before solving the recombination equation.
 * @param xe Free electrons per hydrogen nucleus.
 * @param radiation Radiation temperature in kelvin.
 * @param density Fractional baryon density perturbation.
 * @param temperature Fractional gas temperature perturbation.
 * @return Fractional perturbation of the free-electron abundance.
 */
static inline real_t equation_saha_perturbation(real_t xe, real_t radiation, real_t density, real_t temperature) {
  real_t ground = equation_wavenumber_kelvin(ATOMIC_RYDBERG_WAVENUMBER_M_INV);
  return (1. - xe) / (2. - xe) * (-density + (ATOMIC_SAHA_TEMPERATURE_POWER + ground / radiation) * temperature);
}

/** Conformal rate for Compton energy exchange between photons and gas.
 * @param a Scale factor.
 * @param radiation Photon temperature in kelvin.
 * @param xe Free electrons per hydrogen nucleus.
 * @param helium Helium nuclei per hydrogen nucleus.
 * @return Exchange rate in inverse Mpc.
 */
static inline real_t equation_compton_exchange(real_t a, real_t radiation, real_t xe, real_t helium) {
  real_t square = radiation * radiation;
  return a * COMPTON_TEMPERATURE_MPC_INV_K4 * square * square * xe / (1. + helium + xe);
}

/** Convert scale factor to cosmological redshift.
 * @param a Positive scale factor normalized to one today.
 * @return Redshift relative to today.
 */
static inline real_t equation_redshift(real_t a) { return REAL_C(1.) / a - 1.; }

/** Convert redshift to scale factor.
 * @param redshift Redshift greater than −1.
 * @return Scale factor normalized to one today.
 */
static inline real_t equation_scale_factor(real_t redshift) { return REAL_C(1.) / (1. + redshift); }

/** Convert the expansion rate to SI units.
 * @param hubble_km_s_mpc Hubble rate in km/s/Mpc.
 * @return Hubble rate in inverse seconds.
 */
static inline real_t equation_hubble_per_second(real_t hubble_km_s_mpc) { return hubble_km_s_mpc / MEGAPARSEC_KM; }

/** Hu–Sugiyama fitting formula for the decoupling redshift used by
 * CAMB's CosmoMC angular-scale approximation. Both inputs are Omega h^2.
 * @param baryons Physical baryon density Omega_b h².
 * @param matter Physical matter density Omega_m h².
 * @return Estimated redshift of photon decoupling.
 */
static inline real_t equation_decoupling_redshift(real_t baryons, real_t matter) {
  real_t g1 = HU_SUGIYAMA_G1_SCALE * real_pow(baryons, HU_SUGIYAMA_G1_POWER) /
              (1. + HU_SUGIYAMA_G1_CORRECTION * real_pow(baryons, HU_SUGIYAMA_G1_CORRECTION_POWER));
  real_t g2 = HU_SUGIYAMA_G2_SCALE / (1. + HU_SUGIYAMA_G2_CORRECTION * real_pow(baryons, HU_SUGIYAMA_G2_POWER));
  return HU_SUGIYAMA_REDSHIFT_SCALE *
         (1. + HU_SUGIYAMA_BARYON_CORRECTION * real_pow(baryons, HU_SUGIYAMA_BARYON_POWER)) *
         (1. + g1 * real_pow(matter, g2));
}

/** Newtonian lapse potential from the Weyl average and total anisotropic stress.
 * @param k2_weyl Wavenumber squared times (Phi_N + Psi_N) / 2, in Mpc⁻².
 * @param stress Total anisotropic stress scaled by 8 pi G a², in Mpc⁻².
 * @return Wavenumber squared times Psi_N, in Mpc⁻².
 */
static inline real_t equation_newtonian_psi(real_t k2_weyl, real_t stress) { return k2_weyl - .5 * stress; }

/** Newtonian spatial curvature potential from the Weyl average and total anisotropic stress.
 * @param k2_weyl Wavenumber squared times (Phi_N + Psi_N) / 2, in Mpc⁻².
 * @param stress Total anisotropic stress scaled by 8 pi G a², in Mpc⁻².
 * @return Wavenumber squared times Phi_N, in Mpc⁻².
 */
static inline real_t equation_newtonian_phi(real_t k2_weyl, real_t stress) { return k2_weyl + .5 * stress; }

/** Curvature factor Kf_ell = 1 - ell (ell + 2) K / k^2 in scalar hierarchies.
 * @param curvature_over_k2 Ratio of spatial curvature K to physical wavenumber squared.
 * @param ell Angular multipole.
 * @return Dimensionless coupling to the next scalar multipole.
 */
static inline real_t equation_scalar_curvature_factor(real_t curvature_over_k2, real_t ell) {
  return 1. - curvature_over_k2 * ell * (ell + 2.);
}

/** Free streaming between adjacent scalar multipoles, with curvature K/k^2.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param curvature Ratio of curvature K to wavenumber squared.
 * @param ell Angular multipole.
 * @param lower Moment one order below @p ell.
 * @param upper Moment one order above @p ell.
 * @return Streaming contribution to the conformal-time derivative.
 */
static inline real_t equation_scalar_streaming(real_t k, real_t curvature, real_t ell, real_t lower, real_t upper) {
  return k / (2. * ell + 1.) * (ell * lower - (ell + 1.) * equation_scalar_curvature_factor(curvature, ell) * upper);
}

/** Test for the exact end of a scalar hierarchy on the closed harmonic lattice.
 * @param curvature Dimensionless ratio K/k².
 * @param ell Last evolved multipole.
 * @return Nonzero if the harmonic has no upward coupling at this multipole.
 */
static inline int equation_scalar_closed_end(real_t curvature, real_t ell) {
  return curvature > 0. &&
         real_fabs(equation_scalar_curvature_factor(curvature, ell)) < CAMB_HIERARCHY_CLOSED_TOLERANCE;
}

/** Temperature monopole in the CDM frame, before visibility weighting.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param curvature Spatial curvature K in inverse square Mpc.
 * @param eta_k Synchronous curvature variable multiplied by k.
 * @param weyl Dimensionless Weyl potential.
 * @param photon_density Photon energy density contrast.
 * @return Unweighted fractional temperature source.
 */
static inline real_t equation_scalar_monopole(real_t k, real_t curvature, real_t eta_k, real_t weyl,
                                              real_t photon_density) {
  real_t kf1 = equation_scalar_curvature_factor((curvature / k) / k, 1.);
  return -eta_k / (k * kf1) + 2. * weyl + photon_density / 4.;
}

/** Transform the opacity curvature from a uniform log-time grid to conformal time.
 * @param eta Conformal time in Mpc.
 * @param log_step Spacing in natural log conformal time.
 * @param derivative First opacity derivative with respect to conformal time.
 * @param index_curvature Second opacity derivative with respect to grid index.
 * @return Second derivative of opacity with respect to conformal time.
 */
static inline real_t equation_log_time_curvature(real_t eta, real_t log_step, real_t derivative,
                                                 real_t index_curvature) {
  real_t interval = eta * log_step;
  return (index_curvature - log_step * interval * derivative) / (interval * interval);
}

/** Differentiate the visibility g = opacity exp(−tau), where tau' = −opacity.
 * @param opacity Differential Thomson opacity in inverse Mpc.
 * @param slope First conformal-time derivative of the opacity.
 * @return First derivative of g with the common transmission factor removed.
 */
static inline real_t equation_visibility_slope(real_t opacity, real_t slope) { return slope + opacity * opacity; }

/** Differentiate the visibility function twice in conformal time.
 * @param opacity Differential Thomson opacity in inverse Mpc.
 * @param slope First conformal-time derivative of the opacity.
 * @param second Second conformal-time derivative of the opacity.
 * @return Second derivative of visibility with the common transmission factor removed.
 */
static inline real_t equation_visibility_curvature(real_t opacity, real_t slope, real_t second) {
  return second + opacity * (3. * slope + opacity * opacity);
}

/** Thomson-scattering polarization source in CAMB's hierarchy convention.
 * @param intensity_quadrupole Intensity quadrupole.
 * @param electric_quadrupole E-mode polarization quadrupole.
 * @return Dimensionless combination of photon quadrupoles.
 */
static inline real_t equation_polarization_source(real_t intensity_quadrupole, real_t electric_quadrupole) {
  return CAMB_PHOTON_QUADRUPOLE_POL_SCALE * intensity_quadrupole +
         CAMB_PHOTON_QUADRUPOLE_E_COUPLING * electric_quadrupole;
}

/** Rate of change of the diffusion variance 1/k_D^2 per conformal Mpc.
 * The two contributions describe heat conduction and photon viscosity.
 * @param loading Baryon-to-photon inertia ratio R.
 * @param opacity Differential Thomson opacity in inverse Mpc.
 * @return Derivative of the diffusion variance with respect to conformal time, in Mpc.
 */
static inline real_t equation_photon_diffusion_rate(real_t loading, real_t opacity) {
  const real_t viscosity_factor = REAL_C(16.) / 15.;
  const real_t diffusion_denominator = 6.;
  real_t ratio = loading / (1. + loading);
  real_t viscosity = viscosity_factor / (1. + loading);
  return (ratio * ratio + viscosity) / (diffusion_denominator * opacity);
}

/** CAMB ThermoData holds exp(-tau) finite in the optically thick tail.
 * @param tau Thomson optical depth to the observer.
 * @return Transmission exp(−tau) with CAMB's optically thick floor.
 */
static inline real_t equation_camb_transmission(real_t tau) {
  return tau > CMB_HISTORY_TRANSMISSION_TAU_CUT ? CMB_HISTORY_OPAQUE_TRANSMISSION : real_exp(-tau);
}

/** Convert present hydrogen abundance to the Thomson scattering coefficient.
 * @param hydrogen_m3 Hydrogen nuclei per cubic metre today.
 * @return Opacity in inverse Mpc per free electron per hydrogen atom.
 */
static inline real_t equation_thomson_opacity_today(real_t hydrogen_m3) {
  return hydrogen_m3 * THOMSON_CROSS_SECTION_M2 * (MEGAPARSEC_KM * METERS_PER_KM);
}

/** Start the tanh ionization profile at a fixed number of widths above
 * the central redshift, joining the residual recombination history.
 * @param midpoint Central reionization redshift.
 * @param width Transition width in redshift.
 * @return Redshift where the tanh profile joins the residual history.
 */
static inline real_t equation_reionization_start_z(real_t midpoint, real_t width) {
  return midpoint + CAMB_REIONIZATION_TANH_EXTENT_WIDTHS * width;
}

/** Fourier transform of a unit spherical top hat at x = kR.
 * At small x use the analytic even series of 3 j_1(x)/x.
 * @param x Wavenumber times smoothing radius.
 * @return Dimensionless window normalized to one at zero.
 */
static inline real_t equation_tophat_window(real_t x) {
  if (real_fabs(x) < TOPHAT_SERIES_TRANSITION) {
    real_t x2 = x * x;
    return 1. + x2 * (TOPHAT_QUADRATIC + x2 * (TOPHAT_QUARTIC + x2 * TOPHAT_SEXTIC));
  }
  return 3. * ((real_sin(x) / x - real_cos(x)) / x) / x;
}

/** Differentiate the spherical top-hat window with respect to log radius.
 * @param x Wavenumber times smoothing radius.
 * @param window Window at the same argument.
 * @return Dimensionless logarithmic-coordinate derivative x W'(x).
 */
static inline real_t equation_tophat_log_derivative(real_t x, real_t window) {
  if (real_fabs(x) < TOPHAT_SERIES_TRANSITION) {
    real_t x2 = x * x;
    return x2 * (2. * TOPHAT_QUADRATIC + x2 * (4. * TOPHAT_QUARTIC + 6. * x2 * TOPHAT_SEXTIC));
  }
  return 3. * (real_sin(x) / x - window);
}

/** Evaluate the blackbody photon energy density.
 * @param temperature Temperature in kelvin.
 * @return Energy in joules per cubic metre.
 */
static inline real_t equation_photon_energy_density_si(real_t temperature) {
  const real_t squared = temperature * temperature;
  return RADIATION_J_M3_K4 * squared * squared;
}

/** Convert the blackbody energy density to the physical photon density parameter.
 * @param temperature Present photon temperature in kelvin.
 * @return Dimensionless Omega_gamma h².
 */
static inline real_t equation_omega_photon(real_t temperature) {
  return equation_photon_energy_density_si(temperature) /
         (LIGHT_SPEED_M_S * LIGHT_SPEED_M_S * CRITICAL_DENSITY100_KG_M3);
}

/** Dilute a conserved number density with the expansion.
 * @param density_today Number density today.
 * @param a Scale factor normalized to one today.
 * @return Number density at @p a in the input units.
 */
static inline real_t equation_number_density(real_t density_today, real_t a) { return density_today / (a * a * a); }

/** Convert dimensionless power to dimensional comoving power.
 * @param k Positive wavenumber in inverse Mpc.
 * @return Ratio P(k) / Delta²(k) in cubic Mpc.
 */
static inline real_t equation_dimensional_power_factor(real_t k) { return MATH_TWO_PI_SQUARED / k / k / k; }

/** Dimensional power per unit primordial curvature power. The field
 * transfers are raw CAMB amplitudes, before division by k squared.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param first Raw transfer of the first field.
 * @param second Raw transfer of the second field.
 * @return Cross power in cubic Mpc per unit primordial power.
 */
static inline real_t equation_matter_cross_factor(real_t k, real_t first, real_t second) {
  return equation_dimensional_power_factor(k) * first * second;
}

/** Locate a sample on a uniform natural-log grid.
 * @param first Positive coordinate at index zero.
 * @param step Natural logarithm of the ratio of adjacent points.
 * @param i Zero-based node index.
 * @return Grid coordinate in the units of @p first.
 */
static inline real_t equation_log_grid_point(real_t first, real_t step, size_t i) {
  return first * real_exp((real_t)i * step);
}

/* All angular spectra are raw C_ell unless explicitly weighted. */

/** Express a thermodynamic temperature in the units of the CMB spectra.
 * @param temperature Temperature in kelvin.
 * @return Temperature in microkelvin.
 */
static inline real_t equation_cmb_microkelvin(real_t temperature) { return temperature * MICROKELVIN_PER_KELVIN; }

/** Evaluate the magnitude of the angular Laplacian eigenvalue.
 * @param ell Angular multipole.
 * @return Multipole factor ell (ell + 1).
 */
static inline real_t equation_ell_factor(real_t ell) { return ell * (ell + 1.); }

/** Angular gradient contraction coupling two scalar multipoles to an output.
 * @param output Multipole of the deflected field.
 * @param first First input order.
 * @param second Second input order.
 * @return Half the sum of input Laplacian eigenvalues minus half the output eigenvalue.
 */
static inline real_t equation_lens_coupling(real_t output, real_t first, real_t second) {
  return (equation_ell_factor(first) + equation_ell_factor(second) - equation_ell_factor(output)) / 2.;
}

/** Geometric normalization multiplying the Wigner 3j symbol in a Gaunt integral.
 * @param l1 First angular order.
 * @param l2 Second angular order.
 * @param l3 Third angular order.
 * @return Square root of the product of multipole degeneracies divided by four pi.
 */
static inline real_t equation_gaunt_norm(real_t l1, real_t l2, real_t l3) {
  return real_sqrt((2. * l1 + 1.) * (2. * l2 + 1.) * (2. * l3 + 1.) / MATH_FOUR_PI);
}

/** Radial measure for the local reduced bispectrum at unit f_NL. The
 * 6/5 converts primordial curvature to the local potential convention.
 * @param radius Comoving radius in Mpc.
 * @param width Integration width in Mpc.
 * @param monopole Reference CMB monopole in microkelvin.
 * @return Radial weight in cubic Mpc times microkelvin cubed, undoing both beta scales.
 */
static inline real_t equation_local_bispectrum_weight(real_t radius, real_t width, real_t monopole) {
  const real_t local_normalization = REAL_RATIO(6, 5);
  real_t scaled = monopole / CAMB_BISPECTRUM_POWER_SCALE;
  return local_normalization * radius * radius * width * monopole * scaled * scaled;
}

/** Compute the spin-two correction to the angular eigenvalue.
 * @param ell Angular multipole.
 * @return Multipole factor (ell − 1)(ell + 2).
 */
static inline real_t equation_spin_two_factor(real_t ell) { return (ell - 1.) * (ell + 2.); }

/** Normalize a spin-two projection.
 * @param ell Angular multipole of at least two.
 * @return Square root of (ell + 2)! / (ell − 2)!
 */
static inline real_t equation_spin_two_norm(real_t ell) {
  return real_sqrt(equation_spin_two_factor(ell) * equation_ell_factor(ell));
}

/** Scale raw angular power to the usual bandpower convention.
 * @param ell Angular multipole.
 * @return Multiplier ell (ell + 1) / (2 pi).
 */
static inline real_t equation_cl_to_dl(real_t ell) { return equation_ell_factor(ell) / MATH_TWO_PI; }

/** Recover raw angular power from a scaled spectrum.
 * @param ell Positive multipole.
 * @return Multiplier 2 pi / (ell (ell + 1)).
 */
static inline real_t equation_dl_to_cl(real_t ell) { return (MATH_TWO_PI / ell) / (ell + 1.); }

/** Scale raw lensing-potential power as in CAMB and the PR3 lensing likelihood.
 * @param ell Angular multipole.
 * @return Squared angular eigenvalue divided by 2 pi.
 */
static inline real_t equation_lens_potential_weight(real_t ell) {
  const real_t factor = equation_ell_factor(ell);
  return factor * factor / MATH_TWO_PI;
}

/** Scale fractional-temperature angular power for reporting.
 * @param ell Angular multipole.
 * @param temperature Present CMB temperature in kelvin.
 * @return Multiplier taking raw fractional power to bandpower in microkelvin squared.
 */
static inline real_t equation_temperature_dl_factor(real_t ell, real_t temperature) {
  const real_t microkelvin = equation_cmb_microkelvin(temperature);

  return microkelvin * microkelvin * equation_cl_to_dl(ell);
}

/** Relax the PPF metric correction toward its scale-dependent stationary solution.
 * CAMB limits the relaxation rate on subhorizon scales, leaving the equilibrium
 * Gamma = source / (1 + ck²)² unchanged.
 * @param hubble Conformal Hubble rate in inverse Mpc.
 * @param ck2 Squared ratio (c_Gamma k / H)².
 * @param source PPF source from the non-dark-energy velocity and metric shear.
 * @param gamma Current PPF metric correction.
 * @return Conformal-time derivative of Gamma.
 */
static inline real_t equation_ppf_gamma_dot(real_t hubble, real_t ck2, real_t source, real_t gamma) {
  real_t scale = 1. + ck2;
  real_t rate = real_fmin(scale, CAMB_DARK_ENERGY_PPF_MAX_RATE);
  return hubble * rate * (source / (scale * scale) - gamma);
}

/** Evaluate the Chevallier-Polarski-Linder equation of state.
 * @param a Scale factor normalized to one today.
 * @param w0 Present dark energy equation of state.
 * @param wa Coefficient of 1 − a in the dark energy equation of state.
 * @return Pressure-to-density ratio at @p a.
 */
static inline real_t equation_cpl_w(real_t a, real_t w0, real_t wa) { return w0 + wa * (1. - a); }

/** Evaluate the effective axion sound speed.
 * @param n Power index of the axion potential.
 * @param scale Twice the frequency squared times a raised to 2 − 6 w_n.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @return Sound speed squared in units of c².
 */
static inline real_t equation_axion_sound_speed2(real_t n, real_t scale, real_t k) {
  return (scale * (n - 1.) + k * k) / (scale * (n + 1.) + k * k);
}

/** Evolve the CPL energy density relative to today.
 * @param a Positive scale factor.
 * @param w0 Present dark energy equation of state.
 * @param wa Coefficient of 1 − a in the dark energy equation of state.
 * @return Dimensionless a⁴ rho_DE(a) / rho_DE(1).
 */
static inline real_t equation_cpl_density_scaled_a4(real_t a, real_t w0, real_t wa) {
  return real_exp((1. - 3. * (w0 + wa)) * real_log(a) - 3. * wa * (1. - a));
}

/** Instantaneous-decoupling neutrino temperature k_B T_nu in eV.
 * Uses the precomputed (4/11)^(1/3) heating factor from constants.h.
 * @param temperature Present CMB photon temperature T_gamma in kelvin.
 * @return Neutrino thermal energy k_B T_nu in electronvolts. */
static inline real_t equation_neutrino_temperature_ev(real_t temperature) {
  const real_t ratio = NEUTRINO_TEMP_RATIO_CBRT;
  return BOLTZMANN_J_K * temperature * ratio / ELECTRONVOLT_J;
}

/** Invert the nonrelativistic Fermi density for a specified Omega_nu h^2.
 * This is the effective mass sum, including the cube of the heating factor.
 * @param temperature Present CMB temperature in kelvin.
 * @param omega_nu Physical neutrino density Omega_nu h².
 * @return Temperature-weighted mass sum in eV.
 */
static inline real_t equation_neutrino_density_mass_ev(real_t temperature, real_t omega_nu) {
  const real_t relativistic = equation_omega_photon(temperature) * NEUTRINO_PHOTON_DENSITY_RATIO;
  const real_t i2 = NEUTRINO_NUMBER_INTEGRAL_I2;
  const real_t i3 = CAMB_NEUTRINO_FERMI_DIRAC_INTEGRAL;
  return omega_nu * equation_neutrino_temperature_ev(temperature) * i3 / (relativistic * i2);
}

/** Count the hydrogen nuclei in the present baryon density.
 * @param omega_b Physical baryon density Omega_b h².
 * @param helium_y Primordial helium mass fraction.
 * @return Number of hydrogen nuclei per cubic metre today.
 */
static inline real_t equation_hydrogen_density_today(real_t omega_b, real_t helium_y) {
  return CRITICAL_DENSITY100_KG_M3 * omega_b * hydrogen_mass_fraction(helium_y) / ATOMIC_HYDROGEN_ATOM_MASS_KG;
}

/** CAMB baryon pressure closure before reionization. Use the temperature
 * lag only where Compton exchange is resolved. H and the present Compton
 * coefficient are in s^-1 and the result is in units of c^2.
 * @param helium_y Primordial helium mass fraction.
 * @param cmb_today_k Present CMB temperature in kelvin.
 * @param compton_today_s Present Compton rate in inverse seconds.
 * @param a Scale factor normalized to one today.
 * @param hubble_s Physical Hubble rate in inverse seconds.
 * @param xe Free electrons per hydrogen nucleus.
 * @param temperature_k Baryon temperature in kelvin.
 * @return Baryon sound speed squared in units of c².
 */
static inline real_t equation_baryon_sound_speed2(real_t helium_y, real_t cmb_today_k, real_t compton_today_s, real_t a,
                                                  real_t hubble_s, real_t xe, real_t temperature_k) {
  real_t electrons = hydrogen_mass_fraction(helium_y) * xe;
  real_t particles = equation_neutral_particles_per_nucleon(helium_y) + electrons;
  real_t lag = cmb_today_k - a * temperature_k;
  real_t derivative = -temperature_k;
  if (lag > CMB_HISTORY_GAS_TEMPERATURE_LAG_K) {
    real_t a2 = a * a;
    real_t coupling = compton_today_s * (electrons / particles) / (a2 * a2 * hubble_s);
    derivative = -2. * temperature_k + coupling * (lag / a);
  }
  return BARYON_THERMAL_FACTOR_K_INV * particles * (temperature_k - derivative / 3.);
}

/** Regular small-x expansion of j_ell with a caller-supplied term limit.
 * @param ell Angular multipole.
 * @param x Dimensionless radial argument.
 * @param terms Maximum number of series terms.
 * @return Regular spherical Bessel value to the term limit.
 */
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
 * The same three-term relation steps either upward or downward.
 * @param ell Angular multipole.
 * @param x Positive radial argument.
 * @param current Spherical Bessel function at the current order.
 * @param neighbor Spherical Bessel function at the known adjacent order.
 * @return Spherical Bessel function at the other adjacent order.
 */
static inline real_t equation_bessel_step(real_t ell, real_t x, real_t current, real_t neighbor) {
  return ((2. * ell + 1.) / x) * current - neighbor;
}

/** Step the same recurrence using a shared reciprocal radius.
 * @param ell Angular multipole.
 * @param inverse_x Reciprocal of the nonzero radial argument.
 * @param current Spherical Bessel function at the current order.
 * @param neighbor Spherical Bessel function at the known adjacent order.
 * @return Spherical Bessel function at the other adjacent order.
 */
static inline real_t equation_bessel_step_inverse(int ell, real_t inverse_x, real_t current, real_t neighbor) {
  return (2 * ell + 1) * inverse_x * current - neighbor;
}

/** Write the temperature integral as A(l) j_l + B j_(l+1).
 * Substituting j'_l and j''_l in M j_l - D j'_l - Q (j_l + 3 j''_l)
 * leaves only the first coefficient dependent on the multipole. */
typedef struct {
  real_t constant, linear, quadratic, adjacent;
} equation_temperature_weights_t;

/** Combine the scalar temperature sources for the adjacent-order radial recurrence.
 * @param monopole Monopole source.
 * @param dipole Dipole source.
 * @param quad Quadrupole source.
 * @param inverse_x Reciprocal of the nonzero radial argument.
 * @return Coefficients independent of multipole order.
 */
static inline equation_temperature_weights_t equation_temperature_weights(real_t monopole, real_t dipole, real_t quad,
                                                                          real_t inverse_x) {
  real_t anisotropy = 3. * quad * inverse_x;
  return (equation_temperature_weights_t){.constant = monopole + 2. * quad,
                                          .linear = dipole * inverse_x,
                                          .quadratic = anisotropy * inverse_x,
                                          .adjacent = dipole - 2. * anisotropy};
}

/** Project the weighted temperature source onto two adjacent spherical Bessel orders.
 * @param w Coefficients returned by equation_temperature_weights.
 * @param ell Angular multipole.
 * @param j Spherical Bessel function of order @p ell.
 * @param next Spherical Bessel function one order higher.
 * @return Radial temperature contribution at this multipole.
 */
static inline real_t equation_temperature_radial(equation_temperature_weights_t w, int ell, real_t j, real_t next) {
  real_t coefficient = w.constant - ell * (w.linear + (ell - 1) * w.quadratic);
  return coefficient * j + w.adjacent * next;
}

/** Radial derivatives from j_ell and j_(ell+1), away from x = 0.
 * @param ell Angular multipole.
 * @param x Dimensionless radial argument.
 * @param j Spherical Bessel function of order @p ell.
 * @param next Spherical Bessel function one order higher.
 * @param first First derivative with respect to @p x.
 * @param second Second derivative with respect to @p x.
 */
static inline void equation_bessel_derivatives(real_t ell, real_t x, real_t j, real_t next, real_t* first,
                                               real_t* second) {
  const real_t ratio = ell / x;
  *first = ratio * j - next;
  *second = (ratio * ((ell - 1.) / x) - 1.) * j + 2. * next / x;
}

/** Reproduce a discrete CAMB mesh decision. Its binary64 grid
 * coordinates can straddle an integer after a reciprocal. Round the
 * coordinate in binary128 before testing the integer boundary, and keep
 * all integration points, weights and physical quantities at full precision.
 * @param x Coordinate used in a discrete sampling decision.
 * @return Grid coordinate rounded to the reference significand.
 */
static inline real_t equation_camb_grid_coordinate(real_t x) {
  enum { reference_significand_bits = 53 };
  int exponent;
  real_t fraction = real_frexp(x, &exponent);
  real_t significand = real_rint(real_ldexp(fraction, reference_significand_bits));
  return real_ldexp(significand, exponent - reference_significand_bits);
}

/** Unless explicitly assigned, angular resolution follows the evolution
 * boost. Zero-initialized C callers use the baseline resolution.
 * @param global Global evolution accuracy boost.
 * @param angular Explicit angular boost, or zero to inherit.
 * @return Effective angular sampling boost.
 */
static inline real_t equation_camb_angular_boost(real_t global, real_t angular) {
  return angular != 0. ? angular : real_fmax(CAMB_MIN_BOOST, global);
}

/** Highest wavenumber that can enter a transfer run. Initialize the
 * thermodynamic splines for a full extra log interval on a regular grid,
 * or for the allowed high-k margin on the acoustic grid.
 * @param maximum Requested transfer limit in inverse Mpc.
 * @param per_log Nodes per log interval, or zero for acoustic spacing.
 * @return Upper wavenumber in inverse Mpc including sampling margin.
 */
static inline real_t equation_transfer_thermal_limit(real_t maximum, unsigned per_log) {
  real_t margin = per_log ? real_exp(REAL_C(1.) / per_log) : CAMB_NONLINEAR_K_OVERSHOOT;
  return maximum * margin;
}

/** CAMB_GetResults raises the scalar cutoff before SetParams combines it
 * with the tensor cutoff. Use the implicit tensor support only in a run
 * without an explicit tensor grid.
 * @param lmax Largest requested multipole, inclusive.
 * @param requested Requested scalar phase k eta_0.
 * @param tensor_phase Explicit tensor phase limit, or zero for CAMB's floor.
 * @return Effective scalar phase limit including tensor support.
 */
static inline real_t equation_camb_scalar_support(int lmax, real_t requested, real_t tensor_phase) {
  real_t floor_phase = CAMB_GRID_SCALAR_PHASE_FLOOR * real_fmin(lmax, CAMB_GRID_SCALAR_FLOOR_END);
  return real_fmax(requested, real_fmax(tensor_phase > 0. ? tensor_phase : CAMB_GRID_TENSOR_PHASE_FLOOR, floor_phase));
}

/** Limit the directly integrated scalar temperature and polarization sources.
 * @param ell Angular order.
 * @param distance_ratio Transverse distance to today divided by the conformal age.
 * @param boost Combined integration accuracy boost.
 * @return Upper bound on q times conformal age.
 */
static inline real_t equation_camb_integral_phase(int ell, real_t distance_ratio, real_t boost) {
  real_t projected = ell / distance_ratio;
  real_t low = CMB_PROJECTION_LOW_ELL_ORIGIN + CMB_PROJECTION_LOW_ELL_SLOPE * ell;
  real_t high = CMB_PROJECTION_HIGH_ELL_ORIGIN + CMB_PROJECTION_HIGH_ELL_SLOPE * projected;
  return projected + boost * real_fmin(low, high);
}

/** Resolve the radial Bessel modes needed for lensing and primordial integrals.
 * @param ell Angular order.
 * @param boost Effective accuracy for the radial integral.
 * @return Phase q eta_0 supported by the radial projection.
 */
static inline real_t equation_camb_radial_phase(int ell, real_t boost) {
  return real_fmax(ell, CMB_PROJECTION_BESSEL_PHASE_FLOOR_ELL) * CMB_PROJECTION_BESSEL_PHASE_PER_ELL * boost;
}

/** Apply CAMB's extra mode coverage for primary-only and primordial calculations.
 * @param lmax Upper scalar input multipole.
 * @param phase Scalar phase after accounting for the tensor limit.
 * @param primary Nonzero when lensing is disabled.
 * @param primordial Nonzero for direct primordial radial integrals.
 * @param boost Global accuracy boost.
 * @return Minimum required scalar phase including high-q support.
 */
static inline real_t equation_camb_projection_phase(int lmax, real_t phase, int primary, int primordial, real_t boost) {
  if (primary) phase = real_fmax(phase, lmax + CAMB_GRID_UNLENSED_MARGIN);
  if (primordial) {
    int ell = lmax < CAMB_BISPECTRUM_SUPPORT_ELL ? lmax : CAMB_BISPECTRUM_SUPPORT_ELL;
    phase = real_fmax(phase, equation_camb_radial_phase(ell, boost));
  }
  return phase;
}

/** Determine the scalar CMB cutoff without an explicit tensor band.
 * @param lmax Largest requested multipole, inclusive.
 * @param requested Requested scalar phase limit.
 * @return Effective phase limit k eta_0.
 */
static inline real_t equation_camb_scalar_phase(int lmax, real_t requested) {
  return equation_camb_scalar_support(lmax, requested, 0.);
}

/** Vector sources use the scalar phase input, without the scalar-only
 * projection floor. CAMB still applies the default tensor support.
 * @param requested Requested scalar phase limit.
 * @return Effective vector phase limit k eta_0.
 */
static inline real_t equation_camb_vector_phase(real_t requested) {
  return real_fmax(CAMB_GRID_TENSOR_PHASE_FLOOR, requested);
}

/** Photon mean-free-path threshold shared by vector and tensor modes.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param today Present conformal age in Mpc.
 * @return Dimensionless threshold for leaving tight coupling.
 */
static inline real_t equation_spin_tight_ratio(real_t k, real_t today) {
  return k > CAMB_TIGHT_COUPLING_K_FACTOR / today ? CAMB_TIGHT_COUPLING_RATIO_FAST : CAMB_TIGHT_COUPLING_RATIO_SLOW;
}

/** Test whether the vector photon hierarchy can leave tight coupling.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param eta Conformal time in Mpc.
 * @param opacity Differential Thomson opacity in inverse Mpc.
 * @param threshold Dimensionless threshold from equation_spin_tight_ratio.
 * @return Nonzero when the free-streaming hierarchy should be used.
 */
static inline int equation_vector_free_streaming(real_t k, real_t eta, real_t opacity, real_t threshold) {
  return opacity < k / threshold ||
         (opacity < REAL_C(1.) / (threshold * eta) && opacity < CAMB_TIGHT_COUPLING_RELEASE_K_FACTOR * k);
}

/** Flux selection coefficient for the number-count magnification and volume terms.
 * @param slope Logarithmic count slope d log10(N) / dm.
 * @return Dimensionless coefficient 2 - 5 s.
 */
static inline real_t equation_count_volume(real_t slope) {
  const real_t magnitude_factor = 5.;
  return 2. - magnitude_factor * slope;
}

/** Determine CAMB's default tensor wavenumber support.
 * @param lmax Largest requested multipole, inclusive.
 * @return Tensor phase limit k eta_0.
 */
static inline real_t equation_camb_tensor_phase(int lmax) {
  return real_fmax(CAMB_GRID_TENSOR_MIN_PHASE, CAMB_GRID_TENSOR_PHASE_PER_ELL * lmax);
}

/** Phase cutoff for vector sources at fixed radial wavenumber.
 * @param phase Maximum requested phase q eta_0.
 * @param boost CAMB accuracy boost.
 * @return Last supported phase q eta for vector evolution.
 */
static inline real_t equation_camb_vector_cutoff(real_t phase, real_t boost) {
  real_t limit = boost * real_fmax(CAMB_GRID_VECTOR_MIN_PHASE, phase) / CAMB_GRID_PRIMARY_SOURCE_DIVISOR;
  if (phase < CAMB_GRID_VECTOR_PHASE_LIMIT && boost < CAMB_GRID_VECTOR_BOOST_LIMIT)
    limit *= CAMB_GRID_VECTOR_LOW_PHASE_FACTOR;
  return limit;
}

/** CAMB's IntTolBoost = 1 default for time source evolution.
 * @param boost CAMB accuracy boost.
 * @return Dimensionless integration tolerance.
 */
static inline real_t equation_camb_mode_tolerance(real_t boost) {
  return CAMB_HIERARCHY_MODE_TOLERANCE / real_exp(boost - 1.);
}

/** First Limber multipole in CAMB's CMB-only UseLimber branch.
 * Without redshift windows the inequality is strict. LimberBoost = 1.
 * @param accuracy CAMB accuracy boost.
 * @return Smallest multipole above the projection threshold.
 */
static inline unsigned equation_cmb_limber_start(real_t accuracy) {
  real_t threshold = CMB_PROJECTION_LIMBER_ELL_SCALE * real_sqrt(accuracy);
  return (unsigned)real_floor(threshold) + 1;
}

/** Lensing-potential source between last scattering and the observer.
 * Supply comoving transverse distances in Mpc, in the same curvature geometry.
 * @param weyl Dimensionless Weyl potential.
 * @param separation Distance between the source plane and the lens in Mpc.
 * @param source_distance Distance from observer to source plane in Mpc.
 * @param observer_distance Distance from observer to lens in Mpc.
 * @return Lensing potential source per Mpc.
 */
static inline real_t equation_lensing_source(real_t weyl, real_t separation, real_t source_distance,
                                             real_t observer_distance) {
  return -2. * weyl * (separation / source_distance) / observer_distance;
}

#endif
