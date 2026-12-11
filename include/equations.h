#ifndef EQUATIONS_H
#define EQUATIONS_H

#include <constants.h>
#include <math.h>

static inline double equation_critical_density_si(double hubble_s,
						  double gravitation_si)
{
  return 3. * hubble_s * hubble_s / (8. * pi * gravitation_si);
}

/**
 * hydrogen_mass_fraction - Hydrogen mass fraction in a primordial H/He gas.
 * @helium_y: Helium mass fraction.
 *
 * Return the hydrogen share of the total gas mass.
 */
static inline double hydrogen_mass_fraction(double helium_y)
{
  return 1. - helium_y;
}

/**
 * helium_to_hydrogen_number_ratio - Helium nuclei per hydrogen nucleus.
 * @helium_y: Helium mass fraction in [0, 1).
 *
 * Return the ratio using the gas model's helium-to-hydrogen mass ratio.
 */
static inline double helium_to_hydrogen_number_ratio(double helium_y)
{
  return helium_y / (accepted_constants.atomic.helium_to_hydrogen_mass_ratio *
		     hydrogen_mass_fraction(helium_y));
}

/** Return redshift for a positive scale factor @a, with today at a = 1. */
static inline double equation_redshift(double a) { return 1. / a - 1.; }

/** Return the scale factor at @redshift, with today at a = 1. */
static inline double equation_scale_factor(double redshift)
{
  return 1. / (1. + redshift);
}

/** Return H in s^-1 from @hubble_km_s_mpc in km s^-1 Mpc^-1. */
static inline double equation_hubble_per_second(double hubble_km_s_mpc)
{
  return hubble_km_s_mpc / accepted_constants.megaparsec_km;
}

/** Return the physical number density at @a from today's @density_today. */
static inline double equation_number_density(double density_today, double a)
{
  return density_today / (a * a * a);
}

/** Return P(k) / Delta^2(k) for positive @k in Mpc^-1. */
static inline double equation_dimensional_power_factor(double k)
{
  return (2. * pi * pi) / k / k / k;
}

/** Return the factor converting fractional-temperature C_ell to D_ell in uK^2.
 * @ell: Angular multipole.
 * @temperature: Present CMB temperature in kelvin.
 */
static inline double equation_temperature_dl_factor(double ell,
						    double temperature)
{
  double microkelvin =
      temperature * accepted_constants.units.microkelvin_per_kelvin;

  return microkelvin * microkelvin * ell * (ell + 1.) / two_pi;
}

/** Return a^4 rho_DE(a) / rho_DE(1) for the CPL equation of state.
 * @a: Positive scale factor.
 * @w0: Present dark-energy equation of state.
 * @wa: CPL evolution coefficient, with w(a) = w0 + wa (1 - a).
 */
static inline double equation_cpl_density_scaled_a4(double a, double w0,
						    double wa)
{
  return exp((1. - 3. * (w0 + wa)) * log(a) - 3. * wa * (1. - a));
}

/** Return the energy density of one relativistic neutrino species per photon. */
static inline double equation_neutrino_photon_density_ratio(void)
{
  return accepted_constants.cosmology.fermion_boson_stat_factor *
	 pow(accepted_constants.cosmology.neutrino_temp_ratio_4_11, 4. / 3.);
}

/** Return the SI Compton temperature exchange coefficient in s^-1 K^-4.
 * Multiply by T_gamma^4 and the electron-to-particle ratio for the rate.
 */
static inline double equation_compton_temperature_prefactor(void)
{
  const accepted_constants_t *si = &accepted_constants;
  double light = si->units.meters_per_km * si->late.light_km_s;
  double radiation = si->cosmology.stefan_boltzmann_prefactor *
		     pow(si->late.boltzmann_j_k,
			 si->cosmology.blackbody_energy_temperature_power) /
		     pow(light * si->late.hbar_j_s, 3.);

  return 8. * si->late.thomson_area_m2 * radiation /
	 (3. * si->atomic.electron_mass_kg * light);
}

/* Effective flat-FLRW hybrid LQC; reduced Planck units, a_B = 1.
 * Hybrid masses: Universe 8 (2022), 463, eqs. (5), (7).
 * Background: Ashtekar & Singh, arXiv:1108.0893.
 * v = dphi/dt, H = expansion rate, N = ln(a), primes = conformal time.
 * C/D are NO vacuum coordinates (D > 0). Complex outputs are real/imaginary
 * pairs, in the order specified by each API. No Starobinsky potential.
 */
/* Shared inline kernels for fused integrators. Preserve v0.1.29 grouping. */
static inline double sech2(double x)
{
  const double e = exp(-2.0 * fabs(x)), den = 1.0 + e;
  return 4.0 * e / (den * den);
}

static inline double potential_p(double field, double amplitude,
				 double steepness)
{
  const double t = tanh(steepness * field);
  return amplitude * (t * t);
}

static inline double v1_p(double field, double amplitude, double steepness)
{
  const double x = steepness * field;
  return 2.0 * steepness * amplitude * tanh(x) * sech2(x);
}

static inline double v2_p(double field, double amplitude, double steepness)
{
  const double x = steepness * field, t = tanh(x);
  return 2.0 * (steepness * steepness) * amplitude * sech2(x) *
	 (1.0 - 3.0 * (t * t));
}

/* Share the transcendental results in a fused RHS, not across unrelated states. */
static inline void potential_and_slope_p(double field, double amplitude,
					 double steepness, double *v,
					 double *v1)
{
  const double arg = steepness * field, th = tanh(arg);
  *v = amplitude * (th * th);
  *v1 = 2.0 * steepness * amplitude * th * sech2(arg);
}

static inline double scalar_potential_p(double field, double velocity,
					double hubble, double density,
					double amplitude, double steepness,
					double v)
{
  const double arg = steepness * field, t = tanh(arg), sech2_value = sech2(arg);
  const double v1 = 2.0 * steepness * amplitude * t * sech2_value;
  const double v2 = 2.0 * (steepness * steepness) * amplitude * sech2_value *
		    (1.0 - 3.0 * (t * t));
  return v2 + 6.0 * v - 6.0 * (v * v) / density +
	 6.0 * hubble * velocity * v1 / density;
}
static inline double friedmann_p(double rho, double critical)
{
  return rho / 3.0 * (1.0 - rho / critical);
}
static inline double hdot_p(double velocity, double density, double critical)
{
  return -(velocity * velocity) / 2.0 * (1.0 - 2.0 * density / critical);
}
static inline double mass_p(double density, double velocity, double u, double h,
			    double critical)
{
  return ((density / critical) * (velocity * velocity - 2.0 * density / 3.0) +
	  u) /
	 (h * h);
}
static inline double acceleration_p(double field, double velocity,
				    double hubble, double amplitude,
				    double steepness)
{
  return -3.0 * hubble * velocity - v1_p(field, amplitude, steepness);
}
static inline double vacuum_amplitude(double a, double ad, double b, double bd,
				      double c, double d)
{
  return (a - c * b) * (ad - c * bd) / d + (d * b) * bd;
}

/* Scalar functions use double returns. Complex functions use output arrays,
 * never implementation-specific complex-number calling conventions. */
/* Return sech(argument)**2 without subtracting nearly equal numbers. */
static inline double equation_squared_hyperbolic_secant(double x)
{
  return sech2(x);
}

/* T-model plateau V(phi), with minimum at phi=0; not Starobinsky R². */
static inline double equation_t_model_potential(double field)
{
  return potential_p(field, lqc_study_values.potential_amplitude,
		     lqc_study_values.potential_steepness);
}

/* Analytic derivative dV/dphi in reduced Planck units. */
static inline double equation_potential_first_derivative(double field)
{
  return v1_p(field, lqc_study_values.potential_amplitude,
	      lqc_study_values.potential_steepness);
}

/* Analytic derivative d²V/dphi² in reduced Planck units. */
static inline double equation_potential_second_derivative(double field)
{
  return v2_p(field, lqc_study_values.potential_amplitude,
	      lqc_study_values.potential_steepness);
}

/* Homogeneous scalar energy density rho = phi_dot²/2 + V. */
static inline double equation_energy_density(double field, double v)
{
  return v * v / 2.0 + equation_t_model_potential(field);
}

/* Homogeneous scalar pressure P = phi_dot²/2 - V. */
static inline double equation_pressure(double field, double v)
{
  return v * v / 2.0 - equation_t_model_potential(field);
}

/* Improved-dynamics effective LQC Friedmann equation for H². */
static inline double equation_friedmann_squared(double rho)
{
  return friedmann_p(rho, lqc_study_values.critical_density);
}

/* Flat classical GR Friedmann equation for H². */
static inline double equation_gr_friedmann_squared(double rho)
{
  return rho / 3.0;
}

/* Effective Raychaudhuri equation, dH/dt, regular at the bounce. */
static inline double equation_hubble_derivative(double v, double rho)
{
  return hdot_p(v, rho, lqc_study_values.critical_density);
}

/* Classical Raychaudhuri equation dH/dt. */
static inline double equation_gr_hubble_derivative(double v)
{
  return -(v * v) / 2.0;
}

/* Negative-velocity branch at rho=rho_c and a_B=1. */
static inline double equation_bounce_velocity(double field)
{
  return -sqrt(2.0 * (lqc_study_values.critical_density -
		      equation_t_model_potential(field)));
}

/* Recover signed H from b=H/sqrt(rho/3). */
static inline double equation_regularized_hubble(double rho, double b)
{
  return sqrt(rho / 3.0) * b;
}

/* Time derivative of b, from the effective continuity and Friedmann equations. */
static inline double equation_hubble_fraction_derivative(double rho, double v)
{
  return sqrt(3.0 * rho) * (v * v) / (2.0 * lqc_study_values.critical_density);
}

/* Zero residual of the regularized Hamiltonian constraint. */
static inline double equation_friedmann_constraint(double rho, double b)
{
  return b * b + rho / lqc_study_values.critical_density - 1.0;
}

/* Klein–Gordon equation phi_ddot = -3H phi_dot - V_phi. */
static inline double equation_scalar_acceleration(double field, double v,
						  double h)
{
  return acceleration_p(field, v, h, lqc_study_values.potential_amplitude,
			lqc_study_values.potential_steepness);
}

/* First Hubble slow-roll parameter, valid away from H=0. */
static inline double equation_epsilon_hubble(double h, double hdot)
{
  return -hdot / (h * h);
}

/* Thermal radiation energy density in GeV^4. */
static inline double equation_radiation_density(double t, double g)
{
  return (pi * pi) / 30.0 * g * pow(t, 4.0);
}

/* Invert the thermal radiation density equation. */
static inline double equation_radiation_temperature(double rho, double g)
{
  return pow(30.0 * rho / ((pi * pi) * g), .25);
}

/* a_reh/a_today from conserved comoving entropy. */
static inline double equation_entropy_scale_ratio(double t)
{
  return accepted_constants.cmb_temperature_kelvin *
	 accepted_constants.boltzmann_gev_per_kelvin / t *
	 pow(accepted_constants.entropy_degrees_today /
		 accepted_constants.entropy_degrees_reheating,
	     1.0 / 3.0);
}

/* Convert the fixed present comoving pivot from inverse Mpc to GeV. */
static inline double equation_physical_pivot_in_gev(void)
{
  return accepted_constants.physical_pivot_mpc *
	 accepted_constants.hbar_c_gev_m /
	 (accepted_constants.megaparsec_km *
	  accepted_constants.units.meters_per_km);
}

/* Pivot in bounce units, using a_B=1 and the specified thermal history. */
static inline double equation_simulation_pivot(double n, double reh, double t)
{
  return exp(n - (-reh + log(equation_entropy_scale_ratio(t)))) *
	 equation_physical_pivot_in_gev() /
	 accepted_constants.reduced_planck_mass_gev;
}

/* Map a present comoving wavenumber in Mpc^-1 into bounce units. */
static inline double equation_simulation_wavenumber(double k, double pivot)
{
  return k * pivot / accepted_constants.physical_pivot_mpc;
}

/* Hybrid-LQC tensor effective mass s_T, Universe 8 (2022), 463 eq. (5). */
static inline double equation_hybrid_tensor_mass(double a, double rho, double p)
{
  return -(a * a) * (rho - 3.0 * p) / 6.0;
}

/* Scalar-only U_S term, hybrid prescription, same reference eq. (7). */
static inline double equation_hybrid_scalar_potential(double field, double v,
						      double h, double rho)
{
  return scalar_potential_p(
      field, v, h, rho, lqc_study_values.potential_amplitude,
      lqc_study_values.potential_steepness, equation_t_model_potential(field));
}

/* Scalar effective mass s_S = s_T + a² U_S. */
static inline double equation_hybrid_scalar_mass(double a, double t, double u)
{
  return t + (a * a) * u;
}

/* Canonical Mukhanov–Sasaki oscillator frequency squared. */
static inline double equation_mode_frequency_squared(double k, double m)
{
  return k * k + m;
}

/* Conformal-time oscillator acceleration u''=-omega² u. */
static inline double equation_canonical_mode_acceleration(double u,
							  double omega2)
{
  return -omega2 * u;
}

/* Dimensionless ratio k/(aH). */
static inline double equation_horizon_ratio(double k, double a, double h)
{
  return k / (a * h);
}

/* Mass term of the exact e-fold equation after transformation q=u/a. */
static inline double equation_rescaled_hybrid_mass(double rho, double v,
						   double u, double h)
{
  return mass_p(rho, v, u, h, lqc_study_values.critical_density);
}

/* L_v=(ln|phi_dot/H|)_N for the classical scalar attractor. */
static inline double equation_gr_log_velocity_ratio_derivative(double field,
							       double v,
							       double h,
							       double eps)
{
  return -3.0 - equation_potential_first_derivative(field) / (h * v) + eps;
}

/* Classical scalar mass correction U, equivalent to the hybrid GR limit. */
static inline double equation_gr_scalar_potential(double field, double v,
						  double h)
{
  return equation_potential_second_derivative(field) +
	 equation_t_model_potential(field) * (v * v) / (h * h) +
	 2.0 * v * equation_potential_first_derivative(field) / h;
}

/* GR frequency omega/k at finite subhorizon depth, including effective mass. */
static inline double equation_adiabatic_frequency_ratio(double eps, double u,
							double h, double r)
{
  return sqrt(1.0 + (-(2.0 - eps) + u / (h * h)) / (r * r));
}

/* Absolute residual of u u*' - u* u' = i. */
static inline double equation_wronskian_error(double ur, double ui, double vr,
					      double vi)
{
  return fabs(2.0 * (ui * vr - ur * vi) - 1.0);
}

/* Dimensionless curvature power per log wavenumber. */
static inline double equation_scalar_power(double k, double ur, double ui)
{
  return (k * k * k) / (2.0 * (pi * pi)) * pow(hypot(ur, ui), 2.0);
}

/* Dimensionless tensor power, both polarizations in adopted convention. */
static inline double equation_tensor_power(double k, double ur, double ui)
{
  return 4.0 * (k * k * k) / (pi * pi) * pow(hypot(ur, ui), 2.0);
}

/* Expansion for constant mean reheating equation of state; require
 * rho_reh<=rho_end. */
static inline int equation_reheating_efolds(double end, double thermal,
					    double eos, double *out)
{
  if (!out || !(end > 0.0) || !(thermal > 0.0) || !(eos > -1.0) ||
      thermal > end * (1.0 + 1e-12))
    return STATUS_DOMAIN;
  *out = fmax(0.0, log(end / thermal) / (3.0 * (1.0 + eos)));
  return STATUS_OK;
}

/* Return (u,u') with NO bounce parameters C and positive D. */
static inline void equation_canonical_mode_from_fundamentals(const double *f,
							     double c, double d,
							     double *out)
{
  const double norm = sqrt(2.0 * d);
  out[0] = (f[0] - c * f[2]) / norm;
  out[1] = (-d * f[2]) / norm;
  out[2] = (f[1] - c * f[3]) / norm;
  out[3] = (-d * f[3]) / norm;
}

/* d|u|²/deta for a normalized Gaussian state, the NO objective integrand before
 * abs. */
static inline void equation_no_amplitude_derivative(size_t n, const double *f,
						    double c, double d,
						    double *out)
{
  for (size_t i = 0; i < n; ++i)
    out[i] = vacuum_amplitude(f[i], f[n + i], f[2 * n + i], f[3 * n + i], c, d);
}

/* Transform (u,u') to (q,q_N) where q=u/a. */
static inline void equation_rescaled_mode_state(double ur, double ui, double vr,
						double vi, double a, double h,
						double *out)
{
  const double den = a * a * h;
  out[0] = ur / a;
  out[1] = ui / a;
  out[2] = vr / den - out[0];
  out[3] = vi / den - out[1];
}

/* Second e-fold derivative of q in the hybrid or tensor GR equation. */
static inline void equation_rescaled_mode_acceleration(double ur, double ui,
						       double vr, double vi,
						       double e, double r,
						       double m, double *out)
{
  const double damping = -(3.0 - e), frequency = r * r + m;
  out[0] = damping * vr - frequency * ur;
  out[1] = damping * vi - frequency * ui;
}

/* Comoving curvature perturbation R=q_S H/phi_dot, away from phi_dot=0. */
static inline void equation_curvature_perturbation(double ur, double ui,
						   double h, double v,
						   double *out)
{
  out[0] = ur * h / v;
  out[1] = ui * h / v;
}

/* Classical curvature equation in e-fold time. */
static inline void equation_gr_curvature_acceleration(double ur, double ui,
						      double vr, double vi,
						      double e, double l,
						      double r, double *out)
{
  const double damping = -(3.0 - e + 2.0 * l), frequency = r * r;
  out[0] = damping * vr - frequency * ur;
  out[1] = damping * vi - frequency * ui;
}

/* First-order WKB state in scaled R or q variables, including amplitude
 * derivative. */
static inline void equation_scaled_adiabatic_state(double f, double fd,
						   double r, double l,
						   double *out)
{
  const double amplitude = 1.0 / sqrt(f);
  out[0] = amplitude;
  out[1] = (-1.0 - l - .5 * fd / f) * amplitude;
  out[2] = (-r * f) * amplitude;
}

#endif

/*
 * Model and numerical conventions (implemented in the named modules).
 *
 * Background lifecycle (v0.1.31)
 *
 * The authoritative orchestration is source/background.c.
 * The three systems and their terminal targets are:
 * regularized conformal bounce at b=0.8, expanding conformal evolution to
 * N=3, and expanding e-fold evolution to epsilon_H=1. The onset is the
 * bracketed downward epsilon_H=1 root between N=3 and min(8,N_end-1).
 * The optional late conformal clock starts at N=3 and ends at N_onset+0.01.
 * Calibration matches log(k_pivot,sim/(factor*k_reference))=0 on the
 * original field bracket [15.9,16.06], then solves exp(N_pivot) H(N_pivot)
 * = k_pivot,sim on [N_onset,N_end]. Instantaneous and matter-like reheating
 * use the same thermal equations defined above. C root searches are
 * bracketed bisection with tolerance-based
 * regression gates are therefore required. No physical equations are changed.
 *
 * Perturbation lifecycle (v0.1.32)
 *
 * source/perturbations.c ports the frozen separated/perturbations.py
 * algorithm without changing the model. The real canonical fundamental
 * solutions start at (1,0,0,1) and carry endpoints across the three local
 * conformal clocks. The 1001-point frequency scans, window fractions
 * (0.5, 0.75, 1), and profile-specific interval/step prescriptions are
 * retained. The grid is the sorted unique union of fine and early linspace
 * samples and clipped segment offsets; all weights are positive trapezoidal
 * weights. The NO functional uses the same scaled fundamentals and batched
 * multistart algorithm, with a warm start for the finer grid. The matching
 * coordinate is N_onset - 1. The horizon crossing solves exp(N)H(N)=k by
 * bracketed bisection (width <=1e-12), unless k<=aH at onset, in which case
 * crossing is onset. Freeze-out evaluations remain max(N_onset+11,N_cross+9)
 * and max(N_onset+13,N_cross+11). The stable q=u/a equation, scalar/tensor
 * powers, Wronskian and physical acceptance limits are unchanged. Strict
 * FP64 arithmetic is used throughout; different root and libm rounding can
 * prevent bitwise agreement. No external numerical C dependency is used.
 *
 * Classical GR lifecycle (v0.1.33)
 *
 * The original independent same-potential GR reference is frozen as
 * separated/classical.py. The port does not replace the T-model with
 * a different inflationary potential, nor does it use an LQC Friedmann factor
 * on the GR control branch.
 *
 * With e-fold time N and field velocity v, the classical background obeys
 * H^2 = (v^2/2 + V)/3, dphi/dN = v/H and dv/dN = (-3Hv - V_phi)/H.
 * The initial phi is 2.2 and v = -V_phi/sqrt(3V). The end event is epsilon_H=1.
 * Define N_p = N_end - N_remaining, a = exp(N-N_p), and k = (k/k_p) H(N_p).
 * The dimensionless depth r = k/(aH) gives the WKB starting root r=depth and
 * horizon-crossing root r=1. Both roots are bracketed on the original
 * classical trajectory; no new approximation to horizon crossing is used.
 *
 * The existing named equations in source/equations.c evaluate the scalar
 * logarithmic normalization derivative L, scalar potential U_GR, and the WKB
 * frequency ratio f = sqrt(1 + (-(2-epsilon_H)+U_GR/H^2)/r^2), taking U_GR=0
 * for tensors. The frequency derivative is the original central difference
 * with half-width .001 in N. The scaled initial complex mode has real
 * amplitude 1/sqrt(f) and derivative (-1-L-f_N/(2f)-i r f)/sqrt(f), with L=0
 * for tensors. Curvature and tensor variables each obey the same equations as
 * the original GR reference: R_NN = -(3-epsilon_H+2L)R_N-r^2 R and
 * q_NN = -(3-epsilon_H)q_N-r^2 q. The paired four-complex-variable state uses
 * eight interleaved FP64 components in DOP853. Its error controller uses the
 * four complex magnitudes. Outputs at crossing+7, +9 and +11 preserve the
 * original normalization by a_initial sqrt(2k), including H_initial/v_initial
 * for scalar curvature, and the original scalar and tensor power prefactors.
 *
 * Check event location and stage summation with tolerance refinement rather
 * than requiring bitwise equality across numerical implementations. Existing
 * LQC mode calculations use their unchanged four-component/complex-two layout.
 *
 * Primordial reconstruction (v0.1.43)
 *
 * For positive ordered samples, set x = log(k), y = log(P). On each interval,
 * use the cubic Hermite polynomial with monotone PCHIP nodal derivatives: zero
 * at an interior change of secant sign or zero secant, otherwise the weighted
 * harmonic mean with weights 2*h_next+h_previous and h_next+2*h_previous.
 * Use the one-sided, sign-limited PCHIP boundary derivatives. Exponentiate the
 * polynomial; never extrapolate the PCHIP. At exact k knots return the stored
 * power.
 *
 * With the independent GR scalar pivot P_S^GR(0.05), apply a common
 * multiplicative normalization A = 2.1e-9 / P_S^GR(0.05) to both sectors and
 * both models. The GR tilt is 1 + d log(P_S^GR)/d log(k) at the pivot, and the
 * GR tensor-to-scalar ratio is the ratio of the two raw pivot powers. These are
 * not LQC fitted tilts.
 *
 * For each selected exact LQC anchor and vacuum window, use level 32 and tight
 * mode/background tolerances, GR depth 400 and freeze +11 e-folds. Inside the
 * LQC solved range interpolate normalized powers in log-log space. Below the
 * first solved point use the normalized first power times (k/k_min)^3; above
 * the last point use the normalized GR power, without introducing UV smoothing.
 * For an intermediate factor f between anchors f0 and f1, define C_i(k) =
 * log(P_i(k)/ P_GR(k)), and evaluate shifted C_i(k*f/f_i) on the dense log
 * grid, using linear interpolation of log corrections, continuation of the
 * first IR log slope and zero correction beyond the UV grid. The interpolation
 * weight is w = log(f/f0)/log(f1/f0); the resulting power is
 * P_GR(k)*exp((1-w)*C_0 + w*C_1). No factor extrapolation is permitted. The
 * 20,000-point grid covers 1e-7 to 100 Mpc^-1. These tails and scale
 * interpolations are reconstruction conventions, not new exact solved
 * perturbation modes. Read-only analysis is separate from build-bound resume,
 * and checks convergence for the relevant complete groups.
 *
 * Calibration-to-mode dependency pipeline (v0.1.44)
 *
 * No background or perturbation equation is altered. For registered background
 * configuration b=(history, factor, numerical setting), take the validated
 * calibration checkpoint result B_b. Construct the LQC task using
 * phi_B=B_b.bounce_field and k_sim=k_Mpc*B_b.simulation_pivot/k_pivot,Mpc,
 * with the registered background and mode tolerances. The scheduling duration
 * is B_b.onset_conformal. For GR, choose the minimum registered factor at the
 * same history and numerical setting and take its pivot_remaining; the
 * physical pivot ratio remains k_Mpc/k_pivot,Mpc. No dependency is inferred
 * from unrelated historical calibration rows. The source and derived task
 * identities are bound by SHA-256 manifests; this changes provenance, not
 * physical equations or solver tolerances.
 *
 * Fixed-input numerical refinement (v0.1.45)
 *
 * This study does not change the physical model or vacuum window. Stages zero
 * through four use ODE tolerance multipliers (1, 1/4, 1/16, 1/16, 1/16),
 * with LQC quadrature multipliers (1, 1, 1, 2, 4) or GR WKB-depth multipliers
 * (1, 1, 1, 2, 4). The calibrated field and simulation wavenumber (LQC), or
 * remaining pivot e-folds and pivot ratio (GR), are held fixed.
 *
 * For a comparison A -> B, relative power change is max |P_B - P_A| / |P_A|,
 * using fine-level rows for all three LQC windows (both freeze evaluations),
 * or all three GR freeze points and both sectors. The objective change is
 * max |J_B-J_A|/max(1,|J_A|); the vacuum change is
 * max(max(|C_B-C_A|,|D_B-D_A|)/D_A) over the LQC fine rows. E-fold differences
 * are absolute, and conformal duration change is relative. The acceptance
 * limits are power 1e-4, objective 1e-4, vacuum 1e-3, e-folds 1e-7 and
 * conformal duration 1e-6. GR uses the power and applicable e-fold metrics.
 * The production physical-quality gates continue to apply independently.
 * These thresholds are engineering convergence criteria, not a cosmological
 * likelihood-error bound. Vacuum-window sensitivity is a separate model choice.
 *
 * Angular transfer and observational interface (v0.1.46)
 *
 * Given a supplied, consistently normalized real linear transfer bank and
 * independent dimensionless primordial scalar and total tensor powers,
 *
 *
 * C_ell^TT = 4*pi*integral dlog(k) [P_S*Delta_ST^2 + P_T*Delta_TT^2]
 * C_ell^EE = 4*pi*integral dlog(k) [P_S*Delta_SE^2 + P_T*Delta_TE^2]
 * C_ell^BB = 4*pi*integral dlog(k) [P_T*Delta_TB^2]
 * C_ell^TE = 4*pi*integral dlog(k) [P_S*Delta_ST*Delta_SE +
 * P_T*Delta_TT*Delta_TE] D_ell^XY = ell*(ell+1)/(2*pi) * (10^6*T_CMB)^2 *
 * C_ell^XY
 *
 *
 * Here the first subscript of Delta denotes scalar/tensor sector and the second
 * T/E/B observable. The scalar and tensor primordial powers already follow the
 * workflow's adopted normalization. The provider must supply tensor transfer
 * amplitudes consistent with total tensor power; no extra factor of two is
 * applied by this interface. The expressions are linear, unlensed and
 * integrated only over the supplied k band. C_ell is dimensionless, D_ell is in
 * microkelvin squared. The nested-grid screen uses fine-grid TT/EE/BB auto
 * power and sqrt(TT*EE) for TE; zero-to-zero contributes no difference. It is
 * not a certified truncation or aliasing bound.
 *
 * For a generic supplied Gaussian covariance Sigma=L L^T, residual
 * r=data-model,
 *
 *
 * z = solve_lower(L,r)
 * log L_G = -0.5*(z^T*z + 2*sum(log(L_ii)) + n*log(2*pi))
 *
 *
 * This is not a Planck-specific likelihood. The existing shared calibration
 * prescription uses four supplied component log likelihoods at standardized
 * calibration nodes x_i=-5+0.05*i (i=0..200), A_i=1+0.0025*x_i. The joint
 * marginalized log likelihood is computed using log-sum-exp of the trapezoid
 * weights times exp(sum(component scores)-x_i^2/2)/sqrt(2*pi), with stride 1
 * or 2. The Gaussian prior is not renormalized after truncation at +/-5 sigma.
 *
 * No numerical LQC/GR equations or existing scientific fingerprints are
 * altered.
 *
 * Convergence-qualified output selection (v0.1.48)
 *
 * For each explicitly selected tight nominal output slot, retain its physical
 * labels, calibration and nominal result group. The output value is the finest
 * child power if the complete four-stage child validates against the nominal
 * parent, all seven refinement comparisons pass, and the finest LQC nested
 * quadrature difference is at most 1e-4. The LQC stage-4 effective level is
 * 4 * 32 = 128. GR uses stage-4 depth 4 * 400 = 1600 and the final freeze-out.
 * The nominal 1% coverage/convergence screens are still evaluated on nominal
 * results. They are not relaxed, and missing nominal samples cannot be
 * replaced. All nonselected output slots use the original tight nominal power.
 * The PCHIP, IR/UV and scale interpolation prescriptions are unchanged. The GR
 * pivot normalization uses the selected GR pivot when present; the same
 * amplitude multiplies all four reconstructed powers. Neither this local
 * substitution nor the selection manifest establishes a global error bound on
 * CMB observables.
 *
 * The selected child manifest hashes the domain LQC selected refinement v1
 * (including its terminal zero), LE64 child run ID, five 64-byte ASCII hashes
 * (child design, parent executable, worker executable, source, original
 * source manifest), and the four stage result hashes in stage order. Selected
 * primordial dependencies append the ASCII domain
 * LQC_SELECTED_REFINEMENTS_V1 (no terminal zero), followed by each LE64 child
 * run ID and 64-byte child manifest, in canonical nominal task order, to the
 * unchanged nominal dependency encoding. No selection suffix is written for a
 * nominal record. The selected association rows commit atomically with the
 * primordial catalog and dense values.
 *
 * Late-time background (v0.1.49, distinct from primordial LQC)
 *
 * Let h=H0/100, omega_i=Omega_i h^2 and Q(a)=a^4(H(a)/100)^2.
 * Photon density is rho_gamma0=(pi^2/15)(k_B T0)^4/(hbar^3 c^5)
 * (as a mass-equivalent density); omega_gamma=rho_gamma0/rho_crit100,
 * rho_crit100=3 (100 km/s/Mpc)^2/(8 pi G). With r_T=(4/11)^(1/3),
 * f_nu=(7/8) r_T^4, I3=7 pi^4/120, T_nu0=r_T T0, y=a m/(k_B T_nu0):
 *
 * - Massive rho_nu a^4 / (rho_crit100 c^2) = omega_gamma f_nu / I3
 * times integral q^2 sqrt(q^2+y^2)/(exp(q)+1) dq.
 * - Massive p_nu a^4 / (rho_crit100 c^2) = omega_gamma f_nu / (3 I3)
 * times integral q^4 / [sqrt(q^2+y^2)(exp(q)+1)] dq.
 * - For m>0 the total mass is assigned to one thermal species; residual
 * massless omega_nu = omega_gamma f_nu (N_eff-1). For m=0 use all N_eff
 * massless and no massive component.
 * - Q=omega_gamma+omega_nu_massless+a^4 rho_nu_massive/(rho_crit100 c^2)
 * +(omega_b+omega_c)a+omega_Lambda a^4; flat closure Q(1)=h^2.
 * - d eta/da=(c/100)/sqrt(Q), d(ct)/da=a d eta/da, where c in km/s
 * and eta and ct in Mpc. H=100 sqrt(Q)/a^2.
 * - R=3 omega_b a/(4 omega_gamma), c_s/c=1/sqrt(3(1+R)),
 * d r_s/da=(c_s/c) d eta/da. chi=eta(1)-eta(a), D_A=a chi.
 *
 * For supplied ionization x_e=n_e/n_H and helium mass fraction Y:
 *
 * - n_H=(1-Y) rho_crit100 omega_b/(m_p a^3), n_e=x_e n_H.
 * - Positive opacity kappa=a n_e sigma_T (convert from m^-1 to Mpc^-1).
 * - tau(a)=integral_a^1 kappa d eta, transmission=exp(-tau),
 * visibility=kappa exp(-tau) (per Mpc); integral g d eta over the
 * supplied domain equals 1-exp(-tau(a_min)).
 *
 * All quantities refer to an idealized flat post-annihilation background;
 * formal early integration, one-massive-species approximation, pressureless
 * baryons and externally supplied x_e and T_b are explicit restrictions.
 * No actual thermodynamic history or Boltzmann hierarchy is solved here.
 *
 * Historical observational reference (not an active likelihood)
 *
 * The isolated v0.1.49 archive retains Plik-lite chi-square, its quadratic
 * calibration score in A^-2, paired importance-weighted log evidence ratios,
 * ESS and delete-one-replicate jackknife errors. Physical transfer generation,
 * Planck-specific likelihoods and evidence integration are pending.
 * The historical phenomenological amplitude rescales both primordial sectors
 * by the scalar amplitude ratio. Do not equate generic Gaussian fixtures
 * with a physical observational likelihood.
 */
