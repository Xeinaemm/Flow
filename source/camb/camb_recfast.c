/* C implementation of CAMB 1.6.6 recfast.f90, RECFAST 1.5.2.
 * Based on Seager, Sasselov & Scott (1999, 2000) and Wong, Moss & Scott
 * (2008), with CAMB's escape and temperature corrections.
 * RECFAST was developed by Douglas Scott. See LICENSE-CAMB.
 */
#include <camb/camb_recfast.h>
#include <camb/camb_integrator.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <flow_real.h>
#include <stdlib.h>

enum { hydrogen, helium, gas_temperature, variables };
enum { singlet, triplet, line_count };
enum {
  redshift,
  electrons,
  temperature,
  electron_spline,
  temperature_spline,
  columns
};

typedef struct {
  const late_model_t *model;
  camb_recfast_options_t options;
  real_t helium_ratio, hydrogen_today, hubble_today;
  real_t omega_m, omega_k, equality_a;
  real_t phase, compton, fudge;
  real_t hydrogen_ground, hydrogen_lyman, hydrogen_binding;
  real_t helium_ground, helium_second, triplet_binding;
  real_t excitation[line_count], splitting[line_count], hydrogen_escape;
} recfast_t;

camb_recfast_options_t camb_recfast_defaults(void)
{
  const camb_recfast_constants_t *fit = &accepted_constants.recfast;
  return (camb_recfast_options_t){
      .hydrogen_correction = 1,
      .helium_switch = CAMB_HE_BOTH_CONTINUUM,
      .hydrogen_fudge = fit->nominal_hydrogen_fudge,
      .helium_fudge = accepted_constants.helium_lines[singlet].continuum_power,
      .amplitude = {-fit->bump_1_amplitude, fit->bump_2_amplitude},
      .center = {fit->bump_1_center, fit->bump_2_center},
      .width = {fit->bump_1_width, fit->bump_2_width}};
}

/* The INI fudge is specified before the switch-dependent rate offset. */
static real_t effective_hydrogen_fudge(const camb_recfast_options_t *o)
{
  const camb_recfast_constants_t *fit = &accepted_constants.recfast;
  real_t fudge = o->hydrogen_fudge;
  if (o->hydrogen_correction)
    fudge -= fit->nominal_hydrogen_fudge - fit->hydrogen_fudge;
  return fudge;
}

int camb_recfast_options_valid(const camb_recfast_options_t *o)
{
  if (!o)
    return 0;
  real_t fudge = effective_hydrogen_fudge(o);
  if (!(fudge > 0.) || !real_isfinite(fudge) || !(o->helium_fudge > 0.) ||
      !real_isfinite(o->helium_fudge) ||
      (o->hydrogen_correction != 0 && o->hydrogen_correction != 1) ||
      o->helium_switch < CAMB_HE_PEEBLES ||
      o->helium_switch > CAMB_HE_BOTH_CONTINUUM)
    return 0;
  for (size_t j = 0; j < sizeof o->width / sizeof *o->width; ++j)
    if (!(o->width[j] > 0.) || !real_isfinite(o->width[j]) ||
	!real_isfinite(o->center[j]) || !real_isfinite(o->amplitude[j]))
      return 0;
  return 1;
}

static int initialize(recfast_t *r, const late_model_t *model, real_t helium_y,
		      const camb_recfast_options_t *options)
{
  const accepted_constants_t *c = &accepted_constants;
  r->model = model;
  r->options = options ? *options : camb_recfast_defaults();
  const camb_recfast_options_t *o = &r->options;
  if (!camb_recfast_options_valid(o))
    return 1;
  r->fudge = effective_hydrogen_fudge(o);
  r->helium_ratio = helium_to_hydrogen_number_ratio(helium_y);
  r->hydrogen_today =
      equation_hydrogen_density_today(model->c.omega_b, helium_y);
  r->hubble_today = equation_hubble_per_second(model->c.hubble);
  real_t h = equation_reduced_hubble(model->c.hubble);
  r->omega_m = model->omega_m / (h * h);
  r->omega_k = model->omega_curvature / (h * h);
  real_t radiation = model->s.omega_gamma + model->s.omega_nu_massless;
  for (unsigned i = 0; i < model->neutrinos.count; ++i)
    radiation += model->relativistic_density[i];
  r->equality_a = radiation / model->omega_m;
  r->phase = two_pi * (c->atomic.electron_mass_kg / c->late.planck_j_s) *
	     (c->late.boltzmann_j_k / c->late.planck_j_s);
  r->compton = equation_compton_temperature_prefactor();
  r->hydrogen_ground =
      equation_wavenumber_kelvin(c->atomic.rydberg_wavenumber_m_inv);
  r->hydrogen_lyman =
      equation_wavenumber_kelvin(c->atomic.lyman_alpha_wavenumber_m_inv);
  r->hydrogen_binding = r->hydrogen_ground - r->hydrogen_lyman;
  r->helium_ground =
      equation_wavenumber_kelvin(c->recfast.helium_ionization_m_inv);
  r->helium_second = equation_wavenumber_kelvin(c->recfast.helium_second_m_inv);
  r->triplet_binding =
      equation_wavenumber_kelvin(c->recfast.triplet_ionization_m_inv);
  for (size_t i = 0; i < line_count; ++i) {
    real_t metastable = c->helium_lines[i].metastable_m_inv;
    r->excitation[i] = equation_wavenumber_kelvin(metastable);
    r->splitting[i] = equation_wavenumber_kelvin(
	c->helium_lines[i].resonance_m_inv - metastable);
  }
  real_t wavelength = REAL_C(1.) / c->atomic.lyman_alpha_wavenumber_m_inv;
  r->hydrogen_escape = wavelength * wavelength * wavelength / (8. * pi);
  return 0;
}

/* Return H (1+z) dx_H/dz. The gas temperature sets both detailed-balance rates.
 * RECFAST imposes equilibrium above the switch and briefly evolves the
 * equilibrium rate before introducing the Lyman-alpha escape factor. */
static real_t hydrogen_rate(const recfast_t *r, real_t ion, real_t xe, real_t n,
			    real_t gas, real_t radiation, real_t phase,
			    real_t hubble)
{
  const camb_recfast_constants_t *fit = &accepted_constants.recfast;
  if (ion > fit->equilibrium_ion_fraction)
    return 0.;
  real_t capture = equation_hydrogen_capture(gas);
  real_t photo = capture * phase * real_exp(-r->hydrogen_binding / gas);
  real_t change = xe * ion * n * capture -
		  photo * (1. - ion) * real_exp(-r->hydrogen_lyman / gas);
  if (ion > fit->hydrogen_escape_fraction)
    return change;
  real_t escape = r->hydrogen_escape / hubble;
  if (r->options.hydrogen_correction) {
    const camb_recfast_options_t *o = &r->options;
    real_t log_temperature = real_log(radiation / fit->log_temp_pivot_k);
    real_t correction = 1.;
    for (size_t j = 0; j < sizeof o->width / sizeof *o->width; ++j) {
      real_t z = (log_temperature - o->center[j]) / o->width[j];
      correction += o->amplitude[j] * real_exp(-z * z);
    }
    escape *= correction;
  }
  real_t depth = escape * n * (1. - ion);
  real_t decay = 1. + depth * fit->two_photon_s;
  return change * decay / (decay / r->fudge + depth * photo);
}

/* Decay rate with Sobolev escape and optional absorption by neutral H.
 * The triplet channel has an extra statistical weight in its continuum
 * term. The singlet continuum exponent is a RECFAST input. */
static real_t helium_escape(const recfast_t *r, size_t line, real_t neutral_he,
			    real_t neutral_h, real_t gas, real_t hubble,
			    int continuum)
{
  const accepted_constants_t *c = &accepted_constants;
  real_t wave = REAL_C(1.) / c->helium_lines[line].resonance_m_inv;
  real_t decay = c->helium_lines[line].resonance_decay_s;
  real_t area = wave * wave / (8. * pi);
  real_t optical_depth = 3. * decay * area * wave * neutral_he / hubble;
  real_t probability = -real_expm1(-optical_depth) / optical_depth;
  if (continuum) {
    real_t doppler = real_sqrt(2. * c->late.boltzmann_j_k * gas /
			       c->atomic.helium4_atom_mass_kg) /
		     wave;
    real_t gamma =
	3. * decay * area * neutral_he /
	(real_sqrt(pi) * c->helium_lines[line].hydrogen_cross_section_m2 *
	 doppler * neutral_h);
    real_t exponent = line == singlet ? r->options.helium_fudge
				      : c->helium_lines[line].continuum_power;
    real_t absorption =
	REAL_C(1.) / (1. + c->helium_lines[line].continuum_scale *
			       real_pow(gamma, exponent));
    probability += line == singlet ? absorption : absorption / 3.;
  }
  return decay * probability;
}

static real_t helium_rate(const recfast_t *r, real_t ion_h, real_t ion_he,
			  real_t xe, real_t n, real_t gas, real_t phase,
			  real_t hubble)
{
  const accepted_constants_t *c = &accepted_constants;
  const camb_recfast_constants_t *fit = &c->recfast;
  if (ion_he < fit->helium_freeze_fraction || r->helium_ratio == 0.)
    return 0.;
  camb_recfast_helium_t channel = r->options.helium_switch;
  if (ion_he < fit->helium_escape_min || ion_he > fit->helium_escape_max)
    channel = CAMB_HE_PEEBLES;
  real_t neutral = 1. - ion_he, neutral_he = r->helium_ratio * n * neutral;
  real_t capture = equation_helium_capture(singlet, gas);
  real_t photo = c->atomic.helium_first_saha_weight * capture * phase *
		 real_exp(-(r->helium_ground - r->excitation[singlet]) / gas);
  real_t escape;
  if (channel == CAMB_HE_PEEBLES) {
    real_t wave = REAL_C(1.) / c->helium_lines[singlet].resonance_m_inv;
    escape = wave * wave * wave / (8. * pi * hubble);
  } else {
    int continuum = (channel == CAMB_HE_SINGLET_CONTINUUM ||
		     channel >= CAMB_HE_BOTH_SINGLET_CONTINUUM) &&
		    ion_h < fit->hydrogen_singlet_limit;
    real_t rate = helium_escape(r, singlet, neutral_he, n * (1. - ion_h), gas,
				hubble, continuum);
    escape = REAL_C(1.) / (3. * rate * neutral_he);
  }
  real_t boltzmann = real_exp(
      real_fmin(fit->boltzmann_log_limit, r->splitting[singlet] / gas));
  real_t depth = escape * neutral_he * boltzmann;
  real_t factor = (1. + depth * c->helium_two_photon_s) /
		  (1. + depth * (c->helium_two_photon_s + photo));
  real_t change = (xe * ion_he * n * capture -
		   photo * neutral * real_exp(-r->excitation[singlet] / gas)) *
		  factor;
  if (channel >= CAMB_HE_TRIPLET) {
    int continuum = (channel == CAMB_HE_TRIPLET_CONTINUUM ||
		     channel == CAMB_HE_BOTH_CONTINUUM) &&
		    ion_h <= fit->hydrogen_triplet_limit;
    real_t rate = helium_escape(r, triplet, neutral_he, n * (1. - ion_h), gas,
				hubble, continuum);
    rate *= real_exp(-r->splitting[triplet] / gas);
    capture = equation_helium_capture(triplet, gas);
    photo = capture * phase * (c->atomic.helium_first_saha_weight / 3.) *
	    real_exp(-r->triplet_binding / gas);
    change += (xe * ion_he * n * capture -
	       3. * photo * neutral * real_exp(-r->excitation[triplet] / gas)) *
	      rate / (rate + photo);
  }
  return change;
}

static int ionization_rhs(const void *context, real_t z, const real_t *y,
			  real_t *dy)
{
  const recfast_t *r = context;
  const real_t u = 1. + z, gas = y[gas_temperature];
  const real_t xe = y[hydrogen] + r->helium_ratio * y[helium];
  /* Stiff hydrogen equilibrium can overshoot in an intermediate stage. */
  if (!(xe > 0.) || !(gas > 0.) || !(u > 0.))
    return CAMB_DVERK_RETRY;
  real_t n = r->hydrogen_today * u * u * u;
  real_t radiation = r->model->c.temperature * u;
  real_t hubble = late_hubble_s(r->model, REAL_C(1.) / u);
  real_t phase = r->phase * gas;
  phase *= real_sqrt(phase);
  dy[hydrogen] =
      hydrogen_rate(r, y[hydrogen], xe, n, gas, radiation, phase, hubble) /
      (hubble * u);
  dy[helium] =
      helium_rate(r, y[hydrogen], y[helium], xe, n, gas, phase, hubble) /
      (hubble * u);

  /* Tight thermal coupling uses the first-order temperature lag.
   * RECFAST approximates dH/dz here, using the relativistic equality
   * scale even when the massive species are becoming nonrelativistic. */
  real_t particles = 1. + r->helium_ratio + xe;
  real_t t2 = radiation * radiation;
  real_t exchange = r->compton * t2 * t2 * xe / particles;
  real_t expansion_time =
      REAL_C(2.) / (3. * r->hubble_today * u * real_sqrt(u));
  if (REAL_C(1.) / exchange <
      accepted_constants.recfast.compton_time_fraction * expansion_time) {
    real_t derivative = r->hubble_today * r->hubble_today / (2. * hubble) *
			(4. * u * u * u * r->equality_a * r->omega_m +
			 3. * r->omega_m * u * u + 2. * r->omega_k * u);
    real_t lag = hubble * radiation / exchange;
    real_t dxe = dy[hydrogen] + r->helium_ratio * dy[helium];
    dy[gas_temperature] =
	r->model->c.temperature +
	lag * ((1. + r->helium_ratio) * dxe / (particles * xe) -
	       derivative / hubble + REAL_C(3.) / u);
  } else {
    dy[gas_temperature] =
	exchange * (gas - radiation) / (hubble * u) + 2. * gas / u;
  }
  return 0;
}

/* Ion fraction x in (base + abundance*x)*x = rhs*(1-x).
 * Rationalizing the positive root avoids cancellation in a hot plasma. */
static real_t equilibrium_ion(const recfast_t *r, real_t u, real_t binding,
			      real_t weight, real_t base, real_t abundance)
{
  real_t t = r->model->c.temperature;
  real_t rhs = weight *
	       real_exp(accepted_constants.atomic.saha_temperature_power *
			    real_log(r->phase * t / u) -
			binding / (t * u)) /
	       r->hydrogen_today;
  if (rhs == 0.)
    return 0.;
  real_t b = base + rhs;
  return 2. * rhs / (real_sqrt(b * b + 4. * abundance * rhs) + b);
}

static int tabulate(const recfast_t *r, real_t *axis, real_t *xe, real_t *tb)
{
  const camb_recfast_constants_t *fit = &accepted_constants.recfast;
  const real_t f = r->helium_ratio;
  const real_t today = r->model->c.temperature;
  real_t y[variables] = {1., 1., today * (1. + CAMB_RECFAST_SAMPLES)};
  real_t work[CAMB_DVERK_WORK_ROWS * variables];
  camb_dverk_t solver = {.x = CAMB_RECFAST_SAMPLES};
  /* Evolve from high to low redshift. Store results in ascending order
   * so the same natural-spline implementation can serve other solvers. */
  for (size_t j = CAMB_RECFAST_SAMPLES; j-- > 0;) {
    real_t z = (real_t)j, u = 1. + z;
    real_t scaled = today * u / fit->log_temp_pivot_k - 1.;
    axis[j] = z;
    if (scaled > fit->helium_saha_z ||
	y[helium] > fit->equilibrium_ion_fraction) {
      y[gas_temperature] = today * u;
      y[hydrogen] = 1.;
      y[helium] = 1.;
      if (scaled > fit->fully_ionized_z)
	xe[j] = 1. + accepted_constants.atomic.helium_nuclear_charge * f;
      else if (scaled > fit->singly_ionized_z)
	xe[j] = 1. + f * (1. + equilibrium_ion(r, u, r->helium_second, 1.,
					       1. + f, f));
      else if (scaled > fit->helium_saha_z)
	xe[j] = 1. + f;
      else {
	y[helium] =
	    f > 0.
		? equilibrium_ion(
		      r, u, r->helium_ground,
		      accepted_constants.atomic.helium_first_saha_weight, 1., f)
		: 0.;
	xe[j] = 1. + f * y[helium];
      }
      solver.x = z;
    } else {
      int equilibrium = y[hydrogen] > fit->equilibrium_ion_fraction;
      if (camb_dverk_advance(&solver, ionization_rhs, r, z,
			     fit->integration_tolerance, variables, y, work,
			     sizeof work / sizeof *work))
	return 1;
      if (equilibrium)
	y[hydrogen] = equilibrium_ion(r, u, r->hydrogen_ground, 1., 0., 1.);
      xe[j] = y[hydrogen] + f * y[helium];
    }
    tb[j] = y[gas_temperature];
    if (!(xe[j] >= 0.) || !real_isfinite(xe[j]) || !(tb[j] > 0.) ||
	!real_isfinite(tb[j]))
      return 1;
  }
  return 0;
}

typedef struct {
  const late_model_t *model;
  const real_t *redshift, *xe, *second;
  real_t opacity_today, loading_today;
} optical_history_t;

/** Integrate the natural spline of d tau/dz, then invert the final cell.
 * A uniform unit-redshift table is intrinsic to RECFAST 1.5.2. */
static int unit_depth(const real_t *z, const real_t *rate, real_t *second,
		      real_t *result)
{
  const size_t n = CAMB_RECFAST_SAMPLES;
  if (camb_natural_spline(z, rate, n, second))
    return 1;
  real_t depth = 0.;
  for (size_t j = 1; j < n; ++j) {
    real_t width = z[j] - z[j - 1];
    real_t increment = equation_spline_integral(width, rate[j - 1], rate[j],
						second[j - 1], second[j]);
    if (!(increment >= 0.) || !real_isfinite(increment))
      return 1;
    if (depth + increment >= 1.) {
      real_t lo = 0., hi = 1.;
      while (width * (hi - lo) >
	     policy_constants.cmb_history.epoch_redshift_tolerance) {
	real_t t = .5 * (lo + hi);
	real_t value = equation_spline_value(width, t, rate[j - 1], rate[j],
					     second[j - 1], second[j]);
	real_t curvature = equation_linear(second[j - 1], second[j], t);
	real_t part = equation_spline_integral(width * t, rate[j - 1], value,
					       second[j - 1], curvature);
	if (depth + part < 1.)
	  lo = t;
	else
	  hi = t;
      }
      *result = equation_linear(z[j - 1], z[j], .5 * (lo + hi));
      return 0;
    }
    depth += increment;
  }
  return 1;
}

/** CAMB results.f90 ddamping_da. The diffusion scale is evaluated before
 * applying the low-redshift electron excess from reionization. */
static real_t diffusion_variance_da(const void *context, real_t a)
{
  const optical_history_t *h = context;
  real_t z = equation_redshift(a);
  const size_t n = CAMB_RECFAST_SAMPLES;
  real_t xe = z >= h->redshift[n - 1]
		  ? h->xe[n - 1]
		  : camb_spline_value(h->redshift, h->xe, h->second, n, z);
  real_t opacity = h->opacity_today * xe / (a * a);
  return equation_photon_diffusion_rate(h->loading_today * a, opacity) *
	 late_deta_da(h->model, a);
}

static int recombination_epochs(const optical_history_t *h, real_t *rate,
				real_t *second, camb_recfast_epochs_t *out)
{
  camb_recfast_epochs_t epochs = {0};
  for (size_t j = 0; j < CAMB_RECFAST_SAMPLES; ++j) {
    real_t a = equation_scale_factor(h->redshift[j]);
    rate[j] = h->xe[j] * h->opacity_today * late_deta_da(h->model, a);
  }
  if (unit_depth(h->redshift, rate, second, &epochs.z_star))
    return 1;
  for (size_t j = 0; j < CAMB_RECFAST_SAMPLES; ++j)
    rate[j] /= h->loading_today * equation_scale_factor(h->redshift[j]);
  if (unit_depth(h->redshift, rate, second, &epochs.z_drag))
    return 1;
  real_t variance = camb_romberg(
      diffusion_variance_da, h, policy_constants.cmb_history.minimum_initial_a,
      equation_scale_factor(epochs.z_star),
      policy_constants.cmb_history.diffusion_tolerance, CAMB_ROMBERG_MAX, 0);
  if (!(variance > 0.) || !real_isfinite(variance))
    return 1;
  epochs.k_d_mpc_inv = REAL_C(1.) / real_sqrt(variance);
  *out = epochs;
  return 0;
}

int camb_recfast_calculate(const late_model_t *model, real_t helium_y,
			   const camb_recfast_options_t *options,
			   const real_t *a, size_t count,
			   const late_point_t *background, thermo_point_t *out,
			   camb_recfast_epochs_t *epochs)
{
  recfast_t r;
  const size_t n = CAMB_RECFAST_SAMPLES;
  if (!model || !out || !(model->c.omega_b > 0.) ||
      !(helium_y >= 0. &&
	helium_y <= policy_constants.late_grid.max_helium_y) ||
      late_axis_invalid(a, count) || initialize(&r, model, helium_y, options))
    return 1;
  real_t *table = calloc(columns * n + 2 * count, sizeof *table);
  if (!table)
    return 1;
  real_t *axis = table + redshift * n;
  real_t *x = table + electrons * n, *t = table + temperature * n;
  real_t *xx = table + electron_spline * n,
	 *tt = table + temperature_spline * n;
  real_t *xe = table + columns * n, *tb = xe + count;
  int rc = 1;
  if (tabulate(&r, axis, x, t) || camb_natural_spline(axis, x, n, xx) ||
      camb_natural_spline(axis, t, n, tt))
    goto done;
  for (size_t i = 0; i < count; ++i) {
    real_t z = equation_redshift(a[i]);
    if (z >= axis[n - 1]) {
      xe[i] = x[n - 1];
      tb[i] = model->c.temperature / a[i];
    } else {
      xe[i] = camb_spline_value(axis, x, xx, n, z);
      tb[i] = camb_spline_value(axis, t, tt, n, z);
    }
    if (!real_isfinite(xe[i]))
      goto done;
    /* Natural spline roundoff in the fully ionized plateau. */
    xe[i] = real_fmin(1. + accepted_constants.atomic.helium_nuclear_charge *
			       r.helium_ratio,
		      xe[i]);
  }
  rc = camb_late_thermodynamics_model(model, helium_y, a, xe, tb, count,
				      background, out);
  if (!rc && epochs) {
    const optical_history_t h = {
	.model = model,
	.redshift = axis,
	.xe = x,
	.second = xx,
	.opacity_today = equation_thomson_opacity_today(r.hydrogen_today),
	.loading_today = equation_baryon_loading(model->c.omega_b,
						 model->s.omega_gamma, 1.)};
    /* Interpolated temperatures are in out. Reuse the two scratch columns. */
    rc = recombination_epochs(&h, t, tt, epochs);
  }
done:
  free(table);
  return rc;
}

int camb_recfast_history(const late_model_t *model, real_t helium_y,
			 const camb_recfast_options_t *options, const real_t *a,
			 size_t count, const late_point_t *background,
			 thermo_point_t *out)
{
  return camb_recfast_calculate(model, helium_y, options, a, count, background,
				out, NULL);
}
