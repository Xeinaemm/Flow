/* Dark-age collision and equilibrium spin-temperature equations from
 * CAMB 1.6.6. Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_spline.h>
#include <camb/camb_21cm.h>
#include <constants.h>
#include <equations.h>
#include <camb/camb_integrator.h>
#include <camb/camb_source_window.h>
#include <late_model.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

static int hydrogen_rate(double temperature, double *rate, double *slope)
{
  const double *kelvin = accepted_constants.camb_21cm_fits.hh_collision_kelvin;
  const float *coefficients =
      accepted_constants.camb_21cm_fits.hh_collision_rates_cm3_s;
  if (temperature <= kelvin[0] ||
      temperature >= kelvin[CAMB_21CM_RATE_TABLE_COUNT - 1]) {
    *rate = coefficients[temperature <= kelvin[0]
			     ? 0
			     : CAMB_21CM_RATE_TABLE_COUNT - 1] *
	    accepted_constants.camb_21cm_fits.rate_cm3_to_m3;
    *slope = 0.;
    return 0;
  }

  double x[CAMB_21CM_RATE_TABLE_COUNT], y[CAMB_21CM_RATE_TABLE_COUNT],
      second[CAMB_21CM_RATE_TABLE_COUNT] = {0};
  for (size_t i = 0; i < CAMB_21CM_RATE_TABLE_COUNT; ++i) {
    x[i] = log(kelvin[i]);
    y[i] =
	log(coefficients[i] * accepted_constants.camb_21cm_fits.rate_cm3_to_m3);
  }
  if (camb_natural_spline(x, y, CAMB_21CM_RATE_TABLE_COUNT, second))
    return 1;
  double point = log(temperature);
  size_t hi = 1;
  while (temperature >= kelvin[hi])
    ++hi;
  size_t lo = hi - 1;
  double width = x[hi] - x[lo];
  double a = (x[hi] - point) / width, b = 1. - a;
  *rate =
      exp(camb_spline_value(x, y, second, CAMB_21CM_RATE_TABLE_COUNT, point));
  *slope = (y[hi] - y[lo]) / width +
	   ((3. * b * b - 1.) * second[hi] - (3. * a * a - 1.) * second[lo]) *
	       width / 6.;
  return 0;
}

int camb_21cm_collision_rates(double temperature,
			      camb_21cm_collision_rates_t *out)
{
  const double *fit = accepted_constants.camb_21cm_fits.eh_fit_coefficients;
  if (!out || !isfinite(temperature) || temperature <= 0.)
    return 1;
  double x = log(temperature), polynomial = fit[0], derivative = 0.;
  for (size_t i = 1; i < CAMB_21CM_ELEC_FIT_COEFFS; ++i) {
    derivative = derivative * x + polynomial;
    polynomial = polynomial * x + fit[i];
  }
  camb_21cm_collision_rates_t rates = {
      .electron_rate =
	  exp(polynomial) * accepted_constants.camb_21cm_fits.rate_cm3_to_m3,
      .electron_log_slope = derivative,
  };
  if (!isfinite(rates.electron_rate) ||
      hydrogen_rate(temperature, &rates.hydrogen_rate,
		    &rates.hydrogen_log_slope))
    return 1;
  *out = rates;
  return 0;
}

/** Return the fraction absorbed at @optical_depth, including the thin limit. */
static double absorbed_fraction(double optical_depth)
{
  return -expm1(-optical_depth);
}

/**
 * relax_with_constant_source - Advance a linear relaxation equation.
 * @value: Value at the start of the step.
 * @depth: Step duration times the interval-averaged damping rate.
 * @step: Step duration in conformal Mpc.
 * @driver: Interval-averaged source per conformal Mpc.
 *
 * Return the stepped value, with the undamped limit evaluated directly.
 */
static double relax_with_constant_source(double value, double depth,
					 double step, double driver)
{
  double response = depth == 0. ? 1. : absorbed_fraction(depth) / depth;

  return exp(-depth) * value + (step * response) * driver;
}

/** Return the fractional response of absorption to a change in optical depth.
 * @depth: Optical depth.
 * @absorbed: Fraction of incident radiation absorbed at that depth.
 */
static double absorption_log_derivative(double depth, double absorbed)
{
  return depth == 0. ? 1. : depth * exp(-depth) / absorbed;
}

/** Physical optical depth multiplied by spin temperature, in kelvin. */
static double optical_depth_times_spin(double density, double expansion)
{
  const double light = accepted_constants.units.meters_per_km *
		       accepted_constants.late.light_km_s;
  const double wavelength =
      light / accepted_constants.camb_21cm.line_frequency_hz;
  const double planck_over_boltzmann = accepted_constants.late.planck_j_s /
				       accepted_constants.late.boltzmann_j_k;
  return accepted_constants.camb_21cm_fits.spin_exchange_prefactor *
	 wavelength * wavelength * light * planck_over_boltzmann *
	 accepted_constants.camb_21cm.transition_rate_s_inv *
	 (density / expansion);
}

int camb_21cm_spin_temperature(double matter, double radiation, double density,
			       double expansion, double ionized,
			       double electrons, double *out)
{
  camb_21cm_collision_rates_t rates;
  if (!out || !(radiation > 0.) || !isfinite(radiation) || !(density >= 0.) ||
      !isfinite(density) || !(expansion > 0.) || !isfinite(expansion) ||
      !(ionized >= 0. && ionized <= 1.) || !(electrons >= 0.) ||
      !isfinite(electrons) || camb_21cm_collision_rates(matter, &rates))
    return 1;
  double collision = density * ((1. - ionized) * rates.hydrogen_rate +
				electrons * rates.electron_rate);
  double coupling = collision *
		    accepted_constants.camb_21cm.line_temperature_k /
		    accepted_constants.camb_21cm.transition_rate_s_inv;
  double gas = 1. + coupling / matter, photons = 1. + coupling / radiation;
  double depth_spin = optical_depth_times_spin(density, expansion);
  double spin =
      radiation * photons / gas + .5 * depth_spin * (1. / gas - 1. / photons);
  if (!isfinite(spin) || !(spin > 0.))
    return 1;
  *out = spin;
  return 0;
}

int camb_21cm_spin_source(double matter, double radiation, double spin,
			  double density, double expansion, double electrons,
			  const camb_21cm_perturbations_t *delta, double *out)
{
  camb_21cm_collision_rates_t rates;
  if (!delta || !out || !(radiation > 0.) || !isfinite(radiation) ||
      !(spin > 0.) || !isfinite(spin) || !(density >= 0.) ||
      !isfinite(density) || !(expansion > 0.) || !isfinite(expansion) ||
      !(electrons >= 0. && electrons <= 1.) ||
      camb_21cm_collision_rates(matter, &rates))
    return 1;

  double hydrogen = density * (1. - electrons) * rates.hydrogen_rate;
  double electron = density * electrons * rates.electron_rate;
  double collision = hydrogen + electron;
  double delta_collision = collision * delta->density +
			   (hydrogen * rates.hydrogen_log_slope +
			    electron * rates.electron_log_slope) *
			       delta->matter_temperature +
			   density * electrons *
			       (rates.electron_rate - rates.hydrogen_rate) *
			       delta->electron_fraction;
  double radiative_rate = accepted_constants.camb_21cm.transition_rate_s_inv /
			  accepted_constants.camb_21cm.line_temperature_k;
  double response_gamma = 1. / (collision + radiative_rate * radiation);
  double response_matter = 1. / (collision + radiative_rate * matter);
  double source = delta_collision * (response_gamma - response_matter) +
		  collision * (response_matter * delta->matter_temperature -
			       response_gamma * delta->radiation_temperature);

  /* Cancel both removable singularities before applying the depth
	 * correction. */
  double coupling = collision / radiative_rate;
  double gas = 1. + coupling / matter, photons = 1. + coupling / radiation;
  double contrast = (matter - radiation) / matter / radiation / gas / photons;
  double depth_source =
      coupling * contrast *
      (delta->density - delta->velocity +
       2. * (-response_gamma * delta_collision +
	     delta->radiation_temperature * (collision * response_gamma - 1.)));
  depth_source += contrast * delta_collision / radiative_rate;
  depth_source += coupling / matter / gas / photons *
		  (delta->matter_temperature - delta->radiation_temperature);
  source +=
      .5 * optical_depth_times_spin(density, expansion) / spin * depth_source;
  if (!isfinite(source))
    return 1;
  *out = source;
  return 0;
}
static double hydrogen_density(const cmb_cosmology_t *cosmology,
			       const cmb_history_t *history, double a)
{
  double density_today = history->summary.hydrogen_density_factor_m3 *
			 hydrogen_mass_fraction(cosmology->helium_y);

  return equation_number_density(density_today, a);
}

static int background_at_spin(const cmb_cosmology_t *cosmology,
			      const cmb_history_t *history, size_t node,
			      double spin, camb_21cm_background_t *out)
{
  if (!cosmology || !history || !history->background || !history->thermo ||
      node >= history->count || !out ||
      !(cosmology->helium_y >= 0. && cosmology->helium_y < 1.))
    return 1;
  const late_point_t *point = history->background + node;
  const thermo_point_t *thermo = history->thermo + node;
  double a = point->a;
  if (!(a > 0. && a <= 1.) || thermo->a != a)
    return 1;

  double n_h = hydrogen_density(cosmology, history, a);
  double expansion = equation_hubble_per_second(point->hubble);
  double radiation = cosmology->temperature / a;
  camb_21cm_background_t background = {.spin_kelvin = spin};
  if (spin == 0. && camb_21cm_spin_temperature(
			thermo->baryon_temperature, radiation, n_h, expansion,
			thermo->xe, thermo->xe, &background.spin_kelvin))
    return 1;
  background.optical_depth =
      optical_depth_times_spin(n_h, expansion) / background.spin_kelvin;
  background.brightness_millikelvin =
      absorbed_fraction(background.optical_depth) * a *
      (background.spin_kelvin - radiation) *
      accepted_constants.units.millikelvin_per_kelvin;
  if (!isfinite(background.optical_depth) ||
      !isfinite(background.brightness_millikelvin))
    return 1;
  *out = background;
  return 0;
}

int camb_21cm_background(const cmb_cosmology_t *cosmology,
			 const cmb_history_t *history, size_t node,
			 camb_21cm_background_t *out)
{
  return background_at_spin(cosmology, history, node, 0., out);
}

int camb_21cm_brightness_transfer(double a, double radiation,
				  const camb_21cm_background_t *background,
				  const camb_21cm_perturbations_t *delta,
				  double spin_source, double newtonian_gradient,
				  camb_21cm_brightness_transfer_t *out)
{
  if (!background || !delta || !out || !(a > 0. && a <= 1.) ||
      !(radiation > 0.) || !isfinite(radiation) ||
      !(background->spin_kelvin > 0.) || !isfinite(background->spin_kelvin) ||
      !(background->optical_depth >= 0.) ||
      !isfinite(background->optical_depth))
    return 1;

  double depth = background->optical_depth;
  double absorbed = absorbed_fraction(depth);
  double response = absorption_log_derivative(depth, absorbed);
  double window =
      accepted_constants.units.millikelvin_per_kelvin * a * absorbed;
  double brightness = window * (background->spin_kelvin - radiation);
  /* Multiply by the mean brightness before cancelling the temperature
	 * contrast, so the result is regular at spin_kelvin == radiation. */
  camb_21cm_brightness_transfer_t result = {
      .monopole =
	  brightness * (delta->density +
			(response - 1.) * (delta->density - spin_source -
					   delta->radiation_temperature)) +
	  window * radiation * spin_source,
      .velocity_gradient = brightness * response * newtonian_gradient,
      .matter_temperature = brightness * delta->matter_temperature,
  };
  if (!isfinite(result.monopole) || !isfinite(result.velocity_gradient) ||
      !isfinite(result.matter_temperature))
    return 1;
  *out = result;
  return 0;
}

static double conformal_compton_prefactor(void)
{
  return equation_compton_temperature_prefactor() *
	 (accepted_constants.megaparsec_km /
	  accepted_constants.late.light_km_s);
}

typedef struct {
  double driver, damping, ionization;
} temperature_equation_t;

static int temperature_equation(const cmb_cosmology_t *cosmology,
				const late_point_t *point,
				const thermo_point_t *gas,
				const camb_scalar_sample_t *sample, double k,
				double compton, double helium,
				temperature_equation_t *out)
{
  double a = point->a;
  if (!(a > 0. && a <= 1.) || gas->a != a || !(gas->xe >= 0.) ||
      !(gas->baryon_temperature > 0.) || !isfinite(gas->baryon_temperature) ||
      !isfinite(point->eta))
    return 1;
  double radiation = cosmology->temperature / a;
  double ratio = radiation / gas->baryon_temperature;
  double abundance = 1. + helium + gas->xe;
  double exchange =
      a * compton *
      pow(radiation,
	  accepted_constants.cosmology.blackbody_energy_temperature_power) *
      gas->xe / abundance;
  double photon =
      sample->photon[0] /
      accepted_constants.cosmology.blackbody_energy_temperature_power;
  double damping = exchange * ratio;
  double compression =
      -accepted_constants.cosmology.monatomic_adiabatic_temperature_index * k *
      (sample->metric.expansion + sample->matter.baryon_velocity);
  double driver =
      compression + damping * photon -
      exchange * (1. - ratio) *
	  accepted_constants.cosmology.blackbody_energy_temperature_power *
	  photon;
  double ionization = -exchange * (1. - ratio) * (1. + helium) / abundance;
  if (!isfinite(driver) || !isfinite(damping) || !isfinite(ionization))
    return 1;
  *out = (temperature_equation_t){driver, damping, ionization};
  return 0;
}

int camb_21cm_evolve_matter_temperature(const cmb_cosmology_t *cosmology,
					const cmb_history_t *history,
					const camb_scalar_sample_t *samples,
					const double *ionization_delta,
					size_t first, double k, double initial,
					double *out)
{
  if (!cosmology || !(cosmology->temperature > 0.) ||
      !(cosmology->helium_y >= 0. && cosmology->helium_y < 1.) || !history ||
      !history->background || !history->thermo || first >= history->count ||
      !samples || !out || !(k > 0.) || !isfinite(k) || !isfinite(initial))
    return 1;

  double compton = conformal_compton_prefactor();
  double helium = helium_to_hydrogen_number_ratio(cosmology->helium_y);
  double previous_driver = 0., previous_damping = 0., temperature = initial;
  for (size_t i = first; i < history->count; ++i) {
    const late_point_t *point = history->background + i;
    const thermo_point_t *gas = history->thermo + i;
    temperature_equation_t equation;
    if (temperature_equation(cosmology, point, gas, samples + i, k, compton,
			     helium, &equation))
      return 1;
    double damping = equation.damping;
    double driver =
	equation.driver +
	equation.ionization * (ionization_delta ? ionization_delta[i] : 0.);
    if (!isfinite(driver))
      return 1;
    if (i > first) {
      double step = point->eta - point[-1].eta;
      if (!(step > 0.) || !isfinite(step))
	return 1; /* Integrate the linear relaxation with coefficients * averaged over the interval. This also handles stiff * Compton coupling. */
      double depth = step * (.5 * previous_damping + .5 * damping);
      temperature = relax_with_constant_source(
	  temperature, depth, step, .5 * previous_driver + .5 * driver);
      if (!isfinite(temperature))
	return 1;
    }
    out[i] = temperature;
    previous_driver = driver;
    previous_damping = damping;
  }
  return 0;
}

static int line_mode_source(const cmb_cosmology_t *cosmology,
			    const cmb_history_t *history, size_t node,
			    const camb_scalar_sample_t *sample, double k,
			    double matter_delta, double electron_delta,
			    double spin, camb_21cm_background_t *background,
			    camb_21cm_perturbations_t *delta,
			    double *spin_source)
{
  if (!sample || !(k > 0.) || !isfinite(k) ||
      background_at_spin(cosmology, history, node, spin, background))
    return 1;
  const late_point_t *point = history->background + node;
  const thermo_point_t *gas = history->thermo + node;
  double h = point->conformal_hubble;
  if (!(h > 0.) || !isfinite(h))
    return 1;
  double radiation = cosmology->temperature / point->a;
  *delta = (camb_21cm_perturbations_t){
      .density = sample->matter.baryon_contrast,
      .radiation_temperature =
	  sample->photon[0] /
	  accepted_constants.cosmology.blackbody_energy_temperature_power,
      .matter_temperature = matter_delta,
      .electron_fraction = electron_delta,
      .velocity = (k / h) *
		  (sample->metric.expansion + sample->matter.baryon_velocity) /
		  3.,
  };
  return camb_21cm_spin_source(
      gas->baryon_temperature, radiation, background->spin_kelvin,
      hydrogen_density(cosmology, history, point->a),
      equation_hubble_per_second(point->hubble), gas->xe, delta, spin_source);
}

static int mode_transfer_at_spin(const cmb_cosmology_t *cosmology,
				 const cmb_history_t *history, size_t node,
				 const camb_scalar_sample_t *sample, double k,
				 double matter_delta, double electron_delta,
				 double spin,
				 camb_21cm_background_t *line_background,
				 camb_21cm_brightness_transfer_t *out)
{
  camb_21cm_background_t background;
  camb_21cm_perturbations_t delta;
  double spin_source;
  if (!out ||
      line_mode_source(cosmology, history, node, sample, k, matter_delta,
		       electron_delta, spin, &background, &delta, &spin_source))
    return 1;
  if (line_background)
    *line_background = background;
  const late_point_t *point = history->background + node;
  double gradient = (k / point->conformal_hubble) *
		    (sample->matter.baryon_velocity + sample->metric.shear);
  return camb_21cm_brightness_transfer(
      point->a, cosmology->temperature / point->a, &background, &delta,
      spin_source, gradient, out);
}

int camb_21cm_mode_transfer(const cmb_cosmology_t *cosmology,
			    const cmb_history_t *history, size_t node,
			    const camb_scalar_sample_t *sample, double k,
			    double matter_delta, double electron_delta,
			    camb_21cm_brightness_transfer_t *out)
{
  return mode_transfer_at_spin(cosmology, history, node, sample, k,
			       matter_delta, electron_delta, 0., NULL, out);
}

static int
project_gaussian(const cmb_cosmology_t *cosmology, const cmb_history_t *history,
		 const camb_gaussian_window_t *window,
		 const camb_scalar_sample_t *samples,
		 const double *matter_delta, const double *electron_delta,
		 size_t first, size_t last, unsigned ell, double k,
		 unsigned line_terms, const double *spin, double *out)
{
  if (!cosmology || !history || !history->background || !history->thermo ||
      first >= last || last >= history->count || !window || !samples ||
      !matter_delta || !out || ell < 2 || ell > ANGULAR_GRID_MAX_ELL ||
      !(k > 0.) || !isfinite(k))
    return 1;
  double today = history->background[history->count - 1].eta;
  double integral = 0., previous = 0.;
  for (size_t i = first; i <= last; ++i) {
    const late_point_t *point = history->background + i;
    double selection, radial, first_derivative = 0., second_derivative = 0.;
    double argument = k * (today - point->eta);
    camb_21cm_brightness_transfer_t transfer;
    camb_21cm_background_t line_background;
    if (!isfinite(point->eta) || point->eta < 0. || point->eta > today ||
	(i > first && !(point->eta > point[-1].eta)) ||
	camb_gaussian_window_a(window, point->a, 1, &selection) ||
	mode_transfer_at_spin(cosmology, history, i, samples + i, k,
			      matter_delta[i],
			      electron_delta ? electron_delta[i] : 0.,
			      spin ? spin[i] : 0., &line_background, &transfer))
      return 1;
    if (line_terms & (CAMB_21CM_VELOCITY_DISTORTION | CAMB_21CM_PHOTON_DIPOLE |
		      CAMB_21CM_PHOTON_QUADRUPOLE)) {
      if (cmb_bessel_derivatives(ell, argument, &radial, &first_derivative,
				 &second_derivative))
	return 1;
    } else if (cmb_spherical_bessel(ell, argument, &radial)) {
      return 1;
    }
    /* Convert the frequency window to a conformal-time integral and
		 * retain the Thomson transmission from the emitter to the
		 * observer. */
    double transmission = history->thermo[i].transmission;
    if (!(transmission >= 0. && transmission <= 1.))
      return 1;
    double brightness =
	(line_terms & CAMB_21CM_OMIT_BASIC) ? 0. : transfer.monopole * radial;
    if (line_terms &
	CAMB_21CM_VELOCITY_DISTORTION) { /* The angular distortion uses the brightness window * directly. The local velocity transfer uses * tau/(exp(tau)-1) as well. */
      double velocity =
	  samples[i].matter.baryon_velocity + samples[i].metric.shear;
      brightness += line_background.brightness_millikelvin *
		    (k / point->conformal_hubble) * velocity *
		    second_derivative;
    }
    double radiation_weight = accepted_constants.units.millikelvin_per_kelvin *
			      cosmology->temperature *
			      absorbed_fraction(line_background.optical_depth);
    if (line_terms &
	CAMB_21CM_PHOTON_DIPOLE) { /* The CAMB dipole is a time derivative of the window * times baryon-photon slip. Integration by parts * transfers it to j'. */
      double slip = samples[i].matter.baryon_velocity -
		    accepted_constants.camb_21cm_fits.radiation_dipole_factor *
			samples[i].photon[1];
      brightness += radiation_weight * slip * first_derivative;
    }
    if (line_terms &
	CAMB_21CM_PHOTON_QUADRUPOLE) { /* The flat photon hierarchy reduces CAMB's * differentiated quadrupole source to the radial kernel * for P_2(mu). */
      brightness -=
	  accepted_constants.camb_21cm_fits.radiation_quadrupole_factor *
	  radiation_weight * samples[i].photon[2] *
	  (radial + 3. * second_derivative);
    }
    double value =
	point->conformal_hubble * selection * transmission * brightness;
    if (!isfinite(value))
      return 1;
    if (i > first)
      integral += .5 * (point->eta - point[-1].eta) * (previous + value);
    previous = value;
  }
  if (!isfinite(integral))
    return 1;
  *out = integral;
  return 0;
}

int camb_21cm_project_gaussian(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const camb_gaussian_window_t *window, const camb_scalar_sample_t *samples,
    const double *matter_delta, const double *electron_delta, size_t first,
    size_t last, unsigned ell, double k, unsigned line_terms, double *out)
{
  return project_gaussian(cosmology, history, window, samples, matter_delta,
			  electron_delta, first, last, ell, k, line_terms, NULL,
			  out);
}

/** CAMB's Fq is the integral of the unattenuated mean brightness window. */
static int window_mean_brightness(const cmb_cosmology_t *cosmology,
				  const cmb_history_t *history,
				  const camb_gaussian_window_t *window,
				  size_t first, size_t last, const double *spin,
				  double *out)
{
  double integral = 0., previous = 0.;
  for (size_t i = first; i <= last; ++i) {
    const late_point_t *point = history->background + i;
    camb_21cm_background_t line;
    double selection;
    if (background_at_spin(cosmology, history, i, spin ? spin[i] : 0., &line) ||
	camb_gaussian_window_a(window, point->a, 1, &selection) ||
	!(point->conformal_hubble > 0.) || !isfinite(point->conformal_hubble))
      return 1;
    double weight =
	point->conformal_hubble * selection * line.brightness_millikelvin;
    if (i > first) {
      double step = point->eta - point[-1].eta;
      if (!(step > 0.) || !isfinite(step))
	return 1;
      integral += .5 * step * (previous + weight);
    }
    previous = weight;
  }
  if (!isfinite(integral) || integral == 0.)
    return 1;
  *out = integral;
  return 0;
}

int camb_21cm_gaussian_spectra_initial(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const camb_gaussian_window_t *window, size_t first, size_t last,
    const camb_gaussian_window_t *other, size_t other_first, size_t other_last,
    const int *ells, size_t ell_count, const double *k,
    const transfer_power_t *power, size_t k_count, double step_scale,
    unsigned line_terms, const camb_scalar_initial_condition_t *condition,
    camb_21cm_angular_power_t *out)
{
  if (!cosmology || !history || !history->thermo || !history->background ||
      first >= last || last >= history->count ||
      (other && (other_first >= other_last || other_last >= history->count)) ||
      history->count > LATE_BG_MAX_NODES || !window || !ells || !ell_count ||
      ell_count >= ANGULAR_GRID_MAX_ELL || !k || !power || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES ||
      ell_count > SIZE_MAX / k_count / sizeof(transfer_node_t) ||
      !(step_scale > 0. && step_scale <= 1.) ||
      (line_terms &
       ~(CAMB_21CM_VELOCITY_DISTORTION | CAMB_21CM_EVOLVE_IONIZATION |
	 CAMB_21CM_EVOLVE_SPIN | CAMB_21CM_PHOTON_DIPOLE |
	 CAMB_21CM_PHOTON_QUADRUPOLE | CAMB_21CM_OMIT_BASIC |
	 CAMB_21CM_FRACTIONAL_POWER | CAMB_21CM_REIONIZATION_POLARIZATION)) ||
      !out)
    return 1;
  cosmology_t angular = {
      cosmology->hubble,
      cosmology->omega_b,
      cosmology->omega_c,
      cosmology->tau,
      cosmology->sum_mnu,
      cosmology->neff,
      0.,
      1.,
      cosmology->temperature,
  };
  if (cosmology_validate(&angular, sizeof angular))
    return 1;
  for (size_t j = 0; j < ell_count; ++j)
    if (ells[j] < 2 || ells[j] > ANGULAR_GRID_MAX_ELL ||
	(j && ells[j] <= ells[j - 1]))
      return 1;
  for (size_t i = 0; i < k_count; ++i)
    if (!(k[i] > 0.) || !isfinite(k[i]) || (i && k[i] <= k[i - 1]) ||
	!(power[i].scalar > 0.) || !isfinite(power[i].scalar) ||
	!(power[i].gr_scalar > 0.) || !isfinite(power[i].gr_scalar))
      return 1;

  int reionization = (line_terms & CAMB_21CM_REIONIZATION_POLARIZATION) != 0;
  if (reionization && other)
    return 1;
  size_t evolution_first = other && other_first < first ? other_first : first;
  size_t evolution_last = other && other_last > last ? other_last : last;
  int evolve_ionization = (line_terms & CAMB_21CM_EVOLVE_IONIZATION) != 0;
  size_t ionization_start = 0;
  if (evolve_ionization) {
    while (ionization_start < evolution_first &&
	   history->thermo[ionization_start].xe >
	       policy_constants.camb_numerical.reionization_start_xe)
      ++ionization_start;
    if (!(history->thermo[ionization_start].xe > 0. &&
	  history->thermo[ionization_start].xe <=
	      policy_constants.camb_numerical.reionization_start_xe))
      return 1;
  }
  camb_scalar_sample_t *samples = malloc(history->count * sizeof *samples);
  double *temperature = malloc(history->count * sizeof *temperature);
  transfer_node_t *nodes = calloc(ell_count * k_count, sizeof *nodes);
  transfer_power_t *scalar = calloc(k_count, sizeof *scalar);
  camb_21cm_thermal_mode_t *thermal =
      evolve_ionization ? malloc(history->count * sizeof *thermal) : NULL;
  double *electron =
      evolve_ionization ? malloc(history->count * sizeof *electron) : NULL;
  double *spin = NULL;
  const size_t multipoles = CAMB_PHOTON_MULTIPOLE_COUNT;
  double *photon = reionization
		       ? malloc(history->count * multipoles * sizeof *photon)
		       : NULL;
  camb_21cm_hierarchy_source_t *emission =
      reionization ? malloc(history->count * sizeof *emission) : NULL;
  camb_21cm_hierarchy_sample_t *scattered =
      reionization ? malloc(history->count * sizeof *scattered) : NULL;
  int rc = 1;
  if (line_terms & CAMB_21CM_EVOLVE_SPIN) {
    size_t start = 0;
    while (start < evolution_last &&
	   history->background[start].a <
	       policy_constants.cmb_history.spin_evolution_start_a)
      ++start;
    if (history->background[start].a >=
	policy_constants.cmb_history.spin_evolution_start_a) {
      camb_21cm_background_t initial;
      spin = calloc(history->count, sizeof *spin);
      if (!spin || camb_21cm_background(cosmology, history, start, &initial) ||
	  camb_21cm_evolve_spin_temperature(cosmology, history, start,
					    evolution_last, initial.spin_kelvin,
					    spin))
	goto out;
    }
  }
  if (!samples || !temperature || !nodes || !scalar ||
      (reionization && (!photon || !emission || !scattered)) ||
      (evolve_ionization && (!thermal || !electron)))
    goto out;
  double mean = 1., other_mean = 1.;
  if ((line_terms & CAMB_21CM_FRACTIONAL_POWER) &&
      window_mean_brightness(cosmology, history, window, first, last, spin,
			     &mean))
    goto out;
  if (line_terms & CAMB_21CM_FRACTIONAL_POWER) {
    other_mean = mean;
    if (other && window_mean_brightness(cosmology, history, other, other_first,
					other_last, spin, &other_mean))
      goto out;
  }
  for (size_t i = 0; i < k_count; ++i) {
    scalar[i].scalar = power[i].scalar;
    scalar[i].gr_scalar = power[i].gr_scalar;
    int evolve_failed =
	reionization
	    ? camb_scalar_evolve_photons_initial(cosmology, history, k[i],
						 condition, step_scale, samples,
						 multipoles, photon)
	    : camb_scalar_evolve_initial(cosmology, history, k[i], condition,
					 step_scale, samples);
    if (evolve_failed)
      goto out;
    if (evolve_ionization) {
      const camb_scalar_sample_t *at = samples + ionization_start;
      double xe = history->thermo[ionization_start].xe;
      double a = history->background[ionization_start].a;
      double radiation = cosmology->temperature / a;
      const double ground_kelvin =
	  (accepted_constants.late.planck_j_s /
	   accepted_constants.late.boltzmann_j_k) *
	  (accepted_constants.units.meters_per_km *
	   accepted_constants.late.light_km_s) *
	  accepted_constants.camb_21cm.rydberg_wavenumber_m_inv;
      double photon =
	  at->photon[0] /
	  accepted_constants.cosmology.blackbody_energy_temperature_power;
      camb_21cm_thermal_mode_t initial = {
	  photon,
	  (1. - xe) / (2. - xe) *
	      (-at->matter.baryon_contrast +
	       (accepted_constants.atomic.saha_temperature_power +
		ground_kelvin / radiation) *
		   photon),
      };
      if (camb_21cm_evolve_thermal_mode(cosmology, history, samples,
					ionization_start, evolution_last, k[i],
					initial, thermal))
	goto out;
      for (size_t j = evolution_first; j <= evolution_last; ++j) {
	temperature[j] = thermal[j].matter_temperature;
	electron[j] = thermal[j].electron_fraction;
      }
    } else if (camb_21cm_evolve_matter_temperature(
		   cosmology, history, samples, NULL, 0, k[i],
		   samples[0].photon[0] / 4., temperature)) {
      goto out;
    }
    if (reionization) {
      double ell_max = (double)multipoles - 1.;
      if (camb_21cm_hierarchy_sources(cosmology, history, window, samples,
				      temperature, electron, spin, first, last,
				      k[i], emission) ||
	  camb_21cm_evolve_hierarchy(
	      history, emission, photon, multipoles, first, history->count - 1,
	      k[i], ell_max / (ell_max - 2.), step_scale, scattered))
	goto out;
    }
    for (size_t j = 0; j < ell_count; ++j) {
      transfer_node_t *node = nodes + j * k_count + i;
      if (project_gaussian(cosmology, history, window, samples, temperature,
			   electron, first, last, (unsigned)ells[j], k[i],
			   line_terms, spin, &node->scalar_t) ||
	  (other && project_gaussian(cosmology, history, other, samples,
				     temperature, electron, other_first,
				     other_last, (unsigned)ells[j], k[i],
				     line_terms, spin, &node->scalar_e)))
	goto out;
      if (reionization) {
	double rescattered;
	if (camb_21cm_project_reionization_temperature(history, scattered,
						       first, (unsigned)ells[j],
						       k[i], &rescattered) ||
	    camb_21cm_project_reionization_e(history, scattered, first,
					     (unsigned)ells[j], k[i],
					     &node->scalar_e))
	  goto out;
	node->scalar_t += rescattered;
      }
    }
  }
  for (size_t j = 0; j < ell_count; ++j) {
    angular_result_t result;
    /* The shared Cl quadrature preserves the input transfer units.
		 */
    if (angular_integrate(&angular, sizeof angular, ells[j], k, scalar,
			  nodes + j * k_count, k_count, &result, sizeof result))
      goto out;
    camb_21cm_angular_power_t row = {
	.lqc_cl_mk2 = other ? result.lqc_cl.te : result.lqc_cl.tt,
	.gr_cl_mk2 = other ? result.gr_cl.te : result.gr_cl.tt,
    };
    if (reionization) {
      row.ee_mk2 = result.lqc_cl.ee;
      row.gr_ee_mk2 = result.gr_cl.ee;
      row.te_mk2 = result.lqc_cl.te;
      row.gr_te_mk2 = result.gr_cl.te;
    }
    if (line_terms & CAMB_21CM_FRACTIONAL_POWER) {
      row.lqc_cl_fractional = (row.lqc_cl_mk2 / mean) / other_mean;
      row.gr_cl_fractional = (row.gr_cl_mk2 / mean) / other_mean;
      row.ee_fractional = (row.ee_mk2 / mean) / mean;
      row.gr_ee_fractional = (row.gr_ee_mk2 / mean) / mean;
      row.te_fractional = (row.te_mk2 / mean) / mean;
      row.gr_te_fractional = (row.gr_te_mk2 / mean) / mean;
      if (!isfinite(row.lqc_cl_fractional) || !isfinite(row.gr_cl_fractional) ||
	  !isfinite(row.ee_fractional) || !isfinite(row.gr_ee_fractional) ||
	  !isfinite(row.te_fractional) || !isfinite(row.gr_te_fractional))
	goto out;
    }
    out[j] = row;
  }
  rc = 0;
out:
  free(scattered);
  free(emission);
  free(photon);
  free(spin);
  free(electron);
  free(thermal);
  free(scalar);
  free(nodes);
  free(temperature);
  free(samples);
  return rc;
}

int camb_21cm_gaussian_spectra(const cmb_cosmology_t *cosmology,
			       const cmb_history_t *history,
			       const camb_gaussian_window_t *window,
			       size_t first, size_t last, const int *ells,
			       size_t ell_count, const double *k,
			       const transfer_power_t *power, size_t k_count,
			       double step_scale, unsigned line_terms,
			       camb_21cm_angular_power_t *out)
{
  return camb_21cm_gaussian_spectra_initial(
      cosmology, history, window, first, last, NULL, 0, 0, ells, ell_count, k,
      power, k_count, step_scale, line_terms, NULL, out);
}

int camb_21cm_gaussian_cross_spectra(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const camb_gaussian_window_t *window, size_t first, size_t last,
    const camb_gaussian_window_t *other, size_t other_first, size_t other_last,
    const int *ells, size_t ell_count, const double *k,
    const transfer_power_t *power, size_t k_count, double step_scale,
    unsigned line_terms, camb_21cm_angular_power_t *out)
{
  if (!other)
    return 1;
  return camb_21cm_gaussian_spectra_initial(
      cosmology, history, window, first, last, other, other_first, other_last,
      ells, ell_count, k, power, k_count, step_scale, line_terms, NULL, out);
}

int camb_21cm_ionization_derivative(const cmb_cosmology_t *cosmology,
				    const cmb_history_t *history, size_t node,
				    const camb_21cm_perturbations_t *delta,
				    double *out)
{
  if (!cosmology || !(cosmology->helium_y >= 0. && cosmology->helium_y < 1.) ||
      !history || !history->background || !history->thermo ||
      node >= history->count || !delta || !out)
    return 1;
  const late_point_t *point = history->background + node;
  const thermo_point_t *gas = history->thermo + node;
  const double a = point->a, matter = gas->baryon_temperature, xe = gas->xe;
  if (!(a > 0. && a <= 1.) || gas->a != a || !(matter > 0.) ||
      !isfinite(matter) || !(xe > 0. && xe < 1.))
    return 1;
  double density = hydrogen_density(cosmology, history, a);
  double expansion = equation_hubble_per_second(point->hubble);
  if (!(density > 0.) || !isfinite(density) || !(expansion > 0.) ||
      !isfinite(expansion))
    return 1;

  const accepted_constants_t *accepted = &accepted_constants;
  const double wavelength =
      1. / accepted->camb_21cm.lyman_alpha_wavenumber_m_inv;
  double light = accepted->units.meters_per_km * accepted->late.light_km_s;
  double hc_k =
      (two_pi * accepted->late.hbar_j_s) * light / accepted->late.boltzmann_j_k;
  double ground = hc_k * accepted->camb_21cm.rydberg_wavenumber_m_inv;
  double excitation = hc_k / wavelength;
  double threshold = ground - excitation;
  double phase = accepted->atomic.electron_mass_kg *
		 accepted->late.boltzmann_j_k * matter /
		 (two_pi * accepted->late.hbar_j_s * accepted->late.hbar_j_s);
  double scaled = matter / accepted->hydrogen_rates.alpha_temperature_k;
  double correction = accepted->hydrogen_rates.alpha_c *
		      pow(scaled, accepted->hydrogen_rates.alpha_d);
  double capture = accepted->camb_21cm_fits.lyman_alpha_coupling_prefactor *
		   accepted->hydrogen_rates.alpha_m3_s *
		   pow(scaled, accepted->hydrogen_rates.alpha_b) /
		   (1. + correction);
  double photo = capture * phase * sqrt(phase) * exp(-threshold / matter);
  double ground_photo = photo * exp(-excitation / matter);
  double escape_density =
      wavelength * wavelength * wavelength * density / (8. * pi * expansion);
  double neutral = 1. - xe;
  double decay =
      1. + escape_density * accepted->hydrogen_rates.two_photon_s * neutral;
  double denominator = decay + escape_density * photo * neutral;
  double rescue = (a * accepted_constants.megaparsec_km *
		   accepted_constants.units.meters_per_km / light) *
		  decay / denominator;
  double capture_per_electron = xe * density * capture;
  double xe_log_dot =
      -rescue * (capture_per_electron - ground_photo * neutral / xe);
  double alpha_delta =
      (accepted->hydrogen_rates.alpha_b -
       accepted->hydrogen_rates.alpha_d * correction / (1. + correction)) *
      delta->matter_temperature;
  double beta_delta = alpha_delta + (accepted->atomic.saha_temperature_power +
				     threshold / matter) *
					delta->matter_temperature;
  double rescue_delta =
      -photo * escape_density *
      ((delta->density - delta->velocity + beta_delta * decay) * neutral -
       xe * delta->electron_fraction) /
      (denominator * decay);
  double value =
      xe_log_dot * (rescue_delta + alpha_delta - delta->electron_fraction) -
      rescue * ((2. * delta->electron_fraction + delta->density) *
		    capture_per_electron +
		(delta->electron_fraction -
		 (accepted->atomic.saha_temperature_power + ground / matter) *
		     neutral / xe * delta->matter_temperature) *
		    ground_photo);
  if (!isfinite(value))
    return 1;
  *out = value;
  return 0;
}

typedef struct {
  temperature_equation_t temperature;
  double electron_driver, electron_temperature, electron_self;
} thermal_equation_t;

static int thermal_equation(const cmb_cosmology_t *cosmology,
			    const cmb_history_t *history, size_t node,
			    const camb_scalar_sample_t *sample, double k,
			    double compton, double helium,
			    thermal_equation_t *out)
{
  const late_point_t *point = history->background + node;
  double h = point->conformal_hubble;
  if (!(h > 0.) || !isfinite(h) ||
      temperature_equation(cosmology, point, history->thermo + node, sample, k,
			   compton, helium, &out->temperature))
    return 1;
  camb_21cm_perturbations_t delta = {
      .density = sample->matter.baryon_contrast,
      .velocity = (k / h) *
		  (sample->metric.expansion + sample->matter.baryon_velocity) /
		  3.,
  };
  const camb_21cm_perturbations_t unit_temperature = {.matter_temperature = 1.};
  const camb_21cm_perturbations_t unit_electron = {.electron_fraction = 1.};
  return camb_21cm_ionization_derivative(cosmology, history, node, &delta,
					 &out->electron_driver) ||
	 camb_21cm_ionization_derivative(cosmology, history, node,
					 &unit_temperature,
					 &out->electron_temperature) ||
	 camb_21cm_ionization_derivative(cosmology, history, node,
					 &unit_electron, &out->electron_self);
}

int camb_21cm_evolve_thermal_mode(const cmb_cosmology_t *cosmology,
				  const cmb_history_t *history,
				  const camb_scalar_sample_t *samples,
				  size_t first, size_t last, double k,
				  camb_21cm_thermal_mode_t initial,
				  camb_21cm_thermal_mode_t *out)
{
  if (!cosmology || !(cosmology->temperature > 0.) ||
      !(cosmology->helium_y >= 0. && cosmology->helium_y < 1.) || !history ||
      !history->background || !history->thermo || first > last ||
      last >= history->count || !samples || !out || !(k > 0.) || !isfinite(k) ||
      !isfinite(initial.matter_temperature) ||
      !isfinite(initial.electron_fraction))
    return 1;
  double compton = conformal_compton_prefactor();
  double helium = helium_to_hydrogen_number_ratio(cosmology->helium_y);
  thermal_equation_t previous;
  if (thermal_equation(cosmology, history, first, samples + first, k, compton,
		       helium, &previous))
    return 1;
  out[first] = initial;
  for (size_t i = first + 1; i <= last; ++i) {
    double step = history->background[i].eta - history->background[i - 1].eta;
    thermal_equation_t current;
    if (!(step > 0.) || !isfinite(step) ||
	thermal_equation(cosmology, history, i, samples + i, k, compton, helium,
			 &current))
      return 1;

    /* Averaged coefficients and an implicit midpoint update for the
		 * two coupled linear equations. */
    double p = -.25 * step *
	       (previous.temperature.damping + current.temperature.damping);
    double q =
	.25 * step *
	(previous.temperature.ionization + current.temperature.ionization);
    double r = .25 * step *
	       (previous.electron_temperature + current.electron_temperature);
    double s = .25 * step * (previous.electron_self + current.electron_self);
    double thermal_rhs =
	(1. + p) * initial.matter_temperature + q * initial.electron_fraction +
	.5 * step * (previous.temperature.driver + current.temperature.driver);
    double electron_rhs =
	r * initial.matter_temperature + (1. + s) * initial.electron_fraction +
	.5 * step * (previous.electron_driver + current.electron_driver);
    double determinant = (1. - p) * (1. - s) - q * r;
    if (!isfinite(determinant) || determinant == 0.)
      return 1;
    initial = (camb_21cm_thermal_mode_t){
	((1. - s) * thermal_rhs + q * electron_rhs) / determinant,
	(r * thermal_rhs + (1. - p) * electron_rhs) / determinant,
    };
    if (!isfinite(initial.matter_temperature) ||
	!isfinite(initial.electron_fraction))
      return 1;
    out[i] = initial;
    previous = current;
  }
  return 0;
}

int camb_21cm_evolve_spin_temperature(const cmb_cosmology_t *cosmology,
				      const cmb_history_t *history,
				      size_t first, size_t last, double initial,
				      double *out)
{
  if (!cosmology || !(cosmology->temperature > 0.) ||
      !(cosmology->helium_y >= 0. && cosmology->helium_y < 1.) || !history ||
      !history->background || !history->thermo || first > last ||
      last >= history->count || !out || !(initial > 0.) || !isfinite(initial))
    return 1;

  const double mpc_in_seconds =
      accepted_constants.megaparsec_km / accepted_constants.late.light_km_s;
  double previous_driver = 0., previous_damping = 0., inverse = 0.;
  for (size_t i = first; i <= last; ++i) {
    const late_point_t *point = history->background + i;
    const thermo_point_t *gas = history->thermo + i;
    double a = point->a, neutral = 1. - gas->xe;
    camb_21cm_collision_rates_t rates;
    if (!(a > 0. && a <= 1.) || gas->a != a || !isfinite(point->eta) ||
	!(gas->xe >= 0. && gas->xe < 1.) ||
	camb_21cm_collision_rates(gas->baryon_temperature, &rates))
      return 1;
    double density = hydrogen_density(cosmology, history, a);
    double radiation = cosmology->temperature / a;
    double collision = density * (neutral * rates.hydrogen_rate +
				  gas->xe * rates.electron_rate);
    double coupling = accepted_constants.camb_21cm.transition_rate_s_inv /
		      accepted_constants.camb_21cm.line_temperature_k;

    /* Evolve (1 - x_H)/T_s so the neutral-fraction derivative
		 * cancels. The reciprocal-temperature equation is then linear
		 * and stiff-safe. */
    double conversion =
	accepted_constants.camb_21cm_fits.spin_relaxation_factor * a *
	mpc_in_seconds;
    double driver =
	conversion * neutral * (collision / gas->baryon_temperature + coupling);
    double damping = conversion * (collision + radiation * coupling);
    if (!isfinite(driver) || !isfinite(damping) || !(density >= 0.))
      return 1;
    if (i == first) {
      inverse = neutral / initial;
      out[i] = initial;
    } else {
      double step = point->eta - point[-1].eta;
      if (!(step > 0.) || !isfinite(step))
	return 1;
      double depth = step * (.5 * previous_damping + .5 * damping);
      inverse = relax_with_constant_source(inverse, depth, step,
					   .5 * previous_driver + .5 * driver);
      double spin = neutral / inverse;
      if (!(spin > 0.) || !isfinite(spin))
	return 1;
      out[i] = spin;
    }
    previous_driver = driver;
    previous_damping = damping;
  }
  return 0;
}

int camb_21cm_evolve_spin_perturbation(const cmb_cosmology_t *cosmology,
				       const cmb_history_t *history,
				       const camb_scalar_sample_t *samples,
				       const double *matter_delta,
				       const double *spin_kelvin, size_t first,
				       size_t last, double initial, double *out)
{
  if (!cosmology || !(cosmology->temperature > 0.) ||
      !(cosmology->helium_y >= 0. && cosmology->helium_y < 1.) || !history ||
      !history->background || !history->thermo || first > last ||
      last >= history->count || !samples || !matter_delta || !spin_kelvin ||
      !out || !isfinite(initial))
    return 1;

  const double mpc_in_seconds =
      accepted_constants.megaparsec_km / accepted_constants.late.light_km_s;
  double previous_driver = 0., previous_damping = 0., perturbation = initial;
  for (size_t i = first; i <= last; ++i) {
    const late_point_t *point = history->background + i;
    const thermo_point_t *gas = history->thermo + i;
    double a = point->a, spin = spin_kelvin[i];
    camb_21cm_collision_rates_t rates;
    if (!(a > 0. && a <= 1.) || gas->a != a || !isfinite(point->eta) ||
	!(gas->xe >= 0. && gas->xe <= 1.) || !(spin > 0.) || !isfinite(spin) ||
	camb_21cm_collision_rates(gas->baryon_temperature, &rates))
      return 1;
    double density = hydrogen_density(cosmology, history, a);
    double hydrogen = density * (1. - gas->xe) * rates.hydrogen_rate;
    double electron = density * gas->xe * rates.electron_rate;
    double collision = hydrogen + electron;
    double delta_collision = collision * samples[i].matter.baryon_contrast +
			     (hydrogen * rates.hydrogen_log_slope +
			      electron * rates.electron_log_slope) *
				 matter_delta[i];
    double ratio = spin / gas->baryon_temperature;
    double radiation = cosmology->temperature / a;
    double conversion =
	accepted_constants.camb_21cm_fits.spin_relaxation_factor * a *
	mpc_in_seconds;
    double damping =
	conversion *
	(ratio * collision +
	 spin * accepted_constants.camb_21cm.transition_rate_s_inv /
	     accepted_constants.camb_21cm.line_temperature_k);
    double driver =
	conversion *
	(ratio * collision * matter_delta[i] + (1. - ratio) * delta_collision +
	 radiation * samples[i].photon[0] /
	     accepted_constants.cosmology.blackbody_energy_temperature_power *
	     accepted_constants.camb_21cm.transition_rate_s_inv /
	     accepted_constants.camb_21cm.line_temperature_k);
    if (!isfinite(driver) || !isfinite(damping) || !(density >= 0.))
      return 1;
    if (i > first) {
      double step = point->eta - point[-1].eta;
      if (!(step > 0.) || !isfinite(step))
	return 1;
      double depth = step * (.5 * previous_damping + .5 * damping);
      perturbation = relax_with_constant_source(
	  perturbation, depth, step, .5 * previous_driver + .5 * driver);
      if (!isfinite(perturbation))
	return 1;
    }
    out[i] = perturbation;
    previous_driver = driver;
    previous_damping = damping;
  }
  return 0;
}

typedef struct {
  const cmb_history_t *history;
  const camb_21cm_hierarchy_source_t *sources;
  const double *photons;
  double *photon_at_stage;
  size_t count;
  double k, polarization_closure;
} LineHierarchyEvolution;

static double interpolate_line(double left, double right, double fraction)
{
  return left + fraction * (right - left);
}

static int line_hierarchy_cell(const void *context, size_t index,
			       double fraction, const double *state,
			       double *derivative)
{
  const LineHierarchyEvolution *e = context;
  const camb_21cm_hierarchy_source_t *left = e->sources + index;
  const camb_21cm_hierarchy_source_t *right = left + 1;
  const late_point_t *axis = e->history->background + index;
  const thermo_point_t *gas = e->history->thermo + index;
  camb_21cm_hierarchy_source_t source = {
      .brightness_window = interpolate_line(left->brightness_window,
					    right->brightness_window, fraction),
      .radiation_window = interpolate_line(left->radiation_window,
					   right->radiation_window, fraction),
      .velocity_window = interpolate_line(left->velocity_window,
					  right->velocity_window, fraction),
      .density = interpolate_line(left->density, right->density, fraction),
      .spin_source =
	  interpolate_line(left->spin_source, right->spin_source, fraction),
      .baryon_velocity = interpolate_line(left->baryon_velocity,
					  right->baryon_velocity, fraction),
      .expansion =
	  interpolate_line(left->expansion, right->expansion, fraction),
      .shear = interpolate_line(left->shear, right->shear, fraction),
  };
  const double *photons = e->photons + index * e->count;
  for (size_t ell = 0; ell < e->count; ++ell)
    e->photon_at_stage[ell] =
	interpolate_line(photons[ell], photons[e->count + ell], fraction);
  return camb_21cm_hierarchy_rhs(
      e->k, interpolate_line(axis[0].eta, axis[1].eta, fraction),
      interpolate_line(gas[0].opacity_mpc_inv, gas[1].opacity_mpc_inv,
		       fraction),
      e->polarization_closure, &source, e->photon_at_stage, state,
      state + e->count, e->count, derivative, derivative + e->count);
}

int camb_21cm_evolve_hierarchy(const cmb_history_t *history,
			       const camb_21cm_hierarchy_source_t *sources,
			       const double *photon, size_t count, size_t first,
			       size_t last, double k,
			       double polarization_closure, double step_scale,
			       camb_21cm_hierarchy_sample_t *out)
{
  if (!history || !history->background || !history->thermo || !sources ||
      !photon || count < 4 ||
      count > SIZE_MAX / CAMB_21CM_SOURCE_COMPONENTS / sizeof(double) ||
      first >= last || last >= history->count ||
      history->count > SIZE_MAX / count / sizeof(double) || !(k > 0.) ||
      !isfinite(k) || !(polarization_closure > 0.) ||
      !isfinite(polarization_closure) ||
      !(step_scale > 0. && step_scale <= 1.) || !out)
    return 1;
  size_t state_size = 2 * count - 2;
  double *state =
      calloc(CAMB_21CM_LINE_WORK_DOUBLES * state_size + count, sizeof *state);
  if (!state)
    return 1;
  LineHierarchyEvolution evolution = {
      history,
      sources,
      photon,
      state + CAMB_21CM_LINE_WORK_DOUBLES * state_size,
      count,
      k,
      polarization_closure,
  };
  int rc = 1;
  out[first] = (camb_21cm_hierarchy_sample_t){0};
  for (size_t i = first; i < last; ++i) {
    double eta = history->background[i].eta;
    double span = history->background[i + 1].eta - eta;
    double opacity = fmax(history->thermo[i].opacity_mpc_inv,
			  history->thermo[i + 1].opacity_mpc_inv);
    if (!(eta > 0.) || !isfinite(eta) || !(span > 0.) || !isfinite(span) ||
	!(opacity >= 0.) || !isfinite(opacity))
      goto out;
    /* Bound the RK4 step by streaming, Thomson scattering, and
		 * closure. */
    double step = policy_constants.camb_numerical.line_hierarchy_step_fraction *
		  step_scale / (k + opacity + (count + 2.) / eta);
    if (camb_rk4_cell(line_hierarchy_cell, &evolution, i, span, step,
		      state_size, state, state + state_size))
      goto out;
    out[i + 1] =
	(camb_21cm_hierarchy_sample_t){state[2], state[count], state[0]};
  }
  rc = 0;
out:
  free(state);
  return rc;
}

int camb_21cm_project_reionization_e(
    const cmb_history_t *history, const camb_21cm_hierarchy_sample_t *samples,
    size_t first, unsigned ell, double k, double *out)
{
  if (!history || history->count < 2 || history->count > LATE_BG_MAX_NODES ||
      first >= history->count || !samples || !out)
    return 1;
  double *polarization = calloc(history->count, sizeof *polarization);
  if (!polarization)
    return 1;
  /* CAMB's line source uses 15/2 where the scalar CMB source uses 15/8.
	 */
  for (size_t i = first; i < history->count; ++i)
    polarization[i] =
	accepted_constants.camb_21cm_fits.line_polarization_scale *
	(accepted_constants.cosmology.photon_quadrupole_pol_scale *
	     samples[i].intensity_quadrupole +
	 accepted_constants.cosmology.photon_quadrupole_e_coupling *
	     samples[i].polarization_quadrupole);
  int rc = cmb_polarization_transfer(ell, k, history, polarization,
				     history->count, out);
  free(polarization);
  return rc;
}

int camb_21cm_hierarchy_sources(
    const cmb_cosmology_t *cosmology, const cmb_history_t *history,
    const camb_gaussian_window_t *window, const camb_scalar_sample_t *samples,
    const double *matter_delta, const double *electron_delta,
    const double *spin_kelvin, size_t first, size_t last, double k,
    camb_21cm_hierarchy_source_t *out)
{
  if (!cosmology || !history || !history->background || !history->thermo ||
      first > last || last >= history->count ||
      history->count > LATE_BG_MAX_NODES || !window || !samples ||
      !matter_delta || !out)
    return 1;
  double integrated_velocity = 0.;
  double previous_brightness_over_a = 0.;
  double previous_window = 0.;
  for (size_t i = 0; i < history->count; ++i) {
    if (i < first || i > last) {
      out[i] = (camb_21cm_hierarchy_source_t){0};
      if (integrated_velocity != 0.) {
	out[i].velocity_window = integrated_velocity;
	out[i].expansion = samples[i].metric.expansion;
	out[i].shear = samples[i].metric.shear;
      }
      continue;
    }
    const late_point_t *point = history->background + i;
    camb_21cm_background_t line;
    camb_21cm_perturbations_t delta;
    double spin_source, window_a;
    if (line_mode_source(cosmology, history, i, samples + i, k, matter_delta[i],
			 electron_delta ? electron_delta[i] : 0.,
			 spin_kelvin ? spin_kelvin[i] : 0., &line, &delta,
			 &spin_source) ||
	camb_gaussian_window_a(window, point->a, 1, &window_a))
      return 1;
    double depth = line.optical_depth;
    double absorbed = absorbed_fraction(depth);
    double response = absorption_log_derivative(depth, absorbed);
    double weight = line.brightness_millikelvin * window_a;
    /* CAMB adds the integral of a W(a) d(T_b/a) to the local velocity
     * window. Integrate in brightness difference form on each cell.
     */
    double brightness_over_a = line.brightness_millikelvin / point->a;
    double velocity_selection = point->a * window_a;
    if (i > first)
      integrated_velocity += .5 * (velocity_selection + previous_window) *
			     (brightness_over_a - previous_brightness_over_a);
    previous_brightness_over_a = brightness_over_a;
    previous_window = velocity_selection;
    camb_21cm_hierarchy_source_t source = {
	.brightness_window = point->conformal_hubble * weight,
	.radiation_window = point->conformal_hubble * window_a *
			    accepted_constants.units.millikelvin_per_kelvin *
			    cosmology->temperature * absorbed,
	.velocity_window = integrated_velocity - response * weight,
	.density = delta.density,
	.spin_source = spin_source,
	.baryon_velocity = samples[i].matter.baryon_velocity,
	.expansion = samples[i].metric.expansion,
	.shear = samples[i].metric.shear,
    };
    if (!isfinite(source.brightness_window) ||
	!isfinite(source.radiation_window) || !isfinite(source.velocity_window))
      return 1;
    out[i] = source;
  }
  return 0;
}

int camb_21cm_project_reionization_temperature(
    const cmb_history_t *history, const camb_21cm_hierarchy_sample_t *samples,
    size_t first, unsigned ell, double k, double *out)
{
  if (!history || !history->background || !history->thermo ||
      first >= history->count || !samples || !out || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || !(k > 0.) || !isfinite(k))
    return 1;
  double today = history->background[history->count - 1].eta;
  double sum = 0., previous = 0.;
  for (size_t i = first; i < history->count; ++i) {
    const late_point_t *point = history->background + i;
    double radial, first_derivative, second_derivative;
    double span = i ? point->eta - point[-1].eta : 0.;
    if (!isfinite(point->eta) || point->eta < 0. || (i && !(span > 0.)) ||
	cmb_bessel_derivatives(ell, k * (today - point->eta), &radial,
			       &first_derivative, &second_derivative))
      return 1;
    double scatter = accepted_constants.cosmology.photon_quadrupole_pol_scale *
			 samples[i].intensity_quadrupole +
		     accepted_constants.cosmology.photon_quadrupole_e_coupling *
			 samples[i].polarization_quadrupole;
    /* In the flat hierarchy the quadrupole angular source is
		 * -5 polter P_2. Its radial projection is (5/2)(j + 3j''). */
    double value =
	history->thermo[i].visibility_mpc_inv *
	(samples[i].intensity_monopole * radial +
	 accepted_constants.camb_21cm_fits.scattering_quadrupole_projection *
	     scatter * (radial + 3. * second_derivative));
    if (!isfinite(value))
      return 1;
    sum += .5 * span * (previous + value);
    previous = value;
  }
  if (!isfinite(sum))
    return 1;
  *out = sum;
  return 0;
}
