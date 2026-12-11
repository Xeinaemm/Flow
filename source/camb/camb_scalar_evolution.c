#include <camb/camb_21cm.h>
#include <camb/camb_external_nonlinear.h>
#include <camb/camb_flat_projection.h>
#include <camb/camb_gas.h>
#include <camb/camb_integrator.h>
#include <camb/camb_lensing.h>
#include <camb/camb_line_scattering.h>
#include <camb/camb_matter.h>
#include <camb/camb_parallel.h>
#include <camb/camb_quintessence.h>
#include <camb/camb_scalar_evolution.h>
#include <camb/camb_scalar_hierarchy.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/** Interpolated scalar background, gas and field data at an integration stage. */
struct coefficients {
  camb_scalar_background_t background;
  real_t a, dark_energy_density;
  camb_dark_energy_state_t dark;
  real_t phi_dot, a2_gradient, a2_mass_squared;
};

/** Interpolate the expansion, thermodynamics and dark energy at a scalar integration stage.
 * @param e Scalar mode and active hierarchy layout.
 * @param i Left node of the background interval.
 * @param fraction Fractional position within the interval.
 * @param thermal Per-group massive neutrino densities and pressures at this stage.
 * @return Background coefficients for the hierarchy equations.
 */
static struct coefficients coefficients(const camb_scalar_state_t* e, size_t i, real_t fraction,
                                        cmb_massive_thermal_t* thermal) {
  const late_point_t* left = e->history->background + i;
  camb_expansion_t expansion = camb_expansion_at(left, fraction);
  real_t a = expansion.a;
  real_t factor = GRAVITATIONAL_DENSITY_FACTOR_MPC_INV2 * a * a;
  real_t matter_factor = GRAVITATIONAL_DENSITY_FACTOR_MPC_INV2 * left->a * left->a * expansion.ratio;
  real_t photon = matter_factor * expansion.ratio * left->rho_gamma;
  real_t massless = photon * e->history->summary.omega_nu_massless / e->history->summary.omega_gamma;
  real_t slope, sound;
  real_t opacity = cmb_scattering_at(e->history, i, fraction, &slope, &sound);
  if (!e->history->baryon_sound_speed2) {
    const thermo_point_t* thermo = e->history->thermo + i;
    sound = e->ion_temperature_factor *
            equation_linear(thermo[0].baryon_temperature, thermo[1].baryon_temperature, fraction);
  }
  camb_dark_energy_state_t state = {.w = -1.};
  real_t dark = left->rho_lambda;
  camb_quintessence_sample_t field = {0};
  if (e->history->dark_energy.kind == CAMB_DE_QUINTESSENCE) {
    field = camb_quintessence_at(e->history->dark_energy.field, a);
    state.w = field.enthalpy - 1.;
    state.enthalpy = field.enthalpy;
    real_t a2 = a * a;
    dark = e->history->summary.omega_lambda * field.density / (a2 * a2);
  } else if (e->history->dynamical_dark_energy) {
    const camb_dark_energy_t* model = &e->history->dark_energy;
    state = camb_dark_energy_state(model, a, e->k);
    real_t a2 = a * a;
    dark = e->history->summary.omega_lambda * camb_dark_energy_density(model, a) / (a2 * a2);
  }
  cmb_massive_thermal_t massive = cmb_massive_background(e->history, a, thermal);
  real_t nu_pressure = massless / 3. + photon * e->history->massive_per_photon * massive.pressure;

  return (struct coefficients){
      .a = a,
      .dark = state,
      .phi_dot = field.phi_dot,
      .a2_gradient = field.a2_gradient,
      .a2_mass_squared = field.a2_mass_squared,
      .dark_energy_density = factor * dark,
      .background =
          {
              .conformal_hubble = expansion.conformal_hubble,
              .cdm_density = matter_factor * left->rho_c,
              .baryon_density = matter_factor * left->rho_b,
              .photon_density = photon,
              .massless_density = massless,
              .baryon_sound_speed2 = sound,
              .opacity = opacity,
              .opacity_dot = slope,
              .total_pressure = photon / 3. + nu_pressure + factor * state.w * dark,
          },
  };
}

/** Time derivative of the Weyl potential used by CAMB's integrated
 * Sachs-Wolfe source. Momentum and stress are in kappa a^2 units.
 * @param e Scalar mode and active hierarchy layout.
 * @param c Background coefficients at the current stage.
 * @param metric Scalar metric constraints.
 * @param weyl Dimensionless Weyl potential.
 * @param flux Total momentum density.
 * @param stress Total anisotropic stress.
 * @param massive_shear_dot Massive neutrino contribution to the shear derivative.
 * @param ppf Parameterized post-Friedmann stress terms.
 * @param y Current scalar state vector.
 * @param dy Conformal-time derivatives in state order.
 * @param stress_derivative Destination for the physical stress derivative scaled by 8 pi G a^2.
 * @return Conformal-time derivative of the Weyl potential in inverse Mpc.
 */
static real_t weyl_derivative(const camb_scalar_state_t* e, const struct coefficients* c,
                              const camb_scalar_metric_t* metric, real_t weyl, real_t flux, real_t stress,
                              real_t massive_shear_dot, const camb_scalar_stress_t* ppf, const real_t* y,
                              const real_t* dy, real_t* stress_derivative) {
  const camb_scalar_background_t* b = &c->background;
  real_t h = b->conformal_hubble, k = e->k, k2 = k * k;
  real_t curvature = e->history->spatial_curvature;
  real_t enthalpy = 3. * (h * h + curvature) + b->total_pressure;
  real_t photon_dot = e->tight ? metric->photon_quadrupole_dot : dy[SCALAR_PHOTON + 2];
  /* Massive shear is already relative to the massless density. Its
   * derivative includes the changing equation-of-state contribution. */
  real_t shear_dot =
      b->photon_density * photon_dot + b->massless_density * dy[e->massless_offset + 2] + massive_shear_dot;
  real_t stress_dot = shear_dot - 4. * h * stress;
  if (e->dark_energy_ppf) {
    real_t kf1 = equation_scalar_curvature_factor(curvature / k2, 1.);
    real_t dlnh = (curvature - .5 * enthalpy) / h;
    real_t gamma = y[SCALAR_DARK_ENERGY];
    real_t gamma_dot = dy[SCALAR_DARK_ENERGY];
    real_t velocity = k / h + 3. * (3. * h - dlnh) / k;
    real_t source = 3. * ppf->density + ppf->flux * velocity +
                    c->dark_energy_density * c->dark.enthalpy * k * metric->expansion / h -
                    2. * k2 * kf1 * (gamma_dot / h - 2. * gamma);
    stress_dot += source * h / kf1;
  }
  *stress_derivative = stress_dot;
  return .5 * (h * (-stress - 2. * k2 * weyl) + k * (flux + metric->shear * enthalpy) - stress_dot) / k2;
}

/** Evaluate the active scalar hierarchy and optionally collect observable samples.
 * @param e Scalar mode and active hierarchy layout.
 * @param index Left node of the background interval.
 * @param fraction Fractional position within the interval.
 * @param y Current scalar state vector.
 * @param dy Conformal-time derivatives in state order.
 * @param sample Optional destination for instantaneous metric and fluid variables.
 * @param time_out Optional detailed time sample, requiring @p sample.
 * @return Zero on success and nonzero on failure.
 */
static int rhs(const camb_scalar_state_t* e, size_t index, real_t fraction, const real_t* y, real_t* dy,
               camb_scalar_sample_t* sample, camb_time_sample_t* time_out) {
  cmb_massive_thermal_t thermal[CAMB_MAX_NU_STATES];
  struct coefficients c = coefficients(e, index, fraction, thermal);
  real_t eta = equation_linear(e->history->background[index].eta, e->history->background[index + 1].eta, fraction);
  if (eta < e->tight_horizon) c.background.slip_limit = e->slip_limit;
  real_t curvature = e->history->spatial_curvature;
  real_t radial_inverse = equation_radial_inverse(curvature, eta);
  camb_hierarchy_mode_t mode = {.k = e->k, .curvature = curvature, .radial_inverse = radial_inverse, .tails = e->tails};
  camb_scalar_matter_t matter = {y[SCALAR_ETA_K], y[SCALAR_CDM], y[SCALAR_BARYON], y[SCALAR_BARYON_VELOCITY]},
                       matter_dot;
  camb_scalar_metric_t metric;
  camb_scalar_stress_t additional = {0}, ppf = {0};
  camb_neutrino_stress_t massive = {0};
  real_t normalization = 0., gamma_dot = 0.;

  if (e->bins) {
    if (camb_scalar_massive_stress(e, c.a, c.background.conformal_hubble, thermal, y, NULL, &massive)) return 1;
    normalization = c.background.photon_density * e->history->massive_per_photon;
    additional.density = normalization * massive.density;
    additional.flux = normalization * massive.flux;
  }
  /* CAMB's late radiation approximation replaces the fast oscillations
   * by the matter-sourced solution. Keep the opacity correction in the
   * photon monopole, including during reionization. */
  size_t polarization_offset = SCALAR_PHOTON + e->photons;
  const real_t *photon = y + SCALAR_PHOTON, *polarization = y + polarization_offset;
  const real_t* massless = y + e->massless_offset;
  real_t streaming_flux_dot = 0.;
  real_t streaming_gamma[3] = {0}, streaming_nu[3] = {0}, zero = 0.;
  if (e->no_massless || e->no_photons) {
    real_t h = c.background.conformal_hubble;
    real_t density = c.background.cdm_density * matter.cdm_contrast +
                     c.background.baryon_density * matter.baryon_contrast + additional.density;
    real_t z = (.5 * density / e->k + matter.eta_k) / h;
    real_t dz = -h * z - .5 * density / e->k;
    streaming_nu[0] = -4. * dz / e->k;
    streaming_nu[1] = -REAL_C(4.) / 3. * z;
    if (e->no_massless) massless = streaming_nu;
    if (e->no_photons) {
      streaming_flux_dot = -REAL_C(4.) / 3. * dz;
      streaming_gamma[0] = streaming_nu[0] - 4. * c.background.opacity * (matter.baryon_velocity + z) / e->k;
      streaming_gamma[1] = streaming_nu[1];
      photon = streaming_gamma;
      polarization = &zero;
    }
  }
  if (e->dark_energy_ppf) {
    /* CAMB DarkEnergyPPF with unit rest-frame sound speed. */
    real_t k = e->k, h = c.background.conformal_hubble;
    real_t kf1 = equation_scalar_curvature_factor((curvature / k) / k, 1.);
    real_t density = additional.density + c.background.cdm_density * matter.cdm_contrast +
                     c.background.baryon_density * matter.baryon_contrast + c.background.photon_density * photon[0] +
                     c.background.massless_density * massless[0];
    real_t flux = additional.flux + c.background.baryon_density * matter.baryon_velocity +
                  c.background.photon_density * photon[1] + c.background.massless_density * massless[1];
    real_t enthalpy = 3. * (h * h + curvature) + c.background.total_pressure - c.dark.enthalpy * c.dark_energy_density;
    real_t ck = CAMB_DARK_ENERGY_PPF_TRANSITION * k / h, ck2 = ck * ck;
    real_t gamma = y[SCALAR_DARK_ENERGY];

    if (!(enthalpy > 0.) || !(kf1 > 0.)) return 1;
    real_t velocity = flux / enthalpy;
    real_t shear = ((matter.eta_k + .5 * (density + 3. * h * flux / k) / k) / kf1 - k * gamma) / h;
    real_t source = c.dark_energy_density * c.dark.enthalpy * (velocity + shear) / (2. * k * h);

    gamma_dot = equation_ppf_gamma_dot(h, ck2, source, gamma);
    real_t dark_flux = -2. * k * h * (source - gamma_dot / h - gamma) / (1. + 1.5 * enthalpy / (k * k) / kf1) +
                       velocity * c.dark_energy_density * c.dark.enthalpy;

    ppf.flux = dark_flux;
    ppf.density = -2. * k * k * kf1 * gamma - 3. * h * dark_flux / k;
    additional.flux += ppf.flux;
    additional.density += ppf.density;
  } else if (e->history->dark_energy.kind == CAMB_DE_QUINTESSENCE) {
    /* The two dark slots now represent delta phi and delta phi'. The
     * field is in reduced Planck units, so these already include 8 pi G. */
    additional.density += c.phi_dot * y[SCALAR_DARK_VELOCITY] + c.a2_gradient * y[SCALAR_DARK_ENERGY];
    additional.flux += e->k * c.phi_dot * y[SCALAR_DARK_ENERGY];
  } else if (e->history->dynamical_dark_energy) {
    additional.density += c.dark_energy_density * y[SCALAR_DARK_ENERGY];
    real_t factor = e->history->dark_energy.kind == CAMB_DE_AXION ? 1. : c.dark.enthalpy;
    additional.flux += c.dark_energy_density * factor * y[SCALAR_DARK_VELOCITY];
  }
  real_t photon_temperature = photon[0] / BLACKBODY_TEMPERATURE_EXPONENT;
  real_t delta_tm = e->gas_active ? y[SCALAR_GAS_TEMPERATURE] : photon_temperature;
  real_t delta_xe = e->electrons_active ? y[SCALAR_FREE_ELECTRONS] : 0.;
  camb_gas_point_t gas;
  if (e->gas_pressure) {
    const cmb_history_t* history = e->history;
    if ((e->gas_active || e->electrons_active) && camb_gas_at(history, c.a, c.background.conformal_hubble, &gas))
      return 1;
    /* Pressure counts electrons after reionization. Compton exchange and
     * the 21 cm source use the residual abundance before reionization. */
    real_t xe = c.background.opacity * c.a * c.a / history->opacity_today;
    real_t particles =
        equation_neutral_particles_per_nucleon(history->helium_y) + hydrogen_mass_fraction(history->helium_y) * xe;
    real_t temperature = e->gas_active ? gas.matter : history->cmb_today_k / c.a;
    c.background.baryon_pressure_correction =
        BARYON_THERMAL_FACTOR_K_INV * particles * temperature * (matter.baryon_contrast + delta_tm) -
        c.background.baryon_sound_speed2 * matter.baryon_contrast;
  }
  memset(dy, 0, e->state_size * sizeof *dy);
  if (camb_scalar_rhs(&mode, &c.background, &matter, &additional, photon, e->tight ? 2 : e->photons, polarization,
                      e->tight ? 0 : e->polarization, massless, e->massless_count, e->tight, e->neutrino_fluid,
                      &matter_dot, &metric, dy + SCALAR_PHOTON, dy + polarization_offset, dy + e->massless_offset))
    return 1;
  if (e->no_photons) {
    /* Once the photon hierarchy is truncated, damp departures from the
     * matter-sourced radiation velocity on a bounded drag time. */
    const camb_scalar_background_t* b = &c.background;
    real_t h = b->conformal_hubble;
    real_t drag = h + (REAL_C(4.) / 3.) * b->photon_density / b->baryon_density * b->opacity;
    real_t pressure = b->baryon_sound_speed2 * matter.baryon_contrast + b->baryon_pressure_correction;
    real_t dz = -.75 * streaming_flux_dot;
    real_t equilibrium = .75 * photon[1] + (dz - .75 * h * photon[1] + e->k * pressure) / drag;
    matter_dot.baryon_velocity = -dz - real_fmin(drag, e->drag_limit * h) * (matter.baryon_velocity - equilibrium);
    memset(dy + SCALAR_PHOTON, 0, (e->photons + e->polarization) * sizeof *dy);
  }
  if (e->no_massless) memset(dy + e->massless_offset, 0, e->massless_count * sizeof *dy);
  dy[SCALAR_ETA_K] = matter_dot.eta_k;
  dy[SCALAR_CDM] = matter_dot.cdm_contrast;
  dy[SCALAR_BARYON] = matter_dot.baryon_contrast;
  dy[SCALAR_BARYON_VELOCITY] = matter_dot.baryon_velocity;
  if (e->gas_active) {
    real_t ratio = gas.radiation / gas.matter;
    real_t exchange = equation_compton_exchange(c.a, gas.radiation, gas.xe, e->helium_ratio);
    dy[SCALAR_GAS_TEMPERATURE] =
        GAS_ADIABATIC_TEMPERATURE_INDEX * matter_dot.baryon_contrast -
        exchange * ((1. - ratio) * (photon[0] + delta_xe / (1. + gas.xe / (1. + e->helium_ratio))) +
                    ratio * (delta_tm - photon_temperature));
  }
  if (e->gas_active && e->evolve_spin) {
    camb_21cm_perturbations_t delta = {
        .density = matter.baryon_contrast, .radiation_temperature = photon_temperature, .matter_temperature = delta_tm};
    camb_spin_drive_t drive;
    real_t spin = camb_recfast_spin_at(e->history->recfast_opacity, c.a);
    if (camb_21cm_spin_drive(&gas, spin, &delta, &drive)) return 1;
    dy[SCALAR_SPIN_TEMPERATURE] = drive.rate * (drive.equilibrium - y[SCALAR_SPIN_TEMPERATURE]);
  }
  if (e->electrons_active)
    dy[SCALAR_FREE_ELECTRONS] =
        camb_gas_ionization_rhs(&gas, matter.baryon_contrast, delta_tm, delta_xe,
                                -matter_dot.baryon_contrast / (3. * c.background.conformal_hubble));
  if (e->dark_energy_ppf) {
    dy[SCALAR_DARK_ENERGY] = gamma_dot;
  } else if (e->history->dark_energy.kind == CAMB_DE_QUINTESSENCE) {
    /* Synchronous-gauge Klein-Gordon equation, h' / 2 = k z. */
    dy[SCALAR_DARK_ENERGY] = y[SCALAR_DARK_VELOCITY];
    dy[SCALAR_DARK_VELOCITY] = -2. * c.background.conformal_hubble * y[SCALAR_DARK_VELOCITY] -
                               e->k * metric.expansion * c.phi_dot -
                               (e->k * e->k + c.a2_mass_squared) * y[SCALAR_DARK_ENERGY];
  } else if (e->history->dynamical_dark_energy) {
    camb_dark_energy_fluid_rhs(e->history->dark_energy.kind, &c.dark, c.background.conformal_hubble, e->k,
                               metric.expansion, y[SCALAR_DARK_ENERGY], y[SCALAR_DARK_VELOCITY],
                               &dy[SCALAR_DARK_ENERGY], &dy[SCALAR_DARK_VELOCITY]);
  }

  if (e->lines && e->gas_active) {
    camb_line_mode_t mode_source = {.eta = eta,
                                    .hubble = c.background.conformal_hubble,
                                    .opacity = c.background.opacity,
                                    .delta_tm = delta_tm,
                                    .delta_xe = delta_xe,
                                    .gas = &gas,
                                    .metric = &metric,
                                    .photon = photon};
    if (camb_line_scattering_rhs(e, &mode_source, y, dy)) return 1;
  }
  if (e->bins) {
    real_t h = c.background.conformal_hubble;
    real_t omega_m = 0.;
    if (e->no_photons) {
      real_t matter_density = 3. * (h * h + curvature) - c.background.photon_density - c.background.massless_density -
                              c.dark_energy_density;
      omega_m = matter_density / (3. * h * h);
    }
    if (camb_scalar_massive_rhs(e, &mode, &metric, c.a, h, omega_m, thermal, y, dy) ||
        (sample && camb_scalar_massive_stress(e, c.a, h, thermal, y, dy, &massive)))
      return 1;
  }
  if (sample) {
    real_t density = c.background.cdm_density * matter.cdm_contrast +
                     c.background.baryon_density * matter.baryon_contrast + c.background.photon_density * photon[0] +
                     c.background.massless_density * massless[0] + additional.density;
    real_t anisotropic = c.background.photon_density * metric.photon_quadrupole +
                         c.background.massless_density * massless[2] + normalization * massive.shear;
    real_t k = e->k, h = c.background.conformal_hubble;
    real_t weyl, flux = 2. * (matter_dot.eta_k - curvature * metric.expansion);
    if (curvature == 0.) {
      weyl = -.5 * ((density + anisotropic) / k + 6. * matter_dot.eta_k * h / (k * k)) / k;
    } else {
      real_t k_squared = k * k;
      real_t kf1 = equation_scalar_curvature_factor(curvature / k_squared, 1.);
      weyl = -.5 * ((density + 3. * h * flux / k) / kf1 + anisotropic) / k_squared;
    }
    real_t stress_dot;
    real_t weyl_dot = weyl_derivative(e, &c, &metric, weyl, flux, anisotropic, normalization * massive.shear_dot, &ppf,
                                      y, dy, &stress_dot);
    if (!real_isfinite(weyl) || !real_isfinite(weyl_dot)) return 1;
    int field = e->history->dark_energy.kind == CAMB_DE_QUINTESSENCE;
    *sample = (camb_scalar_sample_t){
        .matter = matter,
        .metric = metric,
        .massive = massive,
        .weyl = weyl,
        .anisotropic_stress = anisotropic,
        .weyl_dot = weyl_dot,
        .has_weyl_dot = 1,
        .total_density_perturbation = density / (GRAVITATIONAL_DENSITY_FACTOR_MPC_INV2 * c.a * c.a),
        .dark_energy_contrast = (field || e->dark_energy_ppf) ? 0. : y[SCALAR_DARK_ENERGY],
        .dark_energy_gamma = e->dark_energy_ppf ? y[SCALAR_DARK_ENERGY] : 0.,
        .dark_energy_velocity = field ? 0. : y[SCALAR_DARK_VELOCITY],
        .field_perturbation = field ? y[SCALAR_DARK_ENERGY] : 0.,
        .field_perturbation_dot = field ? y[SCALAR_DARK_VELOCITY] : 0.,
        .photon = {photon[0], photon[1], metric.photon_quadrupole},
        .polarization_e2 = e->tight ? CAMB_TIGHT_E2_LEADING * metric.photon_quadrupole -
                                          CAMB_TIGHT_E2_DERIVATIVE * metric.photon_quadrupole_dot / c.background.opacity
                                    : polarization[0],
        .massless = {massless[0], massless[1], massless[2]},
    };
    if (time_out && camb_scalar_time_output(e, index, fraction, &c.background, sample, dy,
                                            e->no_photons ? streaming_flux_dot : dy[SCALAR_PHOTON + 1], time_out))
      return 1;
    if (time_out) {
      time_out->delta_tm = delta_tm;
      time_out->delta_xe = delta_xe;
      if (e->electron_start > 0.) {
        real_t xe, temperature;
        if (camb_recfast_gas_at(e->history->recfast_opacity, c.a, &xe, &temperature)) return 1;
        time_out->delta_xe =
            equation_saha_perturbation(xe, e->history->cmb_today_k / c.a, matter.baryon_contrast, photon_temperature);
      }
      if (e->evolve_spin) time_out->delta_ts = e->gas_active ? y[SCALAR_SPIN_TEMPERATURE] : photon_temperature;
      time_out->baryon_velocity = matter.baryon_velocity;
      time_out->baryon_velocity_dot = matter_dot.baryon_velocity;
      time_out->expansion = metric.expansion;
      time_out->stress = anisotropic;
      time_out->stress_dot = stress_dot;
      time_out->photon_slip = matter.baryon_velocity - CAMB_21CM_RADIATION_DIPOLE_FACTOR * photon[1];
      if (!e->tight && !e->no_photons) {
        time_out->photon_quadrupole_dot = dy[SCALAR_PHOTON + 2];
        if (e->polarization > 1) time_out->polarization_e3 = polarization[1];
      }
      if (e->lines && camb_line_scattering_output(e, y, dy, time_out)) return 1;
      if (!e->no_photons && e->photons > 3) {
        if (e->tight)
          time_out->photon_octupole = REAL_RATIO(3, 7) * e->k * metric.photon_quadrupole / c.background.opacity;
        else {
          time_out->photon_octupole = photon[3];
          time_out->photon_octupole_dot = dy[SCALAR_PHOTON + 3];
        }
      }
    }
  }
  for (size_t j = 0; j < e->state_size; ++j)
    if (!real_isfinite(dy[j])) return 1;
  return 0;
}

/** Evaluate the scalar hierarchy at an adaptive Runge-Kutta stage.
 * @param context Borrowed scalar state with a fixed active layout.
 * @param eta Conformal time in Mpc.
 * @param y Trial perturbation vector.
 * @param dy Conformal-time derivatives in the same layout.
 * @return Zero for a valid stage or one on failure.
 */
static int scalar_stage(const void* context, real_t eta, const real_t* y, real_t* dy) {
  const camb_scalar_state_t* e = context;
  real_t fraction;
  size_t index = cmb_history_position(e->history, eta, &fraction);
  if (index == SIZE_MAX) return 1;
  return rhs(e, index, fraction, y, dy, NULL, NULL);
}

/** Copy temperature multipoles, using the reconstructed low orders in tight coupling.
 * @param sample Reconstructed monopole, dipole and quadrupole.
 * @param state Evolved hierarchy at the same epoch.
 * @param e Scalar mode and active hierarchy layout.
 * @param count Number of multipoles requested.
 * @param photon Caller-owned row with @p count entries.
 */
static void store_photons(const camb_scalar_sample_t* sample, const real_t* state, const camb_scalar_state_t* e,
                          size_t count, real_t* photon) {
  for (size_t ell = 0; ell < count; ++ell)
    photon[ell] = ell < 3 ? sample->photon[ell] : e->tight || ell >= e->photons ? 0. : state[SCALAR_PHOTON + ell];
}

/** Initialize the photon hierarchy from the second-order tight solution
 * evaluated at the switch, before any subsequent free-streaming substep.
 * @param e Scalar hierarchy whose tight-coupling flag is cleared.
 * @param index Left node of the background interval.
 * @param fraction Fractional position within the interval.
 * @param y State vector receiving initial free-streaming moments.
 * @param scratch Derivative workspace for the full state.
 * @return Zero on success and nonzero on failure.
 */
static int release_photons(camb_scalar_state_t* e, size_t index, real_t fraction, real_t* y, real_t* scratch) {
  camb_scalar_sample_t sample;
  real_t derivative;
  real_t opacity = cmb_opacity_at(e->history, index, fraction, &derivative);
  if (!(opacity > 0.) || rhs(e, index, fraction, y, scratch, &sample, NULL)) return 1;
  size_t polarization = SCALAR_PHOTON + e->photons;
  real_t rate = e->k / opacity;
  real_t delayed =
      (sample.metric.photon_quadrupole_dot - derivative / opacity * sample.metric.photon_quadrupole) / opacity;
  y[SCALAR_PHOTON + 2] = sample.metric.photon_quadrupole;
  y[polarization] = sample.polarization_e2;
  if (e->photons > 3) y[SCALAR_PHOTON + 3] = CAMB_PHOTON_OCTUPOLE_FACTOR * rate * (y[SCALAR_PHOTON + 2] - delayed);
  if (e->polarization > 1)
    y[polarization + 1] = CAMB_PHOTON_OCTUPOLE_FACTOR * rate * (y[polarization] - CAMB_TIGHT_E2_LEADING * delayed);
  e->tight = 0;
  return 0;
}

/** Ordered conformal-time stops and matching detailed evolution samples. */
struct time_request {
  const real_t* times;  /**< Conformal times in Mpc for detailed evolution. */
  const size_t* epochs; /**< Matter-transfer nodes. Two NULL axes select all history nodes. */
  size_t count;
  camb_time_sample_t* samples;
  const camb_line_grid_t* lines;
  int direct_output; /* Time-series requests can sample the radiation era. */
};

/** Adaptive evolution parameters shared between successive output times. */
struct scalar_integration {
  camb_rk75_t solver;
  real_t *work, *scratch;
  size_t capacity;
  real_t tolerance, refinement, last;
  int long_wave, nonadiabatic, direct;
};

/** Apply CAMB step limits for the current phase of scalar evolution.
 * @param run Solver settings and current time.
 * @param e Mode, expansion and active hierarchy.
 * @param target Time of the next requested output or hierarchy switch.
 * @param limit Latest time accessible without changing the equations.
 */
static void scalar_step_limits(struct scalar_integration* run, const camb_scalar_state_t* e, real_t target,
                               real_t limit) {
  camb_rk75_t* solver = &run->solver;
  const cmb_history_t* h = e->history;
  const int early = solver->x <= h->times.end;
  const int smooth = h->dark_energy.kind != CAMB_DE_QUINTESSENCE;
  real_t maximum = CAMB_RK75_DEFAULT_MAX_STEP;
  solver->max_relative_step = 0.;
  if (!smooth || (run->nonadiabatic && early)) {
    if (run->long_wave && early && !h->transfer_only) maximum = CAMB_SCALAR_EARLY_STEP_MPC;
  } else if (!early || (e->no_photons && e->no_massless)) {
    maximum = CAMB_SCALAR_LATE_STEP_MPC;
    if (h->dark_energy.table)
      maximum = real_fmin(maximum, real_fmax(CAMB_RK75_DEFAULT_MAX_STEP, h->dark_energy.table_step_mpc));
    real_t rate = e->dark_energy_ppf ? CAMB_DARK_ENERGY_PPF_MAX_RATE : 0.;
    if (h->neutrino_count && e->no_photons && e->k > CAMB_SCALAR_RELAXATION_K)
      rate = real_fmax(rate, CAMB_SCALAR_RELAXATION_RATE_FACTOR * e->massive_rate_limit);
    if (rate > 0.) {
      solver->max_relative_step = CAMB_SCALAR_RELAXATION_STEPS / (2. * rate);
      maximum =
          real_fmin(maximum, CAMB_SCALAR_RELAXATION_STEPS / (rate * h->background[h->count - 1].conformal_hubble));
    }
  }
  solver->max_step = maximum * run->refinement;
  solver->dense_limit = 0.;
  if (!run->direct && !e->tight && limit > target) {
    if (solver->x < h->reionization_start_eta)
      limit = real_fmin(limit, h->reionization_start_eta);
    else if (!e->no_photons && solver->x < h->reionization_end_eta)
      limit = real_fmin(limit, target + CAMB_SCALAR_REIONIZATION_LOOKAHEAD * (target - solver->x));
    solver->dense_limit = limit;
  }
}

/** Integrate to the next output, restarting at each physical change of hierarchy.
 * @param run Adaptive step state, derivative buffer and scratch storage.
 * @param e Scalar mode and mutable active layout.
 * @param target Requested time in Mpc.
 * @param y Perturbation state in the active layout, repacked in place at switches.
 * @return Zero on success, one on failure or cancellation.
 */
static int scalar_advance(struct scalar_integration* run, camb_scalar_state_t* e, real_t target, real_t* y) {
  camb_rk75_t* solver = &run->solver;
  for (;;) {
    real_t next = camb_scalar_next_switch(e);
    if (e->tight) next = real_fmin(next, e->tight_release);
    int switching = next < target;
    real_t end = switching ? next : target;
    real_t minimum = CAMB_HIERARCHY_MINIMUM_SWITCH_FRACTION * real_fmin(solver->x, 1. / e->k);
    if (!switching || end > solver->x + minimum) {
      scalar_step_limits(run, e, end, real_fmin(next, run->last));
      if (camb_rk75_advance(solver, scalar_stage, e, end, run->tolerance, e->state_size, y, run->work, run->capacity))
        return 1;
    }
    if (!switching) return 0;
    /* CAMB applies switches closer than one percent of the horizon
     * or wavelength at the current epoch, without an extra short step. */
    real_t fraction;
    size_t index = cmb_history_position(e->history, solver->x, &fraction);
    if (index == SIZE_MAX ||
        (e->tight && next == e->tight_release && release_photons(e, index, fraction, y, run->scratch)) ||
        camb_scalar_hierarchy_switch(e, index, fraction, next, y))
      return 1;
    camb_rk75_restart(solver);
    if (camb_scalar_next_switch(e) <= next) return 1;
  }
}

/** Evolve a scalar mode across history nodes, respecting hierarchy switches and requested output times.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Sampled expansion and thermal history.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param step_scale Relative integration step size in (0, 1].
 * @param samples Optional perturbation sample per history node.
 * @param photon_count Number of photon multipoles per output row.
 * @param photon Optional temperature moments in [node][multipole] order.
 * @param time Optional schedule and buffers for detailed transfer samples.
 * @param y Zero-initialized scalar state.
 * @param scratch One output derivative vector followed by the persistent RK75 workspace.
 * @param capacity Maximum dimension of the active scalar state.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int evolve_state(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                        const camb_scalar_initial_condition_t* condition, real_t step_scale,
                        camb_scalar_sample_t* samples, size_t photon_count, real_t* photon,
                        const struct time_request* time, real_t* y, real_t* scratch, size_t capacity) {
  const real_t* times = time ? time->times : NULL;
  const size_t* epochs = time ? time->epochs : NULL;
  camb_time_sample_t* time_out = time ? time->samples : NULL;
  camb_scalar_sample_t current;
  camb_scalar_state_t e = {.history = history, .k = k, .tight = 2, .lines = time ? time->lines : NULL};
  camb_scalar_initial_t initial;
  camb_hierarchy_mode_t mode = {.k = k, .curvature = 0., .radial_inverse = 0.};
  real_t radiation, matter, eta0, massive_rel, neutrino_rel;

  if (!history || !history->background || !history->thermo || history->count < 2 || !cosmology ||
      (!samples && !time_out) || !real_isfinite(k) || k <= 0. || !(step_scale > 0. && step_scale <= 1.) ||
      cosmology->sum_mnu < 0.)
    return 1;
  if (time_out) {
    if (!history->opacity_curvature) return 1;
    e.last_scattering = cmb_recombination_peak(history);
    if (!(e.last_scattering > 0.)) return 1;
    real_t end = history->times.end > 0. ? history->times.end : e.last_scattering;
    e.early_output = time->direct_output && (!times || times[0] < end);
  }
  e.dark_energy_ppf = history->dark_energy.kind == CAMB_DE_PPF;
  mode.curvature = history->spatial_curvature;
  if (!real_isfinite(mode.curvature)) return 1;
  if (mode.curvature > 0.) {
    real_t nu;
    if (!real_isfinite(equation_cmb_radial_mode(k, mode.curvature, 0, &nu)) ||
        real_sqrt(mode.curvature) * history->background[history->count - 1].eta >= MATH_PI)
      return 1;
  }
  const late_point_t* axis = history->background;
  const size_t count = times || epochs ? time->count : history->count;
  const real_t first = times ? times[0] : axis[epochs ? epochs[0] : 0].eta;
  const real_t last = times ? times[count - 1] : axis[epochs ? epochs[count - 1] : count - 1].eta;
  if (epochs) e.early_output = first < history->times.end;
  eta0 = real_fmax(axis[0].eta, real_fmin(first, cmb_mode_start(history, k)));
  if (!(eta0 > 0.) || k * eta0 > CAMB_SOURCE_MAX_TODAY_K_ETA) return 1;
  for (size_t i = 1; i < history->count; ++i)
    if (!(history->background[i].eta > history->background[i - 1].eta)) return 1;

  e.evolve_spin = cosmology->evolve_delta_ts;
  e.gas_pressure = cosmology->do_21cm || cosmology->evolve_delta_xe || e.evolve_spin;
  if (e.lines && !e.gas_pressure) return 1;
  if (e.gas_pressure) {
    if (!history->recfast_opacity || !(history->opacity_today > 0.)) return 1;
    e.gas_start = cmb_history_age_at(history, CAMB_GAS_TEMPERATURE_START_A);
    e.helium_ratio = helium_to_hydrogen_number_ratio(history->helium_y);
    if (!(e.gas_start > eta0)) return 1;
    if (cosmology->evolve_delta_xe) {
      real_t saha_end = camb_recfast_saha_end(history->recfast_opacity);
      if (!(saha_end > 0.)) return 1;
      e.electron_start = cmb_history_age_at(history, saha_end);
      if (!(e.electron_start > eta0)) return 1;
    }
  }
  e.ion_temperature_factor = BARYON_THERMAL_FACTOR_K_INV * equation_neutral_particles_per_nucleon(cosmology->helium_y);
  if (history->neutrino_count > CAMB_MAX_NU_STATES) return 1;
  if (history->neutrino_count) {
    e.bins = cmb_history_neutrino_rule(history, cosmology->accuracy, e.nodes);
    if (!e.bins) return 1;
    for (unsigned i = 0; i < history->neutrino_count; ++i) {
      const cmb_massive_state_t* group = &history->neutrinos[i];
      if (!(group->mass_ratio > 0.) || !real_isfinite(group->mass_ratio) ||
          !(group->weight > 0. && group->weight <= 1.))
        return 1;
    }
  }
  if (camb_scalar_hierarchy_setup(&e, cosmology, photon_count)) return 1;
  massive_rel = history->summary.omega_gamma * history->massive_per_photon;
  neutrino_rel = history->summary.omega_nu_massless + massive_rel;
  radiation = neutrino_rel + history->summary.omega_gamma;
  matter = cosmology->omega_b + cosmology->omega_c;
  if (!(matter > 0.) || !(radiation > 0.) ||
      camb_scalar_initial(&mode, eta0, equation_early_matter_parameter(matter, radiation, eta0),
                          neutrino_rel / radiation, cosmology->omega_c / matter,
                          condition ? condition->mode : CAMB_ADIABATIC, condition ? condition->weights : NULL,
                          &initial))
    return 1;
  y[SCALAR_ETA_K] = initial.matter.eta_k;
  y[SCALAR_CDM] = initial.matter.cdm_contrast;
  y[SCALAR_BARYON] = initial.matter.baryon_contrast;
  y[SCALAR_BARYON_VELOCITY] = initial.matter.baryon_velocity;
  for (size_t j = 0; j < 2; ++j) y[SCALAR_PHOTON + j] = initial.photon[j];
  for (size_t j = 0; j < 4 && j < e.massless_count; ++j) y[e.massless_offset + j] = initial.massless[j];
  for (unsigned i = 0; i < history->neutrino_count; ++i) {
    const camb_scalar_group_t* group = e.group + i;
    for (size_t j = 0; j < 4 && j < group->multipoles; ++j)
      for (size_t q = 0; q < group->resolved; ++q) y[group->offset + q * group->multipoles + j] = initial.massless[j];
  }
  real_t fraction;
  size_t index = cmb_history_position(history, eta0, &fraction);
  if (index == SIZE_MAX || camb_scalar_hierarchy_switch(&e, index, fraction, eta0, y)) return 1;
  real_t accuracy = real_fmax(CAMB_MIN_BOOST, cosmology->accuracy);
  real_t q = real_sqrt(real_fmax(0., k * k + mode.curvature));
  struct scalar_integration run = {
      .solver = {.x = eta0, .error_floor_k = k},
      .work = scratch + capacity,
      .scratch = scratch,
      .capacity = CAMB_RK75_WORK_ROWS * capacity,
      .last = last,
      .refinement = real_fmin(1., accuracy * step_scale),
      .long_wave = q < CAMB_SCALAR_LONG_WAVE_Q,
      .nonadiabatic = condition && condition->mode != CAMB_ADIABATIC,
      .direct = time && time->direct_output,
  };
  real_t tolerance = equation_camb_mode_tolerance(accuracy);
  if (run.direct)
    tolerance = real_fmin(tolerance, real_fmax(tolerance / CAMB_SCALAR_EVOLUTION_TOLERANCE_FACTOR,
                                               CAMB_SCALAR_EVOLUTION_TOLERANCE_FLOOR));
  else if (history->high_precision_transfer && run.long_wave)
    tolerance /= CAMB_SCALAR_TRANSFER_TOLERANCE_FACTOR;
  /* The CLI normally supplies the reciprocal accuracy boost. Further
   * refinement scales the sixth-order local error and the step ceiling. */
  run.tolerance = tolerance * real_pow(run.refinement, CAMB_RK75_ERROR_ORDER);
  for (size_t j = 0; j < count; ++j) {
    if (camb_cancelled()) return 1;
    size_t node = epochs ? epochs[j] : j;
    real_t target = times ? times[j] : axis[node].eta;
    if (scalar_advance(&run, &e, target, y)) return 1;
    if (times) {
      index = cmb_history_position(history, target, &fraction);
      if (index == SIZE_MAX) return 1;
    } else {
      index = node + 1 == history->count ? node - 1 : node;
      fraction = node == index ? 0. : 1.;
    }
    camb_scalar_sample_t* sample = samples ? samples + j : &current;
    if (rhs(&e, index, fraction, y, scratch, sample, time_out ? time_out + j : NULL)) return 1;
    if (photon) store_photons(sample, y, &e, photon_count, photon + j * photon_count);
  }
  return 0;
}

/** Allocate one mode workspace so deep line hierarchies stay off the worker stack.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Sampled expansion and thermal history.
 * @param k Physical comoving wavenumber in inverse Mpc.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param step_scale Relative integration step size in (0, 1].
 * @param samples Optional perturbation sample per history node.
 * @param photon_count Number of photon multipoles per output row.
 * @param photon Optional temperature moments in [node][multipole] order.
 * @param time Optional schedule and buffers for detailed transfer samples.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int scalar_evolve(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                         const camb_scalar_initial_condition_t* condition, real_t step_scale,
                         camb_scalar_sample_t* samples, size_t photon_count, real_t* photon,
                         const struct time_request* time) {
  size_t capacity = time && time->lines ? SCALAR_MAX_STATE : SCALAR_MAX_PRIMARY;
  real_t* workspace = calloc((2 + CAMB_RK75_WORK_ROWS) * capacity, sizeof *workspace);
  if (!workspace) return 1;
  int failed = evolve_state(cosmology, history, k, condition, step_scale, samples, photon_count, photon, time,
                            workspace, workspace + capacity, capacity);
  free(workspace);
  return failed;
}

int camb_scalar_evolve_epochs(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                              const camb_scalar_initial_condition_t* condition, real_t step_scale, const size_t* epochs,
                              size_t count, camb_scalar_sample_t* samples) {
  if (!history || !epochs || !samples || !count || count > history->count) return 1;
  for (size_t i = 0; i < count; ++i)
    if (epochs[i] >= history->count || (i && epochs[i] <= epochs[i - 1])) return 1;
  const struct time_request request = {.epochs = epochs, .count = count};
  return scalar_evolve(cosmology, history, k, condition, step_scale, samples, 0, NULL, &request);
}

/** Validate and evolve one ordered set of scalar output times.
 * @param cosmology Model parameters and numerical accuracy settings.
 * @param history Shared background and thermal histories.
 * @param k Physical wavenumber in Mpc^-1.
 * @param condition Initial perturbation mode or NULL for adiabatic.
 * @param step_scale Integration step multiplier.
 * @param request Requested times, result buffer and optional angular source data.
 * @return Zero on success, one on an invalid time grid or evolution failure.
 */
static int evolve_at_times(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                           const camb_scalar_initial_condition_t* condition, real_t step_scale,
                           const struct time_request* request) {
  const real_t* times = request->times;
  size_t count = request->count;
  if (!history || !history->background || history->count < 2 || !times || !count || !request->samples ||
      count > SIZE_MAX / sizeof *request->samples || times[0] < history->background[0].eta ||
      times[count - 1] > history->background[history->count - 1].eta)
    return 1;
  for (size_t i = 0; i < count; ++i)
    if (!real_isfinite(times[i]) || (i && times[i] <= times[i - 1])) return 1;
  return scalar_evolve(cosmology, history, k, condition, step_scale, NULL, 0, NULL, request);
}

int camb_scalar_time_evolution_at(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                                  const camb_scalar_initial_condition_t* condition, real_t step_scale,
                                  const real_t* times, size_t count, camb_time_sample_t* out) {
  const struct time_request request = {.times = times, .count = count, .samples = out, .direct_output = 1};
  return evolve_at_times(cosmology, history, k, condition, step_scale, &request);
}

int camb_scalar_source_evolution(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                                 const camb_scalar_initial_condition_t* condition, real_t step_scale,
                                 const real_t* times, size_t count, camb_time_sample_t* out,
                                 const camb_line_grid_t* lines) {
  const struct time_request request = {.times = times, .count = count, .samples = out, .lines = lines};
  return evolve_at_times(cosmology, history, k, condition, step_scale, &request);
}

int camb_scalar_time_evolution(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                               const camb_scalar_initial_condition_t* condition, real_t step_scale,
                               camb_time_sample_t* out) {
  const struct time_request time = {.samples = out, .direct_output = 1};
  return scalar_evolve(cosmology, history, k, condition, step_scale, NULL, 0, NULL, &time);
}

int camb_scalar_evolve(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                       camb_scalar_initial_mode_t initial_mode, real_t step_scale, camb_scalar_sample_t* samples) {
  const camb_scalar_initial_condition_t condition = {.mode = initial_mode};
  return camb_scalar_evolve_initial(cosmology, history, k, &condition, step_scale, samples);
}

int camb_scalar_evolve_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                               const camb_scalar_initial_condition_t* condition, real_t step_scale,
                               camb_scalar_sample_t* samples) {
  return scalar_evolve(cosmology, history, k, condition, step_scale, samples, 0, NULL, NULL);
}

int camb_scalar_evolve_photons_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                                       const camb_scalar_initial_condition_t* condition, real_t step_scale,
                                       camb_scalar_sample_t* samples, size_t count, real_t* photon) {
  if (!history || !photon || count < 3 || count > CAMB_PHOTON_MULTIPOLE_COUNT ||
      history->count > SIZE_MAX / count / sizeof *photon)
    return 1;
  return scalar_evolve(cosmology, history, k, condition, step_scale, samples, count, photon, NULL);
}

int camb_scalar_evolve_photons(const cmb_cosmology_t* cosmology, const cmb_history_t* history, real_t k,
                               camb_scalar_initial_mode_t initial_mode, real_t step_scale,
                               camb_scalar_sample_t* samples, size_t count, real_t* photon) {
  const camb_scalar_initial_condition_t condition = {.mode = initial_mode};
  return camb_scalar_evolve_photons_initial(cosmology, history, k, &condition, step_scale, samples, count, photon);
}

/** Estimate the time derivative of the Weyl potential from adjacent history samples.
 * @param axis Conformal-time background grid.
 * @param samples Scalar samples on the same grid.
 * @param count Number of samples.
 * @param i Node at which to estimate the slope.
 * @return Derivative in inverse Mpc.
 */
static real_t weyl_slope(const late_point_t* axis, const camb_scalar_sample_t* samples, size_t count, size_t i) {
  if (!i) return (samples[1].weyl - samples[0].weyl) / (axis[1].eta - axis[0].eta);
  real_t before = axis[i].eta - axis[i - 1].eta;
  real_t incoming = (samples[i].weyl - samples[i - 1].weyl) / before;

  if (i + 1 == count) return incoming;
  real_t after = axis[i + 1].eta - axis[i].eta;
  real_t outgoing = (samples[i + 1].weyl - samples[i].weyl) / after;

  return (after * incoming + before * outgoing) / (before + after);
}

int camb_scalar_sources(const cmb_history_t* history, real_t k, const camb_scalar_sample_t* samples,
                        scalar_temperature_terms_t* temperature, real_t* polter) {
  if (!history || !history->background || history->count < 2 || !samples || !temperature || !polter ||
      !real_isfinite(k) || k <= 0. || !real_isfinite(history->background[0].eta))
    return 1;
  for (size_t i = 1; i < history->count; ++i)
    if (!real_isfinite(history->background[i].eta) || !(history->background[i].eta > history->background[i - 1].eta))
      return 1;

  for (size_t i = 0; i < history->count; ++i) {
    const camb_scalar_sample_t* sample = samples + i;
    real_t polarization_source = equation_polarization_source(sample->photon[2], sample->polarization_e2);
    scalar_temperature_terms_t source = {
        .monopole = equation_scalar_monopole(k, history->spatial_curvature, sample->matter.eta_k, sample->weyl,
                                             sample->photon[0]),
        .dipole = -(sample->metric.shear + sample->matter.baryon_velocity),
        .quadrupole = -CAMB_PHOTON_LOS_QUADRUPOLE_FACTOR * polarization_source,
        .integrated_potential =
            2. *
            (sample->has_weyl_dot ? sample->weyl_dot : weyl_slope(history->background, samples, history->count, i)),
    };

    /* Moving the CAMB visibility derivatives onto j_l gives +j_l'
     * for the velocity and +(j_l + 3j_l'')*5/8 for polter.
     */
    if (!real_isfinite(source.monopole) || !real_isfinite(source.dipole) || !real_isfinite(source.quadrupole) ||
        !real_isfinite(source.integrated_potential))
      return 1;
    temperature[i] = source;
    polter[i] = polarization_source;
  }
  return 0;
}

/** Each worker owns a strided subset of k columns and private evolution
 * scratch. Integration over k always runs in the original order.
 */
struct mode_job {
  const cmb_cosmology_t* cosmology;
  const cmb_history_t* history;
  const camb_scalar_initial_condition_t* condition;
  const transfer_power_t* power;
  const real_t* k;
  const camb_mode_weight_t* modes;
  const int* ells;
  const size_t* epochs;
  size_t k_count, matter_k_count, ell_count, epoch_count;
  size_t reused_every; /* Zero or the spacing of already solved columns. */
  real_t step_scale, last_scattering;
  camb_mode_transfer_t* nodes;
  camb_matter_power_t* linear;
  camb_matter_amplitude_t* lens_transfers;
  camb_matter_amplitude_t* growth;
  camb_halofit_version_t version;
  camb_hmcode_feedback_t feedback;
  real_t scalar_index;
  real_t* weyl;
};

/** Each nonlinear fit needs the entire k axis at one redshift. Partition
 * the epoch rows only after all evolution columns have finished.
 * @param context Mode calculation containing the completed linear powers.
 * @param first First assigned epoch.
 * @param stride Distance between successive indices assigned to this worker.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int nonlinear_epochs(const void* context, size_t first, size_t stride) {
  const struct mode_job* job = context;
  for (size_t j = first; j < job->epoch_count; j = camb_stage_next(j, stride)) {
    if (camb_cancelled()) return 1;
    size_t offset = j * job->matter_k_count;
    if (camb_matter_lensing_growth(job->cosmology, job->history, job->epochs + j, 1, job->k, job->matter_k_count,
                                   job->linear + offset, job->version, job->scalar_index, job->feedback,
                                   job->growth + offset))
      return 1;
  }
  return 0;
}

/** Project the growth-corrected Weyl potential after all epoch fits are available.
 * @param context Mode calculation and destination lens transfer columns.
 * @param first First assigned wavenumber index.
 * @param stride Distance between successive indices assigned to this worker.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int nonlinear_modes(const void* context, size_t first, size_t stride) {
  const struct mode_job* job = context;
  camb_matter_amplitude_t* column = malloc(job->epoch_count * sizeof *column);
  if (!column) return 1;
  for (size_t i = first; i < job->k_count; i = camb_stage_next(i, stride)) {
    for (size_t j = 0; j < job->epoch_count; ++j) column[j] = job->growth[j * job->matter_k_count + i];
    if (camb_cancelled() ||
        camb_project_nonlinear_weyl_grid(job->history, job->ells, job->ell_count, job->k[i], job->last_scattering,
                                         job->weyl + i * job->history->count, job->epochs, column, job->epoch_count,
                                         job->lens_transfers + i, job->k_count)) {
      free(column);
      return 1;
    }
  }
  free(column);
  return 0;
}

/** Evolve assigned scalar modes and populate the primary and optional lens and matter columns.
 * @param context Shared mode calculation and disjoint transfer columns.
 * @param first First assigned wavenumber index.
 * @param stride Distance between successive indices assigned to this worker.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int project_modes(const void* context, size_t first, size_t stride) {
  const struct mode_job* job = context;
  const cmb_history_t* history = job->history;
  const real_t* k = job->k;
  const int* ells = job->ells;
  const size_t* epochs = job->epochs;
  size_t k_count = job->k_count, ell_count = job->ell_count, epoch_count = job->epoch_count;
  real_t last_scattering = job->last_scattering;
  camb_matter_amplitude_t* lens_transfers = job->lens_transfers;
  int rc = 1;
  const cmb_cosmology_t* cosmology = job->cosmology;
  const camb_scalar_initial_condition_t* condition = job->condition;
  const transfer_power_t* power = job->power;
  real_t curvature = history->spatial_curvature, step_scale = job->step_scale;
  camb_mode_transfer_t* nodes = job->nodes;
  camb_matter_power_t* linear = job->linear;
  camb_scalar_sample_t* samples = calloc(history->count, sizeof *samples);
  scalar_temperature_terms_t* temperature = calloc(history->count, sizeof *temperature);
  real_t* polter = calloc(history->count, sizeof *polter);
  real_t* local_weyl = lens_transfers && !epochs ? malloc(history->count * sizeof *local_weyl) : NULL;
  if (!samples || !temperature || !polter || (lens_transfers && !epochs && !local_weyl)) goto out_free;
  /* The high-k tail supplies the nonlinear fit only. It has no angular
   * transfer, Weyl column or quadrature weight. */
  cmb_history_t transfer_history = *history;
  transfer_history.high_precision_transfer = 1;
  transfer_history.accurate_massive_transfer = 1;
  transfer_history.transfer_only = 1;
  if (transfer_history.radiation != CAMB_RADIATION_FULL) transfer_history.radiation = CAMB_RADIATION_TRANSFER;
  for (size_t column = first; column < job->matter_k_count; column = camb_stage_next(column, stride)) {
    if (camb_cancelled()) goto out_free;
    size_t i = column;
    if (job->reused_every) {
      /* Spread only the gaps over the workers. Skipping columns after
       * partitioning would leave half the threads idle at each doubling. */
      i += 1 + column / (job->reused_every - 1);
      if (i >= job->matter_k_count) break;
    }
    const cmb_history_t* evolution = i < k_count ? history : &transfer_history;
    if (camb_scalar_evolve_initial(cosmology, evolution, k[i], condition, step_scale, samples)) goto out_free;
    if (linear) {
      for (size_t j = 0; j < epoch_count; ++j) {
        camb_matter_transfer_t transfer;
        if (camb_matter_transfer(history, epochs[j], k[i], samples + epochs[j], &transfer)) goto out_free;
        if (camb_matter_linear_power(k[i], &transfer, power + i, linear + j * job->matter_k_count + i)) goto out_free;
      }
    }
    if (i >= k_count) continue;
    if (camb_scalar_sources(history, k[i], samples, temperature, polter)) goto out_free;
    real_t* weyl = epochs ? job->weyl + i * history->count : local_weyl;
    if (lens_transfers)
      for (size_t j = 0; j < history->count; ++j) weyl[j] = samples[j].weyl;
    if (!curvature && ells[ell_count - 1] == (int)ell_count + 1) {
      if (camb_project_flat_band(history, k[i], temperature, polter, weyl, last_scattering, ells[ell_count - 1],
                                 nodes + i, lens_transfers && !epochs ? lens_transfers + i : NULL, k_count, 0))
        goto out_free;
      continue;
    }
    for (size_t j = 0; j < ell_count; ++j) {
      camb_mode_transfer_t* node = nodes + j * k_count + i;
      real_t mode = job->modes[i].q;

      if (job->modes[i].nu <= ells[j]) continue;
      if (cmb_temperature_transfer_curved((unsigned)ells[j], mode, curvature, history, temperature, history->count,
                                          &node->t) ||
          cmb_polarization_transfer_curved((unsigned)ells[j], mode, curvature, history, polter, history->count,
                                           &node->e))
        goto out_free;
      if (lens_transfers && !epochs &&
          cmb_lensing_transfer_curved((unsigned)ells[j], mode, curvature, history, last_scattering, weyl,
                                      history->count, &lens_transfers[j * k_count + i].lqc))
        goto out_free;
    }
  }

  rc = 0;
out_free:
  free(local_weyl);
  free(polter);
  free(temperature);
  free(samples);
  return rc;
}

/** Transfer columns for a single nested sweep. Each coarse row initially
 * occupies the start of the buffer. Move from right to left when inserting
 * new modes, so the existing samples are never overwritten before use.
 */
struct scalar_columns {
  size_t previous;
  camb_mode_transfer_t* nodes;
  camb_matter_amplitude_t* lens;
};

/** Move retained modes backwards in storage to their positions on the next nested grid.
 * @param columns Reusable arrays with storage for the expanded grid.
 * @param rows Number of angular orders.
 * @param count Wavenumber count on the new grid.
 * @return Stride between retained modes, or zero for the first grid.
 */
static size_t expand_columns(struct scalar_columns* columns, size_t rows, size_t count) {
  size_t old = columns->previous;
  columns->previous = count;
  if (!old) return 0;
  size_t interval = (count - 1) / (old - 1);
  for (size_t j = rows; j-- > 0;)
    for (size_t i = old; i-- > 0;) {
      size_t source = j * old + i, target = j * count + i * interval;
      columns->nodes[target] = columns->nodes[source];
      if (columns->lens) columns->lens[target] = columns->lens[source];
    }
  return interval;
}

/** Projected transfer columns and weighted output buffers partitioned by multipole. */
struct integral_job {
  const struct mode_job* modes;
  const camb_power_grid_t* grid;
  angular_result_t* primary;
  camb_lensing_power_t* potential;
};

/** Accumulate scalar and optional lensing power for the assigned angular orders.
 * @param context Projection columns, quadrature and destination spectra.
 * @param first First assigned multipole index.
 * @param stride Distance between successive indices assigned to this worker.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int integrate_columns(const void* context, size_t first, size_t stride) {
  const struct integral_job* job = context;
  const struct mode_job* modes = job->modes;
  for (size_t j = first; j < modes->ell_count; j = camb_stage_next(j, stride)) {
    if (camb_cancelled()) return 1;
    size_t offset = j * modes->k_count;
    camb_matter_amplitude_t* phi = modes->lens_transfers ? modes->lens_transfers + offset : NULL;
    /* In linear theory both models share one Weyl transfer. The nonlinear
     * stage has already filled the two independent amplitude columns. */
    if (phi && !modes->epochs)
      for (size_t i = 0; i < modes->k_count; ++i) phi[i].gr = phi[i].lqc;
    if (camb_integrate_spectra(job->grid, modes->ells[j], modes->cosmology->temperature, modes->nodes + offset, phi,
                               job->primary + j, job->potential ? job->potential + j : NULL))
      return 1;
  }
  return 0;
}

/** Evolve, project and integrate paired scalar spectra, reusing nested-grid modes when available.
 * @param cosmology Cosmological parameters for this evolution.
 * @param history Sampled expansion and thermal history.
 * @param ells Increasing multipoles to project.
 * @param ell_count Number of requested multipoles.
 * @param k Physical mode grid in inverse Mpc.
 * @param power Paired primordial powers aligned with @p k.
 * @param k_count Number of wavenumbers in the projected band.
 * @param step_scale Relative integration step size in (0, 1].
 * @param epochs Optional ordered history indices for nonlinear growth.
 * @param epoch_count Number of selected epochs, at least two for nonlinear growth.
 * @param version Halofit prescription for nonlinear growth.
 * @param feedback HMcode feedback parameters.
 * @param external Optional external growth ratios in place of Halofit.
 * @param condition Scalar initial conditions, or NULL for the adiabatic mode.
 * @param out Output primary spectra in multipole list order.
 * @param lensing Potential power for each requested multipole, or NULL to omit it.
 * @param run Worker, sampling, refinement and optional cross-spectrum and gradient outputs.
 * @param retained Optional reusable transfer columns for nested grids.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int scalar_spectra_model(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                real_t step_scale, const size_t* epochs, size_t epoch_count,
                                camb_halofit_version_t version, camb_hmcode_feedback_t feedback,
                                const camb_external_nonlinear_t* external,
                                const camb_scalar_initial_condition_t* condition, angular_result_t* out,
                                camb_lensing_power_t* lensing, camb_scalar_run_t run, struct scalar_columns* retained) {
  unsigned workers = run.workers;
  size_t matter_k_count = run.matter_k_count ? run.matter_k_count : k_count;
  camb_mode_transfer_t* nodes = NULL;
  real_t *weyl = NULL, last_scattering = 0.;
  real_t curvature;
  camb_power_grid_t grid = {0};
  camb_matter_power_t* linear = NULL;
  camb_matter_amplitude_t *lens_transfers = NULL, *growth = NULL;
  int rc = 1;

  if (!cosmology || !history || !history->background || !history->thermo ||
      !real_isfinite(history->spatial_curvature) || history->count < 2 || history->count > BACKGROUND_MAX_NODES ||
      !ells || !ell_count || ell_count > ANGULAR_GRID_MAX_ELL - 1 || !k || !power || !out || k_count < 3 ||
      k_count > ANGULAR_GRID_MAX_NODES || matter_k_count < k_count ||
      matter_k_count - k_count > ANGULAR_GRID_MAX_NODES || (matter_k_count > k_count && (!epochs || external)) ||
      ell_count > SIZE_MAX / k_count / sizeof *nodes || !(step_scale > 0. && step_scale <= 1.))
    return 1;
  curvature = history->spatial_curvature;
  if (curvature == 0. && !(k_count % 2)) return 1;
  if (epochs) {
    if (!lensing || epoch_count < 2 || epoch_count > history->count ||
        epoch_count > SIZE_MAX / matter_k_count / sizeof *linear ||
        history->count > SIZE_MAX / k_count / sizeof *weyl ||
        (!external && (version < CAMB_HALOFIT_SMITH || version > CAMB_HALOFIT_MEAD2020_FEEDBACK)))
      return 1;
    for (size_t j = 0; j < epoch_count; ++j)
      if (epochs[j] >= history->count || (j && epochs[j] <= epochs[j - 1])) return 1;
  }
  if (!camb_spectra_inputs_valid(cosmology, ells, ell_count)) return 1;
  for (size_t i = 0; i < matter_k_count; ++i)
    if (!(k[i] > 0.) || !real_isfinite(k[i]) || (i && k[i] <= k[i - 1]) ||
        k[i] * history->background[0].eta > CAMB_SOURCE_MAX_TODAY_K_ETA || !(power[i].scalar > 0.) ||
        !real_isfinite(power[i].scalar) || !(power[i].gr_scalar > 0.) || !real_isfinite(power[i].gr_scalar))
      return 1;
  if (camb_scalar_power_grid(curvature, k, power, k_count, &grid)) return 1;
  nodes = retained ? retained->nodes : calloc(ell_count * k_count, sizeof *nodes);
  if (!nodes) goto out_free;
  if (lensing) {
    last_scattering = cmb_recombination_peak(history);
    if (epochs) weyl = malloc(k_count * history->count * sizeof *weyl);
    lens_transfers = retained ? retained->lens : calloc(ell_count * k_count, sizeof *lens_transfers);
    if (last_scattering <= 0. || (epochs && !weyl) || !lens_transfers) goto out_free;
  }
  if (epochs) {
    if (!external) linear = malloc(epoch_count * matter_k_count * sizeof *linear);
    growth = malloc(epoch_count * matter_k_count * sizeof *growth);
    if ((!external && !linear) || !growth) goto out_free;
  }
  struct mode_job job = {.cosmology = cosmology,
                         .history = history,
                         .condition = condition,
                         .power = power,
                         .k = k,
                         .modes = grid.modes,
                         .ells = ells,
                         .epochs = epochs,
                         .k_count = k_count,
                         .matter_k_count = matter_k_count,
                         .ell_count = ell_count,
                         .epoch_count = epoch_count,
                         .step_scale = step_scale,
                         .last_scattering = last_scattering,
                         .nodes = nodes,
                         .linear = linear,
                         .growth = growth,
                         .version = version,
                         .feedback = feedback,
                         .lens_transfers = lens_transfers,
                         .weyl = weyl};
  size_t fresh = matter_k_count;
  if (retained) {
    fresh -= retained->previous;
    job.reused_every = expand_columns(retained, ell_count, k_count);
  }
  if (camb_parallel_named("Scalar modes", &job, workers, fresh, project_modes)) goto out_free;
  if (epochs) {
    if (external) {
      real_t h = equation_reduced_hubble(cosmology->hubble);
      for (size_t j = 0; j < epoch_count; ++j) {
        real_t redshift = equation_redshift(history->background[epochs[j]].a);
        for (size_t i = 0; i < k_count; ++i) {
          real_t ratio;
          if (camb_external_nonlinear_ratio(external, k[i] / h, redshift, &ratio)) goto out_free;
          growth[j * k_count + i] = (camb_matter_amplitude_t){ratio, ratio};
        }
      }
    } else {
      job.scalar_index = camb_matter_primordial_index(k, power, k_count);
      if (camb_parallel_named("Nonlinear growth", &job, workers, epoch_count, nonlinear_epochs)) goto out_free;
    }
    if (camb_parallel_named("Weyl transfers", &job, workers, k_count, nonlinear_modes)) goto out_free;
  }
  struct integral_job integral = {&job, &grid, out, lensing};
  rc = camb_parallel_named("Scalar spectra", &integral, workers, ell_count, integrate_columns);
out_free:
  camb_power_grid_release(&grid);
  free(growth);
  free(linear);
  free(weyl);
  if (!retained) {
    free(lens_transfers);
    free(nodes);
  }
  return rc;
}

int camb_scalar_spectra_halofit(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                real_t step_scale, const size_t* epochs, size_t epoch_count,
                                camb_halofit_version_t version, angular_result_t* out, camb_lensing_power_t* lensing) {
  return scalar_spectra_model(cosmology, history, ells, ell_count, k, power, k_count, step_scale, epochs, epoch_count,
                              version, (camb_hmcode_feedback_t){0}, NULL, NULL, out, lensing,
                              (camb_scalar_run_t){.workers = 1}, NULL);
}

int camb_scalar_spectra_external(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                 size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                 real_t step_scale, const size_t* epochs, size_t epoch_count,
                                 const camb_external_nonlinear_t* external, angular_result_t* out,
                                 camb_lensing_power_t* lensing) {
  if (!external || !epochs) return 1;
  return scalar_spectra_model(cosmology, history, ells, ell_count, k, power, k_count, step_scale, epochs, epoch_count,
                              0, (camb_hmcode_feedback_t){0}, external, NULL, out, lensing,
                              (camb_scalar_run_t){.workers = 1}, NULL);
}

int camb_scalar_spectra_lensing(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                real_t step_scale, angular_result_t* out, camb_lensing_power_t* lensing) {
  return camb_scalar_spectra_halofit(cosmology, history, ells, ell_count, k, power, k_count, step_scale, NULL, 0, 0,
                                     out, lensing);
}

int camb_scalar_spectra(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                        size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                        real_t step_scale, angular_result_t* out) {
  return camb_scalar_spectra_lensing(cosmology, history, ells, ell_count, k, power, k_count, step_scale, out, NULL);
}

int camb_scalar_spectra_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const int* ells,
                                size_t ell_count, const real_t* k, const transfer_power_t* power, size_t k_count,
                                real_t step_scale, const camb_scalar_initial_condition_t* condition,
                                angular_result_t* out, camb_lensing_power_t* lensing) {
  return scalar_spectra_model(cosmology, history, ells, ell_count, k, power, k_count, step_scale, NULL, 0, 0,
                              (camb_hmcode_feedback_t){0}, NULL, condition, out, lensing,
                              (camb_scalar_run_t){.workers = 1}, NULL);
}

/** Remap one solution and convert its primary spectra to raw microkelvin squared.
 * @param spectra Paired primary spectra starting at order two.
 * @param lensing Matching potential powers, required for positive A_L.
 * @param input_lmax Largest input order, including convolution support.
 * @param output_lmax Last output order, below @p input_lmax when lensing is active.
 * @param angular_steps Number of angular intervals, or zero for automatic sampling.
 * @param scale Squared present CMB temperature in microkelvin squared.
 * @param lensing_amplitude Nonnegative potential power multiplier A_L.
 * @param gr Nonzero for GR, zero for LQC.
 * @param run Worker, sampling, refinement and optional cross-spectrum settings.
 * @param accuracy Angular sampling accuracy boost.
 * @param unlensed Primary workspace through @p input_lmax.
 * @param phi Potential workspace through @p input_lmax.
 * @param remapped Remapped workspace through @p output_lmax.
 * @param out Directly indexed spectrum rows through @p output_lmax.
 * @return Zero on success and nonzero on failure. Discard incomplete rows on failure.
 */
static int remap_model(const angular_result_t* spectra, const camb_lensing_power_t* lensing, int input_lmax,
                       int output_lmax, size_t angular_steps, real_t scale, real_t lensing_amplitude, int gr,
                       camb_scalar_run_t run, real_t accuracy, angular_power_t* unlensed, real_t* phi,
                       angular_power_t* remapped, cmb_point_t* out) {
  const int primary_limit = lensing_amplitude > 0. ? input_lmax : output_lmax;
  if (lensing_amplitude > 0. || run.gradients) {
    for (int ell = 2; ell <= primary_limit; ++ell) {
      const angular_result_t* row = spectra + ell - 2;
      unlensed[ell] = gr ? row->gr_cl : row->lqc_cl;
      if (lensing_amplitude > 0.) {
        const camb_lensing_power_t* potential = lensing + ell - 2;
        phi[ell] = lensing_amplitude * (gr ? potential->gr_phi_phi : potential->lqc_phi_phi);
      }
    }
  }
  if (lensing_amplitude > 0.) {
    const camb_lensing_options_t options = {
        .method = run.lensing_method,
        .harmonic_grid = run.harmonic_grid,
        .angular_steps = angular_steps,
        .workers = run.workers,
        .use_template = run.lens_template,
        .accuracy = run.sampled_lensing || !camb_lensing_curved(run.lensing_method) ? accuracy : 0.,
        .accurate_bb = run.accurate_bb};
    if (camb_lens_scalar_parallel(unlensed, phi, input_lmax, output_lmax, options, remapped)) return 1;
  }
  if (run.gradients) {
    camb_gradient_power_t* gradient = malloc(((size_t)output_lmax + 1) * sizeof *gradient);
    if (!gradient) return 1;
    int failed = camb_lens_gradients(unlensed, phi, primary_limit, output_lmax, run.workers, gradient);
    for (int ell = 0; !failed && ell <= output_lmax; ++ell) {
      camb_gradient_power_t* result = gr ? &run.gradients[ell].gr : &run.gradients[ell].lqc;
      for (int j = 0; j < CAMB_GRADIENT_COUNT; ++j) {
        result->value[j] = gradient[ell].value[j] * scale;
        if (!real_isfinite(result->value[j])) failed = 1;
      }
    }
    free(gradient);
    if (failed) return 1;
  }
  out[0] = out[1] = (cmb_point_t){0};
  for (int ell = 2; ell <= output_lmax; ++ell) {
    const angular_result_t* spectrum = spectra + ell - 2;
    const angular_power_t* row = lensing_amplitude > 0. ? remapped + ell : (gr ? &spectrum->gr_cl : &spectrum->lqc_cl);
    cmb_point_t converted = {row->tt * scale, row->ee * scale, row->bb * scale, row->te * scale,
                             lensing_amplitude > 0. ? phi[ell] : 0.};

    if (!real_isfinite(converted.tt) || !real_isfinite(converted.ee) || !real_isfinite(converted.bb) ||
        !real_isfinite(converted.te))
      return 1;
    out[ell] = converted;
  }
  return 0;
}

int camb_scalar_lensed_initial(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                               const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                               real_t step_scale, size_t angular_steps, real_t lensing_amplitude, const size_t* epochs,
                               size_t epoch_count, camb_halofit_version_t version, camb_hmcode_feedback_t feedback,
                               const camb_external_nonlinear_t* external,
                               const camb_scalar_initial_condition_t* condition, cmb_point_t* lqc, cmb_point_t* gr) {
  return camb_scalar_lensed_parallel(cosmology, history, k, power, k_count, input_lmax, output_lmax, step_scale,
                                     angular_steps, lensing_amplitude, epochs, epoch_count, version, feedback, external,
                                     condition, lqc, gr, (camb_scalar_run_t){0});
}

/** Check projection support, disjoint outputs and the angular integration prescription.
 * @param cosmology Model providing the temperature and accuracy.
 * @param input_lmax Largest input order, including convolution support.
 * @param output_lmax Last output order, below @p input_lmax when lensing is active.
 * @param angular_steps Number of angular intervals, or zero for automatic sampling.
 * @param lensing_amplitude Nonnegative potential power multiplier A_L.
 * @param lqc LQC output indexed from zero through @p output_lmax.
 * @param gr Separate GR output indexed from zero through @p output_lmax.
 * @param run Worker, sampling, refinement and optional cross-spectrum settings.
 * @return Nonzero when valid, zero otherwise.
 */
static int valid_lensing_band(const cmb_cosmology_t* cosmology, int input_lmax, int output_lmax, size_t angular_steps,
                              real_t lensing_amplitude, cmb_point_t* lqc, cmb_point_t* gr, camb_scalar_run_t run) {
  if (!cosmology || !lqc || !gr || lqc == gr || output_lmax < 2 || input_lmax < output_lmax ||
      (input_lmax == output_lmax && lensing_amplitude != 0.) || input_lmax > ANGULAR_GRID_MAX_ELL ||
      !(cosmology->temperature > 0.) || !(lensing_amplitude >= 0.) || !real_isfinite(lensing_amplitude))
    return 0;
  size_t minimum_angular_steps = (size_t)input_lmax * ANGULAR_GRID_MIN_STEP_FACTOR;
  if (angular_steps && (angular_steps < minimum_angular_steps || angular_steps > ANGULAR_GRID_MAX_STEPS)) return 0;
  const int curved = camb_lensing_curved(run.lensing_method);
  if (!camb_lensing_margin(run.lensing_method) || (!curved && run.lens_template) ||
      (curved && run.accurate_bb && !run.sampled_lensing))
    return 0;
  if ((run.sampled_lensing || !curved) &&
      (angular_steps || !(cosmology->accuracy >= CAMB_MIN_BOOST && cosmology->accuracy <= CAMB_MAX_BOOST)))
    return 0;
  return real_isfinite(cosmology->temperature);
}

int camb_scalar_remap(const cmb_cosmology_t* cosmology, const angular_result_t* spectra,
                      const camb_lensing_power_t* lensing, int input_lmax, int output_lmax, size_t angular_steps,
                      real_t lensing_amplitude, cmb_point_t* lqc, cmb_point_t* gr, camb_scalar_run_t run) {
  camb_lensing_cross_t* cross = run.cross;
  angular_power_t *unlensed = NULL, *remapped = NULL;
  real_t* phi = NULL;
  int rc = 1;
  if (!spectra || (!lensing && lensing_amplitude > 0.) ||
      !valid_lensing_band(cosmology, input_lmax, output_lmax, angular_steps, lensing_amplitude, lqc, gr, run))
    return 1;
  real_t scale = equation_cmb_microkelvin(cosmology->temperature);
  scale *= scale;
  if (!real_isfinite(scale)) return 1;
  int apply_lensing = lensing_amplitude > 0.;
  size_t count = (size_t)(apply_lensing ? input_lmax : output_lmax) - 1;
  if (apply_lensing || run.gradients) {
    unlensed = calloc(count + 2, sizeof *unlensed);
    phi = calloc(count + 2, sizeof *phi);
    if (!unlensed || !phi) goto out_free;
  }
  if (apply_lensing) remapped = malloc(((size_t)output_lmax + 1) * sizeof *remapped);
  if ((apply_lensing && !remapped) ||
      remap_model(spectra, lensing, input_lmax, output_lmax, angular_steps, scale, lensing_amplitude, 0, run,
                  cosmology->accuracy, unlensed, phi, remapped, lqc))
    goto out_free;
  /* The power-law CLI feeds identical primary spectra to the pair. */
  int identical = 1;
  for (size_t j = 0; j < count; ++j) {
    const angular_power_t a = spectra[j].lqc_cl, b = spectra[j].gr_cl;
    if (a.tt != b.tt || a.ee != b.ee || a.te != b.te ||
        (apply_lensing && lensing[j].lqc_phi_phi != lensing[j].gr_phi_phi)) {
      identical = 0;
      break;
    }
  }
  if (identical) {
    memcpy(gr, lqc, ((size_t)output_lmax + 1) * sizeof *gr);
    if (run.gradients)
      for (int ell = 0; ell <= output_lmax; ++ell) run.gradients[ell].gr = run.gradients[ell].lqc;
  } else if (remap_model(spectra, lensing, input_lmax, output_lmax, angular_steps, scale, lensing_amplitude, 1, run,
                         cosmology->accuracy, unlensed, phi, remapped, gr))
    goto out_free;
  if (cross) {
    real_t unit = real_sqrt(scale) * real_sqrt(lensing_amplitude);
    for (int l = 0; l <= output_lmax; ++l) {
      camb_lensing_cross_t raw = apply_lensing && l >= 2 ? lensing[l - 2].cross : (camb_lensing_cross_t){0};
      cross[l] =
          (camb_lensing_cross_t){unit * raw.lqc_phi_t, unit * raw.lqc_phi_e, unit * raw.gr_phi_t, unit * raw.gr_phi_e};
      if (!real_isfinite(cross[l].lqc_phi_t) || !real_isfinite(cross[l].lqc_phi_e) ||
          !real_isfinite(cross[l].gr_phi_t) || !real_isfinite(cross[l].gr_phi_e))
        goto out_free;
    }
  }
  rc = 0;
out_free:
  free(phi);
  free(remapped);
  free(unlensed);
  return rc;
}

/** Check the nested sequence of odd grid sizes and its reporting callback.
 * @param sweep Proposed refinement schedule.
 * @param count Number of samples on the final grid.
 * @return Nonzero when valid, zero otherwise.
 */
static int valid_refinement(const camb_scalar_refinement_t* sweep, size_t count) {
  if (!sweep->coarse || !sweep->count || !sweep->visit || count < 3 || !(count % 2) || count > ANGULAR_GRID_MAX_NODES)
    return 0;
  for (size_t j = sweep->count; j-- > 0;) {
    size_t n = sweep->coarse[j];
    if (n < 3 || !(n % 2) || n >= count || (count - 1) % (n - 1)) return 0;
    count = n;
  }
  return 1;
}

int camb_scalar_lensed_parallel(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                                const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                                real_t step_scale, size_t angular_steps, real_t lensing_amplitude, const size_t* epochs,
                                size_t epoch_count, camb_halofit_version_t version, camb_hmcode_feedback_t feedback,
                                const camb_external_nonlinear_t* external,
                                const camb_scalar_initial_condition_t* condition, cmb_point_t* lqc, cmb_point_t* gr,
                                camb_scalar_run_t run) {
  if (!valid_lensing_band(cosmology, input_lmax, output_lmax, angular_steps, lensing_amplitude, lqc, gr, run)) return 1;
  const camb_scalar_refinement_t* sweep = run.refinement;
  if (sweep && (!history || history->spatial_curvature || !k || !power || epochs || external ||
                (run.matter_k_count && run.matter_k_count != k_count) || !valid_refinement(sweep, k_count)))
    return 1;
  struct scalar_columns columns = {0};
  size_t levels = sweep ? sweep->count : 0;
  real_t* subset = NULL;
  transfer_power_t* powers = NULL;
  int apply_lensing = lensing_amplitude > 0.;
  size_t count = (size_t)(apply_lensing ? input_lmax : output_lmax) - 1;
  int *ells = malloc(count * sizeof *ells), rc = 1;
  angular_result_t* spectra = malloc(count * sizeof *spectra);
  camb_lensing_power_t* lensing = NULL;
  if (apply_lensing || epochs) lensing = malloc(count * sizeof *lensing);
  if (!ells || !spectra || ((apply_lensing || epochs) && !lensing)) goto out_free;
  for (size_t i = 0; i < count; ++i) ells[i] = (int)i + 2;
  if (sweep) {
    size_t largest = sweep->coarse[levels - 1];
    subset = malloc(largest * sizeof *subset);
    powers = malloc(largest * sizeof *powers);
    columns.nodes = calloc(count * k_count, sizeof *columns.nodes);
    if (apply_lensing) columns.lens = calloc(count * k_count, sizeof *columns.lens);
    if (!subset || !powers || !columns.nodes || (apply_lensing && !columns.lens)) goto out_free;
    run.matter_k_count = 0;
    run.refinement = NULL;
  }
  for (size_t j = 0; j <= levels; ++j) {
    size_t n = j < levels ? sweep->coarse[j] : k_count;
    if (j < levels) {
      size_t stride = (k_count - 1) / (n - 1);
      for (size_t i = 0; i < n; ++i) {
        subset[i] = k[i * stride];
        powers[i] = power[i * stride];
      }
    }
    if (scalar_spectra_model(cosmology, history, ells, count, j < levels ? subset : k, j < levels ? powers : power, n,
                             step_scale, epochs, epoch_count, version, feedback, external, condition, spectra, lensing,
                             run, sweep ? &columns : NULL) ||
        camb_scalar_remap(cosmology, spectra, lensing, input_lmax, output_lmax, angular_steps, lensing_amplitude, lqc,
                          gr, run) ||
        (j < levels && sweep->visit(sweep->context, n)))
      goto out_free;
  }
  rc = 0;
out_free:
  free(columns.nodes);
  free(columns.lens);
  free(subset);
  free(powers);
  free(lensing);
  free(spectra);
  free(ells);
  return rc;
}

int camb_scalar_lensed_halofit(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                               const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                               real_t step_scale, size_t angular_steps, const size_t* epochs, size_t epoch_count,
                               camb_halofit_version_t version, cmb_point_t* lqc, cmb_point_t* gr) {
  return camb_scalar_lensed_initial(cosmology, history, k, power, k_count, input_lmax, output_lmax, step_scale,
                                    angular_steps, 1., epochs, epoch_count, version, (camb_hmcode_feedback_t){0}, NULL,
                                    NULL, lqc, gr);
}

int camb_scalar_lensed_external(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                                const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                                real_t step_scale, size_t angular_steps, const size_t* epochs, size_t epoch_count,
                                const camb_external_nonlinear_t* external, cmb_point_t* lqc, cmb_point_t* gr) {
  if (!external || !epochs) return 1;
  return camb_scalar_lensed_initial(cosmology, history, k, power, k_count, input_lmax, output_lmax, step_scale,
                                    angular_steps, 1., epochs, epoch_count, 0, (camb_hmcode_feedback_t){0}, external,
                                    NULL, lqc, gr);
}

int camb_scalar_lensed(const cmb_cosmology_t* cosmology, const cmb_history_t* history, const real_t* k,
                       const transfer_power_t* power, size_t k_count, int input_lmax, int output_lmax,
                       real_t step_scale, size_t angular_steps, cmb_point_t* lqc, cmb_point_t* gr) {
  return camb_scalar_lensed_halofit(cosmology, history, k, power, k_count, input_lmax, output_lmax, step_scale,
                                    angular_steps, NULL, 0, 0, lqc, gr);
}
