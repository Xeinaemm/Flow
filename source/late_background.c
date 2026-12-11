#include <camb/camb_spline.h>
#include <equations.h>
#include <helpers/real.h>
#include <late_model.h>
#include <stdlib.h>
#include <string.h>

struct cosmomc_angle_context {
  const late_cosmology_t* cosmology;
  real_t omk, w0, wa;
  camb_neutrino_settings_t settings;
  const camb_dark_energy_options_t* dark_energy;
};

static int between(real_t x, real_t lo, real_t hi) { return real_isfinite(x) && x >= lo && x <= hi; }

/* Match the density used by CAMB's Friedmann equation to that used for
 * each species in the perturbation hierarchy. y = a*m/T_nu0. */
void late_neutrino_thermal(const late_model_t* m, real_t y, real_t* rho, real_t* p) {
  camb_neutrino_thermal_t gas;
  if (camb_neutrino_thermal(m->thermal, y, &gas)) {
    *rho = *p = NAN;
    return;
  }
  *rho = gas.density;
  *p = gas.pressure;
}

static void massive(const late_model_t* m, real_t a, real_t* r, real_t* p) {
  *r = 0.;
  *p = 0.;
  for (unsigned i = 0; i < m->neutrinos.count; ++i) {
    real_t density, pressure;
    late_neutrino_thermal(m, a * m->mass_ratio[i], &density, &pressure);
    *r += m->relativistic_density[i] * density;
    *p += m->relativistic_density[i] * pressure;
  }
}

/* CAMB converts sum_mnu to a present-day energy density assuming cold
 * particles. Invert the thermal integral to include their kinetic energy
 * without adding it to that specified density a second time. */
static real_t thermal_mass_ratio(const late_model_t* m, real_t cold_ratio, real_t target) {
  real_t lo = 0., hi = cold_ratio;
  for (int i = 0; i < data.camb_neutrino.mass_bisection_iterations; ++i) {
    real_t mid = .5 * (lo + hi), rho, pressure;
    late_neutrino_thermal(m, mid, &rho, &pressure);
    if (rho < target)
      lo = mid;
    else
      hi = mid;
  }
  return .5 * (lo + hi);
}

static void initialize_masses(late_model_t* m, real_t one_species) {
  const real_t i2 = data.cosmology.neutrino_number_integral_i2;
  const real_t i3 = data.camb_neutrino.fermi_dirac_integral;
  const real_t temperature = m->s.neutrino_temperature_ev;
  int resolved = 0;
  for (unsigned i = 0; i < m->neutrinos.count; ++i) {
    const camb_neutrino_group_t* group = &m->neutrinos.group[i];
    real_t cold = group->density_mass_ev / (temperature * group->degeneracy);
    real_t target = cold * i2 / i3;
    m->relativistic_density[i] = one_species * group->degeneracy;
    m->s.omega_nu_massive_today += m->relativistic_density[i] * target;
    if (target > data.camb_neutrino.minimum_massive_density_ratio) {
      m->mass_ratio[i] = thermal_mass_ratio(m, cold, target);
      resolved = 1;
    } else {
      m->mass_ratio[i] = data.camb_neutrino.minimum_mass_ratio;
    }
  }
  /* CAMB removes the massive hierarchy only if every state is light. */
  if (!resolved) {
    m->neutrinos = (camb_neutrino_partition_t){.massless_neff = m->c.neff};
    m->s.omega_nu_massive_today = 0.;
    return;
  }
  m->s.omega_nu_massless = one_species * m->neutrinos.massless_neff;
  const camb_neutrino_group_t* first = &m->neutrinos.group[0];
  m->s.neutrino_temperature_ev *= equation_neutrino_heating(first->degeneracy, first->species);
}

int late_model_init_curved(const late_cosmology_t* c, size_t size, real_t omk, real_t w0, real_t wa, late_model_t* m) {
  return late_model_init_neutrinos(c, size, omk, w0, wa, (camb_neutrino_settings_t){0}, NULL, m);
}

/* a^4 times (H/100)^2 with dark energy left out. */
static real_t other_scaled(const void* context, real_t a) {
  const late_model_t* m = context;
  real_t nu, pressure;
  massive(m, a, &nu, &pressure);
  return m->s.omega_gamma + m->s.omega_nu_massless + nu + m->omega_m * a + m->omega_curvature * a * a;
}

static int init_densities(const late_cosmology_t* c, size_t size, real_t omk, camb_neutrino_settings_t settings,
                          late_model_t* m) {
  camb_neutrino_partition_t partition;
  if (!c || !m || size != sizeof *c || !real_isfinite(omk) ||
      camb_neutrino_partition(settings, c->sum_mnu, c->neff, &partition) ||
      !between(c->hubble, data.late_grid.min_hubble, data.late_grid.max_hubble) ||
      !between(c->omega_b, 0., data.late_grid.max_density) || !between(c->omega_c, 0., data.late_grid.max_density) ||
      !between(c->temperature, data.late_grid.min_temperature, data.late_grid.max_temperature))
    return 1;
  memset(m, 0, sizeof *m);
  m->c = *c;
  m->omega_m = c->omega_b + c->omega_c;
  real_t fnu = equation_neutrino_photon_density_ratio();
  m->s.omega_gamma = equation_omega_photon(c->temperature);
  m->s.neutrino_temperature_ev = equation_neutrino_temperature_ev(c->temperature);
  m->s.omega_nu_massless = m->s.omega_gamma * fnu * c->neff;
  m->s.hydrogen_density_factor_m3 = equation_critical_density100_si() * c->omega_b / data.atomic.hydrogen_atom_mass_kg;
  m->neutrinos = partition;
  if (partition.count) {
    m->thermal = camb_neutrino_background_shared();
    if (!m->thermal) return 1;
    initialize_masses(m, m->s.omega_gamma * fnu);
  }
  real_t h = equation_reduced_hubble(c->hubble),
         used = m->s.omega_gamma + m->s.omega_nu_massless + m->s.omega_nu_massive_today + m->omega_m;
  m->omega_curvature = h * h * omk;
  m->s.omega_lambda = h * h - used - m->omega_curvature;
  if (!real_isfinite(m->s.omega_lambda)) return 1;
  if (omk == 0. && m->s.omega_lambda < 0.) {
    if (m->s.omega_lambda < -data.late_grid.lambda_flatness_eps_margin * REAL_EPSILON * h * h) return 1;
    m->s.omega_lambda = 0.;
  }
  return 0;
}

int late_model_init_resolved(const late_cosmology_t* c, size_t size, real_t omk, camb_neutrino_settings_t settings,
                             const camb_dark_energy_t* resolved, late_model_t* m) {
  if (!resolved || init_densities(c, size, omk, settings, m)) return 1;
  m->dark_energy = *resolved;
  return 0;
}

int late_model_init_neutrinos(const late_cosmology_t* c, size_t size, real_t omk, real_t w0, real_t wa,
                              camb_neutrino_settings_t settings, const camb_dark_energy_options_t* dark_energy,
                              late_model_t* m) {
  if (init_densities(c, size, omk, settings, m)) return 1;
  camb_dark_energy_background_t bg = {
      .omega_de = m->s.omega_lambda, .omega_gamma = m->s.omega_gamma, .other_scaled = other_scaled, .context = m};
  return camb_dark_energy_init(dark_energy, w0, wa, &bg, &m->dark_energy);
}

int late_model_init(const late_cosmology_t* c, size_t size, late_model_t* m) {
  return late_model_init_curved(c, size, 0., -1., 0., m);
}

/** Return a^4 times the dark-energy density in critical-density units. */
static real_t scaled_dark_energy(const late_model_t* model, real_t a) {
  if (model->dark_energy.kind == CAMB_DE_LAMBDA) return model->s.omega_lambda * (a * a) * (a * a);
  if (model->s.omega_lambda == 0. || a == 0.) return 0.;
  return model->s.omega_lambda * camb_dark_energy_density(&model->dark_energy, a);
}

/* Q=a^4(H/100)^2, with no division by tiny scale factors. */
static real_t Q(const late_model_t* m, real_t a, real_t* nu, real_t* pnu) {
  real_t r, p;
  massive(m, a, &r, &p);
  *nu = r + m->s.omega_nu_massless;
  *pnu = p + m->s.omega_nu_massless / 3.;
  return m->s.omega_gamma + *nu + m->omega_m * a + m->omega_curvature * a * a + scaled_dark_energy(m, a);
}
real_t late_hubble_s(const late_model_t* model, real_t a) {
  real_t r, p;
  real_t hubble = data.units.hubble_100_km_s_mpc * real_sqrt(Q(model, a, &r, &p)) / (a * a);

  return equation_hubble_per_second(hubble);
}

static real_t sound(const late_model_t* m, real_t a) {
  return equation_photon_baryon_sound_speed(equation_baryon_loading(m->c.omega_b, m->s.omega_gamma, a));
}

real_t late_deta_da(const late_model_t* m, real_t a) {
  real_t r, p;
  return (data.late.light_km_s / data.units.hubble_100_km_s_mpc) / real_sqrt(Q(m, a, &r, &p));
}

int late_axis_invalid(const real_t* a, size_t n) {
  if (!a || n < 2 || n > LATE_BG_MAX_NODES || a[n - 1] != 1.) return 1;
  for (size_t i = 0; i < n; ++i)
    if (!between(a[i], data.late_grid.minimum_scale_factor, 1.) || (i && a[i] <= a[i - 1])) return 1;
  return 0;
}

/* A single Gauss rule must not straddle the seams of CAMB's low-mass
 * expansion, tabulated Hermite pieces and nonrelativistic expansion.
 * Otherwise the integrated age depends on the caller's output spacing. */
static real_t thermal_cell_end(const late_model_t* model, real_t lo, real_t end) {
  const real_t light = data.camb_numerical.neutrino_mass_series_transition;
  const real_t first = data.camb_neutrino.relativistic_series_limit;
  const real_t last = data.camb_neutrino.nonrelativistic_series_limit;
  const real_t origin = data.camb_neutrino.thermal_grid_min;
  const real_t step = data.camb_neutrino.thermal_grid_step;
  for (unsigned group = 0; group < model->neutrinos.count; ++group) {
    real_t mass = model->mass_ratio[group];
    if (!(mass > 0.) || end * mass <= light || lo * mass >= last) continue;
    real_t boundary;
    if (lo < light / mass) {
      boundary = light / mass;
    } else if (lo < first / mass) {
      boundary = first / mass;
    } else {
      real_t index = real_floor((lo * mass - origin) / step) + 1.;
      boundary = (origin + index * step) / mass;
      /* A boundary converted back to a*m may round down one ulp. */
      if (boundary <= lo) boundary = (origin + (index + 1.) * step) / mass;
      boundary = real_fmin(boundary, last / mass);
    }
    if (boundary > lo && boundary < end) end = boundary;
  }
  return end;
}

/* Integrate eta, ct and sound horizon from zero. Subdivide broad cells
 * deterministically in scale factor to resolve radiation/matter transitions. */
static void integrate_background(const late_model_t* m, real_t lo, real_t hi, real_t baryon_loading, real_t v[3]) {
  while (lo < hi) {
    real_t end = lo == 0. ? real_fmin(hi, data.late_grid.minimum_scale_factor)
                          : real_fmin(hi, lo * data.late_grid.maximum_cell_ratio);
    if (end <= lo) end = hi;
    end = thermal_cell_end(m, lo, end);
    real_t mid = .5 * (lo + end), half = .5 * (end - lo);
    for (size_t j = 0; j < GAUSS_HALF_NODES; ++j)
      for (int sign = -1; sign <= 1; sign += 2) {
        real_t a = mid + sign * half * data.quadrature.gauss_nodes[j],
               d = half * data.quadrature.gauss_weights[j] * late_deta_da(m, a);
        v[0] += d;
        v[1] += a * d;
        v[2] += d * equation_photon_baryon_sound_speed(baryon_loading * a);
      }
    lo = end;
  }
}

/** Convert radial separation to the physical transverse distance at a. */
static real_t angular_distance(real_t hubble, real_t omk, real_t a, real_t chi) {
  real_t curvature = equation_spatial_curvature(hubble, omk);
  return a * equation_transverse_distance(curvature, chi);
}

static void interval(const late_model_t* m, real_t lo, real_t hi, real_t v[3]) {
  real_t loading = equation_baryon_loading(m->c.omega_b, m->s.omega_gamma, 1.);
  integrate_background(m, lo, hi, loading, v);
}

/** CAMBdata.sound_horizon omits the very first 1e-9 in scale factor.
 * Keep the conformal age and proper time measured from the big bang. */
static void camb_epoch_integrals(const late_model_t* model, real_t a, real_t result[3]) {
  const real_t sound_start_a = REAL_C(1.e-9);
  interval(model, 0., real_fmin(sound_start_a, a), result);
  result[2] = 0.;
  if (a > sound_start_a) interval(model, sound_start_a, a, result);
}

/** Convert light travel distance in Mpc to physical time in Gyr. */
static real_t physical_time_gyr(real_t light_distance) {
  return light_distance * data.units.megaparsec_km / (data.late.light_km_s * data.late.seconds_per_gyr);
}

int camb_cosmomc_theta(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, real_t* theta) {
  late_model_t model;
  return late_model_init_curved(cosmology, sizeof *cosmology, omk, w0, wa, &model) ||
         late_model_cosmomc_theta(&model, omk, theta);
}

int late_model_cosmomc_theta(const late_model_t* model, real_t omk, real_t* theta) {
  real_t horizon[3] = {0.}, radial[3] = {0.};
  const real_t approximate_baryon_loading = 3.e4;
  const real_t sound_integral_start = REAL_C(1.e-8);

  if (!theta || !model || !(model->c.omega_b > 0.)) return 1;
  /* Hu–Sugiyama decoupling fit used by CAMB 1.6.6 CosmomcTheta. */
  real_t baryons = model->c.omega_b;
  real_t matter = model->omega_m + model->s.omega_nu_massive_today;
  real_t z = equation_decoupling_redshift(baryons, matter);
  real_t a = equation_scale_factor(z);
  if (!(a > sound_integral_start && a <= 1.)) return 1;
  integrate_background(model, sound_integral_start, a, approximate_baryon_loading * baryons, horizon);
  interval(model, a, 1., radial);
  real_t distance = angular_distance(model->c.hubble, omk, 1., radial[0]);
  if (!(distance > 0.) || !real_isfinite(distance) || !(horizon[2] > 0.) || !real_isfinite(horizon[2])) return 1;
  *theta = horizon[2] / distance;
  return 0;
}

int camb_hubble_from_angle(int (*evaluate)(const void*, real_t, real_t*), const void* context, real_t theta,
                           real_t* hubble) {
  const real_t hubble_tolerance = REAL_C(1.e-7);
  const real_t angle_tolerance = REAL_C(1.e-13);
  const real_t minimum_hubble = 10., maximum_hubble = 100.;
  real_t lower = minimum_hubble, upper = maximum_hubble, low_theta, high_theta;

  if (!hubble || !(theta > 0.) || !real_isfinite(theta)) return 1;
  if (evaluate(context, upper, &high_theta)) return 1;
  if (evaluate(context, lower, &low_theta)) {
    /* Locate the first permitted expansion model within the same bracket. */
    real_t invalid = lower;
    lower = upper;
    low_theta = high_theta;
    while (lower - invalid > hubble_tolerance) {
      real_t midpoint = .5 * (invalid + lower);
      real_t angle;

      if (evaluate(context, midpoint, &angle)) {
        invalid = midpoint;
      } else {
        lower = midpoint;
        low_theta = angle;
        if (theta >= real_fmin(low_theta, high_theta) && theta <= real_fmax(low_theta, high_theta)) break;
      }
    }
  }
  if (theta < real_fmin(low_theta, high_theta) || theta > real_fmax(low_theta, high_theta)) return 1;
  int increasing = high_theta > low_theta;
  for (size_t step = 0; upper - lower > hubble_tolerance; ++step) {
    real_t midpoint = .5 * (lower + upper);
    real_t angle;

    /* Alternate interpolation with bisection to guarantee contraction. */
    if (step % 2 == 0 && high_theta != low_theta)
      midpoint = lower + (upper - lower) * ((theta - low_theta) / (high_theta - low_theta));
    if (evaluate(context, midpoint, &angle)) return 1;
    if (real_fabs(angle - theta) <= angle_tolerance) {
      *hubble = midpoint;
      return 0;
    }
    if ((angle < theta) == increasing) {
      lower = midpoint;
      low_theta = angle;
    } else {
      upper = midpoint;
      high_theta = angle;
    }
  }
  *hubble = .5 * (lower + upper);
  return 0;
}

/** Evaluate the fitting-formula angle at trial H0. */
static int cosmomc_angle_at_hubble(const void* context, real_t hubble, real_t* angle) {
  const struct cosmomc_angle_context* params = context;
  late_cosmology_t trial = *params->cosmology;

  trial.hubble = hubble;
  late_model_t model;
  if (late_model_init_neutrinos(&trial, sizeof trial, params->omk, params->w0, params->wa, params->settings,
                                params->dark_energy, &model))
    return 1;
  int rc = late_model_cosmomc_theta(&model, params->omk, angle);
  camb_dark_energy_release(&model.dark_energy);
  return rc;
}

int camb_hubble_from_cosmomc_theta(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, real_t theta,
                                   real_t* hubble) {
  return late_hubble_from_cosmomc_theta(cosmology, omk, w0, wa, (camb_neutrino_settings_t){0}, NULL, theta, hubble);
}

int late_hubble_from_cosmomc_theta(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa,
                                   camb_neutrino_settings_t settings, const camb_dark_energy_options_t* dark_energy,
                                   real_t theta, real_t* hubble) {
  if (!cosmology) return 1;
  const struct cosmomc_angle_context context = {cosmology, omk, w0, wa, settings, dark_energy};

  return camb_hubble_from_angle(cosmomc_angle_at_hubble, &context, theta, hubble);
}

int camb_background_interval(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, real_t observer_z,
                             real_t source_z, camb_background_interval_t* out) {
  const real_t minimum_separation_z = REAL_C(1e-4);
  late_model_t model;
  real_t integrals[3] = {0.};

  if (!out || !real_isfinite(observer_z) || !real_isfinite(source_z) || observer_z < 0. || source_z < 0. ||
      late_model_init_curved(cosmology, sizeof *cosmology, omk, w0, wa, &model))
    return 1;
  real_t observer_a = equation_scale_factor(observer_z);
  real_t source_a = equation_scale_factor(source_z);
  if (real_fmin(observer_a, source_a) < data.late_grid.minimum_scale_factor) return 1;
  real_t sign = observer_a >= source_a ? 1. : -1.;
  interval(&model, real_fmin(source_a, observer_a), real_fmax(source_a, observer_a), integrals);
  camb_background_interval_t result = {
      .conformal_time_mpc = sign * integrals[0],
      .elapsed_gyr = sign * physical_time_gyr(integrals[1]),
      .angular_diameter_mpc = source_z >= observer_z + minimum_separation_z
                                  ? angular_distance(cosmology->hubble, omk, source_a, integrals[0])
                                  : 0.,
  };
  if (!real_isfinite(result.conformal_time_mpc) || !real_isfinite(result.elapsed_gyr) ||
      !real_isfinite(result.angular_diameter_mpc))
    return 1;
  *out = result;
  return 0;
}

int camb_angular_diameter_distance_between(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa,
                                           real_t observer_z, real_t source_z, real_t* distance) {
  camb_background_interval_t result;
  if (!distance || camb_background_interval(cosmology, omk, w0, wa, observer_z, source_z, &result)) return 1;
  *distance = result.angular_diameter_mpc;
  return 0;
}

int camb_background_distances(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, real_t z,
                              camb_background_distances_t* out) {
  late_model_t model;
  return late_model_init_curved(cosmology, sizeof *cosmology, omk, w0, wa, &model) ||
         late_model_distances(&model, omk, z, out);
}

int late_model_distances(const late_model_t* model, real_t omk, real_t z, camb_background_distances_t* out) {
  real_t integrals[3] = {0.};

  if (!out || !real_isfinite(z) || z < 0. || !model) return 1;
  real_t a = equation_scale_factor(z);
  if (a < data.late_grid.minimum_scale_factor) return 1;
  interval(model, a, 1., integrals);
  real_t conformal[3] = {0.};
  camb_epoch_integrals(model, a, conformal);
  real_t hubble_distance = a * a * late_deta_da(model, a);
  real_t transverse = angular_distance(model->c.hubble, omk, 1., integrals[0]);
  camb_background_distances_t result = {
      .hubble_km_s_mpc = data.late.light_km_s / hubble_distance,
      .radial_mpc = integrals[0],
      .transverse_mpc = transverse,
      .angular_diameter_mpc = a * transverse,
      .luminosity_mpc = transverse / a,
      .bao_volume_mpc = real_cbrt(z * hubble_distance * transverse * transverse),
      .conformal_time_mpc = conformal[0],
      .age_gyr = physical_time_gyr(conformal[1]),
      .sound_horizon_mpc = conformal[2],
  };
  if (!(result.hubble_km_s_mpc > 0.) || !real_isfinite(result.hubble_km_s_mpc) || !real_isfinite(result.radial_mpc) ||
      !real_isfinite(result.luminosity_mpc) || !real_isfinite(result.bao_volume_mpc) ||
      !real_isfinite(result.conformal_time_mpc) || !real_isfinite(result.age_gyr) ||
      !real_isfinite(result.sound_horizon_mpc))
    return 1;
  *out = result;
  return 0;
}

int camb_redshift_at_conformal_time(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, real_t eta,
                                    real_t* redshift) {
  late_model_t model;
  real_t lower = data.late_grid.minimum_scale_factor, upper = 1.;
  real_t bounds[3] = {0.};

  if (!redshift || !real_isfinite(eta) || eta <= 0. ||
      late_model_init_curved(cosmology, sizeof *cosmology, omk, w0, wa, &model))
    return 1;
  interval(&model, 0., lower, bounds);
  real_t lower_eta = bounds[0];
  interval(&model, lower, upper, bounds);
  real_t upper_eta = bounds[0];
  if (!(eta >= lower_eta && eta <= upper_eta) || !real_isfinite(upper_eta)) return 1;
  for (;;) {
    if (eta == lower_eta) {
      upper = lower;
      break;
    }
    real_t midpoint = real_sqrt(lower * upper);
    if (eta == upper_eta || midpoint <= lower || midpoint >= upper) break;
    real_t partial[3] = {lower_eta, 0., 0.};
    interval(&model, lower, midpoint, partial);
    if (!real_isfinite(partial[0])) return 1;
    if (partial[0] < eta) {
      lower = midpoint;
      lower_eta = partial[0];
    } else {
      upper = midpoint;
      upper_eta = partial[0];
    }
  }
  *redshift = equation_redshift(upper);
  return 0;
}

int camb_matter_radiation_equality(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa,
                                   camb_matter_radiation_equality_t* out) {
  late_model_t model;
  return late_model_init_curved(cosmology, sizeof *cosmology, omk, w0, wa, &model) || late_model_equality(&model, out);
}

int late_model_equality(const late_model_t* model, camb_matter_radiation_equality_t* out) {
  real_t integrals[3] = {0.};

  if (!out || !model || !(model->omega_m > 0.)) return 1;
  /* CAMB counts all neutrino species at their relativistic densities. */
  real_t radiation = model->s.omega_gamma * (1. + model->c.neff * equation_neutrino_photon_density_ratio());
  real_t a = radiation / model->omega_m;
  if (!(a >= data.late_grid.minimum_scale_factor && a <= 1.)) return 1;
  camb_epoch_integrals(model, a, integrals);
  camb_matter_radiation_equality_t result = {
      .redshift = equation_redshift(a),
      .wavenumber_mpc_inv = REAL_C(1.) / (a * late_deta_da(model, a)),
      .conformal_time_mpc = integrals[0],
      .sound_horizon_mpc = integrals[2],
  };
  if (!(result.wavenumber_mpc_inv > 0.) || !real_isfinite(result.wavenumber_mpc_inv) ||
      !real_isfinite(result.conformal_time_mpc) || !real_isfinite(result.sound_horizon_mpc))
    return 1;
  *out = result;
  return 0;
}

/** Evaluate observables with the initialized expansion model. */
static int background(const late_cosmology_t* c, size_t size, const real_t* a, size_t n, late_summary_t* summary,
                      size_t summarysize, late_point_t* out, size_t outsize, real_t w0, real_t wa, real_t omk) {
  late_model_t m;
  if (!summary || summarysize != sizeof *summary || !out || outsize != sizeof *out ||
      late_model_init_curved(c, size, omk, w0, wa, &m))
    return 1;
  return late_model_background(&m, omk, a, n, summary, out);
}

int late_model_background(const late_model_t* m, real_t omk, const real_t* a, size_t n, late_summary_t* summary,
                          late_point_t* out) {
  if (!m || !summary || !out || late_axis_invalid(a, n)) return 1;
  real_t v[3] = {0., 0., 0.}, lo = 0.;
  for (size_t i = 0; i < n; ++i) {
    real_t x = a[i], a2 = x * x, a4 = a2 * a2, r, p,
           hub = data.units.hubble_100_km_s_mpc * real_sqrt(Q(m, x, &r, &p)) / a2;
    interval(m, lo, x, v);
    lo = x;
    out[i] = (late_point_t){x,
                            hub,
                            x * hub / data.late.light_km_s,
                            v[0],
                            v[1] * data.units.megaparsec_km / (data.late.light_km_s * data.late.seconds_per_gyr),
                            v[2],
                            0.,
                            0.,
                            m->s.omega_gamma / a4,
                            m->c.omega_b / (a2 * x),
                            m->c.omega_c / (a2 * x),
                            r / a4,
                            p / a4,
                            m->dark_energy.kind == CAMB_DE_LAMBDA ? m->s.omega_lambda : scaled_dark_energy(m, x) / a4,
                            sound(m, x)};
    if (!real_isfinite(hub) || !real_isfinite(v[0]) || !real_isfinite(v[1]) || !real_isfinite(v[2]) ||
        (i && (v[0] <= out[i - 1].eta || out[i].age_gyr <= out[i - 1].age_gyr || v[2] <= out[i - 1].sound_horizon)))
      return 1;
  }
  for (size_t i = 0; i < n; ++i) {
    out[i].chi = out[n - 1].eta - out[i].eta;
    out[i].angular_distance = angular_distance(m->c.hubble, omk, a[i], out[i].chi);
    if (!real_isfinite(out[i].angular_distance)) return 1;
  }
  *summary = m->s;
  return 0;
}

int late_background(const late_cosmology_t* c, size_t size, const real_t* a, size_t n, late_summary_t* summary,
                    size_t summarysize, late_point_t* out, size_t outsize) {
  return background(c, size, a, n, summary, summarysize, out, outsize, -1., 0., 0.);
}

int camb_late_background_cpl(const late_cosmology_t* cosmology, real_t w0, real_t wa, const real_t* a, size_t count,
                             late_summary_t* summary, late_point_t* out) {
  return background(cosmology, sizeof *cosmology, a, count, summary, sizeof *summary, out, sizeof *out, w0, wa, 0.);
}
int camb_late_background_curved(const late_cosmology_t* cosmology, real_t omk, real_t w0, real_t wa, const real_t* a,
                                size_t count, late_summary_t* summary, late_point_t* out) {
  return background(cosmology, sizeof *cosmology, a, count, summary, sizeof *summary, out, sizeof *out, w0, wa, omk);
}

/** Integrate opacity from today towards the past in conformal Mpc.
 * On a coarse user axis the spline need not resolve the positive integrand.
 * Fall back to the scale-factor quadrature in that case. */
static int spline_optical_depth(const late_point_t* background, size_t count, thermo_point_t* out) {
  real_t* dataset = malloc(3 * count * sizeof *dataset);
  if (!dataset) return 1;
  real_t *eta = dataset, *opacity = dataset + count, *second = opacity + count;
  int rc = 1;
  for (size_t i = 0; i < count; ++i) {
    if (background[i].a != out[i].a ||
        (i && real_log(out[i].a / out[i - 1].a) > data.late_grid.maximum_thermo_log_step))
      goto done;
    eta[i] = background[i].eta;
    opacity[i] = out[i].opacity_mpc_inv;
  }
  if (camb_natural_spline(eta, opacity, count, second)) goto done;
  real_t tau = 0.;
  for (size_t i = count; i-- > 0;) {
    if (i + 1 < count) {
      real_t step = equation_spline_integral(eta[i + 1] - eta[i], opacity[i], opacity[i + 1], second[i], second[i + 1]);
      if (!(step >= 0.) || !real_isfinite(tau + step)) goto done;
      tau += step;
    }
    out[i].tau = tau;
    out[i].transmission = equation_camb_transmission(tau);
    out[i].visibility_mpc_inv = opacity[i] * out[i].transmission;
  }
  rc = 0;
done:
  free(dataset);
  return rc;
}

int camb_late_thermodynamics_model(const late_model_t* model, real_t Y, const real_t* a, const real_t* xe,
                                   const real_t* tb, size_t n, const late_point_t* background, thermo_point_t* out) {
  if (!model || !out || !xe || !tb || late_axis_invalid(a, n) || !between(Y, 0., data.late_grid.max_helium_y)) return 1;
  late_model_t m = *model;
  real_t xmax = 1. + data.atomic.helium_nuclear_charge * helium_to_hydrogen_number_ratio(Y),
         n0 = m.s.hydrogen_density_factor_m3 * hydrogen_mass_fraction(Y), scale = equation_thomson_opacity_today(n0);
  for (size_t i = 0; i < n; ++i) {
    if (!between(xe[i], 0., xmax) || !real_isfinite(tb[i]) || tb[i] <= 0.) return 1;
    real_t x = a[i];
    out[i] = (thermo_point_t){x, xe[i], tb[i], n0 * xe[i] / (x * x * x), scale * xe[i] / (x * x), 0., 0., 0.};
  }
  real_t tau = 0.;
  if (background) {
    /* Integrate an optional fully ionized prefix analytically in xe, so
     * moving the initial time cannot change the later spline boundary. */
    size_t first = 0;
    while (first + 1 < n && a[first] < data.cmb_history.initial_recombination_a && xe[first] == xmax &&
           xe[first + 1] == xmax)
      ++first;
    if (first + 1 < n && !spline_optical_depth(background + first, n - first, out + first)) {
      if (!first) return 0;
      tau = out[first].tau;
      n = first + 1;
    }
  }
  for (size_t i = n; i-- > 0;) {
    if (i + 1 < n) {
      real_t l0 = real_log(a[i]), l1 = real_log(a[i + 1]), lo = l0;
      if (l1 <= l0) return 1;
      while (lo < l1) {
        real_t hi = real_fmin(l1, lo + data.late_grid.maximum_thermo_log_step);
        if (hi <= lo) hi = l1;
        real_t mid = .5 * (lo + hi), half = .5 * (hi - lo);
        for (size_t j = 0; j < GAUSS_HALF_NODES; ++j)
          for (int sign = -1; sign <= 1; sign += 2) {
            real_t l = mid + sign * half * data.quadrature.gauss_nodes[j], x = real_exp(l), w = (l - l0) / (l1 - l0),
                   e = (1. - w) * xe[i] + w * xe[i + 1];
            tau += half * data.quadrature.gauss_weights[j] * scale * e * late_deta_da(&m, x) / x;
          }
        lo = hi;
      }
    }
    out[i].tau = tau;
    out[i].transmission = background ? equation_camb_transmission(tau) : real_exp(-tau);
    out[i].visibility_mpc_inv = out[i].opacity_mpc_inv * out[i].transmission;
    if (!real_isfinite(tau) || tau < 0. || !real_isfinite(out[i].visibility_mpc_inv)) return 1;
  }
  return 0;
}

int late_thermodynamics(const late_cosmology_t* c, size_t size, real_t y, const real_t* a, const real_t* xe,
                        const real_t* tb, size_t count, thermo_point_t* out, size_t outsize) {
  late_model_t model;

  if (outsize != sizeof *out || late_model_init(c, size, &model)) return 1;
  return camb_late_thermodynamics_model(&model, y, a, xe, tb, count, NULL, out);
}

static real_t rel(real_t x, real_t y) { return real_fabs(x - y) / real_fabs(y); }

int late_check(real_t* err, real_t* terr, real_t* merr) {
  if (!err || !terr || !merr) return 1;
  *err = 0.;
  *terr = 0.;
  *merr = 0.;
  /* Exact radiation-only background and constant ionization in a
   * radiation+matter fixture (independent zero-opacity and endpoint
   * checks). */
  const real_t* a = data.self_check.late_a_grid;
  late_point_t p[4];
  late_summary_t s;
  late_cosmology_t c = {0., 0., 0., data.planck.temperature, 0., 0.};
  c.hubble = data.units.hubble_100_km_s_mpc * real_sqrt(equation_omega_photon(c.temperature));
  if (late_background(&c, sizeof c, a, 4, &s, sizeof s, p, sizeof *p)) return 1;
  for (size_t i = 0; i < 4; ++i) {
    real_t e = data.late.light_km_s / c.hubble * a[i],
           t = e * a[i] * .5 * data.units.megaparsec_km / (data.late.light_km_s * data.late.seconds_per_gyr);
    *err = real_fmax(*err, real_fmax(rel(p[i].eta, e), real_fmax(rel(p[i].age_gyr, t),
                                                                 rel(p[i].sound_horizon, e / data.math.sqrt_three))));
  }
  c.omega_b = data.planck.omega_b;
  c.omega_c = data.planck.omega_c;
  c.neff = data.planck.neutrino_number;
  real_t r = equation_omega_photon(c.temperature) * (1. + equation_neutrino_photon_density_ratio() * c.neff),
         m = c.omega_b + c.omega_c;
  c.hubble = data.units.hubble_100_km_s_mpc * real_sqrt(r + m);
  if (late_background(&c, sizeof c, a, 4, &s, sizeof s, p, sizeof *p)) return 1;
  for (size_t i = 0; i < 4; ++i) {
    real_t e =
        (data.late.light_km_s / data.units.hubble_100_km_s_mpc) * 2. * a[i] / (real_sqrt(r + m * a[i]) + real_sqrt(r));
    *err = real_fmax(*err, rel(p[i].eta, e));
  }
  real_t xe[4] = {0., 0., 0., 0.}, tb[4];
  for (size_t i = 0; i < 4; ++i) tb[i] = data.self_check.late_thermo_temp_k;
  thermo_point_t th[4];
  if (late_thermodynamics(&c, sizeof c, data.planck.helium_y, a, xe, tb, 4, th, sizeof *th)) return 1;
  for (size_t i = 0; i < 4; ++i)
    if (th[i].tau != 0. || th[i].visibility_mpc_inv != 0. || th[i].transmission != 1.) return 1;
  /* Fully ionized constant x_e: independent analytic primitive of
   * integral da/(a^2 sqrt(r+m a)) for radiation+matter. */
  for (size_t i = 0; i < 4; ++i) xe[i] = 1.;
  if (late_thermodynamics(&c, sizeof c, data.planck.helium_y, a, xe, tb, 4, th, sizeof *th)) return 1;
  /* Integral in u=1/a: sqrt(u)/(sqrt(r*u+m)), primitive
   * sqrt(u)*sqrt(r*u+m)/r - m*asinh(sqrt(r*u/m))/r^(3/2). */
  real_t factor = equation_critical_density100_si() * c.omega_b / data.atomic.hydrogen_atom_mass_kg *
                  hydrogen_mass_fraction(data.planck.helium_y) * data.late.thomson_area_m2 * data.units.megaparsec_km *
                  equation_light_speed_si() / data.units.hubble_100_km_s_mpc;
  real_t base = real_sqrt(r + m) / r - m * real_asinh(real_sqrt(r / m)) / (r * real_sqrt(r));
  for (size_t i = 0; i < 3; ++i) {
    real_t u = REAL_C(1.) / a[i],
           f = real_sqrt(u) * real_sqrt(r * u + m) / r - m * real_asinh(real_sqrt(r * u / m)) / (r * real_sqrt(r));
    *terr = real_fmax(*terr, rel(th[i].tau, factor * (f - base)));
  }
  if (*err > data.self_check.late_distance_tol || *terr > data.self_check.late_thermo_tol || th[3].tau != 0. ||
      th[3].transmission != 1.)
    return 1;
  /* The momentum integral approaches relativistic pressure rho/3 early
   * and becomes pressure-suppressed as the massive species cools. */
  c = (late_cosmology_t){data.planck.hubble,      data.planck.omega_b,         data.planck.omega_c,
                         data.planck.temperature, data.planck.neutrino_number, data.planck.neutrino_mass};
  const real_t ma[3] = {data.self_check.late_check_massive_early_a, data.planck.recombination_scale_factor, 1.};
  if (late_background(&c, sizeof c, ma, 3, &s, sizeof s, p, sizeof *p)) return 1;
  real_t early = p[0].p_nu / p[0].rho_nu;
  real_t mid = p[1].p_nu / p[1].rho_nu;
  real_t late = p[2].p_nu / p[2].rho_nu;
  *merr = real_fmax(rel(early, REAL_C(1.) / 3.), rel(p[2].hubble, c.hubble));
  return *merr > data.self_check.late_massive_tol || !(0. < late && late < mid && mid < early);
}
