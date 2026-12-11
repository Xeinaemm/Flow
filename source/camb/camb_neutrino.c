/* Port of CAMB 1.6.6 massive_neutrinos.f90, its uniform-grid spline helpers,
 * and the massive-neutrino stress integrals in equations.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_neutrino.h>
#include <camb/camb_spline.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <limits.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdlib.h>

const char* camb_neutrino_hierarchy_name(camb_neutrino_hierarchy_t hierarchy) {
  switch (hierarchy) {
    case CAMB_NU_DEGENERATE:
      return "degenerate";
    case CAMB_NU_NORMAL:
      return "normal";
    case CAMB_NU_INVERTED:
      return "inverted";
    case CAMB_NU_EXPLICIT:
      return "explicit";
    default:
      return NULL;
  }
}

/* Sum the mass of all species at their actual thermal temperatures.
 * A group's density_mass_ev already includes its multiplicity. */
static int partition_totals(const camb_neutrino_partition_t* p, real_t* sum_ev, real_t* neff) {
  unsigned species = 0;
  if (!p || p->count > CAMB_MAX_NU_STATES || !(p->massless_neff >= 0.)) return 1;
  real_t sum = 0., eff = p->massless_neff;
  for (unsigned j = 0; j < p->count; ++j) {
    const camb_neutrino_group_t* group = &p->group[j];
    if (!group->species || group->species > UINT_MAX - species || !(group->degeneracy > 0.) ||
        !(group->density_mass_ev > 0.))
      return 1;
    species += group->species;
    eff += group->degeneracy;
    real_t heat = equation_neutrino_heating(group->degeneracy, group->species);
    sum += group->density_mass_ev / (heat * heat * heat);
  }
  if (species != p->species || !(eff <= data.late_grid.max_neff) || !(sum <= data.late_grid.max_sum_mnu) ||
      (p->count && (!(sum > 0.) || eff < data.late_grid.min_massive_neff)))
    return 1;
  *sum_ev = sum;
  *neff = eff;
  return 0;
}

int camb_neutrino_from_density(const camb_neutrino_density_t* d, real_t temperature, camb_neutrino_partition_t* out,
                               real_t* sum_ev, real_t* neff) {
  if (!d || !out || !sum_ev || !neff || sum_ev == neff || d->count > CAMB_MAX_NU_STATES || !(d->massless >= 0.) ||
      !(d->massless <= data.late_grid.max_neff) || !(d->omega_nu >= 0.) || !real_isfinite(d->omega_nu) ||
      !(temperature >= data.late_grid.min_temperature && temperature <= data.late_grid.max_temperature))
    return 1;
  camb_neutrino_partition_t p = {.massless_neff = d->massless};
  const int massive = d->omega_nu >= data.camb_neutrino.density_cutoff;
  real_t fractions = 0.;
  for (unsigned j = 0; j < d->count; ++j) {
    unsigned n = d->group[j].species;
    real_t weight = d->share_delta_neff ? n : d->group[j].degeneracy;
    if (!n || n > UINT_MAX - p.species || !(weight > 0.)) return 1;
    if (!massive) {
      p.massless_neff += weight;
      continue;
    }
    const real_t fraction = d->group[j].fraction;
    if (!(fraction > 0.)) return 1;
    fractions += fraction;
    p.species += n;
    p.group[p.count++] =
        (camb_neutrino_group_t){n, weight, equation_neutrino_density_mass_ev(temperature, d->omega_nu * fraction)};
  }
  if (massive && real_fabs(fractions - 1.) > data.camb_neutrino.mass_fraction_tolerance) return 1;

  /* In the shared model the fractional massless species heats every state,
   * including massive ones. Preserve the total relativistic energy density. */
  if (p.count && d->share_delta_neff) {
    real_t massless = real_floor(d->massless + data.camb_neutrino.species_rounding);
    real_t weight = (d->massless + p.species) / (massless + p.species);
    p.massless_neff = massless * weight;
    for (unsigned j = 0; j < p.count; ++j) p.group[j].degeneracy = p.group[j].species * weight;
  }
  if (partition_totals(&p, sum_ev, neff)) return 1;
  *out = p;
  return 0;
}

/* CAMBparams_SetNeutrinoHierarchy groups the first two states using twice
 * m1. The second mass is distinct in the equation for the total. Bracket
 * the monotone mass sum to avoid dividing by m3 at the inverted limit. */
static real_t first_mass(real_t sum_ev, real_t splitting) {
  real_t low = splitting < 0. ? real_sqrt(-splitting) : 0.;
  real_t high = sum_ev;
  for (int i = 0; i < data.camb_neutrino.mass_bisection_iterations; ++i) {
    real_t mid = .5 * (low + high);
    if (equation_neutrino_mass_sum(mid, splitting) < sum_ev)
      low = mid;
    else
      high = mid;
  }
  return .5 * (low + high);
}

int camb_neutrino_partition(camb_neutrino_settings_t settings, real_t sum_ev, real_t neff,
                            camb_neutrino_partition_t* out) {
  const real_t standard = data.cosmology.standard_neutrino_neff;
  const real_t sterile = settings.sterile_mass_ev;
  const int degenerate = settings.hierarchy == CAMB_NU_DEGENERATE;
  const int inverted = settings.hierarchy == CAMB_NU_INVERTED;
  if (!out || !camb_neutrino_hierarchy_name(settings.hierarchy) || settings.massive_species > CAMB_ACTIVE_NEUTRINOS ||
      (!degenerate && settings.massive_species) || !(neff >= 0. && neff <= data.late_grid.max_neff) ||
      !(sum_ev >= 0. && sum_ev <= data.late_grid.max_sum_mnu) ||
      !(sterile >= 0. && sterile <= data.late_grid.max_sum_mnu) ||
      (sum_ev > 0. && neff < data.late_grid.min_massive_neff) || (sterile > 0. && neff < standard))
    return 1;
  if (settings.hierarchy == CAMB_NU_EXPLICIT) {
    real_t mass, radiation;
    const real_t rounding = 32. * REAL_EPSILON;
    if (sterile || partition_totals(settings.partition, &mass, &radiation) ||
        real_fabs(mass - sum_ev) > rounding * mass || real_fabs(radiation - neff) > rounding * radiation)
      return 1;
    *out = *settings.partition;
    return 0;
  }
  if (settings.partition) return 1;
  camb_neutrino_partition_t p = {.massless_neff = sterile > 0. ? standard : neff};
  if (sum_ev > 0.) {
    unsigned species = settings.massive_species ? settings.massive_species : CAMB_DEFAULT_MASSIVE_SPECIES;
    real_t splitting = data.cosmology.neutrino_delta31_ev2;
    if (!degenerate) {
      real_t minimum = data.cosmology.normal_min_sum_ev;
      if (inverted) {
        minimum = real_sqrt(splitting) + real_sqrt(splitting + data.cosmology.neutrino_delta21_ev2);
        splitting = -splitting;
      }
      species = sum_ev > minimum + data.camb_neutrino.hierarchy_margin_ev
                    ? CAMB_ACTIVE_NEUTRINOS
                    : (inverted ? CAMB_PAIRED_NEUTRINOS : CAMB_DEFAULT_MASSIVE_SPECIES);
    }
    const real_t weight = real_fmin(neff, species * standard / CAMB_ACTIVE_NEUTRINOS);
    const real_t heating =
        equation_neutrino_heating(degenerate ? real_fmin(neff, standard) : standard, CAMB_ACTIVE_NEUTRINOS);
    const real_t effective = sum_ev * heating * heating * heating;
    p.species = species;
    p.massless_neff -= weight;
    if (!degenerate && species == CAMB_ACTIVE_NEUTRINOS) {
      real_t fraction = CAMB_PAIRED_NEUTRINOS * first_mass(sum_ev, splitting) / sum_ev;
      const real_t single = weight / CAMB_ACTIVE_NEUTRINOS;
      p.group[p.count++] =
          (camb_neutrino_group_t){CAMB_PAIRED_NEUTRINOS, CAMB_PAIRED_NEUTRINOS * single, effective * fraction};
      p.group[p.count++] = (camb_neutrino_group_t){1, single, effective * (1. - fraction)};
    } else {
      p.group[p.count++] = (camb_neutrino_group_t){species, weight, effective};
    }
  }
  if (sterile > 0.) {
    real_t weight = real_fmax(neff - standard, data.camb_neutrino.minimum_sterile_neff);
    p.group[p.count++] = (camb_neutrino_group_t){1, weight, sterile};
    ++p.species;
  }
  *out = p;
  return 0;
}

size_t camb_neutrino_count(real_t accuracy) {
  if (!real_isfinite(accuracy) || accuracy <= 0. || accuracy * 10. >= (real_t)INT_MAX + .5) return 0;
  if (accuracy <= 1.) return 3;
  if (accuracy <= 2.) return 4;
  if (accuracy <= 3.) return 5;
  return (size_t)real_round(accuracy * 10.);
}

int camb_neutrino_rule(real_t accuracy, camb_neutrino_node_t* nodes, size_t capacity) {
  size_t count = camb_neutrino_count(accuracy);

  if (!nodes || !count || capacity < count) return 1;
  if (count <= 5) {
    size_t row = count - 3;

    for (size_t i = 0; i < count; ++i) {
      nodes[i].q = data.camb_neutrino_fits.optimized_q[row][i];
      nodes[i].weight = data.camb_neutrino_fits.optimized_weight[row][i] / data.camb_neutrino.fermi_dirac_integral;
    }
    return 0;
  }

  /* CAMB counts complete groups before forming the momentum spacing. */
  enum { minimum_extent = 12, nodes_per_extension = 5 };
  real_t extent = minimum_extent + count / nodes_per_extension;
  real_t step = extent / count;

  for (size_t i = 0; i < count; ++i) {
    real_t q = (i + REAL_C(.5)) * step;
    real_t derivative = q / (1. + real_exp(-q));

    nodes[i].q = q;
    nodes[i].weight =
        step * q * q * q / (real_exp(q) + 1.) * (.25 * derivative) / data.camb_neutrino.fermi_dirac_integral;
  }
  return 0;
}

struct camb_neutrino_background_t {
  real_t *density, *pressure;
  real_t *density_slope, *pressure_slope;
  real_t* density_curvature;
  real_t values[];
};

static real_t momentum_integral(const real_t* y, size_t steps, real_t step) {
  const size_t last = steps;
  real_t end_slope = (11. * y[last] - 18. * y[last - 1] + 9. * y[last - 2] - 2. * y[last - 3]) / 6.;
  real_t sum = .5 * y[last] - end_slope / 12.;

  for (size_t i = 1; i < last; ++i) sum += y[i];
  /* CAMB approximates the exponential tail beyond q=30 by the last
   * integrand value divided by the grid spacing.
   */
  return (sum + y[last] / step) / data.camb_neutrino.fermi_dirac_integral;
}

static void thermal_sample(real_t am, size_t steps, real_t step, const real_t* weights, real_t* rho, real_t* p,
                           real_t* density, real_t* pressure) {
  for (size_t i = 1; i <= steps; ++i) {
    real_t q = step * i, ratio = am / q;
    real_t speed = REAL_C(1.) / real_sqrt(1. + ratio * ratio);
    rho[i] = weights[i] / speed;
    p[i] = weights[i] * speed;
  }
  *density = momentum_integral(rho, steps, step);
  *pressure = momentum_integral(p, steps, step) / 3.;
}

camb_neutrino_background_t* camb_neutrino_background_create(void) {
  const size_t thermal_nodes = data.camb_neutrino.thermal_node_count;
  const size_t momentum_steps = data.camb_neutrino.momentum_step_count;
  const real_t momentum_step = data.camb_neutrino.momentum_grid_step;
  camb_neutrino_background_t* table;
  enum { thermal_columns = 5, integration_columns = 3 };
  if (thermal_nodes < 4 || momentum_steps < 3 ||
      thermal_nodes > (SIZE_MAX - sizeof *table) / thermal_columns / sizeof(real_t) ||
      momentum_steps >= SIZE_MAX / integration_columns / sizeof(real_t))
    return NULL;
  table = malloc(sizeof *table + thermal_columns * thermal_nodes * sizeof(real_t));
  real_t* g = malloc(thermal_nodes * sizeof *g);
  real_t* scratch = malloc(integration_columns * (momentum_steps + 1) * sizeof *scratch);
  if (!table || !scratch || camb_uniform_factors(g, thermal_nodes)) {
    free(g);
    free(scratch);
    free(table);
    return NULL;
  }
  table->density = table->values;
  table->pressure = table->density + thermal_nodes;
  table->density_slope = table->pressure + thermal_nodes;
  table->pressure_slope = table->density_slope + thermal_nodes;
  table->density_curvature = table->pressure_slope + thermal_nodes;

  real_t *rho = scratch, *p = rho + momentum_steps + 1, *weights = p + momentum_steps + 1;
  /* Momentum weights do not depend on a*m. */
  for (size_t i = 1; i <= momentum_steps; ++i) {
    real_t q = momentum_step * i;
    weights[i] = momentum_step * q * q * q / (real_exp(q) + 1.);
  }
  for (size_t i = 0; i < thermal_nodes; ++i) {
    thermal_sample(data.camb_neutrino.thermal_grid_min + i * data.camb_neutrino.thermal_grid_step, momentum_steps,
                   momentum_step, weights, rho, p, &table->density[i], &table->pressure[i]);
  }
  camb_uniform_slopes(table->density, table->density_slope, g, thermal_nodes);
  camb_uniform_slopes(table->pressure, table->pressure_slope, g, thermal_nodes);
  camb_uniform_slopes(table->density_slope, table->density_curvature, g, thermal_nodes);
  free(g);
  free(scratch);
  return table;
}

void camb_neutrino_background_free(camb_neutrino_background_t* table) { free(table); }

const camb_neutrino_background_t* camb_neutrino_background_shared(void) {
  static _Atomic(camb_neutrino_background_t*) shared;
  camb_neutrino_background_t* table = atomic_load(&shared);
  if (table) return table;
  camb_neutrino_background_t* candidate = camb_neutrino_background_create();
  if (!candidate) return NULL;
  /* Publish only fully initialized tables. A concurrent first caller
   * may already have published an equally valid one. */
  if (atomic_compare_exchange_strong(&shared, &table, candidate)) return candidate;
  camb_neutrino_background_free(candidate);
  return table;
}

static real_t interpolate(const real_t* y, const real_t* slope, size_t i, real_t t) {
  real_t delta = y[i + 1] - y[i];

  return y[i] +
         t * (slope[i] + t * (3. * delta - 2. * slope[i] - slope[i + 1] + t * (slope[i] + slope[i + 1] - 2. * delta)));
}

static void thermal_relativistic(real_t am, camb_neutrino_thermal_t* result) {
  const real_t correction = data.camb_neutrino_fits.rel_w_base_coeff; /* 5/(7 pi^2) */
  real_t am2 = am * am;

  result->density = 1. + correction * am2;
  result->pressure = (2. - result->density) / 3.;
  result->density_log_a_derivative = 0.;
  if (am > 0.) {
    real_t log_am = real_log(am);

    result->density_log_a_derivative =
        am2 * (2. * correction +
               am2 * (data.camb_neutrino_fits.rel_p_log_coeff * log_am + data.camb_neutrino_fits.rel_p_const_coeff -
                      data.camb_neutrino_fits.rel_p_lin_coeff * am));
    if (am >= data.camb_numerical.neutrino_mass_series_transition) {
      result->density += am2 * am2 *
                         (data.camb_neutrino_fits.rel_q_log_coeff * log_am - data.camb_neutrino_fits.rel_q_const_coeff -
                          data.camb_neutrino_fits.rel_q_lin_coeff * am);
      result->pressure = (1. + am2 * (-correction + am2 * (-data.camb_neutrino_fits.rel_w_log_coeff * log_am -
                                                           data.camb_neutrino_fits.rel_w_const_coeff +
                                                           data.camb_neutrino_fits.rel_w_lin_coeff * am))) /
                         3.;
    }
  }
}

static void thermal_nonrelativistic(real_t am, camb_neutrino_thermal_t* result) {
  real_t inverse = REAL_C(1.) / am, inverse2 = inverse * inverse;
  real_t norm = data.camb_neutrino_fits.nr_energy_coeff / data.camb_neutrino.fermi_dirac_integral;
  real_t leading = data.camb_neutrino.zeta3 * am;
  real_t kinetic = data.camb_neutrino_fits.nr_kinetic_coeff * data.camb_neutrino.zeta5,
         higher = data.camb_neutrino_fits.nr_higher_coeff * data.camb_neutrino.zeta7 * inverse2;

  result->density = norm * (leading + (kinetic - higher) * inverse);
  result->pressure = (data.camb_neutrino_fits.nr_kinetic_coeff / data.camb_neutrino.fermi_dirac_integral) *
                     (data.camb_neutrino.zeta5 -
                      data.camb_neutrino_fits.nr_pressure_higher_coeff * data.camb_neutrino.zeta7 * inverse2) *
                     inverse;
  result->density_log_a_derivative = norm * (leading + (-kinetic + 3. * higher) * inverse);
}

int camb_neutrino_thermal(const camb_neutrino_background_t* table, real_t am, camb_neutrino_thermal_t* out) {
  camb_neutrino_thermal_t result;

  if (!table || !out || !real_isfinite(am) || am < 0.) return 1;
  if (am < data.camb_neutrino.relativistic_series_limit) {
    thermal_relativistic(am, &result);
  } else if (am > data.camb_neutrino.nonrelativistic_series_limit) {
    thermal_nonrelativistic(am, &result);
  } else {
    real_t position = (am - data.camb_neutrino.thermal_grid_min) / data.camb_neutrino.thermal_grid_step;
    size_t i = (size_t)position;
    real_t t = position - i;

    result.density = interpolate(table->density, table->density_slope, i, t);
    result.pressure = interpolate(table->pressure, table->pressure_slope, i, t);
    result.density_log_a_derivative =
        (am / data.camb_neutrino.thermal_grid_step) * interpolate(table->density_slope, table->density_curvature, i, t);
    /* CAMB uses different inequalities for the derivative at the
     * seams. */
    if (am == data.camb_neutrino.relativistic_series_limit || am == data.camb_neutrino.nonrelativistic_series_limit) {
      camb_neutrino_thermal_t limit;
      if (am == data.camb_neutrino.relativistic_series_limit)
        thermal_relativistic(am, &limit);
      else
        thermal_nonrelativistic(am, &limit);
      result.density = limit.density;
      result.pressure = limit.pressure;
    }
  }
  *out = result;
  return 0;
}

int camb_neutrino_stress(const camb_neutrino_node_t* nodes, size_t count, const camb_neutrino_multipoles_t* resolved,
                         size_t resolved_count, const camb_neutrino_multipoles_t* massless,
                         const camb_neutrino_multipoles_t* correction, real_t mass, real_t a, real_t conformal_hubble,
                         camb_neutrino_stress_t* out) {
  camb_neutrino_stress_t stress = {0};

  if (!out || !nodes || !count || resolved_count > count || (resolved_count && !resolved) ||
      (resolved_count < count && (!massless || !correction)) || !real_isfinite(mass) || mass < 0. ||
      !real_isfinite(a) || a < 0. || !real_isfinite(conformal_hubble))
    return 1;
  for (size_t i = 0; i < count; ++i) {
    camb_neutrino_multipoles_t multipoles;
    real_t q = nodes[i].q, weight = nodes[i].weight;
    real_t ratio, speed, speed_dot;

    if (!real_isfinite(q) || q <= 0. || !real_isfinite(weight) || weight < 0.) return 1;
    ratio = (a * mass) / q;
    speed = REAL_C(1.) / real_hypot(1., ratio);
    speed_dot = -speed * (1. - speed * speed) * conformal_hubble;
    if (i < resolved_count) {
      multipoles = resolved[i];
    } else {
      real_t mass_ratio = mass / q;
      real_t scale = .5 * mass_ratio * mass_ratio;
      multipoles.monopole = massless->monopole + scale * correction->monopole;
      multipoles.dipole = massless->dipole + scale * correction->dipole;
      multipoles.quadrupole = massless->quadrupole + scale * correction->quadrupole;
      multipoles.quadrupole_dot = massless->quadrupole_dot + scale * correction->quadrupole_dot;
    }
    stress.density += weight * multipoles.monopole / speed;
    stress.flux += weight * multipoles.dipole;
    stress.pressure += weight * multipoles.monopole * speed;
    stress.shear += weight * multipoles.quadrupole * speed;
    stress.shear_dot += weight * (multipoles.quadrupole_dot * speed + multipoles.quadrupole * speed_dot);
  }
  stress.pressure /= 3.;
  if (!real_isfinite(stress.density) || !real_isfinite(stress.flux) || !real_isfinite(stress.pressure) ||
      !real_isfinite(stress.shear) || !real_isfinite(stress.shear_dot))
    return 1;
  *out = stress;
  return 0;
}

static int hierarchy_valid(const camb_neutrino_mode_t* mode, const real_t* moments, size_t count,
                           const real_t* derivatives) {
  return mode && mode->k > 0. && real_isfinite(mode->k) && real_isfinite(mode->curvature) &&
         real_isfinite(mode->radial_inverse) && moments && derivatives && count >= 3;
}

static real_t streaming(const camb_neutrino_mode_t* mode, size_t index, const real_t* moments) {
  real_t ell = (real_t)index;
  real_t curvature_ratio = (mode->curvature / mode->k) / mode->k;
  real_t upper_factor = equation_scalar_curvature_factor(curvature_ratio, ell);

  return mode->k / (2. * ell + 1.) * (ell * moments[index - 1] - (ell + 1.) * upper_factor * moments[index + 1]);
}

int camb_neutrino_rhs(const camb_neutrino_mode_t* mode, real_t speed, real_t z, real_t shear, const real_t* moments,
                      size_t count, real_t* derivatives) {
  if (!hierarchy_valid(mode, moments, count, derivatives) || !(speed > 0. && speed <= 1.) || !real_isfinite(z) ||
      !real_isfinite(shear))
    return 1;
  derivatives[0] = -mode->k * (REAL_C(4.) / 3. * z + speed * moments[1]);
  derivatives[1] = speed * streaming(mode, 1, moments);
  if (count == 3) {
    /* CAMB's special closure when the quadrupole is the last
     * moment. */
    derivatives[2] = -derivatives[0] - 3. * mode->radial_inverse * moments[2];
    return 0;
  }
  derivatives[2] = speed * streaming(mode, 2, moments) + mode->k * (REAL_C(8.) / 15.) * shear;
  for (size_t ell = 3; ell < count - 1; ++ell) derivatives[ell] = speed * streaming(mode, ell, moments);
  derivatives[count - 1] = mode->k * speed * moments[count - 2] - count * mode->radial_inverse * moments[count - 1];
  return 0;
}

int camb_neutrino_correction_rhs(const camb_neutrino_mode_t* mode, real_t a, const real_t* massless,
                                 const real_t* correction, size_t count, real_t* derivatives) {
  if (!hierarchy_valid(mode, correction, count, derivatives) || !massless || !(a >= 0. && a <= 1.)) return 1;

  real_t a2 = a * a;

  derivatives[0] = mode->k * (a2 * massless[1] - correction[1]);
  for (size_t ell = 1; ell < count - 1; ++ell)
    derivatives[ell] = streaming(mode, ell, correction) - a2 * streaming(mode, ell, massless);
  derivatives[count - 1] = mode->k * (correction[count - 2] - a2 * massless[count - 2]) -
                           count * mode->radial_inverse * correction[count - 1];
  return 0;
}

static int fluid_finite(const camb_neutrino_fluid_t* fluid) {
  return real_isfinite(fluid->density) && real_isfinite(fluid->pressure) && real_isfinite(fluid->flux) &&
         real_isfinite(fluid->shear);
}

int camb_neutrino_fluid_start(const camb_neutrino_node_t* nodes, size_t count, const real_t* moments, size_t stride,
                              real_t mass, real_t a, real_t density, camb_neutrino_fluid_t* fluid,
                              camb_neutrino_closure_t* closure) {
  camb_neutrino_fluid_t initial = {0};
  camb_neutrino_closure_t scaled = {0};

  if (!nodes || !moments || !fluid || !closure || !count || stride < 3 || count > SIZE_MAX / sizeof *moments / stride ||
      !real_isfinite(mass) || mass < 0. || !real_isfinite(a) || a <= 0. || !real_isfinite(density) || density <= 0.)
    return 1;
  for (size_t i = 0; i < count; ++i) {
    const real_t* multipoles = moments + i * stride;
    real_t q = nodes[i].q, weight = nodes[i].weight;
    real_t speed, weight_speed2;

    if (!real_isfinite(q) || q <= 0. || !real_isfinite(weight) || weight < 0.) return 1;
    speed = equation_neutrino_speed(a, mass, q);
    weight_speed2 = weight * speed * speed;
    initial.density += weight * multipoles[0] / speed;
    initial.pressure += weight * speed * multipoles[0];
    initial.flux += weight * multipoles[1];
    initial.shear += weight * speed * multipoles[2];
    scaled.g11_scaled += weight_speed2 * multipoles[1];
    if (stride > 3) scaled.g30_scaled += weight_speed2 * multipoles[3];
  }
  initial.density /= density;
  initial.pressure /= 3. * density;
  initial.flux /= density;
  initial.shear /= density;
  scaled.g11_scaled *= a * a * a / density;
  scaled.g30_scaled *= a * a * a / density;
  if (!fluid_finite(&initial) || !real_isfinite(scaled.g11_scaled) || !real_isfinite(scaled.g30_scaled)) return 1;
  *fluid = initial;
  *closure = scaled;
  return 0;
}

int camb_neutrino_fluid_rhs(const camb_neutrino_mode_t* mode, const camb_neutrino_fluid_t* fluid,
                            const camb_neutrino_closure_t* closure, real_t a, real_t w, real_t conformal_hubble,
                            real_t z, real_t shear, camb_neutrino_fluid_t* derivatives) {
  camb_neutrino_fluid_t rhs;
  real_t k, curvature_ratio, kf1, kf2, a3, g11, g30;

  if (!mode || !fluid || !closure || !derivatives || !real_isfinite(mode->k) || mode->k <= 0. ||
      !real_isfinite(mode->curvature) || !real_isfinite(a) || a <= 0. || !real_isfinite(w) || w < 0. ||
      w > REAL_C(1.) / 3. || !real_isfinite(conformal_hubble) || !real_isfinite(z) || !real_isfinite(shear))
    return 1;
  k = mode->k;
  curvature_ratio = (mode->curvature / k) / k;
  kf1 = equation_scalar_curvature_factor(curvature_ratio, 1.);
  kf2 = equation_scalar_curvature_factor(curvature_ratio, 2.);
  a3 = a * a * a;
  g11 = closure->g11_scaled / a3;
  g30 = closure->g30_scaled / a3;

  rhs.density = -k * z * (1. + w) + 3. * conformal_hubble * (w * fluid->density - fluid->pressure) - k * fluid->flux;
  rhs.pressure = (3. * w - 2.) * conformal_hubble * fluid->pressure - (REAL_C(5.) / 3.) * k * z * w - (k / 3.) * g11;
  rhs.flux =
      (3. * w - 1.) * conformal_hubble * fluid->flux - k * ((REAL_C(2.) / 3.) * kf1 * fluid->shear - fluid->pressure);
  rhs.shear =
      (3. * w - 2.) * conformal_hubble * fluid->shear + 2. * w * k * shear - (k / 5.) * (3. * kf2 * g30 - 2. * g11);
  if (!fluid_finite(&rhs)) return 1;
  *derivatives = rhs;
  return 0;
}
