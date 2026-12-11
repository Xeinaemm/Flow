/* Port of CAMB massive_neutrinos.f90 and the stress integrals in equations.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_integrator.h>
#include <camb/camb_neutrino.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <limits.h>

static const real_t camb_neutrino_optimized_q[CAMB_NEUTRINO_OPT_TIERS][CAMB_NEUTRINO_MAX_BINS] =
    CAMB_NEUTRINO_OPTIMIZED_Q_VALUES;
static const real_t camb_neutrino_optimized_weight[CAMB_NEUTRINO_OPT_TIERS][CAMB_NEUTRINO_MAX_BINS] =
    CAMB_NEUTRINO_OPTIMIZED_WEIGHT_VALUES;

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

/** Sum the mass of all species at their actual thermal temperatures.
 * A group's density_mass_ev already includes its multiplicity.
 * @param p Mass groups and residual radiation.
 * @param sum_ev Physical mass sum in eV.
 * @param neff Total effective relativistic species count.
 * @return Zero on success and nonzero on failure.
 */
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
  if (species != p->species || !(eff <= BACKGROUND_MAX_NEFF) || !(sum <= BACKGROUND_MAX_SUM_MNU) ||
      (p->count && (!(sum > 0.) || eff < BACKGROUND_MIN_MASSIVE_NEFF)))
    return 1;
  *sum_ev = sum;
  *neff = eff;
  return 0;
}

int camb_neutrino_from_density(const camb_neutrino_density_t* d, real_t temperature, camb_neutrino_partition_t* out,
                               real_t* sum_ev, real_t* neff) {
  if (!d || !out || !sum_ev || !neff || sum_ev == neff || d->count > CAMB_MAX_NU_STATES || !(d->massless >= 0.) ||
      !(d->massless <= BACKGROUND_MAX_NEFF) || !(d->omega_nu >= 0.) || !real_isfinite(d->omega_nu) ||
      !(temperature >= BACKGROUND_MIN_TEMPERATURE && temperature <= BACKGROUND_MAX_TEMPERATURE))
    return 1;
  camb_neutrino_partition_t p = {.massless_neff = d->massless};
  const int massive = d->omega_nu >= CAMB_NEUTRINO_DENSITY_CUTOFF;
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
  if (massive && real_fabs(fractions - 1.) > CAMB_NEUTRINO_MASS_FRACTION_TOLERANCE) return 1;

  /* In the shared model the fractional massless species heats every state,
   * including massive ones. Preserve the total relativistic energy density. */
  if (p.count && d->share_delta_neff) {
    real_t massless = real_floor(d->massless + CAMB_NEUTRINO_SPECIES_ROUNDING);
    real_t weight = (d->massless + p.species) / (massless + p.species);
    p.massless_neff = massless * weight;
    for (unsigned j = 0; j < p.count; ++j) p.group[j].degeneracy = p.group[j].species * weight;
  }
  if (partition_totals(&p, sum_ev, neff)) return 1;
  *out = p;
  return 0;
}

/** Solve the monotone triplet mass sum and retain the isolated third state.
 * CAMB combines m1 and m2 into a single population with their mean mass.
 * @param sum_ev Target active mass sum in eV.
 * @param inverted Nonzero for inverted mass ordering.
 * @return Fraction of the active mass in the third eigenstate.
 */
static real_t third_mass_fraction(real_t sum_ev, int inverted) {
  real_t low = 0.;
  real_t high = sum_ev;
  for (int i = 0; i < CAMB_NEUTRINO_MASS_BISECTION_ITERATIONS; ++i) {
    real_t mid = .5 * (low + high);
    if (equation_neutrino_mass_sum(mid, inverted) < sum_ev)
      low = mid;
    else
      high = mid;
  }
  return equation_neutrino_third_mass(.5 * (low + high), inverted) / sum_ev;
}

int camb_neutrino_partition(camb_neutrino_settings_t settings, real_t sum_ev, real_t neff,
                            camb_neutrino_partition_t* out) {
  const real_t standard = NEUTRINO_STANDARD_NEFF;
  const real_t sterile = settings.sterile_mass_ev;
  const int degenerate = settings.hierarchy == CAMB_NU_DEGENERATE;
  const int inverted = settings.hierarchy == CAMB_NU_INVERTED;
  if (!out || !camb_neutrino_hierarchy_name(settings.hierarchy) || settings.massive_species > CAMB_ACTIVE_NEUTRINOS ||
      (!degenerate && settings.massive_species) || !(neff >= 0. && neff <= BACKGROUND_MAX_NEFF) ||
      !(sum_ev >= 0. && sum_ev <= BACKGROUND_MAX_SUM_MNU) || !(sterile >= 0. && sterile <= BACKGROUND_MAX_SUM_MNU) ||
      (sum_ev > 0. && neff < BACKGROUND_MIN_MASSIVE_NEFF) || (sterile > 0. && neff < standard))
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
    if (!degenerate) {
      real_t minimum = NEUTRINO_NORMAL_MIN_SUM_EV;
      if (inverted) {
        const real_t splitting = NEUTRINO_DELTA31_EV2;
        minimum = real_sqrt(splitting) + real_sqrt(splitting + NEUTRINO_DELTA21_EV2);
      }
      species = sum_ev > minimum + CAMB_NEUTRINO_HIERARCHY_MARGIN_EV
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
      real_t third = third_mass_fraction(sum_ev, inverted);
      const real_t single = weight / CAMB_ACTIVE_NEUTRINOS;
      p.group[p.count++] =
          (camb_neutrino_group_t){CAMB_PAIRED_NEUTRINOS, CAMB_PAIRED_NEUTRINOS * single, effective * (1. - third)};
      p.group[p.count++] = (camb_neutrino_group_t){1, single, effective * third};
    } else {
      p.group[p.count++] = (camb_neutrino_group_t){species, weight, effective};
    }
  }
  if (sterile > 0.) {
    real_t weight = real_fmax(neff - standard, CAMB_NEUTRINO_MINIMUM_STERILE_NEFF);
    p.group[p.count++] = (camb_neutrino_group_t){1, weight, sterile};
    ++p.species;
  }
  *out = p;
  return 0;
}

size_t camb_neutrino_count(real_t accuracy) {
  const real_t bins_per_boost = 10.;
  if (!real_isfinite(accuracy) || accuracy <= 0. || accuracy * bins_per_boost >= (real_t)INT_MAX + .5) return 0;
  if (accuracy <= CAMB_NEUTRINO_OPT_TIERS) return CAMB_NEUTRINO_MIN_BINS + (size_t)real_ceil(accuracy) - 1;
  return (size_t)real_round(accuracy * bins_per_boost);
}

int camb_neutrino_rule(real_t accuracy, camb_neutrino_node_t* nodes, size_t capacity) {
  size_t count = camb_neutrino_count(accuracy);

  if (!nodes || !count || capacity < count) return 1;
  if (count <= CAMB_NEUTRINO_MAX_BINS) {
    size_t row = count - CAMB_NEUTRINO_MIN_BINS;

    for (size_t i = 0; i < count; ++i) {
      nodes[i].q = camb_neutrino_optimized_q[row][i];
      nodes[i].weight = camb_neutrino_optimized_weight[row][i];
    }
  } else {
    /* CAMB counts complete groups before forming the momentum spacing. */
    enum { minimum_extent = 12, nodes_per_extension = 5 };
    real_t extent = minimum_extent + count / nodes_per_extension;
    real_t step = extent / count;

    for (size_t i = 0; i < count; ++i) {
      real_t q = (i + REAL_C(.5)) * step;
      real_t derivative = q / (1. + real_exp(-q));
      nodes[i].q = q;
      nodes[i].weight = q * q * q / (real_exp(q) + 1.) * derivative;
    }
  }

  /* Preserve a constant relativistic perturbation on every discrete rule.
   * The common step and 1/4 factor cancel in the normalized weights. */
  real_t total = 0.;
  for (size_t i = 0; i < count; ++i) total += nodes[i].weight;
  for (size_t i = 0; i < count; ++i) nodes[i].weight /= total;
  return 0;
}

void camb_neutrino_density_pressure(real_t am, real_t* density, real_t* pressure) {
  const real_t integral = CAMB_NEUTRINO_FERMI_DIRAC_INTEGRAL;
  if (am <= CAMB_NEUTRINO_RELATIVISTIC_SERIES_LIMIT) {
    const real_t am2 = am * am, am4 = am2 * am2;
    const real_t leading = CAMB_NEUTRINO_REL_LEADING * am2;
    *density = 1. + leading + am4 * (CAMB_NEUTRINO_REL_DENSITY_FOURTH + am2 * CAMB_NEUTRINO_REL_DENSITY_SIXTH);
    *pressure =
        (1. - leading) / 3. + am4 * (CAMB_NEUTRINO_REL_PRESSURE_FOURTH + am2 * CAMB_NEUTRINO_REL_PRESSURE_SIXTH);
  } else if (am >= CAMB_NEUTRINO_NONRELATIVISTIC_SERIES_LIMIT) {
    const real_t inverse = REAL_C(1.) / am, higher = CAMB_NEUTRINO_ZETA7 * inverse * inverse;
    const real_t kinetic = CAMB_NEUTRINO_NR_KINETIC_COEFF * CAMB_NEUTRINO_ZETA5;
    *density = CAMB_NEUTRINO_NR_ENERGY_COEFF / integral *
               (CAMB_NEUTRINO_ZETA3 * am + (kinetic - CAMB_NEUTRINO_NR_HIGHER_COEFF * higher) * inverse);
    *pressure = CAMB_NEUTRINO_NR_KINETIC_COEFF / integral *
                (CAMB_NEUTRINO_ZETA5 - CAMB_NEUTRINO_NR_PRESSURE_HIGHER_COEFF * higher) * inverse;
  } else {
    static const real_t rho_fit[] = CAMB_NEUTRINO_DENSITY_FIT;
    static const real_t pressure_fit[] = CAMB_NEUTRINO_PRESSURE_FIT;
    const real_t center = CAMB_NEUTRINO_FIT_CENTER;
    const real_t z = CAMB_NEUTRINO_FIT_SCALE * (am - center) / (am + center);
    const real_t rho_scale = NEUTRINO_NUMBER_INTEGRAL_I2 / integral;
    const real_t pressure_scale = integral / (CAMB_NEUTRINO_NR_KINETIC_COEFF * CAMB_NEUTRINO_ZETA5);
    *density = (1. + rho_scale * am) * equation_polynomial(rho_fit, sizeof rho_fit / sizeof *rho_fit - 1, z);
    *pressure = equation_polynomial(pressure_fit, sizeof pressure_fit / sizeof *pressure_fit - 1, z) /
                (1. + pressure_scale * am);
  }
}

/** Evaluate the separate CAMB fit to d rho/d ln a.
 * @param am Rest energy divided by thermal energy at the requested epoch.
 * @return Logarithmic derivative of the density ratio.
 */
static real_t thermal_derivative(real_t am) {
  if (am == 0.) return 0.;
  if (am <= CAMB_NEUTRINO_DERIVATIVE_SERIES_LIMIT) {
    const real_t am2 = am * am;
    const real_t fourth = CAMB_NEUTRINO_REL_DERIVATIVE_LOG * real_log(am) + CAMB_NEUTRINO_REL_DERIVATIVE_FOURTH +
                          am * CAMB_NEUTRINO_REL_DERIVATIVE_FIFTH;
    return am2 * (2. * CAMB_NEUTRINO_REL_LEADING + am2 * fourth);
  }
  if (am >= CAMB_NEUTRINO_NONRELATIVISTIC_SERIES_LIMIT) {
    const real_t inverse = REAL_C(1.) / am;
    const real_t kinetic = CAMB_NEUTRINO_NR_KINETIC_COEFF * CAMB_NEUTRINO_ZETA5;
    const real_t higher = CAMB_NEUTRINO_NR_HIGHER_COEFF * CAMB_NEUTRINO_ZETA7 * inverse * inverse;
    return CAMB_NEUTRINO_NR_ENERGY_COEFF / CAMB_NEUTRINO_FERMI_DIRAC_INTEGRAL *
           (CAMB_NEUTRINO_ZETA3 * am + (3. * higher - kinetic) * inverse);
  }
  static const real_t fit[] = CAMB_NEUTRINO_DERIVATIVE_FIT;
  const real_t center = CAMB_NEUTRINO_DERIVATIVE_CENTER;
  const real_t z = CAMB_NEUTRINO_DERIVATIVE_SCALE * (am - center) / (am + center);
  return am * am / (1. + 2. * am) * equation_polynomial(fit, sizeof fit / sizeof *fit - 1, z);
}

int camb_neutrino_thermal(real_t am, camb_neutrino_thermal_t* out) {
  if (!out || !real_isfinite(am) || am < 0.) return 1;
  camb_neutrino_density_pressure(am, &out->density, &out->pressure);
  out->density_log_a_derivative = thermal_derivative(am);
  return 0;
}

/** Residual of the intermediate-mass thermal inversion.
 * @param context Target normalized density.
 * @param am Trial mass-to-temperature ratio.
 * @return Fitted density minus the target.
 */
static real_t density_residual(const void* context, real_t am) {
  real_t rho, pressure;
  camb_neutrino_density_pressure(am, &rho, &pressure);
  return rho - *(const real_t*)context;
}

real_t camb_neutrino_mass_ratio(real_t density) {
  if (density <= 1.) return 0.;
  if (density <= CAMB_NEUTRINO_INVERSE_SERIES_LIMIT) {
    const real_t leading = CAMB_NEUTRINO_REL_LEADING;
    const real_t y = (density - 1.) / leading;
    return real_sqrt(y - CAMB_NEUTRINO_REL_DENSITY_FOURTH * y * y / leading);
  }

  const real_t cold = density * CAMB_NEUTRINO_FERMI_DIRAC_INTEGRAL / NEUTRINO_NUMBER_INTEGRAL_I2;
  real_t rho, pressure;
  if (cold > CAMB_NEUTRINO_INVERSE_COLD_LIMIT) {
    /* Start from the inverse asymptotic series, then apply CAMB's single Newton correction. */
    const real_t correction = CAMB_NEUTRINO_NR_KINETIC_COEFF * CAMB_NEUTRINO_ZETA5 / CAMB_NEUTRINO_ZETA3;
    const real_t am = cold - correction / cold;
    camb_neutrino_density_pressure(am, &rho, &pressure);
    return am - am * (rho - density) / thermal_derivative(am);
  }

  /* At intermediate masses the cold estimate is an upper bound. */
  return camb_brent(density_residual, &density, 0., cold, CAMB_NEUTRINO_INVERSE_MASS_TOLERANCE);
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

/** Check the mode and storage required for the neutrino hierarchy.
 * @param mode Neutrino wavenumber, curvature and radial closure settings.
 * @param moments Neutrino multipoles beginning at order zero.
 * @param count Number of multipoles, at least three.
 * @param derivatives Output buffer for the multipole derivatives.
 * @return Nonzero when valid, zero otherwise.
 */
static int hierarchy_valid(const camb_hierarchy_mode_t* mode, const real_t* moments, size_t count,
                           const real_t* derivatives) {
  return mode && mode->k > 0. && real_isfinite(mode->k) && real_isfinite(mode->curvature) &&
         real_isfinite(mode->radial_inverse) && moments && derivatives && count >= 3;
}

/** Evaluate the curvature-corrected free-streaming term between adjacent multipoles.
 * @param mode Neutrino wavenumber, curvature and radial closure settings.
 * @param index Interior multipole index.
 * @param moments Neutrino multipoles beginning at order zero.
 * @return Contribution to the derivative in inverse Mpc.
 */
static real_t streaming(const camb_hierarchy_mode_t* mode, size_t index, const real_t* moments) {
  real_t ell = (real_t)index;
  real_t curvature_ratio = (mode->curvature / mode->k) / mode->k;
  return equation_scalar_streaming(mode->k, curvature_ratio, ell, moments[index - 1], moments[index + 1]);
}

int camb_neutrino_rhs(const camb_hierarchy_mode_t* mode, real_t speed, real_t z, real_t shear, const real_t* moments,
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
  real_t curvature = mode->curvature / (mode->k * mode->k);
  unsigned modes = mode->tails.neutrino;
  if (modes && count > CAMB_HIERARCHY_TAIL_FIRST + 1) {
    if (count != CAMB_HIERARCHY_TAIL_FIRST + 2 * modes) return 1;
    return camb_hierarchy_tail(modes, 0, mode->k * speed, curvature, 0., moments + 2, count - 2, derivatives + 2);
  }
  for (size_t ell = 3; ell < count - 1; ++ell) derivatives[ell] = speed * streaming(mode, ell, moments);
  real_t last = (real_t)(count - 1);
  derivatives[count - 1] =
      equation_scalar_closed_end(curvature, last)
          ? mode->k * speed * last / (2. * last + 1.) * moments[count - 2]
          : mode->k * speed * moments[count - 2] - count * mode->radial_inverse * moments[count - 1];
  return 0;
}

int camb_neutrino_correction_rhs(const camb_hierarchy_mode_t* mode, real_t a, const real_t* massless,
                                 const real_t* correction, size_t count, real_t* derivatives) {
  if (!hierarchy_valid(mode, correction, count, derivatives) || !massless || !(a >= 0. && a <= 1.)) return 1;

  real_t a2 = a * a;

  derivatives[0] = mode->k * (a2 * massless[1] - correction[1]);
  unsigned modes = mode->tails.neutrino;
  real_t curvature = mode->curvature / (mode->k * mode->k);
  if (modes && (modes > CAMB_HIERARCHY_TAIL_T_MAX || count != CAMB_HIERARCHY_TAIL_FIRST + 2 * modes)) return 1;
  size_t end = modes ? 3 : count - 1;
  for (size_t ell = 1; ell < end; ++ell)
    derivatives[ell] = streaming(mode, ell, correction) - a2 * streaming(mode, ell, massless);
  if (modes) {
    /* The octupole and auxiliary equations are linear. Apply the same
     * operator to the difference of the two quadrupole-and-higher rows. */
    real_t difference[2 + 2 * CAMB_HIERARCHY_TAIL_T_MAX];
    for (size_t i = 2; i < count; ++i) difference[i - 2] = correction[i] - a2 * massless[i];
    return camb_hierarchy_tail(modes, 0, mode->k, curvature, 0., difference, count - 2, derivatives + 2);
  }
  real_t last = (real_t)(count - 1);
  real_t previous = mode->k * (correction[count - 2] - a2 * massless[count - 2]);
  derivatives[count - 1] = equation_scalar_closed_end(curvature, last)
                               ? last / (2. * last + 1.) * previous
                               : previous - count * mode->radial_inverse * correction[count - 1];
  return 0;
}

/** Check the resolved fluid moments before continuing the integration.
 * @param fluid Density, pressure, flux and shear variables.
 * @return Nonzero when all components are finite, zero otherwise.
 */
static int fluid_finite(const camb_neutrino_fluid_t* fluid) {
  return real_isfinite(fluid->density) && real_isfinite(fluid->pressure) && real_isfinite(fluid->flux) &&
         real_isfinite(fluid->shear);
}

int camb_neutrino_fluid_start(const camb_neutrino_stress_t* stress, real_t density, camb_neutrino_fluid_t* fluid) {
  if (!stress || !fluid || !real_isfinite(density) || density <= 0.) return 1;
  camb_neutrino_fluid_t initial = {stress->density / density, stress->pressure / density, stress->flux / density,
                                   stress->shear / density};
  if (!fluid_finite(&initial)) return 1;
  *fluid = initial;
  return 0;
}

int camb_neutrino_fluid_rhs(const camb_hierarchy_mode_t* mode, const camb_neutrino_fluid_t* fluid,
                            const camb_neutrino_fluid_stage_t* stage, camb_neutrino_fluid_t* derivatives) {
  if (!mode || !fluid || !stage || !derivatives || !real_isfinite(mode->k) || mode->k <= 0. ||
      !real_isfinite(mode->curvature) || !real_isfinite(stage->am) || stage->am < 0. ||
      !(stage->w >= 0. && stage->w <= REAL_C(1.) / 3.) || !(stage->hubble > 0.) || !real_isfinite(stage->rate_limit) ||
      stage->rate_limit < 0.)
    return 1;
  const real_t k = mode->k, h = stage->hubble, w = stage->w, am = stage->am;
  const real_t shear = stage->shear, z = stage->z;
  const real_t kf1 = equation_scalar_curvature_factor((mode->curvature / k) / k, 1.);
  if (!(kf1 > 0.)) return 1;

  /* Relax the pressure and shear in the frame orthogonal to the scalar shear. */
  const real_t pdot = equation_neutrino_pressure_response(am, w);
  const real_t cs2 = equation_neutrino_static_sound2(am);
  const real_t relax = k * CAMB_NEUTRINO_RELAXATION / real_sqrt(am * am + CAMB_NEUTRINO_RELAXATION_MASS2);
  const real_t damping = h * (w * (CAMB_NEUTRINO_DAMPING_LINEAR - CAMB_NEUTRINO_DAMPING_QUADRATIC * w) - 2.) - relax;
  const real_t g11 = CAMB_NEUTRINO_COMPRESSION * pdot * (fluid->flux / (1. + w) + shear);
  const real_t shift = h * shear / k;
  const real_t density_shift = 3. * (1. + w) * shift;
  camb_neutrino_fluid_t rhs = {
      .density = -k * ((1. + w) * z + fluid->flux) + 3. * h * (w * fluid->density - fluid->pressure),
      .pressure = damping * fluid->pressure - k / 3. * (g11 + pdot * (z - shear)) +
                  relax * (pdot * shift + cs2 * (fluid->density - density_shift)),
      .flux = (3. * w - 1.) * h * fluid->flux + k * (fluid->pressure - (REAL_C(2.) / 3.) * kf1 * fluid->shear),
      .shear = damping * fluid->shear + (REAL_C(2.) / 5.) * k * g11,
  };

  /* After photon truncation the free-streaming rate can dominate the time
   * step. Match the lagged static solution smoothly at the rate limit. */
  const real_t limit = stage->rate_limit, capped = limit * h;
  if (limit > 0. && relax > capped) {
    if (!real_isfinite(stage->omega_m) || stage->omega_m < 0.) return 1;
    const real_t ratio = capped / relax;
    const real_t blend = 1. - ratio * ratio;
    /* The constraint gives -(delta rho + 3 H q/k)/(2 k² Kf1) before
     * the anisotropic-stress correction to the Newtonian potential. */
    const real_t potential = stage->eta_k / (k * kf1) - shift;
    const real_t growth =
        1. - CAMB_NEUTRINO_GROWTH_SOUND_SCALE * cs2 + real_pow(stage->omega_m, CAMB_NEUTRINO_GROWTH_INDEX);
    const real_t lag = CAMB_NEUTRINO_STATIC_LAG * growth * h / (relax * (1. + CAMB_NEUTRINO_LAG_SOUND_SCALE * cs2));
    const real_t target = -(1. + w) * potential / (cs2 * (1. + lag));
    const real_t density_dot = capped * (density_shift + target - fluid->density) + h * growth * target;
    const real_t pressure_dot = capped * (pdot * shift - (1. + w) * potential - fluid->pressure);
    const real_t flux_dot = h * ((3. * w - 1.) * fluid->flux + pdot * shear) -
                            capped * ((1. + w) * shear + growth * h / k * target + fluid->flux) -
                            k * (1. + w) * potential;
    rhs.density = equation_linear(rhs.density, density_dot, blend);
    rhs.pressure = equation_linear(rhs.pressure, pressure_dot, blend);
    rhs.flux = equation_linear(rhs.flux, flux_dot, blend);
    rhs.shear = equation_linear(rhs.shear, -capped * fluid->shear, blend);
  }
  if (!fluid_finite(&rhs)) return 1;
  *derivatives = rhs;
  return 0;
}
