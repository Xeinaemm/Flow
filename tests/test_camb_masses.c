#include <camb/camb_scalar_evolution.h>
#include <camb/camb_tensor.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <helpers/test_cases.h>
#include <stdio.h>
#include <stdlib.h>

static const real_t active_sum_ev = REAL_C(.12);
static const real_t sterile_effective_ev = REAL_C(.30);
static const real_t heated_neff = REAL_C(3.344);
static const real_t usual_neff = REAL_C(3.046);
static const real_t rounding = REAL_C(2.e-13);

static int hierarchy_partition(void) {
  /* CAMB 1.6.6 nu_mass_fractions for an active sum of 0.12 eV. */
  static const struct {
    camb_neutrino_hierarchy_t hierarchy;
    real_t paired_fraction, minimum_sum;
    unsigned low_mass_species;
  } reference[] = {{CAMB_NU_NORMAL, REAL_C(.505395956827198), REAL_C(.06), 1},
                   {CAMB_NU_INVERTED, REAL_C(.865603123101535), REAL_C(.099), 2}};
  for (size_t i = 0; i < sizeof reference / sizeof *reference; ++i) {
    camb_neutrino_settings_t settings = {.hierarchy = reference[i].hierarchy};
    camb_neutrino_partition_t p = {0};
    if (camb_neutrino_partition(settings, reference[i].minimum_sum, usual_neff, &p) ||
        p.species != reference[i].low_mass_species || p.count != 1 ||
        camb_neutrino_partition(settings, active_sum_ev, usual_neff, &p) || p.species != CAMB_ACTIVE_NEUTRINOS ||
        p.count != 2 || p.group[0].species != CAMB_PAIRED_NEUTRINOS || p.group[1].species != 1)
      return 1;
    real_t effective = p.group[0].density_mass_ev + p.group[1].density_mass_ev;
    real_t fraction = p.group[0].density_mass_ev / effective;
    real_t neff = p.massless_neff + p.group[0].degeneracy + p.group[1].degeneracy;
    if (real_fabs(fraction - reference[i].paired_fraction) > rounding || real_fabs(neff - usual_neff) > rounding)
      return 1;
    settings.sterile_mass_ev = sterile_effective_ev;
    if (camb_neutrino_partition(settings, active_sum_ev, heated_neff, &p) || p.count != CAMB_MAX_NU_STATES ||
        p.species != CAMB_ACTIVE_NEUTRINOS + 1 || p.group[2].density_mass_ev != sterile_effective_ev ||
        real_fabs(p.group[2].degeneracy - (heated_neff - data.cosmology.standard_neutrino_neff)) > rounding ||
        real_fabs(p.massless_neff) > rounding)
      return 1;
  }
  return 0;
}

static int invalid_masses(void) {
  const real_t insufficient_neff = 3.;
  const unsigned sentinel = 7;
  camb_neutrino_partition_t p = {.count = sentinel};
  camb_neutrino_settings_t settings = {.hierarchy = CAMB_NU_NORMAL, .massive_species = 1};
  if (!camb_neutrino_partition(settings, active_sum_ev, usual_neff, &p)) return 1;
  settings.massive_species = 0;
  settings.sterile_mass_ev = sterile_effective_ev;
  if (!camb_neutrino_partition(settings, active_sum_ev, insufficient_neff, &p) ||
      !camb_neutrino_partition(settings, NAN, heated_neff, &p) ||
      !camb_neutrino_partition(settings, active_sum_ev, NAN, &p) ||
      !camb_neutrino_partition(settings, active_sum_ev, heated_neff, NULL) || p.count != sentinel)
    return 1;
  if (camb_neutrino_partition(settings, 0., heated_neff, &p) || p.count != 1 || p.species != 1 ||
      p.massless_neff != data.cosmology.standard_neutrino_neff)
    return 1;
  settings.sterile_mass_ev = -sterile_effective_ev;
  return !camb_neutrino_partition(settings, active_sum_ev, heated_neff, &p);
}

static cmb_cosmology_t cosmology(void) {
  return (cmb_cosmology_t){.hubble = REAL_C(67.4),
                           .omega_b = REAL_C(.0224),
                           .omega_c = REAL_C(.12),
                           .tau = REAL_C(.054),
                           .sum_mnu = active_sum_ev,
                           .neff = heated_neff,
                           .helium_y = REAL_C(.245),
                           .temperature = REAL_C(2.7255),
                           .accuracy = 1.,
                           .neutrino_hierarchy = CAMB_NU_NORMAL,
                           .sterile_mass_ev = sterile_effective_ev};
}

enum { late_points = 1201, early_points = 200, total_points = late_points + early_points };
static const real_t initial_a = REAL_C(1.e-8);

static int density_groups(void) {
  const real_t tolerance = 64. * REAL_EPSILON;
  cmb_cosmology_t c = cosmology();
  camb_neutrino_density_t d = {.omega_nu = REAL_C(.0045),
                               .massless = REAL_C(.046),
                               .count = 2,
                               .share_delta_neff = 1,
                               .group = {{2, 0., REAL_C(.4)}, {1, 0., REAL_C(.6)}}};
  camb_neutrino_partition_t p;
  if (camb_neutrino_from_density(&d, c.temperature, &p, &c.sum_mnu, &c.neff) || p.species != CAMB_ACTIVE_NEUTRINOS ||
      p.count != d.count || p.massless_neff != 0. || real_fabs(c.neff - usual_neff) > tolerance ||
      p.group[0].degeneracy != 2. * p.group[1].degeneracy ||
      real_fabs(p.group[0].density_mass_ev / p.group[1].density_mass_ev - REAL_RATIO(2, 3)) > tolerance)
    return 1;
  c.neutrino_hierarchy = CAMB_NU_EXPLICIT;
  c.neutrino_partition = &p;
  c.sterile_mass_ev = 0.;
  cmb_history_t h = {0};
  if (cmb_history_build_early(&c, late_points, initial_a, early_points, &h)) return 1;
  int failure = h.neutrino_count != p.count ||
                real_fabs(h.summary.omega_nu_massive_today / d.omega_nu - 1.) > tolerance ||
                h.summary.omega_nu_massless != 0.;
  cmb_history_release(&h);
  if (failure) return 1;

  /* Read the physical densities and individual degeneracies in camb166.ini. */
  d = (camb_neutrino_density_t){.omega_nu = REAL_C(.00064486657),
                                .massless = REAL_C(2.0313333333333),
                                .count = 1,
                                .group = {{1, REAL_C(1.01466666666667), 1.}}};
  if (camb_neutrino_from_density(&d, c.temperature, &p, &c.sum_mnu, &c.neff) || p.count != d.count ||
      p.massless_neff != d.massless || p.group[0].degeneracy != d.group[0].degeneracy ||
      real_fabs(c.neff - usual_neff) > rounding)
    return 1;
  if (cmb_history_build_early(&c, late_points, initial_a, early_points, &h)) return 1;
  failure = h.neutrino_count != p.count || real_fabs(h.summary.omega_nu_massive_today / d.omega_nu - 1.) > tolerance;
  cmb_history_release(&h);
  d.omega_nu = .5 * data.camb_neutrino.density_cutoff;
  return failure || camb_neutrino_from_density(&d, c.temperature, &p, &c.sum_mnu, &c.neff) || p.count || p.species ||
         c.sum_mnu != 0. || real_fabs(c.neff - usual_neff) > rounding || c.neff != p.massless_neff;
}

static int invalid_density(void) {
  const real_t temperature = REAL_C(2.7255);
  camb_neutrino_density_t d = {.omega_nu = REAL_C(.001), .massless = 2., .count = 1, .group = {{1, 1., .5}}};
  camb_neutrino_partition_t p = {.massless_neff = usual_neff};
  real_t sum = active_sum_ev, eff = heated_neff;
  if (!camb_neutrino_from_density(&d, temperature, &p, &sum, &eff)) return 1;
  d.group[0].fraction = 1.;
  d.group[0].degeneracy = NAN;
  if (!camb_neutrino_from_density(&d, temperature, &p, &sum, &eff)) return 1;
  d.share_delta_neff = 1;
  d.count = CAMB_MAX_NU_STATES + 1;
  if (!camb_neutrino_from_density(&d, temperature, &p, &sum, &eff) || p.massless_neff != usual_neff ||
      sum != active_sum_ev || eff != heated_neff)
    return 1;
  camb_neutrino_settings_t settings = {.hierarchy = CAMB_NU_EXPLICIT, .partition = &p};
  camb_neutrino_partition_t result;
  return !camb_neutrino_partition(settings, 0., eff, &result) ||
         !camb_neutrino_partition(settings, sum, usual_neff, &result) ||
         camb_neutrino_partition(settings, 0., usual_neff, &result);
}

static int thermal_groups(void) {
  const cmb_cosmology_t c = cosmology();
  const real_t omega_nu = REAL_C(.00447904746623717), density_tolerance = REAL_C(1.e-11);
  cmb_history_t h = {0};
  if (cmb_history_build_early(&c, late_points, initial_a, early_points, &h)) return 1;
  int failure = h.neutrino_count != CAMB_MAX_NU_STATES ||
                real_fabs(h.summary.omega_nu_massive_today - omega_nu) > density_tolerance ||
                real_fabs(h.summary.omega_nu_massless) > rounding;
  for (size_t j = 0; j < h.count; ++j) {
    const late_point_t* point = h.background + j;
    real_t density = 0., pressure = 0.;
    for (unsigned i = 0; i < h.neutrino_count; ++i) {
      const cmb_massive_state_t* group = h.neutrinos + i;
      density += group->weight * group->thermal[j].density;
      pressure += group->weight * group->thermal[j].pressure;
    }
    if (!(real_fabs(density * h.massive_per_photon * point->rho_gamma / point->rho_nu - 1.) < rounding &&
          real_fabs(pressure * h.massive_per_photon * point->rho_gamma / point->p_nu - 1.) < rounding)) {
      failure = 1;
      break;
    }
  }
  cmb_history_release(&h);
  return failure;
}

static int consistent(real_t a, real_t b) {
  const real_t tolerance = REAL_C(2.e-10);
  return real_fabs(a - b) <= tolerance * real_fmax(1., real_fabs(a));
}

/* Reversing the groups exchanges their offsets and changes which momentum
 * hierarchies are shifted at each transition. The observables must agree. */
static int group_order(void) {
  const cmb_cosmology_t c = cosmology();
  const real_t k = REAL_C(.003), step_scale = .5;
  cmb_history_t h = {0};
  camb_scalar_sample_t* s = calloc(2 * total_points, sizeof *s);
  camb_tensor_source_t* t = calloc(2 * total_points, sizeof *t);
  int failed = 1;
  if (!s || !t || cmb_history_build_early(&c, late_points, initial_a, early_points, &h) ||
      h.neutrino_count != CAMB_MAX_NU_STATES)
    goto done;
  h.radiation = CAMB_RADIATION_CMB;
  for (int integrate = 0; integrate <= 1; ++integrate) {
    h.integrate_massive = integrate;
    for (size_t run = 0; run < 2; ++run) {
      if (camb_scalar_evolve(&c, &h, k, CAMB_ADIABATIC, step_scale, s + run * h.count) ||
          camb_tensor_evolve(&c, &h, k, step_scale, t + run * h.count))
        goto done;
      cmb_massive_state_t first = h.neutrinos[0];
      h.neutrinos[0] = h.neutrinos[h.neutrino_count - 1];
      h.neutrinos[h.neutrino_count - 1] = first;
    }
    for (size_t j = 0; j < h.count; ++j) {
      const camb_scalar_sample_t *x = s + j, *y = x + h.count;
      if (!consistent(x->massive.density, y->massive.density) || !consistent(x->massive.flux, y->massive.flux) ||
          !consistent(x->massive.shear_dot, y->massive.shear_dot) || !consistent(x->weyl, y->weyl) ||
          !consistent(x->weyl_dot, y->weyl_dot) || !consistent(t[j].shear, t[j + h.count].shear) ||
          !consistent(t[j].polter, t[j + h.count].polter)) {
        fprintf(stderr, "Neutrino ordering changed mode at a=%s\n", REAL_TEXT(h.background[j].a));
        goto done;
      }
    }
  }
  failed = 0;
done:
  cmb_history_release(&h);
  free(s);
  free(t);
  return failed;
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {TEST_CASE(hierarchy_partition), TEST_CASE(invalid_masses), TEST_CASE(density_groups),
                               TEST_CASE(invalid_density),     TEST_CASE(thermal_groups), TEST_CASE(group_order)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
