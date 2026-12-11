/* Port of CAMB initialv and derivsv from equations.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_vector.h>
#include <cmb/cmb_projection.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>

int camb_vector_initial(real_t k, real_t eta, real_t matter_time, real_t neutrino_fraction, real_t cdm_fraction,
                        real_t shear_seed, real_t magnetic_stress, camb_vector_initial_t* out) {
  real_t rv = neutrino_fraction, rc = cdm_fraction, m = matter_time;
  real_t x, photons, compensation, baryon_term;
  camb_vector_initial_t result;

  if (!out || !real_isfinite(k) || k <= 0. || !real_isfinite(eta) || eta <= 0. || !real_isfinite(m) || m < 0. ||
      !(rv > 0. && rv < 1.) || !(rc >= 0. && rc <= 1.) || !real_isfinite(shear_seed) || !real_isfinite(magnetic_stress))
    return 1;
  x = k * eta;
  photons = 1. - rv;
  compensation = REAL_C(1.) / rv - 1.;
  baryon_term = .75 * m * (1. - rc) / photons * (1. + .25 * m * (3. * rc - 2. - rv) / photons);
  result.matter.shear = shear_seed * (1. - 7.5 * m / (4. * rv + 15.)) -
                        (REAL_C(45.) / 14.) * x * magnetic_stress * photons / (4. * rv + 15.);
  result.matter.photon_flux =
      shear_seed / 3. * (4. * rv + 5.) / photons * (1. - baryon_term) - .5 * x * magnetic_stress;
  result.matter.baryon_velocity = .75 * result.matter.photon_flux;
  result.massless[0] =
      -shear_seed / 3. * (4. * rv + 5.) / rv + x * x * shear_seed / (6. * rv) + .5 * x * compensation * magnetic_stress;
  result.massless[1] = -(REAL_C(2.) / 3.) * x * shear_seed / rv - compensation * magnetic_stress;
  result.massless[2] = -(REAL_C(3.) / 7.) * x * magnetic_stress * compensation;
  *out = result;
  return 0;
}

/** Evaluate vector intensity multipole derivatives starting at ell=2.
 * @param k Physical wavenumber in Mpc^-1.
 * @param eta Conformal time in Mpc.
 * @param shear Vector metric shear.
 * @param flux Dipole flux term (photon flux or neutrino ell=1 moment).
 * @param opacity Thomson scattering opacity in Mpc^-1 (0 for neutrinos).
 * @param polter Quadrupole polarization source term P (0 for neutrinos).
 * @param y Input multipoles starting at ell=2 with count entries.
 * @param count Number of multipoles (at least 2).
 * @param out Output derivatives with count entries.
 */
static void intensity(real_t k, real_t eta, real_t shear, real_t flux, real_t opacity, real_t polter, const real_t* y,
                      size_t count, real_t* out) {
  out[0] = k * ((REAL_C(2.) / 5.) * flux + (REAL_C(8.) / 15.) * (shear - y[1])) - opacity * (y[0] - polter);
  for (size_t i = 1; i + 1 < count; ++i) {
    real_t ell = (real_t)i + 2.;

    out[i] = k * ell / (2. * ell + 1.) * (y[i - 1] - (ell + 2.) / (ell + 1.) * y[i + 1]) - opacity * y[i];
  }
  real_t ell = (real_t)count + 1.;

  out[count - 1] = k * ell / (ell - 1.) * y[count - 2] - ((ell + 2.) / eta + opacity) * y[count - 1];
}

/** Evaluate coupled vector E- and B-mode polarization derivatives starting at ell=2.
 * @param k Physical wavenumber in Mpc^-1.
 * @param opacity Thomson scattering opacity in Mpc^-1.
 * @param polter Quadrupole polarization source term P.
 * @param h Input vector hierarchy slices.
 * @param dot Output vector hierarchy derivative slices.
 */
static void polarization(real_t k, real_t opacity, real_t polter, const camb_vector_hierarchy_t* h,
                         const camb_vector_derivatives_t* dot) {
  const real_t *e = h->electric, *b = h->magnetic;
  size_t count = h->polarization;

  for (size_t i = 0; i + 1 < count; ++i) {
    real_t ell = (real_t)i + 2.;
    real_t factor = k / (2. * ell + 1.);
    real_t upper = (ell + 3.) * ell * equation_spin_two_factor(ell) / ((ell + 1.) * (ell + 1.) * (ell + 1.));
    real_t mix = 2. * k / (equation_ell_factor(ell));

    dot->electric[i] = -opacity * e[i] + mix * b[i] - factor * upper * e[i + 1];
    dot->magnetic[i] = -opacity * b[i] - mix * e[i] - factor * upper * b[i + 1];
    if (i) {
      dot->electric[i] += factor * ell * e[i - 1];
      dot->magnetic[i] += factor * ell * b[i - 1];
    } else {
      dot->electric[i] += opacity * polter;
    }
  }
  dot->electric[count - 1] = dot->magnetic[count - 1] = 0.;
}

int camb_vector_rhs(real_t k, real_t eta, real_t magnetic_stress, const camb_vector_background_t* background,
                    const camb_vector_matter_t* matter, const camb_vector_hierarchy_t* h, int tight_coupling,
                    camb_vector_matter_t* matter_dot, const camb_vector_derivatives_t* dot,
                    camb_vector_source_t* source) {
  real_t hubble, opacity, photon_baryon, pig, polter, stress;
  real_t velocity, shear, flux;

  if (!background || !matter || !h || !matter_dot || !dot || !source || !real_isfinite(k) || k <= 0. ||
      !real_isfinite(eta) || eta <= 0. || !real_isfinite(magnetic_stress) || !(background->baryon_density > 0.) ||
      !(background->photon_density > 0.) || !real_isfinite(background->conformal_hubble) ||
      !real_isfinite(background->opacity) || background->opacity < 0. ||
      (tight_coupling && background->opacity == 0.) || !h->massless || h->neutrinos < 3 || !dot->massless)
    return 1;
  hubble = background->conformal_hubble;
  opacity = background->opacity;
  photon_baryon = background->photon_density / background->baryon_density;
  velocity = matter->baryon_velocity;
  shear = matter->shear;
  flux = matter->photon_flux;
  if (tight_coupling) {
    real_t inertia = (REAL_C(4.) / 3.) * photon_baryon;
    real_t denom = 1. + inertia;
    real_t accel = (hubble * hubble - background->total_pressure) / 2.;

    pig = (REAL_C(32.) / 45.) * (k / opacity) * (velocity + shear);
    polter = .25 * pig;
    matter_dot->baryon_velocity = (-hubble * velocity - (REAL_C(3.) / 8.) * inertia * k * (magnetic_stress + pig) -
                                   inertia / denom / opacity *
                                       (.75 * k * hubble * inertia * inertia / denom * magnetic_stress +
                                        velocity * (2. * inertia * hubble * hubble / denom + accel))) /
                                  denom;
    matter_dot->photon_flux =
        -.5 * k * (pig + magnetic_stress) - (matter_dot->baryon_velocity + hubble * velocity) / photon_baryon;
  } else {
    if (!h->temperature || !h->electric || !h->magnetic || h->photons < 2 || h->polarization < 2 || !dot->temperature ||
        !dot->electric || !dot->magnetic)
      return 1;
    real_t drag = opacity * ((REAL_C(4.) / 3.) * velocity - flux);

    pig = h->temperature[0];
    polter = equation_polarization_source(pig, h->electric[0]);
    matter_dot->baryon_velocity = -hubble * velocity - photon_baryon * (drag + .5 * k * magnetic_stress);
    matter_dot->photon_flux = -.5 * k * pig + drag;
    intensity(k, eta, shear, flux, opacity, polter, h->temperature, h->photons, dot->temperature);
    polarization(k, opacity, polter, h, dot);
  }
  dot->massless[0] = -.5 * k * h->massless[1];
  intensity(k, eta, shear, h->massless[0], 0., 0., h->massless + 1, h->neutrinos - 1, dot->massless + 1);
  stress = background->photon_density * (pig + magnetic_stress) + background->massless_density * h->massless[1];
  matter_dot->shear = -2. * hubble * shear - stress / k;
  *source = (camb_vector_source_t){velocity + shear, matter_dot->shear, polter};
  return !real_isfinite(matter_dot->shear) || !real_isfinite(matter_dot->baryon_velocity) ||
         !real_isfinite(matter_dot->photon_flux);
}

int camb_vector_transfer(unsigned ell, real_t k, const cmb_history_t* history, const camb_vector_source_t* source,
                         size_t count, camb_vector_transfer_t* out) {
  real_t previous[3] = {0}, sum[3] = {0}, today;

  if (!history || !history->background || !history->thermo || !source || !out || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || count < 2 || history->count != count || !real_isfinite(k) || k <= 0.)
    return 1;
  today = history->background[count - 1].eta;
  for (size_t i = 0; i < count; ++i) {
    const thermo_point_t* thermo = history->thermo + i;
    real_t eta = history->background[i].eta, x = k * (today - eta);
    real_t over_x, over_x2, derivative_over_x, value[3];
    real_t polarization = 7.5 * source[i].polter * thermo->visibility_mpc_inv;

    if (!real_isfinite(x) || !real_isfinite(eta) || eta < 0. || (i && eta <= history->background[i - 1].eta)) return 1;
    if (x < CAMB_BESSEL_SMALL_ARGUMENT_THRESHOLD) {
      over_x2 = REAL_C(1.) / 15.;
      for (unsigned j = 3; j <= ell && over_x2 != 0.; ++j) over_x2 *= x / (REAL_C(2.) * j + REAL_C(1.));
      over_x = x * over_x2;
      derivative_over_x = ell * over_x2;
    } else {
      real_t j, next;
      if (cmb_spherical_bessel(ell, x, &j) || cmb_spherical_bessel(ell + 1, x, &next)) return 1;
      over_x = j / x;
      over_x2 = over_x / x;
      derivative_over_x = ell * over_x2 - next / x;
    }
    /* Move the visibility derivative onto j_l(x)/x. */
    value[0] =
        4. * (source[i].velocity_plus_shear * thermo->visibility_mpc_inv + source[i].shear_dot * thermo->transmission) *
            over_x +
        polarization * (derivative_over_x - over_x2);
    value[1] = polarization * (derivative_over_x + over_x2);
    value[2] = -polarization * over_x;
    for (size_t j = 0; j < 3; ++j) {
      if (!real_isfinite(value[j])) return 1;
      if (i) sum[j] += .5 * (eta - history->background[i - 1].eta) * (previous[j] + value[j]);
      previous[j] = value[j];
    }
  }
  camb_vector_transfer_t result = {sum[0] * real_sqrt(equation_ell_factor(ell) / 32.),
                                   sum[1] * real_sqrt(equation_spin_two_factor(ell) / 32.),
                                   sum[2] * real_sqrt(equation_spin_two_factor(ell) / 32.)};

  if (!real_isfinite(result.t) || !real_isfinite(result.e) || !real_isfinite(result.b)) return 1;
  *out = result;
  return 0;
}
