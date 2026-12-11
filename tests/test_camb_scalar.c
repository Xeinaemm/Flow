#include <camb/camb_flat_projection.h>
#include <camb/camb_scalar.h>
#include <camb/camb_scalar_evolution.h>
#include <helpers/real_io.h>
#include <helpers/test_camb_reference.h>
#include <helpers/test_cases.h>
#include <stdio.h>
#include <stdlib.h>

/* Cross-check the fused recurrence on both sides of the turning point,
 * at the observer, and with lensing endpoints inside history intervals. */
static int flat_band(void) {
  const real_t distances[] = {7100., 2600., REAL_C(2508.1), REAL_C(1250.4), REAL_C(511.9), 100.,
                              20.,   2.5,   REAL_C(.51),    REAL_C(.49),    REAL_C(.01),   0.};
  enum { n = sizeof distances / sizeof distances[0], lmax = 2600 };
  late_point_t axis[n] = {0};
  thermo_point_t thermo[n] = {0};
  scalar_temperature_terms_t sources[n];
  real_t weyl[n], polter[n];
  cmb_history_t history = {.count = n, .background = axis, .thermo = thermo};
  camb_mode_transfer_t nodes[lmax - 1] = {0};
  camb_matter_amplitude_t lens[lmax - 1] = {0};
  for (int i = 0; i < n; ++i) {
    axis[i].eta = 7200. - distances[i];
    thermo[i].transmission = REAL_C(.8);
    thermo[i].visibility_mpc_inv = REAL_C(.01);
    sources[i] = (scalar_temperature_terms_t){REAL_C(.1), REAL_C(.2), -REAL_C(.4), REAL_C(.001)};
    polter[i] = REAL_C(.01) * (REAL_C(1.) + i);
    weyl[i] = -REAL_C(.1) + REAL_C(.002) * i;
  }
  if (camb_project_flat_band(&history, 1., sources, polter, weyl, 200., lmax, nodes, lens, 1, 0) ||
      camb_project_flat_band(&history, 1., NULL, NULL, weyl, 200., lmax, NULL, lens, 1, 1))
    return 1;
  if (!camb_project_flat_band(NULL, 1., sources, polter, weyl, 200., lmax, nodes, lens, 1, 0) ||
      !camb_project_flat_band(&history, 1., sources, NULL, weyl, 200., lmax, nodes, lens, 1, 0) ||
      !camb_project_flat_band(&history, 1., NULL, NULL, NULL, 200., lmax, NULL, lens, 1, 0) ||
      !camb_project_flat_band(&history, 1., sources, polter, weyl, 200., ANGULAR_GRID_MAX_ELL + 1, nodes, lens, 1, 0))
    return 1;
  const int orders[] = {2, 3, 7, 19, 20, 99, 100, 511, 512, 1250, 2508, 2600};
  for (size_t i = 0; i < sizeof orders / sizeof orders[0]; ++i) {
    int l = orders[i], j = l - 2;
    real_t t, e, p;
    if (cmb_temperature_transfer(l, 1., &history, sources, n, &t) ||
        cmb_polarization_transfer(l, 1., &history, polter, n, &e) ||
        cmb_lensing_transfer(l, 1., &history, 200., weyl, n, &p) ||
        !(real_fabs(nodes[j].t - t) < REAL_C(1e-12) * (1. + real_fabs(t))) ||
        !(real_fabs(nodes[j].e - e) < REAL_C(1e-12) * (1. + real_fabs(e))) ||
        !(real_fabs(lens[j].lqc - p) < REAL_C(1e-12) * (1. + real_fabs(p))) || lens[j].gr != lens[j].lqc)
      return 1;
  }
  return 0;
}

static int integrated_scalar(void) {
  const cmb_cosmology_t cosmology = camb_reference_cosmology(REAL_C(.054), REAL_C(.06));
  const size_t count = 801;
  const real_t k[] = {REAL_C(.001), REAL_C(.0015), REAL_C(.002)};
  const int ells[] = {10, 20};
  const transfer_power_t powers[] = {
      {REAL_C(2e-9), 0., REAL_C(1e-9), 0.}, {REAL_C(2e-9), 0., REAL_C(1e-9), 0.}, {REAL_C(2e-9), 0., REAL_C(1e-9), 0.}};
  angular_result_t spectra[2];
  camb_lensing_power_t lensing[2];
  cmb_point_t lensed_lqc[5], lensed_gr[5];
  cmb_history_t history = {0};
  camb_scalar_sample_t* coarse = calloc(count, sizeof *coarse);
  camb_scalar_sample_t* fine = calloc(count, sizeof *fine);
  scalar_temperature_terms_t* temperature = calloc(count, sizeof *temperature);
  real_t* polter = calloc(count, sizeof *polter);
  real_t* photon = calloc(count * CAMB_PHOTON_MULTIPOLE_COUNT, sizeof *photon);
  real_t t_coarse, e_coarse, t_fine, e_fine;
  int rc = 1;

  if (!coarse || !fine || !temperature || !polter || !photon || cmb_history_build(&cosmology, count, &history) ||
      camb_scalar_evolve(&cosmology, &history, REAL_C(.002), CAMB_ADIABATIC, 1., coarse) ||
      camb_scalar_evolve_photons(&cosmology, &history, REAL_C(.002), CAMB_ADIABATIC, .5, fine,
                                 CAMB_PHOTON_MULTIPOLE_COUNT, photon))
    goto out_free;
  const real_t* late_photon = photon + (count - 1) * CAMB_PHOTON_MULTIPOLE_COUNT;
  if (photon[3] != 0. || late_photon[3] == 0. || !real_isfinite(late_photon[16])) goto out_free;
  for (size_t ell = 0; ell < 3; ++ell)
    if (late_photon[ell] != fine[count - 1].photon[ell]) goto out_free;
  const camb_scalar_sample_t *a = coarse + count - 1, *b = fine + count - 1;

  if (real_fabs(b->matter.cdm_contrast) < 1. || real_fabs(b->massive.density) < 1. ||
      real_fabs(a->matter.cdm_contrast / b->matter.cdm_contrast - 1.) > REAL_C(1e-4) ||
      real_fabs(a->massive.density / b->massive.density - 1.) > REAL_C(1e-4))
    goto out_free;
  if (camb_scalar_sources(&history, REAL_C(.002), coarse, temperature, polter) ||
      cmb_temperature_transfer(20, REAL_C(.002), &history, temperature, count, &t_coarse) ||
      cmb_polarization_transfer(20, REAL_C(.002), &history, polter, count, &e_coarse) ||
      camb_scalar_sources(&history, REAL_C(.002), fine, temperature, polter) ||
      cmb_temperature_transfer(20, REAL_C(.002), &history, temperature, count, &t_fine) ||
      cmb_polarization_transfer(20, REAL_C(.002), &history, polter, count, &e_fine) ||
      real_fabs(t_fine) < REAL_C(1e-6) || real_fabs(e_fine) < REAL_C(1e-8) ||
      real_fabs(t_coarse / t_fine - 1.) > REAL_C(1e-3) || real_fabs(e_coarse / e_fine - 1.) > REAL_C(1e-3))
    goto out_free;
  if (camb_scalar_spectra_lensing(&cosmology, &history, ells, 2, k, powers, 3, 1., spectra, lensing)) goto out_free;
  for (size_t i = 0; i < 2; ++i) {
    angular_power_t gr = spectra[i].gr_dl, lqc = spectra[i].lqc_dl;

    if (spectra[i].ell != ells[i] || !(gr.tt > 0.) || !(gr.ee > 0.) || gr.te == 0. || gr.bb != 0. || lqc.bb != 0. ||
        real_fabs(lqc.tt / gr.tt - 2.) > REAL_C(1e-13) || real_fabs(lqc.ee / gr.ee - 2.) > REAL_C(1e-13) ||
        real_fabs(lqc.te / gr.te - 2.) > REAL_C(1e-13) || !(lensing[i].gr_phi_phi > 0.) ||
        real_fabs(lensing[i].lqc_phi_phi / lensing[i].gr_phi_phi - 2.) > REAL_C(1e-13) ||
        !(real_fabs(lensing[i].cross.lqc_phi_t / lensing[i].cross.gr_phi_t - 2.) < REAL_C(1e-12)) ||
        !(real_fabs(lensing[i].cross.lqc_phi_e / lensing[i].cross.gr_phi_e - 2.) < REAL_C(1e-12)))
      goto out_free;
  }
  if (camb_scalar_lensed(&cosmology, &history, k, powers, 3, 20, 4, 1., 0, lensed_lqc, lensed_gr)) goto out_free;
  for (int ell = 2; ell <= 4; ++ell) {
    const cmb_point_t *lqc = lensed_lqc + ell, *gr = lensed_gr + ell;

    if (!(gr->tt > 0.) || !(gr->ee > 0.) || !(gr->bb > 0.) || !(gr->phi_phi > 0.) ||
        real_fabs(lqc->phi_phi / gr->phi_phi - 2.) > REAL_C(1e-13) || real_fabs(lqc->bb / gr->bb - 4.) > REAL_C(.02)) {
      fprintf(stderr, "Native lensed scalar spectrum failed at ell=%d\n", ell);
      goto out_free;
    }
  }
  rc = 0;
out_free:
  free(photon);
  cmb_history_release(&history);
  free(polter);
  free(temperature);
  free(fine);
  free(coarse);
  return rc;
}

static int dark_energy_fluid(void) {
  const cmb_cosmology_t model = camb_reference_cosmology(0., 0.);
  cmb_history_t history = {0};
  camb_scalar_sample_t* samples = NULL;
  real_t coarse;
  int rc = 1;

  if (camb_cmb_history_build_cpl(&model, -REAL_C(.85), REAL_C(.3), 1001, 0., 0, &history)) goto out_free;
  samples = calloc(history.count, sizeof *samples);
  if (!samples || camb_scalar_evolve(&model, &history, REAL_C(.002), CAMB_ADIABATIC, 1., samples)) goto out_free;
  coarse = samples[history.count - 1].dark_energy_contrast;
  if (samples[0].dark_energy_contrast != 0. ||
      camb_scalar_evolve(&model, &history, REAL_C(.002), CAMB_ADIABATIC, .5, samples))
    goto out_free;
  real_t fine = samples[history.count - 1].dark_energy_contrast;

  if (!(real_fabs(fine) > REAL_C(1e-5)) || real_fabs(coarse / fine - 1.) > REAL_C(1e-3)) goto out_free;
  cmb_history_release(&history);
  /* w crosses -1 at a=1/2. PPF Gamma replaces the fluid velocity. */
  if (camb_cmb_history_build_cpl(&model, -REAL_C(1.2), REAL_C(.4), 1001, 0., 0, &history) ||
      camb_scalar_evolve(&model, &history, REAL_C(.002), CAMB_ADIABATIC, 1., samples))
    goto out_free;
  coarse = samples[history.count - 1].dark_energy_gamma;
  if (camb_scalar_evolve(&model, &history, REAL_C(.002), CAMB_ADIABATIC, .5, samples)) goto out_free;
  fine = samples[history.count - 1].dark_energy_gamma;
  if (!(real_fabs(fine) > REAL_C(1e-8)) || real_fabs(coarse / fine - 1.) > REAL_C(1e-3)) goto out_free;
  rc = 0;
out_free:
  free(samples);
  cmb_history_release(&history);
  return rc;
}

static int nonlinear_lensing(void) {
  const cmb_cosmology_t model = camb_reference_cosmology(0., 0.);
  const real_t k[] = {REAL_C(.003), REAL_C(.03), REAL_C(.3)};
  const int ell = 20;
  const transfer_power_t powers[] = {{REAL_C(2.1e-9), 0., REAL_C(1e-19), 0.},
                                     {REAL_C(2.1e-9), 0., REAL_C(1e-19), 0.},
                                     {REAL_C(2.1e-9), 0., REAL_C(1e-19), 0.}};
  cmb_history_t history = {0};
  camb_lensing_power_t linear, nonlinear;
  angular_result_t a, b;
  int rc = 1;

  if (cmb_history_build_early(&model, 1001, REAL_C(1e-8), 400, &history)) goto out_free;
  const size_t epochs[] = {history.count * 3 / 4, history.count - 1};

  if (camb_scalar_spectra_lensing(&model, &history, &ell, 1, k, powers, 3, 1., &a, &linear) ||
      camb_scalar_spectra_halofit(&model, &history, &ell, 1, k, powers, 3, 1., epochs, 2, CAMB_HALOFIT_TAKAHASHI, &b,
                                  &nonlinear) ||
      a.lqc_cl.tt != b.lqc_cl.tt || a.lqc_cl.ee != b.lqc_cl.ee || a.lqc_cl.te != b.lqc_cl.te ||
      linear.gr_phi_phi != nonlinear.gr_phi_phi ||
      real_fabs(nonlinear.lqc_phi_phi / linear.lqc_phi_phi - 1.) < REAL_C(1e-8))
    goto out_free;
  rc = 0;
out_free:
  cmb_history_release(&history);
  return rc;
}

static int acoustic_mode(void) {
  const cmb_cosmology_t cosmology = camb_reference_cosmology(REAL_C(.054), REAL_C(.06));
  const size_t count = 1401, prefix = 400;
  const real_t k = REAL_C(.1);
  cmb_history_t history = {0};
  camb_scalar_sample_t* samples = calloc(count + prefix, sizeof *samples);
  real_t coarse, fine;
  int rc = 1;

  if (!samples || cmb_history_build_early(&cosmology, count, REAL_C(1e-8), prefix, &history) ||
      !(k * history.background[prefix].eta > REAL_C(.1)) ||
      camb_scalar_evolve(&cosmology, &history, k, CAMB_ADIABATIC, 1., samples))
    goto out_free;
  coarse = samples[history.count - 1].matter.cdm_contrast;
  if (camb_scalar_evolve(&cosmology, &history, k, CAMB_ADIABATIC, .5, samples)) goto out_free;
  fine = samples[history.count - 1].matter.cdm_contrast;
  if (!real_isfinite(coarse) || !(real_fabs(fine) > 1.) || real_fabs(coarse / fine - 1.) > REAL_C(1e-3)) goto out_free;
  rc = 0;
out_free:
  cmb_history_release(&history);
  free(samples);
  return rc;
}

static int camb_reference(void) {
  /* CAMB, z=0, accuracy and lAccuracyBoost=2. The table stores
   * density/k^2 and k^2*Weyl/k^2; restore density at the same k.
   * Tolerances record the current error envelope, not production parity.
   */
  static const struct {
    real_t k, cdm, baryon, weyl, tolerance;
  } reference[] = {
      {REAL_C(.0021260541696101428), REAL_C(84.738695574358545), REAL_C(84.733696336755216),
       -REAL_C(.44554507732391357), REAL_C(.001)},
      {REAL_C(.020171439792960887), REAL_C(3548.7877049034655), REAL_C(3531.2134423198627), -REAL_C(.20712266862392426),
       REAL_C(.001)},
      {REAL_C(.099339599907398227), REAL_C(16264.167226672615), REAL_C(16191.701420669606),
       -REAL_C(.039141941815614700), REAL_C(.001)},
  };
  const cmb_cosmology_t cosmology = camb_reference_cosmology(REAL_C(.054), 0.);
  const size_t count = 4001, prefix = 800;
  cmb_history_t history = {0};
  camb_scalar_sample_t* samples = calloc(count + prefix, sizeof *samples);
  int rc = 1;

  if (!samples || cmb_history_build_early(&cosmology, count, REAL_C(1e-8), prefix, &history)) goto out_free;
  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    if (camb_scalar_evolve(&cosmology, &history, reference[i].k, CAMB_ADIABATIC, .5, samples)) goto out_free;

    const camb_scalar_sample_t* row = samples + history.count - 1;
    real_t residual = real_fmax(real_fabs(row->matter.cdm_contrast / reference[i].cdm - 1.),
                                real_fmax(real_fabs(row->matter.baryon_contrast / reference[i].baryon - 1.),
                                          real_fabs(row->weyl / reference[i].weyl - 1.)));

    printf("CAMB transfer k=%s max relative residual=%s\n", REAL_TEXT(reference[i].k), REAL_TEXT(residual));
    if (!(residual <= reference[i].tolerance)) goto out_free;
  }
  rc = 0;
out_free:
  cmb_history_release(&history);
  free(samples);
  return rc;
}

static int initial_conditions(void) {
  const camb_hierarchy_mode_t mode = {.k = REAL_C(.1), .curvature = 0., .radial_inverse = 0.};
  const real_t weights[CAMB_SCALAR_INITIAL_COUNT] = {-2., 3., 0., 0., 0.};
  camb_scalar_initial_t adiabatic, cdm, baryon, density, velocity, mixed;
  const real_t eta = REAL_C(.1), matter_time = REAL_C(.02), rv = REAL_C(.4), rc = REAL_C(.8);
  const real_t x2 = REAL_C(.0001);

  if (camb_scalar_initial(&mode, eta, matter_time, rv, rc, CAMB_ADIABATIC, NULL, &adiabatic) ||
      camb_scalar_initial(&mode, eta, matter_time, rv, rc, CAMB_CDM_ISOCURVATURE, NULL, &cdm) ||
      camb_scalar_initial(&mode, eta, matter_time, rv, rc, CAMB_BARYON_ISOCURVATURE, NULL, &baryon) ||
      camb_scalar_initial(&mode, eta, matter_time, rv, rc, CAMB_NEUTRINO_DENSITY_ISOCURVATURE, NULL, &density) ||
      camb_scalar_initial(&mode, eta, matter_time, rv, rc, CAMB_NEUTRINO_VELOCITY_ISOCURVATURE, NULL, &velocity) ||
      camb_scalar_initial(&mode, eta, matter_time, rv, rc, CAMB_ADIABATIC, weights, &mixed))
    return 1;
  if (real_fabs(adiabatic.photon[0] - x2 * REAL_C(.996) / 3.) > REAL_C(1e-14) ||
      real_fabs(adiabatic.matter.eta_k + REAL_C(.0999996686746988)) > REAL_C(1e-14) ||
      adiabatic.matter.cdm_contrast != adiabatic.matter.baryon_contrast ||
      real_fabs(cdm.matter.cdm_contrast - cdm.matter.baryon_contrast - 1.) > REAL_C(1e-14) ||
      real_fabs(baryon.matter.baryon_contrast - baryon.matter.cdm_contrast - 1.) > REAL_C(1e-14) ||
      real_fabs((1. - rv) * density.photon[0] + rv * density.massless[0]) > REAL_C(1e-14) ||
      real_fabs(velocity.massless[3] - (REAL_C(3.) / 7.) * x2 / REAL_C(6.6)) > REAL_C(1e-14) ||
      real_fabs(mixed.matter.cdm_contrast - 2. * adiabatic.matter.cdm_contrast - 3. * cdm.matter.cdm_contrast) >
          REAL_C(1e-14))
    return 1;
  return 0;
}

static int camb_dark_energy_reference(void) {
  /* CAMB, z=0, massless neutrinos, reionization off, both accuracy
   * boosts set to 2. Columns are raw CDM, baryon and Weyl transfers.
   */
  static const struct {
    real_t w0, wa, transfer[3][3];
  } reference[] = {
      {-REAL_C(.85),
       REAL_C(.3),
       {{REAL_C(77.74402991008660), REAL_C(77.73903067248328), -REAL_C(.4095054864883423)},
        {REAL_C(3237.3720730183945), REAL_C(3219.8366681416992), -REAL_C(.1889369338750839)},
        {REAL_C(14835.760919664497), REAL_C(14763.417234568347), -REAL_C(.03570194914937019)}}},
      {-REAL_C(1.2),
       REAL_C(.4),
       {{REAL_C(86.25871693172273), REAL_C(86.25371769411942), -REAL_C(.4532165229320526)},
        {REAL_C(3614.4368852273997), REAL_C(3596.8577399999972), -REAL_C(.2109571993350983)},
        {REAL_C(16565.173058277087), REAL_C(16492.689982650885), -REAL_C(.039866853505373)}}},
  };
  const real_t k[] = {REAL_C(.0021260541696101428), REAL_C(.020171439792960887), REAL_C(.099339599907398227)};
  const cmb_cosmology_t model = camb_reference_cosmology(0., 0.);
  enum { count = 4001, prefix = 800 };
  cmb_history_t history = {0};
  camb_scalar_sample_t* samples = calloc(count + prefix, sizeof *samples);
  int rc = 1;

  if (!samples) return 1;
  for (size_t j = 0; j < sizeof reference / sizeof reference[0]; ++j) {
    real_t maximum = 0.;

    if (camb_cmb_history_build_cpl(&model, reference[j].w0, reference[j].wa, count, REAL_C(1e-8), prefix, &history))
      goto out_free;
    for (size_t i = 0; i < sizeof k / sizeof k[0]; ++i) {
      if (camb_scalar_evolve(&model, &history, k[i], CAMB_ADIABATIC, .5, samples)) goto out_free;
      const camb_scalar_sample_t* row = samples + history.count - 1;
      const real_t values[] = {row->matter.cdm_contrast, row->matter.baryon_contrast, row->weyl};

      for (size_t m = 0; m < sizeof values / sizeof values[0]; ++m) {
        real_t residual = real_fabs(values[m] / reference[j].transfer[i][m] - 1.);

        if (!(residual <= REAL_C(.001))) goto out_free;
        maximum = real_fmax(maximum, residual);
      }
    }
    printf(
        "CAMB CPL transfer w0=%s wa=%s max relative "
        "residual=%s\n",
        REAL_TEXT(reference[j].w0), REAL_TEXT(reference[j].wa), REAL_TEXT(maximum));
    cmb_history_release(&history);
  }
  rc = 0;
out_free:
  cmb_history_release(&history);
  free(samples);
  return rc;
}

/** Compare unlensed CAMB transfers integrated over the same finite band.
 */
static int camb_initial_angular_reference(void) {
  const cmb_cosmology_t cosmology = camb_reference_cosmology(REAL_C(.054), 0.);
  const int ell = 3;
  const real_t weights[] = {-1., REAL_C(.2), -REAL_C(.1), REAL_C(.03), REAL_C(.01)};
  const camb_scalar_initial_condition_t initial[] = {
      {.weights = weights},
      {.mode = CAMB_CDM_ISOCURVATURE},
  };
  const real_t reference[][3] = {
      {REAL_C(1.2138199783670207e-11), REAL_C(1.2692845760727883e-18), REAL_C(5.0332974042345845e-16)},
      {REAL_C(3.3866350765602248e-12), REAL_C(8.2319714122090338e-19), -REAL_C(1.2553394899053559e-15)},
  };
  enum { k_count = 33 };
  real_t k[k_count];
  transfer_power_t power[k_count];
  cmb_history_t history = {0};
  int rc = 1;

  if (cmb_history_build_early(&cosmology, 4001, REAL_C(1e-8), 800, &history)) return 1;
  for (size_t i = 0; i < k_count; ++i) {
    k[i] = REAL_C(.001) * real_exp(real_log(2.) * (real_t)i / (k_count - 1));
    real_t p = REAL_C(2.1e-9) * real_pow(k[i] / REAL_C(.05), -REAL_C(.035));
    power[i] = (transfer_power_t){.scalar = p, .gr_scalar = p};
  }
  for (size_t i = 0; i < sizeof initial / sizeof initial[0]; ++i) {
    angular_result_t out;
    if (camb_scalar_spectra_initial(&cosmology, &history, &ell, 1, k, power, k_count, 1., initial + i, &out, NULL) ||
        real_fabs(out.gr_cl.tt / reference[i][0] - 1.) > REAL_C(.015) ||
        real_fabs(out.gr_cl.ee / reference[i][1] - 1.) > REAL_C(.015) ||
        real_fabs(out.gr_cl.te / reference[i][2] - 1.) > REAL_C(.015))
      goto out;
  }
  rc = 0;
out:
  cmb_history_release(&history);
  return rc;
}

static int hierarchy_rhs(void) {
  const camb_hierarchy_mode_t mode = {.k = 1., .curvature = 0., .radial_inverse = .5};
  camb_scalar_background_t background = {
      .conformal_hubble = 2.,
      .cdm_density = 2.,
      .baryon_density = 1.,
      .photon_density = 1.,
      .opacity = 2.,
  };
  const camb_scalar_matter_t matter = {1., 1., 0., .25};
  const camb_scalar_stress_t additional = {2., -.5};
  const real_t photon[] = {2., .25, REAL_C(.1), REAL_C(.2)};
  const real_t polarization[] = {.25, REAL_C(.3)};
  const real_t neutrino[] = {1., .25, .5};
  camb_scalar_matter_t dot;
  camb_scalar_metric_t metric;
  real_t photon_dot[4], polarization_dot[2], neutrino_dot[3];

  if (camb_scalar_rhs(&mode, &background, &matter, &additional, photon, 4, polarization, 2, neutrino, 3, 0, 0, &dot,
                      &metric, photon_dot, polarization_dot, neutrino_dot))
    return 1;
  /* Total delta density is 6 and total flux is zero. */
  if (real_fabs(metric.expansion - 2.) > REAL_C(1e-14) || real_fabs(metric.shear - 2.) > REAL_C(1e-14) ||
      dot.eta_k != 0. || dot.cdm_contrast != -2. || dot.baryon_contrast != -2.25 ||
      real_fabs(dot.baryon_velocity + REAL_C(2.) / 3.) > REAL_C(1e-14) ||
      real_fabs(photon_dot[0] + REAL_C(35.) / 12.) > REAL_C(1e-14) ||
      real_fabs(photon_dot[1] - REAL_C(23.) / 30.) > REAL_C(1e-14) ||
      real_fabs(photon_dot[3] + REAL_C(.7)) > REAL_C(1e-14) ||
      real_fabs(polarization_dot[0] + REAL_C(.28)) > REAL_C(1e-14) ||
      real_fabs(polarization_dot[1] + .75) > REAL_C(1e-14) ||
      real_fabs(neutrino_dot[2] - REAL_C(7.) / 6.) > REAL_C(1e-14))
    return 1;

  /* Higher opacity suppresses the tight-coupling photon quadrupole. */
  background.opacity = 100.;
  if (camb_scalar_rhs(&mode, &background, &matter, &additional, photon, 2, NULL, 0, neutrino, 3, 1, 1, &dot, &metric,
                      photon_dot, NULL, neutrino_dot) ||
      real_fabs(metric.photon_quadrupole - REAL_C(.016)) > REAL_C(1e-14) ||
      real_fabs(neutrino_dot[2] - REAL_C(13.) / 6.) > REAL_C(1e-14))
    return 1;
  /* The dipole and baryon momentum equations exchange equal and
   * opposite momentum, including during tight coupling.
   */
  real_t photon_streaming = (photon[0] - 2. * metric.photon_quadrupole) / 3.;
  real_t baryon_drag =
      background.baryon_density * (dot.baryon_velocity + background.conformal_hubble * matter.baryon_velocity);
  real_t photon_drag = background.photon_density * (photon_dot[1] - photon_streaming);

  if (real_fabs(baryon_drag + photon_drag) > REAL_C(1e-14)) return 1;
  return 0;
}

static int curved_scalar_evolution(void) {
  const cmb_cosmology_t cosmology = {.hubble = REAL_C(67.4),
                                     .omega_b = REAL_C(.0224),
                                     .omega_c = REAL_C(.12),
                                     .tau = REAL_C(.054),
                                     .neff = REAL_C(3.046),
                                     .helium_y = REAL_C(.245),
                                     .temperature = REAL_C(2.7255)};
  static const real_t ref[][4] = {
      {REAL_C(.05), REAL_C(.002000631713005749), REAL_C(72.04533386230469), -REAL_C(1.7089820403271005e-6)},
      {-REAL_C(.05), REAL_C(.0020102423942963176), REAL_C(79.79178619384766), -REAL_C(1.8998870245923172e-6)},
      {REAL_C(.05), REAL_C(.002000631713005749), REAL_C(73.1641616821289), -REAL_C(1.7341343436783063e-6)},
      {-REAL_C(.05), REAL_C(.0020102423942963176), REAL_C(81.42850494384766), -REAL_C(1.9371032067283522e-6)},
  };
  enum { count = 4001 };
  camb_scalar_sample_t* sample = calloc(count, sizeof *sample);
  if (!sample) return 1;
  int failure = 0;
  for (size_t i = 0; i < sizeof ref / sizeof ref[0]; ++i) {
    cmb_history_t history = {0};
    real_t k = ref[i][1];
    if (camb_cmb_history_build_curved(&cosmology, ref[i][0], i < 2 ? -1. : -REAL_C(1.2), i < 2 ? 0. : REAL_C(.4), count,
                                      NULL, &history)) {
      failure = 1;
      continue;
    }
    /* The reference k was exported in binary64. Recover its exact closed
     * harmonic before testing the solver at a higher working precision. */
    if (history.spatial_curvature > 0.) {
      const int closed_order = 40;
      k = real_sqrt(history.spatial_curvature * (closed_order * closed_order - 1));
      if (real_fabs(k / ref[i][1] - 1.) > REAL_C(1e-14)) failure = 1;
    }
    if (camb_scalar_evolve(&cosmology, &history, k, CAMB_ADIABATIC, .5, sample)) {
      failure = 1;
    } else {
      real_t density = sample[count - 1].matter.cdm_contrast;
      real_t weyl = k * k * sample[count - 1].weyl;
      printf("Curved CAMB transfer omk=%s: CDM %s, k^2 Weyl %s\n", REAL_TEXT(ref[i][0]), REAL_TEXT(density),
             REAL_TEXT(weyl));
      if (real_fabs(density / ref[i][2] - 1.) > REAL_C(.003) || real_fabs(weyl / ref[i][3] - 1.) > REAL_C(.003))
        failure = 1;
      if (i < 2) {
        const int ells[] = {2, 4};
        real_t modes[] = {REAL_C(.0005), REAL_C(.001), REAL_C(.002)};
        transfer_power_t power[3];
        angular_result_t spectra[2];
        camb_lensing_power_t lensing[2];

        for (size_t j = 0; j < 3; ++j) {
          real_t nu = (real_t)j + 3.;

          power[j] = (transfer_power_t){.scalar = REAL_C(2.e-9), .gr_scalar = REAL_C(2.e-9)};
          if (history.spatial_curvature > 0.) modes[j] = real_sqrt(history.spatial_curvature * (nu * nu - 1.));
        }
        if (camb_scalar_spectra_lensing(&cosmology, &history, ells, 2, modes, power, 3, 1., spectra, lensing)) {
          failure = 1;
        } else {
          for (size_t j = 0; j < 2; ++j)
            if (!(spectra[j].gr_dl.tt > 0.) || !(spectra[j].gr_dl.ee > 0.) || !(lensing[j].gr_phi_phi > 0.) ||
                spectra[j].gr_cl.tt != spectra[j].lqc_cl.tt)
              failure = 1;
        }
      }
    }
    cmb_history_release(&history);
  }
  free(sample);
  return failure;
}
int main(int argc, char** argv) {
  const test_case_t cases[] = {
      TEST_CASE(hierarchy_rhs),
      TEST_CASE(initial_conditions),
      TEST_CASE(integrated_scalar),
      TEST_CASE(flat_band),
      TEST_CASE(dark_energy_fluid),
      TEST_CASE(nonlinear_lensing),
      TEST_CASE(acoustic_mode),
      TEST_CASE(camb_reference),
      TEST_CASE(curved_scalar_evolution),
      TEST_CASE(camb_dark_energy_reference),
      TEST_CASE(camb_initial_angular_reference),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
