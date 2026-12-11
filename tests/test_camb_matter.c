#include <camb/camb_external_nonlinear.h>
#include <camb/camb_matter.h>
#include <camb/camb_scalar_evolution.h>
#include <camb/camb_second_order.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <helpers/test_camb_reference.h>
#include <helpers/test_cases.h>
#include <stdio.h>

/* A k^2 transfer gives a power proportional to k. The log spline must
 * reproduce it even with negative cross power and a tilted primordial
 * spectrum. At a sign change the ordinate must stay linear. */
static int transfer_spline(void) {
  const real_t modes[] = {.125, .25, .5, 1.};
  enum { inputs = sizeof modes / sizeof *modes, outputs = 2 * inputs - 1 };
  camb_matter_transfer_t transfer[inputs] = {0};
  camb_matter_amplitude_t growth[inputs], result[outputs];
  transfer_power_t initial[outputs];
  const real_t tolerance = 128. * REAL_EPSILON;
  camb_matter_output_grid_t grid = {.k_min = modes[0],
                                    .log_step = real_log(2.) / 2.,
                                    .count = outputs,
                                    .reduced_hubble = .5,
                                    .first = CAMB_TRANSFER_TOTAL,
                                    .second = CAMB_TRANSFER_WEYL};
  for (size_t i = 0; i < inputs; ++i) {
    transfer[i].total = modes[i] * modes[i];
    transfer[i].k2_weyl = -transfer[i].total;
    growth[i] = (camb_matter_amplitude_t){.lqc = 2., .gr = 1.};
  }
  for (size_t i = 0; i < outputs; ++i) initial[i] = (transfer_power_t){.scalar = 1. + i, .gr_scalar = 2.};
  if (camb_interpolate_matter_power(modes, transfer, growth, inputs, &grid, initial, result)) return 1;
  for (size_t i = 0; i < outputs; ++i) {
    real_t k = equation_log_grid_point(grid.k_min, grid.log_step, i);
    real_t target = -MATH_TWO_PI_SQUARED * k;
    if (real_fabs(result[i].gr / (target * initial[i].gr_scalar) - 1.) > tolerance ||
        real_fabs(result[i].lqc / (4. * target * initial[i].scalar) - 1.) > tolerance)
      return 1;
  }
  transfer[1].k2_weyl *= -1.;
  if (camb_interpolate_matter_power(modes, transfer, NULL, inputs, &grid, initial, result) ||
      !(result[0].gr < 0. && result[2].gr > 0. && result[4].gr < 0.))
    return 1;
  grid.first = CAMB_TRANSFER_K_H;
  return !camb_interpolate_matter_power(modes, transfer, NULL, inputs, &grid, initial, result) ||
         !camb_matter_output_grid(0., 1., CAMB_TRANSFER_TOTAL, &grid);
}

/* A constant signed raw transfer gives a constant integrand as R -> 0.
 * CAMB also contributes one triangular interval of log width 1/2. */
static int transfer_covariance(void) {
  const real_t k[] = {.125, .25, .5, 1.};
  enum { count = sizeof k / sizeof *k };
  const real_t radius = REAL_C(1e-18);
  const real_t tolerance = 64. * REAL_EPSILON;
  const real_t cold = 2., velocity = -.5, lqc = 3., gr = 1.;
  const real_t start = .25;
  const real_t unit = (real_log(k[count - 1] / k[0]) + start) * cold * velocity;
  camb_matter_transfer_t row[count] = {0};
  transfer_power_t initial[count] = {0};
  for (size_t i = 0; i < count; ++i) {
    row[i].non_neutrino = cold;
    row[i].newtonian_cdm_velocity = velocity;
    initial[i].scalar = lqc;
    initial[i].gr_scalar = gr;
  }
  camb_matter_amplitude_t full, nested;
  if (camb_transfer_covariance(k, row, initial, count, CAMB_TRANSFER_NON_NEUTRINO, CAMB_TRANSFER_V_CDM, radius, &full,
                               &nested) ||
      real_fabs(full.lqc / unit - lqc) > tolerance || real_fabs(nested.lqc / unit - lqc) > tolerance ||
      real_fabs(full.gr / unit - gr) > tolerance || real_fabs(nested.gr / unit - gr) > tolerance)
    return 1;
  return !camb_transfer_covariance(k, row, initial, count, CAMB_TRANSFER_K_H, CAMB_TRANSFER_TOTAL, radius, &full,
                                   &nested);
}

static int sigma_limit(void) {
  const real_t k[] = {REAL_C(.1), REAL_C(.2), REAL_C(.4), REAL_C(.8)};
  real_t power[4], refined, nested;

  for (size_t i = 0; i < 4; ++i) power[i] = MATH_TWO_PI_SQUARED / (k[i] * k[i] * k[i]);
  if (camb_sigma_r(k, power, 3, REAL_C(1e-8), &refined, &nested) ||
      real_fabs(refined - real_sqrt(real_log(4.))) > REAL_C(1e-14) || real_fabs(nested - refined) > REAL_C(1e-14))
    return 1;
  if (camb_sigma_r(k, power, 4, REAL_C(1e-8), &refined, &nested) ||
      real_fabs(refined - real_sqrt(real_log(8.))) > REAL_C(1e-14) || real_fabs(nested - refined) > REAL_C(1e-14))
    return 1;
  for (size_t i = 0; i < 3; ++i) power[i] *= -0.5;
  if (camb_tophat_covariance(k, power, 3, REAL_C(1e-8), &refined, &nested) ||
      real_fabs(refined + .5 * real_log(4.)) > REAL_C(1e-14) || real_fabs(nested - refined) > REAL_C(1e-14))
    return 1;
  return 0;
}

static int massive_weighting(void) {
  late_point_t point = {
      .conformal_hubble = REAL_C(.1), .rho_gamma = 1., .rho_b = 1., .rho_c = 3., .rho_nu = REAL_C(1.4)};
  cmb_history_t history = {
      .count = 1,
      .summary = {.omega_gamma = 1., .omega_nu_massless = REAL_C(.4), .omega_nu_massive_today = REAL_C(.1)},
      .massive_per_photon = .875 * real_pow(REAL_C(4.) / 11., REAL_C(4.) / 3.),
      .background = &point,
  };
  camb_scalar_sample_t sample = {
      .matter = {.cdm_contrast = 4., .baryon_contrast = 2., .baryon_velocity = REAL_C(.2)},
      .metric = {.shear = REAL_C(.3)},
      .weyl = -REAL_C(.4),
      .anisotropic_stress = REAL_C(.012),
      .massive = {.density = REAL_C(2.) / (.875 * real_pow(REAL_C(4.) / 11., REAL_C(4.) / 3.))},
  };
  camb_matter_transfer_t out;

  if (camb_matter_transfer(&history, 0, REAL_C(.2), &sample, &out) || real_fabs(out.massive - 2.) > REAL_C(1e-14) ||
      real_fabs(out.total - REAL_C(3.2)) > REAL_C(1e-14) || real_fabs(out.non_neutrino - 3.5) > REAL_C(1e-14) ||
      real_fabs(out.k2_weyl + REAL_C(.016)) > REAL_C(1e-14) ||
      real_fabs(camb_transfer_field(&out, CAMB_TRANSFER_PSI_N) + REAL_C(.022)) > 8. * REAL_EPSILON ||
      real_fabs(camb_transfer_field(&out, CAMB_TRANSFER_PHI_N) + REAL_C(.010)) > 8. * REAL_EPSILON ||
      real_fabs(out.newtonian_cdm_velocity + REAL_C(.6)) > REAL_C(1e-14) ||
      real_fabs(out.newtonian_baryon_velocity + 1.) > REAL_C(1e-14))
    return 1;
  return 0;
}

static int nonlinear_projection(void) {
  late_point_t axis[] = {{.eta = 1.}, {.eta = 2.}, {.eta = 3.}, {.eta = 4.}};
  cmb_history_t history = {.count = 4, .background = axis};
  const size_t epochs[] = {1, 3};
  const real_t weyl[] = {-.5, -.5, -.5, -.5};
  const camb_matter_amplitude_t growth[] = {{2., 1.}, {2., 1.}};
  camb_matter_amplitude_t out;
  real_t expected;

  if (cmb_lensing_transfer(2, .5, &history, 2., weyl, 4, &expected) ||
      camb_project_nonlinear_weyl(&history, 2, .5, 2., weyl, epochs, growth, 2, &out) || !(expected > 0.) ||
      real_fabs(out.lqc / expected - 2.) > REAL_C(1e-14) || out.gr != expected)
    return 1;
  const int ells[] = {2, 3};
  camb_matter_amplitude_t grid[3] = {[1] = {.lqc = -7., .gr = -7.}};
  if (camb_project_nonlinear_weyl_grid(&history, ells, 2, .5, 2., weyl, epochs, growth, 2, grid, 2) ||
      grid[0].lqc != out.lqc || grid[0].gr != out.gr || grid[1].lqc != -7. || grid[1].gr != -7. ||
      cmb_lensing_transfer(3, .5, &history, 2., weyl, 4, &expected) || grid[2].gr != expected ||
      real_fabs(grid[2].lqc / expected - 2.) > REAL_C(1e-14))
    return 1;
  const camb_matter_amplitude_t shared[] = {{2., 2.}, {2., 2.}};
  if (camb_project_nonlinear_weyl_grid(&history, ells, 2, .5, 2., weyl, epochs, shared, 2, grid, 2) ||
      grid[0].lqc != out.lqc || grid[0].gr != out.lqc || grid[2].gr != grid[2].lqc ||
      real_fabs(grid[2].gr / expected - 2.) > REAL_C(1e-14))
    return 1;
  return 0;
}

static int external_nonlinear(void) {
  const real_t kh[] = {REAL_C(.01), REAL_C(.07), REAL_C(.2), REAL_C(.8)};
  const real_t z[] = {0., REAL_C(.4), REAL_C(1.3), 3.};
  /* CAMB TInterpGrid2D, including queries clamped to two grid edges. */
  const real_t reference[] = {REAL_C(1.1876507876717493), REAL_C(1.0103570983273171), REAL_C(1.8760801549802197)};
  const real_t h = REAL_C(.674);
  const real_t k[] = {REAL_C(.11) * h, REAL_C(.9) * h};
  real_t ratio[16], power[] = {2., 3.}, result;
  int rc = 1;

  for (size_t j = 0; j < 4; ++j)
    for (size_t i = 0; i < 4; ++i)
      ratio[j * 4 + i] = 1. + real_sin(2. * kh[i]) * real_exp(-z[j] / 3.) + REAL_C(.1) * kh[i] * z[j];

  camb_external_nonlinear_t* grid = camb_external_nonlinear_create(kh, 4, z, 4, ratio);
  if (!grid) return 1;
  if (camb_external_nonlinear_ratio(grid, REAL_C(.11), REAL_C(.55), &result) ||
      real_fabs(result - reference[0]) > REAL_C(1e-12) ||
      camb_external_nonlinear_ratio(grid, REAL_C(.001), 4., &result) ||
      real_fabs(result - reference[1]) > REAL_C(1e-12) ||
      camb_external_nonlinear_power(grid, h, REAL_C(.55), k, power, 2, power) ||
      real_fabs(power[0] - 2. * reference[0] * reference[0]) > REAL_C(1e-12) ||
      real_fabs(power[1] - 3. * reference[2] * reference[2]) > REAL_C(1e-12))
    goto out;
  rc = 0;
out:
  camb_external_nonlinear_free(grid);
  return rc;
}

static int external_lensing(const cmb_cosmology_t* cosmology, const cmb_history_t* history) {
  const real_t kh[] = {REAL_C(.001), REAL_C(.01)};
  const real_t z[] = {0., 10.};
  const real_t ratio[] = {2., 2., 2., 2.};
  const int ell = 3;
  const real_t k[] = {REAL_C(.001), REAL_C(.0015), REAL_C(.002)};
  const transfer_power_t power[] = {
      {.scalar = REAL_C(2.1e-9), .gr_scalar = REAL_C(2.1e-9)},
      {.scalar = REAL_C(2.1e-9), .gr_scalar = REAL_C(2.1e-9)},
      {.scalar = REAL_C(2.1e-9), .gr_scalar = REAL_C(2.1e-9)},
  };
  const size_t epochs[] = {0, history->count - 1};
  camb_lensing_power_t linear, external;
  angular_result_t primary, corrected;
  cmb_point_t lqc[4], gr[4];
  int rc = 1;
  camb_external_nonlinear_t* grid = camb_external_nonlinear_create(kh, 2, z, 2, ratio);
  if (!grid) return 1;
  if (!camb_scalar_spectra_lensing(cosmology, history, &ell, 1, k, power, 3, 1., &primary, &linear) &&
      !camb_scalar_spectra_external(cosmology, history, &ell, 1, k, power, 3, 1., epochs, 2, grid, &corrected,
                                    &external) &&
      primary.gr_cl.tt == corrected.gr_cl.tt &&
      real_fabs(external.gr_phi_phi / linear.gr_phi_phi - 4.) < REAL_C(1e-12) &&
      real_fabs(external.lqc_phi_phi / linear.lqc_phi_phi - 4.) < REAL_C(1e-12) &&
      !camb_scalar_lensed_external(cosmology, history, k, power, 3, 10, 3, 1., 0, epochs, 2, grid, lqc, gr) &&
      real_fabs(gr[3].phi_phi / external.gr_phi_phi - 1.) < REAL_C(1e-12) && gr[3].tt > 0. && lqc[3].tt == gr[3].tt)
    rc = 0;
  camb_external_nonlinear_free(grid);
  return rc;
}

/** Compare CAMB TSecondOrderPK on an identical log-spline table. */
static int second_order_reference(void) {
  const real_t kh[] = {
      REAL_C(.00015), REAL_C(.0005), REAL_C(.001), REAL_C(.003), REAL_C(.008), REAL_C(.02), REAL_C(.05),
      REAL_C(.1),     REAL_C(.2),    REAL_C(.4),   REAL_C(.8),   1.5,          3.};
  enum { count = sizeof kh / sizeof kh[0] };
  const size_t indices[] = {7, 9, 12};
  const camb_second_order_ratio_t reference[] = {
      {REAL_C(.9941911495598722), REAL_C(.9788029589102736), REAL_C(.9861144071182395)},
      {REAL_C(1.0760351060396200), REAL_C(.9238721528039088), REAL_C(.9944983084158184)},
      {REAL_C(2.2772781901258528), REAL_C(2.9372116361735707), REAL_C(2.6539114152884964)},
  };
  real_t power[count];
  camb_second_order_ratio_t ratios[count];

  for (size_t i = 0; i < count; ++i) {
    real_t scale = kh[i] / REAL_C(.12);
    power[i] = 1500. * real_pow(kh[i] / REAL_C(.1), REAL_C(.96)) / real_pow(1. + scale * scale, REAL_C(1.55));
  }
  if (camb_second_order_ratios(kh, power, count, ratios) || ratios[2].density != 1. || ratios[2].velocity != 1. ||
      ratios[2].density_velocity != 1.)
    return 1;
  for (size_t i = 0; i < sizeof indices / sizeof indices[0]; ++i) {
    const camb_second_order_ratio_t* row = ratios + indices[i];
    if (real_fabs(row->density / reference[i].density - 1.) > REAL_C(2e-5) ||
        real_fabs(row->velocity / reference[i].velocity - 1.) > REAL_C(2e-5) ||
        real_fabs(row->density_velocity / reference[i].density_velocity - 1.) > REAL_C(2e-5)) {
      fprintf(stderr, "Second-order reference at k/h %s: %s %s %s\n", REAL_TEXT(kh[indices[i]]),
              REAL_TEXT(row->density), REAL_TEXT(row->velocity), REAL_TEXT(row->density_velocity));
      return 1;
    }
  }
  return 0;
}

static int external_lensing_reference(void) {
  const cmb_cosmology_t model = camb_reference_cosmology(REAL_C(.054), 0.);
  cmb_history_t history = {0};
  int failed = cmb_history_build_early(&model, 4001, REAL_C(1e-8), 800, &history) || external_lensing(&model, &history);
  cmb_history_release(&history);
  return failed;
}

static int transfer_reference(void) {
  /* CAMB Transfer_tot at z=0 with constant A_s=2.1e-9, no
   * massive species, accuracy and lAccuracyBoost both 2. Units Mpc^3.
   */
  const real_t k[] = {REAL_C(.0021260541696101428), REAL_C(.020171439792960887), REAL_C(.099339599907398227)};
  const real_t reference[] = {REAL_C(30972.877283064743), REAL_C(63506.986445123337), REAL_C(11169.570518437984)};
  const transfer_power_t powers[] = {
      {REAL_C(4.2e-9), 0., REAL_C(2.1e-9), 0.},
      {REAL_C(4.2e-9), 0., REAL_C(2.1e-9), 0.},
      {REAL_C(4.2e-9), 0., REAL_C(2.1e-9), 0.},
  };
  const cmb_cosmology_t model = camb_reference_cosmology(REAL_C(.054), 0.);
  camb_matter_power_t out[2][3];
  cmb_history_t history = {0};
  int rc = 1;

  if (cmb_history_build_early(&model, 4001, REAL_C(1e-8), 800, &history)) goto out_free;
  const size_t epochs[] = {history.count * 3 / 4, history.count - 1};

  if (camb_matter_power(&model, &history, epochs, 2, k, powers, 3, .5, out[0])) goto out_free;
  for (size_t i = 0; i < 3; ++i)
    if (real_fabs(out[1][i].gr_total / reference[i] - 1.) > REAL_C(.0015) ||
        out[1][i].gr_total != out[1][i].gr_non_neutrino || !(out[0][i].gr_total < out[1][i].gr_total) ||
        real_fabs(out[1][i].total / out[1][i].gr_total - 2.) > REAL_C(1e-14))
      goto out_free;
  rc = 0;
out_free:
  cmb_history_release(&history);
  return rc;
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {
      TEST_CASE(transfer_reference),     TEST_CASE(transfer_spline),      TEST_CASE(external_lensing_reference),
      TEST_CASE(second_order_reference), TEST_CASE(sigma_limit),          TEST_CASE(transfer_covariance),
      TEST_CASE(massive_weighting),      TEST_CASE(nonlinear_projection), TEST_CASE(external_nonlinear),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
