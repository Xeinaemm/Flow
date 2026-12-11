#include <camb/camb_lensing.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <helpers/test_camb_lens_reference.h>
#include <helpers/test_cases.h>
#include <stdio.h>
#include <string.h>

enum { input_max = 80, output_max = 40 };

static void unlensed_input(angular_power_t input[input_max + 1]) {
  for (int ell = 2; ell <= input_max; ++ell) {
    real_t y = ell * (ell + REAL_C(1.));

    input[ell] = (angular_power_t){REAL_C(100.) / y, REAL_C(10.) / y, 0., -REAL_C(15.) / y};
  }
}

static int zero_potential(void) {
  angular_power_t input[input_max + 1] = {{0}};
  angular_power_t coarse[output_max + 1];
  real_t phi[input_max + 1] = {0};
  unlensed_input(input);
  if (camb_lens_scalar(input, phi, input_max, output_max, 0, coarse)) return 1;
  for (int ell = 2; ell <= output_max; ++ell)
    if (coarse[ell].tt != input[ell].tt || coarse[ell].ee != input[ell].ee || coarse[ell].te != input[ell].te ||
        coarse[ell].bb != 0.)
      return 1;
  return 0;
}
static int parallel_remapping(void) {
  enum { workers = 3, steps = 257 };
  angular_power_t input[input_max + 1] = {{0}};
  angular_power_t serial[output_max + 1], parallel[output_max + 1];
  real_t phi[input_max + 1] = {0};
  const real_t normalization = REAL_C(2.e-8);
  unlensed_input(input);
  for (int ell = 2; ell <= input_max; ++ell) {
    real_t y = equation_ell_factor(ell);
    phi[ell] = normalization / (y * y);
  }
  camb_lensing_options_t options = {.workers = workers, .angular_steps = steps};
  if (camb_lens_scalar(input, phi, input_max, output_max, steps, serial) ||
      camb_lens_scalar_parallel(input, phi, input_max, output_max, options, parallel))
    return 1;
  for (int ell = 0; ell <= output_max; ++ell)
    if (serial[ell].tt != parallel[ell].tt || serial[ell].ee != parallel[ell].ee ||
        serial[ell].bb != parallel[ell].bb || serial[ell].te != parallel[ell].te)
      return 1;
  options.workers = CMB_MAX_WORKERS + 1;
  return !camb_lens_scalar_parallel(input, phi, input_max, output_max, options, parallel);
}

static int weak_lensing(void) {
  /* To first order, induced BB is proportional to the deflection power.
   * Check that this holds even when exp(-ell*(ell+1)*variance/4) rounds
   * to unity throughout the angular grid. */
  enum { steps = 256 };
  const real_t normalization = REAL_C(1.e-20), ratio = REAL_C(1.e-25);
  const real_t tolerance = REAL_C(1.e-15);
  angular_power_t input[input_max + 1] = {{0}};
  angular_power_t a[output_max + 1], b[output_max + 1];
  real_t phi[input_max + 1] = {0};
  unlensed_input(input);
  for (int ell = 2; ell <= input_max; ++ell) {
    real_t y = equation_ell_factor(ell);
    phi[ell] = normalization / (y * y);
  }
  if (camb_lens_scalar(input, phi, input_max, output_max, steps, a)) return 1;
  for (int ell = 2; ell <= input_max; ++ell) phi[ell] *= ratio;
  if (camb_lens_scalar(input, phi, input_max, output_max, steps, b)) return 1;
  for (int ell = 2; ell <= output_max; ++ell)
    if (!(a[ell].bb > 0. && real_fabs(b[ell].bb / (ratio * a[ell].bb) - 1.) < tolerance)) return 1;
  return 0;
}

static int quadrature_reference(void) {
  /* CAMB lensClsWithSpectrum, AccurateBB, 1024 theta points. */
  static const struct {
    int ell;
    angular_power_t power;
  } reference[] = {
      {3,
       {REAL_C(8.333354357570670), REAL_C(.8333337699234482), REAL_C(2.929786729522664e-6),
        -REAL_C(1.2499962892882743)}},
      {12,
       {REAL_C(.6410338350585528), REAL_C(.06410187997490376), REAL_C(1.515076106465157e-6),
        -REAL_C(.09615173759707117)}},
      {21,
       {REAL_C(.2164538327075797), REAL_C(.02164440809457716), REAL_C(9.713525458141450e-7),
        -REAL_C(.03246619476370618)}},
      {30,
       {REAL_C(.1075281086705471), REAL_C(.01075214243529702), REAL_C(6.650686128886670e-7),
        -REAL_C(.01612807329758410)}},
      {39,
       {REAL_C(.06410214502743947), REAL_C(.006409747683877298), REAL_C(4.648580217854320e-7),
        -REAL_C(.009614610065838731)}},
  };
  angular_power_t input[input_max + 1] = {{0}};
  angular_power_t coarse[output_max + 1], fine[output_max + 1];
  real_t phi[input_max + 1] = {0};
  unlensed_input(input);
  for (int ell = 2; ell <= input_max; ++ell) {
    real_t y = ell * (ell + REAL_C(1.));

    phi[ell] = REAL_C(2e-6) * real_exp(-(real_t)ell / 40.) / (y * y);
  }
  if (camb_lens_scalar(input, phi, input_max, output_max, 512, coarse) ||
      camb_lens_scalar(input, phi, input_max, output_max, 1024, fine))
    return 1;
  for (int ell = 3; ell <= output_max; ++ell) {
    if (!(fine[ell].bb > 0.) || real_fabs(coarse[ell].tt - fine[ell].tt) > REAL_C(2e-7) * fine[ell].tt ||
        real_fabs(coarse[ell].bb - fine[ell].bb) > REAL_C(5e-4) * fine[ell].bb) {
      fprintf(stderr, "Lensing quadrature failed at ell=%d\n", ell);
      return 1;
    }
  }
  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    angular_power_t have = fine[reference[i].ell];
    angular_power_t want = reference[i].power;

    if (real_fabs(have.tt / want.tt - 1.) > REAL_C(1e-10) || real_fabs(have.ee / want.ee - 1.) > REAL_C(1e-10) ||
        real_fabs(have.bb / want.bb - 1.) > REAL_C(1e-8) || real_fabs(have.te / want.te - 1.) > REAL_C(1e-10))
      return 1;
  }
  return 0;
}

/* Isolate the extrapolation and remapping by feeding CAMB's own unlensed
 * spectra into the C kernel. This short band deliberately makes BB depend
 * on the continuation beyond the last supplied multipole. */
static int template_reference(void) {
  static const struct {
    int ell;
    angular_power_t dl;
  } expected[] = {
      {2, {REAL_C(1021.80), REAL_C(.0308973), REAL_C(1.55693e-6), REAL_C(2.62791)}},
      {10, {REAL_C(819.255), REAL_C(.00303836), REAL_C(2.85029e-5), REAL_C(.843621)}},
      {40, {REAL_C(1231.68), REAL_C(.0575015), REAL_C(.000432963), REAL_C(1.76245)}},
      {90, {REAL_C(2404.27), REAL_C(.624125), REAL_C(.00219357), -REAL_C(16.7039)}},
      {135, {REAL_C(3884.12), REAL_C(1.11834), REAL_C(.00503715), -REAL_C(43.0403)}},
      {180, {REAL_C(5254.33), REAL_C(.826804), REAL_C(.00944643), -REAL_C(35.7625)}},
      {200, {REAL_C(5613.46), REAL_C(.688242), REAL_C(.0119686), -REAL_C(15.4460)}},
  };
  enum { last = 320, output_last = 200 };
  angular_power_t input[last + 1] = {{0}}, lensed[output_last + 1];
  real_t phi[last + 1] = {0};
  FILE* fp = fopen(CAMB_REMAP_INPUT, "r");
  char header[256];
  if (!fp) return 1;
  int ok = fgets(header, sizeof header, fp) && fgets(header, sizeof header, fp);
  for (int ell = 2; ok && ell <= last; ++ell) {
    int index;
    real_t tt, ee, te, pp;
    real_t ll = ell * (ell + REAL_C(1.)), f = 2. * real_acos(-1.) / ll;
    ok = fscanf(fp, "%d", &index) == 1 && !real_read(fp, &tt) && !real_read(fp, &ee) && !real_read(fp, &te) &&
         !real_read(fp, &pp) && index == ell;
    if (ok) {
      input[ell] = (angular_power_t){f * tt, f * ee, 0., f * te};
      phi[ell] = f * pp / ll;
    }
  }
  fclose(fp);
  if (!ok || camb_lens_scalar_template(input, phi, last, output_last, 8 * last, lensed)) return 1;
  for (size_t i = 0; i < sizeof expected / sizeof expected[0]; ++i) {
    int ell = expected[i].ell;
    real_t f = ell * (ell + REAL_C(1.)) / (2. * real_acos(-1.));
    angular_power_t have = lensed[ell], want = expected[i].dl;
    real_t residual =
        real_fmax(real_fmax(real_fabs(f * have.tt / want.tt - 1.), real_fabs(f * have.ee / want.ee - 1.)),
                  real_fmax(real_fabs(f * have.bb / want.bb - 1.), real_fabs(f * have.te / want.te - 1.)));
    printf("CAMB extended remapping ell=%d relative residual=%s\n", ell, REAL_TEXT(residual));
    if (!(residual < REAL_C(3e-5))) return 1;
  }
  return 0;
}

/* A common primary band isolates remapping from evolution and radial
 * projection. The original curved fixture contains the first 150 orders.
 * The alternate fixtures also drive the CLI comparisons through ell=550. */
enum { last = 800, curved_last = 150, alternate_last = 550, line_capacity = 512 };

/* In CAMB_SetLensPotentialCls the factor (real(l+1)/l)**2 is evaluated
 * at the default Fortran precision before multiplication by the internal
 * l^4 C_l. Undo the two roundings only when reconstructing the remapper's
 * input. CLI comparisons retain the published spectrum without changes. */
static real_t reference_potential(int ell, real_t reported) {
  real_t factor = camb_lens_export_factor(ell, 0);
  real_t square = (real_t)ell * ell;
  return reported * MATH_TWO_PI / (factor * square * square);
}

static int read_primary(angular_power_t* primary, real_t* potential, angular_power_t* curved) {
  enum { columns = 9, primary_columns = 5 };
  FILE* file = fopen(CAMB_REMAP_800, "r");
  if (!file) return 1;
  char line[line_capacity];
  int ell = 2;
  while (fgets(line, sizeof line, file)) {
    real_t row[columns];
    int n = real_read_row(line, row, columns);
    if (!n) continue;
    if (ell > last || n != (ell <= curved_last ? columns : primary_columns) || row[0] != ell) break;
    real_t scale = equation_dl_to_cl(ell);
    primary[ell] = (angular_power_t){row[1] * scale, row[2] * scale, 0., row[3] * scale};
    potential[ell] = reference_potential(ell, row[4]);
    if (curved && ell <= curved_last) curved[ell] = (angular_power_t){row[5], row[6], row[7], row[8]};
    ++ell;
  }
  int complete = feof(file) && !ferror(file) && ell == last + 1;
  fclose(file);
  return !complete;
}

static int check_remap(const angular_power_t* result, const angular_power_t* expected, int report, real_t tolerance,
                       real_t bb_tolerance) {
  for (int ell = 2; ell <= report; ++ell) {
    real_t scale = equation_cl_to_dl(ell);
    const angular_power_t *have = result + ell, *want = expected + ell;
    if (!(real_fabs(have->tt * scale / want->tt - 1.) < tolerance &&
          real_fabs(have->ee * scale / want->ee - 1.) < tolerance &&
          real_fabs(have->bb * scale / want->bb - 1.) < bb_tolerance &&
          real_fabs(have->te * scale - want->te) < tolerance * real_sqrt(want->tt * want->ee))) {
      fprintf(stderr, "Lensing mismatch at ell=%d, BB=%s expected %s\n", ell, REAL_TEXT(have->bb * scale),
              REAL_TEXT(want->bb));
      return 1;
    }
  }
  return 0;
}

static int sampled_reference(void) {
  const real_t accuracy = 1., tolerance = REAL_C(2.e-7);
  angular_power_t primary[last + 1] = {{0}}, expected[curved_last + 1], result[curved_last + 1];
  real_t potential[last + 1] = {0};
  return read_primary(primary, potential, expected) ||
         camb_lens_scalar_sampled(primary, potential, last, curved_last, accuracy, 0, result) ||
         check_remap(result, expected, curved_last, tolerance, tolerance);
}

static int alternate_reference(const char* path, camb_lensing_options_t options, real_t tolerance,
                               real_t bb_tolerance) {
  enum { columns = 8 };
  angular_power_t primary[last + 1] = {{0}}, expected[alternate_last + 1], result[alternate_last + 1];
  real_t potential[last + 1] = {0};
  if (read_primary(primary, potential, NULL)) return 1;
  FILE* file = fopen(path, "r");
  if (!file) return 1;
  char line[line_capacity];
  int ell = 2;
  if (fgets(line, sizeof line, file)) {
    while (fgets(line, sizeof line, file)) {
      real_t row[columns];
      if (ell > alternate_last || real_read_row(line, row, columns) != columns || row[0] != ell ||
          reference_potential(ell, row[5]) != potential[ell])
        break;
      expected[ell++] = (angular_power_t){row[1], row[2], row[3], row[4]};
    }
  }
  int complete = feof(file) && !ferror(file) && ell == alternate_last + 1;
  fclose(file);
  return !complete || camb_lens_scalar_parallel(primary, potential, last, alternate_last, options, result) ||
         check_remap(result, expected, alternate_last, tolerance, bb_tolerance);
}

static int flat_reference(void) {
  const real_t tolerance = REAL_C(2.e-14), bb_tolerance = REAL_C(1.e-12);
  const camb_lensing_options_t options = {.method = CAMB_LENS_FLAT_SKY, .accuracy = 1.};
  return alternate_reference(CAMB_REMAP_FLAT, options, tolerance, bb_tolerance);
}

static int flat_accurate_bb(void) {
  const real_t tolerance = REAL_C(1.e-12), bb_tolerance = REAL_C(1.e-10);
  const camb_lensing_options_t options = {.method = CAMB_LENS_FLAT_SKY, .accuracy = 1., .accurate_bb = 1, .workers = 3};
  return alternate_reference(CAMB_REMAP_FLAT_BB, options, tolerance, bb_tolerance);
}

static int harmonic_reference(void) {
  const real_t tolerance = REAL_C(2.e-13), bb_tolerance = REAL_C(2.e-14);
  const camb_lensing_options_t options = {.method = CAMB_LENS_HARMONIC, .accuracy = 1., .workers = 3};
  return alternate_reference(CAMB_REMAP_HARMONIC, options, tolerance, bb_tolerance);
}

/* For a pure quadrupole lens, (2 2 2; 0 0 0) and (2 2 2; -2 0 2)
 * have opposite signs and squared magnitude 2/35. The octupole feeds
 * odd-parity B through (3 2 2; -2 0 2)^2 = 1/14. */
static int harmonic_parity(void) {
  enum { limit = 300, report = 3 };
  const real_t scale = REAL_C(1.e-9), roundoff = REAL_C(1.e-30);
  const real_t variance = 15. * scale, even = REAL_RATIO(90, 7) * scale, odd = 90. * scale;
  int orders[] = {2, 3, limit};
  camb_sampling_t grid = {.ell = orders,
                          .ell_count = sizeof orders / sizeof *orders,
                          .lmax = limit,
                          .mode = CAMB_SCALAR,
                          .lensing_method = CAMB_LENS_HARMONIC,
                          .geometry_scale = 1.,
                          .accuracy = 1.};
  camb_lensing_options_t options = {.method = CAMB_LENS_HARMONIC, .harmonic_grid = &grid};
  angular_power_t primary[limit + 1] = {[2] = {1., 1., 0., 1.}, [3] = {.ee = 1.}};
  angular_power_t serial[report + 1], parallel[report + 2];
  real_t potential[limit + 1] = {[2] = MATH_FOUR_PI * scale};
  if (camb_lens_scalar_parallel(primary, potential, limit, report, options, serial)) return 1;
  if (!(real_fabs(serial[2].tt - (1. - 6. * variance + even)) < roundoff &&
        real_fabs(serial[2].ee - (1. - 2. * variance + even)) < roundoff &&
        real_fabs(serial[2].te - (1. - 4. * variance - even)) < roundoff &&
        real_fabs(serial[2].bb / odd - 1.) < roundoff))
    return 1;
  options.workers = 2;
  if (camb_lens_scalar_parallel(primary, potential, limit, report, options, parallel) ||
      memcmp(serial, parallel, sizeof serial))
    return 1;
  grid.fast_polarization = 1;
  if (camb_lens_scalar_parallel(primary, potential, limit, 2, options, parallel) || parallel[2].tt != serial[2].tt ||
      parallel[2].ee != equation_dl_to_cl(2) || parallel[2].te != equation_dl_to_cl(2) || parallel[2].bb != 0.)
    return 1;
  if (!camb_lens_scalar_parallel(primary, potential, limit, report + 1, options, parallel)) return 1;
  potential[2] = 1.;
  return !camb_lens_scalar_parallel(primary, potential, limit, report, options, parallel);
}

/* The derivative spectra can cross zero, especially in a truncated
 * band. Normalize each residual by the reference temperature or E
 * response, or their geometric mean for the mixed responses. */
static int gradient_reference(void) {
  enum { columns = CAMB_GRADIENT_COUNT + 1, workers = 3 };
  /* Replaying CAMB's binary64 angular coordinates moves the small E
   * response near ell=10 by 2e-14 microkelvin squared. Preserve binary128
   * coordinates in production and allow that absolute scale at small power. */
  const real_t tolerance = REAL_C(5.e-12), absolute = REAL_C(3.e-14);
  angular_power_t primary[last + 1] = {{0}};
  camb_gradient_power_t result[alternate_last + 1];
  real_t potential[last + 1] = {0};
  if (read_primary(primary, potential, NULL) ||
      camb_lens_gradients(primary, potential, last, alternate_last, workers, result))
    return 1;
  FILE* file = fopen(CAMB_GRADIENT_800, "r");
  if (!file) return 1;
  char line[line_capacity];
  int ell = 2, worst_ell = 0, worst_channel = 0, mismatch = 0;
  real_t maximum = 0.;
  if (fgets(line, sizeof line, file)) {
    while (fgets(line, sizeof line, file)) {
      real_t row[columns];
      if (ell > alternate_last || real_read_row(line, row, columns) != columns || row[0] != ell) break;
      real_t tt = row[1 + CAMB_T_GRAD_T], ee = row[1 + CAMB_E_GRAD_E];
      real_t mixed = real_sqrt(tt * ee);
      const real_t norms[CAMB_GRADIENT_COUNT] = {tt, ee, ee, ee, mixed, mixed, tt, tt};
      for (int i = 0; i < CAMB_GRADIENT_COUNT; ++i) {
        real_t actual = result[ell].value[i] * equation_cl_to_dl(ell);
        real_t error = real_fabs(actual - row[i + 1]) / norms[i];
        if (!real_isfinite(error) || !(norms[i] > 0.)) {
          fclose(file);
          return 1;
        }
        if (real_fabs(actual - row[i + 1]) > absolute + tolerance * norms[i]) mismatch = 1;
        if (error > maximum) {
          maximum = error;
          worst_ell = ell;
          worst_channel = i;
        }
      }
      ++ell;
    }
  }
  int complete = feof(file) && !ferror(file) && ell == alternate_last + 1;
  fclose(file);
  printf("Gradient maximum %s at ell=%d channel=%d\n", REAL_TEXT(maximum), worst_ell, worst_channel);
  return !complete || mismatch;
}

static int gradient_options(void) {
  enum { workers = 3 };
  const real_t normalization = REAL_C(2.e-8);
  angular_power_t primary[input_max + 1] = {{0}};
  camb_gradient_power_t serial[output_max + 1], parallel[output_max + 1];
  real_t potential[input_max + 1] = {0};
  unlensed_input(primary);
  if (camb_lens_gradients(primary, potential, input_max, output_max, 0, serial)) return 1;
  for (int ell = 0; ell <= output_max; ++ell) {
    const angular_power_t* p = primary + ell;
    const real_t expected[CAMB_GRADIENT_COUNT] = {p->tt, p->ee, 0., 0., p->te, 0., p->tt, p->tt};
    for (int j = 0; j < CAMB_GRADIENT_COUNT; ++j)
      if (serial[ell].value[j] != expected[j]) return 1;
  }
  for (int ell = 2; ell <= input_max; ++ell) potential[ell] = normalization / equation_lens_potential_weight(ell);
  if (camb_lens_gradients(primary, potential, input_max, output_max, 1, serial) ||
      camb_lens_gradients(primary, potential, input_max, output_max, workers, parallel) ||
      memcmp(serial, parallel, sizeof serial) || !serial[2].value[CAMB_B_GRAD_B] || !serial[2].value[CAMB_PP_PERP] ||
      !serial[2].value[CAMB_TP_PERP])
    return 1;
  if (!camb_lens_gradients(primary, potential, input_max, output_max, workers, NULL) ||
      !camb_lens_gradients(primary, NULL, input_max, output_max, workers, parallel) ||
      !camb_lens_gradients(primary, potential, input_max, output_max, CMB_MAX_WORKERS + 1, parallel))
    return 1;
  potential[2] = -normalization;
  return !camb_lens_gradients(primary, potential, input_max, output_max, workers, parallel);
}

static int flat_options(void) {
  const real_t normalization = REAL_C(2.e-8);
  const camb_lensing_method_t unknown = (camb_lensing_method_t)99;
  angular_power_t primary[input_max + 1] = {{0}}, serial[output_max + 1], parallel[output_max + 1];
  real_t potential[input_max + 1] = {0};
  camb_lensing_options_t options = {.method = CAMB_LENS_FLAT_SKY};
  unlensed_input(primary);
  if (camb_lens_scalar_parallel(primary, potential, input_max, output_max, options, serial)) return 1;
  for (int ell = 2; ell <= output_max; ++ell)
    if (serial[ell].tt != primary[ell].tt || serial[ell].ee != primary[ell].ee || serial[ell].te != primary[ell].te ||
        serial[ell].bb)
      return 1;
  for (int ell = 2; ell <= input_max; ++ell) {
    real_t weight = equation_ell_factor(ell);
    potential[ell] = normalization / (weight * weight);
  }
  options.accuracy = 2.;
  if (camb_lens_scalar_parallel(primary, potential, input_max, output_max, options, serial)) return 1;
  options.workers = 3;
  if (camb_lens_scalar_parallel(primary, potential, input_max, output_max, options, parallel)) return 1;
  for (int ell = 0; ell <= output_max; ++ell)
    if (serial[ell].tt != parallel[ell].tt || serial[ell].ee != parallel[ell].ee ||
        serial[ell].te != parallel[ell].te || serial[ell].bb != parallel[ell].bb)
      return 1;
  const camb_lensing_options_t invalid[] = {{.method = unknown},
                                            {.method = CAMB_LENS_FLAT_SKY, .use_template = 1},
                                            {.method = CAMB_LENS_FLAT_SKY, .angular_steps = 2 * input_max},
                                            {.method = CAMB_LENS_FLAT_SKY, .accurate_bb = -1}};
  for (size_t j = 0; j < sizeof invalid / sizeof *invalid; ++j)
    if (!camb_lens_scalar_parallel(primary, potential, input_max, output_max, invalid[j], parallel)) return 1;
  return camb_lensing_method_name(unknown) || camb_lensing_margin(unknown);
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {
      TEST_CASE(zero_potential),       TEST_CASE(parallel_remapping), TEST_CASE(weak_lensing),
      TEST_CASE(quadrature_reference), TEST_CASE(template_reference), TEST_CASE(sampled_reference),
      TEST_CASE(flat_reference),       TEST_CASE(flat_accurate_bb),   TEST_CASE(flat_options),
      TEST_CASE(harmonic_reference),   TEST_CASE(harmonic_parity),    TEST_CASE(gradient_reference),
      TEST_CASE(gradient_options),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
