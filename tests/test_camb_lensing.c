#include <camb/camb_lensing.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <helpers/test_cases.h>
#include <stdio.h>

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
  options.workers = data.cmb_projection.max_workers + 1;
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
  /* CAMB 1.6.6 lensClsWithSpectrum, AccurateBB, 1024 theta points. */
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

/* The 800-mode band exercises CAMB's angle-count boundary. Giving the
 * C remapper the pinned primary spectra isolates this error from transfer
 * integration, interpolation and the background cosmology. */
static int sampled_reference(void) {
  enum { last = 800, report = 150, columns = 9, primary_columns = 5, line_capacity = 512 };
  const real_t accuracy = 1., tolerance = REAL_C(2.e-7);
  angular_power_t primary[last + 1] = {{0}}, expected[report + 1];
  angular_power_t result[report + 1];
  real_t potential[last + 1] = {0};
  FILE* file = fopen(CAMB_REMAP_800, "r");
  if (!file) return 1;
  char line[line_capacity];
  int ell = 2;
  while (fgets(line, sizeof line, file)) {
    real_t row[columns];
    int n = real_read_row(line, row, columns);
    if (!n) continue;
    if (ell > last || n != (ell <= report ? columns : primary_columns) || row[0] != ell) break;
    real_t scale = equation_cl_to_dl(ell);
    primary[ell] = (angular_power_t){.tt = row[1] / scale, .ee = row[2] / scale, .te = row[3] / scale};
    potential[ell] = row[4] / (scale * ell * (ell + 1));
    if (ell <= report) expected[ell] = (angular_power_t){row[5], row[6], row[7], row[8]};
    ++ell;
  }
  int complete = feof(file) && !ferror(file) && ell == last + 1;
  fclose(file);
  if (!complete || camb_lens_scalar_sampled(primary, potential, last, report, accuracy, 0, result)) return 1;
  for (ell = 2; ell <= report; ++ell) {
    real_t scale = equation_cl_to_dl(ell);
    const angular_power_t *have = result + ell, *want = expected + ell;
    if (!(real_fabs(have->tt * scale / want->tt - 1.) < tolerance &&
          real_fabs(have->ee * scale / want->ee - 1.) < tolerance &&
          real_fabs(have->bb * scale / want->bb - 1.) < tolerance &&
          real_fabs(have->te * scale - want->te) < tolerance * real_sqrt(want->tt * want->ee))) {
      fprintf(stderr, "Sampled lensing mismatch at ell=%d, BB=%s expected %s\n", ell, REAL_TEXT(have->bb * scale),
              REAL_TEXT(want->bb));
      return 1;
    }
  }
  return 0;
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {
      TEST_CASE(zero_potential),       TEST_CASE(parallel_remapping), TEST_CASE(weak_lensing),
      TEST_CASE(quadrature_reference), TEST_CASE(template_reference), TEST_CASE(sampled_reference),
  };
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
