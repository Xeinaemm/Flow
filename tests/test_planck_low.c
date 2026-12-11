#include "test_cases.h"
#include <math.h>
#include <planck/planck_low.h>
#include <planck/planck_fits.h>
#include <planck/planck_lensing.h>
#include <planck/planck_plik.h>
#include <planck/planck_plik_lite.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static FILE *open_product(const char *root, const char *entry)
{
  char path[4096];
  int n = snprintf(path, sizeof path, "%s/%s", root, entry);

  return n > 0 && (size_t)n < sizeof path ? fopen(path, "rb") : NULL;
}

static int check_vector(const char *root, const char *entry, double values[31])
{
  FILE *file = open_product(root, entry);
  int rc = 1;

  if (!file)
    return 1;
  /* Both official check vectors have one FITS header block. */
  if (fseek(file, 2880, SEEK_SET))
    goto out_close;
  for (int i = 0; i < 31; ++i) {
    unsigned char bytes[8];
    uint64_t bits = 0;

    if (fread(bytes, 1, sizeof bytes, file) != sizeof bytes)
      goto out_close;
    for (size_t j = 0; j < sizeof bytes; ++j)
      bits = (bits << 8) | bytes[j];
    memcpy(values + i, &bits, sizeof bits);
  }
  rc = 0;
out_close:
  fclose(file);
  return rc;
}

static const char *root;

static int score(int channel, int boundary)
{
  FILE *tt, *ee;
  planck_low_t *release;
  cmb_point_t spectra[30] = {0};
  double check_tt[31], check_ee[31], scores[2] = {0};
  int rc = 1;
  tt = open_product(root, PLANCK_COMMANDER "/lkl_0/_external/sigma.fits");
  ee = open_product(root, PLANCK_SIMALL "/lkl_0/probEE");
  release = planck_low_load(tt, ee);
  if (tt)
    fclose(tt);
  if (ee)
    fclose(ee);
  if (!release ||
      check_vector(root, PLANCK_COMMANDER "/check_param", check_tt) ||
      check_vector(root, PLANCK_SIMALL "/check_param", check_ee))
    goto out_free;
  for (int ell = 0; ell <= 29; ++ell) {
    spectra[ell].tt = check_tt[ell];
    spectra[ell].ee = check_ee[ell];
  }
  if (boundary) {
    spectra[2].ee = 10.;
    spectra[2].tt = 1e300;
    if (planck_low_score(release, spectra, 30, 1., scores) ||
	scores[0] != -INFINITY || scores[1] != -INFINITY)
      goto out_free;
  } else {
    double calibration = channel ? check_ee[30] : check_tt[30];
    double expected = channel ? -197.9897922 : -11.62573983;
    double tolerance = channel ? 1e-6 : 3e-6;
    if (planck_low_score(release, spectra, 30, calibration, scores) ||
	!(fabs(scores[channel] - expected) < tolerance))
      goto out_free;
    printf("PR3 released check score: %.10f\n", scores[channel]);
  }
  rc = 0;
out_free:
  if (rc)
    fprintf(stderr, "PR3 low-ell verification failed (%.10g, %.10g)\n",
	    scores[0], scores[1]);
  planck_low_free(release);
  return rc;
}

static int commander(void) { return score(0, 0); }
static int simall(void) { return score(1, 0); }
static int out_of_bounds(void) { return score(0, 1); }

static int check_simall_polarization(const char *check_path,
				     const char *ee_path, const char *bb_path,
				     double expected)
{
  enum { COUNT = PLANCK_LOW_MAX_MULTIPOLE + 1 };
  const int axis = (ee_path ? 2 : 1) * COUNT + 1;
  double input[2 * COUNT + 1], likelihood = NAN;
  cmb_point_t spectra[COUNT] = {0};
  FILE *check = open_product(root, check_path);
  FILE *ee = ee_path ? open_product(root, ee_path) : NULL;
  FILE *bb = open_product(root, bb_path);
  int rc = 1;

  if (!check || !bb || (ee_path && !ee) ||
      planck_fits_image_header(check, 1, &axis) ||
      planck_fits_read_f64(check, input, axis))
    goto out_close;
  for (int ell = 0; ell < COUNT; ++ell) {
    if (ee)
      spectra[ell].ee = input[ell];
    spectra[ell].bb = input[(ee ? COUNT : 0) + ell];
  }
  rc = planck_simall_score(ee, bb, spectra, COUNT, input[axis - 1],
			   &likelihood) ||
       !(fabs(likelihood - expected) < 1e-6);
out_close:
  if (check)
    fclose(check);
  if (ee)
    fclose(ee);
  if (bb)
    fclose(bb);
  printf("PR3 SimAll check score %.10f (expected %.10f)\n", likelihood,
	 expected);
  return rc;
}

static int simall_bb(void)
{
  return check_simall_polarization(PLANCK_SIMALL_BB "/check_param", NULL,
				   PLANCK_SIMALL_BB "/lkl_0/probBB",
				   -194.9613148);
}

static int simall_eebb(void)
{
  return check_simall_polarization(
      PLANCK_SIMALL_EEBB "/check_param", PLANCK_SIMALL_EEBB "/lkl_0/probEE",
      PLANCK_SIMALL_EEBB "/lkl_0/probBB", -392.951107);
}

/** Compare the baseline bandpower likelihood at the released fiducial model. */
static int check_lensing(const char *release, int marginal, double expected,
			 double expected_calibrated)
{
  const char *entries[] = {"bins",   "cors",   "cor0",
			   "pp_hat", "siginv", "cl_fid"};
  enum { count = PLANCK_PR3_LENSING_LMAX + 1, fid_count = 4 * count };
  FILE *files[sizeof entries / sizeof entries[0]] = {0};
  double *fiducial = malloc(fid_count * sizeof *fiducial);
  cmb_point_t *spectra = calloc(count, sizeof *spectra);
  planck_lensing_t *data = NULL;
  double value = 0., calibrated = 0.;
  const int axis = marginal ? count : fid_count;
  int rc = 1;

  if (!fiducial || !spectra)
    goto out_release;
  for (size_t i = 0; i < sizeof entries / sizeof entries[0]; ++i) {
    char path[256];

    snprintf(path, sizeof path, "%s/%s", release, entries[i]);
    files[i] = open_product(root, path);
    if (!files[i])
      goto out_release;
  }
  data = marginal ? planck_lensing_load_marginal(files[0], files[1], files[2],
						 files[3], files[4])
		  : planck_lensing_load(files[0], files[1], files[2], files[3],
					files[4]);
  if (!data || planck_fits_image_header(files[5], 1, &axis) ||
      planck_fits_read_f64(files[5], fiducial, axis))
    goto out_release;
  for (size_t ell = 0; ell < count; ++ell) {
    spectra[ell].phi_phi = fiducial[ell];
    if (!marginal) {
      spectra[ell].tt = fiducial[count + ell];
      spectra[ell].ee = fiducial[2 * count + ell];
      spectra[ell].te = fiducial[3 * count + ell];
    }
  }
  if (planck_lensing_score(data, spectra, count, 1., &value) ||
      planck_lensing_score(data, spectra, count, 1.02, &calibrated) ||
      fabs(value - expected) > 1e-10 ||
      fabs(calibrated - expected_calibrated) > 1e-10 ||
      !planck_lensing_score(data, spectra, count - 1, 1., &value))
    goto out_release;
  rc = 0;
out_release:
  if (rc)
    fprintf(stderr, "PR3 lensing verification failed (%.16g, %.16g)\n", value,
	    calibrated);
  planck_lensing_free(data);
  for (size_t i = 0; i < sizeof files / sizeof files[0]; ++i)
    if (files[i])
      fclose(files[i]);
  free(spectra);
  free(fiducial);
  return rc;
}

static int lensing(void)
{
  return check_lensing(PLANCK_PR3_LENSING, 0, -4.421024272523789,
		       -9.328216968333697);
}

static int lensing_marginal(void)
{
  return check_lensing(PLANCK_PR3_LENSING_MARGINAL, 1, -4.604570630455467,
		       -4.604570630455467);
}

/** Verify all three spectral shapes against independently binned values. */
static int check_plik_foregrounds(const planck_plik_t *data,
				  planck_plik_model_t *model)
{
  const double point_sources[PLANCK_PLIK_MAPS][PLANCK_PLIK_MAPS] = {[1][2] =
									40.};
  const double dust_ee[PLANCK_PLIK_MAPS][PLANCK_PLIK_MAPS] = {[4][5] = .8};
  const double dust_te[PLANCK_PLIK_MAPS][PLANCK_PLIK_MAPS] = {[1][5] = .3};
  FILE *ksz = open_product(root, PLANCK_PR3_PLIK "/component_5/template");
  double score = 0.;

  memset(model, 0, sizeof *model);
  int failed =
      planck_plik_add_power_law(data, point_sources, 3000., 0., model) ||
      planck_plik_add_power_law(data, dust_ee, 500., -2.4, model) ||
      planck_plik_add_power_law(data, dust_te, 500., -2.6, model) ||
      planck_plik_add_ksz(data, ksz, 1.7, model) ||
      planck_plik_score(data, model, &score);

  if (ksz)
    fclose(ksz);
  if (failed || fabs(score - (-455709.36477109627)) > 1e-6 ||
      fabs(model->band[0][1][2] - 4.441493171987242e-05) > 1e-14 ||
      fabs(model->band[50][4][5] - 2.9141627255144253e-05) > 1e-14 ||
      fabs(model->band[100][1][5] - 1.7407151971912315e-06) > 1e-15) {
    fprintf(stderr, "PR3 Plik foreground verification failed (%.16g)\n", score);
    return 1;
  }
  return 0;
}

/** Verify the released CIB and SZ templates at nonzero cross-correlation. */
static int check_plik_cib_sz(const planck_plik_t *data,
			     planck_plik_model_t *model)
{
  FILE *cib = open_product(root, PLANCK_PR3_PLIK "/component_1/template");
  FILE *cross = open_product(root, PLANCK_PR3_PLIK "/component_2/template");
  FILE *sz = open_product(root, PLANCK_PR3_PLIK "/component_3/template");
  double score = 0.;

  memset(model, 0, sizeof *model);
  int failed =
      planck_plik_add_cib_sz(data, cib, sz, cross, 60., -1.1, 4.2, .3, model) ||
      planck_plik_score(data, model, &score);

  if (cib)
    fclose(cib);
  if (cross)
    fclose(cross);
  if (sz)
    fclose(sz);
  if (failed || fabs(score - (-436850.6619861773)) > 1e-6 ||
      fabs(model->band[0][0][0] - .0016033469506935279) > 1e-14 ||
      fabs(model->band[100][1][2] - 5.076890378738145e-05) > 1e-14 ||
      fabs(model->band[150][2][2] - .00010702910536097829) > 1e-14) {
    fprintf(stderr, "PR3 CIB and SZ verification failed (%.16g)\n", score);
    return 1;
  }
  return 0;
}

/** Score the official release vector with the complete baseline model. */
static int check_plik_release(const planck_plik_t *data, cmb_point_t *spectra)
{
  enum {
    COUNT = CMB_HIGH_MIN_ELL + 1,
    CHECK_SIZE = 3 * COUNT + PLANCK_PLIK_NUISANCE_COUNT
  };
  const int axis = CHECK_SIZE;
  const char *const entries[] = {
      "component_1/template",  "component_2/template",	"component_3/template",
      "component_5/template",  "component_6/template",	"component_9/template",
      "component_10/template", "component_11/template",
  };
  FILE *files[sizeof entries / sizeof entries[0]] = {0};
  FILE *check = open_product(root, PLANCK_PR3_PLIK "/../check_param");
  double *parameters = malloc(CHECK_SIZE * sizeof *parameters);
  double score = 0.;
  int rc = 1;

  if (!parameters || !check || planck_fits_image_header(check, 1, &axis) ||
      planck_fits_read_f64(check, parameters, CHECK_SIZE))
    goto out_release;
  for (size_t i = 0; i < sizeof files / sizeof files[0]; ++i) {
    char path[256];

    snprintf(path, sizeof path, "%s/%s", PLANCK_PR3_PLIK, entries[i]);
    files[i] = open_product(root, path);
    if (!files[i])
      goto out_release;
  }
  for (size_t ell = 0; ell < COUNT; ++ell) {
    spectra[ell].tt = parameters[ell];
    spectra[ell].ee = parameters[COUNT + ell];
    spectra[ell].te = parameters[2 * COUNT + ell];
  }
  const planck_plik_foregrounds_t foregrounds = {
      files[0], files[1], files[2], files[3],
      files[4], files[5], files[6], files[7],
  };
  if (planck_plik_evaluate(data, &foregrounds, spectra, COUNT,
			   parameters + 3 * COUNT, &score) ||
      fabs(score - (-1172.465414)) > 1e-5)
    goto out_release;

  printf("PR3 official Plik check score: %.12f\n", score);
  rc = 0;
out_release:
  if (rc)
    fprintf(stderr, "PR3 official Plik check score: %.16g\n", score);
  for (size_t i = 0; i < sizeof files / sizeof files[0]; ++i)
    if (files[i])
      fclose(files[i]);
  if (check)
    fclose(check);
  free(parameters);
  return rc;
}

/** Compare the release Gaussian kernel with independently binned spectra. */
static int plik(void)
{
  planck_plik_products_t products = {
      .bin_min = open_product(root, PLANCK_PR3_PLIK "/bin_lmin"),
      .bin_max = open_product(root, PLANCK_PR3_PLIK "/bin_lmax"),
      .weights = open_product(root, PLANCK_PR3_PLIK "/bin_ws"),
      .mixing = open_product(root, PLANCK_PR3_PLIK "/A_cmb"),
      .mask = open_product(root, PLANCK_PR3_PLIK "/criterion_gauss_mask"),
      .order = open_product(root, PLANCK_PR3_PLIK "/criterion_gauss_ordering"),
      .observed = open_product(root, PLANCK_PR3_PLIK "/Rq_hat"),
      .precision = open_product(root, PLANCK_PR3_PLIK "/criterion_gauss_mat"),
      .calibration_maps =
	  open_product(root, PLANCK_PR3_PLIK "/component_12/im"),
      .calibration_weights =
	  open_product(root, PLANCK_PR3_PLIK "/component_12/w"),
      .calibration_pairs =
	  open_product(root, PLANCK_PR3_PLIK "/component_12/other"),
  };
  FILE *files[] = {products.bin_min,
		   products.bin_max,
		   products.weights,
		   products.mixing,
		   products.mask,
		   products.order,
		   products.observed,
		   products.precision,
		   products.calibration_maps,
		   products.calibration_weights,
		   products.calibration_pairs};
  planck_plik_t *data = planck_plik_load(&products);
  size_t count = CMB_HIGH_MIN_ELL + 1;
  cmb_point_t *spectra = calloc(count, sizeof *spectra);
  planck_plik_model_t *model = calloc(1, sizeof *model);
  const double gains[] = {.92, 1.08, .97, 1.03, 1.11};
  double zero = 0., synthetic = 0., calibrated = 0.;
  int rc = 1;

  if (!data || !spectra || !model || planck_plik_score(data, model, &zero))
    goto out_release;
  for (size_t ell = 0; ell < count; ++ell) {
    double index = (double)(ell + 1);
    double scale = 1. / (index * index);

    spectra[ell].tt = 1000. * scale;
    spectra[ell].ee = 10. * scale;
    spectra[ell].te = -20. * scale;
  }
  if (planck_plik_bin_cmb(data, spectra, count, model) ||
      planck_plik_score(data, model, &synthetic) ||
      fabs(zero - (-455939.99085813964)) > 1e-6 ||
      fabs(synthetic - (-325946.9609520449)) > 1e-6 ||
      !planck_plik_calibrate(data, gains, 0., 1.02, model) ||
      planck_plik_calibrate(data, gains, 1.04, 1.02, model) ||
      planck_plik_score(data, model, &calibrated) ||
      fabs(calibrated - (-331826.81213531864)) > 1e-6)
    goto out_release;
  const double dust[PLANCK_PLIK_MAPS][PLANCK_PLIK_MAPS] = {
      [0][0] = 7.,
      [1][1] = 9.,
      [2][2] = 83.,
      [1][2] = 20.,
  };
  const double noise[PLANCK_PLIK_MAPS][PLANCK_PLIK_MAPS] = {
      [3][3] = 1.,
      [4][4] = 1.,
      [5][5] = 1.,
  };
  FILE *dust_file = open_product(root, PLANCK_PR3_PLIK "/component_6/template");
  FILE *noise_file =
      open_product(root, PLANCK_PR3_PLIK "/component_10/template");
  double templates = 0.;

  memset(model, 0, sizeof *model);
  int failed =
      planck_plik_add_template(data, dust_file, dust, NULL, 200, model) ||
      planck_plik_add_template(data, noise_file, noise, NULL, 0, model) ||
      planck_plik_score(data, model, &templates);
  if (dust_file)
    fclose(dust_file);
  if (noise_file)
    fclose(noise_file);
  if (failed || fabs(templates - (-441823.2193593508)) > 1e-6 ||
      fabs(model->band[0][0][0] - .13989244221818384) > 1e-12 ||
      fabs(model->band[100][4][4] - 1.6242846416675942e-6) > 1e-15) {
    fprintf(stderr, "PR3 Plik template verification failed (%.16g)\n",
	    templates);
    goto out_release;
  }
  rc = check_plik_foregrounds(data, model) || check_plik_cib_sz(data, model) ||
       check_plik_release(data, spectra);
out_release:
  if (rc)
    fprintf(stderr, "PR3 Plik Gaussian verification failed (%.16g, %.16g)\n",
	    zero, synthetic);
  for (size_t i = 0; i < sizeof files / sizeof files[0]; ++i)
    if (files[i])
      fclose(files[i]);
  free(model);
  free(spectra);
  planck_plik_free(data);
  return rc;
}

static int check_plik_lite(const char *release, int polarization,
			   double expected)
{
  static const char *const entries[] = {
      "check_param",
      "lkl_0/_external/blmin.dat",
      "lkl_0/_external/blmax.dat",
      "lkl_0/_external/bweight.dat",
      "lkl_0/_external/cl_cmb_plik_v22.dat",
      "lkl_0/_external/c_matrix_plik_v22.dat",
  };
  enum { COUNT = CMB_HIGH_MIN_ELL + 1 };
  const int axis = (polarization ? 3 : 1) * COUNT + 1;
  FILE *files[sizeof entries / sizeof entries[0]] = {0};
  double *input = malloc((size_t)axis * sizeof *input);
  cmb_point_t *spectra = calloc(COUNT, sizeof *spectra);
  planck_plik_lite_t *data = NULL;
  double score = NAN;
  int rc = 1;

  if (!input || !spectra)
    goto out_close;
  for (size_t i = 0; i < sizeof files / sizeof files[0]; ++i) {
    char path[256];

    snprintf(path, sizeof path, "%s/%s", release, entries[i]);
    files[i] = open_product(root, path);
    if (!files[i])
      goto out_close;
  }
  if (planck_fits_image_header(files[0], 1, &axis) ||
      planck_fits_read_f64(files[0], input, axis))
    goto out_close;
  for (int ell = 0; ell < COUNT; ++ell) {
    spectra[ell].tt = input[ell];
    if (polarization) {
      spectra[ell].ee = input[COUNT + ell];
      spectra[ell].te = input[2 * COUNT + ell];
    }
  }
  data = planck_plik_lite_load(files[1], files[2], files[3], files[4], files[5],
			       polarization);
  rc = planck_plik_lite_score(data, spectra, COUNT, input[axis - 1], &score) ||
       !(fabs(score - expected) < 1e-6);
out_close:
  planck_plik_lite_free(data);
  for (size_t i = 0; i < sizeof files / sizeof files[0]; ++i)
    if (files[i])
      fclose(files[i]);
  free(input);
  free(spectra);
  printf("PR3 Plik Lite check score %.10f (expected %.10f)\n", score, expected);
  return rc;
}

static int plik_lite_tt(void)
{
  return check_plik_lite(PLANCK_PLIK_LITE_TT, 0, -103.5989675);
}

static int plik_lite_ttteee(void)
{
  return check_plik_lite(PLANCK_PLIK_LITE_TTTEEE, 1, -292.2863113);
}

static int plik_tt(void)
{
  static const char *const entries[] = {
      "bin_lmin",
      "bin_lmax",
      "bin_ws",
      "A_cmb",
      "criterion_gauss_mask",
      "criterion_gauss_ordering",
      "Rq_hat",
      "criterion_gauss_mat",
      "component_9/im",
      "component_9/w",
      "component_9/other",
      "component_1/template",
      "component_2/template",
      "component_3/template",
      "component_5/template",
      "component_6/template",
      "component_7/template",
      "component_8/template",
      "../check_param",
  };
  enum {
    COUNT = CMB_HIGH_MIN_ELL + 1,
    SIZE = COUNT + PLANCK_PLIK_TT_NUISANCE_COUNT
  };
  const int axis = SIZE;
  FILE *files[sizeof entries / sizeof entries[0]] = {0};
  double *input = malloc(SIZE * sizeof *input);
  cmb_point_t *spectra = calloc(COUNT, sizeof *spectra);
  planck_plik_t *data = NULL;
  double score = NAN;
  int rc = 1;

  if (!input || !spectra)
    goto out_close;
  for (size_t i = 0; i < sizeof files / sizeof files[0]; ++i) {
    char path[256];

    snprintf(path, sizeof path, "%s/%s", PLANCK_PR3_PLIK_TT, entries[i]);
    files[i] = open_product(root, path);
    if (!files[i])
      goto out_close;
  }
  if (planck_fits_image_header(files[18], 1, &axis) ||
      planck_fits_read_f64(files[18], input, SIZE))
    goto out_close;
  for (int ell = 0; ell < COUNT; ++ell)
    spectra[ell].tt = input[ell];
  const planck_plik_products_t products = {
      files[0], files[1], files[2], files[3], files[4],	 files[5],
      files[6], files[7], files[8], files[9], files[10],
  };
  const planck_plik_foregrounds_t foregrounds = {
      files[11], files[12], files[13], files[14],
      files[15], files[16], NULL,      files[17],
  };
  data = planck_plik_load_tt(&products);
  rc = planck_plik_evaluate_tt(data, &foregrounds, spectra, COUNT,
			       input + COUNT, &score) ||
       !(fabs(score - (-380.3410263)) < 3e-5);
out_close:
  planck_plik_free(data);
  for (size_t i = 0; i < sizeof files / sizeof files[0]; ++i)
    if (files[i])
      fclose(files[i]);
  free(input);
  free(spectra);
  printf("PR3 Plik TT check score %.10f\n", score);
  return rc;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(plik_tt),
      TEST_CASE(commander),
      TEST_CASE(simall),
      TEST_CASE(simall_bb),
      TEST_CASE(simall_eebb),
      TEST_CASE(out_of_bounds),
      TEST_CASE(lensing),
      TEST_CASE(lensing_marginal),
      TEST_CASE(plik),
      TEST_CASE(plik_lite_tt),
      TEST_CASE(plik_lite_ttteee),
  };
  if (argc != 2 && argc != 4)
    return 2;
  root = argv[argc - 1];
  return run_test_cases(argc - 1, argv, cases, sizeof cases / sizeof cases[0]);
}
