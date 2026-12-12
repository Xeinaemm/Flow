#include <cmb/cmb.h>
#include <math.h>
#include <stdio.h>

/* The CAMB text tables store D_l and [l(l+1)]^2 C_l^phiphi / (2 pi).
 * Pass the resulting raw C_l through exactly the same four likelihoods
 * as a CLI prediction, independently of perturbation evolution. */
static int read_reference(FILE *fp, cmb_point_t *linear, cmb_point_t *mead)
{
  char header[512];
  if (!fgets(header, sizeof header, fp))
    return 1;
  for (int ell = 2; ell <= CMB_HIGH_MIN_ELL; ++ell) {
    int index;
    double values[19];
    if (fscanf(fp, "%d", &index) != 1 || index != ell)
      return 1;
    for (size_t i = 0; i < 19; ++i)
      if (fscanf(fp, "%lf", values + i) != 1 || !isfinite(values[i]))
	return 1;
    double ll = ell * (ell + 1.), f = 2. * acos(-1.) / ll;
    for (int model = 0; model < 2; ++model) {
      double *v = values + model * 7;
      cmb_point_t *rows = model ? mead : linear;
      rows[ell] =
	  (cmb_point_t){v[0] * f, v[1] * f, v[2] * f, v[3] * f, v[4] * f / ll};
    }
  }
  return 0;
}

static int selected_products(cmb_options_t options, const cmb_point_t *linear,
			     const cmb_point_t *mead, size_t count)
{
  cmb_planck_loglike_t scores[2] = {0};
  /* Full-score regression on the CAMB columns with A_planck fixed to 1.
   * test_planck_low separately checks each product's release vector. */
  const double expected[3][2] = {{-790.920125090, -789.987641682},
				 {-703.129286681, -701.938620624},
				 {-514.322816777, -513.236918103}};
  options.planck_low = CMB_LOW_TT_EEBB;
  options.planck_lensing = CMB_LENSING_MARGINAL;
  options.a_planck_set = 1;
  options.a_planck = 1.;
  for (int i = CMB_PLIK_TT; i <= CMB_PLIK_LITE_TT; ++i) {
    options.planck_plik = i;
    if (cmb_planck_evaluate(&options, linear, mead, count, scores))
      return 1;
    for (int j = 0; j < 2; ++j) {
      cmb_planck_loglike_t s = scores[j];
      printf("PR3 variant %d, model %d: Commander %.12g SimAll %.12g "
	     "lensing %.12g Plik %.12g total %.12g\n",
	     i, j, s.commander, s.simall, s.lensing, s.plik, s.total);
      if (!(fabs(s.total - expected[i - CMB_PLIK_TT][j]) < 1e-6) ||
	  !(s.plik < 0.) || !(s.lensing < 0.) || !(s.simall < 0.) ||
	  !(s.commander < 0.))
	return 1;
    }
  }
  options.planck_plik = CMB_PLIK_TT;
  options.nuisance = "{\"calib_100P\":1}";
  if (!cmb_planck_evaluate(&options, linear, mead, count, scores))
    return 1;
  options.nuisance = NULL;
  options.planck_plik = 100;
  return !cmb_planck_evaluate(&options, linear, mead, count, scores);
}

int main(int argc, char **argv)
{
  enum { count = CMB_HIGH_MIN_ELL + 1 };
  static cmb_point_t linear[count], mead[count];
  if (argc != 3)
    return 2;
  FILE *fp = fopen(argv[1], "r");
  if (!fp)
    return 1;
  int failed = read_reference(fp, linear, mead);
  fclose(fp);
  if (failed)
    return 1;
  cmb_options_t options = {.lmax = count - 1,
			   .planck_root = argv[2],
			   .planck_low = 1,
			   .planck_lensing = 1,
			   .planck_plik = 1};
  cmb_planck_loglike_t scores[2] = {{.total = 3.}, {.total = 4.}};
  if (!cmb_planck_evaluate(&options, linear, mead, count - 1, scores) ||
      scores[0].total != 3. || scores[1].total != 4. ||
      cmb_planck_evaluate(&options, linear, mead, count, scores))
    return 1;
  /* Regression scores from the pre-refactor native evaluator on the
   * separately generated CAMB 1.6.6 linear and HMcode 2020 spectra. */
  const cmb_planck_loglike_t expected[] = {
      {-11.7256723622, -198.009361428, -4.34669945806, -1173.32235133,
       -1387.40408458},
      {-11.7257945614, -198.009361428, -4.40803146569, -1172.44348340,
       -1386.58667085}};
  for (int i = 0; i < 2; ++i) {
    const cmb_planck_loglike_t s = scores[i], r = expected[i];
    printf("CAMB model %d: Commander %.12g SimAll %.12g lensing %.12g Plik "
	   "%.12g total %.12g\n",
	   i, s.commander, s.simall, s.lensing, s.plik, s.total);
    if (!(fabs(s.commander - r.commander) < 1e-6 &&
	  fabs(s.simall - r.simall) < 1e-6 &&
	  fabs(s.lensing - r.lensing) < 1e-6 && fabs(s.plik - r.plik) < 1e-6 &&
	  fabs(s.total - r.total) < 1e-6))
      return 1;
  }
  return selected_products(options, linear, mead, count);
}
