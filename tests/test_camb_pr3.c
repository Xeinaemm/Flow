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
  return 0;
}
