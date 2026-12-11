/* Planck 2018 PR3 foreground-marginalized high-multipole likelihood. */
#include <math.h>
#include <planck/planck_plik_lite.h>
#include <stdint.h>
#include <stdlib.h>

enum {
  MIN_ELL = 30,
  TT_BINS = 215,
  POL_BINS = 199,
  TOTAL_BINS = TT_BINS + 2 * POL_BINS,
  WEIGHT_COUNT = CMB_HIGH_MIN_ELL - MIN_ELL + 1,
};

struct planck_plik_lite_t {
  int bins;
  int lower[TT_BINS], upper[TT_BINS];
  double weights[WEIGHT_COUNT];
  double observed[TOTAL_BINS];
  double factor[TOTAL_BINS][TOTAL_BINS];
};

static int read_covariance(FILE *file, planck_plik_lite_t *data)
{
  /* The x86-64 release covariance is one little-endian Fortran record.
   * Its serialized upper triangle is the row-major lower triangle here.
   */
  const uint32_t bytes = sizeof data->factor;
  uint32_t start, end;

  if (fread(&start, sizeof start, 1, file) != 1 || start != bytes ||
      fread(data->factor, bytes, 1, file) != 1 ||
      fread(&end, sizeof end, 1, file) != 1 || end != bytes)
    return 1;
  for (int i = 0; i < data->bins; ++i)
    for (int j = 0; j <= i; ++j) {
      double value = data->factor[i][j];

      for (int k = 0; k < j; ++k)
	value -= data->factor[i][k] * data->factor[j][k];
      if (!isfinite(value) || (i == j && value <= 0.))
	return 1;
      data->factor[i][j] = i == j ? sqrt(value) : value / data->factor[j][j];
    }
  return 0;
}

planck_plik_lite_t *planck_plik_lite_load(FILE *lower, FILE *upper,
					  FILE *weights, FILE *observed,
					  FILE *covariance, int polarization)
{
  if (!lower || !upper || !weights || !observed || !covariance)
    return NULL;
  planck_plik_lite_t *data = malloc(sizeof *data);

  if (!data)
    return NULL;
  data->bins = polarization ? TOTAL_BINS : TT_BINS;
  int next = 0;
  for (int i = 0; i < TT_BINS; ++i) {
    double lo, hi;

    if (fscanf(lower, "%lf", &lo) != 1 || fscanf(upper, "%lf", &hi) != 1 ||
	lo != next || !(hi >= lo && hi < WEIGHT_COUNT) || trunc(hi) != hi)
      goto out_free;
    data->lower[i] = next;
    data->upper[i] = (int)hi;
    next = (int)hi + 1;
  }
  if (next != WEIGHT_COUNT)
    goto out_free;
  for (int i = 0; i < WEIGHT_COUNT; ++i)
    if (fscanf(weights, "%lf", data->weights + i) != 1 ||
	!isfinite(data->weights[i]))
      goto out_free;
  for (int i = 0; i < data->bins; ++i) {
    int ell;
    double sigma;

    if (fscanf(observed, "%d%lf%lf", &ell, data->observed + i, &sigma) != 3 ||
	!isfinite(data->observed[i]))
      goto out_free;
  }
  if (read_covariance(covariance, data))
    goto out_free;
  return data;
out_free:
  free(data);
  return NULL;
}

void planck_plik_lite_free(planck_plik_lite_t *data) { free(data); }

int planck_plik_lite_score(const planck_plik_lite_t *data,
			   const cmb_point_t *spectra, size_t count,
			   double a_planck, double *score)
{
  if (!data || !spectra || !score || count <= CMB_HIGH_MIN_ELL ||
      !isfinite(a_planck) || a_planck <= 0.)
    return 1;
  const double calibration = (1. / a_planck) / a_planck;
  double whitened[TOTAL_BINS], chi_squared = 0.;

  for (int i = 0; i < data->bins; ++i) {
    int channel = i < TT_BINS ? 0 : 1 + (i - TT_BINS) / POL_BINS;
    int bin = channel ? (i - TT_BINS) % POL_BINS : i;
    double prediction = 0.;

    for (int j = data->lower[bin]; j <= data->upper[bin]; ++j) {
      const cmb_point_t *point = spectra + MIN_ELL + j;
      double cl =
	  channel == 0 ? point->tt : (channel == 1 ? point->te : point->ee);

      prediction += data->weights[j] * cl;
    }
    double residual = prediction * calibration - data->observed[i];
    for (int j = 0; j < i; ++j)
      residual -= data->factor[i][j] * whitened[j];
    whitened[i] = residual / data->factor[i][i];
    chi_squared += whitened[i] * whitened[i];
  }
  if (!isfinite(chi_squared))
    return 1;
  *score = -.5 * chi_squared;
  return 0;
}
