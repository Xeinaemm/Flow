/* Planck 2018 PR3 foreground-marginalized high-multipole likelihood. */
#include <constants.h>
#include <helpers/real_io.h>
#include <planck/planck_plik_lite.h>
#include <stdint.h>
#include <stdlib.h>

/** Multipole and bandpower counts for the PR3 Plik-lite likelihood. */
enum {
  MIN_ELL = PLANCK_PLIK_FIRST_ELL,
  TT_BINS = PLANCK_PLIK_BANDS,
  POL_BINS = 199,
  TOTAL_BINS = TT_BINS + 2 * POL_BINS,
  WEIGHT_COUNT = CMB_HIGH_MIN_ELL - MIN_ELL + 1,
};

/** Loaded Plik-lite bin bounds, weights, observed bandpowers, and Cholesky covariance factor. */
struct planck_plik_lite_t {
  int bins;
  int lower[TT_BINS], upper[TT_BINS];
  real_t weights[WEIGHT_COUNT];
  real_t observed[TOTAL_BINS];
  real_t factor[TOTAL_BINS][TOTAL_BINS];
};

/** Read the release covariance record and Cholesky-factor the active submatrix.
 * @param file Open binary stream positioned at the Fortran record header.
 * @param data Handle whose @c bins count is set and @c factor matrix is filled.
 * @return Zero on success, one on malformed record, read error, or non-positive-definite covariance. */
static int read_covariance(FILE* file, planck_plik_lite_t* data) {
  /* The x86-64 release covariance is one little-endian Fortran record.
   * Its serialized upper triangle is the row-major lower triangle here.
   */
  const uint32_t bytes = TOTAL_BINS * TOTAL_BINS * PLANCK_BINARY64_BYTES;
  uint32_t start, end;
  double stored_row[TOTAL_BINS];

  if (fread(&start, sizeof start, 1, file) != 1 || start != bytes) return 1;
  for (int i = 0; i < TOTAL_BINS; ++i) {
    if (fread(stored_row, sizeof stored_row, 1, file) != 1) return 1;
    if (i < data->bins)
      for (int j = 0; j <= i; ++j) data->factor[i][j] = stored_row[j];
  }
  if (fread(&end, sizeof end, 1, file) != 1 || end != bytes) return 1;
  for (int i = 0; i < data->bins; ++i)
    for (int j = 0; j <= i; ++j) {
      real_t value = data->factor[i][j];

      for (int k = 0; k < j; ++k) value -= data->factor[i][k] * data->factor[j][k];
      if (!real_isfinite(value) || (i == j && value <= 0.)) return 1;
      data->factor[i][j] = i == j ? real_sqrt(value) : value / data->factor[j][j];
    }
  return 0;
}

planck_plik_lite_t* planck_plik_lite_load(FILE* lower, FILE* upper, FILE* weights, FILE* observed, FILE* covariance,
                                          int polarization) {
  if (!lower || !upper || !weights || !observed || !covariance) return NULL;
  planck_plik_lite_t* data = malloc(sizeof *data);

  if (!data) return NULL;
  data->bins = polarization ? TOTAL_BINS : TT_BINS;
  int next = 0;
  for (int i = 0; i < TT_BINS; ++i) {
    real_t lo, hi;

    if (real_read(lower, &lo) || real_read(upper, &hi) || lo != next || !(hi >= lo && hi < WEIGHT_COUNT) ||
        real_trunc(hi) != hi)
      goto out_free;
    data->lower[i] = next;
    data->upper[i] = (int)hi;
    next = (int)hi + 1;
  }
  if (next != WEIGHT_COUNT) goto out_free;
  for (int i = 0; i < WEIGHT_COUNT; ++i)
    if (real_read(weights, data->weights + i) || !real_isfinite(data->weights[i])) goto out_free;
  for (int i = 0; i < data->bins; ++i) {
    int ell;
    real_t sigma;

    if (fscanf(observed, "%d", &ell) != 1 || real_read(observed, data->observed + i) || real_read(observed, &sigma) ||
        !real_isfinite(data->observed[i]))
      goto out_free;
  }
  if (read_covariance(covariance, data)) goto out_free;
  return data;
out_free:
  free(data);
  return NULL;
}

void planck_plik_lite_free(planck_plik_lite_t* data) { free(data); }

int planck_plik_lite_score(const planck_plik_lite_t* data, const cmb_point_t* spectra, size_t count, real_t a_planck,
                           real_t* score) {
  if (!data || !spectra || !score || count <= CMB_HIGH_MIN_ELL || !real_isfinite(a_planck) || a_planck <= 0.) return 1;
  const real_t calibration = (REAL_C(1.) / a_planck) / a_planck;
  real_t whitened[TOTAL_BINS], chi_squared = 0.;

  for (int i = 0; i < data->bins; ++i) {
    int channel = i < TT_BINS ? 0 : 1 + (i - TT_BINS) / POL_BINS;
    int bin = channel ? (i - TT_BINS) % POL_BINS : i;
    real_t prediction = 0.;

    for (int j = data->lower[bin]; j <= data->upper[bin]; ++j) {
      const cmb_point_t* point = spectra + MIN_ELL + j;
      real_t cl = channel == 0 ? point->tt : (channel == 1 ? point->te : point->ee);

      prediction += data->weights[j] * cl;
    }
    real_t residual = prediction * calibration - data->observed[i];
    for (int j = 0; j < i; ++j) residual -= data->factor[i][j] * whitened[j];
    whitened[i] = residual / data->factor[i][i];
    chi_squared += whitened[i] * whitened[i];
  }
  if (!real_isfinite(chi_squared)) return 1;
  *score = -.5 * chi_squared;
  return 0;
}
