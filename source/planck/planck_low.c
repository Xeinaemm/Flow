/* PR3 low-ell likelihoods. See Planck 2018 V, doi:10.1051/0004-6361/201936386,
 * and the released SimAll and Gaussianized Blackwell-Rao data conventions.
 */
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <planck/planck_fits.h>
#include <planck/planck_low.h>
#include <stdlib.h>
#include <string.h>

/** Loaded Commander spline/Cholesky tables and SimAll probability histograms. */
struct planck_low_t {
  real_t grid[3][PLANCK_LOW_MULTIPOLE_COUNT][PLANCK_COMMANDER_BINS];
  real_t lower[PLANCK_LOW_MULTIPOLE_COUNT][PLANCK_LOW_MULTIPOLE_COUNT];
  real_t mu[PLANCK_LOW_MULTIPOLE_COUNT], min[PLANCK_LOW_MULTIPOLE_COUNT], max[PLANCK_LOW_MULTIPOLE_COUNT], offset;
  int commander;
  real_t *ee, *bb;
};

/** Advance past FITS padding at the end of an image HDU payload.
 * @param file Open FITS stream positioned @p read_bytes into the payload.
 * @param data_bytes Logical byte length of the image payload.
 * @param read_bytes Number of bytes already consumed from the payload.
 * @return Zero on success, one if seeking fails. */
static int skip_image_tail(FILE* file, size_t data_bytes, size_t read_bytes) {
  size_t aligned = (data_bytes + PLANCK_FITS_BLOCK_BYTES - 1) / PLANCK_FITS_BLOCK_BYTES * PLANCK_FITS_BLOCK_BYTES;

  return fseek(file, (long)(aligned - read_bytes), SEEK_CUR) != 0;
}

/** Compute the in-place lower-triangular Cholesky factor of a covariance matrix.
 * @param rows Symmetric covariance matrix whose lower triangle is replaced by L.
 * @return Zero on success, one if a value is nonfinite or the matrix is not positive definite. */
static int cholesky(real_t rows[PLANCK_LOW_MULTIPOLE_COUNT][PLANCK_LOW_MULTIPOLE_COUNT]) {
  for (int i = 0; i < PLANCK_LOW_MULTIPOLE_COUNT; ++i) {
    for (int j = 0; j <= i; ++j) {
      real_t value = rows[i][j];
      for (int k = 0; k < j; ++k) value -= rows[i][k] * rows[j][k];
      if (!real_isfinite(value) || (i == j && value <= 0.)) return 1;
      rows[i][j] = i == j ? real_sqrt(value) : value / rows[j][j];
    }
  }
  return 0;
}

/** Evaluate the Commander Gaussianized Blackwell-Rao log-likelihood.
 * @param data Loaded low-ell handle containing Commander spline and Cholesky data.
 * @param dl Temperature D_l for ell=2..29 in microkelvin squared, scaled by a_planck^-2.
 * @return Log-likelihood offset to zero at the reference spectrum, or -INFINITY
 * outside the spline domain or where its derivative is nonpositive. */
static real_t commander_score(const planck_low_t* data, const real_t* dl) {
  real_t solved[PLANCK_LOW_MULTIPOLE_COUNT], likelihood = 0.;

  for (int i = 0; i < PLANCK_LOW_MULTIPOLE_COUNT; ++i) {
    const real_t *x = data->grid[0][i], *y = data->grid[1][i];
    const real_t* d2 = data->grid[2][i];
    int lo = 0, hi = PLANCK_COMMANDER_BINS - 1;
    real_t a, b, h, transformed, derivative;

    if (dl[i] < data->min[i] || dl[i] > data->max[i]) return -INFINITY;
    while (hi - lo > 1) {
      int middle = lo + (hi - lo) / 2;
      if (dl[i] < x[middle])
        hi = middle;
      else
        lo = middle;
    }
    h = x[hi] - x[lo];
    b = (dl[i] - x[lo]) / h;
    a = 1. - b;
    transformed = a * y[lo] + b * y[hi] + ((a * a * a - a) * d2[lo] + (b * b * b - b) * d2[hi]) * h * h / 6.;
    derivative = (y[hi] - y[lo]) / h + ((1. - 3. * a * a) * d2[lo] + (3. * b * b - 1.) * d2[hi]) * h / 6.;
    if (derivative <= 0.) return -INFINITY;
    transformed -= data->mu[i];
    for (int j = 0; j < i; ++j) transformed -= data->lower[i][j] * solved[j];
    solved[i] = transformed / data->lower[i][i];
    likelihood += real_log(derivative) - .5 * solved[i] * solved[i];
  }
  return likelihood - data->offset;
}

/** Load the Commander sigma FITS image tables and reference offset.
 * @param file Open FITS stream positioned at the first HDU header.
 * @param dataset Handle receiving the spline grid, mean, Cholesky factor, bounds, and offset.
 * @return Zero on success, one on header/read error, invalid grid, non-positive-definite covariance, or nonfinite
 * offset. */
static int load_commander(FILE* file, planck_low_t* dataset) {
  const int cube[] = {PLANCK_COMMANDER_BINS, PLANCK_COMMANDER_ROWS, 3};
  const int vector[] = {PLANCK_COMMANDER_ROWS};
  const int covariance[] = {PLANCK_COMMANDER_ROWS, PLANCK_COMMANDER_ROWS};
  const size_t slab = PLANCK_COMMANDER_ROWS * PLANCK_COMMANDER_BINS * PLANCK_BINARY64_BYTES;
  real_t reference[PLANCK_LOW_MULTIPOLE_COUNT];

  if (planck_fits_image_header(file, 3, cube)) return 1;
  for (int i = 0; i < 3; ++i) {
    for (int row = 0; row < PLANCK_LOW_MULTIPOLE_COUNT; ++row)
      if (planck_fits_read_f64(file, dataset->grid[i][row], PLANCK_COMMANDER_BINS)) return 1;
    if (i < 2 && fseek(file, (long)(slab - PLANCK_LOW_MULTIPOLE_COUNT * PLANCK_COMMANDER_BINS * PLANCK_BINARY64_BYTES),
                       SEEK_CUR))
      return 1;
  }
  if (skip_image_tail(file, 3 * slab,
                      2 * slab + PLANCK_LOW_MULTIPOLE_COUNT * PLANCK_COMMANDER_BINS * PLANCK_BINARY64_BYTES) ||
      planck_fits_image_header(file, 1, vector) ||
      planck_fits_read_f64(file, dataset->mu, PLANCK_LOW_MULTIPOLE_COUNT) ||
      skip_image_tail(file, PLANCK_COMMANDER_ROWS * PLANCK_BINARY64_BYTES,
                      PLANCK_LOW_MULTIPOLE_COUNT * PLANCK_BINARY64_BYTES) ||
      planck_fits_image_header(file, 2, covariance))
    return 1;
  /* FITS stores the symmetric covariance in Fortran column order. */
  for (int i = 0; i < PLANCK_LOW_MULTIPOLE_COUNT; ++i) {
    if (planck_fits_read_f64(file, dataset->lower[i], PLANCK_LOW_MULTIPOLE_COUNT) ||
        fseek(file, (PLANCK_COMMANDER_ROWS - PLANCK_LOW_MULTIPOLE_COUNT) * PLANCK_BINARY64_BYTES, SEEK_CUR))
      return 1;
  }
  if (skip_image_tail(file, PLANCK_COMMANDER_ROWS * PLANCK_COMMANDER_ROWS * PLANCK_BINARY64_BYTES,
                      PLANCK_LOW_MULTIPOLE_COUNT * PLANCK_COMMANDER_ROWS * PLANCK_BINARY64_BYTES) ||
      planck_fits_image_header(file, 1, vector) || planck_fits_read_f64(file, reference, PLANCK_LOW_MULTIPOLE_COUNT) ||
      cholesky(dataset->lower))
    return 1;
  for (int i = 0; i < PLANCK_LOW_MULTIPOLE_COUNT; ++i) {
    const real_t *x = dataset->grid[0][i], *y = dataset->grid[1][i];
    int lo = 0, hi = PLANCK_COMMANDER_BINS - 1;

    while (lo < PLANCK_COMMANDER_BINS &&
           real_fabs(y[lo] + PLANCK_LOW_COMMANDER_EDGE_SIGMA) < PLANCK_LOW_BIN_EDGE_TOLERANCE)
      ++lo;
    while (hi >= 0 && real_fabs(y[hi] - PLANCK_LOW_COMMANDER_EDGE_SIGMA) < PLANCK_LOW_BIN_EDGE_TOLERANCE) --hi;
    if (lo + 2 >= hi - 2) return 1;
    for (int j = 0; j < PLANCK_COMMANDER_BINS; ++j)
      if (!real_isfinite(x[j]) || (j && x[j] <= x[j - 1]) || !real_isfinite(y[j]) ||
          !real_isfinite(dataset->grid[2][i][j]))
        return 1;
    dataset->min[i] = x[lo + 2];
    dataset->max[i] = x[hi - 2];
  }
  dataset->offset = commander_score(dataset, reference);
  return !real_isfinite(dataset->offset);
}

/** Load a one-dimensional SimAll log-probability histogram table.
 * @param file Open FITS stream positioned at the HDU header.
 * @param bins Number of histogram bins per multipole.
 * @return Caller-owned array of PLANCK_LOW_MULTIPOLE_COUNT * @p bins values, or NULL on error. */
static real_t* load_simall(FILE* file, int bins) {
  const int count = PLANCK_LOW_MULTIPOLE_COUNT * bins;
  if (planck_fits_image_header(file, 1, &count)) return NULL;
  real_t* table = malloc((size_t)count * sizeof *table);
  if (!table || planck_fits_read_f64(file, table, count)) {
    free(table);
    return NULL;
  }
  return table;
}

planck_low_t* planck_low_load_selected(FILE* commander, FILE* ee, FILE* bb) {
  if (!commander && !ee && !bb) return NULL;
  planck_low_t* data = calloc(1, sizeof *data);
  if (!data) return NULL;
  data->commander = commander != NULL;
  if (ee) data->ee = load_simall(ee, PLANCK_SIMALL_BINS);
  if (bb) data->bb = load_simall(bb, PLANCK_SIMALL_BB_BINS);
  if ((commander && load_commander(commander, data)) || (ee && !data->ee) || (bb && !data->bb)) {
    planck_low_free(data);
    return NULL;
  }
  return data;
}

planck_low_t* planck_low_load(FILE* commander, FILE* simall) {
  if (!commander || !simall) return NULL;
  return planck_low_load_selected(commander, simall, NULL);
}

void planck_low_free(planck_low_t* data) {
  if (data) {
    free(data->ee);
    free(data->bb);
    free(data);
  }
}

/** Look up one multipole's SimAll log-probability bin for a scaled D_l value.
 * @param probability Histogram entries for a single multipole.
 * @param bins Number of histogram bins.
 * @param dl Scaled D_l value in microkelvin squared.
 * @return Histogram log-probability, -INFINITY outside [0, @p bins) steps, or NaN if the index is nonfinite. */
static real_t simall_term(const real_t* probability, int bins, real_t dl) {
  /* clik stores the histogram spacing in single precision. */
  real_t index = dl / PLANCK_LOW_COMMANDER_STEP;

  if (!real_isfinite(index)) return NAN;
  return index < 0. || index >= bins ? -INFINITY : probability[(size_t)index];
}

int planck_simall_score(FILE* ee, FILE* bb, const cmb_point_t* spectra, size_t count, real_t a_planck, real_t* score) {
  if (!spectra || !score || count <= PLANCK_LOW_MAX_MULTIPOLE || !real_isfinite(a_planck) || a_planck <= 0.) return 1;
  planck_low_t* data = planck_low_load_selected(NULL, ee, bb);
  real_t values[2];
  int rc = planck_low_score(data, spectra, count, a_planck, values);
  planck_low_free(data);
  if (!rc) *score = values[1];
  return rc;
}

int planck_low_score(const planck_low_t* data, const cmb_point_t* spectra, size_t count, real_t a_planck,
                     real_t scores[2]) {
  real_t tt[PLANCK_LOW_MULTIPOLE_COUNT], ee = 0., bb = 0.;

  if (!data || !spectra || !scores || count <= PLANCK_LOW_MAX_MULTIPOLE || !real_isfinite(a_planck) || a_planck <= 0.)
    return 1;
  for (int ell = 2; ell <= PLANCK_LOW_MAX_MULTIPOLE; ++ell) {
    real_t scale = equation_cl_to_dl(ell) / a_planck / a_planck;
    size_t i = (size_t)ell - 2;
    if (data->commander) {
      tt[i] = spectra[ell].tt * scale;
      if (!real_isfinite(tt[i])) return 1;
    }
    if (data->ee) ee += simall_term(data->ee + i * PLANCK_SIMALL_BINS, PLANCK_SIMALL_BINS, spectra[ell].ee * scale);
    if (data->bb)
      bb += simall_term(data->bb + i * PLANCK_SIMALL_BB_BINS, PLANCK_SIMALL_BB_BINS, spectra[ell].bb * scale);
  }
  real_t commander = data->commander ? commander_score(data, tt) : 0.;
  if (real_isnan(commander) || real_isnan(ee + bb) || ee + bb == INFINITY) return 1;
  scores[0] = commander;
  scores[1] = ee + bb;
  return 0;
}
