/* PR3 low-ell likelihoods. See Planck 2018 V, doi:10.1051/0004-6361/201936386,
 * and the released SimAll and Gaussianized Blackwell-Rao data conventions.
 */
#include <flow_real.h>
#include <equations.h>
#include <planck/planck_low.h>
#include <constants.h>
#include <planck/planck_fits.h>
#include <stdlib.h>
#include <string.h>

struct planck_low_t {
  real_t grid[3][PLANCK_LOW_MULTIPOLE_COUNT][PLANCK_COMMANDER_BINS];
  real_t lower[PLANCK_LOW_MULTIPOLE_COUNT][PLANCK_LOW_MULTIPOLE_COUNT];
  real_t mu[PLANCK_LOW_MULTIPOLE_COUNT], min[PLANCK_LOW_MULTIPOLE_COUNT],
      max[PLANCK_LOW_MULTIPOLE_COUNT], offset;
  int commander;
  real_t *ee, *bb;
};

static int skip_image_tail(FILE *file, size_t data_bytes, size_t read_bytes)
{
  size_t aligned = (data_bytes + PLANCK_FITS_BLOCK_BYTES - 1) /
		   PLANCK_FITS_BLOCK_BYTES * PLANCK_FITS_BLOCK_BYTES;

  return fseek(file, (long)(aligned - read_bytes), SEEK_CUR) != 0;
}

static int
cholesky(real_t rows[PLANCK_LOW_MULTIPOLE_COUNT][PLANCK_LOW_MULTIPOLE_COUNT])
{
  for (int i = 0; i < PLANCK_LOW_MULTIPOLE_COUNT; ++i) {
    for (int j = 0; j <= i; ++j) {
      real_t value = rows[i][j];
      for (int k = 0; k < j; ++k)
	value -= rows[i][k] * rows[j][k];
      if (!real_isfinite(value) || (i == j && value <= 0.))
	return 1;
      rows[i][j] = i == j ? real_sqrt(value) : value / rows[j][j];
    }
  }
  return 0;
}

static real_t commander_score(const planck_low_t *data, const real_t *dl)
{
  real_t solved[PLANCK_LOW_MULTIPOLE_COUNT], likelihood = 0.;

  for (int i = 0; i < PLANCK_LOW_MULTIPOLE_COUNT; ++i) {
    const real_t *x = data->grid[0][i], *y = data->grid[1][i];
    const real_t *d2 = data->grid[2][i];
    int lo = 0, hi = PLANCK_COMMANDER_BINS - 1;
    real_t a, b, h, transformed, derivative;

    if (dl[i] < data->min[i] || dl[i] > data->max[i])
      return -INFINITY;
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
    transformed =
	a * y[lo] + b * y[hi] +
	((a * a * a - a) * d2[lo] + (b * b * b - b) * d2[hi]) * h * h / 6.;
    derivative =
	(y[hi] - y[lo]) / h +
	((1. - 3. * a * a) * d2[lo] + (3. * b * b - 1.) * d2[hi]) * h / 6.;
    if (derivative <= 0.)
      return -INFINITY;
    transformed -= data->mu[i];
    for (int j = 0; j < i; ++j)
      transformed -= data->lower[i][j] * solved[j];
    solved[i] = transformed / data->lower[i][i];
    likelihood += real_log(derivative) - .5 * solved[i] * solved[i];
  }
  return likelihood - data->offset;
}

static int load_commander(FILE *file, planck_low_t *data)
{
  const int cube[] = {PLANCK_COMMANDER_BINS, PLANCK_COMMANDER_ROWS, 3};
  const int vector[] = {PLANCK_COMMANDER_ROWS};
  const int covariance[] = {PLANCK_COMMANDER_ROWS, PLANCK_COMMANDER_ROWS};
  const size_t slab =
      PLANCK_COMMANDER_ROWS * PLANCK_COMMANDER_BINS * PLANCK_BINARY64_BYTES;
  real_t reference[PLANCK_LOW_MULTIPOLE_COUNT];

  if (planck_fits_image_header(file, 3, cube))
    return 1;
  for (int i = 0; i < 3; ++i) {
    for (int row = 0; row < PLANCK_LOW_MULTIPOLE_COUNT; ++row)
      if (planck_fits_read_f64(file, data->grid[i][row], PLANCK_COMMANDER_BINS))
	return 1;
    if (i < 2 &&
	fseek(file,
	      (long)(slab - PLANCK_LOW_MULTIPOLE_COUNT * PLANCK_COMMANDER_BINS *
				PLANCK_BINARY64_BYTES),
	      SEEK_CUR))
      return 1;
  }
  if (skip_image_tail(file, 3 * slab,
		      2 * slab + PLANCK_LOW_MULTIPOLE_COUNT *
				     PLANCK_COMMANDER_BINS *
				     PLANCK_BINARY64_BYTES) ||
      planck_fits_image_header(file, 1, vector) ||
      planck_fits_read_f64(file, data->mu, PLANCK_LOW_MULTIPOLE_COUNT) ||
      skip_image_tail(file, PLANCK_COMMANDER_ROWS * PLANCK_BINARY64_BYTES,
		      PLANCK_LOW_MULTIPOLE_COUNT * PLANCK_BINARY64_BYTES) ||
      planck_fits_image_header(file, 2, covariance))
    return 1;
  /* FITS stores the symmetric covariance in Fortran column order. */
  for (int i = 0; i < PLANCK_LOW_MULTIPOLE_COUNT; ++i) {
    if (planck_fits_read_f64(file, data->lower[i],
			     PLANCK_LOW_MULTIPOLE_COUNT) ||
	fseek(file,
	      (PLANCK_COMMANDER_ROWS - PLANCK_LOW_MULTIPOLE_COUNT) *
		  PLANCK_BINARY64_BYTES,
	      SEEK_CUR))
      return 1;
  }
  if (skip_image_tail(file,
		      PLANCK_COMMANDER_ROWS * PLANCK_COMMANDER_ROWS *
			  PLANCK_BINARY64_BYTES,
		      PLANCK_LOW_MULTIPOLE_COUNT * PLANCK_COMMANDER_ROWS *
			  PLANCK_BINARY64_BYTES) ||
      planck_fits_image_header(file, 1, vector) ||
      planck_fits_read_f64(file, reference, PLANCK_LOW_MULTIPOLE_COUNT) ||
      cholesky(data->lower))
    return 1;
  for (int i = 0; i < PLANCK_LOW_MULTIPOLE_COUNT; ++i) {
    const real_t *x = data->grid[0][i], *y = data->grid[1][i];
    int lo = 0, hi = PLANCK_COMMANDER_BINS - 1;

    while (lo < PLANCK_COMMANDER_BINS &&
	   real_fabs(y[lo] + policy_constants.planck_low.commander_edge_sigma) <
	       policy_constants.planck_low.bin_edge_tolerance)
      ++lo;
    while (hi >= 0 &&
	   real_fabs(y[hi] - policy_constants.planck_low.commander_edge_sigma) <
	       policy_constants.planck_low.bin_edge_tolerance)
      --hi;
    if (lo + 2 >= hi - 2)
      return 1;
    for (int j = 0; j < PLANCK_COMMANDER_BINS; ++j)
      if (!real_isfinite(x[j]) || (j && x[j] <= x[j - 1]) ||
	  !real_isfinite(y[j]) || !real_isfinite(data->grid[2][i][j]))
	return 1;
    data->min[i] = x[lo + 2];
    data->max[i] = x[hi - 2];
  }
  data->offset = commander_score(data, reference);
  return !real_isfinite(data->offset);
}

static real_t *load_simall(FILE *file, int bins)
{
  const int count = PLANCK_LOW_MULTIPOLE_COUNT * bins;
  if (planck_fits_image_header(file, 1, &count))
    return NULL;
  real_t *table = malloc((size_t)count * sizeof *table);
  if (!table || planck_fits_read_f64(file, table, count)) {
    free(table);
    return NULL;
  }
  return table;
}

planck_low_t *planck_low_load_selected(FILE *commander, FILE *ee, FILE *bb)
{
  if (!commander && !ee && !bb)
    return NULL;
  planck_low_t *data = calloc(1, sizeof *data);
  if (!data)
    return NULL;
  data->commander = commander != NULL;
  if (ee)
    data->ee = load_simall(ee, PLANCK_SIMALL_BINS);
  if (bb)
    data->bb = load_simall(bb, PLANCK_SIMALL_BB_BINS);
  if ((commander && load_commander(commander, data)) || (ee && !data->ee) ||
      (bb && !data->bb)) {
    planck_low_free(data);
    return NULL;
  }
  return data;
}

planck_low_t *planck_low_load(FILE *commander, FILE *simall)
{
  if (!commander || !simall)
    return NULL;
  return planck_low_load_selected(commander, simall, NULL);
}

void planck_low_free(planck_low_t *data)
{
  if (data) {
    free(data->ee);
    free(data->bb);
    free(data);
  }
}

static real_t simall_term(const real_t *probability, int bins, real_t dl)
{
  /* clik stores the histogram spacing in single precision. */
  real_t index = dl / policy_constants.planck_low.commander_step;

  if (!real_isfinite(index))
    return NAN;
  return index < 0. || index >= bins ? -INFINITY : probability[(size_t)index];
}

int planck_simall_score(FILE *ee, FILE *bb, const cmb_point_t *spectra,
			size_t count, real_t a_planck, real_t *score)
{
  if (!spectra || !score || count <= PLANCK_LOW_MAX_MULTIPOLE ||
      !real_isfinite(a_planck) || a_planck <= 0.)
    return 1;
  planck_low_t *data = planck_low_load_selected(NULL, ee, bb);
  real_t values[2];
  int rc = planck_low_score(data, spectra, count, a_planck, values);
  planck_low_free(data);
  if (!rc)
    *score = values[1];
  return rc;
}

int planck_low_score(const planck_low_t *data, const cmb_point_t *spectra,
		     size_t count, real_t a_planck, real_t scores[2])
{
  real_t tt[PLANCK_LOW_MULTIPOLE_COUNT], ee = 0., bb = 0.;

  if (!data || !spectra || !scores || count <= PLANCK_LOW_MAX_MULTIPOLE ||
      !real_isfinite(a_planck) || a_planck <= 0.)
    return 1;
  for (int ell = 2; ell <= PLANCK_LOW_MAX_MULTIPOLE; ++ell) {
    real_t scale = equation_cl_to_dl(ell) / a_planck / a_planck;
    size_t i = (size_t)ell - 2;
    if (data->commander) {
      tt[i] = spectra[ell].tt * scale;
      if (!real_isfinite(tt[i]))
	return 1;
    }
    if (data->ee)
      ee += simall_term(data->ee + i * PLANCK_SIMALL_BINS, PLANCK_SIMALL_BINS,
			spectra[ell].ee * scale);
    if (data->bb)
      bb += simall_term(data->bb + i * PLANCK_SIMALL_BB_BINS,
			PLANCK_SIMALL_BB_BINS, spectra[ell].bb * scale);
  }
  real_t commander = data->commander ? commander_score(data, tt) : 0.;
  if (real_isnan(commander) || real_isnan(ee + bb) || ee + bb == INFINITY)
    return 1;
  scores[0] = commander;
  scores[1] = ee + bb;
  return 0;
}
