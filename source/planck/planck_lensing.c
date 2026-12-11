/* Planck 2018 VIII, doi:10.1051/0004-6361/201833886.
 * Baseline PR3 bandpower and first-order response conventions are described
 * by the public PLC type 4 lensing likelihood.
 */
#include <constants.h>
#include <math.h>
#include <planck/planck_fits.h>
#include <planck/planck_lensing.h>
#include <stdlib.h>

enum {
  BAND_COUNT = 9,
  MULTIPOLE_COUNT = PLANCK_PR3_LENSING_LMAX + 1,
  RESPONSE_CHANNELS = 4,
};

struct planck_lensing_t {
  size_t channels;
  double bins[BAND_COUNT * MULTIPOLE_COUNT];
  double response[BAND_COUNT * RESPONSE_CHANNELS * MULTIPOLE_COUNT];
  double offset[BAND_COUNT];
  double observed[BAND_COUNT];
  double precision[BAND_COUNT * BAND_COUNT];
};

/** Read a one-dimensional FITS data product with a known release size. */
static int read_release_vector(FILE *file, double *values, int size)
{
  if (!file || planck_fits_image_header(file, 1, &size) ||
      planck_fits_read_f64(file, values, (size_t)size))
    return 1;
  for (int i = 0; i < size; ++i)
    if (!isfinite(values[i]))
      return 1;
  return 0;
}

static planck_lensing_t *load_lensing(FILE *bins, FILE *response, FILE *offset,
				      FILE *observed, FILE *precision,
				      int channels)
{
  planck_lensing_t *data = malloc(sizeof *data);

  if (!data)
    return NULL;
  data->channels = channels;
  if (read_release_vector(bins, data->bins, BAND_COUNT * MULTIPOLE_COUNT) ||
      read_release_vector(response, data->response,
			  BAND_COUNT * channels * MULTIPOLE_COUNT) ||
      read_release_vector(offset, data->offset, BAND_COUNT) ||
      read_release_vector(observed, data->observed, BAND_COUNT) ||
      read_release_vector(precision, data->precision,
			  BAND_COUNT * BAND_COUNT)) {
    free(data);
    return NULL;
  }
  return data;
}

planck_lensing_t *planck_lensing_load(FILE *bins, FILE *response, FILE *offset,
				      FILE *observed, FILE *precision)
{
  return load_lensing(bins, response, offset, observed, precision,
		      RESPONSE_CHANNELS);
}

planck_lensing_t *planck_lensing_load_marginal(FILE *bins, FILE *response,
					       FILE *offset, FILE *observed,
					       FILE *precision)
{
  return load_lensing(bins, response, offset, observed, precision, 1);
}

void planck_lensing_free(planck_lensing_t *data) { free(data); }

int planck_lensing_score(const planck_lensing_t *data,
			 const cmb_point_t *spectra, size_t count,
			 double a_planck, double *log_likelihood)
{
  double theory[RESPONSE_CHANNELS][MULTIPOLE_COUNT] = {0};
  double residual[BAND_COUNT];
  double chi_squared = 0.;

  if (!data || !spectra || !log_likelihood || count < MULTIPOLE_COUNT ||
      !isfinite(a_planck) || !(a_planck > 0.))
    return 1;
  const double calibration = (1. / a_planck) / a_planck;
  for (size_t ell = 2; ell < MULTIPOLE_COUNT; ++ell) {
    double angular_factor = (double)ell * (double)(ell + 1);
    double cmb_factor = angular_factor * calibration / (2. * pi);

    theory[0][ell] =
	spectra[ell].phi_phi * angular_factor * angular_factor / (2. * pi);
    theory[1][ell] = spectra[ell].tt * cmb_factor;
    theory[2][ell] = spectra[ell].ee * cmb_factor;
    theory[3][ell] = spectra[ell].te * cmb_factor;
  }

  for (size_t band = 0; band < BAND_COUNT; ++band) {
    double prediction = -data->offset[band];
    const double *weights = data->bins + band * MULTIPOLE_COUNT;
    const double *response =
	data->response + band * data->channels * MULTIPOLE_COUNT;

    for (size_t ell = 0; ell < MULTIPOLE_COUNT; ++ell)
      prediction += weights[ell] * theory[0][ell];
    for (size_t channel = 0; channel < data->channels; ++channel)
      for (size_t ell = 0; ell < MULTIPOLE_COUNT; ++ell)
	prediction +=
	    response[channel * MULTIPOLE_COUNT + ell] * theory[channel][ell];
    residual[band] = data->observed[band] - prediction;
  }
  for (size_t i = 0; i < BAND_COUNT; ++i) {
    const double *row = data->precision + i * BAND_COUNT;

    chi_squared += row[i] * residual[i] * residual[i];
    for (size_t j = i + 1; j < BAND_COUNT; ++j)
      chi_squared += 2. * row[j] * residual[i] * residual[j];
  }
  if (!isfinite(chi_squared) || chi_squared < 0.)
    return 1;
  *log_likelihood = -.5 * chi_squared;
  return 0;
}
