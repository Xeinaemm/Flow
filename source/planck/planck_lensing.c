/* Planck 2018 VIII, doi:10.1051/0004-6361/201833886.
 * Baseline PR3 bandpower and first-order response conventions are described
 * by the public PLC type 4 lensing likelihood.
 */
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <numerics/numerics_reduction.h>
#include <planck/planck_fits.h>
#include <planck/planck_lensing.h>
#include <stdlib.h>

/** Fixed PR3 lensing bandpower, multipole, and response-channel counts. */
enum {
  BAND_COUNT = 9,
  MULTIPOLE_COUNT = PLANCK_PR3_LENSING_LMAX + 1,
  RESPONSE_CHANNELS = 4,
};

/** Loaded PR3 lensing window, response, offset, bandpowers, and precision matrix. */
struct planck_lensing_t {
  size_t channels;
  real_t bins[BAND_COUNT * MULTIPOLE_COUNT];
  real_t response[BAND_COUNT * RESPONSE_CHANNELS * MULTIPOLE_COUNT];
  real_t offset[BAND_COUNT];
  real_t observed[BAND_COUNT];
  real_t precision[BAND_COUNT * BAND_COUNT];
};

/** Read a one-dimensional FITS data product with a known release size.
 * @param file Open FITS stream positioned at the HDU header.
 * @param values Caller-owned destination array.
 * @param size Expected number of finite binary64 elements.
 * @return Zero on success, one on NULL stream, header/read error, or nonfinite value. */
static int read_release_vector(FILE* file, real_t* values, int size) {
  if (!file || planck_fits_image_header(file, 1, &size) || planck_fits_read_f64(file, values, (size_t)size)) return 1;
  for (int i = 0; i < size; ++i)
    if (!real_isfinite(values[i])) return 1;
  return 0;
}

/** Load PR3 lensing products with the requested number of response channels.
 * @param bins Bandpower window stream (caller-owned).
 * @param response First-order response matrix stream (caller-owned).
 * @param offset Linearization offset stream (caller-owned).
 * @param observed Measured bandpower stream (caller-owned).
 * @param precision Inverse covariance stream (caller-owned).
 * @param channels Number of response channels (4 for full, 1 for CMB-marginalized).
 * @return Newly allocated lensing handle owned by the caller, or NULL on error. */
static planck_lensing_t* load_lensing(FILE* bins, FILE* response, FILE* offset, FILE* observed, FILE* precision,
                                      int channels) {
  planck_lensing_t* data = malloc(sizeof *data);

  if (!data) return NULL;
  data->channels = channels;
  if (read_release_vector(bins, data->bins, BAND_COUNT * MULTIPOLE_COUNT) ||
      read_release_vector(response, data->response, BAND_COUNT * channels * MULTIPOLE_COUNT) ||
      read_release_vector(offset, data->offset, BAND_COUNT) ||
      read_release_vector(observed, data->observed, BAND_COUNT) ||
      read_release_vector(precision, data->precision, BAND_COUNT * BAND_COUNT)) {
    free(data);
    return NULL;
  }
  return data;
}

planck_lensing_t* planck_lensing_load(FILE* bins, FILE* response, FILE* offset, FILE* observed, FILE* precision) {
  return load_lensing(bins, response, offset, observed, precision, RESPONSE_CHANNELS);
}

planck_lensing_t* planck_lensing_load_marginal(FILE* bins, FILE* response, FILE* offset, FILE* observed,
                                               FILE* precision) {
  return load_lensing(bins, response, offset, observed, precision, 1);
}

void planck_lensing_free(planck_lensing_t* data) { free(data); }

int planck_lensing_score(const planck_lensing_t* data, const cmb_point_t* spectra, size_t count, real_t a_planck,
                         real_t* log_likelihood) {
  real_t theory[RESPONSE_CHANNELS][MULTIPOLE_COUNT] = {0};
  real_t residual[BAND_COUNT];
  real_t chi_squared = 0.;

  if (!data || !spectra || !log_likelihood || count < MULTIPOLE_COUNT || !real_isfinite(a_planck) || !(a_planck > 0.))
    return 1;
  const real_t calibration = (REAL_C(1.) / a_planck) / a_planck;
  for (size_t ell = 2; ell < MULTIPOLE_COUNT; ++ell) {
    real_t cmb_factor = equation_cl_to_dl((real_t)ell) * calibration;

    theory[0][ell] = spectra[ell].phi_phi * equation_lens_potential_weight((real_t)ell);
    theory[1][ell] = spectra[ell].tt * cmb_factor;
    theory[2][ell] = spectra[ell].ee * cmb_factor;
    theory[3][ell] = spectra[ell].te * cmb_factor;
  }

  for (size_t band = 0; band < BAND_COUNT; ++band) {
    real_t prediction = -data->offset[band];
    const real_t* weights = data->bins + band * MULTIPOLE_COUNT;
    const real_t* response = data->response + band * data->channels * MULTIPOLE_COUNT;

    prediction += pairwise_dot(weights, theory[0], MULTIPOLE_COUNT);
    for (size_t channel = 0; channel < data->channels; ++channel)
      prediction += pairwise_dot(response + channel * MULTIPOLE_COUNT, theory[channel], MULTIPOLE_COUNT);
    residual[band] = data->observed[band] - prediction;
  }
  for (size_t i = 0; i < BAND_COUNT; ++i) {
    const real_t* row = data->precision + i * BAND_COUNT;

    chi_squared += row[i] * residual[i] * residual[i];
    for (size_t j = i + 1; j < BAND_COUNT; ++j) chi_squared += 2. * row[j] * residual[i] * residual[j];
  }
  if (!real_isfinite(chi_squared) || chi_squared < 0.) return 1;
  *log_likelihood = -.5 * chi_squared;
  return 0;
}
