/* Gaussian spectrum likelihood for Planck PR3 Plik TTTEEE.
 * See Planck 2018 V, doi:10.1051/0004-6361/201936386, and the public
 * PLC SMICA specification for the ordering and binning conventions.
 */
#include <constants.h>
#include <math.h>
#include <planck/planck_fits.h>
#include <planck/planck_plik.h>
#include <stdlib.h>

enum {
  FIRST_ELL = 30,
  ELL_COUNT = CMB_HIGH_MIN_ELL + 1 - FIRST_ELL,
  CMB_CHANNELS = 3,
  M = PLANCK_PLIK_MAPS,
  BANDS = PLANCK_PLIK_BANDS,
  MAP_PAIRS = M * (M + 1) / 2,
  SELECTED = 2289,
  CALIBRATION_PAIR_VALUES = 2 * M * M,
  TEMPLATE_MAPS = 12,
  TEMPLATE_MULTIPOLES = 3001,
  TEMPLATE_ROW = TEMPLATE_MAPS * TEMPLATE_MAPS,

};

struct planck_plik_t {
  int maps, channels, selected_count, relative_gains;
  int64_t bin_min[CMB_CHANNELS * BANDS], bin_max[CMB_CHANNELS * BANDS];
  double weights[CMB_CHANNELS * ELL_COUNT], mixing[M];
  double observed[BANDS * M * M];
  struct {
    unsigned band, i, j;
  } selected[SELECTED];
  double precision[SELECTED * SELECTED];
  int64_t calibration_maps[PLANCK_PLIK_RELATIVE_GAINS];
  int64_t calibration_pairs[CALIBRATION_PAIR_VALUES];
  double calibration_weights[CALIBRATION_PAIR_VALUES];
};

/** Read a one-dimensional floating-point product with fixed dimensions. */
static int read_vector(FILE *file, double *out, int count)
{
  if (planck_fits_image_header(file, 1, &count) ||
      planck_fits_read_f64(file, out, (size_t)count))
    return 1;
  for (int i = 0; i < count; ++i)
    if (!isfinite(out[i]))
      return 1;
  return 0;
}

/** Expand the pair-major Gaussian likelihood order into band and map indices. */
static int select_bandpowers(planck_plik_t *data, FILE *order_file,
			     FILE *mask_file)
{
  int64_t order[2 * MAP_PAIRS], mask[BANDS * M * M];
  const int maps = data->maps, pairs = maps * (maps + 1) / 2;
  int selected = 0;

  if (planck_fits_read_i64_vector(order_file, order, 2 * pairs) ||
      planck_fits_read_i64_vector(mask_file, mask, BANDS * maps * maps))
    return 1;
  for (int pair = 0; pair < pairs; ++pair) {
    int64_t i = order[2 * pair], j = order[2 * pair + 1];

    if (i < 0 || i >= maps || j < 0 || j >= maps)
      return 1;
    for (size_t band = 0; band < BANDS; ++band) {
      int64_t keep = mask[band * maps * maps + i * maps + j];

      if (keep == 0)
	continue;
      if (keep != 1 || selected == data->selected_count)
	return 1;
      data->selected[selected].band = (unsigned)band;
      data->selected[selected].i = (unsigned)i;
      data->selected[selected].j = (unsigned)j;
      ++selected;
    }
  }
  return selected != data->selected_count;
}

/** Read the relative calibration maps and cross-spectrum weights. */
static int load_calibration(planck_plik_t *data,
			    const planck_plik_products_t *products)
{
  unsigned used = 0;
  const int pairs = 2 * data->maps * data->maps;

  if (planck_fits_read_i64_vector(products->calibration_maps,
				  data->calibration_maps,
				  data->relative_gains) ||
      planck_fits_read_i64_vector(products->calibration_pairs,
				  data->calibration_pairs, pairs) ||
      read_vector(products->calibration_weights, data->calibration_weights,
		  pairs))
    return 1;
  for (int i = 0; i < data->relative_gains; ++i) {
    int64_t map = data->calibration_maps[i];

    if (map < 0 || map >= data->maps || (used & (1u << map)))
      return 1;
    used |= 1u << map;
  }
  for (int i = 0; i < pairs; ++i)
    if (data->calibration_pairs[i] < 0 ||
	data->calibration_pairs[i] >= data->maps)
      return 1;
  return 0;
}

static planck_plik_t *load_plik(const planck_plik_products_t *products,
				int temperature_only)
{
  if (!products)
    return NULL;
  planck_plik_t *data = malloc(sizeof *data);

  if (!data)
    return NULL;
  const int maps = temperature_only ? 3 : M;
  const int channels = temperature_only ? 1 : CMB_CHANNELS;
  const int selected = temperature_only ? 765 : SELECTED;

  data->maps = maps;
  data->channels = channels;
  data->selected_count = selected;
  data->relative_gains = temperature_only ? 2 : PLANCK_PLIK_RELATIVE_GAINS;
  if (planck_fits_read_i64_vector(products->bin_min, data->bin_min,
				  channels * BANDS) ||
      planck_fits_read_i64_vector(products->bin_max, data->bin_max,
				  channels * BANDS) ||
      read_vector(products->weights, data->weights, channels * ELL_COUNT) ||
      read_vector(products->mixing, data->mixing, maps) ||
      read_vector(products->observed, data->observed, BANDS * maps * maps) ||
      select_bandpowers(data, products->order, products->mask) ||
      load_calibration(data, products) ||
      read_vector(products->precision, data->precision, selected * selected))
    goto out_free;
  for (int channel = 0; channel < channels; ++channel)
    for (int band = 0; band < BANDS; ++band) {
      int bin = channel * BANDS + band;
      int first = channel * ELL_COUNT;

      if (data->bin_min[bin] < first ||
	  data->bin_max[bin] >= first + ELL_COUNT ||
	  data->bin_max[bin] < data->bin_min[bin])
	goto out_free;
    }
  return data;

out_free:
  free(data);
  return NULL;
}

planck_plik_t *planck_plik_load(const planck_plik_products_t *products)
{
  return load_plik(products, 0);
}

planck_plik_t *planck_plik_load_tt(const planck_plik_products_t *products)
{
  return load_plik(products, 1);
}

void planck_plik_free(planck_plik_t *data) { free(data); }

int planck_plik_bin_cmb(const planck_plik_t *data, const cmb_point_t *spectra,
			size_t count, planck_plik_model_t *model)
{
  if (!data || !spectra || !model || count <= CMB_HIGH_MIN_ELL)
    return 1;
  if (data->maps < M)
    *model = (planck_plik_model_t){0};
  for (int band = 0; band < BANDS; ++band) {
    double binned[CMB_CHANNELS] = {0};

    for (int channel = 0; channel < data->channels; ++channel) {
      int bin = channel * BANDS + band;
      int first_ell_index = channel * ELL_COUNT;

      for (int64_t k = data->bin_min[bin]; k <= data->bin_max[bin]; ++k) {
	const cmb_point_t *point = spectra + (FIRST_ELL + k - first_ell_index);
	const double power[] = {point->tt, point->ee, point->te};

	binned[channel] += data->weights[k] * power[channel];
      }
      if (!isfinite(binned[channel]))
	return 1;
    }
    for (int i = 0; i < data->maps; ++i)
      for (int j = 0; j < data->maps; ++j) {
	int ti = i < M / 2, tj = j < M / 2;
	int channel = ti == tj ? !ti : 2;

	model->band[band][i][j] =
	    binned[channel] * data->mixing[i] * data->mixing[j];
      }
  }
  return 0;
}

/** Bin one template map pair using the window for its CMB channel. */
static double template_bandpower(const planck_plik_t *data, const double *image,
				 int offset, int channel, int band)
{
  int bin = channel * BANDS + band;
  int ell_offset = FIRST_ELL - channel * ELL_COUNT;
  double value = 0.;

  for (int64_t k = data->bin_min[bin]; k <= data->bin_max[bin]; ++k)
    value += data->weights[k] * image[(ell_offset + k) * TEMPLATE_ROW + offset];
  return value;
}

int planck_plik_add_template(const planck_plik_t *data, FILE *image,
			     const double amplitude[M][M],
			     const double color[M], int pivot,
			     planck_plik_model_t *model)
{
  /* The release template contains 100, 143, 217, and 353 GHz in T, E, B order. */
  static const int map[M] = {0, 1, 2, 4, 5, 6};
  const int count = TEMPLATE_MULTIPOLES * TEMPLATE_ROW;
  planck_plik_model_t updated;
  int rc = 1;

  if (!data || !image || !amplitude || !model || pivot < 0 ||
      pivot >= TEMPLATE_MULTIPOLES)
    return 1;
  double *values = malloc((size_t)count * sizeof *values);

  if (!values)
    return 1;
  if (read_vector(image, values, count))
    goto out_free;
  updated = *model;
  for (int i = 0; i < data->maps; ++i)
    for (int j = i; j < data->maps; ++j) {
      double scale = amplitude[i][j];
      int offset = map[i] * TEMPLATE_MAPS + map[j];
      int channel = j < M / 2 ? 0 : (i >= M / 2 ? 1 : 2);

      if (scale == 0.)
	continue;
      if (pivot)
	scale /= values[pivot * TEMPLATE_ROW + offset] * (double)pivot *
		 (pivot + 1.) / (2. * pi);
      if (color)
	scale *= color[i] * color[j];
      if (!isfinite(scale))
	goto out_free;

      for (int band = 0; band < BANDS; ++band) {
	double value =
	    updated.band[band][i][j] +
	    scale * template_bandpower(data, values, offset, channel, band);

	if (!isfinite(value))
	  goto out_free;
	updated.band[band][i][j] = value;
	updated.band[band][j][i] = value;
      }
    }
  *model = updated;
  rc = 0;

out_free:
  free(values);
  return rc;
}

/** Apply the channel windows to a shared spectrum, then add its map amplitudes. */
static int add_spectral_shape(const planck_plik_t *data,
			      const double shape[ELL_COUNT],
			      const double amplitude[M][M],
			      planck_plik_model_t *model)
{
  double bands[CMB_CHANNELS][BANDS] = {0};
  planck_plik_model_t updated = *model;

  for (int channel = 0; channel < data->channels; ++channel)
    for (int band = 0; band < BANDS; ++band) {
      int bin = channel * BANDS + band;
      int offset = channel * ELL_COUNT;

      for (int64_t k = data->bin_min[bin]; k <= data->bin_max[bin]; ++k)
	bands[channel][band] += data->weights[k] * shape[k - offset];
    }
  for (int i = 0; i < data->maps; ++i)
    for (int j = i; j < data->maps; ++j) {
      double scale = amplitude[i][j];
      int channel = j < M / 2 ? 0 : (i >= M / 2 ? 1 : 2);

      if (scale == 0.)
	continue;
      for (int band = 0; band < BANDS; ++band) {
	double value = updated.band[band][i][j] + scale * bands[channel][band];

	if (!isfinite(value))
	  return 1;
	updated.band[band][i][j] = value;
	updated.band[band][j][i] = value;
      }
    }
  *model = updated;
  return 0;
}

int planck_plik_add_power_law(const planck_plik_t *data,
			      const double amplitude[M][M], double pivot,
			      double index, planck_plik_model_t *model)
{
  double shape[ELL_COUNT];

  if (!data || !amplitude || !model || !(pivot > 0.) || !isfinite(pivot) ||
      !isfinite(index))
    return 1;
  double normalization = (2. * pi / pivot) / (pivot + 1.);

  for (int k = 0; k < ELL_COUNT; ++k)
    shape[k] = normalization * pow((FIRST_ELL + k) / pivot, index);
  return add_spectral_shape(data, shape, amplitude, model);
}

int planck_plik_add_ksz(const planck_plik_t *data, FILE *image,
			double amplitude, planck_plik_model_t *model)
{
  enum { KSZ_SIZE = 5001, KSZ_PIVOT = 3000 };
  double release[KSZ_SIZE], shape[ELL_COUNT];
  double scales[M][M] = {0};

  if (!data || !model || !isfinite(amplitude) ||
      read_vector(image, release, KSZ_SIZE) || release[KSZ_PIVOT] == 0.)
    return 1;
  for (int k = 0; k < ELL_COUNT; ++k) {
    double ell = FIRST_ELL + k;

    shape[k] = release[FIRST_ELL + k] / release[KSZ_PIVOT] * (2. * pi / ell) /
	       (ell + 1.);
  }
  for (int i = 0; i < M / 2; ++i)
    for (int j = i; j < M / 2; ++j)
      scales[i][j] = amplitude;
  return add_spectral_shape(data, shape, scales, model);
}

/** Thermodynamic SZ response in the PLC frequency convention. */
static double thermal_sz_response(double ghz)
{
  const double frequency_scale_ghz = 56.78;
  double x = ghz / (2. * frequency_scale_ghz);

  return 2. - x / tanh(x);
}

int planck_plik_add_cib_sz(const planck_plik_t *data, FILE *cib,
			   FILE *thermal_sz, FILE *cross, double a_cib,
			   double cib_index, double a_sz, double correlation,
			   planck_plik_model_t *model)
{
  enum {
    CIB_MAPS = 4,
    CIB_ROWS = 10001,
    CROSS_ROWS = 9998,
    SZ_ROWS = 9999,
    TEMPLATE_FIRST_ELL = 2,
    PIVOT = 3000,
    TEMPERATURE_MAPS = M / 2,
  };
  const double frequency[TEMPERATURE_MAPS] = {100., 143., 217.};
  const double conversion[TEMPERATURE_MAPS] = {
      4096.68168783,
      2690.05218701,
      2067.43988919,
  };
  const double sz_color[TEMPERATURE_MAPS] = {.981, .975, 1.};
  const double cross_conversion[TEMPERATURE_MAPS] = {0., .094, 1.};
  const double template_cib_index = -1.3;
  const int cib_reference = 2, sz_reference = 1;
  struct {
    double cib[CIB_ROWS * CIB_MAPS * CIB_MAPS];
    double sz[SZ_ROWS], cross[CROSS_ROWS];
  } *release;
  double sz_response[TEMPERATURE_MAPS], relative_cib[TEMPERATURE_MAPS];
  double cib_shape[ELL_COUNT], sz_shape[ELL_COUNT], cross_shape[ELL_COUNT];
  planck_plik_model_t updated;
  int rc = 1;

  if (!data || !model || !(a_cib >= 0.) || !(a_sz >= 0.) || !isfinite(a_cib) ||
      !isfinite(a_sz) || !isfinite(cib_index) || !isfinite(correlation))
    return 1;
  release = malloc(sizeof *release);
  if (!release)
    return 1;
  if (read_vector(cib, release->cib, CIB_ROWS * CIB_MAPS * CIB_MAPS) ||
      read_vector(thermal_sz, release->sz, SZ_ROWS) ||
      read_vector(cross, release->cross, CROSS_ROWS))
    goto out_free;

  double cib_at_pivot =
      release
	  ->cib[(PIVOT * CIB_MAPS + cib_reference) * CIB_MAPS + cib_reference];
  double sz_at_pivot = release->sz[PIVOT - TEMPLATE_FIRST_ELL];

  if (cib_at_pivot == 0. || sz_at_pivot == 0.)
    goto out_free;
  for (int i = 0; i < TEMPERATURE_MAPS; ++i) {
    relative_cib[i] = conversion[i] / conversion[cib_reference];
    sz_response[i] = sz_color[i] * thermal_sz_response(frequency[i]) /
		     thermal_sz_response(frequency[sz_reference]);
  }
  for (int k = 0; k < ELL_COUNT; ++k) {
    double ell = FIRST_ELL + k;
    int row = FIRST_ELL + k - TEMPLATE_FIRST_ELL;
    double dl_to_cl = (2. * pi / ell) / (ell + 1.);

    cib_shape[k] = (2. * pi / PIVOT) / (PIVOT + 1.) *
		   pow(ell / PIVOT, cib_index - template_cib_index);
    sz_shape[k] = dl_to_cl * release->sz[row] / sz_at_pivot;
    cross_shape[k] = dl_to_cl * release->cross[row];
  }

  updated = *model;
  for (int i = 0; i < TEMPERATURE_MAPS; ++i)
    for (int j = i; j < TEMPERATURE_MAPS; ++j) {
      double cib_scale =
	  a_cib * relative_cib[i] * relative_cib[j] / cib_at_pivot;
      double sz_scale = a_sz * sz_response[i] * sz_response[j];
      double cross_scale = -correlation * sqrt(a_sz) * sqrt(a_cib) *
			   (sqrt(sz_response[i] * cross_conversion[j]) +
			    sqrt(sz_response[j] * cross_conversion[i]));

      for (int band = 0; band < BANDS; ++band) {
	double value = updated.band[band][i][j];

	for (int64_t k = data->bin_min[band]; k <= data->bin_max[band]; ++k) {
	  size_t row =
	      ((size_t)(FIRST_ELL + k) * CIB_MAPS + (size_t)i) * CIB_MAPS +
	      (size_t)j;
	  double spectrum = cib_scale * cib_shape[k] * release->cib[row] +
			    sz_scale * sz_shape[k] +
			    cross_scale * cross_shape[k];

	  value += data->weights[k] * spectrum;
	}
	if (!isfinite(value))
	  goto out_free;
	updated.band[band][i][j] = value;
	updated.band[band][j][i] = value;
      }
    }
  *model = updated;
  rc = 0;

out_free:
  free(release);
  return rc;
}

int planck_plik_calibrate(const planck_plik_t *data,
			  const double relative[PLANCK_PLIK_RELATIVE_GAINS],
			  double a_pol, double a_planck,
			  planck_plik_model_t *model)
{
  double gain[M], factor[M][M];

  if (!data || !relative || !model || !isfinite(a_pol) || !isfinite(a_planck) ||
      !(a_pol > 0.) || !(a_planck > 0.))
    return 1;
  for (size_t i = 0; i < M; ++i)
    gain[i] = 1.;
  for (int i = 0; i < data->relative_gains; ++i) {
    if (!isfinite(relative[i]) || !(relative[i] > 0.))
      return 1;
    gain[data->calibration_maps[i]] = 1. / sqrt(relative[i]);
  }
  /* The active release components apply relative gain, A_pol, then A_planck. */
  for (int i = 0; i < data->maps; ++i)
    for (int j = i; j < data->maps; ++j) {
      int k = 2 * (i * data->maps + j);
      double w = data->calibration_weights[k];
      double other = data->calibration_weights[k + 1];
      double pair = 1.;

      if (w + other != 0.)
	pair = w * gain[i] * gain[j] + other *
					   gain[data->calibration_pairs[k]] *
					   gain[data->calibration_pairs[k + 1]];
      if (i >= M / 2)
	pair /= a_pol;
      if (j >= M / 2)
	pair /= a_pol;
      factor[i][j] = (pair / a_planck) / a_planck;
      if (!isfinite(factor[i][j]))
	return 1;
    }
  for (size_t band = 0; band < BANDS; ++band)
    for (int i = 0; i < data->maps; ++i)
      for (int j = i; j < data->maps; ++j) {
	double value = model->band[band][i][j] * factor[i][j];

	model->band[band][i][j] = value;
	model->band[band][j][i] = value;
      }
  return 0;
}

int planck_plik_score(const planck_plik_t *data,
		      const planck_plik_model_t *model, double *log_likelihood)
{
  double residual[SELECTED], chi_squared = 0.;

  if (!data || !model || !log_likelihood)
    return 1;
  const size_t selected = data->selected_count, maps = data->maps;
  for (size_t k = 0; k < selected; ++k) {
    unsigned band = data->selected[k].band;
    unsigned i = data->selected[k].i, j = data->selected[k].j;

    residual[k] = data->observed[band * maps * maps + i * maps + j] -
		  model->band[band][i][j];
  }
  for (size_t i = 0; i < selected; ++i) {
    double weighted = 0.;

    for (size_t j = 0; j < selected; ++j)
      weighted += data->precision[i * selected + j] * residual[j];
    chi_squared += residual[i] * weighted;
  }
  if (!isfinite(chi_squared) || chi_squared < 0.)
    return 1;
  *log_likelihood = -.5 * chi_squared;
  return 0;
}
