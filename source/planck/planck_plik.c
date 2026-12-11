/* Gaussian spectrum likelihood for Planck PR3 Plik TTTEEE.
 * See Planck 2018 V, doi:10.1051/0004-6361/201936386, and the public
 * PLC SMICA specification for the ordering and binning conventions.
 */
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <numerics/numerics_reduction.h>
#include <planck/planck_fits.h>
#include <planck/planck_plik.h>
#include <stdlib.h>

/** Dimensions of the PR3 Plik maps, bandpowers, selected entries, and templates. */
enum {
  FIRST_ELL = PLANCK_PLIK_FIRST_ELL,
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

/** Loaded PR3 Plik binning, mixing, data bandpowers, selection, precision, and relative calibration tables. */
struct planck_plik_t {
  int maps, channels, selected_count, relative_gains;
  int64_t bin_min[CMB_CHANNELS * BANDS], bin_max[CMB_CHANNELS * BANDS];
  real_t weights[CMB_CHANNELS * ELL_COUNT], mixing[M];
  real_t observed[BANDS * M * M];
  struct {
    unsigned band, i, j;
  } selected[SELECTED];
  real_t precision[SELECTED * SELECTED];
  int64_t calibration_maps[PLANCK_PLIK_RELATIVE_GAINS];
  int64_t calibration_pairs[CALIBRATION_PAIR_VALUES];
  real_t calibration_weights[CALIBRATION_PAIR_VALUES];
};

/** Read a one-dimensional floating-point product with fixed dimensions.
 * @param file Open FITS stream positioned at the HDU header.
 * @param out Caller-owned destination array.
 * @param count Expected number of finite binary64 entries.
 * @return Zero on success, one on header/read error or nonfinite value. */
static int read_vector(FILE* file, real_t* out, int count) {
  if (planck_fits_image_header(file, 1, &count) || planck_fits_read_f64(file, out, (size_t)count)) return 1;
  for (int i = 0; i < count; ++i)
    if (!real_isfinite(out[i])) return 1;
  return 0;
}

/** Expand the pair-major Gaussian likelihood order into band and map indices.
 * @param data Partially loaded Plik handle receiving @c selected indices.
 * @param order_file FITS int64 pair-ordering stream.
 * @param mask_file FITS int64 band-selection mask stream.
 * @return Zero on success, one on read error, invalid index, or unexpected entry count. */
static int select_bandpowers(planck_plik_t* data, FILE* order_file, FILE* mask_file) {
  int64_t order[2 * MAP_PAIRS], mask[BANDS * M * M];
  const int maps = data->maps, pairs = maps * (maps + 1) / 2;
  int selected = 0;

  if (planck_fits_read_i64_vector(order_file, order, 2 * pairs) ||
      planck_fits_read_i64_vector(mask_file, mask, BANDS * maps * maps))
    return 1;
  for (int pair = 0; pair < pairs; ++pair) {
    int64_t i = order[2 * pair], j = order[2 * pair + 1];

    if (i < 0 || i >= maps || j < 0 || j >= maps) return 1;
    for (size_t band = 0; band < BANDS; ++band) {
      int64_t keep = mask[band * maps * maps + i * maps + j];

      if (keep == 0) continue;
      if (keep != 1 || selected == data->selected_count) return 1;
      data->selected[selected].band = (unsigned)band;
      data->selected[selected].i = (unsigned)i;
      data->selected[selected].j = (unsigned)j;
      ++selected;
    }
  }
  return selected != data->selected_count;
}

/** Read the relative calibration maps and cross-spectrum weights.
 * @param data Partially loaded Plik handle receiving calibration tables.
 * @param products Stream bundle containing calibration map, pair, and weight products.
 * @return Zero on success, one on read error, duplicate map, or out-of-range index. */
static int load_calibration(planck_plik_t* data, const planck_plik_products_t* products) {
  unsigned used = 0;
  const int pairs = 2 * data->maps * data->maps;

  if (planck_fits_read_i64_vector(products->calibration_maps, data->calibration_maps, data->relative_gains) ||
      planck_fits_read_i64_vector(products->calibration_pairs, data->calibration_pairs, pairs) ||
      read_vector(products->calibration_weights, data->calibration_weights, pairs))
    return 1;
  for (int i = 0; i < data->relative_gains; ++i) {
    int64_t map = data->calibration_maps[i];

    if (map < 0 || map >= data->maps || (used & (1u << map))) return 1;
    used |= 1u << map;
  }
  for (int i = 0; i < pairs; ++i)
    if (data->calibration_pairs[i] < 0 || data->calibration_pairs[i] >= data->maps) return 1;
  return 0;
}

/** Load full Plik TTTEEE or TT-only Gaussian products.
 * @param products Caller-owned FITS streams for the baseline products.
 * @param temperature_only Nonzero for TT-only (3 maps), zero for TTTEEE (6 maps).
 * @return Caller-owned Plik handle, or NULL on invalid input or load error. */
static planck_plik_t* load_plik(const planck_plik_products_t* products, int temperature_only) {
  if (!products) return NULL;
  planck_plik_t* data = malloc(sizeof *data);

  if (!data) return NULL;
  const int maps = temperature_only ? 3 : M;
  const int channels = temperature_only ? 1 : CMB_CHANNELS;
  const int selected = temperature_only ? 765 : SELECTED;

  data->maps = maps;
  data->channels = channels;
  data->selected_count = selected;
  data->relative_gains = temperature_only ? 2 : PLANCK_PLIK_RELATIVE_GAINS;
  if (planck_fits_read_i64_vector(products->bin_min, data->bin_min, channels * BANDS) ||
      planck_fits_read_i64_vector(products->bin_max, data->bin_max, channels * BANDS) ||
      read_vector(products->weights, data->weights, channels * ELL_COUNT) ||
      read_vector(products->mixing, data->mixing, maps) ||
      read_vector(products->observed, data->observed, BANDS * maps * maps) ||
      select_bandpowers(data, products->order, products->mask) || load_calibration(data, products) ||
      read_vector(products->precision, data->precision, selected * selected))
    goto out_free;
  for (int channel = 0; channel < channels; ++channel)
    for (int band = 0; band < BANDS; ++band) {
      int bin = channel * BANDS + band;
      int first = channel * ELL_COUNT;

      if (data->bin_min[bin] < first || data->bin_max[bin] >= first + ELL_COUNT ||
          data->bin_max[bin] < data->bin_min[bin])
        goto out_free;
    }
  return data;

out_free:
  free(data);
  return NULL;
}

planck_plik_t* planck_plik_load(const planck_plik_products_t* products) { return load_plik(products, 0); }

planck_plik_t* planck_plik_load_tt(const planck_plik_products_t* products) { return load_plik(products, 1); }

void planck_plik_free(planck_plik_t* data) { free(data); }

int planck_plik_bin_cmb(const planck_plik_t* data, const cmb_point_t* spectra, size_t count,
                        planck_plik_model_t* model) {
  if (!data || !spectra || !model || count <= CMB_HIGH_MIN_ELL) return 1;
  if (data->maps < M) *model = (planck_plik_model_t){0};
  for (int band = 0; band < BANDS; ++band) {
    real_t binned[CMB_CHANNELS] = {0};

    for (int channel = 0; channel < data->channels; ++channel) {
      int bin = channel * BANDS + band;
      int first_ell_index = channel * ELL_COUNT;

      for (int64_t k = data->bin_min[bin]; k <= data->bin_max[bin]; ++k) {
        const cmb_point_t* point = spectra + (FIRST_ELL + k - first_ell_index);
        const real_t power[] = {point->tt, point->ee, point->te};

        binned[channel] += data->weights[k] * power[channel];
      }
      if (!real_isfinite(binned[channel])) return 1;
    }
    for (int i = 0; i < data->maps; ++i)
      for (int j = 0; j < data->maps; ++j) {
        int ti = i < M / 2, tj = j < M / 2;
        int channel = ti == tj ? !ti : 2;

        model->band[band][i][j] = binned[channel] * data->mixing[i] * data->mixing[j];
      }
  }
  return 0;
}

/** Bin one template map pair using the window for its CMB channel.
 * @param data Loaded Plik handle.
 * @param image Flattened release template array indexed by multipole and map pair.
 * @param offset Flattened pair index within a template multipole row.
 * @param channel Channel index (0=TT, 1=EE, 2=TE).
 * @param band Bandpower index in 0..BANDS-1.
 * @return Window-weighted template bandpower. */
static real_t template_bandpower(const planck_plik_t* data, const real_t* image, int offset, int channel, int band) {
  int bin = channel * BANDS + band;
  int ell_offset = FIRST_ELL - channel * ELL_COUNT;
  real_t value = 0.;

  for (int64_t k = data->bin_min[bin]; k <= data->bin_max[bin]; ++k)
    value += data->weights[k] * image[(ell_offset + k) * TEMPLATE_ROW + offset];
  return value;
}

int planck_plik_add_template(const planck_plik_t* data, FILE* image, const real_t amplitude[M][M],
                             const real_t color[M], int pivot, planck_plik_model_t* model) {
  /* The release template contains 100, 143, 217, and 353 GHz in T, E, B order.
   */
  static const int map[M] = {0, 1, 2, 4, 5, 6};
  const int count = TEMPLATE_MULTIPOLES * TEMPLATE_ROW;
  planck_plik_model_t updated;
  int rc = 1;

  if (!data || !image || !amplitude || !model || pivot < 0 || pivot >= TEMPLATE_MULTIPOLES) return 1;
  real_t* values = malloc((size_t)count * sizeof *values);

  if (!values) return 1;
  if (read_vector(image, values, count)) goto out_free;
  updated = *model;
  for (int i = 0; i < data->maps; ++i)
    for (int j = i; j < data->maps; ++j) {
      real_t scale = amplitude[i][j];
      int offset = map[i] * TEMPLATE_MAPS + map[j];
      int channel = j < M / 2 ? 0 : (i >= M / 2 ? 1 : 2);

      if (scale == 0.) continue;
      if (pivot) scale /= values[pivot * TEMPLATE_ROW + offset] * equation_cl_to_dl(pivot);
      if (color) scale *= color[i] * color[j];
      if (!real_isfinite(scale)) goto out_free;

      for (int band = 0; band < BANDS; ++band) {
        real_t value = updated.band[band][i][j] + scale * template_bandpower(data, values, offset, channel, band);

        if (!real_isfinite(value)) goto out_free;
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

/** Apply the channel windows to a shared spectrum, then add its map amplitudes.
 * @param data Loaded Plik handle.
 * @param shape Unbinned C_l spectrum over FIRST_ELL..CMB_HIGH_MIN_ELL.
 * @param amplitude Upper-triangle map-pair amplitudes.
 * @param model Model updated only on success.
 * @return Zero on success, one if any updated bandpower is nonfinite. */
static int add_spectral_shape(const planck_plik_t* data, const real_t shape[ELL_COUNT], const real_t amplitude[M][M],
                              planck_plik_model_t* model) {
  real_t bands[CMB_CHANNELS][BANDS] = {0};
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
      real_t scale = amplitude[i][j];
      int channel = j < M / 2 ? 0 : (i >= M / 2 ? 1 : 2);

      if (scale == 0.) continue;
      for (int band = 0; band < BANDS; ++band) {
        real_t value = updated.band[band][i][j] + scale * bands[channel][band];

        if (!real_isfinite(value)) return 1;
        updated.band[band][i][j] = value;
        updated.band[band][j][i] = value;
      }
    }
  *model = updated;
  return 0;
}

int planck_plik_add_power_law(const planck_plik_t* dataset, const real_t amplitude[M][M], real_t pivot, real_t index,
                              planck_plik_model_t* model) {
  real_t shape[ELL_COUNT];

  if (!dataset || !amplitude || !model || !(pivot > 0.) || !real_isfinite(pivot) || !real_isfinite(index)) return 1;
  real_t normalization = equation_dl_to_cl(pivot);

  for (int k = 0; k < ELL_COUNT; ++k) shape[k] = normalization * real_pow((FIRST_ELL + k) / pivot, index);
  return add_spectral_shape(dataset, shape, amplitude, model);
}

int planck_plik_add_ksz(const planck_plik_t* dataset, FILE* image, real_t amplitude, planck_plik_model_t* model) {
  /** Dimensions of the PR3 Plik maps, bandpowers, selected entries, and templates. */
  enum { KSZ_SIZE = 5001 };
  const int pivot = PLANCK_PLIK_EXTRAGALACTIC_PIVOT;
  real_t release[KSZ_SIZE], shape[ELL_COUNT];
  real_t scales[M][M] = {0};

  if (!dataset || !model || !real_isfinite(amplitude) || read_vector(image, release, KSZ_SIZE) || release[pivot] == 0.)
    return 1;
  for (int k = 0; k < ELL_COUNT; ++k) {
    real_t ell = FIRST_ELL + k;

    shape[k] = release[FIRST_ELL + k] / release[pivot] * equation_dl_to_cl(ell);
  }
  for (int i = 0; i < M / 2; ++i)
    for (int j = i; j < M / 2; ++j) scales[i][j] = amplitude;
  return add_spectral_shape(dataset, shape, scales, model);
}

/** Thermodynamic SZ response in the PLC frequency convention.
 * @param ghz Effective channel frequency in GHz.
 * @return Dimensionless thermal SZ spectral factor. */
static real_t thermal_sz_response(real_t ghz) {
  const real_t frequency_scale_ghz = REAL_C(56.78);
  real_t x = ghz / (2. * frequency_scale_ghz);

  return 2. - x / real_tanh(x);
}

int planck_plik_add_cib_sz(const planck_plik_t* dataset, FILE* cib, FILE* thermal_sz, FILE* cross, real_t a_cib,
                           real_t cib_index, real_t a_sz, real_t correlation, planck_plik_model_t* model) {
  /** Dimensions of the PR3 Plik maps, bandpowers, selected entries, and templates. */
  enum {
    CIB_MAPS = 4,
    CIB_ROWS = 10001,
    CROSS_ROWS = 9998,
    SZ_ROWS = 9999,
    TEMPLATE_FIRST_ELL = 2,
    TEMPERATURE_MAPS = M / 2,
  };
  const int pivot = PLANCK_PLIK_EXTRAGALACTIC_PIVOT;
  const real_t frequency[TEMPERATURE_MAPS] = {100., 143., 217.};
  const real_t conversion[TEMPERATURE_MAPS] = {
      REAL_C(4096.68168783),
      REAL_C(2690.05218701),
      REAL_C(2067.43988919),
  };
  const real_t sz_color[TEMPERATURE_MAPS] = {REAL_C(.981), REAL_C(.975), 1.};
  const real_t cross_conversion[TEMPERATURE_MAPS] = {0., REAL_C(.094), 1.};
  const real_t template_cib_index = -REAL_C(1.3);
  const int cib_reference = 2, sz_reference = 1;
  struct {
    real_t cib[CIB_ROWS * CIB_MAPS * CIB_MAPS];
    real_t sz[SZ_ROWS], cross[CROSS_ROWS];
  }* release;
  real_t sz_response[TEMPERATURE_MAPS], relative_cib[TEMPERATURE_MAPS];
  real_t cib_shape[ELL_COUNT], sz_shape[ELL_COUNT], cross_shape[ELL_COUNT];
  planck_plik_model_t updated;
  int rc = 1;

  if (!dataset || !model || !(a_cib >= 0.) || !(a_sz >= 0.) || !real_isfinite(a_cib) || !real_isfinite(a_sz) ||
      !real_isfinite(cib_index) || !real_isfinite(correlation))
    return 1;
  release = malloc(sizeof *release);
  if (!release) return 1;
  if (read_vector(cib, release->cib, CIB_ROWS * CIB_MAPS * CIB_MAPS) || read_vector(thermal_sz, release->sz, SZ_ROWS) ||
      read_vector(cross, release->cross, CROSS_ROWS))
    goto out_free;

  real_t cib_at_pivot = release->cib[(pivot * CIB_MAPS + cib_reference) * CIB_MAPS + cib_reference];
  real_t sz_at_pivot = release->sz[pivot - TEMPLATE_FIRST_ELL];

  if (cib_at_pivot == 0. || sz_at_pivot == 0.) goto out_free;
  for (int i = 0; i < TEMPERATURE_MAPS; ++i) {
    relative_cib[i] = conversion[i] / conversion[cib_reference];
    sz_response[i] = sz_color[i] * thermal_sz_response(frequency[i]) / thermal_sz_response(frequency[sz_reference]);
  }
  for (int k = 0; k < ELL_COUNT; ++k) {
    real_t ell = FIRST_ELL + k;
    int row = FIRST_ELL + k - TEMPLATE_FIRST_ELL;
    real_t dl_to_cl = equation_dl_to_cl(ell);

    cib_shape[k] = equation_dl_to_cl(pivot) * real_pow(ell / pivot, cib_index - template_cib_index);
    sz_shape[k] = dl_to_cl * release->sz[row] / sz_at_pivot;
    cross_shape[k] = dl_to_cl * release->cross[row];
  }

  updated = *model;
  for (int i = 0; i < TEMPERATURE_MAPS; ++i)
    for (int j = i; j < TEMPERATURE_MAPS; ++j) {
      real_t cib_scale = a_cib * relative_cib[i] * relative_cib[j] / cib_at_pivot;
      real_t sz_scale = a_sz * sz_response[i] * sz_response[j];
      real_t cross_scale =
          -correlation * real_sqrt(a_sz) * real_sqrt(a_cib) *
          (real_sqrt(sz_response[i] * cross_conversion[j]) + real_sqrt(sz_response[j] * cross_conversion[i]));

      for (int band = 0; band < BANDS; ++band) {
        real_t value = updated.band[band][i][j];

        for (int64_t k = dataset->bin_min[band]; k <= dataset->bin_max[band]; ++k) {
          size_t row = ((size_t)(FIRST_ELL + k) * CIB_MAPS + (size_t)i) * CIB_MAPS + (size_t)j;
          real_t spectrum =
              cib_scale * cib_shape[k] * release->cib[row] + sz_scale * sz_shape[k] + cross_scale * cross_shape[k];

          value += dataset->weights[k] * spectrum;
        }
        if (!real_isfinite(value)) goto out_free;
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

int planck_plik_calibrate(const planck_plik_t* dataset, const real_t relative[PLANCK_PLIK_RELATIVE_GAINS], real_t a_pol,
                          real_t a_planck, planck_plik_model_t* model) {
  real_t gain[M], factor[M][M];

  if (!dataset || !relative || !model || !real_isfinite(a_pol) || !real_isfinite(a_planck) || !(a_pol > 0.) ||
      !(a_planck > 0.))
    return 1;
  for (size_t i = 0; i < M; ++i) gain[i] = 1.;
  for (int i = 0; i < dataset->relative_gains; ++i) {
    if (!real_isfinite(relative[i]) || !(relative[i] > 0.)) return 1;
    gain[dataset->calibration_maps[i]] = REAL_C(1.) / real_sqrt(relative[i]);
  }
  /* The active release components apply relative gain, A_pol, then A_planck. */
  for (int i = 0; i < dataset->maps; ++i)
    for (int j = i; j < dataset->maps; ++j) {
      int k = 2 * (i * dataset->maps + j);
      real_t w = dataset->calibration_weights[k];
      real_t other = dataset->calibration_weights[k + 1];
      real_t pair = 1.;

      if (w + other != 0.)
        pair = w * gain[i] * gain[j] +
               other * gain[dataset->calibration_pairs[k]] * gain[dataset->calibration_pairs[k + 1]];
      if (i >= M / 2) pair /= a_pol;
      if (j >= M / 2) pair /= a_pol;
      factor[i][j] = (pair / a_planck) / a_planck;
      if (!real_isfinite(factor[i][j])) return 1;
    }
  for (size_t band = 0; band < BANDS; ++band)
    for (int i = 0; i < dataset->maps; ++i)
      for (int j = i; j < dataset->maps; ++j) {
        real_t value = model->band[band][i][j] * factor[i][j];

        model->band[band][i][j] = value;
        model->band[band][j][i] = value;
      }
  return 0;
}

int planck_plik_score(const planck_plik_t* dataset, const planck_plik_model_t* model, real_t* log_likelihood) {
  real_t residual[SELECTED], chi_squared = 0.;

  if (!dataset || !model || !log_likelihood) return 1;
  const size_t selected = dataset->selected_count, maps = dataset->maps;
  for (size_t k = 0; k < selected; ++k) {
    unsigned band = dataset->selected[k].band;
    unsigned i = dataset->selected[k].i, j = dataset->selected[k].j;

    residual[k] = dataset->observed[band * maps * maps + i * maps + j] - model->band[band][i][j];
  }
  real_t correction = 0.;
  for (size_t i = 0; i < selected; ++i) {
    const real_t* row = dataset->precision + i * selected;
    real_t weighted = pairwise_dot(row, residual, selected);
    equation_compensated_add(residual[i] * weighted, &chi_squared, &correction);
  }
  if (!real_isfinite(chi_squared) || chi_squared < 0.) return 1;
  *log_likelihood = -.5 * chi_squared;
  return 0;
}
