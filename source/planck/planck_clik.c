/* Standalone Planck PR3 clik vector interface. All data products are
 * projected by the same component evaluators as paired Flow spectra. */
#include <cmb/cmb_json.h>
#include <constants.h>
#include <ctype.h>
#include <helpers/file.h>
#include <helpers/real_io.h>
#include <planck/planck_clik.h>
#include <planck/planck_fits.h>
#include <planck/planck_lensing.h>
#include <planck/planck_low.h>
#include <planck/planck_plik_lite.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/** Reusable handle storing layout, defaults, sub-likelihoods, and foreground streams. */
struct planck_clik {
  planck_clik_layout_t layout;
  real_t defaults[PLANCK_PLIK_NUISANCE_COUNT];
  planck_low_t* low;
  planck_lensing_t* lensing;
  planck_plik_lite_t* lite;
  planck_plik_t* plik;
  int tt_only;
  FILE* templates[PLIK_FILE_COUNT];
  planck_plik_foregrounds_t foregrounds;
};

/** Raise a spectrum block's required maximum multipole in @p layout.
 * @param layout Layout being assembled.
 * @param field Spectrum channel index.
 * @param maximum Inclusive multipole limit required for @p field. */
static void require_ell(planck_clik_layout_t* layout, planck_clik_field_t field, int maximum) {
  if (layout->lmax[field] < maximum) layout->lmax[field] = maximum;
  if (layout->maximum_ell < maximum) layout->maximum_ell = maximum;
}

/** Test whether a low-ell selection requests BB without EE.
 * @param low Low-ell selection enum value from cmb_options_t.
 * @return Nonzero for CMB_LOW_BB or CMB_LOW_TT_BB, zero otherwise. */
static int only_bb(int low) { return low == CMB_LOW_BB || low == CMB_LOW_TT_BB; }

int planck_clik_layout(const cmb_options_t* options, planck_clik_layout_t* out) {
  planck_clik_layout_t layout = {0};
  if (!out || planck_release_select(options, &layout.release) ||
      !(options->planck_low || options->planck_lensing || options->planck_plik))
    return 1;
  for (int field = 0; field < PLANCK_CLIK_SPECTRA; ++field) layout.lmax[field] = -1;
  int low = options->planck_low, plik = options->planck_plik;
  if (layout.release.commander.count) require_ell(&layout, PLANCK_CLIK_TT, PLANCK_LOW_MAX_MULTIPOLE);
  if (layout.release.simall.count && !only_bb(low)) require_ell(&layout, PLANCK_CLIK_EE, PLANCK_LOW_MAX_MULTIPOLE);
  if (only_bb(low) || low == CMB_LOW_EEBB || low == CMB_LOW_TT_EEBB)
    require_ell(&layout, PLANCK_CLIK_BB, PLANCK_LOW_MAX_MULTIPOLE);
  if (options->planck_lensing) {
    require_ell(&layout, PLANCK_CLIK_PP, PLANCK_PR3_LENSING_LMAX);
    if (options->planck_lensing == CMB_LENSING_FULL) {
      require_ell(&layout, PLANCK_CLIK_TT, PLANCK_PR3_LENSING_LMAX);
      require_ell(&layout, PLANCK_CLIK_EE, PLANCK_PR3_LENSING_LMAX);
      require_ell(&layout, PLANCK_CLIK_TE, PLANCK_PR3_LENSING_LMAX);
    }
  }
  if (plik) {
    require_ell(&layout, PLANCK_CLIK_TT, CMB_HIGH_MIN_ELL);
    if (plik == CMB_PLIK_TTTEEE || plik == CMB_PLIK_LITE_TTTEEE) {
      require_ell(&layout, PLANCK_CLIK_EE, CMB_HIGH_MIN_ELL);
      require_ell(&layout, PLANCK_CLIK_TE, CMB_HIGH_MIN_ELL);
    }
  }
  for (int field = 0; field < PLANCK_CLIK_SPECTRA; ++field) {
    layout.offset[field] = layout.nuisance_offset;
    layout.nuisance_offset += (size_t)(layout.lmax[field] + 1);
  }
  if (plik == CMB_PLIK_TTTEEE || plik == CMB_PLIK_TT) {
    int tt = plik == CMB_PLIK_TT;
    layout.nuisance_count = tt ? PLANCK_PLIK_TT_NUISANCE_COUNT : PLANCK_PLIK_NUISANCE_COUNT;
    for (size_t i = 0; i < layout.nuisance_count; ++i)
      layout.names[i] = tt ? planck_plik_tt_nuisance_name(i) : planck_plik_nuisance_names[i];
  } else {
    layout.nuisance_count = 1;
    layout.names[0] = "A_planck";
  }
  layout.vector_size = layout.nuisance_offset + layout.nuisance_count;
  *out = layout;
  return 0;
}

/** Context tracking JSON nuisance overrides while opening a handle. */
struct overrides {
  planck_clik_t* handle;
  int seen[PLANCK_PLIK_NUISANCE_COUNT];
};

/** Apply one unique numeric JSON nuisance override to the handle defaults.
 * @param context Pointer to struct overrides.
 * @param key Nuisance parameter name.
 * @param field Parsed JSON value (must be integer or number).
 * @return Zero on success, one on non-numeric, unknown, or duplicate key. */
static int read_override(void* context, const char* key, const cmb_json_value_t* field) {
  struct overrides* input = context;
  planck_clik_t* handle = input->handle;
  if (field->kind != CMB_JSON_INTEGER && field->kind != CMB_JSON_NUMBER) return 1;
  for (size_t i = 0; i < handle->layout.nuisance_count; ++i)
    if (!strcmp(key, handle->layout.names[i])) {
      if (input->seen[i]) return 1;
      handle->defaults[i] = field->number;
      input->seen[i] = 1;
      return 0;
    }
  return 1;
}

/** Open a file relative to the extracted PR3 root directory.
 * @param root Root directory path.
 * @param name Relative path beneath @p root.
 * @return Open binary stream owned by the caller, or NULL on overflow,
 * allocation failure, or open error. */
static FILE* open_planck_data(const char* root, const char* name) {
  size_t root_length = strlen(root), length = strlen(name);
  if (root_length > SIZE_MAX - length - sizeof "/") return NULL;
  size_t size = root_length + length + sizeof "/";
  char* path = malloc(size);
  if (!path) return NULL;
  snprintf(path, size, "%s/%s", root, name);
  FILE* file = open_input(path);
  free(path);
  return file;
}

/** Close and clear every non-NULL stream in @p files.
 * @param files Array of stream pointers to close.
 * @param count Number of slots in @p files. */
static void close_product(FILE** files, size_t count) {
  for (size_t i = 0; i < count; ++i)
    if (files[i]) {
      fclose(files[i]);
      files[i] = NULL;
    }
}

/** Open all files listed in a release product.
 * Closes already-opened streams before returning on error.
 * @param root Root directory path.
 * @param product Ordered list of release files.
 * @param files Caller-owned array receiving up to @c product.count streams.
 * @return Zero on success, one if @c product.count exceeds PLIK_FILE_COUNT or
 * any file cannot be opened. */
static int open_product(const char* root, planck_product_t product, FILE** files) {
  if (product.count > PLIK_FILE_COUNT) return 1;
  for (size_t i = 0; i < product.count; ++i) {
    files[i] = open_planck_data(root, product.files[i].path);
    if (!files[i]) {
      fprintf(stderr, "Cannot read PR3 input %s\n", product.files[i].path);
      close_product(files, i);
      return 1;
    }
  }
  return 0;
}

/** Load the selected Commander and SimAll low-ell likelihoods into @p handle.
 * @param handle Partially initialized handle whose layout release is populated.
 * @param options Options providing @c planck_root and @c planck_low.
 * @return Zero on success, one on failure. */
static int load_low(planck_clik_t* handle, const cmb_options_t* options) {
  const planck_release_t* release = &handle->layout.release;
  FILE *images[SIMALL_FILE_COUNT] = {0}, *tt = NULL;
  int start = only_bb(options->planck_low) ? SIMALL_BB : SIMALL_EE;
  if (release->simall.count > (size_t)(SIMALL_FILE_COUNT - start) ||
      open_product(options->planck_root, release->simall, images + start))
    return 1;
  if (!open_product(options->planck_root, release->commander, &tt))
    handle->low = planck_low_load_selected(tt, images[SIMALL_EE], images[SIMALL_BB]);
  if (tt) fclose(tt);
  close_product(images, SIMALL_FILE_COUNT);
  return !handle->low;
}

/** Load the selected PR3 lensing likelihood into @p handle.
 * @param handle Partially initialized handle whose layout release is populated.
 * @param options Options providing @c planck_root and @c planck_lensing.
 * @return Zero on success, one on failure. */
static int load_lensing(planck_clik_t* handle, const cmb_options_t* options) {
  planck_product_t product = handle->layout.release.lensing;
  FILE* f[LENS_FILE_COUNT];
  if (product.count != LENS_FILE_COUNT || open_product(options->planck_root, product, f)) return 1;
  handle->lensing =
      (options->planck_lensing == CMB_LENSING_MARGINAL ? planck_lensing_load_marginal : planck_lensing_load)(
          f[LENS_BINS], f[LENS_RESPONSE], f[LENS_OFFSET], f[LENS_OBSERVED], f[LENS_PRECISION]);
  close_product(f, product.count);
  return !handle->lensing;
}

/** Load the selected Plik-lite likelihood into @p handle.
 * @param handle Partially initialized handle whose layout release is populated.
 * @param options Options providing @c planck_root and @c planck_plik.
 * @return Zero on success, one on failure. */
static int load_lite(planck_clik_t* handle, const cmb_options_t* options) {
  planck_product_t product = handle->layout.release.plik;
  FILE* f[LITE_FILE_COUNT];
  if (product.count != LITE_FILE_COUNT || open_product(options->planck_root, product, f)) return 1;
  handle->lite = planck_plik_lite_load(f[LITE_MIN], f[LITE_MAX], f[LITE_WEIGHTS], f[LITE_OBSERVED], f[LITE_COVARIANCE],
                                       options->planck_plik == CMB_PLIK_LITE_TTTEEE);
  close_product(f, product.count);
  return !handle->lite;
}

/** Load the full Plik likelihood, default nuisances, and foreground streams.
 * @param handle Partially initialized handle whose layout release is populated.
 * @param options Options providing @c planck_root and @c planck_plik.
 * @return Zero on success, one on failure. */
static int load_plik(planck_clik_t* handle, const cmb_options_t* options) {
  int tt = options->planck_plik == CMB_PLIK_TT;
  planck_product_t product = handle->layout.release.plik;
  FILE** f = handle->templates;
  if (product.count != (tt ? PLIK_TT_FILE_COUNT : PLIK_FILE_COUNT) || open_product(options->planck_root, product, f))
    return 1;
  handle->tt_only = tt;
  FILE* check = f[tt ? PLIK_TT_CHECK : PLIK_CHECK];
  /* Plik's own check vector has TT or TT+EE+TE even in a joint run. */
  int spectra = (tt ? 1 : 3) * (CMB_HIGH_MIN_ELL + 1);
  int axis = spectra + (int)handle->layout.nuisance_count;
  if (planck_fits_image_header(check, 1, &axis) || fseek(check, (long)spectra * PLANCK_BINARY64_BYTES, SEEK_CUR) ||
      planck_fits_read_f64(check, handle->defaults, handle->layout.nuisance_count))
    return 1;
  const planck_plik_products_t products = {.bin_min = f[PLIK_BIN_MIN],
                                           .bin_max = f[PLIK_BIN_MAX],
                                           .weights = f[PLIK_WEIGHTS],
                                           .mixing = f[PLIK_MIXING],
                                           .mask = f[PLIK_MASK],
                                           .order = f[PLIK_ORDER],
                                           .observed = f[PLIK_OBSERVED],
                                           .precision = f[PLIK_PRECISION],
                                           .calibration_maps = f[PLIK_CAL_MAPS],
                                           .calibration_weights = f[PLIK_CAL_WEIGHTS],
                                           .calibration_pairs = f[PLIK_CAL_PAIRS]};
  handle->foregrounds = (planck_plik_foregrounds_t){.cib = f[PLIK_CIB],
                                                    .cib_sz = f[PLIK_CIB_SZ],
                                                    .thermal_sz = f[PLIK_THERMAL_SZ],
                                                    .kinetic_sz = f[PLIK_KINETIC_SZ],
                                                    .dust_tt = f[PLIK_DUST_TT],
                                                    .leakage = f[PLIK_LEAKAGE],
                                                    .noise_ee = tt ? NULL : f[PLIK_NOISE_EE],
                                                    .subpixel = f[tt ? PLIK_TT_SUBPIXEL : PLIK_SUBPIXEL]};
  handle->plik = tt ? planck_plik_load_tt(&products) : planck_plik_load(&products);
  /* Keep only foreground streams. Subsequent calls reuse the same
   * Gaussian precision matrix, binning, mask and calibration maps. */
  close_product(f, PLIK_CIB);
  close_product(f + product.count - 1, 1);
  return !handle->plik;
}

void planck_clik_close(planck_clik_t* handle) {
  if (!handle) return;
  planck_low_free(handle->low);
  planck_lensing_free(handle->lensing);
  planck_plik_lite_free(handle->lite);
  planck_plik_free(handle->plik);
  close_product(handle->templates, PLIK_FILE_COUNT);
  free(handle);
}

planck_clik_t* planck_clik_open(const cmb_options_t* options) {
  if (!options || !options->planck_root) return NULL;
  planck_clik_t* handle = calloc(1, sizeof *handle);
  if (!handle) return NULL;
  if (planck_clik_layout(options, &handle->layout)) goto fail;
  size_t calibration = handle->layout.nuisance_count - 1;
  handle->defaults[calibration] = options->a_planck == 0. ? 1. : options->a_planck;
  if ((options->planck_low && load_low(handle, options)) ||
      (options->planck_lensing && load_lensing(handle, options)) ||
      (options->planck_plik && (calibration ? load_plik(handle, options) : load_lite(handle, options))))
    goto fail;

  struct overrides input = {.handle = handle};
  if (options->nuisance && cmb_json_fields(options->nuisance, read_override, &input)) {
    fprintf(stderr, "Expected unique, known numeric Planck nuisance overrides\n");
    goto fail;
  }
  if (options->a_planck_set) handle->defaults[calibration] = options->a_planck;
  for (size_t i = 0; i < handle->layout.nuisance_count; ++i)
    if (!real_isfinite(handle->defaults[i])) goto fail;
  if (!(handle->defaults[calibration] > 0.)) goto fail;
  return handle;
fail:
  planck_clik_close(handle);
  return NULL;
}

const planck_clik_layout_t* planck_clik_info(const planck_clik_t* handle) { return handle ? &handle->layout : NULL; }

const real_t* planck_clik_defaults(const planck_clik_t* handle) { return handle ? handle->defaults : NULL; }

/** Evaluate all active PR3 sub-likelihoods using an explicit nuisance vector.
 * @param handle Open likelihood handle.
 * @param spectra Raw C_l indexed directly by multipole ell.
 * @param count Number of entries in @p spectra (must exceed @c maximum_ell).
 * @param nuisance Active nuisance vector ending in positive finite A_planck.
 * @param out Output log-likelihood breakdown updated only on success.
 * @return Zero on success, one on invalid input, rewind failure, or scorer error. */
static int score_spectra(planck_clik_t* handle, const cmb_point_t* spectra, size_t count, const real_t* nuisance,
                         cmb_planck_loglike_t* out) {
  if (!handle || !spectra || !out || !nuisance || count <= (size_t)handle->layout.maximum_ell) return 1;
  real_t calibration = nuisance[handle->layout.nuisance_count - 1];
  if (!(calibration > 0.) || !real_isfinite(calibration)) return 1;
  cmb_planck_loglike_t score = {0};
  if (handle->low) {
    real_t low[2] = {0};
    if (planck_low_score(handle->low, spectra, count, calibration, low)) return 1;
    score.commander = low[0];
    score.simall = low[1];
  }
  if (handle->lensing && planck_lensing_score(handle->lensing, spectra, count, calibration, &score.lensing)) return 1;
  if (handle->lite && planck_plik_lite_score(handle->lite, spectra, count, calibration, &score.plik)) return 1;
  if (handle->plik) {
    size_t end = handle->tt_only ? PLIK_TT_CHECK : PLIK_CHECK;
    for (size_t i = PLIK_CIB; i < end; ++i)
      if (fseek(handle->templates[i], 0, SEEK_SET)) return 1;
    if ((handle->tt_only ? planck_plik_evaluate_tt : planck_plik_evaluate)(handle->plik, &handle->foregrounds, spectra,
                                                                           count, nuisance, &score.plik))
      return 1;
  }
  score.total = score.commander + score.simall + score.lensing + score.plik;
  *out = score;
  return 0;
}

int planck_clik_score(planck_clik_t* handle, const cmb_point_t* spectra, size_t count, cmb_planck_loglike_t* out) {
  return score_spectra(handle, spectra, count, planck_clik_defaults(handle), out);
}

/** Test whether every element in @p vector is finite.
 * @param vector Input array.
 * @param length Number of entries to inspect.
 * @return One if all entries are finite, zero otherwise. */
static int finite_vector(const real_t* vector, size_t length) {
  for (size_t i = 0; i < length; ++i)
    if (!real_isfinite(vector[i])) return 0;
  return 1;
}

int planck_clik_pack(const planck_clik_t* handle, const cmb_point_t* spectra, size_t count, real_t* vector,
                     size_t length) {
  const planck_clik_layout_t* layout = planck_clik_info(handle);
  if (!layout || !spectra || !vector || length != layout->vector_size || count <= (size_t)layout->maximum_ell) return 1;
  for (int ell = 0; ell <= layout->maximum_ell; ++ell) {
    const cmb_point_t* cl = spectra + ell;
    if (ell <= layout->lmax[PLANCK_CLIK_PP]) vector[layout->offset[PLANCK_CLIK_PP] + ell] = cl->phi_phi;
    if (ell <= layout->lmax[PLANCK_CLIK_TT]) vector[layout->offset[PLANCK_CLIK_TT] + ell] = cl->tt;
    if (ell <= layout->lmax[PLANCK_CLIK_EE]) vector[layout->offset[PLANCK_CLIK_EE] + ell] = cl->ee;
    if (ell <= layout->lmax[PLANCK_CLIK_BB]) vector[layout->offset[PLANCK_CLIK_BB] + ell] = cl->bb;
    if (ell <= layout->lmax[PLANCK_CLIK_TE]) vector[layout->offset[PLANCK_CLIK_TE] + ell] = cl->te;
  }
  memcpy(vector + layout->nuisance_offset, handle->defaults, layout->nuisance_count * sizeof *vector);
  return !finite_vector(vector, length);
}

int planck_clik_compute(planck_clik_t* handle, const real_t* vector, size_t length, cmb_planck_loglike_t* out) {
  const planck_clik_layout_t* layout = planck_clik_info(handle);
  if (!layout || !vector || !out || length != layout->vector_size || !finite_vector(vector, length)) return 1;
  size_t count = (size_t)layout->maximum_ell + 1;
  cmb_point_t* spectra = calloc(count, sizeof *spectra);
  if (!spectra) return 1;
  for (int ell = 0; ell <= layout->maximum_ell; ++ell) {
    cmb_point_t* cl = spectra + ell;
    if (ell <= layout->lmax[PLANCK_CLIK_PP]) cl->phi_phi = vector[layout->offset[PLANCK_CLIK_PP] + ell];
    if (ell <= layout->lmax[PLANCK_CLIK_TT]) cl->tt = vector[layout->offset[PLANCK_CLIK_TT] + ell];
    if (ell <= layout->lmax[PLANCK_CLIK_EE]) cl->ee = vector[layout->offset[PLANCK_CLIK_EE] + ell];
    if (ell <= layout->lmax[PLANCK_CLIK_BB]) cl->bb = vector[layout->offset[PLANCK_CLIK_BB] + ell];
    if (ell <= layout->lmax[PLANCK_CLIK_TE]) cl->te = vector[layout->offset[PLANCK_CLIK_TE] + ell];
  }
  int rc = score_spectra(handle, spectra, count, vector + layout->nuisance_offset, out);
  free(spectra);
  return rc;
}

int planck_clik_read(const planck_clik_t* handle, FILE* stream, real_t* vector, size_t length) {
  if (!handle || !stream || !vector || length != handle->layout.vector_size) return 1;
  int ch = fgetc(stream);
  if (ch == EOF || ungetc(ch, stream) == EOF) return 1;
  if (ch == 'S') {
    /* A FITS primary image begins with SIMPLE. The public lensing products
     * store the fiducial spectra without the final calibration scalar. */
    fpos_t header;
    int axis = (int)length;
    if (fgetpos(stream, &header)) return 1;
    if (planck_fits_image_header(stream, 1, &axis)) {
      if (!handle->lensing || handle->low || handle->plik || handle->lite || fsetpos(stream, &header)) return 1;
      --axis;
      if (planck_fits_image_header(stream, 1, &axis)) return 1;
      vector[axis] = 1.;
    }
    return planck_fits_read_f64(stream, vector, (size_t)axis) || !finite_vector(vector, length);
  }
  for (size_t i = 0; i < length; ++i)
    if (real_read(stream, vector + i)) return 1;
  do {
    ch = fgetc(stream);
  } while (ch != EOF && isspace(ch));
  return ch != EOF || ferror(stream);
}
