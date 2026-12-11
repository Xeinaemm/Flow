#include <camb/camb_source_window.h>
#include <camb/camb_spectra.h>
#include <cmb/cmb.h>
#include <helpers/real.h>
#include <helpers/test_cases.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { scalar_case, tensor_case, nonlinear_case, sample_count = 4000 };
static cmb_primordial_t table;
static const cmb_options_t options = {
    .cosmology = {REAL_C(67.4), REAL_C(.0224), REAL_C(.120), REAL_C(.054), REAL_C(.06), REAL_C(3.046), REAL_C(.245),
                  REAL_C(2.7255), 1., 1},
    .lmax = 4,
    .nuisance = "{}",
};

static int print_windows(const cmb_options_t* options, const cmb_primordial_t* primordial) {
  const camb_gaussian_window_t counts = {.redshift = .5, .sigma = REAL_C(.15), .bias = 1.5};
  const camb_gaussian_window_t lensing = {.redshift = 1., .sigma = REAL_C(.2)};
  const camb_count_terms_t terms = {
      .redshift_distortion = 1,
      .magnification = 1,
      .count_slope = REAL_C(.2),
  };
  cmb_options_t window_options = *options;
  window_options.lmax = 4;
  return cmb_print_windows(&window_options, primordial, NULL, &(camb_source_window_t){.gaussian = &counts},
                           &(camb_source_window_t){.gaussian = &lensing}, &terms, REAL_C(.001), REAL_C(.002), 5, -1.,
                           0.);
}

static int print_preview(const cmb_options_t* options, const cmb_primordial_t* primordial, size_t index) {
  const cmb_c_projection_t previews[] = {
      {.k_min = REAL_C(.001), .k_max = REAL_C(.002), .k_count = 5, .lens_lmax = 10, .w0 = -1.},
      {.k_min = REAL_C(.001), .k_max = REAL_C(.002), .k_count = 5, .lens_lmax = 10, .w0 = -1., .tensors = 1},
      {.k_min = REAL_C(.001),
       .k_max = REAL_C(.15),
       .k_count = 5,
       .lens_lmax = 10,
       .w0 = -REAL_C(1.2),
       .wa = REAL_C(.4),
       .halofit = CAMB_HALOFIT_TAKAHASHI},
  };
  cmb_options_t preview = *options;
  preview.lmax = 4;
  preview.print_points = 1;
  preview.c_projection = previews + index;
  return cmb_print_c_scalar(&preview, primordial);
}

/* The public projector borrows immutable settings. An INI band can
 * resolve to a smaller endpoint, while a fixed band has exactly lmax+1
 * rows. A failed capacity check must leave every buffer untouched. */
static int scalar_band(void) {
  enum { last = 4, count = last + 1, remap_limit = 10, sampled_limit = 300 };
  const real_t sentinel = -1.;
  const cmb_c_projection_t projection = {
      .k_min = REAL_C(.001), .k_max = REAL_C(.002), .k_count = 5, .lens_lmax = remap_limit, .w0 = -1.};
  cmb_options_t request = options;
  request.c_projection = &projection;
  request.lmax = last;
  cmb_point_t lqc[count + 1] = {0}, gr[count + 1] = {0}, fixed[count], reference[count];
  camb_lensing_cross_t cross[count + 1] = {0};
  camb_gradient_pair_t gradients[count + 1] = {0};
  cmb_scalar_band_t band = {.lqc = lqc, .gr = gr, .cross = cross, .gradients = gradients, .capacity = count - 1};
  gradients[last].lqc.value[CAMB_T_GRAD_T] = gradients[count].gr.value[CAMB_PP_PERP] = sentinel;
  lqc[last].tt = lqc[count].tt = gr[count].ee = cross[count].gr_phi_e = sentinel;
  if (cmb_scalar_capacity(NULL) || cmb_scalar_capacity(&request) != count ||
      !cmb_project_c_scalar_band(&request, &table, &band) || lqc[last].tt != sentinel ||
      gradients[last].lqc.value[CAMB_T_GRAD_T] != sentinel || !cmb_project_c_scalar(NULL, &table, fixed, reference))
    return 1;
  band.capacity = count;
  if (cmb_project_c_scalar_band(&request, &table, &band) || band.lmax != last || request.lmax != last ||
      !(lqc[last].tt > 0.) || !(gr[last].ee > 0.) || !cross[last].gr_phi_e || !cross[last].lqc_phi_t ||
      lqc[count].tt != sentinel || gr[count].ee != sentinel || cross[count].gr_phi_e != sentinel ||
      gradients[count].gr.value[CAMB_PP_PERP] != sentinel || !(gradients[last].lqc.value[CAMB_T_GRAD_T] > 0.) ||
      !(gradients[last].gr.value[CAMB_E_GRAD_E] > 0.) || gradients[0].lqc.value[CAMB_T_GRAD_T] ||
      gradients[1].gr.value[CAMB_T_GRAD_E] || cmb_project_c_scalar(&request, &table, fixed, reference) ||
      memcmp(fixed + 2, lqc + 2, (count - 2) * sizeof *lqc) || memcmp(reference + 2, gr + 2, (count - 2) * sizeof *gr))
    return 1;
  cmb_c_projection_t sampled = {.use_sampled_limit = 1, .lens_lmax = sampled_limit, .camb_max_k_eta = 1200., .w0 = -1.};
  request.c_projection = &sampled;
  if (cmb_scalar_capacity(&request) != sampled_limit - CAMB_LENS_CONVOLUTION_MARGIN + 1 ||
      !cmb_project_c_scalar_band(&request, &table, &band))
    return 1;
  sampled.lensing_method = CAMB_LENS_FLAT_SKY;
  if (cmb_scalar_capacity(&request) != sampled_limit - CAMB_LENS_ALTERNATE_MARGIN + 1) return 1;
  sampled.lens_template = 1;
  if (cmb_scalar_capacity(&request)) return 1;
  sampled.lens_template = 0;
  sampled.lensing_method = (camb_lensing_method_t)99;
  return cmb_scalar_capacity(&request) != 0;
}

static int windows(void) { return print_windows(&options, &table); }

static int preview_scalar(void) { return print_preview(&options, &table, scalar_case); }

static int preview_tensors(void) { return print_preview(&options, &table, tensor_case); }

static int preview_halofit(void) { return print_preview(&options, &table, nonlinear_case); }

int main(int argc, char** argv) {
  const test_case_t cases[] = {
      TEST_CASE(windows),         TEST_CASE(scalar_band),     TEST_CASE(preview_scalar),
      TEST_CASE(preview_tensors), TEST_CASE(preview_halofit),
  };
  const real_t k_min = REAL_C(1.e-7), k_max = 100., feature_scale = REAL_C(.003);
  const real_t tensor_ratio = REAL_C(.01), suppression = REAL_C(.03);
  const real_t pivot = PLANCK_PIVOT_MPC;
  const real_t amplitude = PLANCK_SCALAR_AMPLITUDE;
  const real_t tilt = PLANCK_SCALAR_INDEX - 1.;
  cmb_primordial_point_t* points = calloc(sample_count, sizeof *points);
  if (!points) return 1;
  for (size_t i = 0; i < sample_count; ++i) {
    real_t k = k_min * real_pow(k_max / k_min, (real_t)i / (sample_count - 1));
    real_t scalar = amplitude * real_pow(k / pivot, tilt);
    real_t tensor = tensor_ratio * scalar;
    real_t scaled = k / feature_scale;
    points[i] =
        (cmb_primordial_point_t){k, scalar * (1. - suppression * real_exp(-scaled * scaled)), tensor, scalar, tensor};
  }
  table = (cmb_primordial_t){sample_count, points};
  int result = run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
  cmb_primordial_release(&table);
  return result;
}
