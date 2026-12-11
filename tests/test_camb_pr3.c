#include <cmb/cmb.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <planck/planck_clik.h>
#include <planck/planck_lensing.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum {
  model_count = 2,
  variant_count = CMB_PLIK_LITE_TT - CMB_PLIK_TT + 1,
};
enum {
  field_tt,
  field_ee,
  field_bb,
  field_te,
  field_pp,
  field_tp,
  field_ep,
  reference_width,
  saved_width = field_pp + 1,
  column_count = model_count * reference_width + saved_width,
  header_capacity = 512
};
static const real_t score_tolerance = REAL_C(1e-6);

/* The CAMB text tables store D_l and [l(l+1)]^2 C_l^phiphi / (2 pi).
 * Pass the resulting raw C_l through exactly the same four likelihoods
 * as a CLI prediction, independently of perturbation evolution. */
static int read_reference(FILE* fp, cmb_point_t* linear, cmb_point_t* mead) {
  char header[header_capacity];
  if (!fgets(header, sizeof header, fp)) return 1;
  for (int ell = 2; ell <= CMB_HIGH_MIN_ELL; ++ell) {
    int index;
    real_t values[column_count];
    if (fscanf(fp, "%d", &index) != 1 || index != ell) return 1;
    for (size_t i = 0; i < column_count; ++i)
      if (real_read(fp, values + i) || !real_isfinite(values[i])) return 1;
    real_t ll = ell * (ell + REAL_C(1.)), f = equation_dl_to_cl(ell);
    for (int model = 0; model < model_count; ++model) {
      real_t* v = values + model * reference_width;
      cmb_point_t* rows = model ? mead : linear;
      rows[ell] =
          (cmb_point_t){v[field_tt] * f, v[field_ee] * f, v[field_bb] * f, v[field_te] * f, v[field_pp] * f / ll};
    }
  }
  return 0;
}

/* One packed call should agree digit for digit with the separate raw-array
 * route. Exercise the same handle repeatedly and check a failed call cannot
 * change the cached defaults or the caller's previous score. */
static int packed_products(const cmb_options_t* options, const cmb_point_t* spectra, size_t count,
                           const cmb_planck_loglike_t* reference) {
  planck_clik_t* handle = planck_clik_open(options);
  const planck_clik_layout_t* layout = planck_clik_info(handle);
  enum {
    lens_count = PLANCK_PR3_LENSING_LMAX + 1,
    primary_count = CMB_HIGH_MIN_ELL + 1,
    primary_fields = 3,
    length = lens_count + primary_fields * primary_count + PLANCK_PLIK_NUISANCE_COUNT
  };
  real_t* vector = malloc(length * sizeof *vector);
  cmb_planck_loglike_t packed = {0};
  int failed = 1;
  if (!layout || !vector || layout->vector_size != length || layout->offset[PLANCK_CLIK_PP] ||
      layout->offset[PLANCK_CLIK_TT] != lens_count || layout->offset[PLANCK_CLIK_EE] != lens_count + primary_count ||
      layout->offset[PLANCK_CLIK_TE] != lens_count + 2 * primary_count || layout->lmax[PLANCK_CLIK_BB] != -1 ||
      layout->lmax[PLANCK_CLIK_TB] != -1 || layout->lmax[PLANCK_CLIK_EB] != -1 ||
      strcmp(layout->names[layout->nuisance_count - 1], "A_planck") ||
      !planck_clik_pack(handle, spectra, count - 1, vector, length) ||
      !planck_clik_pack(handle, spectra, count, vector, length - 1) ||
      planck_clik_pack(handle, spectra, count, vector, length) ||
      planck_clik_compute(handle, vector, length, &packed) || packed.commander != reference->commander ||
      packed.simall != reference->simall || packed.lensing != reference->lensing || packed.plik != reference->plik ||
      packed.total != reference->total)
    goto done;
  real_t initial = vector[length - 1];
  vector[length - 1] = NAN;
  if (!planck_clik_compute(handle, vector, length, &packed) || packed.total != reference->total) goto done;
  vector[length - 1] = initial * REAL_C(1.01);
  if (!planck_clik_compute(handle, vector, length - 1, &packed) ||
      planck_clik_compute(handle, vector, length, &packed) || packed.lensing == reference->lensing ||
      packed.plik == reference->plik || !real_isfinite(packed.total) ||
      planck_clik_defaults(handle)[layout->nuisance_count - 1] != initial ||
      planck_clik_score(handle, spectra, count, &packed) || packed.total != reference->total)
    goto done;
  failed = 0;
done:
  free(vector);
  planck_clik_close(handle);
  return failed;
}

static int selected_products(cmb_options_t options, const cmb_point_t* linear, const cmb_point_t* mead, size_t count) {
  cmb_planck_loglike_t scores[model_count] = {0};
  /* Full-score regression on the CAMB columns with A_planck fixed to 1.
   * test_planck_low separately checks each product's release vector. */
  const real_t expected[variant_count][model_count] = {{-REAL_C(790.920125090), -REAL_C(789.987641682)},
                                                       {-REAL_C(703.129286681), -REAL_C(701.938620624)},
                                                       {-REAL_C(514.322816777), -REAL_C(513.236918103)}};
  options.planck_low = CMB_LOW_TT_EEBB;
  options.planck_lensing = CMB_LENSING_MARGINAL;
  options.a_planck_set = 1;
  options.a_planck = 1.;
  for (int i = CMB_PLIK_TT; i <= CMB_PLIK_LITE_TT; ++i) {
    options.planck_plik = i;
    if (cmb_planck_evaluate(&options, linear, mead, count, scores)) return 1;
    for (int j = 0; j < model_count; ++j) {
      cmb_planck_loglike_t s = scores[j];
      printf(
          "PR3 variant %d, model %d: Commander %s SimAll %s "
          "lensing %s Plik %s total %s\n",
          i, j, REAL_TEXT(s.commander), REAL_TEXT(s.simall), REAL_TEXT(s.lensing), REAL_TEXT(s.plik),
          REAL_TEXT(s.total));
      if (!(real_fabs(s.total - expected[i - CMB_PLIK_TT][j]) < score_tolerance) || !(s.plik < 0.) ||
          !(s.lensing < 0.) || !(s.simall < 0.) || !(s.commander < 0.))
        return 1;
    }
  }
  options.planck_plik = CMB_PLIK_TT;
  options.nuisance = "{\"calib_100P\":1}";
  if (!cmb_planck_evaluate(&options, linear, mead, count, scores)) return 1;
  options.nuisance = NULL;
  options.planck_plik = CMB_PLIK_LITE_TT + 1;
  return !cmb_planck_evaluate(&options, linear, mead, count, scores);
}

int main(int argc, char** argv) {
  enum { count = CMB_HIGH_MIN_ELL + 1 };
  static cmb_point_t linear[count], mead[count];
  if (argc != 3) return 2;
  FILE* fp = fopen(argv[1], "r");
  if (!fp) return 1;
  int failed = read_reference(fp, linear, mead);
  fclose(fp);
  if (failed) return 1;
  cmb_options_t options = {.lmax = count - 1,
                           .planck_root = argv[2],
                           .planck_low = CMB_LOW_TT_EE,
                           .planck_lensing = CMB_LENSING_FULL,
                           .planck_plik = CMB_PLIK_TTTEEE};
  const real_t first_sentinel = 3., second_sentinel = 4.;
  cmb_planck_loglike_t scores[model_count] = {{.total = first_sentinel}, {.total = second_sentinel}};
  if (!cmb_planck_evaluate(&options, linear, mead, count - 1, scores) || scores[0].total != first_sentinel ||
      scores[1].total != second_sentinel || cmb_planck_evaluate(&options, linear, mead, count, scores))
    return 1;
  /* Regression scores from the pre-refactor native evaluator on the
   * separately generated CAMB 1.6.6 linear and HMcode 2020 spectra. */
  const cmb_planck_loglike_t expected[] = {{-REAL_C(11.7256723622), -REAL_C(198.009361428), -REAL_C(4.34669945806),
                                            -REAL_C(1173.32235133), -REAL_C(1387.40408458)},
                                           {-REAL_C(11.7257945614), -REAL_C(198.009361428), -REAL_C(4.40803146569),
                                            -REAL_C(1172.44348340), -REAL_C(1386.58667085)}};
  for (int i = 0; i < model_count; ++i) {
    const cmb_planck_loglike_t s = scores[i], r = expected[i];
    printf(
        "CAMB model %d: Commander %s SimAll %s lensing %s Plik "
        "%s total %s\n",
        i, REAL_TEXT(s.commander), REAL_TEXT(s.simall), REAL_TEXT(s.lensing), REAL_TEXT(s.plik), REAL_TEXT(s.total));
    if (!(real_fabs(s.commander - r.commander) < score_tolerance && real_fabs(s.simall - r.simall) < score_tolerance &&
          real_fabs(s.lensing - r.lensing) < score_tolerance && real_fabs(s.plik - r.plik) < score_tolerance &&
          real_fabs(s.total - r.total) < score_tolerance))
      return 1;
  }
  return packed_products(&options, linear, count, &scores[0]) || selected_products(options, linear, mead, count);
}
