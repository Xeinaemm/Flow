/* SHA-256 digests of the files read from the Planck 2018 PR3 baseline
 * archive. Product order follows the native loaders. For full Plik the
 * calibration matrices precede the templates and check_param is last. */
#include <planck/planck_lensing.h>
#include <planck/planck_low.h>
#include <planck/planck_plik.h>
#include <planck/planck_plik_lite.h>
#include <planck/planck_release.h>

/** Commander low-ell TT input file and SHA-256 digest. */
static const planck_input_t commander[] = {
    {PLANCK_COMMANDER "/lkl_0/_external/sigma.fits",
     "d5d3fcf06bffe5b770c62ff7ca8c4d6e57d4b8cb2916e4a39790d80d5933e069"},
};

/** SimAll low-ell EE input file and SHA-256 digest. */
static const planck_input_t simall_ee[] = {
    {PLANCK_SIMALL "/lkl_0/probEE", "56fdac3e9e3705003084292b8483e26cfa4703b0a9968deebc4d21994f981dbe"},
};

/** SimAll low-ell BB input file and SHA-256 digest. */
static const planck_input_t simall_bb[] = {
    {PLANCK_SIMALL_BB "/lkl_0/probBB", "82cc450100b72ccedd302d36baa8579558c3cd8ed55017caa9083b2beb7e1e05"},
};

/** SimAll low-ell joint EE+BB input files and SHA-256 digests. */
static const planck_input_t simall_eebb[] = {
    [SIMALL_EE] = {PLANCK_SIMALL_EEBB "/lkl_0/probEE",
                   "56fdac3e9e3705003084292b8483e26cfa4703b0a9968deebc4d21994f981dbe"},
    [SIMALL_BB] = {PLANCK_SIMALL_EEBB "/lkl_0/probBB",
                   "82cc450100b72ccedd302d36baa8579558c3cd8ed55017caa9083b2beb7e1e05"},
};
_Static_assert(sizeof simall_eebb / sizeof simall_eebb[0] == SIMALL_FILE_COUNT, "Unexpected simall_eebb file count");

/** Full PR3 lensing input files and SHA-256 digests. */
static const planck_input_t lensing[] = {
    [LENS_BINS] = {PLANCK_PR3_LENSING "/bins", "901417c6a19089105aabce2f07751b0d82cc628c34c50d5acae5f8c585a762e2"},
    [LENS_RESPONSE] = {PLANCK_PR3_LENSING "/cors", "eb07515afe07630d66716dc61e710325a37314860c1dd32b1487b829f9fc9957"},
    [LENS_OFFSET] = {PLANCK_PR3_LENSING "/cor0", "d388564a52008b63130cb0618896335c127d7f8d8db1058b5ed76522393fb23a"},
    [LENS_OBSERVED] = {PLANCK_PR3_LENSING "/pp_hat",
                       "bbf6d093e9c4df576ce2249b92561444c224c071bd461faf9b046185618e14a6"},
    [LENS_PRECISION] = {PLANCK_PR3_LENSING "/siginv",
                        "adfe0b9fe8bc2f4dd87bbc671e5fe5de247c0d8db47db532a3d8994a8a263015"},
};
_Static_assert(sizeof lensing / sizeof lensing[0] == LENS_FILE_COUNT, "Unexpected lensing file count");

/** CMB-marginalized PR3 lensing input files and SHA-256 digests. */
static const planck_input_t lensing_marginal[] = {
    [LENS_BINS] = {PLANCK_PR3_LENSING_MARGINAL "/bins",
                   "987f85e3be53cf874c8d99db6855197761ae10293bf861cee244c49ee7a6373a"},
    [LENS_RESPONSE] = {PLANCK_PR3_LENSING_MARGINAL "/cors",
                       "d6a0055d1269cdd0e5bd0938411e36574952109639c8cd4ca9418273b77d41ea"},
    [LENS_OFFSET] = {PLANCK_PR3_LENSING_MARGINAL "/cor0",
                     "f1e50708a486ce1c36ccc9f308f098107817a50b7f3932e34b866268932cb11d"},
    [LENS_OBSERVED] = {PLANCK_PR3_LENSING_MARGINAL "/pp_hat",
                       "43c7b145b8d7daa52d617968ae9d221f17d4a63d76acd79d8954c74f562e07f0"},
    [LENS_PRECISION] = {PLANCK_PR3_LENSING_MARGINAL "/siginv",
                        "38e5e587333f6ae16662340c620c8ee5cca36f399d16a0a5ba1d5c7846c41ed0"},
};
_Static_assert(sizeof lensing_marginal / sizeof lensing_marginal[0] == LENS_FILE_COUNT,
               "Unexpected lensing_marginal file count");

/** Full PR3 Plik TTTEEE input files and SHA-256 digests. */
static const planck_input_t plik[] = {
    [PLIK_BIN_MIN] = {PLANCK_PR3_PLIK "/bin_lmin", "97c0cb892e0dea7a8a1ba01eaeb30c75c1d8014054d4b8520c5c4b04bdafc5ac"},
    [PLIK_BIN_MAX] = {PLANCK_PR3_PLIK "/bin_lmax", "2a0bb2b3ddbe6f0e3e99d4bb6729824936b4f8f3707cdf088e931464c66c43ac"},
    [PLIK_WEIGHTS] = {PLANCK_PR3_PLIK "/bin_ws", "5caf51c5acd23a36f3dc287b180df1be294fe9934a79933e93493c098f70265e"},
    [PLIK_MIXING] = {PLANCK_PR3_PLIK "/A_cmb", "b0d1a04277d34d4566bed74ba7fdbe064cd26ead198cbc988fcf0ca0d6653a86"},
    [PLIK_MASK] = {PLANCK_PR3_PLIK "/criterion_gauss_mask",
                   "499683fd567d223f17ab51a9eb0cb72e4b8c1fa8f27d87ccd26a5cbd869defc7"},
    [PLIK_ORDER] = {PLANCK_PR3_PLIK "/criterion_gauss_ordering",
                    "9c9feefa2d7539942dd75199204d102b374479355792a8d40a33597419ca2e55"},
    [PLIK_OBSERVED] = {PLANCK_PR3_PLIK "/Rq_hat", "3c7a41f472e13243084a93f898736e395507a85065ab830bc2335af0242dd727"},
    [PLIK_PRECISION] = {PLANCK_PR3_PLIK "/criterion_gauss_mat",
                        "0a55f9312da34bc606c17f7f38ffeda09c80ea2054f603c5770aa0390a176dee"},
    [PLIK_CAL_MAPS] = {PLANCK_PR3_PLIK "/component_12/im",
                       "ce6633ebf0cff6f303229c2113e3359c24c88d3544a8808d0f697e7b577a2854"},
    [PLIK_CAL_WEIGHTS] = {PLANCK_PR3_PLIK "/component_12/w",
                          "11c13ddfaa10742188cef60fe0961bf93153f35638c2712c783f439745e79012"},
    [PLIK_CAL_PAIRS] = {PLANCK_PR3_PLIK "/component_12/other",
                        "8bdf981444dfe45814f05b1ff3420b5dc3cec13b4df53f1c31edbda82b5eed14"},
    [PLIK_CIB] = {PLANCK_PR3_PLIK "/component_1/template",
                  "161170a8873c439b8be75ce299c9894ff94f85642ceaa454b3cc93b007dc4a50"},
    [PLIK_CIB_SZ] = {PLANCK_PR3_PLIK "/component_2/template",
                     "d8ee163d496c8a7ce37d728837667808b286abf4250a948df1bc80398d9f200c"},
    [PLIK_THERMAL_SZ] = {PLANCK_PR3_PLIK "/component_3/template",
                         "faf9003b399e4b0d6343e510b086fe9c768ef836320b44fe027fd38b0e1e2986"},
    [PLIK_KINETIC_SZ] = {PLANCK_PR3_PLIK "/component_5/template",
                         "44de34ddc818b6c28b2e884dcc0cd91eb5248f8537545011e6c8c932f07ea8e0"},
    [PLIK_DUST_TT] = {PLANCK_PR3_PLIK "/component_6/template",
                      "927364f3ca941a16947e5d98c6bd975857a53feec47b5e2d2f3a98694780d5ee"},
    [PLIK_LEAKAGE] = {PLANCK_PR3_PLIK "/component_9/template",
                      "2692dbdbba737aedb6cf158c5f1390873a6e0c3300cda2c63f8b15ea591699ab"},
    [PLIK_NOISE_EE] = {PLANCK_PR3_PLIK "/component_10/template",
                       "6d47e6f46c2e2266e791be658d8ce23230bee6ac4d00aa7f3977fed9fc3b2193"},
    [PLIK_SUBPIXEL] = {PLANCK_PR3_PLIK "/component_11/template",
                       "dafc24a13c83aefea94522f0c2782ad05fc6a4e17ab68b0f0817af543dca755a"},
    [PLIK_CHECK] = {PLANCK_PR3_PLIK "/../check_param",
                    "29c2562655fd6838636cf564a300a0da0f555e8831bf8810013fa72b64a09719"},
};
_Static_assert(sizeof plik / sizeof plik[0] == PLIK_FILE_COUNT, "Unexpected plik file count");

/** Full PR3 Plik TT-only input files and SHA-256 digests. */
static const planck_input_t plik_tt[] = {
    [PLIK_BIN_MIN] = {PLANCK_PR3_PLIK_TT "/bin_lmin",
                      "ad5555fd55b7008f30feeb0bd396abe5423b40c0a41f395eb759beed0ef1860c"},
    [PLIK_BIN_MAX] = {PLANCK_PR3_PLIK_TT "/bin_lmax",
                      "7e3b4ecf4935af7cf11ee530771b4a499975501a60419b7de0a2011c601cd23d"},
    [PLIK_WEIGHTS] = {PLANCK_PR3_PLIK_TT "/bin_ws", "c1c77eebf5f85fcef25dc9a8f8c5db89fba3a3fbbe7dcdc510287c4eea6dbd55"},
    [PLIK_MIXING] = {PLANCK_PR3_PLIK_TT "/A_cmb", "bcaa799de05f88f0c7f66698998f6819b2a5938041e1c20bb3701ad4164c9acf"},
    [PLIK_MASK] = {PLANCK_PR3_PLIK_TT "/criterion_gauss_mask",
                   "5dac12b39b4fff006a1a4ebbff5f8cda1c839c5b96c93de81ccd1f6b868b8aab"},
    [PLIK_ORDER] = {PLANCK_PR3_PLIK_TT "/criterion_gauss_ordering",
                    "f360a7b11d4e24ddbcaaab0a8460fc009022b61562b1bc00d7943dec93d6b544"},
    [PLIK_OBSERVED] = {PLANCK_PR3_PLIK_TT "/Rq_hat",
                       "befa4f819c3fcd0fbf8bd638e25cfb35524c43fe99d0ee9fb04b2b37d28642e4"},
    [PLIK_PRECISION] = {PLANCK_PR3_PLIK_TT "/criterion_gauss_mat",
                        "c1e34ba06a6ff7f1e41373c2d83a5521aaf9d6af0b52357f5ea848b8c1a402b4"},
    [PLIK_CAL_MAPS] = {PLANCK_PR3_PLIK_TT "/component_9/im",
                       "d98bb9a45b910c18ff63537b500e909bd9ac340af177b22b9f828a53f79224d6"},
    [PLIK_CAL_WEIGHTS] = {PLANCK_PR3_PLIK_TT "/component_9/w",
                          "cd2c01816df6968a9911db196766cfe2c238a8e74a569e79881c8d6388932eed"},
    [PLIK_CAL_PAIRS] = {PLANCK_PR3_PLIK_TT "/component_9/other",
                        "b54a2fd7da740b0e43b9ac95a4b85ef0b41c84893ab418f37fe5f862664dbfed"},
    [PLIK_CIB] = {PLANCK_PR3_PLIK_TT "/component_1/template",
                  "161170a8873c439b8be75ce299c9894ff94f85642ceaa454b3cc93b007dc4a50"},
    [PLIK_CIB_SZ] = {PLANCK_PR3_PLIK_TT "/component_2/template",
                     "d8ee163d496c8a7ce37d728837667808b286abf4250a948df1bc80398d9f200c"},
    [PLIK_THERMAL_SZ] = {PLANCK_PR3_PLIK_TT "/component_3/template",
                         "faf9003b399e4b0d6343e510b086fe9c768ef836320b44fe027fd38b0e1e2986"},
    [PLIK_KINETIC_SZ] = {PLANCK_PR3_PLIK_TT "/component_5/template",
                         "44de34ddc818b6c28b2e884dcc0cd91eb5248f8537545011e6c8c932f07ea8e0"},
    [PLIK_DUST_TT] = {PLANCK_PR3_PLIK_TT "/component_6/template",
                      "14f55cf48b21862d1f55bcca3054844ea00c7b12e72a12f81d4283f88a692ade"},
    [PLIK_LEAKAGE] = {PLANCK_PR3_PLIK_TT "/component_7/template",
                      "2692dbdbba737aedb6cf158c5f1390873a6e0c3300cda2c63f8b15ea591699ab"},
    [PLIK_TT_SUBPIXEL] = {PLANCK_PR3_PLIK_TT "/component_8/template",
                          "dafc24a13c83aefea94522f0c2782ad05fc6a4e17ab68b0f0817af543dca755a"},
    [PLIK_TT_CHECK] = {PLANCK_PR3_PLIK_TT "/../check_param",
                       "917c713922be5ee6eef990f00ed3ed22f45407ac129e78df3f41b46f461c569e"},
};
_Static_assert(sizeof plik_tt / sizeof plik_tt[0] == PLIK_TT_FILE_COUNT, "Unexpected plik_tt file count");

/** Plik-lite TT-only input files and SHA-256 digests. */
static const planck_input_t lite_tt[] = {
    [LITE_MIN] = {PLANCK_PLIK_LITE_TT "/lkl_0/_external/blmin.dat",
                  "325b351cbf8f694556bb13e98f285344e8d66811bb8eef18bcdcf1626518719d"},
    [LITE_MAX] = {PLANCK_PLIK_LITE_TT "/lkl_0/_external/blmax.dat",
                  "c28ade0fa5270c7e87ba07bdcb68aef8783b132b352bfaa36c04d17694ab4014"},
    [LITE_WEIGHTS] = {PLANCK_PLIK_LITE_TT "/lkl_0/_external/bweight.dat",
                      "8afcbd8bad769e2de96bacd80177e6543f96b2b406e6c2da1fd0d26718c9e415"},
    [LITE_OBSERVED] = {PLANCK_PLIK_LITE_TT "/lkl_0/_external/cl_cmb_plik_v22.dat",
                       "dac0d9d493213e77c940a10a968cf0da3c5730bae60e1356c4cd8bcff96377ff"},
    [LITE_COVARIANCE] = {PLANCK_PLIK_LITE_TT "/lkl_0/_external/c_matrix_plik_v22.dat",
                         "ad90378c50bd67841764179c90ae6711fa4317c649966ab2b0712143b31e0a32"},
};
_Static_assert(sizeof lite_tt / sizeof lite_tt[0] == LITE_FILE_COUNT, "Unexpected lite_tt file count");

/** Plik-lite TTTEEE input files and SHA-256 digests. */
static const planck_input_t lite_ttteee[] = {
    [LITE_MIN] = {PLANCK_PLIK_LITE_TTTEEE "/lkl_0/_external/blmin.dat",
                  "325b351cbf8f694556bb13e98f285344e8d66811bb8eef18bcdcf1626518719d"},
    [LITE_MAX] = {PLANCK_PLIK_LITE_TTTEEE "/lkl_0/_external/blmax.dat",
                  "c28ade0fa5270c7e87ba07bdcb68aef8783b132b352bfaa36c04d17694ab4014"},
    [LITE_WEIGHTS] = {PLANCK_PLIK_LITE_TTTEEE "/lkl_0/_external/bweight.dat",
                      "8afcbd8bad769e2de96bacd80177e6543f96b2b406e6c2da1fd0d26718c9e415"},
    [LITE_OBSERVED] = {PLANCK_PLIK_LITE_TTTEEE "/lkl_0/_external/cl_cmb_plik_v22.dat",
                       "dac0d9d493213e77c940a10a968cf0da3c5730bae60e1356c4cd8bcff96377ff"},
    [LITE_COVARIANCE] = {PLANCK_PLIK_LITE_TTTEEE "/lkl_0/_external/c_matrix_plik_v22.dat",
                         "ad90378c50bd67841764179c90ae6711fa4317c649966ab2b0712143b31e0a32"},
};
_Static_assert(sizeof lite_ttteee / sizeof lite_ttteee[0] == LITE_FILE_COUNT, "Unexpected lite_ttteee file count");

/** Wrap the static array of Planck product inputs with its length.
 * @param list Static array of planck_input_t entries.
 * @return Product descriptor borrowing the input array.
 */
#define PRODUCT(list) ((planck_product_t){list, sizeof list / sizeof list[0]})

int planck_release_select(const cmb_options_t* options, planck_release_t* out) {
  if (!options || !out) return 1;
  planck_release_t result = {.low_label = "", .lensing_label = "", .plik_label = ""};
  switch (options->planck_low) {
    case 0:
      break;
    case CMB_LOW_TT:
      result.commander = PRODUCT(commander);
      result.low_label = "-low-tt";
      break;
    case CMB_LOW_EE:
    case CMB_LOW_TT_EE:
      result.simall = PRODUCT(simall_ee);
      result.low_label = "-low-ee";
      if (options->planck_low == CMB_LOW_TT_EE) {
        result.commander = PRODUCT(commander);
        result.low_label = "-low-tt-ee";
      }
      break;
    case CMB_LOW_BB:
    case CMB_LOW_TT_BB:
      result.simall = PRODUCT(simall_bb);
      result.low_label = "-low-bb";
      if (options->planck_low == CMB_LOW_TT_BB) {
        result.commander = PRODUCT(commander);
        result.low_label = "-low-tt-bb";
      }
      break;
    case CMB_LOW_EEBB:
    case CMB_LOW_TT_EEBB:
      result.simall = PRODUCT(simall_eebb);
      result.low_label = "-low-eebb";
      if (options->planck_low == CMB_LOW_TT_EEBB) {
        result.commander = PRODUCT(commander);
        result.low_label = "-low-tt-eebb";
      }
      break;
    default:
      return 1;
  }
  switch (options->planck_lensing) {
    case 0:
      break;
    case CMB_LENSING_FULL:
      result.lensing = PRODUCT(lensing);
      result.lensing_label = "-lensing";
      break;
    case CMB_LENSING_MARGINAL:
      result.lensing = PRODUCT(lensing_marginal);
      result.lensing_label = "-lensing-marginal";
      break;
    default:
      return 1;
  }
  switch (options->planck_plik) {
    case 0:
      break;
    case CMB_PLIK_TTTEEE:
      result.plik = PRODUCT(plik);
      result.plik_label = "-plik";
      break;
    case CMB_PLIK_TT:
      result.plik = PRODUCT(plik_tt);
      result.plik_label = "-plik-tt";
      break;
    case CMB_PLIK_LITE_TTTEEE:
      result.plik = PRODUCT(lite_ttteee);
      result.plik_label = "-plik-lite-ttteee";
      break;
    case CMB_PLIK_LITE_TT:
      result.plik = PRODUCT(lite_tt);
      result.plik_label = "-plik-lite-tt";
      break;
    default:
      return 1;
  }
  *out = result;
  return 0;
}
