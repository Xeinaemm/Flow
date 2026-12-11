#include <camb/camb_ini.h>
#include <cmb/cmb_ini.h>
#include <equations.h>
#include <helpers/test_cases.h>
#include <stdio.h>
#include <string.h>

/* Tests write only the named inputs in the dedicated CMake scratch folder.
 * Separate cases can run concurrently. */
static int fixture(const char* path, const char* content) {
  FILE* stream = fopen(path, "wb");
  if (!stream) return 1;
  int failed = fputs(content, stream) < 0;
  return fclose(stream) || failed;
}

static int syntax(void) {
  const char* main_file = CAMB_INI_TMP "/syntax.ini";
  const char* defaults = CAMB_INI_TMP "/fallback.ini";
  const char* included = CAMB_INI_TMP "/parent.ini";
  const real_t precise = REAL_C(.12345678901234567890123456789012);
  if (fixture(defaults, "X = -1\nY = 3\nEnabled = .TrUe.\n") ||
      fixture(included, "y = 4\nquantity = 1.2345678901234567890123456789012D-1\n") ||
      fixture(main_file,
              "\xef\xbb\xbf"
              "DEFAULT(fallback.ini)\r\nINCLUDE(parent.ini)\r\n"
              " x = 2 ! local definition\r\n# Comment\r\n"
              "set = 1e-2, 2.5D+0  -3\r\n"
              "name = 'file #1; test'  # trailing comment\r\nEND\nbad"))
    return 1;
  camb_ini_t* ini = camb_ini_open(main_file, stderr);
  real_t values[3];
  int failed = !ini || camb_ini_integer(ini, "X", 0) != 2 || camb_ini_integer(ini, "y", 0) != 4 ||
               !camb_ini_logical(ini, "enabled", 0) || camb_ini_real(ini, "quantity", 0.) != precise ||
               strcmp(camb_ini_text(ini, "name", ""), "file #1; test") || camb_ini_array(ini, "set", values, 3) ||
               values[0] != REAL_C(.01) || values[1] != 2.5 || values[2] != -3. || camb_ini_check_used(ini);
  camb_ini_close(ini);
  return failed;
}

static int malformed(void) {
  const char* file = CAMB_INI_TMP "/malformed.ini";
  static const char* const invalid[] = {"broken", "value = 'unclosed",      "x = 1\nX = 2",
                                        "= 3",    "INCLUDE(malformed.ini)", "DEFAULT(no-such-file.ini)"};
  for (size_t j = 0; j < sizeof invalid / sizeof *invalid; ++j) {
    if (fixture(file, invalid[j])) return 1;
    camb_ini_t* ini = camb_ini_open(file, NULL);
    if (ini) {
      camb_ini_close(ini);
      return 1;
    }
  }
  static const char* const invalid_values[] = {"x=1,,2", "x=1e2-3", "x=2 3 4", "x=2,NaN", "x=2 1d9999", "x=2,3,"};
  for (size_t j = 0; j < sizeof invalid_values / sizeof *invalid_values; ++j) {
    if (fixture(file, invalid_values[j])) return 1;
    real_t output[2] = {-1., -1.};
    camb_ini_t* ini = camb_ini_open(file, NULL);
    int failed =
        !ini || !camb_ini_array(ini, "x", output, 2) || camb_ini_ok(ini) || output[0] != -1. || output[1] != -1.;
    camb_ini_close(ini);
    if (failed) return 1;
  }
  return 0;
}

static int scalar_profile(void) {
  const real_t physical_density = REAL_C(.00064486657);
  const int input_limit = 3000, lensed_limit = 2876;
  const real_t maximum_phase = 18000.;
  cmb_ini_t* m = cmb_ini_read(CAMB_INI_ROOT "/camb.ini", stderr);
  if (!m) return 1;
  const cmb_options_t* o = &m->options;
  const cmb_cosmology_t* c = &o->cosmology;
  const cmb_c_projection_t* p = o->c_projection;
  int failed = !m->scalars || m->vectors || m->tensors || !p || o->lmax != lensed_limit ||
               p->lens_lmax != input_limit || p->camb_max_k_eta != maximum_phase ||
               p->limber_phi_lmin != equation_cmb_limber_start(c->accuracy) || p->halofit != CAMB_HALOFIT_MEAD2020 ||
               p->lensing_method != CAMB_LENS_CURVED_SKY || !p->lens_template || p->omit_cl_template ||
               !p->lensing_amplitude_set || p->lensing_amplitude != 1. || p->power_law != &m->primordial ||
               c->dark_energy != &m->dark || c->recfast != &m->recfast || c->neutrino_partition != &m->partition ||
               c->neutrino_hierarchy != CAMB_NU_EXPLICIT || m->density.omega_nu != physical_density ||
               m->partition.count != 1 || c->hubble != REAL_C(67.4) || c->omega_b != REAL_C(.0224) ||
               c->tau != REAL_C(.054) || m->primordial.scalar_index != REAL_C(.965) ||
               m->primordial.scalar_amplitude != REAL_C(2.1e-9);
  cmb_ini_free(m);
  return failed;
}

static int lensing_profiles(void) {
  enum { source_limit = 800, output_limit = 550 };
  const struct {
    const char* path;
    camb_lensing_method_t method;
    int accurate_bb;
  } profiles[] = {{CAMB_INI_ROOT "/camb_scalar_flatsky.ini", CAMB_LENS_FLAT_SKY, 0},
                  {CAMB_INI_ROOT "/camb_scalar_flatsky_bb.ini", CAMB_LENS_FLAT_SKY, 1},
                  {CAMB_INI_ROOT "/camb_scalar_harmonic.ini", CAMB_LENS_HARMONIC, 0}};
  for (size_t j = 0; j < sizeof profiles / sizeof *profiles; ++j) {
    cmb_ini_t* m = cmb_ini_read(profiles[j].path, stderr);
    if (!m) return 1;
    const cmb_c_projection_t* p = &m->projection;
    int failed = !m->scalars || m->options.lmax != output_limit || p->lens_lmax != source_limit ||
                 p->lensing_method != profiles[j].method || p->lens_template || !p->use_sampled_limit ||
                 p->accurate_bb != profiles[j].accurate_bb || cmb_scalar_capacity(&m->options) != output_limit + 1;
    cmb_ini_free(m);
    if (failed) return 1;
  }
  const char* path = CAMB_INI_TMP "/lensing.ini";
  const char* const invalid[] = {"DEFAULT(" CAMB_INI_ROOT "/camb.ini)\nlensing_method=0\n",
                                 "DEFAULT(" CAMB_INI_ROOT "/camb.ini)\nlensing_method=99\n",
                                 "DEFAULT(" CAMB_INI_ROOT "/camb_scalar_flatsky.ini)\nl_max_scalar=251\n"};
  for (size_t j = 0; j < sizeof invalid / sizeof *invalid; ++j) {
    if (fixture(path, invalid[j])) return 1;
    cmb_ini_t* m = cmb_ini_read(path, NULL);
    if (m) {
      cmb_ini_free(m);
      return 1;
    }
  }
  return 0;
}

static int bispectrum_profile(void) {
  enum { last = 50, deltas = 3 };
  cmb_ini_t* model = cmb_ini_read(CAMB_INI_ROOT "/camb_bispectrum.ini", stderr);
  if (!model) return 1;
  const camb_bispectrum_options_t* b = &model->projection.bispectrum;
  int failed = !b->lensing || b->fields != 2 || !b->parity_odd || b->base != 2 || b->ndelta != deltas || b->delta[0] ||
               b->delta[1] != 1 || b->delta[2] != 2 || b->full || b->sparse || model->options.lmax != last ||
               model->projection.primary_only || model->projection.sample_boost != CAMB_GRID_FULL_ELL_BOOST;
  cmb_ini_free(model);
  if (failed) return 1;
  model = cmb_ini_read(CAMB_INI_ROOT "/camb_local.ini", stderr);
  if (!model) return 1;
  b = &model->projection.bispectrum;
  failed = !b->primordial || b->lensing || b->parity_odd || b->fields != 2 || !b->full || b->export_alpha_beta ||
           model->options.lmax != 12 || !model->projection.primary_only || model->projection.limber_phi_lmin ||
           model->projection.lens_template || model->projection.lensing_amplitude != 0.;
  cmb_ini_free(model);
  if (failed) return 1;
  const char* path = CAMB_INI_TMP "/bispectrum.ini";
  const char* const invalid[] = {"do_lensing=F",           "get_scalar_cls=F",           "bispectrum_nfields=0",
                                 "bispectrum_nfields=3",   "bispectrum_slice_base_L=51", "bispectrum_ndelta=6",
                                 "bispectrum_delta(1)=-1", "bispectrum_delta(2)=0",      "bispectrum_delta(3)=4",
                                 "do_parity_odd=F",        "bispectrum_do_fisher=T"};
  for (size_t i = 0; i < sizeof invalid / sizeof *invalid; ++i) {
    char config[sizeof CAMB_INI_ROOT + 128];
    snprintf(config, sizeof config, "DEFAULT(" CAMB_INI_ROOT "/camb_bispectrum.ini)\n%s\n", invalid[i]);
    if (fixture(path, config)) return 1;
    model = cmb_ini_read(path, NULL);
    if (model) {
      cmb_ini_free(model);
      return 1;
    }
  }
  if (fixture(path, "DEFAULT(" CAMB_INI_ROOT "/camb_scalar_flatsky.ini)\n"
                    "do_lensing_bispectrum=T\nbispectrum_nfields=1\nbispectrum_do_fisher=F\n"
                    "bispectrum_full_output_file=unused\nbispectrum_full_output_sparse=T\n"))
    return 1;
  model = cmb_ini_read(path, stderr);
  if (!model) return 1;
  b = &model->projection.bispectrum;
  failed = !b->lensing || b->fields != 1 || !b->full || !b->sparse || b->base || b->ndelta ||
           model->projection.sample_boost != CAMB_GRID_FULL_ELL_BOOST;
  cmb_ini_free(model);
  return failed;
}

static int spin_profiles(void) {
  const int last = 600;
  const real_t tensor_phase = 1200., vector_phase = 2000.;
  const char* const paths[] = {CAMB_INI_ROOT "/camb_tensor.ini", CAMB_INI_ROOT "/camb_vector.ini",
                               CAMB_INI_ROOT "/camb_magnetic.ini"};
  enum { tensor, regular, magnetic };
  for (int j = tensor; j <= magnetic; ++j) {
    cmb_ini_t* m = cmb_ini_read(paths[j], stderr);
    if (!m) return 1;
    int failed =
        m->scalars || m->tensors != (j == tensor) || m->vectors != (j != tensor) || m->options.lmax != last ||
        m->projection.camb_max_k_eta != (j == tensor ? tensor_phase : vector_phase) || m->projection.lens_lmax ||
        m->projection.spin_lmax != last || m->projection.halofit || m->projection.lensing_amplitude_set ||
        m->primordial.tensor_amplitude != (j == tensor ? REAL_C(1.05e-10) : 0.) || m->vector_shear != (j == regular) ||
        m->magnetic_stress != -(j == magnetic) || m->partition.count != (unsigned)(j == tensor);
    cmb_ini_free(m);
    if (failed) return 1;
  }
  return 0;
}

/** Check matter-only and joint spectra profiles and reject malformed transfer grids.
 * @return Zero when the transfer options match the expected settings.
 */
static int transfer_profile(void) {
  const real_t epochs[] = {10., 4., 2., 1., 0.};
  enum { count = sizeof epochs / sizeof *epochs, density = 20 };
  const real_t limit = 4.;
  cmb_ini_t* m = cmb_ini_read(CAMB_INI_ROOT "/camb_matter.ini", stderr);
  if (!m) return 1;
  const camb_transfer_request_t* r = m->projection.transfer;
  int failed = m->scalars || m->tensors || m->vectors || m->options.lmax || m->projection.camb_max_k_eta ||
               !m->projection.high_precision_transfer || r != &m->transfer || !r->accurate_massive || r->halofit ||
               r->k_max_h_mpc != limit || r->per_log != density || r->count != count ||
               r->field != CAMB_TRANSFER_TOTAL || r->interpolate || memcmp(r->redshift, epochs, sizeof epochs);
  cmb_ini_free(m);
  if (failed) return 1;
  const char* path = CAMB_INI_TMP "/transfer_options.ini";
  const char* const invalid[] = {"transfer_redshift(2)=11",    "transfer_kmax=0",          "transfer_num_redshifts=0",
                                 "transfer_num_redshifts=257", "transfer_k_per_logint=-2", "transfer_redshift(5)=-1",
                                 "transfer_power_var=1",       "transfer_power_var=16"};
  for (int field = CAMB_TRANSFER_PSI_N; field <= CAMB_TRANSFER_PHI_N; ++field) {
    enum { capacity = 4096 };
    char profile[capacity];
    int n =
        snprintf(profile, sizeof profile, "DEFAULT(" CAMB_INI_ROOT "/camb_matter.ini)\ntransfer_power_var=%d\n", field);
    if (n < 0 || (size_t)n >= sizeof profile || fixture(path, profile)) return 1;
    m = cmb_ini_read(path, stderr);
    if (!m) return 1;
    failed = m->transfer.field != (camb_transfer_field_t)field;
    cmb_ini_free(m);
    if (failed) return 1;
  }
  for (size_t j = 0; j < sizeof invalid / sizeof *invalid; ++j) {
    enum { capacity = 4096 };
    char profile[capacity];
    int n = snprintf(profile, sizeof profile, "DEFAULT(" CAMB_INI_ROOT "/camb_matter.ini)\n%s\n", invalid[j]);
    if (n < 0 || (size_t)n >= sizeof profile || fixture(path, profile)) return 1;
    m = cmb_ini_read(path, NULL);
    if (m) {
      cmb_ini_free(m);
      return 1;
    }
  }
  if (fixture(path, "DEFAULT(" CAMB_INI_ROOT "/camb.ini)\n"
                    "get_transfer=T\ntransfer_kmax=1\ndo_nonlinear=3\n"))
    return 1;
  m = cmb_ini_read(path, stderr);
  if (!m) return 1;
  failed = !m->scalars || !m->projection.transfer || !m->transfer.interpolate ||
           m->projection.halofit != CAMB_HALOFIT_MEAD2020 || m->transfer.halofit != CAMB_HALOFIT_MEAD2020;
  cmb_ini_free(m);
  return failed;
}

/** Check sharp and transfer-only line profiles and unsupported combinations.
 * @return Zero when the line flags and output selection match the INI.
 */
static int line_profile(void) {
  const char* path = CAMB_INI_TMP "/line_options.ini";
  const char* const base = "DEFAULT(" CAMB_INI_ROOT "/camb_21cm_transfer.ini)\n";
  const char* const cases[] = {"transfer_cl_filename(1)=ignored.dat\nevolve_delta_ts=T\ntransfer_power_var=6",
                               "transfer_21cm_cl=F\nuse_mK=F",
                               "Do21cm=F",
                               "get_transfer=F\nget_scalar_cls=T",
                               "do_nonlinear=1",
                               "do_nonlinear=2",
                               "do_nonlinear=3"};
  enum { sharp, transfers, first_invalid, capacity = 4096 };
  for (size_t i = 0; i < sizeof cases / sizeof *cases; ++i) {
    char text[capacity];
    int length = snprintf(text, sizeof text, "%s%s\n", base, cases[i]);
    if (length < 0 || (size_t)length >= sizeof text || fixture(path, text)) return 1;
    cmb_ini_t* model = cmb_ini_read(path, i < first_invalid ? stderr : NULL);
    if (!model) {
      if (i < first_invalid) return 1;
      continue;
    }
    const cmb_cosmology_t* c = &model->options.cosmology;
    int failed = i >= first_invalid || !c->do_21cm || !model->projection.transfer || model->projection.windows ||
                 model->transfer.line_spectra != (i == sharp) || c->evolve_delta_ts != (i == sharp) ||
                 !!(c->line_terms & CAMB_21CM_EVOLVE_SPIN) != (i == sharp) ||
                 !!(c->line_terms & CAMB_21CM_FRACTIONAL_POWER) != (i == transfers) ||
                 (i == sharp && model->transfer.field != CAMB_TRANSFER_MASSIVE);
    cmb_ini_free(model);
    if (failed) return 1;
  }
  return 0;
}

static int window_profile(void) {
  cmb_ini_t* m = cmb_ini_read(CAMB_INI_ROOT "/camb_windows.ini", stderr);
  if (!m) return 1;
  const camb_window_options_t* windows = &m->windows;
  const camb_redshift_window_t *counts = m->selections, *lens = counts + 1;
  int failed =
      !m->scalars || m->projection.windows != windows || windows->items != m->selections || windows->count != 2 ||
      windows->limber || m->projection.primary_only || !windows->omit_remapping ||
      m->projection.lensing_amplitude != 1. || m->projection.lens_lmax != 20 || counts->kind != CAMB_WINDOW_COUNTS ||
      counts->selection.redshift != REAL_C(.8) || counts->selection.sigma != REAL_C(.08) ||
      counts->selection.bias != REAL_C(1.2) || counts->count_slope != REAL_C(.18) || !windows->counts.magnification ||
      !windows->counts.redshift_distortion || windows->counts.omit_density || !windows->counts.doppler ||
      lens->kind != CAMB_WINDOW_LENSING || lens->selection.redshift != 2. || lens->selection.sigma != REAL_C(.2);
  cmb_ini_free(m);
  if (failed) return 1;
  m = cmb_ini_read(CAMB_INI_ROOT "/camb_windows_limber.ini", stderr);
  if (!m) return 1;
  failed = !m->windows.limber || m->windows.limber_phi_lmin != 10 || m->projection.lens_lmax != 120;
  cmb_ini_free(m);
  if (failed) return 1;
  m = cmb_ini_read(CAMB_INI_ROOT "/camb_windows_21cm.ini", stderr);
  if (!m) return 1;
  failed = !m->options.cosmology.do_21cm || m->windows.count != 2 || !camb_windows_have_21cm(&m->windows) ||
           m->windows.line_terms != CAMB_21CM_VELOCITY_DISTORTION || m->selections[0].kind != CAMB_WINDOW_21CM ||
           m->selections[0].selection.redshift != 39. || m->selections[1].kind != CAMB_WINDOW_21CM ||
           m->selections[1].selection.redshift != 50. ||
           real_fabs(m->selections[0].selection.sigma - REAL_C(.001)) > REAL_EPSILON ||
           m->selections[1].selection.sigma != REAL_C(1.4) / CAMB_21CM_LINE_FREQUENCY_MHZ;
  cmb_ini_free(m);
  if (failed) return 1;
  m = cmb_ini_read(CAMB_INI_ROOT "/camb_windows_21cm_fractional.ini", stderr);
  if (!m) return 1;
  unsigned terms = CAMB_21CM_VELOCITY_DISTORTION | CAMB_21CM_EVOLVE_IONIZATION | CAMB_21CM_EXTRA |
                   CAMB_21CM_PHOTON_DIPOLE | CAMB_21CM_PHOTON_QUADRUPOLE | CAMB_21CM_FRACTIONAL_POWER;
  failed = !m->options.cosmology.evolve_delta_xe || m->windows.line_terms != terms;
  cmb_ini_free(m);
  if (failed) return 1;
  m = cmb_ini_read(CAMB_INI_ROOT "/camb_windows_21cm_reionization.ini", stderr);
  if (!m) return 1;
  failed = !m->options.cosmology.do_21cm || m->windows.count != 1 || !m->projection.full_radiation ||
           m->windows.line_terms != (CAMB_21CM_REIONIZATION_POLARIZATION | CAMB_21CM_VELOCITY_DISTORTION);
  cmb_ini_free(m);
  return failed;
}

static int invalid_windows(void) {
  const char* path = CAMB_INI_TMP "/windows-invalid.ini";
  const char* const invalid[] = {"num_redshiftwindows=-1",
                                 "num_redshiftwindows=65",
                                 "num_redshiftwindows=3",
                                 "redshift_kind(1)=other",
                                 "redshift_kind(2)=21cm",
                                 "redshift_kind(2)=21cm\nredshift_sigma_Mhz(2)=-1",
                                 "redshift_kind(2)=21cm\nredshift_sigma_Mhz(2)=1\nline_reionization=T",
                                 "redshift(1)=0",
                                 "redshift_sigma(2)=-1",
                                 "redshift_bias(1)=NaN",
                                 "redshift_dlog10Ndm(1)=Inf",
                                 "limber_phiphi=-1",
                                 "omk=0.01",
                                 "Kmax_Boost=0",
                                 "get_scalar_cls=F\nget_tensor_cls=T"};
  for (size_t j = 0; j < sizeof invalid / sizeof *invalid; ++j) {
    enum { capacity = 4096 };
    char profile[capacity];
    int n = snprintf(profile, sizeof profile, "DEFAULT(" CAMB_INI_ROOT "/camb_windows.ini)\n%s\n", invalid[j]);
    if (n < 0 || (size_t)n >= sizeof profile || fixture(path, profile)) return 1;
    cmb_ini_t* m = cmb_ini_read(path, NULL);
    if (m) {
      fprintf(stderr, "Accepted invalid window setting %s\n", invalid[j]);
      cmb_ini_free(m);
      return 1;
    }
  }
  return 0;
}

static int overrides(void) {
  const char* path = CAMB_INI_TMP "/variants.ini";
  const struct {
    int index;
    camb_halofit_version_t fit;
  } input[] = {{5, CAMB_HALOFIT_MEAD2016}, {6, CAMB_HALOFIT_VANILLA},  {7, CAMB_HALOFIT_CASARINI},
               {8, CAMB_HALOFIT_MEAD2015}, {9, CAMB_HALOFIT_MEAD2020}, {10, CAMB_HALOFIT_MEAD2020_FEEDBACK}};
  for (size_t i = 0; i < sizeof input / sizeof *input; ++i) {
    enum { profile_capacity = 4096 };
    char profile[profile_capacity];
    int length = snprintf(profile, sizeof profile,
                          "DEFAULT(" CAMB_INI_ROOT
                          "/camb.ini)\n"
                          "halofit_version = %d\ninitial_condition = 0\n"
                          "initial_vector = -1, 0.25, 0, 0, 0\n",
                          input[i].index);
    if (length < 0 || (size_t)length >= sizeof profile || fixture(path, profile)) return 1;
    cmb_ini_t* m = cmb_ini_read(path, stderr);
    if (!m) return 1;
    int failed = m->projection.halofit != input[i].fit || !m->projection.omit_cl_template ||
                 m->options.scalar_initial != &m->initial || m->initial.weights != m->initial_weights ||
                 m->initial_weights[CAMB_CDM_ISOCURVATURE] != .25;
    cmb_ini_free(m);
    if (failed) return 1;
  }
  return 0;
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {TEST_CASE(syntax),           TEST_CASE(malformed),          TEST_CASE(scalar_profile),
                               TEST_CASE(lensing_profiles), TEST_CASE(bispectrum_profile), TEST_CASE(spin_profiles),
                               TEST_CASE(transfer_profile), TEST_CASE(line_profile),       TEST_CASE(window_profile),
                               TEST_CASE(invalid_windows),  TEST_CASE(overrides)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
