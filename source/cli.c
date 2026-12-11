/* Standalone Flow numerical CLI. */
#ifndef _WIN32
#define _GNU_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <camb/camb_21cm.h>
#include <camb/camb_external_nonlinear.h>
#include <camb/camb_parallel.h>
#include <camb/camb_scalar.h>
#include <camb/camb_source_window.h>
#include <camb/camb_time_evolution.h>
#include <cmb/cmb.h>
#include <cmb/cmb_history.h>
#include <cmb/cmb_ini.h>
#include <constants.h>
#include <ctype.h>
#include <equations.h>
#include <errno.h>
#include <helpers/file.h>
#include <helpers/real_io.h>
#include <helpers/sha256.h>
#include <inttypes.h>
#include <late_background.h>
#include <late_model.h>
#include <limits.h>
#include <planck/planck_lensing.h>
#include <planck/planck_low.h>
#include <planck/planck_plik.h>
#include <planck/planck_release.h>
#include <recombination.h>
#include <saha.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <wchar.h>
#include <windows.h>
#endif

/* A handler may run on any thread. Keep it independent of locks and I/O. */
_Static_assert(ATOMIC_INT_LOCK_FREE == 2, "Interrupt handling needs a lock-free flag");
static atomic_int interrupted = 0;

static int stopped(void) { return atomic_load_explicit(&interrupted, memory_order_relaxed); }

#ifdef _WIN32
static BOOL WINAPI on_console(DWORD event) {
  if (event == CTRL_C_EVENT || event == CTRL_BREAK_EVENT) {
    atomic_store_explicit(&interrupted, 1, memory_order_relaxed);
    return TRUE;
  }
  return FALSE;
}
#else
static void on_signal(int sig) {
  (void)sig;
  atomic_store_explicit(&interrupted, 1, memory_order_relaxed);
}
#endif
static void digest_hex(const unsigned char* b, size_t n, char out[SHA256_HEX_BUFFER]) {
  static const char digits[] = "0123456789abcdef";
  unsigned char h[SHA256_DIGEST_BYTES];
  sha256(b, n, h);
  for (size_t i = 0; i < SHA256_DIGEST_BYTES; ++i) {
    out[2 * i] = digits[h[i] >> 4];
    out[2 * i + 1] = digits[h[i] & 15];
  }
  out[SHA256_HEX_LENGTH] = 0;
}
#ifdef _WIN32
static char* utf8(const wchar_t* w) {
  int n = WideCharToMultiByte(CP_UTF8, WC_ERR_INVALID_CHARS, w, -1, NULL, 0, NULL, NULL);
  if (!n) return NULL;
  char* s = malloc((size_t)n);
  if (s && !WideCharToMultiByte(CP_UTF8, WC_ERR_INVALID_CHARS, w, -1, s, n, NULL, NULL)) {
    free(s);
    s = NULL;
  }
  return s;
}
static char* self_path(void) {
  wchar_t w[WIN32_WIDE_PATH_MAX];
  DWORD n = GetModuleFileNameW(NULL, w, WIN32_WIDE_PATH_MAX);
  return n && n < WIN32_WIDE_PATH_MAX ? utf8(w) : NULL;
}
#else
static char* self_path(void) { return realpath("/proc/self/exe", NULL); }
#endif
/* Return a caller-owned path, or NULL without publishing a partial path. */
static char* join_path_parts(const char* prefix, size_t prefix_len, const char* suffix) {
  size_t suffix_len = strlen(suffix);
  char* path;

  if (prefix_len == SIZE_MAX || suffix_len > SIZE_MAX - prefix_len - 1) return NULL;

  path = malloc(prefix_len + suffix_len + 1);
  if (!path) return NULL;

  memcpy(path, prefix, prefix_len);
  memcpy(path + prefix_len, suffix, suffix_len + 1);
  return path;
}

static char* suffix_path(const char* path, const char* suffix) { return join_path_parts(path, strlen(path), suffix); }

static char* sibling_path(const char* self, const char* name) {
  const char* slash = strrchr(self, '/');
#ifdef _WIN32
  const char* back = strrchr(self, '\\');

  if (back && (!slash || back > slash)) slash = back;
#endif
  if (!slash) return NULL;

  return join_path_parts(self, (size_t)(slash - self) + 1, name);
}

/* Check product bytes against the release manifest. */
static int file_hash(const char* path, char out[SHA256_HEX_BUFFER]) {
  FILE* file = open_input(path);
  unsigned char* bytes = NULL;
  long length;
  int rc = 1;

  if (!file) return 1;

  if (fseek(file, 0, SEEK_END)) goto out_close;
  length = ftell(file);
  size_t hash_file_max_bytes = 268435456; /* 256 MiB. Maximum length of a file read for SHA-256. */
  if (length <= 0 || (size_t)length > hash_file_max_bytes || fseek(file, 0, SEEK_SET)) goto out_close;

  bytes = malloc((size_t)length);
  if (!bytes) goto out_close;
  if (fread(bytes, 1, (size_t)length, file) != (size_t)length || fgetc(file) != EOF || ferror(file)) goto out_free;

  digest_hex(bytes, (size_t)length, out);
  rc = 0;

out_free:
  free(bytes);
out_close:
  fclose(file);
  return rc;
}

/* Parse within [lo, hi] without unsigned overflow. Leave *out unchanged
 * on invalid text or range failure. All callers pass an output pointer. */
static int number(const char* text, unsigned lo, unsigned hi, unsigned* out) {
  unsigned value = 0;

  if (!text || !*text || lo > hi || !out) return 1;

  for (; *text; ++text) {
    unsigned digit;

    if (*text < '0' || *text > '9') return 1;
    digit = (unsigned)(*text - '0');
    if (digit > hi || value > (hi - digit) / 10) return 1;
    value = value * 10 + digit;
  }
  if (value < lo) return 1;

  *out = value;
  return 0;
}

static void usage(void) {
  puts("Flow " PROJECT_VERSION
       "  |  Numerical cosmology in C\n"
       "  flow cmb [--power-law | --primordial-table FILE] [--points]\n"
       "  flow cmb --help\n"
       "  flow late-background --hubble H0 --omega-b B --omega-c C "
       "--temperature T\n"
       "    --neff N --sum-mnu M [--omk OK --w0 W --wa WA] [--points]\n"
       "  flow recombination --hubble H0 --omega-b B --omega-c C --temperature "
       "T\n"
       "    --neff N --sum-mnu M --helium-y Y [--points]\n"
       "  flow saha-equilibrium --temperature T --n-h NH --helium-y Y\n"
       "  flow background-check | build-check | --version");
}

static int late_check_cli(void) {
  real_t err, terr, merr;
  int rc = late_check(&err, &terr, &merr);
  printf(
      "{\"event\":\"late_background_fixture\",\"synthetic\":true,\"max_"
      "analytic_relative_error\":%s,\"max_thermo_"
      "relative_error\":%s,\"max_massive_limit_relative_error\":%s,"
      "\"passed\":%s}\n",
      REAL_TEXT(err), REAL_TEXT(terr), REAL_TEXT(merr), rc ? "false" : "true");
  return rc;
}
static int late_cli(int argc, char** argv) {
  late_cosmology_t c = {0};
  enum { required_background_inputs = 6 };
  const unsigned required = (1u << required_background_inputs) - 1;
  unsigned nodes = data.late_grid.background_nodes, seen = 0;
  real_t amin = data.late_grid.background_start_a, omk = 0., w0 = -1., wa = 0.;
  real_t observer_z = 0., source_z = 0.;
  camb_background_interval_t separation;
  real_t redshift = 0.;
  real_t conformal_time = 0., time_redshift = 0.;
  camb_background_distances_t distances;
  int points = 0;
  const char* names[] = {
      "--hubble", "--omega-b", "--omega-c",    "--temperature", "--neff",     "--sum-mnu",        "--a-min", "--omk",
      "--w0",     "--wa",      "--observer-z", "--source-z",    "--redshift", "--conformal-time", "--nodes"};
  real_t* values[] = {&c.hubble, &c.omega_b, &c.omega_c, &c.temperature, &c.neff,   &c.sum_mnu, &amin,
                      &omk,      &w0,        &wa,        &observer_z,    &source_z, &redshift,  &conformal_time};
  const int node_option = (int)(sizeof names / sizeof names[0]) - 1;
  const unsigned distance_options = (1u << (node_option - 4)) | (1u << (node_option - 3));
  const unsigned redshift_option = 1u << (node_option - 2);
  const unsigned conformal_time_option = 1u << (node_option - 1);
  for (int i = 2; i < argc; ++i) {
    if (!strcmp(argv[i], "--points")) {
      if (points) return 2;
      points = 1;
      continue;
    }
    int j;
    for (j = 0; j <= node_option; ++j)
      if (!strcmp(argv[i], names[j])) break;
    if (j > node_option || i + 1 >= argc || (seen & (1u << j))) return 2;
    seen |= 1u << j;
    if (j == node_option) {
      if (number(argv[++i], 2, LATE_BG_MAX_NODES, &nodes)) return 2;
    } else {
      char* tail;
      errno = 0;
      const char* v = argv[++i];
      real_t x = real_parse(v, &tail);
      if (errno || tail == v || *tail || !real_isfinite(x)) return 2;
      *values[j] = x;
    }
  }
  unsigned distance_selected = seen & distance_options;
  if ((seen & required) != required || !real_isfinite(amin) || amin < data.late_grid.minimum_scale_factor ||
      amin >= 1. || (distance_selected && distance_selected != distance_options)) {
    usage();
    return 2;
  }
  if (distance_selected && camb_background_interval(&c, omk, w0, wa, observer_z, source_z, &separation)) return 2;
  if ((seen & redshift_option) && camb_background_distances(&c, omk, w0, wa, redshift, &distances)) return 2;
  if ((seen & conformal_time_option) &&
      camb_redshift_at_conformal_time(&c, omk, w0, wa, conformal_time, &time_redshift))
    return 2;
  real_t* a = calloc(nodes, sizeof *a);
  late_point_t* p = calloc(nodes, sizeof *p);
  late_summary_t s;
  int rc = 1;
  if (!a || !p) goto end;
  for (unsigned i = 0; i < nodes; ++i) a[i] = real_exp(real_log(amin) * (1. - (real_t)i / (nodes - 1)));
  a[0] = amin;
  a[nodes - 1] = 1.;
  if (camb_late_background_curved(&c, omk, w0, wa, a, nodes, &s, p) || stopped()) {
    fprintf(stderr, "Invalid or unresolved late cosmological background\n");
    goto end;
  }
  printf(
      "{\"event\":\"late_background\",\"model\":\"%s-"
      "single-massive-thermal-neutrino\",\"omk\":%s,\"w0\":%s,\"wa\":%s"
      ",\"hubble\":%s,\"omega_"
      "b\":%s,\"omega_c\":%s,\"temperature\":%s,\"neff\":%s,"
      "\"sum_mnu_ev\":%s,\"omega_gamma\":%s,\"omega_nu_massless\":%s"
      ",\"omega_nu_massive_today\":%s,\"omega_lambda\":%s,"
      "\"eta_today_mpc\":%s,\"age_gyr\":%s,\"nodes\":%u,\"a_min\":%s"
      ",\"physical_recombination\":false,\"transfer_ready\":false}\n",
      omk == 0. && w0 == -1. && wa == 0. ? "flat-lambda"
      : omk == 0.                        ? "flat-cpl"
                                         : "curved-cpl",
      REAL_TEXT(omk), REAL_TEXT(w0), REAL_TEXT(wa), REAL_TEXT(c.hubble), REAL_TEXT(c.omega_b), REAL_TEXT(c.omega_c),
      REAL_TEXT(c.temperature), REAL_TEXT(c.neff), REAL_TEXT(c.sum_mnu), REAL_TEXT(s.omega_gamma),
      REAL_TEXT(s.omega_nu_massless), REAL_TEXT(s.omega_nu_massive_today), REAL_TEXT(s.omega_lambda),
      REAL_TEXT(p[nodes - 1].eta), REAL_TEXT(p[nodes - 1].age_gyr), nodes, REAL_TEXT(amin));
  if (distance_selected)
    printf(
        "{\"event\":\"late_background_distance\",\"observer_z\":%s,"
        "\"source_z\":%s,\"angular_distance_mpc\":%s,"
        "\"conformal_interval_mpc\":%s,\"elapsed_gyr\":%s}\n",
        REAL_TEXT(observer_z), REAL_TEXT(source_z), REAL_TEXT(separation.angular_diameter_mpc),
        REAL_TEXT(separation.conformal_time_mpc), REAL_TEXT(separation.elapsed_gyr));
  if (seen & redshift_option)
    printf(
        "{\"event\":\"late_background_redshift\",\"z\":%s,"
        "\"hubble_km_s_mpc\":%s,\"radial_mpc\":%s,"
        "\"transverse_mpc\":%s,\"angular_distance_mpc\":%s,"
        "\"luminosity_distance_mpc\":%s,\"bao_volume_mpc\":%s,"
        "\"conformal_time_mpc\":%s,\"age_gyr\":%s,"
        "\"sound_horizon_mpc\":%s}\n",
        REAL_TEXT(redshift), REAL_TEXT(distances.hubble_km_s_mpc), REAL_TEXT(distances.radial_mpc),
        REAL_TEXT(distances.transverse_mpc), REAL_TEXT(distances.angular_diameter_mpc),
        REAL_TEXT(distances.luminosity_mpc), REAL_TEXT(distances.bao_volume_mpc),
        REAL_TEXT(distances.conformal_time_mpc), REAL_TEXT(distances.age_gyr), REAL_TEXT(distances.sound_horizon_mpc));
  if (seen & conformal_time_option)
    printf(
        "{\"event\":\"late_background_conformal_time\","
        "\"conformal_time_mpc\":%s,\"z\":%s}\n",
        REAL_TEXT(conformal_time), REAL_TEXT(time_redshift));
  if (points)
    for (unsigned i = 0; i < nodes; ++i) {
      if (stopped()) goto end;
      const late_point_t* r = p + i;
      printf(
          "{\"event\":\"late_background_point\",\"a\":%s,"
          "\"hubble\":%s,\"conformal_hubble_mpc_"
          "inv\":%s,\"eta_mpc\":%s,\"age_gyr\":%s,"
          "\"sound_horizon_mpc\":%s,\"chi_mpc\":%s,"
          "\"angular_distance_mpc\":%s,\"rho_"
          "gamma\":%s,\"rho_b\":%s,\"rho_c\":%s,"
          "\"rho_nu\":%s,\"p_nu\":%s,\"rho_lambda\":"
          "%s,\"sound_speed_over_c\":%s}\n",
          REAL_TEXT(r->a), REAL_TEXT(r->hubble), REAL_TEXT(r->conformal_hubble), REAL_TEXT(r->eta),
          REAL_TEXT(r->age_gyr), REAL_TEXT(r->sound_horizon), REAL_TEXT(r->chi), REAL_TEXT(r->angular_distance),
          REAL_TEXT(r->rho_gamma), REAL_TEXT(r->rho_b), REAL_TEXT(r->rho_c), REAL_TEXT(r->rho_nu), REAL_TEXT(r->p_nu),
          REAL_TEXT(r->rho_lambda), REAL_TEXT(r->sound_speed_over_c));
    }
  printf("{\"event\":\"late_background_end\",\"passed\":true}\n");
  rc = fflush(stdout) || ferror(stdout) ? 1 : 0;
end:
  free(a);
  free(p);
  return rc;
}

static int recombination_cli(int argc, char** argv) {
  late_cosmology_t c = {0};
  real_t y = 0., amin = data.cmb_history.initial_recombination_a, omk = 0., w0 = -1., wa = 0.,
         rtol = data.recombination.default_rtol;
  enum { required_recombination_inputs = 7 };
  const unsigned required = (1u << required_recombination_inputs) - 1;
  unsigned nodes = data.late_grid.recombination_nodes, seen = 0;
  const char* names[] = {
      "--hubble", "--omega-b", "--omega-c", "--temperature", "--neff", "--sum-mnu", "--helium-y",
      "--a-min",  "--rtol",    "--omk",     "--w0",          "--wa",   "--nodes",
  };
  real_t* values[] = {
      &c.hubble, &c.omega_b, &c.omega_c, &c.temperature, &c.neff, &c.sum_mnu, &y, &amin, &rtol, &omk, &w0, &wa,
  };
  const size_t number_options = sizeof values / sizeof values[0];
  thermo_point_t* history;
  recombination_species_t* species = NULL;
  real_t* a;
  size_t peak = 0;
  int points = 0, rc = 1;

  for (int i = 2; i < argc; ++i) {
    size_t j;
    char* end;
    const char* value;

    if (!strcmp(argv[i], "--points") && !points) {
      points = 1;
      continue;
    }
    for (j = 0; j <= number_options; ++j)
      if (!strcmp(argv[i], names[j])) break;
    if (j > number_options || i + 1 == argc || (seen & (1u << j))) return 2;
    seen |= 1u << j;
    value = argv[++i];
    if (j == number_options) {
      if (number(value, 2, LATE_BG_MAX_NODES, &nodes)) return 2;
      continue;
    }
    errno = 0;
    *values[j] = real_parse(value, &end);
    if (errno || end == value || *end || !real_isfinite(*values[j])) return 2;
  }
  if ((seen & required) != required || amin < data.late_grid.minimum_scale_factor || amin >= 1. ||
      !(y >= 0. && y <= data.late_grid.max_helium_y) ||
      !(rtol >= data.recombination.min_rtol && rtol <= data.recombination.max_rtol)) {
    usage();
    return 2;
  }

  a = calloc(nodes, sizeof *a);
  history = calloc(nodes, sizeof *history);
  if (points) species = calloc(nodes, sizeof *species);
  if (!a || !history || (points && !species)) goto out_free;
  for (size_t i = 0; i < nodes; ++i) a[i] = real_exp(real_log(amin) * (1. - (real_t)i / (nodes - 1)));
  a[0] = amin;
  a[nodes - 1] = 1.;
  if (camb_recombination_curved(&c, omk, w0, wa, y, a, nodes, rtol, history, species) || stopped()) {
    fputs("Recombination history failed validation or integration\n", stderr);
    goto out_free;
  }
  for (size_t i = 1; i < nodes; ++i)
    if (history[i].visibility_mpc_inv > history[peak].visibility_mpc_inv) peak = i;
  printf(
      "{\"event\":\"recombination\",\"model\":\"peebles-h-kinetic-hei\","
      "\"hubble\":%s,\"omega_b\":%s,\"omega_c\":%s,"
      "\"temperature_k\":%s,\"neff\":%s,\"sum_mnu_ev\":%s,"
      "\"omk\":%s,\"w0\":%s,\"wa\":%s,\"helium_mass_fraction\":%s,"
      "\"a_min\":%s,\"nodes\":%u,"
      "\"rtol\":%s,\"sampled_peak_z\":%s,"
      "\"sampled_peak_visibility_mpc_inv\":%s,"
      "\"xe_today\":%s,\"temperature_today_k\":%s,"
      "\"reionization\":false}"
      "\n",
      REAL_TEXT(c.hubble), REAL_TEXT(c.omega_b), REAL_TEXT(c.omega_c), REAL_TEXT(c.temperature), REAL_TEXT(c.neff),
      REAL_TEXT(c.sum_mnu), REAL_TEXT(omk), REAL_TEXT(w0), REAL_TEXT(wa), REAL_TEXT(y), REAL_TEXT(amin), nodes,
      REAL_TEXT(rtol), REAL_TEXT(equation_redshift(a[peak])), REAL_TEXT(history[peak].visibility_mpc_inv),
      REAL_TEXT(history[nodes - 1].xe), REAL_TEXT(history[nodes - 1].baryon_temperature));
  for (size_t i = 0; points && i < nodes; ++i) {
    const thermo_point_t* p = history + i;

    if (stopped()) goto out_free;
    printf(
        "{\"event\":\"recombination_point\",\"a\":%s,"
        "\"z\":%s,\"xe\":%s,\"temperature_k\":%s,"
        "\"h_ii\":%s,\"he_ii\":%s,\"he_iii\":%s,"
        "\"electron_density_m3\":%s,\"opacity_mpc_inv\":%s,"
        "\"tau\":%s,\"transmission\":%s,"
        "\"visibility_mpc_inv\":%s}\n",
        REAL_TEXT(p->a), REAL_TEXT(equation_redshift(p->a)), REAL_TEXT(p->xe), REAL_TEXT(p->baryon_temperature),
        REAL_TEXT(species[i].h_ii), REAL_TEXT(species[i].he_ii), REAL_TEXT(species[i].he_iii),
        REAL_TEXT(p->electron_density_m3), REAL_TEXT(p->opacity_mpc_inv), REAL_TEXT(p->tau), REAL_TEXT(p->transmission),
        REAL_TEXT(p->visibility_mpc_inv));
  }
  rc = fflush(stdout) || ferror(stdout) ? 1 : 0;
out_free:
  free(species);
  free(history);
  free(a);
  return rc;
}

static int saha_cli(int argc, char** argv) {
  const char* options[] = {"--temperature", "--n-h", "--helium-y"};
  real_t inputs[3];
  unsigned seen = 0;
  saha_state_t state;

  if (argc != 8) {
    usage();
    return 2;
  }
  for (int i = 2; i < argc; i += 2) {
    char* end;
    unsigned j;

    for (j = 0; j < 3; ++j)
      if (!strcmp(argv[i], options[j])) break;
    if (j == 3 || (seen & (1u << j))) return 2;
    seen |= 1u << j;
    errno = 0;
    inputs[j] = real_parse(argv[i + 1], &end);
    if (errno || end == argv[i + 1] || *end || !real_isfinite(inputs[j])) return 2;
  }
  if (saha_equilibrium(inputs[0], inputs[1], inputs[2], &state)) {
    fputs(
        "Saha equilibrium requires positive T and n_H and 0 <= Y "
        "< 1\n",
        stderr);
    return 2;
  }
  printf(
      "{\"event\":\"saha_equilibrium\",\"model\":\"ground-state-h-he\","
      "\"temperature_k\":%s,\"hydrogen_density_m3\":%s,"
      "\"helium_mass_fraction\":%s,\"xe\":%s,"
      "\"h_i\":%s,\"h_ii\":%s,\"he_i\":%s,"
      "\"he_ii\":%s,\"he_iii\":%s}\n",
      REAL_TEXT(inputs[0]), REAL_TEXT(inputs[1]), REAL_TEXT(inputs[2]), REAL_TEXT(state.xe), REAL_TEXT(state.h_i),
      REAL_TEXT(state.h_ii), REAL_TEXT(state.he_i), REAL_TEXT(state.he_ii), REAL_TEXT(state.he_iii));
  return fflush(stdout) || ferror(stdout) ? 1 : 0;
}

static int build_check_cli(void) {
  const char* source = SOURCE_SHA;
  char binary[SHA256_HEX_BUFFER] = "";
  char* self = self_path();
  int bad = !self || file_hash(self, binary) || strlen(source) != SHA256_HEX_LENGTH ||
            strspn(source, "0123456789abcdef") != SHA256_HEX_LENGTH;
  free(self);
  printf(
      "{\"event\":\"build_check\",\"version\":\"%s\","
      "\"arithmetic\":\"%s\",\"significand_bits\":%d,\"report_digits\":%d,"
      "\"binary_sha256\":\"%s\",\"source_sha256\":\"%s\",\"passed\":%s}\n",
      PROJECT_VERSION, REAL_NAME, REAL_MANT_DIG, REPORT_DIGITS, binary, source, bad ? "false" : "true");
  return bad || fflush(stdout) || ferror(stdout);
}

static int input_real(const char* s, real_t* out) {
  char* tail;

  errno = 0;
  *out = real_parse(s, &tail);
  return errno || tail == s || *tail || !real_isfinite(*out);
}

static int cmb_help(void) {
  puts(
      "Usage  flow cmb [--help] [--ini CAMB_FILE] [--power-law | --primordial-table "
      "FILE]\n"
      "  Read CAMB 1.6.6 parameters with --ini first. Use --linear to disable "
      "nonlinear corrections.\n"
      "  get_transfer=T reports all requested redshifts, transfer columns, "
      "power and sigma8.\n"
      "  --matter-power Z selects one epoch. Supply an explicit k grid to "
      "override CAMB sampling.\n"
      " Input rows are k scalar [tensor [gr_scalar gr_tensor]] in inverse Mpc "
      "and dimensionless powers.\n"
      " [--workers N] [--progress] [--lmax N] [--accuracy A]\n"
      " [--l-accuracy-boost A] [--l-sample-boost S] [--no-cl-template]\n"
      " [--accurate-polarization 0|1] [--accurate-reionization 0|1] "
      "[--points]\n"
      " [--hubble H0] [--omega-b B] [--omega-c C] [--tau T] [--sum-mnu "
      "M]\n"
      " [--massive-neutrinos N | --nu-hierarchy degenerate|normal|inverted]\n"
      " [--meff-sterile EV] [--massive-nu-method best|trunc|integrate]\n"
      " [--neff N] [--helium-y Y] [--no-late-rad-truncation]\n"
      " [--dark-energy auto|fluid|ppf] [--cs2-lam CS2]\n"
      " [--w0 W --wa WA | --w-table FILE] (rows of a and w, ending at a=1)\n"
      " [--dark-energy axion --axion-w-n W --axion-fde-zc F --axion-zc Z "
      "[--axion-theta-i RAD]]\n"
      " [--dark-energy quintessence [--quint-n N] [--quint-theta-i RAD]\n"
      "   [--quint-f F] [--quint-m M] [--quint-lambda FRACTION]\n"
      "   [--quint-zc Z --quint-fde-zc F] [--quint-astart A] [--quint-tol T]\n"
      "   [--quint-npoints N] [--quint-min-steps N]]\n"
      " [--recfast-h-switch 0|1] [--recfast-he-switch 0..6]\n"
      " [--recfast-fudge F] [--recfast-fudge-he F]\n"
      " [--recfast-agauss1 A --recfast-zgauss1 Z --recfast-wgauss1 W]\n"
      " [--recfast-agauss2 A --recfast-zgauss2 Z --recfast-wgauss2 W]\n"
      " [--planck-data PATH] [--nuisance JSON_FILE]\n"
      " [--planck-pr3 | [--planck-low "
      "[tt-ee|tt|ee|bb|eebb|tt-bb|tt-eebb]]\n"
      " [--planck-lensing [full|marginal]] [--planck-plik "
      "[ttteee|tt|lite-ttteee|lite-tt]]]\n"
      " [--a-planck A]\n"
      " [--k-min K --k-max K] [--k-nodes N[,N...]] [--lens-lmax L]\n"
      "    Nested odd node counts reuse modes for flat linear scalar spectra.\n"
      " flow cmb --score-spectra POINTS.jsonl [Planck selections above]\n"
      " flow cmb --planck-layout [Planck selections above]\n"
      " flow cmb --score-vector FILE [Planck selections above]\n"
      "    Raw C_l blocks from ell 0, then nuisance values, in text or FITS.\n"
      " flow cmb --evolution-k K [--max-k-eta KETA] [--scalar-initial MODE] "
      "[--points]\n"
      " [--evolution-eta Mpc[,Mpc...] | --evolution-z Z[,Z...]]\n"
      " flow cmb --history-only [--temperature Tcmb] [--omk OK --w0 W --wa "
      "WA] [--reionization-exp] [--reionization-width DZ] "
      "[--no-second-helium-reionization] "
      "[--helium-reionization-z Z --helium-reionization-width DZ "
      "--helium-reionization-start-z Z] "
      "[--reionization-complete-z Z --reionization-power P "
      "--reionization-smoothing-width W] "
      "[--points]\n"
      " [--hubble H0 | --cosmomc-theta THETA | --theta-star THETA] [--omega-b "
      "B] [--omega-c C] "
      "[--tau T | --reionization-z "
      "Z] [--reionization-fraction XE] [--bao-z Z]\n"
      " [--sum-mnu M] [--neff N] [--helium-y Y]\n"
      " flow cmb --21cm --line-z Z --line-sigma-a WIDTH --k-min K "
      "--k-max K\n"
      " [--line-cross-z Z --line-cross-sigma-a WIDTH]\n"
      " [--line-fractional] [--no-line-basic] [--line-distortions] "
      "[--line-ionization] "
      "[--line-spin-evolution] [--line-photon-dipole] "
      "[--line-photon-quadrupole] [--line-reionization] [--k-nodes N] "
      "[--lmax N]\n"
      " flow cmb --source-windows [--power-law | --primordial-table FILE]\n"
      " [--primordial-as AS] [--primordial-ns NS] (with "
      "--power-law)\n"
      " [--counts-bias-grid PATH] (nz nk, k nodes in Mpc^-1, then "
      "z W b(k) rows)\n"
      " [--counts-table PATH] [--lensing-table PATH] (rows: z W; "
      "optional count bias)\n"
      " --counts-z Z --counts-sigma SIGMA --counts-bias B "
      "--lensing-z Z\n"
      " --lensing-sigma SIGMA --k-min K --k-max K [--k-nodes N] "
      "[--lmax N]\n"
      " [--no-count-density] [--count-rsd] [--count-radial] "
      "[--count-doppler] [--count-time-delay] [--count-isw] "
      "[--count-potential] [--count-magnification] [--count-slope S]\n"
      " flow cmb --tensor-only [--omk OK] [--lmax N] [--max-k-eta KETA] [--points]\n"
      " flow cmb --vectors --sum-mnu 0 [--camb-grid | --k-min K --k-max K] "
      "[--power-law | "
      "--primordial-table FILE]\n"
      " [--vector-shear S] [--magnetic-stress M] [--k-nodes N] [--lmax N] "
      "[--points]");
  puts(
      " flow cmb --c-scalar [--power-law | --primordial-table FILE]\n"
      " [--k-min K --k-max K] [--k-nodes N] [--lmax N] [--lens-lmax N] "
      "[--tensors] [--halofit|--nonlinear-ratio PATH] "
      "[--planck-low|--planck-lensing|--planck-plik|--planck-"
      "pr3] [--points]\n"
      " [--omk OK --w0 W --wa A] [--reionization-exp]\n"
      " [--camb-grid [--max-k-eta KETA] [--accurate-bb]] or a fixed k grid\n"
      " [--tensors --camb-grid [--tensor-lmax N] [--tensor-max-k-eta KETA]]\n"
      " Flat scalar power laws use CAMB sampling by default for high-ell "
      "Planck or lmax at least the PR3 lensing limit.\n"
      " [--acoustic-grid] [--limber-phi-lmin auto|L] [--lens-template] "
      "[--lens-cross] [--workers N]\n"
      " flow cmb --matter-power Z [--power-law | --primordial-table FILE] "
      "--k-min K --k-max K "
      "[--k-nodes N] [--transfers] [--no-late-rad-truncation] "
      "[--second-order|--halofit|--nonlinear-ratio PATH] "
      "[--sigma8|--sigma-r MPC_OVER_H] [--omk OK --w0 W --wa A]\n"
      " [--scalar-initial MODE | --initial-vector A,C,B,D,V]\n"
      " --halofit-model "
      "smith|bird|peacock|takahashi|casarini|halomodel|mead2015|mead2016|"
      "mead2020|mead2020-feedback selects the "
      "fit.\n"
      " --hmcode-log-agn-temperature LOG10_K sets the Mead 2020 feedback "
      "temperature.\n"
      " --hmcode-a-baryon A and --hmcode-eta-baryon ETA set Mead 2015/2016 "
      "feedback.\n"
      " --nonlinear-k-max K extends the matter fit to K (Mpc^-1), keeping the "
      "output grid.\n"
      " --halofit-min-kh K sets the classical Halofit cutoff in h/Mpc.\n"
      " --alens A scales the CMB lensing potential power. Default 1.\n"
      " --power-law accepts --primordial-nrun, --primordial-nrunrun, and\n"
      " --primordial-pivot-scalar K. With --tensors or --tensor-only, set\n"
      " --primordial-at A or --primordial-r R. Use --primordial-nt N for the tilt,\n"
      " --primordial-ntrun for running and --primordial-pivot-tensor K for the pivot.\n"
      " Both pivots are in Mpc^-1.\n"
      "The C scalar calculation uses a finite band. "
      "Use --planck-low to score TT and EE through ell 29.\n"
      "Use --planck-pr3 for the in-tree baseline likelihoods.");
  return 0;
}

typedef struct {
  const char *planck, *nuisance_file, *score_file, *primordial_file;
  const char* score_vector;
  int planck_layout;
  real_t k_min, k_max, nonlinear_k_max, w0, wa, omk;
  real_t evolution_k, max_k_eta, tensor_max_k_eta;
  const char* evolution_epochs;
  camb_time_axis_t evolution_axis;
  int camb_grid, accurate_bb, omit_cl_template;
  real_t sample_boost;
  unsigned k_nodes;
  /* Each nested refinement at least doubles the previous interval count. */
  size_t coarse[sizeof(unsigned) * CHAR_BIT], coarse_count;
  int history_only, c_scalar, lens_lmax, tensors, tensor_only, tensor_lmax;
  int vectors, vector_parameters, explicit_scalar;
  unsigned limber_phi_lmin;
  int acoustic_grid, print_lens_cross, lens_template, full_radiation, use_sampled_limit;
  int integrate_massive;
  real_t vector_shear, magnetic_stress;
  camb_halofit_version_t halofit;
  int second_order, matter_power, print_transfers;
  const camb_transfer_request_t* transfer;
  real_t matter_redshift, sigma_radius, lensing_amplitude;
  int lensing_amplitude_set;
  camb_hmcode_feedback_t feedback;
  camb_recfast_options_t recfast;
  camb_dark_energy_options_t dark;
  const char* w_file;
  camb_exp_reionization_t exponential_profile;
  camb_helium_reionization_t helium_profile;
  int helium_profile_set, helium_start_set;
  int reionization_redshift_set, reionization_tau_set;
  real_t reionization_fraction;
  real_t bao_redshift;
  real_t cosmomc_theta, theta_star;
  int hubble_set;
  int sigma_selected;
  camb_scalar_initial_condition_t initial;
  real_t initial_weights[CAMB_SCALAR_INITIAL_COUNT];
  const char* nonlinear_ratio;
  int source_windows, line_21cm;
  unsigned line_terms;
  camb_gaussian_window_t line, cross_line;
  const char *counts_table, *lensing_table, *counts_bias_grid;
  int power_law, primordial_parameters, tensor_parameters, tensor_amplitude_set;
  int tensor_index_set;
  camb_initial_power_law_t primordial_power;
  camb_gaussian_window_t counts, lensing;
  camb_count_terms_t count_terms;
  unsigned workers;
  int progress;
  cmb_options_t solver;
} CmbCommand;

static int parse_node_counts(CmbCommand* command, const char* text) {
  unsigned previous = 0;
  command->coarse_count = 0;
  for (;;) {
    const char* end = strchr(text, ',');
    size_t length = end ? (size_t)(end - text) : strlen(text);
    char digits[sizeof(unsigned) * CHAR_BIT + 1];
    if (!length || length >= sizeof digits) return 1;
    memcpy(digits, text, length);
    digits[length] = '\0';
    unsigned count;
    if (number(digits, 3, ANGULAR_GRID_MAX_NODES, &count)) return 1;
    if (previous) {
      if (!(count % 2) || !(previous % 2) || count <= previous || (count - 1) % (previous - 1)) return 1;
      command->coarse[command->coarse_count++] = previous;
    }
    if (!end) {
      command->k_nodes = count;
      return 0;
    }
    previous = count;
    text = end + 1;
  }
}

/** Parse exactly count comma-separated, finite values at working precision. */
static int parse_real_list(const char* text, real_t* out, size_t count) {
  for (size_t i = 0; i < count; ++i) {
    char* end;
    errno = 0;
    real_t value = real_parse(text, &end);
    char delimiter = i + 1 == count ? '\0' : ',';
    if (end == text || *end != delimiter || errno || !real_isfinite(value)) return 1;
    out[i] = value;
    text = end + 1;
  }
  return 0;
}

/** Resolve one named CAMB scalar basis condition. */
static int parse_scalar_mode(const char* text, camb_scalar_initial_mode_t* out) {
  static const char* names[] = {
      "adiabatic", "cdm", "baryon", "neutrino-density", "neutrino-velocity",
  };
  for (size_t i = 0; i < CAMB_SCALAR_INITIAL_COUNT; ++i)
    if (!strcmp(text, names[i])) {
      *out = (camb_scalar_initial_mode_t)i;
      return 0;
    }
  return 1;
}

/* Each statistical family contributes at most one likelihood. Preserve
 * the original no-argument defaults and reject conflicting selections. */
static int select_planck_product(cmb_options_t* solver, const char* arg, const char* selection) {
  static const char* const low[] = {
      [CMB_LOW_TT_EE] = "tt-ee", [CMB_LOW_TT] = "tt",       [CMB_LOW_EE] = "ee",           [CMB_LOW_BB] = "bb",
      [CMB_LOW_EEBB] = "eebb",   [CMB_LOW_TT_BB] = "tt-bb", [CMB_LOW_TT_EEBB] = "tt-eebb", NULL};
  static const char* const lens[] = {[CMB_LENSING_FULL] = "full", [CMB_LENSING_MARGINAL] = "marginal", NULL};
  static const char* const plik[] = {[CMB_PLIK_TTTEEE] = "ttteee",
                                     [CMB_PLIK_TT] = "tt",
                                     [CMB_PLIK_LITE_TTTEEE] = "lite-ttteee",
                                     [CMB_PLIK_LITE_TT] = "lite-tt",
                                     NULL};
  const char* const* labels;
  int* mode;
  if (!strcmp(arg, "--planck-low")) {
    labels = low;
    mode = &solver->planck_low;
  } else if (!strcmp(arg, "--planck-lensing")) {
    labels = lens;
    mode = &solver->planck_lensing;
  } else {
    labels = plik;
    mode = &solver->planck_plik;
  }
  int i = 1;
  while (labels[i] && selection && strcmp(labels[i], selection)) ++i;
  if (!labels[i] || (*mode && *mode != i)) return 1;
  *mode = i;
  return 0;
}

/* Use the physical profile as defaults. The separate projection step lets
 * a history, matter or single-mode request reuse the same cosmology without
 * accidentally scheduling the full angular spectrum. */
static void input_cosmology(CmbCommand* command, const cmb_ini_t* input) {
  const cmb_options_t* o = &input->options;
  const cmb_c_projection_t* p = &input->projection;
  command->solver.cosmology = o->cosmology;
  command->recfast = input->recfast;
  command->dark = input->dark;
  command->solver.cosmology.recfast = &command->recfast;
  command->solver.cosmology.dark_energy = &command->dark;
  command->solver.tanh_reionization_width = o->tanh_reionization_width;
  command->solver.fixed_reionization_redshift = o->fixed_reionization_redshift;
  command->reionization_redshift_set = input->use_redshift;
  command->solver.reionization_fraction = o->reionization_fraction;
  command->helium_profile = input->helium;
  command->helium_profile_set = command->helium_start_set = o->helium_reionization != NULL;
  command->solver.scalar_initial = o->scalar_initial;
  command->w0 = p->w0;
  command->wa = p->wa;
  command->omk = p->omk;
  command->primordial_power = input->primordial;
  command->tensor_index_set = input->tensors;
  command->vector_shear = input->vector_shear;
  command->magnetic_stress = input->magnetic_stress;
  command->integrate_massive = p->integrate_massive;
  command->full_radiation = p->full_radiation;
  command->feedback = p->feedback;
}

static void input_projection(CmbCommand* command, const cmb_ini_t* input, int linear) {
  const cmb_c_projection_t* p = &input->projection;
  if (command->history_only || command->evolution_k || command->matter_power || command->line_21cm ||
      command->source_windows) {
    if (command->evolution_k && !command->max_k_eta) command->max_k_eta = p->camb_max_k_eta;
    command->primordial_power.tensor_amplitude = 0.;
    return;
  }
  command->camb_grid = 1;
  command->vectors |= input->vectors;
  command->tensors |= input->tensors;
  command->tensor_only |= input->tensors && !input->scalars;
  command->use_sampled_limit = p->use_sampled_limit && !command->solver.lmax && !command->lens_lmax;
  if (!command->solver.lmax) command->solver.lmax = input->options.lmax;
  if (!command->max_k_eta) command->max_k_eta = p->camb_max_k_eta;
  if (!command->lens_lmax) command->lens_lmax = p->lens_lmax;
  if (input->scalars && !command->tensor_lmax) command->tensor_lmax = p->spin_lmax;
  if (!command->tensor_max_k_eta) command->tensor_max_k_eta = p->tensor_max_k_eta;
  if (!command->lensing_amplitude_set) {
    command->lensing_amplitude_set = p->lensing_amplitude_set;
    command->lensing_amplitude = p->lensing_amplitude;
  }
  if (!linear && !command->halofit && !command->nonlinear_ratio) command->halofit = p->halofit;
  command->accurate_bb |= p->accurate_bb;
  command->omit_cl_template |= p->omit_cl_template;
}

static int parse_cmb(int argc, char** argv, CmbCommand* command, cmb_ini_t* input) {
  cmb_cosmology_t* c = &command->solver.cosmology;
  camb_recfast_options_t* recfast = &command->recfast;
  *recfast = camb_recfast_defaults();
  c->recfast = recfast;
  int only_score_options = !input, linear = 0;
  int global_accuracy_set = 0, hierarchy_set_by_cli = 0, sampling_set_by_cli = 0;
  int cpl_set = 0, cs2_set = 0, axion_set = 0, dark_model_set = 0;
  int quintessence_set = 0;
  command->dark =
      (camb_dark_energy_options_t){.sound_speed2 = 1.,
                                   .axion = {.w_n = NAN, .fraction = NAN, .redshift = NAN, .angle = data.math.half_pi},
                                   .quintessence = data.camb_quintessence};
  camb_quintessence_options_t* quint = &command->dark.quintessence;
  c->dark_energy = &command->dark;
  if (input) input_cosmology(command, input);
  int limber_auto = 0;
  int species_set = 0, mass_set = 0, method_set = 0, hierarchy_set = 0;
  const struct {
    const char* name;
    real_t* value;
  } real_options[] = {
      {"--hubble", &c->hubble},
      {"--cosmomc-theta", &command->cosmomc_theta},
      {"--theta-star", &command->theta_star},
      {"--omega-b", &c->omega_b},
      {"--omega-c", &c->omega_c},
      {"--tau", &c->tau},
      {"--reionization-z", &command->solver.fixed_reionization_redshift},
      {"--reionization-fraction", &command->reionization_fraction},
      {"--bao-z", &command->bao_redshift},
      {"--temperature", &c->temperature},
      {"--sum-mnu", &c->sum_mnu},
      {"--meff-sterile", &c->sterile_mass_ev},
      {"--neff", &c->neff},
      {"--helium-y", &c->helium_y},
      {"--recfast-fudge", &recfast->hydrogen_fudge},
      {"--recfast-fudge-he", &recfast->helium_fudge},
      {"--recfast-agauss1", &recfast->amplitude[0]},
      {"--recfast-zgauss1", &recfast->center[0]},
      {"--recfast-wgauss1", &recfast->width[0]},
      {"--recfast-agauss2", &recfast->amplitude[1]},
      {"--recfast-zgauss2", &recfast->center[1]},
      {"--recfast-wgauss2", &recfast->width[1]},
      {"--accuracy", &c->accuracy},
      {"--l-accuracy-boost", &c->hierarchy_boost},
      {"--l-sample-boost", &command->sample_boost},
      {"--a-planck", &command->solver.a_planck},
      {"--k-min", &command->k_min},
      {"--k-max", &command->k_max},
      {"--max-k-eta", &command->max_k_eta},
      {"--tensor-max-k-eta", &command->tensor_max_k_eta},
      {"--w0", &command->w0},
      {"--wa", &command->wa},
      {"--cs2-lam", &command->dark.sound_speed2},
      {"--axion-w-n", &command->dark.axion.w_n},
      {"--axion-fde-zc", &command->dark.axion.fraction},
      {"--axion-zc", &command->dark.axion.redshift},
      {"--axion-theta-i", &command->dark.axion.angle},
      {"--quint-n", &quint->n},
      {"--quint-f", &quint->f},
      {"--quint-m", &quint->m},
      {"--quint-theta-i", &quint->angle},
      {"--quint-lambda", &quint->lambda_fraction},
      {"--quint-zc", &quint->redshift},
      {"--quint-fde-zc", &quint->fraction},
      {"--quint-astart", &quint->initial_a},
      {"--quint-tol", &quint->tolerance},
      {"--omk", &command->omk},
      {"--reionization-width", &command->solver.tanh_reionization_width},
      {"--helium-reionization-z", &command->helium_profile.redshift},
      {"--helium-reionization-width", &command->helium_profile.width},
      {"--helium-reionization-start-z", &command->helium_profile.start_redshift},
      {"--reionization-complete-z", &command->exponential_profile.completion_redshift},
      {"--reionization-power", &command->exponential_profile.power},
      {"--reionization-smoothing-width", &command->exponential_profile.smoothing_width},
      {"--matter-power", &command->matter_redshift},
      {"--sigma-r", &command->sigma_radius},
      {"--alens", &command->lensing_amplitude},
      {"--vector-shear", &command->vector_shear},
      {"--magnetic-stress", &command->magnetic_stress},
      {"--hmcode-log-agn-temperature", &command->feedback.log_agn_temperature},
      {"--hmcode-a-baryon", &command->feedback.baryon_concentration},
      {"--nonlinear-k-max", &command->nonlinear_k_max},
      {"--halofit-min-kh", &command->feedback.min_kh},
      {"--hmcode-eta-baryon", &command->feedback.baryon_eta},
      {"--primordial-as", &command->primordial_power.scalar_amplitude},
      {"--primordial-ns", &command->primordial_power.scalar_index},
      {"--primordial-at", &command->primordial_power.tensor_amplitude},
      {"--primordial-nt", &command->primordial_power.tensor_index},
      {"--primordial-nrun", &command->primordial_power.scalar_running},
      {"--primordial-nrunrun", &command->primordial_power.scalar_second_running},
      {"--primordial-ntrun", &command->primordial_power.tensor_running},
      {"--primordial-pivot-scalar", &command->primordial_power.scalar_pivot},
      {"--primordial-pivot-tensor", &command->primordial_power.tensor_pivot},
      {"--primordial-r", &command->primordial_power.tensor_ratio},
      {"--counts-z", &command->counts.redshift},
      {"--counts-sigma", &command->counts.sigma},
      {"--line-z", &command->line.redshift},
      {"--line-sigma-a", &command->line.sigma},
      {"--line-cross-z", &command->cross_line.redshift},
      {"--line-cross-sigma-a", &command->cross_line.sigma},
      {"--counts-bias", &command->counts.bias},
      {"--lensing-z", &command->lensing.redshift},
      {"--lensing-sigma", &command->lensing.sigma},
      {"--count-slope", &command->count_terms.count_slope},
  };

  for (int i = input ? 4 : 2; i < argc; ++i) {
    const char* arg = argv[i];
    unsigned value;
    char* parameter;
    size_t real_index;
    if (!strcmp(arg, "--linear")) {
      linear = 1;
      only_score_options = 0;
      continue;
    }
    if (input && (!strcmp(arg, "--neff") || !strcmp(arg, "--sum-mnu") || !strcmp(arg, "--meff-sterile") ||
                  !strcmp(arg, "--massive-neutrinos") || !strcmp(arg, "--nu-hierarchy"))) {
      fprintf(stderr,
              "With --ini set the neutrino density and mass groups in "
              "the model file\n");
      return 2;
    }

    if (strcmp(arg, "--score-spectra") && strcmp(arg, "--score-vector") &&
        strncmp(arg, "--planck-", sizeof "--planck-" - 1) && strcmp(arg, "--a-planck") && strcmp(arg, "--nuisance"))
      only_score_options = 0;
    if (!strcmp(arg, "--planck-layout")) {
      command->planck_layout = 1;
      continue;
    }
    if (!strcmp(arg, "--score-vector")) {
      if (command->score_vector || i + 1 == argc) return 2;
      command->score_vector = argv[++i];
      continue;
    }
    if (!strcmp(arg, "--score-spectra")) {
      if (command->score_file || i + 1 == argc) return 2;
      command->score_file = argv[++i];
      continue;
    }
    if (!strcmp(arg, "--progress")) {
      command->progress = 1;
      continue;
    }
    if (!strcmp(arg, "--points")) {
      command->solver.print_points = 1;
      continue;
    }
    if (!strcmp(arg, "--reionization-exp")) {
      command->solver.exponential_reionization = 1;
      continue;
    }
    if (!strcmp(arg, "--history-only")) {
      command->history_only = 1;
      continue;
    }
    if (!strcmp(arg, "--no-second-helium-reionization")) {
      command->solver.omit_helium_second = 1;
      continue;
    }
    if (!strcmp(arg, "--power-law")) {
      command->power_law = 1;
      continue;
    }
    if (!strcmp(arg, "--21cm")) {
      command->line_21cm = 1;
      command->c_scalar = 1;
      continue;
    }
    if (!strcmp(arg, "--line-fractional")) {
      command->line_terms |= CAMB_21CM_FRACTIONAL_POWER;
      continue;
    }
    if (!strcmp(arg, "--no-line-basic")) {
      command->line_terms |= CAMB_21CM_OMIT_BASIC;
      continue;
    }
    if (!strcmp(arg, "--line-reionization")) {
      command->line_terms |= CAMB_21CM_REIONIZATION_POLARIZATION;
      continue;
    }
    if (!strcmp(arg, "--line-photon-quadrupole")) {
      command->line_terms |= CAMB_21CM_PHOTON_QUADRUPOLE;
      continue;
    }
    if (!strcmp(arg, "--line-photon-dipole")) {
      command->line_terms |= CAMB_21CM_PHOTON_DIPOLE;
      continue;
    }
    if (!strcmp(arg, "--line-spin-evolution")) {
      command->line_terms |= CAMB_21CM_EVOLVE_SPIN;
      continue;
    }
    if (!strcmp(arg, "--line-ionization")) {
      command->line_terms |= CAMB_21CM_EVOLVE_IONIZATION;
      continue;
    }
    if (!strcmp(arg, "--line-distortions")) {
      command->line_terms |= CAMB_21CM_VELOCITY_DISTORTION;
      continue;
    }
    if (!strcmp(arg, "--source-windows")) {
      command->source_windows = 1;
      command->c_scalar = 1;
      continue;
    }
    if (!strcmp(arg, "--no-count-density")) {
      command->count_terms.omit_density = 1;
      continue;
    }
    if (!strcmp(arg, "--count-doppler")) {
      command->count_terms.doppler = 1;
      continue;
    }
    if (!strcmp(arg, "--count-potential")) {
      command->count_terms.potential = 1;
      continue;
    }
    if (!strcmp(arg, "--count-isw")) {
      command->count_terms.isw = 1;
      continue;
    }
    if (!strcmp(arg, "--count-time-delay")) {
      command->count_terms.time_delay = 1;
      continue;
    }
    if (!strcmp(arg, "--count-radial")) {
      command->count_terms.radial_velocity = 1;
      continue;
    }
    if (!strcmp(arg, "--count-rsd")) {
      command->count_terms.redshift_distortion = 1;
      continue;
    }
    if (!strcmp(arg, "--count-magnification")) {
      command->count_terms.magnification = 1;
      continue;
    }
    if (!strcmp(arg, "--c-scalar")) {
      command->explicit_scalar = 1;
      command->c_scalar = 1;
      continue;
    }
    if (!strcmp(arg, "--vectors")) {
      command->vectors = 1;
      command->c_scalar = 1;
      continue;
    }
    if (!strcmp(arg, "--camb-grid")) {
      command->camb_grid = 1;
      continue;
    }
    if (!strcmp(arg, "--no-cl-template")) {
      command->omit_cl_template = 1;
      continue;
    }
    if (!strcmp(arg, "--accurate-bb")) {
      command->accurate_bb = 1;
      continue;
    }
    if (!strcmp(arg, "--acoustic-grid")) {
      command->acoustic_grid = 1;
      continue;
    }
    if (!strcmp(arg, "--lens-template")) {
      command->lens_template = 1;
      continue;
    }
    if (!strcmp(arg, "--lens-cross")) {
      command->print_lens_cross = 1;
      continue;
    }
    if (!strcmp(arg, "--tensor-only")) {
      if (command->tensors) return 2;
      command->tensors = command->tensor_only = command->camb_grid = 1;
      continue;
    }
    if (!strcmp(arg, "--tensors")) {
      if (command->tensor_only) return 2;
      command->tensors = 1;
      continue;
    }
    if (!strcmp(arg, "--sigma8")) {
      if (command->sigma_selected) return 2;
      command->sigma_radius = data.late_grid.default_sigma_radius_mpc_h;
      command->sigma_selected = 1;
      continue;
    }
    if (!strcmp(arg, "--no-late-rad-truncation")) {
      command->full_radiation = 1;
      continue;
    }
    if (!strcmp(arg, "--transfers")) {
      command->print_transfers = 1;
      continue;
    }
    if (!strcmp(arg, "--second-order")) {
      command->second_order = 1;
      continue;
    }
    if (!strcmp(arg, "--halofit")) {
      if (!command->halofit) command->halofit = CAMB_HALOFIT_TAKAHASHI;
      continue;
    }
    if (!strcmp(arg, "--planck-pr3")) {
      if ((command->solver.planck_low && command->solver.planck_low != CMB_LOW_TT_EE) ||
          (command->solver.planck_lensing && command->solver.planck_lensing != CMB_LENSING_FULL) ||
          (command->solver.planck_plik && command->solver.planck_plik != CMB_PLIK_TTTEEE))
        return 2;
      command->solver.planck_low = CMB_LOW_TT_EE;
      command->solver.planck_lensing = CMB_LENSING_FULL;
      command->solver.planck_plik = CMB_PLIK_TTTEEE;
      continue;
    }
    if (!strcmp(arg, "--planck-low") || !strcmp(arg, "--planck-lensing") || !strcmp(arg, "--planck-plik")) {
      const char* selection = i + 1 < argc && argv[i + 1][0] != '-' ? argv[++i] : NULL;
      if (select_planck_product(&command->solver, arg, selection)) return 2;
      continue;
    }
    if (i + 1 == argc) return 2;
    parameter = argv[++i];
    if (!strcmp(arg, "--evolution-eta") || !strcmp(arg, "--evolution-z")) {
      if (command->evolution_epochs) return 2;
      command->evolution_epochs = parameter;
      command->evolution_axis = !strcmp(arg, "--evolution-z") ? CAMB_TIME_REDSHIFT : CAMB_TIME_CONFORMAL_MPC;
      continue;
    }
    if (!strcmp(arg, "--evolution-k")) {
      if (command->evolution_k || input_real(parameter, &command->evolution_k) || !(command->evolution_k > 0.))
        return 2;
      continue;
    }
    if (!strcmp(arg, "--vector-shear") || !strcmp(arg, "--magnetic-stress")) command->vector_parameters = 1;
    if (!strcmp(arg, "--sigma-r")) {
      if (command->sigma_selected) return 2;
      command->sigma_selected = 1;
    }
    if (!strcmp(arg, "--matter-power")) {
      command->matter_power = 1;
      command->c_scalar = 1;
    }
    if (!strcmp(arg, "--scalar-initial") || !strcmp(arg, "--initial-vector")) {
      if (command->solver.scalar_initial) return 2;
      if (!strcmp(arg, "--initial-vector")) {
        if (parse_real_list(parameter, command->initial_weights, CAMB_SCALAR_INITIAL_COUNT)) return 2;
        command->initial.weights = command->initial_weights;
      } else if (parse_scalar_mode(parameter, &command->initial.mode)) {
        return 2;
      }
      command->solver.scalar_initial = &command->initial;
    } else if (!strcmp(arg, "--dark-energy")) {
      if (dark_model_set) return 2;
      dark_model_set = 1;
      if (!strcmp(parameter, "auto"))
        command->dark.kind = CAMB_DE_AUTO;
      else if (!strcmp(parameter, "fluid"))
        command->dark.kind = CAMB_DE_FLUID;
      else if (!strcmp(parameter, "ppf"))
        command->dark.kind = CAMB_DE_PPF;
      else if (!strcmp(parameter, "axion"))
        command->dark.kind = CAMB_DE_AXION;
      else if (!strcmp(parameter, "quintessence"))
        command->dark.kind = CAMB_DE_QUINTESSENCE;
      else
        return 2;
    } else if (!strcmp(arg, "--quint-npoints") || !strcmp(arg, "--quint-min-steps")) {
      if (number(parameter, 1, UINT_MAX, &value)) return 2;
      if (!strcmp(arg, "--quint-npoints"))
        quint->points = value;
      else
        quint->steps_per_oscillation = value;
      quintessence_set = 1;
    } else if (!strcmp(arg, "--w-table") && !command->w_file)
      command->w_file = parameter;
    else if (!strcmp(arg, "--primordial-table") && !command->primordial_file)
      command->primordial_file = parameter;
    else if (!strcmp(arg, "--nonlinear-ratio"))
      command->nonlinear_ratio = parameter;
    else if (!strcmp(arg, "--halofit-model")) {
      if (!strcmp(parameter, "smith"))
        command->halofit = CAMB_HALOFIT_SMITH;
      else if (!strcmp(parameter, "bird"))
        command->halofit = CAMB_HALOFIT_BIRD;
      else if (!strcmp(parameter, "peacock"))
        command->halofit = CAMB_HALOFIT_PEACOCK;
      else if (!strcmp(parameter, "takahashi"))
        command->halofit = CAMB_HALOFIT_TAKAHASHI;
      else if (!strcmp(parameter, "casarini"))
        command->halofit = CAMB_HALOFIT_CASARINI;
      else if (!strcmp(parameter, "halomodel"))
        command->halofit = CAMB_HALOFIT_VANILLA;
      else if (!strcmp(parameter, "mead2015"))
        command->halofit = CAMB_HALOFIT_MEAD2015;
      else if (!strcmp(parameter, "mead2016"))
        command->halofit = CAMB_HALOFIT_MEAD2016;
      else if (!strcmp(parameter, "mead2020"))
        command->halofit = CAMB_HALOFIT_MEAD2020;
      else if (!strcmp(parameter, "mead2020-feedback"))
        command->halofit = CAMB_HALOFIT_MEAD2020_FEEDBACK;
      else
        return 2;
    } else if (!strcmp(arg, "--counts-bias-grid"))
      command->counts_bias_grid = parameter;
    else if (!strcmp(arg, "--counts-table"))
      command->counts_table = parameter;
    else if (!strcmp(arg, "--lensing-table"))
      command->lensing_table = parameter;
    else if (!strcmp(arg, "--planck-data"))
      command->planck = parameter;
    else if (!strcmp(arg, "--nuisance"))
      command->nuisance_file = parameter;
    else if (!strcmp(arg, "--accurate-polarization") && !number(parameter, 0, 1, &value))
      c->fast_polarization = !value;
    else if (!strcmp(arg, "--accurate-reionization") && !number(parameter, 0, 1, &value))
      c->fast_reionization = !value;
    else if (!strcmp(arg, "--recfast-h-switch") && !number(parameter, 0, 1, &value))
      recfast->hydrogen_correction = (int)value;
    else if (!strcmp(arg, "--recfast-he-switch") && !number(parameter, CAMB_HE_PEEBLES, CAMB_HE_BOTH_CONTINUUM, &value))
      recfast->helium_switch = (camb_recfast_helium_t)value;
    else if (!strcmp(arg, "--massive-neutrinos") && !species_set &&
             !number(parameter, 0, CAMB_ACTIVE_NEUTRINOS, &value)) {
      c->massive_neutrinos = value;
      species_set = 1;
    } else if (!strcmp(arg, "--nu-hierarchy") && !hierarchy_set) {
      if (!strcmp(parameter, "normal"))
        c->neutrino_hierarchy = CAMB_NU_NORMAL;
      else if (!strcmp(parameter, "inverted"))
        c->neutrino_hierarchy = CAMB_NU_INVERTED;
      else if (strcmp(parameter, "degenerate"))
        return 2;
      hierarchy_set = 1;
    } else if (!strcmp(arg, "--massive-nu-method") && !method_set) {
      if (!strcmp(parameter, "integrate"))
        command->integrate_massive = 1;
      else if (strcmp(parameter, "best") && strcmp(parameter, "trunc"))
        return 2;
      method_set = 1;
    } else if (!strcmp(arg, "--workers") && !number(parameter, 1, (unsigned)data.cmb_projection.max_workers, &value))
      command->workers = value;
    else if (!strcmp(arg, "--lmax") && !number(parameter, 2, CMB_HIGH_MAX_ELL, &value))
      command->solver.lmax = (int)value;
    else if (!strcmp(arg, "--tensor-lmax") && !number(parameter, 2, CMB_HIGH_MAX_ELL, &value))
      command->tensor_lmax = (int)value;
    else if (!strcmp(arg, "--limber-phi-lmin") && !limber_auto && !command->limber_phi_lmin) {
      if (!strcmp(parameter, "auto"))
        limber_auto = 1;
      else if (!number(parameter, 2, ANGULAR_GRID_MAX_ELL, &value))
        command->limber_phi_lmin = value;
      else
        return 2;
    } else if (!strcmp(arg, "--lens-lmax") && !number(parameter, 3, ANGULAR_GRID_MAX_ELL, &value))
      command->lens_lmax = (int)value;
    else if (!strcmp(arg, "--k-nodes")) {
      if (parse_node_counts(command, parameter)) return 2;
    } else {
      for (real_index = 0; real_index < sizeof real_options / sizeof real_options[0]; ++real_index) {
        if (!strcmp(arg, real_options[real_index].name)) break;
      }
      if (real_index == sizeof real_options / sizeof real_options[0] ||
          input_real(parameter, real_options[real_index].value)) {
        fprintf(stderr, "Invalid CMB option or value: %s\n", arg);
        return 2;
      }
      if (!strcmp(arg, "--tensor-max-k-eta") && !(command->tensor_max_k_eta > 0.)) return 2;
      if (!strcmp(arg, "--max-k-eta") && !(command->max_k_eta > 0.)) return 2;
      if (!strcmp(arg, "--accuracy")) global_accuracy_set = 1;
      if (!strcmp(arg, "--l-accuracy-boost")) {
        hierarchy_set_by_cli = 1;
        if (!(c->hierarchy_boost >= CAMB_MIN_BOOST && c->hierarchy_boost <= CAMB_MAX_BOOST)) return 2;
      }
      if (!strcmp(arg, "--l-sample-boost")) {
        sampling_set_by_cli = 1;
        if (!(command->sample_boost >= CAMB_MIN_BOOST)) return 2;
      }
      if (!strcmp(arg, "--nonlinear-k-max") && !(command->nonlinear_k_max > 0.)) return 2;
      if (!strcmp(arg, "--halofit-min-kh")) command->feedback.min_kh_set = 1;
      if (!strncmp(arg, "--primordial-", sizeof "--primordial-" - 1)) command->primordial_parameters = 1;
      if (!strcmp(arg, "--primordial-r")) command->primordial_power.tensor_normalization = CAMB_TENSOR_RATIO_AT_PIVOT;
      if (!strcmp(arg, "--primordial-nt")) command->tensor_index_set = 1;
      if (!strcmp(arg, "--primordial-at")) command->tensor_amplitude_set = 1;
      if (!strcmp(arg, "--primordial-r") || !strcmp(arg, "--primordial-at") || !strcmp(arg, "--primordial-nt") ||
          !strcmp(arg, "--primordial-ntrun") || !strcmp(arg, "--primordial-pivot-tensor"))
        command->tensor_parameters = 1;
      if (!strcmp(arg, "--alens")) command->lensing_amplitude_set = 1;
      if (!strcmp(arg, "--tau")) command->reionization_tau_set = 1;
      if (!strcmp(arg, "--sum-mnu")) mass_set = 1;
      if (!strcmp(arg, "--w0") || !strcmp(arg, "--wa")) cpl_set = 1;
      if (!strcmp(arg, "--cs2-lam")) cs2_set = 1;
      if (!strncmp(arg, "--axion-", sizeof "--axion-" - 1)) axion_set = 1;
      if (!strncmp(arg, "--quint-", sizeof "--quint-" - 1)) quintessence_set = 1;
      if ((!strcmp(arg, "--quint-zc") && !(quint->redshift > 0.)) ||
          (!strcmp(arg, "--quint-fde-zc") && !(quint->fraction > 0.)))
        return 2;
      if (!strcmp(arg, "--a-planck")) command->solver.a_planck_set = 1;
      if (!strcmp(arg, "--hubble")) command->hubble_set = 1;
      if ((!strcmp(arg, "--cosmomc-theta") && !(command->cosmomc_theta > 0.)) ||
          (!strcmp(arg, "--theta-star") && !(command->theta_star > 0.))) {
        fprintf(stderr, "%s requires a positive angle in radians\n", arg);
        return 2;
      }
      if (!strcmp(arg, "--bao-z") && !(command->bao_redshift > 0.)) {
        fprintf(stderr, "--bao-z requires a positive redshift\n");
        return 2;
      }
      if (!strcmp(arg, "--reionization-z")) command->reionization_redshift_set = 1;
      if (!strcmp(arg, "--reionization-fraction")) {
        if (!(command->reionization_fraction >= 0. &&
              command->reionization_fraction <= data.cmb_history.max_ionized_fraction)) {
          fprintf(stderr, "--reionization-fraction must be between 0 and %s\n",
                  REAL_TEXT(data.cmb_history.max_ionized_fraction));
          return 2;
        }
        command->solver.reionization_fraction = &command->reionization_fraction;
      }
      if (!strncmp(arg, "--helium-reionization-", sizeof "--helium-reionization-" - 1)) command->helium_profile_set = 1;
      if (!strcmp(arg, "--helium-reionization-start-z")) command->helium_start_set = 1;
      if (!strcmp(arg, "--reionization-width") &&
          !(command->solver.tanh_reionization_width >= data.cmb_history.min_tanh_width &&
            command->solver.tanh_reionization_width <= data.cmb_history.max_tanh_width)) {
        fprintf(stderr, "--reionization-width must be between %s and %s\n", REAL_TEXT(data.cmb_history.min_tanh_width),
                REAL_TEXT(data.cmb_history.max_tanh_width));
        return 2;
      }
      if (!strcmp(arg, "--reionization-complete-z") || !strcmp(arg, "--reionization-power") ||
          !strcmp(arg, "--reionization-smoothing-width"))
        command->solver.exponential_reionization = 1;
      if (!strcmp(arg, "--hmcode-eta-baryon")) command->feedback.baryon_eta_set = 1;
      if (!strcmp(arg, "--hmcode-a-baryon") && !(command->feedback.baryon_concentration > 0.)) return 2;
    }
  }
  if (linear && (command->halofit || command->nonlinear_ratio || command->second_order)) return 2;
  if (input) {
    if (command->tensor_only && input->scalars) return 2;
    if (input->table && (command->w_file || cpl_set || dark_model_set)) return 2;
    if (c->temperature != input->options.cosmology.temperature &&
        camb_neutrino_from_density(&input->density, c->temperature, &input->partition, &c->sum_mnu, &c->neff))
      return 2;
    if (global_accuracy_set && !hierarchy_set_by_cli) c->hierarchy_boost = 0.;
    if (!global_accuracy_set && !sampling_set_by_cli) command->sample_boost = input->projection.sample_boost;
    if (input->projection.transfer && !command->history_only && !command->evolution_k && !command->line_21cm &&
        !command->source_windows) {
      int angular = input->scalars || input->tensors || input->vectors;
      int explicit_grid = command->k_min || command->k_max || command->k_nodes;
      if (!angular && explicit_grid && !command->matter_power) {
        fprintf(stderr, "Select a redshift with --matter-power for an explicit k grid\n");
        return 2;
      }
      if (!explicit_grid && !command->second_order && !command->nonlinear_ratio) {
        camb_transfer_request_t* transfer = &input->transfer;
        if (command->matter_power) {
          transfer->count = 1;
          transfer->redshift[0] = command->matter_redshift;
        } else if (!angular) {
          command->matter_power = 1;
        }
        if (linear)
          transfer->halofit = 0;
        else if (command->halofit)
          transfer->halofit = command->halofit;
        if (command->matter_power) command->halofit = transfer->halofit;
        transfer->sigma_radius_h_mpc = command->sigma_radius;
        command->transfer = transfer;
      } else if (!command->matter_power && !angular)
        return 2;
    }
    input_projection(command, input, linear);
  }
  int lensing_likelihood = command->solver.planck_lensing;
  int plik_likelihood = command->solver.planck_plik;
  int planck_likelihood = command->solver.planck_low || lensing_likelihood || plik_likelihood;
  int high_ell_likelihood = lensing_likelihood || plik_likelihood;
  if (command->score_vector || command->planck_layout) {
    if (!only_score_options || !planck_likelihood || (command->score_vector && command->planck_layout) ||
        command->score_file || command->nuisance_file || command->solver.a_planck_set) {
      fprintf(stderr,
              "Select a Planck product for either --planck-layout or "
              "--score-vector, without solver or nuisance overrides\n");
      return 2;
    }
    return 0;
  }
  if (command->score_file) {
    if (!only_score_options || !planck_likelihood || !(command->solver.a_planck > 0.) ||
        (command->nuisance_file && !plik_likelihood)) {
      fprintf(stderr,
              "--score-spectra requires Planck selections and a paired "
              "--points file, with no solver options\n");
      return 2;
    }
    return 0;
  }
  int axion = command->dark.kind == CAMB_DE_AXION;
  int field = command->dark.kind == CAMB_DE_QUINTESSENCE;
  if ((command->w_file && cpl_set) || ((axion || field) && (command->w_file || cpl_set || cs2_set)) ||
      (axion_set && !axion) || (quintessence_set && !field) ||
      (command->vectors && (axion || field || command->w_file))) {
    fprintf(stderr, "Incompatible dark energy options\n");
    return 2;
  }
  if (!camb_recfast_options_valid(recfast)) {
    fprintf(stderr, "RECFAST requires positive effective rates and Gaussian widths\n");
    return 2;
  }
  if (command->coarse_count &&
      (command->camb_grid || command->omk || command->tensors || command->vectors || command->halofit ||
       command->nonlinear_ratio || command->history_only || command->evolution_k || command->matter_power ||
       command->source_windows || command->line_21cm)) {
    fprintf(stderr, "Nested --k-nodes requires flat linear scalar CMB spectra\n");
    return 2;
  }
  int can_sample_camb = !command->k_min && !command->k_max && !command->k_nodes && !command->acoustic_grid &&
                        !command->history_only && !command->evolution_k && !command->matter_power &&
                        !command->source_windows && !command->line_21cm;
  int high_ell = high_ell_likelihood || command->solver.lmax >= PLANCK_PR3_LENSING_LMAX;
  /* Retain explicit grids and the requested support of tabulated spectra. */
  if (high_ell && can_sample_camb && !command->primordial_file) command->camb_grid = 1;
  const int spin_only = command->tensor_only || command->vectors;
  if (spin_only &&
      (command->accurate_bb || command->lens_template || command->print_lens_cross || command->lens_lmax ||
       command->lensing_amplitude_set || command->limber_phi_lmin || limber_auto || command->halofit ||
       command->nonlinear_ratio || command->explicit_scalar || command->solver.scalar_initial || planck_likelihood)) {
    fprintf(stderr,
            "Standalone tensors and vectors require unlensed spectra "
            "without scalar options\n");
    return 2;
  }
  if ((command->tensor_lmax || command->tensor_max_k_eta) && (!command->tensors || spin_only || !command->camb_grid)) {
    fprintf(stderr, "Independent tensor limits require --tensors and --camb-grid\n");
    return 2;
  }
  if ((sampling_set_by_cli || command->omit_cl_template) && !command->camb_grid) {
    fprintf(stderr, "Multipole sampling options require --camb-grid\n");
    return 2;
  }
  if (command->accurate_bb && !command->camb_grid) {
    fprintf(stderr, "--accurate-bb requires --camb-grid\n");
    return 2;
  }
  if (command->max_k_eta && !command->camb_grid && !command->evolution_k) {
    fprintf(stderr, "--max-k-eta requires --camb-grid or --evolution-k\n");
    return 2;
  }
  if (command->evolution_k && command->max_k_eta > data.camb_sampling.maximum_phase) {
    fprintf(stderr, "--max-k-eta exceeds the thermal grid limit of %s\n", REAL_TEXT(data.camb_sampling.maximum_phase));
    return 2;
  }
  if (command->camb_grid && !can_sample_camb) {
    fprintf(stderr, "--camb-grid selects CMB spectra and sets its own k grid\n");
    return 2;
  }
  if (command->evolution_epochs && !command->evolution_k) {
    fprintf(stderr, "--evolution-eta and --evolution-z require --evolution-k\n");
    return 2;
  }
  if (command->evolution_k &&
      (command->history_only || command->primordial_file || command->power_law || command->primordial_parameters ||
       command->tensors || command->vectors || command->matter_power || command->line_21cm || command->source_windows ||
       command->k_min || command->k_max || command->k_nodes || command->solver.lmax || command->lens_lmax ||
       command->acoustic_grid || command->print_lens_cross || command->lens_template || command->limber_phi_lmin ||
       limber_auto || command->halofit || command->nonlinear_ratio || command->lensing_amplitude_set ||
       planck_likelihood)) {
    fprintf(stderr,
            "--evolution-k selects a single linear scalar mode without "
            "projection\n");
    return 2;
  }
  if ((command->primordial_file && command->power_law) ||
      (command->history_only && (command->power_law || command->primordial_file)))
    return 2;
  if (!command->history_only && !command->primordial_file) command->power_law = 1;
  if (species_set && !mass_set && !c->massive_neutrinos) c->sum_mnu = 0.;
  if (species_set && ((c->sum_mnu > 0.) != (c->massive_neutrinos > 0))) {
    fprintf(stderr,
            "A positive --sum-mnu requires at least one massive "
            "neutrino and vice versa\n");
    return 2;
  }
  if (species_set && c->neutrino_hierarchy != CAMB_NU_DEGENERATE) {
    fprintf(stderr,
            "Normal and inverted hierarchies determine the active "
            "species count from --sum-mnu\n");
    return 2;
  }
  camb_neutrino_partition_t partition;
  if (camb_neutrino_partition(cmb_neutrino_settings(c), c->sum_mnu, c->neff, &partition)) {
    fprintf(stderr,
            "Invalid neutrino masses or radiation density. A massive sterile "
            "species requires --neff >= %s\n",
            REAL_TEXT(data.cosmology.standard_neutrino_neff));
    return 2;
  }
  if ((command->full_radiation || method_set) &&
      (command->vectors || command->history_only || command->source_windows || command->line_21cm))
    return 2;
  if ((limber_auto || command->limber_phi_lmin || command->acoustic_grid || command->lens_template ||
       command->print_lens_cross) &&
      (command->vectors || command->line_21cm || command->source_windows || command->matter_power ||
       command->history_only || (command->acoustic_grid && command->omk != 0.)))
    return 2;
  if ((command->vector_parameters && !command->vectors) ||
      (command->vectors &&
       (command->explicit_scalar || command->history_only || command->source_windows || command->line_21cm ||
        command->matter_power || command->solver.scalar_initial || command->tensors || command->halofit ||
        command->nonlinear_ratio || command->lens_lmax || command->lensing_amplitude_set || planck_likelihood ||
        partition.species || command->omk || command->w0 != -1. || command->wa))) {
    fprintf(stderr,
            "Vector-only spectra require --vectors --sum-mnu 0 and "
            "flat Lambda CDM\n");
    return 2;
  }

  if (!command->history_only) {
    command->c_scalar = 1;
    if (!command->camb_grid && !command->k_min && !command->k_max) {
      command->k_min = high_ell_likelihood ? data.cmb_projection.k_min_mpc_inv : data.cmb_projection.preview_k_min;
      command->k_max = high_ell_likelihood ? data.cmb_projection.k_max_mpc_inv : data.cmb_projection.preview_k_max;
    }
  }
  if (!command->solver.lmax) {
    int lmax = command->solver.planck_low ? PLANCK_LOW_MAX_MULTIPOLE : data.cmb_projection.preview_lmax;

    if (lensing_likelihood) lmax = PLANCK_PR3_LENSING_LMAX;
    if (plik_likelihood) lmax = CMB_HIGH_MIN_ELL;
    command->solver.lmax = lmax;
  }
  if (command->camb_grid && spin_only) {
    if (!command->max_k_eta)
      command->max_k_eta = command->tensor_only ? equation_camb_tensor_phase(command->solver.lmax)
                                                : equation_camb_scalar_phase(command->solver.lmax, 0.);
    if (command->max_k_eta < command->solver.lmax || (input && command->max_k_eta < input->projection.spin_lmax) ||
        command->max_k_eta > data.camb_sampling.maximum_phase) {
      fprintf(stderr, "--max-k-eta must be between --lmax and %s\n", REAL_TEXT(data.camb_sampling.maximum_phase));
      return 2;
    }
  } else if (command->camb_grid) {
    if (command->tensors) {
      if (!command->tensor_lmax)
        command->tensor_lmax = command->solver.lmax < data.camb_sampling.default_tensor_lmax
                                   ? command->solver.lmax
                                   : data.camb_sampling.default_tensor_lmax;
      if (!command->tensor_max_k_eta) command->tensor_max_k_eta = equation_camb_tensor_phase(command->tensor_lmax);
      if ((command->tensor_lmax > command->solver.lmax &&
           !(input && input->tensors && input->projection.spin_lmax == command->tensor_lmax)) ||
          command->tensor_max_k_eta < command->tensor_lmax ||
          command->tensor_max_k_eta > data.camb_sampling.maximum_phase) {
        fprintf(stderr, "Check --tensor-lmax against --lmax and --tensor-max-k-eta\n");
        return 2;
      }
    }
    if (!command->lens_lmax) {
      command->lens_lmax = command->solver.lmax + data.camb_sampling.lens_margin;
      if (command->lens_lmax > ANGULAR_GRID_MAX_ELL) command->lens_lmax = ANGULAR_GRID_MAX_ELL;
      if (high_ell && command->lens_lmax < (int)data.cmb_projection.lens_lmax)
        command->lens_lmax = (int)data.cmb_projection.lens_lmax;
    }
    if (!command->max_k_eta)
      command->max_k_eta =
          real_fmax(data.camb_sampling.default_max_phase, data.camb_sampling.phase_per_ell * command->lens_lmax);
    if (command->max_k_eta < command->lens_lmax || command->max_k_eta > data.camb_sampling.maximum_phase) {
      fprintf(stderr, "--max-k-eta must be between --lens-lmax and %s\n", REAL_TEXT(data.camb_sampling.maximum_phase));
      return 2;
    }
    command->lens_template = 1;
    limber_auto = !command->limber_phi_lmin;
  } else if (command->c_scalar) {
    int dense = high_ell_likelihood && !command->k_nodes && !command->omk;
    if (!command->lens_lmax) {
      command->lens_lmax = command->solver.lmax + CMB_LENS_ELL_PADDING;
      if (dense && command->lens_lmax < (int)data.cmb_projection.lens_lmax)
        command->lens_lmax = (int)data.cmb_projection.lens_lmax;
    }
    if (dense) {
      command->acoustic_grid = 1;
      command->lens_template = 1;
      command->k_nodes = data.cmb_projection.k_nodes;
      limber_auto = !command->limber_phi_lmin;
    } else if (!command->k_nodes)
      command->k_nodes = high_ell_likelihood ? data.cmb_projection.curved_k_nodes : data.cmb_projection.preview_k_nodes;
  }
  if (command->nonlinear_k_max &&
      (!command->halofit || command->omk < 0. || command->nonlinear_k_max < command->k_max)) {
    fprintf(stderr,
            "Nonlinear transfer support requires a Halofit model, "
            "an open or flat universe and a limit at least --k-max\n");
    return 2;
  }
  if ((command->primordial_parameters && !command->power_law) || (command->tensor_parameters && !command->tensors) ||
      !(command->primordial_power.scalar_pivot > 0.) || !(command->primordial_power.tensor_pivot > 0.) ||
      command->primordial_power.tensor_ratio < 0. ||
      (command->tensor_amplitude_set && command->primordial_power.tensor_normalization == CAMB_TENSOR_RATIO_AT_PIVOT))
    return 2;
  if (command->primordial_power.tensor_normalization == CAMB_TENSOR_RATIO_AT_PIVOT && !command->tensor_index_set) {
    camb_initial_power_law_t* power = &command->primordial_power;
    const real_t ratio = power->tensor_ratio / data.cosmology.tensor_consistency_factor;

    if (power->tensor_running != 0.) {
      fprintf(stderr, "--primordial-ntrun requires --primordial-nt with --primordial-r\n");
      return 2;
    }
    /* Match the CAMB 1.6.6 InitialPowerLaw inflation consistency defaults. */
    power->tensor_index = -ratio * (2. - power->scalar_index - ratio);
    power->tensor_running = ratio * (ratio + power->scalar_index - 1.);
  }
  if (command->omk != 0. && !command->history_only &&
      (!command->c_scalar || command->line_21cm || command->source_windows))
    return 2;
  if (command->lensing_amplitude_set &&
      (!command->c_scalar || command->history_only || command->matter_power || command->line_21cm ||
       command->source_windows || command->lensing_amplitude < 0.))
    return 2;
  camb_halofit_version_t active_fit = command->halofit;
  if (!active_fit && command->transfer) active_fit = command->transfer->halofit;
  if (command->feedback.min_kh_set &&
      (active_fit < CAMB_HALOFIT_SMITH || active_fit > CAMB_HALOFIT_CASARINI || command->feedback.min_kh < 0.))
    return 2;
  if ((command->feedback.baryon_concentration || command->feedback.baryon_eta_set) &&
      active_fit != CAMB_HALOFIT_MEAD2015 && active_fit != CAMB_HALOFIT_MEAD2016)
    return 2;
  if ((command->feedback.log_agn_temperature != 0. &&
       (active_fit != CAMB_HALOFIT_MEAD2020_FEEDBACK || !(command->feedback.log_agn_temperature > 0.))) ||
      (command->second_order && !command->matter_power) ||
      (command->print_transfers && !command->matter_power && !command->transfer) ||
      (command->sigma_selected && ((!command->matter_power && !command->transfer) || !(command->sigma_radius > 0.))) ||
      (command->solver.scalar_initial && (!command->c_scalar || command->history_only)) ||
      (command->matter_power && (!(command->matter_redshift >= 0.) || command->line_21cm || command->source_windows ||
                                 command->tensors || (command->halofit && command->second_order) ||
                                 (command->nonlinear_ratio && command->second_order) || planck_likelihood)) ||
      (command->nonlinear_ratio && (!command->c_scalar || command->history_only || command->line_21cm ||
                                    command->source_windows || command->halofit)) ||
      (command->solver.omit_helium_second && !command->history_only && !command->c_scalar) ||
      (command->solver.reionization_fraction && !command->history_only && !command->c_scalar) ||
      (command->bao_redshift && !command->history_only) ||
      ((command->cosmomc_theta || command->theta_star) &&
       (command->hubble_set || (command->cosmomc_theta && command->theta_star) ||
        (!command->history_only && !command->c_scalar))) ||
      (command->reionization_redshift_set &&
       (command->reionization_tau_set || command->solver.fixed_reionization_redshift < 0. ||
        command->solver.fixed_reionization_redshift > data.cmb_history.reionization_max_z ||
        (!command->history_only && !command->c_scalar))) ||
      (command->helium_profile_set &&
       (command->solver.omit_helium_second || (!command->history_only && !command->c_scalar))) ||
      (command->solver.tanh_reionization_width &&
       (command->solver.exponential_reionization || (!command->history_only && !command->c_scalar))) ||
      (command->solver.exponential_reionization && !command->history_only && !command->c_scalar) ||
      (command->power_law && !(command->primordial_power.scalar_amplitude > 0.)) ||
      (command->primordial_power.tensor_amplitude != 0. &&
       (!command->power_law || !command->tensors || !(command->primordial_power.tensor_amplitude > 0.))) ||
      (command->counts_bias_grid && (command->counts_table || command->counts.bias)) ||
      (command->line_21cm && (command->source_windows || command->tensors || command->halofit ||
                              !(command->line.redshift > 0.) || !(command->line.sigma > 0.))) ||
      ((command->cross_line.redshift || command->cross_line.sigma) &&
       (!command->line_21cm || (command->line_terms & CAMB_21CM_REIONIZATION_POLARIZATION) ||
        !(command->cross_line.redshift > 0.) || !(command->cross_line.sigma > 0.))) ||
      (!command->line_21cm && (command->line.redshift || command->line.sigma || command->line_terms)) ||
      (command->source_windows &&
       ((command->counts_table || command->counts_bias_grid ? command->counts.sigma || command->counts.redshift
                                                            : !(command->counts.sigma > 0.)) ||
        (command->lensing_table ? command->lensing.sigma || command->lensing.redshift
                                : !(command->lensing.sigma > 0.)) ||
        command->counts.redshift < 0. || command->lensing.redshift < 0. || command->tensors || command->halofit)) ||
      (!command->source_windows &&
       (command->counts_table || command->lensing_table || command->counts_bias_grid || command->counts.redshift ||
        command->counts.sigma || command->counts.bias || command->lensing.redshift || command->lensing.sigma ||
        command->count_terms.redshift_distortion || command->count_terms.radial_velocity ||
        command->count_terms.time_delay || command->count_terms.isw || command->count_terms.potential ||
        command->count_terms.doppler || command->count_terms.omit_density || command->count_terms.magnification ||
        command->count_terms.count_slope)) ||
      (command->c_scalar &&
       (command->history_only || (command->planck && !planck_likelihood) ||
        (command->nuisance_file && !plik_likelihood) ||
        (!command->camb_grid &&
         (!(command->k_min > 0. && command->k_min < command->k_max) || !(command->k_nodes % 2))) ||
        (!spin_only && (command->lens_lmax < command->solver.lmax ||
                        (command->lens_lmax == command->solver.lmax &&
                         (!command->lensing_amplitude_set || command->lensing_amplitude != 0.)))) ||
        command->lens_lmax > ANGULAR_GRID_MAX_ELL || c->helium_y > .5)) ||
      (!command->c_scalar &&
       (command->k_min || command->k_max || command->k_nodes || command->tensors || command->halofit ||
        command->lens_lmax || (!command->history_only && (command->w0 != -1. || command->wa != 0.)))) ||
      (command->history_only && (command->planck || command->nuisance_file || planck_likelihood)) ||
      c->temperature < 0. || c->helium_y > .5 ||
      (planck_likelihood && (command->matter_power || command->line_21cm || command->source_windows ||
                             (command->solver.planck_low && command->solver.lmax < PLANCK_LOW_MAX_MULTIPOLE) ||
                             (lensing_likelihood && command->solver.lmax < PLANCK_PR3_LENSING_LMAX) ||
                             (plik_likelihood && command->solver.lmax < CMB_HIGH_MIN_ELL))) ||
      command->solver.a_planck <= 0. || (!planck_likelihood && command->solver.a_planck != 1.) || c->hubble <= 0. ||
      c->omega_b <= 0. || c->omega_c <= 0. || c->neff <= 0. || c->sum_mnu < 0. || c->tau < 0. || c->tau >= 1. ||
      c->helium_y < 0. || c->helium_y >= 1. || c->accuracy < CAMB_MIN_BOOST || c->accuracy > CAMB_MAX_BOOST) {
    fprintf(stderr, "Invalid CMB selection or cosmological input\n");
    return 2;
  }
  if (limber_auto) command->limber_phi_lmin = equation_cmb_limber_start(c->accuracy);
  return 0;
}

static char* read_nuisance_file(const char* path) {
  FILE* file = open_input(path);
  char* text = NULL;
  long size;

  if (!file) return NULL;
  if (fseek(file, 0, SEEK_END) || (size = ftell(file)) < 0 || size > CLI_FILE_READ_MAX || fseek(file, 0, SEEK_SET))
    goto out_close;
  text = calloc((size_t)size + 1, 1);
  if (text && (fread(text, 1, (size_t)size, file) != (size_t)size || memchr(text, 0, (size_t)size))) {
    free(text);
    text = NULL;
  }
out_close:
  fclose(file);
  return text;
}

/** Check the selected PR3 products against the distributed baseline. */
static int verify_planck_products(const char* root, const cmb_options_t* options) {
  planck_release_t release;
  if (planck_release_select(options, &release)) return 1;
  const planck_product_t products[] = {release.commander, release.simall, release.lensing, release.plik};
  char* dir = suffix_path(root, "/");
  if (!dir) return 1;
  for (size_t j = 0; j < sizeof products / sizeof products[0]; ++j) {
    for (size_t i = 0; i < products[j].count; ++i) {
      const planck_input_t* input = products[j].files + i;
      char hash[SHA256_HEX_BUFFER], *file = suffix_path(dir, input->path);
      int bad = !file || file_hash(file, hash) || strcmp(hash, input->sha256);
      free(file);
      if (bad) {
        fprintf(stderr, "Planck PR3 product failed verification: %s\n", input->path);
        free(dir);
        return 1;
      }
    }
  }
  free(dir);
  return 0;
}

/** Read rows z W [bias] with a consistent column count. */
static CambSplinedWindow* read_source_table(const char* path, real_t bias, int allow_bias) {
  FILE* file = open_input(path);
  if (!file) return NULL;
  CambSplinedWindow* window = NULL;
  real_t(*rows)[3] = NULL;
  real_t* columns = NULL;
  size_t count = 0, capacity = 0;
  int width = 0;
  enum { window_line_capacity = 512 };
  char line[window_line_capacity];
  while (fgets(line, sizeof line, file)) {
    if (!strchr(line, '\n') && !feof(file)) goto out;
    char* row = line + strspn(line, " \t\r\n");
    if (!*row || *row == '#') continue;
    char* comment = strchr(row, '#');
    if (comment) *comment = 0;
    real_t values[3] = {0};
    int fields = real_read_row(row, values, sizeof values / sizeof *values);
    if (fields < 2 || fields > (allow_bias ? 3 : 2) || (width && fields != width)) goto out;
    width = fields;
    if (count == capacity) {
      if (capacity > SIZE_MAX / 2 / sizeof *rows) goto out;
      size_t next = capacity ? 2 * capacity : 64;
      void* grown = realloc(rows, next * sizeof *rows);
      if (!grown) goto out;
      rows = grown;
      capacity = next;
    }
    memcpy(rows[count++], values, sizeof values);
  }
  if (ferror(file) || count < 2) goto out;
  columns = malloc(count * sizeof *rows);
  if (!columns) goto out;
  for (size_t i = 0; i < count; ++i) {
    columns[i] = rows[i][0];
    columns[count + i] = rows[i][1];
    columns[2 * count + i] = rows[i][2];
  }
  window = camb_splined_window_create(columns, columns + count, width == 3 ? columns + 2 * count : NULL, count, bias);
out:
  free(columns);
  free(rows);
  fclose(file);
  return window;
}

/** Read grid dimensions, wavenumbers, then one selection and bias row per z. */
static CambSplinedWindow* read_source_bias_grid(const char* path) {
  FILE* file = open_input(path);
  if (!file) return NULL;
  CambSplinedWindow* window = NULL;
  real_t* data = NULL;
  size_t nz, nk;
  const size_t max_values = SIZE_MAX / sizeof *data;
  if (fscanf(file, "%zu %zu", &nz, &nk) != 2 || nz < 2 || nk < 2 || nk > max_values - 2 ||
      nz > (max_values - nk) / (nk + 2))
    goto out;
  data = malloc((nk + nz * (nk + 2)) * sizeof *data);
  if (!data) goto out;
  real_t *k = data, *z = k + nk, *selection = z + nz, *bias = selection + nz;
  for (size_t j = 0; j < nk; ++j)
    if (real_read(file, &k[j])) goto out;
  for (size_t i = 0; i < nz; ++i) {
    if (real_read(file, &z[i]) || real_read(file, &selection[i])) goto out;
    for (size_t j = 0; j < nk; ++j)
      if (real_read(file, &bias[i + nz * j])) goto out;
  }
  char extra;
  if (fscanf(file, " %c", &extra) != EOF || ferror(file)) goto out;
  window = camb_splined_window_create_bias_grid(z, selection, nz, k, nk, bias);
out:
  free(data);
  fclose(file);
  return window;
}

/** Read nz nk, nk wavenumbers in h/Mpc, then nz redshift and ratio rows.
 */
static camb_external_nonlinear_t* read_nonlinear_ratio(const char* path) {
  FILE* file = open_input(path);
  if (!file) return NULL;
  camb_external_nonlinear_t* grid = NULL;
  real_t* data = NULL;
  size_t nz, nk;
  const size_t max_values = SIZE_MAX / sizeof *data;
  if (fseek(file, 0, SEEK_END)) goto out;
  long length = ftell(file);
  if (length <= 0 || fseek(file, 0, SEEK_SET) || fscanf(file, "%zu %zu", &nz, &nk) != 2 || nz < 2 || nk < 2 ||
      nk > max_values - 1 || nz > (max_values - nk) / (nk + 1) || nz > (size_t)length / nk)
    goto out;
  size_t count = nk + nz * (nk + 1);
  data = malloc(count * sizeof *data);
  if (!data) goto out;
  real_t *kh = data, *redshift = kh + nk, *ratio = redshift + nz;
  for (size_t j = 0; j < nk; ++j)
    if (real_read(file, &kh[j])) goto out;
  for (size_t i = 0; i < nz; ++i) {
    if (real_read(file, &redshift[i])) goto out;
    for (size_t j = 0; j < nk; ++j)
      if (real_read(file, &ratio[i * nk + j])) goto out;
  }
  char extra;
  if (fscanf(file, " %c", &extra) != EOF || ferror(file)) goto out;
  grid = camb_external_nonlinear_create(kh, nk, redshift, nz, ratio);
out:
  free(data);
  fclose(file);
  return grid;
}

static int print_evolution(const CmbCommand* command) {
  cmb_options_t solver = command->solver;
  solver.evolution_max_k_eta = command->max_k_eta;
  const char* text = command->evolution_epochs;
  camb_evolution_grid_t grid = {.axis = command->evolution_axis};
  real_t* values = NULL;
  int rc = 2;
  if (text) {
    grid.count = 1;
    for (const char* p = text; *p; ++p)
      if (*p == ',') ++grid.count;
    if (grid.count > SIZE_MAX / sizeof *values) return 2;
    values = malloc(grid.count * sizeof *values);
    if (!values) return 1;
    if (parse_real_list(text, values, grid.count)) goto done;
    for (size_t i = 0; i < grid.count; ++i)
      if (values[i] < 0. || (grid.axis == CAMB_TIME_CONFORMAL_MPC && values[i] == 0.)) goto done;
    grid.values = values;
    solver.evolution_grid = &grid;
  }

  rc = cmb_print_time_evolution(&solver, command->omk, command->w0, command->wa, command->evolution_k,
                                command->full_radiation, command->integrate_massive);
done:
  if (rc == 2)
    fprintf(stderr,
            "Expected positive conformal times or nonnegative "
            "redshifts, separated by commas\n");
  free(values);
  return rc;
}

static void print_progress(void* context, const char* name, size_t done, size_t count) {
  (void)context;
  fprintf(stderr, "%s  %zu/%zu\n", name, done, count);
}

static int run_cmb(int argc, char** argv, cmb_ini_t* input) {
  CmbCommand command = {
      .primordial_power =
          {
              .scalar_pivot = data.planck.pivot_mpc,
              .tensor_pivot = data.planck.pivot_mpc,
              .scalar_amplitude = data.planck.scalar_amplitude,
              .scalar_index = data.planck.scalar_index,
              .tensor_normalization = CAMB_TENSOR_AMPLITUDE,
          },
      .w0 = -1.,
      .workers = 1,
      .vector_shear = 1.,
      .solver =
          {
              .cosmology = {data.planck.hubble, data.planck.omega_b, data.planck.omega_c, data.planck.optical_depth,
                            data.planck.neutrino_mass, data.planck.neutrino_number, data.planck.helium_y, 0., 1.},
              .nuisance = "{}",
              .a_planck = 1.,
              .cancelled = stopped,
          },
  };
  camb_external_nonlinear_t* nonlinear = NULL;
  cmb_primordial_t table = {0};
  const cmb_primordial_t* primordial = NULL;
  char *self = NULL, *planck_root = NULL, *nuisance = NULL;
  int rc = 1;

  if (argc == 3 && (!strcmp(argv[2], "--help") || !strcmp(argv[2], "-h"))) return cmb_help();
  command.exponential_profile = data.camb_exp_reionization;
  command.helium_profile.redshift = data.cmb_history.helium_second_transition_z;
  command.helium_profile.width = data.cmb_history.helium_second_transition_width;
  if (parse_cmb(argc, argv, &command, input)) return 2;
  const camb_progress_t progress = {.report = print_progress};
  const camb_progress_t* previous = camb_bind_progress(command.progress ? &progress : NULL);
  CambSplinedWindow *counts_table = NULL, *lensing_table = NULL;
  camb_dark_energy_table_t* w_table = NULL;
  if (command.w_file) {
    FILE* stream = open_input(command.w_file);
    w_table = camb_dark_energy_table_read(stream);
    if (stream) fclose(stream);
    if (!w_table) {
      rc = 2;
      fprintf(stderr, "Expected rows of a and w(a), with increasing a ending at 1 in %s\n", command.w_file);
      goto out_close;
    }
    command.dark.table = w_table;
  }
  camb_dark_energy_t selected;
  if (camb_dark_energy_select(&command.dark, command.w0, command.wa, &selected)) {
    if (command.dark.kind == CAMB_DE_QUINTESSENCE)
      fprintf(stderr,
              "Invalid quintessence parameters. Supply positive f and m, "
              "n >= 1 and both peak parameters or neither.\n");
    else if (command.dark.kind == CAMB_DE_AXION)
      fprintf(stderr,
              "Axion requires w_n in [0,1], a positive zc, a fraction in "
              "[0,1) and an angle in (0,pi).\n");
    else
      fprintf(stderr,
              "Invalid dark energy model. Use unit sound speed for PPF "
              "and a non-crossing equation of state for a fluid.\n");
    rc = 2;
    goto out_close;
  }
  if (command.cosmomc_theta > 0.) {
    cmb_cosmology_t* c = &command.solver.cosmology;
    late_cosmology_t late = {c->hubble,  c->omega_b,
                             c->omega_c, c->temperature > 0. ? c->temperature : data.units.cmb_temperature_kelvin,
                             c->neff,    c->sum_mnu};

    if (late_hubble_from_cosmomc_theta(&late, command.omk, command.w0, command.wa, cmb_neutrino_settings(c),
                                       c->dark_energy, command.cosmomc_theta, &c->hubble)) {
      fprintf(stderr, "Cannot solve for H0 at the requested CosmoMC theta\n");
      goto out_close;
    }
  }
  if (command.theta_star > 0.) {
    cmb_cosmology_t trial = command.solver.cosmology;

    if (trial.temperature == 0.) trial.temperature = data.units.cmb_temperature_kelvin;
    if (camb_hubble_from_theta_star(&trial, command.omk, command.w0, command.wa, command.theta_star,
                                    &command.solver.cosmology.hubble)) {
      fprintf(stderr, "Cannot solve for H0 at the requested theta-star angle\n");
      goto out_close;
    }
  }
  /* CAMB transfer-only runs disable reionization. Retain explicit profiles
   * for users who want late Thomson drag in the matter calculation. */
  if (command.reionization_redshift_set ||
      (command.matter_power && !command.reionization_tau_set && !command.solver.exponential_reionization &&
       !command.solver.tanh_reionization_width && !command.helium_profile_set &&
       !command.solver.reionization_fraction && !command.solver.omit_helium_second))
    command.solver.cosmology.tau = 0.;
  if (command.helium_profile_set) {
    if (!command.helium_start_set)
      command.helium_profile.start_redshift =
          command.helium_profile.redshift + data.cmb_history.helium_window_sigmas * command.helium_profile.width;
    command.solver.helium_reionization = &command.helium_profile;
  }
  if (command.solver.exponential_reionization) command.solver.exponential_profile = &command.exponential_profile;
  if (command.history_only || command.evolution_k) {
    if (command.solver.cosmology.temperature == 0.)
      command.solver.cosmology.temperature = data.units.cmb_temperature_kelvin;
    rc = command.evolution_k
             ? print_evolution(&command)
             : cmb_print_history(&command.solver, command.omk, command.w0, command.wa, command.bao_redshift);
    goto out_close;
  }
  camb_source_window_t counts = {.gaussian = &command.counts};
  camb_source_window_t lensing = {.gaussian = &command.lensing};
  if (command.counts_bias_grid) {
    counts_table = read_source_bias_grid(command.counts_bias_grid);
    if (!counts_table) {
      fprintf(stderr, "Invalid source bias grid: %s\n", command.counts_bias_grid);
      goto out_close;
    }
    counts = (camb_source_window_t){.splined = counts_table};
  }
  if (command.counts_table) {
    counts_table = read_source_table(command.counts_table, command.counts.bias, 1);
    if (!counts_table) {
      fprintf(stderr, "Invalid source table: %s\n", command.counts_table);
      goto out_close;
    }
    counts = (camb_source_window_t){.splined = counts_table};
  }
  if (command.lensing_table) {
    lensing_table = read_source_table(command.lensing_table, 1., 0);
    if (!lensing_table) {
      fprintf(stderr, "Invalid source table: %s\n", command.lensing_table);
      goto out_close;
    }
    lensing = (camb_source_window_t){.splined = lensing_table};
  }
  if (command.nonlinear_ratio) {
    nonlinear = read_nonlinear_ratio(command.nonlinear_ratio);
    if (!nonlinear) {
      fprintf(stderr, "Invalid external nonlinear ratio grid: %s\n", command.nonlinear_ratio);
      goto out_close;
    }
  }
  const cmb_c_projection_t projection = {
      .workers = command.workers,
      .limber_phi_lmin = command.limber_phi_lmin,
      .acoustic_grid = command.acoustic_grid,
      .camb_max_k_eta = command.max_k_eta,
      .tensor_max_k_eta = command.tensor_max_k_eta,
      .spin_lmax = input && !input->scalars ? input->projection.spin_lmax : command.tensor_lmax,
      .accurate_bb = command.accurate_bb,
      .omit_cl_template = command.omit_cl_template,
      .sample_boost = command.sample_boost,
      .lens_template = command.lens_template,
      .print_lens_cross = command.print_lens_cross,
      .print_transfers = command.print_transfers,
      .transfer = command.transfer,
      .high_precision_transfer = input && input->projection.high_precision_transfer,
      .full_radiation = command.full_radiation,
      .integrate_massive = command.integrate_massive,
      .k_min = command.k_min,
      .k_max = command.k_max,
      .nonlinear_k_max = command.nonlinear_k_max,
      .k_count = command.k_nodes,
      .lens_lmax = command.lens_lmax,
      .use_sampled_limit = command.use_sampled_limit,
      .tensors = command.tensors,
      .halofit = command.halofit,
      .lensing_amplitude = command.lensing_amplitude,
      .lensing_amplitude_set = command.lensing_amplitude_set,
      .feedback = command.feedback,
      .w0 = command.w0,
      .wa = command.wa,
      .omk = command.omk,
      .external_nonlinear = nonlinear,
      .power_law = command.power_law ? &command.primordial_power : NULL,
  };
  command.solver.c_projection = &projection;
  int planck_likelihood = command.solver.planck_low || command.solver.planck_lensing || command.solver.planck_plik;

  if (command.planck_layout) {
    rc = cmb_print_planck_layout(&command.solver);
    goto out_close;
  }
  if (planck_likelihood && !command.planck && !getenv("PLANCK_ROOT")) {
    self = self_path();
    if (!self) goto out_close;
  }
  if (planck_likelihood) {
    const char* planck_dir = command.planck ? command.planck : getenv("PLANCK_ROOT");

    planck_root = planck_dir ? suffix_path(planck_dir, "/baseline/plc_3.0")
                             : sibling_path(self, "../obj/planck_data/baseline/plc_3.0");
    if (!planck_root || verify_planck_products(planck_root, &command.solver)) {
      fprintf(stderr, "Extracted Planck PR3 data failed verification\n");
      goto out_close;
    }
    if (command.nuisance_file) {
      nuisance = read_nuisance_file(command.nuisance_file);
      if (!nuisance) {
        fprintf(stderr, "Cannot read the Planck nuisance JSON file\n");
        goto out_close;
      }
      command.solver.nuisance = nuisance;
    }
    command.solver.planck_root = planck_root;
  }
  if (command.score_vector) {
    rc = cmb_print_planck_vector(&command.solver, command.score_vector);
    goto out_close;
  }
  if (command.score_file) {
    rc = cmb_print_planck_file(&command.solver, command.score_file);
    goto out_close;
  }
  if (command.primordial_file) {
    FILE* stream = open_input(command.primordial_file);
    int failed = !stream || cmb_primordial_read(stream, &table);
    if (stream) fclose(stream);
    if (failed) {
      fprintf(stderr, "Invalid primordial power table: %s\n", command.primordial_file);
      goto out_close;
    }
    primordial = &table;
  }
  if (command.solver.cosmology.temperature == 0.)
    command.solver.cosmology.temperature = data.units.cmb_temperature_kelvin;
  /* Scalar CMB sources and matter transfers share one evolution. A pure
   * spin calculation has no scalar source grid, so solve its matter request
   * separately, just as for a transfer-only input. */
  if (command.transfer && (command.matter_power || command.tensor_only || command.vectors)) {
    rc = cmb_print_transfer_profile(&command.solver, primordial);
    if (rc || command.matter_power) goto out_close;
  }
  if (command.tensor_only)
    rc = cmb_print_tensors(&command.solver, primordial);
  else if (command.vectors)
    rc = cmb_print_vectors(&command.solver, primordial, command.vector_shear, command.magnetic_stress);
  else if (command.line_21cm)
    rc = cmb_print_21cm(&command.solver, primordial, projection.power_law, &command.line,
                        command.cross_line.sigma > 0. ? &command.cross_line : NULL, command.k_min, command.k_max,
                        command.k_nodes, command.w0, command.wa, command.line_terms);
  else if (command.source_windows)
    rc = cmb_print_windows(&command.solver, primordial, projection.power_law, &counts, &lensing, &command.count_terms,
                           command.k_min, command.k_max, command.k_nodes, command.w0, command.wa);
  else if (command.matter_power)
    rc = cmb_print_matter_power(&command.solver, primordial, command.matter_redshift, command.second_order,
                                command.sigma_radius);
  else
    rc = cmb_print_c_scalar_grids(&command.solver, primordial, command.coarse, command.coarse_count);
out_close:
  camb_bind_progress(previous);
  camb_dark_energy_table_free(w_table);
  camb_external_nonlinear_free(nonlinear);
  camb_splined_window_free(lensing_table);
  camb_splined_window_free(counts_table);
  cmb_primordial_release(&table);
  free(nuisance);
  free(planck_root);
  free(self);
  return rc;
}

static int cmb_cli(int argc, char** argv) {
  cmb_ini_t* input = NULL;
  if (argc > 2 && !strcmp(argv[2], "--ini")) {
    if (argc < 4) {
      fprintf(stderr, "Expected a CAMB input file after --ini\n");
      return 2;
    }
    input = cmb_ini_read(argv[3], stderr);
    if (!input) return 2;
  }
  int rc = run_cmb(argc, argv, input);
  cmb_ini_free(input);
  return rc;
}

static int show_help(void) {
  usage();
  return 0;
}

static int show_version(void) {
  printf("flow " PROJECT_VERSION " (C, " REAL_NAME ", %d output digits)\n", REPORT_DIGITS);
  return 0;
}

static const struct {
  const char* name;
  int (*handler)(int argc, char** argv);
  int (*no_args)(void);
} commands[] = {
    {"cmb", cmb_cli, NULL},
    {"late-background", late_cli, NULL},
    {"saha-equilibrium", saha_cli, NULL},
    {"recombination", recombination_cli, NULL},
    {"build-check", NULL, build_check_cli},
    {"background-check", NULL, late_check_cli},
    {"help", NULL, show_help},
    {"--help", NULL, show_help},
    {"-h", NULL, show_help},
    {"--version", NULL, show_version},
};

static int cli(int argc, char** argv) {
  if (argc < 2) {
    usage();
    return 2;
  }
  for (size_t i = 0; i < sizeof commands / sizeof commands[0]; ++i) {
    if (strcmp(argv[1], commands[i].name)) continue;
    if (argc == 3 && !strcmp(argv[2], "--help") && commands[i].handler != cmb_cli) return show_help();
    if (commands[i].handler) return commands[i].handler(argc, argv);
    if (argc == 2) return commands[i].no_args();
    fprintf(stderr, "%s takes no arguments\n", argv[1]);
    return 2;
  }
  fprintf(stderr, "Unknown command '%s'. See 'flow help'.\n", argv[1]);
  return 2;
}

#ifdef _WIN32
int wmain(int argc, wchar_t** argv) {
  char** args = calloc((size_t)argc + 1, sizeof *args);
  if (!args) return 1;
  int rc = 1;
  for (int i = 0; i < argc; ++i)
    if (!(args[i] = utf8(argv[i]))) goto end;
  if (!SetConsoleCtrlHandler(on_console, TRUE)) goto end;
  camb_bind_cancel_flag(&interrupted);
  rc = cli(argc, args);
  SetConsoleCtrlHandler(on_console, FALSE);
end:
  for (int i = 0; i < argc; ++i) free(args[i]);
  free(args);
  return rc;
}
#else
int main(int argc, char** argv) {
  struct sigaction sa = {0};
  sa.sa_handler = on_signal;
  sigemptyset(&sa.sa_mask);
  if (sigaction(SIGINT, &sa, NULL) || sigaction(SIGTERM, &sa, NULL)) return 1;
  camb_bind_cancel_flag(&interrupted);
  return cli(argc, argv);
}
#endif
