/* Map CAMB 1.6.6 physical inputs directly to the C solver. */
#include <camb/camb_ini.h>
#include <camb/camb_sampling.h>
#include <cmb/cmb_ini.h>
#include <equations.h>
#include <helpers/file.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

static real_t required_real(camb_ini_t* ini, const char* key) {
  real_t x = camb_ini_real(ini, key, NAN);
  if (!real_isfinite(x)) camb_ini_error(ini, key, "Missing physical input");
  return x;
}

static void require_logical(camb_ini_t* ini, const char* key, int supported) {
  if (camb_ini_logical(ini, key, supported) != supported)
    camb_ini_error(ini, key, "Unsupported setting for the CMB solver");
}

static void require_integer(camb_ini_t* ini, const char* key, int supported) {
  if (camb_ini_integer(ini, key, supported) != supported)
    camb_ini_error(ini, key, "Unsupported setting for the CMB solver");
}

static void neutrinos(camb_ini_t* ini, cmb_ini_t* m) {
  camb_neutrino_density_t* d = &m->density;
  cmb_cosmology_t* c = &m->options.cosmology;
  d->omega_nu = required_real(ini, "omnuh2");
  d->massless = required_real(ini, "massless_neutrinos");
  d->share_delta_neff = camb_ini_logical(ini, "share_delta_neff", 1);
  int states = camb_ini_integer(ini, "nu_mass_eigenstates", 1);
  if (states < 0 || states > CAMB_MAX_NU_STATES) {
    camb_ini_error(ini, "nu_mass_eigenstates", "Unsupported number of mass groups");
    return;
  }
  real_t species[CAMB_MAX_NU_STATES] = {0};
  real_t weights[CAMB_MAX_NU_STATES] = {0};
  real_t fractions[CAMB_MAX_NU_STATES] = {1.};
  if (camb_ini_array(ini, "massive_neutrinos", species, states ? (size_t)states : 1)) return;
  if (!states && species[0] != 0.) {
    camb_ini_error(ini, "massive_neutrinos", "A nonzero multiplicity needs a mass group");
    return;
  }
  if (states == 1 && species[0] == 0.) states = 0;
  d->count = (unsigned)states;
  const char* deg = camb_ini_text(ini, "nu_mass_degeneracies", NULL);
  const char* frac = camb_ini_text(ini, "nu_mass_fractions", NULL);
  if (states && !d->share_delta_neff && (!deg || !*deg))
    camb_ini_error(ini, "nu_mass_degeneracies", "Missing individual degeneracies");
  if (states && !d->share_delta_neff && camb_ini_array(ini, "nu_mass_degeneracies", weights, d->count)) return;
  if ((states > 1 || (states && frac && *frac)) && camb_ini_array(ini, "nu_mass_fractions", fractions, d->count))
    return;
  real_t total = 0.;
  for (unsigned j = 0; j < d->count; ++j) {
    total += fractions[j];
    if (species[j] != real_floor(species[j]) || species[j] < 1. || species[j] > UINT_MAX) {
      camb_ini_error(ini, "massive_neutrinos", "Expected positive integer multiplicities");
      return;
    }
    d->group[j].species = (unsigned)species[j];
    d->group[j].degeneracy = weights[j];
    d->group[j].fraction = fractions[j];
  }
  if (d->count && d->omega_nu >= data.camb_neutrino.density_cutoff &&
      real_fabs(total - 1.) > data.camb_neutrino.mass_fraction_tolerance)
    camb_ini_error(ini, "nu_mass_fractions", "Mass fractions must add up to one");
  if (camb_neutrino_from_density(d, c->temperature, &m->partition, &c->sum_mnu, &c->neff))
    camb_ini_error(ini, "omnuh2", "Invalid neutrino density, group fractions or degeneracies");
  c->neutrino_hierarchy = CAMB_NU_EXPLICIT;
  c->neutrino_partition = &m->partition;
}

static void recombination(camb_ini_t* ini, cmb_ini_t* m) {
  if (!camb_ini_matches(ini, "recombination_model", "recfast", 1))
    camb_ini_error(ini, "recombination_model", "Expected RECFAST");
  camb_recfast_options_t* r = &m->recfast;
  *r = camb_recfast_defaults();
  r->hydrogen_correction = camb_ini_logical(ini, "RECFAST_Hswitch", r->hydrogen_correction);
  r->helium_switch = camb_ini_integer(ini, "RECFAST_Heswitch", r->helium_switch);
  r->hydrogen_fudge = camb_ini_real(ini, "RECFAST_fudge", r->hydrogen_fudge);
  r->helium_fudge = camb_ini_real(ini, "RECFAST_fudge_He", r->helium_fudge);
  r->amplitude[0] = camb_ini_real(ini, "AGauss1", r->amplitude[0]);
  r->amplitude[1] = camb_ini_real(ini, "AGauss2", r->amplitude[1]);
  r->center[0] = camb_ini_real(ini, "zGauss1", r->center[0]);
  r->center[1] = camb_ini_real(ini, "zGauss2", r->center[1]);
  r->width[0] = camb_ini_real(ini, "wGauss1", r->width[0]);
  r->width[1] = camb_ini_real(ini, "wGauss2", r->width[1]);
  if (!camb_recfast_options_valid(r)) camb_ini_error(ini, "recombination_model", "Invalid RECFAST rates or switches");
  m->options.cosmology.recfast = r;
}

static void reionization(camb_ini_t* ini, cmb_ini_t* m) {
  cmb_options_t* o = &m->options;
  int enabled = camb_ini_logical(ini, "reionization", 1);
  int use_tau = camb_ini_logical(ini, "re_use_optical_depth", 1);
  m->use_redshift = enabled && !use_tau;
  real_t tau = camb_ini_real(ini, "re_optical_depth", NAN);
  real_t z = camb_ini_real(ini, "re_redshift", NAN);
  real_t width = camb_ini_real(ini, "re_delta_redshift", data.cmb_history.default_tanh_width);
  m->ionization_fraction = camb_ini_real(ini, "re_ionization_frac", -1.);
  m->helium.redshift = camb_ini_real(ini, "re_helium_redshift", data.cmb_history.helium_second_transition_z);
  m->helium.width = camb_ini_real(ini, "re_helium_delta_redshift", data.cmb_history.helium_second_transition_width);
  m->helium.start_redshift = camb_ini_real(
      ini, "re_helium_redshiftstart", m->helium.redshift + data.cmb_history.helium_window_sigmas * m->helium.width);
  if (!enabled) return;
  if (m->use_redshift) {
    if (!(z >= 0. && z <= data.cmb_history.reionization_max_z))
      camb_ini_error(ini, "re_redshift", "Missing or invalid reionization redshift");
    o->fixed_reionization_redshift = z;
  } else {
    if (!(tau >= 0. && tau < 1.)) camb_ini_error(ini, "re_optical_depth", "Missing or invalid optical depth");
    o->cosmology.tau = tau;
  }
  if (!(width >= data.cmb_history.min_tanh_width && width <= data.cmb_history.max_tanh_width))
    camb_ini_error(ini, "re_delta_redshift", "Invalid reionization width");
  o->tanh_reionization_width = width;
  o->helium_reionization = &m->helium;
  if (m->ionization_fraction != -1.) {
    if (!(m->ionization_fraction >= 0. && m->ionization_fraction <= data.cmb_history.max_ionized_fraction))
      camb_ini_error(ini, "re_ionization_frac", "Invalid ionization fraction");
    o->reionization_fraction = &m->ionization_fraction;
  }
}

static void dark_energy(camb_ini_t* ini, cmb_ini_t* m) {
  camb_dark_energy_options_t* d = &m->dark;
  m->options.cosmology.dark_energy = d;
  d->sound_speed2 = camb_ini_real(ini, "cs2_lam", 1.);
  d->quintessence = data.camb_quintessence;
  if (camb_ini_matches(ini, "dark_energy_model", "fluid", 1))
    d->kind = CAMB_DE_FLUID;
  else if (camb_ini_matches(ini, "dark_energy_model", "ppf", 0))
    d->kind = CAMB_DE_PPF;
  else if (camb_ini_matches(ini, "dark_energy_model", "AxionEffectiveFluid", 0)) {
    d->kind = CAMB_DE_AXION;
    d->axion.w_n = required_real(ini, "AxionEffectiveFluid_w_n");
    d->axion.fraction = required_real(ini, "AxionEffectiveFluid_fde_zc");
    d->axion.redshift = required_real(ini, "AxionEffectiveFluid_zc");
    d->axion.angle = camb_ini_real(ini, "AxionEffectiveFluid_theta_i", data.math.half_pi);
  } else if (camb_ini_matches(ini, "dark_energy_model", "EarlyQuintessence", 0)) {
    d->kind = CAMB_DE_QUINTESSENCE;
  } else {
    camb_ini_error(ini, "dark_energy_model", "Unknown dark energy model");
  }
  int tabulated = camb_ini_logical(ini, "use_tabulated_w", 0);
  real_t w = camb_ini_real(ini, "w", -1.);
  real_t wa = camb_ini_real(ini, "wa", 0.);
  m->projection.w0 = -1.;
  if (d->kind == CAMB_DE_FLUID || d->kind == CAMB_DE_PPF) {
    if (tabulated) {
      char* path = camb_ini_path(ini, "wafile");
      FILE* file = path ? open_input(path) : NULL;
      if (file) {
        d->table = m->table = camb_dark_energy_table_read(file);
        fclose(file);
      }
      free(path);
      if (!d->table) camb_ini_error(ini, "wafile", "Cannot read the table of a and w(a)");
    } else {
      m->projection.w0 = w;
      m->projection.wa = wa;
    }
  } else if (tabulated) {
    camb_ini_error(ini, "use_tabulated_w", "This model computes its own equation of state");
  }
}

/* CAMB accepts a single power spectrum, with either bare keys or an index
 * of one. Reject conflicting spellings rather than choosing an amplitude. */
static real_t spectrum_input(camb_ini_t* ini, const char* key, real_t fallback) {
  enum { indexed_name_capacity = 64 };
  char indexed[indexed_name_capacity];
  int length = snprintf(indexed, sizeof indexed, "%s(1)", key);
  if (length < 0 || (size_t)length >= sizeof indexed) {
    camb_ini_error(ini, key, "Invalid spectrum key");
    return fallback;
  }
  if (camb_ini_text(ini, indexed, NULL)) {
    if (camb_ini_text(ini, key, NULL)) camb_ini_error(ini, key, "Repeated single-spectrum input");
    key = indexed;
  }
  return real_isfinite(fallback) ? camb_ini_real(ini, key, fallback) : required_real(ini, key);
}

static void initial_power(camb_ini_t* ini, cmb_ini_t* m) {
  require_integer(ini, "initial_power_num", 1);
  camb_initial_power_law_t* power = &m->primordial;
  const real_t pivot = data.planck.pivot_mpc;
  power->scalar_pivot = camb_ini_real(ini, "pivot_scalar", pivot);
  power->tensor_pivot = camb_ini_real(ini, "pivot_tensor", pivot);
  power->scalar_index = spectrum_input(ini, "scalar_spectral_index", NAN);
  power->scalar_running = spectrum_input(ini, "scalar_nrun", 0.);
  power->scalar_second_running = spectrum_input(ini, "scalar_nrunrun", 0.);
  power->scalar_amplitude = spectrum_input(ini, "scalar_amp", 1.);
  power->tensor_normalization = camb_ini_integer(ini, "tensor_parameterization", CAMB_TENSOR_INDEPENDENT_TILT);
  int amplitude = power->tensor_normalization == CAMB_TENSOR_AMPLITUDE;
  real_t nt = spectrum_input(ini, "tensor_spectral_index", m->tensors ? NAN : 0.);
  real_t running = spectrum_input(ini, "tensor_nrun", 0.);
  real_t at = spectrum_input(ini, "tensor_amp", m->tensors && amplitude ? NAN : 0.);
  real_t ratio = spectrum_input(ini, "initial_ratio", m->tensors && !amplitude ? NAN : 0.);
  if (m->tensors) {
    if (power->tensor_normalization < CAMB_TENSOR_INDEPENDENT_TILT ||
        power->tensor_normalization > CAMB_TENSOR_AMPLITUDE)
      camb_ini_error(ini, "tensor_parameterization", "Unknown tensor normalization");
    power->tensor_index = nt;
    power->tensor_running = running;
    power->tensor_ratio = amplitude ? 0. : ratio;
    power->tensor_amplitude = amplitude ? at : 0.;
  }
  if (power->scalar_pivot <= 0. || power->tensor_pivot <= 0. || power->scalar_amplitude <= 0. ||
      power->tensor_ratio < 0. || power->tensor_amplitude < 0.)
    camb_ini_error(ini, "initial_power_num", "Invalid primordial amplitudes or pivot scales");
  m->projection.power_law = power;

  enum { linear_combination, adiabatic };
  int mode = camb_ini_integer(ini, "initial_condition", adiabatic);
  if (mode == linear_combination && (m->scalars || m->projection.transfer)) {
    if (camb_ini_array(ini, "initial_vector", m->initial_weights, CAMB_SCALAR_INITIAL_COUNT)) return;
    m->initial.weights = m->initial_weights;
  } else if (mode < adiabatic || mode > CAMB_SCALAR_INITIAL_COUNT) {
    camb_ini_error(ini, "initial_condition", "Unknown scalar initial condition");
  } else {
    m->initial.mode = (camb_scalar_initial_mode_t)(mode - adiabatic);
    camb_ini_text(ini, "initial_vector", NULL);
  }
  if (mode != adiabatic && (m->scalars || m->projection.transfer)) m->options.scalar_initial = &m->initial;
}

/* CAMB 1.6.6 and Flow use different orderings for the historical fits. */
static void nonlinear_models(camb_ini_t* ini, cmb_ini_t* m, int lensing) {
  const camb_halofit_version_t fit[] = {0,
                                        CAMB_HALOFIT_SMITH,
                                        CAMB_HALOFIT_BIRD,
                                        CAMB_HALOFIT_PEACOCK,
                                        CAMB_HALOFIT_TAKAHASHI,
                                        CAMB_HALOFIT_MEAD2016,
                                        CAMB_HALOFIT_VANILLA,
                                        CAMB_HALOFIT_CASARINI,
                                        CAMB_HALOFIT_MEAD2015,
                                        CAMB_HALOFIT_MEAD2020,
                                        CAMB_HALOFIT_MEAD2020_FEEDBACK};
  enum { linear, matter, lens, both, default_mead2020 = 9 };
  int mode = camb_ini_integer(ini, "do_nonlinear", linear);
  int model = camb_ini_integer(ini, "halofit_version", default_mead2020);
  real_t log_t = camb_ini_real(ini, "HMcode_logT_AGN", 0.);
  if (mode < linear || mode > both) camb_ini_error(ini, "do_nonlinear", "Unknown nonlinear selection");
  int use_lens = lensing && (mode == lens || mode == both);
  int use_matter = m->projection.transfer && (mode == matter || mode == both);
  if (!use_lens && !use_matter) return;
  if (model <= 0 || (size_t)model >= sizeof fit / sizeof *fit) {
    camb_ini_error(ini, "halofit_version", "Unknown nonlinear model");
    return;
  }
  if (use_lens) m->projection.halofit = fit[model];
  if (use_matter) m->transfer.halofit = fit[model];
  if (fit[model] == CAMB_HALOFIT_MEAD2020_FEEDBACK) m->projection.feedback.log_agn_temperature = log_t;
}

static void projection(camb_ini_t* ini, cmb_ini_t* m) {
  cmb_c_projection_t* p = &m->projection;
  cmb_options_t* o = &m->options;
  require_integer(ini, "l_min", 2);
  int last_scalar = camb_ini_integer(ini, "l_max_scalar", 0);
  int last_tensor = camb_ini_integer(ini, "l_max_tensor", 0);
  if ((m->scalars || m->vectors) && (last_scalar < 2 || last_scalar > ANGULAR_GRID_MAX_ELL))
    camb_ini_error(ini, "l_max_scalar", "Missing or out-of-range scalar limit");
  if (m->tensors && (last_tensor < 2 || last_tensor > ANGULAR_GRID_MAX_ELL))
    camb_ini_error(ini, "l_max_tensor", "Missing or out-of-range tensor limit");
  enum { curved_sky = 1 };
  int lensing = camb_ini_logical(ini, "do_lensing", 0) && m->scalars;
  int method = camb_ini_integer(ini, "lensing_method", curved_sky);
  if (lensing && method != curved_sky) camb_ini_error(ini, "lensing_method", "Only curved-sky remapping is available");
  const real_t default_scalar_phase_per_ell = 2.;
  real_t scalar_phase = camb_ini_real(ini, "k_eta_max_scalar", default_scalar_phase_per_ell * last_scalar);
  real_t tensor_phase = camb_ini_real(ini, "k_eta_max_tensor", equation_camb_tensor_phase(last_tensor));
  int magnetic = camb_ini_integer(ini, "vector_mode", 0);
  int accurate_bb = camb_ini_logical(ini, "accurate_BB", 0);
  real_t amplitude = camb_ini_real(ini, "Alens", 1.);
  p->workers = 1;
  p->spin_lmax = m->vectors ? last_scalar : m->tensors ? last_tensor : 0;
  p->camb_max_k_eta = m->scalars || m->vectors ? scalar_phase : tensor_phase;
  o->lmax = m->scalars || m->vectors ? last_scalar : last_tensor;
  if (p->camb_max_k_eta < o->lmax || p->camb_max_k_eta > data.camb_sampling.maximum_phase)
    camb_ini_error(ini, m->scalars || m->vectors ? "k_eta_max_scalar" : "k_eta_max_tensor",
                   "Phase limit outside the supported band");
  if (m->vectors) {
    if (magnetic != 0 && magnetic != 1) camb_ini_error(ini, "vector_mode", "Expected regular or magnetic vector mode");
    m->vector_shear = magnetic ? 0. : 1.;
    m->magnetic_stress = magnetic ? -1. : 0.;
  }
  if (m->scalars) {
    p->lens_lmax = last_scalar;
    p->lens_template = 1;
    p->lensing_amplitude_set = 1;
    p->lensing_amplitude = lensing ? amplitude : 0.;
    p->accurate_bb = lensing && accurate_bb;
    p->limber_phi_lmin = equation_cmb_limber_start(o->cosmology.accuracy);
    if (lensing) {
      camb_sampling_options_t sampling = {.accuracy = o->cosmology.accuracy,
                                          .sample_boost = p->sample_boost,
                                          .omit_cl_template = p->omit_cl_template,
                                          .fast_reionization = o->cosmology.fast_reionization};
      /* A curved model's final output limit depends on its history.
       * Keep an initial band estimate until the multipole grid exists. */
      p->use_sampled_limit = 1;
      o->lmax = camb_sampling_lensed_limit(last_scalar, sampling);
      if (!o->lmax) camb_ini_error(ini, "l_max_scalar", "Lensed band needs more scalar multipoles");
    }
    if (m->tensors) {
      p->tensors = 1;
      p->tensor_max_k_eta = tensor_phase;
      if (tensor_phase < last_tensor || tensor_phase > data.camb_sampling.maximum_phase)
        camb_ini_error(ini, "k_eta_max_tensor", "Invalid tensor phase limit");
    }
  }
  nonlinear_models(ini, m, lensing);
  if (!m->scalars && !m->vectors && !m->tensors) {
    p->camb_max_k_eta = 0.;
    o->lmax = 0;
  }
}

static void accuracy(camb_ini_t* ini, cmb_ini_t* m) {
  real_t boost = camb_ini_real(ini, "accuracy_boost", 1.);
  if (!(boost >= CAMB_MIN_BOOST && boost <= CAMB_MAX_BOOST))
    camb_ini_error(ini, "accuracy_boost", "Accuracy outside supported range");
  real_t hierarchy = camb_ini_real(ini, "l_accuracy_boost", 1.);
  real_t sample = camb_ini_real(ini, "l_sample_boost", 1.);
  if (!(hierarchy >= CAMB_MIN_BOOST && hierarchy <= CAMB_MAX_BOOST))
    camb_ini_error(ini, "l_accuracy_boost", "Hierarchy boost outside supported range");
  if (!(sample >= CAMB_MIN_BOOST))
    camb_ini_error(ini, "l_sample_boost", "Multipole sampling boost must be at least one");
  m->options.cosmology.accuracy = boost;
  m->options.cosmology.hierarchy_boost = hierarchy;
  m->projection.sample_boost = sample;
  m->options.cosmology.fast_polarization = !camb_ini_logical(ini, "accurate_polarization", 1);
  m->options.cosmology.fast_reionization = !camb_ini_logical(ini, "accurate_reionization", 1);
  int use_template = camb_ini_logical(ini, "use_cl_spline_template", 1);
  m->projection.omit_cl_template = !use_template || m->options.scalar_initial != NULL;
  m->projection.full_radiation = !camb_ini_logical(ini, "do_late_rad_truncation", 1);
  enum { integrate, truncate, approximate, best };
  int mode = camb_ini_integer(ini, "massive_nu_approx", best);
  if (mode != integrate && mode != truncate && mode != best)
    camb_ini_error(ini, "massive_nu_approx", "Expected integration, truncation or best");
  m->projection.integrate_massive = mode == integrate;
}

static void transfer_outputs(camb_ini_t* ini, cmb_ini_t* m) {
  m->projection.high_precision_transfer = camb_ini_logical(ini, "transfer_high_precision", 0);
  int enabled = camb_ini_logical(ini, "get_transfer", 0);
  camb_transfer_request_t* r = &m->transfer;
  int per_log = camb_ini_integer(ini, "transfer_k_per_logint", 0);
  int count = camb_ini_integer(ini, "transfer_num_redshifts", enabled ? 1 : 0);
  int field = camb_ini_integer(ini, "transfer_power_var", CAMB_TRANSFER_TOTAL);
  r->k_max_h_mpc = camb_ini_real(ini, "transfer_kmax", 0.);
  r->accurate_massive = camb_ini_logical(ini, "accurate_massive_neutrino_transfers", 0);
  r->interpolate = camb_ini_logical(ini, "transfer_interp_matterpower", 1);
  if (count < enabled || count > CAMB_MAX_TRANSFER_REDSHIFTS) {
    camb_ini_error(ini, "transfer_num_redshifts", "Invalid number of matter epochs");
    return;
  }
  if (enabled && !(r->k_max_h_mpc > 0.)) camb_ini_error(ini, "transfer_kmax", "Expected a positive k limit in h/Mpc");
  if (per_log < 0) camb_ini_error(ini, "transfer_k_per_logint", "Expected a nonnegative sampling density");
  if (field <= CAMB_TRANSFER_K_H || field > CAMB_TRANSFER_V_BARYON_CDM)
    camb_ini_error(ini, "transfer_power_var", "Expected a CAMB transfer field");
  r->per_log = (unsigned)per_log;
  r->field = (camb_transfer_field_t)field;
  for (int j = 0; j < count; ++j) {
    enum { indexed_key_capacity = 48 };
    char key[indexed_key_capacity];
    snprintf(key, sizeof key, "transfer_redshift(%d)", j + 1);
    real_t z = camb_ini_real(ini, key, 0.);
    if (enabled && (!(z >= 0.) || (j && z >= r->redshift[j - 1])))
      camb_ini_error(ini, key, "Redshifts must be nonnegative and strictly decreasing");
    r->redshift[j] = z;
    /* Flow writes both products to the selected JSONL stream. */
    snprintf(key, sizeof key, "transfer_filename(%d)", j + 1);
    camb_ini_text(ini, key, NULL);
    snprintf(key, sizeof key, "transfer_matterpower(%d)", j + 1);
    camb_ini_text(ini, key, NULL);
  }
  if (enabled) {
    r->count = (size_t)count;
    m->projection.transfer = r;
  }
}

static void selections(camb_ini_t* ini, cmb_ini_t* m) {
  if (!camb_ini_matches(ini, "version_check", "1.6.6", 1)) camb_ini_error(ini, "version_check", "Expected CAMB 1.6.6");
  m->scalars = camb_ini_logical(ini, "get_scalar_cls", 1);
  m->vectors = camb_ini_logical(ini, "get_vector_cls", 0);
  m->tensors = camb_ini_logical(ini, "get_tensor_cls", 0);
  if (m->vectors && (m->scalars || m->tensors))
    camb_ini_error(ini, "get_vector_cls", "Vector modes must be calculated alone");
  transfer_outputs(ini, m);
  if (!m->scalars && !m->vectors && !m->tensors) {
    if (!m->projection.transfer) camb_ini_error(ini, "get_scalar_cls", "No spectra or matter transfers requested");
    camb_ini_logical(ini, "want_CMB", 0);
  } else
    require_logical(ini, "want_CMB", 1);
  require_logical(ini, "use_physical", 1);
  require_integer(ini, "num_redshiftwindows", 0);
  require_logical(ini, "Do21cm", 0);
  require_logical(ini, "evolve_baryon_cs", 0);
  require_logical(ini, "evolve_delta_xe", 0);
  require_logical(ini, "evolve_delta_ts", 0);
  require_logical(ini, "do_lensing_bispectrum", 0);
  require_logical(ini, "do_primordial_bispectrum", 0);

  /* These settings govern output files, inactive transfer/window terms or
   * the CAMB driver. Flow always uses explicit workers and JSONL output. */
  static const char* const driver_keys[] = {"output_root",
                                            "output_file_headers",
                                            "CMB_outputscale",
                                            "feedback_level",
                                            "number_of_threads",
                                            "derived_parameters",
                                            "scalar_output_file",
                                            "tensor_output_file",
                                            "vector_output_file",
                                            "total_output_file",
                                            "lensed_output_file",
                                            "lensed_total_output_file",
                                            "lens_potential_output_file",
                                            "scalar_covariance_output_file",
                                            "limber_windows",
                                            "limber_phiphi",
                                            "want_CMB_lensing"};
  for (size_t j = 0; j < sizeof driver_keys / sizeof *driver_keys; ++j) camb_ini_text(ini, driver_keys[j], NULL);
}

void cmb_ini_free(cmb_ini_t* model) {
  if (!model) return;
  camb_dark_energy_table_free(model->table);
  free(model);
}

cmb_ini_t* cmb_ini_read(const char* path, FILE* errors) {
  camb_ini_t* ini = camb_ini_open(path, errors);
  if (!ini) return NULL;
  cmb_ini_t* m = calloc(1, sizeof *m);
  if (!m) {
    camb_ini_close(ini);
    return NULL;
  }
  m->options.c_projection = &m->projection;
  m->options.a_planck = 1.;
  m->options.nuisance = "{}";
  selections(ini, m);
  cmb_cosmology_t* c = &m->options.cosmology;
  c->hubble = required_real(ini, "hubble");
  c->omega_b = required_real(ini, "ombh2");
  c->omega_c = required_real(ini, "omch2");
  m->projection.omk = required_real(ini, "omk");
  c->temperature = camb_ini_real(ini, "temp_cmb", data.units.cmb_temperature_kelvin);
  const real_t camb_default_helium = REAL_C(.24);
  c->helium_y = camb_ini_real(ini, "helium_fraction", camb_default_helium);
  if (m->projection.omk != 0. && m->vectors) camb_ini_error(ini, "omk", "Vector modes require flat geometry");
  if (!(c->hubble > 0. && c->omega_b > 0. && c->omega_c > 0. && c->helium_y >= 0. &&
        c->helium_y <= data.late_grid.max_helium_y))
    camb_ini_error(ini, "hubble", "Invalid expansion rate or physical densities");
  neutrinos(ini, m);
  recombination(ini, m);
  reionization(ini, m);
  dark_energy(ini, m);
  initial_power(ini, m);
  accuracy(ini, m);
  if (camb_ini_ok(ini)) projection(ini, m);
  if (m->vectors && (m->partition.count || m->projection.w0 != -1. || m->projection.wa || m->table ||
                     m->dark.kind == CAMB_DE_AXION || m->dark.kind == CAMB_DE_QUINTESSENCE))
    camb_ini_error(ini, "get_vector_cls", "Vector modes require massless neutrinos and Lambda CDM");
  if (camb_ini_check_used(ini)) {
    cmb_ini_free(m);
    m = NULL;
  }
  camb_ini_close(ini);
  return m;
}
