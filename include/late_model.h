#ifndef LATE_MODEL_H
#define LATE_MODEL_H

/* Internal expansion model shared by the background and rate solver. */
#include <camb/camb_dark_energy.h>
#include <camb/camb_neutrino.h>
#include <constants.h>
#include <helpers/real.h>
#include <late_background.h>

typedef struct {
  late_cosmology_t c;
  late_summary_t s;
  const camb_neutrino_background_t* thermal; /* Borrowed, immutable. */
  real_t omega_m, omega_curvature;
  camb_neutrino_partition_t neutrinos;
  real_t mass_ratio[CAMB_MAX_NU_STATES];
  real_t relativistic_density[CAMB_MAX_NU_STATES];
  camb_dark_energy_t dark_energy;
} late_model_t;

int late_model_init(const late_cosmology_t* c, size_t size, late_model_t* model);
int late_model_init_curved(const late_cosmology_t* c, size_t size, real_t omk, real_t w0, real_t wa,
                           late_model_t* model);
/* CMB variants share one initialized expansion model for geometry,
 * thermodynamics and perturbations. The versioned late API still
 * defaults to one massive species and retains its original layout. */
void late_neutrino_thermal(const late_model_t* m, real_t y, real_t* rho, real_t* p);
/** Borrow the already resolved model from the same CMB history. The caller
 * retains that history until the last background evaluation. */
int late_model_init_resolved(const late_cosmology_t* c, size_t size, real_t omk, camb_neutrino_settings_t settings,
                             const camb_dark_energy_t* resolved, late_model_t* model);
/** For quintessence, release model->dark_energy after use or transfer
 * ownership to a cmb_history_t. Other variants have no owned allocations. */
int late_model_init_neutrinos(const late_cosmology_t* c, size_t size, real_t omk, real_t w0, real_t wa,
                              camb_neutrino_settings_t settings, const camb_dark_energy_options_t* dark_energy,
                              late_model_t* model);
int late_model_background(const late_model_t* model, real_t omk, const real_t* a, size_t n, late_summary_t* summary,
                          late_point_t* out);
int late_model_cosmomc_theta(const late_model_t* model, real_t omk, real_t* theta);
int late_model_distances(const late_model_t* model, real_t omk, real_t z, camb_background_distances_t* out);
int late_model_equality(const late_model_t* model, camb_matter_radiation_equality_t* out);
int late_hubble_from_cosmomc_theta(const late_cosmology_t* c, real_t omk, real_t w0, real_t wa,
                                   camb_neutrino_settings_t settings, const camb_dark_energy_options_t* dark_energy,
                                   real_t theta, real_t* hubble);
int late_axis_invalid(const real_t* a, size_t count);
/** Conformal distance derivative d eta / da in Mpc. */
real_t late_deta_da(const late_model_t* model, real_t a);
real_t late_hubble_s(const late_model_t* model, real_t a);
/** Use a matching background for conformal-time integration when available.
 * Pass NULL to integrate directly in scale factor. */
int camb_late_thermodynamics_model(const late_model_t* model, real_t helium_y, const real_t* a, const real_t* xe,
                                   const real_t* tb, size_t count, const late_point_t* background, thermo_point_t* out);

/** Find H0 in [10,100] for an angle evaluator. Publish H0 only on success. */
int camb_hubble_from_angle(int (*evaluate)(const void*, real_t, real_t*), const void* context, real_t theta,
                           real_t* hubble);

#endif
