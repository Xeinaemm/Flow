#ifndef CAMB_TRANSFER_H
#define CAMB_TRANSFER_H

#include <camb/camb_halofit.h>
#include <constants.h>

/** Columns of CAMB's matter transfer table. The first is a coordinate,
 * the others are field amplitudes divided by k squared. */
typedef enum {
  CAMB_TRANSFER_K_H = 1,
  CAMB_TRANSFER_CDM,
  CAMB_TRANSFER_BARYON,
  CAMB_TRANSFER_PHOTON,
  CAMB_TRANSFER_MASSLESS,
  CAMB_TRANSFER_MASSIVE,
  CAMB_TRANSFER_TOTAL,
  CAMB_TRANSFER_NON_NEUTRINO,
  CAMB_TRANSFER_TOTAL_DE,
  CAMB_TRANSFER_WEYL,
  CAMB_TRANSFER_V_CDM,
  CAMB_TRANSFER_V_BARYON,
  CAMB_TRANSFER_V_BARYON_CDM
} camb_transfer_field_t;

/** Matter outputs requested in a CAMB parameter file. Redshifts run from
 * earliest to latest. The physical k limit follows the resolved Hubble rate. */
typedef struct {
  real_t k_max_h_mpc;
  real_t sigma_radius_h_mpc; /* Zero selects CAMB's sigma8 radius. */
  unsigned per_log;
  size_t count;
  real_t redshift[CAMB_MAX_TRANSFER_REDSHIFTS];
  int accurate_massive, interpolate;
  camb_transfer_field_t field;
  camb_halofit_version_t halofit;
} camb_transfer_request_t;

#endif
