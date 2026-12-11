#ifndef CMB_INI_H
#define CMB_INI_H

#include <camb/camb_scalar.h>
#include <cmb/cmb.h>

/** Resolved CAMB CMB input. The options and their borrowed subobjects refer
 * to this allocation. Keep it alive until the numerical call has returned,
 * and use cmb_ini_free to release the entire model. */
typedef struct {
  cmb_options_t options;
  cmb_c_projection_t projection;
  camb_transfer_request_t transfer;
  camb_window_options_t windows;
  camb_redshift_window_t selections[CAMB_MAX_WINDOWS];
  camb_initial_power_law_t primordial;
  camb_recfast_options_t recfast;
  camb_dark_energy_options_t dark;
  camb_dark_energy_table_t* table;
  camb_neutrino_density_t density;
  camb_neutrino_partition_t partition;
  camb_scalar_initial_condition_t initial;
  real_t initial_weights[CAMB_SCALAR_INITIAL_COUNT];
  camb_exp_reionization_t exponential;
  camb_helium_reionization_t helium;
  real_t ionization_fraction;
  int use_redshift;
  int scalars, vectors, tensors;
  real_t vector_shear, magnetic_stress;
} cmb_ini_t;

/** Read a CAMB CMB parameter file. Return NULL on failure and write
 * details to the optional diagnostic stream. No output files are opened.
 * The caller selects the worker count and where to send the observables.
 * @param path Path to the CAMB INI file.
 * @param errors Optional diagnostic output stream.
 * @return Allocated resolved model, or NULL on failure.
 */
cmb_ini_t* cmb_ini_read(const char* path, FILE* errors);
/** Release a resolved CAMB INI model and any owned w(a) table.
 * @param model Model returned by cmb_ini_read; NULL is ignored.
 */
void cmb_ini_free(cmb_ini_t* model);

#endif
