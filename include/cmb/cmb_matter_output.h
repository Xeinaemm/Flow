#ifndef CMB_MATTER_OUTPUT_H
#define CMB_MATTER_OUTPUT_H

#include <camb/camb_angular_transfer.h>
#include <cmb/cmb.h>

/* Internal JSONL helpers shared by explicit and CAMB-sampled matter grids. */
int cmb_write_matter_mode(const cmb_options_t* options, const cmb_history_t* history, real_t redshift, real_t k,
                          const camb_matter_power_t* linear, camb_halofit_version_t model,
                          const camb_matter_amplitude_t* growth, real_t limit);
int cmb_print_matter_sigma(const real_t* k, const camb_matter_power_t* linear, size_t count, real_t z,
                           real_t radius_h_mpc, real_t h);
void cmb_print_transfer_columns(real_t k, real_t h, real_t weight, const camb_matter_transfer_t* lo,
                                const camb_matter_transfer_t* hi, real_t divisor);
int cmb_sample_scalar_power(const cmb_c_projection_t* projection, const cmb_primordial_t* primordial,
                            const camb_axis_t* axis, transfer_power_t* out);

int cmb_write_transfer_outputs(const cmb_options_t* options, const cmb_primordial_t* primordial,
                               const cmb_history_t* history, const camb_transfer_output_t* output,
                               const transfer_power_t* initial);
#endif
