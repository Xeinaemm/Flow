/* Matter transfer columns and finite-band observables for the CMB CLI. */
#include <camb/camb_matter.h>
#include <equations.h>
#include <helpers/real_io.h>
#include <stdlib.h>

#include "cmb/cmb_matter_output.h"

static int report_sigma(const real_t* k, size_t count, real_t z, real_t radius_h_mpc, camb_transfer_field_t field,
                        const real_t result[2][2], real_t growth[2][2]) {
  for (size_t model = 0; model < 2; ++model)
    for (size_t i = 0; i < 2; ++i) growth[model][i] = result[model][i] > 0. ? growth[model][i] / result[model][i] : 0.;
  printf(
      "{\"event\":\"cmb_matter_sigma\",\"z\":%s,"
      "\"radius_mpc_over_h\":%s,\"k_min_mpc_inv\":%s,"
      "\"k_max_mpc_inv\":%s,\"lqc_sigma\":%s,\"gr_sigma\":%s,"
      "\"lqc_nested_sigma\":%s,\"gr_nested_sigma\":%s,"
      "\"lqc_fsigma\":%s,\"gr_fsigma\":%s,"
      "\"lqc_nested_fsigma\":%s,\"gr_nested_fsigma\":%s,\"transfer_power_"
      "var\":%d}\n",
      REAL_TEXT(z), REAL_TEXT(radius_h_mpc), REAL_TEXT(k[0]), REAL_TEXT(k[count - 1]), REAL_TEXT(result[0][0]),
      REAL_TEXT(result[1][0]), REAL_TEXT(result[0][1]), REAL_TEXT(result[1][1]), REAL_TEXT(growth[0][0]),
      REAL_TEXT(growth[1][0]), REAL_TEXT(growth[0][1]), REAL_TEXT(growth[1][1]), (int)field);
  return 0;
}

/** Print the finite-band rms on the refined and nested k grids. */
int cmb_print_matter_sigma(const real_t* k, const camb_matter_power_t* linear, size_t count, real_t z,
                           real_t radius_h_mpc, real_t h) {
  real_t result[2][2], growth[2][2];
  real_t* column = malloc(count * sizeof *column);
  if (!column) return 1;
  real_t radius_mpc = radius_h_mpc / h;
  for (int model = 0; model < 2; ++model) {
    for (size_t i = 0; i < count; ++i) column[i] = model ? linear[i].gr_total : linear[i].total;
    if (camb_sigma_r(k, column, count, radius_mpc, &result[model][0], &result[model][1])) {
      free(column);
      return 1;
    }
    for (size_t i = 0; i < count; ++i) column[i] = model ? linear[i].gr_density_velocity : linear[i].density_velocity;
    if (camb_tophat_covariance(k, column, count, radius_mpc, &growth[model][0], &growth[model][1])) {
      free(column);
      return 1;
    }
  }
  free(column);
  return report_sigma(k, count, z, radius_h_mpc, CAMB_TRANSFER_TOTAL, result, growth);
}

/* Both the auto variance and the velocity cross term use the requested
 * transfer field. Nonlinear growth never enters CAMB's linear sigma8. */
static int write_transfer_sigma(const real_t* k, size_t count, real_t z, const camb_matter_transfer_t* row,
                                const transfer_power_t* initial, camb_transfer_field_t field, real_t radius_h_mpc,
                                real_t h) {
  camb_matter_amplitude_t variance[2], covariance[2];
  real_t result[2][2], growth[2][2];
  real_t radius = radius_h_mpc / h;
  if (camb_transfer_covariance(k, row, initial, count, field, field, radius, &variance[0], &variance[1]) ||
      camb_transfer_covariance(k, row, initial, count, field, CAMB_TRANSFER_V_CDM, radius, &covariance[0],
                               &covariance[1]))
    return 1;
  for (size_t i = 0; i < 2; ++i) {
    result[0][i] = real_sqrt(variance[i].lqc);
    result[1][i] = real_sqrt(variance[i].gr);
    growth[0][i] = covariance[i].lqc;
    growth[1][i] = covariance[i].gr;
  }
  return report_sigma(k, count, z, radius_h_mpc, field, result, growth);
}

/* CAMB Transfer_GetTransfer uses k/h for the first column and divides
 * the twelve signed amplitudes by the physical k^2, including k^2 Weyl. */
void cmb_print_transfer_columns(real_t k, real_t h, real_t weight, const camb_matter_transfer_t* lo,
                                const camb_matter_transfer_t* hi, real_t divisor) {
#define TRANSFER(member) ((lo->member + weight * (hi->member - lo->member)) / divisor)
  printf(
      ",\"transfers\":{\"k_h_mpc_inv\":%s,\"cdm\":%s,\"baryon\":%s,"
      "\"photon\":%s,\"nu\":%s,\"mass_nu\":%s,\"total\":%s,"
      "\"no_nu\":%s,\"total_de\":%s,\"weyl\":%s,\"v_cdm\":%s,"
      "\"v_b\":%s,\"v_b_minus_v_c\":%s}",
      REAL_TEXT(k / h), REAL_TEXT(TRANSFER(cdm)), REAL_TEXT(TRANSFER(baryon)), REAL_TEXT(TRANSFER(photon)),
      REAL_TEXT(TRANSFER(massless)), REAL_TEXT(TRANSFER(massive)), REAL_TEXT(TRANSFER(total)),
      REAL_TEXT(TRANSFER(non_neutrino)), REAL_TEXT(TRANSFER(total_de)), REAL_TEXT(TRANSFER(k2_weyl)),
      REAL_TEXT(TRANSFER(newtonian_cdm_velocity)), REAL_TEXT(TRANSFER(newtonian_baryon_velocity)),
      REAL_TEXT(TRANSFER(baryon_cdm_velocity)));
#undef TRANSFER
}

/* The smooth output grid is shared by all epochs. It is separate from
 * the sparse evolution modes, which are always reported without resampling. */
struct regular_grid {
  camb_axis_t k;
  camb_matter_output_grid_t grid;
  transfer_power_t* initial;
  camb_matter_amplitude_t* power;
};

static int prepare_regular_grid(const cmb_c_projection_t* projection, const cmb_primordial_t* primordial, real_t limit,
                                real_t h, struct regular_grid* regular) {
  if (camb_matter_output_grid(limit, h, projection->transfer->field, &regular->grid)) return 1;
  size_t count = regular->grid.count;
  regular->k.count = count;
  regular->k.points = malloc(count * sizeof *regular->k.points);
  regular->initial = malloc(count * sizeof *regular->initial);
  regular->power = malloc(count * sizeof *regular->power);
  if (!regular->k.points || !regular->initial || !regular->power) return 1;
  for (size_t i = 0; i < count; ++i)
    regular->k.points[i] = equation_log_grid_point(regular->grid.k_min, regular->grid.log_step, i);
  return cmb_sample_scalar_power(projection, primordial, &regular->k, regular->initial);
}

static int write_regular_grid(const struct regular_grid* regular, real_t redshift, const camb_axis_t* axis,
                              const camb_matter_transfer_t* transfer, const camb_matter_amplitude_t* growth) {
  if (camb_interpolate_matter_power(axis->points, transfer, growth, axis->count, &regular->grid, regular->initial,
                                    regular->power))
    return 1;
  for (size_t i = 0; i < regular->grid.count; ++i) {
    real_t k = regular->k.points[i];
    printf(
        "{\"event\":\"cmb_matter_interpolated\",\"z\":%s,\"k_mpc_inv\":%s,"
        "\"k_h_mpc_inv\":%s,\"transfer_power_var\":%d,\"nonlinear\":%d,"
        "\"lqc_mpc3\":%s,\"gr_mpc3\":%s}\n",
        REAL_TEXT(redshift), REAL_TEXT(k), REAL_TEXT(k / regular->grid.reduced_hubble), (int)regular->grid.first,
        growth != NULL, REAL_TEXT(regular->power[i].lqc), REAL_TEXT(regular->power[i].gr));
  }
  return ferror(stdout);
}

static int write_selected_power(real_t k, const camb_matter_transfer_t* row, camb_transfer_field_t field,
                                const transfer_power_t* initial, const camb_matter_amplitude_t* growth) {
  real_t amplitude = camb_transfer_field(row, field);
  real_t scale = equation_matter_cross_factor(k, amplitude, amplitude);
  real_t lqc = scale * initial->scalar, gr = scale * initial->gr_scalar;
  if (growth) {
    lqc *= growth->lqc * growth->lqc;
    gr *= growth->gr * growth->gr;
  }
  if (!real_isfinite(lqc) || !real_isfinite(gr)) return 1;
  printf(",\"transfer_power_var\":%d,\"lqc_field_mpc3\":%s,\"gr_field_mpc3\":%s", (int)field, REAL_TEXT(lqc),
         REAL_TEXT(gr));
  return 0;
}

int cmb_write_transfer_outputs(const cmb_options_t* options, const cmb_primordial_t* primordial,
                               const cmb_history_t* history, const camb_transfer_output_t* output,
                               const transfer_power_t* initial) {
  const cmb_c_projection_t* p = options->c_projection;
  const camb_transfer_request_t* r = p->transfer;
  const cmb_cosmology_t* c = &options->cosmology;
  const real_t* k = output->k->points;
  size_t n = output->k->count;
  real_t h = equation_reduced_hubble(c->hubble);
  real_t limit = k[n - 1];
  real_t radius = r->sigma_radius_h_mpc > 0. ? r->sigma_radius_h_mpc : data.late_grid.default_sigma_radius_mpc_h;
  struct regular_grid regular = {0};
  camb_matter_power_t* linear = malloc(n * sizeof *linear);
  camb_matter_amplitude_t* growth = r->halofit ? malloc(n * sizeof *growth) : NULL;
  int failed = 1;
  if (!linear || (r->halofit && !growth) || (r->interpolate && prepare_regular_grid(p, primordial, limit, h, &regular)))
    goto done;
  real_t scalar_index = p->power_law ? p->power_law->scalar_index : camb_matter_primordial_index(k, initial, n);
  printf(
      "{\"event\":\"cmb_transfer_grid\",\"k_nodes\":%zu,\"redshifts\":%zu,"
      "\"k_min_mpc_inv\":%s,\"k_max_mpc_inv\":%s,"
      "\"transfer_k_per_logint\":%u,\"high_precision\":%d,"
      "\"accurate_massive\":%d,\"interpolated_nodes\":%zu}\n",
      n, output->count, REAL_TEXT(k[0]), REAL_TEXT(limit), r->per_log, p->high_precision_transfer, r->accurate_massive,
      regular.grid.count);
  for (size_t j = 0; j < output->count; ++j) {
    const camb_matter_transfer_t* row = output->transfer + j * n;
    real_t z = output->redshift[j];
    for (size_t i = 0; i < n; ++i)
      if (camb_matter_linear_power(k[i], row + i, initial + i, linear + i)) goto done;
    if (growth && camb_matter_halofit_growth_at(c, history, equation_scale_factor(z), k, n, linear, r->halofit,
                                                scalar_index, p->feedback, growth))
      goto done;
    for (size_t i = 0; i < n; ++i) {
      const camb_matter_amplitude_t* factor = growth ? growth + i : NULL;
      if (cmb_write_matter_mode(options, history, z, k[i], linear + i, r->halofit, factor, limit) ||
          write_selected_power(k[i], row + i, r->field, initial + i, factor))
        goto done;
      cmb_print_transfer_columns(k[i], h, 0., row + i, row + i, k[i] * k[i]);
      puts("}");
    }
    if (write_transfer_sigma(k, n, z, row, initial, r->field, radius, h) ||
        (r->interpolate && write_regular_grid(&regular, z, output->k, row, growth)))
      goto done;
  }
  failed = fflush(stdout) || ferror(stdout);
done:
  free(growth);
  free(linear);
  free(regular.power);
  free(regular.initial);
  camb_axis_release(&regular.k);
  return failed;
}
