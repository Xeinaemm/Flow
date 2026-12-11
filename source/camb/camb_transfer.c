/* CAMB Transfer_GetMatterPower and Transfer_SaveMatterPower.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_matter.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <stdlib.h>

real_t camb_transfer_field(const camb_matter_transfer_t* t, camb_transfer_field_t field) {
  if (!t) return NAN;
  switch (field) {
    case CAMB_TRANSFER_CDM:
      return t->cdm;
    case CAMB_TRANSFER_BARYON:
      return t->baryon;
    case CAMB_TRANSFER_PHOTON:
      return t->has_21cm ? t->line.monopole : t->photon;
    case CAMB_TRANSFER_MASSLESS:
      return t->has_21cm ? t->line.velocity_gradient : t->massless;
    case CAMB_TRANSFER_MASSIVE:
      return t->has_21cm ? t->line.matter_temperature : t->massive;
    case CAMB_TRANSFER_TOTAL:
      return t->total;
    case CAMB_TRANSFER_NON_NEUTRINO:
      return t->non_neutrino;
    case CAMB_TRANSFER_TOTAL_DE:
      return t->total_de;
    case CAMB_TRANSFER_WEYL:
      return t->k2_weyl;
    case CAMB_TRANSFER_V_CDM:
      return t->newtonian_cdm_velocity;
    case CAMB_TRANSFER_V_BARYON:
      return t->newtonian_baryon_velocity;
    case CAMB_TRANSFER_V_BARYON_CDM:
      return t->baryon_cdm_velocity;
    case CAMB_TRANSFER_PSI_N:
      return t->k2_psi_n;
    case CAMB_TRANSFER_PHI_N:
      return t->k2_phi_n;
    default:
      return NAN;
  }
}

int camb_matter_output_grid(real_t k_max, real_t h, camb_transfer_field_t field, camb_matter_output_grid_t* grid) {
  const real_t minimum_h_mpc = CAMB_SAMPLE_C(1.e-4);
  const real_t log_step = CAMB_SAMPLE_C(.02);
  if (!grid || !(k_max > 0.) || !real_isfinite(k_max) || !(h > 0.) || !real_isfinite(h) || field <= CAMB_TRANSFER_K_H ||
      field > CAMB_TRANSFER_PHI_N)
    return 1;
  real_t minimum = minimum_h_mpc * h;
  real_t n = real_floor(real_log(k_max / minimum) / log_step) + 1.;
  if (!(n >= 2. && n <= ANGULAR_GRID_MAX_NODES)) return 1;
  *grid = (camb_matter_output_grid_t){
      .k_min = minimum, .log_step = log_step, .reduced_hubble = h, .count = (size_t)n, .first = field, .second = field};
  return 0;
}

/** Interpolate one model's raw matter transfer product onto the output grid.
 * CAMB fits the transfer product in (Mpc/h)^3 before applying the
 * primordial shape. A sign-changing cross spectrum needs a linear spline
 * ordinate. A negative definite one retains its sign outside the log.
 * @param axis Input log(k/h) coordinates of length n.
 * @param raw Unscaled transfer products on the input grid of length n.
 * @param n Number of input nodes.
 * @param growth Optional paired nonlinear amplitude ratios of length n, or NULL.
 * @param grid Target output grid descriptor.
 * @param primordial Primordial scalar powers evaluated on the output grid.
 * @param gr Nonzero to compute the GR column, zero for LQC.
 * @param y Scratch array of length n for spline ordinates.
 * @param second Scratch array of length n for spline second derivatives.
 * @param out Output array of grid->count paired powers in Mpc^3.
 * @return Zero on success, one on invalid input or non-finite values.
 */
static int interpolate_pair(const real_t* axis, const real_t* raw, size_t n, const camb_matter_amplitude_t* growth,
                            const camb_matter_output_grid_t* grid, const transfer_power_t* primordial, int gr,
                            real_t* y, real_t* second, camb_matter_amplitude_t* out) {
  const real_t minimum_log_power = -30.;
  real_t h = grid->reduced_hubble, volume = h * h * h;
  int positive = 1, negative = 1;
  for (size_t i = 0; i < n; ++i) {
    real_t gain = growth ? (gr ? growth[i].gr : growth[i].lqc) : 1.;
    if (!(gain > 0.) || !real_isfinite(gain)) return 1;
    y[i] = volume * raw[i] * gain * gain;
    if (!real_isfinite(y[i])) return 1;
    positive &= y[i] > 0.;
    negative &= y[i] < 0.;
  }
  int logarithmic = positive || negative;
  if (logarithmic)
    for (size_t i = 0; i < n; ++i) y[i] = real_log(real_fabs(y[i]));
  if (camb_natural_spline(axis, y, n, second)) return 1;

  real_t first = real_log(grid->k_min / h);
  real_t previous = 0., before = 0.;
  for (size_t i = 0; i < grid->count; ++i) {
    real_t x = first + i * grid->log_step;
    real_t value;
    if (x < axis[0])
      value = minimum_log_power;
    else if (x <= axis[n - 1])
      value = camb_spline_value(axis, y, second, n, x);
    else if (i >= 2)
      value = 2. * previous - before;
    else
      return 1;
    before = previous;
    previous = value;
    if (logarithmic) {
      value = real_exp(real_fmax(minimum_log_power, value));
      if (negative) value = -value;
    }
    real_t initial = gr ? primordial[i].gr_scalar : primordial[i].scalar;
    real_t power = value * initial / volume;
    if (!(initial >= 0.) || !real_isfinite(power)) return 1;
    if (gr)
      out[i].gr = power;
    else
      out[i].lqc = power;
  }
  return 0;
}

int camb_interpolate_matter_power(const real_t* k, const camb_matter_transfer_t* transfer,
                                  const camb_matter_amplitude_t* growth, size_t count,
                                  const camb_matter_output_grid_t* grid, const transfer_power_t* primordial,
                                  camb_matter_amplitude_t* out) {
  if (!k || !transfer || count < 2 || count > ANGULAR_GRID_MAX_NODES || !grid || grid->count < 2 ||
      grid->count > ANGULAR_GRID_MAX_NODES || !primordial || !out || out == growth || !(grid->k_min > 0.) ||
      !(grid->log_step > 0.) || !(grid->reduced_hubble > 0.) || !real_isfinite(grid->log_step) ||
      !real_isfinite(grid->k_min) || !real_isfinite(grid->reduced_hubble))
    return 1;
  real_t* axis = malloc(4 * count * sizeof *axis);
  if (!axis) return 1;
  int failed = 1;
  real_t *raw = axis + count, *y = raw + count, *second = y + count;
  for (size_t i = 0; i < count; ++i) {
    if (!(k[i] > 0.) || !real_isfinite(k[i]) || (i && k[i] <= k[i - 1])) goto done;
    axis[i] = real_log(k[i] / grid->reduced_hubble);
    raw[i] = equation_matter_cross_factor(k[i], camb_transfer_field(transfer + i, grid->first),
                                          camb_transfer_field(transfer + i, grid->second));
  }
  for (int gr = 0; gr <= 1; ++gr)
    if (interpolate_pair(axis, raw, count, growth, grid, primordial, gr, y, second, out)) goto done;
  failed = 0;
done:
  free(axis);
  return failed;
}
