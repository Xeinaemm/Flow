/* Quadrature of evolved CMB modes. Curved measures follow CAMB
 * CalcScalCls and CalcTensCls. Flat, user-supplied bands additionally
 * retain every other node for an independent change-of-grid diagnostic. */
#include <camb/camb_spectra.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdlib.h>

/** Check whether a value is strictly positive and finite.
 * @param x Scalar value to test.
 * @return One if x is positive and finite, zero otherwise.
 */
static int positive(real_t x) { return x > 0. && real_isfinite(x); }

int camb_spectra_inputs_valid(const cmb_cosmology_t* c, const int* ells, size_t count) {
  if (!c || !ells || !count || count >= ANGULAR_GRID_MAX_ELL || !positive(c->temperature) || !positive(c->hubble) ||
      !positive(c->omega_b) || !positive(c->omega_c) || !real_isfinite(c->tau) || c->tau < 0. ||
      !real_isfinite(c->sum_mnu) || c->sum_mnu < 0. || !real_isfinite(c->neff) || c->neff < 0.)
    return 0;
  for (size_t j = 0; j < count; ++j)
    if (ells[j] < 2 || ells[j] > ANGULAR_GRID_MAX_ELL || (j && ells[j] <= ells[j - 1])) return 0;
  return 1;
}

void camb_power_grid_release(camb_power_grid_t* grid) {
  if (!grid) return;
  free(grid->modes);
  *grid = (camb_power_grid_t){0};
}

/** Perturbation sector selecting primordial power columns and curved mode weights. */
enum sector { scalar_sector, tensor_sector, vector_sector };

/** Build radial mode coordinates, integration weights, and cached power square roots.
 * @param curvature Spatial curvature K in Mpc^-2.
 * @param k Strictly increasing physical wavenumbers in Mpc^-1.
 * @param count Number of modes (at least 3, odd for flat grids).
 * @param sector Scalar, tensor, or vector sector.
 * @param primordial Scalar/tensor primordial power table (unused for vector_sector).
 * @param vector Vector primordial power table (used only for vector_sector).
 * @param grid Output quadrature grid owning allocated mode weights.
 * @return Zero on success, one on invalid input or allocation failure.
 */
static int prepare_grid(real_t curvature, const real_t* k, size_t count, enum sector sector,
                        const transfer_power_t* primordial, const camb_vector_power_t* vector,
                        camb_power_grid_t* grid) {
  const int flat = curvature == 0.;
  const int tensor = sector == tensor_sector;
  if (!grid || !k || !real_isfinite(curvature) || (sector == vector_sector ? !vector : !primordial) || count < 3 ||
      count > ANGULAR_GRID_MAX_NODES || (flat && !(count % 2)))
    return 1;

  /* Form widths in log(k) for the nested band and in q for open models.
   * In a closed model dq is exactly one inverse curvature radius. */
  camb_mode_weight_t* modes = calloc(count, sizeof *modes);
  real_t* axis = malloc(count * sizeof *axis);
  if (!modes || !axis) goto fail;
  for (size_t i = 0; i < count; ++i) {
    camb_mode_weight_t* mode = modes + i;
    if (!positive(k[i]) || (i && k[i] <= k[i - 1])) goto fail;
    mode->q = equation_cmb_radial_mode(k[i], curvature, tensor, &mode->nu);
    if (!positive(mode->q) || (curvature > 0. && i && mode->nu != modes[i - 1].nu + 1.)) goto fail;
    axis[i] = flat ? real_log(k[i]) : mode->q;
    if (i && axis[i] <= axis[i - 1]) goto fail;

    real_t lqc, gr;
    if (sector == vector_sector) {
      lqc = vector[i].lqc;
      gr = vector[i].gr;
    } else if (tensor) {
      lqc = primordial[i].tensor;
      gr = primordial[i].gr_tensor;
    } else {
      lqc = primordial[i].scalar;
      gr = primordial[i].gr_scalar;
      if (!(lqc > 0.) || !(gr > 0.)) goto fail;
    }
    if (!real_isfinite(lqc) || !real_isfinite(gr) || lqc < 0. || gr < 0.) goto fail;
    mode->root_lqc = real_sqrt(lqc);
    mode->root_gr = real_sqrt(gr);
  }
  for (size_t i = 0; i < count; ++i) {
    camb_mode_weight_t* mode = modes + i;
    real_t width = curvature > 0. ? real_sqrt(curvature) : equation_trapezoid_width(axis, count, i, 1);
    mode->weight = flat ? width : equation_cmb_mode_weight(mode->q, width, curvature, tensor);
    if (!positive(mode->weight)) goto fail;
    if (flat && i % 2 == 0) mode->nested_weight = equation_trapezoid_width(axis, count, i, 2);
  }
  free(axis);
  *grid = (camb_power_grid_t){.count = count, .modes = modes, .nested = flat};
  return 0;
fail:
  free(axis);
  free(modes);
  return 1;
}

int camb_scalar_power_grid(real_t curvature, const real_t* k, const transfer_power_t* power, size_t count,
                           camb_power_grid_t* grid) {
  return prepare_grid(curvature, k, count, scalar_sector, power, NULL, grid);
}

int camb_tensor_power_grid(real_t curvature, const real_t* k, const transfer_power_t* power, size_t count,
                           camb_power_grid_t* grid) {
  return prepare_grid(curvature, k, count, tensor_sector, power, NULL, grid);
}

int camb_vector_power_grid(const real_t* k, const camb_vector_power_t* power, size_t count, camb_power_grid_t* grid) {
  return prepare_grid(0., k, count, vector_sector, NULL, power, grid);
}

/** Angular auto- and cross-spectrum channel indices accumulated per multipole. */
enum channel { tt, ee, bb, te, pp, pt, pe, channels };
/** Compensated summation accumulator for one quadrature grid. */
struct integral {
  real_t sum[channels], correction[channels];
};
/** Fine and nested quadrature accumulators for one cosmological model. */
struct spectrum {
  struct integral fine, nested;
};

/** Accumulate one wavenumber's weighted T/E/B and optional lensing products.
 * @param out Fine and nested accumulators for one model.
 * @param mode Radial mode quadrature weights.
 * @param transfer Mode T, E, and B transfer amplitudes.
 * @param amplitude Square root of the primordial power for this mode.
 * @param potential Lensing potential transfer amplitude (used when lensing is nonzero).
 * @param lensing Nonzero to accumulate pp, pt, and pe channels in addition to primary.
 */
static void sum_mode(struct spectrum* out, const camb_mode_weight_t* mode, const camb_mode_transfer_t* transfer,
                     real_t amplitude, real_t potential, int lensing) {
  /* Scale before squaring to avoid overflow for very large transfers
   * multiplied by a correspondingly tiny primordial spectrum. */
  real_t t = amplitude * transfer->t, e = amplitude * transfer->e;
  real_t b = amplitude * transfer->b, phi = amplitude * potential;
  real_t product[channels] = {[tt] = t * t,     [ee] = e * e,   [bb] = b * b,  [te] = t * e,
                              [pp] = phi * phi, [pt] = phi * t, [pe] = phi * e};
  int last = lensing ? pe : te;
  for (int field = tt; field <= last; ++field) {
    equation_compensated_add(mode->weight * product[field], &out->fine.sum[field], &out->fine.correction[field]);
    if (mode->nested_weight)
      equation_compensated_add(mode->nested_weight * product[field], &out->nested.sum[field],
                               &out->nested.correction[field]);
  }
}

/** Scale accumulated spectra by 4*pi and validate the TE Cauchy-Schwarz bound.
 * Roundoff in an evanescent tail can suppress a diagonal before TE.
 * Only clip an excess consistent with product rounding and underflow.
 * @param integral Accumulator updated in place with final C_ell values.
 * @param total_weight Sum of fine quadrature weights over included modes.
 * @return Zero on success, one if any spectrum is non-finite or TE exceeds roundoff bounds.
 */
static int finish_integral(struct integral* integral, real_t total_weight) {
  real_t* cl = integral->sum;
  for (int j = tt; j < channels; ++j) {
    cl[j] *= MATH_FOUR_PI;
    if (!real_isfinite(cl[j])) return 1;
  }
  real_t scale = real_sqrt(cl[tt]) * real_sqrt(cl[ee]);
  if (real_fabs(cl[te]) > scale) {
    real_t tolerance = CMB_PROJECTION_COVARIANCE_TOLERANCE_EPS;
    real_t floor_error = tolerance * REAL_TRUE_MIN * (1. + MATH_FOUR_PI * total_weight);
    real_t bound = real_sqrt(cl[tt] + floor_error) * real_sqrt(cl[ee] + floor_error);
    if (real_fabs(cl[te]) - bound > tolerance * REAL_EPSILON * scale + floor_error) return 1;
    cl[te] = real_copysign(scale, cl[te]);
  }
  return 0;
}

/** Compute |first - second| / max(REAL_MIN, denominator).
 * @param first Test value.
 * @param second Reference value.
 * @param denominator Positive scale denominator.
 * @return Safeguarded relative difference.
 */
static real_t relative_change(real_t first, real_t second, real_t denominator) {
  return real_fabs(first - second) / real_fmax(REAL_MIN, denominator);
}

/** Compute the maximum relative difference across TT, EE, BB, and TE.
 * @param a Test primary spectrum channel array.
 * @param reference Reference primary spectrum channel array.
 * @return Maximum relative difference across primary channels.
 */
static real_t primary_change(const real_t* a, const real_t* reference) {
  real_t change = 0.;
  for (int j = tt; j <= bb; ++j) change = real_fmax(change, relative_change(a[j], reference[j], reference[j]));
  real_t scale = real_sqrt(reference[tt]) * real_sqrt(reference[ee]);
  return real_fmax(change, relative_change(a[te], reference[te], scale));
}

/** Copy dimensionless C_ell channels and scale them to D_ell in uK^2.
 * @param cl Final dimensionless C_ell channel array.
 * @param scale Conversion factor ell*(ell+1)/(2*pi) * T_cmb^2 in uK^2.
 * @param raw Output dimensionless C_ell structure.
 * @param dl Output D_ell structure in uK^2.
 * @return Zero on success, one if any scaled D_ell entry is non-finite.
 */
static int convert_primary(const real_t* cl, real_t scale, angular_power_t* raw, angular_power_t* dl) {
  *raw = (angular_power_t){.tt = cl[tt], .ee = cl[ee], .bb = cl[bb], .te = cl[te]};
  *dl = (angular_power_t){.tt = cl[tt] * scale, .ee = cl[ee] * scale, .bb = cl[bb] * scale, .te = cl[te] * scale};
  return !real_isfinite(dl->tt) || !real_isfinite(dl->ee) || !real_isfinite(dl->bb) || !real_isfinite(dl->te);
}

int camb_integrate_spectra(const camb_power_grid_t* grid, int ell, real_t temperature,
                           const camb_mode_transfer_t* transfer, const camb_matter_amplitude_t* potential,
                           angular_result_t* primary, camb_lensing_power_t* lensing) {
  if (!grid || !grid->modes || grid->count < 3 || grid->count > ANGULAR_GRID_MAX_NODES || !primary || !transfer ||
      !positive(temperature) || (potential == NULL) != (lensing == NULL) || ell < 2 || ell > ANGULAR_GRID_MAX_ELL)
    return 1;
  struct spectrum lqc = {0}, gr = {0};
  real_t total_weight = 0.;
  for (size_t i = 0; i < grid->count; ++i) {
    const camb_mode_weight_t* mode = grid->modes + i;
    if (mode->nu <= ell) continue;
    total_weight += mode->weight;
    sum_mode(&lqc, mode, transfer + i, mode->root_lqc, potential ? potential[i].lqc : 0., lensing != NULL);
    sum_mode(&gr, mode, transfer + i, mode->root_gr, potential ? potential[i].gr : 0., lensing != NULL);
  }
  if (finish_integral(&lqc.fine, total_weight) || finish_integral(&gr.fine, total_weight) ||
      (grid->nested && (finish_integral(&lqc.nested, total_weight) || finish_integral(&gr.nested, total_weight))))
    return 1;
  const real_t *a = lqc.fine.sum, *b = gr.fine.sum;
  angular_result_t result = {.ell = ell, .grid_change = NAN, .gr_grid_change = NAN, .model_change = NAN};
  real_t scale = equation_temperature_dl_factor(ell, temperature);
  if (convert_primary(a, scale, &result.lqc_cl, &result.lqc_dl) ||
      convert_primary(b, scale, &result.gr_cl, &result.gr_dl))
    return 1;
  if (grid->nested) {
    result.grid_change = primary_change(lqc.nested.sum, a);
    result.gr_grid_change = primary_change(gr.nested.sum, b);
    result.model_change = primary_change(a, b);
  }
  if (lensing) {
    *lensing =
        (camb_lensing_power_t){.lqc_phi_phi = a[pp],
                               .gr_phi_phi = b[pp],
                               .cross = {.lqc_phi_t = a[pt], .lqc_phi_e = a[pe], .gr_phi_t = b[pt], .gr_phi_e = b[pe]},
                               .grid_change = grid->nested ? relative_change(lqc.nested.sum[pp], a[pp], a[pp]) : NAN,
                               .gr_grid_change = grid->nested ? relative_change(gr.nested.sum[pp], b[pp], b[pp]) : NAN};
  }
  *primary = result;
  return 0;
}
