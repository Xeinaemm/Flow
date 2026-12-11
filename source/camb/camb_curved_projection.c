/* IntegrateSourcesBessels and DoRangeInt[Tensor], CAMB.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB. */
#include <camb/camb_bessel.h>
#include <camb/camb_curved_projection.h>
#include <camb/camb_parallel.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <stdint.h>

/** Per-mode parameters for nonflat line-of-sight integration.
 * `q` is in inverse Mpc; `nu` and `chi` are in units of the curvature radius.
 */
struct curved_mode {
  const camb_sampling_t* grid;
  const camb_sampled_transfer_t *source, *second;
  real_t q, inverse_radius, nu, today, scale;
  int sign;
  size_t last_source; /**< Last interpolated source knot for this radial mode. */
};

/** Per-multipole turning angle, stepping limits, and Limber switch settings. */
struct projection_order {
  unsigned ell;
  real_t turn, maximum_step, phase_limit, minimum_amplitude, snap;
  int limber;
};

/** Current radial coordinate `chi` and hyperspherical state `u = r Phi_l`, `du/dchi`. */
struct radial_state {
  real_t chi, u, derivative;
};

/** Curved radial factor `r(chi)` and its derivative (`sin`/`cos` or `sinh`/`cosh`). */
struct radial_geometry {
  real_t radius, cosine;
};

/** Evaluate the curved radial factor and derivative at angle `chi`.
 * @param sign `+1` for closed geometry, `-1` for open geometry.
 * @param chi Radial angle in curvature-radius units.
 * @return `(sin(chi), cos(chi))` or `(sinh(chi), cosh(chi))`.
 */
static struct radial_geometry geometry(int sign, real_t chi) {
  if (sign > 0) return (struct radial_geometry){real_sin(chi), real_cos(chi)};
  return (struct radial_geometry){real_sinh(chi), real_cosh(chi)};
}

/** Return the highest multipole order integrated for a curved mode.
 * @param mode Curved mode configuration.
 * @return Maximum multipole order before truncation (at most `nu - 1` when closed).
 */
static real_t last_order(const struct curved_mode* mode) {
  const real_t all_closed_orders_below = 20.;
  real_t nu = mode->nu;
  real_t edge = mode->today * mode->inverse_radius + CAMB_BESSEL_GRID_PHASE_MARGIN * MATH_PI / nu;
  if (mode->sign > 0) {
    if (nu < all_closed_orders_below || edge > MATH_HALF_PI) return nu - 1.;
    return real_fmin(nu - 1., real_round(nu * real_sin(edge)));
  }
  if (real_round(mode->q * mode->grid->transverse_distance) < CAMB_BESSEL_GRID_LOW_PHASE)
    return CAMB_BESSEL_GRID_LOW_ORDER;
  return real_round(nu * real_sinh(edge));
}

/** Piecewise-constant phase limit keyed by multipole divided by distance ratio.
 * Limits apply to `q` times the spacing in conformal time.
 */
struct phase_band {
  real_t below_ell, phase;
};

/** Look up the first phase-band entry with `scaled_ell < below_ell`.
 * @param scaled_ell Multipole divided by `transverse_distance / today`.
 * @param table Array terminated by `below_ell == INFINITY`.
 * @return Selected phase threshold.
 */
static real_t phase_from_table(real_t scaled_ell, const struct phase_band* table) {
  while (real_isfinite(table->below_ell) && scaled_ell >= table->below_ell) ++table;
  return table->phase;
}

/** Minimum radial amplitude thresholds for tensor and scalar early termination. */
static const real_t tensor_floor = REAL_C(1e-6), scalar_floor = REAL_C(5e-5);

/** Compute per-multipole stepping tolerances, cutoffs, and turning angle.
 * @param mode Curved mode configuration.
 * @param ell Multipole order.
 * @return Configured `projection_order` parameters.
 */
static struct projection_order order_parameters(const struct curved_mode* mode, unsigned ell) {
  static const struct phase_band tensor_limit[] = {{75., REAL_C(.1)}, {180., REAL_C(.3)}, {600., REAL_C(.8)},
                                                   {1000., 1.},       {2000., 2.5},       {INFINITY, 4.}};
  static const struct phase_band tensor_step[] = {{120., REAL_C(.6)}, {1400., REAL_C(.25)}, {INFINITY, REAL_C(.35)}};
  static const struct phase_band scalar_limit[] = {{50., REAL_C(.8)}, {2400., REAL_C(1.5)}, {INFINITY, 2.5}};
  static const struct phase_band scalar_step[] = {
      {1100., CAMB_SAMPLE_C(.3)}, {1400., REAL_C(.25) * 1.5}, {INFINITY, REAL_C(.35) * 1.5}};
  const real_t tensor_snap = CAMB_SAMPLE_C(.995), scalar_snap = CAMB_SAMPLE_C(.998);
  const real_t boost_start = 150., boost_end = 1500., boost_pivot = 2000., boost_slope = REAL_C(.6);
  int tensor = mode->grid->mode == CAMB_TENSOR;
  real_t scaled = ell / mode->scale, boost = mode->grid->accuracy;
  if (!tensor && scaled > boost_start && scaled < boost_end)
    boost *= 1. + (boost_pivot - scaled) * boost_slope / boost_pivot;
  return (struct projection_order){
      .ell = ell,
      .turn = equation_radial_angle(mode->sign, real_sqrt(equation_ell_factor(ell)) / mode->nu),
      .maximum_step = phase_from_table(scaled, tensor ? tensor_step : scalar_step) / boost,
      .phase_limit = phase_from_table(scaled, tensor ? tensor_limit : scalar_limit) * boost,
      .minimum_amplitude = tensor ? tensor_floor * boost / ell : scalar_floor / ell / boost,
      .snap = tensor ? tensor_snap : scalar_snap,
      .limber = camb_sampling_has_lensing(mode->grid) && ell >= mode->grid->limber_phi_lmin};
}

/** Select the starting knot on the observer side of the turning point.
 * Evolving outward in both directions avoids the growing irregular solution.
 * @param mode Curved mode configuration.
 * @param order Multipole stepping parameters.
 * @return Time knot index clamped below the final knot.
 */
static size_t turning_knot(const struct curved_mode* mode, const struct projection_order* order) {
  const real_t low_frequency = 300., minimum_angle = REAL_C(1e-6);
  const camb_axis_t* time = &mode->grid->time;
  real_t chi = order->turn;
  if (mode->nu < low_frequency) chi = real_fmax(chi - 1. / mode->nu, minimum_angle);
  real_t eta = mode->today - chi / mode->inverse_radius;
  size_t knot = camb_spline_interval(time->points, time->count, eta) + 1;
  return knot < time->count - 1 ? knot : time->count - 2;
}

/** Seed `u = r(chi) Phi_l` and `du/dchi` at `state->chi` to regularize amplitude.
 * @param mode Curved mode configuration.
 * @param ell Multipole order.
 * @param state Radial state providing `chi` and receiving `u` and `derivative`.
 * @return Zero on success, or nonzero if `camb_hyperspherical_seed` fails.
 */
static int seed(const struct curved_mode* mode, unsigned ell, struct radial_state* state) {
  return camb_hyperspherical_seed(ell, mode->sign, mode->nu, state->chi, mode->grid->accuracy, &state->u,
                                  &state->derivative);
}

/** Advance curved radial geometry by one angle increment using addition formulas.
 * @param sign `+1` for closed geometry, `-1` for open geometry.
 * @param g Current `(radius, cosine)` pair.
 * @param step Precomputed `(radius, cosine)` pair for the step angle.
 * @return Updated `(radius, cosine)` pair.
 */
static struct radial_geometry advance_geometry(int sign, struct radial_geometry g, struct radial_geometry step) {
  return (struct radial_geometry){g.radius * step.cosine + g.cosine * step.radius,
                                  g.cosine * step.cosine - sign * g.radius * step.radius};
}

/** Compute the coefficient `ell(ell+1) / r^2 - nu^2` in `u'' = coeff * u`.
 * @param angular Value of `ell * (ell + 1)`.
 * @param nu2 Squared dimensionless wavenumber `nu^2`.
 * @param radius Radial factor `r(chi)`.
 * @return Acceleration coefficient.
 */
static real_t radial_acceleration(real_t angular, real_t nu2, real_t radius) {
  return angular / (radius * radius) - nu2;
}

/** Perform one RK4 step for `u'' = [ell(ell+1)/r^2 - nu^2] u`.
 * @param state Radial state updated in place.
 * @param h Step in `chi` (curvature-radius units; negative toward observer).
 * @param initial Acceleration coefficient at `chi`.
 * @param middle Acceleration coefficient at `chi + h / 2`.
 * @param end Acceleration coefficient at `chi + h`.
 */
static void advance_radial(struct radial_state* state, real_t h, real_t initial, real_t middle, real_t end) {
  real_t half = h / 2.;
  real_t du1 = state->derivative, dv1 = initial * state->u;
  real_t du2 = state->derivative + half * dv1, dv2 = middle * (state->u + half * du1);
  real_t du3 = state->derivative + half * dv2, dv3 = middle * (state->u + half * du2);
  real_t du4 = state->derivative + h * dv3, dv4 = end * (state->u + h * du3);
  state->u += h / 6. * (du1 + du4 + 2. * (du2 + du3));
  state->derivative += h / 6. * (dv1 + dv4 + 2. * (dv2 + dv3));
  state->chi += h;
}

/** Evaluate the source vector at fractional knot index `position`.
 * Matches CAMB by weighting second derivatives with the radial substep in Mpc.
 * @param mode Curved mode holding source values and second derivatives.
 * @param position Fractional index into `mode->source`.
 * @param step Radial substep in Mpc.
 * @param snap Fraction above which the upper knot value is snapped directly.
 * @return Interpolated source vector.
 */
static camb_sampled_transfer_t source_at(const struct curved_mode* mode, real_t position, real_t step, real_t snap) {
  size_t index = (size_t)position;
  real_t fraction = position - index;
  const camb_sampled_transfer_t* row = mode->source + index;
  if (fraction == 0.) return *row;
  if (fraction > snap) return row[1];
  const camb_sampled_transfer_t* second = mode->second + index;
#define FIELD(name) equation_spline_value(step, fraction, row[0].name, row[1].name, second[0].name, second[1].name)
  return (camb_sampled_transfer_t){.temperature = FIELD(temperature),
                                   .electric = FIELD(electric),
                                   .third = FIELD(third),
                                   .gr_phi = mode->grid->mode == CAMB_SCALAR ? FIELD(gr_phi) : 0.};
#undef FIELD
}

/** Accumulate `weight * source` into `sum` across all four transfer channels.
 * @param sum Running transfer accumulator.
 * @param weight Quadrature weight.
 * @param source Source vector to add.
 */
static void add_source(camb_sampled_transfer_t* sum, real_t weight, const camb_sampled_transfer_t* source) {
  sum->temperature += weight * source->temperature;
  sum->electric += weight * source->electric;
  sum->third += weight * source->third;
  sum->gr_phi += weight * source->gr_phi;
}

/** Integrate one uniform-spacing time region between inclusive knots `start` and `end`.
 * Skipping an oscillatory region clears the transported radial state for reseeding.
 * @param mode Curved mode configuration.
 * @param order Multipole stepping parameters.
 * @param start Starting inclusive time knot index.
 * @param end Ending inclusive time knot index (`end < start` integrates earlier).
 * @param state Radial state updated across the region.
 * @param result Running projected transfer accumulator.
 * @return Zero on success, or one on cancellation, seed failure, or invalid step count.
 */
static int integrate_region(const struct curved_mode* mode, const struct projection_order* order, size_t start,
                            size_t end, struct radial_state* state, camb_sampled_transfer_t* result) {
  const real_t step_rounding = REAL_C(.99), antipode_limit = CAMB_SAMPLE_C(3.14);
  const camb_sampling_t* grid = mode->grid;
  const real_t* time = grid->time.points;
  int earlier = start > end;
  size_t intervals = earlier ? start - end : end - start;
  real_t length = real_fabs(time[start] - time[end]);
  real_t phase = mode->q * length;
  real_t source_phase = phase / intervals;
  int skip = grid->mode == CAMB_TENSOR ? earlier : !camb_sampling_has_lensing(grid) || order->limber;
  if ((skip && source_phase > order->phase_limit) || (start > mode->last_source && end > mode->last_source)) {
    *state = (struct radial_state){.chi = (mode->today - time[end]) * mode->inverse_radius};
    return 0;
  }
  /* DoRangeInt restarts on the last active knot when stepping back from
   * a region in which all scalar sources vanish. */
  if (start > mode->last_source && end < mode->last_source) {
    start = mode->last_source;
    *state = (struct radial_state){.chi = (mode->today - time[start]) * mode->inverse_radius};
    intervals = start - end;
    length = time[start] - time[end];
    phase = mode->q * length;
  }
  if (state->u == 0. && state->derivative == 0. && seed(mode, order->ell, state)) return 1;
  int interpolate = source_phase > order->maximum_step;
  size_t steps = intervals;
  if (interpolate) {
    real_t required = phase / order->maximum_step + step_rounding;
    if (!(required >= 1. && required < SIZE_MAX)) return 1;
    steps = (size_t)required;
  }
  real_t step = length / steps, h = (earlier ? step : -step) * mode->inverse_radius;
  real_t angular = equation_ell_factor(order->ell), nu2 = mode->nu * mode->nu;
  real_t opposite_turn = mode->sign > 0 ? MATH_PI - order->turn : INFINITY;
  struct radial_geometry half = geometry(mode->sign, h / 2.);
  struct radial_geometry g = geometry(mode->sign, state->chi);
  real_t acceleration = radial_acceleration(angular, nu2, g.radius);
  real_t radial = state->u / g.radius;
  camb_sampled_transfer_t sum = {0}, current = mode->source[start];
  add_source(&sum, radial / 2., &current);
  for (size_t i = 1; i <= steps; ++i) {
    if (camb_cancelled()) return 1;
    struct radial_geometry middle = advance_geometry(mode->sign, g, half);
    g = advance_geometry(mode->sign, middle, half);
    real_t next = radial_acceleration(angular, nu2, g.radius);
    advance_radial(state, h, acceleration, radial_acceleration(angular, nu2, middle.radius), next);
    acceleration = next;
    radial = state->u / g.radius;
    int opposite = state->chi > opposite_turn;
    real_t trend = state->u * state->derivative;
    if ((!earlier && trend < 0.) || (opposite && (state->chi > antipode_limit || trend > 0.))) {
      state->chi = 0.;
      break;
    }
    if (interpolate) {
      real_t offset = (real_t)i * intervals / steps;
      current = source_at(mode, earlier ? start - offset : start + offset, step, order->snap);
    } else {
      current = mode->source[earlier ? start - i : start + i];
    }
    add_source(&sum, radial, &current);
    if ((!earlier || opposite) && real_fabs(radial) < order->minimum_amplitude) {
      state->chi = 0.;
      break;
    }
  }
  add_source(&sum, -radial / 2., &current);
  add_source(result, step, &sum);
  return 0;
}

/** Integrate one multipole in both directions from the turning-point knot.
 * @param mode Curved mode configuration.
 * @param order Multipole stepping parameters.
 * @param result Running projected transfer accumulator.
 * @return Zero on success, or one on seed, cancellation, or region integration failure.
 */
static int integrate_order(const struct curved_mode* mode, const struct projection_order* order,
                           camb_sampled_transfer_t* result) {
  const camb_sampling_t* grid = mode->grid;
  const real_t minimum_angle = REAL_C(1e-8), floor_order = 30.;
  real_t threshold =
      grid->mode == CAMB_TENSOR ? tensor_floor / order->ell : scalar_floor / real_fmax(floor_order, order->ell);
  size_t start = turning_knot(mode, order), last = grid->time.count - 2;
  real_t chi = real_fmax(minimum_angle, (mode->today - grid->time.points[start]) * mode->inverse_radius);
  struct radial_state initial = {.chi = chi};
  if (seed(mode, order->ell, &initial)) return 1;
  if (start < last && start < mode->last_source && initial.u > threshold / grid->accuracy) {
    struct radial_state state = initial;
    size_t now = start;
    for (size_t region = 0; region < grid->time_region_count && state.chi > 0.; ++region) {
      size_t end = grid->time_region_end[region];
      if (end > last) end = last;
      if (now >= end) continue;
      if (integrate_region(mode, order, now, end, &state, result)) return 1;
      now = end;
    }
  }
  if (start > 1) {
    struct radial_state state = initial;
    size_t now = start;
    for (size_t i = grid->time_region_count; i && state.chi > 0.; --i) {
      size_t end = i == 1 ? 0 : grid->time_region_end[i - 2];
      if (now <= end) continue;
      if (integrate_region(mode, order, now, end, &state, result)) return 1;
      now = end;
    }
  }
  return 0;
}

/** Evaluate the curved Limber lensing replacement for `phi` and `gr_phi`.
 * Uses `ell + 1/2` for the source position and `ell^2` in the curvature measure.
 * @param mode Curved mode configuration.
 * @param ell Multipole order.
 * @param out Output transfer whose `phi` and `gr_phi` fields are overwritten.
 */
static void limber(const struct curved_mode* mode, unsigned ell, camb_sampled_transfer_t* out) {
  const camb_axis_t* time = &mode->grid->time;
  real_t order = ell + REAL_C(.5);
  real_t eta = mode->today - equation_radial_angle(mode->sign, order / mode->nu) / mode->inverse_radius;
  out->phi = out->gr_phi = 0.;
  if (!(eta > time->points[0] && eta < mode->today)) return;
  size_t i = camb_spline_interval(time->points, time->count, eta);
  real_t fraction = (eta - time->points[i]) / (time->points[i + 1] - time->points[i]);
  real_t ratio = ell / mode->nu;
  real_t measure = real_sqrt(1. - mode->sign * ratio * ratio);
  real_t amplitude = real_sqrt(MATH_HALF_PI / order / measure) / mode->q;
  const camb_sampled_transfer_t* source = mode->source + i;
  out->phi = amplitude * equation_linear(source[0].phi, source[1].phi, fraction);
  out->gr_phi = amplitude * equation_linear(source[0].gr_phi, source[1].gr_phi, fraction);
}

int camb_project_curved_mode(const camb_sampling_t* grid, real_t q, const camb_sampled_transfer_t* source,
                             const camb_sampled_transfer_t* second, camb_sampled_transfer_t* out) {
  if (!source || !second || !out || out == source || out == second || !(q > 0.) || !real_isfinite(q) ||
      !camb_multipoles_valid(grid) || !camb_time_regions_valid(grid) || !camb_axis_valid(&grid->time, 0) ||
      !(grid->time.points[0] > 0.) || (grid->mode != CAMB_TENSOR && grid->mode != CAMB_SCALAR) ||
      !(grid->accuracy >= CAMB_MIN_BOOST && grid->accuracy <= CAMB_MAX_BOOST) || !grid->spatial_curvature ||
      !real_isfinite(grid->spatial_curvature) || !(grid->transverse_distance > 0.) ||
      !real_isfinite(grid->transverse_distance))
    return 1;
  real_t inverse_radius = real_sqrt(real_fabs(grid->spatial_curvature));
  real_t today = grid->time.points[grid->time.count - 1];
  real_t nu = q / inverse_radius;
  int sign = grid->spatial_curvature > 0. ? 1 : -1;
  if (sign > 0) nu = equation_closed_harmonic(nu);
  /* Integration modes satisfy q * max(eta0, D_M) <= maximum_phase.
   * Rounding to the nearest closed harmonic adds at most half a spacing
   * in phase, below pi/2 before the antipode. Bound the RK step count
   * even when a caller supplies a single mode without an integration axis. */
  real_t phase = q * real_fmax(today, grid->transverse_distance);
  if (!(nu > 0.) || !real_isfinite(nu * nu) || (sign > 0 && today * inverse_radius >= MATH_PI) ||
      phase > CAMB_GRID_MAXIMUM_PHASE + MATH_HALF_PI)
    return 1;
  struct curved_mode mode = {.grid = grid,
                             .source = source,
                             .second = second,
                             .q = q,
                             .inverse_radius = inverse_radius,
                             .nu = nu,
                             .today = today,
                             .scale = grid->transverse_distance / today,
                             .sign = sign};
  mode.last_source = grid->time.count - 2;
  if (grid->mode == CAMB_SCALAR && grid->source_cutoff > 0.)
    while (mode.last_source > 1 && q * grid->time.points[mode.last_source] >= grid->source_cutoff) --mode.last_source;
  real_t limit = last_order(&mode);
  for (size_t i = 0; i < grid->ell_count; ++i) {
    if (camb_cancelled()) return 1;
    unsigned ell = (unsigned)grid->ell[i];
    out[i] = (camb_sampled_transfer_t){0};
    if (ell > limit) continue;
    struct projection_order order = order_parameters(&mode, ell);
    real_t cutoff =
        real_fmax(ell, CMB_PROJECTION_BESSEL_PHASE_FLOOR_ELL) * CMB_PROJECTION_BESSEL_PHASE_PER_ELL * grid->accuracy;
    int direct = !camb_sampling_has_lensing(grid) || q * grid->transverse_distance < cutoff;
    if (direct && integrate_order(&mode, &order, out + i)) return 1;
    if (!direct || order.limber) limber(&mode, ell, out + i);
    if (!real_isfinite(out[i].temperature) || !real_isfinite(out[i].electric) || !real_isfinite(out[i].third) ||
        !real_isfinite(out[i].gr_phi))
      return 1;
  }
  return 0;
}
