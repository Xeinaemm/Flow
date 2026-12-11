/* Oscillating early quintessence, following CAMB
 * DarkEnergyQuintessence. Work in conformal Mpc and reduced Planck units. */
#include <camb/camb_integrator.h>
#include <camb/camb_quintessence.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <stdlib.h>
#include <string.h>

/** Scalar potential index and normalization in the background evolution units. */
struct potential {
  real_t n, f, mass_squared, vacuum;
};

/** Potential and its first two derivatives with respect to the homogeneous field. */
struct field_force {
  real_t value, gradient, curvature;
};

/** Owned scale-factor grid, field samples and spline curvatures for one field integration. */
struct mesh {
  real_t *a, *phi, *velocity, *fraction;
  real_t *dd_phi, *dd_velocity, *dd_fraction;
  size_t count, first_peak;
};

/** Resolved potential and interpolated field history across logarithmic and linear sampling. */
struct camb_quintessence {
  struct potential potential;
  struct mesh grid;
  real_t grhov, log_step, linear_step;
  size_t last_log;
};

/** Homogeneous field coefficients, expansion callback and integration coordinate. */
struct equation {
  struct potential potential;
  const camb_dark_energy_background_t* background;
  int logarithmic;
};

/** Use a^2 phi' as the canonical momentum. Its derivative has no Hubble drag
 * term and remains regular across turning points of the background field.
 */
enum { field_value, momentum, variables };

int camb_quintessence_valid(const camb_quintessence_options_t* q) {
  const size_t minimum_points = 2 * QUINTESSENCE_PEAK_MARGIN;
  if (!q || !(q->n >= 1.) || !real_isfinite(q->n) || !(q->m > 0.) || !real_isfinite(q->m) || !(q->f > 0.) ||
      !real_isfinite(q->f) || !(q->angle >= 0. && q->angle <= MATH_PI) ||
      !(q->lambda_fraction >= 0. && q->lambda_fraction <= 1.) || !(q->initial_a > 0. && q->initial_a < 1.) ||
      !(q->tolerance > 0. && q->tolerance < 1.) || q->points < minimum_points ||
      q->points > QUINTESSENCE_MAXIMUM_POINTS || !q->steps_per_oscillation)
    return 0;
  if (q->redshift == 0. && q->fraction == 0.) return 1;
  return q->redshift > 0. && real_isfinite(q->redshift) && equation_scale_factor(q->redshift) > q->initial_a &&
         q->fraction > 0. && q->fraction < 1. && q->angle > 0. && q->angle < MATH_PI;
}

/** Express the field potential in the background evolution units.
 * @param q Scalar field parameters and requested peak.
 * @param grhov Present gravitational dark energy density in inverse square Mpc.
 * @return Potential coefficients including the constant vacuum term.
 */
static struct potential potential_for(const camb_quintessence_options_t* q, real_t grhov) {
  real_t mass = q->m * REDUCED_PLANCK_MASS_MPC_INV;
  return (struct potential){.n = q->n, .f = q->f, .mass_squared = mass * mass, .vacuum = grhov * q->lambda_fraction};
}

/** V = m^2 f^2 [1-cos(phi/f)]^n + V_Lambda. The half angle avoids
 * cancellation when the oscillations decay towards the minimum.
 * @param p Potential parameters.
 * @param phi Field displacement in reduced Planck units.
 * @return Potential value and first two field derivatives.
 */
static struct field_force force_at(const struct potential* p, real_t phi) {
  real_t sine, cosine;
  real_sincos(.5 * phi / p->f, &sine, &cosine);
  real_t x = 2. * sine * sine;
  real_t power;
  if (p->n == 3.)
    power = x * x;
  else if (p->n == 2.)
    power = x;
  else if (p->n == 1.)
    power = 1.;
  else if (p->n == 4.)
    power = x * x * x;
  else
    power = real_pow(x, p->n - 1.);
  real_t coefficient = p->mass_squared * power, slope = coefficient * p->n;
  return (struct field_force){.value = p->vacuum + coefficient * x * p->f * p->f,
                              .gradient = slope * p->f * (2. * sine * cosine),
                              .curvature = slope * (p->n * (2. - x) - 1.)};
}

/** Evaluate the homogeneous Klein-Gordon system in scale factor or its logarithm.
 * @param context Potential, other densities and coordinate convention.
 * @param x Current integration coordinate.
 * @param y Field and a² times its conformal-time derivative.
 * @param dy State derivatives in the selected coordinate.
 * @return Zero on success and nonzero on failure.
 */
static int background_rhs(const void* context, real_t x, const real_t* y, real_t* dy) {
  const struct equation* eq = context;
  const camb_dark_energy_background_t* bg = eq->background;
  real_t a = eq->logarithmic ? real_exp(x) : x;
  real_t a2 = a * a, velocity = y[momentum] / a2;
  struct field_force force = force_at(&eq->potential, y[field_value]);
  real_t other = GRAVITATIONAL_DENSITY_FACTOR_MPC_INV2 * bg->other_scaled(bg->context, a);
  real_t energy = a2 * equation_scalar_field_energy(velocity, a2 * force.value);
  real_t expansion = real_sqrt((other + energy) / 3.);
  if (!(expansion > 0.) || !real_isfinite(expansion)) return 1;
  real_t step = (eq->logarithmic ? a : REAL_C(1.)) / expansion;
  dy[field_value] = step * velocity;
  dy[momentum] = -step * a2 * a2 * force.gradient;
  return 0;
}

/** Allocate a single block for the sampled field, stress fraction and spline coefficients.
 * @param grid Empty mesh receiving the allocated columns.
 * @param count Required sample capacity.
 * @return Zero on success and nonzero on failure.
 */
static int allocate_mesh(struct mesh* grid, size_t count) {
  enum { columns = 7 };
  if (count > QUINTESSENCE_MAXIMUM_POINTS || count > SIZE_MAX / columns / sizeof(real_t)) return 1;
  real_t* data = malloc(columns * count * sizeof *data);
  if (!data) return 1;
  *grid = (struct mesh){.a = data,
                        .phi = data + count,
                        .velocity = data + 2 * count,
                        .fraction = data + 3 * count,
                        .dd_phi = data + 4 * count,
                        .dd_velocity = data + 5 * count,
                        .dd_fraction = data + 6 * count};
  return 0;
}

/** Grow the field mesh while retaining all previously integrated samples.
 * @param grid Mesh whose storage is replaced on success.
 * @param count New sample capacity.
 * @return Zero on success and nonzero on failure.
 */
static int extend_mesh(struct mesh* grid, size_t count) {
  struct mesh larger;
  if (allocate_mesh(&larger, count)) return 1;
  size_t used = grid->count * sizeof(real_t);
  memcpy(larger.a, grid->a, used);
  memcpy(larger.phi, grid->phi, used);
  memcpy(larger.velocity, grid->velocity, used);
  memcpy(larger.fraction, grid->fraction, used);
  larger.count = grid->count;
  larger.first_peak = grid->first_peak;
  free(grid->a);
  *grid = larger;
  return 0;
}

/** Append a field sample and watch for the first maximum of its density fraction.
 * @param grid Mesh to extend by one sample.
 * @param eq Background and potential for the current integration.
 * @param a Scale factor normalized to one today.
 * @param y Field and scaled momentum at this step.
 * @return Zero on success and nonzero on failure.
 */
static int save_point(struct mesh* grid, const struct equation* eq, real_t a, const real_t* y) {
  const camb_dark_energy_background_t* bg = eq->background;
  real_t a2 = a * a, velocity = y[momentum] / a2;
  real_t potential = force_at(&eq->potential, y[field_value]).value;
  real_t energy = a2 * equation_scalar_field_energy(velocity, a2 * potential);
  /* CAMB's peak diagnostic includes the constant component in both the
   * potential and the reference density. This applies only to f_de. */
  real_t other =
      GRAVITATIONAL_DENSITY_FACTOR_MPC_INV2 * bg->other_scaled(bg->context, a) + a2 * a2 * eq->potential.vacuum;
  real_t fraction = energy / (other + energy);
  size_t i = grid->count;
  if (!real_isfinite(fraction) || !real_isfinite(velocity) || (i && !(a > grid->a[i - 1]))) return 1;
  grid->a[i] = a;
  grid->phi[i] = y[field_value];
  grid->velocity[i] = velocity;
  grid->fraction[i] = fraction;
  if (!grid->first_peak && i >= 2 && fraction < grid->fraction[i - 1]) grid->first_peak = i - 1;
  ++grid->count;
  return 0;
}

/** Integrate to one grid point and save the resulting field state.
 * @param grid Destination mesh.
 * @param solver Continuing DVERK state.
 * @param eq Field equation and integration coordinate.
 * @param target Next value of a or log(a).
 * @param tolerance Local integration tolerance.
 * @param y Field and scaled momentum updated in place.
 * @return Zero on success and nonzero on failure.
 */
static int advance(struct mesh* grid, camb_dverk_t* solver, const struct equation* eq, real_t target, real_t tolerance,
                   real_t* y) {
  enum { capacity = CAMB_DVERK_WORK_ROWS * variables };
  real_t work[capacity];
  if (camb_dverk_advance(solver, background_rhs, eq, target, tolerance, variables, y, work, capacity)) return 1;
  return save_point(grid, eq, eq->logarithmic ? real_exp(target) : target, y);
}

/** In the initial radiation era sample in log(a). After the first rapid
 * oscillations a uniform grid resolves the shortest observed half cycle.
 * A fit trial stops shortly after the first peak and needs no late grid.
 * @param field Field history to populate.
 * @param q Scalar field parameters and requested peak.
 * @param bg Background density callback and normalization.
 * @param trial Nonzero to stop after resolving the first peak.
 * @return Zero on success and nonzero on failure.
 */
static int integrate(camb_quintessence_t* field, const camb_quintessence_options_t* q,
                     const camb_dark_energy_background_t* bg, int trial) {
  real_t initial = real_log(q->initial_a);
  real_t log_step = -initial / (q->points - 1);
  real_t ratio = real_expm1(log_step);
  real_t crossover = REAL_C(1.) / (q->points * ratio);
  real_t half_period = 1., turning_point = q->initial_a;
  real_t y[variables] = {q->angle * q->f, 0.};
  struct mesh* grid = &field->grid;
  field->potential = potential_for(q, field->grhov);
  field->log_step = log_step;
  struct equation eq = {field->potential, bg, 1};
  camb_dverk_t solver = {.x = initial};
  grid->count = grid->first_peak = 0;
  if (save_point(grid, &eq, q->initial_a, y)) return 1;
  for (size_t j = 1; j < q->points; ++j) {
    real_t end = initial + j * log_step;
    /* A late start can put the spacing crossover beyond today. Reserve
     * the endpoint for the linear mesh so it is exactly a = 1. */
    if (!trial && j > 1 && (j == q->points - 1 || real_exp(end) > crossover)) break;
    if (advance(grid, &solver, &eq, end, q->tolerance, y)) return 1;
    if (trial) {
      if (grid->first_peak && j - grid->first_peak >= QUINTESSENCE_PEAK_MARGIN) break;
      continue;
    }
    if (grid->velocity[j] * grid->velocity[j - 1] < 0.) {
      half_period = real_fmin(half_period, grid->a[j] - turning_point);
      turning_point = grid->a[j];
    }
    if (grid->a[j] * ratio * q->steps_per_oscillation > half_period) break;
  }
  if (trial) return 0;

  field->last_log = grid->count - 1;
  real_t start = grid->a[field->last_log];
  if (!(start < 1.) || grid->count >= q->points) return 1;
  real_t da = real_fmin(start * ratio, half_period / q->steps_per_oscillation);
  da = real_fmin(da, (1. - start) / (q->points - grid->count));
  real_t intervals = (1. - start) / da;
  if (!(intervals > 0. && intervals < QUINTESSENCE_MAXIMUM_POINTS - grid->count)) return 1;
  size_t remaining = (size_t)intervals + 1;
  if (extend_mesh(grid, grid->count + remaining)) return 1;
  field->linear_step = (1. - start) / remaining;
  eq.logarithmic = 0;
  solver = (camb_dverk_t){.x = start};
  for (size_t j = 1; j <= remaining; ++j) {
    real_t end = j == remaining ? 1. : start + j * field->linear_step;
    if (advance(grid, &solver, &eq, end, q->tolerance, y)) return 1;
  }
  return camb_clamped_spline(grid->a, grid->phi, grid->count, 0., 0., grid->dd_phi) ||
         camb_clamped_spline(grid->a, grid->velocity, grid->count, 0., 0., grid->dd_velocity);
}

/** Evaluate a cubic spline on a single scale-factor interval.
 * @param y Sampled values.
 * @param second Second derivatives with respect to the scale factor.
 * @param i Index of the left spline knot.
 * @param width Scale-factor interval width.
 * @param position Fractional position within the interval.
 * @return Interpolated field quantity.
 */
static real_t interpolate(const real_t* y, const real_t* second, size_t i, real_t width, real_t position) {
  return equation_spline_value(width, position, y[i], y[i + 1], second[i], second[i + 1]);
}

/** Differentiate the spline of the field's density fraction.
 * @param grid Field samples and spline curvatures.
 * @param i Index of the left spline knot.
 * @param width Scale-factor interval width.
 * @param position Fractional position within the interval.
 * @return Derivative of the fractional density with respect to scale factor.
 */
static real_t peak_slope(const struct mesh* grid, size_t i, real_t width, real_t position) {
  return equation_spline_derivative(width, position, grid->fraction[i], grid->fraction[i + 1], grid->dd_fraction[i],
                                    grid->dd_fraction[i + 1]);
}

/** Locate the first maximum of the field fraction by bracketing the spline derivative.
 * @param grid Sampled mesh receiving the fraction spline coefficients.
 * @param out Peak location and height, or redshift −1 and fraction zero when absent.
 * @return Zero after the search, one on spline failure.
 */
static int first_peak(struct mesh* grid, camb_quintessence_summary_t* out) {
  out->redshift = -1.;
  out->fraction = 0.;
  if (!grid->first_peak) return 0;
  if (camb_clamped_spline(grid->a, grid->fraction, grid->count, 0., 0., grid->dd_fraction)) return 1;
  /* Bracket a maximum, avoiding subtraction of nearly equal quadratic
   * roots in the derivative of the spline on a narrow interval. */
  for (size_t j = 0; j < 2; ++j) {
    size_t i = grid->first_peak - j;
    real_t width = grid->a[i + 1] - grid->a[i];
    if (peak_slope(grid, i, width, 0.) < 0. || peak_slope(grid, i, width, 1.) > 0.) continue;
    real_t lo = 0., hi = 1.;
    for (int step = 0; step < REAL_MANT_DIG; ++step) {
      real_t mid = .5 * (hi + lo);
      if (peak_slope(grid, i, width, mid) > 0.)
        lo = mid;
      else
        hi = mid;
    }
    real_t point = .5 * (hi + lo);
    out->redshift = equation_redshift(grid->a[i] + point * width);
    out->fraction = interpolate(grid->fraction, grid->dd_fraction, i, width, point);
    break;
  }
  return 0;
}

/** Solve for the logarithms of the decay constant and mass. The initial
 * sensitivities follow from rho_phi proportional to f^2 and the radiation
 * era relation H proportional to (1+z)^2. Secant updates then account for
 * the changing mixture of matter, radiation and field energy.
 */
struct residual {
  real_t fraction, redshift;
};

/** Run a truncated history to compare a trial peak with its requested location and height.
 * @param field Reusable trial history.
 * @param q Scalar field parameters and requested peak.
 * @param bg Background density callback and normalization.
 * @param r Logarithmic residuals in peak fraction and redshift.
 * @return Zero on success and nonzero on failure.
 */
static int evaluate_trial(camb_quintessence_t* field, const camb_quintessence_options_t* q,
                          const camb_dark_energy_background_t* bg, struct residual* r) {
  camb_quintessence_summary_t peak;
  if (integrate(field, q, bg, 1) || first_peak(&field->grid, &peak) || !(peak.redshift > 0. && peak.fraction > 0.))
    return 1;
  r->fraction = real_log(peak.fraction / q->fraction);
  r->redshift = real_log(peak.redshift / q->redshift);
  return !real_isfinite(r->fraction) || !real_isfinite(r->redshift);
}

/** Measure the joint mismatch of peak height and redshift.
 * @param r Peak fitting residuals.
 * @return Sum of the two squared logarithmic residuals.
 */
static real_t squared_error(const struct residual* r) { return r->fraction * r->fraction + r->redshift * r->redshift; }

/** Fit the mass and decay constant to the first peak using bounded secant updates.
 * @param field Reusable trial history.
 * @param q Initial field parameters updated to the fitted values.
 * @param bg Background density callback and normalization.
 * @return Zero if the peak tolerance is reached, one on failure.
 */
static int fit_peak(camb_quintessence_t* field, camb_quintessence_options_t* q,
                    const camb_dark_energy_background_t* bg) {
  real_t radius = QUINTESSENCE_TRUST_RADIUS;
  real_t tolerance = QUINTESSENCE_FIT_TOLERANCE;
  real_t dff = 2., dfm = 0., dzf = 0., dzm = .5;
  struct residual current;
  if (evaluate_trial(field, q, bg, &current)) return 1;
  for (size_t i = 0; i < QUINTESSENCE_FIT_ITERATIONS; ++i) {
    if (squared_error(&current) <= tolerance * tolerance) return 0;
    real_t determinant = dff * dzm - dfm * dzf;
    if (real_fabs(determinant) < REAL_EPSILON) return 1;
    real_t df = (dfm * current.redshift - dzm * current.fraction) / determinant;
    real_t dm = (dzf * current.fraction - dff * current.redshift) / determinant;
    real_t scale = real_fmax(1., real_fmax(real_fabs(df), real_fabs(dm)) / radius);
    df /= scale;
    dm /= scale;
    camb_quintessence_options_t trial = *q;
    trial.f *= real_exp(df);
    trial.m *= real_exp(dm);
    struct residual next;
    if (evaluate_trial(field, &trial, bg, &next) || squared_error(&next) >= squared_error(&current)) {
      radius *= .5;
      dff = 2.;
      dfm = dzf = 0.;
      dzm = .5;
      continue;
    }
    real_t norm = df * df + dm * dm;
    if (!(norm > 0.)) return 1;
    real_t f_correction = (next.fraction - current.fraction - dff * df - dfm * dm) / norm;
    real_t z_correction = (next.redshift - current.redshift - dzf * df - dzm * dm) / norm;
    dff += f_correction * df;
    dfm += f_correction * dm;
    dzf += z_correction * df;
    dzm += z_correction * dm;
    radius = real_fmin(2. * radius, QUINTESSENCE_TRUST_RADIUS);
    *q = trial;
    current = next;
  }
  return squared_error(&current) > tolerance * tolerance;
}

camb_quintessence_t* camb_quintessence_create(const camb_quintessence_options_t* options,
                                              const camb_dark_energy_background_t* background,
                                              camb_quintessence_summary_t* summary) {
  if (!camb_quintessence_valid(options) || !summary || !background || !background->other_scaled ||
      !(background->omega_de > 0.) || !real_isfinite(background->omega_de))
    return NULL;
  camb_quintessence_options_t q = *options;
  camb_quintessence_t* field = calloc(1, sizeof *field);
  if (!field) return NULL;
  field->grhov = GRAVITATIONAL_DENSITY_FACTOR_MPC_INV2 * background->omega_de;
  camb_quintessence_summary_t peak;
  if (allocate_mesh(&field->grid, q.points) || (q.redshift > 0. && fit_peak(field, &q, background)) ||
      integrate(field, &q, background, 0) || first_peak(&field->grid, &peak) ||
      (q.redshift > 0. && !(peak.redshift > 0.))) {
    camb_quintessence_free(field);
    return NULL;
  }
  peak.f = q.f;
  peak.m = q.m;
  peak.log_points = field->last_log + 1;
  peak.linear_points = field->grid.count - peak.log_points;
  *summary = peak;
  return field;
}

void camb_quintessence_free(camb_quintessence_t* field) {
  if (field) free(field->grid.a);
  free(field);
}

/** Interpolate the field and its velocity, holding the field fixed before the first sample.
 * @param field Integrated field history.
 * @param a Scale factor normalized to one today.
 * @param phi Interpolated field in reduced Planck units.
 * @param velocity Conformal-time derivative of the field.
 */
static void field_at(const camb_quintessence_t* field, real_t a, real_t* phi, real_t* velocity) {
  const struct mesh* grid = &field->grid;
  if (a <= grid->a[0]) {
    *phi = grid->phi[0];
    *velocity = 0.;
    return;
  }
  if (a >= 1. - QUINTESSENCE_TODAY_MARGIN) {
    *phi = grid->phi[grid->count - 1];
    *velocity = grid->velocity[grid->count - 1];
    return;
  }
  real_t delta = a - grid->a[field->last_log];
  size_t i = delta > 0. ? field->last_log + (size_t)(delta / field->linear_step)
                        : (size_t)(real_log(a / grid->a[0]) / field->log_step);
  if (i >= grid->count - 1 || a < grid->a[i] || a > grid->a[i + 1]) i = camb_spline_interval(grid->a, grid->count, a);
  real_t width = grid->a[i + 1] - grid->a[i];
  real_t t = (a - grid->a[i]) / width;
  *phi = interpolate(grid->phi, grid->dd_phi, i, width, t);
  *velocity = interpolate(grid->velocity, grid->dd_velocity, i, width, t);
}

camb_quintessence_sample_t camb_quintessence_at(const camb_quintessence_t* field, real_t a) {
  if (!field || !(a >= 0. && a <= 1.)) return (camb_quintessence_sample_t){NAN, NAN, NAN, NAN, NAN, NAN};
  camb_quintessence_sample_t result = {0};
  field_at(field, a, &result.phi, &result.phi_dot);
  struct field_force force = force_at(&field->potential, result.phi);
  real_t a2 = a * a;
  result.a2_gradient = a2 * force.gradient;
  result.a2_mass_squared = a2 * force.curvature;
  if (a >= field->grid.a[0]) {
    real_t speed_squared = result.phi_dot * result.phi_dot;
    real_t energy = equation_scalar_field_energy(result.phi_dot, a2 * force.value);
    result.density = a2 * energy / field->grhov;
    result.enthalpy = energy > 0. ? speed_squared / energy : 0.;
  }
  return result;
}
