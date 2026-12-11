/* Oscillating early quintessence, following CAMB 1.6.6
 * DarkEnergyQuintessence. Work in conformal Mpc and reduced Planck units. */
#include <camb/camb_integrator.h>
#include <camb/camb_quintessence.h>
#include <camb/camb_spline.h>
#include <equations.h>
#include <stdlib.h>
#include <string.h>

struct potential {
  real_t n, f, mass_squared, vacuum;
};

struct field_force {
  real_t value, gradient, curvature;
};

struct mesh {
  real_t *a, *phi, *velocity, *fraction;
  real_t *dd_phi, *dd_velocity, *dd_fraction;
  size_t count, first_peak;
};

struct camb_quintessence {
  struct potential potential;
  struct mesh grid;
  real_t grhov, log_step, linear_step;
  size_t last_log;
};

struct equation {
  struct potential potential;
  const camb_dark_energy_background_t* background;
  int logarithmic;
};

/* Use a^2 phi' as the canonical momentum. Its derivative has no Hubble drag
 * term and remains regular across turning points of the background field. */
enum { field_value, momentum, variables };

int camb_quintessence_valid(const camb_quintessence_options_t* q) {
  const size_t minimum_points = 2 * data.quintessence.peak_margin;
  if (!q || !(q->n >= 1.) || !real_isfinite(q->n) || !(q->m > 0.) || !real_isfinite(q->m) || !(q->f > 0.) ||
      !real_isfinite(q->f) || !(q->angle >= 0. && q->angle <= data.math.pi) ||
      !(q->lambda_fraction >= 0. && q->lambda_fraction <= 1.) || !(q->initial_a > 0. && q->initial_a < 1.) ||
      !(q->tolerance > 0. && q->tolerance < 1.) || q->points < minimum_points ||
      q->points > data.quintessence.maximum_points || !q->steps_per_oscillation)
    return 0;
  if (q->redshift == 0. && q->fraction == 0.) return 1;
  return q->redshift > 0. && real_isfinite(q->redshift) && equation_scale_factor(q->redshift) > q->initial_a &&
         q->fraction > 0. && q->fraction < 1. && q->angle > 0. && q->angle < data.math.pi;
}

static struct potential potential_for(const camb_quintessence_options_t* q, real_t grhov) {
  real_t mass = q->m * equation_reduced_planck_mass_mpc_inv();
  return (struct potential){.n = q->n, .f = q->f, .mass_squared = mass * mass, .vacuum = grhov * q->lambda_fraction};
}

/* V = m^2 f^2 [1-cos(phi/f)]^n + V_Lambda. The half angle avoids
 * cancellation when the oscillations decay towards the minimum. */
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

static int background_rhs(const void* context, real_t x, const real_t* y, real_t* dy) {
  const struct equation* eq = context;
  const camb_dark_energy_background_t* bg = eq->background;
  real_t a = eq->logarithmic ? real_exp(x) : x;
  real_t a2 = a * a, velocity = y[momentum] / a2;
  struct field_force force = force_at(&eq->potential, y[field_value]);
  real_t other = equation_density_factor() * bg->other_scaled(bg->context, a);
  real_t energy = a2 * equation_scalar_field_energy(velocity, a2 * force.value);
  real_t expansion = real_sqrt((other + energy) / 3.);
  if (!(expansion > 0.) || !real_isfinite(expansion)) return 1;
  real_t step = (eq->logarithmic ? a : REAL_C(1.)) / expansion;
  dy[field_value] = step * velocity;
  dy[momentum] = -step * a2 * a2 * force.gradient;
  return 0;
}

static int allocate_mesh(struct mesh* grid, size_t count) {
  enum { columns = 7 };
  if (count > data.quintessence.maximum_points || count > SIZE_MAX / columns / sizeof(real_t)) return 1;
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

static int save_point(struct mesh* grid, const struct equation* eq, real_t a, const real_t* y) {
  const camb_dark_energy_background_t* bg = eq->background;
  real_t a2 = a * a, velocity = y[momentum] / a2;
  real_t potential = force_at(&eq->potential, y[field_value]).value;
  real_t energy = a2 * equation_scalar_field_energy(velocity, a2 * potential);
  /* CAMB's peak diagnostic includes the constant component in both the
   * potential and the reference density. This applies only to f_de. */
  real_t other = equation_density_factor() * bg->other_scaled(bg->context, a) + a2 * a2 * eq->potential.vacuum;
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

static int advance(struct mesh* grid, camb_dverk_t* solver, const struct equation* eq, real_t target, real_t tolerance,
                   real_t* y) {
  enum { capacity = CAMB_DVERK_WORK_ROWS * variables };
  real_t work[capacity];
  if (camb_dverk_advance(solver, background_rhs, eq, target, tolerance, variables, y, work, capacity)) return 1;
  return save_point(grid, eq, eq->logarithmic ? real_exp(target) : target, y);
}

/* In the initial radiation era sample in log(a). After the first rapid
 * oscillations a uniform grid resolves the shortest observed half cycle.
 * A fit trial stops shortly after the first peak and needs no late grid. */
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
      if (grid->first_peak && j - grid->first_peak >= data.quintessence.peak_margin) break;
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
  if (!(intervals > 0. && intervals < data.quintessence.maximum_points - grid->count)) return 1;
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

static real_t interpolate(const real_t* y, const real_t* second, size_t i, real_t width, real_t position) {
  return equation_spline_value(width, position, y[i], y[i + 1], second[i], second[i + 1]);
}

static real_t peak_slope(const struct mesh* grid, size_t i, real_t width, real_t position) {
  return equation_spline_derivative(width, position, grid->fraction[i], grid->fraction[i + 1], grid->dd_fraction[i],
                                    grid->dd_fraction[i + 1]);
}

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

/* Solve for the logarithms of the decay constant and mass. The initial
 * sensitivities follow from rho_phi proportional to f^2 and the radiation
 * era relation H proportional to (1+z)^2. Secant updates then account for
 * the changing mixture of matter, radiation and field energy. */
struct residual {
  real_t fraction, redshift;
};

static int evaluate_trial(camb_quintessence_t* field, const camb_quintessence_options_t* q,
                          const camb_dark_energy_background_t* bg, struct residual* r) {
  camb_quintessence_summary_t peak;
  if (integrate(field, q, bg, 1) || first_peak(&field->grid, &peak) || !(peak.redshift > 0. && peak.fraction > 0.))
    return 1;
  r->fraction = real_log(peak.fraction / q->fraction);
  r->redshift = real_log(peak.redshift / q->redshift);
  return !real_isfinite(r->fraction) || !real_isfinite(r->redshift);
}

static real_t squared_error(const struct residual* r) { return r->fraction * r->fraction + r->redshift * r->redshift; }

static int fit_peak(camb_quintessence_t* field, camb_quintessence_options_t* q,
                    const camb_dark_energy_background_t* bg) {
  real_t radius = data.quintessence.trust_radius;
  real_t tolerance = data.quintessence.fit_tolerance;
  real_t dff = 2., dfm = 0., dzf = 0., dzm = .5;
  struct residual current;
  if (evaluate_trial(field, q, bg, &current)) return 1;
  for (size_t i = 0; i < data.quintessence.fit_iterations; ++i) {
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
    radius = real_fmin(2. * radius, data.quintessence.trust_radius);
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
  field->grhov = equation_density_factor() * background->omega_de;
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

static void field_at(const camb_quintessence_t* field, real_t a, real_t* phi, real_t* velocity) {
  const struct mesh* grid = &field->grid;
  if (a <= grid->a[0]) {
    *phi = grid->phi[0];
    *velocity = 0.;
    return;
  }
  if (a >= 1. - data.quintessence.today_margin) {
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
