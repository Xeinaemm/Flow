/* Port of CAMB 1.6.6 CorrFuncFullSkyImpl, from lensing.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_lensing.h>
#include <camb/camb_parallel.h>
#include <cmb/cmb.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdlib.h>
#include <string.h>

struct lens_kernel {
  real_t p, dp, d11, dm11, d22, d2m2, d20;
  real_t ell_factor, spin_factor, spin_root;
  real_t ell_root, root1, root2, root3;
  real_t deflection, tt, ee, te;
};

struct correlations {
  real_t temperature, plus, minus, cross;
};

/* The spin normalizations depend only on ell, even when the correlation
 * function is evaluated at thousands of different angles. */
static void multipole_factors(struct lens_kernel* r, int ell) {
  r->ell_factor = equation_ell_factor(ell);
  r->spin_factor = equation_spin_two_factor(ell);
  r->spin_root = equation_spin_two_norm(ell);
  r->ell_root = real_sqrt(r->ell_factor);
  r->root1 = real_sqrt(r->spin_factor);
  if (ell >= 3) r->root2 = real_sqrt((ell + REAL_C(3.)) * (ell - REAL_C(2.)));
  if (ell >= 4) r->root3 = real_sqrt((ell - REAL_C(3.)) * (ell + REAL_C(4.)));
}

static void angular_kernels(struct lens_kernel* kernel, int lmax, real_t theta, real_t x, real_t sin2, real_t* variance,
                            real_t* quadrupole) {
  real_t previous = 1., current = x;
  real_t minus = 1. - x, plus = 1. + x, ratio = minus / plus;

  *variance = *quadrupole = 0.;
  for (int ell = 2; ell <= lmax; ++ell) {
    struct lens_kernel* r = kernel + ell;
    real_t y = r->ell_factor, s = r->spin_factor;
    real_t p = ((REAL_C(2.) * ell - REAL_C(1.)) * x * current - (ell - REAL_C(1.)) * previous) / ell;
    real_t dp = ell * (current - x * p) / sin2;
    real_t t2 = theta * theta;
    real_t small = (3. * y - 8.) * t2;

    previous = current;
    current = p;
    r->p = p;
    r->dp = dp;
    r->d11 = p + minus * dp / y;
    r->dm11 = plus * dp / y - p;
    r->d22 = ((y + (4. * x - 8.) / plus) * p + 4. * ratio * (plus + (x - 2.) / y) * dp) / s;
    if (small > data.camb_numerical.lensing_series_transition)
      r->d2m2 = ((y - (4. * x + 8.) / minus) * p + REAL_C(4.) / ratio * (-minus + (x + 2.) / y) * dp) / s;
    else
      r->d2m2 = y * s * t2 * t2 * (REAL_C(1.) / 384. - small / 23040.);
    r->d20 = (2. * x * dp - y * p) / r->spin_root;
    *variance += (1. - r->d11) * r->deflection;
    *quadrupole += r->dm11 * r->deflection;
  }
}

static void correlation_add(const struct lens_kernel* r, int ell, real_t x, real_t sn, real_t variance,
                            real_t quadrupole, struct correlations* corr) {
  real_t y = r->ell_factor, s = r->spin_factor;
  real_t root1 = r->root1, root2 = r->root2, root3 = r->root3;
  real_t d13 = 0., d1m3 = 0., d3m3 = 0., d04 = 0., d4m4 = 0., d2m4 = 0.;
  real_t minus = 1. - x, plus = 1. + x;
  /* Retain the small change in the correlation when exp(x) rounds to 1.
   * For strong damping retain the exponential itself. Use a single
   * transcendental evaluation for all four correlations. */
  real_t exponent = -y * variance / 4.;
  real_t iso, delta;
  if (exponent >= -1.) {
    delta = real_expm1(exponent);
    iso = 1. + delta;
  } else {
    iso = real_exp(exponent);
    delta = iso - 1.;
  }
  real_t iso_p = iso * (1. + variance);
  real_t delta_p = delta + iso * variance;
  real_t iso_dot = -y / 4. * iso;
  real_t iso_p_dot = (1. - y / 4.) * iso_p;
  real_t x220 = r->spin_root / 4. * iso;
  real_t x121 = -.5 * root1 * iso, x132, x242;
  real_t q2 = quadrupole * quadrupole;

  if (ell >= 3) {
    real_t d1m2 = sn / root1 * (r->dp - REAL_C(2.) / minus * r->dm11);
    real_t d12 = sn / root1 * (r->dp - REAL_C(2.) / plus * r->d11);
    real_t sin_factor = REAL_C(4.) / sn, d2m3;

    d1m3 = (-(x + .5) * d1m2 * sin_factor - s * r->dm11 / root1) / root2;
    d2m3 = (-plus * r->d2m2 * sin_factor - root1 * d1m2) / root2;
    d3m3 = (-(x + 1.5) * d2m3 * sin_factor - root1 * d1m3) / root2;
    d13 = ((x - .5) * d12 * sin_factor - s * r->d11 / root1) / root2;
    if (ell >= 4) {
      d04 = ((-y + (18. * x * x + 6.) / (sn * sn)) * r->d20 - 6. * x * s * r->dp / r->spin_root) / (root2 * root3);
      d2m4 = (-(6. * x + 4.) * d2m3 / sn - root2 * r->d2m2) / root3;
      d4m4 =
          (-REAL_C(7.) / 5. * (y - 6.) * r->d2m2 + REAL_C(12.) / 5. * (-y + (9. * x + 26.) / minus) * d3m3) / (y - 12.);
    }
  }
  x132 = -.5 * root2 * iso;
  x242 = .25 * root2 * root3 * iso_p;

  real_t iso_dot2 = iso_dot * iso_dot, spin2 = x220 * x220;
  real_t pol_change = (quadrupole * iso_p_dot) * (quadrupole * iso_p_dot) + (iso_p + 1.) * delta_p;

  corr->temperature += r->tt * ((delta * (iso + 1.) + q2 * iso_dot2) * r->p + q2 * spin2 * r->d2m2 +
                                REAL_C(8.) / y * iso_dot2 * quadrupole * r->dm11);
  corr->plus += r->ee * (2. * quadrupole * x121 * x132 * d13 + pol_change * r->d22 + q2 * x242 * x220 * d04);
  corr->minus += r->ee * ((spin2 * r->p + x242 * x242 * d4m4) * q2 / 2. +
                          quadrupole * (x121 * x121 * r->dm11 + x132 * x132 * d3m3) + pol_change * r->d2m2);
  corr->cross += r->te * ((delta + iso * delta_p) * r->d20 +
                          2. * iso_dot * quadrupole * (x121 * r->d11 + x132 * d1m3) / r->ell_root +
                          q2 * (.5 * x220 * d2m4 * x242 + (.5 * spin2 + iso_p_dot * iso_dot) * r->d20));
}

/* CorrFuncFullSky uses Max_l - lensed_convolution_margin + 750. */
/* Parse the upstream decimal entries as real_t, including signed TE. */
#define LENS_ROW(tt, ee, te, pp) {REAL_C(tt), REAL_C(ee), REAL_C(te), REAL_C(pp)}
static const struct {
  real_t tt, ee, te, pp;
} high_l[] = {
#include "high_l_template.inc"
};
#undef LENS_ROW
_Static_assert(sizeof high_l / sizeof high_l[0] >= CMB_HIGH_MAX_ELL - 1, "Insufficient lensing template support");

angular_power_t camb_unlensed_template(int ell) {
  if (ell < 2 || (size_t)(ell - 2) >= sizeof high_l / sizeof high_l[0]) return (angular_power_t){0};
  size_t index = (size_t)(ell - 2);
  return (angular_power_t){.tt = high_l[index].tt, .ee = high_l[index].ee, .te = high_l[index].te};
}

struct angle_grid {
  size_t points;
  real_t step;
  int stride, taper;
};

/* CorrFuncFullSkyImpl keeps its original angular spacing on the short
 * interval. AccurateBB removes both truncation and correlation subsampling. */
static int camb_angles(int input_lmax, real_t accuracy, int accurate_bb, struct angle_grid* angles) {
  if (!(accuracy >= CAMB_MIN_BOOST && accuracy <= CAMB_MAX_BOOST) || (accurate_bb != 0 && accurate_bb != 1)) return 1;
  real_t intervals = real_floor(input_lmax * data.camb_sampling.lens_samples_per_ell * accuracy);
  real_t step = data.math.pi / intervals;
  if (input_lmax > data.camb_sampling.lens_refine_above) step /= data.camb_sampling.lens_refinement;
  real_t divisor = accurate_bb ? 1. : real_fmax(1., data.camb_sampling.lens_range_divisor / accuracy);
  /* CAMB counts intervals after converting the angular step back to
   * an integer. In particular, its 800-mode grid truncates to 1599
   * intervals before applying the range divisor. Preserve only this
   * discrete choice. The actual theta values still use the full step. */
  const real_t grid_pi = equation_camb_grid_coordinate(data.math.pi);
  real_t grid_step = equation_camb_grid_coordinate(grid_pi / intervals);
  if (input_lmax > data.camb_sampling.lens_refine_above)
    grid_step = equation_camb_grid_coordinate(grid_step / data.camb_sampling.lens_refinement);
  real_t full = real_floor(equation_camb_grid_coordinate(grid_pi / grid_step));
  size_t points = (size_t)equation_camb_grid_coordinate(full / equation_camb_grid_coordinate(divisor));
  if (points < 2 || points > data.camb_numerical.max_angular_steps) return 1;
  int stride = (int)real_fmax(
      1., real_fmin(real_round(data.camb_sampling.lens_stride / accuracy), real_floor(2. * divisor) - 1.));
  int taper = accurate_bb ? 0 : (int)real_round(data.camb_sampling.lens_taper_radians / step);
  *angles = (struct angle_grid){points, step, stride, taper};
  return 0;
}

static real_t angle_weight(const struct angle_grid* angles, size_t index) {
  int offset = (int)index - (int)angles->points + data.camb_sampling.lens_taper_widths * angles->taper;
  if (offset <= 0 || !angles->taper) return 1.;
  /* Evaluate the Gaussian taper in solver precision. */
  real_t ratio = (real_t)offset / angles->taper;
  return real_exp(-.5 * ratio * ratio);
}

static struct correlations sum_correlations(const struct lens_kernel* kernel, int last, int stride, real_t x, real_t sn,
                                            real_t variance, real_t quadrupole) {
  struct correlations sum = {0}, high = {0};
  for (int ell = 2; ell <= last && (stride == 1 || ell <= data.camb_sampling.lens_dense_end); ++ell)
    correlation_add(kernel + ell, ell, x, sn, variance, quadrupole, &sum);
  if (stride == 1) return sum;
  for (int ell = data.camb_sampling.lens_dense_end + stride / 2; ell <= last; ell += stride)
    correlation_add(kernel + ell, ell, x, sn, variance, quadrupole, &high);
  sum.temperature += stride * high.temperature;
  sum.plus += stride * high.plus;
  sum.minus += stride * high.minus;
  sum.cross += stride * high.cross;
  return sum;
}

/* Keep the angular sum in a fixed order for every worker count. One
 * private recurrence per worker and one result row per block bound storage
 * independently of the number of angular samples. */
enum { maximum_angle_blocks = 64 };

struct lens_job {
  struct angle_grid angles;
  const struct lens_kernel* initial;
  int last, output_lmax;
  size_t blocks;
  angular_power_t* partial;
};

static int remap_angles(const void* context, size_t first, size_t stride) {
  const struct lens_job* job = context;
  size_t bytes = ((size_t)job->last + 1) * sizeof *job->initial;
  struct lens_kernel* kernel = malloc(bytes);
  if (!kernel) return 1;
  memcpy(kernel, job->initial, bytes);
  const struct angle_grid* angles = &job->angles;
  size_t interior = angles->points - 1;
  for (size_t block = first; block < job->blocks; block = camb_stage_next(block, stride)) {
    size_t begin = 1 + interior * block / job->blocks;
    size_t end = 1 + interior * (block + 1) / job->blocks;
    angular_power_t* output = job->partial + block * (job->output_lmax + 1);
    for (size_t i = begin; i < end; ++i) {
      if (camb_cancelled()) {
        free(kernel);
        return 1;
      }
      real_t theta = i * angles->step, sn = real_sin(theta), x = real_cos(theta);
      real_t variance, quadrupole;
      real_t weight = angles->step * data.math.two_pi * sn * angle_weight(angles, i);
      angular_kernels(kernel, job->last, theta, x, sn * sn, &variance, &quadrupole);
      struct correlations corr = sum_correlations(kernel, job->last, angles->stride, x, sn, variance, quadrupole);
      for (int ell = 2; ell <= job->output_lmax; ++ell) {
        const struct lens_kernel* r = kernel + ell;
        real_t plus = corr.plus * r->d22, minus = corr.minus * r->d2m2;
        output[ell].tt += weight * corr.temperature * r->p;
        output[ell].ee += .5 * weight * (plus + minus);
        output[ell].bb += .5 * weight * (plus - minus);
        output[ell].te += weight * corr.cross * r->d20;
      }
    }
  }
  free(kernel);
  return 0;
}

static int sum_angles(struct lens_job* job, unsigned workers, angular_power_t* out) {
  size_t width = (size_t)job->output_lmax + 1;
  job->blocks = job->angles.points - 1;
  if (job->blocks > maximum_angle_blocks) job->blocks = maximum_angle_blocks;
  job->partial = calloc(job->blocks * width, sizeof *job->partial);
  if (!job->partial) return 1;
  int failed = camb_parallel_named("Lensing blocks", job, workers, job->blocks, remap_angles);
  if (!failed) {
    /* Pairwise reduction limits cancellation in the small BB signal. */
    for (size_t step = 1; step < job->blocks; step *= 2) {
      for (size_t b = 0; b + step < job->blocks; b += 2 * step) {
        angular_power_t* left = job->partial + b * width;
        const angular_power_t* right = left + step * width;
        for (size_t ell = 2; ell < width; ++ell) {
          left[ell].tt += right[ell].tt;
          left[ell].ee += right[ell].ee;
          left[ell].bb += right[ell].bb;
          left[ell].te += right[ell].te;
        }
      }
    }
    memcpy(out, job->partial, width * sizeof *out);
  }
  free(job->partial);
  return failed;
}

int camb_lens_scalar_parallel(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                              camb_lensing_options_t options, angular_power_t* output) {
  size_t angular_steps = options.angular_steps;
  real_t accuracy = options.accuracy;
  int accurate_bb = options.accurate_bb;
  int extrapolate = options.use_template || accuracy > 0.;
  struct lens_kernel* kernel;
  int rc = 1;
  struct angle_grid angles = {0};

  if (!unlensed || !phi_phi || !output || output == unlensed || output_lmax < 2 || output_lmax > input_lmax ||
      input_lmax > CMB_HIGH_MAX_ELL || (accuracy != 0. && angular_steps) || (accuracy == 0. && accurate_bb) ||
      options.workers > data.cmb_projection.max_workers)
    return 1;
  int last = input_lmax + (extrapolate ? CAMB_LENS_TEMPLATE_EXTENSION : 0);
  if (last > CMB_HIGH_MAX_ELL) last = CMB_HIGH_MAX_ELL;
  if (accuracy != 0.) {
    if (camb_angles(input_lmax, accuracy, accurate_bb, &angles)) return 1;
  } else {
    if (!angular_steps)
      angular_steps = (size_t)last * data.camb_numerical.default_angular_step_factor +
                      data.camb_numerical.default_angular_step_offset;
    if (angular_steps < (size_t)last * data.camb_numerical.min_angular_step_factor ||
        angular_steps > data.camb_numerical.max_angular_steps)
      return 1;
    angles = (struct angle_grid){angular_steps, data.math.pi / angular_steps, 1, 0};
  }
  kernel = calloc((size_t)last + 1, sizeof *kernel);
  if (!kernel) return 1;
  for (int ell = 2; ell <= input_lmax; ++ell) {
    const angular_power_t* p = unlensed + ell;
    struct lens_kernel* r = kernel + ell;
    real_t weight = (REAL_C(2.) * ell + REAL_C(1.)) / (data.math.four_pi);

    if (!real_isfinite(p->tt) || p->tt < 0. || !real_isfinite(p->ee) || p->ee < 0. || !real_isfinite(p->te) ||
        p->bb != 0. || !real_isfinite(phi_phi[ell]) || phi_phi[ell] < 0.)
      goto out_free;
    multipole_factors(r, ell);
    r->deflection = weight * r->ell_factor * phi_phi[ell];
    r->tt = weight * p->tt;
    r->ee = weight * p->ee;
    r->te = weight * p->te;
  }
  if (accuracy != 0. && input_lmax >= data.camb_sampling.lens_sanity_ell &&
      kernel[data.camb_sampling.lens_sanity_ell].deflection > data.camb_sampling.lens_sanity_amplitude)
    goto out_free;
  if (last > input_lmax) {
    /* Templates hold D_l for primary fields and [l(l+1)]^2 C_l / 2pi
     * for the potential. Normalize all primary channels to the final TT. */
    real_t ll = input_lmax * (input_lmax + REAL_C(1.));
    real_t primary = ll * unlensed[input_lmax].tt / high_l[input_lmax - 2].tt;
    real_t potential = ll * ll * phi_phi[input_lmax] / high_l[input_lmax - 2].pp;
    if (!real_isfinite(primary) || !real_isfinite(potential)) goto out_free;
    for (int ell = input_lmax + 1; ell <= last; ++ell) {
      struct lens_kernel* r = kernel + ell;
      multipole_factors(r, ell);
      real_t weight = (REAL_C(2.) * ell + REAL_C(1.)) / (data.math.four_pi * r->ell_factor);
      r->tt = weight * primary * high_l[ell - 2].tt;
      r->ee = weight * primary * high_l[ell - 2].ee;
      r->te = weight * primary * high_l[ell - 2].te;
      r->deflection = weight * potential * high_l[ell - 2].pp;
    }
    if (kernel[input_lmax + 1].deflection > data.cmb_projection.max_template_deflection) goto out_free;
  }
  struct lens_job job = {.angles = angles, .initial = kernel, .last = last, .output_lmax = output_lmax};
  if (sum_angles(&job, options.workers, output)) goto out_free;
  for (int ell = 2; ell <= output_lmax; ++ell) {
    angular_power_t* p = output + ell;

    p->tt += unlensed[ell].tt;
    p->ee += unlensed[ell].ee;
    p->te += unlensed[ell].te;
    if (!real_isfinite(p->tt) || !real_isfinite(p->ee) || !real_isfinite(p->bb) || !real_isfinite(p->te)) goto out_free;
  }
  rc = 0;
out_free:
  free(kernel);
  return rc;
}

int camb_lens_scalar(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                     size_t angular_steps, angular_power_t* output) {
  const camb_lensing_options_t options = {.angular_steps = angular_steps};
  return camb_lens_scalar_parallel(unlensed, phi_phi, input_lmax, output_lmax, options, output);
}

int camb_lens_scalar_template(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                              size_t angular_steps, angular_power_t* output) {
  const camb_lensing_options_t options = {.angular_steps = angular_steps, .use_template = 1};
  return camb_lens_scalar_parallel(unlensed, phi_phi, input_lmax, output_lmax, options, output);
}

int camb_lens_scalar_sampled(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                             real_t accuracy, int accurate_bb, angular_power_t* output) {
  if (!(accuracy > 0.)) return 1;
  const camb_lensing_options_t options = {.accuracy = accuracy, .accurate_bb = accurate_bb};
  return camb_lens_scalar_parallel(unlensed, phi_phi, input_lmax, output_lmax, options, output);
}
