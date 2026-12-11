/* Port of CAMB CorrFuncFullSkyImpl, from lensing.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_lensing_internal.h>
#include <cmb/cmb.h>
#include <constants.h>
#include <equations.h>
#include <helpers/real.h>
#include <stdlib.h>
#include <string.h>

/** Per-multipole Wigner-d values, spin factors, and weighted input spectra. */
struct lens_kernel {
  real_t p, dp, d11, dm11, d22, d2m2, d20;
  real_t ell_factor, spin_factor, spin_root;
  real_t ell_root, root1, root2, root3;
  real_t deflection, tt, ee, te;
};

/** Accumulated lensed correlation functions at one angular separation. */
struct correlations {
  real_t temperature, plus, minus, cross;
};

/** Precompute multipole-dependent spin normalizations for one ell.
 * The spin normalizations depend only on ell, even when the correlation
 * function is evaluated at thousands of different angles.
 * @param r Kernel row to populate.
 * @param ell Multipole order, at least two. */
static void multipole_factors(struct lens_kernel* r, int ell) {
  r->ell_factor = equation_ell_factor(ell);
  r->spin_factor = equation_spin_two_factor(ell);
  r->spin_root = equation_spin_two_norm(ell);
  r->ell_root = real_sqrt(r->ell_factor);
  r->root1 = real_sqrt(r->spin_factor);
  if (ell >= 3) r->root2 = real_sqrt((ell + REAL_C(3.)) * (ell - REAL_C(2.)));
  if (ell >= 4) r->root3 = real_sqrt((ell - REAL_C(3.)) * (ell + REAL_C(4.)));
}

/** Fill Legendre and spin-2 Wigner-d kernels and deflection moments at angle theta.
 * @param kernel Array indexed by ell up to lmax.
 * @param lmax Highest multipole to evaluate.
 * @param theta Separation angle in radians.
 * @param x cos(theta).
 * @param sin2 sin^2(theta).
 * @param variance Output isotropic deflection variance C_gl(0) - C_gl(theta).
 * @param quadrupole Output anisotropic deflection moment C_gl,2(theta). */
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
    if (small > CAMB_LENS_SERIES_TRANSITION)
      r->d2m2 = ((y - (4. * x + 8.) / minus) * p + REAL_C(4.) / ratio * (-minus + (x + 2.) / y) * dp) / s;
    else
      r->d2m2 = y * s * t2 * t2 * (REAL_C(1.) / 384. - small / 23040.);
    r->d20 = (2. * x * dp - y * p) / r->spin_root;
    *variance += (1. - r->d11) * r->deflection;
    *quadrupole += r->dm11 * r->deflection;
  }
}

/** Accumulate one multipole's contribution to the lensed correlation functions.
 * @param r Precomputed kernel and spectrum entry for ell.
 * @param ell Multipole order, at least two.
 * @param x cos(theta).
 * @param sn sin(theta).
 * @param variance Deflection variance C_gl(0) - C_gl(theta).
 * @param quadrupole Deflection quadrupole C_gl,2(theta).
 * @param corr Running correlation-function accumulators. */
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
/** Initialize one row of the CAMB high-multipole template.
 * @param tt Temperature power.
 * @param ee E-mode power.
 * @param te Temperature and E-mode cross-power.
 * @param pp Lensing potential power.
 * @return Four binary128 entries in template order.
 */
#define LENS_ROW(tt, ee, te, pp) {REAL_C(tt), REAL_C(ee), REAL_C(te), REAL_C(pp)}
/** High-ell fiducial D_ell template from CAMB indexed by ell - 2. */
static const struct {
  real_t tt, ee, te, pp;
} high_l[] = {
#include "high_l_template.inc"
};
#undef LENS_ROW
_Static_assert(sizeof high_l / sizeof high_l[0] >= ANGULAR_GRID_MAX_ELL - 1, "Insufficient lensing template support");

angular_power_t camb_unlensed_template(int ell) {
  if (ell < 2 || (size_t)(ell - 2) >= sizeof high_l / sizeof high_l[0]) return (angular_power_t){0};
  size_t index = (size_t)(ell - 2);
  return (angular_power_t){.tt = high_l[index].tt, .ee = high_l[index].ee, .te = high_l[index].te};
}

/** Angular quadrature grid, correlation subsampling stride, and taper width. */
struct angle_grid {
  size_t points;
  real_t step;
  int stride, taper;
};

/** Build the CAMB angular quadrature grid for scalar lensing.
 * CorrFuncFullSkyImpl keeps its original angular spacing on the short
 * interval. accurate_bb removes both truncation and correlation subsampling.
 * @param input_lmax Maximum unlensed input multipole.
 * @param accuracy Boost factor within [CAMB_MIN_BOOST, CAMB_MAX_BOOST].
 * @param accurate_bb One for full-sky unsampled integration, zero for default tapering.
 * @param angles Output quadrature grid descriptor.
 * @return Zero on success, one on invalid options or out-of-range grid size. */
static int camb_angles(int input_lmax, real_t accuracy, int accurate_bb, struct angle_grid* angles) {
  if (!(accuracy >= CAMB_MIN_BOOST && accuracy <= CAMB_MAX_BOOST) || (accurate_bb != 0 && accurate_bb != 1)) return 1;
  real_t intervals = real_floor(input_lmax * CAMB_LENS_SAMPLES_PER_ELL * accuracy);
  real_t step = MATH_PI / intervals;
  if (input_lmax > CAMB_LENS_REFINE_ABOVE) step /= CAMB_LENS_REFINEMENT;
  real_t divisor = accurate_bb ? 1. : real_fmax(1., CAMB_LENS_RANGE_DIVISOR / accuracy);
  /* CAMB counts intervals after converting the angular step back to
   * an integer. In particular, its 800-mode grid truncates to 1599
   * intervals before applying the range divisor. Preserve only this
   * discrete choice. The actual theta values still use the full step. */
  const real_t grid_pi = equation_camb_grid_coordinate(MATH_PI);
  real_t grid_step = equation_camb_grid_coordinate(grid_pi / intervals);
  if (input_lmax > CAMB_LENS_REFINE_ABOVE) grid_step = equation_camb_grid_coordinate(grid_step / CAMB_LENS_REFINEMENT);
  real_t full = real_floor(equation_camb_grid_coordinate(grid_pi / grid_step));
  size_t points = (size_t)equation_camb_grid_coordinate(full / equation_camb_grid_coordinate(divisor));
  if (points < 2 || points > ANGULAR_GRID_MAX_STEPS) return 1;
  int stride = (int)real_fmax(1., real_fmin(real_round(CAMB_LENS_STRIDE / accuracy), real_floor(2. * divisor) - 1.));
  int taper = accurate_bb ? 0 : (int)real_round(CAMB_LENS_TAPER_RADIANS / step);
  *angles = (struct angle_grid){points, step, stride, taper};
  return 0;
}

/** Evaluate the Gaussian endpoint taper weight for one angular sample.
 * @param angles Quadrature grid descriptor.
 * @param index Sample index along the grid.
 * @return Taper weight in (0, 1]. */
static real_t angle_weight(const struct angle_grid* angles, size_t index) {
  int offset = (int)index - (int)angles->points + CAMB_LENS_TAPER_WIDTHS * angles->taper;
  if (offset <= 0 || !angles->taper) return 1.;
  /* Evaluate the Gaussian taper in solver precision. */
  real_t ratio = (real_t)offset / angles->taper;
  return real_exp(-.5 * ratio * ratio);
}

/** Sum lensed correlation functions over ell with optional high-ell striding.
 * @param kernel Kernel array indexed by ell up to last.
 * @param last Maximum multipole included in the sum.
 * @param stride Multipole stride beyond lens_dense_end (1 for dense sum).
 * @param x cos(theta).
 * @param sn sin(theta).
 * @param variance Deflection variance C_gl(0) - C_gl(theta).
 * @param quadrupole Deflection quadrupole C_gl,2(theta).
 * @return Total correlation values at this angle. */
static struct correlations sum_correlations(const struct lens_kernel* kernel, int last, int stride, real_t x, real_t sn,
                                            real_t variance, real_t quadrupole) {
  struct correlations sum = {0}, high = {0};
  for (int ell = 2; ell <= last && (stride == 1 || ell <= CAMB_LENS_DENSE_END); ++ell)
    correlation_add(kernel + ell, ell, x, sn, variance, quadrupole, &sum);
  if (stride == 1) return sum;
  for (int ell = CAMB_LENS_DENSE_END + stride / 2; ell <= last; ell += stride)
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
/** Upper bound on fixed angular blocks for deterministic parallel reduction. */
enum { maximum_angle_blocks = 64 };

/** Shared read-only inputs and per-block output buffers for parallel lensing. */
struct lens_job {
  struct angle_grid angles;
  const struct lens_kernel* initial;
  int last, output_lmax;
  camb_lens_blocks_t blocks;
};

/** Integrate assigned blocks of interior angular samples into their own partial spectra.
 * @param context Pointer to struct lens_job.
 * @param first First block index owned by this worker.
 * @param stride Stride between assigned block indices.
 * @return Zero on success, one on allocation failure or cancellation. */
static int remap_angles(const void* context, size_t first, size_t stride) {
  const struct lens_job* job = context;
  size_t bytes = ((size_t)job->last + 1) * sizeof *job->initial;
  struct lens_kernel* kernel = malloc(bytes);
  if (!kernel) return 1;
  memcpy(kernel, job->initial, bytes);
  const struct angle_grid* angles = &job->angles;
  size_t interior = angles->points - 1;
  for (size_t block = first; block < job->blocks.count; block = camb_stage_next(block, stride)) {
    size_t begin = 1 + interior * block / job->blocks.count;
    size_t end = 1 + interior * (block + 1) / job->blocks.count;
    angular_power_t* output = job->blocks.partial + block * (job->output_lmax + 1);
    for (size_t i = begin; i < end; ++i) {
      if (camb_cancelled()) {
        free(kernel);
        return 1;
      }
      real_t theta = i * angles->step, sn = real_sin(theta), x = real_cos(theta);
      real_t variance, quadrupole;
      real_t weight = angles->step * MATH_TWO_PI * sn * angle_weight(angles, i);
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

int camb_sum_lens_blocks(camb_lens_blocks_t* blocks, size_t interior, int output_lmax, unsigned workers,
                         camb_stage_fn stage, const void* context, angular_power_t* out,
                         camb_gradient_power_t* gradients) {
  if (!blocks || !interior || (out == NULL) == (gradients == NULL)) return 1;
  *blocks = (camb_lens_blocks_t){0};
  size_t width = (size_t)output_lmax + 1;
  blocks->count = interior < maximum_angle_blocks ? interior : maximum_angle_blocks;
  if (gradients)
    blocks->gradients = calloc(blocks->count * width, sizeof *blocks->gradients);
  else
    blocks->partial = calloc(blocks->count * width, sizeof *blocks->partial);
  if (!blocks->gradients && !blocks->partial) return 1;
  int failed =
      camb_parallel_named(gradients ? "Gradient blocks" : "Lensing blocks", context, workers, blocks->count, stage);
  if (!failed) {
    /* Pairwise reduction limits cancellation in the small BB signal. */
    for (size_t step = 1; step < blocks->count; step *= 2) {
      for (size_t b = 0; b + step < blocks->count; b += 2 * step) {
        size_t left = b * width, right = (b + step) * width;
        for (size_t ell = 2; ell < width; ++ell) {
          if (gradients) {
            for (int j = 0; j < CAMB_GRADIENT_COUNT; ++j)
              blocks->gradients[left + ell].value[j] += blocks->gradients[right + ell].value[j];
          } else {
            angular_power_t* a = blocks->partial + left + ell;
            const angular_power_t* p = blocks->partial + right + ell;
            a->tt += p->tt;
            a->ee += p->ee;
            a->bb += p->bb;
            a->te += p->te;
          }
        }
      }
    }
    if (gradients)
      memcpy(gradients, blocks->gradients, width * sizeof *gradients);
    else
      memcpy(out, blocks->partial, width * sizeof *out);
  }
  free(blocks->partial);
  free(blocks->gradients);
  *blocks = (camb_lens_blocks_t){0};
  return failed;
}

/** Compute the curved-sky correction including optional high-order extrapolation.
 * @param unlensed Raw primary spectra indexed by angular order.
 * @param phi_phi Dimensionless potential power through @p input_lmax.
 * @param input_lmax End of the primary band.
 * @param output_lmax Last requested output order.
 * @param options Angular sampling, continuation and worker settings.
 * @param output Raw corrections through @p output_lmax.
 * @return Zero on success, one on failure or cancellation.
 */
static int curved_correction(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                             camb_lensing_options_t options, angular_power_t* output) {
  size_t angular_steps = options.angular_steps;
  real_t accuracy = options.accuracy;
  int accurate_bb = options.accurate_bb;
  int extrapolate = options.use_template || accuracy > 0.;
  struct lens_kernel* kernel;
  int rc = 1;
  struct angle_grid angles = {0};

  int last = input_lmax + (extrapolate ? CAMB_LENS_TEMPLATE_EXTENSION : 0);
  if (last > ANGULAR_GRID_MAX_ELL) last = ANGULAR_GRID_MAX_ELL;
  if (accuracy != 0.) {
    if (camb_angles(input_lmax, accuracy, accurate_bb, &angles)) return 1;
  } else {
    if (!angular_steps)
      angular_steps = (size_t)last * ANGULAR_GRID_DEFAULT_STEP_FACTOR + ANGULAR_GRID_DEFAULT_STEP_OFFSET;
    if (angular_steps < (size_t)last * ANGULAR_GRID_MIN_STEP_FACTOR || angular_steps > ANGULAR_GRID_MAX_STEPS) return 1;
    angles = (struct angle_grid){angular_steps, MATH_PI / angular_steps, 1, 0};
  }
  kernel = calloc((size_t)last + 1, sizeof *kernel);
  if (!kernel) return 1;
  for (int ell = 2; ell <= input_lmax; ++ell) {
    const angular_power_t* p = unlensed + ell;
    struct lens_kernel* r = kernel + ell;
    real_t weight = (REAL_C(2.) * ell + REAL_C(1.)) / (MATH_FOUR_PI);

    multipole_factors(r, ell);
    r->deflection = weight * r->ell_factor * phi_phi[ell];
    r->tt = weight * p->tt;
    r->ee = weight * p->ee;
    r->te = weight * p->te;
  }
  if (accuracy != 0. && input_lmax >= CAMB_LENS_SANITY_ELL &&
      kernel[CAMB_LENS_SANITY_ELL].deflection > CAMB_LENS_SANITY_AMPLITUDE)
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
      real_t weight = (REAL_C(2.) * ell + REAL_C(1.)) / (MATH_FOUR_PI * r->ell_factor);
      r->tt = weight * primary * high_l[ell - 2].tt;
      r->ee = weight * primary * high_l[ell - 2].ee;
      r->te = weight * primary * high_l[ell - 2].te;
      r->deflection = weight * potential * high_l[ell - 2].pp;
    }
    if (kernel[input_lmax + 1].deflection > CMB_PROJECTION_MAX_TEMPLATE_DEFLECTION) goto out_free;
  }
  struct lens_job job = {.angles = angles, .initial = kernel, .last = last, .output_lmax = output_lmax};
  rc = camb_sum_lens_blocks(&job.blocks, angles.points - 1, output_lmax, options.workers, remap_angles, &job, output,
                            NULL);
out_free:
  free(kernel);
  return rc;
}

const char* camb_lensing_method_name(camb_lensing_method_t method) {
  if (camb_lensing_curved(method)) return "curved";
  if (method == CAMB_LENS_FLAT_SKY) return "flat";
  if (method == CAMB_LENS_HARMONIC) return "harmonic";
  return NULL;
}

int camb_lensing_margin(camb_lensing_method_t method) {
  if (camb_lensing_curved(method)) return CAMB_LENS_CONVOLUTION_MARGIN;
  if (method == CAMB_LENS_FLAT_SKY || method == CAMB_LENS_HARMONIC) return CAMB_LENS_ALTERNATE_MARGIN;
  return 0;
}

int camb_lens_inputs_valid(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                           unsigned workers) {
  if (!unlensed || !phi_phi || output_lmax < 2 || output_lmax > input_lmax || input_lmax > ANGULAR_GRID_MAX_ELL ||
      workers > CMB_MAX_WORKERS || camb_cancelled())
    return 0;
  for (int ell = 2; ell <= input_lmax; ++ell) {
    const angular_power_t* p = unlensed + ell;
    if (!real_isfinite(p->tt) || p->tt < 0. || !real_isfinite(p->ee) || p->ee < 0. || !real_isfinite(p->te) ||
        p->bb != 0. || !real_isfinite(phi_phi[ell]) || phi_phi[ell] < 0.)
      return 0;
  }
  return 1;
}

int camb_lens_scalar_parallel(const angular_power_t* unlensed, const real_t* phi_phi, int input_lmax, int output_lmax,
                              camb_lensing_options_t options, angular_power_t* output) {
  if (!output || output == unlensed ||
      (options.accuracy != 0. &&
       (!(options.accuracy >= CAMB_MIN_BOOST && options.accuracy <= CAMB_MAX_BOOST) || options.angular_steps)) ||
      (options.accurate_bb != 0 && options.accurate_bb != 1) ||
      !camb_lens_inputs_valid(unlensed, phi_phi, input_lmax, output_lmax, options.workers))
    return 1;
  if (options.method == CAMB_LENS_HARMONIC) {
    if (options.angular_steps || options.use_template) return 1;
    return camb_harmonic_lensing(unlensed, phi_phi, input_lmax, output_lmax, options, output);
  }
  if (options.harmonic_grid) return 1;
  if (camb_lensing_curved(options.method)) {
    if ((!options.accuracy && options.accurate_bb) ||
        curved_correction(unlensed, phi_phi, input_lmax, output_lmax, options, output))
      return 1;
  } else if (options.method == CAMB_LENS_FLAT_SKY) {
    if (options.angular_steps || options.use_template ||
        camb_flat_lensing_correction(unlensed, phi_phi, input_lmax, output_lmax, options, output))
      return 1;
  } else {
    return 1;
  }
  /* Both correlation methods integrate changes to the primary spectra.
   * Keep the unmodified primary term out of the angular reduction. */
  for (int ell = 2; ell <= output_lmax; ++ell) {
    angular_power_t* p = output + ell;
    p->tt += unlensed[ell].tt;
    p->ee += unlensed[ell].ee;
    p->te += unlensed[ell].te;
    if (!real_isfinite(p->tt) || !real_isfinite(p->ee) || !real_isfinite(p->bb) || !real_isfinite(p->te)) return 1;
  }
  return 0;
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
