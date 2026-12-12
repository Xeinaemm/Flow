/* Port of CAMB 1.6.6 CorrFuncFullSkyImpl, from lensing.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor.
 */
#include <camb/camb_lensing.h>
#include <cmb/cmb.h>
#include <constants.h>
#include <math.h>
#include <stdlib.h>

struct lens_kernel {
  double p, dp, d11, dm11, d22, d2m2, d20;
  double ell_factor, spin_factor, spin_root;
  double deflection, tt, ee, te;
};

struct correlations {
  double temperature, plus, minus, cross;
};

static void angular_kernels(struct lens_kernel *kernel, int lmax, double theta,
			    double x, double sin2, double *variance,
			    double *quadrupole)
{
  double previous = 1., current = x;
  double minus = 1. - x, plus = 1. + x, ratio = minus / plus;

  *variance = *quadrupole = 0.;
  for (int ell = 2; ell <= lmax; ++ell) {
    struct lens_kernel *r = kernel + ell;
    double y = r->ell_factor, s = r->spin_factor;
    double p = ((2. * ell - 1.) * x * current - (ell - 1.) * previous) / ell;
    double dp = ell * (current - x * p) / sin2;
    double t2 = theta * theta;
    double small = (3. * y - 8.) * t2;

    previous = current;
    current = p;
    r->p = p;
    r->dp = dp;
    r->d11 = p + minus * dp / y;
    r->dm11 = plus * dp / y - p;
    r->d22 = ((y + (4. * x - 8.) / plus) * p +
	      4. * ratio * (plus + (x - 2.) / y) * dp) /
	     s;
    if (small > policy_constants.camb_numerical.lensing_series_transition)
      r->d2m2 = ((y - (4. * x + 8.) / minus) * p +
		 4. / ratio * (-minus + (x + 2.) / y) * dp) /
		s;
    else
      r->d2m2 = y * s * t2 * t2 * (1. / 384. - small / 23040.);
    r->d20 = (2. * x * dp - y * p) / r->spin_root;
    *variance += (1. - r->d11) * r->deflection;
    *quadrupole += r->dm11 * r->deflection;
  }
}

static void correlation_add(const struct lens_kernel *r, int ell, double x,
			    double sn, double variance, double quadrupole,
			    struct correlations *corr)
{
  double y = r->ell_factor, s = r->spin_factor;
  double root1 = sqrt(s), root2 = 0., root3 = 0.;
  double d13 = 0., d1m3 = 0., d3m3 = 0., d04 = 0., d4m4 = 0., d2m4 = 0.;
  double minus = 1. - x, plus = 1. + x;
  double iso = exp(-y * variance / 4.);
  double iso_p = iso * (1. + variance);
  double iso_dot = -y / 4. * iso;
  double iso_p_dot = (1. - y / 4.) * iso_p;
  double x220 = r->spin_root / 4. * iso;
  double x121 = -.5 * root1 * iso, x132, x242;
  double q2 = quadrupole * quadrupole;

  if (ell >= 3) {
    double d1m2 = sn / root1 * (r->dp - 2. / minus * r->dm11);
    double d12 = sn / root1 * (r->dp - 2. / plus * r->d11);
    double sin_factor = 4. / sn, d2m3;

    root2 = sqrt((ell + 3.) * (ell - 2.));
    d1m3 = (-(x + .5) * d1m2 * sin_factor - s * r->dm11 / root1) / root2;
    d2m3 = (-plus * r->d2m2 * sin_factor - root1 * d1m2) / root2;
    d3m3 = (-(x + 1.5) * d2m3 * sin_factor - root1 * d1m3) / root2;
    d13 = ((x - .5) * d12 * sin_factor - s * r->d11 / root1) / root2;
    if (ell >= 4) {
      root3 = sqrt((ell - 3.) * (ell + 4.));
      d04 = ((-y + (18. * x * x + 6.) / (sn * sn)) * r->d20 -
	     6. * x * s * r->dp / r->spin_root) /
	    (root2 * root3);
      d2m4 = (-(6. * x + 4.) * d2m3 / sn - root2 * r->d2m2) / root3;
      d4m4 = (-7. / 5. * (y - 6.) * r->d2m2 +
	      12. / 5. * (-y + (9. * x + 26.) / minus) * d3m3) /
	     (y - 12.);
    }
  }
  x132 = -.5 * root2 * iso;
  x242 = .25 * root2 * root3 * iso_p;

  double iso_dot2 = iso_dot * iso_dot, spin2 = x220 * x220;
  double pol_change = (quadrupole * iso_p_dot) * (quadrupole * iso_p_dot) +
		      (iso_p + 1.) * (iso_p - 1.);

  corr->temperature +=
      r->tt * ((expm1(-y * variance / 2.) + q2 * iso_dot2) * r->p +
	       q2 * spin2 * r->d2m2 + 8. / y * iso_dot2 * quadrupole * r->dm11);
  corr->plus += r->ee * (2. * quadrupole * x121 * x132 * d13 +
			 pol_change * r->d22 + q2 * x242 * x220 * d04);
  corr->minus +=
      r->ee * ((spin2 * r->p + x242 * x242 * d4m4) * q2 / 2. +
	       quadrupole * (x121 * x121 * r->dm11 + x132 * x132 * d3m3) +
	       pol_change * r->d2m2);
  corr->cross += r->te * ((iso * iso_p - 1.) * r->d20 +
			  2. * iso_dot * quadrupole *
			      (x121 * r->d11 + x132 * d1m3) / sqrt(y) +
			  q2 * (.5 * x220 * d2m4 * x242 +
				(.5 * spin2 + iso_p_dot * iso_dot) * r->d20));
}

/* CorrFuncFullSky uses Max_l - lensed_convolution_margin + 750. */
static const struct {
  double tt, ee, te, pp;
} high_l[] = {
#include "high_l_template.inc"
};
_Static_assert(sizeof high_l / sizeof high_l[0] >=
		   CMB_HIGH_MAX_ELL + CAMB_LENS_TEMPLATE_EXTENSION - 1,
	       "Insufficient lensing template support");

static int lens_scalar(const angular_power_t *unlensed, const double *phi_phi,
		       int input_lmax, int output_lmax, size_t angular_steps,
		       angular_power_t *output, int extrapolate)
{
  struct lens_kernel *kernel;
  int rc = 1;
  double dtheta;

  if (!unlensed || !phi_phi || !output || output == unlensed ||
      output_lmax < 2 || output_lmax > input_lmax ||
      input_lmax > CMB_HIGH_MAX_ELL)
    return 1;
  int last = input_lmax + (extrapolate ? CAMB_LENS_TEMPLATE_EXTENSION : 0);
  if (!angular_steps)
    angular_steps =
	(size_t)last *
	    policy_constants.camb_numerical.default_angular_step_factor +
	policy_constants.camb_numerical.default_angular_step_offset;
  if (angular_steps <
	  (size_t)last *
	      policy_constants.camb_numerical.min_angular_step_factor ||
      angular_steps > policy_constants.camb_numerical.max_angular_steps)
    return 1;
  kernel = calloc((size_t)last + 1, sizeof *kernel);
  if (!kernel)
    return 1;
  for (int ell = 2; ell <= input_lmax; ++ell) {
    const angular_power_t *p = unlensed + ell;
    struct lens_kernel *r = kernel + ell;
    double weight = (2. * ell + 1.) / (4. * pi);

    if (!isfinite(p->tt) || p->tt < 0. || !isfinite(p->ee) || p->ee < 0. ||
	!isfinite(p->te) || p->bb != 0. || !isfinite(phi_phi[ell]) ||
	phi_phi[ell] < 0.)
      goto out_free;
    r->ell_factor = ell * (ell + 1.);
    r->spin_factor = (ell - 1.) * (ell + 2.);
    r->spin_root = sqrt(r->ell_factor * r->spin_factor);
    r->deflection = weight * r->ell_factor * phi_phi[ell];
    r->tt = weight * p->tt;
    r->ee = weight * p->ee;
    r->te = weight * p->te;
  }
  if (extrapolate) {
    /* Templates hold D_l for primary fields and [l(l+1)]^2 C_l / 2pi
     * for the potential. Normalize all primary channels to the final TT. */
    double ll = input_lmax * (input_lmax + 1.);
    double primary = ll * unlensed[input_lmax].tt / high_l[input_lmax - 2].tt;
    double potential =
	ll * ll * phi_phi[input_lmax] / high_l[input_lmax - 2].pp;
    if (!isfinite(primary) || !isfinite(potential))
      goto out_free;
    for (int ell = input_lmax + 1; ell <= last; ++ell) {
      struct lens_kernel *r = kernel + ell;
      r->ell_factor = ell * (ell + 1.);
      r->spin_factor = (ell - 1.) * (ell + 2.);
      r->spin_root = sqrt(r->ell_factor * r->spin_factor);
      double weight = (2. * ell + 1.) / (4. * pi * r->ell_factor);
      r->tt = weight * primary * high_l[ell - 2].tt;
      r->ee = weight * primary * high_l[ell - 2].ee;
      r->te = weight * primary * high_l[ell - 2].te;
      r->deflection = weight * potential * high_l[ell - 2].pp;
    }
    if (kernel[input_lmax + 1].deflection >
	policy_constants.cmb_projection.max_template_deflection)
      goto out_free;
  }
  for (int ell = 0; ell <= output_lmax; ++ell)
    output[ell] = (angular_power_t){0};
  dtheta = pi / angular_steps;
  for (size_t i = 1; i < angular_steps; ++i) {
    double theta = i * dtheta, sn = sin(theta), x = cos(theta);
    double variance, quadrupole, weight = dtheta * (2. * pi) * sn;
    struct correlations corr = {0};

    angular_kernels(kernel, last, theta, x, sn * sn, &variance, &quadrupole);
    for (int ell = 2; ell <= last; ++ell)
      correlation_add(kernel + ell, ell, x, sn, variance, quadrupole, &corr);
    for (int ell = 2; ell <= output_lmax; ++ell) {
      const struct lens_kernel *r = kernel + ell;
      double plus = corr.plus * r->d22, minus = corr.minus * r->d2m2;
      output[ell].tt += weight * corr.temperature * r->p;
      output[ell].ee += .5 * weight * (plus + minus);
      output[ell].bb += .5 * weight * (plus - minus);
      output[ell].te += weight * corr.cross * r->d20;
    }
  }
  for (int ell = 2; ell <= output_lmax; ++ell) {
    angular_power_t *p = output + ell;

    p->tt += unlensed[ell].tt;
    p->ee += unlensed[ell].ee;
    p->te += unlensed[ell].te;
    if (!isfinite(p->tt) || !isfinite(p->ee) || !isfinite(p->bb) ||
	!isfinite(p->te))
      goto out_free;
  }
  rc = 0;
out_free:
  free(kernel);
  return rc;
}

int camb_lens_scalar(const angular_power_t *unlensed, const double *phi_phi,
		     int input_lmax, int output_lmax, size_t angular_steps,
		     angular_power_t *output)
{
  return lens_scalar(unlensed, phi_phi, input_lmax, output_lmax, angular_steps,
		     output, 0);
}

int camb_lens_scalar_template(const angular_power_t *unlensed,
			      const double *phi_phi, int input_lmax,
			      int output_lmax, size_t angular_steps,
			      angular_power_t *output)
{
  return lens_scalar(unlensed, phi_phi, input_lmax, output_lmax, angular_steps,
		     output, 1);
}
