/* Real Airy Ai for the turning points in the hyperspherical projection. */
#include <constants.h>
#include <numerics/numerics_airy.h>

/** Ai and Ai' at even integers. Values were computed at 384 and 512 bits
 * using MPFR ai, with a centered difference at h = 2^(-precision/4) for
 * Ai'. Both calculations agreed through all digits included here. */
static const struct {
  real_t x, value, slope;
} airy_nodes[] = {
    {-16., -REAL_C(1.430579316690996977774693643023439138408754e-01),
     -REAL_C(9.747644416212727179572594096247990326157246e-01)},
    {-14., -REAL_C(2.659834827840777983847914327271312451681063e-01),
     REAL_C(4.430248770028436411715168920641826913471758e-01)},
    {-12., -REAL_C(6.655517505437312947418966235959652630787041e-02),
     REAL_C(1.023110453367970729895984322362782832437465e+00)},
    {-10., REAL_C(4.024123848644319068943031402993459010174072e-02),
     REAL_C(9.962650441327900559045725412889096589048404e-01)},
    {-8., -REAL_C(5.270505035638620262208267579388862081638303e-02),
     REAL_C(9.355609381983065510255224621326357323636988e-01)},
    {-6., -REAL_C(3.291451736298231052314485825290459078601906e-01),
     REAL_C(3.459354872813428949297794348337595430522025e-01)},
    {-4., -REAL_C(7.026553294928951509908431163180311641823743e-02),
     -REAL_C(7.906285753685813802964544458279401013974397e-01)},
    {-2., REAL_C(2.274074282016855759919244360378737994607722e-01),
     REAL_C(6.182590207416910414062642913324752829157779e-01)},
    {0., REAL_C(3.550280538878172392600631860041831763979792e-01),
     -REAL_C(2.588194037928067984051835601892039634790911e-01)},
    {2., REAL_C(3.492413042327437913532208079180760976106021e-02),
     -REAL_C(5.309038443365363170399918587870349124856099e-02)},
    {4., REAL_C(9.515638512048018736214999689001287600276878e-04),
     -REAL_C(1.958640950204178900138140918409032580845283e-03)},
    {6., REAL_C(9.947694360252889570238847668828779047342703e-06),
     -REAL_C(2.476520039703495475418182538698540387637219e-05)},
    {8., REAL_C(4.692207616099231625649081703488224455252888e-08),
     -REAL_C(1.341439297906786574291153707932024241570012e-07)},
    {10., REAL_C(1.104753255289868593355020565799224106876542e-10),
     -REAL_C(3.520633676738923636620644825279347270308147e-10)},
    {12., REAL_C(1.393184688875360839049034503195532280649367e-13),
     -REAL_C(4.854736554985308462993653997695480545773308e-13)},
    {14., REAL_C(9.920205491192377266317332882132536399804242e-17),
     -REAL_C(3.729310110017900679713424652831642254203944e-16)},
    {16., REAL_C(4.156888828917024394747937619181497126750531e-20),
     -REAL_C(1.669188676838180955915934128152228848486231e-19)},
};

/** Evaluate Ai(x) by local Taylor recurrence from y'' = x y.
 * Steps backwards on the positive axis so that rounding errors in the
 * growing solution decay.
 * @param x Finite evaluation point near the tabulated nodes.
 * @return Airy Ai(@p x), or NaN if convergence fails within 128 terms. */
static real_t airy_local(real_t x) {
  const real_t spacing = 2.;
  const unsigned maximum_terms = 128;
  real_t knot = x > 0. ? real_ceil(x / spacing) : real_round(x / spacing);
  size_t i = (size_t)(knot - airy_nodes[0].x / spacing);
  size_t count = sizeof airy_nodes / sizeof *airy_nodes;
  if (i >= count) i = count - 1;
  real_t center = airy_nodes[i].x, h = x - center;
  real_t a = 0., b = airy_nodes[i].value, c = h * airy_nodes[i].slope;
  real_t square = h * h, sum = b + c;
  unsigned small = 0;
  for (unsigned n = 2; n < maximum_terms; ++n) {
    real_t term = square * (center * b + h * a) / (n * (n - 1));
    sum += term;
    /* Three adjacent coefficients are needed, since either seed and
     * every third power at the origin may vanish. */
    if (real_fabs(term) <= REAL_EPSILON * real_fabs(sum)) {
      if (++small == 3) return sum;
    } else {
      small = 0;
    }
    a = b;
    b = c;
    c = term;
  }
  return NAN;
}

/** Evaluate Ai(x) from its asymptotic series in 1/z, z = 2|x|^(3/2)/3.
 * Reaches binary128 precision before its least term; on the oscillatory
 * side even powers multiply sin(z+pi/4) and odd powers multiply -cos.
 * @param x Finite tail argument.
 * @return Airy Ai(@p x), zero for positive overflow of @c z, or NaN for
 * negative overflow of @c z. */
static real_t airy_tail(real_t x) {
  const unsigned maximum_terms = 128;
  real_t root = real_sqrt(real_fabs(x));
  real_t z = (2. * root / 3.) * real_fabs(x);
  if (!real_isfinite(z)) return x > 0. ? 0. : NAN;
  real_t even = 1., odd = 0., term = 1.;
  for (unsigned k = 1; k < maximum_terms; ++k) {
    term *= (6 * k - 5) * (6 * k - 1) / (72. * k * z);
    if (k & 1)
      odd += term;
    else
      even += term;
    if (real_fabs(term) <= REAL_EPSILON) break;
    if (x < 0. && (k & 1)) term = -term;
  }
  real_t amplitude = 1. / (MATH_SQRT_PI * real_sqrt(root));
  if (x > 0.) return amplitude * real_exp(-z) * (even - odd) / 2.;
  real_t sine, cosine;
  real_sincos(z + MATH_QUARTER_PI, &sine, &cosine);
  return amplitude * (sine * even - cosine * odd);
}

real_t numerics_airy_ai(real_t x) {
  const real_t first_asymptotic = 17.;
  if (!real_isfinite(x)) return NAN;
  return real_fabs(x) < first_asymptotic ? airy_local(x) : airy_tail(x);
}
