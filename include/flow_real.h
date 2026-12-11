#ifndef FLOW_REAL_H
#define FLOW_REAL_H

#include <float.h>
#include <math.h>

#include <quadmath.h>

/* Read decimals directly at working precision, before the compiler can
 * round an unsuffixed fractional literal to double. */
typedef _Float128 real_t;
#define REAL_C(decimal) decimal##F128
#define REAL_MANT_DIG __FLT128_MANT_DIG__
#define REAL_EPSILON __FLT128_EPSILON__
#define REAL_MIN_EXP __FLT128_MIN_EXP__
#define REAL_MIN __FLT128_MIN__
#define REAL_MAX __FLT128_MAX__
#define REAL_TRUE_MIN __FLT128_DENORM_MIN__
#define real_isfinite(x) __builtin_isfinite(x)
#define real_isinf(x) __builtin_isinf(x)
#define real_isnan(x) __builtin_isnan(x)
#define FLOW_REAL_NAME "binary128"
enum { FLOW_REPORT_DIGITS = 32 };
_Static_assert(__FLT128_DIG__ >= FLOW_REPORT_DIGITS && sizeof(real_t) == 16,
	       "32-digit output requires binary128 arithmetic");

/* The standard double math functions would silently narrow the inputs. */
#define real_acos acosq
#define real_acosh acoshq
#define real_asin asinq
#define real_asinh asinhq
#define real_cbrt cbrtq
#define real_ceil ceilq
#define real_copysign copysignq
#define real_cos cosq
#define real_cosh coshq
#define real_exp expq
#define real_expm1 expm1q
#define real_fabs fabsq
#define real_floor floorq
#define real_fmax fmaxq
#define real_fmin fminq
#define real_fmod fmodq
#define real_hypot hypotq
#define real_log logq
#define real_log10 log10q
#define real_log1p log1pq
#define real_lround lroundq
#define real_nextafter nextafterq
#define real_pow powq
#define real_round roundq
#define real_sin sinq
#define real_sinh sinhq
#define real_sqrt sqrtq
#define real_tan tanq
#define real_tanh tanhq
#define real_trunc truncq

#endif
