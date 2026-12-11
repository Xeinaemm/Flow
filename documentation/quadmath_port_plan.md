# Binary128 implementation plan

## Current contract

Flow uses GCC's `_Float128` for arithmetic and links static libquadmath for mathematical functions and decimal conversion. Removing this dependency remains planned work. The [build requirements](building.md) still apply.

- Keep [real_t and its helpers](../include/helpers/real.h) as the interface. Preserve the 113-bit significand, `REAL_C` literals, `REAL_RATIO` fractions and 36-digit round-trip output.
- Preserve the [decimal reader](../source/helpers/real_io.c) behavior. Accept finite subnormals, reject overflow and reject nonzero inputs that round to zero.
- Preserve the [binary128 constant expressions and calibrated tables](../include/constants.h). Generate derived values with guard digits and verify their definitions in `tests/test_precision.c`.
- Write an independent, MIT-compatible implementation. Keep reference libraries outside the production path. Replacing libquadmath alone would still leave the compiler's binary128 arithmetic support in use.

## Implementation order

Use typed functions behind the existing `real_*` names. Introduce each group under `source/quadmath/` only when it has tests. The filenames below are proposals.

| Step | Scope | Evidence required before switching callers |
| --- | --- | --- |
| 1 | `quad_basic.c` for classification, sign, comparison, scaling and rounding | Exercise signed zero, subnormals, infinities, NaNs, exponent boundaries and halfway ties. Use alias-safe bit access. |
| 2 | `quad_roots.c` for square root, cube root and hypotenuse | Check final rounding near exact roots and scaling for extreme inputs. |
| 3 | `quad_exp_log.c` for powers, exponentials and logarithms | Test integer exponents and negative bases separately. Bound error amplification in the general power path and cancellation near zero and one. |
| 4 | `quad_trig.c`, `quad_hyp.c` and `quad_gamma.c` | Check large-argument range reduction, inverse domains, gamma poles and reflection. |
| 5 | Cylindrical Bessel functions for flat-sky lensing | Compare J₀, J₁ and higher integer orders near the origin, at the recurrence switch and at large arguments. Verify the [remapped spectra](validation.md#alternate-scalar-lensing-methods). |
| 6 | `quad_io.c` for decimal input and output | Round-trip boundary and randomized values through the CLI, tables and JSON Lines. |

## Acceptance checks

Define a rounding target per function before integration. Distinguish correctly rounded results from results within one unit in the last place. Compare against higher-precision MPFR in development and retain differential checks against libquadmath during migration. Record the worst inputs, error in units of the last place and timing on Windows and Linux.

Run precision tests, the complete CTest suite and [reference comparisons](validation.md) after each group. Remove `quadmath.h`, the static link and build checks only after all callers have migrated and the standalone build passes on both platforms. Update the build guide at that point.
