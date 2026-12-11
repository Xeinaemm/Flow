---
name: kernel-style-c
description: Write, refactor, and review C code according to the Linux kernel coding style. Use for kernel-style C functions, libraries, command-line tools, extensions, and patch reviews where the user or project wants kernel conventions. Keep the project's public interfaces, supported compilers, and user-space runtime. Follow Domain Driven Design to write human-readable code of complex domains like physics. Solutions should be modular, maintainable, and testable and run on Windows and Linux. Prefer correctness, performance, and maintainability in this order.
---

# Kernel-Style C

## Establish the contract

Read the declaration, a caller, the neighboring implementation, and the relevant build settings. Identify the supported C dialect and platforms. Follow explicit user requirements and project rules, then use the kernel conventions below for open choices.

For each changed interface, determine who owns each resource, what counts and lengths measure, how failure is signaled, and what the caller may observe after failure. Preserve documented behavior, including valid empty inputs. For a new interface, specify the ownership transfer point and failure behavior where callers can find them.

## Write the change

- Use lowercase names with underscores. Give externally visible symbols a descriptive project or subsystem prefix. Keep private helpers and data file-local with `static`.
- Keep the normal path easy to follow. Return directly for failed preconditions. For several exits with shared cleanup, use forward jumps to action-named labels such as `out_close_file`. Order labels so each path releases exactly the resources it owns, in reverse order when dependencies require it. A single acquisition rarely needs a ladder of labels.
- Use `size_t` for object sizes and counts. Check addition and multiplication before evaluating a size that could wrap. For a positive-size `realloc`, keep the result in a temporary pointer and publish the pointer and capacity together after success. Handle zero size according to the API contract.
- Choose ordinary C library functions or the project's existing platform wrappers. Retain the project's error convention and allocator pair. Introduce POSIX calls, GNU extensions, or Windows APIs only where the target supports them. Keep kernel-only APIs and types out of user-space code.
- Prefer typed functions to macros that evaluate arguments more than once. Comment on units, invariants, lifetime, or the reason for an unusual decision.
- Check performance by benchmarking and profiling. Avoid premature optimization, but don't ignore a known bottleneck. Use AVX2 operations, memory barriers, or other low-level tricks only when the change is performance-critical.
- Choose modular layout for `source` and `include` folders. When you port library code, keep the original license and attribution. Avoid introducing new dependencies on external libraries or build systems. Use the project's existing build system and test framework. For example, `camb_` files should be part of the shared `source\camb` and `include\camb` folders.
- Avoid using the prefix for unrelated concepts. When you use prefixes like `lqc` use them only in relation to physical term called `loop quantum cosmology`.
- Preserve binary128 throughout solver calculations and parsing. Use the shared real I/O helpers for 36-digit round-trip output.
- Always describe what functions do, their parameters, and return values. Use Doxygen-style comments for functions and structures.

## Keep Flow constants and inputs distinct

- Name physical quantities, empirical coefficients, limits and numerical thresholds. Keep shared values in [constants.h](../../../include/constants.h) as descriptive, domain-prefixed `#define` expressions. Parenthesize negative and compound expressions. For an indexed table, define its initializer in the header and give it typed `static const` storage in its consumer. Use `REAL_C` for decimal binary128 literals and `REAL_RATIO` for rational expressions. Preserve deliberate reference rounding in calibrated tables.
- Group definitions with the physics, observable or algorithm that owns them. Keep table dimensions and coefficients together under the same Doxygen topic in `constants.h`. Use a domain name such as `CAMB_BESSEL` or `CAMB_HMCODE` for thresholds. Reuse an existing topic where the calculation fits and keep unit conversions separate from fitted values.
- Precompute quantities that have no runtime input. A zero-argument `static inline` calculation belongs in a constant initializer. Document units and derivation, retain guard digits and check the value independently. Put shared formulas with variable inputs in [equations.h](../../../include/equations.h).
- Read an invariant directly where it is used. Avoid forwarding fixed coefficients, table pointers or copies of them through arguments, workspaces or model state. Trace callers before simplifying a signature. Keep genuine run-specific values, user overrides and selectors for algorithms that operate on different tables.
- Remove unused fields, redundant aliases and superseded helpers. Check private and public callers, tests, examples and Doxygen tags together. Keep independent reference inputs in tests. Verify the constant expressions in static storage and compare the affected observable before and after the change.

## Review and verify

For a review request, inspect the diff and affected callers. Trace one normal call, a relevant boundary case, and each newly introduced failure exit. Check the state a caller sees if it retries or frees the object. If I/O or shared state changed, trace short operations or synchronization as applicable.

Report the most consequential finding first. Give the file and line, the input or state that reaches the issue, the observable consequence, and a focused fix. Put optional style suggestions last. If the patch looks sound, say so and identify any material verification gap. Leave the patch untouched for a review-only request.

For an implementation, use the project's build and the smallest test that exercises the changed contract. For standalone code, use an available compiler in the intended language mode with warnings enabled. Test a boundary or failed acquisition when it changes the result. Name the configurations actually exercised and distinguish any other supported targets that still need verification.

Consult the upstream guide for finer style points. [Linux kernel coding style](https://docs.kernel.org/process/coding-style.html) and [Domain Driven Design](https://en.wikipedia.org/wiki/Domain-driven_design)
