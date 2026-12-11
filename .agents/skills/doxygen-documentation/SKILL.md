---
name: doxygen-documentation
description: Maintain Flow's README, CLI guides, glossary, numerical comparisons and Doxygen comments. Use when changing or reviewing public C interfaces, solver behavior, command options, reference results or the documentation build.
---

# Maintain Flow documentation

Start with the change a reader can observe. Check the owning code, CLI help and relevant tests before editing. Review both staged and unstaged changes so the documentation follows the current workspace.

## Choose a home

- Keep [README.md](../../../README.md) short. Show what Flow computes, how to build it and one useful first result. Link to the next task. The [Eigen overview](https://libeigen.gitlab.io/eigen/docs-nightly/index.html) illustrates this navigation pattern.
- Put runnable examples and input or output conventions in the matching [guide](../../../documentation/). Give paths relative to the repository root in commands and relative to the current file in links.
- Explain unfamiliar terms in the [glossary](../../../documentation/glossary.md). Use one term for each concept. Distinguish radial mode q from physical wavenumber k, and raw spectra from scaled spectra.
- Keep measured results in [validation](../../../documentation/validation.md). Record the reference, model, grid, band, units, error definition, command and limitations. Separate historical runs from current checks. Never infer accuracy from printed digits or treat a passing fixture as universal parity.
- Document public C contracts at their declarations with Doxygen comments. State units, valid ranges, array shape, ownership, failure behavior and return meaning when relevant. Explain numerical choices near the implementation. Avoid duplicating generated API lists in Markdown.

## Document a C interface

- Keep one contract on the public declaration. Describe private functions at their definitions. Preserve algorithm notes near the implementation without repeating the Doxygen tags.
- Give every formal argument an `@param` in declaration order using its exact name. Explain units, bounds, array dimensions, mutation and ownership where relevant. Include callback arguments.
- Give every non-void function an `@return` describing success, error values and failure effects. For a void function describe side effects in the summary. Document structures and non-obvious fields next to their definitions.
- Check the **Constants by domain** topic when moving definitions. Keep each domain group and its named subsections balanced. Use the same names in help text, examples and the C reference.
- Document a derived constant next to its definition with its units and defining relation. When a function becomes a constant, replace links to the old function and remove stale `@param` and `@return` tags. Distinguish an immutable table from an adjustable model input. Follow [Flow's constant conventions](../kernel-style-c/SKILL.md#keep-flow-constants-and-inputs-distinct).
- Check the implementation and its callers. Verify declarations against the generated reference even when Doxygen reports no warnings.

## Keep the change verifiable

1. Trace changed flags, defaults, paths and claims through the affected Markdown, examples, public headers and tests. Update them together. Retire obsolete instructions and link to a single authoritative explanation.
2. Run the affected examples or their tests. Check output fields, units and exit codes. If a comparison cannot be repeated, retain its original scope and say what remains unverified.
3. Check relative links, headings and code fences. Run `ctest --test-dir obj/build -R documentation --output-on-failure` (adjust the build path if needed). With Doxygen and PowerShell 7 installed, check that `documentation_api` runs and inspects the generated contracts. Generate HTML with `doxygen Doxyfile` when changing the rendered guides, configuration or C comments. Inspect the landing page and affected pages for missing content and warnings.
4. Edit the sources only. Leave generated HTML and local run outputs out of version control. Follow the [workspace layout](../../../documentation/workspace.md) for temporary files and reports.
