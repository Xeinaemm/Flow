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

## Keep the change verifiable

1. Trace changed flags, defaults, paths and claims through the affected Markdown, examples, public headers and tests. Update them together. Retire obsolete instructions and link to a single authoritative explanation.
2. Run the affected examples or their tests. Check output fields, units and exit codes. If a comparison cannot be repeated, retain its original scope and say what remains unverified.
3. Check relative links, headings and code fences. Run `ctest --test-dir obj/build -R documentation --output-on-failure` (adjust the build path if needed). Generate HTML with `doxygen Doxyfile` when changing the rendered guides, configuration or C comments. Inspect the landing page and affected pages for missing content and warnings.
4. Edit the sources only. Leave generated HTML and local run outputs out of version control. Follow the [workspace layout](../../../documentation/workspace.md) for temporary files and reports.
