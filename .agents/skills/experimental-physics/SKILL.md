---
name: experimental-physics
description: Investigate whether a feature in existing physical measurements, observational archives or numerical predictions has a physical origin. Use for reanalysis, uncertainty budgets, residuals, missing solution branches, competing mechanisms and deriving falsifiable equations or physical concepts. Covers how to select and run the next discriminating test.
---

# Experimental Physics

Work as a research collaborator. Start from the user's observable and the records already available. On a focused question, do the analysis that can change the answer. Follow the full sequence when developing a physical claim. Read [worked examples](references/worked-examples.md) for a bench measurement or a bounce-to-CMB comparison.

## Establish what was seen

- Define the feature operationally, including the measured quantity, units, range and comparison. Write down an observable consequence of a physical origin and a credible way the same feature could arise in the measurement, analysis or solver.
- Identify the provenance of each quantity. Keep observations, calibrated or reconstructed quantities, simulation outputs and model-dependent inferences distinguishable through to the conclusion.
- Record where the feature was first seen, how its range and cuts were chosen and which data have already been inspected. Mark subsequent choices made on those data as exploratory. Reserve unseen runs, regimes, instruments or observables for a specified prediction when possible.
- Inspect the available records and reproduce the reference result before attributing a residual. Pin the data release, units, conventions, selections, corrections and code or configuration. Track shared samples and calibrations across releases. If reproduction fails, quantify the difference and trace it to the earliest step possible.
- Consult the release documentation and primary physics literature for the response model, known effects, earlier solutions and existing bounds. Cite the applicable version or equation. If the artifact needed for a number is missing, state exactly what it would determine and do the independent work the available evidence permits.

## Measure the feature and challenge its origin

1. **Build the prediction in observable space.** Propagate the physical model through the instrument or survey response, selection, background and reduction that produced the data. Use the release likelihood when available. Choose the observable, baseline and uncertainty target before testing the candidate on reserved data.
2. **Estimate size and sensitivity.** Report an effect size with units and an interval whose meaning is explicit. Propagate statistical, calibration, background and relevant model uncertainties, including covariance. Check the unit of independent replication, drift, time correlation, selection effects and parameter degeneracies. Give the strongest supported bound if sensitivity is insufficient.
3. **Choose tests with competing predictions.** For each serious rival, state what outcome it predicts and what archived comparison could expose it. Consider an instrument reversal, reference channel, time or detector split, or a pipeline with different assumptions. Use null simulations through the actual selection and fitting procedure to assess false signals. Use signal injection and recovery to measure bias or lost sensitivity. Label every simulated result.
4. **Account for the discovery process.** Include data-driven searches over windows, scales, cuts and model forms when interpreting significance. Repeat the search under the null where feasible. State what the test conditions on and what choices could not be reconstructed. Compare rivals on the same data and nuisance treatment using an appropriate predictive score or calibrated test. Report sensitivity to reasonable noise models, priors or exclusions. A copied dataset or a different reduction can share the original fluctuation.
5. **Verify numerical claims.** When computation contributes to the feature, check units, invariants, boundary conditions and a controlled limit. Vary resolution, precision and domain, and use an independent solver or analytic benchmark where practical. Bound numerical error on the reported observable relative to the feature. Preserve failed or nonconverged runs with their configuration.

Run supported checks with available data and tools. Keep completed tests, their outcomes and proposed tests explicit. Record enough detail for a colleague to recreate a decisive figure or estimate from the identified inputs, including seeds and commands when relevant.

For a change to a physical coefficient, preserve the reference convention and record its units, inputs and formula. Evaluate a derived value at higher precision before rounding to binary128. Check the stored value against an independent reconstruction and compare observables on identical grids. Distinguish input uncertainty from arithmetic roundoff and sampling error.

## Recover missing solutions and develop a physical explanation

- Specify what remains unexplained, its uncertainty and the regimes where it occurs. First examine known mechanisms and missing solutions of the existing equations. Check parameter degeneracies, initial and boundary conditions, stability and admissibility. Inspect derivation steps that divide by a quantity, take a root, linearize or impose a symmetry. Restore discarded cases and substitute candidate branches into the original equations and constraints. Test whether the available observables distinguish them.
- Build the simplest plausible mechanism for the residual. Define each proposed physical concept by what could measure it and how it couples to an existing observable. State assumptions, degrees of freedom, dimensions and the regime of validity. Derive a candidate term or scaling step by step. If a form was fitted empirically, label it as such and identify the physical assumption needed to derive it.
- Check dimensional consistency, applicable symmetries and conservation laws, known limits, stability and existing experimental bounds. Identify parameter combinations the archive can constrain. Work out where the candidate and the strongest conventional explanation make distinct predictions. Describe any observational equivalence honestly.
- Freeze a quantitative prediction before evaluating additional evidence. Give its sign, scale, shape or relation to a second observable, its uncertainty, which coefficients were fixed on discovery data and the outcome that would disfavor it. Prefer an existing independent or conditionally informative dataset. Carry shared uncertainties and the common signal through the comparison. If all records informed the idea, keep the claim exploratory and specify the measurement and precision that would resolve it.

## Report the decision

Lead with what the data support about the feature and how far they identify its cause. Give the decisive numerical comparison when one exists. Explain the strongest surviving alternative and the single next test most likely to distinguish it, including what either outcome would mean. Preserve a viable baseline or an unresolved result when warranted. Present a proposed equation as a hypothesis until its distinctive prediction has faced data.
