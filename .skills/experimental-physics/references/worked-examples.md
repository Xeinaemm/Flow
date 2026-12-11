---
name: experimental-physics
---

# Two examples of reasoning from an existing record

Use these as illustrations. Set scales, tolerances, likelihoods and decision rules from the actual experiment.

## A frequency shift after warming a resonator

Suppose an archive shows a higher resonance frequency in a warm run. The first question is whether temperature varied independently of elapsed time. Plot timestamped readings, sensor calibration, reference-channel frequency and the measurement sequence together. If every cold run came first, slow drift can explain the same contrast. Thousands of samples from either run still give only one warm–cold transition.

Use a measured response lag or bound it. Fit the temperature response and a plausible drift with their shared calibration uncertainty. Look for an existing cool-down, a day with reversed order or a reference resonator insensitive to temperature. A temperature coefficient estimated on the warm-up predicts a signed frequency shift on a held-out cool-down. Write down its interval before inspecting that record. Identify which common-mode effects the reference actually cancels. If the archive confounds time and temperature perfectly, report the observed contrast and its ambiguity. Specify the precision and reversal needed to separate the two explanations.

## A feature in a primordial spectrum

A feature in a simulated primordial spectrum is a prediction conditional on the background, perturbation equations and initial state. Compare it with an analytic limit or independent integration. Change grid, tolerances and initialization one at a time, then bound their combined effect on the feature's amplitude and location. Changing the vacuum prescription tests a physical modeling assumption. Changing solver tolerance tests numerical accuracy.

Specify a baseline and candidate using the same conventions and comparable treatment of cosmological and nuisance parameters. Propagate both primordial spectra to predicted observables and use the likelihood appropriate to the release. For example, the Planck 2018 analysis uses different likelihood constructions at low and high multipoles. Count correlations between TT, TE and EE, shared sky variance, masks and overlapping releases. A second pipeline on the same sky tests pipeline dependence. Identify the genuinely new information in a conditional polarization prediction or in another probe. [Planck 2018 likelihood paper](https://doi.org/10.1051/0004-6361/201936386)

If the feature's scale was selected by scanning temperature data, include that search in the null calibration. Freeze the resulting model and propagate parameter uncertainty to a polarization prediction. Evaluate the held-out information conditional on the temperature data and their covariance where applicable. If projection suppresses the signal below the available sensitivity, state which models the archive can still distinguish. A surviving cosmological feature can admit several early-universe mechanisms. Ask which other observable responds differently to those mechanisms.

## Method references

- Use the relevant edition of the GUM for the measurement equation, correlated inputs and uncertainty propagation. Use its Monte Carlo supplement when a linear approximation is inadequate. [JCGM publications](https://www.bipm.org/en/committees/jc/jcgm/publications)
- Use the measurement-process guidance to select a check standard or quantify short- and long-term variability. [NIST/SEMATECH handbook](https://www.itl.nist.gov/div898/handbook/mpc/mpc.htm)
- Use a search-calibrated probability for a feature selected over a range. Check the assumptions before using an asymptotic approximation for a specific search. [Gross and Vitells](https://doi.org/10.1140/epjc/s10052-010-1470-8)