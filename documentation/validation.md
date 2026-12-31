# Validation against CAMB

Run the [ordinary tests](building.md) first. The longer checks below compare the native CLI with fixed outputs in `tests/reference/`. They require PowerShell 7 and a built Flow executable. Check the revision in `tests/reference/camb_version.json` before comparing results. See [refreshing the reference](building.md#refresh-the-camb-reference) for the single command that regenerates all controls.

The numerical comparisons below were measured against CAMB 1.6.6 unless a newer revision is specified. They are historical benchmarks for specific configurations. A refresh from master changes the comparison target. The errors quantify differences between implementations.

## Status of migration from 1.6.6 to 2.1.1

The following tests FAILED:
  6 - camb_ini_scalar_profile
111 - camb_sampling_scalar_reference
123 - camb_bispectrum_lensing_reference
124 - camb_bispectrum_lensing_slices
132 - camb_lensing_template_reference
133 - camb_lensing_sampled_reference
134 - camb_lensing_flat_reference
135 - camb_lensing_flat_accurate_bb
137 - camb_lensing_harmonic_reference
139 - camb_lensing_gradient_reference
219 - camb_quintessence_qfit
220 - camb_quintessence_qfit2
221 - camb_quintessence_q2
222 - camb_quintessence_q3
223 - camb_quintessence_q4
224 - camb_quintessence_qhalf
238 - camb_pr3_reference
259 - cli_quintessence
290 - cli_cmb_camb_grid
291 - cli_tensor_grid
292 - cli_tensor_heavy_grid
293 - cli_tensor_curved_grid
294 - cli_scalar_curved_grid
295 - cli_scalar_flat_lensing
296 - cli_scalar_bispectrum
297 - cli_scalar_local_bispectrum
298 - cli_vector_grid
299 - cli_mixed_grid
325 - cli_scalar_windows_direct
326 - cli_scalar_windows_limber
327 - cli_scalar_windows_tabulated
328 - cli_scalar_windows_line
329 - cli_scalar_windows_fractional
330 - cli_scalar_windows_reionization
331 - cli_scalar_windows_nonlinear
332 - constants_consistency

## Reproduce a comparison

Start in the repository root. The [model guide](models.md) lists the fiducial cosmology. The nonlinear profile is `tests/reference/camb.ini`. Its linear counterpart sets `do_nonlinear = 0`.

```powershell
.\tests\scripts\TestCambMatter.ps1 -FromIni -Workers 8 -ShowProgress
.\tests\scripts\TestCambMatter.ps1 -Family all -Workers 8
.\tests\scripts\TestCambWindows.ps1 -Workers 4
.\tests\scripts\TestCambLine.ps1 -Workers 4
.\tests\scripts\TestCambSpectra.ps1 -Reference linear -Nodes 9,33,129 -Workers 8 -DiagnosticOnly
foreach ($model in 'linear','mead') {
    .\tests\scripts\TestCambSpectra.ps1 -Reference $model -FromIni -CambGrid -Workers 8 -PlanckData obj/planck_data
}
foreach ($model in 'unlensed','tensor','tensor-heavy','tensor-open','tensor-closed','tensor-slightclosed','vector','magnetic') {
    .\tests\scripts\TestCambSpectra.ps1 -Reference $model -FromIni -CambGrid -Workers 8
}
```

Omit `-PlanckData` for spectra alone. When selected, the script checks exact replay of the [PR3 score](planck.md) from Flow's JSON Lines and scores the CAMB columns with identical nuisance values. The reported shift is log L(Flow) − log L(CAMB). Omit `-FromIni` to exercise explicit CLI settings. The two paths save separate results under `results/spectra/` in the [validation workspace](workspace.md). Matter runs use `results/matter/`.

Use `tests/scripts/CompareCamb.ps1` to reanalyze a saved band. CSV columns give the median, 95th percentile and maximum absolute error in percent of the reference. For signed cross spectra the denominator is the geometric mean of the corresponding reference auto spectra. Grid changes use the same denominator. `-DiagnosticOnly` allows tolerance failures while retaining file and replay checks.

## Sampling diagnostic

The original nine-sample target lacked a complete model definition and has been retired. This historical sweep used linear lensing, logarithmic k spacing over 0.0001–0.5 Mpc⁻¹ and a remapping limit of 2528. Values are median absolute errors in percent for ℓ = 30–2508. The linear diagnostic above uses the reproducible CAMB profile and a different grid. Add `-IndependentGrids` to repeat the evolution at each resolution.

| k samples | TT | EE | φφ |
| ---: | ---: | ---: | ---: |
| 9 | 83.39 | 95.72 | 17.95 |
| 33 | 38.28 | 55.14 | 21.13 |
| 129 | 14.45 | 22.53 | 21.95 |
| 257 | 9.522 | 13.458 | 21.947 |
| 513 | 5.464 | 8.780 | 21.944 |
| 1025 | 3.633 | 4.092 | 21.943 |
| 2049 | 2.175 | 1.043 | 21.943 |
| 4097 | 0.446 | 0.109 | 21.944 |
| 8193 | 0.0719 | 0.0849 | 21.944 |
| 16385 | 0.0723 | 0.0849 | 21.944 |

Refining the grid removes most of the nine-sample TT and EE mismatch. The φφ discrepancy stabilizes near 22%. From 8193 to 16385 samples the median changes relative to the reference were 0.00605% TT, 0.000200% EE and 0.00000272% φφ. The largest errors on the finest grid occur at ℓ = 2508, reaching 21.23% TT, 24.36% EE and 46.91% φφ. The archived settings cannot isolate the residual. The matched runs below use separate lensing models, wider k support and a remapping limit of 3000.

## Matched scalar spectra

The binary128 flat scalar runs with `-CambGrid` used 654 source modes, 1,461 time samples, 6,590 integration wavenumbers and 167 sampled multipoles. The table gives median errors in percent, with maxima in parentheses, over ℓ = 30–2508. TE uses the geometric-mean normalization described above.

| CAMB target | TT | EE | BB | TE | φφ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Linear lensing | 0.000147 (0.000744) | 0.000168 (0.000764) | 0.000158 (0.000547) | 0.0000398 (0.000454) | 0.000253 (0.000944) |
| Mead 2020 lensing | 0.000134 (0.000890) | 0.000152 (0.000698) | 0.00104 (0.00154) | 0.0000319 (0.000484) | 0.00156 (0.00218) |

With the same native PR3 evaluator and nuisance defaults, Flow minus the CAMB spectrum log likelihood was −0.000368 for linear lensing and −0.000359 for Mead 2020. In both runs the CLI score replayed exactly from the reported spectra. Separately, the ten PR3 release check vectors differed by at most 2.05 × 10⁻⁵ in absolute log likelihood, with the largest difference in Plik TT.

### Primary scalar spectra

```powershell
foreach ($geometry in 'flat','open','closed') {
    .\tests\scripts\TestCambSpectra.ps1 -Reference "scalar-primary-$geometry" -FromIni -CambGrid -Workers 8
}
```

These `do_lensing = F` models cover ℓ = 2–300 with no potential or BB signal. The flat case uses a phase limit of 4200. The open and closed cases use 1200 with Ωk = +0.05 and −0.05. Across the three bands the largest TT, EE and normalized TE differences were 0.000966%, 0.00633% and 0.00471%. Both polarization maxima occurred at ℓ = 2 in the closed model.

### Curved scalar spectra

These linear profiles set all three boosts to 1. The short runs use a source limit of 300 and a phase limit of 1200. Their respective lensed endpoints are 183, 190 and 200. Both solvers produce some negative BB values with this short remapping band. The regression preserves the sign in the residual and normalizes by the magnitude of the reference. Use the wider profiles to check behavior through the Limber transition.

```powershell
foreach ($model in 'scalar-open','scalar-closed','scalar-slightclosed') {
    .\tests\scripts\TestCambSpectra.ps1 -Reference $model -FromIni -CambGrid -Workers 8
    .\tests\scripts\TestCambSpectra.ps1 -Reference "$model-wide" -FromIni -CambGrid -Workers 8
}
```

The wider checks use a source limit of 1200 and a phase limit of 4800. The comparison includes TT, EE, BB, TE, φφ, φT and φE from ℓ = 2 through the sampled endpoint in each model. The fixed tables contain the scaled spectra from the CAMB binary64 arrays. These bands do not test curved spectra through the full Planck range.

The wider bands gave the following maximum differences in percent.

| Ωk | Last ℓ | TT | EE | BB | TE | φφ | φT | φE |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| +0.05 | 1074 | 0.000932 | 0.000479 | 0.000318 | 0.000487 | 0.000365 | 0.0000834 | 0.0000441 |
| −0.05 | 1064 | 0.00101 | 0.00631 | 0.000315 | 0.00468 | 0.000328 | 0.0000976 | 0.000634 |
| −0.01 | 1082 | 0.000980 | 0.000478 | 0.000310 | 0.000497 | 0.000482 | 0.0000794 | 0.0000249 |

### Alternate scalar lensing methods

These linear profiles share the primary spectrum through ℓ = 800, phase limit 3500 and unit boosts. The CLI comparison covers ℓ = 2–550 and all seven channels. Values below are maximum differences in percent for the INI runs. TE uses the geometric mean of the reference TT and EE for normalization.

| Profile | TT | EE | BB | TE | φφ |
| --- | ---: | ---: | ---: | ---: | ---: |
| `scalar-flatsky` | 0.000955 | 0.000479 | 0.000397 | 0.000482 | 0.000249 |
| `scalar-flatsky-bb` | 0.000955 | 0.000479 | 0.000396 | 0.000482 | 0.000249 |
| `scalar-harmonic` | 0.000955 | 0.000478 | 0.000401 | 0.000482 | 0.000249 |

```powershell
foreach ($model in 'scalar-flatsky','scalar-flatsky-bb','scalar-harmonic') {
    .\tests\scripts\TestCambSpectra.ps1 -Reference $model -FromIni -CambGrid -Gradients -Workers 8
}
```

The module test in `tests/test_camb_lensing.c` supplies the same primary spectra to each remapper. For this test alone it reverses the single-precision factor in CAMB's `CAMB_SetLensPotentialCls` export to recover the internal potential power. The maximum relative BB differences were 1.31 × 10⁻¹³ for flat sky, 3.62 × 10⁻¹¹ with accurate BB and 2.93 × 10⁻¹⁵ for harmonic lensing. The CLI comparisons use the unmodified exports. Agreement with method 3 measures reproduction of CAMB's first-order approximation.

### Lensing gradients

The same commands compare eight more columns to CAMB's `GetFlatSkyCgrads` in `tests/reference/camb_gradient800.dat`. With identical inputs, the three INI runs produced identical gradient rows through ℓ = 550. The largest difference was 0.000955%. The comparison scales the two temperature gradient products by T∇T, the B and perpendicular polarization responses by E∇E and the mixed responses by the geometric mean of T∇T and E∇E.

The isolated C test uses the same primary spectra as CAMB. Its largest scaled gradient difference was 6.56 × 10⁻¹² for E∇E at ℓ = 10, an absolute difference of about 2 × 10⁻¹⁴ µK².

### Scalar bispectra

```powershell
.\tests\scripts\TestCambSpectra.ps1 -Reference bispectrum -CambGrid -FromIni -Workers 8
.\tests\scripts\TestCambSpectra.ps1 -Reference local -CambGrid -FromIni -Radial -Workers 8
```

Both comparisons also pass with explicit CLI parameters when `-FromIni` is omitted. Each checks both analytic solutions, 103 evolution modes, 1,419 integration modes and 1,515 times. The CAMB bispectrum tables have five significant digits. Relative RMS below means 100 × the Euclidean norm of the residual divided by the norm of the reference column, including zeros.

| CAMB profile | Triangles per solution | Largest column median | Largest relative RMS |
| --- | ---: | ---: | ---: |
| Lensing, ℓ₁ = 2 through ℓ₃ = 50 | 96 even and 48 odd | 0.00315% | 0.00212% |
| Local, unit fNL through ℓ = 12 | 116 even | 0.00169% | 0.00307% |

The largest pointwise lensing difference was 10.61% for ETT at (2, 29, 31). Large terms nearly cancel, leaving 1.0523 × 10⁻⁸ µK³ in Flow and 9.5139 × 10⁻⁹ µK³ in CAMB. Applying the isolated C kernel to CAMB's input spectra gives 9.51388 × 10⁻⁹ µK³. The end-to-end comparison therefore reports both absolute and fractional errors.

The local model uses `do_lensing = F`. At (2, 2, 2) CAMB reports TTT of −2.9738 µK³ with the primary cutoff and −2.9645 µK³ with lensing enabled. These are separate CLI regressions. The radial check verifies both solutions at all 1,953 shells and compares CAMB's temperature kernels at 41 selected radii for ℓ = 2–12. Relative RMS was 0.000776% for α and 0.00113% for β. Polarization kernels are checked through the triangle integrals and agreement between solutions.

### Additional models

Use `-CambGrid` without `-FromIni` for these profiles. Numbers below summarize earlier binary128 comparisons over ℓ = 30–2508. For model families the table gives the largest median per channel. The last column gives the largest absolute PR3 shift for a family and the signed shift for one profile.

| Profile | TT (%) | EE (%) | φφ (%) | Δ log L |
| --- | ---: | ---: | ---: | ---: |
| `normal`, `inverted`, `sterile` | 0.000168 | 0.000160 | 0.000249 | < 0.00224 |
| `de-cold`, `de-sound`, `de-ppf`, `de-table`, `de-cross`, `de-axion` | 0.0000863 | 0.0000982 | 0.000451 | 0.0354 |
| `quint-3500` with CAMB's f and m | 0.0000809 | 0.0000938 | 0.000302 | −0.00893 |
| `quint-3500 -FitPeak` | 0.0000963 | 0.000108 | 0.000304 | −0.00962 |
| `quint-3000` with CAMB's f and m | 0.0000882 | 0.000104 | 0.000302 | −0.00827 |

The quintessence profiles also include `quint-n3`, `quint-n4` and `quint-n2.5`. For `quint-3500` and `quint-3000`, `-FitPeak` solves for f and m independently and writes a separate result. The n = 2 evolution case is excluded from lensing because CAMB rejected its deflection power.

### High multipoles and remapping

Separate linear runs at unit boosts extended the comparison to ℓ = 5400 and 7900. The input limits were 5500 and 8000, with phase limits 13500 and 20000. Over ℓ = 30–7900 the median TT, EE, BB and φφ differences were 0.000971%, 0.000622%, 0.000931% and 0.000930%. The EE and BB maxima reached 0.00715% and 0.0152% at the upper edge. Supplying CAMB's own unlensed spectra to the remapping step reproduced most of the edge difference.

The isolated remapping test uses `camb_remap800.dat`. With a phase limit of 3500 and unit boosts, reproducing CAMB's angular sample count reduced the maximum end-to-end BB error through ℓ = 30 from 1.41% to 0.000222%.

## Redshift windows

`TestCambWindows.ps1` checks every independent pair of T, E, P and the selected tracers for both primordial solutions. It also converts the primary TT, EE and TE rows to the units of the matrix. Use `-Explicit` to exercise command-line selections with the same background. Reports go to `results/windows/`.

The error for XY is |ΔDℓ(XY)| divided by √[Dℓ(XX) Dℓ(YY)] from CAMB. This is the absolute fractional error for auto-spectra and remains finite through cross-spectrum zeroes. The limit is 0.002% except for rescattered line E below.

| Profile | Orders projected | Entries checked | Largest error | W1 auto | W2 auto |
| --- | ---: | ---: | ---: | ---: | ---: |
| Direct, ℓ = 2–20 | 19 | 285 | 0.000953% | 0.00000459% | 0.0000867% |
| Tabulated bias and convergence, ℓ = 2–20 | 19 | 285 | 0.000950% | 0.00000440% | 0.0000868% |
| Limber, ℓ = 2–120 | 38 | 1,785 | 0.000969% | 0.000634% | 0.000267% |
| 21 cm, mK, ℓ = 2–20 | 19 | 285 | 0.00103% | 0.0000491% | 0.0000377% |
| 21 cm, fractional, ℓ = 2–20 | 19 | 285 | 0.000946% | 0.0000579% | 0.0000960% |
| 21 cm, rescattered, ℓ = 2–20 | 19 | 190 | 0.0214% | 0.0000496% | — |
| 21 cm, Takahashi, ℓ = 2–20 | 19 | 190 | 0.000966% | 0.0000486% | — |

These linear profiles disable CMB remapping. The first three use number counts with magnification for W1 and convergence for W2. The short profiles sample every order. The tabulated case uses the same two input tables for both solvers and varies bias with redshift and wavenumber. The longer one sets `limber_phiphi = 10` and tests separate transitions with sparse multipole interpolation.

The [21 cm profiles](matter.md#sampled-21-cm-bands) use direct projection with 707 transfer nodes and kη₀ = 1200. The two-band cases center W1 at z = 39 (σν = 1.42040575 MHz) and W2 at z = 50 (1.4 MHz). The fractional case adds perturbed ionization, the incident dipole and quadrupole, and the extra velocity terms. The peak normalized W1×W2 errors were 0.00000337% and 0.00000664%, respectively.

The nonlinear profile `camb_windows_21cm_nonlinear.ini` requests a transfer at the W1 center and extends k to 0.12 Mpc⁻¹. Switching CAMB from linear growth to Takahashi changes W1 auto-power by up to 0.0340% while leaving T, E and P unchanged. The explicit CLI check omits the transfer request to exercise the automatic growth epoch.

### 21 cm rescattering

Use `TestCambWindows.ps1 -Profile reionization` for the one-band z = 39 control with `do_late_rad_truncation = F`. E is line polarization. The limits are 0.025% for EE and 0.006% for cross-spectra involving E. Halving Flow’s integration step left the peak EE difference at 0.0214%.

**Late radiation truncation changes the prediction.** At ℓ = 2, toggling it on in CAMB raised W1×W1 from 2.47771 × 10⁻⁶ to 0.274682 mK². The line hierarchy still reads incident multipole positions after the photon variables have been removed. With truncation, quartering Flow’s time step reduced the peak W1 auto difference from 0.198% to 0.106%, while the EE difference stayed near 8.8%. Tightening CAMB’s integration tolerance alone did not resolve this discrepancy. The truncated profile is a diagnostic and is excluded from the passing comparison above.

### 21 cm transfers and sharp bands

`TestCambLine.ps1` checks the [linear transfer profiles](matter.md#21-cm-transfers-and-sharp-bands) at z = 99, 50 and 39. Each uses 57 wavenumbers from 8.35 × 10⁻⁶ to 0.0944 Mpc⁻¹, six steps per log interval and unit accuracy boosts. Both primordial solutions must agree at the full printed precision.

| Profile | Peak relative error in columns 4–6 | Selected power | σ₈ and fσ₈ | Sharp Dℓ |
| --- | ---: | ---: | ---: | ---: |
| mK, full radiation, perturbed ionization, field 4 | 0.000725% | 0.00145% | 0.0000523% | 0.00459% |
| Fractional, late truncation, field 5 | 0.000330% | 0.000409% | 0.0000396% | 0.00381% |

CAMB prints only five significant digits for sharp Dℓ. Both runs matched the 107 distinct redshift and multipole pairs. Of 214 powers, 212 were within half a printed unit. The largest relative discrepancy beyond rounding was 0.000060%. The test allows half a printed unit plus 0.0002%. A separate full-radiation run with fractional brightness and `evolve_delta_ts = T` reached 0.000094% beyond rounding. None of these sharp bands includes rescattering polarization.

## Tensors and vectors

The flat profiles in `camb_spin_cls.dat` cover ℓ = 2–600 at accuracy 2. The tensor reference uses the binary64 array and the vector files contain six significant digits. All three sampled 71 multipoles. The table gives maximum errors in percent.

| Mode | TT | EE | BB | TE |
| --- | ---: | ---: | ---: | ---: |
| Tensor | 0.000000680 | 0.0000567 | 0.0000102 | 0.0000667 |
| Regular vector | 0.000477 | 0.000454 | 0.000463 | 0.000333 |
| Magnetic vector | 0.000468 | 0.000471 | 0.000429 | 0.000370 |

The `tensor-heavy` profile resolves momentum bins for a 1.2 eV species. Maximum EE differences through ℓ = 100 were 0.000029% at unit boosts and 0.000028% at boost 2. The upstream stress read advances by one more slot per bin than the evolved hierarchy stores. Flow bounds that read within each species. Using accuracy boost 2 with hierarchy boost 1 gave a maximum BB difference of 1.13%. Keep the boosts matched for this profile.

## Matter and growth

The [INI matter run](matter.md) compares 271 modes at z = 10, 4, 2, 1 and 0. CAMB stores the transfers in binary32 and the wavenumbers, powers and growth in binary64.

Across the five epochs, the maximum difference in linear matter power was 0.0000258%. The maximum differences in σ₈ and fσ₈ were 0.00000186% and 0.00000148%. A separate check with Ωₖ = ±0.04, z = 2 and 0, unit boosts, `transfer_high_precision = T` and `transfer_kmax = 0.3` used both acoustic sampling and six steps per log interval. The open grids contained 160 and 62 modes and the closed grids contained 157 and 45. The largest linear matter-power difference among those four runs was 0.00123%.

The explicit-grid matter comparison tests 271 wavenumbers at z = 0 and 2 for three equal-mass configurations and three hierarchy cases. Use `-Family degenerate` or `-Family hierarchy` to run a subset. The largest linear matter-power difference is 0.000614%. The massive-neutrino transfer reaches 0.00125%. The fiducial one-species Mead 2020 comparison reaches 0.00959% with matching finite k support.

## Isolated solver checks

- The time-source regression uses 1,461 common epochs at k = 0.12 Mpc⁻¹. Relative RMS is the L² norm of the error divided by that of the reference column. Recorded values were 1.31 × 10⁻⁶ for temperature, 1.08 × 10⁻⁶ for E, 1.36 × 10⁻⁶ for φ and 2.32 × 10⁻⁹ for visibility. The opacity second derivative differed by 2.49% near the hydrogen Saha transition.
- Six dark energy models cover 90 samples. Maximum relative differences were 8.47 × 10⁻⁷ for matter and Weyl transfers and 6.47 × 10⁻⁷ for the lensing source. The E source reached 5.80 × 10⁻⁵ near small values, with relative RMS below 2.0 × 10⁻⁸ per model.
- Six quintessence models add 90 samples. E gave the largest source relative RMS at 7.42 × 10⁻⁶. A weak temperature sample in the n = 2 case differed by 0.47%.
