# Validation against CAMB 1.6.6

Run the [ordinary tests](building.md) first. The longer checks below compare the native CLI with fixed outputs in `tests/reference/`. They require PowerShell 7 and a built Flow executable. All numerical results on this page refer to specific runs. They measure implementation differences, not observational uncertainty.

## Reproduce a comparison

Start in the repository root. The [model guide](models.md) lists the fiducial cosmology. The nonlinear profile is `tests/reference/camb166.ini`. Its linear counterpart sets `do_nonlinear = 0`.

```powershell
.\tests\TestCambMatter.ps1 -FromIni -Workers 8 -ShowProgress
.\tests\TestCambMatter.ps1 -Family all -Workers 8
.\tests\TestCambSpectra.ps1 -Reference saved -Workers 8
foreach ($model in 'linear','mead') {
    .\tests\TestCambSpectra.ps1 -Reference $model -FromIni -CambGrid -Workers 8 -PlanckData obj/planck_data
}
foreach ($model in 'unlensed','tensor','tensor-heavy','tensor-open','tensor-closed','tensor-slightclosed','vector','magnetic') {
    .\tests\TestCambSpectra.ps1 -Reference $model -FromIni -CambGrid -Workers 8
}
```

Omit `-PlanckData` for spectra alone. When selected, the script checks exact replay of the [PR3 score](planck.md) from Flow's JSON Lines and scores the CAMB columns with identical nuisance values. The reported shift is log L(Flow) − log L(CAMB). Omit `-FromIni` to exercise explicit CLI settings. The two paths save separate results under `results/spectra/` in the [validation workspace](workspace.md). Matter runs use `results/matter/`.

Use `tests/CompareCamb.ps1` to reanalyze a saved band. CSV columns give the median, 95th percentile and maximum absolute error in percent of the reference. For signed cross spectra the denominator is the geometric mean of the corresponding reference auto spectra. Grid changes use the same denominator. `-DiagnosticOnly` allows tolerance failures while retaining file and replay checks.

## Sampling diagnostic

The archived `saved` spectrum has incomplete model settings. The diagnostic uses linear lensing, logarithmic k spacing over 0.0001–0.5 Mpc⁻¹ and a remapping limit of 2528. The table shows median absolute errors in percent for ℓ = 30–2508. Use `-IndependentGrids` to repeat the evolution at each resolution.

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

### Curved scalar spectra

These linear profiles set all three boosts to 1. The short runs use a source limit of 300 and a phase limit of 1200. Their respective lensed endpoints are 183, 190 and 200. Both solvers produce some negative BB values with this short remapping band. The regression preserves the sign in the residual and normalizes by the magnitude of the reference. Use the wider profiles to check behavior through the Limber transition.

```powershell
foreach ($model in 'scalar-open','scalar-closed','scalar-slightclosed') {
    .\tests\TestCambSpectra.ps1 -Reference $model -FromIni -CambGrid -Workers 8
    .\tests\TestCambSpectra.ps1 -Reference "$model-wide" -FromIni -CambGrid -Workers 8
}
```

The wider checks use a source limit of 1200 and a phase limit of 4800. The comparison includes TT, EE, BB, TE, φφ, φT and φE from ℓ = 2 through the sampled endpoint in each model. The fixed tables contain the scaled spectra from the CAMB binary64 arrays. These bands do not test curved spectra through the full Planck range.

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

The isolated remapping test uses `camb166_remap800.dat`. With a phase limit of 3500 and unit boosts, reproducing CAMB's angular sample count reduced the maximum end-to-end BB error through ℓ = 30 from 1.41% to 0.000222%.

## Tensors and vectors

The flat profiles in `camb166_spin_cls.dat` cover ℓ = 2–600 at accuracy 2. The tensor reference uses the binary64 array and the vector files contain six significant digits. All three sampled 71 multipoles. The table gives maximum errors in percent.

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
