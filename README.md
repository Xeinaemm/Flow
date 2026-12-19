# Flow

Flow is a standalone C cosmology solver. It evolves perturbations, projects CMB and matter spectra, and evaluates selected Planck 2018 PR3 likelihoods. The numerical port targets **CAMB 1.6.6**. The C executable requires no Python, Fortran, database engine or external clik library. Likelihood calculations read the released Planck data files.

The CAMB port is in progress. The comparisons below cover specific cosmologies and observables. They do not establish parity across every model, precision setting or clik product.

## Build and run

Use x86-64 Windows or Linux, CMake 3.20 or newer, and a C23-capable GCC with `_Float128`, `quadmath.h` and static [libquadmath](https://gcc.gnu.org/onlinedocs/libquadmath/). Windows uses [MinGW-w64 UCRT64 GCC](https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-gcc) and Ninja. Linux uses GCC, C threads and Make. Run the following commands from the repository root.

```powershell
.\build.ps1
.\bin\flow.exe build-check
.\bin\flow.exe cmb --help
.\bin\flow.exe cmb --points
```

The script looks for GCC in `obj/toolchain/ucrt64/bin/` on Windows and on `PATH`. Use `.\build.ps1 -Gcc C:\msys64\ucrt64\bin\gcc.exe` to select an installed compiler. `-Jobs N` limits build and test parallelism. On Linux use `pwsh -NoProfile -File ./build.ps1` and `./bin/flow`. The build script formats C sources and headers, checks the SHA-256 of the [Planck PR3 baseline archive](https://irsa.ipac.caltech.edu/data/Planck/release_3/software/), extracts data to `obj/planck_data/`, builds and installs Flow, and runs CTest. It uses clang-format on `PATH` or the project copy in `.tools/`. First use can download the formatter and the archive.

For a **local build without downloads**, put GCC and Ninja on `PATH` and run CMake directly.

```sh
cmake -S . -B obj/native -G Ninja -DCMAKE_C_COMPILER=gcc -DCMAKE_BUILD_TYPE=Release
cmake --build obj/native --parallel
ctest --test-dir obj/native --parallel --output-on-failure
cmake --install obj/native --prefix bin
```

CMake enables PR3 data tests when it finds `obj/planck_data/baseline/plc_3.0/`. To use another cache, configure with `-DPLANCK_DATA=/path/to/planck_data`. The remaining tests run offline. `build-check` reports the executable and source-manifest SHA-256 digests.

### Numerical precision

Flow always computes in IEEE binary128 with a 113-bit significand. `build-check` reports `"arithmetic":"binary128"`, `"significand_bits":113` and `"report_digits":32`. Arguments, primordial tables and JSON numbers are parsed directly at working precision. Finite results are rounded to 32 significant decimal digits with redundant trailing zeros omitted. Keep the JSONL text or use a decimal reader to retain all the reported digits. Many JSON readers convert numbers to binary64.

[The precision tests](tests/test_precision.c) check the last input digit, elementary functions, constants, tabulated power and an analytic angular integral. The [CLI test](cmake/TestCli.cmake) checks two values of H₀ differing in the 32nd digit through H₀/c. On x86-64 the arithmetic uses software, so dense projections take substantially longer than a short preview.

The 32 digits describe arithmetic and reporting. Grid resolution, integration tolerances and measured inputs limit observable accuracy. Constants derived from [SI definitions](https://www.bipm.org/en/measurement-units/si-defining-constants) and the [IAU parsec](https://arxiv.org/abs/1510.06262) include guard digits. Empirical fit parameters and archived CAMB and Planck inputs retain their published precision.

Flow writes JSON Lines to standard output and diagnostics to standard error. Redirect the output to keep a calculation. The CLI no longer creates databases, registers studies, saves checkpoints or launches a separate worker process. Existing data files are left untouched. `--workers N` controls threads within the solver.

## From primordial power to observables

`flow cmb` uses an analytic power law by default. The short preview uses 33 logarithmic samples over 0.0001–0.02 Mpc⁻¹ through ℓ = 20. Use a denser grid for inference. The flat reference model has H₀ = 67.4 km s⁻¹ Mpc⁻¹, Ω_b h² = 0.0224, Ω_c h² = 0.12, τ = 0.054, Σmν = 0.06 eV, N_eff = 3.046, Y_He = 0.245 and T_CMB = 2.7255 K. The scalar amplitude is 2.1 × 10⁻⁹ at 0.05 Mpc⁻¹ with n_s = 0.965.

A full lensed band with nonlinear Mead 2020 lensing can be computed without Planck data.

```powershell
.\bin\flow.exe cmb --camb-grid --accuracy 2 --workers 8 --points `
  --max-k-eta 18000 --lmax 2508 --lens-lmax 3000 `
  --halofit-model mead2020 --lens-cross > obj/spectra.jsonl
```

The flat scalar `--camb-grid` path samples the evolution modes, integration wavenumbers and multipoles separately. It is automatic for power-law inputs with ℓmax ≥ 2500 or a high-ℓ Planck likelihood when no explicit grid is given. Use either `--camb-grid` or `--k-min`, `--k-max`, `--k-nodes` and optional `--acoustic-grid`. Tabulated spectra need explicit `--camb-grid` to use CAMB sampling and must span the sampled wavenumbers.

`--lens-lmax` controls the multipoles used in remapping. On the CAMB grid it defaults to ℓmax + 150, with a minimum of 3000 for high-ℓ runs. `--max-k-eta` sets the scalar phase limit and defaults to max(5000, 6 × lens-lmax). The high-ℓ lensing template and automatic Limber switch are enabled on this path. Use `--accurate-bb` to request fine angular sampling.

For a flat CMB-only calculation, `--limber-phi-lmin auto` uses CAMB's first integer multipole strictly above 400 √accuracy. This gives 401 at accuracy 1 and 566 at accuracy 2. A numeric argument fixes the start explicitly. With a user-supplied `--k-nodes` grid, omit the switch to keep the direct radial integral throughout.

The two solution labels are `lqc` and `gr`. They receive identical primordial power for analytic runs. Each `cmb_point` contains raw Cℓ for TT, EE, BB and TE in µK² and dimensionless potential power `phi_phi`. The optional `cmb_lens_cross` rows contain potential cross spectra with unlensed T and E in µK. Multiply a raw CMB spectrum by ℓ(ℓ+1)/(2π) to obtain Dℓ. CAMB's potential convention has an additional ℓ(ℓ+1) for φφ and its square root for φT and φE.

### Tabulated primordial spectra

Use `--primordial-table FILE` to project your own spectra. Supply at least two rows in strictly increasing positive k, with the same number of whitespace-separated columns in every row. The file must cover the requested k interval. A `#` starts a comment. All powers are dimensionless. Scalar power must be positive and tensor power must be nonnegative.

| Columns | Interpretation |
| --- | --- |
| `k scalar` | Common scalar power, zero tensor power |
| `k scalar tensor` | Common scalar and tensor power |
| `k scalar tensor gr_scalar gr_tensor` | First pair for `lqc`, second pair for `gr` |

For example, save this small synthetic table as `obj/primordial.txt`.

```text
# k [Mpc^-1]  scalar  tensor  gr_scalar  gr_tensor
0.0009        1.9e-9  0       2.1e-9     0
0.0015        2.0e-9  0       2.1e-9     0
0.0021        2.1e-9  0       2.1e-9     0
```

```powershell
.\bin\flow.exe cmb --primordial-table obj/primordial.txt --points `
  --k-min 0.001 --k-max 0.002 --k-nodes 5 --lmax 4 --lens-lmax 10
```

### Background, perturbations and matter

```powershell
.\bin\flow.exe cmb --history-only --tau 0.054 --bao-z 0.57
.\bin\flow.exe cmb --evolution-k 0.1 --points > obj/evolution.jsonl
.\bin\flow.exe cmb --evolution-k 0.12 --evolution-eta "281.01023303634,300,350"
.\bin\flow.exe cmb --evolution-k 0.12 --evolution-z "0,1090,2"
.\bin\flow.exe cmb --matter-power 0 --transfers --sigma8 --workers 8 `
  --k-min 0.000007 --k-max 3 --k-nodes 271 --halofit-model mead2020
```

- `late-background`, `saha-equilibrium` and `recombination` expose the individual solvers.
- `--omk`, `--w0` and `--wa` select curved CPL backgrounds. `--scalar-initial` selects an adiabatic or isocurvature mode. `--initial-vector A,C,B,D,V` combines the five initial amplitudes coherently.
- `--tensors` adds unlensed tensor spectra. The analytic input accepts an independent amplitude and tilt or `--primordial-r` with CAMB's consistency relation. `--vectors --sum-mnu 0` selects compensated vector modes in flat ΛCDM.
- `--evolution-k K --points` follows one scalar mode at physical K in Mpc⁻¹. Each row includes the raw transfer variables and line-of-sight sources. Use `--evolution-eta` for selected conformal times in Mpc or `--evolution-z` for redshifts. An explicit list enables point output. Flow integrates to the requested epochs and returns them in input order, including duplicates. The summary still contains the present-day transfers. Use `--transfers` with `--matter-power` for the normalized transfer convention.
- `--matter-power Z` returns linear total and cold-plus-baryon power in Mpc³ and the signed matter–velocity cross power. `--transfers` adds the CAMB columns. The first is k/h in h Mpc⁻¹ and the remaining transfers are normalized by physical k². `--sigma-r R` uses R in Mpc/h. Check the finite-band and nested-grid summaries before interpreting σ₈ or fσ₈.
- `--halofit-model` selects `smith`, `bird`, `peacock`, `takahashi`, `casarini`, `halomodel`, `mead2015`, `mead2016`, `mead2020` or `mead2020-feedback`. `--halofit` selects Takahashi. `--nonlinear-k-max` controls extra modes used to resolve nonlinear power. `--second-order` provides the finite-band perturbative correction for weakly nonlinear matter.
- `--nonlinear-ratio FILE` accepts an external amplitude grid. Start with `nz nk`, then list increasing wavenumbers in h/Mpc. Each subsequent row contains increasing redshift followed by the square roots of nonlinear-to-linear power ratios at all k. Queries outside the axes use the nearest edge.
- `--source-windows` projects number counts and lensing windows. `--21cm` computes line auto or cross spectra with optional thermal, ionization, spin and polarization terms. See `flow cmb --help` for the individual switches and input layouts.

### Recombination and reionization

`cmb --history-only` uses the same C implementation of RECFAST 1.5.2 as the spectrum and transfer solvers. Add `--points` to inspect the free electrons per hydrogen nucleus, opacity and visibility in Mpc⁻¹, optical depth, baryon temperature in K and the pre-reionization sound speed squared in units of c². Flow evaluates the photon and baryon drag epochs before applying late reionization. The separate `recombination` command retains its own rate model.

| CLI input | CAMB convention | Default |
| --- | --- | --- |
| `--recfast-h-switch` | Hydrogen Gaussian corrections, 0 or 1 | 1 |
| `--recfast-he-switch` | Helium escape prescription, 0 through 6 | 6 |
| `--recfast-fudge` | Hydrogen rate factor before the H-switch offset | 1.14 |
| `--recfast-fudge-he` | Helium singlet continuum exponent | 0.86 |
| `--recfast-agauss1`, `--recfast-agauss2` | Signed correction amplitudes | −0.14, 0.079 |
| `--recfast-zgauss1`, `--recfast-zgauss2` | Centers in log(1 + z) for the reference temperature | 7.28, 6.73 |
| `--recfast-wgauss1`, `--recfast-wgauss2` | Positive widths in the same variable | 0.18, 0.33 |

`--tau` solves for the redshift of the tanh or exponential profile with zero residual electrons, following CAMB. Alternatively supply `--reionization-z`. The thermal calculation then joins this profile to the residual electrons from recombination. For the default cosmology the target `reionization_tau` is 0.054 and the additional attenuation depth `reionization_excess_tau` is about 0.053991. The gas temperature excludes late photoheating.

### Massive neutrinos

`--sum-mnu` sets the active mass sum in eV. The default `--nu-hierarchy degenerate` shares this sum equally among the `--massive-neutrinos` species, one by default. Choose `--nu-hierarchy normal` or `--nu-hierarchy inverted` without a species count for CAMB's hierarchy prescription. Near the minimum mass it uses one or two massive species respectively. Higher masses use a paired group and a separate third state. Each group has its own momentum evolution and transition to the fluid approximation. `--massive-nu-method integrate` retains the momentum calculation in the cold regime.

`--meff-sterile` adds a separate effective sterile mass in eV and requires `--neff` of at least 3.044. For example, the sterile reference uses the following parameters.

```powershell
.\bin\flow.exe cmb --history-only --nu-hierarchy normal --sum-mnu 0.12 `
  --meff-sterile 0.30 --neff 3.344
```

## Planck PR3 likelihoods

Use `--planck-data` or the `PLANCK_ROOT` environment variable to point to the directory **containing** `baseline/plc_3.0/`. The installed executable defaults to `../obj/planck_data` relative to its own directory. Flow verifies the selected product files against the [release manifest](source/planck/planck_release.c).

```powershell
.\bin\flow.exe cmb --score-spectra obj/spectra.jsonl --planck-pr3 --planck-data obj/planck_data
.\bin\flow.exe cmb --planck-pr3 --planck-data obj/planck_data --accuracy 2 `
  --workers 8 --halofit-model mead2020 --points > obj/scored.jsonl
```

`--score-spectra` reads paired raw spectra from `--points`, so likelihood choices and nuisance parameters can be changed without repeating the evolution. For exact replay, the CLI evaluates the same 32-digit spectra it reports, even with `--points` omitted. The C function `cmb_planck_evaluate` uses the caller’s binary128 inputs directly. The default `--planck-pr3` combination uses Commander TT, SimAll EE, Plik TTTEEE and the full reconstruction likelihood.

| Selector | Choices | Required coverage |
| --- | --- | --- |
| `--planck-low` | `tt-ee`, `tt`, `ee`, `bb`, `eebb`, `tt-bb`, `tt-eebb` | ℓ = 2–29 |
| `--planck-plik` | `ttteee`, `tt`, `lite-ttteee`, `lite-tt` | Through ℓ = 2508 |
| `--planck-lensing` | `full`, `marginal` | Through ℓ = 2500 |

The native evaluators cover ten products in the [PR3 baseline release](https://doi.org/10.1051/0004-6361/201936386). Plik nuisance defaults come from the release check vectors. `--nuisance FILE` accepts a JSON object of named numeric overrides and `--a-planck A` sets the shared calibration. Scores are conditional on these settings. Automatic flat high-ℓ runs use CAMB sampling, Limber projection and the high-ℓ lensing template. When specifying `--k-nodes` directly, pass the desired grid and lensing switches explicitly.

## Reproduce the comparisons

The [reference tables](tests/reference/) contain fixed CAMB 1.6.6 outputs. [camb166.ini](tests/reference/camb166.ini) records the nonlinear run. The matched linear run uses the same inputs with `do_nonlinear = 0`. The archived `saved` columns have incomplete original settings and serve as a separate sampling diagnostic.

In PowerShell 7, run the following from the repository root. Full resolution sweeps are longer than the ordinary CTest suite. Use `-CambGrid` for the matched CAMB sampling or `-Nodes 2049,4097,8193` for an explicit grid-convergence comparison.

```powershell
.\tests\TestCambMatter.ps1 -Workers 8
.\tests\TestCambSpectra.ps1 -Reference saved -Workers 8
foreach ($model in 'linear','mead','normal','inverted','sterile') {
    .\tests\TestCambSpectra.ps1 -Reference $model -CambGrid -Workers 8 -PlanckData obj/planck_data
}
.\tests\TestCambSpectra.ps1 -Reference unlensed -CambGrid -Workers 8
```

The spectrum script writes JSONL, build and command metadata, and CSV statistics under `obj/camb-validation/`. With `-PlanckData` it checks exact direct-score replay and separately scores the CAMB columns with the same PR3 likelihoods. The CSV lists each likelihood contribution and the difference in total log likelihood. `-DiagnosticOnly` reports a run even when numerical tolerances are exceeded. File validation and the replay check remain active. [CompareCamb.ps1](tests/CompareCamb.ps1) can reanalyze existing files. It reports the median, 95th percentile and maximum error and the change from the preceding grid, all as percentages of the reference. For signed cross spectra the denominator is the geometric mean of the corresponding reference auto spectra.

The thermal tests use [fixed CAMB samples](tests/test_camb_recfast.c) at the same conformal times, including independent runs for each helium switch. The [integrator tests](tests/test_camb_integrator.c) exercise forward and backward DVERK steps, rejected stages, Romberg quadrature and spline integration. [The sampling tests](tests/test_camb_sampling.c) check the radial functions and [CAMB transfer and spectrum samples](tests/reference/camb166_sampling.dat) independently of the full-band runs.

### What the nine-sample run shows

The original calculation used a linear lensing model, logarithmic k spacing over 0.0001–0.5 Mpc⁻¹ and a remapping limit of 2528. Its median absolute fractional differences over ℓ = 30–2508 were about 83% TT, 96% EE and 18% φφ. Refining this grid removes most of the TT and EE discrepancies. The potential difference settles near 22%. Increasing the number of k samples alone cannot resolve a difference in the lensing model or the integration range.

The archived grid sweep gives the following median absolute differences in percent. All rows use the same multipoles and the same archived reference.

| k samples | TT | EE | φφ |
| ---: | ---: | ---: | ---: |
| 9 | 83.39 | 95.72 | 17.95 |
| 33 | 38.28 | 55.14 | 21.13 |
| 129 | 14.45 | 22.53 | 21.95 |
| 4097 | 0.446 | 0.109 | 21.944 |
| 8193 | 0.0720 | 0.0849 | 21.944 |
| 16385 | 0.0724 | 0.0849 | 21.944 |

From 8193 to 16385 samples the median changes relative to the reference were 0.00605% TT, 0.000200% EE and 0.00000272% φφ. The original settings are incomplete, so the residual cannot be uniquely attributed to one source. The matched runs below use separate linear and nonlinear reference columns, wider k support and a remapping limit of 3000.

The table gives median absolute errors in percent for the earlier 2049-node acoustic grid with matched settings. The parenthesized values are maxima over the same multipoles.

| CAMB target | TT | EE | BB | TE | φφ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Linear lensing | 0.0156 (0.144) | 0.0234 (0.067) | 0.0267 (0.087) | 0.0052 (0.038) | 0.0162 (0.034) |
| Mead 2020 lensing | 0.0155 (0.141) | 0.0235 (0.067) | 0.0388 (0.095) | 0.0052 (0.038) | 0.0375 (0.086) |

The matter comparison tests 271 wavenumbers at z = 0 and 2 for three equal-mass configurations and three hierarchy cases. Use `-Family degenerate` or `-Family hierarchy` to run a subset. The largest linear matter-power difference is 0.00101%. The fiducial one-species Mead 2020 comparison reaches 0.00938% with matching finite k support. These percentages measure numerical differences against the pinned solver. They do not measure observational uncertainty.

## Source layout and scope

- [include/equations.h](include/equations.h) contains equations shared across modules. [include/constants.h](include/constants.h) documents named constants, units and numerical policies. [source/constants.c](source/constants.c) supplies the values.
- [source/camb/](source/camb/) contains the perturbation, transfer, lensing, nonlinear, source-window and 21 cm solvers. [source/cmb/](source/cmb/) combines them with the background and thermal history. [source/flow.c](source/flow.c) is the CLI. [camb_angular_transfer.h](include/camb/camb_angular_transfer.h) defines the CAMB projection interface. [camb_spectra.h](include/camb/camb_spectra.h) defines the integration grid and angular spectra.
- [source/planck/](source/planck/) reads the supported PR3 products and evaluates the likelihoods in C. The native implementation covers the listed products. General clik plugin loading is outside the current implementation.
- [include/kernel_api.h](include/kernel_api.h) exposes the caller-parameterized T-model, dense DOP853 and vacuum calculations. A fixed study configuration is no longer embedded in Flow.
- [tests/](tests/) contains the numerical fixtures, C tests and long reference comparisons. [cmake/TestCli.cmake](cmake/TestCli.cmake) exercises the installed CLI layout. See the [C style](.skills/kernel-style-c/SKILL.md) and [experimental physics](.skills/experimental-physics/SKILL.md) review guides.

Broad-band validation for curved models, varying dark energy, tensor and vector spectra and other likelihood releases remains incomplete. CUDA acceleration and automatic exploration of model choices are planned work. The upstream CAMB attribution and license are in [LICENSE-CAMB](LICENSE-CAMB).
