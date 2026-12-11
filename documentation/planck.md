# Planck PR3 likelihoods

Flow reads the ten supported PR3 products directly in C. It does not load arbitrary clik plugins. First [build with the data archive](building.md) and [generate spectra](cmb.md), or run the second example to compute and score them together.

Use `--planck-data` or the `PLANCK_ROOT` environment variable to point to the directory **containing** `baseline/plc_3.0/`. The installed executable defaults to `../obj/planck_data` relative to its own directory. Flow verifies the selected product files against the [release manifest](../source/planck/planck_release.c).

```powershell
.\bin\flow.exe cmb --score-spectra obj/spectra.jsonl --planck-pr3 --planck-data obj/planck_data
.\bin\flow.exe cmb --planck-pr3 --planck-data obj/planck_data --accuracy 2 `
  --workers 8 --halofit-model mead2020 --points > obj/scored.jsonl
```

`--score-spectra` reads paired raw spectra from `--points`, so likelihood choices and nuisance parameters can be changed without repeating the evolution. For exact replay, the CLI evaluates the same 36-digit spectra it reports, even with `--points` omitted. The C function `cmb_planck_evaluate` uses the caller’s binary128 inputs directly. The default `--planck-pr3` combination uses Commander TT, SimAll EE, Plik TTTEEE and the full reconstruction likelihood.

| Selector | Choices | Required coverage |
| --- | --- | --- |
| `--planck-low` | `tt-ee`, `tt`, `ee`, `bb`, `eebb`, `tt-bb`, `tt-eebb` | ℓ = 2–29 |
| `--planck-plik` | `ttteee`, `tt`, `lite-ttteee`, `lite-tt` | Through ℓ = 2508 |
| `--planck-lensing` | `full`, `marginal` | Through ℓ = 2500 |

The native evaluators cover ten products in the [PR3 baseline release](https://doi.org/10.1051/0004-6361/201936386). Plik nuisance defaults come from the release check vectors. `--nuisance FILE` accepts a JSON object of named numeric overrides and `--a-planck A` sets the shared calibration. Scores are conditional on these settings. Automatic high-ℓ runs use CAMB sampling, Limber projection and the high-ℓ lensing template. When specifying `--k-nodes` directly, pass the desired grid and lensing switches explicitly.

## Packed clik vectors

Use `--planck-layout` with the desired selections to print the zero-based offsets, inclusive maximum multipoles, nuisance order and total vector length. It works without the data archive. Use `--score-vector` to score a single vector with those selections.

```powershell
.\bin\flow.exe cmb --planck-layout --planck-plik tt
$release = 'obj/planck_data/baseline/plc_3.0'
.\bin\flow.exe cmb --planck-plik tt --planck-data obj/planck_data `
  --score-vector "$release/hi_l/plik/plik_rd12_HM_v22_TT.clik/clik/check_param"
```

Text input is a whitespace-separated sequence of raw Cℓ blocks in φφ, TT, EE, BB, TE order. Omit unused fields. Include ℓ = 0 and 1 in every block, then append all nuisance values. Joint selections use one block per field at the largest requested ℓ and one shared `A_planck`. For example, `--planck-pr3` takes 2501 φφ entries, three 2509-entry CMB blocks (TT, EE, TE) and 47 nuisance values. Do not mix `--score-vector` with `--a-planck` or `--nuisance`. Flow also reads FITS `check_param` vectors and lensing-only `cl_fid` images. The latter omit the calibration and use unity.

The [native C interface](../include/planck/planck_clik.h) opens a reusable likelihood with `planck_clik_open`. Set `planck_root` to the extracted **plc_3.0 directory itself** in the C options. Use `planck_clik_score` for raw rows, or `planck_clik_pack` and `planck_clik_compute` for a contiguous vector. Close each handle with `planck_clik_close`. A vector's nuisance entries only affect that call. See [release checks](validation.md) for the numerical comparisons.
