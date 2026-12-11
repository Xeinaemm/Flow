# CMB spectra

Run `flow cmb --help` for the full option list. Use the [model guide](models.md) to change the cosmology and the [glossary](glossary.md) for units and power conventions.

## Choose a calculation

`flow cmb` uses an analytic power law by default. The short preview uses 33 logarithmic samples over 0.0001–0.02 Mpc⁻¹ through ℓ = 20. Check convergence before interpreting spectra.

```powershell
.\bin\flow.exe cmb --lmax 4 --k-min 0.001 --k-max 0.002 --k-nodes 5 --lens-lmax 10 --points --workers 1
```

A full lensed band with nonlinear Mead 2020 lensing can be computed without Planck data.

```powershell
.\bin\flow.exe cmb --camb-grid --accuracy 2 --workers 8 --points `
  --max-k-eta 18000 --lmax 2508 --lens-lmax 3000 `
  --halofit-model mead2020 --lens-cross > obj/spectra.jsonl
```

Flow writes JSON Lines to standard output and diagnostics to standard error. Redirect the output to keep a calculation. Use `--workers N` to set the thread budget within the solver. Nested stages share that budget. Add `--progress` to see completed modes, transfers and lensing blocks on standard error. Each stage has its own count. Ctrl+C requests cancellation at integration or work-item boundaries. Workers finish before the solver releases their buffers.

The two solution labels are `lqc` and `gr`. They receive identical primordial power for analytic runs. Each `cmb_point` contains raw Cℓ for TT, EE, BB and TE in µK² and dimensionless potential power `phi_phi`. The optional `cmb_lens_cross` rows contain potential cross spectra with unlensed T and E in µK. See [Planck scoring](planck.md) to reuse these rows.

## Read spectra from C

Keep the model returned by `cmb_ini_read` alive during projection. Use [cmb_scalar_capacity](../include/cmb/cmb.h) to size each output array, including the two unused orders. Pass distinct arrays to `cmb_project_c_scalar_band`. On success read only ℓ = 2 through the returned `band.lmax`. The optional cross array uses [camb_lensing_cross_t](../include/camb/camb_spectra.h). The fixed-band function `cmb_project_c_scalar` uses the caller's explicit `options.lmax`. Both preserve the input options.

## Set the grid

The scalar `--camb-grid` path samples the evolution modes, integration wavenumbers and multipoles separately. It is automatic for power-law inputs with ℓmax ≥ 2500 or a high-ℓ Planck likelihood when no explicit grid is given. Use either `--camb-grid` or `--k-min`, `--k-max`, `--k-nodes` and optional `--acoustic-grid`. Tabulated spectra need explicit `--camb-grid` to use CAMB sampling and must span the sampled wavenumbers.

`--lens-lmax` controls the multipoles used in remapping. On the CAMB grid it defaults to ℓmax + 150, with a minimum of 3000 for high-ℓ runs. `--max-k-eta` sets the scalar phase limit and defaults to max(5000, 6 × lens-lmax). The high-ℓ lensing template and automatic Limber switch are enabled on this path. Use `--accurate-bb` to request fine angular sampling.

For a flat CMB-only calculation, `--limber-phi-lmin auto` uses CAMB's first integer multipole strictly above 400 √accuracy. This gives 401 at accuracy 1 and 566 at accuracy 2. A numeric argument fixes the start explicitly. With a user-supplied `--k-nodes` grid, omit the switch to keep the direct radial integral throughout.

For a flat linear scalar convergence check, try `--k-nodes 9,33,129,257`. Sizes must be odd and each interval count (size minus one) must divide the next. Flow evolves each k once and recomputes integration weights and lensing per grid. Each header's `k_nodes` identifies the following rows. The [comparison procedure](validation.md) also supports independent solves. Nonlinear runs need separate solves because growth factors depend on the entire matter grid.

## Import CAMB parameters

Pass `--ini` first. Later CLI options can override the file. The [reader](../source/camb/camb_ini.c) handles `INCLUDE`, deferred `DEFAULT` files, D exponents and indexed parameters. The [CMB mapping](../source/cmb/cmb_ini.c) accepts explicit neutrino densities, eigenstate multiplicities, degeneracies and mass fractions. For exact comparisons preserve `omnuh2` from the file. A rounded mass of 0.06 eV gives a slightly different density.

```powershell
.\bin\flow.exe cmb --ini tests/reference/camb166.ini --history-only
.\bin\flow.exe cmb --ini tests/reference/camb166.ini --linear --lmax 2508 --lens-cross --points --workers 8 > obj/linear.jsonl
.\bin\flow.exe cmb --ini tests/reference/camb166.ini --lmax 2508 --lens-cross --points --workers 8 > obj/mead.jsonl
.\bin\flow.exe cmb --ini tests/reference/camb166_scalar_open.ini --lens-cross --points --workers 4 > obj/open.jsonl
```

Flow rejects unknown or unsupported physics settings. INI output filenames and thread counts do not override the CLI stream or worker budget. For `get_transfer = T`, see [matter output](matter.md).

On a lensed scalar input, `l_max_scalar` sets the source limit. Flow selects the last sampled multipole at least 100 orders below it, retaining at least the band through `l_max_scalar − 150`. The reference file therefore gives 2876 from 3000. Use `--lmax` to print a shorter band. `--linear` disables the nonlinear correction to the potential. Add `--alens 0` for unlensed spectra.

| CLI control | CAMB input | Effect |
| --- | --- | --- |
| `--accuracy` | `accuracy_boost` | Time and wavenumber resolution, from 1 to 3 |
| `--l-accuracy-boost` | `l_accuracy_boost` | Multipole hierarchy depth, from 1 to 3 |
| `--l-sample-boost` | `l_sample_boost` | Multipoles projected before interpolation, at least 1. Values of 50 or more select every order |
| `--accurate-polarization` | `accurate_polarization` | Refine the polarization source grid |
| `--accurate-reionization` | `accurate_reionization` | Refine large angular scales around the reionization signal |
| `--no-cl-template` | `use_cl_spline_template = F` | Interpolate the spectrum directly, as for non-adiabatic initial conditions |

An explicit `--accuracy` also sets the hierarchy and sampling boosts unless their own CLI switches are present. An INI file can set all three independently. At high multipoles the default mesh increases the step size beyond ℓ = 5000. The supplied high-ℓ template extends through ℓ = 8000. The CMB projection processes the transfer and radial tables in blocks with a combined target of 256 MiB. Source tables and worker buffers use additional memory.

## Curvature

Set `--omk` positive for an open model and negative for a closed model. Scalar and tensor CAMB grids integrate over radial modes q. Primordial power uses k, with q² = k² + K for scalars and q² = k² + 3K for tensors, where K is spatial curvature in Mpc⁻². Closed harmonics satisfy integer ν = q/√K ≥ 3 and ℓ < ν. The last sampled multipole for lensing can change with curvature even at fixed source limit.

## Tensor and vector spectra

Use `--tensor-only` for the unlensed tensor band. To add it to a lensed scalar calculation, use `--tensors --camb-grid`. The latter computes tensor power up to `--tensor-lmax` (by default the smaller of 600 and the output limit) and adds it after scalar remapping. The scalar potential and the scalar tail above the tensor limit stay unchanged. Set the tensor amplitude at its pivot with `--primordial-at` or use `--primordial-r`.

```powershell
.\bin\flow.exe cmb --tensor-only --primordial-at 1.05e-10 --primordial-nt -0.00625 `
    --lmax 600 --max-k-eta 1200 --accuracy 2 --workers 8 --points
.\bin\flow.exe cmb --camb-grid --tensors --tensor-lmax 600 --tensor-max-k-eta 1200 `
    --primordial-r 0.05 --lmax 2508 --lens-lmax 3000 --workers 8 --points
.\bin\flow.exe cmb --vectors --camb-grid --sum-mnu 0 --lmax 600 --max-k-eta 2000 `
    --accuracy 2 --workers 8 --points
```

The vector calculation uses the scalar primordial spectrum, a flat ΛCDM background and massless neutrinos. The regular vector starts with unit shear and zero magnetic stress. Add `--vector-shear 0 --magnetic-stress -1` for the compensated magnetic solution. Each standalone spin calculation reports TT, EE, BB and TE in the same raw units as the scalar output. Its lensing potential is zero.

## Tabulated primordial spectra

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
