# Matter and tracers

## Follow a scalar mode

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

`--evolution-k K --points` follows one scalar mode at physical K in Mpc⁻¹. Each row includes the raw transfers, line-of-sight sources, electron fraction, gas temperature, squared sound speed, opacity, transmission and visibility. Use `--evolution-eta` for selected conformal times in Mpc or `--evolution-z` for redshifts. An explicit list enables point output. Flow integrates to the requested epochs and returns them in input order, including duplicates. The summary still contains the present-day transfers. Use `--transfers` with `--matter-power` for the normalized transfer convention. The fields `psi_n` and `phi_n` are k²Ψ and k²Φ in the raw rows and Ψ and Φ after normalization. Their mean is the Weyl potential in the same convention.

Add `--line-ionization` for the fractional electron perturbation `delta_xe` and `--line-spin-evolution` for the spin-temperature perturbation `delta_ts`. Either option includes the gas temperature perturbation `delta_tm`. The spin equation relaxes toward a time-dependent equilibrium. CAMB uses the local equilibrium response for brightness even when tracking the separate spin perturbation.

```powershell
.\bin\flow.exe cmb --evolution-k 0.01 --line-spin-evolution --line-ionization --evolution-z 2200,39
```

## Compute matter power

`--matter-power Z` returns linear total and cold-plus-baryon power in Mpc³ and the signed matter–velocity cross power. `--transfers` adds the CAMB columns. The first is k/h in h Mpc⁻¹ and the remaining transfers are normalized by physical k². `--sigma-r R` uses R in Mpc/h. Check the finite-band and nested-grid summaries before interpreting σ₈ or fσ₈. Without a transfer profile, explicit grids keep a minimum boost of 2 for photon hierarchy depth and radiation streaming time. A transfer profile keeps its accuracy settings on both grids.

```powershell
.\bin\flow.exe cmb --ini tests/reference/camb_matter.ini --workers 8 --progress > obj/matter.jsonl
```

For a matter profile, `get_transfer = T` enables all epochs in `transfer_redshift(i)`, ordered from highest redshift to lowest. The pinned input requests z = 10, 4, 2, 1 and 0. Flow evolves each mode once and records all requested times. In a curved transfer-only calculation Flow samples the radial wavenumber q, converts to physical k using k² = q² − K and retains unique integer harmonics ν ≥ 3 in a closed model. The first logarithmic wavenumber uses the transverse comoving distance to the initial singularity. When a flat scalar CMB calculation is also enabled, the two outputs share their overlapping modes. Use `--matter-power Z` to select one redshift and omit the angular calculation. Adding `--k-min`, `--k-max` and `--k-nodes` selects an explicit grid in Mpc⁻¹. Flow evolves directly to the chosen epoch, keeps the selected field, σ and any sharp 21 cm bands, and skips regular-grid interpolation. The grid summary includes `explicit_grid = 1`.

| CAMB matter input | Effect in Flow |
| --- | --- |
| `transfer_kmax` | Requested upper bound in h Mpc⁻¹. The final sampled mode can extend past this bound. |
| `transfer_k_per_logint` | Zero selects CAMB's acoustic grid. Positive values set the number of intervals per natural logarithm of the radial wavenumber. |
| `transfer_high_precision` | Refines the acoustic grid and tightens transfer evolution tolerances. |
| `accurate_massive_neutrino_transfers` | Controls the massive-neutrino hierarchy independently of the transfer sampling. |
| `transfer_power_var` | Selects CAMB column 2–15 for field power and the linear σ and fσ integrals. Column 7 is total matter and 8 excludes the neutrinos. Columns 14 and 15 select the Newtonian potentials Ψ and Φ. |
| `transfer_interp_matterpower` | Adds a logarithmic output grid starting at 10⁻⁴ h Mpc⁻¹ with Δln k = 0.02. |
| `do_nonlinear` | 0 selects linear evolution, 1 corrects matter power, 2 corrects lensing and 3 corrects both. `--linear` disables the corrections. |

The JSONL stream begins the matter section with `cmb_transfer_grid`. Each epoch has one `cmb_matter_power` row per evolved mode, one `cmb_matter_sigma` summary and, if requested, `cmb_matter_interpolated` rows. The columns `gr_field_mpc3` and `lqc_field_mpc3` include the selected matter correction. All power columns ending in `_mpc3` use Mpc³. Multiply their values by h³ to compare with CAMB's (Mpc/h)³ files. The regular-grid spline acts on the transfer product before the primordial spectrum is applied. The [C interface](../include/camb/camb_matter.h) also accepts two different components and preserves the sign of a cross spectrum.

## Nonlinear corrections

`--halofit-model` selects `smith`, `bird`, `peacock`, `takahashi`, `casarini`, `halomodel`, `mead2015`, `mead2016`, `mead2020` or `mead2020-feedback`. `--halofit` selects Takahashi. `--nonlinear-k-max` controls extra modes used to resolve nonlinear power. `--second-order` provides the finite-band perturbative correction for weakly nonlinear matter.

`--nonlinear-ratio FILE` accepts an external amplitude grid. Start with `nz nk`, then list increasing wavenumbers in h/Mpc. Each subsequent row contains increasing redshift followed by the square roots of nonlinear-to-linear power ratios at all k. Queries outside the axes use the nearest edge.

## Redshift windows

For a flat scalar model, request the full covariance of temperature, E polarization, CMB deflection, galaxy counts and weak lensing convergence. This example uses a galaxy sample centered at redshift 0.8 and a lensing sample at 2.

```powershell
.\bin\flow.exe cmb --ini tests/reference/camb_windows_limber.ini --points --workers 4
```

Set `num_redshiftwindows` and supply `redshift_kind(i)` (`counts`, `lensing` or [the 21 cm line](#sampled-21-cm-bands)), `redshift(i)` and a width for each one-based index. Counts and convergence use `redshift_sigma(i)`. Counts accept `redshift_bias(i)` and the magnification slope `redshift_dlog10Ndm(i)`. The INI defaults include density, redshift distortion, velocity, time delay, ISW and potential terms. Set `DoRedshiftLensing = T` for magnification or `counts_evolve = T` for evolving comoving density.

Each `cmb_window_covariance` row gives the two primordial solutions for one upper-triangular pair at one multipole. The values are unlensed Dℓ = ℓ(ℓ+1)Cℓ/(2π). T and CMB E use fractional temperature units. P is √[ℓ(ℓ+1) Alens] times the lensing potential. W1, W2, … follow input order and represent counts, convergence or line brightness. The matrix extends to `window_lmax`, including any lensing padding. The separate `--points` output uses [CMB spectrum units](cmb.md).

`limber_windows = F` projects the windows directly. With `limber_windows = T`, each pair switches to the Limber integral when both fields qualify. The threshold for P is `limber_phiphi` (default 100). A narrow counts distribution can require a later switch. T and E cross-correlations retain direct projection.

For one counts and convergence pair, use `--source-windows --camb-grid` with the Gaussian parameters shown below. This form starts with density alone. Add individual count terms, `--count-evolve` and `--limber-windows 0|1` as needed. Use `--no-lensing` to skip CMB remapping and retain the window matrix.

Replace either Gaussian with a table using `--counts-table` or `--lensing-table`. Each row supplies increasing redshift and a nonnegative selection density per unit redshift. For counts, give a third column for the bias at each redshift or a single `--counts-bias`. A scale-dependent bias uses `--counts-bias-grid` instead. Its first row gives the redshift and wavenumber counts, its second row lists increasing k in Mpc⁻¹, and each remaining row gives z, the selection and one bias value per k.

```powershell
.\bin\flow.exe cmb --source-windows --camb-grid --power-law --no-lensing --lmax 20 --max-k-eta 1200 `
  --counts-bias-grid tests/reference/camb_windows_bias.dat `
  --lensing-table tests/reference/camb_windows_convergence.dat
```

With `want_CMB = F` and `want_CMB_lensing = F`, only the window time range contributes to direct projection. Ignore the residual primary columns in that mode. With `limber_windows = T` and `limber_phiphi = 0`, CAMB leaves the PP matrix entry zero. Keep a positive threshold when interpreting P cross-spectra.

## 21 cm transfers and sharp bands

Set `get_transfer = T` and `Do21cm = T` to sample line perturbations at the transfer redshifts. No window is required. The following profile also projects the auto-spectrum of each infinitely narrow band.

```powershell
.\bin\flow.exe cmb --ini tests/reference/camb_21cm_transfer.ini --workers 4
```

Read `line_units` in `cmb_transfer_grid`. Each `cmb_matter_power` row retains the ordinary `transfers` object and adds `line_transfers`. CAMB divides all three line amplitudes by physical k². The selected field controls the power and the σ and fσ summaries.

| `transfer_power_var` | `line_transfers` member | With `Do21cm = F` |
| ---: | --- | --- |
| 4 | `monopole` | Photons |
| 5 | `velocity_gradient` | Massless neutrinos |
| 6 | `matter_temperature` | Massive neutrinos |

For `transfer_21cm_cl = T`, use `do_nonlinear = 0`. The [sharp-band projection](../include/camb/camb_line_power.h) combines monopole and velocity-gradient power, then includes Thomson attenuation. Each `cmb_21cm_cl` row gives `z`, `ell`, the first `k_mpc_inv` rounding to that order at the shell distance, and `gr_dl` and `lqc_dl` in mK² or fractional brightness squared. These are Dℓ = ℓ(ℓ+1)Cℓ/(2π). The final k node bounds the integral. Repeated orders, the monopole and the dipole are omitted. Use [Gaussian bands](#sampled-21-cm-bands) for finite widths or cross-spectra.

## Sampled 21 cm bands

For the angular spectra of two hydrogen bands at redshifts 39 and 50, run the first profile. The second follows rescattering and polarization for one band.

```powershell
.\bin\flow.exe cmb --ini tests/reference/camb_windows_21cm.ini --points --workers 4
.\bin\flow.exe cmb --ini tests/reference/camb_windows_21cm_reionization.ini --points --workers 4
.\bin\flow.exe cmb --ini tests/reference/camb_windows_21cm_nonlinear.ini --points --workers 4
```

Set `redshift_kind(i) = 21cm`, `redshift(i)` and the Gaussian standard deviation `redshift_sigma_Mhz(i)`. A 21 cm window activates the gas equations. With `--21cm --camb-grid`, give `--line-z` and either `--line-sigma-mhz` or `--line-sigma-a`. Add a second band with `--line-cross-z` and its matching width flag. Flow uses σₐ = σν / 1420.40575 MHz. Specify one width per band.

For **nonlinear brightness**, choose a [nonlinear model](#nonlinear-corrections) with `--camb-grid` or set `do_nonlinear = 2` in the INI. All line bands must share one center redshift. Flow computes the amplitude ratio at that redshift for each k and applies it to the window sources. It leaves T, E, the lensing potential and the raw transfer outputs unchanged. Use `--linear` for bands at different redshifts.

| Effect | CAMB INI | Flow CLI |
| --- | --- | --- |
| Remove the basic brightness term | `line_basic = F` | `--no-line-basic` |
| Velocity distortion | `line_distortions = T` (INI default) | `--line-distortions` |
| Additional velocity and metric terms | `line_extra = T` | `--line-extra` |
| Perturbed ionization | `evolve_delta_xe = T` | `--line-ionization` |
| Spin-temperature perturbation | `evolve_delta_ts = T` | `--line-spin-evolution` |
| Incident photon dipole or quadrupole | `line_phot_dipole`, `line_phot_quadrupole` | `--line-photon-dipole`, `--line-photon-quadrupole` |
| Fractional brightness | `use_mK = F` | `--line-fractional` |
| Rescattering for one band | `line_reionization = T` | `--line-reionization` |

Read the line spectra from `cmb_window_covariance`. In mK mode, W1×W1 is in mK² and T×W1 is in mK. Fractional mode divides each line field by its signed mean brightness. The sign matters for cross-spectra in absorption.

**Keep the incident photons for rescattering** with `do_late_rad_truncation = F` or `--no-late-rad-truncation`. [The reference is sensitive to this setting](validation.md#21-cm-rescattering). Rescattering replaces CMB E with line E in `line_units`, as indicated by `window_e_field`. Use the matrix for line E. The separate `cmb_point` columns retain CAMB’s usual temperature scaling, so EE and TE in those rows cannot be interpreted as physical CMB spectra.

## Fixed bands and 21 cm

The first command projects number counts and a lensing window. The second includes reionization for a redshifted 21 cm line. These narrow bands exercise the inputs. Widen them and check convergence for physical predictions.

```powershell
.\bin\flow.exe cmb --source-windows --power-law --initial-vector -1,0.2,-0.1,0.03,0.01 `
  --tau 0 --sum-mnu 0 --counts-z 0.5 --counts-sigma 0.15 --counts-bias 1.5 `
  --lensing-z 1 --lensing-sigma 0.2 --k-min 0.001 --k-max 0.002 --k-nodes 33 --lmax 2
.\bin\flow.exe cmb --21cm --line-reionization --power-law --scalar-initial cdm `
  --reionization-exp --tau 0.054 --sum-mnu 0 --line-z 39 --line-sigma-a 0.001 `
  --k-min 0.001 --k-max 0.002 --k-nodes 5 --lmax 2
```

See `flow cmb --help` for line auto and cross spectra, thermal, ionization, spin and polarization terms. See [validation](validation.md) for matter and transfer comparisons.
