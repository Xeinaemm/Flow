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

`--evolution-k K --points` follows one scalar mode at physical K in Mpc⁻¹. Each row includes the raw transfers, line-of-sight sources, electron fraction, gas temperature, squared sound speed, opacity, transmission and visibility. Use `--evolution-eta` for selected conformal times in Mpc or `--evolution-z` for redshifts. An explicit list enables point output. Flow integrates to the requested epochs and returns them in input order, including duplicates. The summary still contains the present-day transfers. Use `--transfers` with `--matter-power` for the normalized transfer convention.

## Compute matter power

`--matter-power Z` returns linear total and cold-plus-baryon power in Mpc³ and the signed matter–velocity cross power. `--transfers` adds the CAMB columns. The first is k/h in h Mpc⁻¹ and the remaining transfers are normalized by physical k². `--sigma-r R` uses R in Mpc/h. Check the finite-band and nested-grid summaries before interpreting σ₈ or fσ₈. The explicit grid keeps a minimum boost of 2 for photon hierarchy depth and radiation streaming time. The CAMB transfer grid follows the profile's own accuracy settings.

```powershell
.\bin\flow.exe cmb --ini tests/reference/camb166_matter.ini --workers 8 --progress > obj/matter.jsonl
```

For a matter profile, `get_transfer = T` enables all epochs in `transfer_redshift(i)`, ordered from highest redshift to lowest. The pinned input requests z = 10, 4, 2, 1 and 0. Flow evolves each mode once and records all requested times. In a curved transfer-only calculation Flow samples the radial wavenumber q, converts to physical k using k² = q² − K and retains unique integer harmonics ν ≥ 3 in a closed model. The first logarithmic wavenumber uses the transverse comoving distance to the initial singularity. When a flat scalar CMB calculation is also enabled, the two outputs share their overlapping modes. Use `--matter-power Z` to select one redshift and omit the angular calculation. Adding `--k-min`, `--k-max` and `--k-nodes` selects an explicit grid in Mpc⁻¹.

| CAMB matter input | Effect in Flow |
| --- | --- |
| `transfer_kmax` | Requested upper bound in h Mpc⁻¹. The final sampled mode can extend past this bound. |
| `transfer_k_per_logint` | Zero selects CAMB's acoustic grid. Positive values set the number of intervals per natural logarithm of the radial wavenumber. |
| `transfer_high_precision` | Refines the acoustic grid and tightens transfer evolution tolerances. |
| `accurate_massive_neutrino_transfers` | Controls the massive-neutrino hierarchy independently of the transfer sampling. |
| `transfer_power_var` | Selects CAMB column 2–13 for field power and the linear σ and fσ integrals. Column 7 is total matter and 8 excludes the neutrinos. |
| `transfer_interp_matterpower` | Adds a logarithmic output grid starting at 10⁻⁴ h Mpc⁻¹ with Δln k = 0.02. |
| `do_nonlinear` | 0 selects linear evolution, 1 corrects matter power, 2 corrects lensing and 3 corrects both. `--linear` disables the corrections. |

The JSONL stream begins the matter section with `cmb_transfer_grid`. Each epoch has one `cmb_matter_power` row per evolved mode, one `cmb_matter_sigma` summary and, if requested, `cmb_matter_interpolated` rows. The columns `gr_field_mpc3` and `lqc_field_mpc3` include the selected matter correction. All power columns ending in `_mpc3` use Mpc³. Multiply their values by h³ to compare with CAMB's (Mpc/h)³ files. The regular-grid spline acts on the transfer product before the primordial spectrum is applied. The [C interface](../include/camb/camb_matter.h) also accepts two different components and preserves the sign of a cross spectrum.

## Nonlinear corrections

`--halofit-model` selects `smith`, `bird`, `peacock`, `takahashi`, `casarini`, `halomodel`, `mead2015`, `mead2016`, `mead2020` or `mead2020-feedback`. `--halofit` selects Takahashi. `--nonlinear-k-max` controls extra modes used to resolve nonlinear power. `--second-order` provides the finite-band perturbative correction for weakly nonlinear matter.

`--nonlinear-ratio FILE` accepts an external amplitude grid. Start with `nz nk`, then list increasing wavenumbers in h/Mpc. Each subsequent row contains increasing redshift followed by the square roots of nonlinear-to-linear power ratios at all k. Queries outside the axes use the nearest edge.

## Source windows and 21 cm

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
