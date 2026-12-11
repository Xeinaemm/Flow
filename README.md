# Flow

Flow is a standalone C cosmology solver. It evolves perturbations, computes cosmic microwave background (CMB) and matter spectra, and evaluates selected Planck 2018 PR3 likelihoods. The executable runs without Python, Fortran, an external clik library or a database. Only the likelihoods need Planck data.

Flow is porting [CAMB](https://github.com/cmbant/CAMB) (Code for Anisotropies in the Microwave Background) to standalone C. The [validation guide](documentation/validation.md) lists measured differences, the settings needed to reproduce them and the limits of each comparison. In particular, a short preview grid can miss acoustic peaks.

Used in research related to [Field Theory of Universe](https://github.com/Xeinaemm/universe) with a total expenditure (so far) of $20 on OpenAI Codex.

## First calculation

From the repository root in PowerShell on Windows, build and test Flow, then compute the thermal history and a distance measurement at redshift 0.57.

```powershell
.\build.ps1 -Workers 4
.\bin\flow.exe build-check
.\bin\flow.exe cmb --history-only --tau 0.054 --bao-z 0.57
```

The build script formats sources and can download tools and Planck data. See [building and testing](documentation/building.md) for prerequisites, Linux and an offline build.

Ordinary tests use the checked-in CAMB tables. On Windows or Linux x64, `build.ps1 -CambReference` [refreshes them from master](documentation/building.md#refresh-the-camb-reference), replacing the local CAMB download and exports before running the build and tests.

Look for the `cmb_history` record in the JSON Lines output. With these inputs, last scattering occurs at `z_star` ≈ 1089.87 and the sound horizon at baryon drag is `r_drag_mpc` ≈ 147.06 Mpc. Flow uses binary128 arithmetic and writes up to 36 significant digits for lossless round trips. Model inputs and numerical resolution determine the accuracy of the prediction.

## Guides

| Task | Start here |
| --- | --- |
| Choose a lensing method, import a CAMB INI or refine a grid | [CMB spectra](documentation/cmb.md) |
| Compute lensing or local primordial bispectra | [Scalar bispectra](documentation/cmb.md#scalar-bispectra) |
| Select neutrinos, dark energy, recombination or reionization | [Cosmological models](documentation/models.md) |
| Request matter transfer functions, growth or nonlinear power | [Matter and tracers](documentation/matter.md) |
| Compute 21 cm transfers, brightness and reionization polarization | [Sharp bands](documentation/matter.md#21-cm-transfers-and-sharp-bands) and [Gaussian bands](documentation/matter.md#sampled-21-cm-bands) |
| Project galaxy counts and weak lensing alongside the CMB | [Redshift windows](documentation/matter.md#redshift-windows) |
| Score spectra against Planck data | [PR3 likelihoods](documentation/planck.md) |
| Interpret symbols, units and conventions | [Glossary](documentation/glossary.md) |
| Check agreement with CAMB and isolate sampling error | [Reference comparisons](documentation/validation.md) |
| Move validation results or clean up `obj` | [Local files](documentation/workspace.md) |
| Work on the numerical backend | [Binary128 implementation plan](documentation/quadmath_port_plan.md) |

## Development

Flow uses C for interoperability across platforms. GPU acceleration remains future work. Shared [equations](include/equations.h) take variable inputs. Browse [constants by domain](include/constants.h) for fixed conversions, physical inputs, solver limits and calibrated fits. Run `doxygen Doxyfile` to generate the guides and C reference in `documentation/html/index.html`.

See `LICENSE` for Flow and `LICENSE-CAMB` for the upstream attribution and license.
