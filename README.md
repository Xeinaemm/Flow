# Flow

Flow computes primordial perturbations in flat FLRW GR and an effective hybrid LQC bounce. The current inflation baseline uses the T-model potential. Physical constants and numerical settings are fixed by the compiled defaults; SQLite stores task registries, checkpoint results, and derived products.

C algorithms and whole workflow is on average 70 to 100 times faster than native implementations in Python or libraries such as SciPy or CAMB. However, not everything has been migrated yet and there are performance bottlenecks and accuracy anomalies or lack of full data center support.

After done with porting. I will add CUDA support and permutation mechanisms, which will allow for the exploration of various equations and constants, as well as the automatic generation of studies in real time. This will allow researchers or artificial intelligence models to simulate and check physical phenomena in just a few minutes.

## Model and registry

| Baseline category | Equations and inputs |
| --- | --- |
| Established laws | Flat FLRW Friedmann equation, canonical scalar stress-energy, and Thomson opacity and visibility |
| Measured and defined constants | CODATA 2022 values and variances, exact SI definitions, unit conversions, and NIST atomic energies |
| Fiducial modeling choices | Effective LQC Friedmann equation and bounce density, T-model potential, non-oscillating vacuum, reheating choices, and effective H/He kinetics |
| Numerical precision | Two registered pairs of background and mode integration tolerances plus the registered vacuum windows and quadrature levels |

`include/constants.h` and `source/constants.c` define the physical constants, model parameters, numerical policies, and task-grid defaults. `database/schema.sql` defines the fixed task registry and checkpoint storage.

| SQLite table or view | Contents |
| --- | --- |
| `workflow_identity`, registry tables and views | Fixed task grid and its build catalog identity |
| `checkpoint_*` | Validated task results and the named run identity that produced them |
| `derived_*`, `cmb_*`, `camb_*` | Primordial products, refinements, predictions, and spectra |

The production registry spans two reheating histories, nine LQC scale factors, 53 LQC wavenumbers in each of two sectors, 197 GR wavenumbers, three GR initialization depths, and two precision settings. The default pairs of background and mode relative tolerances are `(1e-10, 1e-11)` and `(1e-12, 1e-12)`. Each LQC mode task evaluates three vacuum windows at two quadrature levels.

## Build and run

On Windows, use x64 MSVC Build Tools, the Windows SDK, and Ninja (included with Visual Studio's CMake or available on `PATH`). On Linux, use PowerShell 7, an x86-64 C compiler, Make, and SQLite development headers. Both platforms require CMake 3.20 or newer. Every build formats the C sources, builds and verifies the executable pair, and runs the test suite. Compilation and independent tests run in parallel using the available processor count.

The build uses the C toolchain.

Windows PowerShell

```powershell
.\build.ps1
.\bin\flow.exe run --run baseline
.\bin\flow.exe run --run baseline --until-complete
```

Linux

```sh
pwsh -NoProfile -File ./build.ps1
./bin/flow run --run baseline
./bin/flow run --run baseline --until-complete
```

Run these commands from the repository root. `flow run` initializes a missing database and computes one batch under `<name>-background`, then `<name>-modes`; `--until-complete` continues through both task families. Successful tasks commit individually, so the same named run resumes after interruption. The build uses the processor count detected by `build.ps1` as the maximum for both workers and production batch size; `--workers` can lower that limit. The watchdog timeout defaults to 1800 seconds and can be overridden with `TASK_TIMEOUT`. The CLI writes JSON events to standard output. Use `flow help` to see the available commands.

The build formats C sources and headers in `source/`, `include/`, and `tests/` using the repository's `.clang-format`. It uses `clang-format` from `PATH` when available. Otherwise it reuses the project copy in `.tools/` or downloads the pinned standalone executable on first use.

Every build verifies the Planck 2018 PR3 baseline likelihood archive in `obj/planck_data/`. Archive from NASA/IPAC IRSA stored in `.tools` with retained the SHA-256-verified. [Planck PR3 data products](https://irsa.ipac.caltech.edu/data/Planck/release_3/software/)

The in-tree CAMB 1.6.6 port carries the upstream copyright and license in [LICENSE-CAMB](LICENSE-CAMB).

## Project a run to observable CMB spectra

Run `flow cmb --history-only --tau 0.054` to build the shared C background and ionization history. Add `--points` to emit the individual grid samples. The reionization fit uses optical depth in excess of the residual recombination history. The baryon temperature follows the recombination calculation through reionization without a separate photoheating model.

`camb_scalar_spectra` evolves scalar perturbations for flat ΛCDM and computes paired unlensed TT, TE and EE over a supplied wavenumber band.

`camb_scalar_spectra_lensing` also returns the linear lensing-potential power used for CMB remapping.

`camb_lens_scalar` applies CAMB's curved-sky remapping to a supplied multipole band, including the generation of scalar BB.

`camb_scalar_lensed` combines these steps and returns paired lensed spectra in the same units as the CLI output.

`camb_tensor_spectra` separately evolves the tensor hierarchy and returns paired unlensed tensor TT, TE, EE and BB.

`camb_vector_spectra` evolves the compensated vector mode in a flat model with massless neutrinos and returns paired vector-only spectra from supplied primordial vector power.

`camb_matter_power` returns paired linear total-matter and CDM-plus-baryon power at selected history nodes.

`camb_sigma_r` integrates a supplied matter spectrum over its finite wavenumber band.

`camb_halofit` also applies the Smith, Bird, Peacock or Takahashi nonlinear fit, with the CAMB Gaussian scale search and endpoint continuation.

`camb_halofit_casarini` fits an equivalent constant-w model from a supplied last-scattering scale factor and applies Takahashi Halofit. The scalar C API evolves CPL dark energy with a fluid or PPF closure. The tests compare both closures with CAMB 1.6.6 matter and Weyl transfers. The HMcode branches can run on the supplied linear matter grid. Broad-band dynamical dark-energy CMB validation remains pending. The history must start with every supplied mode outside the horizon (`k*eta <= 0.1`).

`cmb_history_build_early` prepend a fully ionized epoch for shorter wavelengths. Tests compare the neutrino quadrature and thermal background with the pinned Fortran release and check time-step convergence in C.

Full The `late-background` and `recombination` commands accept `--omk`, `--w0`, and `--wa` for curved CPL backgrounds. The CMB perturbation and projection paths still assume flat spatial geometry. CAMB parity also requires the remaining background and recombination options, high-resolution scalar evolution, vectors, tensors, lensing, matter transfer, nonlinear power, source windows and 21 cm calculations.

By default, `flow cmb --run <name>-modes` projects and stores the selected LQC and matched GR spectra using the in-tree C solver. It defaults to multipole 20 over a finite band from 0.0001 to 0.02 inverse Mpc. Use `--k-min`, `--k-max`, `--k-nodes`, `--lmax`, and `--lens-lmax` to control the projection. Add `--points` to print the spectra.

Use `--c-scalar` with an explicit band for a preview, or add `--spectra-only` to the preview to persist and reuse predictions. Use `--planck-low` to store the Planck PR3 Commander TT and SimAll EE scores through multipole 29. For likelihood use, check convergence as the wavenumber range, grid density, and lensing cutoff increase.

Add `--tensors` to include unlensed tensor spectra in the four CMB channels, following CAMB's convention for combining scalar and tensor power.

Add `--halofit` to apply the Takahashi nonlinear correction to the lensing potential before remapping. The finite input band must resolve the linear matter spectrum where Halofit is applied.

For a standalone spectrum, use `cmb --c-scalar --power-law` with the same wavenumber and multipole options. Set `--primordial-as` and `--primordial-ns` for scalar power, and use `--tensors --primordial-at A --primordial-nt N` to include an independent tensor power law. Both spectra use the same primordial input in this mode, and the command prints results directly.

Use `cmb --matter-power Z --power-law --k-min K --k-max K [--k-nodes N]` to print paired linear total-matter and CDM-plus-baryon power at redshift `Z` in Mpc³, along with the signed total-matter and Newtonian CDM velocity cross power.

For a checkpoint spectrum, replace `--power-law` with the usual run and primordial selection options. Add `--second-order` to print the perturbative density correction and the velocity and density–velocity amplitude ratios. CAMB intends this correction for high redshift where nonlinear corrections are small. Its integral uses the supplied k band.

Use `--halofit` for the Takahashi nonlinear spectrum at the requested redshift. For matter spectra or CMB lensing, `--halofit-model NAME` selects `smith`,
`bird`, `peacock`, `takahashi`, or `casarini`. Casarini matches the distance from last scattering at each redshift to an equivalent constant-w model.

HMcode selections are `halomodel`, `mead2015`, `mead2016`, `mead2020`, and `mead2020-feedback`.

Use `--hmcode-log-agn-temperature LOG10_K` with `mead2020-feedback` to set the AGN temperature in log10 kelvin. The default is 7.8.

Use `--hmcode-a-baryon A` and `--hmcode-eta-baryon ETA` with `mead2015` or `mead2016` to set the halo concentration amplitude and bloating coefficient. The model and feedback parameters are included in stored CMB prediction identities.

For classical Halofit, `--halofit-min-kh K` sets the cutoff in h/Mpc. The default is 0.005. `--alens A` scales the lensing potential power used for CMB remapping. The default is 1.

With `--power-law`, set scalar running with `--primordial-nrun` and `--primordial-nrunrun`. Specify the scalar pivot in Mpc⁻¹ with `--primordial-pivot-scalar`. With `--tensors`, `--primordial-r` sets the tensor-to-scalar ratio at `--primordial-pivot-tensor`, and `--primordial-ntrun` sets the tensor running.

With `--primordial-r`, omitting `--primordial-nt` uses the CAMB inflationary consistency defaults for tensor tilt and running.

Add `--sigma-r R` for the linear total-matter top-hat RMS at radius `R` in Mpc/h, or use `--sigma8` for radius 8. The summary reports the supplied finite k band and the RMS on both the full and every-other-node grids. It also reports the CAMB growth statistic, the signed top-hat covariance of total matter and Newtonian CDM velocity divided by the RMS.

For standalone scalar CMB, matter power, 21 cm, and source windows, `--scalar-initial MODE` selects `adiabatic`, `cdm`, `baryon`, `neutrino-density`, or `neutrino-velocity`.

Use`--initial-vector A,C,B,D,V` to combine these basis amplitudes coherently before squaring the transfer. Following CAMB's sign convention, the vector `-1,0,0,0,0` reproduces the named adiabatic mode.

Use `--nonlinear-ratio PATH` with `--c-scalar` or `--matter-power` to apply an external nonlinear amplitude grid. The file starts with `nz nk`, then `nk` increasing wavenumbers in h/Mpc, followed by `nz` rows of increasing redshift and `nk` values of the square root of the nonlinear-to-linear power ratio. Queries outside the axes use the nearest edge.

Use `--w0` and `--wa` with `--c-scalar` to set the CPL equation of state.

Use `--reionization-exp` with the C solver or `--history-only` to select the CAMB exponential ionization history for the requested `--tau`. The history, scalar perturbations and optional Halofit calculation use the supplied parameters. The command reports both values in its JSON summary.

```powershell
.\bin\flow.exe cmb --c-scalar --run baseline-modes --history instant --factor 1 --window 0.75 --k-min 0.001 --k-max 0.002 --k-nodes 5 --lmax 4 --lens-lmax 10 --points
```

The default C command stores the spectra for the selected run.

```powershell
.\bin\flow.exe cmb --run baseline-modes --history instant --factor 1 --window 0.75 --spectra-only
```

On Linux, use `./bin/flow` with the same arguments. `--run NAME` selects the completed checkpoint run containing the mode tasks. The history, factor, and window select the primordial spectrum to project. Pass `--refinement-run NAME` for any verified refinements required by the existing reconstruction checks. With a custom build directory, pass `--planck-data PATH` pointing to its `planck_data/` folder.

Replace `--spectra-only` with `--planck-low` to score Commander TT and SimAll EE over multipoles 2–29 with the in-tree C code. The evaluator reads the official PR3 products directly and uses a shared absolute calibration of 1 unless `--a-planck` is supplied. The stored likelihood labels this low-multipole scope. The tests reproduce both released check vectors. [Planck PR3 likelihoods](https://doi.org/10.1051/0004-6361/201936386)

Use `--planck-lensing` to score the baseline PR3 lensing reconstruction in C. It uses CMB and lensing spectra through multipole 2500. The score can be stored on its own or combined with `--planck-low` using the same `--a-planck` calibration.

Use `--planck-plik` for the baseline high-multipole TTTEEE likelihood in C, or `--planck-pr3` to combine Plik, Commander, SimAll, and lensing. The defaults for Plik's 47 nuisance parameters come from its released check vector. Use `--nuisance FILE` for a JSON object of overrides and `--a-planck A` to set the shared absolute calibration.

For a fixed power-law primordial spectrum, add a likelihood selector such as `--planck-low` to `flow cmb --c-scalar --power-law`. The command emits the likelihood as a JSON line on stdout. Add `--points` to emit the spectra used for scoring.

The native Planck module tests cover all ten likelihood products in the PR3 baseline archive. They use the distributed likelihood check vectors or, for the two lensing products, independently computed scores on the distributed fiducial spectra.

The default comparison uses a fixed flat background, CAMB recombination and reionization, and linear matter evolution for lensing. Both solutions share the cosmological inputs and fixed nuisance parameters. The nuisance defaults come from the release's check vectors, with the Plik absolute calibration shared across components. Use `flow cmb --help` for cosmology overrides, `--accuracy`, and the optional `--nuisance` JSON file. The resulting scores compare the supplied predictions at fixed settings.

The command stores both solutions' raw `C_ell` in `cmb_spectra`, with TT, EE, BB, and TE in µK² and lensing potential power dimensionless. `cmb_predictions` records the source run, verified primordial record, solver settings and library hashes, and the Planck inputs and scores when used. The two tables are added transactionally to the selected SQLite database after the first successful prediction. Exact repeats reuse the stored result. Add `--points` to print the spectra as JSON lines.

[CAMB initial power and units](https://camb.readthedocs.io/en/stable/results.html) · [Planck PR3 likelihoods](https://doi.org/10.1051/0004-6361/201936386)

## Repository layout and schema

```text
Flow/
    README.md                 # build, scientific status, prioritized roadmap
    CMakeLists.txt
    build.ps1
    .skills/                  # exact user-provided review instructions
    .tools/                   # auxiliary tools (ClangFormat + Planck archives + CAMB 1.6.6)
    source/                   # active C implementation
        constants.c           # physical inputs, registry axes, numerical policies
    include/                  # maintained public and internal C headers
        constants.h           # units, meaning, constraints, policy rationale
        equations.h           # equation interface, physical domain, conventions
    obj/                      # generated objects, headers, CMake files
        planck_data/          # downloaded/working observation cache
    bin/                      # installed executable pair
    database/
        flow.sqlite3           # operator-owned research data (not shipped)
        schema.sql            # Production bootstrap (DDL + seeds + CAMB + spectra)
    cmake/                    # build, SQL embedding, identities and test runners
    tests/                    # standalone C fixtures
```

```powershell
$executable = '.\bin\flow.exe'
$db = '.\database\flow.sqlite3'
& $executable run --db $db --run baseline --until-complete
& $executable checkpoint-production --db $db --run baseline-modes --family modes --status
```

## Scientific sequence

1. Complete the fresh baseline and check Friedmann residuals, Wronskian conservation, freeze-out, and convergence between the two precision settings.
2. Verify convergence between the registered precision settings and check sensitivity to CAMB accuracy, background parameters, and nuisance settings.
3. Use `flow cmb --run <name>-modes` to propagate the matched primordial results to observable spectra. Add `--planck-low` for Commander TT and SimAll EE scoring. The C late-background and thermodynamics commands can be evaluated separately.

Use the C and experimental review procedures in `.skills/`. Keep scientific policies in `constants.c` with units and domain in `constants.h`, and document
equations and conventions beside the implementation.
