# Local files and cleanup

Run commands from the repository root in PowerShell 7. Start with [validation](validation.md) for the numerical results and reproduction commands. All fixed test inputs live in `tests/reference/` under version control.

## What to keep

| Path | Contents | When to clean up |
| --- | --- | --- |
| `obj/` | Portable validation workspace described below | Keep while investigating comparisons. Move it as a unit to save space. |
| `obj/planck_data/` | Extracted Planck PR3 data | Keep for likelihood work. The build script can extract it again from the verified archive in `.tools/`. |
| `obj/build/`, `obj/native/` | CMake build trees | Rebuild after a clean checkout, toolchain change or move. CMake records absolute paths. |
| `obj/scratch/` | Local probes' binaries, temporary source caches, logs and test builds | Disposable after jobs finish and any relevant results have been saved. |
| `bin/`, `documentation/html/` | Installed executable and generated manual | Regenerate with the [build commands](building.md). |

Keep your own INI, JSON Lines and input tables separately. Check for running jobs and unrecognized files before removing a directory.

## Move the validation workspace

Run `.\tests\CambWorkspace.ps1` to print the current path. Its default is `obj/`. The comparison scripts create their output directories on first use.

1. Finish active comparisons and move the whole validation directory to a location of your choice.
2. Point Flow's comparison scripts to its new location. Substitute the actual directory in the first command.
3. Run the second command to verify the path.

```powershell
.\tests\CambWorkspace.ps1 -Use 'D:\Flow data\obj'
.\tests\CambWorkspace.ps1
```

The first command records an existing directory in the ignored file `.tools/obj.path`. It never moves, deletes or executes the contents. Repeat it after another move. For a single comparison, `-Output` on either test script overrides the saved location. If the recorded directory is unavailable, the scripts report it.

## Resume work

Use relative paths inside this note so it travels with the directory.

- `obj/results/` contains comparison metadata, spectra and reports. Keep the reports and inputs needed to reproduce a result. Historical configuration records may contain the original absolute paths.
- `obj/camb166-reference/` and `obj/camb166-reference/camb-1.6.6-fortran/` can hold an independent CAMB installation and raw reference arrays for new checks. Flow and CTest use the checked-in fixtures and do not load this installation.
- `.tools/probes/` holds development C programs. Compile against a fresh build. Run probes from this directory. The curved probes take `FLOW_PROBE_CACHE` as an absolute directory for disposable source caches under the repository's `obj/scratch/`. Historical probes can target older interfaces. Do not copy stale binaries into a new build.
- `.tools/scripts/` can hold local export scripts. They use `obj/exports/` as their working directory. Inputs, binary64 transfer dumps and spectrum tables share each profile name. The checked-in test fixtures in the repository remain authoritative.

A fresh build and the standard tests do not require any local validation workspace. Keep enduring results and limitations in the tracked [validation guide](validation.md).

## Evidence

- `obj/results/postMead24-validation/` contains the flat Mead 2020 full-band comparison and PR3 replay. Inspect its build identity before attributing results to a revision.
- `obj/results/spin24cli-validation/` contains the open and closed tensor CLI comparisons.
- `obj/results/curved/` contains the short and wider scalar projection checks. For the raw spectra see the corresponding inputs in `obj/exports/`. The short remapping band can give negative BB in both solvers.
- Use `obj/results/spectra/` and `obj/results/matter/` for the standard comparison scripts. Keep a distinct subdirectory for each run that should survive a repeat. Treat old absolute paths in metadata as provenance.

Build trees, log files, transient binaries and source caches are deliberately separate. Recheck the working tree, active solver processes and current test status before resuming.
