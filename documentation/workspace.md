# Local files and cleanup

Run commands from the repository root in PowerShell 7. Start with [validation](validation.md) for the numerical results and reproduction commands. All fixed test inputs live in `tests/reference/` under version control.

## What to keep

| Path | Contents | When to clean up |
| --- | --- | --- |
| `obj/camb-master/`, `obj/exports/` | Current CAMB source, reference DLL and exports | Replaced on every reference refresh. Keep personal files elsewhere. |
| `obj/results/` | Flow comparison reports and spectra | Keep the runs needed to reproduce a result. A refresh leaves them in place. |
| `obj/planck_data/` | Extracted Planck PR3 data | Keep for likelihood work. The build script can extract it again from the verified archive in `.tools/`. |
| `obj/build/`, `obj/native/` | CMake build trees | Rebuild after a clean checkout, toolchain change or move. CMake records absolute paths. |
| `obj/scratch/` | Local probes' binaries, temporary source caches, logs and test builds | Disposable after jobs finish and any relevant results have been saved. |
| `bin/`, `documentation/html/` | Installed executable and generated manual | Regenerate with the [build commands](building.md). |

Keep your own INI, JSON Lines and input tables separately. Check for running jobs and unrecognized files before removing a directory.

## Move the validation workspace

Run `.\tests\scripts\CambWorkspace.ps1` to print the current path. Its default is `obj/`. The comparison scripts create their output directories on first use.

1. Finish active jobs. Move `obj/` as a unit or move its three portable directories together under a new root. Leave build trees behind when moving only the validation data.
2. Point the comparison scripts and reference refresh to its new location. Substitute the actual directory in the first command.
3. Run the second command to verify the path.

```powershell
.\tests\scripts\CambWorkspace.ps1 -Use 'D:\Flow data\obj'
.\tests\scripts\CambWorkspace.ps1
```

The first command records an existing directory in the ignored file `.tools/obj.path`. It never moves, deletes or executes the contents. Repeat it after another move. For a single comparison, `-Output` on either test script overrides the saved location. If the recorded directory is unavailable, the scripts report it.

## Resume work

The paths below use the default `obj/` root. Substitute the path printed by `tests/scripts/CambWorkspace.ps1` for validation inputs and results. Native CMake build trees and the default Planck data path remain local to the checkout.

- `obj/results/` contains comparison metadata, spectra and reports. Keep the reports and inputs needed to reproduce a result. Historical configuration records may contain the original absolute paths.
- Use [the reference build](building.md#refresh-the-camb-reference) to regenerate CAMB and its exports. In `tests/scripts/CambReferenceEnter.ps1`, edit `$keepTypes`, `$removeFolders` and `$removeFiles` to change the source filter. Folder names remove entire subtrees at any depth. File names override retained extensions. Matching is case-insensitive. Python sources are kept for inspection.
- `tests/scripts/CambReferenceExport.ps1` lists the fixed input tables and generated controls. Both live alongside the INI profiles in `tests/reference/`. The raw transfer arrays and supporting files in `obj/exports/` are for investigation.

A fresh build and the standard tests do not require any local validation workspace. Keep enduring results and limitations in the tracked [validation guide](validation.md).

Build trees, log files, transient binaries and source caches are deliberately separate. Recheck the working tree, active solver processes and current test status before resuming.
