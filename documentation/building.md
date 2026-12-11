# Building and testing Flow

Run commands from the repository root. Start with the [first calculation](../README.md) to check a new installation.

## Toolchain

Use x86-64 Windows or Linux, CMake 3.20 or newer, and a C23-capable GCC with `_Float128`, `quadmath.h` and static [libquadmath](https://gcc.gnu.org/onlinedocs/libquadmath/). Windows uses [MinGW-w64 UCRT64 GCC](https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-gcc) and Ninja. Linux uses GCC, C threads and Make.

The PowerShell build uses the first GCC on `PATH`. It can install missing Windows tools, acquire clang-format and download the [Planck PR3 baseline archive](https://irsa.ipac.caltech.edu/data/Planck/release_3/software/). It verifies the archive SHA-256, extracts data under `obj/planck_data/`, formats C sources and headers, builds the executable, installs it under `bin/` and runs CTest. Set `-Jobs` to bound build and test parallelism.

| Platform | Build and test | Check the installed executable |
| --- | --- | --- |
| Windows | `.\build.ps1 -Jobs 4` | `.\bin\flow.exe build-check` |
| Linux | `pwsh -NoProfile -File ./build.ps1 -Jobs 4` | `./bin/flow build-check` |

## Offline build

With CMake, GCC and Ninja on `PATH`, the following commands skip downloads and formatting. On Linux, substitute `-G "Unix Makefiles"` to use Make.

```sh
cmake -S . -B obj/native -G Ninja -DCMAKE_C_COMPILER=gcc -DCMAKE_BUILD_TYPE=Release
cmake --build obj/native --parallel 4
ctest --test-dir obj/native --parallel 4 --output-on-failure
cmake --install obj/native --prefix bin
```

CMake enables PR3 data tests when it finds `obj/planck_data/baseline/plc_3.0/`. To use another cache, configure with `-DPLANCK_DATA=/path/to/planck_data`. The remaining tests run offline. `build-check` reports the executable and source-manifest SHA-256 digests.

## Precision and reproducibility

Flow uses IEEE binary128 with a 113-bit significand. `build-check` reports `"arithmetic":"binary128"`, `"significand_bits":113` and `"report_digits":36`. Arguments, primordial tables and JSON numbers are parsed directly at working precision. The readers accept finite subnormal values and reject overflow or nonzero input that rounds to zero. Finite results are printed to 36 significant decimal digits with redundant trailing zeros omitted. Keep the JSONL text or use a decimal reader to retain all the reported digits. Many JSON readers convert numbers to binary64.

Constants derived from [SI definitions](https://www.bipm.org/en/measurement-units/si-defining-constants) and the [IAU parsec](https://arxiv.org/abs/1510.06262) include guard digits. Empirical fit parameters and archived CAMB and Planck inputs retain their published precision. The precision tests cover parsing, constants, elementary functions, tabulated power, angular integration and the CLI conversion of H₀ to H₀/c. Software binary128 on x86-64 makes dense projections expensive.

## Source and documentation

- [CAMB projection](../include/camb/camb_angular_transfer.h) maps perturbations to angular transfers. [Spectra](../include/camb/camb_spectra.h) integrates them over modes. The CMB layer combines the solver with the background and thermal history.
- Perturbations use CAMB's DVERK integration. HMcode uses [DOP853](../include/numerics/numerics_dop853.h) for formation histories. Planck uses [pairwise reduction](../include/numerics/numerics_reduction.h) for the Plik precision matrix and lensing response.
- Edit the guides and declarations in the source tree. With Doxygen installed, run `doxygen Doxyfile` and open `documentation/html/index.html`. The generated files stay local. Run `ctest --test-dir obj/native -R documentation --output-on-failure` to check the guides in an offline build.
