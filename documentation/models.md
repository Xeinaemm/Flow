# Cosmological models

The [CMB calculation](cmb.md) accepts these model parameters. The flat reference model has H₀ = 67.4 km s⁻¹ Mpc⁻¹, Ω_b h² = 0.0224, Ω_c h² = 0.12, τ = 0.054, Σmν = 0.06 eV, N_eff = 3.046, Y_He = 0.245 and T_CMB = 2.7255 K. The scalar amplitude is 2.1 × 10⁻⁹ at 0.05 Mpc⁻¹ with n_s = 0.965.

## Dark energy

The default is a cosmological constant. For a varying equation of state, `--w0` and `--wa` set w(a) = w₀ + wₐ(1 − a). Alternatively, `--w-table FILE` takes strictly increasing positive scale factors and w(a) in two whitespace-separated columns, ending at a = 1. Flow fits a cubic spline in log a, integrates it to obtain the density and holds w fixed before the first row.

`--dark-energy auto` selects a fluid when CAMB's fluid equations permit it. A crossing of w = −1 selects the parameterized post-Friedmann (PPF) equations. To force a closure, use `fluid` or `ppf`. The fluid rest-frame sound speed squared `--cs2-lam` defaults to 1 and can be zero. PPF requires 1. The axion effective fluid has its own scale-dependent sound speed and takes the critical redshift, energy fraction there, asymptotic w and initial angle in radians.

```powershell
.\bin\flow.exe cmb --history-only --w0 -0.8 --wa 0.15 --cs2-lam 0.08 --points
.\bin\flow.exe cmb --evolution-k 0.002 --evolution-eta "300,3000,9000,11750,12800" `
    --accuracy 2 --max-k-eta 3000 --w-table tests/reference/camb_dark_energy_crossing.dat
.\bin\flow.exe cmb --matter-power 0 --k-min 0.0003 --k-max 0.025 --k-nodes 9 `
    --dark-energy axion --axion-w-n 0.5 `
    --axion-zc 3000 --axion-fde-zc 0.05 --axion-theta-i 2.5
```

With `--evolution-k`, `--max-k-eta` reproduces the thermal grid prepared for a wider range of modes. The summary records the largest k used for thermal sampling in `thermal_k_max_mpc_inv`. Omit the option for an isolated mode. The six-model test in `tests/test_camb_dark_energy.c` uses CAMB's background-only starting phase of 3000. Using the full spectrum setting of 18000 here shifts the sampled visibility peak and changes the lensing source close to recombination.

## Early quintessence

`--dark-energy quintessence` evolves a canonical scalar field and its perturbation. The potential is V(φ) = m²f²[1 − cos(φ/f)]ⁿ + VΛ. The field, decay constant f and mass m use reduced Planck units. The initial field is f times the initial angle in radians, with zero initial velocity. The power n can be fractional and must be at least one.

Choose fixed `--quint-f` and `--quint-m` or specify both the redshift and fraction of the first peak. When fitting a peak, f and m are starting guesses. Flow iterates in their logarithms and then integrates the full history. The summary distinguishes the target from the peak on the final spline and gives the resolved f and m. CAMB and Flow use different fit algorithms. To compare the evolution directly, pass the same resolved parameters to both.

```powershell
.\bin\flow.exe cmb --history-only --points --dark-energy quintessence `
    --quint-n 2.5 --quint-f 0.08 --quint-m 2.5e-54 --quint-theta-i 2.8
.\bin\flow.exe cmb --dark-energy quintessence --quint-theta-i 2.8 `
    --quint-zc 3500 --quint-fde-zc 0.08 --accuracy 2 --max-k-eta 3000 `
    --evolution-k 0.002 --evolution-eta "300,3000,9000,11750,12800"
```

The defaults are n = 3, f = 0.05, m = 5 × 10⁻⁵⁴, θᵢ = 3.1 and `--quint-lambda 1` for the fraction of the nominal dark energy density in the constant term. The background starts at `--quint-astart 1e-7` with `--quint-tol 1e-6` for DVERK. The mesh begins with `--quint-npoints 5000` and adapts to the shortest detected half cycle using `--quint-min-steps 10`. History rows include φ and its conformal derivative. Evolution rows also give δφ and its derivative.

## Recombination and reionization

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

For perturbations, Flow samples the RECFAST electron and temperature splines on a logarithmic conformal-time grid set by the largest k. The scalar, tensor and vector equations share its scattering and sound-speed history. The photon transmission uses the reionized electron density. Baryon pressure uses the residual recombination fraction. The background and perturbations also share the massive-neutrino density and pressure table.

## Massive neutrinos

`--sum-mnu` sets the active mass sum in eV. The default `--nu-hierarchy degenerate` shares this sum equally among the `--massive-neutrinos` species, one by default. Choose `--nu-hierarchy normal` or `--nu-hierarchy inverted` without a species count for CAMB's hierarchy prescription. Near the minimum mass it uses one or two massive species respectively. Higher masses use a paired group and a separate third state. Each group has its own momentum evolution and transition to the fluid approximation. `--massive-nu-method integrate` retains the momentum calculation in the cold regime.

`--meff-sterile` adds a separate effective sterile mass in eV and requires `--neff` of at least 3.044. For example, the sterile reference uses the following parameters.

```powershell
.\bin\flow.exe cmb --history-only --nu-hierarchy normal --sum-mnu 0.12 `
  --meff-sterile 0.30 --neff 3.344
```
