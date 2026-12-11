# Cosmology and numerical conventions

Use this guide to read the [CMB](cmb.md), [matter](matter.md) and [Planck](planck.md) outputs.

| Term | Meaning in Flow |
| --- | --- |
| a, z | Scale factor and redshift, related by a = 1/(1+z). Today a = 1. |
| H₀, h | Present expansion rate in km s⁻¹ Mpc⁻¹ and its value divided by 100 in those units. |
| Ωᵢ h² | Physical density parameter for species i. A positive Ωₖ describes an open universe and a negative value a closed one. |
| k, q | Comoving wavenumber in Mpc⁻¹ used for primordial power, and radial mode in Mpc⁻¹ used for projection. They coincide in flat space. |
| η, χ | Conformal time and radial coordinate. Flow reports conformal times in Mpc with c = 1. Curved radial functions use distance in units of the curvature radius. |
| τ | Optical depth to reionization when supplied as `--tau`. |
| BAO | Baryon acoustic oscillations. The sound horizon at baryon drag sets a standard ruler for distance measurements. |
| ℓ | Angular multipole. Larger multipoles probe smaller angular scales. |
| T, E, B, φ | Temperature, parity-even and parity-odd polarization, and the lensing potential. TT is an auto spectrum and TE is a cross spectrum. |
| Cℓ, Dℓ | Raw angular power and its scaled counterpart. Set L = ℓ(ℓ+1). Multiply Cℓ by L/(2π) for temperature or polarization, L²/(2π) for φφ and L√L/(2π) for φT or φE. |
| Limber approximation | At high ℓ, replaces a rapidly oscillating radial integral with a local evaluation of a sufficiently smooth source. |
| σ₈, fσ₈ | RMS matter fluctuation in spheres of radius 8 h⁻¹ Mpc and its growth-rate weighted counterpart. |
| JSON Lines | One JSON record per line. The `event` field identifies the row type. |
| Binary128 | The floating-point format used by Flow. [Precision and reporting](building.md) describes how to preserve its digits. |
