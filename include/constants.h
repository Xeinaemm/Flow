#ifndef CONSTANTS_H
#define CONSTANTS_H

#include <helpers/real.h>
#include <stddef.h>
#include <stdint.h>

/* Certain calibrated tables and sampling rules in CAMB 1.6.6 use
 * binary32 data. Preserve those inputs exactly, then widen to real_t.
 * Transcendental functions and evolving variables use solver precision. */
#define CAMB_SAMPLE_C(value) ((real_t)value##f)

#define GAUSS_HALF_NODES 4 /* Positive nodes in symmetric 8-point rule. */

/* Fixed buffer sizes, limits, and compile-time table dimensions. */
#define SHA256_DIGEST_BYTES 32 /* SHA-256 binary digest length, bytes. */
#define SHA256_HEX_LENGTH 64 /* SHA-256 lowercase hexadecimal length. */
#define SHA256_HEX_BUFFER 65 /* SHA-256 hex buffer including NUL. */
#define SHA256_BLOCK_BYTES 64 /* SHA-256 compression block size, bytes. */
#define SHA256_TAIL_BUFFER 128 /* Padded SHA-256 final block buffer. */
#define SHA256_LENGTH_OFFSET 56 /* Block byte offset for length padding. */
#define SHA256_ROUND_COUNT 64 /* SHA-256 message schedule and round count. */
#define SHA256_STATE_WORDS 8 /* SHA-256 32-bit state words. */
#define PRIMORDIAL_LINE_CAPACITY 1024 /* Input line including newline and NUL. */
#define CLI_FILE_READ_MAX 65536L /* Maximum small file payload read by CLI. */
#define WIN32_WIDE_PATH_MAX 32768 /* Extended Win32 wide path buffer. */

/* Background, perturbation, and solver dimensions. */
#define DOP853_INTERPOLATION_TERMS 7 /* Alternating dense polynomial terms. */
#define DOP853_STAGE_COUNT 16 /* Total DOP853 Runge-Kutta stage count. */
#define DOP853_UPDATE_STAGES 12 /* Primary 8th-order step stages. */
#define DOP853_ERR_STAGES 13 /* Embedded error-estimator stage count. */
#define DOP853_DENSE_STAGES 4 /* Dense interpolation polynomial degree terms. */

/* Transfer, CMB, Planck, and spectrum limits. */
#define CAMB_FIRST_CLOSED_MODE 3 /* Lowest physical scalar or tensor eigenmode. */
#define ANGULAR_GRID_MAX_ELL 8000 /* Last multipole of CAMB's high-L template. */
#define ANGULAR_GRID_MAX_NODES 20000 /* Maximum k-nodes per angular call. */
#define CMB_SPECTRUM_CHANNELS 5 /* TT, EE, BB, TE, phi-phi Cl channels. */
#define CMB_HIGH_MIN_ELL 2508 /* Planck PR3 high-ell minimum supported lmax. */
#define CMB_HIGH_MAX_ELL ANGULAR_GRID_MAX_ELL /* Upper bound for CMB spectra. */
#define CMB_LENS_ELL_PADDING 20 /* Extra lensing ell margin above lmax. */
#define LATE_BG_MAX_NODES 20001 /* Maximum late-time grid sample count. */
#define PLANCK_LOW_MAX_MULTIPOLE 29 /* Maximum low-ell likelihood multipole. */
#define PLANCK_PLIK_FIRST_ELL (PLANCK_LOW_MAX_MULTIPOLE + 1) /* First PR3 Plik and Plik-lite band. */
#define PLANCK_PLIK_BANDS 215 /* Number of PR3 temperature bandpowers. */
#define PLANCK_FITS_BLOCK_BYTES 2880 /* Standard FITS 2880-byte record. */
#define PLANCK_FITS_CARD_BYTES 80 /* Standard FITS 80-byte header card. */
#define PLANCK_FITS_MAX_HEADER_BLOCKS 16 /* Maximum FITS header blocks read. */
#define PLANCK_FITS_BINARY64_BITPIX (-64) /* IEEE binary64 FITS BITPIX tag. */
#define PLANCK_LOW_MULTIPOLE_COUNT (PLANCK_LOW_MAX_MULTIPOLE - 1) /* Number of multipoles 2..29. */
#define PLANCK_COMMANDER_BINS 1000 /* Commander spline bin count per row. */
#define PLANCK_COMMANDER_ROWS 249 /* Total rows in Commander FITS table. */
#define PLANCK_SIMALL_BINS 3000 /* SimAll EE histogram bin count per ell. */
#define PLANCK_SIMALL_BB_BINS 2000 /* SimAll BB histogram bin count per ell. */
#define PLANCK_BINARY64_BYTES 8u /* IEEE binary64 storage width, bytes. */

/* CAMB table sizes and compile-time counts. */
#define CAMB_21CM_RATE_TABLE_COUNT 27 /* Zygelman H-H rate table length. */
#define CAMB_21CM_ELEC_FIT_COEFFS 6 /* Furlanetto e-H polynomial coeffs. */
#define CAMB_21CM_SOURCE_COMPONENTS 13 /* 21cm transfer source terms. */
#define CAMB_21CM_LINE_WORK_BLOCKS 6 /* Work blocks for 21cm line integral. */
#define CAMB_HMCODE_COLLAPSE_COEFFS 4 /* Collapse fit polynomial length. */
#define CAMB_HMCODE_GROWTH_GRID_COUNT 256 /* HMcode growth lookup table len. */
#define CAMB_HMCODE_HALO_GRID_COUNT 256 /* HMcode halo mass table length. */
#define CAMB_HMCODE_SIGMA_GRID_COUNT 64 /* Logarithmic sigma(R) interpolation grid. */
#define CAMB_HMCODE_POWER_GRID_COUNT 512 /* Linear power bins in fill_plintab. */
#define CAMB_HMCODE_WIGGLE_GRID_COUNT 512 /* HMcode baryon wiggle table len. */
#define CAMB_NEUTRINO_OPT_TIERS 3 /* Optimized quadrature tiers (3,4,5). */
#define CAMB_NEUTRINO_OPT_MAX_POINTS 5 /* Max optimized neutrino points. */
#define CAMB_NEUTRINO_OPT_THRESHOLD 5 /* Max count using exact weights. */
#define CAMB_PHOTON_MULTIPOLE_COUNT 17 /* Scalar Boltzmann photon ell max. */
#define CAMB_ROMBERG_MAX 25 /* Maximum Romberg refinements. */
#define CAMB_ROMBERG_ORDER 5 /* Maximum Neville extrapolation order. */
#define CAMB_ROMBERG_COLS 6 /* Neville extrapolation scratch len. */
#define CAMB_TENSOR_DEFAULT_MOMENTS 15 /* Default tensor neutrino moments. */
#define CAMB_NEUTRINO_MAX_BINS CAMB_NEUTRINO_OPT_MAX_POINTS
#define CAMB_RADIATION_LOW_MOMENTS 3 /* Monopole through quadrupole. */
#define CAMB_DEFAULT_MASSIVE_SPECIES 1 /* CAMB's default for positive mass sums. */
#define CAMB_ACTIVE_NEUTRINOS 3 /* Thermally populated standard species. */
#define CAMB_PAIRED_NEUTRINOS 2 /* First two masses share one momentum hierarchy. */
#define CAMB_MAX_TRANSFER_REDSHIFTS 256 /* CAMB 1.6.6 matter output epochs. */
#define CAMB_MAX_NU_STATES 3 /* Two active eigenstates and one sterile state. */
#define CAMB_MIN_BOOST 1
#define CAMB_MAX_BOOST CAMB_NEUTRINO_OPT_TIERS
#define CAMB_LARGE_SCALE_PHOTON_LMAX 8 /* Before reionization enhancement. */
#define CAMB_T_REION_FACTOR 4 /* Extra temperature moments for reionization. */
#define CAMB_E_REION_FACTOR 2 /* Extra polarization moments for reionization. */
#define CAMB_TRANSFER_MASSLESS_LMAX 45 /* High-precision transfer depth per boost. */
#define CAMB_TRANSFER_MASSIVE_LMAX 25 /* Depth per momentum bin and boost. */
#define CAMB_LENS_CONVOLUTION_MARGIN 100 /* Minimum input padding for remapping. */
#define CAMB_LENS_TEMPLATE_TAIL 750 /* Tail from the padded convolution boundary. */
#define CAMB_LENS_TEMPLATE_EXTENSION (CAMB_LENS_TEMPLATE_TAIL - CAMB_LENS_CONVOLUTION_MARGIN)
#define CAMB_VECTOR_DEFAULT_MOMENTS 15 /* Default vector neutrino moments. */
#define CAMB_BESSEL_LOW_ORDERS 7 /* Explicit series and finite trigonometric sums through l=6. */
#define CAMB_BESSEL_REGIONS 5 /* Piecewise uniform radial lookup table. */

#define CAMB_RECFAST_SAMPLES 10000 /* Unit redshift intervals from z=10000 to 0. */
#define CAMB_DVERK_STAGES 8
#define CAMB_DVERK_ORDER 6
#define CAMB_DVERK_WORK_ROWS (CAMB_DVERK_STAGES + 1)

typedef struct {
  uint32_t initial_hash[SHA256_STATE_WORDS];
  uint32_t round_constants[SHA256_ROUND_COUNT];
} sha256_t;

typedef struct {
  real_t alpha_m3_s; /* Helium recombination-fit normalization, m^3/s. */
  real_t alpha_power; /* Temperature exponent in the recombination fit. */
  real_t metastable_m_inv; /* Metastable transition wavenumber, m^-1. */
  real_t resonance_m_inv; /* Resonance-line wavenumber, m^-1. */
  real_t resonance_decay_s; /* Resonance spontaneous-decay rate, s^-1. */
  real_t hydrogen_cross_section_m2; /* H I continuum cross-section, m^2. */
  real_t continuum_scale; /* Empirical continuum-escape fit coefficient. */
  real_t continuum_power; /* Empirical continuum-escape fit exponent. */
} helium_lines_t;

typedef struct {
  helium_lines_t lines[2];
  real_t fit_temperatures_k[2]; /* Helium-fit temperature scales, K. */
  real_t two_photon_s; /* He I 2s->1s two-photon rate, s^-1. */
} helium_t;

typedef struct {
  real_t pi; /* Archimedes' constant. */
  real_t eight_pi; /* Circle ratio multiplied by 8 (8*pi). */
  real_t four_pi; /* Solid angle of a full sphere, steradians. */
  real_t two_pi; /* Circle circumference to radius ratio (2*pi). */
  real_t half_pi; /* Right angle in radians (pi/2). */
  real_t quarter_pi; /* Eighth-turn angle in radians (pi/4). */
  real_t eighth_pi; /* Sixteenth-turn angle in radians (pi/8). */
  real_t sqrt_pi; /* Numerical approximation to sqrt(pi). */
  real_t sqrt_two_pi; /* Numerical approximation to sqrt(2*pi). */
  real_t sqrt_half_pi; /* Numerical approximation to sqrt(pi/2). */
  real_t pi_squared; /* Numerical approximation to pi*pi. */
  real_t two_pi_squared; /* Numerical approximation to 2*pi*pi. */
  real_t twelve_pi_two_thirds; /* Numerical approximation to (12*pi)^(2/3). */
  real_t ln_two_pi; /* Natural logarithm ln(2*pi). */
  real_t ln_two; /* Natural logarithm ln(2). */
  real_t sqrt_two; /* Principal square root sqrt(2). */
  real_t sqrt_three; /* Principal square root sqrt(3). */
  real_t e; /* Euler's number exp(1). */
} math_t;

typedef struct {
  real_t completion_redshift;
  real_t smoothing_width;
  real_t power;
} camb_exp_reionization_t;

typedef struct {
  real_t redshift, width, start_redshift;
} camb_helium_reionization_t;

typedef enum {
  CAMB_LOOP_DENSITY,
  CAMB_LOOP_VELOCITY,
  CAMB_LOOP_CROSS,
  CAMB_LOOP_CHANNELS
} camb_loop_channel_t;

typedef struct {
  real_t g1_scale, g1_power, g1_correction, g1_correction_power;
  real_t g2_scale, g2_correction, g2_power;
  real_t redshift_scale, baryon_correction, baryon_power;
} hu_sugiyama_fits_t;

typedef struct {
  real_t quadratic, quartic, sextic;
} tophat_series_t;

typedef struct {
  real_t light_km_s; /* Speed of light c converted exactly to km/s. */
  real_t gravitation_si; /* Newtonian G, m^3 kg^-1 s^-2. */
  real_t boltzmann_j_k; /* Boltzmann constant k_B, J/K (exact SI value). */
  real_t planck_j_s; /* Planck constant h, J s (exact SI value). */
  real_t hbar_j_s; /* Reduced Planck constant h/(2*pi), J s. */
  real_t electronvolt_j; /* One electronvolt in joules (exact). */
  real_t proton_mass_kg; /* Proton rest mass, kg (CODATA 2022). */
  real_t thomson_area_m2; /* Thomson scattering cross-section, m^2. */
  real_t seconds_per_gyr; /* Seconds in one Julian gigayear (365.25 d/year). */
} late_background_t;

typedef struct {
  real_t electron_mass_kg; /* Electron rest mass, kg. */
  real_t hydrogen_atom_mass_kg; /* Mean atom including D/H = 2.527e-5. */
  real_t helium4_atom_mass_kg; /* Neutral helium-4 mass. */
  real_t rydberg_wavenumber_m_inv; /* Hydrogen Rydberg wavenumber, m^-1. */
  real_t lyman_alpha_wavenumber_m_inv; /* Lyman-alpha wavenumber, m^-1. */
  real_t hydrogen_ev; /* Ground-state ionization energy of H I, eV. */
  real_t helium_first_ev; /* First ionization energy of helium, eV. */
  real_t helium_second_ev; /* Second ionization energy of helium, eV. */
  real_t helium_mass_number; /* Reduced mass approximation in Saha equilibrium. */
  real_t helium_nuclear_charge; /* Electrons contributed by a fully ionized helium atom. */
  real_t saha_temperature_power; /* Temperature power of the translational partition factor. */
  real_t helium_first_saha_weight; /* Electron spin times the He II / He I statistical weight ratio. */
  real_t mass_ratio; /* CAMB 1.6.6 neutral atom masses for converting a mass fraction. */
} atomic_t;

typedef struct {
  real_t line_frequency_hz; /* Neutral-hydrogen hyperfine frequency, Hz. */
  real_t transition_rate_s_inv; /* Spontaneous 1->0 rate A_10, s^-1. */
  real_t line_temperature_k; /* h*nu_21/k_B, the transition temperature, K. */
} camb_21cm_t;

typedef struct {
  real_t alpha_m3_s; /* Case-B hydrogen rate normalization, m^3/s. */
  real_t alpha_b; /* Case-B fit power of normalized temperature t. */
  real_t alpha_c; /* Case-B fit denominator coefficient. */
  real_t alpha_d; /* Case-B fit power in the denominator. */
  real_t alpha_temperature_k; /* Reference temperature defining t, K. */
  real_t two_photon_s; /* H 2s->1s two-photon decay rate, s^-1. */
} hydrogen_rates_t;

typedef struct {
  real_t meters_per_km; /* Exact meters per kilometer (1000). */
  real_t microkelvin_per_kelvin; /* Microkelvins per kelvin (1e6). */
  real_t millikelvin_per_kelvin; /* Millikelvins per kelvin (1000). */
  real_t hubble_100_km_s_mpc; /* Little-h reference scale, 100 km/s/Mpc. */
  real_t critical_density_msun_per_mpc3_h2; /* 3 H100^2/(8piG) in Msun/Mpc^3*h^-2. */
  real_t cmb_temperature_kelvin; /* Present CMB monopole reference, K (COBE/FIRAS). */
  real_t boltzmann_gev_per_kelvin; /* k_B converted to GeV/K. */
  real_t hbar_c_gev_m; /* Reduced Planck constant times c, GeV m. */
  real_t megaparsec_km; /* One megaparsec expressed in kilometres. */
  real_t physical_pivot_mpc; /* Reference scalar pivot wavenumber, Mpc^-1. */
} units_t;

typedef struct {
  real_t neutrino_temp_ratio_4_11; /* (T_nu/T_gamma)^3 = 4/11 factor. */
  real_t neutrino_temp_ratio_cbrt; /* T_nu/T_gamma = (4/11)^(1/3). */
  real_t neutrino_temp_ratio_four_thirds; /* (T_nu/T_gamma)^4 = (4/11)^(4/3). */
  real_t photon_polarization_normalization; /* E-mode source factor 15/8. */
  real_t radial_quadrupole_limit; /* j_2(x)/x^2 as x approaches zero. */
  real_t photon_octupole_factor; /* Hierarchy coupling from ell=2 to ell=3. */
  real_t tight_e2_leading, tight_e2_mean_free_path2; /* Tight-coupling E2 coefficients. */
  real_t tight_e2_derivative, tight_e2_opacity, tight_e3_opacity; /* Derivative terms. */
  real_t standard_neutrino_neff; /* CAMB heating of three active species. */
  real_t neutrino_delta21_ev2; /* Solar mass-squared splitting in CAMB 1.6.6. */
  real_t neutrino_delta31_ev2; /* Absolute atmospheric mass-squared splitting. */
  real_t normal_min_sum_ev; /* Lower limit for CAMB's normal mass hierarchy. */
  real_t neutrino_number_integral_i2; /* 3 zeta(3) / 2. */
  real_t fermion_boson_stat_factor; /* Fermion vs boson factor 7/8. */
  real_t baryon_photon_sound_factor; /* 3/4 factor in baryon-photon R. */
  real_t helium_electron_nucleon_factor; /* 3/4 factor in (1 - 3/4 Y_He) n_e. */
  real_t blackbody_energy_temperature_power; /* Temperature power of blackbody energy density. */
  real_t monatomic_adiabatic_temperature_index; /* Gamma minus one for adiabatic compression. */
  real_t stefan_boltzmann_prefactor; /* Radiation prefactor pi^2 / 15. */

  real_t lyman_alpha_energy_fraction; /* 3/4 ground-to-2p energy fraction. */
  real_t hydrogen_two_to_ground_factor; /* 1/4 = (1 - 3/4) photoionization. */
  real_t photon_los_quadrupole_factor; /* 5/4 polarization projection in the scalar temperature source. */
  real_t photon_quadrupole_scalar_coupling; /* 8/15 shear coefficient. */
  real_t photon_quadrupole_e_coupling; /* 0.6 E-mode coupling factor. */
  real_t photon_quadrupole_pol_scale; /* 0.1 intensity quadrupole factor. */
  real_t photon_tight_coupling_leading; /* 32/45 leading viscosity factor. */
  real_t photon_tight_coupling_correction; /* 11/6 first-order slip. */
  real_t tensor_consistency_factor; /* Leading-order slow-roll relation r = -8 n_t. */
} cosmology_t;

typedef struct {
  real_t hubble; /* Present Hubble parameter H0, km/s/Mpc. */
  real_t omega_b; /* Physical baryon density omega_b = Omega_b h^2. */
  real_t omega_c; /* Physical cold dark matter density omega_c = Omega_c h^2. */
  real_t optical_depth; /* Thomson scattering optical depth tau. */
  real_t neutrino_mass; /* Total neutrino mass sum m_nu, eV. */
  real_t neutrino_number; /* Effective neutrino species N_eff. */
  real_t helium_y; /* Primordial helium mass fraction Y_p. */
  real_t temperature; /* Present CMB temperature T0, K. */
  real_t scalar_amplitude; /* Dimensionless primordial curvature power at the pivot. */
  real_t scalar_index; /* Primordial scalar spectral index n_s. */
  real_t pivot_mpc; /* Fiducial physical pivot wavenumber, Mpc^-1. */
  real_t recombination_scale_factor; /* Fiducial last-scattering scale 1/1091. */
} planck_data_t;

typedef struct {
  int extragalactic_pivot; /* Point sources, kinetic and thermal SZ, CIB. */
  int dust_tt_pivot; /* Galactic temperature template. */
  int dust_pol_pivot; /* Galactic TE and EE power laws. */
} planck_plik_data_t;

typedef struct {
  real_t nominal_hydrogen_fudge; /* Without the Gaussian escape correction. */
  real_t two_photon_s; /* RECFAST hydrogen 2s decay rate, s^-1. */
  real_t helium_ionization_m_inv; /* He I ground threshold. */
  real_t helium_second_m_inv; /* He II ground threshold. */
  real_t triplet_ionization_m_inv; /* He I triplet 2s threshold. */
  real_t integration_tolerance; /* DVERK mixed absolute/relative tolerance. */
  real_t compton_time_fraction; /* Tight thermal coupling threshold. */
  real_t fully_ionized_z; /* Both helium electrons free above this scaled z. */
  real_t singly_ionized_z; /* Helium first recombination complete. */
  real_t helium_saha_z; /* Begin He I equilibrium evolution. */
  real_t equilibrium_ion_fraction; /* Start evolving H and He below this. */
  real_t hydrogen_escape_fraction; /* H recombination uses the full escape rate. */
  real_t helium_freeze_fraction; /* Stop evolving trace He II. */
  real_t helium_escape_min, helium_escape_max; /* Use Sobolev escape in this range. */
  real_t hydrogen_singlet_limit, hydrogen_triplet_limit; /* Continuum thresholds. */
  real_t boltzmann_log_limit; /* Largest log population ratio. */
  real_t hydrogen_fudge; /* Standard RECFAST H fudge multiplier (1.125). */
  real_t log_temp_pivot_k; /* Pivot CMB temperature for RECFAST fit, K. */
  real_t bump_1_center; /* First Gaussian bump center in ln(T/T_pivot). */
  real_t bump_1_width; /* First Gaussian bump width. */
  real_t bump_1_amplitude; /* First Gaussian bump negative amplitude. */
  real_t bump_2_center; /* Second Gaussian bump center in ln(T/T_pivot). */
  real_t bump_2_width; /* Second Gaussian bump width. */
  real_t bump_2_amplitude; /* Second Gaussian bump positive amplitude. */
} camb_recfast_constants_t;

typedef struct {
  real_t hh_collision_kelvin[CAMB_21CM_RATE_TABLE_COUNT]; /* Gas T, K. */
  real_t hh_collision_rates_cm3_s[CAMB_21CM_RATE_TABLE_COUNT]; /* Rate. */
  real_t rate_cm3_to_m3; /* Exact conversion 1e-6 m^3/cm^3. */
  real_t eh_fit_coefficients[CAMB_21CM_ELEC_FIT_COEFFS]; /* Log polynomial. */
  real_t spin_exchange_prefactor; /* 3 / (32 * pi) spin temperature factor. */
  real_t lyman_alpha_coupling_prefactor; /* 1.125 Ly-alpha capture factor. */
  real_t spin_relaxation_factor; /* Spin population factor in the relaxation rate. */
  real_t line_polarization_scale; /* Line E-mode normalization relative to the CMB. */
  real_t scattering_quadrupole_projection; /* Radial prefactor of the flat quadrupole source. */
  real_t radiation_dipole_factor; /* 3/4 dipole projection factor. */
  real_t radiation_quadrupole_factor; /* 5/8 quadrupole projection factor. */
} camb_21cm_fits_t;

typedef struct {
  real_t gamma_0, gamma_n, gamma_c;
  real_t a_0, a_n, a_n2, a_n3, a_n4, a_c, a_w;
  real_t b_0, b_n, b_n2, b_c, b_w;
  real_t c_0, c_n, c_n2, c_c;
  real_t nu_0, nu_n;
  real_t alpha_0, alpha_n, alpha_n2, alpha_c;
  real_t beta_0, beta_n, beta_n2, beta_n3, beta_n4, beta_c;
  real_t beta_fnu_0, beta_fnu_n2;
  real_t bird_nu_boost_num;
  real_t bird_nu_boost_num_f;
  real_t bird_nu_boost_denom;
  real_t bird_nu_halo_scale;
  real_t k_corr_scale;
} camb_halofit_takahashi_fits_t;

typedef struct {
  real_t gamma_0, gamma_n, gamma_c;
  real_t gamma_2012_delta_0, gamma_2012_delta_n, gamma_2012_delta_c;
  real_t a_0, a_n, a_n2, a_n3, a_n4, a_c;
  real_t b_0, b_n, b_n2, b_c;
  real_t c_0, c_n, c_n2, c_c;
  real_t mu_0, mu_n;
  real_t nu_0, nu_n;
  real_t alpha_0, alpha_n, alpha_n2;
  real_t beta_0, beta_n, beta_n2, beta_fnu_0, beta_fnu_n2;
} camb_halofit_smith_fits_t;

typedef struct {
  real_t f1_a, f1_b;
  real_t f2_a, f2_b;
  real_t f3_a, f3_b;
  real_t log_base;
  real_t halo_exp_linear;
  real_t halo_exp_quad;
  camb_halofit_takahashi_fits_t takahashi;
  camb_halofit_smith_fits_t smith;
} camb_halofit_fits_t;

typedef struct {
  real_t threshold_density[CAMB_HMCODE_COLLAPSE_COEFFS];
  real_t threshold_growth[CAMB_HMCODE_COLLAPSE_COEFFS];
  real_t virial_density[CAMB_HMCODE_COLLAPSE_COEFFS];
  real_t virial_growth[CAMB_HMCODE_COLLAPSE_COEFFS];
  real_t collapse_prefactor;
  real_t collapse_nu_coeff;
  real_t eds_virial_pi_squared_factor; /* Einstein-de Sitter virial overdensity divided by pi squared. */
  real_t virial_nu_coeff;
  real_t st_normalization;
  real_t st_ellipsoidal_q;
  real_t st_exponent_p;
  real_t dolag_exponent;
  real_t dolag_concentration_a;
  real_t concentration_vanilla, concentration_2020;
  real_t initial_growth_deficit;
  real_t feedback_theta_ref;
  real_t feedback_star_0, feedback_star_theta, feedback_star_z0, feedback_star_ztheta;
  real_t feedback_mass_0, feedback_mass_theta, feedback_mass_z0, feedback_mass_ztheta;
  real_t feedback_halo_0, feedback_halo_theta, feedback_halo_z0, feedback_halo_ztheta;
  real_t feedback_2016_power;
  real_t damping_2015_frac, damping_2015_pow, damping_2015_alpha0, damping_2015_base;
  real_t damping_2016_frac, damping_2016_pow, damping_2016_alpha0, damping_2016_base;
  real_t damping_2020_frac, damping_2020_pow, damping_2020_alpha0, damping_2020_base;
  real_t damping_2020_k0, damping_2020_ks8, damping_2020_kexp;
  real_t damping_alpha_min, damping_alpha_max;
  real_t dewiggle_k_0, bloating_0, bloating_s8, damping_fb_k0, damping_fb_ks8;
  real_t eh_wiggle_scale, eh_t0_coeff, eh_t0_num0, eh_t0_num1, eh_t0_den;
  real_t eh_zeq_coeff, eh_zeq_log, eh_zeq_baryon, eh_zeq_pow;
  real_t eh_sup_0, eh_sup_wm0, eh_sup_1, eh_sup_wm1, eh_tcmb_ref;
  real_t eh_equality_redshift, eh_free_streaming, eh_free_streaming_nu;
  real_t eh_free_streaming_exponent, eh_growth_exponent;
  real_t rvir_sigma8_r_scale, rvir_displacement_r_scale, cold_halo_frac_r_scale;
} camb_hmcode_fits_t;

typedef struct {
  real_t optimized_q[CAMB_NEUTRINO_OPT_TIERS][CAMB_NEUTRINO_OPT_MAX_POINTS];
  real_t optimized_weight[CAMB_NEUTRINO_OPT_TIERS][CAMB_NEUTRINO_OPT_MAX_POINTS];
  real_t rel_w_base_coeff;
  real_t rel_p_log_coeff, rel_p_const_coeff, rel_p_lin_coeff;
  real_t rel_q_log_coeff, rel_q_const_coeff, rel_q_lin_coeff;
  real_t rel_w_log_coeff, rel_w_const_coeff, rel_w_lin_coeff;
  real_t nr_energy_coeff, nr_kinetic_coeff, nr_higher_coeff, nr_pressure_higher_coeff;
} camb_neutrino_fits_t;

typedef struct {
  real_t threshold_neutrino_fraction;
  real_t threshold_log10_omega_m;
  real_t virial_neutrino_fraction;
} hmcode_sigma8_mead_2016_fits_t;

typedef struct {
  real_t threshold_at_unit_sigma8;
  real_t threshold_log_sigma8_slope;
  real_t virial_at_unit_omega_m;
  real_t virial_omega_m_exponent;
  real_t concentration_amplitude;
  real_t bloating_intercept;
  real_t bloating_sigma8_slope;
  hmcode_sigma8_mead_2016_fits_t mead_2016;
} hmcode_sigma8_fits_t;

typedef struct {
  real_t constant, quadratic, quartic, log_quadratic, log_constant;
  real_t inverse_square, denominator;
  real_t series_scale, series_slope, series_curvature;
} camb_second_order_loop_coefficients_t;

typedef struct {
  real_t photon_lmax; /* Temperature and E hierarchy at high q. */
  real_t neutrino_lmax; /* Massless hierarchy at high q. */
  real_t massive_lmax; /* Massive hierarchy per momentum bin. */
  real_t heavy_mass_ratio; /* Mass/temperature threshold for deeper hierarchies. */
  real_t heavy_massless_lmax; /* Massless moments when a heavy species is present. */
  real_t heavy_massive_lmax; /* Massive moments when a heavy species is present. */
  real_t large_scale_q; /* Large-scale hierarchy boundary in inverse Mpc. */
  real_t photon_q_scale; /* Large-scale photon order per q, Mpc. */
  real_t neutrino_q_scale; /* Large-scale neutrino order per q, Mpc. */
  real_t large_scale_neutrino_lmax; /* Large-scale massless limit before the massive floor. */
  real_t minimum_lmax; /* Lowest open or flat hierarchy including octupole. */
  real_t minimum_switch_fraction; /* Coalesce switches within this fraction of min(eta,1/k). */
  real_t fluid_k_eta; /* Earliest k eta for massless fluid closure. */
  real_t fluid_ell_margin; /* Orders below the cutoff for the fluid switch. */
  real_t late_massive_lmax; /* Massive hierarchy after the nonrelativistic transition. */
  real_t transfer_photon_lmax; /* Transfer-only photon hierarchy per boost. */
  real_t transfer_polarization_lmax; /* Transfer-only E hierarchy per boost. */
  real_t transfer_acoustic_q_min, transfer_acoustic_q_max; /* BAO interval, inverse Mpc. */
  real_t transfer_acoustic_lmax; /* Minimum photon depth across BAO scales. */
  real_t matter_band_radiation_boost; /* Minimum photon depth and streaming time on explicit matter grids. */
  real_t transfer_moment_factor; /* Increase in high-k massive moments for accurate transfers. */
  real_t streaming_k_eta; /* Earliest scaled k eta for the radiation streaming approximation. */
  real_t photon_streaming_k; /* CMB photon streaming threshold in inverse Mpc. */
  real_t end_visibility_fraction; /* Fraction of last-scattering probability before truncation. */
  real_t matter_domination_ratio; /* Matter/radiation density ratio for the neutrino switch. */
  real_t massive_fluid_min_am; /* Minimum a m/T for the massive fluid approximation. */
  real_t massive_fluid_k_scale; /* Delay of the massive fluid switch per k, Mpc. */
  real_t massive_fluid_max_a; /* Skip a switch that would occur too near today. */
  real_t nonrelativistic_am; /* a m/T for restricting slow momentum hierarchies. */
  size_t initial_unresolved_limit; /* Resolve the last few bins at initialization. */
  real_t massive_resolution_am; /* a m/(q T) for resolving a momentum bin. */
  real_t massive_horizon_fraction; /* Fraction of q eta at the nonrelativistic transition. */
  real_t very_heavy_mass_ratio; /* Mass/temperature threshold for highly damped transfers. */
  real_t very_heavy_multiplier; /* Extra high-precision moments for very heavy species. */
  real_t tight_coupling_high_k_eta; /* Present-day k eta separating the release criteria. */
  real_t tight_coupling_high_k_factor; /* High-k mean free path factor in CAMB. */
  real_t mode_tolerance; /* CAMB base DVERK tolerance for time sources. */
  real_t tensor_intensity_lmax, tensor_polarization_lmax, tensor_neutrino_lmax;
  real_t tensor_massive_fraction; /* Resolve species turning nonrelativistic before this fraction of the boosted visibility peak. */
  real_t vector_intensity_lmax, vector_polarization_lmax, vector_neutrino_lmax;
  real_t vector_tolerance_factor; /* Relative to the base DVERK tolerance. */
} camb_hierarchy_t;

typedef struct {
  real_t small_argument[CAMB_BESSEL_LOW_ORDERS];
  real_t table_octupole_min, table_higher_min, table_tail_min;
  real_t negligible_argument, series_ratio;
  real_t turning_exponent, turning_lower, turning_upper;
  real_t gamma_one_third, gamma_two_thirds, turning_normalization;
  real_t turning_scale;
  real_t turning_correction[5][5];
  real_t debye_phase[2], debye_amplitude[2];
  real_t debye_phase_high[4], debye_amplitude_high[4];
} camb_bessel_t;

typedef struct {
  real_t rounding_tolerance; /* Fraction of one step allowed by TRanges. */
  real_t start_visibility_fraction; /* Cumulative visibility at the start of source sampling, before the boost. */
  real_t start_margin; /* Safety factor on the first source time. */
  real_t recombination_phase; /* Maximum phase spacing at recombination. */
  real_t curved_recombination_divisor; /* Extra time resolution for curved radial functions. */
  real_t closed_log_divisor; /* Refine coarse source sampling on the harmonic lattice. */
  real_t closed_exact_curvature; /* Sum every harmonic above this K in Mpc^-2. */
  real_t closed_exact_scale; /* Or below this ratio S_K(eta_0)/eta_0. */
  real_t closed_stride_margin; /* Offset before rounding a harmonic step down. */
  real_t recombination_steps; /* Minimum resolution relative to the start time. */
  real_t late_steps; /* Late source steps per conformal age. */
  real_t reionization_steps; /* Steps across the reionization window. */
  real_t minimum_phase; /* Minimum q eta_0 before boosting the accuracy. */
  real_t tensor_phase_floor; /* Default Max_eta_k_tensor shared with scalar evolution. */
  int default_tensor_lmax; /* Largest tensor order in the default mixed spectrum. */
  real_t tensor_min_phase, tensor_phase_per_ell; /* CAMB ini defaults. */
  real_t tensor_recombination_steps, tensor_late_steps; /* Boosted tensor time grid. */
  real_t tensor_source_divisor; /* Stop at k eta = boost * maximum_phase / divisor. */
  real_t vector_min_phase, vector_source_divisor;
  real_t vector_boost_limit, vector_phase_limit, vector_low_phase_factor;
  real_t spin_log_factor, spin_linear_factor, spin_acoustic_factor; /* Source spacing multipliers for tensors and vectors. */
  real_t scalar_phase_floor; /* Minimum k eta_0 per scalar multipole. */
  int scalar_floor_end; /* Above this order the scalar phase floor is constant. */
  real_t default_max_phase; /* CAMBparams default scalar k eta_0. */
  real_t maximum_phase; /* Upper bound on tabulated spherical Bessel arguments. */
  real_t no_reionization_log_factor; /* Relative spacing without the large-scale polarization feature. */
  real_t source_log_step; /* Low-q log step with accurate reionization and polarization. */
  real_t source_phase_step; /* Initial linear source spacing in q eta_start. */
  real_t source_acoustic_step; /* Spacing in q eta_start beyond the source break. */
  real_t source_break; /* Start of the acoustic source range in q eta_start. */
  real_t smooth_ell; /* CAMB l_smooth_sample for the small-scale source tail. */
  real_t smooth_density; /* Source tail steps per fractional change in q before boosting. */
  real_t integration_log_steps; /* Logarithmic integration intervals per e-fold. */
  real_t integration_linear_steps; /* Initial linear intervals in q, including the logarithmic region. */
  real_t integration_phase_step; /* Initial linear spacing in q eta_0. */
  real_t integration_acoustic_step; /* Acoustic integration spacing in q eta_0. */
  real_t integration_phase_floor; /* Minimum phase at which to begin the integration tail. */
  real_t integration_tail_step; /* Coarse integration spacing at high q, Mpc^-1. */
  real_t bessel_boundary[CAMB_BESSEL_REGIONS-1]; /* Phase transitions between Bessel regions. */
  real_t bessel_spacing[CAMB_BESSEL_REGIONS]; /* Nominal phase increments before accuracy boosts. */
  real_t bessel_relative_cutoff; /* Fractional width below the Bessel turning point. */
  real_t bessel_absolute_cutoff; /* Minimum width below the Bessel turning point. */
  real_t bessel_phase_margin; /* Projection order margin in units of pi. */
  real_t bessel_low_phase; /* Threshold for the low-q order floor. */
  real_t bessel_low_order; /* Minimum multipole ceiling at low q. */
  real_t projection_minimum_phase; /* Exclude source samples at the observer. */
  real_t ell_reionization_step; /* Multipole increment after the reionization band. */
  real_t ell_low_step; /* Multipole increment below the first acoustic peak. */
  real_t ell_peak_step; /* Intermediate increment near the first peak. */
  real_t ell_untemplated_step; /* Acoustic increment for direct Cl interpolation. */
  int ell_log_begin; /* Switch to geometric step growth above this multipole. */
  int ell_log_min_step; /* Smallest initial step in the damped tail. */
  real_t ell_log_step; /* First tail step at unit sampling boost. */
  real_t ell_log_growth; /* Growth between successive tail steps. */
  real_t source_high_ell_factor; /* Extend the fine k mesh for polarization. */
  real_t ell_acoustic_step; /* Acoustic increment with template interpolation. */
  real_t full_ell_boost; /* Sample every multipole above this lSampleBoost. */
  real_t phase_per_ell; /* Small-scale support in k eta_0 per input multipole. */
  int lens_margin; /* Default CAMB margin above requested lensed multipoles. */
  int lens_dense_end; /* Last consecutive order of lens correlation sums. */
  int lens_refine_above; /* Refine angular steps above this input multipole. */
  real_t lens_refinement; /* High-multipole angular refinement. */
  real_t lens_samples_per_ell; /* Angular intervals per input multipole before boosting. */
  real_t lens_range_divisor; /* Fractional angular coverage denominator for approximate BB. */
  real_t lens_stride; /* Approximate high-ell step in the angular correlation sum. */
  real_t lens_taper_radians; /* Width of the Gaussian angular taper in radians. */
  int lens_taper_widths; /* Start the angular taper this many widths before the boundary. */
  int lens_sanity_ell; /* Order at which to check the deflection amplitude. */
  real_t lens_sanity_amplitude; /* CAMB limit on low-order deflection power. */
  real_t transfer_first_k; /* First optimized matter transfer wavenumber in Mpc^-1. */
  real_t transfer_superhorizon_end; /* End of the coarsest log range in k eta_start. */
  real_t transfer_linear_start; /* Start of uniform acoustic spacing in k eta_start. */
  real_t transfer_linear_end; /* End of uniform acoustic spacing in k eta_start. */
  real_t transfer_oscillation_end; /* Start of the high-k tail in k eta_start. */
  real_t transfer_superhorizon_density; /* Logarithmic samples per e-fold at superhorizon scales. */
  real_t transfer_horizon_density; /* Logarithmic samples per e-fold around horizon entry. */
  real_t transfer_linear_density; /* Uniform samples per Mpc^-1 through early acoustic oscillations. */
  real_t transfer_linear_refinement; /* Acoustic sampling multiplier in InitTransfer. */
  real_t transfer_oscillation_density; /* Logarithmic samples per e-fold near the last oscillations. */
  real_t transfer_merge_gap; /* Minimum distance from the last CMB source wavenumber, Mpc^-1. */
  real_t negligible_growth; /* Omit the nonlinear Weyl rescaling below this amplitude change. */
} camb_sampling_policy_t;

typedef struct {
  unsigned max_workers; /* Upper bound on concurrent solver threads. */
  int preview_lmax; /* Multipole limit for the short diagnostic calculation. */
  unsigned preview_k_nodes, curved_k_nodes;
  real_t preview_k_min, preview_k_max; /* Diagnostic wavenumber range, Mpc^-1. */
  real_t k_min_mpc_inv; /* Low-frequency endpoint of the dense power-law grid. */
  real_t k_max_mpc_inv; /* High-frequency endpoint, k eta_0 close to 18000. */
  unsigned k_nodes; /* Quadrature nodes for dense angular predictions. */
  unsigned lens_lmax; /* Minimum input multipole for dense lens remapping. */
  real_t limber_ell_scale; /* CAMB CMB-only projection threshold at unit accuracy. */
  real_t bessel_phase_per_ell; /* Maximum direct k eta_0 per multipole and boost. */
  real_t bessel_phase_floor_ell; /* Multipole floor for the phase cutoff. */
  real_t bessel_time_window; /* Maximum k (eta_0 - eta) per multipole and boost. */
  real_t linear_end_factor; /* Acoustic phase cap in units of input lmax. */
  real_t acoustic_log_weight; /* Additional samples per log k in phase units. */
  real_t acoustic_transition_power; /* Smoothness of the short-wavelength turnover. */
  unsigned acoustic_bisections; /* Iteration cap when inverting the grid coordinate. */
  real_t max_template_deflection; /* CAMB rejection limit for the extrapolated deflection power. */
  real_t mode_tolerance_eps; /* Roundoff allowance for integer closed modes. */
  real_t covariance_tolerance_eps; /* Rounding in products of primordial transfers. */
} cmb_projection_policy_t;

typedef struct {
  real_t n, f, m; /* Potential exponent, decay constant and mass in reduced Planck units. */
  real_t angle, lambda_fraction; /* Initial phi/f and constant fraction of present dark energy. */
  real_t redshift, fraction; /* Peak redshift and fraction. Both zero select fixed f,m. */
  real_t initial_a, tolerance; /* Start of the field solve and DVERK tolerance. */
  size_t points, steps_per_oscillation;
} camb_quintessence_options_t;

typedef struct {
  real_t handoff_temperature_k; /* H temperature at handoff to late evolution, K. */
  real_t max_initial_temperature_k; /* Maximum valid starting temperature, K. */
  real_t helium_handoff_temperature_k; /* He evolution handoff temperature, K. */
  real_t max_he_neutral; /* Maximum neutral-helium fraction at handoff. */
  real_t max_h_neutral; /* Maximum neutral-hydrogen fraction at handoff. */
  real_t max_heiii_charge; /* Maximum He III charge-state fraction at handoff. */
  real_t freeze_helium_charge; /* He charge fraction below which evolution freezes. */
  real_t default_rtol; /* Default relative tolerance for recombination integration. */
  real_t min_rtol; /* Smallest permitted relative integration tolerance. */
  real_t max_rtol; /* Largest permitted relative integration tolerance. */
  real_t max_log_step; /* Maximum step in the logarithmic integration coordinate. */
  size_t max_step_attempts; /* Maximum attempted adaptive integration steps. */
  real_t sdirk_gamma; /* L-stable SDIRK parameter 1 - 1/sqrt(2). */
  real_t step_safety; /* Adaptive step safety factor (0.9). */
  real_t step_min_scale; /* Minimum adaptive step shrink ratio (0.2). */
  real_t step_max_scale; /* Maximum adaptive step growth ratio (2.0). */
  real_t jacobian_tolerance_eps; /* Root-solve eps multiplier (64). */
  size_t newton_max_iterations; /* Maximum SDIRK stage Newton steps. */
} recombination_t;

typedef struct {
  size_t distance_intervals; /* Samples used in the distance integral. */
  size_t root_iterations; /* Maximum iterations in nonlinear-scale root solves. */
  size_t variance_samples; /* Samples for the smoothed variance integral. */
  real_t distance_relative_tolerance; /* Relative convergence target for distance integration. */
  real_t gaussian_exponent_cutoff; /* Positive exponent magnitude cutoff for Gaussian underflow. */
  real_t log_radius_min; /* Lower bound of the logarithmic smoothing-radius search. */
  real_t log_radius_max; /* Upper bound of the logarithmic smoothing-radius search. */
  real_t variance_tolerance; /* Relative tolerance for the variance integral. */
  real_t log_radius_boundary_margin; /* Safety margin from search-radius boundaries. */
  real_t omega_m_transition; /* Matter-density threshold for approximation switching. */
  real_t linear_k_transition; /* Wavenumber threshold for linear-regime switching, h/Mpc. */
} halofit_t;

typedef struct {
  size_t maximum_points; /* Includes the transition to the linear mesh. */
  size_t peak_margin; /* Extra knots after the peak in a trial run. */
  size_t fit_iterations; /* Maximum log-parameter updates. */
  real_t fit_tolerance; /* Relative target residual in z_c and f_de(z_c). */
  real_t trust_radius; /* Largest trial step in either log parameter. */
  real_t today_margin; /* Short interval evaluated at the final knot. */
} quintessence_t;

typedef struct {
  size_t max_rk4_steps; /* Maximum requested RK4 integration steps. */
  size_t max_angular_steps; /* Maximum angular-integration/recurrence steps. */
  size_t default_angular_step_factor; /* Factor used to estimate default angular steps. */
  size_t default_angular_step_offset; /* Additive term in default angular-step estimate. */
  size_t min_angular_step_factor; /* Minimum angular resolution factor. */
  size_t max_bessel_ell; /* Maximum multipole supported by spherical-Bessel routines. */
  real_t bessel_evanescent_ratio; /* Safe x/ell for the absolute series bound. */
  real_t bessel_log_floor; /* Below log of half the smallest representable subnormal. */
  real_t bessel_tail_widths; /* Airy widths retained beyond the turning point. */
  size_t bessel_series_terms; /* Terms retained in the small-argument Bessel series. */
  size_t bessel_recurrence_fixed_margin; /* Fixed safety margin for Bessel recurrence start. */
  size_t bessel_recurrence_ell_margin_factor; /* Multiplicative ell-dependent recurrence margin. */
  real_t bias_grid_residual_relative_tolerance; /* Relative residual limit for bias-grid solves. */
  real_t curved_series_transition; /* Maximum phase for leading curved radial series. */
  real_t bessel_small_argument_threshold; /* x threshold for small-argument Bessel handling. */
  real_t bessel_recurrence_rescale_limit; /* Recurrence magnitude triggering rescaling. */
  real_t bessel_recurrence_rescale_factor; /* Factor applied when rescaling the recurrence. */
  real_t max_today_k_eta; /* Maximum accepted k*eta_0 for present-time approximations. */
  real_t neutrino_mass_series_transition; /* Dimensionless transition for neutrino-mass series. */
  real_t matter_window_series_transition; /* Transition for the matter-window series. */
  real_t lensing_series_transition; /* Transition for the lensing series approximation. */
  real_t bessel_series_transition; /* x threshold separating Bessel-series regimes. */
  real_t source_minimum_distance; /* Minimum distance retained in source calculations. */
  real_t projection_today_margin; /* Present-time margin used by projection cutoffs. */
  real_t tight_coupling_k_factor; /* k*eta factor in tight-coupling validity tests. */
  real_t tight_coupling_ratio_fast; /* Fast-mode tight-coupling ratio threshold. */
  real_t tight_coupling_ratio_slow; /* Slow-mode tight-coupling ratio threshold. */
  real_t tight_coupling_opacity_factor; /* Opacity multiplier in tight-coupling checks. */
  real_t tight_coupling_eta_factor; /* Conformal-time multiplier in tight-coupling checks. */
  real_t tight_coupling_release_k_factor; /* k/opacity factor for releasing tight coupling. */
  real_t rk4_step_fraction; /* Maximum RK4 step as a fraction of the local timescale. */
  real_t line_hierarchy_step_fraction; /* Step fraction for the line-of-sight hierarchy. */
  real_t dark_energy_ppf_threshold; /* Equation-of-state threshold for PPF activation. */
  real_t dark_energy_table_end_tolerance; /* CAMB tolerance on |a_last - 1|. */
  real_t axion_stiff_limit; /* Limiting w_n for unit effective sound speed. */
  real_t dark_energy_ppf_transition; /* PPF transition scale in its dimensionless variable. */
  real_t dark_energy_ppf_cutoff_squared; /* Squared PPF cutoff for the transition function. */
  real_t dark_energy_minimum_enthalpy; /* Minimum enthalpy retained in dark-energy evolution. */
  real_t reionization_start_xe; /* Ionized-fraction threshold for reionization handling. */
  real_t source_lensing_min_distance; /* Minimum lensing-source distance retained. */
  real_t source_lensing_earliest_a; /* Earliest scale factor included in source lensing. */
  real_t hmcode_growth_initial_a; /* Initial scale factor for HMcode growth. */
  real_t hmcode_growth_tolerance; /* Relative error for growth and its integral. */
  real_t hmcode_growth_max_log_step; /* Max log(a) step in HMcode growth. */
  size_t hmcode_nfw_terms; /* Chebyshev/series terms for NFW transform. */
  real_t hmcode_nfw_tail_start; /* Large-c u cutoff in NFW transform. */
  real_t hmcode_nfw_max_log_step; /* Max NFW quadrature log step. */
  real_t hmcode_nfw_small_mass_u; /* Small-u Taylor cutoff in NFW transform. */
  real_t hmcode_min_concentration; /* Lower halo concentration clamp. */
  real_t hmcode_min_damping; /* Minimum HMcode 2-halo damping factor. */
  real_t hmcode_max_damping; /* Maximum HMcode 2-halo damping factor. */
  real_t hmcode_tophat_tolerance; /* Adaptive displacement grid rel tol. */
  size_t hmcode_tophat_initial_cells; /* Initial cells in displacement integral. */
  size_t hmcode_tophat_max_cells; /* Maximum cells in displacement integral. */
  size_t hmcode_growth_panels; /* Simpson panels for Dolag growth integral. */
  real_t hmcode_min_halo_mass; /* Minimum HMcode halo mass, Msun/h. */
  real_t hmcode_max_halo_mass; /* Maximum HMcode halo mass, Msun/h. */
  real_t hmcode_sigma_radius_min; /* Radius range for sigma(R), Mpc/h. */
  real_t hmcode_sigma_radius_max;
  real_t hmcode_wiggle_margin; /* Edge exclusion in Gaussian widths. */
  real_t hmcode_power_k_min; /* Linear power interpolation limits, h/Mpc. */
  real_t hmcode_power_k_max;
  real_t hmcode_wiggle_k_min; /* Minimum k for HMcode wiggle filter, h/Mpc. */
  real_t hmcode_wiggle_k_max; /* Maximum k for HMcode wiggle filter, h/Mpc. */
  real_t hmcode_wiggle_width; /* Log Gaussian width for HMcode wiggle filter. */
  real_t second_order_min_epsilon; /* Smallest split interval around r = 1. */
  real_t second_order_singularity_tol; /* Pole proximity guard in 2nd-order. */
  real_t second_order_angular_tol; /* Romberg tolerance for angular integral. */
  real_t second_order_angular_norm; /* Angular integral normalization (98). */
  real_t second_order_series_limit; /* Low-r split for 2nd-order radial int. */
  real_t second_order_rel_tol; /* Relative radial Romberg tolerance (1e-5). */
  unsigned second_order_mid_romberg_steps; /* Mid-region Romberg limit (20). */
  real_t second_order_low_k_cutoff; /* Low-k bypass threshold (1e-3 h/Mpc). */
  real_t second_order_k_window_factor; /* Upper k integration ratio (300). */
  real_t second_order_max_epsilon; /* Maximum pole padding epsilon (0.5). */
} camb_numerical_policy_t;

typedef struct {
  real_t fermi_dirac_integral; /* Integral of x^3/(exp(x)+1) over x>=0. */
  real_t zeta3; /* Riemann zeta(3). */
  real_t zeta5; /* Riemann zeta(5). */
  real_t zeta7; /* Riemann zeta(7). */
  int mass_bisection_iterations; /* Iterations for CAMB mass-density inversion. */
  real_t density_cutoff; /* Resolve input omega_nu h^2 above this floor. */
  real_t mass_fraction_tolerance; /* Allowed error in the sum of input fractions. */
  real_t species_rounding; /* Offset before truncating a fractional species count. */
  real_t minimum_massive_density_ratio; /* Resolve mass above the radiation floor. */
  real_t hierarchy_margin_ev; /* CAMB tolerance at the hierarchy minimum. */
  real_t minimum_mass_ratio; /* Retain a light state alongside heavier states. */
  real_t minimum_sterile_neff; /* Minimum relativistic weight of a sterile state. */
  size_t thermal_node_count; /* Number of nodes in the thermal background table. */
  size_t momentum_step_count; /* Number of steps in the momentum integration grid. */
  real_t momentum_grid_step; /* Momentum-grid spacing in the dimensionless variable. */
  real_t thermal_grid_min; /* First mass/temperature ratio in the table. */
  real_t thermal_grid_step; /* Spacing in the mass/temperature ratio table. */
  real_t relativistic_series_limit; /* m/T boundary below which the relativistic series is used. */
  real_t nonrelativistic_series_limit; /* m/T boundary above which the nonrelativistic series is used. */
} camb_neutrino_t;

typedef struct {
  size_t standard_node_count; /* Nodes in the standard CMB history grid. */
  size_t thermal_reference_count; /* CAMB reference size of the log-eta grid. */
  real_t thermal_reference_today; /* Nominal conformal age used to scale the grid (Mpc). */
  real_t thermal_reference_start; /* Reference initial conformal age (Mpc). */
  real_t thermal_start_margin; /* Ratio of first thermal time to initial evolution time. */
  real_t initial_k_eta; /* Start scalar evolution this far outside the horizon. */
  real_t initial_eta_limit; /* Radiation-era start time upper bound (Mpc). */
  real_t initial_mass_temperature; /* Initial upper limit on neutrino m/T. */
  size_t event_bisections; /* Resolve a visibility or tight-coupling event inside one interval. */
  size_t reionization_iterations; /* Maximum reionization optical-depth iterations. */
  size_t early_prefix_count; /* Early-time nodes retained for dense calculations. */
  real_t nonlinear_k_max; /* CAMB nonlinear transfer support per lensing boost, Mpc^-1. */
  real_t nonlinear_high_z_k_max; /* Recommended matter support beyond high_z, Mpc^-1. */
  real_t nonlinear_high_z;
  real_t nonlinear_high_k_density; /* Number of nodes per log k in the transfer tail. */
  real_t nonlinear_transfer_boost; /* Extra high-precision matter sampling. */
  real_t nonlinear_k_overshoot; /* Upper margin for CAMB's last transfer point. */
  size_t nonlinear_epoch_count; /* Number of epochs sampled for nonlinear corrections. */
  real_t epoch_redshift_tolerance; /* Width of bracket when inverting optical depth. */
  real_t diffusion_tolerance; /* Relative Romberg tolerance for photon damping. */
  real_t transmission_tau_cut; /* CAMB uses a constant transmission for tau above this. */
  real_t opaque_transmission; /* Numerical floor in CAMB ThermoData. */
  real_t gas_temperature_lag_k; /* Threshold for T_CMB - a T_b, kelvin. */
  real_t reionization_integral_tolerance; /* Relative ROMBERG tolerance for xe(z). */
  real_t reionization_tau_tolerance; /* Convergence tolerance for optical depth. */
  real_t reionization_start_a; /* Scale factor at which reionization begins. */
  real_t spin_evolution_start_a; /* Scale factor where 21-cm spin evolution starts. */
  real_t nonlinear_start_redshift; /* Redshift above which nonlinear corrections start. */
  real_t nonlinear_high_accuracy_redshift; /* Early limit at high accuracy. */
  real_t nonlinear_high_accuracy_boost; /* CAMB boost for extending the redshift range. */
  real_t default_tanh_width; /* CAMB tanh transition in redshift units. */
  real_t min_tanh_width, max_tanh_width; /* Supported width in redshift units. */
  real_t tanh_extent_widths; /* Extent of the early tanh tail. */
  real_t max_ionized_fraction; /* Maximum free electrons per H nucleus. */
  real_t reionization_width_factor; /* Multiplier converting width to reionization duration. */
  real_t reionization_max_z; /* Maximum redshift searched for reionization. */
  real_t initial_recombination_a; /* Initial scale factor for recombination history. */
  real_t minimum_initial_a; /* Minimum allowed initial scale factor. */
  real_t helium_second_transition_z; /* Redshift of the second helium transition. */
  real_t helium_second_transition_width; /* Redshift width of that helium transition. */
  real_t exp_reionization_extent_norm; /* Opt-depth decay factor (1e4). */
  real_t exp_reionization_offset_min; /* Minimum positive offset (1e-6). */
  real_t helium_window_sigmas; /* Width cutoff multiplier for He II transition. */
  real_t window_scan_sigmas; /* Source-window support half-width in sigmas. */
} cmb_history_policy_t;

typedef struct {
  real_t commander_edge_sigma; /* Sigma distance used to classify Commander bin edges. */
  real_t bin_edge_tolerance; /* Relative tolerance for likelihood bin-edge matching. */
  real_t commander_step; /* Commander table spacing in exact float precision. */
} planck_low_data_t;

typedef struct {
  size_t bisection_iterations; /* Maximum iterations for the Saha root solve. */
} saha_t;

typedef struct {
  real_t gauss_nodes [GAUSS_HALF_NODES]; /* Positive 8-point Gauss-Legendre nodes. */
  real_t gauss_weights[GAUSS_HALF_NODES]; /* Weights paired with gauss_nodes. */
} quadrature_t;

typedef struct {
  unsigned background_nodes; /* Default CLI background sample count. */
  unsigned recombination_nodes; /* Default CLI recombination sample count. */
  real_t background_start_a; /* Initial scale factor for the background CLI. */
  real_t minimum_scale_factor; /* Smallest supported late-time scale factor. */
  real_t maximum_cell_ratio; /* Maximum adjacent scale-factor cell ratio. */
  real_t maximum_thermo_log_step; /* Maximum thermodynamics step in log(scale factor). */
  real_t min_hubble; /* Minimum supported H0, km/s/Mpc. */
  real_t max_hubble; /* Maximum supported H0, km/s/Mpc. */
  real_t max_density; /* Maximum supported omega_b / omega_c. */
  real_t min_temperature; /* Minimum supported T_CMB, K. */
  real_t max_temperature; /* Maximum supported T_CMB, K. */
  real_t max_neff; /* Maximum supported N_eff. */
  real_t max_sum_mnu; /* Maximum supported neutrino mass sum, eV. */
  real_t min_massive_neff; /* Minimum N_eff required for massive nu. */
  real_t max_helium_y; /* Maximum supported helium mass fraction. */
  real_t lambda_flatness_eps_margin; /* REAL_EPSILON margin for flat Omega_L. */
  real_t default_sigma_radius_mpc_h; /* Default sigma_R radius (8 Mpc/h). */
} late_grid_t;

typedef struct {
  real_t late_a_grid[4]; /* Test scale-factor samples in late_check. */
  real_t late_thermo_temp_k; /* Constant baryon T used in late_check. */
  real_t late_distance_tol; /* Maximum relative distance error in late_check. */
  real_t late_thermo_tol; /* Maximum relative thermo error in late_check. */
  real_t late_massive_tol; /* Maximum massive-nu error in late_check. */
  real_t late_check_massive_early_a; /* Relativistic endpoint of the massive-neutrino check. */
} self_check_t;

typedef struct {
  real_t a[DOP853_STAGE_COUNT][DOP853_STAGE_COUNT];
  real_t b[DOP853_UPDATE_STAGES];
  real_t c[DOP853_STAGE_COUNT];
  real_t e3[DOP853_ERR_STAGES];
  real_t e5[DOP853_ERR_STAGES];
  real_t d[DOP853_DENSE_STAGES][DOP853_STAGE_COUNT];
  size_t max_attempts; /* Limit on accepted and rejected steps per solve. */
  size_t root_iterations; /* Maximum event bisections. */
  real_t min_tolerance_eps; /* Minimum ODE rtol in REAL_EPSILON units. */
  real_t error_correction; /* Correction applied to the estimated local error. */
  real_t initial_norm_floor; /* Floor for the initial-step state norm. */
  real_t initial_fallback; /* Fallback initial step when step estimation is singular. */
  real_t initial_scale; /* Scale factor in the initial-step estimate. */
  real_t derivative_floor; /* Floor for the derivative norm in step estimation. */
  real_t small_step_factor; /* Threshold factor for the small-interval branch. */
  real_t exponent; /* Error-controller exponent (1/8 for order-eight control). */
  real_t initial_growth; /* Maximum initial-step growth factor. */
  real_t min_step_ulps; /* Minimum allowed step in time-coordinate ULPs. */
  real_t max_growth; /* Maximum step-size increase per accepted step. */
  real_t safety; /* Safety multiplier applied to the proposed step. */
  real_t min_shrink; /* Minimum shrink factor after a rejected step. */
  real_t event_ulps; /* Event-bracketing precision in time-coordinate ULPs. */
} dop853_t;

typedef struct {
  real_t denominator; /* Common denominator for stage and update weights. */
  real_t c[CAMB_DVERK_STAGES];
  real_t a[CAMB_DVERK_STAGES][CAMB_DVERK_STAGES];
  real_t b[CAMB_DVERK_STAGES], error[CAMB_DVERK_STAGES];
  real_t max_step, min_scale, max_scale, safety;
  real_t roundoff, smallest, step_margin; /* Minimum step size controls. */
} camb_dverk_table_t;

/* =========================================================================
 * Accepted physical constants and external reference data
 * =========================================================================
 *
 * CODATA values and exact SI conversions follow the NIST Reference on
 * Constants, Units and Uncertainty, 2022 values:
 * https://physics.nist.gov/cuu/Constants/
 * Other observational and atomic inputs are identified individually below.
 */
typedef struct {
  math_t math; /* Mathematical constants include guard digits for binary128 rounding. */
  hu_sugiyama_fits_t hu_sugiyama; /* Dimensionless Hu–Sugiyama decoupling coefficients. */
  tophat_series_t tophat; /* Even series coefficients of 3 j1(x)/x for variance calculations. */
  late_background_t late; /* CODATA SI constants used by late-time background and thermodynamics. */
  atomic_t atomic; /* Atomic data for Saha equilibrium and the CAMB 1.6.6 thermal history. */
  camb_21cm_t camb_21cm; /* Accepted hydrogen 21-cm transition and atomic spectral data. */
  hydrogen_rates_t hydrogen_rates; /* The hydrogen coefficients implement alpha_B(T) with t=T/alpha_temperature_k: alpha_B=alpha_m3_s*t^alpha_b/(1+alpha_c*t^alpha_d). */
  helium_t helium; /* Published helium recombination/line-transfer fits: helium_lines[0] is the singlet and helium_lines[1] the triplet. */
  camb_neutrino_t camb_neutrino; /* Mathematical values used by CAMB's neutrino integrals. and CAMB neutrino table and momentum-grid controls. */
  units_t units; /* Exact SI / astrophysical / clock unit conversions. */
  cosmology_t cosmology; /* Exact cosmological radiative and Boltzmann perturbative constants. */
  planck_data_t planck; /* Published Planck 2018 fiducial baseline parameters used for checks/CLI. */
  planck_plik_data_t planck_plik; /* Planck 2018 PR3 foreground amplitude conventions, in multipole units. */
  camb_recfast_constants_t recfast; /* RECFAST 1.5.2 atomic data, switches and empirical escape fits. */
  camb_21cm_fits_t camb_21cm_fits; /* Published 21-cm H-H collision tables (Zygelman 2005) & e-H fit (F&F 07). */
  camb_halofit_fits_t camb_halofit_fits; /* Published Takahashi+2012, Smith+2003, and Bird+2012 Halofit coefficients. */
  camb_hmcode_fits_t camb_hmcode_fits; /* Published HMcode (Mead et al. 2015/2016/2020/2021), ST, Dolag, EH98/99 fits. */
  camb_neutrino_fits_t camb_neutrino_fits; /* Published CAMB neutrino quadrature and Fermi-Dirac asymptotic series. */
  hmcode_sigma8_fits_t hmcode_sigma8_fits; /* CAMB's Mead 2015 collapse and baryonic feedback fits. Mead 2016 also includes the matter-density and massive-neutrino corrections below. All coefficients are dimensionless. */
  camb_second_order_loop_coefficients_t camb_second_order[CAMB_LOOP_CHANNELS]; /* P13 kernels and the small-momentum P13 + P22 series. */
  camb_exp_reionization_t camb_exp_reionization; /** Parameters of CAMB's exponential reionization history. */
  camb_helium_reionization_t camb_helium_reionization; /** Second helium ionization midpoint, width and onset, in redshift units. */
  camb_hierarchy_t camb_hierarchy; /* Scalar hierarchy and transition criteria in CAMB equations.f90. */
  camb_bessel_t camb_bessel; /** BJL regions and uniform asymptotic polynomials from CAMB bessels.f90. Polynomial coefficients are in ascending order of the argument. */
  camb_sampling_policy_t camb_sampling;  /** Source, integration and Bessel meshes in CAMB 1.6.6. */
  camb_quintessence_options_t camb_quintessence; /** Early-quintessence field parameters. With a target peak, f and m are starting guesses for the two-parameter fit in log space. */
  recombination_t recombination; /* Recombination handoff and integration guards. */
  halofit_t halofit; /* Nonlinear matter-power calculation controls. */
  quintessence_t quintessence; 
  camb_numerical_policy_t camb_numerical; /* CAMB evolution and approximation thresholds. */
  cmb_projection_policy_t cmb_projection;
  cmb_history_policy_t cmb_history; /* CMB history and reionization controls. */
  planck_low_data_t planck_low; /* Low-multipole likelihood settings. */
  saha_t saha;/* Saha-equilibrium solver settings. */
  dop853_t dop853; /* DOP853 Dormand-Prince-Hairer 8(5,3) Butcher tableau and dense coefficients and adaptive-step controller parameters. */
  camb_dverk_table_t camb_dverk_table; /* CAMB 1.6.6 subroutines.f90, DVERK stages in the integer normalization used by Hull, Enright and Jackson. Each step uses the sixth-order update and its embedded fifth-order difference. */
  quadrature_t quadrature; /* Fixed quadrature nodes and momentum-bin edges. */
  late_grid_t late_grid; /* Late-time integration-grid limits. */
  self_check_t self_check; /* Internal self-check fixture inputs and pass tolerances. */
  sha256_t sha256; /* FIPS 180-4 SHA-256 initial hash values and 64 round constants. */
} data_t;
extern const data_t data;

#endif
