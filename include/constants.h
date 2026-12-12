#ifndef CONSTANTS_H
#define CONSTANTS_H

#include <scientific_types.h>
#include <stdint.h>

#define EXPANSION_COUNT 9 /* Number of default scale-factor samples. */
#define WINDOW_COUNT 3 /* Number of default vacuum-window fractions. */
#define TOLERANCE_COUNT 2 /* Number of background/mode tolerance pairs. */
#define CONSTANT_COUNT 14 /* Number of primordial model inputs. */
#define BASE_MODE_COUNT 53 /* Number of base perturbation modes. */
#define EXTENDED_MODE_COUNT 144 /* Additional high-frequency modes. */
#define GR_MODE_COUNT (BASE_MODE_COUNT + EXTENDED_MODE_COUNT) /* Total GR modes. */
#define NEUTRINO_SEGMENTS 12 /* Momentum-quadrature intervals. */
#define GAUSS_HALF_NODES 4 /* Positive nodes in symmetric 8-point rule. */
#define NEUTRINO_NODES (2 * GAUSS_HALF_NODES * NEUTRINO_SEGMENTS) /* Total nodes. */
#define MAX_CHECKPOINT_TASKS 100000u /* Maximum task records in one checkpoint. */
#define VACUUM_REDUCTION_BLOCK 128 /* Fixed pairwise-summation block size for vacuum reductions. */

/* Fixed buffer sizes, limits, and compile-time table dimensions. */
#define SHA256_DIGEST_BYTES 32 /* SHA-256 binary digest length, bytes. */
#define SHA256_HEX_LENGTH 64 /* SHA-256 lowercase hexadecimal length. */
#define SHA256_HEX_BUFFER 65 /* SHA-256 hex buffer including NUL. */
#define SHA256_BLOCK_BYTES 64 /* SHA-256 compression block size, bytes. */
#define SHA256_TAIL_BUFFER 128 /* Padded SHA-256 final block buffer. */
#define SHA256_LENGTH_OFFSET 56 /* Block byte offset for length padding. */
#define SHA256_ROUND_COUNT 64 /* SHA-256 message schedule and round count. */
#define SHA256_STATE_WORDS 8 /* SHA-256 32-bit state words. */
#define HASH_CONVENTION_BUFFER 64 /* Stored convention label buffer. */
#define STORE_ORIGIN_BUFFER 9 /* Stored origin tag buffer including NUL. */
#define STORE_NAME_MAX 128 /* Maximum derived record name length. */
#define STORE_NAME_BUFFER 129 /* Derived name buffer including NUL. */
#define STORE_TEXT_MAX 320 /* Maximum stored label string length. */
#define STORE_TEXT_BUFFER 321 /* Stored label buffer including NUL. */
#define DIAGNOSTICS_ERROR_BUFFER 512 /* Error-message buffer size, bytes. */
#define SYSTEM_ID_BUFFER 512 /* Host system identity string buffer. */
#define CPU_ID_BUFFER 160 /* CPU capability fingerprint string buffer. */
#define CPU_VENDOR_BUFFER 13 /* CPUID 12-byte vendor string + NUL. */
#define CLIPPED_NAME_BUFFER 81 /* Prefix CLI derived run-name buffer. */
#define CLI_RUN_NAME_MAX 80 /* Maximum CLI run-name length. */
#define CLI_PREFIX_NAME_MAX 69 /* Maximum base prefix name length. */
#define CLI_SELECTIONS_MAX 256 /* Maximum selected refinement runs on CLI. */
#define CLI_PATH_BUFFER 1024 /* Maximum file-path buffer accepted by CLI. */
#define CLI_FILE_READ_MAX 65536L /* Maximum small file payload read by CLI. */
#define WIN32_WIDE_PATH_MAX 32768 /* Extended Win32 wide path buffer. */
#define POSIX_FILE_MODE_PRIVATE 0600 /* Owner read/write POSIX permissions. */
#define ASCII_PRINTABLE_MIN 32 /* First printable ASCII character code. */
#define ASCII_PRINTABLE_MAX 126 /* Last printable ASCII character code. */
#define SQLITE_BUSY_TIMEOUT_MS 5000 /* Default SQLite busy wait, ms. */

/* Background, perturbation, and solver dimensions. */
#define LQC_DENSE_COEFFS_PER_DIM 9 /* DOP853 dense-output coeffs per component. */
#define LQC_RECORD_HEADER_DOUBLES 2 /* Interval bounds stored per dense step. */
#define LQC_BOUNCE_STATE_DIM 5 /* Bounce-segment state vector length. */
#define LQC_PRE_INFLATION_STATE_DIM 4 /* Pre-inflation state vector length. */
#define LQC_INFLATION_STATE_DIM 3 /* Inflation state vector length. */
#define LQC_BACKGROUND_RECORD_WIDTH (LQC_RECORD_HEADER_DOUBLES + LQC_DENSE_COEFFS_PER_DIM * LQC_PRE_INFLATION_STATE_DIM)
#define LQC_GR_RECORD_WIDTH (LQC_RECORD_HEADER_DOUBLES + LQC_DENSE_COEFFS_PER_DIM * 2u)
#define LQC_GR_ROW_COUNT 3 /* Classical GR freeze-out sample rows. */
#define LQC_GR_STATE_DIM 8 /* Classical GR combined mode state length. */
#define LQC_MODE_STATE_DIM 4 /* Complex mode amplitude/derivative state dim. */
#define LQC_MODE_SCRATCH_DIM 5 /* Working scratch rows per mode evaluation. */
#define LQC_SIMD_LANE_WIDTH 8 /* Wide fused batched-mode lane count. */
#define LQC_ODE_MAX_DIMENSION 8 /* Maximum component count in fused ODE core. */
#define DOP853_STAGE_COUNT 16 /* Total DOP853 Runge-Kutta stage count. */
#define DOP853_UPDATE_STAGES 12 /* Primary 8th-order step stages. */
#define DOP853_ERR_STAGES 13 /* Embedded error-estimator stage count. */
#define DOP853_DENSE_STAGES 4 /* Dense interpolation polynomial degree terms. */

/* Transfer, CMB, Planck, and spectrum limits. */
#define ANGULAR_GRID_MAX_ELL 4000 /* Maximum multipole in angular transfer. */
#define TRANSFER_BANK_MAX_ELL 2600 /* Existing SQLite transfer and derived tables. */
#define ANGULAR_GRID_MAX_NODES 20000 /* Maximum k-nodes per angular call. */
#define ANGULAR_CALIBRATION_NODES 201 /* Calibration normal-CDF samples. */
#define ANGULAR_CALIBRATION_COMPONENTS 4 /* Observed/predicted/stddev/unused. */
#define ANGULAR_CHANNEL_COMPONENTS 8 /* TT/EE/BB/TE LQC + GR accumulator. */
#define ANGULAR_COVARIANCE_MAX_DIM 8192 /* Maximum Gaussian covariance size. */
#define CMB_SPECTRUM_CHANNELS 5 /* TT, EE, BB, TE, phi-phi Cl channels. */
#define CMB_HIGH_MIN_ELL 2508 /* Planck PR3 high-ell minimum supported lmax. */
#define CMB_HIGH_MAX_ELL 4000 /* Planck PR3 high-ell maximum supported lmax. */
#define CMB_LENS_ELL_PADDING 20 /* Extra lensing ell margin above lmax. */
#define LATE_BG_MAX_NODES 20001 /* Maximum late-time grid sample count. */
#define PLANCK_LOW_MAX_MULTIPOLE 29 /* Maximum low-ell likelihood multipole. */
#define PLANCK_FITS_BLOCK_BYTES 2880 /* Standard FITS 2880-byte record. */
#define PLANCK_FITS_CARD_BYTES 80 /* Standard FITS 80-byte header card. */
#define PLANCK_FITS_MAX_HEADER_BLOCKS 16 /* Maximum FITS header blocks read. */
#define PLANCK_FITS_BINARY64_BITPIX (-64) /* IEEE binary64 FITS BITPIX tag. */
#define PLANCK_LOW_MULTIPOLE_COUNT 28 /* Number of multipoles 2..29. */
#define PLANCK_COMMANDER_BINS 1000 /* Commander spline bin count per row. */
#define PLANCK_COMMANDER_ROWS 249 /* Total rows in Commander FITS table. */
#define PLANCK_SIMALL_BINS 3000 /* SimAll EE histogram bin count per ell. */
#define PLANCK_SIMALL_BB_BINS 2000 /* SimAll BB histogram bin count per ell. */
#define PLANCK_BINARY64_BYTES 8u /* IEEE binary64 storage width, bytes. */
#define SPECTRUM_GRID_NODES 20000u /* Maximum output nodes in primordial run. */
#define LQCFLOW_SPECTRUM_MAX_MODES 10000 /* Internal spectrum grid buffer. */
#define SPECTRUM_WINDOW_SLOTS 6 /* Three windows x two expansion factors. */
#define TRANSFER_MAX_SAMPLES 10000000 /* Maximum k*ell transfer rows. */
#define REFINEMENT_STAGE_COUNT 4 /* Number of derived refinement stages. */

/* CAMB table sizes and compile-time counts. */
#define CAMB_21CM_RATE_TABLE_COUNT 27 /* Zygelman H-H rate table length. */
#define CAMB_21CM_ELEC_FIT_COEFFS 6 /* Furlanetto e-H polynomial coeffs. */
#define CAMB_21CM_SOURCE_COMPONENTS 13 /* 21cm transfer source terms. */
#define CAMB_21CM_LINE_WORK_DOUBLES 6 /* Work blocks for 21cm line integral. */
#define CAMB_HMCODE_COLLAPSE_COEFFS 4 /* Collapse fit polynomial length. */
#define CAMB_HMCODE_GROWTH_GRID_COUNT 256 /* HMcode growth lookup table len. */
#define CAMB_HMCODE_HALO_GRID_COUNT 256 /* HMcode halo mass table length. */
#define CAMB_HMCODE_WIGGLE_GRID_COUNT 512 /* HMcode baryon wiggle table len. */
#define CAMB_HMCODE_GROWTH_STATE_DIM 3 /* HMcode growth ODE state width. */
#define CAMB_HMCODE_GROWTH_SCRATCH_DIM 15 /* HMcode growth ODE scratch size. */
#define CAMB_NEUTRINO_OPT_TIERS 3 /* Optimized quadrature tiers (3,4,5). */
#define CAMB_NEUTRINO_OPT_MAX_POINTS 5 /* Max optimized neutrino points. */
#define CAMB_NEUTRINO_OPT_THRESHOLD 5 /* Max count using exact weights. */
#define CAMB_PHOTON_MULTIPOLE_COUNT 17 /* Scalar Boltzmann photon ell max. */
#define CAMB_SECOND_ORDER_COEFF_ROWS 3 /* Scalar/vector/tensor kernel rows. */
#define CAMB_SECOND_ORDER_COEFF_COLS 10 /* Polynomial coeffs per row. */
#define CAMB_SECOND_ORDER_ROMBERG_MAX 25 /* Maximum Romberg refinements. */
#define CAMB_SECOND_ORDER_ROMBERG_ORDER 5 /* Maximum Neville extrapolation order. */
#define CAMB_SECOND_ORDER_ROMBERG_COLS 6 /* Neville extrapolation scratch len. */
#define CAMB_TENSOR_DEFAULT_MOMENTS 15 /* Default tensor neutrino moments. */
#define CAMB_NEUTRINO_MAX_BINS CAMB_NEUTRINO_OPT_MAX_POINTS
#define CAMB_RADIATION_LOW_MOMENTS 3 /* Monopole through quadrupole. */
#define CAMB_ACTIVE_NEUTRINOS 3 /* Thermally populated standard species. */
#define CAMB_MIN_BOOST 1
#define CAMB_MAX_BOOST CAMB_NEUTRINO_OPT_TIERS
#define CAMB_LARGE_SCALE_PHOTON_LMAX 8 /* Before reionization enhancement. */
#define CAMB_T_REION_FACTOR 4 /* Extra temperature moments for reionization. */
#define CAMB_E_REION_FACTOR 2 /* Extra polarization moments for reionization. */
#define CAMB_TRANSFER_MASSLESS_LMAX 45 /* High-precision transfer depth per boost. */
#define CAMB_TRANSFER_MASSIVE_LMAX 25 /* Depth per momentum bin and boost. */
#define CAMB_LENS_TEMPLATE_EXTENSION 650 /* CAMB high-L tail beyond the input. */
#define CAMB_VECTOR_DEFAULT_MOMENTS 15 /* Default vector neutrino moments. */

/* Workflow, IPC, storage, and database validation constants. */
#define WORKFLOW_EXECUTION_CACHE_MAX 2 /* Parent task result cache capacity. */
#define WORKFLOW_IPC_FRAME_BYTES 1024 /* Binary IPC message frame buffer. */
#define WORKFLOW_IPC_BUILD_ID_BYTES 64 /* IPC build SHA prefix field size. */
#define WORKFLOW_IPC_MAGIC_UINT32 UINT32_C(0x3143514c) /* "LQC1" frame tag. */
#define WORKFLOW_IPC_HEADER_BYTES 16 /* Frame header byte count. */
#define WORKFLOW_IPC_PAYLOAD_OFFSET 12 /* Payload offset after frame hdr. */
#define WORKFLOW_PIPE_BUFFER_BYTES 4096 /* Worker pipe buffer size, bytes. */
#define WORKFLOW_FORCE_EXIT_CODE 99 /* Exit code on forced process kill. */
#define TRANSFER_BANK_MANIFEST_MAGIC "LQC_TRANSFER_BANK_V1"
#define TRANSFER_BANK_MANIFEST_MAGIC_LEN 20
#define TRANSFER_BANK_MANIFEST_HEADER_SIZE 512
#define DERIVED_RECORD_DOMAIN_PRIMORDIAL "LQC_DERIVED_PRIMORDIAL_V1"
#define DERIVED_RECORD_DOMAIN_ANGULAR "LQC_DERIVED_ANGULAR_V1"
#define DERIVED_HASH_BUFFER_BYTES 4096 /* Stack buffer for record hashing. */
#define DERIVED_PRIMORDIAL_DOUBLES 5 /* Doubles hashed per primordial node. */
#define DERIVED_PRIMORDIAL_BYTES_PER_NODE 40 /* 5 IEEE doubles per node. */
#define DERIVED_ANGULAR_DOUBLES 19 /* Doubles hashed per Cl multipole. */
#define DERIVED_ANGULAR_BYTES_PER_ELL 160 /* uint64 ell + 19 doubles. */
#define REGISTRY_EXPECTED_BACKGROUNDS 36 /* Canonical run background count. */
#define REGISTRY_EXPECTED_MODE_TASKS 3816 /* Canonical mode task count. */
#define REGISTRY_EXPECTED_GR_TASKS 2364 /* Canonical GR task count. */
#define CHECKPOINT_DIAG_SEEN_ALL 8191 /* 13-table bitmask (2^13 - 1). */
#define CHECKPOINT_TABLE_COUNT 13 /* Checkpoint schema table count. */
#define CHECKPOINT_MODE_INPUT_FIELDS 6
#define CHECKPOINT_GR_INPUT_FIELDS 5
#define CHECKPOINT_BACKGROUND_ROW_FIELDS 13
#define CHECKPOINT_MODE_ROW_FIELDS 12
#define CHECKPOINT_MODE_DIAG_FIELDS 13
#define CHECKPOINT_GR_DIAG_FIELDS 11
#define WORKFLOW_CHECK_SPECTRAL_ROWS 197 /* Self-check GR mode sample count. */
#define WORKFLOW_CHECK_SPECTRAL_EXTRA 53 /* Self-check LQC mode sample count. */

extern const size_t parent_binary_max_bytes; /* Maximum executable size read for identity hashing. */
extern const size_t registry_max_entries; /* Maximum typed records held by the registry. */
extern const size_t registry_initial_capacity; /* Initial registry allocation, entries. */

extern const double pi; /* Archimedes' constant. */
extern const double two_pi; /* Circle circumference to radius ratio (2*pi). */
extern const double sqrt_two_pi; /* Numerical approximation to sqrt(2*pi). */

/* DOP853 Dormand-Prince-Hairer 8(5,3) Butcher tableau and dense coefficients. */
extern const double dop853_a[DOP853_STAGE_COUNT][DOP853_STAGE_COUNT];
extern const double dop853_b[DOP853_UPDATE_STAGES];
extern const double dop853_c[DOP853_STAGE_COUNT];
extern const double dop853_e3[DOP853_ERR_STAGES];
extern const double dop853_e5[DOP853_ERR_STAGES];
extern const double dop853_d[DOP853_DENSE_STAGES][DOP853_STAGE_COUNT];

/* FIPS 180-4 SHA-256 initial hash values and 64 round constants. */
extern const uint32_t sha256_initial_hash[SHA256_STATE_WORDS];
extern const uint32_t sha256_round_constants[SHA256_ROUND_COUNT];

/** Parameters of CAMB's exponential reionization history. */
typedef struct {
  double completion_redshift;
  double smoothing_width;
  double power;
} camb_exp_reionization_t;

extern const camb_exp_reionization_t camb_exp_reionization_defaults;

/** Second helium ionization midpoint, width and onset, in redshift units. */
typedef struct {
  double redshift, width, start_redshift;
} camb_helium_reionization_t;

typedef struct {
  double constant, quadratic, quartic, log_quadratic, log_constant;
  double inverse_square, denominator;
  double series_scale, series_slope, series_curvature;
} camb_second_order_loop_coefficients_t;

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
  double reduced_planck_mass_gev; /* Reduced Planck mass energy, GeV. */
  double cmb_temperature_kelvin; /* Present CMB monopole reference, K (COBE/FIRAS). */
  double boltzmann_gev_per_kelvin; /* k_B converted to GeV/K. */
  double entropy_degrees_today; /* Present effective entropy degrees of freedom. */
  double relativistic_degrees_reheating; /* Standard-Model energy degrees at reheating. */
  double entropy_degrees_reheating; /* Standard-Model entropy degrees at reheating. */
  double hbar_c_gev_m; /* Reduced Planck constant times c, GeV m. */
  double megaparsec_km; /* One megaparsec expressed in kilometres. */
  double physical_pivot_mpc; /* Reference scalar pivot wavenumber, Mpc^-1. */

  /* CODATA SI constants used by late-time background and thermodynamics. */
  struct {
    double light_km_s; /* Speed of light c converted exactly to km/s. */
    double gravitation_si; /* Newtonian G, m^3 kg^-1 s^-2. */
    double boltzmann_j_k; /* Boltzmann constant k_B, J/K (exact SI value). */
    double planck_j_s; /* Planck constant h, J s (exact SI value). */
    double hbar_j_s; /* Reduced Planck constant h/(2*pi), J s. */
    double electronvolt_j; /* One electronvolt in joules (exact). */
    double proton_mass_kg; /* Proton rest mass, kg (CODATA 2022). */
    double thomson_area_m2; /* Thomson scattering cross-section, m^2. */
    double seconds_per_gyr; /* Seconds in one Julian gigayear (365.25 d/year). */
  } late;

  /* Atomic masses and ionization energies; masses use CODATA 2022 and
 * energies use the NIST Atomic Spectra Database.
 */
  struct {
    double electron_mass_kg; /* Electron rest mass, kg. */
    double hydrogen_ev; /* Ground-state ionization energy of H I, eV. */
    double helium_first_ev; /* First ionization energy of helium, eV. */
    double helium_second_ev; /* Second ionization energy of helium, eV. */
    double helium_to_hydrogen_mass_ratio; /* Approximate ion mass ratio used in the gas model. */
    double helium_nuclear_charge; /* Electrons contributed by a fully ionized helium atom. */
    double saha_temperature_power; /* Temperature power of the translational partition factor. */
    double helium_first_saha_weight; /* Electron spin times the He II / He I statistical weight ratio. */
  } atomic;

  /* Accepted hydrogen 21-cm transition and atomic spectral data. */
  struct {
    double line_frequency_hz; /* Neutral-hydrogen hyperfine frequency, Hz. */
    double transition_rate_s_inv; /* Spontaneous 1->0 rate A_10, s^-1. */
    double line_temperature_k; /* h*nu_21/k_B, the transition temperature, K. */
    double rydberg_wavenumber_m_inv; /* Hydrogen Rydberg wavenumber, m^-1. */
    double lyman_alpha_wavenumber_m_inv; /* Lyman-alpha wavenumber, m^-1. */
  } camb_21cm;

  /* Published recombination-fit data, not fundamental constants.
 * The hydrogen coefficients implement alpha_B(T) with
 * t=T/alpha_temperature_k:
 * alpha_B=alpha_m3_s*t^alpha_b/(1+alpha_c*t^alpha_d).
 */
  struct {
    double alpha_m3_s; /* Case-B hydrogen rate normalization, m^3/s. */
    double alpha_b; /* Case-B fit power of normalized temperature t. */
    double alpha_c; /* Case-B fit denominator coefficient. */
    double alpha_d; /* Case-B fit power in the denominator. */
    double alpha_temperature_k; /* Reference temperature defining t, K. */
    double two_photon_s; /* H 2s->1s two-photon decay rate, s^-1. */
  } hydrogen_rates;

  /* Published helium recombination/line-transfer fits:
   * helium_lines[0] is the singlet and helium_lines[1] the triplet. */
  struct {
    double alpha_m3_s; /* Helium recombination-fit normalization, m^3/s. */
    double alpha_power; /* Temperature exponent in the recombination fit. */
    double metastable_m_inv; /* Metastable transition wavenumber, m^-1. */
    double resonance_m_inv; /* Resonance-line wavenumber, m^-1. */
    double resonance_decay_s; /* Resonance spontaneous-decay rate, s^-1. */
    double hydrogen_cross_section_m2; /* H I continuum cross-section, m^2. */
    double continuum_scale; /* Empirical continuum-escape fit coefficient. */
    double continuum_power; /* Empirical continuum-escape fit exponent. */
  } helium_lines[2];
  double helium_fit_temperatures_k[2]; /* Helium-fit temperature scales, K. */
  double helium_two_photon_s; /* He I 2s->1s two-photon rate, s^-1. */

  /* Mathematical values used by CAMB's neutrino integrals. */
  struct {
    double fermi_dirac_integral; /* Integral of x^3/(exp(x)+1) over x>=0. */
    double zeta3; /* Riemann zeta(3). */
    double zeta5; /* Riemann zeta(5). */
    double zeta7; /* Riemann zeta(7). */
  } camb_neutrino;

  /* Exact SI / astrophysical / clock unit conversions. */
  struct {
    double meters_per_km; /* Exact meters per kilometer (1000). */
    double microkelvin_per_kelvin; /* Microkelvins per kelvin (1e6). */
    double millikelvin_per_kelvin; /* Millikelvins per kelvin (1000). */
    double hubble_100_km_s_mpc; /* Little-h reference scale, 100 km/s/Mpc. */
    double critical_density_msun_per_mpc3_h2; /* 3 H100^2/(8piG) in Msun/Mpc^3*h^-2. */
    double kibibyte_bytes; /* Bytes per kibibyte (1024). */
    double nanoseconds_per_second; /* Seconds per nanosecond (1e-9). */
    double windows_filetime_seconds; /* Seconds per 100-ns FILETIME tick. */
  } units;

  /* Exact cosmological radiative and Boltzmann perturbative constants. */
  struct {
    double neutrino_temp_ratio_4_11; /* (T_nu/T_gamma)^3 = 4/11 factor. */
    double photon_polarization_normalization; /* E-mode source factor 15/8. */
    double radial_quadrupole_limit; /* j_2(x)/x^2 as x approaches zero. */
    double photon_octupole_factor; /* Hierarchy coupling from ell=2 to ell=3. */
    double tight_e2_leading, tight_e2_mean_free_path2; /* Tight-coupling E2 coefficients. */
    double tight_e2_derivative, tight_e2_opacity, tight_e3_opacity; /* Derivative terms. */
    double standard_neutrino_neff; /* CAMB heating of three active species. */
    double neutrino_number_integral_i2; /* 3 zeta(3) / 2. */
    double fermion_boson_stat_factor; /* Fermion vs boson factor 7/8. */
    double baryon_photon_sound_factor; /* 3/4 factor in baryon-photon R. */
    double helium_electron_nucleon_factor; /* 3/4 factor in (1 - 3/4 Y_He) n_e. */
    double blackbody_energy_temperature_power; /* Temperature power of blackbody energy density. */
    double monatomic_adiabatic_temperature_index; /* Gamma minus one for adiabatic compression. */
    double stefan_boltzmann_prefactor; /* Radiation prefactor pi^2 / 15. */
    double thermal_density_prefactor; /* Relativistic rho prefactor pi^2/30. */
    double neutrino_entropy_integral_i3; /* 7 pi^4 / 120 integral. */
    double friedmann_eight_pi_g_factor; /* 8 in 3 H^2 / (8 pi G). */
    double lyman_alpha_energy_fraction; /* 3/4 ground-to-2p energy fraction. */
    double hydrogen_two_to_ground_factor; /* 1/4 = (1 - 3/4) photoionization. */
    double photon_los_quadrupole_factor; /* 5/4 polarization projection in the scalar temperature source. */
    double photon_quadrupole_scalar_coupling; /* 8/15 shear coefficient. */
    double photon_quadrupole_e_coupling; /* 0.6 E-mode coupling factor. */
    double photon_quadrupole_pol_scale; /* 0.1 intensity quadrupole factor. */
    double photon_tight_coupling_leading; /* 32/45 leading viscosity factor. */
    double photon_tight_coupling_correction; /* 11/6 first-order slip. */
    double photon_tight_coupling_pol_source; /* 3/5 E-mode source coeff. */
  } cosmology;

  /* Published Planck 2018 fiducial baseline parameters used for checks/CLI. */
  struct {
    double hubble; /* Present Hubble parameter H0, km/s/Mpc. */
    double omega_b; /* Physical baryon density omega_b = Omega_b h^2. */
    double omega_c; /* Physical cold dark matter density omega_c = Omega_c h^2. */
    double optical_depth; /* Thomson scattering optical depth tau. */
    double neutrino_mass; /* Total neutrino mass sum m_nu, eV. */
    double neutrino_number; /* Effective neutrino species N_eff. */
    double helium_y; /* Primordial helium mass fraction Y_p. */
    double temperature; /* Present CMB temperature T0, K. */
    double scalar_index; /* Primordial scalar spectral index n_s. */
    double pivot_mpc; /* Fiducial physical pivot wavenumber, Mpc^-1. */
    double recombination_scale_factor; /* Fiducial last-scattering scale 1/1091. */
  } planck_baseline;

  /* Published RECFAST hydrogen empirical fudge fit (Wong et al. 2008). */
  struct {
    double hydrogen_fudge; /* Standard RECFAST H fudge multiplier (1.125). */
    double log_temp_pivot_k; /* Pivot CMB temperature for RECFAST fit, K. */
    double bump_1_center; /* First Gaussian bump center in ln(T/T_pivot). */
    double bump_1_width; /* First Gaussian bump width. */
    double bump_1_amplitude; /* First Gaussian bump negative amplitude. */
    double bump_2_center; /* Second Gaussian bump center in ln(T/T_pivot). */
    double bump_2_width; /* Second Gaussian bump width. */
    double bump_2_amplitude; /* Second Gaussian bump positive amplitude. */
  } recfast;

  /* Published 21-cm H-H collision tables (Zygelman 2005) & e-H fit (F&F 07). */
  struct {
    double hh_collision_kelvin[CAMB_21CM_RATE_TABLE_COUNT]; /* Gas T, K. */
    float hh_collision_rates_cm3_s[CAMB_21CM_RATE_TABLE_COUNT]; /* Rate. */
    double rate_cm3_to_m3; /* Exact conversion 1e-6 m^3/cm^3. */
    double eh_fit_coefficients[CAMB_21CM_ELEC_FIT_COEFFS]; /* Log polynomial. */
    double spin_exchange_prefactor; /* 3 / (32 * pi) spin temperature factor. */
    double lyman_alpha_coupling_prefactor; /* 1.125 Ly-alpha capture factor. */
    double spin_relaxation_factor; /* Spin population factor in the relaxation rate. */
    double line_polarization_scale; /* Line E-mode normalization relative to the CMB. */
    double scattering_quadrupole_projection; /* Radial prefactor of the flat quadrupole source. */
    double radiation_dipole_factor; /* 3/4 dipole projection factor. */
    double radiation_quadrupole_factor; /* 5/8 quadrupole projection factor. */
  } camb_21cm_fits;

  /* Published Takahashi+2012, Smith+2003, and Bird+2012 Halofit coefficients. */
  struct camb_halofit_fits {
    struct camb_halofit_takahashi_fit {
      float gamma_0, gamma_n, gamma_c;
      float a_0, a_n, a_n2, a_n3, a_n4, a_c, a_w;
      float b_0, b_n, b_n2, b_c, b_w;
      float c_0, c_n, c_n2, c_c;
      float nu_0, nu_n;
      float alpha_0, alpha_n, alpha_n2, alpha_c;
      float beta_0, beta_n, beta_n2, beta_n3, beta_n4, beta_c;
      float beta_fnu_0, beta_fnu_n2;
      double bird_nu_boost_num;
      float bird_nu_boost_num_f;
      double bird_nu_boost_denom;
      float bird_nu_halo_scale;
      double k_corr_scale;
    } takahashi;

    struct camb_halofit_smith_fit {
      float gamma_0, gamma_n, gamma_c;
      float gamma_2012_delta_0, gamma_2012_delta_n, gamma_2012_delta_c;
      float a_0, a_n, a_n2, a_n3, a_n4, a_c;
      float b_0, b_n, b_n2, b_c;
      float c_0, c_n, c_n2, c_c;
      float mu_0, mu_n;
      float nu_0, nu_n;
      float alpha_0, alpha_n, alpha_n2;
      float beta_0, beta_n, beta_n2, beta_fnu_0, beta_fnu_n2;
    } smith;
    float f1_a, f1_b;
    float f2_a, f2_b;
    float f3_a, f3_b;
    double log_base;
    double halo_exp_linear;
    double halo_exp_quad;
  } camb_halofit_fits;

  /* Published HMcode (Mead et al. 2015/2016/2020/2021), ST, Dolag, EH98 fits. */
  struct {
    double threshold_density[CAMB_HMCODE_COLLAPSE_COEFFS];
    double threshold_growth[CAMB_HMCODE_COLLAPSE_COEFFS];
    double virial_density[CAMB_HMCODE_COLLAPSE_COEFFS];
    double virial_growth[CAMB_HMCODE_COLLAPSE_COEFFS];
    double collapse_prefactor;
    double collapse_nu_coeff;
    double eds_virial_pi_squared_factor; /* Einstein-de Sitter virial overdensity divided by pi squared. */
    double virial_nu_coeff;
    double mead2020_threshold_0;
    double mead2020_threshold_s8;
    double mead2020_threshold_nu;
    double mead2020_threshold_om;
    double mead2020_virial_0;
    double mead2020_virial_om;
    double mead2020_virial_nu;
    double st_normalization;
    double st_ellipsoidal_q;
    double st_exponent_p;
    double dolag_exponent;
    double dolag_concentration_a;
    double concentration_2015;
    double feedback_theta_ref;
    double feedback_star_0, feedback_star_theta, feedback_star_z0, feedback_star_ztheta;
    double feedback_mass_0, feedback_mass_theta, feedback_mass_z0, feedback_mass_ztheta;
    double feedback_halo_0, feedback_halo_theta, feedback_halo_z0, feedback_halo_ztheta;
    double feedback_2016_power;
    double damping_2015_frac, damping_2015_pow, damping_2015_alpha0, damping_2015_base;
    double damping_2016_frac, damping_2016_pow, damping_2016_alpha0, damping_2016_base;
    double damping_2020_frac, damping_2020_pow, damping_2020_alpha0, damping_2020_base;
    double damping_2020_k0, damping_2020_ks8, damping_2020_kexp;
    double damping_alpha_min, damping_alpha_max;
    double baryon_conc_2020, baryon_eta_2020;
    double dewiggle_k_0, bloating_0, bloating_s8, damping_fb_k0, damping_fb_ks8;
    double eh_wiggle_scale, eh_t0_coeff, eh_t0_num0, eh_t0_num1, eh_t0_den;
    double eh_zeq_coeff, eh_zeq_log, eh_zeq_baryon, eh_zeq_pow;
    double eh_sup_0, eh_sup_wm0, eh_sup_1, eh_sup_wm1, eh_tcmb_ref;
    double rvir_sigma8_r_scale, rvir_displacement_r_scale, cold_halo_frac_r_scale;
  } camb_hmcode_fits;

  /* Published CAMB neutrino quadrature and Fermi-Dirac asymptotic series. */
  struct {
    float optimized_q[CAMB_NEUTRINO_OPT_TIERS][CAMB_NEUTRINO_OPT_MAX_POINTS];
    float optimized_weight[CAMB_NEUTRINO_OPT_TIERS][CAMB_NEUTRINO_OPT_MAX_POINTS];
    double rel_w_base_coeff;
    double rel_p_log_coeff, rel_p_const_coeff, rel_p_lin_coeff;
    double rel_q_log_coeff, rel_q_const_coeff, rel_q_lin_coeff;
    double rel_w_log_coeff, rel_w_const_coeff, rel_w_lin_coeff;
    double nr_energy_coeff, nr_kinetic_coeff, nr_higher_coeff, nr_pressure_higher_coeff;
  } camb_neutrino_fits;

  /* Published CAMB second-order kernel polynomial/constant table. */
  struct {
    camb_second_order_loop_coefficients_t loop_coefficients[CAMB_SECOND_ORDER_COEFF_ROWS];
  } camb_second_order_fits;
} accepted_constants_t;
extern accepted_constants_t accepted_constants;

/* Scalar hierarchy and transition criteria in CAMB equations.f90. */
typedef struct {
  double photon_lmax; /* Temperature and E hierarchy at high q. */
  double neutrino_lmax; /* Massless hierarchy at high q. */
  double massive_lmax; /* Massive hierarchy per momentum bin. */
  double heavy_mass_ratio; /* Mass/temperature threshold for deeper hierarchies. */
  double heavy_massless_lmax; /* Massless moments when a heavy species is present. */
  double heavy_massive_lmax; /* Massive moments when a heavy species is present. */
  double large_scale_q; /* Large-scale hierarchy boundary in inverse Mpc. */
  double photon_q_scale; /* Large-scale photon order per q, Mpc. */
  double neutrino_q_scale; /* Large-scale neutrino order per q, Mpc. */
  double large_scale_neutrino_lmax; /* Large-scale massless limit before the massive floor. */
  double minimum_lmax; /* Lowest open or flat hierarchy including octupole. */
  double fluid_k_eta; /* Earliest k eta for massless fluid closure. */
  double fluid_ell_margin; /* Orders below the cutoff for the fluid switch. */
  double late_massive_lmax; /* Massive hierarchy after the nonrelativistic transition. */
  double transfer_moment_factor; /* Increase in high-k massive moments for accurate transfers. */
  double transfer_min_streaming_boost; /* Delay truncation on the acoustic scales in matter transfers. */
  double streaming_k_eta; /* Earliest scaled k eta for the radiation streaming approximation. */
  double photon_streaming_k; /* CMB photon streaming threshold in inverse Mpc. */
  double end_visibility_fraction; /* Fraction of last-scattering probability before truncation. */
  double matter_domination_ratio; /* Matter/radiation density ratio for the neutrino switch. */
  double massive_fluid_min_am; /* Minimum a m/T for the massive fluid approximation. */
  double massive_fluid_k_scale; /* Delay of the massive fluid switch per k, Mpc. */
  double massive_fluid_max_a; /* Skip a switch that would occur too near today. */
  double nonrelativistic_am; /* a m/T for restricting slow momentum hierarchies. */
  size_t initial_unresolved_limit; /* Resolve the last few bins at initialization. */
  double massive_resolution_am; /* a m/(q T) for resolving a momentum bin. */
  double massive_horizon_fraction; /* Fraction of q eta at the nonrelativistic transition. */
  double very_heavy_mass_ratio; /* Mass/temperature threshold for highly damped transfers. */
  double very_heavy_multiplier; /* Extra high-precision moments for very heavy species. */
  double tight_coupling_high_k_eta; /* Present-day k eta separating the release criteria. */
  double tight_coupling_high_k_factor; /* High-k mean free path factor in CAMB. */
} camb_hierarchy_policy_t;

typedef struct {
  double k_min_mpc_inv; /* Low-frequency endpoint of the dense power-law grid. */
  double k_max_mpc_inv; /* High-frequency endpoint, k eta_0 close to 18000. */
  unsigned k_nodes; /* Power-law or checkpoint nodes for dense angular predictions. */
  unsigned lens_lmax; /* Minimum input multipole for dense lens remapping. */
  unsigned limber_phi_lmin; /* First approximate lensing multipole on the dense grid. */
  double linear_start_phase; /* k times sound-source distance at the start of uniform spacing. */
  double linear_end_factor; /* End of the linear grid as a multiple of the requested lmax. */
  double low_log_weight; /* Phase length per log k below the acoustic range. */
  double high_log_weight; /* Phase length per log k above the acoustic range. */
  double max_template_deflection; /* CAMB rejection limit for the extrapolated deflection power. */
} cmb_projection_policy_t;

/* Grouped numerical, algorithm, and runtime policies. The solver policy
 * remains mutable because model_inputs_t updates its production level at
 * runtime.
 */
/* Worker and watchdog settings for one checkpoint session. */
typedef struct {
  int32_t workers; /* Default worker-process count. */
  int32_t timeout; /* Per-task watchdog timeout, seconds. */
  const char *priority; /* Requested worker process priority. */
  const char *enforcement; /* Platform mechanism enforcing resource limits. */
} resource_policy_t;

typedef struct {
  /* Recombination handoff and integration guards. */
  const struct {
    double handoff_temperature_k; /* H temperature at handoff to late evolution, K. */
    double max_initial_temperature_k; /* Maximum valid starting temperature, K. */
    double helium_handoff_temperature_k; /* He evolution handoff temperature, K. */
    double max_he_neutral; /* Maximum neutral-helium fraction at handoff. */
    double max_h_neutral; /* Maximum neutral-hydrogen fraction at handoff. */
    double max_heiii_charge; /* Maximum He III charge-state fraction at handoff. */
    double freeze_helium_charge; /* He charge fraction below which evolution freezes. */
    double default_rtol; /* Default relative tolerance for recombination integration. */
    double min_rtol; /* Smallest permitted relative integration tolerance. */
    double max_rtol; /* Largest permitted relative integration tolerance. */
    double max_log_step; /* Maximum step in the logarithmic integration coordinate. */
    size_t max_step_attempts; /* Maximum attempted adaptive integration steps. */
    double sdirk_gamma; /* L-stable SDIRK parameter 1 - 1/sqrt(2). */
    double step_safety; /* Adaptive step safety factor (0.9). */
    double step_min_scale; /* Minimum adaptive step shrink ratio (0.2). */
    double step_max_scale; /* Maximum adaptive step growth ratio (2.0). */
    double jacobian_tolerance_eps; /* Root-solve eps multiplier (64). */
    size_t newton_max_iterations; /* Maximum SDIRK stage Newton steps. */
    double max_helium_fraction; /* Upper helium mass fraction guard (0.5). */
  } recombination;

  /* Numerical accuracy and acceptance thresholds. */
  const struct {
    double min_tolerance_eps; /* Minimum ODE rtol in DBL_EPSILON units. */
    double constraint_floor; /* Absolute floor for the Friedmann residual limit. */
    double constraint_tol_factor; /* Multiplier on rtol for the constraint limit. */
    double production_constraint; /* Additional absolute production residual limit. */
    double pivot_log_residual; /* Maximum absolute log pivot-ratio residual. */
    double event_residual; /* Maximum terminal-event residual. */
    double gr_ratio_residual; /* Maximum relative GR WKB/horizon/normalization residual. */
    double gr_pivot_efolds_error; /* Maximum GR pivot remaining-e-fold error. */
    double wronskian_production; /* Production limit on canonical Wronskian residual. */
    double wronskian_smoke; /* Smoke-test limit on canonical Wronskian residual. */
    double freeze_production; /* Production limit on relative LQC power freeze-out change. */
    double freeze_smoke; /* Smoke-test limit on relative LQC power freeze-out change. */
    double freeze_gr; /* Limit on relative GR power freeze-out change. */
  } quality;

  /* Refinement comparison limits. */
  const struct {
    double power; /* Accepted relative change in power-spectrum outputs. */
    double objective; /* Accepted relative change in the objective value. */
    double vacuum; /* Accepted relative change in vacuum initial data. */
    double efolds; /* Accepted absolute change in e-fold quantities. */
    double conformal; /* Accepted relative change in conformal-time quantities. */
    double first_divisor; /* Divisor applied to the first refinement rtol. */
    double tight_divisor; /* Divisor applied to the tightest refinement rtol. */
  } refinement;

  /* Spectrum support and convergence conventions. */
  const struct {
    double scalar_amplitude; /* Dimensionless scalar amplitude A_s at the pivot. */
    double min_k_mpc; /* Lower supported physical wavenumber, Mpc^-1. */
    double max_k_mpc; /* Upper supported physical wavenumber, Mpc^-1. */
    double nominal_change; /* Relative convergence screen for nominal grids. */
    double angular_grid_change; /* Relative convergence screen for angular grids. */
    double calibration_min; /* Lower standard-normal calibration integration bound. */
    double calibration_step; /* Standard-normal calibration grid spacing. */
  } spectrum;

  /* Nonlinear matter-power calculation controls. */
  const struct {
    size_t distance_intervals; /* Samples used in the distance integral. */
    size_t root_iterations; /* Maximum iterations in nonlinear-scale root solves. */
    size_t variance_samples; /* Samples for the smoothed variance integral. */
    double distance_relative_tolerance; /* Relative convergence target for distance integration. */
    double gaussian_exponent_cutoff; /* Positive exponent magnitude cutoff for Gaussian underflow. */
    double log_radius_min; /* Lower bound of the logarithmic smoothing-radius search. */
    double log_radius_max; /* Upper bound of the logarithmic smoothing-radius search. */
    double variance_tolerance; /* Relative tolerance for the variance integral. */
    double log_radius_boundary_margin; /* Safety margin from search-radius boundaries. */
    double omega_m_transition; /* Matter-density threshold for approximation switching. */
    double linear_k_transition; /* Wavenumber threshold for linear-regime switching, h/Mpc. */
  } halofit;

  const camb_hierarchy_policy_t camb_hierarchy;
  const cmb_projection_policy_t cmb_projection;

  /* CAMB evolution and approximation thresholds. */
  const struct {
    size_t max_rk4_steps; /* Maximum requested RK4 integration steps. */
    size_t max_angular_steps; /* Maximum angular-integration/recurrence steps. */
    size_t default_angular_step_factor; /* Factor used to estimate default angular steps. */
    size_t default_angular_step_offset; /* Additive term in default angular-step estimate. */
    size_t min_angular_step_factor; /* Minimum angular resolution factor. */
    size_t max_bessel_ell; /* Maximum multipole supported by spherical-Bessel routines. */
    double bessel_tail_widths; /* Airy widths retained beyond the turning point. */
    size_t bessel_series_terms; /* Terms retained in the small-argument Bessel series. */
    size_t bessel_recurrence_fixed_margin; /* Fixed safety margin for Bessel recurrence start. */
    size_t bessel_recurrence_ell_margin_factor; /* Multiplicative ell-dependent recurrence margin. */
    double bias_grid_residual_relative_tolerance; /* Relative residual limit for bias-grid solves. */
    double bessel_small_argument_threshold; /* x threshold for small-argument Bessel handling. */
    double bessel_recurrence_rescale_limit; /* Recurrence magnitude triggering rescaling. */
    double bessel_recurrence_rescale_factor; /* Factor applied when rescaling the recurrence. */
    double max_today_k_eta; /* Maximum accepted k*eta_0 for present-time approximations. */
    double neutrino_mass_series_transition; /* Dimensionless transition for neutrino-mass series. */
    double matter_window_series_transition; /* Transition for the matter-window series. */
    double lensing_series_transition; /* Transition for the lensing series approximation. */
    double bessel_series_transition; /* x threshold separating Bessel-series regimes. */
    double source_minimum_distance; /* Minimum distance retained in source calculations. */
    double projection_today_margin; /* Present-time margin used by projection cutoffs. */
    double tight_coupling_k_factor; /* k*eta factor in tight-coupling validity tests. */
    double tight_coupling_ratio_fast; /* Fast-mode tight-coupling ratio threshold. */
    double tight_coupling_ratio_slow; /* Slow-mode tight-coupling ratio threshold. */
    double tight_coupling_opacity_factor; /* Opacity multiplier in tight-coupling checks. */
    double tight_coupling_eta_factor; /* Conformal-time multiplier in tight-coupling checks. */
    double tight_coupling_release_k_factor; /* k/opacity factor for releasing tight coupling. */
    double rk4_step_fraction; /* Maximum RK4 step as a fraction of the local timescale. */
    double line_hierarchy_step_fraction; /* Step fraction for the line-of-sight hierarchy. */
    double dark_energy_ppf_threshold; /* Equation-of-state threshold for PPF activation. */
    double dark_energy_ppf_transition; /* PPF transition scale in its dimensionless variable. */
    double dark_energy_ppf_cutoff_squared; /* Squared PPF cutoff for the transition function. */
    double dark_energy_minimum_enthalpy; /* Minimum enthalpy retained in dark-energy evolution. */
    double reionization_start_xe; /* Ionized-fraction threshold for reionization handling. */
    double source_lensing_min_distance; /* Minimum lensing-source distance retained. */
    double source_lensing_earliest_a; /* Earliest scale factor included in source lensing. */
    double hmcode_growth_initial_a; /* Initial scale factor for HMcode growth. */
    double hmcode_growth_max_log_step; /* Max log(a) step in HMcode growth. */
    size_t hmcode_nfw_terms; /* Chebyshev/series terms for NFW transform. */
    double hmcode_nfw_tail_start; /* Large-c u cutoff in NFW transform. */
    double hmcode_nfw_max_log_step; /* Max NFW quadrature log step. */
    double hmcode_nfw_small_mass_u; /* Small-u Taylor cutoff in NFW transform. */
    double hmcode_min_concentration; /* Lower halo concentration clamp. */
    double hmcode_min_damping; /* Minimum HMcode 2-halo damping factor. */
    double hmcode_max_damping; /* Maximum HMcode 2-halo damping factor. */
    double hmcode_tophat_tolerance; /* Adaptive displacement grid rel tol. */
    size_t hmcode_tophat_initial_cells; /* Initial cells in displacement integral. */
    size_t hmcode_tophat_max_cells; /* Maximum cells in displacement integral. */
    size_t hmcode_growth_panels; /* Simpson panels for Dolag growth integral. */
    double hmcode_min_halo_mass; /* Minimum HMcode halo mass, Msun/h. */
    double hmcode_max_halo_mass; /* Maximum HMcode halo mass, Msun/h. */
    double hmcode_wiggle_k_min; /* Minimum k for HMcode wiggle filter, h/Mpc. */
    double hmcode_wiggle_k_max; /* Maximum k for HMcode wiggle filter, h/Mpc. */
    double hmcode_wiggle_width; /* Log Gaussian width for HMcode wiggle filter. */
    double second_order_singularity_tol; /* Pole proximity guard in 2nd-order. */
    double second_order_angular_tol; /* Romberg tolerance for angular integral. */
    double second_order_angular_norm; /* Angular integral normalization (98). */
    double second_order_series_limit; /* Low-r split for 2nd-order radial int. */
    double second_order_rel_tol; /* Relative radial Romberg tolerance (1e-5). */
    unsigned second_order_mid_romberg_steps; /* Mid-region Romberg limit (20). */
    double second_order_low_k_cutoff; /* Low-k bypass threshold (1e-3 h/Mpc). */
    double second_order_k_window_factor; /* Upper k integration ratio (300). */
    double second_order_max_epsilon; /* Maximum pole padding epsilon (0.5). */
  } camb_numerical;

  /* CAMB neutrino table and momentum-grid controls. */
  const struct {
    int mass_bisection_iterations; /* Iterations for CAMB mass-density inversion. */
    double minimum_massive_density_ratio; /* Resolve mass above the radiation floor. */
    size_t thermal_node_count; /* Number of nodes in the thermal background table. */
    size_t momentum_step_count; /* Number of steps in the momentum integration grid. */
    double momentum_grid_step; /* Momentum-grid spacing in the dimensionless variable. */
    double thermal_grid_min; /* First mass/temperature ratio in the table. */
    double thermal_grid_step; /* Spacing in the mass/temperature ratio table. */
    double relativistic_series_limit; /* m/T boundary below which the relativistic series is used. */
    double nonrelativistic_series_limit; /* m/T boundary above which the nonrelativistic series is used. */
    double accuracy_scale; /* Multiplier mapping accuracy param to q count. */
    double momentum_window_base; /* Base q_max in CAMB momentum integration. */
    double momentum_window_divisor; /* Count divisor expanding q_max. */
  } camb_neutrino;

  /* CMB history and reionization controls. */
  const struct {
    size_t standard_node_count; /* Nodes in the standard CMB history grid. */
    size_t reionization_iterations; /* Maximum reionization optical-depth iterations. */
    size_t early_prefix_count; /* Early-time nodes retained for dense calculations. */
    size_t nonlinear_epoch_count; /* Number of epochs sampled for nonlinear corrections. */
    double reionization_tau_tolerance; /* Convergence tolerance for optical depth. */
    double reionization_start_a; /* Scale factor at which reionization begins. */
    double spin_evolution_start_a; /* Scale factor where 21-cm spin evolution starts. */
    double nonlinear_start_redshift; /* Redshift above which nonlinear corrections start. */
    double nonlinear_high_accuracy_redshift; /* Early limit at high accuracy. */
    double nonlinear_high_accuracy_boost; /* CAMB boost for extending the redshift range. */
    double reionization_width_factor; /* Multiplier converting width to reionization duration. */
    double reionization_max_z; /* Maximum redshift searched for reionization. */
    double initial_recombination_a; /* Initial scale factor for recombination history. */
    double minimum_initial_a; /* Minimum allowed initial scale factor. */
    double helium_second_transition_z; /* Redshift of the second helium transition. */
    double helium_second_transition_width; /* Redshift width of that helium transition. */
    double exp_reionization_extent_norm; /* Opt-depth decay factor (1e4). */
    double exp_reionization_offset_min; /* Minimum positive offset (1e-6). */
    double helium_window_sigmas; /* Width cutoff multiplier for He II transition. */
    double window_scan_sigmas; /* Source-window support half-width in sigmas. */
  } cmb_history;

  /* Low-multipole likelihood settings. */
  const struct {
    double commander_edge_sigma; /* Sigma distance used to classify Commander bin edges. */
    double bin_edge_tolerance; /* Relative tolerance for likelihood bin-edge matching. */
    double commander_step; /* Commander table spacing in exact float precision. */
  } planck_low;

  /* Saha-equilibrium solver settings. */
  const struct {
    size_t bisection_iterations; /* Maximum iterations for the Saha root solve. */
  } saha;

  /* LQC background and perturbation controls. */
  struct {
    double background_root_width; /* Final bracket width for background roots. */
    double mode_root_width; /* Final bracket width for mode-event roots. */
    double mode_sample_time_tolerance; /* Allowed time-coordinate error when sampling modes. */
    double bounce_field_min; /* Lower field bound for locating the bounce. */
    double bounce_field_max; /* Upper field bound for locating the bounce. */
    double bounce_fraction; /* Fractional endpoint used for the bounce integration segment. */
    double bounce_time_limit; /* Maximum integration time for the bounce segment. */
    double conformal_time_limit; /* Maximum conformal-time span for the pre-inflation segment. */
    double split_efolds; /* E-fold coordinate separating pre-inflation and inflation segments. */
    double end_efolds_limit; /* Upper e-fold limit for background integration. */
    double onset_efolds_max; /* Upper bound when locating inflation onset. */
    double late_efolds_margin; /* Margin beyond onset for the late background segment. */
    double inflation_max_step; /* Maximum adaptive step during inflation. */
    double gr_initial_field; /* Initial field value for the GR comparison evolution. */
    double gr_minimum_start_efolds; /* Minimum GR evolution span before WKB sampling. */
    double gr_wkb_half_width; /* Half-width of the GR WKB finite-difference stencil. */
    double gr_wkb_full_width; /* Full finite-difference divisor for the GR WKB estimate. */
    double mode_atol_factor; /* Multiplier converting mode rtol to mode atol. */
    double mode_early_duration; /* Initial early-time duration used for mode integration. */
    double mode_phase_step; /* Maximum phase advance per mode integration step. */
    double mode_prod_step; /* Maximum production-profile mode step. */
    double mode_smoke_step; /* Maximum smoke-profile mode step. */
    double mode_inflation_step; /* Maximum mode step during inflation. */
    double matching_efolds_before_onset; /* Matching point offset before inflation onset. */
    double freeze_onset[2]; /* Freeze-out sample offsets from onset, in e-folds. */
    double freeze_crossing [2]; /* Freeze-out sample offsets from horizon crossing, in e-folds. */
    size_t root_iterations; /* Maximum iterations for solver root searches. */
    size_t max_records; /* Maximum stored integration records. */
    size_t max_mode_grid; /* Maximum allocated mode-grid points. */
    size_t frequency_intervals; /* Intervals in the frequency-sampling grid. */
    size_t production_intervals; /* Production-profile integration intervals. */
    size_t smoke_intervals; /* Smoke-profile integration intervals. */
    size_t production_early; /* Early-time intervals in production mode. */
    size_t smoke_early; /* Early-time intervals in smoke mode. */
    int production_level; /* Production-profile refinement/quadrature level. */
    int smoke_level; /* Smoke-profile refinement/quadrature level. */
    double bounce_atol_scale [5]; /* Component-wise absolute-tolerance scales at the bounce. */
    double pre_atol_scale [4]; /* Component-wise absolute-tolerance scales before inflation. */
    double inflation_atol_scale [3]; /* Component-wise absolute-tolerance scales during inflation. */
    double default_atol_factor; /* Scalar factor mapping tol to default atol. */
    double reheating_end_tolerance; /* Reheating matching tolerance (1e-12). */
  } solver;

  /* DOP853 adaptive-step controller parameters. */
  const struct {
    double error_correction; /* Correction applied to the estimated local error. */
    double initial_norm_floor; /* Floor for the initial-step state norm. */
    double initial_fallback; /* Fallback initial step when step estimation is singular. */
    double initial_scale; /* Scale factor in the initial-step estimate. */
    double derivative_floor; /* Floor for the derivative norm in step estimation. */
    double small_step_factor; /* Threshold factor for the small-interval branch. */
    double exponent; /* Error-controller exponent (1/8 for order-eight control). */
    double initial_growth; /* Maximum initial-step growth factor. */
    double min_step_ulps; /* Minimum allowed step in time-coordinate ULPs. */
    double max_growth; /* Maximum step-size increase per accepted step. */
    double safety; /* Safety multiplier applied to the proposed step. */
    double min_shrink; /* Minimum shrink factor after a rejected step. */
    double event_ulps; /* Event-bracketing precision in time-coordinate ULPs. */
    double gr_max_step; /* Maximum step for the GR mode integration. */
    size_t initial_capacity; /* Initial allocation capacity for dense records. */
  } dop853;

  /* Vacuum-search controls. */
  const struct {
    int max_iterations; /* Maximum simplex iterations. */
    double coordinate_tolerance; /* Convergence tolerance in scaled coordinates. */
    double objective_tolerance; /* Convergence tolerance in the objective value. */
    double success_ceiling; /* Largest objective value treated as a successful result. */
    double rejection_penalty; /* Objective returned for rejected/out-of-domain points. */
    double max_real; /* Absolute bound for real search coordinates. */
    double max_log_frequency; /* Upper bound for log-frequency coordinates. */
    double relative_simplex; /* Initial simplex displacement for nonzero coordinates. */
    double zero_simplex; /* Initial simplex displacement for zero coordinates. */
    double starts[8]; /* Four initial 2D start points, stored as x,y pairs. */
    double reflect_alpha; /* Nelder-Mead reflection primary weight (2.0). */
    double reflect_beta; /* Nelder-Mead reflection secondary weight (-1.0). */
    double expand_alpha; /* Nelder-Mead expansion primary weight (3.0). */
    double expand_beta; /* Nelder-Mead expansion secondary weight (-2.0). */
    double contract_alpha; /* Nelder-Mead contraction primary weight (1.5). */
    double contract_beta; /* Nelder-Mead contraction secondary weight (-0.5). */
    double shrink_alpha; /* Nelder-Mead shrink primary weight (0.5). */
    double shrink_beta; /* Nelder-Mead shrink secondary weight (0.5). */
  } vacuum;

  /* Deterministic work-estimation weights. */
  const struct {
    double background_weight; /* Relative scheduling weight for background work. */
    double gr_weight; /* Relative scheduling weight for GR mode work. */
    double gr_reference_depth; /* Reference GR depth used to scale work estimates. */
    double reference_tolerance; /* Reference integration tolerance for cost estimates. */
    double tolerance_exponent; /* Exponent mapping tolerance to estimated work. */
    double pivot_factor; /* Work scaling factor for pivot-dependent calculations. */
    double reference_duration; /* Reference duration used in cost normalization. */
    double frequency_weight; /* Relative weight of frequency-grid work. */
    double frequency_exponent; /* Exponent applied to frequency count in cost estimates. */
    double scalar_weight; /* Relative weight of scalar-mode work. */
  } scheduling;

  /* Fixed quadrature nodes and momentum-bin edges. */
  const struct {
    double gauss_nodes [GAUSS_HALF_NODES]; /* Positive 8-point Gauss-Legendre nodes. */
    double gauss_weights[GAUSS_HALF_NODES]; /* Weights paired with gauss_nodes. */
    double neutrino_edges[NEUTRINO_SEGMENTS + 1]; /* Dimensionless momentum-bin edges. */
  } quadrature;

  /* Late-time integration-grid limits. */
  const struct {
    double minimum_scale_factor; /* Smallest supported late-time scale factor. */
    double maximum_cell_ratio; /* Maximum adjacent scale-factor cell ratio. */
    double maximum_thermo_log_step; /* Maximum thermodynamics step in log(scale factor). */
    double min_hubble; /* Minimum supported H0, km/s/Mpc. */
    double max_hubble; /* Maximum supported H0, km/s/Mpc. */
    double max_density; /* Maximum supported omega_b / omega_c. */
    double min_temperature; /* Minimum supported T_CMB, K. */
    double max_temperature; /* Maximum supported T_CMB, K. */
    double max_neff; /* Maximum supported N_eff. */
    double max_sum_mnu; /* Maximum supported neutrino mass sum, eV. */
    double min_massive_neff; /* Minimum N_eff required for massive nu. */
    double max_helium_y; /* Maximum supported helium mass fraction. */
    double lambda_flatness_eps_margin; /* DBL_EPSILON margin for flat Omega_L. */
    double default_sigma_radius_mpc_h; /* Default sigma_R radius (8 Mpc/h). */
    unsigned default_k_nodes; /* Default nonlinear k sample count (33). */
    unsigned default_low_lmax; /* Fallback low lmax when planck_low off. */
  } late_grid;

  /* Angular transfer, Planck calibration, and derived validation limits. */
  const struct {
    double angular_eps_margin; /* DBL_EPSILON factor for angular parity check. */
    double derived_positivity_tol; /* Cauchy-Schwarz & parity check rel tol (1e-12). */
    double default_calibration_lmax_step; /* Default refinement background time. */
    double default_background_time; /* Fallback duration in refinement plan. */
  } validation;

  /* Workflow runtime timeouts, delays, and CLI bounds. */
  const struct {
    int poll_sleep_ms; /* Worker-pool queue poll interval, ms. */
    int reap_sleep_ms; /* Worker-pool exit wait interval, ms. */
    double shutdown_grace_seconds; /* Grace period before killing workers, s. */
    unsigned dispatch_max_timeout_ms; /* Max single dispatch_next wait, ms. */
    unsigned dispatch_poll_ms; /* Parent run dispatch wait slice, ms. */
    double default_io_budget_fraction; /* Worker-pool scheduling IO budget. */
    unsigned default_thermo_nodes; /* Default thermo CLI node count (2001). */
    double default_thermo_amin; /* Default thermo CLI min scale factor. */
    double min_thermo_amin; /* Minimum allowed thermo amin CLI input. */
    unsigned default_recomb_nodes; /* Default recomb CLI node count (12001). */
    double default_recomb_amin; /* Default recomb CLI min scale factor. */
    double default_recomb_helium_y; /* Default recomb CLI helium fraction. */
    uint64_t max_target_id_cli; /* Maximum target ID on CLI (1e9). */
  } workflow;

  /* Internal self-check fixture inputs and pass tolerances. */
  const struct {
    double late_a_grid[4]; /* Test scale-factor samples in late_check. */
    double late_thermo_temp_k; /* Constant baryon T used in late_check. */
    double late_distance_tol; /* Maximum relative distance error in late_check. */
    double late_thermo_tol; /* Maximum relative thermo error in late_check. */
    double late_massive_tol; /* Maximum massive-nu error in late_check. */
    double late_check_massive_early_a; /* Relativistic endpoint of the massive-neutrino check. */
    double angular_test_k[5]; /* Sample k array in observation_check. */
    double angular_test_observed[2]; /* Observed values in obs self-check. */
    double angular_test_predicted[2]; /* Predicted values in obs self-check. */
    double angular_test_scalar_power; /* Primary scalar power fixture. */
    double angular_test_tensor_power; /* Primary tensor power fixture. */
    double angular_test_gr_scalar; /* GR scalar power fixture. */
    double angular_test_gr_tensor; /* GR tensor power fixture. */
    double angular_test_transfer[5]; /* Transfer node fixture weights. */
    double angular_test_tt_w0; /* Expected TT tensor weight. */
    double angular_test_ee_w; /* Expected EE scalar/tensor weight. */
    double angular_test_bb_w; /* Expected BB tensor weight. */
    double angular_test_te_w; /* Expected TE tensor weight. */
    double angular_test_rel_tol; /* Relative error tolerance in obs_check. */
    double angular_test_cal_tol; /* Calibration error tolerance in obs_check. */
    double spectrum_test_gr_base; /* GR base offset in selection_check. */
    double spectrum_test_gr_scalar; /* GR scalar fixture in selection_check. */
    double spectrum_test_gr_tensor; /* GR tensor fixture in selection_check. */
    double spectrum_test_mode_s; /* Mode scalar fixture in selection_check. */
    double spectrum_test_mode_t; /* Mode tensor fixture in selection_check. */
    double spectrum_test_scale_s; /* Scalar perturbation scale (1.00001). */
    double spectrum_test_scale_gr; /* GR perturbation scale (1.00002). */
    double spectrum_test_tol; /* Relative assertion tolerance (1e-12). */
    double derived_test_scalar_pivot; /* Pivot fixture (1e-9). */
    double derived_test_scalar_high; /* High-k fixture (1e-11). */
    double derived_test_tensor_high; /* Tensor fixture (2e-11). */
    double derived_test_tilt; /* Tilt fixture (0.96). */
    unsigned derived_test_deps; /* Dependency count fixture (1394). */
    double derived_test_row_tt; /* Angular row TT fixture (.01). */
    double derived_test_row_ee; /* Angular row EE fixture (.02). */
  } self_check;

  const struct {
    double expansion_factors [EXPANSION_COUNT]; /* Dimensionless expansion-factor study grid. */
    double vacuum_windows[WINDOW_COUNT]; /* Fractions of the vacuum interval. */
    tolerance_t production_tolerances [TOLERANCE_COUNT]; /* Background/mode ODE rtol pairs. */
    double gr_depths[3]; /* GR reference-evolution depths, e-folds. */
    const double gr_freeze_efolds [3]; /* Freeze-out sample offsets after crossing, e-folds. */
    const double representative_modes [3]; /* Representative k samples in the study convention. */
  } ranges;

  const resource_policy_t resource;

} policy_constants_t;
extern policy_constants_t policy_constants;

/* =========================================================================
 * LQC-specific parameters and study settings
 * =========================================================================
 *
 * lqc_study_t contains only assumptions/calibrations that are not accepted
 * physical constants or external reference data. Model-input serialization
 * order is defined separately in model_inputs.h.
 */
/* LQC model choices and internal calibration parameters. These are not
 * accepted physical constants or observational reference inputs.
 */
typedef struct {
  double critical_density; /* Effective LQC bounce density rho_c, model units. */
  double potential_amplitude; /* A in the study's V(phi)=A*tanh^2(b*phi) potential. */
  double potential_steepness; /* b in the study potential, inverse reduced-Planck units. */
  double reference_pivot_simulation; /* Fiducial pivot in simulation units. */
  double matter_reheating_temperature_gev; /* Assumed matter-like reheating temperature, GeV. */
} lqc_study_t;
extern lqc_study_t lqc_study_values;

EXPORT_API int science_abi(void);
#endif
