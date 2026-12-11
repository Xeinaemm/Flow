#ifndef CONSTANTS_H
#define CONSTANTS_H

#include <helpers/real.h>
#include <stddef.h>
#include <stdint.h>

/** @file
 * Fixed inputs and calibrated coefficients grouped by the calculation that uses them.
 * Variable-input relations are in equations.h. Table initializers have typed,
 * read-only storage in the modules that index them.
 */

/** @defgroup flow_constants Constants by domain
 * Central values use SI definitions and CODATA 2022 where applicable.
 * See https://physics.nist.gov/cuu/Constants/ for physical units and uncertainties.
 * Guard digits determine binary128 rounding. CAMB fits retain their reference precision.
 */

/** @defgroup constants_units Physical constants and units
 * @ingroup flow_constants
 * @{
 */

/** Preserve the binary32 rounding of calibrated CAMB inputs at the point of conversion.
 * @param value Unsuffixed decimal floating-point token from a reference table.
 * @return Value rounded to binary32 and widened to real_t.
 */
#define CAMB_SAMPLE_C(value) ((real_t)value##f)

/** @name Mathematical constants
 * Mathematical constants include guard digits for binary128 rounding.
 * @{
 */
#define MATH_PI REAL_C(3.1415926535897932384626433832795028841972) /**< Archimedes' constant. */
#define MATH_EIGHT_PI REAL_C(25.132741228718345907701147066236023073577) /**< Circle ratio multiplied by 8 (8*pi). */
#define MATH_FOUR_PI REAL_C(12.566370614359172953850573533118011536789) /**< Solid angle of a full sphere, steradians. */
#define MATH_TWO_PI REAL_C(6.2831853071795864769252867665590057683943) /**< Circle circumference to radius ratio (2*pi). */
#define MATH_HALF_PI REAL_C(1.5707963267948966192313216916397514420986) /**< Right angle in radians (pi/2). */
#define MATH_QUARTER_PI REAL_C(0.78539816339744830961566084581987572104929) /**< Eighth-turn angle in radians (pi/4). */
#define MATH_EIGHTH_PI REAL_C(0.39269908169872415480783042290993786052465) /**< Sixteenth-turn angle in radians (pi/8). */
#define MATH_SQRT_PI REAL_C(1.7724538509055160272981674833411451827975) /**< Numerical approximation to sqrt(pi). */
#define MATH_SQRT_TWO_PI REAL_C(2.5066282746310005024157652848110452530070) /**< Numerical approximation to sqrt(2*pi). */
#define MATH_SQRT_HALF_PI REAL_C(1.2533141373155002512078826424055226265035) /**< Numerical approximation to sqrt(pi/2). */
#define MATH_PI_SQUARED REAL_C(9.8696044010893586188344909998761511353137) /**< Numerical approximation to pi*pi. */
#define MATH_TWO_PI_SQUARED REAL_C(19.739208802178717237668981999752302270627) /**< Numerical approximation to 2*pi*pi. */
#define MATH_TWELVE_PI_TWO_THIRDS REAL_C(11.243134665607636334384527644369197366910) /**< Numerical approximation to (12*pi)^(2/3). */
#define MATH_LN_TWO_PI REAL_C(1.8378770664093454835606594728112352797228) /**< Natural logarithm ln(2*pi). */
#define MATH_LN_TWO REAL_C(0.69314718055994530941723212145817656807550) /**< Natural logarithm ln(2). */
#define MATH_SQRT_THREE REAL_C(1.7320508075688772935274463415058723669428) /**< Principal square root sqrt(3). */
#define MATH_E REAL_C(2.7182818284590452353602874713526624977572) /**< Euler's number exp(1). */
/** @} */

/** @name SI quantities and unit conversions
 * @{
 */
#define LIGHT_SPEED_M_S REAL_C(299792458.) /**< Exact SI speed of light, m s^-1. */
#define SECONDS_PER_MPC REAL_C(1.0292712505433900138054633641905933506612e14) /**< Light travel time for one megaparsec, s Mpc^-1. */
#define WAVENUMBER_TO_K_M REAL_C(1.4387768775039338021466716015439115951990e-2) /**< Photon energy per wavenumber hc / k_B, K m. */
#define LIGHT_SPEED_KM_S (LIGHT_SPEED_M_S / METERS_PER_KM) /**< Speed of light c converted exactly to km/s. */
#define BOLTZMANN_J_K REAL_C(1.380649e-23) /**< Boltzmann constant k_B, J/K (exact SI value). */
#define PLANCK_CONSTANT_J_S REAL_C(6.62607015e-34) /**< Planck constant h, J s (exact SI value). */
#define REDUCED_PLANCK_CONSTANT_J_S REAL_C(1.0545718176461563912624280033022807447228e-34) /**< Reduced Planck constant h/(2*pi), J s. */
#define ELECTRONVOLT_J REAL_C(1.602176634e-19) /**< One electronvolt in joules (exact). */
#define PROTON_MASS_KG REAL_C(1.67262192595e-27) /**< Proton rest mass, kg (CODATA 2022). */
#define THOMSON_CROSS_SECTION_M2 REAL_C(6.6524587321e-29) /**< Thomson scattering cross-section, m^2. */
#define SECONDS_PER_GYR REAL_C(3.15576e16) /**< Seconds in one Julian gigayear (365.25 d/year). */
#define METERS_PER_KM REAL_C(1000.) /**< Exact meters per kilometer (1000). */
#define MICROKELVIN_PER_KELVIN REAL_C(1e6) /**< Microkelvins per kelvin (1e6). */
#define MILLIKELVIN_PER_KELVIN REAL_C(1000.) /**< Millikelvins per kelvin (1000). */
#define MEGAPARSEC_KM REAL_C(3.0856775814913672789139379577964716107319e19) /**< IAU 2015 B2, 10^3 × 648000 × 149597870700 / pi in km. */
/** @} */

/** @name Expansion rate and density normalization
 * @{
 */
#define REDUCED_PLANCK_MASS_MPC_INV REAL_C(3.8082085820047915152114073858471736883272e56) /**< sqrt(c^5 / (8 pi G hbar)) times SECONDS_PER_MPC, Mpc^-1. */
#define HUBBLE100_OVER_C_MPC_INV REAL_C(3.3356409519815204957557671447491851179258e-4) /**< H100 / c for H100 = 100 km s^-1 Mpc^-1, Mpc^-1. */
#define GRAVITATIONAL_DENSITY_FACTOR_MPC_INV2 REAL_C(3.3379501681608552965222698945440299748225e-7) /**< 3 (H100 / c)^2 multiplying physical density parameters, Mpc^-2. */
#define CRITICAL_DENSITY100_KG_M3 REAL_C(1.8783416169331675625133340339933381320018e-26) /**< 3 H100^2 / (8 pi G), kg m^-3. */
#define HUBBLE_100_KM_S_MPC REAL_C(100.) /**< Little-h reference scale, 100 km/s/Mpc. */
#define CRITICAL_DENSITY_MSUN_PER_MPC3_H2 REAL_C(2.775e11) /**< 3 H100^2/(8piG) in Msun/Mpc^3*h^-2. */
/** @} */

/** @name Radiation and gas thermodynamics
 * @{
 */
#define BARYON_THERMAL_FACTOR_K_INV REAL_C(9.1842583395997735262303622552691083052279e-14) /**< k_B / (m_p c^2), K^-1. */
#define COMPTON_TEMPERATURE_S_INV_K4 REAL_C(4.9146460685683000922664900708827697089966e-22) /**< 8 sigma_T a_R / (3 m_e c), s^-1 K^-4. */
#define COMPTON_TEMPERATURE_MPC_INV_K4 REAL_C(5.0585039049734495413905404030897827385234e-8) /**< Compton exchange per conformal Mpc before multiplying by a T^4, Mpc^-1 K^-4. */
#define RADIATION_J_M3_K4 REAL_C(7.5657332502800046477099790574307654875562e-16) /**< Blackbody energy coefficient a_R = pi^2 k_B^4 / (15 (hbar c)^3), J m^-3 K^-4. */
#define ELECTRON_SAHA_M_INV2_K_INV REAL_C(1.7998656489648823948880726580421105361605e14) /**< Free-electron Saha factor 2 pi m_e k_B / h^2, m^-2 K^-1. */
#define CMB_DEFAULT_TEMPERATURE_K REAL_C(2.7255) /**< Present CMB monopole reference, K (COBE/FIRAS). */
#define BARYON_PHOTON_SOUND_FACTOR REAL_C(.75) /**< 3/4 factor in baryon-photon R. */
#define BLACKBODY_TEMPERATURE_EXPONENT REAL_C(4.) /**< Temperature power of blackbody energy density. */
#define GAS_ADIABATIC_TEMPERATURE_INDEX REAL_RATIO(2, 3) /**< Gamma minus one for adiabatic compression. */
/** @} */

/** @} */

/** @defgroup constants_background Cosmological background
 * @ingroup flow_constants
 * @{
 */

/** @name Fiducial cosmology
 * @{
 */
#define PLANCK_HUBBLE REAL_C(67.4) /**< Present Hubble parameter H0, km/s/Mpc. */
#define PLANCK_OMEGA_B REAL_C(.0224) /**< Physical baryon density omega_b = Omega_b h^2. */
#define PLANCK_OMEGA_C REAL_C(.12) /**< Physical cold dark matter density omega_c = Omega_c h^2. */
#define PLANCK_OPTICAL_DEPTH REAL_C(.054) /**< Thomson scattering optical depth tau. */
#define PLANCK_NEUTRINO_MASS REAL_C(.06) /**< Total neutrino mass sum m_nu, eV. */
#define PLANCK_NEUTRINO_NUMBER REAL_C(3.046) /**< Effective neutrino species N_eff. */
#define PLANCK_HELIUM_Y REAL_C(.245) /**< Primordial helium mass fraction Y_p. */
#define PLANCK_TEMPERATURE REAL_C(2.7255) /**< Present CMB temperature T0, K. */
#define PLANCK_SCALAR_AMPLITUDE REAL_C(2.1e-9) /**< Dimensionless primordial curvature power at the pivot. */
#define PLANCK_SCALAR_INDEX REAL_C(.965) /**< Primordial scalar spectral index n_s. */
#define PLANCK_PIVOT_MPC REAL_C(.05) /**< Fiducial physical pivot wavenumber, Mpc^-1. */
#define PLANCK_RECOMBINATION_SCALE_FACTOR REAL_RATIO(1, 1091) /**< Fiducial last-scattering scale 1/1091. */
/** @} */

/** @name Expansion history and input bounds
 * @{
 */
#define BACKGROUND_MAX_NODES 20001 /**< Maximum late-time grid sample count. */
#define BACKGROUND_DEFAULT_NODES 2001u /**< Default CLI background sample count. */
#define BACKGROUND_START_A REAL_C(1.e-8) /**< Initial scale factor for the background CLI. */
#define BACKGROUND_MINIMUM_SCALE_FACTOR REAL_C(1e-12) /**< Smallest supported late-time scale factor. */
#define BACKGROUND_MAXIMUM_CELL_RATIO REAL_C(1.25) /**< Maximum adjacent scale-factor cell ratio. */
#define BACKGROUND_MIN_HUBBLE REAL_C(.01) /**< Minimum supported H0, km/s/Mpc. */
#define BACKGROUND_MAX_HUBBLE REAL_C(1000.) /**< Maximum supported H0, km/s/Mpc. */
#define BACKGROUND_MAX_DENSITY REAL_C(100.) /**< Maximum supported omega_b / omega_c. */
#define BACKGROUND_MIN_TEMPERATURE REAL_C(.1) /**< Minimum supported T_CMB, K. */
#define BACKGROUND_MAX_TEMPERATURE REAL_C(100.) /**< Maximum supported T_CMB, K. */
#define BACKGROUND_MAX_NEFF REAL_C(10.) /**< Maximum supported N_eff. */
#define BACKGROUND_MAX_SUM_MNU REAL_C(10.) /**< Maximum supported neutrino mass sum, eV. */
#define BACKGROUND_MIN_MASSIVE_NEFF REAL_C(1.) /**< Minimum N_eff required for massive nu. */
#define BACKGROUND_MAX_HELIUM_Y REAL_C(.5) /**< Maximum supported helium mass fraction. */
#define BACKGROUND_LAMBDA_FLATNESS_EPS_MARGIN REAL_C(32.) /**< REAL_EPSILON margin for flat Omega_L. */
/** @} */

/** @name Neutrino masses and relativistic species
 * @{
 */
#define NEUTRINO_PHOTON_DENSITY_RATIO REAL_C(2.2710731766023896339560454283357403332434e-1) /**< Energy ratio (7/8)(4/11)^(4/3) for one massless neutrino species. */
#define CAMB_DEFAULT_MASSIVE_SPECIES 1 /**< CAMB's default for positive mass sums. */
#define CAMB_ACTIVE_NEUTRINOS 3 /**< Thermally populated standard species. */
#define CAMB_PAIRED_NEUTRINOS 2 /**< First two masses share one momentum hierarchy. */
#define CAMB_MAX_NU_STATES 3 /**< Two active eigenstates and one sterile state. */
#define CAMB_NEUTRINO_MASS_BISECTION_ITERATIONS (REAL_MANT_DIG + 4) /**< Resolve the lightest mass from a hierarchy's total. */
#define CAMB_NEUTRINO_INVERSE_MASS_TOLERANCE REAL_C(1.e-6) /**< Absolute tolerance of the bracketed thermal mass inverse. */
#define CAMB_NEUTRINO_DENSITY_CUTOFF REAL_C(1.e-7) /**< Resolve input omega_nu h^2 above this floor. */
#define CAMB_NEUTRINO_MASS_FRACTION_TOLERANCE REAL_C(1.e-4) /**< Allowed error in the sum of input fractions. */
#define CAMB_NEUTRINO_SPECIES_ROUNDING REAL_C(1.e-6) /**< Offset before truncating a fractional species count. */
#define CAMB_NEUTRINO_INVERSE_SERIES_LIMIT REAL_C(1.005) /**< Density ratio below which the inverse relativistic series is used. */
#define CAMB_NEUTRINO_INVERSE_COLD_LIMIT REAL_C(4.) /**< Cold mass estimate above which CAMB applies a velocity correction. */
#define CAMB_NEUTRINO_HIERARCHY_MARGIN_EV REAL_C(1.e-4) /**< CAMB tolerance at the hierarchy minimum. */
#define CAMB_NEUTRINO_MINIMUM_MASS_RATIO REAL_C(1.e-3) /**< Retain a light state alongside heavier states. */
#define CAMB_NEUTRINO_MINIMUM_STERILE_NEFF REAL_C(1.e-6) /**< Minimum relativistic weight of a sterile state. */
#define NEUTRINO_TEMP_RATIO_CBRT REAL_C(0.71376585550360817067189999176266124759080) /**< T_nu/T_gamma = (4/11)^(1/3). */
#define NEUTRINO_STANDARD_NEFF REAL_C(3.044) /**< CAMB heating of three active species. */
#define NEUTRINO_DELTA21_EV2 REAL_C(7.54e-5) /**< Solar mass-squared splitting in CAMB. */
#define NEUTRINO_DELTA31_EV2 REAL_C(2.46e-3) /**< Absolute atmospheric mass-squared splitting. */
#define NEUTRINO_NORMAL_MIN_SUM_EV REAL_C(.06) /**< Lower limit for CAMB's normal mass hierarchy. */
#define NEUTRINO_NUMBER_INTEGRAL_I2 REAL_C(1.8030853547393914280996072422671749861475) /**< 3 zeta(3) / 2. */
/** @} */

/** @name Thermal neutrino moments and quadrature
 * Published CAMB neutrino quadrature and Fermi-Dirac asymptotic series.
 * @{
 */
#define CAMB_NEUTRINO_OPT_TIERS 3 /**< Optimized quadrature tiers (3,4,5). */
#define CAMB_NEUTRINO_MIN_BINS 3 /**< Smallest tabulated quadrature rule. */
#define CAMB_NEUTRINO_MAX_BINS (CAMB_NEUTRINO_MIN_BINS + CAMB_NEUTRINO_OPT_TIERS - 1) /**< Largest optimized rule, used for the fixed-size neutrino multipole arrays. */
#define CAMB_NEUTRINO_FERMI_DIRAC_INTEGRAL REAL_C(5.6821969769834755054590194068411314895674) /**< Integral of x^3/(exp(x)+1) over x>=0. */
#define CAMB_NEUTRINO_ZETA3 REAL_C(1.2020569031595942853997381615114499907650) /**< Riemann zeta(3). */
#define CAMB_NEUTRINO_ZETA5 REAL_C(1.0369277551433699263313654864570341680571) /**< Riemann zeta(5). */
#define CAMB_NEUTRINO_ZETA7 REAL_C(1.0083492773819228268397975498497967595999) /**< Riemann zeta(7). */
#define CAMB_NEUTRINO_FOUR_NODE_MASS REAL_C(600.) /**< Above this m/T_nu0 use at least four momentum nodes. */
#define CAMB_NEUTRINO_FIVE_NODE_MASS REAL_C(4300.) /**< Above this m/T_nu0 use at least five momentum nodes. */
/** Comoving momenta q/T for each tabulated neutrino rule. */
#define CAMB_NEUTRINO_OPTIMIZED_Q_VALUES \
  {{CAMB_SAMPLE_C(.913201), CAMB_SAMPLE_C(3.37517), CAMB_SAMPLE_C(7.79184), \
     CAMB_SAMPLE_C(0.), CAMB_SAMPLE_C(0.)}, \
    {REAL_C(.5802007037903776), REAL_C(2.2150938570691223), REAL_C(4.948032138986023), \
     REAL_C(9.65253759848097), 0.}, \
    {REAL_C(.4620995950854295), REAL_C(1.7331898360630928), REAL_C(3.7956972681313816), \
     REAL_C(7.2113928588584990), REAL_C(13.2665914595911080)}}
/** Momentum weights before Fermi–Dirac normalization. */
#define CAMB_NEUTRINO_OPTIMIZED_WEIGHT_VALUES \
  {{CAMB_SAMPLE_C(.0687359), CAMB_SAMPLE_C(3.31435), CAMB_SAMPLE_C(2.29911), \
     CAMB_SAMPLE_C(0.), CAMB_SAMPLE_C(0.)}, \
    {REAL_C(.0082119845039711), REAL_C(1.1143258498419168), REAL_C(3.6819104154615907), \
     REAL_C(.8777790167504481), 0.}, \
    {REAL_C(.0026946402277849193), REAL_C(.46041071394952310), REAL_C(2.9207114780286405), \
     REAL_C(2.1821643017186352), REAL_C(.11621584305889110)}}

/** Thermal background fits in massive_neutrinos.f90. Density and pressure use
 * the same transformed coordinate. The derivative uses its own lower limit. */
#define CAMB_NEUTRINO_RELATIVISTIC_SERIES_LIMIT REAL_C(.42) /**< Upper m/T for the density and pressure series. */
#define CAMB_NEUTRINO_DERIVATIVE_SERIES_LIMIT REAL_C(.3) /**< Upper m/T for the logarithmic derivative series. */
#define CAMB_NEUTRINO_NONRELATIVISTIC_SERIES_LIMIT REAL_C(70.) /**< Lower m/T for the inverse mass series. */
#define CAMB_NEUTRINO_FIT_CENTER REAL_C(5.422176684690383639250971559695359455166090) /**< Geometric mean of 0.42 and 70. */
#define CAMB_NEUTRINO_FIT_SCALE REAL_C(1.167926895219614361576630398381585497417823) /**< (70 + center) / (70 - center). */
#define CAMB_NEUTRINO_DERIVATIVE_CENTER REAL_C(4.582575694955840006588047193728008488984456) /**< Geometric mean of 0.3 and 70. */
#define CAMB_NEUTRINO_DERIVATIVE_SCALE REAL_C(1.140102602437757245526199345587604260802997) /**< Derivative coordinate normalization. */
#define CAMB_NEUTRINO_REL_LEADING REAL_C(.072372274030241265317056759435519742074542) /**< Leading relativistic mass correction, 5/(7 pi^2). */
#define CAMB_NEUTRINO_REL_DENSITY_FOURTH REAL_C(-.01872929199948838302) /**< Fourth-order density term. */
#define CAMB_NEUTRINO_REL_DENSITY_SIXTH REAL_C(.01831728681837861694) /**< Sixth-order density term. */
#define CAMB_NEUTRINO_REL_PRESSURE_FOURTH REAL_C(.01667044572156534468) /**< Fourth-order pressure term. */
#define CAMB_NEUTRINO_REL_PRESSURE_SIXTH REAL_C(-.02277471498716537868) /**< Sixth-order pressure term. */
#define CAMB_NEUTRINO_REL_DERIVATIVE_LOG REAL_C(.04399706676) /**< Fourth-order logarithmic term of d rho/d ln a. */
#define CAMB_NEUTRINO_REL_DERIVATIVE_FOURTH REAL_C(-.002970400378) /**< Fourth-order derivative term. */
#define CAMB_NEUTRINO_REL_DERIVATIVE_FIFTH REAL_C(-.029331377855) /**< Fifth-order derivative term. */
/** Ascending coefficients of the density fit after removing the cold asymptote. */
#define CAMB_NEUTRINO_DENSITY_FIT \
  {REAL_C(.7499710425926954249), REAL_C(.1188066888581748443), REAL_C(.1545077526625578401), \
   REAL_C(-.08378996019212282820), REAL_C(.02123075360029347963), REAL_C(-.002544964203886362908)}
/** Ascending coefficients of the pressure fit with its asymptotic denominator removed. */
#define CAMB_NEUTRINO_PRESSURE_FIT \
  {REAL_C(.9283417043601330798), REAL_C(.3156134695375645838), REAL_C(-.2435843189264263742), \
   REAL_C(-.02509793530357270000), REAL_C(.04067958090718486880), REAL_C(.002378742143669706002), \
   REAL_C(-.001965863329520473827)}
/** Ascending coefficients for the scaled logarithmic density derivative. */
#define CAMB_NEUTRINO_DERIVATIVE_FIT \
  {REAL_C(.5800497880734221123), REAL_C(.1801974470841860576), REAL_C(-.1602709049602861757), \
   REAL_C(.03167230341650149189), REAL_C(.01056591590995091534), REAL_C(-.003877662402660121861)}
#define CAMB_NEUTRINO_NR_ENERGY_COEFF REAL_C(1.5) /**< Rest-energy normalization multiplying zeta(3). */
#define CAMB_NEUTRINO_NR_KINETIC_COEFF REAL_C(7.5) /**< Leading kinetic moment multiplying zeta(5). */
#define CAMB_NEUTRINO_NR_HIGHER_COEFF REAL_C(59.0625) /**< Next energy moment multiplying zeta(7). */
#define CAMB_NEUTRINO_NR_PRESSURE_HIGHER_COEFF REAL_C(15.75) /**< Subleading pressure correction multiplying zeta(7). */
/** @} */

/** @name Massive neutrino fluid closure
 * Fits in CAMB NuFluidCoefficients and the large-k static limit.
 * @{
 */
#define CAMB_NEUTRINO_INVERSE_MOMENTUM2 REAL_C(.384422833) /**< Thermal mean of inverse squared momentum. */
#define CAMB_NEUTRINO_PRESSURE_SCALE REAL_C(.02702) /**< Pressure derivative fit scale. */
#define CAMB_NEUTRINO_PRESSURE_NUMERATOR REAL_C(6.6609) /**< Mass offset in the pressure fit numerator. */
#define CAMB_NEUTRINO_PRESSURE_DENOMINATOR REAL_C(.95242) /**< Mass offset in the pressure fit denominator. */
#define CAMB_NEUTRINO_SOUND_NUMERATOR REAL_C(2.80883) /**< Static susceptibility fit numerator. */
#define CAMB_NEUTRINO_SOUND_LINEAR REAL_C(1.40060) /**< Linear mass coefficient in the susceptibility fit. */
#define CAMB_NEUTRINO_SOUND_OFFSET REAL_C(16.25777) /**< Constant in the susceptibility denominator. */
#define CAMB_NEUTRINO_RELAXATION REAL_C(4.88474) /**< Stress relaxation rate per k at large a m/T. */
#define CAMB_NEUTRINO_RELAXATION_MASS2 REAL_C(70.) /**< Squared mass offset in the stress relaxation rate. */
#define CAMB_NEUTRINO_COMPRESSION REAL_C(1.25200) /**< Pressure flux response in the shear frame. */
#define CAMB_NEUTRINO_DAMPING_LINEAR REAL_C(9.1) /**< Background damping coefficient of w. */
#define CAMB_NEUTRINO_DAMPING_QUADRATIC REAL_C(9.3) /**< Background damping coefficient of -w². */
#define CAMB_NEUTRINO_MAX_RATE REAL_C(50.) /**< Static response rate in Hubble units per accuracy boost. */
#define CAMB_NEUTRINO_STATIC_LAG REAL_C(5.23) /**< Delay of the density response to the potential. */
#define CAMB_NEUTRINO_LAG_SOUND_SCALE REAL_C(10.) /**< Reduction of the lag per unit sound speed squared. */
#define CAMB_NEUTRINO_GROWTH_SOUND_SCALE REAL_C(6.) /**< Sound-speed correction to static growth. */
#define CAMB_NEUTRINO_GROWTH_INDEX REAL_C(.55) /**< Matter fraction exponent in the static growth estimate. */
/** @} */

/** @name Dark energy and the PPF transition
 * @{
 */
#define CAMB_DARK_ENERGY_PPF_THRESHOLD (-REAL_C(1.000001)) /**< Equation-of-state threshold for PPF activation. */
#define CAMB_DARK_ENERGY_TABLE_END_TOLERANCE REAL_C(1e-5) /**< CAMB tolerance on |a_last - 1|. */
#define CAMB_DARK_ENERGY_AXION_STIFF_LIMIT REAL_C(.9999) /**< Limiting w_n for unit effective sound speed. */
#define CAMB_DARK_ENERGY_PPF_TRANSITION REAL_C(.4) /**< PPF transition scale in its dimensionless variable. */
#define CAMB_DARK_ENERGY_PPF_QUASI_STATIC REAL_C(30.) /**< Limit on (c_Gamma k / H)^2 in the PPF relaxation rate. */
#define CAMB_DARK_ENERGY_PPF_MAX_RATE (1. + CAMB_DARK_ENERGY_PPF_QUASI_STATIC) /**< Maximum Gamma relaxation rate in Hubble units. */
#define CAMB_DARK_ENERGY_TABLE_MAX_CHANGE REAL_C(.02) /**< Allowed change in the expansion from the tabulated equation of state. */
#define CAMB_DARK_ENERGY_TABLE_CHANGE_FLOOR REAL_C(1.e-10) /**< Lower bound on the weighted slope and curvature. */
#define CAMB_DARK_ENERGY_MINIMUM_ENTHALPY REAL_C(1e-6) /**< Minimum enthalpy retained in dark-energy evolution. */
/** @} */

/** @name Quintessence and peak fitting
 * @{
 */
/** Default initial conditions and integration controls for axion quintessence. */
#define CAMB_QUINTESSENCE_DEFAULTS \
  { \
    .n = 3., \
    .f = REAL_C(.05), \
    .m = REAL_C(5.e-54), \
    .angle = REAL_C(3.1), \
    .lambda_fraction = 1., \
    .initial_a = REAL_C(1.e-7), \
    .tolerance = REAL_C(1.e-6), \
    .points = 5000, \
    .steps_per_oscillation = 10, \
  }
#define QUINTESSENCE_MAXIMUM_POINTS ((size_t)2000000) /**< Includes the transition to the linear mesh. */
#define QUINTESSENCE_PEAK_MARGIN ((size_t)5) /**< Extra knots after the peak in a trial run. */
#define QUINTESSENCE_FIT_ITERATIONS ((size_t)32) /**< Maximum log-parameter updates. */
#define QUINTESSENCE_FIT_TOLERANCE REAL_C(1.e-9) /**< Relative target residual in z_c and f_de(z_c). */
#define QUINTESSENCE_TRUST_RADIUS REAL_C(.8) /**< Largest trial step in either log parameter. */
#define QUINTESSENCE_TODAY_MARGIN REAL_C(1.e-7) /**< Short interval evaluated at the final knot. */
/** @} */

/** @} */

/** @defgroup constants_thermal Thermal and ionization history
 * @ingroup flow_constants
 * @{
 */

/** @name Atomic masses and energy levels
 * @{
 */
#define ATOMIC_ELECTRON_MASS_KG REAL_C(9.1093837139e-31) /**< Electron rest mass, kg. */
#define ATOMIC_HYDROGEN_ATOM_MASS_KG REAL_C(1.673575e-27) /**< Mean atom including D/H = 2.527e-5. */
#define ATOMIC_HELIUM4_ATOM_MASS_KG REAL_C(6.646479073e-27) /**< Neutral helium-4 mass. */
#define ATOMIC_RYDBERG_WAVENUMBER_M_INV REAL_C(1.096787737e7) /**< Hydrogen Rydberg wavenumber, m^-1. */
#define ATOMIC_LYMAN_ALPHA_WAVENUMBER_M_INV REAL_C(8.225916453e6) /**< Lyman-alpha wavenumber, m^-1. */
#define ATOMIC_HYDROGEN_EV REAL_C(13.598434599702) /**< Ground-state ionization energy of H I, eV. */
#define ATOMIC_HELIUM_FIRST_EV REAL_C(24.587389011) /**< First ionization energy of helium, eV. */
#define ATOMIC_HELIUM_SECOND_EV REAL_C(54.4177655282) /**< Second ionization energy of helium, eV. */
#define ATOMIC_HELIUM_MASS_NUMBER REAL_C(4.) /**< Reduced mass approximation in Saha equilibrium. */
#define ATOMIC_HELIUM_NUCLEAR_CHARGE REAL_C(2.) /**< Electrons contributed by a fully ionized helium atom. */
#define ATOMIC_SAHA_TEMPERATURE_POWER REAL_C(1.5) /**< Temperature power of the translational partition factor. */
#define ATOMIC_HELIUM_FIRST_SAHA_WEIGHT REAL_C(4.) /**< Electron spin times the He II / He I statistical weight ratio. */
#define HELIUM_HYDROGEN_MASS_RATIO (ATOMIC_HELIUM4_ATOM_MASS_KG / ATOMIC_HYDROGEN_ATOM_MASS_KG) /**< CAMB neutral helium-to-hydrogen atom mass ratio. */
#define HELIUM_ELECTRON_NUCLEON_FACTOR REAL_C(.75) /**< 3/4 factor in (1 - 3/4 Y_He) n_e. */
/** @} */

/** @name Hydrogen recombination
 * Case B fit of Pequignot, Petitjean and Boisson (1991). The hydrogen rates use t = T / alpha_temperature_k and
 * alpha_B = alpha_m3_s t^alpha_b / (1 + alpha_c t^alpha_d).
 * @{
 */
#define HYDROGEN_RATES_ALPHA_M3_S REAL_C(4.309e-19) /**< Case-B hydrogen rate normalization, m^3/s. */
#define HYDROGEN_RATES_ALPHA_B (-REAL_C(.6166)) /**< Case-B fit power of normalized temperature t. */
#define HYDROGEN_RATES_ALPHA_C REAL_C(.6703) /**< Case-B fit denominator coefficient. */
#define HYDROGEN_RATES_ALPHA_D REAL_C(.5300) /**< Case-B fit power in the denominator. */
#define HYDROGEN_RATES_ALPHA_TEMPERATURE_K REAL_C(1e4) /**< Reference temperature defining t, K. */
#define HYDROGEN_RATES_TWO_PHOTON_S REAL_C(8.2206) /**< H 2s->1s two-photon decay rate, s^-1. */
#define HYDROGEN_LYMAN_ALPHA_ENERGY_FRACTION REAL_C(.75) /**< 3/4 ground-to-2p energy fraction. */
#define HYDROGEN_TWO_TO_GROUND_FACTOR REAL_C(.25) /**< 1/4 = (1 - 3/4) photoionization. */
/** @} */

/** @name Helium recombination
 * He I singlet and triplet transitions from Seager et al. (1999), Wong et al. (2008) and RECFAST. Amplitudes are
 * 10^-16.744 and 10^-16.306. Temperatures are 10^0.477121 and 10^5.114 K.
 * @{
 */
/** Recombination and continuum absorption coefficients for one helium transition. */
typedef struct {
  real_t alpha_m3_s; /**< Helium recombination-fit normalization, m^3/s. */
  real_t alpha_power; /**< Temperature exponent in the recombination fit. */
  real_t metastable_m_inv; /**< Metastable transition wavenumber, m^-1. */
  real_t resonance_m_inv; /**< Resonance-line wavenumber, m^-1. */
  real_t resonance_decay_s; /**< Resonance spontaneous-decay rate, s^-1. */
  real_t hydrogen_cross_section_m2; /**< H I continuum cross-section, m^2. */
  real_t continuum_scale; /**< Empirical continuum-escape fit coefficient. */
  real_t continuum_power; /**< Empirical continuum-escape fit exponent. */
} helium_lines_t;
/** Singlet and triplet transitions used for helium recombination. */
#define HELIUM_LINES_VALUES \
  { \
    { \
      .alpha_m3_s = REAL_C(1.8030177408595689514556427303429185073934e-17), \
      .alpha_power = REAL_C(.711), \
      .metastable_m_inv = REAL_C(1.66277434e7), \
      .resonance_m_inv = REAL_C(1.71134891e7), \
      .resonance_decay_s = 1.798287e9, \
      .hydrogen_cross_section_m2 = REAL_C(1.436289e-22), \
      .continuum_scale = REAL_C(.36), \
      .continuum_power = REAL_C(.86), \
    }, \
    { \
      .alpha_m3_s = REAL_C(4.9431068698683542129015110862631515790020e-17), \
      .alpha_power = REAL_C(.761), \
      .metastable_m_inv = REAL_C(1.5985597526e7), \
      .resonance_m_inv = REAL_C(1.690871466e7), \
      .resonance_decay_s = REAL_C(177.58), \
      .hydrogen_cross_section_m2 = REAL_C(1.484872e-22), \
      .continuum_scale = REAL_C(.66), \
      .continuum_power = REAL_C(.9), \
    }, \
  }
/** Helium-fit temperature scales, K. */
#define HELIUM_FIT_TEMPERATURES_K_VALUES \
  {REAL_C(2.9999982404594231356026736108888512677258), \
    REAL_C(130016.95780332902976555946801718777512114)}
#define HELIUM_TWO_PHOTON_S REAL_C(51.3) /**< He I 2s->1s two-photon rate, s^-1. */
/** @} */

/** @name Charge balance and recombination integration
 * @{
 */
#define RECOMBINATION_HANDOFF_TEMPERATURE_K REAL_C(4500.) /**< H temperature at handoff to late evolution, K. */
#define RECOMBINATION_MAX_INITIAL_TEMPERATURE_K REAL_C(1e6) /**< Maximum valid starting temperature, K. */
#define RECOMBINATION_HELIUM_HANDOFF_TEMPERATURE_K REAL_C(8500.) /**< He evolution handoff temperature, K. */
#define RECOMBINATION_MAX_HE_NEUTRAL REAL_C(.01) /**< Maximum neutral-helium fraction at handoff. */
#define RECOMBINATION_MAX_H_NEUTRAL REAL_C(.01) /**< Maximum neutral-hydrogen fraction at handoff. */
#define RECOMBINATION_MAX_HEIII_CHARGE REAL_C(1e-7) /**< Maximum He III charge-state fraction at handoff. */
#define RECOMBINATION_FREEZE_HELIUM_CHARGE REAL_C(1e-10) /**< He charge fraction below which evolution freezes. */
#define RECOMBINATION_DEFAULT_RTOL REAL_C(2e-7) /**< Default relative tolerance for recombination integration. */
#define RECOMBINATION_MIN_RTOL REAL_C(1e-9) /**< Smallest permitted relative integration tolerance. */
#define RECOMBINATION_MAX_RTOL REAL_C(1e-3) /**< Largest permitted relative integration tolerance. */
#define RECOMBINATION_MAX_LOG_STEP REAL_C(.025) /**< Maximum step in the logarithmic integration coordinate. */
#define RECOMBINATION_MAX_STEP_ATTEMPTS ((size_t)250000) /**< Maximum attempted adaptive integration steps. */
#define RECOMBINATION_SDIRK_GAMMA REAL_C(0.29289321881345247559915563789515096071516) /**< L-stable SDIRK parameter 1 - 1/sqrt(2). */
#define RECOMBINATION_STEP_SAFETY REAL_C(.9) /**< Adaptive step safety factor (0.9). */
#define RECOMBINATION_STEP_MIN_SCALE REAL_C(.2) /**< Minimum adaptive step shrink ratio (0.2). */
#define RECOMBINATION_STEP_MAX_SCALE REAL_C(2.) /**< Maximum adaptive step growth ratio (2.0). */
#define RECOMBINATION_JACOBIAN_TOLERANCE_EPS REAL_C(64.) /**< Root-solve eps multiplier (64). */
#define RECOMBINATION_NEWTON_MAX_ITERATIONS ((size_t)12) /**< Maximum SDIRK stage Newton steps. */
#define SAHA_BISECTION_ITERATIONS ((size_t)(REAL_MANT_DIG + 16)) /**< Maximum iterations for the Saha root solve. */
#define RECOMBINATION_DEFAULT_NODES 12001u /**< Default CLI recombination sample count. */
/** @} */

/** @name RECFAST rates and escape corrections
 * @{
 */
#define CAMB_RECFAST_MIN_SAMPLES 2 /**< Minimum redshift grid accepted by RECFAST. */
#define CAMB_RECFAST_SAMPLES 2046 /**< Default RECFAST redshift intervals. */
#define CAMB_RECFAST_INITIAL_Z REAL_C(10000.) /**< Initial redshift of the uniform recombination grid. */
#define RECFAST_HELIUM_FUDGE REAL_C(.8472367977) /**< Default singlet continuum exponent. */
#define RECFAST_NOMINAL_HYDROGEN_FUDGE REAL_C(1.14) /**< Without the Gaussian escape correction. */
#define RECFAST_TWO_PHOTON_S REAL_C(8.2245809) /**< RECFAST hydrogen 2s decay rate, s^-1. */
#define RECFAST_HELIUM_IONIZATION_M_INV REAL_C(1.98310772e7) /**< He I ground threshold. */
#define RECFAST_HELIUM_SECOND_M_INV REAL_C(4.389088863e7) /**< He II ground threshold. */
#define RECFAST_TRIPLET_IONIZATION_M_INV REAL_C(3.8454693845e6) /**< He I triplet 2s threshold. */
#define RECFAST_INTEGRATION_TOLERANCE REAL_C(1.e-7) /**< Local RK7(5) tolerance. */
#define RECFAST_INTEGRATION_FLOOR REAL_C(1.e-3) /**< Minimum scale in the local error estimate. */
#define RECFAST_STEP_ROWS REAL_C(2.) /**< Maximum integrated redshift span in grid intervals. */
#define RECFAST_THERMAL_HANDOVER REAL_C(3.7e-4) /**< Compton time divided by the Hubble time at handover. */
#define RECFAST_HELIUM_SAHA_END REAL_C(.997) /**< Start the He I rate equation below this equilibrium fraction. */
#define RECFAST_HELIUM_LAG_START REAL_C(.999) /**< Upper He II fraction for the Saha lag correction. */
#define RECFAST_HYDROGEN_SAHA_END REAL_C(.995) /**< Switch hydrogen to full rate evolution. */
#define RECFAST_HYDROGEN_LAG_START REAL_C(.9999) /**< Upper hydrogen fraction for the Saha lag correction. */
#define RECFAST_RATE_PERTURBATION REAL_C(1.e-6) /**< Fractional decrement for the rate Jacobian. */
#define RECFAST_HE_RATE_Z_MIN REAL_C(1500.) /**< Lower scaled redshift for the He I rate correction. */
#define RECFAST_HE_RATE_Z_MAX REAL_C(3000.) /**< Upper scaled redshift for the He I rate correction. */
#define RECFAST_HE_RATE_CENTER REAL_C(1968.1134791219417) /**< Center of the He I fit in scaled redshift. */
#define RECFAST_HE_RATE_WIDTH REAL_C(774.0312440582285) /**< Width of the scaled He I fit. */
#define RECFAST_HE_RATE_A0 REAL_C(.07805480599148856) /**< Constant in the rate numerator. */
#define RECFAST_HE_RATE_A1 REAL_C(.899368710079757) /**< Linear coefficient of the rate numerator. */
#define RECFAST_HE_RATE_A2 REAL_C(-3.063896868095767) /**< Quadratic coefficient of the rate numerator. */
#define RECFAST_HE_RATE_D2 REAL_C(3.752520187028219) /**< Quadratic coefficient of the rate denominator. */
#define RECFAST_HE_RATE_D4 REAL_C(18.126758791787946) /**< Quartic coefficient of the rate denominator. */
#define RECFAST_FULLY_IONIZED_Z REAL_C(8000.) /**< Both helium electrons free above this scaled z. */
#define RECFAST_HELIUM_SAHA_Z REAL_C(3500.) /**< Begin He I equilibrium evolution. */
#define RECFAST_PERTURBATION_CAPTURE_FACTOR REAL_C(1.125) /**< 1.125 Ly-alpha capture factor. */
#define CAMB_GAS_TEMPERATURE_START_A REAL_RATIO(1, 901) /**< Start of independent gas temperature perturbations at z = 900. */
#define RECFAST_HYDROGEN_ESCAPE_FRACTION REAL_C(.985) /**< Switch on electron-fraction perturbations. */
#define RECFAST_HELIUM_FREEZE_FRACTION REAL_C(1.e-8) /**< Stop evolving trace He II. */
#define RECFAST_HELIUM_ESCAPE_MAX REAL_C(.98) /**< Upper helium ionized fraction for Sobolev escape. */
#define RECFAST_HYDROGEN_SINGLET_LIMIT REAL_C(.9999999) /**< Continuum thresholds. */
#define RECFAST_HYDROGEN_TRIPLET_LIMIT REAL_C(.99999) /**< Hydrogen ionized fraction above which triplet absorption is neglected. */
#define RECFAST_BOLTZMANN_LOG_LIMIT REAL_C(680.) /**< Largest log population ratio. */
#define RECFAST_HYDROGEN_FUDGE REAL_C(1.125) /**< Standard RECFAST H fudge multiplier (1.125). */
#define RECFAST_LOG_TEMP_PIVOT_K REAL_C(2.7255) /**< Pivot CMB temperature for RECFAST fit, K. */
#define RECFAST_BUMP_1_CENTER REAL_C(7.2813061282) /**< First Gaussian bump center in ln(T/T_pivot). */
#define RECFAST_BUMP_1_WIDTH REAL_C(.1638966410) /**< First Gaussian bump width. */
#define RECFAST_BUMP_1_AMPLITUDE REAL_C(.1395272483) /**< First Gaussian bump negative amplitude. */
#define RECFAST_BUMP_2_CENTER REAL_C(6.7667038679) /**< Second Gaussian bump center in ln(T/T_pivot). */
#define RECFAST_BUMP_2_WIDTH REAL_C(.2785834127) /**< Second Gaussian bump width. */
#define RECFAST_BUMP_2_AMPLITUDE REAL_C(.0729891952) /**< Second Gaussian bump positive amplitude. */
/** @} */

/** @name Last scattering and baryon drag
 * @{
 */
#define HU_SUGIYAMA_G1_SCALE REAL_C(.0783) /**< Amplitude of g1 in the photon decoupling fit. */
#define HU_SUGIYAMA_G1_POWER (-REAL_C(.238)) /**< Baryon density exponent in the g1 numerator. */
#define HU_SUGIYAMA_G1_CORRECTION REAL_C(39.5) /**< Baryon correction in the g1 denominator. */
#define HU_SUGIYAMA_G1_CORRECTION_POWER REAL_C(.763) /**< Baryon density exponent in the g1 denominator. */
#define HU_SUGIYAMA_G2_SCALE REAL_C(.560) /**< Numerator of g2 in the photon decoupling fit. */
#define HU_SUGIYAMA_G2_CORRECTION REAL_C(21.1) /**< Baryon correction in the g2 denominator. */
#define HU_SUGIYAMA_G2_POWER REAL_C(1.81) /**< Baryon density exponent in the g2 denominator. */
#define HU_SUGIYAMA_REDSHIFT_SCALE REAL_C(1048.) /**< Base photon decoupling redshift. */
#define HU_SUGIYAMA_BARYON_CORRECTION REAL_C(.00124) /**< Leading baryon correction to the decoupling redshift. */
#define HU_SUGIYAMA_BARYON_POWER (-REAL_C(.738)) /**< Baryon density exponent of the leading correction. */
/** @} */

/** @name Hydrogen and helium reionization
 * @{
 */
/** CAMB exponential reionization history parameters. */
#define CAMB_EXP_REIONIZATION_DEFAULTS \
  { \
    .completion_redshift = REAL_C(6.1), \
    .smoothing_width = REAL_C(.1), \
    .power = 1., \
  }
#define CAMB_REIONIZATION_REDSHIFT_TOLERANCE REAL_C(1.e-3) /**< CAMB midpoint redshift accuracy for a requested optical depth. */
#define CAMB_REIONIZATION_INTEGRAL_TOLERANCE REAL_C(1.e-5) /**< Relative tolerance of the optical depth integral before accuracy scaling. */
#define CAMB_REIONIZATION_TAU_TOLERANCE REAL_C(.002) /**< Maximum acceptable optical depth residual in CAMB. */
#define CAMB_REIONIZATION_START_A REAL_RATIO(1, 61) /**< Scale factor at which reionization begins. */
#define CAMB_REIONIZATION_DEFAULT_TANH_WIDTH REAL_C(.5) /**< CAMB tanh transition in redshift units. */
#define CAMB_REIONIZATION_MIN_TANH_WIDTH REAL_C(.1) /**< Supported width in redshift units. */
#define CAMB_REIONIZATION_MAX_TANH_WIDTH REAL_C(3.) /**< Maximum permitted tanh width in redshift. */
#define CAMB_REIONIZATION_TANH_EXTENT_WIDTHS REAL_C(8.) /**< Extent of the early tanh tail. */
#define CAMB_REIONIZATION_MAX_IONIZED_FRACTION REAL_C(1.5) /**< Maximum free electrons per H nucleus. */
#define CAMB_REIONIZATION_WIDTH_FACTOR REAL_C(1.5) /**< Multiplier converting width to reionization duration. */
#define CAMB_REIONIZATION_MAX_Z REAL_C(50.) /**< Maximum redshift searched for reionization. */
#define CAMB_REIONIZATION_HELIUM_MIDPOINT_Z REAL_C(3.5) /**< Redshift of the second helium transition. */
#define CAMB_REIONIZATION_HELIUM_WIDTH REAL_C(.4) /**< Redshift width of that helium transition. */
#define CAMB_REIONIZATION_EXP_START_FRACTION REAL_C(1.e-4) /**< Hydrogen fraction at the exponential tail cutoff. */
#define CAMB_REIONIZATION_EXP_LOG_TOLERANCE REAL_C(1.e-10) /**< Stop the tail solve at this log residual. */
#define CAMB_REIONIZATION_EXP_MAX_ITERATIONS 50 /**< Maximum Newton steps in log redshift offset. */
#define CAMB_REIONIZATION_EXP_OFFSET_MIN REAL_C(1e-6) /**< Minimum positive offset (1e-6). */
#define CAMB_REIONIZATION_HELIUM_WINDOW_SIGMAS REAL_C(5.) /**< Width cutoff multiplier for He II transition. */
/** @} */

/** @name Time grid, visibility and diffusion
 * @{
 */
#define CMB_HISTORY_STANDARD_NODE_COUNT ((size_t)4001) /**< Nodes in the standard CMB history grid. */
#define CMB_HISTORY_THERMAL_REFERENCE_COUNT ((size_t)20000) /**< CAMB reference size of the log-eta grid. */
#define CMB_HISTORY_THERMAL_REFERENCE_TODAY REAL_C(1.4e4) /**< Nominal conformal age used to scale the grid (Mpc). */
#define CMB_HISTORY_THERMAL_REFERENCE_START REAL_C(2e-4) /**< Reference initial conformal age (Mpc). */
#define CMB_HISTORY_THERMAL_START_MARGIN REAL_C(.95) /**< Ratio of first thermal time to initial evolution time. */
#define CMB_HISTORY_INITIAL_K_ETA REAL_C(1e-3) /**< Start scalar evolution this far outside the horizon. */
#define CMB_HISTORY_INITIAL_ETA_LIMIT REAL_C(.1) /**< Radiation-era start time upper bound (Mpc). */
#define CMB_HISTORY_INITIAL_MASS_TEMPERATURE REAL_C(1e-3) /**< Initial upper limit on neutrino m/T. */
#define CMB_HISTORY_EVENT_BISECTIONS ((size_t)48) /**< Resolve a visibility or tight-coupling event inside one interval. */
#define CMB_HISTORY_EARLY_PREFIX_COUNT ((size_t)800) /**< Early-time nodes retained for dense calculations. */
#define CMB_HISTORY_DIFFUSION_TOLERANCE REAL_C(1.e-6) /**< Relative Romberg tolerance for photon damping. */
#define CMB_HISTORY_TRANSMISSION_TAU_CUT REAL_C(69.) /**< CAMB uses a constant transmission for tau above this. */
#define CMB_HISTORY_OPAQUE_TRANSMISSION REAL_C(1.e-30) /**< Numerical floor in CAMB ThermoData. */
#define CMB_HISTORY_GAS_TEMPERATURE_LAG_K REAL_C(1.e-8) /**< Threshold for T_CMB - a T_b, kelvin. */
#define CMB_HISTORY_INITIAL_RECOMBINATION_A REAL_C(1e-4) /**< Initial scale factor for recombination history. */
#define CMB_HISTORY_MINIMUM_INITIAL_A REAL_C(1e-8) /**< Minimum allowed initial scale factor. */
#define THERMAL_MAX_LOG_STEP REAL_C(.2) /**< Maximum thermodynamics step in log(scale factor). */
/** @} */

/** @} */

/** @defgroup constants_perturbations Perturbations and transfer sources
 * @ingroup flow_constants
 * @{
 */

/** @name Primordial scalar and tensor spectra
 * @{
 */
#define PRIMORDIAL_LINE_CAPACITY 1024 /**< Input line including newline and NUL. */
#define PRIMORDIAL_TENSOR_CONSISTENCY_FACTOR REAL_C(8.) /**< Leading-order slow-roll relation r = -8 n_t. */
/** @} */

/** @name Photon moments and polarization
 * @{
 */
#define CAMB_PHOTON_MULTIPOLE_COUNT 17 /**< Scalar Boltzmann photon ell max. */
#define CAMB_RADIATION_LOW_MOMENTS 3 /**< Monopole through quadrupole. */
#define CAMB_PHOTON_POLARIZATION_NORMALIZATION REAL_C(1.875) /**< E-mode source factor 15/8. */
#define CAMB_PHOTON_RADIAL_QUADRUPOLE_LIMIT REAL_RATIO(1, 15) /**< j_2(x)/x^2 as x approaches zero. */
#define CAMB_PHOTON_OCTUPOLE_FACTOR REAL_RATIO(3, 7) /**< Hierarchy coupling from ell=2 to ell=3. */
#define CAMB_PHOTON_LOS_QUADRUPOLE_FACTOR REAL_C(1.25) /**< 5/4 polarization projection in the scalar temperature source. */
#define CAMB_PHOTON_QUADRUPOLE_SCALAR_COUPLING REAL_RATIO(8, 15) /**< 8/15 shear coefficient. */
#define CAMB_PHOTON_QUADRUPOLE_E_COUPLING REAL_C(.6) /**< 0.6 E-mode coupling factor. */
#define CAMB_PHOTON_QUADRUPOLE_POL_SCALE REAL_C(.1) /**< 0.1 intensity quadrupole factor. */
/** @} */

/** @name Photon and baryon tight coupling
 * @{
 */
#define CAMB_TIGHT_E2_LEADING REAL_RATIO(1, 4) /**< Tight-coupling E2 coefficients. */
#define CAMB_TIGHT_E2_DERIVATIVE REAL_C(0.625) /**< Derivative terms. */
#define CAMB_PHOTON_TIGHT_COUPLING_LEADING REAL_RATIO(32, 45) /**< 32/45 leading viscosity factor. */
#define CAMB_PHOTON_TIGHT_COUPLING_CORRECTION REAL_RATIO(11, 6) /**< Quadrupole time derivative weight in the tight expansion. */
#define CAMB_TIGHT_COUPLING_K_FACTOR REAL_C(6.) /**< k*eta factor in tight-coupling validity tests. */
#define CAMB_TIGHT_COUPLING_RATIO_FAST REAL_C(.01) /**< Fast-mode tight-coupling ratio threshold. */
#define CAMB_TIGHT_COUPLING_RATIO_SLOW REAL_C(.002) /**< Slow-mode tight-coupling ratio threshold. */
#define CAMB_SCALAR_TIGHT_RELEASE REAL_C(.08) /**< k / opacity at scalar tight-coupling release. */
#define CAMB_SCALAR_DAMPED_RELEASE REAL_C(.2) /**< Release threshold for modes damped before last scattering. */
#define CAMB_SCALAR_SLIP_LIMIT REAL_C(.05) /**< Expand the velocity slip while k times the slip time is smaller. */
#define CAMB_SCALAR_DRAG_HUBBLE_LIMIT REAL_C(300.) /**< Maximum baryon drag in conformal Hubble units after photon truncation. */
#define CAMB_SCALAR_DAMPING_EXPONENT REAL_C(10.) /**< Minimum diffusion suppression exponent k² / k_D². */
#define CAMB_SCALAR_DAMPING_PHASE REAL_C(100.) /**< Minimum k eta for the strongly diffused radiation approximation. */
#define CAMB_TIGHT_SHEAR_FEEDBACK REAL_RATIO(83, 18) /**< Cubic mean-free-path correction from changes in shear and opacity. */
#define CAMB_TIGHT_OCTUPOLE_FEEDBACK REAL_RATIO(29, 70) /**< Streaming correction to the tight photon quadrupole. */
#define CAMB_TIGHT_COUPLING_ETA_FACTOR REAL_C(200.) /**< Conformal-time multiplier in tight-coupling checks. */
#define CAMB_TIGHT_COUPLING_RELEASE_K_FACTOR REAL_C(1e4) /**< k/opacity factor for releasing tight coupling. */
/** @} */

/** @name Scalar hierarchy and fluid approximations
 * @{
 */
#define CAMB_HIERARCHY_CLOSED_TOLERANCE REAL_C(1.e-6) /**< Maximum absolute Kf at the last closed multipole. */
#define CAMB_HIERARCHY_CURVED_TEMPERATURE 24 /**< Explicit temperature lmax per angular boost. */
#define CAMB_HIERARCHY_CURVED_POLARIZATION 14 /**< Explicit polarization lmax per angular boost. */
#define CAMB_HIERARCHY_CURVED_NEUTRINO 26 /**< Explicit neutrino lmax per angular boost. */
#define CAMB_HIERARCHY_TAIL_RADIUS REAL_C(400.) /**< Minimum q times curvature radius per angular boost for fitted tails. */
#define CAMB_HIERARCHY_TAIL_MIN 2 /**< Smallest fitted number of complex modes. */
#define CAMB_HIERARCHY_TAIL_T_MAX 7 /**< Maximum number of temperature or neutrino modes. */
#define CAMB_HIERARCHY_TAIL_E_MAX 5 /**< Maximum number of polarization modes. */
#define CAMB_HIERARCHY_TAIL_T 5 /**< Temperature modes at unit boost. */
#define CAMB_HIERARCHY_TAIL_E 3 /**< Polarization modes at unit boost. */
#define CAMB_HIERARCHY_TAIL_NU 3 /**< Neutrino modes at unit boost. */
#define CAMB_HIERARCHY_TAIL_PER_OCTAVE 2 /**< Additional modes per doubling of the angular boost. */
#define CAMB_HIERARCHY_TAIL_FIRST 4 /**< First scalar multipole replaced by the free-streaming fit. */
/** CAMB intensity and neutrino poles and residues in groups of two through 7. */
#define CAMB_HIERARCHY_TEMPERATURE_MODES { \
    {-REAL_C(0.74623729), REAL_C(0.81143103), REAL_C(0.31347689), -REAL_C(1.00677610)}, \
    {-REAL_C(0.05789404), REAL_C(1.02087906), -REAL_C(0.03529576), -REAL_C(0.01366987)}, \
    {-REAL_C(0.89885080), REAL_C(0.69178095), REAL_C(0.49426011), -REAL_C(0.87260372)}, \
    {-REAL_C(0.19869808), REAL_C(1.03000341), -REAL_C(0.09458046), -REAL_C(0.08590660)}, \
    {-REAL_C(0.02787362), REAL_C(1.00604320), -REAL_C(0.00794699), -REAL_C(0.00526473)}, \
    {-REAL_C(0.91214553), REAL_C(0.68753363), REAL_C(0.50351466), -REAL_C(0.87101299)}, \
    {-REAL_C(0.21177688), REAL_C(1.03221520), -REAL_C(0.09842230), -REAL_C(0.09123452)}, \
    {-REAL_C(0.03867345), REAL_C(1.00798410), -REAL_C(0.00939049), -REAL_C(0.00589007)}, \
    {-REAL_C(0.00536960), REAL_C(1.00102921), -REAL_C(0.00071696), -REAL_C(0.00061384)}, \
    {-REAL_C(0.96754412), REAL_C(0.59925182), REAL_C(0.56087571), -REAL_C(0.71339532)}, \
    {-REAL_C(0.32683098), REAL_C(1.01450315), -REAL_C(0.10770875), -REAL_C(0.16629215)}, \
    {-REAL_C(0.08653102), REAL_C(1.01416769), -REAL_C(0.02211361), -REAL_C(0.01642984)}, \
    {-REAL_C(0.02206402), REAL_C(1.00383067), -REAL_C(0.00326618), -REAL_C(0.00242078)}, \
    {-REAL_C(0.00381563), REAL_C(1.00068306), -REAL_C(0.00040215), -REAL_C(0.00037894)}, \
    {-REAL_C(0.96354818), REAL_C(0.47639265), REAL_C(0.55600330), -REAL_C(0.46544791)}, \
    {-REAL_C(0.45229950), REAL_C(0.95977963), -REAL_C(0.06488690), -REAL_C(0.25205442)}, \
    {-REAL_C(0.15360537), REAL_C(1.01350803), -REAL_C(0.03707374), -REAL_C(0.03804811)}, \
    {-REAL_C(0.05107529), REAL_C(1.00674338), -REAL_C(0.00814482), -REAL_C(0.00661370)}, \
    {-REAL_C(0.01582593), REAL_C(1.00217098), -REAL_C(0.00168731), -REAL_C(0.00144946)}, \
    {-REAL_C(0.00306624), REAL_C(1.00046011), -REAL_C(0.00027283), -REAL_C(0.00028803)}, \
    {-REAL_C(0.89190774), REAL_C(0.26647998), REAL_C(0.37391009), -REAL_C(0.15540724)}, \
    {-REAL_C(0.64715552), REAL_C(0.73121413), REAL_C(0.13667640), -REAL_C(0.28529999)}, \
    {-REAL_C(0.32180973), REAL_C(0.96407090), -REAL_C(0.03602883), -REAL_C(0.12846924)}, \
    {-REAL_C(0.12563044), REAL_C(1.00551178), -REAL_C(0.02247963), -REAL_C(0.02705156)}, \
    {-REAL_C(0.04564537), REAL_C(1.00446967), -REAL_C(0.00613550), -REAL_C(0.00565773)}, \
    {-REAL_C(0.01476717), REAL_C(1.00164208), -REAL_C(0.00142928), -REAL_C(0.00134994)}, \
    {-REAL_C(0.00290641), REAL_C(1.00038258), -REAL_C(0.00024397), -REAL_C(0.00027376)}, \
}
/** CAMB E polarization poles and residues in groups of two through 5. */
#define CAMB_HIERARCHY_POLARIZATION_MODES { \
    {-REAL_C(0.86280981), REAL_C(0.67517279), REAL_C(0.49224289), -REAL_C(1.07670685)}, \
    {-REAL_C(0.17770263), REAL_C(0.98396871), -REAL_C(0.12426840), -REAL_C(0.04417629)}, \
    {-REAL_C(0.94991887), REAL_C(0.57463679), REAL_C(0.61934623), -REAL_C(0.86680173)}, \
    {-REAL_C(0.32318572), REAL_C(0.97323288), -REAL_C(0.17225439), -REAL_C(0.17055140)}, \
    {-REAL_C(0.08189490), REAL_C(0.98756056), -REAL_C(0.02325924), REAL_C(0.00273515)}, \
    {-REAL_C(0.98413196), REAL_C(0.49384915), REAL_C(0.64472274), -REAL_C(0.67536913)}, \
    {-REAL_C(0.44195573), REAL_C(0.93818519), -REAL_C(0.14427017), -REAL_C(0.27048844)}, \
    {-REAL_C(0.15181046), REAL_C(0.98387347), -REAL_C(0.05689457), -REAL_C(0.01824923)}, \
    {-REAL_C(0.04532622), REAL_C(0.99349049), -REAL_C(0.00438632), REAL_C(0.00255554)}, \
    {-REAL_C(0.85443647), REAL_C(0.30562263), REAL_C(0.49357515), -REAL_C(0.22558046)}, \
    {-REAL_C(0.57745125), REAL_C(0.78747630), REAL_C(0.05687536), -REAL_C(0.34607605)}, \
    {-REAL_C(0.26347930), REAL_C(0.95886272), -REAL_C(0.07943650), -REAL_C(0.09146034)}, \
    {-REAL_C(0.10127014), REAL_C(0.98632752), -REAL_C(0.02521465), -REAL_C(0.00204491)}, \
    {-REAL_C(0.03150384), REAL_C(0.99640912), -REAL_C(0.00128435), REAL_C(0.00128592)}, \
}
#define CAMB_HIERARCHY_MINIMUM_LMAX REAL_C(3.) /**< Lowest open or flat hierarchy including octupole. */
#define CAMB_HIERARCHY_MINIMUM_SWITCH_FRACTION REAL_C(.01) /**< Coalesce switches within this fraction of min(eta,1/k). */
#define CAMB_HIERARCHY_FLUID_K_ETA REAL_C(41.) /**< k eta per angular boost for massless fluid truncation. */
#define CAMB_HIERARCHY_NEUTRINO_BOOST_FLOOR REAL_C(.5) /**< Minimum angular boost for massless free streaming. */
#define CAMB_HIERARCHY_MASSLESS_STREAMING_K_ETA REAL_C(45.) /**< Scaled k eta required to drop massless moments. */
#define CAMB_HIERARCHY_PHOTON_DOMINATION_TIME REAL_C(1.5) /**< Earliest photon truncation in units of matter domination time. */
#define CAMB_HIERARCHY_LATE_MASSIVE_LMAX REAL_C(4.) /**< Massive hierarchy after the nonrelativistic transition. */
#define CAMB_HIERARCHY_MATTER_BAND_RADIATION_BOOST REAL_C(2.) /**< Minimum photon depth and streaming time on explicit matter grids. */
#define CAMB_HIERARCHY_TRANSFER_MOMENT_FACTOR REAL_C(3.) /**< Increase in high-k massive moments for accurate transfers. */
#define CAMB_HIERARCHY_STREAMING_K_ETA REAL_C(15.) /**< Earliest scaled k eta for the radiation streaming approximation. */
#define CAMB_HIERARCHY_PHOTON_STREAMING_K REAL_C(0.03) /**< CMB photon streaming threshold in inverse Mpc. */
#define CAMB_HIERARCHY_END_VISIBILITY_FRACTION REAL_C(.995) /**< Fraction of last-scattering probability before truncation. */
#define CAMB_HIERARCHY_MATTER_DOMINATION_RATIO REAL_C(5.) /**< Matter/radiation density ratio for the neutrino switch. */
#define CAMB_HIERARCHY_MASSIVE_MIN_RATIO REAL_C(.1) /**< Minimum m/T today in switch-time estimates. */
#define CAMB_HIERARCHY_MASSIVE_TAIL_Q REAL_C(10.) /**< Resolve the highest momenta together above this q/T. */
#define CAMB_HIERARCHY_HEAVY_TRANSFER_RATIO REAL_C(600.) /**< Mass-to-temperature ratio for heavy transfer modes. */
#define CAMB_HIERARCHY_HEAVY_TRANSFER_HORIZON REAL_C(500.) /**< Maximum q eta for extra heavy-species moments. */
#define CAMB_HIERARCHY_HEAVY_TRANSFER_BOOST REAL_C(2.15) /**< High-precision angular boost for heavy transfer modes. */
#define CAMB_HIERARCHY_HEAVY_CMB_BOOST REAL_C(2.) /**< Angular boost for heavy species in the CMB. */
#define CAMB_HIERARCHY_HEAVY_SWITCH_BOOST REAL_C(2.) /**< Delay of nonrelativistic truncation for heavy species. */
#define CAMB_HIERARCHY_HEAVY_FLUID_DELAY REAL_C(.15) /**< Extra k eta per unit m/T above the heavy threshold. */
#define CAMB_HIERARCHY_NONRELATIVISTIC_AM REAL_C(2.5) /**< a m/T for restricting slow momentum hierarchies. */
#define CAMB_HIERARCHY_INITIAL_UNRESOLVED_LIMIT ((size_t)2) /**< Resolve the last few bins at initialization. */
#define CAMB_HIERARCHY_MASSIVE_RESOLUTION_AM REAL_C(.1) /**< a m/(q T) for resolving a momentum bin. */
#define CAMB_HIERARCHY_MASSIVE_HORIZON_FRACTION REAL_C(.8) /**< Fraction of q eta at the nonrelativistic transition. */
#define CAMB_HIERARCHY_VERY_HEAVY_MASS_RATIO REAL_C(5000.) /**< Mass/temperature threshold for highly damped transfers. */
#define CAMB_HIERARCHY_VERY_HEAVY_MULTIPLIER REAL_C(2.) /**< Extra high-precision moments for very heavy species. */
#define CAMB_HIERARCHY_MODE_TOLERANCE REAL_C(1.e-4) /**< CAMB base tolerance for perturbation integration. */
#define CAMB_SCALAR_LONG_WAVE_Q REAL_C(.02) /**< Long-wavelength accuracy boundary q, in Mpc⁻¹. */
#define CAMB_SCALAR_TRANSFER_TOLERANCE_FACTOR REAL_C(10.) /**< Extra long-wave accuracy for high-precision matter transfer. */
#define CAMB_SCALAR_EVOLUTION_TOLERANCE_FACTOR REAL_C(100.) /**< Extra accuracy for explicitly requested perturbation histories. */
#define CAMB_SCALAR_EVOLUTION_TOLERANCE_FLOOR REAL_C(1.e-8) /**< Limit on tightening the direct evolution tolerance. */
#define CAMB_SCALAR_EARLY_STEP_MPC REAL_C(2.) /**< Maximum early step for nonadiabatic long modes and non-smooth fields. */
#define CAMB_SCALAR_LATE_STEP_MPC REAL_C(300.) /**< Maximum late step for smooth dark energy. */
#define CAMB_SCALAR_RELAXATION_RATE_FACTOR REAL_C(1.25) /**< Margin for fast massive neutrino fluid relaxation. */
#define CAMB_SCALAR_RELAXATION_K REAL_C(1.) /**< Apply the massive fluid step bound above this k in inverse Mpc. */
#define CAMB_SCALAR_RELAXATION_STEPS REAL_C(4.) /**< Maximum conformal step times a late relaxation rate. */
#define CAMB_SCALAR_REIONIZATION_LOOKAHEAD REAL_C(2.) /**< Extra requested time intervals allowed across reionization. */
/** @} */

/** @name Tensor and vector hierarchies
 * @{
 */
#define CAMB_TENSOR_DEFAULT_MOMENTS 15 /**< Default tensor neutrino moments. */
#define CAMB_VECTOR_DEFAULT_MOMENTS 15 /**< Default vector neutrino moments. */
#define CAMB_TENSOR_INTENSITY_LMAX REAL_C(8.) /**< Base tensor intensity hierarchy cutoff. */
#define CAMB_TENSOR_POLARIZATION_LMAX REAL_C(4.) /**< Base tensor polarization hierarchy cutoff. */
#define CAMB_TENSOR_NEUTRINO_LMAX REAL_C(6.) /**< Base tensor neutrino hierarchy cutoff. */
#define CAMB_TENSOR_MASSIVE_FRACTION CAMB_SAMPLE_C(.8) /**< Resolve species turning nonrelativistic before this fraction of the boosted visibility peak. */
#define CAMB_VECTOR_INTENSITY_LMAX REAL_C(8.) /**< Base vector intensity hierarchy cutoff. */
#define CAMB_VECTOR_POLARIZATION_LMAX REAL_C(5.) /**< Base vector polarization hierarchy cutoff. */
#define CAMB_VECTOR_NEUTRINO_LMAX REAL_C(30.) /**< Base vector neutrino hierarchy cutoff. */
#define CAMB_VECTOR_TOLERANCE_FACTOR CAMB_SAMPLE_C(.01) /**< Relative to the base DVERK tolerance. */
/** @} */

/** @name Emission and integrated sources
 * @{
 */
#define CAMB_SOURCE_MAX_TODAY_K_ETA REAL_C(.1) /**< Maximum accepted k*eta_0 for present-time approximations. */
#define CAMB_SOURCE_MINIMUM_DISTANCE REAL_C(.1) /**< Minimum distance retained in source calculations. */
#define CAMB_SOURCE_LENSING_MIN_DISTANCE REAL_C(2.) /**< Minimum lensing-source distance retained. */
#define CAMB_SOURCE_LENSING_EARLIEST_A REAL_C(1e-4) /**< Earliest scale factor included in source lensing. */
/** @} */

/** @name 21 cm transitions, collisions and spin temperature
 * Published 21-cm H-H collision tables (Zygelman 2005) & e-H fit (F&F 07).
 * @{
 */
#define CAMB_21CM_RATE_TABLE_COUNT 27 /**< Zygelman H-H rate table length. */
#define CAMB_21CM_ELEC_FIT_COEFFS 6 /**< Furlanetto e-H polynomial coeffs. */
#define CAMB_21CM_SOURCE_COMPONENTS 13 /**< 21cm transfer source terms. */
#define CAMB_21CM_LINE_WORK_BLOCKS 6 /**< Work blocks for 21cm line integral. */
#define CAMB_21CM_LINE_FREQUENCY_HZ REAL_C(1420.40575e6) /**< Neutral-hydrogen hyperfine frequency, Hz. */
#define CAMB_21CM_LINE_FREQUENCY_MHZ (CAMB_21CM_LINE_FREQUENCY_HZ / REAL_C(1e6)) /**< Hyperfine frequency in MHz for INI bandwidths. */
#define CAMB_21CM_TRANSITION_RATE_S_INV REAL_C(2.869e-15) /**< Spontaneous 1->0 rate A_10, s^-1. */
#define CAMB_21CM_LINE_TEMPERATURE_K (PLANCK_CONSTANT_J_S * CAMB_21CM_LINE_FREQUENCY_HZ / BOLTZMANN_J_K) /**< h*nu_21/k_B, the transition temperature, K. */
/** Hydrogen collision table temperatures in kelvin. */
#define CAMB_21CM_HH_COLLISION_KELVIN_VALUES \
  {1,  2,  4,   6,   8,   10,  15,  20,   25,   30,   40,   50,   60,   70, \
    80, 90, 100, 200, 300, 500, 700, 1000, 2000, 3000, 5000, 7000, 10000}
/** Hydrogen collision rates in cm^3/s before the CAMB unit conversion. */
#define CAMB_21CM_HH_COLLISION_RATES_CM3_S_VALUES \
  {CAMB_SAMPLE_C(1.38e-13), CAMB_SAMPLE_C(1.43e-13), CAMB_SAMPLE_C(2.71e-13), \
    CAMB_SAMPLE_C(6.60e-13), CAMB_SAMPLE_C(1.47e-12), CAMB_SAMPLE_C(2.88e-12), \
    CAMB_SAMPLE_C(9.10e-12), CAMB_SAMPLE_C(1.78e-11), CAMB_SAMPLE_C(2.73e-11), \
    CAMB_SAMPLE_C(3.67e-11), CAMB_SAMPLE_C(5.38e-11), CAMB_SAMPLE_C(6.86e-11), \
    CAMB_SAMPLE_C(8.14e-11), CAMB_SAMPLE_C(9.25e-11), CAMB_SAMPLE_C(1.02e-10), \
    CAMB_SAMPLE_C(1.11e-10), CAMB_SAMPLE_C(1.19e-10), CAMB_SAMPLE_C(1.75e-10), \
    CAMB_SAMPLE_C(2.09e-10), CAMB_SAMPLE_C(2.56e-10), CAMB_SAMPLE_C(2.91e-10), \
    CAMB_SAMPLE_C(3.31e-10), CAMB_SAMPLE_C(4.27e-10), CAMB_SAMPLE_C(4.97e-10), \
    CAMB_SAMPLE_C(6.03e-10), CAMB_SAMPLE_C(6.87e-10), CAMB_SAMPLE_C(7.87e-10)}
/** DarkAge21cm evaluates 0.01**3 in binary32 before scaling the collision fits. */
#define CAMB_21CM_COLLISION_SCALE CAMB_SAMPLE_C(9.9999988378840498626232147216796875e-7)
/** The clamped rate products at the two ends of the table also round in binary32. */
#define CAMB_21CM_HH_COLD_M3_S CAMB_SAMPLE_C(1.3799998915829357e-19) /**< Hydrogen rate at or below 1 K. */
#define CAMB_21CM_HH_HOT_M3_S CAMB_SAMPLE_C(7.869999106341254e-16) /**< Hydrogen rate at or above 10000 K. */
/** Polynomial for the logarithm of the electron collision rate in cm^3/s. */
#define CAMB_21CM_EH_FIT_COEFFICIENTS_VALUES \
  {REAL_C(5.86236e-5), -REAL_C(.00171375), REAL_C(.0137303), -REAL_C(.0435277), \
    REAL_C(.540905), -REAL_C(22.1596)}
#define CAMB_21CM_SPIN_EXCHANGE_PREFACTOR REAL_C(0.029841551829730375456665705632346442881461) /**< 3 / (32 * pi) spin temperature factor. */
#define CAMB_21CM_SPIN_MAX_HUBBLE_RATE REAL_C(300.) /**< Upper spin perturbation relaxation rate in conformal Hubble units. */
#define CAMB_21CM_SPIN_RELAXATION_FACTOR REAL_C(4.) /**< Spin population factor in the relaxation rate. */
#define CAMB_21CM_LINE_POLARIZATION_SCALE REAL_C(4.) /**< Line E-mode normalization relative to the CMB. */
#define CAMB_21CM_SCATTERING_QUADRUPOLE_PROJECTION REAL_C(2.5) /**< Radial prefactor of the flat quadrupole source. */
#define CAMB_21CM_RADIATION_DIPOLE_FACTOR REAL_C(.75) /**< 3/4 dipole projection factor. */
#define CAMB_21CM_RADIATION_QUADRUPOLE_FACTOR REAL_C(0.625) /**< 5/8 quadrupole projection factor. */
#define CAMB_21CM_HIERARCHY_STEP_FRACTION REAL_C(.35) /**< Step fraction for the line-of-sight hierarchy. */
#define CAMB_21CM_SPIN_EVOLUTION_START_A REAL_RATIO(1, 401) /**< Scale factor where 21-cm spin evolution starts. */
/** @} */

/** @} */

/** @defgroup constants_angular Angular projection and CMB observables
 * @ingroup flow_constants
 * @{
 */

/** @name Infinitesimally narrow 21 cm bands
 * CAMB results.f90 Transfer_Get21cmPowerData and Transfer_Get21cmCls.
 * @{
 */
#define CAMB_21CM_SHARP_POWER_SCALE REAL_C(1e10) /**< Condition primordial power before Romberg integration. */
#define CAMB_21CM_SHARP_LOG_FLOOR (-REAL_C(30.)) /**< Minimum interpolated log power after rescaling. */
#define CAMB_21CM_SHARP_TOLERANCE CAMB_SAMPLE_C(1e-5) /**< Reference relative error at unit accuracy. */
#define CAMB_21CM_SHARP_NEARBY_Z REAL_C(.001) /**< Neglect Thomson attenuation below this redshift. */
#define CAMB_21CM_SHARP_START_MPC REAL_C(20.) /**< Low-k margin below the central mode. */
#define CAMB_21CM_SHARP_END_MPC REAL_C(200.) /**< Minimum width above the central mode before averaging. */
#define CAMB_21CM_SHARP_TURNING_EXPONENT REAL_C(.666) /**< Power of ell in the fractional turning width. */
#define CAMB_21CM_SHARP_TURNING_MARGIN REAL_C(10.) /**< Minimum phase beyond ell for exact projection. */
#define CAMB_21CM_SHARP_LINEAR_TAIL_ELL 10000 /**< Start linear-k tail integration above this order. */
#define CAMB_21CM_SHARP_SHORT_TAIL_ELL 2000000 /**< Return to a short log-k tail above this order. */
#define CAMB_21CM_SHARP_TAIL_PIVOT_MPC_INV REAL_C(.3) /**< Minimum k used to set the low-ell upper bound. */
#define CAMB_21CM_SHARP_LOG_EXTENT REAL_C(18.) /**< Low-ell tail extent relative to the larger of k and pivot. */
#define CAMB_21CM_SHARP_LINEAR_EXTENT REAL_C(35.) /**< Linear-k tail extent relative to the central mode. */
#define CAMB_21CM_SHARP_SHORT_EXTENT REAL_C(5.) /**< Short log-k tail extent relative to the central mode. */
/** @} */

/** @name Projection bands and mode support
 * @{
 */
#define CAMB_FIRST_CLOSED_MODE 3 /**< Lowest physical scalar or tensor eigenmode. */
#define ANGULAR_GRID_MAX_ELL 8000 /**< Last multipole of CAMB's high-L template. */
#define ANGULAR_GRID_MAX_NODES 20000 /**< Maximum k-nodes per angular call. */
#define CAMB_MIN_BOOST 1 /**< Native resolution of the sampled angular solver. */
#define CAMB_MAX_BOOST CAMB_NEUTRINO_OPT_TIERS /**< Fixed-size perturbation hierarchies require a tabulated neutrino rule. */
#define ANGULAR_GRID_MAX_STEPS ((size_t)100000) /**< Maximum angular-integration/recurrence steps. */
#define ANGULAR_GRID_DEFAULT_STEP_FACTOR ((size_t)4) /**< Factor used to estimate default angular steps. */
#define ANGULAR_GRID_DEFAULT_STEP_OFFSET ((size_t)64) /**< Additive term in default angular-step estimate. */
#define ANGULAR_GRID_MIN_STEP_FACTOR ((size_t)2) /**< Minimum angular resolution factor. */
#define CAMB_CURVATURE_SERIES_TRANSITION REAL_C(1e-4) /**< Maximum phase for leading curved radial series. */
#define CAMB_PROJECTION_TODAY_MARGIN REAL_C(.1) /**< Present-time margin used by projection cutoffs. */
#define CMB_PROJECTION_PREVIEW_LMAX 20 /**< Multipole limit for the short diagnostic calculation. */
#define CMB_PROJECTION_PREVIEW_K_NODES 33u /**< Default mode count for a preview spectrum. */
#define CMB_PROJECTION_CURVED_K_NODES 257u /**< Default mode count for a curved preview. */
#define CMB_PROJECTION_PREVIEW_K_MIN REAL_C(1.e-4) /**< Diagnostic wavenumber range, Mpc^-1. */
#define CMB_PROJECTION_PREVIEW_K_MAX REAL_C(.02) /**< Largest preview wavenumber, Mpc^-1. */
#define CMB_PROJECTION_K_MIN_MPC_INV REAL_C(7.e-6) /**< Low-frequency endpoint of the dense power-law grid. */
#define CMB_PROJECTION_K_MAX_MPC_INV REAL_C(1.27) /**< High-frequency endpoint, k eta_0 close to 18000. */
#define CMB_PROJECTION_K_NODES 2049u /**< Quadrature nodes for dense angular predictions. */
#define CMB_PROJECTION_BESSEL_PHASE_PER_ELL REAL_C(3.6) /**< Maximum direct k eta_0 per multipole and boost. */
#define CMB_PROJECTION_BESSEL_PHASE_FLOOR_ELL REAL_C(850.) /**< Multipole floor for the phase cutoff. */
#define CMB_PROJECTION_LOW_ELL_ORIGIN REAL_C(1600.) /**< Low-order residual CMB phase coverage. */
#define CMB_PROJECTION_LOW_ELL_SLOPE REAL_C(5.) /**< Additional phase per low multipole. */
#define CMB_PROJECTION_HIGH_ELL_ORIGIN REAL_C(2300.) /**< Residual phase at the acoustic tail. */
#define CMB_PROJECTION_HIGH_ELL_SLOPE REAL_C(.4) /**< Additional phase per projected high multipole. */
#define CMB_PROJECTION_BESSEL_MIN_ORDER 32 /**< Time-window floor for the first Bessel orders. */
#define CMB_PROJECTION_BESSEL_BLOCK 8 /**< Orders sharing projection endpoints in CAMB. */
#define CMB_PROJECTION_BESSEL_TIME_WINDOW REAL_C(80.) /**< Maximum k (eta_0 - eta) per multipole and boost. */
#define CMB_PROJECTION_LINEAR_END_FACTOR REAL_C(1.5) /**< Acoustic phase cap in units of input lmax. */
#define CMB_PROJECTION_ACOUSTIC_LOG_WEIGHT REAL_C(80.) /**< Additional samples per log k in phase units. */
#define CMB_PROJECTION_ACOUSTIC_TRANSITION_POWER REAL_C(8.) /**< Smoothness of the short-wavelength turnover. */
#define CMB_PROJECTION_ACOUSTIC_BISECTIONS ((unsigned)(2 * REAL_MANT_DIG)) /**< Iteration cap when inverting the grid coordinate. */
#define CMB_PROJECTION_MODE_TOLERANCE_EPS REAL_C(8.) /**< Roundoff allowance for integer closed modes. */
#define CMB_PROJECTION_COVARIANCE_TOLERANCE_EPS REAL_C(32.) /**< Rounding in products of primordial transfers. */
/** @} */

/** @name Time and angular sampling
 * @{
 */
#define CAMB_GRID_ROUNDING_TOLERANCE REAL_C(.1) /**< Fraction of one step allowed by TRanges. */
#define CAMB_GRID_START_VISIBILITY_FRACTION REAL_C(1.e-7) /**< Cumulative visibility at the start of source sampling, before the boost. */
#define CAMB_GRID_START_MARGIN REAL_C(.9) /**< Safety factor on the first source time. */
#define CAMB_GRID_RECOMBINATION_PHASE REAL_C(4.) /**< Maximum phase spacing at recombination. */
#define CAMB_GRID_RECOMBINATION_LIMIT REAL_C(16000.) /**< Minimum phase cap for late-source recombination sampling. */
#define CAMB_GRID_RECOMBINATION_PER_ELL REAL_C(3.5) /**< High-order recombination phase per multipole. */
#define CAMB_GRID_SMOOTH_DARK_STEP REAL_C(100.) /**< Minimum smooth dark-energy time scale, Mpc. */
#define CAMB_GRID_SMOOTH_START REAL_C(1500.) /**< Earliest smooth late-source time, Mpc. */
#define CAMB_GRID_SMOOTH_DELAY REAL_C(2.5) /**< Earliest smooth time in units of the recombination end time. */
#define CAMB_GRID_SMOOTH_TODAY_MARGIN REAL_C(500.) /**< Retain dense late sampling within this distance today, Mpc. */
#define CAMB_GRID_SMOOTH_LATE_FACTOR REAL_C(1.5) /**< Late source spacing multiplier for smooth flat scalar models. */
#define CAMB_GRID_REIONIZATION_TAIL REAL_C(1000.) /**< Dense sampling after reionization completes, Mpc. */
#define CAMB_GRID_REIONIZATION_END REAL_C(6500.) /**< Earliest end of the dense late-source interval, Mpc. */
#define CAMB_GRID_RECOMBINATION_STEPS REAL_C(40.) /**< Minimum resolution relative to the start time. */
#define CAMB_GRID_LATE_STEPS REAL_C(500.) /**< Late source steps per conformal age. */
#define CAMB_GRID_REIONIZATION_STEPS REAL_C(50.) /**< Steps across the reionization window. */
#define CAMB_GRID_SMOOTH_ELL REAL_C(3000.) /**< CAMB l_smooth_sample for the small-scale source tail. */
#define CAMB_GRID_SMOOTH_DENSITY REAL_C(12.) /**< Source tail steps per fractional change in q before boosting. */
#define CAMB_GRID_ELL_REIONIZATION_STEP REAL_C(5.) /**< Multipole increment after the reionization band. */
#define CAMB_GRID_ELL_LOW_STEP REAL_C(20.) /**< Multipole increment below the first acoustic peak. */
#define CAMB_GRID_ELL_PEAK_STEP REAL_C(25.) /**< Intermediate increment near the first peak. */
#define CAMB_GRID_ELL_UNTEMPLATED_STEP REAL_C(42.) /**< Acoustic increment for direct Cl interpolation. */
#define CAMB_GRID_ELL_LOG_BEGIN 5000 /**< Switch to geometric step growth above this multipole. */
#define CAMB_GRID_ELL_LOG_MIN_STEP 50 /**< Smallest initial step in the damped tail. */
#define CAMB_GRID_ELL_LOG_STEP REAL_C(400.) /**< First tail step at unit sampling boost. */
#define CAMB_GRID_ELL_LOG_GROWTH REAL_C(1.5) /**< Growth between successive tail steps. */
#define CAMB_GRID_ELL_ACOUSTIC_STEP REAL_C(50.) /**< Acoustic increment with template interpolation. */
#define CAMB_GRID_FULL_ELL_BOOST REAL_C(50.) /**< Sample every multipole above this lSampleBoost. */
/** @} */

/** @name Source and integration wavenumbers
 * @{
 */
#define CAMB_GRID_CLOSED_LOG_DIVISOR REAL_C(2.) /**< Refine coarse source sampling on the harmonic lattice. */
#define CAMB_GRID_ELL_SCALE_TOLERANCE REAL_C(.03) /**< Minimum geometric compression before changing angular strides. */
#define CAMB_GRID_ELL_SCALAR_TAIL_STEP REAL_C(100.) /**< Initial high-ell step for scalar CMB spectra. */
#define CAMB_GRID_ELL_SCALAR_TAIL_GROWTH REAL_C(1.1) /**< Successive scalar damping-tail step ratio. */
#define CAMB_GRID_ELL_UNLENSED_STEP REAL_C(15.) /**< Refine the upper end of unlensed scalar spectra. */
#define CAMB_GRID_ELL_UNLENSED_BREAK 4000 /**< Extend acoustic source coverage for long unlensed spectra. */
#define CAMB_GRID_BAO_SCALE_MPC REAL_C(147.) /**< BAO resolution scale in a narrow redshift selection. */
#define CAMB_GRID_BAO_MAX_K REAL_C(.35) /**< Last resolved BAO wavenumber in inverse Mpc. */
#define CAMB_GRID_BAO_MAX_WIDTH (3. * CAMB_GRID_BAO_SCALE_MPC) /**< Broad selections smooth the acoustic oscillations. */
#define CAMB_GRID_CLOSED_STRIDE_MARGIN CAMB_SAMPLE_C(.02) /**< Offset before rounding a harmonic step down. */
#define CAMB_GRID_MINIMUM_PHASE REAL_C(.1) /**< Minimum q eta_0 before boosting the accuracy. */
#define CAMB_GRID_TENSOR_PHASE_FLOOR REAL_C(1200.) /**< Default Max_eta_k_tensor shared with scalar evolution. */
#define CAMB_GRID_TENSOR_DEFAULT_LMAX 600 /**< Largest tensor order in the default mixed spectrum. */
#define CAMB_GRID_TENSOR_MIN_PHASE REAL_C(500.) /**< CAMB ini defaults. */
#define CAMB_GRID_TENSOR_PHASE_PER_ELL REAL_C(2.) /**< Default tensor k eta_0 per angular order. */
#define CAMB_GRID_TENSOR_RECOMBINATION_STEPS REAL_C(160.) /**< Boosted tensor time grid. */
#define CAMB_GRID_TENSOR_LATE_STEPS REAL_C(2000.) /**< Late-time intervals for tensor sources at unit boost. */
#define CAMB_GRID_TENSOR_SOURCE_DIVISOR REAL_C(10.) /**< Stop at k eta = boost * maximum_phase / divisor. */
#define CAMB_GRID_SCALAR_CUTOFF_PHASE REAL_C(10000.) /**< Minimum phase used for truncating early scalar sources. */
#define CAMB_GRID_UNLENSED_MARGIN REAL_C(2200.) /**< Extra scalar phase above lmax for unlensed spectra. */
#define CAMB_GRID_VECTOR_MIN_PHASE REAL_C(1700.) /**< Minimum vector source cutoff phase before scaling. */
#define CAMB_GRID_PRIMARY_SOURCE_DIVISOR REAL_C(20.) /**< Divisor in the primary source phase limit. */
#define CAMB_GRID_VECTOR_BOOST_LIMIT REAL_C(2.) /**< Accuracy above which the low-phase extension ceases. */
#define CAMB_GRID_VECTOR_PHASE_LIMIT REAL_C(3500.) /**< Phase above which primary sampling uses the usual cutoff. */
#define CAMB_GRID_VECTOR_LOW_PHASE_FACTOR REAL_C(1.5) /**< Extra primary phase support for short, low-boost grids. */
#define CAMB_GRID_SPIN_LOG_FACTOR REAL_C(.5) /**< Source spacing multipliers for tensors and vectors. */
#define CAMB_GRID_SPIN_LINEAR_FACTOR REAL_C(.8) /**< Tensor and vector linear k step relative to the scalar step. */
#define CAMB_GRID_SPIN_ACOUSTIC_FACTOR REAL_C(.85) /**< Tensor and vector acoustic k step relative to the scalar step. */
#define CAMB_GRID_SCALAR_PHASE_FLOOR REAL_C(2.5) /**< Minimum k eta_0 per scalar multipole. */
#define CAMB_GRID_SCALAR_FLOOR_END 3000 /**< Above this order the scalar phase floor is constant. */
#define CAMB_GRID_DEFAULT_MAX_PHASE REAL_C(5000.) /**< CAMBparams default scalar k eta_0. */
#define CAMB_GRID_MAXIMUM_PHASE REAL_C(48000.) /**< Upper bound on tabulated spherical Bessel arguments. */
#define CAMB_GRID_NO_REIONIZATION_LOG_FACTOR REAL_C(2.5) /**< Relative spacing without the large-scale polarization feature. */
#define CAMB_GRID_SOURCE_LOG_STEP REAL_C(.1) /**< Low-q log step with accurate reionization and polarization. */
#define CAMB_GRID_SOURCE_PHASE_STEP REAL_C(.6) /**< Initial linear source spacing in q eta_start. */
#define CAMB_GRID_SOURCE_ACOUSTIC_STEP REAL_C(.9) /**< Spacing in q eta_start beyond the source break. */
#define CAMB_GRID_REIONIZATION_LOG_MAX REAL_C(.075) /**< Coarsest low-q log spacing for accurate scalar polarization. */
#define CAMB_GRID_TRANSFER_LOG_DENSITY REAL_C(20.) /**< Minimum source intervals per e-fold with high-precision matter transfers. */
#define CAMB_GRID_SOURCE_BREAK CAMB_SAMPLE_C(12.6) /**< Start of the acoustic source range in q eta_start. */
#define CAMB_GRID_INTEGRATION_LOG_STEPS REAL_C(10.) /**< Logarithmic integration intervals per e-fold. */
#define CAMB_GRID_INTEGRATION_LINEAR_STEPS REAL_C(400.) /**< Nominal low-q linear intervals including the logarithmic range. */
#define CAMB_GRID_LOW_Q_BOOST REAL_C(1.8) /**< Low-q sampling enhancement for accurate scalar and tensor polarization. */
#define CAMB_GRID_LOW_Q_CURVATURE REAL_C(.01) /**< Fractional distance compression for full closed-geometry refinement. */
#define CAMB_GRID_LOW_Q_CLOSED_BOOST REAL_C(.4) /**< Maximum additional low-q refinement on the closed lattice. */
#define CAMB_GRID_INTEGRATION_PHASE_STEP REAL_C(1.8) /**< Initial linear spacing in q eta_0. */
#define CAMB_GRID_INTEGRATION_ACOUSTIC_STEP REAL_C(2.625) /**< Acoustic spacing in phase for flat and open models. */
#define CAMB_GRID_INTEGRATION_FINE_STEP REAL_C(1.875) /**< Acoustic spacing in closed models and with redshift windows. */
#define CAMB_GRID_WEIGHT_STEP_RATIO REAL_C(2.05) /**< Largest adjacent spacing ratio for integration weight correction. */
#define CAMB_GRID_WEIGHT_CORRECTION REAL_RATIO(1, 12) /**< Redistribute curvature error between adjacent trapezoids. */
#define CAMB_GRID_INTEGRATION_PHASE_FLOOR REAL_C(3000.) /**< Minimum phase at which to begin the integration tail. */
#define CAMB_GRID_INTEGRATION_TAIL_STEP REAL_C(.015) /**< Logarithmic integration spacing at high q. */
#define CAMB_GRID_PROJECTION_MINIMUM_PHASE REAL_C(1.e-8) /**< Exclude source samples at the observer. */
#define CAMB_GRID_SOURCE_HIGH_ELL_FACTOR CAMB_SAMPLE_C(1.4) /**< Extend the fine k mesh for polarization. */
#define CAMB_GRID_PHASE_PER_ELL REAL_C(6.) /**< Small-scale support in k eta_0 per input multipole. */
/** @} */

/** @name Spherical Bessel functions and radial interpolation
 * BJL regions and uniform asymptotic polynomials from CAMB bessels.f90. Polynomial coefficients are in ascending
 * order of the argument.
 * @{
 */
#define CAMB_BESSEL_LOW_ORDERS 7 /**< Explicit series and finite trigonometric sums through l=6. */
#define CAMB_BESSEL_REGIONS 5 /**< Piecewise uniform radial lookup table. */
#define CAMB_BESSEL_SMALL_ARGUMENT_VALUES {REAL_C(.1), REAL_C(.2), REAL_C(.3), REAL_C(.4), REAL_C(.6), 1., 1.} /**< Small-x series boundaries for low spherical Bessel orders. */
#define CAMB_BESSEL_NEGLIGIBLE_ARGUMENT REAL_C(1.e-40) /**< Arguments below this give zero at high order. */
#define CAMB_BESSEL_SERIES_RATIO REAL_C(.5) /**< Upper bound on x²/ell for the small-argument series. */
#define CAMB_BESSEL_LARGE_RATIO REAL_C(1.2) /**< Upper bound on ell²/x for the large-argument series. */
#define CAMB_BESSEL_RECURRENCE_MAX_ORDER 25 /**< Largest order evaluated by recurrence around the first peak. */
#define CAMB_BESSEL_RECURRENCE_LOW (-REAL_C(5.)) /**< Lower recurrence bound in units of nu^(1/3). */
#define CAMB_BESSEL_RECURRENCE_HIGH REAL_C(5.6) /**< Upper recurrence bound in units of nu^(1/3). */
#define CAMB_BESSEL_PEAK_WIDTH REAL_C(.65) /**< Half width of the central expansion in units of nu^(1/3). */
#define CAMB_BESSEL_AIRY_LOW (-REAL_C(2.4)) /**< Lower Airy bound in units of nu^(1/3). */
#define CAMB_BESSEL_AIRY_HIGH REAL_C(3.85) /**< Upper Airy bound in units of nu^(1/3). */
#define CAMB_BESSEL_AIRY_LEFT REAL_C(.26) /**< Maximum fractional displacement before the peak. */
#define CAMB_BESSEL_AIRY_RIGHT REAL_C(.42) /**< Maximum fractional displacement after the peak. */
#define CAMB_BESSEL_AIRY_COEFFICIENTS 12 /**< Largest fitted polynomial size for Ai or its derivative. */
#define CAMB_BESSEL_ASIN_LIMIT REAL_C(.4975) /**< Switch from the arcsine fit to acos at this (nu/x)². */
#define CAMB_BESSEL_TAIL_RATIO REAL_C(3.) /**< Far-tail expansion starts at this x/nu. */
#define CAMB_BESSEL_PREPEAK_FACTOR REAL_C(4.2) /**< Width of the retained pre-peak interval in units of ell^(1/3). */
#define CAMB_BESSEL_PREPEAK_MARGIN REAL_C(1.) /**< Additional phase retained at the start of the spline. */
#define CAMB_BESSEL_RADIAL_WIDTH REAL_C(1.5) /**< Additional pre-peak reach of the local bispectrum quadrature. */
#define CAMB_BESSEL_POSTPEAK_PHASE {REAL_RATIO(375, 5760), REAL_RATIO(4779, 5760), REAL_RATIO(9945, 5760), REAL_RATIO(5525, 5760)} /**< Cubic phase correction in powers of cot². */
#define CAMB_BESSEL_POSTPEAK_DAMPING {REAL_RATIO(13, 128), REAL_RATIO(271, 128), REAL_RATIO(791, 128), REAL_RATIO(565, 128)} /**< Fourth-order damping correction in powers of cot². */
/** Minimum retained phase for each order starting at ell = 1. */
#define CAMB_BESSEL_PREPEAK_FLOORS \
    {REAL_C(0.000000), REAL_C(0.000000), REAL_C(0.063316), \
      REAL_C(0.208916), REAL_C(0.448187), REAL_C(0.769530), \
      REAL_C(1.158338), REAL_C(1.601506), REAL_C(2.088363), \
      REAL_C(2.610505), REAL_C(3.161369), REAL_C(3.735827), \
      REAL_C(4.329841), REAL_C(4.940211), REAL_C(5.564374), \
      REAL_C(6.200262), REAL_C(6.846189), REAL_C(7.500771), \
      REAL_C(8.162861), REAL_C(8.831502), REAL_C(9.505890), \
      REAL_C(10.185346), REAL_C(10.869292), REAL_C(11.557230), \
      REAL_C(12.248737)}
/** Fit to asin(t)/t in powers of t² for the oscillatory Debye phase. */
#define CAMB_BESSEL_POSTPEAK_ASIN \
    {REAL_C(1.00000000003854628e+00), REAL_C(1.66666648374737825e-01), REAL_C(7.50014285476487963e-02), \
      REAL_C(4.45995913792991625e-02), REAL_C(3.10488804563286078e-02), REAL_C(1.64373788064744349e-02), \
      REAL_C(4.97790102349004449e-02), -REAL_C(9.71772607183009063e-02), REAL_C(2.46755256321489758e-01), \
      -REAL_C(2.76229262323224423e-01), REAL_C(1.68861570948557360e-01)}
/** Taylor coefficients of asin(t)/t used in the far tail. */
#define CAMB_BESSEL_POSTPEAK_TAIL \
    {1., REAL_RATIO(1, 6), REAL_RATIO(3, 40), \
      REAL_RATIO(5, 112), REAL_RATIO(35, 1152), REAL_RATIO(63, 2816), \
      REAL_RATIO(231, 13312)}
/** Polynomial for zeta/u in the uniform Airy approximation, u = x/nu - 1. */
#define CAMB_BESSEL_AIRY_TRANSFORM \
    {-REAL_C(1.25992104996821208e+00), REAL_C(3.77976310917083169e-01), -REAL_C(2.30385514085488935e-01), \
      REAL_C(1.65910344421374395e-01), -REAL_C(1.29319657869220062e-01), REAL_C(1.05647827110811374e-01), \
      -REAL_C(8.89230826554308490e-02), REAL_C(7.73642310050780407e-02), -REAL_C(7.19131136272972149e-02), \
      REAL_C(6.33363780675322147e-02), -REAL_C(3.21834319307111594e-02)}
/** Corrections P1, Q1, P2, Q2 multiplying Ai and its derivative in powers of tau. */
#define CAMB_BESSEL_AIRY_CORRECTIONS \
    {{-REAL_C(3.68007293378092709e-02), REAL_C(1.52097125394687113e-02), REAL_C(9.45343855707463099e-02), \
      REAL_C(5.29457464968014282e-02), REAL_C(1.01673865085949999e-02), REAL_C(6.32096478967918564e-04)}, \
     {-REAL_C(5.02972020102563366e-02), REAL_C(5.78573966116145630e-02), REAL_C(7.95031046204105196e-02), \
      REAL_C(2.60219848032685157e-02), REAL_C(3.01851478297665045e-03), REAL_C(9.36429652248560787e-05)}, \
     {-REAL_C(4.78203638758779526e-01), -REAL_C(8.70173349815381719e-02), REAL_C(7.22863184145759674e-01), \
      REAL_C(4.11559433361555371e-01), REAL_C(7.15565959786843286e-02), REAL_C(3.57357294204752518e-03)}, \
     {-REAL_C(6.38867125689511428e-01), REAL_C(3.58715633433204339e-01), REAL_C(6.31913102077036770e-01), \
      REAL_C(1.96335539191201919e-01), REAL_C(1.90209925594464375e-02), REAL_C(2.98832052141368223e-04)}}
/** Airy fits on the Bessel transition band. Each row gives the interval end, shift, scale, degrees and ascending coefficients for Ai and Ai'. */
#define CAMB_BESSEL_AIRY_FITS \
    {{-REAL_C(4.4), REAL_C(5.45000000000000018e+0), REAL_C(9.52380952380952550e-1), 10, 11, \
     {REAL_C(6.07711779442129535e-2), REAL_C(8.96114200938392225e-1), -REAL_C(1.82574102657576925e-1), \
      -REAL_C(8.85680442913919341e-1), REAL_C(1.77842695165789766e-1), REAL_C(2.55540735382093598e-1), \
      -REAL_C(6.96908798779071192e-2), -REAL_C(3.17192417854017875e-2), REAL_C(1.25512673666490319e-2), \
      REAL_C(1.60649285553263622e-3), -REAL_C(1.05869308595918040e-3)}, \
     {REAL_C(8.53442069032961381e-1), -REAL_C(3.47762968362381963e-1), -REAL_C(2.53051108822859394e+0), \
      REAL_C(6.77584868086557712e-1), REAL_C(1.21680249694542830e+0), -REAL_C(3.98856047156416094e-1), \
      -REAL_C(2.11235612423675390e-1), REAL_C(9.72788044161575216e-2), REAL_C(1.34376266863632989e-2), \
      -REAL_C(1.19285056616511183e-2), REAL_C(1.63175788291658046e-4), REAL_C(7.35022683916569100e-4)}}, \
    {-REAL_C(2.09), REAL_C(3.24500000000000011e+0), REAL_C(8.65800865800865571e-1), 11, 11, \
     {-REAL_C(4.19008474446736834e-1), REAL_C(5.02404417784273020e-3), REAL_C(9.06923730177615073e-1), \
      -REAL_C(1.11225097399635667e-1), -REAL_C(3.26514640075362406e-1), REAL_C(9.39393868134793808e-2), \
      REAL_C(4.14069894714043721e-2), -REAL_C(2.16530263983360609e-2), -REAL_C(6.67953041092565650e-4), \
      REAL_C(2.18154044382433019e-3), -REAL_C(2.62795924501147912e-4), -REAL_C(9.32008077263815366e-5)}, \
     {REAL_C(4.34982024717498091e-3), REAL_C(1.57043350541346061e+0), -REAL_C(2.88898694907671671e-1), \
      -REAL_C(1.13080899916065758e+0), REAL_C(4.06684848837665203e-1), REAL_C(2.15079574277514368e-1), \
      -REAL_C(1.31291783500191994e-1), -REAL_C(4.27581516784487827e-3), REAL_C(1.70709844169529452e-2), \
      -REAL_C(2.90896820080877852e-3), -REAL_C(9.16766639018285617e-4), REAL_C(3.29269486272559364e-4)}}, \
    {REAL_C(0.), REAL_C(1.04499999999999993e+0), REAL_C(9.56937799043062309e-1), 9, 10, \
     {REAL_C(5.35467704429718250e-1), REAL_C(1.51357051117096963e-2), -REAL_C(3.05531177969466272e-1), \
      REAL_C(9.89658201868661991e-2), REAL_C(3.05135902402533278e-2), -REAL_C(2.30877738024996872e-2), \
      REAL_C(2.55030111258419071e-3), REAL_C(1.47236778923881778e-3), -REAL_C(4.61163744426384145e-4), \
      REAL_C(2.63179257460660381e-6)}, \
     {REAL_C(1.44839531108773359e-2), -REAL_C(5.84744021609954867e-1), REAL_C(2.84108196353359932e-1), \
      REAL_C(1.16726560906630195e-1), -REAL_C(1.10428766186618330e-1), REAL_C(1.49424780652776101e-2), \
      REAL_C(9.74573721615645122e-3), -REAL_C(3.98697578092560394e-3), REAL_C(1.62690783405808570e-4), \
      REAL_C(2.28734744824058274e-4), -REAL_C(5.80598484961455786e-5)}}, \
    {REAL_C(2.09), -REAL_C(1.04499999999999993e+0), REAL_C(9.56937799043062309e-1), 8, 8, \
     {REAL_C(1.28267325475824201e-1), -REAL_C(1.59974952689210193e-1), REAL_C(7.31876777283342883e-2), \
      -REAL_C(6.03341756314770741e-3), -REAL_C(8.25505826923749429e-3), REAL_C(3.84494287280219777e-3), \
      -REAL_C(5.40241034087955122e-4), -REAL_C(1.40391640977827854e-4), REAL_C(6.44822251131735552e-5)}, \
     {-REAL_C(1.53086081995339490e-1), REAL_C(1.40071151898272322e-1), -REAL_C(1.73137514312311155e-2), \
      -REAL_C(3.15939011570565628e-2), REAL_C(1.83393323137599658e-2), -REAL_C(3.10763492600551767e-3), \
      -REAL_C(8.17450074227650341e-4), REAL_C(4.95893375869159003e-4), -REAL_C(7.60118673475642553e-5)}}, \
    {REAL_C(2.98), -REAL_C(2.53500000000000014e+0), REAL_C(2.24719101123595477e+0), 5, 5, \
     {REAL_C(1.48309115523028411e-2), -REAL_C(1.10827615737743822e-2), REAL_C(3.72265039571619601e-3), \
      -REAL_C(7.09543991974192004e-4), REAL_C(7.33423129841212084e-5), -REAL_C(1.15727770414950082e-6)}, \
     {-REAL_C(2.49050323424267611e-2), REAL_C(1.67303006042858714e-2), -REAL_C(4.78388560690440074e-3), \
      REAL_C(6.68401309180268409e-4), -REAL_C(1.25042649360228874e-5), -REAL_C(1.16702644245305844e-5)}}, \
    {REAL_C(6.5), -REAL_C(4.74000000000000021e+0), REAL_C(5.68181818181818232e-1), 8, 9, \
     {REAL_C(1.94785506580427345e-4), -REAL_C(7.63522116978156422e-4), REAL_C(1.42992565990869981e-3), \
      -REAL_C(1.68796847845387589e-3), REAL_C(1.39928174226917976e-3), -REAL_C(8.64063569753577743e-4), \
      REAL_C(3.89342672538322220e-4), -REAL_C(9.97689952930635397e-5), REAL_C(4.78267577513511941e-6)}, \
     {-REAL_C(4.33663076753041949e-4), REAL_C(1.62470672928840122e-3), -REAL_C(2.88254497277541655e-3), \
      REAL_C(3.18764633720774451e-3), -REAL_C(2.41891622233840692e-3), REAL_C(1.29204706931427800e-3), \
      -REAL_C(4.69061800312796341e-4), REAL_C(7.67982862148008753e-5), REAL_C(4.33736346824519322e-5), \
      -REAL_C(2.76202942968613047e-5)}}}
#define CAMB_BESSEL_GAMMA_ONE_THIRD REAL_C(2.6789385347077476336556929409746776441287) /**< Gamma(1/3) in the turning-point expansion. */
#define CAMB_BESSEL_GAMMA_TWO_THIRDS REAL_C(1.3541179394264004169452880281545137855193) /**< Gamma(2/3) in the turning-point expansion. */
#define CAMB_BESSEL_TURNING_NORMALIZATION REAL_C(21.269446210866192327578009800093742193571) /**< Denominator in the turning-point normalization. */
#define CAMB_BESSEL_TURNING_SCALE REAL_C(6.) /**< Numerator of the turning-point expansion variable. */
/** Polynomial corrections in the turning-point expansion. */
#define CAMB_BESSEL_TURNING_CORRECTION_VALUES \
  { \
    {REAL_RATIO(1, 45), REAL_RATIO(-1, 18)}, \
    {REAL_RATIO(-1, 420), REAL_RATIO(1, 36), REAL_RATIO(-1, 36)}, \
    {REAL_RATIO(-1, 8100), REAL_RATIO(1, 648), REAL_RATIO(-7, 3240), REAL_RATIO(1, 1620)}, \
    {REAL_RATIO(-13, 28350), REAL_RATIO(19, 11340), REAL_RATIO(-1, 810), REAL_RATIO(1, 4536)}, \
    {REAL_RATIO(-7939, 224532000), REAL_RATIO(121, 874800), REAL_RATIO(-71, 583200), \
     REAL_RATIO(1, 29160), REAL_RATIO(-1, 349920)}, \
  }
#define CAMB_BESSEL_DEBYE_PHASE_VALUES {REAL_RATIO(2, 24), REAL_RATIO(3, 24)} /**< Leading Debye phase coefficients. */
#define CAMB_BESSEL_DEBYE_AMPLITUDE_VALUES {REAL_RATIO(1, 4), REAL_RATIO(1, 16)} /**< Leading Debye amplitude coefficients. */
/** Higher-order Debye phase coefficients. */
#define CAMB_BESSEL_DEBYE_PHASE_HIGH_VALUES \
  {REAL_RATIO(16, 5760), REAL_RATIO(-1512, 5760), REAL_RATIO(-3654, 5760), \
    REAL_RATIO(-375, 5760)}
/** Higher-order Debye amplitude coefficients. */
#define CAMB_BESSEL_DEBYE_AMPLITUDE_HIGH_VALUES \
  {REAL_RATIO(1, 4), REAL_RATIO(288, 128), REAL_RATIO(232, 128), \
    REAL_RATIO(13, 128)}
#define CAMB_BESSEL_GRID_BOUNDARY_VALUES {1., 5., 25., 150.} /**< Phase transitions between Bessel regions. */
#define CAMB_BESSEL_GRID_SPACING_VALUES {REAL_C(.01), REAL_C(.1), REAL_C(.2), .5, REAL_C(.7)} /**< Nominal phase increments before accuracy boosts. */
#define CAMB_BESSEL_GRID_PHASE_MARGIN REAL_C(6.) /**< Projection order margin in units of pi. */
#define CAMB_BESSEL_GRID_LOW_PHASE REAL_C(15.) /**< Threshold for the low-q order floor. */
#define CAMB_BESSEL_GRID_LOW_ORDER REAL_C(17.) /**< Minimum multipole ceiling at low q. */
#define CAMB_BESSEL_MAX_ELL ((size_t)8192) /**< Maximum multipole supported by spherical-Bessel routines. */
#define CAMB_BESSEL_EVANESCENT_RATIO REAL_C(.25) /**< Safe x/ell for the absolute series bound. */
#define CAMB_BESSEL_LOG_FLOOR ((REAL_MIN_EXP - REAL_MANT_DIG - 2) * MATH_LN_TWO) /**< One guard bit below half the smallest subnormal in log units. */
#define CAMB_BESSEL_TAIL_WIDTHS REAL_C(16.) /**< Airy widths retained beyond the turning point. */
#define CAMB_BESSEL_SERIES_TERMS ((size_t)16) /**< Terms retained in the small-argument Bessel series. */
#define CAMB_BESSEL_RECURRENCE_FIXED_MARGIN ((size_t)32) /**< Fixed safety margin for Bessel recurrence start. */
#define CAMB_BESSEL_RECURRENCE_ELL_MARGIN_FACTOR ((size_t)8) /**< Multiplicative ell-dependent recurrence margin. */
#define CAMB_BESSEL_SMALL_ARGUMENT_THRESHOLD REAL_C(1e-6) /**< x threshold for small-argument Bessel handling. */
#define CAMB_BESSEL_RECURRENCE_RESCALE_LIMIT REAL_C(1e100) /**< Recurrence magnitude triggering rescaling. */
#define CAMB_BESSEL_RECURRENCE_RESCALE_FACTOR REAL_C(1e-100) /**< Factor applied when rescaling the recurrence. */
#define CAMB_BESSEL_SERIES_TRANSITION REAL_C(.5) /**< x threshold separating Bessel-series regimes. */
/** @} */

/** @name Redshift selections and bias
 * @{
 */
#define CAMB_MAX_WINDOWS 64 /**< Maximum indexed redshift selections in one scalar run. */
#define CAMB_WINDOW_MINIMUM_SCALE REAL_C(1e-4) /**< Earliest scale factor sampled on the thermal window grid. */
#define CAMB_WINDOW_LENS_PHASE REAL_C(18.) /**< Window lensing support in units of ell / chi_peak. */
#define CAMB_WINDOW_LENS_DIRECT_FACTOR REAL_C(2.) /**< Extra modes for lensing before switching to Limber. */
#define CAMB_WINDOW_DENSITY_PHASE REAL_C(2.5) /**< Density projection support in units of ell / chi_min. */
#define CAMB_WINDOW_RADIAL_FLOOR REAL_C(.05) /**< Minimum radial support of a density selection, Mpc^-1. */
#define CAMB_WINDOW_RADIAL_CAP REAL_C(.5) /**< Cap on the inverse radial width used for source sampling, Mpc^-1. */
#define CAMB_WINDOW_RESOLVED_SIGMAS REAL_C(8.) /**< Radial modes retained in units of inverse selection width. */
#define CAMB_WINDOW_LENS_SWITCH REAL_C(50.) /**< Base Limber order for lensing windows. */
#define CAMB_WINDOW_COUNTS_SWITCH REAL_C(12.) /**< First-order Limber switch in units of distance / width. */
#define CAMB_WINDOW_DENSITY_SWITCH REAL_C(7.) /**< Lower switch when smooth density dominates the counts. */
#define CAMB_WINDOW_DENSITY_SHARPNESS REAL_C(10.) /**< Bound on the normalized third derivative of the density. */
#define CAMB_WINDOW_DENSITY_RESIDUAL REAL_C(.025) /**< Maximum relative size of other terms for the lower switch. */
#define CAMB_WINDOW_NARROW_RATIO REAL_C(.02) /**< Width over distance below which low orders need extra support. */
#define CAMB_WINDOW_TAIL_MIN_ELL REAL_C(20.) /**< Minimum tail order for window projection. */
#define CAMB_WINDOW_TAIL_MAX_ELL REAL_C(160.) /**< Maximum tail order for narrow windows and 21 cm. */
#define CAMB_WINDOW_TAIL_WIDTHS REAL_C(4.) /**< Tail order in units of distance over width. */
#define CAMB_WINDOW_LENS_STEP_RATIO REAL_C(2.) /**< Phase spacing ratio for smooth lensing kernels. */
#define CAMB_WINDOW_LIMBER_STEP_RATIO REAL_C(4.) /**< Additional coarsening when only Limber kernels remain. */
#define CAMB_WINDOW_DENSITY_STEP REAL_C(.6) /**< Maximum phase spacing in units of pi at the farthest tracer. */
#define CAMB_WINDOW_BESSEL_BOOST REAL_C(8.) /**< Wider early integration interval for scalar redshift windows. */
#define CAMB_WINDOW_LIMBER_PHI 100u /**< Default potential Limber threshold with redshift windows. */
#define CAMB_BIAS_GRID_RESIDUAL_RELATIVE_TOLERANCE REAL_C(1e-12) /**< Relative residual limit for bias-grid solves. */
#define CAMB_WINDOW_SCAN_SIGMAS REAL_C(8.) /**< Source-window support half-width in sigmas. */
/** @} */

/** @name CMB lensing and remapping
 * @{
 */
#define CMB_LENS_ELL_PADDING 20 /**< Extra lensing ell margin above lmax. */
#define CAMB_LENS_MARGIN 200 /**< Default margin between the scalar input and requested lensed output. */
#define CAMB_LENS_CONVOLUTION_GAP 50 /**< Extra multipoles kept during curved-sky convolution. */
#define CAMB_LENS_CONVOLUTION_MARGIN (CAMB_LENS_MARGIN - CAMB_LENS_CONVOLUTION_GAP) /**< Padding before multipole sampling. */
#define CAMB_LENS_ALTERNATE_MARGIN 250 /**< Minimum padding for CAMB's alternate lensing prescriptions. */
#define CAMB_LENS_TEMPLATE_TAIL 750 /**< Tail from the padded convolution boundary. */
#define CAMB_LENS_TEMPLATE_EXTENSION (CAMB_LENS_TEMPLATE_TAIL - CAMB_LENS_CONVOLUTION_MARGIN) /**< Extra high-ell template orders available beyond the input band. */
#define CAMB_LENS_DENSE_END 15 /**< Last consecutive order of lens correlation sums. */
#define CAMB_LENS_REFINE_ABOVE 3500 /**< Refine angular steps above this input multipole. */
#define CAMB_LENS_REFINEMENT CAMB_SAMPLE_C(1.3) /**< High-multipole angular refinement. */
#define CAMB_LENS_SAMPLES_PER_ELL REAL_C(2.) /**< Angular intervals per input multipole before boosting. */
#define CAMB_LENS_FLAT_BESSEL_STEP REAL_C(.05) /**< Spacing of the flat-sky cylindrical Bessel table. */
#define CAMB_LENS_FLAT_BB_REFINEMENT 2u /**< Extra flat-sky angle sampling for accurate BB. */
#define CAMB_LENS_RANGE_DIVISOR REAL_C(32.) /**< Fractional angular coverage denominator for approximate BB. */
#define CAMB_LENS_STRIDE REAL_C(10.) /**< Approximate high-ell step in the angular correlation sum. */
#define CAMB_LENS_TAPER_RADIANS CAMB_SAMPLE_C(.003) /**< Width of the Gaussian angular taper in radians. */
#define CAMB_LENS_TAPER_WIDTHS 3 /**< Start the angular taper this many widths before the boundary. */
#define CAMB_LENS_SANITY_ELL 10 /**< Order at which to check the deflection amplitude. */
#define CAMB_LENS_SANITY_AMPLITUDE REAL_C(1.e-7) /**< CAMB limit on low-order deflection power. */
#define CAMB_LENS_SERIES_TRANSITION REAL_C(.06) /**< Transition for the lensing series approximation. */
#define CMB_PROJECTION_LENS_LMAX 3000u /**< Minimum input multipole for dense lens remapping. */
#define CMB_PROJECTION_LIMBER_ELL_SCALE REAL_C(400.) /**< CAMB CMB-only projection threshold at unit accuracy. */
#define CMB_PROJECTION_MAX_TEMPLATE_DEFLECTION REAL_C(1e-7) /**< CAMB rejection limit for the extrapolated deflection power. */
/** @} */

/** @name Lensing and primordial bispectra
 * @{
 */
#define CAMB_BISPECTRUM_MAX_NODES 161000 /**< 48000 phase units at boost 3 plus low-q logarithmic knots. */
#define CAMB_BISPECTRUM_MAX_DELTAS 5 /**< Number of triangle offsets in the CAMB INI interface. */
#define CAMB_BISPECTRUM_EVEN_CHANNELS 8 /**< All triples of temperature and E polarization. */
#define CAMB_BISPECTRUM_ODD_CHANNELS 12 /**< One B leg and two temperature or E legs. */
#define CAMB_BISPECTRUM_EARLY_EXTENT REAL_C(10.) /**< Extra negative conformal time in recombination start times per boost. */
#define CAMB_BISPECTRUM_POWER_SCALE REAL_C(1e10) /**< InternalScale on beta and power in CAMB's primordial calculation. */
#define CAMB_BISPECTRUM_SUPPORT_ELL 2000 /**< Last order increasing the primordial radial mode support. */
/** @} */

/** @} */

/** @defgroup constants_matter Matter transfer and nonlinear structure
 * @ingroup flow_constants
 * @{
 */

/** @name Matter transfer sampling and nonlinear epochs
 * @{
 */
#define CAMB_MAX_TRANSFER_REDSHIFTS 256 /**< CAMB matter output epochs. */
#define CAMB_TRANSFER_ANCHOR REAL_C(5.e-5) /**< Join the largest-scale modes to the acoustic grid here, in Mpc^-1. */
#define CAMB_TRANSFER_DENSE_HARMONIC 20 /**< Include every closed eigenmode through this order. */
#define CAMB_TRANSFER_ADIABATIC_COARSENING REAL_C(3.) /**< Reduce the log density below the anchor in flat adiabatic models. */
#define CAMB_TRANSFER_MAX_OVERSHOOT REAL_C(1.08) /**< Limit coarse acoustic steps beyond the requested upper bound. */
#define CAMB_TRANSFER_SUPERHORIZON_END CAMB_SAMPLE_C(.7) /**< End of the coarsest log range in k eta_start. */
#define CAMB_TRANSFER_LINEAR_START REAL_C(8.) /**< Start of uniform acoustic spacing in k eta_start. */
#define CAMB_TRANSFER_LINEAR_END REAL_C(30.) /**< End of uniform acoustic spacing in k eta_start. */
#define CAMB_TRANSFER_OSCILLATION_END REAL_C(90.) /**< Start of the high-k tail in k eta_start. */
#define CAMB_TRANSFER_SUPERHORIZON_DENSITY REAL_C(2.) /**< Logarithmic samples per e-fold at superhorizon scales. */
#define CAMB_TRANSFER_HORIZON_DENSITY REAL_C(20.) /**< Logarithmic samples per e-fold around horizon entry. */
#define CAMB_TRANSFER_LINEAR_DENSITY REAL_C(200.) /**< Uniform samples per Mpc^-1 through early acoustic oscillations. */
#define CAMB_TRANSFER_LINEAR_REFINEMENT CAMB_SAMPLE_C(1.8) /**< Acoustic sampling multiplier in InitTransfer. */
#define CAMB_TRANSFER_OSCILLATION_DENSITY REAL_C(17.) /**< Logarithmic samples per e-fold near the last oscillations. */
#define CAMB_TRANSFER_MERGE_GAP REAL_C(1.e-4) /**< Minimum distance from the last CMB source wavenumber, Mpc^-1. */
#define CAMB_NONLINEAR_NEGLIGIBLE_GROWTH REAL_C(5.e-4) /**< Omit the nonlinear Weyl rescaling below this amplitude change. */
#define CAMB_21CM_NONLINEAR_DISTANCE_MPC REAL_C(10000.) /**< Convert eta_0 k_max to narrow-band growth support. */
#define CAMB_NONLINEAR_K_MAX REAL_C(5.) /**< CAMB nonlinear transfer support per lensing boost, Mpc^-1. */
#define CAMB_NONLINEAR_HIGH_Z_K_MAX REAL_C(20.) /**< Recommended matter support beyond high_z, Mpc^-1. */
#define CAMB_NONLINEAR_HIGH_Z REAL_C(4.) /**< Redshift above which nonlinear matter support is extended. */
#define CAMB_NONLINEAR_HIGH_K_DENSITY REAL_C(3.) /**< Number of nodes per log k in the transfer tail. */
#define CAMB_NONLINEAR_TRANSFER_BOOST REAL_C(1.5) /**< Extra high-precision matter sampling. */
#define CAMB_NONLINEAR_K_OVERSHOOT CAMB_SAMPLE_C(1.05) /**< Upper margin for CAMB's last transfer point. */
#define CAMB_NONLINEAR_EPOCH_COUNT ((size_t)50) /**< Number of epochs sampled for nonlinear corrections. */
#define CAMB_TRANSFER_EPOCH_REDSHIFT_TOLERANCE REAL_C(1.e-8) /**< Width of bracket when inverting optical depth. */
#define CAMB_NONLINEAR_START_REDSHIFT REAL_C(10.) /**< Redshift above which nonlinear corrections start. */
#define CAMB_NONLINEAR_HIGH_ACCURACY_REDSHIFT REAL_C(15.) /**< Early limit at high accuracy. */
#define CAMB_NONLINEAR_HIGH_ACCURACY_BOOST REAL_C(2.5) /**< CAMB boost for extending the redshift range. */
/** @} */

/** @name Variance and the spherical top hat
 * Even series coefficients of 3 j1(x)/x for variance calculations.
 * @{
 */
#define TOPHAT_QUADRATIC (-REAL_C(.1)) /**< Coefficient of (kR)^2 in the spherical top hat. */
#define TOPHAT_QUARTIC REAL_RATIO(1, 280) /**< Coefficient of (kR)^4 in the spherical top hat. */
#define TOPHAT_SEXTIC REAL_RATIO(-1, 15120) /**< Coefficient of (kR)^6 in the spherical top hat. */
#define TOPHAT_SERIES_TRANSITION REAL_C(.1) /**< Transition for the matter-window series. */
#define MATTER_DEFAULT_SIGMA_RADIUS_MPC_H REAL_C(8.) /**< Default sigma_R radius (8 Mpc/h). */
/** @} */

/** @name Second-order density and velocity loops
 * SecondOrderPK.f90 P13 kernels and combined small-momentum P13 + P22 series. Evaluate the ratio for each scale
 * in binary128.
 * @{
 */
/** Channels of the density and velocity loop integrals. */
typedef enum {
  CAMB_LOOP_DENSITY,
  CAMB_LOOP_VELOCITY,
  CAMB_LOOP_CROSS,
  CAMB_LOOP_CHANNELS
} camb_loop_channel_t;
/** Polynomial, logarithmic and asymptotic terms for one second-order loop channel. */
typedef struct {
  real_t constant, quadratic, quartic, log_quadratic, log_constant;
  real_t inverse_square, denominator;
  real_t series_scale, series_slope, series_curvature;
} camb_second_order_loop_coefficients_t;
/** Density and velocity loop coefficients by perturbation kernel. */
#define CAMB_SECOND_ORDER_VALUES \
  { \
    [CAMB_LOOP_DENSITY] = \
      { \
        .constant = -158., \
        .quadratic = 100., \
        .quartic = -42., \
        .log_quadratic = 7., \
        .log_constant = 2., \
        .inverse_square = 12., \
        .denominator = 252., \
        .series_scale = REAL_RATIO(5038, 2205), \
        .series_slope = REAL_RATIO(987, 2519), \
        .series_curvature = REAL_RATIO(441, 5038), \
      }, \
    [CAMB_LOOP_VELOCITY] = \
      { \
        .constant = -82., \
        .quadratic = 4., \
        .quartic = -6., \
        .log_quadratic = 1., \
        .log_constant = 2., \
        .inverse_square = 12., \
        .denominator = 84., \
        .series_scale = REAL_RATIO(94, 245), \
        .series_slope = REAL_RATIO(217, 141), \
        .series_curvature = REAL_RATIO(49, 94), \
      }, \
    [CAMB_LOOP_CROSS] = \
      { \
        .constant = -202., \
        .quadratic = 56., \
        .quartic = -30., \
        .log_quadratic = 5., \
        .log_constant = 4., \
        .inverse_square = 24., \
        .denominator = 252., \
        .series_scale = REAL_RATIO(2558, 2205), \
        .series_slope = REAL_RATIO(819, 1279), \
        .series_curvature = REAL_RATIO(441, 2558), \
      }, \
  }
#define CAMB_SECOND_ORDER_MIN_EPSILON REAL_C(.4) /**< Smallest split interval around r = 1. */
#define CAMB_SECOND_ORDER_SINGULARITY_TOL REAL_C(1e-6) /**< Pole proximity guard in 2nd-order. */
#define CAMB_SECOND_ORDER_ANGULAR_TOL REAL_C(1e-4) /**< Romberg tolerance for angular integral. */
#define CAMB_SECOND_ORDER_ANGULAR_NORM REAL_C(98.) /**< Angular integral normalization (98). */
#define CAMB_SECOND_ORDER_SERIES_LIMIT REAL_C(.003) /**< Low-r split for 2nd-order radial int. */
#define CAMB_SECOND_ORDER_REL_TOL REAL_C(1e-5) /**< Relative radial Romberg tolerance (1e-5). */
#define CAMB_SECOND_ORDER_MID_ROMBERG_STEPS 20u /**< Mid-region Romberg limit (20). */
#define CAMB_SECOND_ORDER_LOW_K_CUTOFF REAL_C(.001) /**< Low-k bypass threshold (1e-3 h/Mpc). */
#define CAMB_SECOND_ORDER_K_WINDOW_FACTOR REAL_C(300.) /**< Upper k integration ratio (300). */
#define CAMB_SECOND_ORDER_MAX_EPSILON REAL_C(.5) /**< Maximum pole padding epsilon (0.5). */
/** @} */

/** @name Halofit and nonlinear scale search
 * Published Takahashi+2012, Smith+2003, and Bird+2012 Halofit coefficients.
 * @{
 */
#define CAMB_HALOFIT_F1_A (-CAMB_SAMPLE_C(.0307)) /**< Matter exponent of f1 in the dark-energy limit. */
#define CAMB_HALOFIT_F1_B (-CAMB_SAMPLE_C(.0732)) /**< Matter exponent of f1 in the curvature limit. */
#define CAMB_HALOFIT_F2_A (-CAMB_SAMPLE_C(.0585)) /**< Matter exponent of f2 in the dark-energy limit. */
#define CAMB_HALOFIT_F2_B (-CAMB_SAMPLE_C(.1423)) /**< Matter exponent of f2 in the curvature limit. */
#define CAMB_HALOFIT_F3_A CAMB_SAMPLE_C(.0743) /**< Matter exponent of f3 in the dark-energy limit. */
#define CAMB_HALOFIT_F3_B CAMB_SAMPLE_C(.0725) /**< Matter exponent of f3 in the curvature limit. */
#define CAMB_HALOFIT_LOG_BASE REAL_C(10.) /**< Base of the logarithmic halo fits. */
#define CAMB_HALOFIT_HALO_EXP_LINEAR REAL_C(4.) /**< Linear damping denominator in the quasi-linear term. */
#define CAMB_HALOFIT_HALO_EXP_QUAD REAL_C(8.) /**< Quadratic damping denominator in the quasi-linear term. */
#define HALOFIT_DISTANCE_INTERVALS ((size_t)1024) /**< Samples used in the distance integral. */
#define HALOFIT_ROOT_ITERATIONS ((size_t)80) /**< Maximum iterations in nonlinear-scale root solves. */
#define HALOFIT_VARIANCE_SAMPLES ((size_t)3000) /**< Samples for the smoothed variance integral. */
#define HALOFIT_DISTANCE_RELATIVE_TOLERANCE REAL_C(1e-7) /**< Relative convergence target for distance integration. */
#define HALOFIT_GAUSSIAN_EXPONENT_CUTOFF REAL_C(745.) /**< Positive exponent magnitude cutoff for Gaussian underflow. */
#define HALOFIT_LOG_RADIUS_MIN (-REAL_C(2.)) /**< Lower bound of the logarithmic smoothing-radius search. */
#define HALOFIT_LOG_RADIUS_MAX REAL_C(3.5) /**< Upper bound of the logarithmic smoothing-radius search. */
#define HALOFIT_VARIANCE_TOLERANCE REAL_C(.001) /**< Relative tolerance for the variance integral. */
#define HALOFIT_LOG_RADIUS_BOUNDARY_MARGIN REAL_C(.0001) /**< Safety margin from search-radius boundaries. */
#define HALOFIT_OMEGA_M_TRANSITION REAL_C(.01) /**< Matter-density threshold for approximation switching. */
#define HALOFIT_LINEAR_K_TRANSITION REAL_C(.005) /**< Wavenumber threshold for linear-regime switching, h/Mpc. */
/** @} */

/** @name Takahashi and Bird coefficients
 * @{
 */
#define CAMB_HALOFIT_TAKAHASHI_GAMMA_0 CAMB_SAMPLE_C(.1971) /**< Constant term in the gamma fit. */
#define CAMB_HALOFIT_TAKAHASHI_GAMMA_N (-CAMB_SAMPLE_C(.0843)) /**< Effective-index term in the gamma fit. */
#define CAMB_HALOFIT_TAKAHASHI_GAMMA_C CAMB_SAMPLE_C(.8460) /**< Spectral-curvature term in the gamma fit. */
#define CAMB_HALOFIT_TAKAHASHI_A_0 CAMB_SAMPLE_C(1.5222) /**< Constant term in the log10(a) fit. */
#define CAMB_HALOFIT_TAKAHASHI_A_N CAMB_SAMPLE_C(2.8553) /**< Effective-index term in the log10(a) fit. */
#define CAMB_HALOFIT_TAKAHASHI_A_N2 CAMB_SAMPLE_C(2.3706) /**< Squared-index term in the log10(a) fit. */
#define CAMB_HALOFIT_TAKAHASHI_A_N3 CAMB_SAMPLE_C(.9903) /**< Cubic-index term in the log10(a) fit. */
#define CAMB_HALOFIT_TAKAHASHI_A_N4 CAMB_SAMPLE_C(.2250) /**< Quartic-index term in the log10(a) fit. */
#define CAMB_HALOFIT_TAKAHASHI_A_C (-CAMB_SAMPLE_C(.6038)) /**< Spectral-curvature term in the log10(a) fit. */
#define CAMB_HALOFIT_TAKAHASHI_A_W CAMB_SAMPLE_C(.1749) /**< Omega_de (1+w) term in the log10(a) fit. */
#define CAMB_HALOFIT_TAKAHASHI_B_0 (-CAMB_SAMPLE_C(.5642)) /**< Constant term in the log10(b) fit. */
#define CAMB_HALOFIT_TAKAHASHI_B_N CAMB_SAMPLE_C(.5864) /**< Effective-index term in the log10(b) fit. */
#define CAMB_HALOFIT_TAKAHASHI_B_N2 CAMB_SAMPLE_C(.5716) /**< Squared-index term in the log10(b) fit. */
#define CAMB_HALOFIT_TAKAHASHI_B_C (-CAMB_SAMPLE_C(1.5474)) /**< Spectral-curvature term in the log10(b) fit. */
#define CAMB_HALOFIT_TAKAHASHI_B_W CAMB_SAMPLE_C(.2279) /**< Omega_de (1+w) term in the log10(b) fit. */
#define CAMB_HALOFIT_TAKAHASHI_C_0 CAMB_SAMPLE_C(.3698) /**< Constant term in the log10(c) fit. */
#define CAMB_HALOFIT_TAKAHASHI_C_N CAMB_SAMPLE_C(2.0404) /**< Effective-index term in the log10(c) fit. */
#define CAMB_HALOFIT_TAKAHASHI_C_N2 CAMB_SAMPLE_C(.8161) /**< Squared-index term in the log10(c) fit. */
#define CAMB_HALOFIT_TAKAHASHI_C_C CAMB_SAMPLE_C(.5869) /**< Spectral-curvature term in the log10(c) fit. */
#define CAMB_HALOFIT_TAKAHASHI_NU_0 CAMB_SAMPLE_C(5.2105) /**< Constant term in the log10(nu) fit. */
#define CAMB_HALOFIT_TAKAHASHI_NU_N CAMB_SAMPLE_C(3.6902) /**< Effective-index term in the log10(nu) fit. */
#define CAMB_HALOFIT_TAKAHASHI_ALPHA_0 CAMB_SAMPLE_C(6.0835) /**< Constant term in the alpha fit. */
#define CAMB_HALOFIT_TAKAHASHI_ALPHA_N CAMB_SAMPLE_C(1.3373) /**< Effective-index term in the alpha fit. */
#define CAMB_HALOFIT_TAKAHASHI_ALPHA_N2 (-CAMB_SAMPLE_C(.1959)) /**< Squared-index term in the alpha fit. */
#define CAMB_HALOFIT_TAKAHASHI_ALPHA_C (-CAMB_SAMPLE_C(5.5274)) /**< Spectral-curvature term in the alpha fit. */
#define CAMB_HALOFIT_TAKAHASHI_BETA_0 CAMB_SAMPLE_C(2.0379) /**< Constant term in the beta fit. */
#define CAMB_HALOFIT_TAKAHASHI_BETA_N (-CAMB_SAMPLE_C(.7354)) /**< Effective-index term in the beta fit. */
#define CAMB_HALOFIT_TAKAHASHI_BETA_N2 CAMB_SAMPLE_C(.3157) /**< Squared-index term in the beta fit. */
#define CAMB_HALOFIT_TAKAHASHI_BETA_N3 CAMB_SAMPLE_C(1.2490) /**< Cubic-index term in the beta fit. */
#define CAMB_HALOFIT_TAKAHASHI_BETA_N4 CAMB_SAMPLE_C(.3980) /**< Quartic-index term in the beta fit. */
#define CAMB_HALOFIT_TAKAHASHI_BETA_C (-CAMB_SAMPLE_C(.1682)) /**< Spectral-curvature term in the beta fit. */
#define CAMB_HALOFIT_TAKAHASHI_BETA_FNU_0 CAMB_SAMPLE_C(1.081) /**< Constant term in the neutrino part of beta fit. */
#define CAMB_HALOFIT_TAKAHASHI_BETA_FNU_N2 CAMB_SAMPLE_C(.395) /**< Squared-index term in the neutrino part of beta fit. */
#define CAMB_HALOFIT_TAKAHASHI_BIRD_NU_BOOST_NUM_F CAMB_SAMPLE_C(47.48) /**< Neutrino coefficient of k^2 in the linear enhancement. */
#define CAMB_HALOFIT_TAKAHASHI_BIRD_NU_BOOST_DENOM REAL_C(1.5) /**< Coefficient of k^2 in the enhancement denominator. */
#define CAMB_HALOFIT_TAKAHASHI_BIRD_NU_HALO_SCALE CAMB_SAMPLE_C(.977) /**< Neutrino-fraction correction to one-halo power. */
#define CAMB_HALOFIT_TAKAHASHI_K_CORR_SCALE REAL_C(100.) /**< Squared wavenumber scale of the Peacock correction. */
/** @} */

/** @name Smith coefficients
 * @{
 */
#define CAMB_HALOFIT_SMITH_GAMMA_0 CAMB_SAMPLE_C(.86485) /**< Constant term in the gamma fit. */
#define CAMB_HALOFIT_SMITH_GAMMA_N CAMB_SAMPLE_C(.2989) /**< Effective-index term in the gamma fit. */
#define CAMB_HALOFIT_SMITH_GAMMA_C CAMB_SAMPLE_C(.1631) /**< Spectral-curvature term in the gamma fit. */
#define CAMB_HALOFIT_SMITH_GAMMA_2012_DELTA_0 CAMB_SAMPLE_C(.3159) /**< Constant term in the Bird gamma shift fit. */
#define CAMB_HALOFIT_SMITH_GAMMA_2012_DELTA_N (-CAMB_SAMPLE_C(.0765)) /**< Effective-index term in the Bird gamma shift fit. */
#define CAMB_HALOFIT_SMITH_GAMMA_2012_DELTA_C (-CAMB_SAMPLE_C(.8350)) /**< Spectral-curvature term in the Bird gamma shift fit. */
#define CAMB_HALOFIT_SMITH_A_0 CAMB_SAMPLE_C(1.4861) /**< Constant term in the log10(a) fit. */
#define CAMB_HALOFIT_SMITH_A_N CAMB_SAMPLE_C(1.83693) /**< Effective-index term in the log10(a) fit. */
#define CAMB_HALOFIT_SMITH_A_N2 CAMB_SAMPLE_C(1.67618) /**< Squared-index term in the log10(a) fit. */
#define CAMB_HALOFIT_SMITH_A_N3 CAMB_SAMPLE_C(.7940) /**< Cubic-index term in the log10(a) fit. */
#define CAMB_HALOFIT_SMITH_A_N4 CAMB_SAMPLE_C(.1670756) /**< Quartic-index term in the log10(a) fit. */
#define CAMB_HALOFIT_SMITH_A_C (-CAMB_SAMPLE_C(.620695)) /**< Spectral-curvature term in the log10(a) fit. */
#define CAMB_HALOFIT_SMITH_B_0 CAMB_SAMPLE_C(.9463) /**< Constant term in the log10(b) fit. */
#define CAMB_HALOFIT_SMITH_B_N CAMB_SAMPLE_C(.9466) /**< Effective-index term in the log10(b) fit. */
#define CAMB_HALOFIT_SMITH_B_N2 CAMB_SAMPLE_C(.3084) /**< Squared-index term in the log10(b) fit. */
#define CAMB_HALOFIT_SMITH_B_C (-CAMB_SAMPLE_C(.940)) /**< Spectral-curvature term in the log10(b) fit. */
#define CAMB_HALOFIT_SMITH_C_0 (-CAMB_SAMPLE_C(.2807)) /**< Constant term in the log10(c) fit. */
#define CAMB_HALOFIT_SMITH_C_N CAMB_SAMPLE_C(.6669) /**< Effective-index term in the log10(c) fit. */
#define CAMB_HALOFIT_SMITH_C_N2 CAMB_SAMPLE_C(.3214) /**< Squared-index term in the log10(c) fit. */
#define CAMB_HALOFIT_SMITH_C_C (-CAMB_SAMPLE_C(.0793)) /**< Spectral-curvature term in the log10(c) fit. */
#define CAMB_HALOFIT_SMITH_MU_0 (-CAMB_SAMPLE_C(3.54419)) /**< Constant term in the log10(mu) fit. */
#define CAMB_HALOFIT_SMITH_MU_N CAMB_SAMPLE_C(.19086) /**< Effective-index term in the log10(mu) fit. */
#define CAMB_HALOFIT_SMITH_NU_0 CAMB_SAMPLE_C(.95897) /**< Constant term in the log10(nu) fit. */
#define CAMB_HALOFIT_SMITH_NU_N CAMB_SAMPLE_C(1.2857) /**< Effective-index term in the log10(nu) fit. */
#define CAMB_HALOFIT_SMITH_ALPHA_0 CAMB_SAMPLE_C(1.38848) /**< Constant term in the alpha fit. */
#define CAMB_HALOFIT_SMITH_ALPHA_N CAMB_SAMPLE_C(.3701) /**< Effective-index term in the alpha fit. */
#define CAMB_HALOFIT_SMITH_ALPHA_N2 (-CAMB_SAMPLE_C(.1452)) /**< Squared-index term in the alpha fit. */
#define CAMB_HALOFIT_SMITH_BETA_0 CAMB_SAMPLE_C(.8291) /**< Constant term in the beta fit. */
#define CAMB_HALOFIT_SMITH_BETA_N CAMB_SAMPLE_C(.9854) /**< Effective-index term in the beta fit. */
#define CAMB_HALOFIT_SMITH_BETA_N2 CAMB_SAMPLE_C(.3400) /**< Squared-index term in the beta fit. */
#define CAMB_HALOFIT_SMITH_BETA_FNU_0 (-CAMB_SAMPLE_C(6.4868)) /**< Constant term in the neutrino part of beta fit. */
#define CAMB_HALOFIT_SMITH_BETA_FNU_N2 CAMB_SAMPLE_C(1.4373) /**< Squared-index term in the neutrino part of beta fit. */
/** @} */

/** @name HMcode collapse, halo abundance and concentration
 * Published HMcode (Mead et al. 2015/2016/2020/2021), ST, Dolag, EH98/99 fits.
 * @{
 */
#define CAMB_HMCODE_COLLAPSE_COEFFS 4 /**< Collapse fit polynomial length. */
/** Coefficient rows of the four Mead (2017) spherical-collapse fits. */
typedef enum {
  CAMB_COLLAPSE_THRESHOLD_DENSITY,
  CAMB_COLLAPSE_THRESHOLD_GROWTH,
  CAMB_COLLAPSE_VIRIAL_DENSITY,
  CAMB_COLLAPSE_VIRIAL_GROWTH,
  CAMB_COLLAPSE_FITS
} camb_collapse_fit_t;
/** Eq. A3 coefficients by quantity. */
#define CAMB_HMCODE_COLLAPSE_VALUES \
  { \
    [CAMB_COLLAPSE_THRESHOLD_DENSITY] = {-REAL_C(.0069), -REAL_C(.0208), REAL_C(.0312), REAL_C(.0021)}, \
    [CAMB_COLLAPSE_THRESHOLD_GROWTH] = {REAL_C(.0001), -REAL_C(.0647), -REAL_C(.0417), REAL_C(.0646)}, \
    [CAMB_COLLAPSE_VIRIAL_DENSITY] = {-REAL_C(.79), -REAL_C(10.17), REAL_C(2.51), REAL_C(6.51)}, \
    [CAMB_COLLAPSE_VIRIAL_GROWTH] = {-REAL_C(1.89), REAL_C(.38), REAL_C(18.8), -REAL_C(15.87)}, \
  }
#define CAMB_HMCODE_COLLAPSE_PREFACTOR REAL_C(.15) /**< Einstein–de Sitter threshold divided by (12 pi)^(2/3). */
#define CAMB_HMCODE_COLLAPSE_NU_COEFF REAL_C(.041) /**< Fractional threshold decrease per unit neutrino fraction. */
#define CAMB_HMCODE_EDS_VIRIAL_PI_SQUARED_FACTOR REAL_C(18.) /**< Einstein-de Sitter virial overdensity divided by pi squared. */
#define CAMB_HMCODE_VIRIAL_NU_COEFF REAL_C(.763) /**< Fractional virial increase per unit neutrino fraction. */
#define CAMB_HMCODE_ST_NORMALIZATION REAL_C(.21616) /**< Sheth–Tormen mass function normalization. */
#define CAMB_HMCODE_ST_ELLIPSOIDAL_Q REAL_C(.707) /**< Ellipsoidal collapse coefficient q in the mass function. */
#define CAMB_HMCODE_ST_EXPONENT_P REAL_C(.3) /**< Sheth–Tormen low-mass exponent p. */
#define CAMB_HMCODE_DOLAG_EXPONENT (-REAL_C(.55)) /**< Exponent of the vacuum correction to the growth rate. */
#define CAMB_HMCODE_DOLAG_CONCENTRATION_A REAL_RATIO(1, 11) /**< Reference scale factor in the concentration correction. */
#define CAMB_HMCODE_CONCENTRATION_VANILLA REAL_C(4.) /**< Baseline halo concentration amplitude. */
#define CAMB_HMCODE_CONCENTRATION_2020 REAL_C(5.196) /**< HMcode 2020 concentration amplitude. */
#define CAMB_HMCODE_INITIAL_GROWTH_DEFICIT REAL_C(.6) /**< Initial growth-index reduction per unit non-matter fraction. */
#define CAMB_HMCODE_RVIR_SIGMA8_R_SCALE REAL_C(8.) /**< Top-hat radius for sigma8, Mpc/h. */
#define CAMB_HMCODE_RVIR_DISPLACEMENT_R_SCALE REAL_C(100.) /**< Smoothing radius of the displacement statistic, Mpc/h. */
#define CAMB_HMCODE_COLD_HALO_FRAC_R_SCALE REAL_C(.01) /**< Halo mass fraction defining the formation radius. */
/** @} */

/** @name HMcode stellar and gas feedback
 * @{
 */
#define CAMB_HMCODE_FEEDBACK_THETA_REF REAL_C(7.8) /**< Reference log10 of the AGN heating temperature in kelvin. */
#define CAMB_HMCODE_FEEDBACK_STAR_0 REAL_C(.0201) /**< Reference stellar fraction at redshift zero. */
#define CAMB_HMCODE_FEEDBACK_STAR_THETA REAL_C(.003) /**< Temperature term in the stellar fraction fit. */
#define CAMB_HMCODE_FEEDBACK_STAR_Z0 REAL_C(.409) /**< Redshift term in the stellar fraction fit. */
#define CAMB_HMCODE_FEEDBACK_STAR_ZTHETA REAL_C(.0224) /**< Mixed temperature and redshift term for stellar fraction. */
#define CAMB_HMCODE_FEEDBACK_MASS_0 REAL_C(13.87) /**< Reference log gas retention mass at redshift zero. */
#define CAMB_HMCODE_FEEDBACK_MASS_THETA REAL_C(1.81) /**< Temperature term in the log gas retention mass fit. */
#define CAMB_HMCODE_FEEDBACK_MASS_Z0 REAL_C(.108) /**< Redshift term in the log gas retention mass fit. */
#define CAMB_HMCODE_FEEDBACK_MASS_ZTHETA REAL_C(.195) /**< Mixed temperature and redshift term for log gas retention mass. */
#define CAMB_HMCODE_FEEDBACK_HALO_0 REAL_C(3.44) /**< Reference halo concentration at redshift zero. */
#define CAMB_HMCODE_FEEDBACK_HALO_THETA REAL_C(.496) /**< Temperature term in the halo concentration fit. */
#define CAMB_HMCODE_FEEDBACK_HALO_Z0 REAL_C(.0671) /**< Redshift term in the halo concentration fit. */
#define CAMB_HMCODE_FEEDBACK_HALO_ZTHETA REAL_C(.0371) /**< Mixed temperature and redshift term for halo concentration. */
#define CAMB_HMCODE_FEEDBACK_2016_POWER REAL_C(1.5) /**< Exponent of the Dolag concentration correction in 2016. */
/** @} */

/** @name HMcode scale damping and halo size
 * @{
 */
#define CAMB_HMCODE_DAMPING_2015_FRAC REAL_C(.188) /**< Two-halo damping amplitude in the 2015 fit. */
#define CAMB_HMCODE_DAMPING_2015_POW REAL_C(4.29) /**< Sigma8 exponent in the damping fraction. */
#define CAMB_HMCODE_DAMPING_2015_ALPHA0 REAL_C(2.93) /**< Halo transition exponent at zero effective index. */
#define CAMB_HMCODE_DAMPING_2015_BASE REAL_C(1.77) /**< Base raised to the effective spectral index in alpha. */
#define CAMB_HMCODE_DAMPING_2016_FRAC REAL_C(.0095) /**< Two-halo damping amplitude in the 2016 fit. */
#define CAMB_HMCODE_DAMPING_2016_POW REAL_C(1.37) /**< Displacement exponent in the damping fraction. */
#define CAMB_HMCODE_DAMPING_2016_ALPHA0 REAL_C(3.24) /**< Halo transition exponent at zero effective index. */
#define CAMB_HMCODE_DAMPING_2016_BASE REAL_C(1.85) /**< Base raised to the effective spectral index in alpha. */
#define CAMB_HMCODE_DAMPING_2020_FRAC REAL_C(.2696) /**< Two-halo damping amplitude in the 2020 fit. */
#define CAMB_HMCODE_DAMPING_2020_POW REAL_C(.9403) /**< Cold sigma8 exponent in the damping fraction. */
#define CAMB_HMCODE_DAMPING_2020_ALPHA0 REAL_C(1.875) /**< Halo transition exponent at zero effective index. */
#define CAMB_HMCODE_DAMPING_2020_BASE REAL_C(1.603) /**< Base raised to the effective spectral index in alpha. */
#define CAMB_HMCODE_DAMPING_2020_K0 REAL_C(.05699) /**< Damping scale at unit cold sigma8, h/Mpc. */
#define CAMB_HMCODE_DAMPING_2020_KS8 (-REAL_C(1.089)) /**< Cold sigma8 exponent of the damping scale. */
#define CAMB_HMCODE_DAMPING_2020_KEXP REAL_C(2.85) /**< Power of k relative to the damping scale. */
#define CAMB_HMCODE_DAMPING_ALPHA_MIN REAL_C(.5) /**< Lower limit on the halo transition exponent. */
#define CAMB_HMCODE_DAMPING_ALPHA_MAX REAL_C(2.) /**< Upper limit on the halo transition exponent. */
#define CAMB_HMCODE_DEWIGGLE_K_0 REAL_C(.584) /**< Wavenumber cutoff times the displacement dispersion. */
#define CAMB_HMCODE_BLOATING_0 REAL_C(.1281) /**< Halo profile dilation at unit cold sigma8. */
#define CAMB_HMCODE_BLOATING_S8 (-REAL_C(.3644)) /**< Cold sigma8 exponent of profile dilation. */
#define CAMB_HMCODE_DAMPING_FB_K0 REAL_C(.05618) /**< Feedback damping scale at unit cold sigma8, h/Mpc. */
#define CAMB_HMCODE_DAMPING_FB_KS8 (-REAL_C(1.013)) /**< Cold sigma8 exponent of feedback damping. */
/** @} */

/** @name Eisenstein and Hu transfer function
 * @{
 */
#define CAMB_HMCODE_EH_WIGGLE_SCALE REAL_C(.43) /**< Sound-horizon multiplier in the shape transition. */
#define CAMB_HMCODE_EH_T0_COEFF REAL_C(1.8) /**< Coefficient of q in the no-wiggle logarithm. */
#define CAMB_HMCODE_EH_T0_NUM0 REAL_C(14.2) /**< Constant part of the transfer denominator coefficient. */
#define CAMB_HMCODE_EH_T0_NUM1 REAL_C(731.) /**< Variable part of the transfer denominator coefficient. */
#define CAMB_HMCODE_EH_T0_DEN REAL_C(62.5) /**< Coefficient of q in the rational correction. */
#define CAMB_HMCODE_EH_ZEQ_COEFF REAL_C(44.5) /**< Normalization of the approximate sound horizon, Mpc. */
#define CAMB_HMCODE_EH_ZEQ_LOG REAL_C(9.83) /**< Scale inside the sound-horizon logarithm. */
#define CAMB_HMCODE_EH_ZEQ_BARYON REAL_C(10.) /**< Baryon correction in the sound-horizon denominator. */
#define CAMB_HMCODE_EH_ZEQ_POW REAL_C(.75) /**< Baryon density exponent in the sound-horizon fit. */
#define CAMB_HMCODE_EH_SUP_0 REAL_C(.328) /**< Linear baryon-fraction suppression amplitude. */
#define CAMB_HMCODE_EH_SUP_WM0 REAL_C(431.) /**< Matter density multiplier in the linear logarithm. */
#define CAMB_HMCODE_EH_SUP_1 REAL_C(.38) /**< Quadratic baryon-fraction correction. */
#define CAMB_HMCODE_EH_SUP_WM1 REAL_C(22.3) /**< Matter density multiplier in the quadratic logarithm. */
#define CAMB_HMCODE_EH_TCMB_REF REAL_C(2.7) /**< Reference photon temperature, K. */
#define CAMB_HMCODE_EH_EQUALITY_REDSHIFT REAL_C(2.5e4) /**< Redshift-of-equality coefficient at the reference temperature. */
#define CAMB_HMCODE_EH_FREE_STREAMING REAL_C(17.2) /**< Neutrino free-streaming scale normalization. */
#define CAMB_HMCODE_EH_FREE_STREAMING_NU REAL_C(.488) /**< Neutrino-fraction correction to free streaming. */
#define CAMB_HMCODE_EH_FREE_STREAMING_EXPONENT REAL_RATIO(-7, 6) /**< Neutrino fraction exponent in the free-streaming fit. */
#define CAMB_HMCODE_EH_GROWTH_EXPONENT REAL_C(.7) /**< Exponent in the scale-dependent growth interpolation. */
/** @} */

/** @name HMcode integration grids
 * @{
 */
#define CAMB_HMCODE_GROWTH_GRID_COUNT 256 /**< HMcode growth lookup table len. */
#define CAMB_HMCODE_HALO_GRID_COUNT 256 /**< HMcode halo mass table length. */
#define CAMB_HMCODE_SIGMA_GRID_COUNT 64 /**< Logarithmic sigma(R) interpolation grid. */
#define CAMB_HMCODE_POWER_GRID_COUNT 512 /**< Linear power bins in fill_plintab. */
#define CAMB_HMCODE_WIGGLE_GRID_COUNT 512 /**< HMcode baryon wiggle table len. */
/** @} */

/** @name HMcode growth and mass integration
 * @{
 */
#define CAMB_HMCODE_GROWTH_INITIAL_A REAL_C(1e-4) /**< Initial scale factor for HMcode growth. */
#define CAMB_HMCODE_GROWTH_TOLERANCE REAL_C(1.e-17) /**< Relative error for growth and its integral. */
#define CAMB_HMCODE_GROWTH_MAX_LOG_STEP REAL_RATIO(1, 8) /**< Max log(a) step in HMcode growth. */
#define CAMB_HMCODE_NFW_TERMS ((size_t)16) /**< Chebyshev/series terms for NFW transform. */
#define CAMB_HMCODE_NFW_TAIL_START REAL_C(64.) /**< Large-c u cutoff in NFW transform. */
#define CAMB_HMCODE_NFW_MAX_LOG_STEP REAL_C(.5) /**< Max NFW quadrature log step. */
#define CAMB_HMCODE_NFW_SMALL_MASS_U REAL_C(1e-3) /**< Small-u Taylor cutoff in NFW transform. */
#define CAMB_HMCODE_MIN_CONCENTRATION REAL_C(1e-15) /**< Lower halo concentration clamp. */
#define CAMB_HMCODE_MIN_DAMPING REAL_C(1e-3) /**< Minimum HMcode 2-halo damping factor. */
#define CAMB_HMCODE_MAX_DAMPING REAL_C(.99) /**< Maximum HMcode 2-halo damping factor. */
#define CAMB_HMCODE_TOPHAT_TOLERANCE REAL_C(1e-4) /**< Adaptive displacement grid rel tol. */
#define CAMB_HMCODE_TOPHAT_INITIAL_CELLS ((size_t)16) /**< Initial cells in displacement integral. */
#define CAMB_HMCODE_TOPHAT_MAX_CELLS ((size_t)16384) /**< Maximum cells in displacement integral. */
#define CAMB_HMCODE_GROWTH_PANELS ((size_t)64) /**< Simpson panels for Dolag growth integral. */
#define CAMB_HMCODE_MIN_HALO_MASS REAL_C(1.) /**< Minimum HMcode halo mass, Msun/h. */
#define CAMB_HMCODE_MAX_HALO_MASS REAL_C(1e18) /**< Maximum HMcode halo mass, Msun/h. */
#define CAMB_HMCODE_SIGMA_RADIUS_MIN REAL_C(1e-4) /**< Radius range for sigma(R), Mpc/h. */
#define CAMB_HMCODE_SIGMA_RADIUS_MAX REAL_C(1e3) /**< Largest variance radius, Mpc/h. */
#define CAMB_HMCODE_WIGGLE_MARGIN REAL_C(3.) /**< Edge exclusion in Gaussian widths. */
#define CAMB_HMCODE_POWER_K_MIN REAL_C(.001) /**< Linear power interpolation limits, h/Mpc. */
#define CAMB_HMCODE_POWER_K_MAX REAL_C(100.) /**< Largest power interpolation wavenumber, h/Mpc. */
#define CAMB_HMCODE_WIGGLE_K_MIN REAL_C(.005) /**< Minimum k for HMcode wiggle filter, h/Mpc. */
#define CAMB_HMCODE_WIGGLE_K_MAX REAL_C(5.) /**< Maximum k for HMcode wiggle filter, h/Mpc. */
#define CAMB_HMCODE_WIGGLE_WIDTH REAL_C(.25) /**< Log Gaussian width for HMcode wiggle filter. */
/** @} */

/** @name Mead variance and feedback corrections
 * CAMB's Mead 2015 collapse and baryonic feedback fits. Mead 2016 also includes the matter-density and
 * massive-neutrino corrections below. All coefficients are dimensionless.
 * @{
 */
#define HMCODE_SIGMA8_THRESHOLD_AT_UNIT_SIGMA8 REAL_C(1.59) /**< Collapse threshold at unit sigma8. */
#define HMCODE_SIGMA8_THRESHOLD_LOG_SIGMA8_SLOPE REAL_C(.0314) /**< Slope of the threshold versus ln(sigma8). */
#define HMCODE_SIGMA8_VIRIAL_AT_UNIT_OMEGA_M REAL_C(418.) /**< Virial overdensity for a matter-only universe. */
#define HMCODE_SIGMA8_VIRIAL_OMEGA_M_EXPONENT (-REAL_C(.352)) /**< Matter density exponent of virial overdensity. */
#define HMCODE_SIGMA8_CONCENTRATION_AMPLITUDE REAL_C(3.13) /**< Default halo concentration normalization. */
#define HMCODE_SIGMA8_BLOATING_INTERCEPT REAL_C(.603) /**< Constant term of the halo dilation fit. */
#define HMCODE_SIGMA8_BLOATING_SIGMA8_SLOPE (-REAL_C(.3)) /**< Change in halo dilation per unit sigma8. */
#define HMCODE_SIGMA8_MEAD_2016_THRESHOLD_NEUTRINO_FRACTION REAL_C(.262) /**< Neutrino term in the Mead collapse threshold. */
#define HMCODE_SIGMA8_MEAD_2016_THRESHOLD_LOG10_OMEGA_M REAL_C(.0123) /**< Logarithmic matter correction to the threshold. */
#define HMCODE_SIGMA8_MEAD_2016_VIRIAL_NEUTRINO_FRACTION REAL_C(.916) /**< Neutrino term in the Mead virial correction. */
/** @} */

/** @} */

/** @defgroup constants_likelihood Planck PR3 likelihoods
 * @ingroup flow_constants
 * @{
 */

/** @name Commander and SimAll
 * @{
 */
#define PLANCK_LOW_MAX_MULTIPOLE 29 /**< Maximum low-ell likelihood multipole. */
#define PLANCK_LOW_MULTIPOLE_COUNT (PLANCK_LOW_MAX_MULTIPOLE - 1) /**< Number of multipoles 2..29. */
#define PLANCK_COMMANDER_BINS 1000 /**< Commander spline bin count per row. */
#define PLANCK_COMMANDER_ROWS 249 /**< Total rows in Commander FITS table. */
#define PLANCK_SIMALL_BINS 3000 /**< SimAll EE histogram bin count per ell. */
#define PLANCK_SIMALL_BB_BINS 2000 /**< SimAll BB histogram bin count per ell. */
#define PLANCK_LOW_COMMANDER_EDGE_SIGMA REAL_C(5.) /**< Sigma distance used to classify Commander bin edges. */
#define PLANCK_LOW_BIN_EDGE_TOLERANCE REAL_C(1e-4) /**< Relative tolerance for likelihood bin-edge matching. */
#define PLANCK_LOW_COMMANDER_STEP CAMB_SAMPLE_C(0.0001) /**< Commander table spacing in exact float precision. */
/** @} */

/** @name Plik bands and foreground templates
 * @{
 */
#define CMB_HIGH_MIN_ELL 2508 /**< Planck PR3 high-ell minimum supported lmax. */
#define PLANCK_PLIK_FIRST_ELL (PLANCK_LOW_MAX_MULTIPOLE + 1) /**< First PR3 Plik and Plik-lite band. */
#define PLANCK_PLIK_BANDS 215 /**< Number of PR3 temperature bandpowers. */
#define PLANCK_PLIK_EXTRAGALACTIC_PIVOT 3000 /**< Point sources, kinetic and thermal SZ, CIB. */
#define PLANCK_PLIK_DUST_TT_PIVOT 200 /**< Galactic temperature template. */
#define PLANCK_PLIK_DUST_POL_PIVOT 500 /**< Galactic TE and EE power laws. */
/** @} */

/** @name FITS records and numerical storage
 * @{
 */
#define PLANCK_FITS_BLOCK_BYTES 2880 /**< Standard FITS 2880-byte record. */
#define PLANCK_FITS_CARD_BYTES 80 /**< Standard FITS 80-byte header card. */
#define PLANCK_FITS_MAX_HEADER_BLOCKS 16 /**< Maximum FITS header blocks read. */
#define PLANCK_FITS_BINARY64_BITPIX (-64) /**< IEEE binary64 FITS BITPIX tag. */
#define PLANCK_BINARY64_BYTES 8u /**< IEEE binary64 storage width, bytes. */
/** @} */

/** @} */

/** @defgroup constants_numerics Numerical integration
 * @ingroup flow_constants
 * @{
 */

#define CAMB_BRENT_MAX_ITERATIONS (4 * REAL_MANT_DIG) /**< Guard against a stalled bracketed root search. */

/** @name Gauss and Romberg quadrature
 * Positive roots of P8(x) and weights 2/((1-x^2) P8'(x)^2).
 * @{
 */
#define GAUSS_HALF_NODES 4 /**< Positive nodes in symmetric 8-point rule. */
#define CAMB_ROMBERG_MAX 25 /**< Maximum Romberg refinements. */
#define CAMB_ROMBERG_ORDER 5 /**< Maximum Neville extrapolation order. */
#define CAMB_ROMBERG_COLS 6 /**< Neville extrapolation scratch len. */
/** Positive 8-point Gauss-Legendre nodes. */
#define QUADRATURE_GAUSS_NODES_VALUES \
  { \
    REAL_C(0.18343464249564980493947614236018398066676), \
    REAL_C(0.52553240991632898581773904918924634904196), \
    REAL_C(0.79666647741362673959155393647583043683717), \
    REAL_C(0.96028985649753623168356086856947299042824), \
  }
/** Weights paired with gauss_nodes. */
#define QUADRATURE_GAUSS_WEIGHTS_VALUES \
  { \
    REAL_C(0.36268378337836198296515044927719561219415), \
    REAL_C(0.31370664587788728733796220198660131326033), \
    REAL_C(0.22238103445337447054435599442624088443013), \
    REAL_C(0.10122853629037625915253135430996219011539), \
  }
/** @} */

/** @name Fourth-order Runge–Kutta
 * @{
 */
#define RK4_MAX_STEPS ((size_t)100000) /**< Maximum requested RK4 integration steps. */
#define RK4_STEP_FRACTION REAL_C(.15) /**< Maximum RK4 step as a fraction of the local timescale. */
/** @} */

/** @name Calvo–Franco–Montijano–Rández Runge–Kutta 7(5)
 * Low-dispersion pair and continuous extension from CAMB RungeKutta75.f90.
 * @{
 */
#define CAMB_RK75_STAGES 9 /**< Derivative stages in an accepted step. */
#define CAMB_RK75_WORK_ROWS (CAMB_RK75_STAGES + 3) /**< Stages, endpoint derivative and two endpoint states. */
#define CAMB_RK75_DENSE_TERMS 6 /**< Powers of the within-step fraction in the interpolant. */
#define CAMB_RK75_ERROR_ORDER 6 /**< Power of the step in the embedded error estimate. */
#define CAMB_RK75_DEFAULT_MAX_STEP REAL_C(20.) /**< Default maximum step in the independent variable. */
#define CAMB_RK75_SAFETY REAL_C(.8) /**< Margin for the next trial. */
#define CAMB_RK75_MIN_SCALE REAL_C(.2) /**< Lower bound on a rejected step's multiplier. */
#define CAMB_RK75_MAX_SCALE REAL_C(2.) /**< Maximum growth factor. */
#define CAMB_RK75_STRETCH REAL_C(1.2) /**< Relative stretch allowed to land on an endpoint. */
#define CAMB_RK75_TINY_ERROR REAL_C(1.e-9) /**< Below this normalized error take the largest suggested step. */
#define CAMB_RK75_STEP_MARGIN REAL_C(10.) /**< Minimum step in local floating-point spacings. */
#define CAMB_RK75_SUPERHORIZON_SCALE REAL_C(.3) /**< Coefficient of (k eta)^2 in the perturbation error floor. */
#define CAMB_RK75_MIN_ERROR_FLOOR REAL_C(1.e-4) /**< Lower limit on the perturbation error floor. */
/** Stage abscissae, including the accepted endpoint. */
#define CAMB_RK75_C_VALUES \
  {0., REAL_RATIO(4, 63), REAL_RATIO(2, 21), REAL_RATIO(1, 7), REAL_RATIO(7, 17), REAL_RATIO(13, 24), \
   REAL_RATIO(7, 9), REAL_RATIO(91, 100), 1.}
/** Explicit stage weights in lower triangular order. */
#define CAMB_RK75_A_VALUES \
  {{0.}, \
   {REAL_RATIO(4, 63)}, \
   {REAL_RATIO(1, 42), REAL_RATIO(1, 14)}, \
   {REAL_RATIO(1, 28), 0., REAL_RATIO(3, 28)}, \
   {REAL_RATIO(12551, 19652), 0., REAL_RATIO(-48363, 19652), REAL_RATIO(10976, 4913)}, \
   {REAL_RATIO(-36616931, 27869184), 0., REAL_RATIO(2370277, 442368), REAL_RATIO(-255519173, 63700992), \
   REAL_RATIO(226798819, 445906944)}, \
   {REAL_RATIO(-10401401, 7164612), 0., REAL_RATIO(47383, 8748), REAL_RATIO(-4914455, 1318761), \
   REAL_RATIO(-1498465, 7302393), REAL_RATIO(2785280, 3739203)}, \
   {REAL_RATIO(181002080831, 17500000000), 0., REAL_RATIO(-14827049601, 400000000), \
   REAL_RATIO(23296401527134463, 857600000000000), REAL_RATIO(2937811552328081, 949760000000000), \
   REAL_RATIO(-243874470411, 69355468750), REAL_RATIO(2857867601589, 3200000000000)}, \
   {REAL_RATIO(-228380759, 19257212), 0., REAL_RATIO(4828803, 113948), \
   REAL_RATIO(-331062132205, 10932626912), REAL_RATIO(-12727101935, 3720174304), \
   REAL_RATIO(22627205314560, 4940625496417), REAL_RATIO(-268403949, 461033608), \
   REAL_RATIO(3600000000000, 19176750553961)}}
/** Seventh-order step weights. */
#define CAMB_RK75_B_VALUES \
  {REAL_RATIO(95, 2366), 0., 0., REAL_RATIO(3822231133, 16579123200), REAL_RATIO(555164087, 2298419200), \
   REAL_RATIO(1279328256, 9538891505), REAL_RATIO(5963949, 25894400), \
   REAL_RATIO(50000000000, 599799373173), REAL_RATIO(28487, 712800)}
/** Embedded fifth-order weights minus the accepted weights. */
#define CAMB_RK75_ERROR_VALUES \
  {REAL_RATIO(1689248233, 50104356120) - REAL_RATIO(95, 2366), 0., 0., \
   REAL_RATIO(1, 4) - REAL_RATIO(3822231133, 16579123200), \
   REAL_RATIO(28320758959727, 152103780259200) - REAL_RATIO(555164087, 2298419200), \
   REAL_RATIO(66180849792, 341834007515) - REAL_RATIO(1279328256, 9538891505), \
   REAL_RATIO(31163653341, 152322513280) - REAL_RATIO(5963949, 25894400), \
   REAL_RATIO(36241511875000, 394222326561063) - REAL_RATIO(50000000000, 599799373173)}
/** Dense weights in ascending powers for stages 1, 4–9 and the endpoint derivative. */
#define CAMB_RK75_DENSE_VALUES \
  {{1., REAL_RATIO(-6248, 1183), REAL_RATIO(12056, 1183), REAL_RATIO(-1345, 182), REAL_RATIO(97, 169), \
   REAL_RATIO(160, 169)}, \
   {0., REAL_RATIO(661103345, 110527488), REAL_RATIO(-12471420661, 828956160), \
   REAL_RATIO(11535693337, 1105274880), REAL_RATIO(2373818279, 1381593600), REAL_RATIO(-823543, 287832)}, \
   {0., REAL_RATIO(39338391, 20894720), REAL_RATIO(-975441759, 114920960), \
   REAL_RATIO(9504105153, 459683840), REAL_RATIO(-1803301911, 82086400), REAL_RATIO(417605, 51304)}, \
   {0., REAL_RATIO(-7599771648, 1907778301), REAL_RATIO(41855533056, 1907778301), \
   REAL_RATIO(-5870997504, 146752177), REAL_RATIO(295068082176, 9538891505), \
   REAL_RATIO(-1517322240, 173434391)}, \
   {0., REAL_RATIO(684531, 517888), REAL_RATIO(-11632653, 1294720), REAL_RATIO(14012109, 739840), \
   REAL_RATIO(-13714677, 924800), REAL_RATIO(2187, 578)}, \
   {0., REAL_RATIO(16000000000, 18175738581), REAL_RATIO(-2410000000000, 599799373173), \
   REAL_RATIO(10000000000, 2197067301), REAL_RATIO(-2000000000, 28561874913), \
   REAL_RATIO(-4000000000, 3173541657)}, \
   {0., REAL_RATIO(28487, 23760), REAL_RATIO(-199409, 35640), REAL_RATIO(370331, 47520), \
   REAL_RATIO(-199409, 59400), 0.}, \
   {0., -2., 10., -15., 7., 0.}}
/** @} */

/** @name DVERK integration and error control
 * CAMB subroutines.f90, DVERK stages in the integer normalization used by Hull, Enright and Jackson. Each
 * step uses the sixth-order update and its embedded fifth-order difference.
 * @{
 */
#define CAMB_DVERK_STAGES 8 /**< Runge–Kutta stages in one DVERK trial. */
#define CAMB_DVERK_ORDER 6 /**< Order of the accepted DVERK update. */
#define CAMB_DVERK_WORK_ROWS (CAMB_DVERK_STAGES + 1) /**< One temporary state plus the stage derivatives. */
#define CAMB_DVERK_DENOMINATOR REAL_C(1398169080000.) /**< Common denominator for stage and update weights. */
/** Stage times as fractions of the trial step. */
#define CAMB_DVERK_C_VALUES \
  {0., REAL_RATIO(1, 6), REAL_RATIO(4, 15), REAL_RATIO(2, 3), REAL_RATIO(5, 6), \
    1., REAL_RATIO(1, 15), 1.}
/** Lower triangular weights for intermediate trial states. */
#define CAMB_DVERK_A_VALUES \
  { \
    {0.}, \
    {233028180000.}, \
    {74569017600., 298276070400.}, \
    {1165140900000., -3728450880000., 3495422700000.}, \
    {-3604654659375., 12816549900000., -9284716546875., 1237962206250.}, \
    {3355605792000., -11185352640000., 9172628850000., -427218330000., 482505408000.}, \
    {-770204740536., 2311639545600., -1322092233000., -453006781920., 326875481856.}, \
    {2845924389000., -9754668000000., 7897110375000., -192082660000., 400298976000., \
     0., 201586000000.}, \
  }
/** Weights for the accepted sixth-order solution. */
#define CAMB_DVERK_B_VALUES \
  {104862681000., 0., 545186250000., 446637345000., 188806464000., 0., 15076875000., 97599465000.}
/** Embedded error-estimate weights. */
#define CAMB_DVERK_ERROR_VALUES \
  {8738556750., 0., 9735468750., -9709507500., 8582112000., 95329710000., -15076875000., \
    -97599465000.}
#define CAMB_DVERK_MAX_STEP REAL_C(2.) /**< Largest default DVERK step. */
#define CAMB_DVERK_MIN_SCALE REAL_C(.5) /**< Smallest permitted step-size multiplier. */
#define CAMB_DVERK_MAX_SCALE REAL_C(2.) /**< Largest permitted step-size multiplier. */
#define CAMB_DVERK_SAFETY REAL_C(.9) /**< Safety factor for the next trial step. */
#define CAMB_DVERK_STEP_MARGIN REAL_C(10.) /**< Roundoff margin for the minimum step. */
/** @} */

/** @name DOP853 stages and dense output
 * Dormand–Prince 8(5,3), Hairer, Norsett and Wanner, dp86co. Stage and interpolation coefficients retain the
 * published precision. c4 = (6 - sqrt(6))/30, c5 = (6 + sqrt(6))/30, c2 = 4 c4/9, c3 = 2 c4/3. The third-order
 * error weights subtract the embedded three-point rule.
 * @{
 */
#define DOP853_INTERPOLATION_TERMS 7 /**< Alternating dense polynomial terms. */
#define DOP853_STAGE_COUNT 16 /**< Total DOP853 Runge-Kutta stage count. */
#define DOP853_UPDATE_STAGES 12 /**< Primary 8th-order step stages. */
#define DOP853_ERR_STAGES 13 /**< Embedded error-estimator stage count. */
#define DOP853_DENSE_STAGES 4 /**< Dense interpolation polynomial degree terms. */
/** DOP853 stage coefficients including dense-output stages. */
#define DOP853_A_VALUES \
  {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, \
    {REAL_C(0.0526001519587677318785587544488016090079119), 0, \
     0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, \
    {REAL_C(0.0197250569845378994544595329183006033779670), \
     REAL_C(0.0591751709536136983633785987549018101339009), 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, \
    {REAL_C(2.95875854768068491816892993775e-2), 0, REAL_C(8.87627564304205475450678981324e-2), 0, \
     0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, \
    {REAL_C(2.41365134159266685502369798665e-1), 0, -REAL_C(8.84549479328286085344864962717e-1), \
     REAL_C(9.24834003261792003115737966543e-1), 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, \
    {REAL_C(3.7037037037037037037037037037e-2), 0, 0, REAL_C(1.70828608729473871279604482173e-1), \
     REAL_C(1.25467687566822425016691814123e-1), 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, \
    {3.7109375e-2, 0, 0, REAL_C(1.70252211019544039314978060272e-1), \
     REAL_C(6.02165389804559606850219397283e-2), -1.7578125e-2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, \
    {REAL_C(3.70920001185047927108779319836e-2), 0, 0, REAL_C(1.70383925712239993810214054705e-1), \
     REAL_C(1.07262030446373284651809199168e-1), -REAL_C(1.53194377486244017527936158236e-2), \
     REAL_C(8.27378916381402288758473766002e-3), 0, 0, 0, 0, 0, 0, 0, 0, 0}, \
    {REAL_C(6.24110958716075717114429577812e-1), 0, 0, -REAL_C(3.36089262944694129406857109825), \
     -REAL_C(8.68219346841726006818189891453e-1), REAL_C(2.75920996994467083049415600797e+1), \
     REAL_C(2.01540675504778934086186788979e+1), -REAL_C(4.34898841810699588477366255144e+1), 0, \
     0, 0, 0, 0, 0, 0, 0}, \
    {REAL_C(4.77662536438264365890433908527e-1), 0, 0, -REAL_C(2.48811461997166764192642586468), \
     -REAL_C(5.90290826836842996371446475743e-1), REAL_C(2.12300514481811942347288949897e+1), \
     REAL_C(1.52792336328824235832596922938e+1), -REAL_C(3.32882109689848629194453265587e+1), \
     -REAL_C(2.03312017085086261358222928593e-2), 0, 0, 0, 0, 0, 0, 0}, \
    {-REAL_C(9.3714243008598732571704021658e-1), 0, 0, REAL_C(5.18637242884406370830023853209), \
     REAL_C(1.09143734899672957818500254654), -REAL_C(8.14978701074692612513997267357), \
     -REAL_C(1.85200656599969598641566180701e+1), REAL_C(2.27394870993505042818970056734e+1), \
     REAL_C(2.49360555267965238987089396762), -REAL_C(3.0467644718982195003823669022), 0, \
     0, 0, 0, 0, 0}, \
    {REAL_C(2.27331014751653820792359768449), 0, 0, -REAL_C(1.05344954667372501984066689879e+1), \
     -REAL_C(2.00087205822486249909675718444), -REAL_C(1.79589318631187989172765950534e+1), \
     REAL_C(2.79488845294199600508499808837e+1), -REAL_C(2.85899827713502369474065508674), \
     -REAL_C(8.87285693353062954433549289258), REAL_C(1.23605671757943030647266201528e+1), \
     REAL_C(6.43392746015763530355970484046e-1), 0, 0, 0, 0, 0}, \
    {REAL_C(5.42937341165687622380535766363e-2), 0, 0, 0, 0, REAL_C(4.45031289275240888144113950566), \
     REAL_C(1.89151789931450038304281599044), -REAL_C(5.8012039600105847814672114227), \
     REAL_C(3.1116436695781989440891606237e-1), -REAL_C(1.52160949662516078556178806805e-1), \
     REAL_C(2.01365400804030348374776537501e-1), REAL_C(4.47106157277725905176885569043e-2), 0, \
     0, 0, 0}, \
    {REAL_C(5.61675022830479523392909219681e-2), 0, \
     0, 0, 0, 0, REAL_C(2.53500210216624811088794765333e-1), \
     -REAL_C(2.46239037470802489917441475441e-1), -REAL_C(1.24191423263816360469010140626e-1), \
     REAL_C(1.5329179827876569731206322685e-1), REAL_C(8.20105229563468988491666602057e-3), \
     REAL_C(7.56789766054569976138603589584e-3), -REAL_C(8.298e-3), 0, 0, 0}, \
    {REAL_C(3.18346481635021405060768473261e-2), 0, \
     0, 0, 0, REAL_C(2.83009096723667755288322961402e-2), REAL_C(5.35419883074385676223797384372e-2), \
     -REAL_C(5.49237485713909884646569340306e-2), 0, 0, -REAL_C(1.08347328697249322858509316994e-4), \
     REAL_C(3.82571090835658412954920192323e-4), -REAL_C(3.40465008687404560802977114492e-4), \
     REAL_C(1.41312443674632500278074618366e-1), 0, 0}, \
    {-REAL_C(4.28896301583791923408573538692e-1), 0, \
     0, 0, 0, -REAL_C(4.69762141536116384314449447206), REAL_C(7.68342119606259904184240953878), \
     REAL_C(4.06898981839711007970213554331), REAL_C(3.56727187455281109270669543021e-1), 0, \
     0, 0, -REAL_C(1.39902416515901462129418009734e-3), REAL_C(2.9475147891527723389556272149), \
     -REAL_C(9.15095847217987001081870187138), 0}}
/** Weights of the eighth-order accepted update. */
#define DOP853_B_VALUES \
  {REAL_C(5.42937341165687622380535766363e-2), 0, 0, 0, 0, REAL_C(4.45031289275240888144113950566), \
    REAL_C(1.89151789931450038304281599044), -REAL_C(5.8012039600105847814672114227), \
    REAL_C(3.1116436695781989440891606237e-1), -REAL_C(1.52160949662516078556178806805e-1), \
    REAL_C(2.01365400804030348374776537501e-1), REAL_C(4.47106157277725905176885569043e-2)}
/** Stage times relative to the integration step. */
#define DOP853_C_VALUES \
  {0, REAL_C(0.0526001519587677318785587544488016090079119), \
    REAL_C(0.0789002279381515978178381316732024135118678), \
    REAL_C(0.118350341907227396726757197509803620267802), \
    REAL_C(0.281649658092772603273242802490196379732198), REAL_RATIO(1, 3), REAL_RATIO(1, 4), \
    REAL_RATIO(4, 13), REAL_RATIO(127, 195), REAL_C(.6), REAL_RATIO(6, 7), 1, 1, REAL_C(.1), \
    REAL_C(.2), REAL_RATIO(7, 9)}
/** Embedded third-order error weights. */
#define DOP853_E3_VALUES \
  {REAL_C(5.42937341165687622380535766363e-2) - REAL_RATIO(31, 127), \
    0, 0, 0, 0, REAL_C(4.45031289275240888144113950566), REAL_C(1.89151789931450038304281599044), \
    -REAL_C(5.8012039600105847814672114227), \
    REAL_C(3.1116436695781989440891606237e-1) - REAL_RATIO(12675, 17272), \
    -REAL_C(1.52160949662516078556178806805e-1), REAL_C(2.01365400804030348374776537501e-1), \
    REAL_C(4.47106157277725905176885569043e-2) - REAL_RATIO(3, 136), 0}
/** Embedded fifth-order error weights. */
#define DOP853_E5_VALUES \
  {REAL_C(0.1312004499419488073250102996e-01), \
    0, 0, 0, 0, -REAL_C(0.1225156446376204440720569753e+01), -REAL_C(0.4957589496572501915214079952), \
    REAL_C(0.1664377182454986536961530415e+01), -REAL_C(0.3503288487499736816886487290), \
    REAL_C(0.3341791187130174790297318841), REAL_C(0.8192320648511571246570742613e-01), \
    -REAL_C(0.2235530786388629525884427845e-01), 0}
/** Dense-output interpolation weights. */
#define DOP853_D_VALUES \
  {{-REAL_C(0.84289382761090128651353491142e+01), 0, \
     0, 0, 0, REAL_C(0.56671495351937776962531783590), -REAL_C(0.30689499459498916912797304727e+01), \
     REAL_C(0.23846676565120698287728149680e+01), REAL_C(0.21170345824450282767155149946e+01), \
     -REAL_C(0.87139158377797299206789907490), REAL_C(0.22404374302607882758541771650e+01), \
     REAL_C(0.63157877876946881815570249290), -REAL_C(0.88990336451333310820698117400e-01), \
     REAL_C(0.18148505520854727256656404962e+02), -REAL_C(0.91946323924783554000451984436e+01), \
     -REAL_C(0.44360363875948939664310572000e+01)}, \
    {REAL_C(0.10427508642579134603413151009e+02), 0, \
     0, 0, 0, REAL_C(0.24228349177525818288430175319e+03), \
     REAL_C(0.16520045171727028198505394887e+03), -REAL_C(0.37454675472269020279518312152e+03), \
     -REAL_C(0.22113666853125306036270938578e+02), REAL_C(0.77334326684722638389603898808e+01), \
     -REAL_C(0.30674084731089398182061213626e+02), -REAL_C(0.93321305264302278729567221706e+01), \
     REAL_C(0.15697238121770843886131091075e+02), -REAL_C(0.31139403219565177677282850411e+02), \
     -REAL_C(0.93529243588444783865713862664e+01), REAL_C(0.35816841486394083752465898540e+02)}, \
    {REAL_C(0.19985053242002433820987653617e+02), 0, \
     0, 0, 0, -REAL_C(0.38703730874935176555105901742e+03), \
     -REAL_C(0.18917813819516756882830838328e+03), REAL_C(0.52780815920542364900561016686e+03), \
     -REAL_C(0.11573902539959630126141871134e+02), REAL_C(0.68812326946963000169666922661e+01), \
     -REAL_C(0.10006050966910838403183860980e+01), REAL_C(0.77771377980534432092869265740), \
     -REAL_C(0.27782057523535084065932004339e+01), -REAL_C(0.60196695231264120758267380846e+02), \
     REAL_C(0.84320405506677161018159903784e+02), REAL_C(0.11992291136182789328035130030e+02)}, \
    {-REAL_C(0.25693933462703749003312586129e+02), 0, \
     0, 0, 0, -REAL_C(0.15418974869023643374053993627e+03), \
     -REAL_C(0.23152937917604549567536039109e+03), REAL_C(0.35763911791061412378285349910e+03), \
     REAL_C(0.93405324183624310003907691704e+02), -REAL_C(0.37458323136451633156875139351e+02), \
     REAL_C(0.10409964950896230045147246184e+03), REAL_C(0.29840293426660503123344363579e+02), \
     -REAL_C(0.43533456590011143754432175058e+02), REAL_C(0.96324553959188282948394950600e+02), \
     -REAL_C(0.39177261675615439165231486172e+02), -REAL_C(0.14972683625798562581422125276e+03)}}
#define DOP853_MAX_ATTEMPTS ((size_t)1000000u) /**< Limit on accepted and rejected steps per solve. */
#define DOP853_ROOT_ITERATIONS ((size_t)128) /**< Maximum event bisections. */
#define DOP853_MIN_TOLERANCE_EPS REAL_C(100.) /**< Minimum ODE rtol in REAL_EPSILON units. */
#define DOP853_ERROR_CORRECTION REAL_C(.01) /**< Correction applied to the estimated local error. */
#define DOP853_INITIAL_NORM_FLOOR REAL_C(1e-5) /**< Floor for the initial-step state norm. */
#define DOP853_INITIAL_FALLBACK REAL_C(1e-6) /**< Fallback initial step when step estimation is singular. */
#define DOP853_INITIAL_SCALE REAL_C(.01) /**< Scale factor in the initial-step estimate. */
#define DOP853_DERIVATIVE_FLOOR REAL_C(1e-15) /**< Floor for the derivative norm in step estimation. */
#define DOP853_SMALL_STEP_FACTOR REAL_C(1e-3) /**< Threshold factor for the small-interval branch. */
#define DOP853_EXPONENT REAL_C(.125) /**< Error-controller exponent (1/8 for order-eight control). */
#define DOP853_INITIAL_GROWTH REAL_C(100.) /**< Maximum initial-step growth factor. */
#define DOP853_MIN_STEP_ULPS REAL_C(10.) /**< Minimum allowed step in time-coordinate ULPs. */
#define DOP853_MAX_GROWTH REAL_C(10.) /**< Maximum step-size increase per accepted step. */
#define DOP853_SAFETY REAL_C(.9) /**< Safety multiplier applied to the proposed step. */
#define DOP853_MIN_SHRINK REAL_C(.2) /**< Minimum shrink factor after a rejected step. */
#define DOP853_EVENT_ULPS REAL_C(4.) /**< Event-bracketing precision in time-coordinate ULPs. */
/** @} */

/** @} */

/** @defgroup constants_runtime Execution and verification
 * @ingroup flow_constants
 * @{
 */

/** @name Command line, paths and workers
 * @{
 */
#define CLI_FILE_READ_MAX 65536L /**< Maximum small file payload read by CLI. */
#define WIN32_WIDE_PATH_MAX 32768 /**< Extended Win32 wide path buffer. */
#define CMB_MAX_WORKERS 256u /**< Upper bound on concurrent solver threads. */
/** @} */

/** @name Reference checks
 * @{
 */
#define SELF_CHECK_LATE_A_GRID_VALUES {REAL_C(1e-6), REAL_C(.01), .5, 1.} /**< Test scale-factor samples in late_check. */
#define SELF_CHECK_LATE_THERMO_TEMP_K REAL_C(100.) /**< Constant baryon T used in late_check. */
#define SELF_CHECK_LATE_DISTANCE_TOL REAL_C(1e-11) /**< Maximum relative distance error in late_check. */
#define SELF_CHECK_LATE_THERMO_TOL REAL_C(1e-9) /**< Maximum relative thermo error in late_check. */
#define SELF_CHECK_LATE_MASSIVE_TOL REAL_C(2e-9) /**< Maximum massive-nu error in late_check. */
#define SELF_CHECK_LATE_CHECK_MASSIVE_EARLY_A REAL_C(1e-8) /**< Relativistic endpoint of the massive-neutrino check. */
/** @} */

/** @name File integrity
 * FIPS 180-4 SHA-256 initial hash values and 64 round constants.
 * @{
 */
#define SHA256_DIGEST_BYTES 32 /**< SHA-256 binary digest length, bytes. */
#define SHA256_HEX_LENGTH 64 /**< SHA-256 lowercase hexadecimal length. */
#define SHA256_HEX_BUFFER 65 /**< SHA-256 hex buffer including NUL. */
#define SHA256_BLOCK_BYTES 64 /**< SHA-256 compression block size, bytes. */
#define SHA256_TAIL_BUFFER 128 /**< Padded SHA-256 final block buffer. */
#define SHA256_LENGTH_OFFSET 56 /**< Block byte offset for length padding. */
#define SHA256_ROUND_COUNT 64 /**< SHA-256 message schedule and round count. */
#define SHA256_STATE_WORDS 8 /**< SHA-256 32-bit state words. */
/** Initial SHA-256 state words in specification order. */
#define SHA256_INITIAL_HASH_VALUES \
  {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, \
    0x5be0cd19}
/** SHA-256 additive words in compression round order. */
#define SHA256_ROUND_CONSTANTS_VALUES \
  {0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, \
    0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, \
    0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, \
    0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, \
    0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, \
    0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b, \
    0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116, \
    0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3, \
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, \
    0xc67178f2}
/** @} */

/** @} */

#endif
