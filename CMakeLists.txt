cmake_minimum_required(VERSION 3.20)
# Configure compiler probes with the selected build's runtime and debug format.
if(CMAKE_BUILD_TYPE AND NOT DEFINED CMAKE_TRY_COMPILE_CONFIGURATION)
    set(CMAKE_TRY_COMPILE_CONFIGURATION "${CMAKE_BUILD_TYPE}")
endif()
project(Flow VERSION 0.2.0 LANGUAGES C)

set(CMAKE_C_STANDARD 23)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

# Scalar C build.
if(NOT CMAKE_SIZEOF_VOID_P EQUAL 8)
    message(FATAL_ERROR "Flow requires a 64-bit target")
endif()
if(NOT CMAKE_SYSTEM_PROCESSOR MATCHES "^(AMD64|amd64|x86_64|X86_64)$")
    message(FATAL_ERROR "This release qualifies x86-64 only")
endif()
if(NOT WIN32 AND NOT CMAKE_SYSTEM_NAME STREQUAL "Linux")
    message(FATAL_ERROR "Flow is supported on Windows and Linux")
endif()
if(NOT CMAKE_C_COMPILER_ID STREQUAL "GNU" OR (WIN32 AND NOT MINGW))
    message(FATAL_ERROR "Flow requires GCC with _Float128 and static libquadmath (MinGW-w64 GCC on Windows)")
endif()
if(CMAKE_CONFIGURATION_TYPES)
    message(FATAL_ERROR "Use a single-configuration generator (Ninja, Unix Makefiles)")
endif()

set(SOURCE "${CMAKE_CURRENT_SOURCE_DIR}/source" CACHE PATH "Source directory")
set(INCLUDE "${CMAKE_CURRENT_SOURCE_DIR}/include" CACHE PATH "Include directory")
set(OBJ "${CMAKE_CURRENT_SOURCE_DIR}/obj" CACHE PATH "Obj directory")
set(BIN "${CMAKE_CURRENT_SOURCE_DIR}/bin" CACHE PATH "Bin directory")
set(GEN "${CMAKE_CURRENT_BINARY_DIR}/generated")
set(PLANCK_DATA "${OBJ}/planck_data" CACHE PATH "Planck PR3 data cache")
set(PLANCK_ROOT "${PLANCK_DATA}/baseline/plc_3.0" CACHE PATH "Planck plc_3.0 data root")

file(MAKE_DIRECTORY "${GEN}")
include(cmake/Identity.cmake)
source_identity()

add_library(build_flags INTERFACE)
target_include_directories(build_flags INTERFACE "${INCLUDE}")
include(CheckCSourceCompiles)
set(CMAKE_REQUIRED_LIBRARIES "-l:libquadmath.a" m)
check_c_source_compiles([=[
    #include <quadmath.h>
    _Static_assert(__FLT128_DECIMAL_DIG__ >= 36, "insufficient precision");
    int main(void) {
        char buffer[64];
        _Float128 x = strtoflt128("2.0", 0);
        return quadmath_snprintf(buffer, sizeof buffer, "%.36Qg", sqrtq(x)) <= 0;
    }
]=] HAVE_BINARY128)
if(NOT HAVE_BINARY128)
    message(FATAL_ERROR "A compiler with _Float128, quadmath.h and static libquadmath is required")
endif()
target_link_libraries(build_flags INTERFACE ${CMAKE_REQUIRED_LIBRARIES})
unset(CMAKE_REQUIRED_LIBRARIES)
message(STATUS "Flow arithmetic: binary128, 36 significant output digits")
target_compile_options(build_flags INTERFACE -O3 -fno-fast-math -ffp-contract=off)
target_compile_options(build_flags INTERFACE -Wall -Wextra -Wpedantic)
if(MINGW)
    # Native Windows threads and UCRT. Include all compiler runtimes.
    target_link_options(build_flags INTERFACE -static)
else()
    find_package(Threads REQUIRED)
    target_link_libraries(build_flags INTERFACE Threads::Threads)
endif()
file(GLOB_RECURSE core_sources CONFIGURE_DEPENDS "${SOURCE}/*.c")
list(REMOVE_ITEM core_sources "${SOURCE}/cli.c")
add_library(core STATIC ${core_sources})
target_link_libraries(core PUBLIC build_flags)

add_executable(flow "${SOURCE}/cli.c")
target_compile_definitions(flow PRIVATE PROJECT_VERSION="${PROJECT_VERSION}"
    SOURCE_SHA="${BUILD_SOURCE_SHA}")
target_link_libraries(flow PRIVATE core)
if(MINGW)
    target_link_options(flow PRIVATE -municode)
endif()
install(TARGETS flow RUNTIME DESTINATION .)
install(FILES LICENSE LICENSE-CAMB DESTINATION .)

include(CTest)
if(NOT BUILD_TESTING)
    return()
endif()

add_test(NAME documentation_consistency
    COMMAND ${CMAKE_COMMAND} "-DFLOW=$<TARGET_FILE:flow>" -P cmake/TestDocumentation.cmake
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
set_tests_properties(documentation_consistency PROPERTIES TIMEOUT 90)

# The solver and the offline guide checks do not require documentation tools.
find_program(FLOW_DOXYGEN NAMES doxygen HINTS "$ENV{ProgramFiles}/doxygen/bin")
find_program(FLOW_PWSH NAMES pwsh)
if(FLOW_DOXYGEN AND FLOW_PWSH)
    add_test(NAME documentation_api
        COMMAND "${FLOW_PWSH}" -NoProfile -File "${CMAKE_CURRENT_SOURCE_DIR}/tests/scripts/TestDoxygen.ps1"
                -Doxygen "${FLOW_DOXYGEN}" -OutputDirectory "${CMAKE_CURRENT_BINARY_DIR}/documentation")
    set_tests_properties(documentation_api PROPERTIES TIMEOUT 180)
endif()

# Quad arithmetic is implemented in software on x86-64.
set(TEST_TIMEOUT 3600)

function(add_parallel_test name)
    add_executable(test_${name} "tests/test_${name}.c")
    target_link_libraries(test_${name} PRIVATE core)
    if(ARGN)
        foreach(case IN LISTS ARGN)
            set(args --case "${case}")
            if(name STREQUAL "planck_low")
                list(APPEND args "${PLANCK_ROOT}")
            endif()
            add_test(NAME ${name}_${case} COMMAND test_${name} ${args})
            set_tests_properties(${name}_${case} PROPERTIES TIMEOUT ${TEST_TIMEOUT})
        endforeach()
    else()
        add_test(NAME ${name} COMMAND test_${name})
    endif()
endfunction()

add_parallel_test(sha256)
add_parallel_test(camb_ini syntax malformed scalar_profile lensing_profiles bispectrum_profile spin_profiles transfer_profile
    line_profile window_profile invalid_windows overrides)
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/ini-fixture")
target_compile_definitions(test_camb_ini PRIVATE
    CAMB_INI_TMP="${CMAKE_CURRENT_BINARY_DIR}/ini-fixture"
    CAMB_INI_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference")
add_parallel_test(camb_parallel split_and_join recovery interrupted_step progress)
set_tests_properties(camb_parallel_split_and_join camb_parallel_recovery
    camb_parallel_interrupted_step camb_parallel_progress PROPERTIES TIMEOUT 30)
add_parallel_test(precision arithmetic integrator physical_constants decimal_io decimal_boundaries replay_precision primordial_table spectrum)
target_compile_definitions(test_precision PRIVATE
    PRECISION_TABLE="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_precision_primordial.dat")
add_parallel_test(numerics dense_oscillator terminal_event failed_step wide_state
    invalid_inputs pairwise_dot_test airy_function wigner_reference wigner_symmetry)
target_compile_definitions(test_numerics PRIVATE
    CAMB_WIGNER_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_wigner.dat")
add_parallel_test(camb_spectra scalar_integral spin_integrals curved_integrals evanescent_tail invalid_inputs)
add_parallel_test(dark_energy table_integral closure axion_response stationary_field invalid_inputs)
add_parallel_test(late_background flat_background cpl_background)
add_parallel_test(saha ion_balance limits invalid_inputs)
add_parallel_test(recombination visibility ion_species invalid_inputs)
add_parallel_test(flat_projection nested_grid adjacent_orders bessel_cutoff)
add_parallel_test(cmb_projection bessel_projection curved_radial_functions curved_source_projection
    temperature_sources lensing_source curved_polarization curved_temperature limber_source)
add_parallel_test(cmb_history reionization_history cpl_history exponential_history curved_history
    neutrino_heating)
target_compile_definitions(test_cmb_history PRIVATE
    CAMB_REIONIZATION_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_reionization.dat")
add_parallel_test(camb_neutrino quadrature thermal_background perturbation_stress hierarchy_rhs
    fluid_approximation)
target_compile_definitions(test_camb_neutrino PRIVATE
    CAMB_NEUTRINO_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_neutrino.dat")
add_parallel_test(camb_integrator rk75_continuation rk75_restart rk75_invalid
    dverk_continuation dverk_recovery dverk_constraint dverk_invalid bracketed_root quadrature natural_spline clamped_spline uniform_spline)
add_parallel_test(camb_recfast thermal_history helium_channels pure_hydrogen epochs invalid_inputs)
target_compile_definitions(test_camb_recfast PRIVATE
    CAMB_RECFAST_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_recfast.dat"
    CAMB_RECFAST_EPOCHS_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_recfast_epochs.dat")
add_parallel_test(camb_masses hierarchy_partition invalid_masses density_groups invalid_density thermal_groups group_order)
add_parallel_test(camb_scalar hierarchy_rhs initial_conditions integrated_scalar dark_energy_fluid
    nonlinear_lensing acoustic_mode camb_reference camb_dark_energy_reference
    camb_initial_angular_reference curved_scalar_evolution flat_band)
add_parallel_test(camb_sampling bessel_reference reference_axes scalar_reference nonlinear_grid bispectrum_grid angular_sampling damping_tail lensing_endpoint
    transfer_grid curved_transfer_grid closed_radial_integral curved_limber invalid_curved_modes invalid_inputs)
target_compile_definitions(test_camb_sampling PRIVATE
    CAMB_BJL_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_bjl.dat"
    CAMB_SAMPLING_MATTER_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_sampling_matter.dat"
    CAMB_SAMPLING_ANGULAR_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_sampling_angular.dat"
    CAMB_SAMPLING_AXES_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_sampling_axes.dat"
    CAMB_SAMPLING_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_sampling.dat")
add_parallel_test(camb_bispectrum lensing_reference lensing_slices lensing_identities lensing_invalid local_radial)
target_compile_definitions(test_camb_bispectrum PRIVATE
    CAMB_BISPECTRUM_CLS="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_bispectrum_cls.dat"
    CAMB_BISPECTRUM_DATA="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_bispectrum.dat")
add_parallel_test(camb_lensing zero_potential parallel_remapping weak_lensing
    quadrature_reference template_reference sampled_reference flat_reference flat_accurate_bb flat_options
    harmonic_reference harmonic_parity gradient_reference gradient_options)
target_compile_definitions(test_camb_lensing PRIVATE
    CAMB_REMAP_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_remap.dat"
    CAMB_REMAP_FLAT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_scalar_flatsky_cls.dat"
    CAMB_REMAP_FLAT_BB="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_scalar_flatsky_bb_cls.dat"
    CAMB_REMAP_HARMONIC="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_scalar_harmonic_cls.dat"
    CAMB_GRADIENT_800="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_gradient800.dat"
    CAMB_REMAP_800="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_remap800.dat")
add_parallel_test(camb_initial_power power_law splined_power)
add_parallel_test(camb_tensor hierarchy_and_projection integrated_tensor
    curved_tensor_evolution camb_transfer_reference curved_transfer_reference)
add_parallel_test(camb_vector hierarchy_and_projection integrated_vector)
add_parallel_test(camb_matter transfer_reference transfer_spline external_lensing_reference second_order_reference
    sigma_limit transfer_covariance massive_weighting nonlinear_projection external_nonlinear)
add_parallel_test(camb_halofit halofit_reference hmcode_collapse hmcode_growth hmcode_window
    hmcode_one_halo hmcode_two_halo hmcode_moments hmcode_rebin hmcode_halo_table hmcode_wiggles)
add_parallel_test(camb_window_projection limber_pairs zero_threshold)
add_parallel_test(camb_line incident_moments emission_history spin_relaxation spin_evolution sharp_spectrum sharp_inputs)
target_compile_definitions(test_camb_line PRIVATE
    CAMB_SPIN_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_21cm_spin.dat"
    CAMB_LINE_BAND_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_windows_21cm_reionization.dat"
    CAMB_LINE_FRACTIONAL_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_windows_21cm_reionization_fractional.dat")
add_parallel_test(camb_source_window gaussian_counts thin_lensing_window window_spectra
    time_delay_transfer isw_transfer doppler_transfer matches_camb_window_spectra splined_window splined_scales
    bias_grid short_bias_grid dark_age_rates dark_age_source dark_age_background
    dark_age_brightness_transfer dark_age_temperature_mode dark_age_mode_transfer
    dark_age_projection dark_age_spectrum dark_age_ionization dark_age_coupled_mode
    dark_age_spin_evolution dark_age_spin_perturbation dark_age_hierarchy
    dark_age_hierarchy_evolution dark_age_reionization_e dark_age_hierarchy_sources
    dark_age_polarized_spectra exponential_21cm_reference)
add_parallel_test(cmb windows scalar_band preview_scalar preview_tensors preview_halofit)
add_executable(test_camb_time tests/test_camb_time.c)
target_link_libraries(test_camb_time PRIVATE core)
add_test(NAME camb_time_sources COMMAND test_camb_time
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_evolution.dat"
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_evolution_times.dat")
add_executable(test_camb_thermal tests/test_camb_thermal.c)
target_link_libraries(test_camb_thermal PRIVATE core)
add_test(NAME camb_thermal_sources COMMAND test_camb_thermal
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_epochs.dat")
add_executable(test_camb_dark_energy tests/test_camb_dark_energy.c)
target_link_libraries(test_camb_dark_energy PRIVATE core)
set(reference_dir "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference")
foreach(model IN ITEMS cold sound ppf table cross axion)
    set(w_table)
    if(model STREQUAL "table")
        set(w_table "${reference_dir}/camb_dark_energy_fluid.dat")
    elseif(model STREQUAL "cross")
        set(w_table "${reference_dir}/camb_dark_energy_crossing.dat")
    endif()
    add_test(NAME camb_dark_energy_${model} COMMAND test_camb_dark_energy
        "${reference_dir}/camb_dark_energy.dat" "${model}" ${w_table})
endforeach()
foreach(model IN ITEMS qfit qfit2 q2 q3 q4 qhalf)
    add_test(NAME camb_quintessence_${model} COMMAND test_camb_dark_energy
        "${reference_dir}/camb_quintessence.dat" "${model}"
        "${reference_dir}/camb_quintessence_background.dat")
    set_tests_properties(camb_quintessence_${model} PROPERTIES TIMEOUT ${TEST_TIMEOUT})
endforeach()
add_executable(test_camb_transfers tests/test_camb_transfers.c)
target_link_libraries(test_camb_transfers PRIVATE core)
add_test(NAME camb_transfer_columns COMMAND test_camb_transfers
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_matter.dat")
add_test(NAME camb_transfer_hierarchies COMMAND test_camb_transfers
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb_hierarchy.dat")

# The solver and the remaining tests can be built offline without PR3 data.
if(IS_DIRECTORY "${PLANCK_ROOT}")
    add_parallel_test(planck_low commander simall simall_bb simall_eebb out_of_bounds lensing lensing_marginal
        plik plik_tt plik_lite_tt plik_lite_ttteee)
    add_executable(test_camb_pr3 tests/test_camb_pr3.c)
    target_link_libraries(test_camb_pr3 PRIVATE core)
    add_test(NAME camb_pr3_reference COMMAND test_camb_pr3
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb.dat" "${PLANCK_ROOT}")
else()
    message(STATUS "Planck PR3 data unavailable. Skipping likelihood integration tests.")
endif()

include(cmake/TestCli.cmake)

if(FLOW_PWSH)
    foreach(profile IN ITEMS brightness fractional)
        add_test(NAME cli_line_transfers_${profile}
            COMMAND "${FLOW_PWSH}" -NoProfile -File "${CMAKE_CURRENT_SOURCE_DIR}/tests/scripts/TestCambLine.ps1"
                -Flow "$<TARGET_FILE:flow>" -Workers 2 -Profile "${profile}"
                -Output "${CMAKE_CURRENT_BINARY_DIR}/cli-fixture/line")
        set_tests_properties(cli_line_transfers_${profile} PROPERTIES TIMEOUT ${TEST_TIMEOUT} PROCESSORS 2 LABELS cli)
    endforeach()
    add_test(NAME cli_line_transfers_explicit
        COMMAND "${FLOW_PWSH}" -NoProfile -File "${CMAKE_CURRENT_SOURCE_DIR}/tests/scripts/TestCambLine.ps1"
            -Flow "$<TARGET_FILE:flow>" -Workers 2 -Explicit -Output "${CMAKE_CURRENT_BINARY_DIR}/cli-fixture/line")
    set_tests_properties(cli_line_transfers_explicit PROPERTIES TIMEOUT ${TEST_TIMEOUT} PROCESSORS 2 LABELS cli)
    foreach(profile IN ITEMS direct limber tabulated line fractional reionization nonlinear)
        add_test(NAME cli_scalar_windows_${profile}
            COMMAND "${FLOW_PWSH}" -NoProfile -File "${CMAKE_CURRENT_SOURCE_DIR}/tests/scripts/TestCambWindows.ps1"
                -Flow "$<TARGET_FILE:flow>" -Workers 2 -Profile "${profile}"
                -Output "${CMAKE_CURRENT_BINARY_DIR}/cli-fixture/windows")
        set_tests_properties(cli_scalar_windows_${profile} PROPERTIES TIMEOUT ${TEST_TIMEOUT} PROCESSORS 2 LABELS cli)
    endforeach()
endif()

add_test(NAME constants_consistency COMMAND ${CMAKE_COMMAND} -P cmake/TestConstants.cmake
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
set_tests_properties(constants_consistency PROPERTIES TIMEOUT 60)
