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
add_parallel_test(camb_ini syntax malformed scalar_profile spin_profiles transfer_profile overrides)
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/ini-fixture")
target_compile_definitions(test_camb_ini PRIVATE
    CAMB_INI_TMP="${CMAKE_CURRENT_BINARY_DIR}/ini-fixture"
    CAMB_INI_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference")
add_parallel_test(camb_parallel split_and_join recovery interrupted_step progress)
set_tests_properties(camb_parallel_split_and_join camb_parallel_recovery
    camb_parallel_interrupted_step camb_parallel_progress PROPERTIES TIMEOUT 30)
add_parallel_test(precision arithmetic integrator physical_constants decimal_io decimal_boundaries replay_precision primordial_table spectrum)
target_compile_definitions(test_precision PRIVATE
    PRECISION_TABLE="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/precision_primordial.dat")
add_parallel_test(numerics dense_oscillator terminal_event failed_step wide_state
    invalid_inputs pairwise_dot_test airy_function)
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
add_parallel_test(camb_neutrino quadrature thermal_background perturbation_stress hierarchy_rhs
    fluid_approximation)
add_parallel_test(camb_integrator dverk_continuation dverk_recovery dverk_constraint dverk_invalid quadrature natural_spline clamped_spline uniform_spline)
add_parallel_test(camb_recfast thermal_history helium_channels pure_hydrogen epochs invalid_inputs)
add_parallel_test(camb_masses hierarchy_partition invalid_masses density_groups invalid_density thermal_groups group_order)
add_parallel_test(camb_scalar hierarchy_rhs initial_conditions integrated_scalar dark_energy_fluid
    nonlinear_lensing acoustic_mode camb_reference camb_dark_energy_reference
    camb_initial_angular_reference curved_scalar_evolution flat_band)
add_parallel_test(camb_sampling bessel_reference scalar_reference nonlinear_grid angular_sampling damping_tail
    transfer_grid curved_transfer_grid closed_radial_integral curved_limber invalid_curved_modes invalid_inputs)
target_compile_definitions(test_camb_sampling PRIVATE
    CAMB_BJL_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb166_bjl.dat"
    CAMB_SAMPLING_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb166_sampling.dat")
add_parallel_test(camb_lensing zero_potential parallel_remapping weak_lensing
    quadrature_reference template_reference sampled_reference)
target_compile_definitions(test_camb_lensing PRIVATE
    CAMB_REMAP_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb166_remap.dat"
    CAMB_REMAP_800="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb166_remap800.dat")
add_parallel_test(camb_initial_power power_law splined_power)
add_parallel_test(camb_tensor hierarchy_and_projection integrated_tensor
    curved_tensor_evolution camb_transfer_reference curved_transfer_reference)
add_parallel_test(camb_vector hierarchy_and_projection integrated_vector)
add_parallel_test(camb_matter transfer_reference transfer_spline external_lensing_reference second_order_reference
    sigma_limit transfer_covariance massive_weighting nonlinear_projection external_nonlinear)
add_parallel_test(camb_halofit halofit_reference hmcode_collapse hmcode_growth hmcode_window
    hmcode_one_halo hmcode_two_halo hmcode_moments hmcode_rebin hmcode_halo_table hmcode_wiggles)
add_parallel_test(camb_source_window gaussian_counts thin_lensing_window window_spectra
    time_delay_transfer isw_transfer doppler_transfer matches_camb_window_spectra splined_window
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
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb166_evolution.dat"
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb166_evolution_times.dat")
add_executable(test_camb_thermal tests/test_camb_thermal.c)
target_link_libraries(test_camb_thermal PRIVATE core)
add_test(NAME camb_thermal_sources COMMAND test_camb_thermal
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb166_epochs.dat")
add_executable(test_camb_dark_energy tests/test_camb_dark_energy.c)
target_link_libraries(test_camb_dark_energy PRIVATE core)
set(reference_dir "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference")
foreach(model IN ITEMS cold sound ppf table cross axion)
    set(w_table)
    if(model STREQUAL "table")
        set(w_table "${reference_dir}/fluid-w.dat")
    elseif(model STREQUAL "cross")
        set(w_table "${reference_dir}/crossing-w.dat")
    endif()
    add_test(NAME camb_dark_energy_${model} COMMAND test_camb_dark_energy
        "${reference_dir}/camb166_dark_energy.dat" "${model}" ${w_table})
endforeach()
foreach(model IN ITEMS qfit qfit2 q2 q3 q4 qhalf)
    add_test(NAME camb_quintessence_${model} COMMAND test_camb_dark_energy
        "${reference_dir}/camb166_quintessence.dat" "${model}"
        "${reference_dir}/camb166_quintessence_background.dat")
    set_tests_properties(camb_quintessence_${model} PROPERTIES TIMEOUT ${TEST_TIMEOUT})
endforeach()
add_executable(test_camb_transfers tests/test_camb_transfers.c)
target_link_libraries(test_camb_transfers PRIVATE core)
add_test(NAME camb_transfer_columns COMMAND test_camb_transfers
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb166_matter.dat")

# The solver and the remaining tests can be built offline without PR3 data.
if(IS_DIRECTORY "${PLANCK_ROOT}")
    add_parallel_test(planck_low commander simall simall_bb simall_eebb out_of_bounds lensing lensing_marginal
        plik plik_tt plik_lite_tt plik_lite_ttteee)
    add_executable(test_camb_pr3 tests/test_camb_pr3.c)
    target_link_libraries(test_camb_pr3 PRIVATE core)
    add_test(NAME camb_pr3_reference COMMAND test_camb_pr3
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb166.dat" "${PLANCK_ROOT}")
else()
    message(STATUS "Planck PR3 data unavailable. Skipping likelihood integration tests.")
endif()

include(cmake/TestCli.cmake)
