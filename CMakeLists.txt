cmake_minimum_required(VERSION 3.20)
project(Flow LANGUAGES C)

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
    message(FATAL_ERROR "Standalone parent is supported on Windows and Linux")
endif()
if(WIN32 AND NOT MSVC)
    message(FATAL_ERROR "Use the x64 MSVC toolchain and Windows SDK")
endif()
if(CMAKE_CONFIGURATION_TYPES)
    message(FATAL_ERROR "Use a single-configuration generator (NMake, Ninja, Unix Makefiles)")
endif()

set(SOURCE "${CMAKE_CURRENT_SOURCE_DIR}/source" CACHE PATH "Source directory")
set(INCLUDE "${CMAKE_CURRENT_SOURCE_DIR}/include" CACHE PATH "Include directory")
set(OBJ "${CMAKE_CURRENT_SOURCE_DIR}/obj" CACHE PATH "Obj directory")
set(BIN "${CMAKE_CURRENT_SOURCE_DIR}/bin" CACHE PATH "Bin directory")
set(GEN "${OBJ}/generated" CACHE PATH "Generated source directory")
set(PLANCK_DATA "${OBJ}/planck_data" CACHE PATH "Planck PR3 data cache")
set(PLANCK_ROOT "${PLANCK_DATA}/baseline/plc_3.0" CACHE PATH "Planck plc_3.0 data root")
set(TASK_WORKERS 1 CACHE STRING "Default number of workers")
set(TASK_TIMEOUT 1800 CACHE STRING "Default timeout value (seconds) for worker tasks")

file(MAKE_DIRECTORY "${GEN}")
include(cmake/Identity.cmake)
source_identity()
include(cmake/EmbedSql.cmake)
embed_sql(database/schema.sql clean_schema.h CLEAN_SCHEMA_SQL "DDL")
embed_sql(database/schema.sql clean_seeds.h CLEAN_SEEDS_SQL SEEDS)
embed_sql(database/schema.sql clean_bootstrap.h CLEAN_BOOTSTRAP_SQL)
embed_sql(database/schema.sql registry_fixture_schema.h REGISTRY_FIXTURE_SQL REGISTRY)
embed_sql(database/schema.sql checkpoint_schema.h CHECKPOINT_SCHEMA_SQL CHECKPOINT)
embed_sql(database/schema.sql transfer_fixture_schema.h TRANSFER_FIXTURE_SQL TRANSFER)
embed_sql(database/schema.sql derived_schema.h DERIVED_SCHEMA_SQL DERIVED)
embed_sql(database/schema.sql cmb_schema.h CMB_SCHEMA_SQL CMB)

add_library(build_flags INTERFACE)
target_compile_definitions(build_flags INTERFACE
    BUILD_SOURCE_SHA=${BUILD_SOURCE_SHA} EQUATIONS_SHA=${EQUATIONS_SHA}
    TASK_WORKERS=${TASK_WORKERS} TASK_TIMEOUT=${TASK_TIMEOUT})
target_include_directories(build_flags INTERFACE "${INCLUDE}" "${GEN}")
if(MSVC)
    target_compile_options(build_flags INTERFACE /O2 /fp:strict /TC)
    target_link_libraries(build_flags INTERFACE psapi)
    target_compile_options(build_flags INTERFACE /W0)
    set(SQLITE_TARGET winsqlite3)
else()
    target_compile_options(build_flags INTERFACE -O3 -fno-fast-math -ffp-contract=off -march=x86-64 -mno-avx)
    target_compile_options(build_flags INTERFACE -Wall -Wextra -Wpedantic)
    find_package(Threads REQUIRED)
    target_link_libraries(build_flags INTERFACE m Threads::Threads)
    find_package(SQLite3 REQUIRED)
    set(SQLITE_TARGET SQLite::SQLite3)
endif()
file(GLOB_RECURSE core_sources CONFIGURE_DEPENDS "${SOURCE}/*.c")
list(REMOVE_ITEM core_sources "${SOURCE}/workflow/worker_main.c" "${SOURCE}/workflow/parent_main.c")
add_library(core STATIC ${core_sources})
target_link_libraries(core PUBLIC build_flags ${SQLITE_TARGET})

# The standalone worker handshake is the source digest, not a DLL hash.
file(CONFIGURE OUTPUT "${GEN}/worker_identity.c" CONTENT
    "const char worker_build_id[] = \"@BUILD_SOURCE_SHA@\";\n" @ONLY)
add_executable(worker "${SOURCE}/workflow/worker_main.c" "${GEN}/worker_identity.c")
set_target_properties(worker PROPERTIES OUTPUT_NAME _worker)
target_link_libraries(worker PRIVATE core)
# Bind the actual built worker bytes into the parent. Re-link whenever the
# worker is rebuilt, even if its source-level identity has not changed.
add_custom_command(OUTPUT "${GEN}/parent_identity.c"
    COMMAND "${CMAKE_COMMAND}" "-DWORKER=$<TARGET_FILE:worker>"
        "-DOUTPUT=${GEN}/parent_identity.c" "-DSOURCE_SHA=${BUILD_SOURCE_SHA}"
        "-DCATALOG_SHA=${CATALOG_SHA}" -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ParentIdentity.cmake"
    DEPENDS worker "${GEN}/worker_identity.c" "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ParentIdentity.cmake"
    VERBATIM)
add_executable(parent "${SOURCE}/workflow/parent_main.c" "${GEN}/parent_identity.c")
set_target_properties(parent PROPERTIES OUTPUT_NAME flow)
target_link_libraries(parent PRIVATE core)
install(TARGETS parent worker RUNTIME DESTINATION .)

enable_testing()

function(add_parallel_test name)
    add_executable(test_${name} "tests/test_${name}.c")
    target_link_libraries(test_${name} PRIVATE core)
    if(ARGN)
        foreach(case IN LISTS ARGN)
            add_parallel_test_case(${name} "${name}_${case}" "-DCASE=${case}")
        endforeach()
    else()
        add_parallel_test_case(${name} ${name})
    endif()
endfunction()

function(add_parallel_test_case program name)
    add_test(NAME ${name} COMMAND "${CMAKE_COMMAND}"
        "-DPROGRAM=$<TARGET_FILE:test_${program}>" "-DWORKER=$<TARGET_FILE:worker>"
        "-DIDENTITY=${BUILD_SOURCE_SHA}" "-DKIND=${program}" ${ARGN}
        "-DPLANCK=${PLANCK_ROOT}" "-DROOT=${CMAKE_CURRENT_BINARY_DIR}/test-fixtures"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RunTest.cmake")
    set_tests_properties(${name} PROPERTIES TIMEOUT 600)
endfunction()

add_parallel_test(science constants background_equations thermal perturbation_equations no
    integration background_driver mode_driver classical_driver execution scheduling ipc
    provenance)
add_parallel_test(dispatch worker_order_and_cache invalid_dispatch failed_worker cancel_in_flight)
add_parallel_test(checkpoint sha256_vectors lineage persistence)
add_parallel_test(registry selection invalid_catalog calibrated_selection)
add_parallel_test(spectrum interpolation assembly)
add_parallel_test(refinement lqc_convergence gr_convergence)
add_parallel_test(angular_transfer integration curved_modes gaussian_likelihood calibration)
add_parallel_test(transfer_bank integration rejected_inputs database_changes)
add_parallel_test(derived_store storage_round_trip invalid_load_and_release)
add_parallel_test(late_background flat_background cpl_background)
add_parallel_test(saha ion_balance limits invalid_inputs)
add_parallel_test(recombination visibility ion_species invalid_inputs)
add_parallel_test(registry_init invalid_paths bootstrap)
add_parallel_test(schema seed_parity integrity)
add_parallel_test(cmb_projection bessel_projection curved_radial_functions curved_source_projection
    temperature_sources lensing_source curved_polarization curved_temperature limber_source)
add_parallel_test(cmb_history reionization_history cpl_history exponential_history curved_history
    neutrino_heating)
add_parallel_test(camb_neutrino quadrature thermal_background perturbation_stress hierarchy_rhs
    fluid_approximation)
add_parallel_test(camb_scalar hierarchy_rhs initial_conditions integrated_scalar dark_energy_fluid
    nonlinear_lensing acoustic_mode camb_reference camb_dark_energy_reference
    camb_initial_angular_reference curved_scalar_evolution flat_band)
add_parallel_test(camb_lensing zero_potential quadrature_reference template_reference)
target_compile_definitions(test_camb_lensing PRIVATE
    CAMB_REMAP_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb166_remap.dat")
add_parallel_test(camb_initial_power power_law splined_power)
add_parallel_test(camb_tensor hierarchy_and_projection integrated_tensor
    curved_tensor_evolution camb_transfer_reference curved_transfer_reference)
add_parallel_test(camb_vector hierarchy_and_projection integrated_vector)
add_parallel_test(camb_matter transfer_reference external_lensing_reference second_order_reference
    sigma_limit massive_weighting nonlinear_projection external_nonlinear)
add_parallel_test(camb_halofit halofit_reference hmcode_collapse hmcode_growth hmcode_window
    hmcode_one_halo hmcode_two_halo hmcode_moments hmcode_halo_table hmcode_wiggles)
add_parallel_test(camb_source_window gaussian_counts thin_lensing_window window_spectra
    time_delay_transfer isw_transfer doppler_transfer matches_camb_window_spectra splined_window
    bias_grid short_bias_grid dark_age_rates dark_age_source dark_age_background
    dark_age_brightness_transfer dark_age_temperature_mode dark_age_mode_transfer
    dark_age_projection dark_age_spectrum dark_age_ionization dark_age_coupled_mode
    dark_age_spin_evolution dark_age_spin_perturbation dark_age_hierarchy
    dark_age_hierarchy_evolution dark_age_reionization_e dark_age_hierarchy_sources
    dark_age_polarized_spectra exponential_21cm_reference)
add_parallel_test(planck_low commander simall simall_bb simall_eebb out_of_bounds lensing lensing_marginal
    plik plik_tt plik_lite_tt plik_lite_ttteee)
add_parallel_test(cmb windows preview_scalar preview_tensors preview_halofit
    cache external_identity initial_identity halofit_identity planck_low)
add_executable(test_camb_pr3 tests/test_camb_pr3.c)
target_link_libraries(test_camb_pr3 PRIVATE core)
add_test(NAME camb_pr3_reference COMMAND test_camb_pr3
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/reference/camb166.dat" "${PLANCK_ROOT}")

set_tests_properties(cmb_planck_low PROPERTIES
    SKIP_REGULAR_EXPRESSION "Planck low-l data unavailable")

include(cmake/TestCli.cmake)
