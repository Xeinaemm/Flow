# Register at configure time. In script mode CTest runs one macro per process.
if(NOT CMAKE_SCRIPT_MODE_FILE)
    foreach(case IN ITEMS
        version
        background_open
        background_closed
        background_distance
        recombination_curvature
        build_check
        precision
        background_check
        cmb_help
        cmb_ini
        cmb_ini_unlensed
        cmb_ini_matter
        reionization_exponential
        reionization_tanh_width
        reionization_helium_switch
        reionization_fixed_redshift
        recfast
        evolution
        evolution_samples
        dark_energy
        quintessence
        progress
        recombination_epochs
        cmb_bao
        saha_equilibrium
        recombination
        saha_zero_density
        cmb_primordial_table
        cmb_invalid_table
        cmb_power_law_planck_low
        planck_layout
        planck_vector
        ratio_grid_valid
        tensor_consistency
        ratio_grid_lensing
        ratio_grid_matter
        ratio_grid_invalid
        matter_second_order
        matter_transfer_columns
        matter_hierarchies
        curved_matter_second_order
        matter_initial_cdm
        matter_initial_neutrino_velocity
        matter_initial_vector
        cmb_initial_cdm
        cmb_scalar_curvature
        cmb_vectors
        cmb_recombination_ee
        cmb_lens_cross
        cmb_acoustic_grid
        cmb_nested_grid
        cmb_camb_grid
        tensor_grid
        tensor_heavy_grid
        tensor_curved_grid
        scalar_curved_grid
        vector_grid
        mixed_grid
        cmb_tensor_curvature
        cmb_scalar_curved_halofit
        cmb_source_windows
        cmb_21cm
        matter_growth_today
        matter_growth_massive
        matter_curvature
        matter_halofit
        halofit_smith
        halofit_bird
        halofit_peacock
        halofit_takahashi_cutoff
        halofit_casarini
        halofit_mead2020
        halofit_mead2020_feedback
        halofit_mead2015
        halofit_mead2016
        lensing_mead2020
        lensing_mead2016
        lensing_disabled
        matter_mead2020_massive)
        if((case STREQUAL "cmb_power_law_planck_low" OR case STREQUAL "planck_vector") AND NOT IS_DIRECTORY "${PLANCK_ROOT}")
            continue()
        endif()
        add_test(NAME "cli_${case}" COMMAND "${CMAKE_COMMAND}"
            "-DCASE=${case}" "-DFLOW=$<TARGET_FILE:flow>"
            "-DPLANCK_DATA=${PLANCK_DATA}" "-DROOT=${CMAKE_CURRENT_BINARY_DIR}/cli-fixture"
            -P "${CMAKE_CURRENT_LIST_FILE}")
        set_tests_properties("cli_${case}" PROPERTIES TIMEOUT ${TEST_TIMEOUT} LABELS cli)
    endforeach()
    return()
endif()

cmake_minimum_required(VERSION 3.20)

function(run expected)
    execute_process(COMMAND "${FLOW}" ${ARGN} WORKING_DIRECTORY "${ROOT}"
        RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
    if(NOT rc EQUAL 0 OR NOT out MATCHES "${expected}")
        message(FATAL_ERROR "CLI ${ARGN}: ${rc}\n${out}\n${err}")
    endif()
    set(last_output "${out}" PARENT_SCOPE)
endfunction()

# CAMB 1.6.6 background with w0=-0.9 and wa=0.15, sampled at z=1.
function(check_curved_background omk h_low h_high da_low da_high)
    run("\"model\":\"curved-cpl-single-massive-thermal-neutrino\"" late-background
        --hubble 67.4 --omega-b 0.0224 --omega-c 0.12 --temperature 2.7255
        --neff 3.046 --sum-mnu 0 --omk "${omk}" --w0 -0.9 --wa 0.15
        --a-min 0.5 --nodes 2 --points)
    string(REGEX MATCH "\\{\"event\":\"late_background_point\",\"a\":0.5,[^}]+}"
        point "${last_output}")
    string(JSON hubble GET "${point}" hubble)
    string(JSON distance GET "${point}" angular_distance_mpc)
    if(hubble LESS h_low OR hubble GREATER h_high OR distance LESS da_low OR distance GREATER da_high)
        message(FATAL_ERROR "Curved background differs from CAMB for omk=${omk}: H=${hubble}, DA=${distance}")
    endif()
endfunction()

function(curved_visibility omk out)
    run("\"event\":\"recombination\"" recombination --hubble 67.4
        --omega-b 0.0224 --omega-c 0.120 --temperature 2.7255 --neff 3.046
        --sum-mnu 0 --helium-y 0.245 --omk "${omk}" --w0 -0.9 --wa 0.15
        --nodes 4001)
    string(STRIP "${last_output}" summary)
    string(JSON peak GET "${summary}" sampled_peak_visibility_mpc_inv)
    set("${out}" "${peak}" PARENT_SCOPE)
endfunction()

# CAMB 1.6.6 at z=20, k=0.03 Mpc^-1, and zero massive neutrinos.
function(check_matter_initial minimum maximum)
    run("\"event\":\"cmb_matter_power\"" cmb --matter-power 20 --power-law
        --k-min 0.001 --k-max 0.03 --k-nodes 3 --sum-mnu 0 ${ARGN})
    string(REGEX MATCHALL "\\{[^}]+}" rows "${last_output}")
    list(GET rows 2 row)
    string(JSON power GET "${row}" gr_linear_mpc3)
    if(power LESS minimum OR power GREATER maximum)
        message(FATAL_ERROR "CAMB initial condition ${ARGN} produced P(k)=${power}")
    endif()
endfunction()

# CAMB 1.6.6 at z=0 and k=1 Mpc^-1: original 819.09, Bird 825.55,
# and Peacock 834.79 Mpc^3. The intervals also distinguish the branches.
function(check_halofit_model model minimum maximum)
    run("\"nonlinear_model\":\"halofit-${model}\"" cmb --matter-power 0
        --power-law --halofit-model "${model}" --sum-mnu 0
        --k-min 0.001 --k-max 1 --k-nodes 49 ${ARGN})
    string(REGEX MATCHALL "\\{[^}]+}" model_rows "${last_output}")
    list(GET model_rows 48 model_last)
    string(JSON power GET "${model_last}" gr_halofit_mpc3)
    if(power LESS minimum OR power GREATER maximum)
        message(FATAL_ERROR "Halofit ${model} disagrees with CAMB at k=1: ${power}")
    endif()
endfunction()

function(check_lensing_power ell minimum maximum)
    string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":${ell},[^}]+}"
        point "${last_output}")
    if(point STREQUAL "")
        message(FATAL_ERROR "Missing GR lensing spectrum at L=${ell}")
    endif()
    string(JSON power GET "${point}" phi_phi)
    if(power LESS minimum OR power GREATER maximum)
        message(FATAL_ERROR "CMB lensing power at L=${ell} is ${power}, expected [${minimum}, ${maximum}]")
    endif()
endfunction()

function(write_ratio_grid)
    file(WRITE "${ROOT}/ratio-grid.txt" "2 2\n0.001 0.01\n0 2 2\n10 1 1\n")
endfunction()

macro(cli_version)
    run("flow [0-9.]+" --version)
endmacro()

macro(cli_background_open)
    check_curved_background(0.05 127.23 127.25 1647.27 1647.47)
endmacro()

macro(cli_background_closed)
    check_curved_background(-0.05 122.39 122.42 1671.55 1671.75)
endmacro()

macro(cli_background_distance)
    foreach(omk IN ITEMS 0.05 -0.05)
        run("\"event\":\"late_background_distance\"" late-background --hubble 67.4
            --omega-b 0.0224 --omega-c 0.12 --temperature 2.7255 --neff 3.046
            --sum-mnu 0 --omk "${omk}" --w0 -0.9 --wa 0.15 --nodes 5
            --observer-z 0.5 --source-z 2 --redshift 0.57 --conformal-time 12000)
        string(REGEX MATCH "\\{\"event\":\"late_background_distance\",[^}]+}" row "${last_output}")
        string(JSON distance GET "${row}" angular_distance_mpc)
        string(JSON elapsed GET "${row}" elapsed_gyr)
        # CAMB 1.6.6 gives 1070.559409 and 1101.474373 Mpc, respectively.
        if((omk GREATER 0 AND (distance LESS 1070.54 OR distance GREATER 1070.58)) OR
           (omk LESS 0 AND (distance LESS 1101.45 OR distance GREATER 1101.50)))
            message(FATAL_ERROR "Unexpected angular diameter distance: ${row}")
        endif()
        # CAMB's direct interval at AccuracyBoost=5 gives 5.054276 and 5.244386 Gyr.
        if((omk GREATER 0 AND (elapsed LESS 5.05425 OR elapsed GREATER 5.05430)) OR
           (omk LESS 0 AND (elapsed LESS 5.24436 OR elapsed GREATER 5.24442)))
            message(FATAL_ERROR "Unexpected physical time interval: ${row}")
        endif()
        string(REGEX MATCH "\\{\"event\":\"late_background_redshift\",[^}]+}" row "${last_output}")
        string(JSON volume GET "${row}" bao_volume_mpc)
        string(JSON sound_horizon GET "${row}" sound_horizon_mpc)
        string(JSON age GET "${row}" age_gyr)
        # CAMB gives D_V=1992.956608 and 2032.240086 Mpc, respectively.
        if((omk GREATER 0 AND (volume LESS 1992.94 OR volume GREATER 1992.98)) OR
           (omk LESS 0 AND (volume LESS 2032.22 OR volume GREATER 2032.26)))
            message(FATAL_ERROR "Unexpected BAO volume distance: ${row}")
        endif()
        # CAMB gives sound horizons of 1156.99261 and 1168.74353 Mpc and ages of
        # 7.782517 and 8.042738 Gyr at AccuracyBoost=5.
        if((omk GREATER 0 AND (sound_horizon LESS 1156.98 OR sound_horizon GREATER 1157.01 OR
                              age LESS 7.78248 OR age GREATER 7.78255)) OR
           (omk LESS 0 AND (sound_horizon LESS 1168.73 OR sound_horizon GREATER 1168.76 OR
                           age LESS 8.04270 OR age GREATER 8.04277)))
            message(FATAL_ERROR "Unexpected age or sound horizon: ${row}")
        endif()
        string(REGEX MATCH "\\{\"event\":\"late_background_conformal_time\",[^}]+}" row "${last_output}")
        string(JSON redshift GET "${row}" z)
        # CAMB gives z=0.47914917 and 0.55855650 at eta=12000 Mpc.
        if((omk GREATER 0 AND (redshift LESS 0.479145 OR redshift GREATER 0.479154)) OR
           (omk LESS 0 AND (redshift LESS 0.558552 OR redshift GREATER 0.558561)))
            message(FATAL_ERROR "Unexpected redshift at conformal time: ${row}")
        endif()
    endforeach()
    run("\"source_z\":0.5,\"angular_distance_mpc\":0," late-background --hubble 67.4
        --omega-b 0.0224 --omega-c 0.12 --temperature 2.7255 --neff 3.046
        --sum-mnu 0 --nodes 5 --observer-z 2 --source-z 0.5)
    string(REGEX MATCH "\\{\"event\":\"late_background_distance\",[^}]+}" row "${last_output}")
    string(JSON elapsed GET "${row}" elapsed_gyr)
    if(NOT elapsed LESS 0)
        message(FATAL_ERROR "Reversed redshifts must give a negative physical interval: ${row}")
    endif()
endmacro()

macro(cli_recombination_curvature)
    # CAMB predicts a higher peak visibility for positive curvature density.
    # Check the curvature response while allowing the baseline recombination offset.
    curved_visibility(0.05 open_peak)
    curved_visibility(0 flat_peak)
    curved_visibility(-0.05 closed_peak)
    if(NOT open_peak GREATER flat_peak OR NOT flat_peak GREATER closed_peak)
        message(FATAL_ERROR "Curved recombination has the wrong visibility ordering")
    endif()
endmacro()

macro(cli_build_check)
    run("\"passed\":true" build-check)
    file(SHA256 "${FLOW}" expected)
    string(JSON actual GET "${last_output}" binary_sha256)
    if(NOT actual STREQUAL expected)
        message(FATAL_ERROR "Build check reported the wrong executable digest")
    endif()
endmacro()

macro(cli_precision)
    run("\"event\":\"build_check\"" build-check)
    string(JSON digits GET "${last_output}" report_digits)
    string(JSON bits GET "${last_output}" significand_bits)
    if(NOT bits EQUAL 113 OR NOT digits EQUAL 36)
        message(FATAL_ERROR "The binary128 build does not report its working precision")
    endif()
    # Changes in the 32nd decimal digit must propagate through H0/c.
    # At REPORT_DIGITS == 36 (__FLT128_DECIMAL_DIG__), 1 ULP around 67.4 is
    # 2^-106 (~1.23e-32), so inputs carry their exact binary128 remainder
    # in digits 34-36. Match raw text to avoid CMake binary64 rounding.
    set(hubble 67.4000000000000000000000000000030001 67.4000000000000000000000000000090029)
    set(inverse_distance 0.000224822200163554481413938705556105099 0.00022482220016355448141393870555612513)
    foreach(input expected IN ZIP_LISTS hubble inverse_distance)
        run("\"event\":\"late_background_point\"" late-background --hubble "${input}"
            --omega-b 0.0224 --omega-c 0.12 --temperature 2.7255 --neff 3.046
            --sum-mnu 0 --a-min 0.5 --nodes 2 --points)
        string(FIND "${last_output}" "\"hubble\":${input},\"conformal_hubble_mpc_inv\":${expected}," found)
        if(found EQUAL -1)
            message(FATAL_ERROR "Lost precision computing H0/c for ${input}\n${last_output}")
        endif()
    endforeach()
endmacro()

macro(cli_background_check)
    run("\"passed\":true" background-check)
endmacro()

macro(cli_cmb_help)
    run("cmb --c-scalar" cmb --help)
    if(last_output MATCHES "--clik")
        message(FATAL_ERROR "CMB help still advertises an external clik library")
    endif()
    execute_process(COMMAND "${FLOW}" cmb --history-only --clik removed-library
        WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE clik_rc ERROR_VARIABLE clik_err)
    if(NOT clik_rc EQUAL 2 OR NOT clik_err MATCHES "--clik")
        message(FATAL_ERROR "CMB did not reject --clik as an unknown option: ${clik_rc}\n${clik_err}")
    endif()
endmacro()

macro(cli_reionization_exponential)
    run("\"reionization_model\":\"exponential\"" cmb --history-only --reionization-exp --tau 0.054)
    run("\"event\":\"cmb_history\"" cmb --history-only --reionization-exp
        --omk 0.05 --w0 -0.9 --wa 0.15 --sum-mnu 0 --tau 0.054)
    run("\"reionization_model\":\"exponential\"" cmb --history-only --sum-mnu 0
        --tau 0.054 --reionization-complete-z 5.8 --reionization-power 1.5
        --reionization-smoothing-width 0.1)
    string(JSON midpoint GET "${last_output}" reionization_midpoint_z)
    string(JSON tau GET "${last_output}" reionization_tau)
    # CAMB 1.6.6 ExpReionization.get_zre gives 7.31198696.
    if(midpoint LESS 7.309 OR midpoint GREATER 7.315 OR tau LESS 0.05399999 OR tau GREATER 0.05400001)
        message(FATAL_ERROR "Unexpected custom exponential reionization history: ${last_output}")
    endif()
endmacro()

macro(cli_reionization_helium_switch)
    foreach(model IN ITEMS tanh exponential)
        if(model STREQUAL "tanh")
            set(model_option)
            set(minimum 7.765)
            set(maximum 7.768)
            set(custom_minimum 7.590)
            set(custom_maximum 7.596)
        else()
            set(model_option --reionization-exp)
            set(minimum 7.190)
            set(maximum 7.193)
            set(custom_minimum 7.076)
            set(custom_maximum 7.081)
        endif()
        run("\"helium_second_reionization\":false" cmb --history-only --sum-mnu 0
            --tau 0.054 --no-second-helium-reionization ${model_option})
        string(JSON midpoint GET "${last_output}" reionization_midpoint_z)
        string(JSON tau GET "${last_output}" reionization_tau)
        # CAMB 1.6.6 gives 7.7659794 (tanh) and 7.1911568 (exponential).
        if(midpoint LESS minimum OR midpoint GREATER maximum OR
           tau LESS 0.05399999 OR tau GREATER 0.05400001)
            message(FATAL_ERROR "Unexpected ${model} history without second helium reionization: ${last_output}")
        endif()
        run("\"helium_second_reionization\":true" cmb --history-only --sum-mnu 0
            --tau 0.054 --helium-reionization-z 4.2 --helium-reionization-width 0.7
            --helium-reionization-start-z 5.2 ${model_option})
        string(JSON midpoint GET "${last_output}" reionization_midpoint_z)
        string(JSON tau GET "${last_output}" reionization_tau)
        # CAMB gives 7.5918889 (tanh) and 7.0777398 (exponential).
        if(midpoint LESS custom_minimum OR midpoint GREATER custom_maximum OR
           tau LESS 0.05399999 OR tau GREATER 0.05400001)
            message(FATAL_ERROR "Unexpected ${model} history with custom helium reionization: ${last_output}")
        endif()
    endforeach()
endmacro()

macro(cli_reionization_fixed_redshift)
    foreach(model IN ITEMS tanh exponential)
        if(model STREQUAL "tanh")
            set(model_option)
            set(reference_tau 0.05765036)
            set(tau_minimum 0.05763)
            set(tau_maximum 0.05767)
            set(partial_minimum 0.04296)
            set(partial_maximum 0.04300)
        else()
            set(model_option --reionization-exp)
            set(reference_tau 0.06831137)
            set(tau_minimum 0.06829)
            set(tau_maximum 0.06833)
            set(partial_minimum 0.05084)
            set(partial_maximum 0.05089)
        endif()
        run("\"event\":\"cmb_history\"" cmb --history-only --sum-mnu 0
            --reionization-z 8 ${model_option})
        string(JSON midpoint GET "${last_output}" reionization_midpoint_z)
        string(JSON tau GET "${last_output}" reionization_tau)
        if(NOT midpoint EQUAL 8 OR tau LESS tau_minimum OR tau GREATER tau_maximum)
            message(FATAL_ERROR "Unexpected ${model} optical depth: ${tau}, CAMB gives ${reference_tau}")
        endif()
        run("\"event\":\"cmb_history\"" cmb --history-only --sum-mnu 0
            --reionization-z 8 --reionization-fraction 0.8 ${model_option})
        string(JSON tau GET "${last_output}" reionization_tau)
        # CAMB opacity integrals give 0.04298067 (tanh) and 0.05086557 (exponential).
        if(tau LESS partial_minimum OR tau GREATER partial_maximum)
            message(FATAL_ERROR "Unexpected ${model} optical depth for partial ionization: ${tau}")
        endif()
    endforeach()
    run("\"reionization_tau\":0" cmb --history-only --reionization-z 0)
endmacro()

macro(cli_cmb_bao)
    foreach(omk IN ITEMS 0.05 -0.05)
        run("\"event\":\"cmb_bao\"" cmb --history-only --sum-mnu 0 --tau 0.054
            --omk "${omk}" --w0 -0.9 --wa 0.15 --bao-z 0.57)
        string(REGEX MATCH "\\{\"event\":\"cmb_bao\",[^}]+}" row "${last_output}")
        string(JSON ratio GET "${row}" r_drag_over_dv)
        string(JSON ap GET "${row}" alcock_paczynski)
        # CAMB gives (0.07379217, 0.69175879) and (0.07236877, 0.67957799).
        if((omk GREATER 0 AND (ratio LESS 0.07378 OR ratio GREATER 0.07381 OR
                              ap LESS 0.69174 OR ap GREATER 0.69178)) OR
           (omk LESS 0 AND (ratio LESS 0.07235 OR ratio GREATER 0.07239 OR
                           ap LESS 0.67955 OR ap GREATER 0.67960)))
            message(FATAL_ERROR "Unexpected BAO observables: ${row}")
        endif()
    endforeach()
endmacro()

macro(cli_dark_energy)
    set(references "${CMAKE_CURRENT_LIST_DIR}/../tests/reference")
    set(common --accuracy 2 --max-k-eta 3000 --evolution-k 0.002 --evolution-eta "300,3000,9000,11750,12800")
    # Use the same thermal grid as CAMB 1.6.6 CalcBackgroundTheory.
    foreach(model IN ITEMS table cross axion)
        if(model STREQUAL "table")
            set(arguments --w-table "${references}/fluid-w.dat" --cs2-lam 0.08)
            set(kind fluid)
            set(expected 1.282345838839132e-7)
        elseif(model STREQUAL "cross")
            set(arguments --w-table "${references}/crossing-w.dat")
            set(kind ppf)
            set(expected 1.2298440831579012e-7)
        else()
            set(arguments --dark-energy axion --axion-w-n 0.5 --axion-zc 3000
                          --axion-fde-zc 0.05 --axion-theta-i 2.5)
            set(kind axion)
            set(expected 1.543016080509965e-7)
        endif()
        run("\"dark_energy_model\":\"${kind}\"" cmb ${common} ${arguments})
        string(REGEX MATCH "^[^\n]+" summary "${last_output}")
        string(REGEX MATCH "\\{\"event\":\"cmb_evolution_point\",[^\n]+" row "${last_output}")
        string(JSON maximum GET "${summary}" thermal_k_max_mpc_inv)
        string(JSON phi GET "${row}" phi_source)
        string(JSON has_table GET "${summary}" tabulated_w)
        if(maximum LESS 0.19 OR maximum GREATER 0.25 OR
           (kind STREQUAL "axion" AND has_table) OR
           (NOT kind STREQUAL "axion" AND NOT has_table))
            message(FATAL_ERROR "Unexpected evolution configuration ${summary}")
        endif()
        # CMake lacks floating point arithmetic for relative errors.
        if((model STREQUAL "table" AND (phi LESS 1.28233e-7 OR phi GREATER 1.28236e-7)) OR
           (model STREQUAL "cross" AND (phi LESS 1.22983e-7 OR phi GREATER 1.22986e-7)) OR
           (model STREQUAL "axion" AND (phi LESS 1.54300e-7 OR phi GREATER 1.54304e-7)))
            message(FATAL_ERROR "Lensing source for ${model}: ${phi}, CAMB ${expected}")
        endif()
    endforeach()
    # Exercise expansion of the input buffer and a full binary128 sound speed
    # (32 decimal digits plus its exact 36-digit binary128 remainder).
    set(table "${ROOT}/constant w.dat")
    string(ASCII 239 187 191 bom)
    file(WRITE "${table}" "${bom}# a w\n")
    foreach(i RANGE 10 99)
        file(APPEND "${table}" "0.${i} -0.75\n")
    endforeach()
    file(APPEND "${table}" "1 -0.75")
    set(sound 0.123456789012345678901234567891230006)
    run("\"cs2_lam\":${sound}" cmb --history-only --w-table "${table}" --cs2-lam "${sound}")
    file(WRITE "${table}" "0.5 -0.75\n0.5 -0.85\n1 -0.95\n")
    foreach(bad IN ITEMS "--dark-energy;ppf;--cs2-lam;0.1" "--cs2-lam;-1"
                         "--dark-energy;axion" "--axion-w-n;0.5"
                         "--w-table;${table}" "--w-table;${references}/fluid-w.dat;--wa;0"
                         "--w-table;${references}/crossing-w.dat;--dark-energy;fluid"
                         "--max-k-eta;50000" "--max-k-eta;3000;--accurate-bb")
        execute_process(COMMAND "${FLOW}" cmb --evolution-k 0.002 ${bad} WORKING_DIRECTORY "${ROOT}"
                        RESULT_VARIABLE rc OUTPUT_QUIET ERROR_QUIET)
        if(NOT rc EQUAL 2)
            message(FATAL_ERROR "Invalid dark energy or evolution grid input ${bad}, exit ${rc}")
        endif()
    endforeach()
endmacro()

macro(cli_progress)
    set(parameters cmb --matter-power 0 --power-law --k-min 0.001 --k-max 0.01
                   --k-nodes 3 --sum-mnu 0 --workers 2)
    run("\"event\":\"cmb_matter_power\"" ${parameters})
    execute_process(COMMAND "${FLOW}" ${parameters} --progress WORKING_DIRECTORY "${ROOT}"
                    RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
    if(NOT rc EQUAL 0 OR NOT out STREQUAL last_output OR
       NOT err MATCHES "Matter modes +0/3" OR NOT err MATCHES "Matter modes +3/3")
        message(FATAL_ERROR "Unexpected solver progress or changed output ${err}")
    endif()
endmacro()

macro(cli_quintessence)
    # Match the peak fit and the last of the pinned qfit samples at k=0.002.
    run("\"dark_energy_model\":\"quintessence\"" cmb --dark-energy quintessence
        --quint-theta-i 2.8 --quint-zc 3500 --quint-fde-zc 0.08
        --accuracy 2 --max-k-eta 3000 --evolution-k 0.002
        --evolution-eta "300,3000,9000,11750,12800")
    string(REGEX MATCH "^[^\n]+" summary "${last_output}")
    string(REGEX MATCHALL "\\{\"event\":\"cmb_evolution_point\",[^\n]+" rows "${last_output}")
    list(LENGTH rows count)
    list(GET rows -1 last)
    foreach(key IN ITEMS quint_target_zc quint_target_fde_zc quint_zc quint_fde_zc
                         quint_f quint_m quint_log_points quint_linear_points)
        string(JSON ${key} GET "${summary}" "${key}")
    endforeach()
    if(NOT count EQUAL 5 OR NOT quint_target_zc EQUAL 3500 OR
       NOT quint_target_fde_zc EQUAL 0.08 OR NOT quint_log_points EQUAL 3788 OR
       NOT quint_linear_points EQUAL 15125 OR
       quint_zc LESS 3499.9 OR quint_zc GREATER 3500.1 OR
       quint_fde_zc LESS 0.079999 OR quint_fde_zc GREATER 0.080001 OR
       quint_f LESS 0.13581 OR quint_f GREATER 0.13582 OR
       quint_m LESS 1.8761e-55 OR quint_m GREATER 1.8762e-55)
        message(FATAL_ERROR "Unexpected early quintessence fit ${summary}")
    endif()
    foreach(key IN ITEMS quint_phi quint_phi_dot_mpc_inv quint_delta_phi
                         quint_delta_phi_dot_mpc_inv T_source phi_source)
        string(JSON ${key} GET "${last}" "${key}")
    endforeach()
    # Test the perturbation independently of the background field. The
    # temperature and lensing windows use CAMB's actual fitted parameters.
    if(quint_phi LESS 0.0001463 OR quint_phi GREATER 0.0001465 OR
       quint_phi_dot_mpc_inv LESS 3.215e-7 OR quint_phi_dot_mpc_inv GREATER 3.217e-7 OR
       quint_delta_phi LESS 0.000619 OR quint_delta_phi GREATER 0.000620 OR
       quint_delta_phi_dot_mpc_inv EQUAL 0 OR
       T_source LESS 6.1846e-5 OR T_source GREATER 6.1848e-5 OR
       phi_source LESS 0.00067134 OR phi_source GREATER 0.00067136)
        message(FATAL_ERROR "Unexpected early quintessence evolution ${last}")
    endif()
    foreach(bad IN ITEMS "--quint-f;0" "--quint-m;-1" "--quint-n;0.5"
                         "--quint-theta-i;3.15" "--quint-lambda;1.1"
                         "--quint-zc;3500" "--quint-fde-zc;0.08"
                         "--quint-astart;1" "--quint-min-steps;0" "--quint-npoints;2"
                         "--quint-tol;0" "--w0;-1" "--cs2-lam;1"
                         "--dark-energy;fluid;--quint-n;3")
        execute_process(COMMAND "${FLOW}" cmb --history-only --dark-energy quintessence ${bad}
                        WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE rc OUTPUT_QUIET ERROR_QUIET)
        if(NOT rc EQUAL 2)
            message(FATAL_ERROR "Invalid quintessence input ${bad}, exit ${rc}")
        endif()
    endforeach()
endmacro()

macro(cli_evolution_samples)
    # Pinned linear reference, k=0.12 Mpc^-1. Include one time away from
    # a history node using its exact 36-digit binary128 representation, and a duplicate after it.
    set(extra 300.125678901234567890123456789120023)
    run("\"sampling\":\"conformal_time\"" cmb --evolution-k 0.12 --accuracy 2
        --evolution-eta "281.01023303634,270.487634538037,${extra},281.01023303634")
    string(REGEX MATCHALL "\\{\"event\":\"cmb_evolution_point\",[^\n]+" rows "${last_output}")
    list(LENGTH rows count)
    list(GET rows 0 peak)
    list(GET rows 1 earlier)
    list(GET rows 2 between)
    list(GET rows 3 repeated)
    string(FIND "${between}" "\"eta_mpc\":${extra}," exact_time)
    string(JSON tt GET "${peak}" T_source)
    string(JSON ee GET "${earlier}" E_source)
    string(JSON total GET "${earlier}" transfers total)
    if(NOT count EQUAL 4 OR NOT repeated STREQUAL peak OR exact_time LESS 0 OR
       tt LESS -0.006669 OR tt GREATER -0.006668 OR
       ee LESS 5.505e-10 OR ee GREATER 5.507e-10 OR
       total LESS 24.658 OR total GREATER 24.661)
        message(FATAL_ERROR "Unexpected evolution at selected times\n${last_output}")
    endif()
    # The first requested redshift is today, followed by recombination.
    run("\"sampling\":\"redshift\"" cmb --evolution-k 0.12 --accuracy 2
        --evolution-z 0,1086.973907441885,2,1086.973907441885)
    string(REGEX MATCHALL "\\{\"event\":\"cmb_evolution_point\",[^\n]+" rows "${last_output}")
    list(GET rows 0 today)
    list(GET rows 1 peak)
    list(GET rows 2 late)
    list(GET rows 3 repeated)
    string(JSON a_today GET "${today}" a)
    string(JSON eta GET "${peak}" eta_mpc)
    string(JSON a GET "${late}" a)
    string(JSON z GET "${late}" requested_z)
    if(NOT repeated STREQUAL peak OR NOT a_today EQUAL 1 OR NOT z EQUAL 2 OR
       eta LESS 281.009 OR eta GREATER 281.012 OR
       a LESS 0.333333 OR a GREATER 0.333334)
        message(FATAL_ERROR "Unexpected redshift evolution\n${last_output}")
    endif()
endmacro()

macro(cli_evolution)
    run("\"event\":\"cmb_evolution_point\"" cmb --evolution-k 0.12 --accuracy 2 --points)
    string(REGEX MATCH "^[^\n]+" summary "${last_output}")
    string(JSON count GET "${summary}" count)
    string(JSON normalization GET "${summary}" transfer_normalization)
    string(JSON columns LENGTH "${summary}" transfers)
    if(NOT count EQUAL 4001 OR NOT columns EQUAL 13 OR NOT normalization STREQUAL raw)
        message(FATAL_ERROR "Wrong time-evolution metadata")
    endif()
    # k=0.12, standard history index 870, CAMB 1.6.6 linear reference.
    string(REGEX MATCH "\\{\"event\":\"cmb_evolution_point\",[^\n]*\"eta_mpc\":281\\.01023[^\n]+" sample "${last_output}")
    string(JSON temperature GET "${sample}" T_source)
    string(JSON polarization GET "${sample}" E_source)
    string(JSON total GET "${sample}" transfers total)
    if(temperature LESS -0.006669 OR temperature GREATER -0.006668 OR
       polarization LESS 9.018e-10 OR polarization GREATER 9.020e-10 OR
       total LESS 25.581 OR total GREATER 25.584)
        message(FATAL_ERROR "Unexpected time evolution at recombination")
    endif()
    run("\"full_radiation\":1" cmb --evolution-k 0.01 --scalar-initial cdm
        --no-late-rad-truncation --sum-mnu 0)
    foreach(bad IN ITEMS "--evolution-k;0" "--evolution-k;-0.1" "--evolution-k;0.1;--history-only"
        "--evolution-k;0.1;--evolution-k;0.2" "--evolution-k;0.1;--power-law"
        "--evolution-k;0.1;--matter-power;0" "--evolution-k;0.1;--lmax;8"
        "--evolution-eta;1,2" "--evolution-z;0" "--evolution-k;0.1;--evolution-eta;0"
        "--evolution-k;0.1;--evolution-z;-0.1" "--evolution-k;0.1;--evolution-eta;1,nan"
        "--evolution-k;0.1;--evolution-z;2,,1" "--evolution-k;0.1;--evolution-z;1,"
        "--evolution-k;0.1;--evolution-eta;1;--evolution-z;0"
        "--evolution-k;0.1;--evolution-eta;1;--evolution-eta;2")
        execute_process(COMMAND "${FLOW}" cmb ${bad} WORKING_DIRECTORY "${ROOT}"
            RESULT_VARIABLE rc OUTPUT_QUIET ERROR_QUIET)
        if(NOT rc EQUAL 2)
            message(FATAL_ERROR "Invalid time-evolution setting accepted ${bad}")
        endif()
    endforeach()
endmacro()

macro(cli_recfast)
    run("\"recfast\":" cmb --history-only --recfast-h-switch 0
        --recfast-he-switch 0 --recfast-fudge 1.18)
    string(JSON hydrogen GET "${last_output}" recfast h_switch)
    string(JSON helium GET "${last_output}" recfast he_switch)
    string(JSON z_star GET "${last_output}" z_star)
    if(NOT hydrogen EQUAL 0 OR NOT helium EQUAL 0 OR
       z_star LESS 1090.45 OR z_star GREATER 1090.52)
        message(FATAL_ERROR "Unexpected RECFAST hydrogen-only correction case")
    endif()
    run("\"recfast\":" cmb --history-only --recfast-h-switch 1 --recfast-he-switch 6
        --recfast-fudge 1.17 --recfast-fudge-he 0.9 --recfast-agauss1 -0.07
        --recfast-zgauss1 7.3 --recfast-wgauss1 0.19
        --recfast-agauss2 0.04 --recfast-zgauss2 6.8 --recfast-wgauss2 0.25)
    string(JSON z_star GET "${last_output}" z_star)
    string(JSON width GET "${last_output}" recfast wgauss2)
    if(NOT width EQUAL 0.25 OR z_star LESS 1090.12 OR z_star GREATER 1090.19)
        message(FATAL_ERROR "Unexpected RECFAST Gaussian response")
    endif()
    foreach(bad IN ITEMS "--recfast-h-switch;2" "--recfast-he-switch;7"
        "--recfast-he-switch;-1" "--recfast-fudge;0.01"
        "--recfast-fudge-he;0" "--recfast-wgauss1;0" "--recfast-wgauss2;-1")
        execute_process(COMMAND "${FLOW}" cmb --history-only ${bad} WORKING_DIRECTORY "${ROOT}"
            RESULT_VARIABLE rc OUTPUT_QUIET ERROR_QUIET)
        if(NOT rc EQUAL 2)
            message(FATAL_ERROR "Invalid RECFAST setting accepted ${bad}")
        endif()
    endforeach()
endmacro()

macro(cli_recombination_epochs)
    foreach(tau IN ITEMS 0 0.054)
        run("\"event\":\"cmb_history\"" cmb --history-only --sum-mnu 0 --tau "${tau}")
        string(JSON z_star GET "${last_output}" z_star)
        string(JSON z_drag GET "${last_output}" z_drag)
        string(JSON r_star GET "${last_output}" r_star_mpc)
        string(JSON r_drag GET "${last_output}" r_drag_mpc)
        string(JSON k_d GET "${last_output}" k_d_mpc_inv)
        string(JSON theta_star GET "${last_output}" theta_star_rad)
        string(JSON cosmomc_theta GET "${last_output}" cosmomc_theta_rad)
        string(JSON theta_d GET "${last_output}" theta_d_rad)
        string(JSON z_eq GET "${last_output}" z_eq)
        string(JSON k_eq GET "${last_output}" k_eq_mpc_inv)
        string(JSON theta_eq GET "${last_output}" theta_eq_rad)
        string(JSON theta_rs_eq GET "${last_output}" theta_rs_eq_rad)
        # CAMB gives (1089.8610, 1059.9857, 144.41749, 147.06761).
        if(z_star LESS 1089.83 OR z_star GREATER 1089.90 OR
           z_drag LESS 1059.96 OR z_drag GREATER 1060.02 OR
           r_star LESS 144.414 OR r_star GREATER 144.421 OR
           r_drag LESS 147.064 OR r_drag GREATER 147.071)
            message(FATAL_ERROR "Unexpected recombination or baryon drag epoch: ${last_output}")
        endif()
        # CAMB gives k_D=0.14092433, theta_star=0.010396275, theta_D=0.0016048034.
        if(k_d LESS 0.14090 OR k_d GREATER 0.14095 OR
           theta_star LESS 0.010395 OR theta_star GREATER 0.010398 OR
           theta_d LESS 0.0016045 OR theta_d GREATER 0.0016051 OR
           cosmomc_theta LESS 0.01039444 OR cosmomc_theta GREATER 0.01039447)
            message(FATAL_ERROR "Unexpected acoustic or diffusion scales: ${last_output}")
        endif()
        # CAMB gives z_eq=3402.683516, k_eq=0.010385415,
        # theta_eq=0.008120885 and theta_rs_eq=0.004487106 radians.
        if(z_eq LESS 3402.682 OR z_eq GREATER 3402.685 OR
           k_eq LESS 0.01038540 OR k_eq GREATER 0.01038543 OR
           theta_eq LESS 0.0081207 OR theta_eq GREATER 0.0081211 OR
           theta_rs_eq LESS 0.0044869 OR theta_rs_eq GREATER 0.0044873)
            message(FATAL_ERROR "Unexpected matter–radiation equality scales: ${last_output}")
        endif()
        if(tau EQUAL 0)
            set(reference_z_drag "${z_drag}")
        elseif(NOT z_drag EQUAL reference_z_drag)
            message(FATAL_ERROR "Late reionization changed the baryon drag epoch")
        endif()
    endforeach()
    run("\"event\":\"cmb_history\"" cmb --history-only --sum-mnu 0
        --cosmomc-theta 0.010394452785444111)
    string(JSON hubble GET "${last_output}" hubble_km_s_mpc)
    string(JSON theta GET "${last_output}" cosmomc_theta_rad)
    # CAMB gives this acoustic angle for H0=67.4 km/s/Mpc.
    if(hubble LESS 67.3999 OR hubble GREATER 67.4001 OR
       theta LESS 0.01039445278 OR theta GREATER 0.01039445280)
        message(FATAL_ERROR "CosmoMC theta inversion did not recover H0: ${last_output}")
    endif()
    # CAMB 1.6.6 derives this theta-star at H0=67.4 km/s/Mpc.
    run("\"event\":\"cmb_history\"" cmb --history-only --sum-mnu 0
        --theta-star 0.010396274614633754)
    string(JSON hubble GET "${last_output}" hubble_km_s_mpc)
    string(JSON theta GET "${last_output}" theta_star_rad)
    # Independent inversion of the pinned photon sound horizon.
    if(hubble LESS 67.39997 OR hubble GREATER 67.40003 OR
       theta LESS 0.01039627461 OR theta GREATER 0.01039627462)
        message(FATAL_ERROR "Theta-star inversion did not recover H0: ${last_output}")
    endif()
endmacro()

macro(cli_saha_equilibrium)
    run("\"event\":\"saha_equilibrium\"" saha-equilibrium
        --n-h 1e9 --helium-y 0.245 --temperature 6800)
endmacro()

macro(cli_reionization_tanh_width)
    run("\"reionization_model\":\"tanh\"" cmb --history-only --sum-mnu 0
        --tau 0.054 --reionization-width 2.5)
    string(JSON midpoint GET "${last_output}" reionization_midpoint_z)
    string(JSON tau GET "${last_output}" reionization_tau)
    # CAMB 1.6.6 gives z_re=7.6117846 with deltazrei=2.5.
    if(midpoint LESS 7.609 OR midpoint GREATER 7.621 OR tau LESS 0.05399999 OR tau GREATER 0.05400001)
        message(FATAL_ERROR "Unexpected broad tanh reionization history: ${last_output}")
    endif()
    run("\"event\":\"cmb_history_point\"" cmb --history-only --sum-mnu 0
        --reionization-z 8 --reionization-width 2 --points)
    string(REGEX MATCH "\\{\"event\":\"cmb_history_point\",\"a\":0\\.04168118[0-9]*,[^}]+}" row "${last_output}")
    string(JSON xe GET "${row}" xe)
    # At z=22.99164146, pinned CAMB gives xe=0.00021586.
    if(xe LESS 0.0002153 OR xe GREATER 0.0002164)
        message(FATAL_ERROR "Tanh handoff electron fraction differs from CAMB: ${xe}")
    endif()
    run("\"event\":\"cmb_history_point\"" cmb --history-only --sum-mnu 0
        --reionization-z 43 --reionization-width 3 --points)
    string(REGEX MATCH "\\{\"event\":\"cmb_history_point\",\"a\":0\\.0163934426229508[0-9]*,[^}]+}" row "${last_output}")
    string(JSON xe GET "${row}" xe)
    # Pinned CAMB starts at z=67 and gives xe=0.00025512 at z=60.
    if(xe LESS 0.0002546 OR xe GREATER 0.0002557)
        message(FATAL_ERROR "Tanh transition above the late grid differs from CAMB: ${xe}")
    endif()
endmacro()

macro(cli_recombination)
    run("\"event\":\"recombination\"" recombination --hubble 67.4 --omega-b 0.0224
        --omega-c 0.12 --temperature 2.7255 --neff 3.046 --sum-mnu 0.06
        --helium-y 0.245 --nodes 1001)
endmacro()

macro(cli_saha_zero_density)
    execute_process(COMMAND "${FLOW}" saha-equilibrium
        --n-h 0 --helium-y 0.245 --temperature 6800
        WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE saha_bad)
    if(NOT saha_bad EQUAL 2)
        message(FATAL_ERROR "Saha equilibrium accepted zero hydrogen density")
    endif()
endmacro()

macro(cli_cmb_primordial_table)
    set(args cmb --k-min 0.001 --k-max 0.002 --k-nodes 5 --lmax 4 --lens-lmax 10 --points)
    run("\"primordial_model\":\"power-law\"" ${args})
    set(default_output "${last_output}")
    run("\"primordial_model\":\"power-law\"" ${args} --power-law)
    if(NOT default_output STREQUAL last_output)
        message(FATAL_ERROR "Implicit and explicit analytic primordial power differ")
    endif()
    set(table "${ROOT}/input powers.txt")
    file(WRITE "${table}" "# k in Mpc^-1, scalar tensor gr_scalar gr_tensor\n"
        "0.0009 1e-9 0 2e-9 0\n0.0015 1e-9 0 2e-9 0\n0.0021 1e-9 0 2e-9 0 # end\n")
    run("\"primordial_model\":\"table\"" ${args} --primordial-table "${table}" --alens 0)
    foreach(solution IN ITEMS lqc gr)
        string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"${solution}\",\"ell\":2,[^}]+}" row "${last_output}")
        string(JSON tt_${solution} GET "${row}" tt)
    endforeach()
    if(NOT tt_gr GREATER tt_lqc OR NOT tt_lqc GREATER 0)
        message(FATAL_ERROR "Primordial table did not produce two distinct spectra")
    endif()
    file(WRITE "${table}" "0.0009 2e-9\n0.0015 2e-9\n0.0021 2e-9")
    run("\"primordial_model\":\"table\"" ${args} --primordial-table "${table}" --alens 0)
    string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"lqc\",\"ell\":2,[^}]+}" row "${last_output}")
    string(JSON single GET "${row}" tt)
    if(NOT single EQUAL tt_gr)
        message(FATAL_ERROR "Two- and five-column primordial table projections disagree")
    endif()
endmacro()

macro(cli_cmb_invalid_table)
    set(table "${ROOT}/bad-input.txt")
    set(args cmb --primordial-table "${table}")
    foreach(contents IN ITEMS "1 2\n1 2" "1 nan\n2 1" "1 -1\n2 1" "1 2 3\n2 3" "1 2 3 4\n2 3 4 5" "1 2 3\n2 3 4 extra")
        file(WRITE "${table}" "${contents}")
        execute_process(COMMAND "${FLOW}" ${args} RESULT_VARIABLE rc ERROR_VARIABLE err)
        if(NOT rc EQUAL 1 OR NOT err MATCHES "Invalid primordial power table")
            message(FATAL_ERROR "Invalid primordial power table accepted or misdiagnosed: ${contents} (${rc}, ${err})")
        endif()
    endforeach()
    foreach(bad IN ITEMS "--power-law" "--primordial-as;1e-9" "--planck-lensing;--lmax;2499")
        execute_process(COMMAND "${FLOW}" ${args} ${bad} RESULT_VARIABLE rc)
        if(NOT rc EQUAL 2)
            message(FATAL_ERROR "Conflicting or incomplete projection accepted: ${bad}")
        endif()
    endforeach()
endmacro()

macro(cli_planck_layout)
    # Marginal lensing needs PP only. Low EE/BB retain their short blocks
    # even when the high-ell product asks for TT through ell 2508.
    run("\"event\":\"planck_layout\"" cmb --planck-layout --planck-low tt-eebb
        --planck-lensing marginal --planck-plik tt)
    set(names phi_phi tt ee bb)
    set(ends 2500 2508 29 29)
    set(offset 0)
    set(index 0)
    foreach(name end IN ZIP_LISTS names ends)
        string(JSON field GET "${last_output}" spectra ${index} field)
        string(JSON at GET "${last_output}" spectra ${index} offset)
        string(JSON maximum GET "${last_output}" spectra ${index} lmax)
        if(NOT field STREQUAL name OR NOT at EQUAL offset OR NOT maximum EQUAL end)
            message(FATAL_ERROR "Unexpected ${name} vector block in ${last_output}")
        endif()
        math(EXPR offset "${offset}+${end}+1")
        math(EXPR index "${index}+1")
    endforeach()
    string(JSON extra GET "${last_output}" nuisance_offset)
    string(JSON calibration GET "${last_output}" nuisance 19)
    string(JSON size GET "${last_output}" vector_size)
    math(EXPR expected "${offset}+20")
    if(NOT extra EQUAL offset OR NOT calibration STREQUAL "A_planck" OR NOT size EQUAL expected)
        message(FATAL_ERROR "Bad TT nuisance layout in ${last_output}")
    endif()
    foreach(args IN ITEMS "--planck-layout" "--score-vector;missing"
        "--planck-layout;--planck-pr3;--points" "--score-vector;missing;--planck-low;--a-planck;1"
        "--planck-layout;--score-vector;missing;--planck-low"
        "--score-vector;missing;--planck-plik;--nuisance;missing")
        execute_process(COMMAND "${FLOW}" cmb ${args} RESULT_VARIABLE rc OUTPUT_QUIET ERROR_QUIET)
        if(NOT rc EQUAL 2)
            message(FATAL_ERROR "Invalid Planck CLI combination returned ${rc} for ${args}")
        endif()
    endforeach()
endmacro()

# Compare every baseline product with its own release vector. The two
# lensing FITS files contain fiducial spectra without the calibration.
function(check_planck_vector family mode path lower upper)
    run("\"log_likelihood\"" cmb --planck-data "${PLANCK_DATA}" "--planck-${family}" "${mode}"
        --score-vector "${PLANCK_DATA}/baseline/plc_3.0/${path}")
    string(JSON value GET "${last_output}" log_likelihood total)
    if(value STREQUAL "" OR value LESS lower OR value GREATER upper)
        message(FATAL_ERROR "${family} ${mode} release check failed at ${value}")
    endif()
endfunction()

macro(cli_planck_vector)
    set(simall "low_l/simall/simall_100x143_offlike5")
    set(lensing "lensing/smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8")
    check_planck_vector(low tt "low_l/commander/commander_dx12_v3_2_29.clik/clik/check_param"
        -11.625743 -11.625736)
    check_planck_vector(low ee "${simall}_EE_Aplanck_B.clik/clik/check_param"
        -197.989794 -197.989791)
    check_planck_vector(low bb "${simall}_BB_Aplanck_B.clik/clik/check_param"
        -194.961316 -194.961313)
    check_planck_vector(low eebb "${simall}_EEBB_Aplanck_B.clik/clik/check_param"
        -392.951108 -392.951106)
    check_planck_vector(plik tt "hi_l/plik/plik_rd12_HM_v22_TT.clik/clik/check_param"
        -380.341057 -380.340996)
    check_planck_vector(plik ttteee "hi_l/plik/plik_rd12_HM_v22b_TTTEEE.clik/clik/check_param"
        -1172.465424 -1172.465404)
    check_planck_vector(plik lite-tt "hi_l/plik_lite/plik_lite_v22_TT.clik/clik/check_param"
        -103.598969 -103.598966)
    check_planck_vector(plik lite-ttteee "hi_l/plik_lite/plik_lite_v22_TTTEEE.clik/clik/check_param"
        -292.286313 -292.286310)
    check_planck_vector(lensing full "${lensing}.clik_lensing/clik_lensing/cl_fid"
        -4.4210242726 -4.4210242724)
    check_planck_vector(lensing marginal "${lensing}_CMBmarged.clik_lensing/clik_lensing/cl_fid"
        -4.6045706305 -4.6045706304)

    set(input "${ROOT}/simall-vector.txt")
    set(calibration 1.00000000000000000000000000000009996)
    string(REPEAT "0 " 30 ee)
    file(WRITE "${input}" "${ee}\n${calibration}\n")
    set(score cmb --planck-data "${PLANCK_DATA}" --planck-low ee --score-vector "${input}")
    run("\"A_planck\":${calibration}" ${score})
    foreach(bad IN ITEMS "${ee}" "${ee}1 2" "${ee}nan" "${ee}-1" "${ee}1x" "${ee}1 trailing")
        file(WRITE "${input}" "${bad}")
        execute_process(COMMAND "${FLOW}" ${score} RESULT_VARIABLE rc OUTPUT_QUIET ERROR_QUIET)
        if(NOT rc EQUAL 1)
            message(FATAL_ERROR "Invalid SimAll vector returned ${rc}")
        endif()
    endforeach()
endmacro()

macro(cli_cmb_power_law_planck_low)
    run("\"likelihood_scope\":\"planck-pr3-low-tt-ee\"" cmb --c-scalar
        --power-law --planck-low --planck-data "${PLANCK_DATA}" --a-planck 1.02
        --primordial-as 2.1e-9 --k-min 0.00008 --k-max 0.08 --k-nodes 65
        --lmax 29 --lens-lmax 80 --points)
    string(REGEX MATCH "\\{\"likelihood_scope\":[^\n]*" likelihood "${last_output}")
    foreach(component IN ITEMS commander simall)
        string(JSON type TYPE "${likelihood}" log_likelihood gr components ${component})
        if(NOT type STREQUAL "NUMBER")
            message(FATAL_ERROR "Expected a finite ${component} likelihood: ${likelihood}")
        endif()
    endforeach()
    string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":2,[^}]+}" quadrupole "${last_output}")
    string(JSON tt GET "${quadrupole}" tt)
    string(JSON ee GET "${quadrupole}" ee)
    string(JSON te GET "${quadrupole}" te)
    string(JSON phi GET "${quadrupole}" phi_phi)
    # CAMB 1.6.6 raw lensed quadrupole: 1070.709, .0324103, 2.753476,
    # and phi-phi 8.775646e-9. Use 3% bounds for this short projection band.
    if(tt LESS 1038.58 OR tt GREATER 1102.84 OR
       ee LESS 0.0314379 OR ee GREATER 0.0333826 OR
       te LESS 2.67087 OR te GREATER 2.83608 OR
       phi LESS 8.51238e-9 OR phi GREATER 9.03891e-9)
        message(FATAL_ERROR "CMB quadrupole differs from CAMB 1.6.6: ${quadrupole}")
    endif()
    set(points "${ROOT}/points.jsonl")
    file(WRITE "${points}" "${last_output}")
    set(score_args cmb --score-spectra "${points}" --planck-data "${PLANCK_DATA}" --a-planck 1.02)
    run("planck-pr3-low-tt-ee" ${score_args} --planck-low)
    # Keep every decimal digit and check both solutions, including totals.
    string(STRIP "${last_output}" replay)
    if(NOT replay STREQUAL likelihood)
        message(FATAL_ERROR "Planck replay changed the direct result\n${likelihood}\n${replay}")
    endif()
    foreach(selection IN ITEMS tt ee bb eebb tt-bb tt-eebb)
        run("planck-pr3-low-${selection}" ${score_args} --planck-low ${selection})
        string(JSON components LENGTH "${last_output}" log_likelihood gr components)
        if((selection MATCHES "^tt-" AND NOT components EQUAL 2) OR
           (NOT selection MATCHES "^tt-" AND NOT components EQUAL 1))
            message(FATAL_ERROR "Wrong products selected for ${selection}")
        endif()
    endforeach()
    foreach(bad IN ITEMS "--power-law" "--planck-low;bb" "--planck-low;invalid")
        execute_process(COMMAND "${FLOW}" ${score_args} --planck-low ${bad} RESULT_VARIABLE rc)
        if(NOT rc EQUAL 2)
            message(FATAL_ERROR "Replayed spectra accepted incompatible flags ${bad}")
        endif()
    endforeach()
    file(APPEND "${points}" "\n${quadrupole}\n")
    execute_process(COMMAND "${FLOW}" ${score_args} --planck-low RESULT_VARIABLE rc)
    if(NOT rc EQUAL 1)
        message(FATAL_ERROR "Replayed spectra accepted a repeated quadrupole")
    endif()
endmacro()

macro(cli_ratio_grid_valid)
    write_ratio_grid()
    run("\"lensing_model\":\"external-ratio\"" cmb --nonlinear-ratio ratio-grid.txt
        --k-min 0.001 --k-max 0.002 --k-nodes 5 --lmax 4 --lens-lmax 10)
endmacro()

macro(cli_tensor_consistency)
    set(tensor_consistency_args cmb --c-scalar --power-law --tensors --alens 0
        --k-min 0.001 --k-max 0.002 --k-nodes 5 --lmax 4 --lens-lmax 10
        --points --primordial-r 0.125 --primordial-ns 1.015625)
    run("\"primordial_model\":\"power-law\"" ${tensor_consistency_args})
    set(consistency_spectra "${last_output}")
    # CAMB gives exactly representable defaults at this r and ns.
    run("\"primordial_model\":\"power-law\"" ${tensor_consistency_args}
        --primordial-nt -0.01513671875 --primordial-ntrun 0.00048828125)
    if(NOT last_output STREQUAL consistency_spectra)
        message(FATAL_ERROR "Tensor inflationary consistency defaults differ from CAMB")
    endif()
endmacro()

macro(cli_ratio_grid_lensing)
    write_ratio_grid()
    set(power_args cmb --c-scalar --power-law --k-min 0.001 --k-max 0.002
        --k-nodes 5 --lmax 4 --lens-lmax 10 --points --tensors
        --primordial-at 2.1e-11)
    run("\"primordial_model\":\"power-law\"" ${power_args})
    string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":3,[^}]+}" linear_row "${last_output}")
    string(JSON linear_phi GET "${linear_row}" phi_phi)
    run("\"lensing_model\":\"external-ratio\"" ${power_args} --nonlinear-ratio ratio-grid.txt)
    string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":3,[^}]+}" external_row "${last_output}")
    string(JSON external_phi GET "${external_row}" phi_phi)
    if(NOT external_phi GREATER linear_phi)
        message(FATAL_ERROR "Standalone power-law projection did not apply the grid")
    endif()
endmacro()

function(check_cmb_channel ell channel minimum maximum)
    string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":${ell},[^}]+}"
           point "${last_output}")
    string(JSON power GET "${point}" "${channel}")
    if(power LESS minimum OR power GREATER maximum)
        message(FATAL_ERROR "Unexpected ${channel} at ell=${ell} in ${point}")
    endif()
endfunction()

macro(cli_cmb_ini)
    set(reference "${CMAKE_CURRENT_LIST_DIR}/../tests/reference/camb166.ini")
    run("\"event\":\"cmb_history\"" cmb --ini "${reference}" --history-only)
    string(JSON density GET "${last_output}" omega_nu_massive_today)
    string(JSON hierarchy GET "${last_output}" nu_hierarchy)
    if(NOT hierarchy STREQUAL "explicit" OR NOT density EQUAL 0.00064486657)
        message(FATAL_ERROR "Physical neutrino input changed in ${last_output}")
    endif()
    foreach(bad IN ITEMS "get_vector_cls = T" "version_check = 0.0" "scalar_amp(2) = 2.e-9"
                         "nu_mass_fractions = 0.7" "l_accuracy_boost = -1" "l_sample_boost = 0"
                         "RECFAST_Hswitch = maybe" "hubble = 67.4km" "use_physical = F"
                         "get_transfer = T" "do_primordial_bispectrum = T" "omnuuh2 = 0.001")
        file(WRITE "${ROOT}/bad-input.ini" "DEFAULT(${reference})\n${bad}\n")
        execute_process(COMMAND "${FLOW}" cmb --ini bad-input.ini --history-only
                        WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE rc OUTPUT_QUIET ERROR_VARIABLE err)
        if(NOT rc EQUAL 2 OR NOT err MATCHES "bad-input.ini")
            message(FATAL_ERROR "Unexpected handling of ${bad}, exit ${rc} ${err}")
        endif()
    endforeach()
endmacro()

macro(cli_cmb_ini_matter)
    # Pinned CAMB 1.6.6, transfer-only. Column 8 excludes the massive species.
    # The same field must enter the raw power, regular spectrum and sigma8.
    set(profile "${ROOT}/matter-small.ini")
    set(reference "${CMAKE_CURRENT_LIST_DIR}/../tests/reference/camb166.ini")
    file(WRITE "${profile}" "DEFAULT(${reference})\n"
        "get_scalar_cls=F\ndo_lensing=F\ndo_nonlinear=0\nget_transfer=T\n"
        "accuracy_boost=1\nl_accuracy_boost=1\nl_sample_boost=1\n"
        "transfer_high_precision=T\ntransfer_kmax=1\ntransfer_k_per_logint=2\n"
        "transfer_num_redshifts=2\ntransfer_redshift(1)=2\ntransfer_redshift(2)=0\n"
        "transfer_interp_matterpower=T\ntransfer_power_var=8\n")
    run("\"event\":\"cmb_transfer_grid\"" cmb --ini "${profile}" --workers 2)
    string(REGEX MATCH "^[^\n]+" grid "${last_output}")
    foreach(key IN ITEMS k_nodes redshifts interpolated_nodes)
        string(JSON ${key} GET "${grid}" "${key}")
    endforeach()
    if(NOT k_nodes EQUAL 23 OR NOT redshifts EQUAL 2 OR NOT interpolated_nodes EQUAL 463)
        message(FATAL_ERROR "Unexpected transfer grid ${grid}")
    endif()
    foreach(kind IN ITEMS power sigma interpolated)
        string(REGEX MATCHALL "\\{\"event\":\"cmb_matter_${kind}\",[^\n]+" ${kind} "${last_output}")
        list(LENGTH ${kind} ${kind}_count)
    endforeach()
    if(NOT power_count EQUAL 46 OR NOT sigma_count EQUAL 2 OR NOT interpolated_count EQUAL 926)
        message(FATAL_ERROR "Incomplete matter output for ${grid}")
    endif()
    list(GET power -1 raw)
    string(JSON cb GET "${raw}" gr_cb_mpc3)
    string(JSON selected GET "${raw}" gr_field_mpc3)
    string(JSON field GET "${raw}" transfer_power_var)
    if(NOT field EQUAL 8 OR NOT cb EQUAL selected)
        message(FATAL_ERROR "Incorrect power variable ${raw}")
    endif()
    list(GET sigma 0 early)
    list(GET sigma 1 late)
    string(JSON early_z GET "${early}" z)
    string(JSON late_z GET "${late}" z)
    string(JSON early_sigma GET "${early}" gr_sigma)
    string(JSON late_sigma GET "${late}" gr_sigma)
    string(JSON late_growth GET "${late}" gr_fsigma)
    if(NOT early_z EQUAL 2 OR NOT late_z EQUAL 0 OR
       early_sigma LESS 0.342075 OR early_sigma GREATER 0.342079 OR
       late_sigma LESS 0.817933 OR late_sigma GREATER 0.817942 OR
       late_growth LESS 0.429904 OR late_growth GREATER 0.429909)
        message(FATAL_ERROR "CAMB field variance mismatch ${early} ${late}")
    endif()
    # CAMB GetMatterPower, converted from (Mpc/h)^3 to Mpc^3.
    list(GET interpolated 240 first_peak)
    list(GET interpolated -1 last_mode)
    string(JSON peak GET "${first_peak}" gr_mpc3)
    string(JSON tail GET "${last_mode}" gr_mpc3)
    if(peak LESS 13359.8 OR peak GREATER 13360.1 OR tail LESS 207.707 OR tail GREATER 207.712)
        message(FATAL_ERROR "CAMB interpolation mismatch ${first_peak} ${last_mode}")
    endif()
endmacro()

macro(cli_cmb_ini_unlensed)
    # With no lensing the input and reported multipole limits can coincide.
    set(profile "${ROOT}/unlensed-small.ini")
    set(reference "${CMAKE_CURRENT_LIST_DIR}/../tests/reference/camb166.ini")
    file(WRITE "${profile}" "DEFAULT(${reference})\n"
        "do_nonlinear=0\ndo_lensing=F\nl_max_scalar=30\nk_eta_max_scalar=800\n"
        "accuracy_boost=1\nl_accuracy_boost=1\nl_sample_boost=1\n")
    run("\"event\":\"cmb_c_scalar\"" cmb --ini "${profile}" --workers 2 --points)
    string(REGEX MATCH "^[^\n]+" summary "${last_output}")
    foreach(key IN ITEMS lmax lens_lmax alens rows)
        string(JSON ${key} GET "${summary}" "${key}")
    endforeach()
    if(NOT lmax EQUAL 30 OR NOT lens_lmax EQUAL lmax OR NOT alens EQUAL 0 OR NOT rows EQUAL 58)
        message(FATAL_ERROR "Unexpected unlensed band in ${summary}")
    endif()
    check_cmb_channel(30 bb 0 0)
endmacro()

macro(cli_scalar_curved_grid)
    # The open unit-boost profile has a sampled lensing endpoint of 183,
    # even though its source limit and remapping margin permit 200.
    set(profile "${CMAKE_CURRENT_LIST_DIR}/../tests/reference/camb166_scalar_open.ini")
    run("\"event\":\"cmb_c_scalar\"" cmb --ini "${profile}" --workers 2 --points --lens-cross)
    string(REGEX MATCH "^[^\n]+" summary "${last_output}")
    foreach(key IN ITEMS omk lens_lmax lmax k_nodes source_k_nodes source_time_nodes ell_nodes rows)
        string(JSON ${key} GET "${summary}" "${key}")
    endforeach()
    if(NOT omk EQUAL 0.05 OR NOT lens_lmax EQUAL 300 OR NOT lmax EQUAL 183 OR
       NOT k_nodes EQUAL 707 OR NOT source_k_nodes EQUAL 101 OR NOT source_time_nodes EQUAL 557 OR
       NOT ell_nodes EQUAL 43 OR NOT rows EQUAL 364)
        message(FATAL_ERROR "Unexpected open scalar sampling in ${summary}")
    endif()
    # Raw C_ell converted from the CAMB 1.6.6 scaled arrays.
    check_cmb_channel(2 tt 1024.35 1024.39)
    check_cmb_channel(35 ee 1.43795e-4 1.43801e-4)
    check_cmb_channel(100 bb 1.88912e-6 1.88922e-6)
    check_cmb_channel(183 te -0.0076797 -0.0076793)
    check_cmb_channel(183 phi_phi 2.69922e-16 2.69932e-16)
    string(REGEX MATCH "\\{\"event\":\"cmb_lens_cross\",\"ell\":2,[^}]+}" cross "${last_output}")
    string(JSON phi_t GET "${cross}" gr_phi_t)
    string(JSON phi_e GET "${cross}" gr_phi_e)
    if(phi_t LESS 0.00140489 OR phi_t GREATER 0.00140495 OR
       phi_e LESS -4.25260e-6 OR phi_e GREATER -4.25244e-6)
        message(FATAL_ERROR "Unexpected open lensing cross spectra in ${cross}")
    endif()
endmacro()

macro(cli_tensor_curved_grid)
    # Omega_K = -0.01 samples a subset of closed harmonics. Its source
    # logarithmic interval ends beyond the last angular integration mode.
    set(profile "${CMAKE_CURRENT_LIST_DIR}/../tests/reference/camb166_tensor_slightclosed.ini")
    run("\"event\":\"cmb_tensors\"" cmb --ini "${profile}" --workers 2 --points)
    string(REGEX MATCH "^[^\n]+" summary "${last_output}")
    foreach(key IN ITEMS omk k_nodes source_k_nodes source_time_nodes ell_nodes)
        string(JSON ${key} GET "${summary}" "${key}")
    endforeach()
    if(NOT omk EQUAL -0.01 OR NOT k_nodes EQUAL 335 OR NOT source_k_nodes EQUAL 88 OR
       NOT source_time_nodes EQUAL 2224 OR NOT ell_nodes EQUAL 37)
        message(FATAL_ERROR "Unexpected closed harmonics in ${summary}")
    endif()
    check_cmb_channel(2 tt 25.905 25.908)
    check_cmb_channel(10 ee 8.30170e-6 8.30185e-6)
    check_cmb_channel(75 bb 3.52839e-6 3.52844e-6)
    check_cmb_channel(92 te -9.98055e-5 -9.98031e-5)
endmacro()

macro(cli_tensor_heavy_grid)
    # Pinned 1.2 eV profile. The massive tensor stress uses resolved
    # momentum bins here, unlike the light-neutrino reference.
    set(profile "${CMAKE_CURRENT_LIST_DIR}/../tests/reference/camb166_tensor-heavy.ini")
    run("\"event\":\"cmb_tensors\"" cmb --ini "${profile}" --workers 2 --points)
    check_cmb_channel(30 tt 0.127240 0.127242)
    check_cmb_channel(12 ee 8.42687e-6 8.42692e-6)
    check_cmb_channel(13 bb 8.29682e-6 8.29687e-6)
    check_cmb_channel(100 te -7.36786e-5 -7.36781e-5)
endmacro()

macro(cli_tensor_grid)
    # Pinned tensor-only calculation, At = 1.05e-10 at the 0.05 Mpc^-1 pivot.
    run("\"event\":\"cmb_tensors\"" cmb --tensor-only --accuracy 1 --lmax 100
        --max-k-eta 500 --primordial-at 1.05e-10 --primordial-nt -0.00625
        --workers 2 --points)
    string(REGEX MATCH "^[^\n]+" summary "${last_output}")
    foreach(key IN ITEMS k_nodes source_k_nodes source_time_nodes ell_nodes max_k_eta)
        string(JSON ${key} GET "${summary}" "${key}")
    endforeach()
    if(NOT k_nodes EQUAL 321 OR NOT source_k_nodes EQUAL 72 OR
       NOT source_time_nodes EQUAL 2223 OR NOT ell_nodes EQUAL 37 OR NOT max_k_eta EQUAL 500)
        message(FATAL_ERROR "Unexpected tensor sample counts in ${summary}")
    endif()
    check_cmb_channel(2 tt 26.6799 26.6802)
    check_cmb_channel(8 ee 1.01679e-5 1.01682e-5)
    check_cmb_channel(80 bb 3.16267e-6 3.16272e-6)
    check_cmb_channel(100 te -7.7692e-5 -7.7690e-5)
    foreach(bad IN ITEMS "--tensor-only;--c-scalar" "--tensor-only;--lens-cross"
                         "--tensor-only;--alens;0" "--tensor-only;--tensors"
                         "--tensor-only;--k-min;0.001" "--tensor-only;--vectors"
                         "--tensor-only;--tensor-lmax;3" "--tensor-only;--max-k-eta;1"
                         "--tensors;--tensor-max-k-eta;1" "--tensors;--tensor-lmax;40"
                         "--vectors;--sum-mnu;0;--accurate-bb" "--tensor-max-k-eta;500")
        execute_process(COMMAND "${FLOW}" cmb --camb-grid --lmax 30 ${bad}
                        WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE rc OUTPUT_QUIET ERROR_QUIET)
        if(NOT rc EQUAL 2)
            message(FATAL_ERROR "Invalid spin projection options ${bad}, exit ${rc}")
        endif()
    endforeach()
endmacro()

macro(cli_vector_grid)
    # Regular vector initial conditions, no massive species. Check the
    # low-ell polarization feature sensitive to the tight-coupling exit.
    run("\"event\":\"cmb_vectors\"" cmb --vectors --camb-grid --sum-mnu 0
        --accuracy 1 --lmax 100 --max-k-eta 1200 --workers 2 --points)
    string(REGEX MATCH "^[^\n]+" summary "${last_output}")
    foreach(key IN ITEMS k_nodes source_k_nodes source_time_nodes ell_nodes max_k_eta)
        string(JSON ${key} GET "${summary}" "${key}")
    endforeach()
    if(NOT k_nodes EQUAL 707 OR NOT source_k_nodes EQUAL 91 OR
       NOT source_time_nodes EQUAL 557 OR NOT ell_nodes EQUAL 37 OR NOT max_k_eta EQUAL 1200)
        message(FATAL_ERROR "Unexpected vector sample counts in ${summary}")
    endif()
    check_cmb_channel(2 tt 24517.2 24517.6)
    check_cmb_channel(8 ee 0.00675318 0.00675328)
    check_cmb_channel(80 bb 0.0100578 0.0100580)
    check_cmb_channel(100 te 0.0327290 0.0327296)
endmacro()

macro(cli_mixed_grid)
    # Use a short tensor band and verify the scalar tail and lens potential
    # are untouched. The comparison at ell=2 is TT_scalar + TT_tensor.
    set(args cmb --camb-grid --lmax 30 --lens-lmax 300 --max-k-eta 1200
             --accuracy 1 --points --workers 2)
    run("\"event\":\"cmb_c_scalar\"" ${args})
    string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":2,[^}]+}" low "${last_output}")
    string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":30,[^}]+}" high "${last_output}")
    string(JSON before GET "${low}" tt)
    string(JSON phi_before GET "${low}" phi_phi)
    run("\"tensor_lmax\":20" ${args} --tensors --tensor-lmax 20 --tensor-max-k-eta 500
        --primordial-at 1.05e-10 --primordial-nt -0.00625)
    string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":2,[^}]+}" low "${last_output}")
    string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":30,[^}]+}" tail "${last_output}")
    string(JSON after GET "${low}" tt)
    string(JSON phi_after GET "${low}" phi_phi)
    # CMake math is integer-only. Compare in units of 1e-5 microkelvin^2.
    foreach(sample IN ITEMS before after)
        if(NOT "${${sample}}" MATCHES "^([0-9]+)[.]([0-9][0-9][0-9][0-9][0-9])")
            message(FATAL_ERROR "Missing TT precision in ${${sample}}")
        endif()
        set(${sample}_scaled "${CMAKE_MATCH_1}${CMAKE_MATCH_2}")
    endforeach()
    math(EXPR increment "${after_scaled} - ${before_scaled}")
    if(increment LESS 2667990 OR increment GREATER 2668020)
        message(FATAL_ERROR "Unexpected tensor TT increment, got ${increment} at ell=2")
    endif()
    if(NOT phi_before STREQUAL phi_after OR NOT high STREQUAL tail)
        message(FATAL_ERROR "Tensor addition changed the scalar tail or lens potential")
    endif()
endmacro()

macro(cli_cmb_camb_grid)
    # Pinned camb166_sampling.dat uses l_max_scalar=300 and k_eta_max_scalar=800.
    set(args cmb --camb-grid --lmax 30 --lens-lmax 300 --max-k-eta 800 --points --lens-cross)
    run("\"event\":\"cmb_c_scalar\"" ${args} --workers 1)
    set(serial "${last_output}")
    string(REGEX MATCH "^[^\n]+" summary "${serial}")
    foreach(field IN ITEMS camb_grid lens_template)
        string(JSON enabled GET "${summary}" "${field}")
        if(NOT enabled)
            message(FATAL_ERROR "CAMB grid did not select ${field}")
        endif()
    endforeach()
    string(JSON integration_nodes GET "${summary}" k_nodes)
    string(JSON source_nodes GET "${summary}" source_k_nodes)
    string(JSON time_nodes GET "${summary}" source_time_nodes)
    string(JSON multipoles GET "${summary}" ell_nodes)
    string(JSON phase GET "${summary}" max_k_eta)
    if(NOT integration_nodes EQUAL 707 OR NOT source_nodes EQUAL 103 OR
       NOT time_nodes EQUAL 557 OR NOT multipoles EQUAL 43 OR NOT phase EQUAL 1200)
        message(FATAL_ERROR "Unexpected CAMB sample counts in ${summary}")
    endif()
    # Raw Cl after applying the CMB temperature and undoing the Dl factors.
    check_lensing_power(2 8.775e-9 8.776e-9)
    check_lensing_power(30 1.0025e-12 1.0028e-12)
    string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":30,[^}]+}" point "${serial}")
    foreach(field IN ITEMS tt ee te)
        string(JSON ${field} GET "${point}" "${field}")
    endforeach()
    if(tt LESS 7.1400 OR tt GREATER 7.1407 OR ee LESS 1.4437e-4 OR ee GREATER 1.4439e-4 OR
       te LESS 0.012709 OR te GREATER 0.012712)
        message(FATAL_ERROR "CAMB grid normalization or remapping changed in ${point}")
    endif()
    run("\"event\":\"cmb_lens_cross\"" ${args} --workers 3)
    if(NOT serial STREQUAL last_output)
        message(FATAL_ERROR "Thread count changed the sampled spectra")
    endif()
    run("\"accurate_bb\":1" ${args} --accurate-bb)
    foreach(bad IN ITEMS "--acoustic-grid" "--tensor-lmax;10" "--vectors" "--omk;0.01;--vectors;--sum-mnu;0"
            "--k-nodes;3" "--k-min;0.001" "--k-max;0.1" "--history-only" "--max-k-eta;1")
        execute_process(COMMAND "${FLOW}" cmb --camb-grid ${bad} WORKING_DIRECTORY "${ROOT}"
            RESULT_VARIABLE rc OUTPUT_QUIET ERROR_QUIET)
        if(NOT rc EQUAL 2)
            message(FATAL_ERROR "Expected input error for --camb-grid ${bad}")
        endif()
    endforeach()
endmacro()

macro(cli_cmb_nested_grid)
    set(band cmb --k-min 0.0001 --k-max 0.003 --points --lmax 8 --lens-lmax 18
             --lens-cross --power-law --sum-mnu 0)
    # A twofold and a threefold refinement exercise both column mappings.
    run("\"k_nodes\":13," ${band} --workers 4 --k-nodes 3,5,13)
    set(nested "${last_output}")
    set(separate "")
    foreach(n IN ITEMS 3 5 13)
        run("\"k_nodes\":${n}," ${band} --workers 1 --k-nodes "${n}")
        string(APPEND separate "${last_output}")
    endforeach()
    if(NOT nested STREQUAL separate)
        message(FATAL_ERROR "Nested and independent scalar spectra differ")
    endif()
    foreach(bad IN ITEMS 3,4 3, 5,7 5,5 9,5 5,,9)
        execute_process(COMMAND "${FLOW}" ${band} --k-nodes "${bad}"
            RESULT_VARIABLE rc OUTPUT_QUIET ERROR_QUIET)
        if(NOT rc EQUAL 2)
            message(FATAL_ERROR "Invalid node counts ${bad} returned ${rc}")
        endif()
    endforeach()
    execute_process(COMMAND "${FLOW}" ${band} --k-nodes 3,5 --halofit-model mead2020
        RESULT_VARIABLE rc OUTPUT_QUIET ERROR_QUIET)
    if(NOT rc EQUAL 2)
        message(FATAL_ERROR "Nonlinear transfer reuse should be rejected")
    endif()
endmacro()

macro(cli_cmb_acoustic_grid)
    # CAMB ignores the window switch when there are no redshift windows.
    # The first approximate multipole is strictly above 400 sqrt(accuracy).
    set(auto_args cmb --k-min 0.001 --k-max 0.002 --k-nodes 3 --lmax 3
        --lens-lmax 5 --acoustic-grid --limber-phi-lmin auto)
    run("\"limber_phi_lmin\":401," ${auto_args})
    run("\"limber_phi_lmin\":566," ${auto_args} --accuracy 2)
    set(args cmb --c-scalar --power-law --k-min 0.00001 --k-max 0.015
        --k-nodes 17 --acoustic-grid --limber-phi-lmin 12 --lmax 20 --lens-lmax 32 --points)
    foreach(model IN ITEMS linear nonlinear)
        if(model STREQUAL nonlinear)
            list(APPEND args --halofit)
        endif()
        run("\"acoustic_grid\":1,\"limber_phi_lmin\":12" ${args} --workers 1)
        set(serial "${last_output}")
        run("\"event\":\"cmb_point\"" ${args} --workers 2)
        if(NOT serial STREQUAL last_output)
            message(FATAL_ERROR "Thread count changed ${model} spectra")
        endif()
    endforeach()
endmacro()

macro(cli_cmb_lens_cross)
    set(args cmb --power-law --k-min 0.000007 --k-max 0.05
        --k-nodes 129 --lmax 4 --lens-lmax 10 --lens-cross)
    # CAMB 1.6.6 linear reference at ell=2 after removing
    # [ell*(ell+1)]^(3/2)/(2*pi). Check the sqrt(A_L) scaling too.
    foreach(amplitude IN ITEMS 1 4)
        run("\"event\":\"cmb_lens_cross\"" ${args} --alens ${amplitude})
        string(REGEX MATCH "\\{\"event\":\"cmb_lens_cross\",\"ell\":2,[^}]+}" row "${last_output}")
        string(JSON t GET "${row}" gr_phi_t)
        string(JSON e GET "${row}" gr_phi_e)
        if(amplitude EQUAL 1)
            if(NOT t GREATER 0.00124 OR NOT t LESS 0.00133 OR
               NOT e GREATER -0.00000530 OR NOT e LESS -0.00000518)
                message(FATAL_ERROR "CAMB phi cross mismatch: ${row}")
            endif()
        elseif(NOT t GREATER 0.00248 OR NOT t LESS 0.00266 OR
               NOT e GREATER -0.00001060 OR NOT e LESS -0.00001036)
            message(FATAL_ERROR "A_L scaling mismatch: ${row}")
        endif()
    endforeach()
endmacro()

macro(cli_cmb_recombination_ee)
    # Turn off reionization and lensing to isolate the long-wave
    # photon tight-coupling transition. CAMB 1.6.6 D_40^EE = 0.0635307.
    run("\"event\":\"cmb_point\"" cmb --c-scalar --power-law --tau 0 --alens 0
        --k-min 0.000007 --k-max 0.05 --k-nodes 257 --acoustic-grid
        --lmax 41 --lens-lmax 80 --points)
    string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":40,[^}]+}" row "${last_output}")
    string(JSON ee GET "${row}" ee)
    if(NOT ee GREATER 0.00024218 OR NOT ee LESS 0.00024462)
        message(FATAL_ERROR "Unlensed EE at ell=40 failed: ${row}")
    endif()
endmacro()

macro(cli_cmb_vectors)
    set(args cmb --vectors --power-law --sum-mnu 0 --tau 0 --k-min 1e-7
        --k-max 0.09 --k-nodes 513 --lmax 4 --points)
    run("\"event\":\"cmb_vectors\"" ${args})
    # CAMB 1.6.6 vector D_4, accuracy and hierarchy boosts 2.
    foreach(solution IN ITEMS gr lqc)
        string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"${solution}\",\"ell\":4,[^}]+}" row "${last_output}")
        set(reference 18740 0.0238586 0.0499775 12.7111)
        foreach(channel IN ITEMS tt ee bb te)
            list(POP_FRONT reference expected)
            string(JSON value GET "${row}" "${channel}")
            # Convert raw C_4 to D_4 with 4*5/(2*pi). CMake math is integer-only.
            if(channel STREQUAL tt)
                set(bounds 5800 5970)
            elseif(channel STREQUAL ee)
                set(bounds 0.00735 0.00765)
            elseif(channel STREQUAL bb)
                set(bounds 0.0154 0.0160)
            else()
                set(bounds 3.91 4.08)
            endif()
            list(GET bounds 0 lower)
            list(GET bounds 1 upper)
            if(NOT value GREATER lower OR NOT value LESS upper)
                message(FATAL_ERROR "Vector ${channel} C4=${value}, CAMB D4=${expected}")
            endif()
        endforeach()
    endforeach()
    foreach(option IN ITEMS --tensors --planck-low --c-scalar)
        execute_process(COMMAND "${FLOW}" ${args} ${option} RESULT_VARIABLE rc)
        if(NOT rc EQUAL 2)
            message(FATAL_ERROR "Vector-only run accepted ${option}")
        endif()
    endforeach()
endmacro()

macro(cli_cmb_scalar_curvature)
    file(WRITE "${ROOT}/curved-ratio-grid.txt" "2 2\n0.000001 0.01\n0 2 2\n10 1 1\n")
    foreach(omk IN ITEMS 0.05 -0.05)
        set(curved_args cmb --c-scalar --power-law --omk "${omk}"
            --k-min 0.00001 --k-max 0.001 --k-nodes 9 --lmax 3 --lens-lmax 5 --points)
        run("\"event\":\"cmb_c_scalar\"" ${curved_args})
        string(REGEX MATCH "^[^\r\n]+" metadata "${last_output}")
        string(JSON reported_omk GET "${metadata}" omk)
        string(JSON mode_count GET "${metadata}" k_nodes)
        string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":3,[^}]+}" row "${last_output}")
        foreach(spectrum IN ITEMS tt ee phi_phi)
            string(JSON value GET "${row}" "${spectrum}")
            if(NOT value GREATER 0)
                message(FATAL_ERROR "Expected positive ${spectrum} at ell=3 for omk=${omk}")
            endif()
        endforeach()
        if(NOT reported_omk EQUAL omk OR
           (omk GREATER 0 AND NOT mode_count EQUAL 9) OR
           (omk LESS 0 AND NOT mode_count GREATER 9))
            message(FATAL_ERROR "Unexpected curved projection metadata: ${metadata}")
        endif()
        string(JSON linear_phi GET "${row}" phi_phi)
        run("\"lensing_model\":\"external-ratio\"" ${curved_args}
            --nonlinear-ratio curved-ratio-grid.txt)
        string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":3,[^}]+}" row "${last_output}")
        string(JSON external_phi GET "${row}" phi_phi)
        if(NOT external_phi GREATER linear_phi)
            message(FATAL_ERROR "External growth ratio did not increase lensing power for omk=${omk}")
        endif()
    endforeach()
endmacro()

macro(cli_cmb_scalar_curved_halofit)
    # This finite k band exercises 100 consecutive closed eigenmodes.
    set(closed_args cmb --c-scalar --power-law --omk -0.05 --sum-mnu 0
        --k-min 0.001 --k-max 0.006 --lmax 3 --lens-lmax 5 --points)
    run("\"lensing_model\":\"linear\"" ${closed_args})
    check_lensing_power(3 1.744e-9 1.746e-9)
    run("\"lensing_model\":\"halofit-takahashi\"" ${closed_args}
        --halofit-model takahashi)
    check_lensing_power(3 1.734e-9 1.737e-9)
    # Start below the physical open-mode floor. CAMB gives 7.67678e-9 at L=2.
    run("\"lensing_model\":\"halofit-mead2020\"" cmb --c-scalar --power-law
        --omk 0.05 --sum-mnu 0 --halofit-model mead2020 --k-min 0.00001
        --k-max 0.35 --k-nodes 49 --lmax 3 --lens-lmax 5 --points)
    check_lensing_power(2 7.52e-9 7.83e-9)
endmacro()

macro(cli_cmb_tensor_curvature)
    foreach(omk IN ITEMS 0.05 -0.05)
        run("\"unlensed_tensors\":true" cmb --c-scalar --power-law --omk "${omk}"
            --tensors --primordial-r 0.1 --sum-mnu 0 --alens 0
            --k-min 0.00001 --k-max 0.004 --k-nodes 49 --lmax 3 --lens-lmax 5 --points)
        string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":2,[^}]+}" row "${last_output}")
        string(JSON bb GET "${row}" bb)
        # CAMB 1.6.6 gives 0.00164740 and 0.00165157 microkelvin squared.
        if(bb LESS 0.001615 OR bb GREATER 0.001685)
            message(FATAL_ERROR "Unexpected curved tensor BB quadrupole for omk=${omk}: ${bb}")
        endif()
    endforeach()
endmacro()

macro(cli_ratio_grid_matter)
    write_ratio_grid()
    run("\"event\":\"cmb_matter_power\"" cmb --matter-power 0 --power-law
        --nonlinear-ratio ratio-grid.txt --k-min 0.001 --k-max 0.002 --k-nodes 3)
    string(REGEX MATCH "\\{[^}]+}" external_matter "${last_output}")
    string(JSON matter_ratio GET "${external_matter}" external_amplitude_ratio)
    string(JSON matter_linear GET "${external_matter}" gr_linear_mpc3)
    string(JSON matter_external GET "${external_matter}" gr_external_mpc3)
    if(NOT matter_ratio EQUAL 2 OR NOT matter_external GREATER matter_linear)
        message(FATAL_ERROR "External CAMB ratio did not correct matter power")
    endif()
endmacro()

macro(cli_ratio_grid_invalid)
    write_ratio_grid()
    set(external_args cmb --c-scalar --nonlinear-ratio ratio-grid.txt
        --k-min 0.001 --k-max 0.002)
    file(APPEND "${ROOT}/ratio-grid.txt" "extra\n")
    execute_process(COMMAND "${FLOW}" ${external_args}
        WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE ratio_rc ERROR_VARIABLE ratio_err)
    if(NOT ratio_rc EQUAL 1 OR NOT ratio_err MATCHES "Invalid external nonlinear ratio grid")
        message(FATAL_ERROR "Malformed nonlinear ratio grid accepted: ${ratio_rc}\n${ratio_err}")
    endif()
endmacro()

# One acoustic scale for each independent CAMB 1.6.6 hierarchy table.
function(check_hierarchy name k nu_lo nu_hi total_lo total_hi)
    set(active_mass_ev 0.12)
    set(k_upper 0.03519)
    run("\"transfers\":" cmb --matter-power 0 --power-law --transfers --accuracy 2
        --k-min "${k}" --k-max "${k_upper}" --k-nodes 3 --workers 2
        --sum-mnu "${active_mass_ev}" --nu-hierarchy "${name}" ${ARGN})
    string(REGEX MATCH "^[^\r\n]+" first "${last_output}")
    string(JSON hierarchy GET "${first}" nu_hierarchy)
    string(JSON total GET "${first}" transfers total)
    string(JSON mass_nu GET "${first}" transfers mass_nu)
    if(NOT hierarchy STREQUAL name OR total LESS total_lo OR total GREATER total_hi
       OR mass_nu LESS nu_lo OR mass_nu GREATER nu_hi)
        message(FATAL_ERROR "CAMB hierarchy transfer mismatch ${first}")
    endif()
endfunction()

macro(cli_matter_hierarchies)
    check_hierarchy(normal 0.0286711436211408 1095515 1095565 6099310 6099570)
    check_hierarchy(inverted 0.0286715346519122 1171385 1171435 6099030 6099290)
    check_hierarchy(normal 0.0289262495024232 4110490 4110670 5766980 5767220
        --meff-sterile 0.30 --neff 3.344)
endmacro()

macro(cli_matter_transfer_columns)
    # CAMB 1.6.6, three equal masses and transfer_k_per_logint = 20.
    set(k_acoustic 0.028813137973631695)
    set(k_upper 0.0351934305)
    set(equal_masses --sum-mnu 0.3 --massive-neutrinos 3)
    set(modes cmb --matter-power 0 --power-law --transfers --accuracy 2
        --k-min "${k_acoustic}" --k-max "${k_upper}" --k-nodes 3)
    run("\"transfers\":" ${modes} ${equal_masses} --workers 2)
    set(threaded "${last_output}")
    run("\"transfers\":" ${modes} ${equal_masses} --workers 1)
    if(NOT last_output STREQUAL threaded)
        message(FATAL_ERROR "Serial and parallel matter transfers differ")
    endif()
    string(REGEX MATCH "^[^\r\n]+" first "${threaded}")
    string(JSON mass_count GET "${first}" massive_neutrinos)
    string(JSON column_count LENGTH "${first}" transfers)
    string(JSON total GET "${first}" transfers total)
    string(JSON neutrino GET "${first}" transfers mass_nu)
    string(JSON weyl GET "${first}" transfers weyl)
    string(JSON slip GET "${first}" transfers v_b_minus_v_c)
    # Six significant figures in the reference transfer table.
    if(NOT mass_count EQUAL 3 OR NOT column_count EQUAL 13 OR
       total LESS 5848200 OR total GREATER 5848500 OR
       neutrino LESS 2280800 OR neutrino GREATER 2281000 OR
       weyl LESS -0.14215 OR weyl GREATER -0.14213 OR
       slip LESS 2.3488 OR slip GREATER 2.3494)
        message(FATAL_ERROR "Three-species transfer mismatch ${first}")
    endif()
    run("\"integrate_massive\":1" ${modes} --massive-nu-method integrate --no-late-rad-truncation)
    run("\"massive_neutrinos\":0" cmb --history-only --massive-neutrinos 0)
    foreach(bad IN ITEMS "--massive-neutrinos;4" "--massive-neutrinos;0;--sum-mnu;0.1"
        "--massive-neutrinos;1;--sum-mnu;0" "--massive-nu-method;invalid"
        "--nu-hierarchy;normal;--massive-neutrinos;3" "--nu-hierarchy;invalid"
        "--meff-sterile;-1" "--meff-sterile;0.1;--neff;3")
        execute_process(COMMAND "${FLOW}" ${modes} ${bad} WORKING_DIRECTORY "${ROOT}"
            RESULT_VARIABLE rc OUTPUT_QUIET ERROR_QUIET)
        if(NOT rc EQUAL 2)
            message(FATAL_ERROR "Invalid neutrino setting accepted ${bad}")
        endif()
    endforeach()
endmacro()

macro(cli_matter_second_order)
    run("\"event\":\"cmb_matter_power\"" cmb --matter-power 20 --power-law --second-order --sigma8
        --k-min 0.0001 --k-max 0.03 --k-nodes 7 --sum-mnu 0)
    string(REGEX MATCHALL "\\{[^}]+}" matter_rows "${last_output}")
    list(LENGTH matter_rows matter_count)
    if(NOT matter_count EQUAL 8)
        message(FATAL_ERROR "Standalone matter power returned the wrong grid")
    endif()
    list(GET matter_rows 0 matter_first)
    list(GET matter_rows 6 matter_last)
    list(GET matter_rows 7 sigma)
    string(JSON radius GET "${sigma}" radius_mpc_over_h)
    string(JSON rms GET "${sigma}" gr_sigma)
    string(JSON nested GET "${sigma}" gr_nested_sigma)
    string(JSON growth GET "${sigma}" gr_fsigma)
    # Apply the same top-hat quadrature to the seven CAMB reference powers.
    if(NOT radius EQUAL 8 OR rms LESS 0.01136 OR rms GREATER 0.01140 OR
       nested LESS 0.01461 OR nested GREATER 0.01466 OR
       growth LESS 0.011339 OR growth GREATER 0.011342)
        message(FATAL_ERROR "Finite-band CAMB mismatch at z=20, R=${radius}, sigma=${rms}, nested=${nested}, f sigma=${growth}")
    endif()
    string(JSON first_linear GET "${matter_first}" gr_linear_mpc3)
    string(JSON first_nonlinear GET "${matter_first}" gr_second_order_mpc3)
    string(JSON last_linear GET "${matter_last}" gr_linear_mpc3)
    string(JSON last_nonlinear GET "${matter_last}" gr_second_order_mpc3)
    string(JSON last_velocity GET "${matter_last}" gr_velocity_ratio)
    # CAMB 1.6.6 linear P(k=0.03 Mpc^-1, z=20) = 167.428796 Mpc^3.
    if(NOT first_linear EQUAL first_nonlinear OR last_linear LESS 167.25 OR
       last_linear GREATER 167.60 OR NOT last_nonlinear LESS last_linear OR
       NOT last_velocity LESS 1)
        message(FATAL_ERROR "Matter power or the second-order correction disagrees with the reference")
    endif()
    # CAMB 1.6.6 total matter x Newtonian CDM velocity on the seven-node band.
    string(JSON last_density_velocity GET "${matter_last}" gr_density_velocity_mpc3)
    if(last_density_velocity LESS 166.80 OR last_density_velocity GREATER 166.94)
        message(FATAL_ERROR "Density-velocity cross power disagrees with CAMB 1.6.6")
    endif()
endmacro()

macro(cli_matter_initial_cdm)
    check_matter_initial(4.43 4.46 --scalar-initial cdm)
endmacro()

macro(cli_matter_initial_neutrino_velocity)
    check_matter_initial(2.75 2.78 --scalar-initial neutrino-velocity)
endmacro()

macro(cli_matter_initial_vector)
    check_matter_initial(178.2 178.8 --initial-vector -1,0.2,-0.1,0.03,0.01)
endmacro()

macro(cli_cmb_initial_cdm)
    run("\"event\":\"cmb_point\"" cmb --c-scalar --power-law --scalar-initial cdm
        --k-min 0.001 --k-max 0.002 --k-nodes 5 --lmax 4 --lens-lmax 10 --points)
endmacro()

macro(cli_cmb_source_windows)
    # CAMB 1.6.6 density-only counts and lensing potential over the same finite band.
    run("\"event\":\"cmb_source_window\"" cmb --source-windows --power-law
        --initial-vector -1,0.2,-0.1,0.03,0.01 --tau 0 --sum-mnu 0
        --counts-z 0.5 --counts-sigma 0.15 --counts-bias 1.5 --lensing-z 1
        --lensing-sigma 0.2 --k-min 0.001 --k-max 0.002 --k-nodes 33 --lmax 2)
    string(JSON counts GET "${last_output}" gr counts_counts)
    string(JSON potential GET "${last_output}" gr potential_potential)
    string(JSON cross GET "${last_output}" gr counts_potential)
    if(counts LESS 3.84e-6 OR counts GREATER 3.89e-6 OR
       potential LESS 6.00e-10 OR potential GREATER 6.08e-10 OR
       cross LESS 4.70e-8 OR cross GREATER 4.76e-8)
        message(FATAL_ERROR "Mixed source-window spectra disagree with CAMB 1.6.6")
    endif()
endmacro()

macro(cli_cmb_21cm)
    run("\"event\":\"cmb_21cm\"" cmb --21cm --line-reionization --power-law
        --scalar-initial cdm --reionization-exp --tau 0.054 --sum-mnu 0
        --line-z 39 --line-sigma-a 0.001 --k-min 0.001 --k-max 0.002 --k-nodes 5 --lmax 2)
endmacro()

macro(cli_matter_growth_today)
    run("\"event\":\"cmb_matter_sigma\"" cmb --matter-power 0 --power-law --sigma8
        --k-min 0.0001 --k-max 0.03 --k-nodes 7 --sum-mnu 0)
    string(REGEX MATCHALL "\\{[^}]+}" today_rows "${last_output}")
    list(GET today_rows 7 today_growth)
    string(JSON growth_today GET "${today_growth}" gr_fsigma)
    # Matched CAMB cross covariance / sigma = 0.09847661784726511.
    if(growth_today LESS 0.09846 OR growth_today GREATER 0.09849)
        message(FATAL_ERROR "Finite-band f sigma8 today is ${growth_today}, CAMB gives 0.09847661784726511")
    endif()
endmacro()

macro(cli_matter_growth_massive)
    run("\"event\":\"cmb_matter_sigma\"" cmb --matter-power 20 --power-law --sigma8
        --k-min 0.0001 --k-max 0.2 --k-nodes 33 --sum-mnu 0.06)
    string(REGEX MATCHALL "\\{[^}]+}" massive_rows "${last_output}")
    list(GET massive_rows 33 massive_growth)
    string(JSON growth_massive GET "${massive_growth}" gr_fsigma)
    # CAMB 1.6.6 with one thermal massive eigenstate on the matched band.
    if(growth_massive LESS 0.04555 OR growth_massive GREATER 0.04562)
        message(FATAL_ERROR "Massive-neutrino growth disagrees with CAMB 1.6.6")
    endif()
endmacro()

macro(cli_matter_halofit)
    run("\"event\":\"cmb_matter_power\"" cmb --matter-power 0 --power-law --halofit
        --sum-mnu 0 --k-min 0.001 --k-max 1 --k-nodes 49)
    string(REGEX MATCHALL "\\{[^}]+}" halofit_rows "${last_output}")
    list(GET halofit_rows 48 halofit_last)
    string(JSON halofit_power GET "${halofit_last}" gr_halofit_mpc3)
    # CAMB 1.6.6 Takahashi P_NL(k=1 Mpc^-1, z=0) = 888.43192536 Mpc^3.
    if(halofit_power LESS 875 OR halofit_power GREATER 902)
        message(FATAL_ERROR "Matter Halofit disagrees with CAMB 1.6.6")
    endif()
endmacro()

macro(cli_matter_curvature)
    foreach(omk IN ITEMS 0.05 -0.05)
        run("\"event\":\"cmb_matter_power\"" cmb --matter-power 2 --power-law
            --omk "${omk}" --sum-mnu 0 --k-min 0.001 --k-max 0.003 --k-nodes 5
            --sigma-r 150)
        string(REGEX MATCH "\\{\"event\":\"cmb_matter_power\",[^}]+}" row "${last_output}")
        string(JSON reported_omk GET "${row}" omk)
        string(JSON pk GET "${row}" gr_linear_mpc3)
        string(JSON k GET "${row}" k_mpc_inv)
        if(NOT reported_omk EQUAL omk)
            message(FATAL_ERROR "Incorrect curvature in matter power row: ${row}")
        endif()
        if(omk LESS 0)
            string(REGEX MATCH "\\{\"event\":\"cmb_matter_sigma\",[^}]+}" sigma "${last_output}")
            string(JSON rms GET "${sigma}" gr_sigma)
            string(JSON growth GET "${sigma}" gr_fsigma)
            # CAMB 1.6.6 powers integrated over the same 40 eigenmodes.
            if(rms LESS 0.0016347 OR rms GREATER 0.0016352 OR
               growth LESS 0.0016090 OR growth GREATER 0.0016099)
                message(FATAL_ERROR "Unexpected closed matter variance: ${sigma}")
            endif()
        endif()
        # CAMB 1.6.6 gives 3020.53 at open k=0.001 and about 3296 at closed nu=20.
        if((omk GREATER 0 AND (NOT k EQUAL 0.001 OR pk LESS 3017 OR pk GREATER 3024)) OR
           (omk LESS 0 AND (k LESS 0.00100417 OR k GREATER 0.00100419 OR pk LESS 3292 OR pk GREATER 3300)))
            message(FATAL_ERROR "Curved matter power disagrees with CAMB: ${row}")
        endif()
    endforeach()
endmacro()

macro(cli_halofit_smith)
    check_halofit_model(smith 817 822)
endmacro()

macro(cli_halofit_bird)
    check_halofit_model(bird 823 828)
endmacro()

macro(cli_halofit_peacock)
    check_halofit_model(peacock 832 838)
endmacro()

macro(cli_halofit_takahashi_cutoff)
    check_halofit_model(takahashi 90 91 --halofit-min-kh 2)
endmacro()

macro(cli_halofit_casarini)
    # CAMB 1.6.6 gives 910.38 Mpc^3 for this evolving dark-energy case.
    check_halofit_model(casarini 884 938 --w0 -1.2 --wa 0.4)
endmacro()

macro(cli_halofit_mead2020)
    # CAMB 1.6.6 Mead 2020 gives 843.49 Mpc^3 at k=1.
    check_halofit_model(mead2020 835 852)
endmacro()

macro(cli_halofit_mead2020_feedback)
    # CAMB gives 753.33 Mpc^3 at k=1 with the AGN temperature set to 10^8 K.
    check_halofit_model(mead2020-feedback 749 758 --hmcode-log-agn-temperature 8)
endmacro()

macro(cli_halofit_mead2015)
    # CAMB gives 770.74 Mpc^3 at k=1.
    check_halofit_model(mead2015 766 775 --hmcode-a-baryon 2.7 --hmcode-eta-baryon 0.7)
endmacro()

macro(cli_halofit_mead2016)
    # CAMB gives 783.73 Mpc^3 at k=1.
    check_halofit_model(mead2016 779 789 --hmcode-a-baryon 2.7 --hmcode-eta-baryon 0.7)
endmacro()

macro(cli_curved_matter_second_order)
    foreach(omk IN ITEMS 0.05 -0.05)
        run("\"gr_second_order_mpc3\"" cmb --matter-power 20 --power-law --omk "${omk}"
            --second-order --sum-mnu 0 --k-min 0.0001 --k-max 0.006 --k-nodes 9)
        string(REGEX MATCHALL "\\{[^}]+}" rows "${last_output}")
        list(GET rows -1 row)
        string(JSON linear GET "${row}" gr_linear_mpc3)
        string(JSON corrected GET "${row}" gr_second_order_mpc3)
        string(JSON velocity GET "${row}" gr_velocity_ratio)
        if(NOT corrected LESS linear OR NOT velocity LESS 1 OR velocity LESS 0.99999)
            message(FATAL_ERROR "Unexpected curved Newtonian correction: ${row}")
        endif()
    endforeach()
endmacro()

macro(cli_lensing_mead2020)
    # Raw CAMB 1.6.6 C_L^phi phi with NonLinear_lens and Mead 2020.
    # The fiducial cosmology uses H0=67.4, ombh2=.0224, omch2=.120, and mnu=0.
    run("\"lensing_model\":\"halofit-mead2020\"" cmb --c-scalar --power-law
        --halofit-model mead2020 --sum-mnu 0 --k-min 0.0001 --k-max 0.35
        --k-nodes 49 --lmax 30 --lens-lmax 40 --points)
    # CAMB reference values are 5.5552323e-11 and 1.0172016e-12.
    check_lensing_power(10 5.549e-11 5.561e-11)
    check_lensing_power(30 1.0161e-12 1.0183e-12)
endmacro()

macro(cli_lensing_mead2016)
    # Mead 2016 with A_baryon=2.7 and eta_baryon=0.7 gives 1.01593187e-12.
    run("\"lensing_model\":\"halofit-mead2016\"" cmb --c-scalar --power-law
        --halofit-model mead2016 --hmcode-a-baryon 2.7 --hmcode-eta-baryon 0.7
        --sum-mnu 0 --k-min 0.0001 --k-max 0.35 --k-nodes 49
        --lmax 30 --lens-lmax 40 --points)
    check_lensing_power(30 1.0138e-12 1.0181e-12)
endmacro()

macro(cli_lensing_disabled)
    run("\"event\":\"cmb_c_scalar\"" cmb --c-scalar --power-law --alens 0
        --sum-mnu 0 --k-min 0.001 --k-max 0.15 --k-nodes 5
        --lmax 4 --lens-lmax 10 --points)
    string(REGEX MATCH "^[^\n]+" metadata "${last_output}")
    string(JSON amplitude GET "${metadata}" alens)
    if(NOT amplitude EQUAL 0)
        message(FATAL_ERROR "Unlensed projection reported nonzero amplitude")
    endif()
    check_lensing_power(4 0 0)
endmacro()

macro(cli_matter_mead2020_massive)
    # CAMB 1.6.6 gives 17.35044 Mpc^3 at z=3, k=1 with sum m_nu=0.06 eV.
    run("\"nonlinear_model\":\"halofit-mead2020\"" cmb --matter-power 3
        --power-law --halofit-model mead2020 --sum-mnu 0.06
        --k-min 0.001 --k-max 1 --k-nodes 49)
    string(REGEX MATCHALL "\\{[^}]+}" hmcode_rows "${last_output}")
    list(GET hmcode_rows 48 hmcode_last)
    string(JSON hmcode_power GET "${hmcode_last}" gr_halofit_mpc3)
    if(hmcode_power LESS 16.83 OR hmcode_power GREATER 17.87)
        message(FATAL_ERROR "Mead 2020 disagrees with CAMB at z=3, k=1: ${hmcode_power}")
    endif()
endmacro()

if(NOT CASE MATCHES "^[a-z0-9_]+$" OR NOT COMMAND "cli_${CASE}")
    message(FATAL_ERROR "Unknown CLI test case: ${CASE}")
endif()

# Isolated fixture. All generated files live in the build tree.
string(RANDOM LENGTH 16 ALPHABET 0123456789abcdef token)
set(ROOT "${ROOT}/${CASE} layout ${token}")
if(EXISTS "${ROOT}")
    message(FATAL_ERROR "Fixture directory collision")
endif()
# Exercise the installed layout in isolation, including paths containing spaces.
file(MAKE_DIRECTORY "${ROOT}/bin")
file(COPY "${FLOW}" DESTINATION "${ROOT}/bin")
get_filename_component(name "${FLOW}" NAME)
set(FLOW "${ROOT}/bin/${name}")
cmake_language(CALL "cli_${CASE}")
file(REMOVE_RECURSE "${ROOT}")
