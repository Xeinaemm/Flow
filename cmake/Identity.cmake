# Source identity v1: SHA256 of a sorted path/hash manifest.
function(source_identity)
    set(CATALOG_SHA "c63005b5f75f84ee1b3107161196efc2e89a88fdab042426fcb0a99932df0804")
    file(GLOB_RECURSE source RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}" CONFIGURE_DEPENDS
        "${SOURCE}/*.c" "${SOURCE}/*.inc" "${INCLUDE}/*.h"
        "${CMAKE_CURRENT_SOURCE_DIR}/cmake/*.cmake")
    file(GLOB_RECURSE schemas RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}" CONFIGURE_DEPENDS
        "${CMAKE_CURRENT_SOURCE_DIR}/database/*.sql")
    list(APPEND source CMakeLists.txt ${schemas})
    list(SORT source)
    set(manifest "Build v1\n")
    foreach(name IN LISTS source)
        set(path "${CMAKE_CURRENT_SOURCE_DIR}/${name}")
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${path}")
        file(SHA256 "${path}" sha)
        string(APPEND manifest "${name} ${sha}\n")
    endforeach()
    string(SHA256 BUILD_SOURCE_SHA "${manifest}")
    file(CONFIGURE OUTPUT "${GEN}/source_manifest.txt" CONTENT "${manifest}" @ONLY)
    set(CATALOG_SHA "${CATALOG_SHA}" PARENT_SCOPE)
    set(BUILD_SOURCE_SHA "${BUILD_SOURCE_SHA}" PARENT_SCOPE)
    message(STATUS "Source SHA-256: ${BUILD_SOURCE_SHA}")
endfunction()
