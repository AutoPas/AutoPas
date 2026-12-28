# --------------------------libraries-------------------------------------------

# --- common applicationLibrary headers and mode definitions ---

add_library(applicationLibraryCommon INTERFACE)
target_include_directories(applicationLibraryCommon INTERFACE ./common)
target_link_libraries(applicationLibraryCommon INTERFACE autopas)

# Set CMake option for md-flexible mode
set(MD_FLEXIBLE_MODE
        "SINGLESITE"
        CACHE
        STRING "Choose the mode of md-flexible to be compiled."
)
set_property(CACHE MD_FLEXIBLE_MODE PROPERTY STRINGS "SINGLESITE;MULTISITE;DEM")

# Define numerical values for different md-flexible modes
target_compile_definitions(applicationLibraryCommon INTERFACE SINGLESITE=0 MULTISITE=1 DEM=2)

string(TOLOWER "${MD_FLEXIBLE_MODE}" MD_FLEXIBLE_MODE_lower)

if (MD_FLEXIBLE_MODE_lower STREQUAL "singlesite")
    target_compile_definitions(applicationLibraryCommon INTERFACE MD_FLEXIBLE_MODE=0)
elseif (MD_FLEXIBLE_MODE_lower STREQUAL "multisite")
    target_compile_definitions(applicationLibraryCommon INTERFACE MD_FLEXIBLE_MODE=1)
elseif (MD_FLEXIBLE_MODE_lower STREQUAL "dem")
    target_compile_definitions(applicationLibraryCommon INTERFACE MD_FLEXIBLE_MODE=2)
else ()
    message(FATAL_ERROR "Invalid MD_FLEXIBLE_MODE='${MD_FLEXIBLE_MODE}'. Supported values: SINGLESITE, MULTISITE, DEM.")
endif ()

# --- molecular dynamics ---

option_conditional(AUTOPAS_BUILD_MD_LIBRARY
        "Build the molecular dynamics application library. Opt-in when AutoPas is used as a subproject."
        "AUTOPAS_STANDALONE_BUILD OR AUTOPAS_BUILD_TESTS OR AUTOPAS_BUILD_EXAMPLES"
)

if (AUTOPAS_BUILD_MD_LIBRARY)
    file(
            GLOB_RECURSE
            LIB_MD_SRC
            "molecularDynamics/molecularDynamicsLibrary/*.h"
            "molecularDynamics/molecularDynamicsLibrary/*.cpp"
    )

    add_library(molecularDynamicsLibrary STATIC ${LIB_MD_SRC})

    target_link_libraries(molecularDynamicsLibrary PUBLIC autopas applicationLibraryCommon)

    target_include_directories(molecularDynamicsLibrary PUBLIC ./molecularDynamics)
endif ()

# --- dem ---

option_conditional(AUTOPAS_BUILD_DEM_LIBRARY
        "Build the DEM application library. Opt-in when AutoPas is used as a subproject."
        "AUTOPAS_STANDALONE_BUILD OR AUTOPAS_BUILD_TESTS OR AUTOPAS_BUILD_EXAMPLES"
)

if (AUTOPAS_BUILD_DEM_LIBRARY)
    file(
            GLOB_RECURSE
            LIB_DEM_SRC
            "dem/demLibrary/*.h"
            "dem/demLibrary/*.cpp"
    )

    add_library(demLibrary STATIC ${LIB_DEM_SRC})

    target_link_libraries(demLibrary PUBLIC autopas applicationLibraryCommon)

    target_include_directories(demLibrary PUBLIC ./dem)
endif ()

# --- sph ---

option_conditional(AUTOPAS_BUILD_SPH_LIBRARY
        "Build the SPH application library. Opt-in when AutoPas is used as a subproject."
        "AUTOPAS_STANDALONE_BUILD OR AUTOPAS_BUILD_EXAMPLES"
)

if (AUTOPAS_BUILD_SPH_LIBRARY)
    file(
            GLOB_RECURSE
            LIB_SPH_SRC
            "sph/SPHLibrary/*.h"
            "sph/SPHLibrary/*.cpp"
    )

    add_library(SPHLibrary STATIC ${LIB_SPH_SRC})

    target_link_libraries(SPHLibrary PUBLIC autopas)

    target_include_directories(SPHLibrary PUBLIC ./sph)
endif ()

# --- neighbor identification ---

option_conditional(AUTOPAS_BUILD_NEIGHBOR_IDENTIFICATION_LIBRARY
        "Build the neighbor identification functor. Opt-in when AutoPas is used as a subproject."
        AUTOPAS_STANDALONE_BUILD
)

if (AUTOPAS_BUILD_NEIGHBOR_IDENTIFICATION_LIBRARY)
    # header only, hence INTERFACE rather than STATIC like the libraries above
    add_library(neighborIdentificationLibrary INTERFACE)

    target_link_libraries(neighborIdentificationLibrary INTERFACE autopas)

    target_include_directories(neighborIdentificationLibrary INTERFACE ./neighborIdentification)
endif ()

# --------------------------------tests---------------------------------------

if (AUTOPAS_BUILD_TESTS)

    # --- molecular dynamics ---
    if (AUTOPAS_BUILD_MD_LIBRARY)
        message(STATUS "applicationLibrary - adding all ${MD_FLEXIBLE_MODE_lower} tests")

        if (MD_FLEXIBLE_MODE_lower STREQUAL "multisite")
            set(TEST_EXE_NAME "mdLibMultiSiteTests")
            set(TEST_EXE_UNIQUE_PATH "molecularDynamics/tests/multiSiteTests")
        else ()
            set(TEST_EXE_NAME "mdLibSingleSiteTests")
            set(TEST_EXE_UNIQUE_PATH "molecularDynamics/tests/singleSiteTests")
        endif()

        # sanity check to prevent against globbing the whole file system
        if(NOT DEFINED TEST_EXE_NAME OR TEST_EXE_NAME STREQUAL "" OR
           NOT DEFINED TEST_EXE_UNIQUE_PATH OR TEST_EXE_UNIQUE_PATH STREQUAL "")
            message(FATAL_ERROR "Both TEST_EXE_NAME and TEST_EXE_UNIQUE_PATH must be defined and not empty.\
            This probably resulted from MD_FLEXIBLE_MODE being set wrong.\
            MD_FLEXIBLE_MODE=${MD_FLEXIBLE_MODE}")
        endif()

        file(
                GLOB_RECURSE
                TEST_SRC
                "${TEST_EXE_UNIQUE_PATH}/*.cpp"
                "${TEST_EXE_UNIQUE_PATH}/*.h"
                "molecularDynamics/tests/particlePropertiesLibraryTests/*.cpp"
                "molecularDynamics/tests/particlePropertiesLibraryTests/*.h"
                "molecularDynamics/tests/templateInstantiations/AutoPasInstantiations.cpp"
        )
        add_executable(${TEST_EXE_NAME} ${TEST_SRC} mdLibTests.cpp)

        target_include_directories(
                ${TEST_EXE_NAME}
                PUBLIC
                "${PROJECT_SOURCE_DIR}/tests/testingHelpers"
                "${PROJECT_SOURCE_DIR}/tests/testAutopas"
        )

    target_link_libraries(
            ${TEST_EXE_NAME}
            PUBLIC
            autopas molecularDynamicsLibrary gmock
    )

        # this cmake module was only introduced in 3.10
        include(GoogleTest)
        # more robust, queries the compiled executable
        gtest_discover_tests(
                ${TEST_EXE_NAME}
                TEST_PREFIX "${TEST_EXE_NAME}/"
                # Use PRE_TEST discovery mode to avoid running MPI executable during build
                # This prevents SIGPIPE errors in CI when MPI and sanitizers are enabled
                DISCOVERY_MODE PRE_TEST
                PROPERTIES
                ENVIRONMENT "${LSAN_OPTIONS_STR}"
        )
    endif ()

    # --- DEM ---
    if (AUTOPAS_BUILD_DEM_LIBRARY)
        file(
                GLOB_RECURSE
                DEM_TEST_SRC
                "dem/tests/*.cpp"
                "dem/tests/*.h"
        )

        add_executable(demLibTests ${DEM_TEST_SRC} demLibTests.cpp)

        target_include_directories(
                demLibTests PUBLIC
                "${PROJECT_SOURCE_DIR}/tests/testingHelpers"
                "${PROJECT_SOURCE_DIR}/tests/testAutopas"
                dem
        )

        target_link_libraries(
                demLibTests PUBLIC
                autopas demLibrary gmock
        )

        # this cmake module was only introduced in 3.10
        include(GoogleTest)
        # more robust, queries the compiled executable
        gtest_discover_tests(
                demLibTests TEST_PREFIX "demLibTests/"
                # Use PRE_TEST discovery mode to avoid running MPI executable during build
                # This prevents SIGPIPE errors in CI when MPI and sanitizers are enabled
                DISCOVERY_MODE PRE_TEST
                PROPERTIES
                ENVIRONMENT "${LSAN_OPTIONS_STR}"
        )
    endif ()

    # --- SPH ---
    if (AUTOPAS_BUILD_SPH_LIBRARY)
        file(
                GLOB_RECURSE
                SPH_TEST_SRC
                "sph/tests/*.cpp"
                "sph/tests/*.h"
        )

        add_executable(sphLibTests ${SPH_TEST_SRC} sphLibTests.cpp)

        target_include_directories(
                sphLibTests PUBLIC
                ${PROJECT_SOURCE_DIR}/tests/testAutopas
        )

    target_link_libraries(
            sphLibTests PUBLIC
            autopas SPHLibrary gmock
    )

        # this cmake module was only introduced in 3.10
        include(GoogleTest)
        # more robust, queries the compiled executable
        gtest_discover_tests(
                sphLibTests TEST_PREFIX "sphLibTests/"
                # Use PRE_TEST discovery mode to avoid running MPI executable during build
                # This prevents SIGPIPE errors in CI when MPI and sanitizers are enabled
                DISCOVERY_MODE PRE_TEST
                PROPERTIES
                ENVIRONMENT "${LSAN_OPTIONS_STR}"
        )
    endif ()

    # --- neighbor identification ---
    if (AUTOPAS_BUILD_NEIGHBOR_IDENTIFICATION_LIBRARY)
        file(
                GLOB_RECURSE
                NEIGHBOR_ID_TEST_SRC
                "neighborIdentification/tests/*.cpp"
                "neighborIdentification/tests/*.h"
        )

        add_executable(neighborIdentificationLibTests ${NEIGHBOR_ID_TEST_SRC} neighborIdentificationLibTests.cpp)

        target_include_directories(
                neighborIdentificationLibTests PUBLIC
                ${PROJECT_SOURCE_DIR}/tests/testingHelpers ${PROJECT_SOURCE_DIR}/tests/testAutopas
        )

        target_link_libraries(
                neighborIdentificationLibTests PUBLIC
                autopas neighborIdentificationLibrary gmock
        )

        # this cmake module was only introduced in 3.10
        include(GoogleTest)
        # more robust, queries the compiled executable
        gtest_discover_tests(
                neighborIdentificationLibTests TEST_PREFIX "neighborIdentificationLibTests/"
                # Use PRE_TEST discovery mode to avoid running MPI executable during build
                # This prevents SIGPIPE errors in CI when MPI and sanitizers are enabled
                DISCOVERY_MODE PRE_TEST
                PROPERTIES
                ENVIRONMENT "${LSAN_OPTIONS_STR}"
        )
    endif ()

else()
    message(STATUS "AUTOPAS_BUILD_TESTS is disabled. Not building Application Libraries tests!")
endif()

# google benchmark based micro-benchmarks (opt-in, standalone only)
if (AUTOPAS_STANDALONE_BUILD AND AUTOPAS_BUILD_MD_LIBRARY)
    add_subdirectory(molecularDynamics/benchmarks)
endif ()
