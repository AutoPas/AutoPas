# --------------------------libraries-------------------------------------------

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

    # Set CMake option for md-flexible mode
    set(MD_FLEXIBLE_MODE
            "SINGLESITE"
            CACHE
            STRING "Choose the mode of md-flexible to be compiled."
    )
    set_property(CACHE MD_FLEXIBLE_MODE PROPERTY STRINGS "SINGLESITE;MULTISITE")

    # Define numerical values for different md-flexible modes
    target_compile_definitions(molecularDynamicsLibrary PUBLIC SINGLESITE=0 MULTISITE=1)

    string(TOLOWER "${MD_FLEXIBLE_MODE}" MD_FLEXIBLE_MODE_lower)

    if (MD_FLEXIBLE_MODE_lower MATCHES "singlesite")
        target_compile_definitions(molecularDynamicsLibrary PUBLIC MD_FLEXIBLE_MODE=0)
    elseif (MD_FLEXIBLE_MODE_lower MATCHES "multisite")
        target_compile_definitions(molecularDynamicsLibrary PUBLIC MD_FLEXIBLE_MODE=1)
    else ()
        message(
            FATAL_ERROR
                "Invalid MD_FLEXIBLE_MODE='${MD_FLEXIBLE_MODE}'. Expected SINGLESITE or MULTISITE."
        )
    endif ()

    target_link_libraries(molecularDynamicsLibrary PUBLIC autopas)

    target_include_directories(molecularDynamicsLibrary PUBLIC ./molecularDynamics)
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

        if (MD_FLEXIBLE_MODE_lower MATCHES "singlesite")
            set(TEST_EXE_NAME "mdLibSingleSiteTests")
            set(TEST_EXE_UNIQUE_PATH "molecularDynamics/tests/singleSiteTests")
        elseif (MD_FLEXIBLE_MODE_lower MATCHES "multisite")
            set(TEST_EXE_NAME "mdLibMultiSiteTests")
            set(TEST_EXE_UNIQUE_PATH "molecularDynamics/tests/multiSiteTests")
        endif ()

        # sanity check to prevent against globbing the whole file system
        if (NOT DEFINED TEST_EXE_NAME OR TEST_EXE_NAME STREQUAL "" OR
            NOT DEFINED TEST_EXE_UNIQUE_PATH OR TEST_EXE_UNIQUE_PATH STREQUAL "")
            message(FATAL_ERROR "Both TEST_EXE_NAME and TEST_EXE_UNIQUE_PATH must be defined and not empty.\
            This probably resulted from MD_FLEXIBLE_MODE being set wrong.\
            MD_FLEXIBLE_MODE=${MD_FLEXIBLE_MODE}")
        endif ()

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
                PRIVATE
                "${AUTOPAS_SOURCE_DIR}/tests/testingHelpers"
                "${AUTOPAS_SOURCE_DIR}/tests/testAutopas"
        )

        target_link_libraries(
                ${TEST_EXE_NAME}
                PRIVATE
                molecularDynamicsLibrary gmock
        )

        autopas_add_gtest_target(TARGET ${TEST_EXE_NAME} PREFIX "${TEST_EXE_NAME}" MAX_SHARDS 4)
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
                sphLibTests PRIVATE
                ${AUTOPAS_SOURCE_DIR}/tests/testAutopas
        )

        target_link_libraries(
                sphLibTests PRIVATE
                SPHLibrary gmock
        )

        autopas_add_gtest_target(TARGET sphLibTests PREFIX "sphLibTests" MAX_SHARDS 1)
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
                neighborIdentificationLibTests PRIVATE
                ${AUTOPAS_SOURCE_DIR}/tests/testingHelpers ${AUTOPAS_SOURCE_DIR}/tests/testAutopas
        )

        target_link_libraries(
                neighborIdentificationLibTests PRIVATE
                neighborIdentificationLibrary gmock
        )

        autopas_add_gtest_target(
                TARGET neighborIdentificationLibTests
                PREFIX "neighborIdentificationLibTests"
                MAX_SHARDS 1
        )
    endif ()

else ()
    message(STATUS "AUTOPAS_BUILD_TESTS is disabled. Not building Application Libraries tests!")
endif ()

# google benchmark based micro-benchmarks (opt-in, standalone only)
if (AUTOPAS_STANDALONE_BUILD AND AUTOPAS_BUILD_MD_LIBRARY)
    add_subdirectory(molecularDynamics/benchmarks)
endif ()
