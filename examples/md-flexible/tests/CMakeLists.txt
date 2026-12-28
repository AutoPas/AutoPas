if (NOT AUTOPAS_BUILD_TESTS)
    message(STATUS "AUTOPAS_BUILD_TESTS is disabled. Not building MDFlex tests!")
    return()
endif ()
message(STATUS "mdflexTests - adding tests.")

file(
    GLOB_RECURSE
    MDFlexTest_SRC
    "../src/*.cpp"
    "../src/*.h"
    "./*.cpp"
    "./*.h"
)

# remove main to avoid duplicate two main functions
list(FILTER MDFlexTest_SRC EXCLUDE REGEX ".*main.cpp")
# remove files which are not needed for tests and expensive to compile
list(FILTER MDFlexTest_SRC EXCLUDE REGEX ".*templateInstantiations/computeInteractions.*cpp")
list(FILTER MDFlexTest_SRC EXCLUDE REGEX ".*Simulation.((cpp)|h)")

add_executable(mdFlexTests ${MDFlexTest_SRC})

target_compile_definitions(
    mdFlexTests PRIVATE
    YAMLDIRECTORY=\"${PROJECT_SOURCE_DIR}/examples/md-flexible/tests/yamlTestFiles/\"
)

include(autopas_all)

target_include_directories(
    mdFlexTests
    PUBLIC ${PROJECT_SOURCE_DIR}/tests/testingHelpers ${PROJECT_SOURCE_DIR}/tests/testAutopas ${PROJECT_SOURCE_DIR}/examples/md-flexible
)

string(TOLOWER "${MD_FLEXIBLE_MODE}" MD_FLEXIBLE_MODE_lower)

target_link_libraries(
  mdFlexTests
  PUBLIC
    autopas
    $<$<STREQUAL:${MD_FLEXIBLE_MODE_lower},dem>:demLibrary>
    $<$<NOT:$<STREQUAL:${MD_FLEXIBLE_MODE_lower},dem>>:molecularDynamicsLibrary>
    gmock
    yaml-cpp
    ${ALL_LIB} 
    $<$<BOOL:${MD_FLEXIBLE_USE_MPI}>:MPI::MPI_CXX>
)

if (MD_FLEXIBLE_USE_MPI)
    # use the same number of ranks as in AutoPas tests
    if (CMAKE_VERSION VERSION_GREATER_EQUAL 3.29)
        set_property(TARGET mdFlexTests PROPERTY TEST_LAUNCHER ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${AUTOPAS_TESTS_NUM_MPI_RANKS})
    else ()
        set_property(TARGET mdFlexTests PROPERTY CROSSCOMPILING_EMULATOR ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${AUTOPAS_TESTS_NUM_MPI_RANKS})
    endif ()
endif ()

# this cmake module was only introduced in 3.10
include(GoogleTest)
# more robust, queries the compiled executable
gtest_discover_tests(
        mdFlexTests TEST_PREFIX "mdFlexTests/"
        # Use PRE_TEST discovery mode to avoid running MPI executable during build
        # This prevents SIGPIPE errors in CI when sanitizers are enabled
        DISCOVERY_MODE PRE_TEST
        PROPERTIES
            ENVIRONMENT "${LSAN_OPTIONS_STR}"
)
