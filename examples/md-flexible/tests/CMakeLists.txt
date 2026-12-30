if (NOT AUTOPAS_BUILD_TESTS)
    message(STATUS "AUTOPAS_BUILD_TESTS is disabled. Not building MDFlex tests!")
    return()
endif ()
message(STATUS "mdflexTests - adding tests.")

file(
    GLOB_RECURSE
    MDFlexTest_SRC
    "./*.cpp"
    "./*.h"
)

add_executable(mdFlexTests ${MDFlexTest_SRC})

target_compile_definitions(
    mdFlexTests PRIVATE
    YAMLDIRECTORY=\"${AUTOPAS_SOURCE_DIR}/examples/md-flexible/tests/yamlTestFiles/\"
)

target_include_directories(
    mdFlexTests
    PRIVATE ${AUTOPAS_SOURCE_DIR}/tests/testingHelpers ${AUTOPAS_SOURCE_DIR}/tests/testAutopas
)

target_link_libraries(
    mdFlexTests
    PRIVATE
    md-flexible-core
    gmock
)

if (MD_FLEXIBLE_USE_MPI)
    # use the same number of ranks as in AutoPas tests
    if (CMAKE_VERSION VERSION_GREATER_EQUAL 3.29)
        set_property(TARGET mdFlexTests PROPERTY TEST_LAUNCHER ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${AUTOPAS_TESTS_NUM_MPI_RANKS})
    else ()
        set_property(TARGET mdFlexTests PROPERTY CROSSCOMPILING_EMULATOR ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${AUTOPAS_TESTS_NUM_MPI_RANKS})
    endif ()
    set(mdflex_max_shards 1)
else ()
    set(mdflex_max_shards 4)
endif ()

autopas_add_gtest_target(TARGET mdFlexTests PREFIX "mdFlexTests" MAX_SHARDS ${mdflex_max_shards})
