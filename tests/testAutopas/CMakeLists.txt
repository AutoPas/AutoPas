file(
        GLOB_RECURSE
        MY_SRC
        "*.cpp"
        "*.h"
)

add_executable(runTests ${MY_SRC})

# Shared testing helpers live in tests/testingHelpers, so add the parent tests/ dir to the include path
# (headers are included as "testingHelpers/...").
target_include_directories(runTests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/..)

target_compile_definitions(runTests PRIVATE)

target_link_libraries(
        runTests
        $<$<BOOL:${AUTOPAS_ENABLE_COVERAGE}>:gcov>
        autopas
        molecularDynamicsLibrary
        gmock # gmock includes the gtest target, so we don't need it here.
        Eigen3 # Eigen3 is needed for the tests, but normally not required when using AutoPas.
)

autopas_add_gtest_target(TARGET runTests PREFIX "testAutopas" MAX_SHARDS 16)
