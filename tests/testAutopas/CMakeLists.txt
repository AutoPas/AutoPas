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

target_link_libraries(
        runTests
        PRIVATE
        $<$<BOOL:${AUTOPAS_ENABLE_COVERAGE}>:gcov>
        autopas
        molecularDynamicsLibrary
        gmock # gmock includes the gtest target, so we don't need it here.
)

autopas_add_gtest_target(TARGET runTests PREFIX "testAutopas" MAX_SHARDS 128)
