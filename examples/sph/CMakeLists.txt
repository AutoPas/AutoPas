file(
    GLOB_RECURSE
    MY_SRC
    "*.cpp"
    "*.h"
)

add_executable(sph-main ${MY_SRC})

target_link_libraries(sph-main autopas SPHLibrary)

# -----------------test-----------------
# add check for current target
# cmake-format: off
add_test(
    NAME sph-main.test
    COMMAND bash -o pipefail -c
        "\"$@\" | grep '^time step ' | tail -n 1 | grep -q '^time step 6('"
        _ "$<TARGET_FILE:sph-main>" 80 0.012
    CONFIGURATIONS checkExamples
)
# cmake-format: on
set_tests_properties(sph-main.test PROPERTIES LABELS checkExamples)

# add the executable to checkExamples as dependency
add_dependencies(checkExamples sph-main)
