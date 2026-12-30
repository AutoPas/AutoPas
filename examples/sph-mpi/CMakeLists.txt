if (NOT AUTOPAS_INCLUDE_MPI)
    message(STATUS "sph-main-mpi - MPI not included. Skipping!")
    return()
endif ()

file(
    GLOB_RECURSE
    MY_SRC
    "*.cpp"
    "*.h"
)

add_executable(sph-main-mpi ${MY_SRC})

target_link_libraries(sph-main-mpi PRIVATE SPHLibrary MPI::MPI_CXX)

# -----------------test-----------------
# add check for current target
# cmake-format: off
add_test(
    NAME sph-main-mpi.test
    COMMAND bash -o pipefail -c
        "\"$@\" | grep '^time step ' | tail -n 1 | grep -q '^time step 8('"
        _ ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 "$<TARGET_FILE:sph-main-mpi>"
    CONFIGURATIONS checkExamples checkExamplesMPI
)
# cmake-format: on
set_tests_properties(
    sph-main-mpi.test
    PROPERTIES
        ENVIRONMENT "${LSAN_OPTIONS_STR}"
        LABELS checkExamples
)

# add the executable to checkExamples as dependency
add_dependencies(checkExamples sph-main-mpi)
