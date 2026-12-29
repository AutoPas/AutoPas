file(
    GLOB_RECURSE
    MY_SRC
    "*.cpp"
    "*.h"
)

message(STATUS "sph-main-mpi - searching for mpi...")
find_package(MPI)

if (NOT ${MPI_CXX_FOUND})
    message(STATUS "sph-main-mpi - MPI compiler NOT found. Skipping!")
    return()
else ()
    message(STATUS "sph-main-mpi - MPI compiler found: ${MPI_CXX_COMPILER}")
endif ()

add_executable(sph-main-mpi ${MY_SRC})

target_link_libraries(sph-main-mpi autopas SPHLibrary MPI::MPI_CXX)

# -----------------test-----------------
# add check for current target
# cmake-format: off
add_test(
    NAME sph-main-mpi.test
    COMMAND bash -o pipefail -c
        "\"$@\" | grep '^time step ' | tail -n 1 | grep -q '^time step 6('"
        _ ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 "$<TARGET_FILE:sph-main-mpi>" 80 0.012
    CONFIGURATIONS checkExamples checkExamplesMPI
)
# cmake-format: on
set_tests_properties(sph-main-mpi.test PROPERTIES LABELS checkExamples)

# add the executable to checkExamples as dependency
add_dependencies(checkExamples sph-main-mpi)
