#!/bin/bash

cube_sizes=(1000 5000 10000 50000 100000 200000 500000 1000000)
team_sizes=(64 96 128 192 256)

for size in "${cube_sizes[@]}"; do
  for teams in "${team_sizes[@]}"; do
    CUDA_VISIBLE_DEVICES=1 OMP_NUM_THREADS=16 LD_LIBRARY_PATH=/nfs/c3po/software/stack/spack/opt/spack/linux-x86_64/llvm-19.1.7-pq6enok46zzhaf2ocw3yibl2fwp76pup/lib/x86_64-unknown-linux-gnu:$LD_LIBRARY_PATH OMP_PROC_BIND=spread OMP_PLACES=threads ./build-cuda/examples/md-flexible/md-flexible --yaml-filename ./build-cuda/examples/md-flexible/CubeKokkos_${size}.yaml --traversal ds_kokkos_teams --kokkos-team-size ${teams} --iterations 10 --no-progress-bar > ./benchmarkOutput/Teams/Benchmark_CubeKokkos_${size}_Teams_${teams}.txt
  done
done