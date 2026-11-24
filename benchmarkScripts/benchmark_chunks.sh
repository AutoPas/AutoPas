#!/bin/bash

cube_sizes=(1000 5000 10000 50000 100000 200000 500000 1000000)
team_sizes=(1 4 8 16 32 64 96 128 192 256)
vector_sizes=(1 4 8 16 32 64 96 128 192 256)

for size in "${cube_sizes[@]}"; do
  for team in "${team_sizes[@]}"; do
    for vector in "${vector_sizes[@]}"; do
      product=$((team * vector))
      if (( product < 64 || product > 1024 )); then
        continue
      fi
      CUDA_VISIBLE_DEVICES=1 OMP_NUM_THREADS=16 LD_LIBRARY_PATH=/nfs/c3po/software/stack/spack/opt/spack/linux-x86_64/llvm-19.1.7-pq6enok46zzhaf2ocw3yibl2fwp76pup/lib/x86_64-unknown-linux-gnu:$LD_LIBRARY_PATH OMP_PROC_BIND=spread OMP_PLACES=threads ./build-cuda/examples/md-flexible/md-flexible --yaml-filename ./build-cuda/examples/md-flexible/CubeKokkos_${size}.yaml --traversal ds_kokkos_chunks --kokkos-team-size ${team} --kokkos-chunk-size ${team} --iterations 10 --kokkos-vector-size ${vector} --no-progress-bar > ./benchmarkOutput/Chunks/Benchmark_CubeKokkos_${size}_Chunks_${team}_${team}_${vector}.txt
    done
  done
done