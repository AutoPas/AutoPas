# CMake Options Reference

This page summarizes the main user- and developer-facing CMake options in AutoPas.
For the complete, live list of options and descriptions in your configured build directory, run:

```bash
cmake -LH .        # print all non-advanced cached options with help strings
cmake -LAH .       # include advanced options (e.g., *_ForceBundled)
ccmake .           # interactive terminal UI
```

See [Building AutoPas](Building.md) for detailed explanations of compiler selection, target architecture flags, energy measurements, and bundled dependencies.

---

## Core Build & Targets

| Option | Default | Description |
| :--- | :--- | :--- |
| `CMAKE_BUILD_TYPE` | `Release` *(standalone)* | Build configuration (`Debug`, `Release`, `RelWithDebInfo`, `MinSizeRel`). Set automatically to `Release` only for standalone builds. |
| `AUTOPAS_STANDALONE_BUILD` | `ON` *(top-level)* / `OFF` *(embedded)* | Automatically detected (`AUTOPAS_SOURCE_DIR == CMAKE_SOURCE_DIR`). Controls defaults for developer targets (`AUTOPAS_BUILD_TESTS`, `AUTOPAS_BUILD_EXAMPLES`, `AUTOPAS_FORMATTING_TARGETS`, `AUTOPAS_TARGET_ARCH`, `AUTOPAS_USE_FAST_LINKER`). |
| `AUTOPAS_BUILD_TESTS` | `AUTOPAS_STANDALONE_BUILD` | Build GoogleTest unit/integration test suites (`runTests`, `runMPITests`, etc.). |
| `AUTOPAS_BUILD_EXAMPLES` | `AUTOPAS_STANDALONE_BUILD` | Build example applications (`md-flexible`, `sph`, `sph-mpi`, etc.). |
| `AUTOPAS_BUILD_TOOLS` | `OFF` | Build stand-alone tools in `tools/` (`ruleChecker`, `tuningLogToSQL`). |
| `AUTOPAS_BUILD_TARGET_DOC` | `AUTOPAS_STANDALONE_BUILD` | Add Doxygen documentation targets (`doc_doxygen`, `doc_doxygen_md-flexible`). |
| `AUTOPAS_BUILD_MD_LIBRARY` | `AUTOPAS_STANDALONE_BUILD` or `AUTOPAS_BUILD_TESTS` or `AUTOPAS_BUILD_EXAMPLES` | Build `applicationLibrary/molecularDynamics` (LJ / ATM functors and particles). |
| `AUTOPAS_BUILD_SPH_LIBRARY` | `AUTOPAS_STANDALONE_BUILD` or `AUTOPAS_BUILD_EXAMPLES` | Build `applicationLibrary/sph`. |
| `AUTOPAS_BUILD_NEIGHBOR_IDENTIFICATION_LIBRARY` | `AUTOPAS_STANDALONE_BUILD` | Build `applicationLibrary/neighborIdentification`. |
| `AUTOPAS_FORMATTING_TARGETS` | `AUTOPAS_STANDALONE_BUILD` | Add `clang-format` / `cmake-format` helper targets. |

---

## Parallelism, Vectorization & Features

| Option | Default | Description |
| :--- | :--- | :--- |
| `AUTOPAS_OPENMP` | `ON` | Enable OpenMP shared-memory parallelism. |
| `AUTOPAS_INTERNODE_TUNING` | `OFF` | Enable distributed MPI auto-tuning (`mpi-divide-and-conquer` strategy). Requires MPI. |
| `AUTOPAS_USE_AUTOVEC` | `ON` | Enable SIMD vectorization (`PUBLIC`). Setting `OFF` passes `-fno-tree-vectorize` / `-fno-vectorize` / `-no-vec` to AutoPas and linking targets. |
| `AUTOPAS_TARGET_ARCH` | `native` *(standalone)* / `""` *(embedded/cross)* | Value for `-march=<arch>` added `PUBLIC` when `AUTOPAS_USE_AUTOVEC=ON` (e.g., `native`, `x86-64-v3`, `sapphirerapids`). Empty leaves `-march` to the toolchain or `CMAKE_CXX_FLAGS`. |
| `AUTOPAS_ENABLE_FAST_MATH` | `OFF` | Pass `-ffast-math` (GCC/Clang) or relax Intel FP model for extra auto-vectorization. **Warning:** may cause numerical issues or particle loss; use with care. |
| `AUTOPAS_ENABLE_DYNAMIC_CONTAINERS` | `ON` | Enable dynamic neighbor-list rebuilding based on particle displacement (`verletSkin / 2`). See [Container Interface Model](ContainerInterfaceModel.md#dynamic-rebuilding). |
| `AUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING` | `OFF` | Enable `rule-based-tuning` and `fuzzy-tuning` strategies (compiles/links `antlr4cpp`). See [Building AutoPas](Building.md#rules-based-tuning-fuzzy-tuning). |
| `AUTOPAS_ENABLE_ENERGY_MEASUREMENTS` | `OFF` | Enable energy measurement and tuning via PMT (Linux). See [Building AutoPas](Building.md#energy-measurements-and-tuning). |
| `PMT_BUILD_RAPL` | `ON` *(when energy enabled)* | Build Intel RAPL energy sensor backend (forced `ON` when `AUTOPAS_ENABLE_ENERGY_MEASUREMENTS=ON`). |
| `PMT_BUILD_LIKWID` | `OFF` | Build LIKWID energy sensor backend (requires a system LIKWID installation). |

---

## Logging

See [Logging](Logging.md) for details on each logger's output format.

| Option | Default | Description |
| :--- | :--- | :--- |
| `AUTOPAS_MIN_LOG_LVL` | `INFO` | Finest `AutoPasLog` level compiled in (`TRACE`, `DEBUG`, `INFO`, `WARN`, `ERROR`, `CRITICAL`, `OFF`). Recompile with `DEBUG` or `TRACE` to see finer runtime logs. |
| `AUTOPAS_COLORED_LOGGING` | `OFF` | Print ANSI-colored log output (`cout`/`cerr`). |
| `AUTOPAS_LOG_ALL` | `OFF` | Convenience flag enabling all six CSV loggers below simultaneously. |
| `AUTOPAS_LOG_ITERATIONS` | `OFF` | Enable `IterationLogger` (per-iteration config, rebuild/traversal timings, optional energy). |
| `AUTOPAS_LOG_TUNINGDATA` | `OFF` | Enable `TuningDataLogger` (raw tuning samples and smoothed evidence). |
| `AUTOPAS_LOG_TUNINGRESULTS` | `OFF` | Enable `TuningResultLogger` (selected optimum per tuning phase). |
| `AUTOPAS_LOG_PREDICTIONS` | `OFF` | Enable `PredictionLogger` (predictions from `predictive-tuning`). |
| `AUTOPAS_LOG_LIVEINFO` | `OFF` | Enable `LiveInfoLogger` (domain statistics gathered per iteration). |
| `AUTOPAS_LOG_FLOPS` | `OFF` | Enable `FLOPLogger` (useful FLOP count and cutoff hit rate). |

---

## Dependencies

By default, AutoPas prefers parent-provided or system-installed dependencies before falling back to bundled copies in `libs/`.

| Option | Default | Description |
| :--- | :--- | :--- |
| `AUTOPAS_FORCE_ALL_BUNDLED` | `OFF` | Ignore all provided/system installations and always build bundled copies in `libs/`. |
| `<lib>_ForceBundled` | `OFF` | Force bundled copy for a single library (`spdlog`, `Eigen3`, `highway`, `googletest`, `yaml-cpp`, `antlr4cpp`, `benchmark`). Marked as advanced in `ccmake`. |

---

## `md-flexible` Example Options

These options apply when `AUTOPAS_BUILD_EXAMPLES=ON` (see also [`examples/md-flexible/README.md`](https://github.com/AutoPas/AutoPas/blob/master/examples/md-flexible/README.md)).

| Option | Default | Description |
| :--- | :--- | :--- |
| `MD_FLEXIBLE_MODE` | `SINGLESITE` | Molecule model (`SINGLESITE` or `MULTISITE`). |
| `MD_FLEXIBLE_USE_MPI` | `OFF` | Enable MPI domain decomposition in `md-flexible`. |
| `MD_FLEXIBLE_FUNCTOR_HWY` | `ON` | Compile portable Google Highway SIMD Lennard-Jones functor (`lj-hwy`, single-site). |
| `MD_FLEXIBLE_FUNCTOR_ATM_AUTOVEC` | `OFF` | Compile 3-body Axilrod-Teller-Muto functor (`axilrod-teller-muto`, single-site). **Must be `ON` to run 3-body YAML configs like `3BodyTest.yaml`.** |
| `MD_FLEXIBLE_FUNCTOR_AUTOVEC` | `OFF` | Compile auto-vectorized Lennard-Jones functor (`lj`). |
| `MD_FLEXIBLE_FUNCTOR_AVX` | `OFF` | Compile x86 AVX Lennard-Jones functor (`lj-avx`, single-site). |
| `MD_FLEXIBLE_FUNCTOR_SVE` | `OFF` | Compile ARM SVE Lennard-Jones functor (`lj-sve`, single-site). |
| `MD_FLEXIBLE_CALC_GLOBALS` | `OFF` | Compile functors with global energy/virial accumulation and LJ potential shift enabled. |
| `MD_FLEXIBLE_ENABLE_ALLLBL` | `OFF` | Enable external ALL load-balancing library (downloads at configure time if not installed). |

---

## Developer, Profiling & Sanitizers

| Option | Default | Description |
| :--- | :--- | :--- |
| `CCACHE` | `OFF` | Use `ccache` as `CMAKE_CXX_COMPILER_LAUNCHER` and `CMAKE_C_COMPILER_LAUNCHER` if installed. |
| `AUTOPAS_USE_FAST_LINKER` | `AUTOPAS_STANDALONE_BUILD` | Automatically use `mold` or `lld` (`-fuse-ld=...`) with GCC/Clang if installed and supported; falls back silently to the default linker. |
| `AUTOPAS_GTEST_SHARDS` | `0` | If `> 0`, register up to this many GTest shard tests per target in CTest (capped per target) instead of per-test `gtest_discover_tests()`. `0` keeps per-test discovery for IDEs. |
| `AUTOPAS_COMPILE_TIME_PROFILING` | `OFF` | Add `-ftime-trace` on Clang (writes per-TU JSON flame graphs for `chrome://tracing`) or `-ftime-report` on GCC (prints compiler timing reports to stderr). |
| `AUTOPAS_ENABLE_ADDRESS_SANITIZER` | `OFF` | Enable AddressSanitizer (`ASan`) compiler and linker flags. |
| `AUTOPAS_ENABLE_MEMORY_SANITIZER` | `OFF` | Enable MemorySanitizer (`MSan`) compiler and linker flags. |
| `AUTOPAS_ENABLE_THREAD_SANITIZER` | `OFF` | Enable ThreadSanitizer (`TSan`) compiler and linker flags. |
| `AUTOPAS_ENABLE_CLANG_TIDY` | `OFF` | Run `clang-tidy` automatically during compilation. |
| `AUTOPAS_ENABLE_COVERAGE` | `OFF` | Enable LCOV code coverage target (`make coverage`; requires GCC, `CMAKE_BUILD_TYPE=Debug`, `AUTOPAS_BUILD_TESTS=ON`, and LCOV >= 2.0). |
| `FORCE_COLORED_OUTPUT` | `OFF` | Force ANSI-colored compiler diagnostics (GCC/Clang). |

---

## Related Files and Folders
- `CMakeLists.txt`
- `cmake/modules/`
- `examples/md-flexible/CMakeLists.txt`
