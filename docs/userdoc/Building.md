# Building AutoPas

## Requirements
* CMake 3.18 or newer
* a CMake generator target (`make` is tested)
* a C++20 compiler (gcc13, clang17, and ~~icpc 2019~~ are tested)
* OpenMP (comes with GCC, for Clang you need `libomp`)

Optional:
* For `tuningLogToSQL`: `libsqlite3`
* For rule based tuning and fuzzy tuning: `pkg-config`. By default, rule based tuning and fuzzy tuning are disabled but can be enabled via the CMake 
(see [below](#rules-based-tuning-fuzzy-tuning))

There are a few more dependencies, however you don't need to install them because they come bundled with AutoPas.
See [libs/](/libs) for a complete list.

By default, AutoPas prefers a version provided by a parent project or installed on your system over the bundled copy.
To always use the bundled copy of one library, set `<LIBNAME>_ForceBundled=ON`, or set `AUTOPAS_FORCE_ALL_BUNDLED=ON` to do so for all of them.

The one exception is [ALL](https://gitlab.jsc.fz-juelich.de/SLMS/loadbalancing), an optional load balancer for
md-flexible that is not bundled. If you enable it with `MD_FLEXIBLE_ENABLE_ALLLBL=ON` and do not have it
installed, CMake downloads it at configure time, which requires network access.

## Build Instructions
Create a build directory and run the default CMake-based build workflow:
```bash
mkdir build
cd build
cmake ..    # Better: use the interactive version ccmake
cmake --build .
```
For a full table of available CMake flags and defaults, see the [CMake Options Reference](CMakeOptions.md).

### Faster Compilation
It is highly recommended to only build the target you need instead of all default targets. E.g.
The following CMake features are highly recommended to keep compile time and system load to the necessary minimum:
- Only build the target you need
- Use multiple threads for compilation.
  How many threads you should use depends on how many threads your CPU supports and how much RAM you have available.
- Clang tends to use significantly less RAM per thread, thus enabling more parallelism

Here is an example of a parallel compilation of the md-flexible example:
```bash
cmake --build . --target md-flexible --parallel 12
```

### Building the Stand-Alone Tools
The stand-alone tools in [tools/](/tools), namely `ruleChecker` and `tuningLogToSQL`, are not built by default.
They can be enabled via the CMake option:
```bash
cmake -DAUTOPAS_BUILD_TOOLS=ON ..
```
Note that `ruleChecker` additionally requires `AUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING=ON` and `tuningLogToSQL` requires `libsqlite3`.

### Enabling Kokkos Support
AutoPas is being extended with Kokkos-based GPU support for selected containers and traversals.

**Note**: The Kokkos support is still experimental and work in progress; the Kokkos-based containers
and traversals themselves are not yet available. Currently, only the build system integration and
the initialization wrappers `autopas::AutoPas_Kokkos_Init()` and `autopas::AutoPas_Kokkos_Finalize()`
are provided.

The Kokkos support can be enabled via the CMake option:
```bash
cmake -DAUTOPAS_ENABLE_KOKKOS=ON ..
```

AutoPas looks for a suitable Kokkos backend automatically, depending on which accelerator compilers
are available (CUDA, HIP, SYCL or OpenMP as fallback). The selection can be overridden explicitly,
e.g. with:
```bash
cmake -DKokkos_ENABLE_OPENMP=ON -DKokkos_ENABLE_CUDA=OFF ..
```

If you have a local Kokkos installation (version 5.1.1 or later), CMake will use it if it finds it.
Otherwise you might need to point to the local Kokkos installation directory explicitly with:
```bash
cmake -DKokkos_DIR={/path/to/your/kokkos/installation}/lib/cmake/Kokkos ..
```

If CMake cannot find a local Kokkos installation, it automatically fetches version 5.1.1 from GitHub
and builds it together with AutoPas. By default, Kokkos is then built for the machine it is compiled
on (`Kokkos_ARCH_NATIVE`). If no GPU is available during compilation (e.g. on a login node of a
cluster), the architecture has to be specified manually, e.g. with `-DKokkos_ARCH_AMPERE80=ON`.

When using Clang together with Kokkos, md-flexible currently requires:
```bash
cmake -DAUTOPAS_USE_AUTOVEC=OFF ..
```

### Enabling Rules-Based Tuning and Fuzzy Tuning
<a id="rules-based-tuning-fuzzy-tuning"></a>


Two of the possible tuning strategies of AutoPas, rules-based tuning and fuzzy-tuning, require the dependency `antlr4cpp`. This
is bundled with AutoPas, but can take some time to compile, if not already installed. 
As such, by default, rule based tuning is disabled, and `antlr4cpp` is not compiled.

Both tuning strategies can be enabled via the CMake option:
```bash
cmake -DAUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING=ON .. 
```

### Energy Measurements and Tuning

By default, AutoPas tunes for the best configuration according to runtime. For all Linux based systems, it is also possible to tune for the algorithm that consumes the least energy.
This is implemented via [PMT](https://git.astron.nl/RD/pmt) with customization carried out to remove performance overhead in energy measurements.
The changes with respect to parent repository can be found in `AutoPas/libs/patches/patch-file-pmt-for-autopas.patch`, and detail on the reason behind the changes can be found in the [bachelor's thesis](https://mediatum.ub.tum.de/doc/1760019/1760019.pdf) by Maximilian Praus.
In the current version, energy consumption can be measured via Intel's RAPL or with LIKWID.
By default, energy measurements are disabled (`OFF`).

To use energy tuning, energy measurements must be enabled using the CMake option:
```bash
cmake -DAUTOPAS_ENABLE_ENERGY_MEASUREMENTS=ON ..
```

When energy measurements are enabled, the RAPL sensor is set as the default sensor and is forcibly enabled by AutoPas (`PMT_BUILD_RAPL=ON`). However, other available sensors like `LIKWID` can also be used by compiling them with:
```bash
cmake -DAUTOPAS_ENABLE_ENERGY_MEASUREMENTS=ON -DPMT_BUILD_LIKWID=ON ..
```
Note that user must have `LIKWID` installed before enabling this option.
Additionally, an energy sensor used for measurement needs to be selected during runtime by specifying the option `energy-sensor` in the input file. 
The default is set to `rapl` and will be used when no option is specified. 
However, when multiple sensors are compiled, user can choose any of the available sensors by specifying the `energy-sensor` option.

#### RAPL Permissions
Energy measurements using Intel RAPL require read access to the system powercap files located at:
```bash
/sys/class/powercap/intel-rapl*
```
By default, these files are readable only by the root user and simulation need to be run with `sudo`. This is not ideal.
For example, running MPI applications with `sudo` is strongly discouraged, the recommended workaround is to adjust the permissions of the RAPL files once prior to running the simulation:
```bash
sudo chmod -R a+r /sys/class/powercap/intel-rapl*
```
This command grants read-only access to all users, allowing the simulation to access RAPL energy counters without requiring sudo.
However, these permission changes apply only until the next system reboot.
After a reboot, the command must be executed again unless a persistent [udev](https://linuxconfig.org/tutorial-on-how-to-write-basic-udev-rules-in-linux) rule is configured.

**Note**: On most Linux clusters, such persistent configuration is typically not required, as system administrators already provide user-level access to RAPL counters.

### Select a Non-Default Compiler
If you want to use a different compiler than your system default, change the `CC` and `CXX` environment variables during initial configuration AND building:
```bash
CC=clang CXX=clang++ cmake ..
CC=clang CXX=clang++ cmake --build .
```

This assumes `clang` and `clang++` is in your search path.
Otherwise, specify the full path e.g. `/usr/bin/clang` or wherever your clang is kept.

Explicitly selecting the compiler is very often especially important when compiling on a cluster!

### Target Architecture and Vectorization
The CMake option `AUTOPAS_TARGET_ARCH` sets the `-march=<arch>` flag that AutoPas adds to the `autopas` target.
The flag is `PUBLIC`, so it also applies to all code that links against AutoPas, because most kernels are header-only and the whole build must target one instruction set.

* Default for standalone builds that are not cross-compiled: `native`, i.e. the CPU of the build machine.
* Default when AutoPas is embedded in another project (`add_subdirectory` / `FetchContent`) or cross-compiled: empty.
* Empty: AutoPas adds no `-march` flag. The architecture is decided by the toolchain file or `CMAKE_CXX_FLAGS`.
* Any other value is passed on as is, e.g.:
```bash
cmake -DAUTOPAS_TARGET_ARCH=x86-64-v3 ..                    # portable binary for Haswell and newer
CXXFLAGS="-mavx2 -mfma" cmake -DAUTOPAS_TARGET_ARCH= ..     # flags only from CXXFLAGS
```

Use an explicit value or the empty value when the build machine differs from the machine that runs the code, e.g. when compiling on a cluster login node.
Applications that embed AutoPas and want the old behavior can set `-DAUTOPAS_TARGET_ARCH=native`.

`AUTOPAS_TARGET_ARCH` only has an effect if `AUTOPAS_USE_AUTOVEC=ON` (default).
`AUTOPAS_USE_AUTOVEC=OFF` disables auto-vectorization (`-fno-tree-vectorize` / `-fno-vectorize` / `-no-vec`) for AutoPas and all code that links against it.

## Profiling Compilation Time 

AutoPas offers easy access to compiler-based compile-time profiling for GCC and Clang via the CMake option `AUTOPAS_COMPILE_TIME_PROFILING`.
This generates one `.json` file per compilation unit next to the generated object file deep in the build folder.
Chrome has a built-in tool for viewing these files as flame graphs.
It can be accessed through the URL `chrome://tracing`.

## Related Files and Folders
- `cmake/`
- `CMakeLists.txt`
- [CMake Options Reference](CMakeOptions.md)