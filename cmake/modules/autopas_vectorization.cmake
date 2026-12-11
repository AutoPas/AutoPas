option(
    AUTOPAS_USE_AUTOVEC
    "Enable generation of SIMD vector instructions. OFF disables auto-vectorization (PUBLIC, i.e. also in code linking AutoPas)."
    ON
)

# Target architecture for -march. Default to the build host only for standalone, non-cross builds.
# When AutoPas is embedded in another project, the ISA must be chosen once for the whole build by
# the application (toolchain file or CMAKE_CXX_FLAGS), so AutoPas does not add any -march then.
if (DEFINED AUTOPAS_TARGET_ARCH)
    # Respect a value set by a parent project (normal or cache variable). Without this, CMake < 3.21
    # (CMP0126) would drop a normal variable on the first configure and cache the default instead.
    set(AUTOPAS_TARGET_ARCH_DEFAULT "${AUTOPAS_TARGET_ARCH}")
elseif (AUTOPAS_STANDALONE_BUILD AND NOT CMAKE_CROSSCOMPILING)
    set(AUTOPAS_TARGET_ARCH_DEFAULT "native")
else ()
    set(AUTOPAS_TARGET_ARCH_DEFAULT "")
endif ()
set(AUTOPAS_TARGET_ARCH
    "${AUTOPAS_TARGET_ARCH_DEFAULT}"
    CACHE
        STRING
        "Value for -march=<arch> added PUBLIC to autopas if AUTOPAS_USE_AUTOVEC=ON (e.g. native, x86-64-v3, sapphirerapids). Empty: AutoPas adds no -march and the toolchain file or CMAKE_CXX_FLAGS decide."
)
set_property(CACHE AUTOPAS_TARGET_ARCH PROPERTY STRINGS ";native")

if (AUTOPAS_USE_AUTOVEC)
    target_compile_options(
        autopas
        PUBLIC
            # OpenMP SIMD pragmas
            $<$<OR:$<CXX_COMPILER_ID:GNU>,$<CXX_COMPILER_ID:Clang>>:-fopenmp-simd>
            $<$<OR:$<CXX_COMPILER_ID:Intel>,$<CXX_COMPILER_ID:IntelLLVM>>:-qopenmp-simd>
    )

    if (NOT AUTOPAS_TARGET_ARCH STREQUAL "")
        message(STATUS "Vectorization enabled. Target architecture: ${AUTOPAS_TARGET_ARCH}")
        # PUBLIC because most kernels are header-only and the whole build must agree on one ISA.
        target_compile_options(autopas PUBLIC -march=${AUTOPAS_TARGET_ARCH})
    else ()
        message(STATUS "Vectorization enabled. Target architecture: not set by AutoPas, using CMAKE_CXX_FLAGS: \"${CMAKE_CXX_FLAGS}\"")
    endif ()
else ()
    message(STATUS "Vectorization disabled.")

    # PUBLIC on purpose: most of AutoPas (containers, traversals, functors) is header-only and is
    # compiled in the translation units of the code that links autopas.
    target_compile_options(
        autopas
        PUBLIC
            $<$<CXX_COMPILER_ID:GNU>:-fno-tree-vectorize>
            $<$<CXX_COMPILER_ID:Clang>:-fno-vectorize>
            $<$<CXX_COMPILER_ID:Intel>:-no-vec>
    )
endif ()
