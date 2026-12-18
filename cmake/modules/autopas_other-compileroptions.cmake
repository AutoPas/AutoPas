# needed for GCC to vectorize LJFunctor.SoAFunctor
option(
    AUTOPAS_ENABLE_FAST_MATH "Sets --ffast-math which is needed for gcc to vectorize efficiently" OFF
)
if (AUTOPAS_ENABLE_FAST_MATH)
    message(
        WARNING
            "Fast-Math might cause particle loss! Only use this if you know what you are doing!"
    )
endif ()

option(
    AUTOPAS_COMPILE_TIME_PROFILING "Sets clang's -ftime-trace or gcc's -ftime-report" OFF
)

option_conditional(
    AUTOPAS_USE_FAST_LINKER
    "Use a fast linker (mold or lld) if available to speed up linking"
    AUTOPAS_STANDALONE_BUILD
)
if (AUTOPAS_USE_FAST_LINKER)
    if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
        include(CheckLinkerFlag)
        find_program(AUTOPAS_MOLD_LINKER mold)
        find_program(AUTOPAS_LLD_LINKER NAMES ld.lld lld)
        if (AUTOPAS_MOLD_LINKER)
            check_linker_flag(CXX "-fuse-ld=mold" AUTOPAS_COMPILER_SUPPORTS_MOLD)
        endif ()
        if (NOT AUTOPAS_COMPILER_SUPPORTS_MOLD AND AUTOPAS_LLD_LINKER)
            check_linker_flag(CXX "-fuse-ld=lld" AUTOPAS_COMPILER_SUPPORTS_LLD)
        endif ()
        if (AUTOPAS_COMPILER_SUPPORTS_MOLD)
            message(STATUS "Using fast linker: mold (${AUTOPAS_MOLD_LINKER})")
            add_link_options("-fuse-ld=mold")
        elseif (AUTOPAS_COMPILER_SUPPORTS_LLD)
            message(STATUS "Using fast linker: lld (${AUTOPAS_LLD_LINKER})")
            add_link_options("-fuse-ld=lld")
        else ()
            message(STATUS "No supported fast linker (mold/lld) found; using default system linker.")
        endif ()
    endif ()
endif ()

# autopas requires c++20.
target_compile_features(autopas PUBLIC cxx_std_20)

target_compile_options(
    autopas
    PUBLIC
        # Needed to vectorize sqrt()
        -fno-math-errno
        # fast math for better vectorization
        $<$<AND:$<BOOL:${AUTOPAS_ENABLE_FAST_MATH}>,$<OR:$<CXX_COMPILER_ID:GNU>,$<CXX_COMPILER_ID:Clang>>>:-ffast-math>
        # compiler profiling
        $<$<AND:$<BOOL:${AUTOPAS_COMPILE_TIME_PROFILING}>,$<CXX_COMPILER_ID:GNU>>:-ftime-report>
        $<$<AND:$<BOOL:${AUTOPAS_COMPILE_TIME_PROFILING}>,$<CXX_COMPILER_ID:Clang>>:-ftime-trace>
        # Clang: set OpenMP version to 4.5
        $<$<CXX_COMPILER_ID:Clang>:-fopenmp-version=45>
        # INTEL: per default fast math is on. Disable via fp-model precise
        $<$<AND:$<NOT:$<BOOL:${AUTOPAS_ENABLE_FAST_MATH}>>,$<CXX_COMPILER_ID:Intel>>:-fp-model
        precise>
        # Warnings:
    PRIVATE
        # no warnings for intel because it's mainly spam, but we disable one, because of a compiler
        # bug:
        # https://software.intel.com/en-us/forums/intel-c-compiler/topic/814098
        $<$<CXX_COMPILER_ID:Intel>:-wd13212>
        $<$<CXX_COMPILER_ID:GNU>:
        -Wsuggest-override
        -Wall
        -Wno-unused-variable
        -Wno-unused-function
        -Winline
        >
        $<$<CXX_COMPILER_ID:Clang>:
        -Wall
        -Wextra
        -Wno-unused-parameter     # triggered by functions with disabled bodies
        >
        # @TODO clean up code with -Weffc++
)

message(STATUS "fno-math-errno set. This is needed to vectorize, e.g., sqrt().")
