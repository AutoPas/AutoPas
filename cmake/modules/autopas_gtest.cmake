# Gets googletest by (in order of priority): reusing targets a parent project provides, an installed
# version via find_package, or the bundled 1.17.0 copy in libs/googletest.
# Set googletest_ForceBundled=ON to force bundled.
option(googletest_ForceBundled "Ignore any provided/installed googletest and always use the bundled copy." OFF)
mark_as_advanced(googletest_ForceBundled)

if (NOT googletest_ForceBundled AND NOT AUTOPAS_FORCE_ALL_BUNDLED)
    set(expectedVersion 1.17.0)
    # Path 1: reuse a googletest a parent project already defined.
    # AutoPas's tests link gmock, which pulls in gtest, so gmock is what has to be there.
    if (TARGET gmock OR TARGET GTest::gmock)
        message(STATUS "AutoPas: Reusing googletest provided by parent project")
        autopas_warn_if_parent_version_too_old(googletest GTest ${expectedVersion} gmock GTest::gmock)
        set(googletestResolved TRUE)
    elseif (TARGET gtest OR TARGET GTest::gtest)
        # A parent project provides gtest but not gmock. We cannot use an installed or bundled googletest to add gmock
        # without that pulling in a conflicting gtest, so we fail.
        message(
            FATAL_ERROR
                "A parent project provides gtest but no gmock, which AutoPas's tests link. Build its googletest with BUILD_GMOCK=ON, or set AUTOPAS_BUILD_TESTS=OFF."
        )
    else ()
        # Path 2: installed version
        find_package(GTest ${expectedVersion} QUIET)
        if (GTest_FOUND)
            message(STATUS "gtest - using installed version ${GTest_VERSION}")
            autopas_promote_global(GTest::gtest)
            autopas_promote_global(GTest::gmock)
            set(googletestResolved TRUE)
        else ()
            message(STATUS "gtest - no installed version >= ${expectedVersion} found; using bundled copy")
        endif ()
    endif ()
else ()
    autopas_error_if_forced_bundled_collides(googletest googletest_ForceBundled gmock GTest::gmock gtest GTest::gtest)
endif ()

if (NOT googletestResolved)
    message(STATUS "gtest - using bundled version 1.17.0")
    find_package(Threads REQUIRED)

    option(INSTALL_GTEST "" OFF)

    # hide options from ccmake
    mark_as_advanced(
            BUILD_GMOCK
            INSTALL_GTEST
            GTEST_HAS_ABSL  # Only relevant when also using the Abseil library, which we don't.
    )

    # Prevent overriding the parent project's compiler/linker settings on Windows.
    # => Compiles gtest with correct mt(d)/md(d)
    set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)

    # EXCLUDE_FROM_ALL, such that gtest is not built by default (target `all`).
    add_subdirectory(${AUTOPAS_SOURCE_DIR}/libs/googletest ${CMAKE_CURRENT_BINARY_DIR}/googletest EXCLUDE_FROM_ALL)
endif ()

# googletest names its targets `gtest` and `gmock`, whereas an installed version only provides them
# namespaced. AutoPas's tests link the plain names, so make both names resolve to the same libraries.
autopas_alias_dependency(gtest GTest::gtest)
autopas_alias_dependency(gmock GTest::gmock)

# The installed package may have been built without gmock, as may the bundled copy if BUILD_GMOCK was
# turned off. Either way, AutoPas's tests cannot be built.
if (NOT TARGET gmock)
    message(
        FATAL_ERROR
            "The googletest used by AutoPas provides no gmock target, which AutoPas's tests link. Build it with BUILD_GMOCK=ON, or set AUTOPAS_BUILD_TESTS=OFF."
    )
endif ()

set(AUTOPAS_GTEST_SHARDS
    0
    CACHE STRING
    "If > 0, register up to this many GTest shard tests per target in CTest instead of per-test discovery (0 keeps per-test discovery for IDEs)."
)
if (NOT AUTOPAS_GTEST_SHARDS MATCHES "^[0-9]+$")
    message(
        FATAL_ERROR
            "AUTOPAS_GTEST_SHARDS must be a non-negative integer (got '${AUTOPAS_GTEST_SHARDS}')."
    )
endif ()

include(GoogleTest)

# Registers a GoogleTest executable with CTest.
# - When AUTOPAS_GTEST_SHARDS == 0 (default): uses gtest_discover_tests() for per-test IDE integration.
# - When AUTOPAS_GTEST_SHARDS > 0: registers up to min(AUTOPAS_GTEST_SHARDS, MAX_SHARDS) CTest shard entries using
#   GTEST_TOTAL_SHARDS / GTEST_SHARD_INDEX, avoiding per-test process startup and PRE_TEST discovery overhead.
function(autopas_add_gtest_target)
    cmake_parse_arguments(ARG "" "TARGET;PREFIX;MAX_SHARDS" "" ${ARGN})
    if (NOT ARG_TARGET)
        message(FATAL_ERROR "autopas_add_gtest_target: TARGET is required.")
    endif ()
    if (ARG_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "autopas_add_gtest_target: unexpected arguments: ${ARG_UNPARSED_ARGUMENTS}")
    endif ()
    if (NOT ARG_PREFIX)
        set(ARG_PREFIX "${ARG_TARGET}")
    endif ()
    if (NOT ARG_MAX_SHARDS)
        set(ARG_MAX_SHARDS 16)
    endif ()

    if (AUTOPAS_GTEST_SHARDS GREATER 0)
        set(num_shards ${AUTOPAS_GTEST_SHARDS})
        if (num_shards GREATER ARG_MAX_SHARDS)
            set(num_shards ${ARG_MAX_SHARDS})
        endif ()
        math(EXPR last_shard "${num_shards} - 1")
        foreach (shard_idx RANGE 0 ${last_shard})
            set(shard_dir "${CMAKE_CURRENT_BINARY_DIR}/${ARG_TARGET}_shard_${shard_idx}")
            file(MAKE_DIRECTORY "${shard_dir}")
            set(test_name "${ARG_PREFIX}/shard_${shard_idx}")
            add_test(
                NAME "${test_name}"
                COMMAND ${ARG_TARGET} --gtest_brief=1
                WORKING_DIRECTORY "${shard_dir}"
            )
            set(shard_env "GTEST_TOTAL_SHARDS=${num_shards};GTEST_SHARD_INDEX=${shard_idx}")
            if (LSAN_OPTIONS_STR)
                list(APPEND shard_env "${LSAN_OPTIONS_STR}")
            endif ()
            set_tests_properties("${test_name}" PROPERTIES ENVIRONMENT "${shard_env}")
        endforeach ()
    else ()
        set(discover_props)
        if (LSAN_OPTIONS_STR)
            set(discover_props PROPERTIES ENVIRONMENT "${LSAN_OPTIONS_STR}")
        endif ()
        gtest_discover_tests(
            ${ARG_TARGET}
            TEST_PREFIX "${ARG_PREFIX}/"
            # Use PRE_TEST discovery mode to avoid running executables during build
            # This prevents SIGPIPE errors in CI when MPI and sanitizers are enabled
            DISCOVERY_MODE PRE_TEST
            DISCOVERY_TIMEOUT 60
            ${discover_props}
        )
    endif ()
endfunction()
