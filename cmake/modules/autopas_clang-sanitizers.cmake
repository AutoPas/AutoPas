option(AUTOPAS_ENABLE_ADDRESS_SANITIZER "Adds address sanitizer compiler and linker flags" OFF)
option(AUTOPAS_ENABLE_MEMORY_SANITIZER "Adds memory sanitizer compiler and linker flags" OFF)
option(AUTOPAS_ENABLE_THREAD_SANITIZER "Adds thread sanitizer compiler and linker flags" OFF)

if (
    AUTOPAS_ENABLE_ADDRESS_SANITIZER
    OR AUTOPAS_ENABLE_MEMORY_SANITIZER
    OR AUTOPAS_ENABLE_THREAD_SANITIZER
)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fno-omit-frame-pointer")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -fno-omit-frame-pointer")
    set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -fno-omit-frame-pointer")
else ()
    message(STATUS "clang sanitizers disabled")
endif ()

if (AUTOPAS_ENABLE_ADDRESS_SANITIZER)
    message(STATUS "ADDRESS SANITIZER ENABLED!!!")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fsanitize=address")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -fsanitize=address")
    set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -fsanitize=address")
    set(LSAN_OPTIONS_STR "LSAN_OPTIONS=suppressions=${AUTOPAS_SOURCE_DIR}/.lsanIgnoreList.txt ignore_noninstrumented_modules=1")
else ()
    message(STATUS "ADDRESS SANITIZER DISABLED")
endif ()

if (AUTOPAS_ENABLE_MEMORY_SANITIZER)
    message(STATUS "MEMORY SANITIZER ENABLED!!!")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fsanitize=memory")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -fsanitize=memory")
    set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -fsanitize=memory")
else ()
    message(STATUS "MEMORY SANITIZER DISABLED")
endif ()

if (AUTOPAS_ENABLE_THREAD_SANITIZER)
    message(STATUS "THREAD SANITIZER ENABLED!!!")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fsanitize=thread")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -fsanitize=thread")
    set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -fsanitize=thread")
else ()
    message(STATUS "THREAD SANITIZER DISABLED")
endif ()
