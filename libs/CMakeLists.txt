# Dependencies needed by the main library target
include(autopas_spdlog)
include(autopas_eigen)
include(autopas_pmt)
include(autopas_highway)

add_subdirectory(fake-dlclose EXCLUDE_FROM_ALL)
# the other libraries in this folder are needed from elsewhere (examples, test, ...)
