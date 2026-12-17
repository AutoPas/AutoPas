# Optional Sphinx documentation target (requires sphinx-build + docs/requirements.txt)
set(AUTOPAS_BUILD_SPHINX_DOC_DOC "Create \"doc_sphinx\" target (requires Sphinx and docs/requirements.txt)")
option_conditional(AUTOPAS_BUILD_SPHINX_DOC
        ${AUTOPAS_BUILD_SPHINX_DOC_DOC}
        AUTOPAS_STANDALONE_BUILD
)

if (NOT AUTOPAS_BUILD_SPHINX_DOC)
    return()
endif ()

find_program(SPHINX_EXECUTABLE
        NAMES sphinx-build
        DOC "Path to sphinx-build executable"
)

if (SPHINX_EXECUTABLE)
    set(SPHINX_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/docs")
    set(SPHINX_BUILD_DIR "${CMAKE_CURRENT_BINARY_DIR}/doc_sphinx")
    set(SPHINX_DOCTREE_DIR "${CMAKE_CURRENT_BINARY_DIR}/doc_sphinx_doctrees")

    option(AUTOPAS_SPHINX_WERROR "Treat Sphinx warnings as errors when building doc_sphinx" OFF)
    set(SPHINX_FLAGS "")
    if (AUTOPAS_SPHINX_WERROR)
        list(APPEND SPHINX_FLAGS -W --keep-going)
    endif ()

    set(SPHINX_ENV_VARS "")
    set(SPHINX_DEPENDS "")
    if (TARGET doc_doxygen)
        list(APPEND SPHINX_ENV_VARS "AUTOPAS_DOXYGEN_XML_DIR=${CMAKE_CURRENT_BINARY_DIR}/doc_doxygen/xml")
        list(APPEND SPHINX_DEPENDS doc_doxygen)
    endif ()

    add_custom_target(
            doc_sphinx
            COMMAND ${CMAKE_COMMAND} -E env ${SPHINX_ENV_VARS}
            ${SPHINX_EXECUTABLE} -b html -d "${SPHINX_DOCTREE_DIR}" ${SPHINX_FLAGS}
            "${SPHINX_SOURCE_DIR}" "${SPHINX_BUILD_DIR}"
            DEPENDS ${SPHINX_DEPENDS}
            WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
            COMMENT "Generating HTML documentation with Sphinx into ${SPHINX_BUILD_DIR}"
            VERBATIM
    )

    message(STATUS "Sphinx - Configured (${SPHINX_EXECUTABLE})")
else ()
    message(STATUS "Sphinx - sphinx-build not found; skipping doc_sphinx target (install docs/requirements.txt to enable)")
    set(AUTOPAS_BUILD_SPHINX_DOC OFF CACHE BOOL ${AUTOPAS_BUILD_SPHINX_DOC_DOC} FORCE)
endif ()
