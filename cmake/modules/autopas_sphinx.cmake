# Optional Sphinx documentation target (requires sphinx-build, doxygen, and docs/requirements.txt)
set(AUTOPAS_BUILD_SPHINX_DOC_DOC "Create \"doc_sphinx\" target (requires Sphinx, Doxygen, and docs/requirements.txt)")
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

# Breathe only needs Doxygen XML (HAVE_DOT = NO), so look up doxygen directly
# without requiring Graphviz/dot or AUTOPAS_BUILD_TARGET_DOC=ON.
if (NOT SPHINX_DOXYGEN_EXECUTABLE AND DOXYGEN_EXECUTABLE AND EXISTS "${DOXYGEN_EXECUTABLE}" AND NOT IS_DIRECTORY "${DOXYGEN_EXECUTABLE}")
    set(SPHINX_DOXYGEN_EXECUTABLE "${DOXYGEN_EXECUTABLE}" CACHE FILEPATH
            "Path to doxygen executable for Sphinx/Breathe XML generation")
else ()
    set(_sphinx_doxygen_hints "")
    if (DOXYGEN_EXECUTABLE)
        if (IS_DIRECTORY "${DOXYGEN_EXECUTABLE}")
            list(APPEND _sphinx_doxygen_hints "${DOXYGEN_EXECUTABLE}")
        else ()
            get_filename_component(_doxygen_dir "${DOXYGEN_EXECUTABLE}" DIRECTORY)
            if (_doxygen_dir)
                list(APPEND _sphinx_doxygen_hints "${_doxygen_dir}")
            endif ()
        endif ()
    endif ()
    find_program(SPHINX_DOXYGEN_EXECUTABLE
            NAMES doxygen
            HINTS ${_sphinx_doxygen_hints}
            DOC "Path to doxygen executable for Sphinx/Breathe XML generation"
    )
endif ()

if (SPHINX_EXECUTABLE AND SPHINX_DOXYGEN_EXECUTABLE)
    set(SPHINX_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/docs")
    set(SPHINX_BUILD_DIR "${CMAKE_CURRENT_BINARY_DIR}/doc_sphinx")
    set(SPHINX_DOCTREE_DIR "${CMAKE_CURRENT_BINARY_DIR}/doc_sphinx_doctrees")

    option(AUTOPAS_SPHINX_WERROR "Treat Sphinx warnings as errors when building doc_sphinx" OFF)
    set(SPHINX_FLAGS "")
    if (AUTOPAS_SPHINX_WERROR)
        list(APPEND SPHINX_FLAGS -W --keep-going)
    endif ()

    # Generate a lightweight XML-only Doxyfile scoped to AutoPas's public API headers
    # so doc_doxygen_xml builds in ~1s and Breathe only sees public inheritance relations
    # (leaving full internal docs & Graphviz diagrams to doc_doxygen).
    set(DOXY_MAIN_PAGE README.md)
    set(DOXYGEN_SPHINX_BASE "${CMAKE_CURRENT_BINARY_DIR}/Doxyfile_sphinx_base")
    configure_file("${CMAKE_CURRENT_SOURCE_DIR}/docs/Doxyfile.in" "${DOXYGEN_SPHINX_BASE}" @ONLY)

    set(DOXYGEN_XML_OUT "${CMAKE_CURRENT_BINARY_DIR}/Doxyfile_xml")
    set(DOXYGEN_XML_DIR "${CMAKE_CURRENT_BINARY_DIR}/doc_doxygen_xml")
    file(WRITE "${DOXYGEN_XML_OUT}"
            "@INCLUDE = \"${DOXYGEN_SPHINX_BASE}\"\n"
            "OUTPUT_DIRECTORY = \"${DOXYGEN_XML_DIR}\"\n"
            "INPUT = \"${CMAKE_CURRENT_SOURCE_DIR}/src/autopas/AutoPasDecl.h\" \\\n"
            "        \"${CMAKE_CURRENT_SOURCE_DIR}/src/autopas/particles/ParticleBase.h\" \\\n"
            "        \"${CMAKE_CURRENT_SOURCE_DIR}/src/autopas/particles/OwnershipState.h\" \\\n"
            "        \"${CMAKE_CURRENT_SOURCE_DIR}/src/autopas/baseFunctors/Functor.h\" \\\n"
            "        \"${CMAKE_CURRENT_SOURCE_DIR}/src/autopas/baseFunctors/PairwiseFunctor.h\" \\\n"
            "        \"${CMAKE_CURRENT_SOURCE_DIR}/src/autopas/baseFunctors/TriwiseFunctor.h\" \\\n"
            "        \"${CMAKE_CURRENT_SOURCE_DIR}/src/autopas/options/\" \\\n"
            "        \"${CMAKE_CURRENT_SOURCE_DIR}/src/autopas/tuning/Configuration.h\" \\\n"
            "        \"${CMAKE_CURRENT_SOURCE_DIR}/applicationLibrary/molecularDynamics/molecularDynamicsLibrary/MoleculeLJ.h\" \\\n"
            "        \"${CMAKE_CURRENT_SOURCE_DIR}/applicationLibrary/molecularDynamics/molecularDynamicsLibrary/LJFunctor.h\" \\\n"
            "        \"${CMAKE_CURRENT_SOURCE_DIR}/applicationLibrary/molecularDynamics/molecularDynamicsLibrary/LJFunctorHWY.h\" \\\n"
            "        \"${CMAKE_CURRENT_SOURCE_DIR}/applicationLibrary/molecularDynamics/molecularDynamicsLibrary/AxilrodTellerMutoFunctor.h\"\n"
            "GENERATE_HTML = NO\n"
            "HAVE_DOT = NO\n"
            "TEMPLATE_RELATIONS = NO\n"
            "USE_MDFILE_AS_MAINPAGE =\n"
            "GENERATE_XML = YES\n"
    )
    add_custom_target(
            doc_doxygen_xml
            COMMAND ${SPHINX_DOXYGEN_EXECUTABLE} "${DOXYGEN_XML_OUT}"
            WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
            COMMENT "Generating Doxygen XML for Sphinx/Breathe"
            VERBATIM
    )

    add_custom_target(
            doc_sphinx
            COMMAND ${CMAKE_COMMAND} -E env "AUTOPAS_DOXYGEN_XML_DIR=${DOXYGEN_XML_DIR}/xml"
            ${SPHINX_EXECUTABLE} -b html -d "${SPHINX_DOCTREE_DIR}" ${SPHINX_FLAGS}
            "${SPHINX_SOURCE_DIR}" "${SPHINX_BUILD_DIR}"
            DEPENDS doc_doxygen_xml
            WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
            COMMENT "Generating HTML documentation with Sphinx into ${SPHINX_BUILD_DIR}"
            VERBATIM
    )

    message(STATUS "Sphinx - Configured (${SPHINX_EXECUTABLE}, Doxygen: ${SPHINX_DOXYGEN_EXECUTABLE})")
elseif (SPHINX_EXECUTABLE)
    message(WARNING "Sphinx - doxygen not found; skipping doc_sphinx target (Doxygen XML is required for Breathe C++ API docs)")
    set(AUTOPAS_BUILD_SPHINX_DOC OFF CACHE BOOL ${AUTOPAS_BUILD_SPHINX_DOC_DOC} FORCE)
else ()
    message(STATUS "Sphinx - sphinx-build not found; skipping doc_sphinx target (install docs/requirements.txt to enable)")
    set(AUTOPAS_BUILD_SPHINX_DOC OFF CACHE BOOL ${AUTOPAS_BUILD_SPHINX_DOC_DOC} FORCE)
endif ()
