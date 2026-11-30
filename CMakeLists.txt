# CMakeLists.txt for SOFA.Scotch plugin
cmake_minimum_required(VERSION 3.12)
project(SOFA.Scotch VERSION 1.0 LANGUAGES CXX)

find_package(Sofa.Component.LinearSolver.Direct REQUIRED)

# ------------------------------------------------
# Scotch dependency (https://gitlab.inria.fr/scotch/scotch)
# ------------------------------------------------

# Fetches and adds Scotch as a subproject. Done inside a function so that the
# configuration variables below do not leak into the rest of the SOFA build.
function(sofa_scotch_fetch_and_build)
    # Let the normal variables below take precedence over Scotch's option()s
    set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)

    # Only the sequential Scotch library is needed: no Fortran, no MPI
    set(BUILD_FORTRAN OFF)
    set(BUILD_PTSCOTCH OFF)
    set(BUILD_LIBESMUMPS OFF)
    # Scotch's MeTiS compatibility layer would clash with the metis symbols used by Sofa.Metis
    set(BUILD_LIBSCOTCHMETIS OFF)
    set(INSTALL_METIS_HEADERS OFF)
    set(ENABLE_TESTS OFF)
    set(USE_ZLIB OFF)
    set(USE_LZMA OFF)
    set(USE_BZ2 OFF)
    # Scotch does not export symbols for MSVC DLLs: build it as a static library
    set(BUILD_SHARED_LIBS OFF)

    sofa_fetch_dependency(scotch
        GIT_REPOSITORY https://gitlab.inria.fr/scotch/scotch.git
        GIT_TAG v7.0.18
    )

    # Workaround for multi-config generators (Visual Studio): Scotch lists the
    # generated scotch.h as a source of 'dummysizes', the very tool generating it,
    # so the generation step runs before dummysizes is built. The header is also a
    # source of the scotch libraries, which already depend on dummysizes.
    if(TARGET dummysizes)
        get_target_property(_dummysizes_dir dummysizes SOURCE_DIR)
        set_property(TARGET dummysizes PROPERTY SOURCES "${_dummysizes_dir}/dummysizes.c")
    endif()

    foreach(_target scotch scotcherr scotcherrexit)
        if(TARGET ${_target})
            # Static libraries linked into the shared SOFA.Scotch library
            set_target_properties(${_target} PROPERTIES
                POSITION_INDEPENDENT_CODE ON
                FOLDER "ThirdParty/scotch")
        endif()
    endforeach()
endfunction()

find_package(SCOTCH CONFIG QUIET)
if(NOT SCOTCH_FOUND AND SOFA_ALLOW_FETCH_DEPENDENCIES)
    message("SOFA.Scotch: DEPENDENCY scotch NOT FOUND. SOFA_ALLOW_FETCH_DEPENDENCIES is ON, fetching scotch...")
    sofa_scotch_fetch_and_build()
elseif(NOT SCOTCH_FOUND)
    message(FATAL_ERROR "SOFA.Scotch: DEPENDENCY scotch NOT FOUND. SOFA_ALLOW_FETCH_DEPENDENCIES is OFF and thus cannot be fetched. Install scotch (version>=7.0), or enable SOFA_ALLOW_FETCH_DEPENDENCIES to fix this issue.")
endif()

if(NOT TARGET SCOTCH::scotch OR NOT TARGET SCOTCH::scotcherr)
    message(FATAL_ERROR "SOFA.Scotch: targets SCOTCH::scotch and SCOTCH::scotcherr are not available.")
endif()

# ------------------------------------------------
# SOFA.Scotch
# ------------------------------------------------

set(HEADER_FILES
    src/SOFA.Scotch/config.h.in
    src/SOFA.Scotch/init.h
    src/SOFA.Scotch/BaseScotchOrderingMethod.h
    src/SOFA.Scotch/EigenScotchOrdering.h
    src/SOFA.Scotch/ScotchGibbsPooleStockmeyerOrderingMethod.h
    src/SOFA.Scotch/ScotchMinimumDegreeOrderingMethod.h
    src/SOFA.Scotch/ScotchMinimumFillOrderingMethod.h
    src/SOFA.Scotch/ScotchOrdering.h
    src/SOFA.Scotch/ScotchNestedDissectionOrderingMethod.h
)

set(SOURCE_FILES
    src/SOFA.Scotch/init.cpp
    src/SOFA.Scotch/BaseScotchOrderingMethod.cpp
    src/SOFA.Scotch/ScotchGibbsPooleStockmeyerOrderingMethod.cpp
    src/SOFA.Scotch/ScotchMinimumDegreeOrderingMethod.cpp
    src/SOFA.Scotch/ScotchMinimumFillOrderingMethod.cpp
    src/SOFA.Scotch/ScotchOrdering.cpp
    src/SOFA.Scotch/ScotchNestedDissectionOrderingMethod.cpp
)

add_library(${PROJECT_NAME} SHARED ${HEADER_FILES} ${SOURCE_FILES})
target_link_libraries(${PROJECT_NAME} PUBLIC Sofa.Component.LinearSolver.Direct)
# scotcherr provides the error handling routines required by libscotch
target_link_libraries(${PROJECT_NAME} PRIVATE SCOTCH::scotch SCOTCH::scotcherr)

sofa_create_package_with_targets(
    PACKAGE_NAME ${PROJECT_NAME}
    PACKAGE_VERSION ${PROJECT_VERSION}
    TARGETS ${PROJECT_NAME} AUTO_SET_TARGET_PROPERTIES
    INCLUDE_SOURCE_DIR "src"
    INCLUDE_INSTALL_DIR ${PROJECT_NAME}
    EXAMPLE_INSTALL_DIR "examples"
    RELOCATABLE "plugins"
    )
    
cmake_dependent_option(SOFA_SCOTCH_BUILD_TESTS "Compile the automatic tests" ON "SOFA_BUILD_TESTS OR NOT DEFINED SOFA_BUILD_TESTS" OFF)
if(SOFA_SCOTCH_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
