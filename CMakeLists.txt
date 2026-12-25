cmake_minimum_required(VERSION 3.20)
project(SBody VERSION 0.0.7.260316)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(CMAKE_CXX_FLAGS_DEBUG "-O0 -g -Wall -Wextra -Wshadow -Wuninitialized")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -march=native -fomit-frame-pointer -fno-math-errno -fno-trapping-math -DNDEBUG")
# Keep RelWithDebInfo on the Release code path and add debug symbols only.
set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "${CMAKE_CXX_FLAGS_RELEASE} -g")

if(CMAKE_HOST_SYSTEM_NAME STREQUAL Linux)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -pthread -fPIC")
endif()

set(SBODY_PRECISION 1 CACHE STRING "SBody scalar precision (0: float, 1: double, 2: long double, 3: float_quad, 4: float_oct)")
add_compile_definitions(SBODY_PRECISION=${SBODY_PRECISION})

if(CMAKE_BUILD_TYPE STREQUAL "Release" OR CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
    add_compile_definitions(SBODY_RELEASE)
else()
    add_compile_definitions(BOOST_UBLAS_CHECK_RANGE)
endif()

###############
# Options
###############

option(WITH_OPENMP "Enable OpenMP" ON)
option(WITH_PYTHON "Enable Python binding" ON)
option(BUILD_DOC_ONLY "Build documentation only" OFF)
option(BUILD_TESTING "Build SBody tests" OFF)

###############
# Doxygen
###############

find_package(Doxygen)

if(BUILD_DOC_ONLY AND NOT DOXYGEN_FOUND)
    message(FATAL_ERROR "Doxygen not found, please install it")
endif()

if(DOXYGEN_FOUND)
    set(DOXYGEN_OUTPUT_DIRECTORY "${PROJECT_SOURCE_DIR}/doxygen")
    set(DOXYGEN_GENERATE_HTML NO)
    set(DOXYGEN_GENERATE_LATEX NO)
    set(DOXYGEN_GENERATE_XML YES)
    set(DOXYGEN_XML_OUTPUT .)
    set(DOXYGEN_PREDEFINED "SBODY_PRECISION=${SBODY_PRECISION}")
    # Check existing documentation without requiring comments on every symbol.
    set(DOXYGEN_WARN_IF_UNDOCUMENTED NO)
    set(DOXYGEN_WARN_AS_ERROR FAIL_ON_WARNINGS)
    doxygen_add_docs(docs "${PROJECT_SOURCE_DIR}/include")

    # Tell Sphinx which extension belongs to this XML build without building it.
    set(SBODY_DOC_MODULE "")
    if(WITH_PYTHON AND NOT BUILD_DOC_ONLY)
        set(SBODY_DOC_MODULE "$<TARGET_FILE:sbopy>")
    endif()
    file(GENERATE OUTPUT "${PROJECT_BINARY_DIR}/sbopy-$<CONFIG>.txt" CONTENT "${SBODY_DOC_MODULE}")
    add_custom_command(TARGET docs POST_BUILD
        COMMAND "${CMAKE_COMMAND}" -E copy_if_different
            "${PROJECT_BINARY_DIR}/sbopy-$<CONFIG>.txt" "${DOXYGEN_OUTPUT_DIRECTORY}/sbopy.txt"
        VERBATIM
    )

    if(BUILD_DOC_ONLY)
        return()
    endif()
endif()

###############
# FetchContent dependencies
###############

include(FetchContent)

# CLI11
FetchContent_Declare(
    CLI11
    GIT_REPOSITORY https://github.com/CLIUtils/CLI11.git
    GIT_TAG v2.6.2
)

# indicators
FetchContent_Declare(
    indicators
    GIT_REPOSITORY https://github.com/p-ranav/indicators.git
    GIT_TAG v2.3
)

FetchContent_MakeAvailable(CLI11 indicators)

###############
# Boost
###############

if(BUILD_TESTING)
    find_package(Boost 1.90 CONFIG REQUIRED COMPONENTS unit_test_framework)
else()
    find_package(Boost 1.90 CONFIG REQUIRED)
endif()

if(NOT Boost_FOUND)
    message(FATAL_ERROR "Please install Boost")
endif()

###############
# OpenMP
###############


if(WITH_OPENMP)
    find_package(OpenMP)
    if(OpenMP_FOUND)
        list(APPEND OPTIONAL_LIBS OpenMP::OpenMP_CXX)
    else()
        message(NOTICE "OpenMP not found")
    endif()
endif()

###############
# Core library
###############

add_library(sbody_static STATIC
    src/benchmark/benchmark.cpp
    src/file/file.cpp
    src/file/writer.cpp
    src/file/csv.cpp
    src/file/numpy.cpp
    src/infra/progress.cpp
    src/infra/status.cpp
)

target_compile_definitions(sbody_static PUBLIC
    SBODY_VERSION="${PROJECT_VERSION}"
    SBODY_CPP_STANDARD="${CMAKE_CXX_STANDARD}"
    SBODY_COMPILER_ID="${CMAKE_CXX_COMPILER_ID}"
    SBODY_COMPILER_VERSION="${CMAKE_CXX_COMPILER_VERSION}"
    SBODY_CMAKE_VERSION="${CMAKE_VERSION}"
    SBODY_BOOST_VERSION="${Boost_VERSION}"
)

target_include_directories(
    sbody_static
    PUBLIC
        ${PROJECT_SOURCE_DIR}/include
)

target_link_libraries(
    sbody_static
    PUBLIC
        Boost::boost
        CLI11::CLI11
        indicators
        ${OPTIONAL_LIBS}
)

###############
# Main executable
###############

add_executable(
    sbody
    src/main.cpp
)

target_link_libraries(
    sbody
    PUBLIC
        sbody_static
        CLI11::CLI11
)

###############
# Python binding
###############

if(WITH_PYTHON)
    add_subdirectory(python)
endif()

###############
# Tests
###############

# Regenerate the root CTest manifest when tests are disabled in an existing build.
enable_testing()

if(BUILD_TESTING)
    add_subdirectory(test)

    add_test(
        NAME help-message
        COMMAND sbody -h
    )
endif()
