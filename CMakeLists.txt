cmake_minimum_required(VERSION 3.17)
project(tuna VERSION 1.6.0 LANGUAGES CXX C)

# Default to Release if no build type is specified.
# Only set when tuna is the top-level project — do not override the parent's choice.
if(CMAKE_PROJECT_NAME STREQUAL PROJECT_NAME)
    if(NOT CMAKE_BUILD_TYPE)
        set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    endif()
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
endif()

# ── Dependencies ───────────────────────────────────────────────────────────────

find_package(Threads REQUIRED)
include(FetchContent)

# ── kff-cpp-api for KFF output format ─────────────────────────────────────────
# We build our own kff_io target directly from kff's source files.
# FetchContent_MakeAvailable also processes kff's CMakeLists (creating targets
# named 'kff', 'kff_example', 'reader_bench') — none conflict with our 'kff_io'.
set(KFF_VERSION_MAJOR 1)
set(KFF_VERSION_MINOR 0)
FetchContent_Declare(
    kff_src
    GIT_REPOSITORY https://github.com/Kmer-File-Format/kff-cpp-api.git
    GIT_TAG        5992b053839173429d7424810ba7ef539867f60c  # main, 2026-11-20; keep in step with conda/meta.yaml
)
FetchContent_MakeAvailable(kff_src)
# kff's own CMakeLists adds targets of its own ('kff' and others) that tuna
# never uses; keep them out of `make` so a plain build compiles only tuna's
# kff_io (with the macOS fix below).
set_property(DIRECTORY ${kff_src_BINARY_DIR} PROPERTY EXCLUDE_FROM_ALL TRUE)
# kff_io.hpp was generated from a template until upstream 5992b05 (Nov 2026),
# which ships it as a normal header carrying its own version macros. Configure
# it only when the template is what is on disk, so both layouts build.
if(EXISTS ${kff_src_SOURCE_DIR}/kff_io.hpp.in)
    configure_file(
        ${kff_src_SOURCE_DIR}/kff_io.hpp.in
        ${CMAKE_BINARY_DIR}/kff_io.hpp
        @ONLY
    )
endif()
add_library(kff_io STATIC ${kff_src_SOURCE_DIR}/kff_io.cpp)
target_compile_options(kff_io PRIVATE -w)
# kff_io.cpp uses `uint`, a non-standard typedef that glibc always provides
# but the macOS SDK hides in some configurations: clang then stops on
# "unknown type name 'uint'". Declare it ourselves there.
# Remove once https://github.com/Kmer-File-Format/kff-cpp-api/issues/25 is fixed.
if(APPLE)
    target_compile_options(kff_io PRIVATE
        -include ${CMAKE_CURRENT_SOURCE_DIR}/cmake/kff_uint_compat.h)
endif()
target_include_directories(kff_io SYSTEM PUBLIC
    ${kff_src_SOURCE_DIR}
    ${CMAKE_BINARY_DIR}
)

# ── ankerl::unordered_dense for phase-2 superkmer aggregation ─────────────────
FetchContent_Declare(
    unordered_dense
    GIT_REPOSITORY https://github.com/martinus/unordered_dense.git
    GIT_TAG        v4.10.0
    GIT_SHALLOW    TRUE
)
FetchContent_MakeAvailable(unordered_dense)

# ── zlib: prefer zlib-ng for ~2x faster gz decompression ──────────────────────
# zlib-ng compat mode is a drop-in replacement: same zlib.h API, same symbols,
# no code changes required. Disable with -DTUNA_USE_ZLIB_NG=OFF to fall back
# to the system zlib (e.g. if building in an environment where fetching is not
# possible or a system zlib-ng is already installed).
option(TUNA_USE_ZLIB_NG "Build against zlib-ng (faster gz) instead of system zlib" ON)

if(TUNA_USE_ZLIB_NG)
    include(FetchContent)
    FetchContent_Declare(
        zlib-ng
        GIT_REPOSITORY https://github.com/zlib-ng/zlib-ng.git
        GIT_TAG        2.2.2
        GIT_SHALLOW    TRUE
    )
    set(ZLIB_COMPAT       ON  CACHE INTERNAL "zlib-ng: enable zlib-compat API")
    set(ZLIB_ENABLE_TESTS OFF CACHE INTERNAL "zlib-ng: skip tests")
    set(BUILD_SHARED_LIBS OFF CACHE INTERNAL "zlib-ng: static only")
    FetchContent_MakeAvailable(zlib-ng)
    set(TUNA_ZLIB_TARGET zlibstatic)
else()
    # Fall back to system zlib. Prefer static to avoid GLIBC symbol-versioning
    # issues in conda/spack environments on clusters.
    set(ZLIB_USE_STATIC_LIBS ON)
    find_package(ZLIB QUIET)
    if(NOT ZLIB_FOUND)
        set(ZLIB_USE_STATIC_LIBS OFF)
        find_package(ZLIB REQUIRED)
    endif()
    set(TUNA_ZLIB_TARGET ZLIB::ZLIB)
endif()

# ── ISA-L: faster gzip inflate ─────────────────────────────────────────────────
# isal_inflate is about 1.4-1.5x faster than zlib-ng's on the paper's fastq.gz.
# TUNA_USE_ISAL:
#   AUTO (default)  use an installed ISA-L (libisal + igzip_lib.h; point
#                   ISAL_ROOT at its prefix if needed), else build ISA-L from
#                   source where that is safe (Linux x86-64 with nasm >= 2.14,
#                   Linux AArch64), else inflate with zlib.
#   ON              the same, but fail instead of falling back to zlib; also
#                   tries the source build on macOS.
#   OFF             zlib only.
# -DTUNA_FETCH_ISAL=OFF disables the source build (packagers).
# zlib stays linked either way: it is used for writing and by the dependencies.
set(TUNA_USE_ISAL AUTO CACHE STRING "Inflate gzip input with ISA-L: AUTO, ON or OFF")
set_property(CACHE TUNA_USE_ISAL PROPERTY STRINGS AUTO ON OFF)
option(TUNA_FETCH_ISAL "Build ISA-L from source when no installed copy is found" ON)

string(TOUPPER "${TUNA_USE_ISAL}" _tuna_isal_mode)
if(_tuna_isal_mode MATCHES "^(ON|YES|TRUE|Y|1)$")
    set(_tuna_isal_mode ON)
elseif(_tuna_isal_mode MATCHES "^(OFF|NO|FALSE|N|0)$")
    set(_tuna_isal_mode OFF)
elseif(NOT _tuna_isal_mode STREQUAL "AUTO")
    message(FATAL_ERROR "TUNA_USE_ISAL must be AUTO, ON or OFF, got '${TUNA_USE_ISAL}'")
endif()

set(TUNA_ISAL_TARGET "")
set(_tuna_isal_why "TUNA_USE_ISAL=OFF")
if(NOT _tuna_isal_mode STREQUAL "OFF")
    # 1. An installed copy (system package, conda-forge isa-l, Homebrew, ISAL_ROOT).
    find_path(ISAL_INCLUDE_DIR igzip_lib.h
        HINTS ${ISAL_ROOT} ENV ISAL_ROOT PATH_SUFFIXES include include/isa-l)
    find_library(ISAL_LIBRARY NAMES libisal.a isal
        HINTS ${ISAL_ROOT} ENV ISAL_ROOT PATH_SUFFIXES lib lib64)
    if(ISAL_INCLUDE_DIR AND ISAL_LIBRARY)
        add_library(tuna_isal INTERFACE)
        target_include_directories(tuna_isal SYSTEM INTERFACE ${ISAL_INCLUDE_DIR})
        target_link_libraries(tuna_isal INTERFACE ${ISAL_LIBRARY})
        set(TUNA_ISAL_TARGET tuna_isal)
        message(STATUS "tuna: gzip inflate with ISA-L, installed (${ISAL_LIBRARY})")
    elseif(TUNA_FETCH_ISAL)
        # 2. Build the pinned release from source (ISA-L's own Makefile.unx).
        set(_tuna_isal_why "no installed ISA-L, and no source build on this platform")
        string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" _tuna_cpu)
        set(_tuna_isal_cpu "")
        if(_tuna_cpu MATCHES "^(x86_64|amd64)$")
            find_program(NASM_EXECUTABLE nasm)
            set(_tuna_nasm_ok FALSE)
            if(NASM_EXECUTABLE)
                execute_process(COMMAND ${NASM_EXECUTABLE} -v
                    OUTPUT_VARIABLE _tuna_nasm_v ERROR_QUIET)
                if(_tuna_nasm_v MATCHES "version ([0-9]+\\.[0-9]+)"
                   AND NOT CMAKE_MATCH_1 VERSION_LESS 2.14)
                    set(_tuna_nasm_ok TRUE)
                endif()
            endif()
            if(_tuna_nasm_ok)
                set(_tuna_isal_cpu x86_64)
                set(_tuna_isal_as ${NASM_EXECUTABLE})
                set(_tuna_isal_arch "")
                if(APPLE)
                    set(_tuna_isal_arch Darwin)
                endif()
            else()
                set(_tuna_isal_why "no installed ISA-L, and building it needs nasm >= 2.14")
            endif()
        elseif(_tuna_cpu MATCHES "^(aarch64|arm64)$")
            set(_tuna_isal_cpu aarch64)
            set(_tuna_isal_as "${CMAKE_C_COMPILER} -D__ASSEMBLY__")
            set(_tuna_isal_arch aarch64)
        endif()
        # The source build is tested on Linux; on macOS only with ON.
        if(_tuna_isal_cpu AND APPLE AND NOT _tuna_isal_mode STREQUAL "ON")
            set(_tuna_isal_cpu "")
            set(_tuna_isal_why "no installed ISA-L (brew install isa-l), source build only with TUNA_USE_ISAL=ON on macOS")
        endif()
        find_program(TUNA_MAKE_EXECUTABLE NAMES gmake make)
        if(_tuna_isal_cpu AND NOT TUNA_MAKE_EXECUTABLE)
            set(_tuna_isal_cpu "")
            set(_tuna_isal_why "no installed ISA-L, and building it needs make")
        endif()
        if(_tuna_isal_cpu)
            if(POLICY CMP0135)
                cmake_policy(SET CMP0135 NEW)
            endif()
            include(ExternalProject)
            set(_tuna_isal_src ${CMAKE_BINARY_DIR}/_deps/isal-src)
            ExternalProject_Add(isal_ext
                URL       https://github.com/intel/isa-l/archive/refs/tags/v2.32.1.tar.gz
                URL_HASH  SHA256=d9f7179ab0e14a3db9b610fac22793854a1435e8423ec9ce07f4cbedc5f92f5e
                SOURCE_DIR        ${_tuna_isal_src}
                BUILD_IN_SOURCE   TRUE
                CONFIGURE_COMMAND ""
                BUILD_COMMAND     ${TUNA_MAKE_EXECUTABLE} -f Makefile.unx lib
                                  "CC=${CMAKE_C_COMPILER}" "AS=${_tuna_isal_as}"
                                  "arch=${_tuna_isal_arch}" "host_cpu=${_tuna_isal_cpu}"
                INSTALL_COMMAND   ""
                BUILD_BYPRODUCTS  ${_tuna_isal_src}/bin/isa-l.a
            )
            add_library(isal_static STATIC IMPORTED GLOBAL)
            set_target_properties(isal_static PROPERTIES
                IMPORTED_LOCATION ${_tuna_isal_src}/bin/isa-l.a)
            add_dependencies(isal_static isal_ext)
            add_library(tuna_isal INTERFACE)
            target_include_directories(tuna_isal SYSTEM INTERFACE ${_tuna_isal_src}/include)
            target_link_libraries(tuna_isal INTERFACE isal_static)
            set(TUNA_ISAL_TARGET tuna_isal)
            message(STATUS "tuna: gzip inflate with ISA-L 2.32.1, built from source (${_tuna_isal_cpu})")
        endif()
    else()
        set(_tuna_isal_why "no installed ISA-L, and TUNA_FETCH_ISAL=OFF")
    endif()
endif()

if(TUNA_ISAL_TARGET)
    target_compile_definitions(tuna_isal INTERFACE TUNA_USE_ISAL)
elseif(_tuna_isal_mode STREQUAL "ON")
    message(FATAL_ERROR "TUNA_USE_ISAL=ON but ISA-L is not available: ${_tuna_isal_why}. "
                        "Install it (e.g. conda install -c conda-forge isa-l, apt install libisal-dev) "
                        "or set ISAL_ROOT to its prefix.")
else()
    message(STATUS "tuna: gzip inflate with zlib (${_tuna_isal_why})")
endif()

# L1 cache line size required by kache-hash internals.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    execute_process(
        COMMAND getconf LEVEL1_DCACHE_LINESIZE
        COMMAND tr -d "\n"
        OUTPUT_VARIABLE L1_CACHE_LINE_SIZE
    )
elseif(CMAKE_SYSTEM_NAME STREQUAL "Darwin")
    execute_process(
        COMMAND sysctl hw.cachelinesize
        COMMAND awk "{print $2}"
        COMMAND tr -d "\n"
        OUTPUT_VARIABLE L1_CACHE_LINE_SIZE
    )
endif()
# getconf and sysctl are absent in some build containers, and an empty value
# here expands to -DL1_CACHE_LINE_SIZE= and fails the compile. 64 is right on
# every x86-64 and on Intel Macs.
if(NOT L1_CACHE_LINE_SIZE)
    set(L1_CACHE_LINE_SIZE 64)
endif()
# ── Compile flags ──────────────────────────────────────────────────────────────
#
# TUNA_SIMD_FLAGS   — instruction-set flags required to compile tuna's SIMD
#                     headers (helicase, kache-hash).  Propagated to users via
#                     INTERFACE because the headers themselves use the intrinsics.
#
# TUNA_PRIVATE_FLAGS — warnings, optimisations, constexpr limits.  Applied only
#                      to tuna's own compiled targets; never leaked to the parent.

if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|i686")
    set(TUNA_SIMD_FLAGS -msse3 -msse4.1 -mavx -mavx2)
else()
    set(TUNA_SIMD_FLAGS "")
endif()

if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set(CONSTEXPR_FLAG -fconstexpr-ops-limit=99000100)
else()
    set(CONSTEXPR_FLAG -fconstexpr-steps=99000100)
endif()
set(TUNA_PRIVATE_FLAGS -Wall -Wextra -Wno-unused-function ${CONSTEXPR_FLAG})

# -march=native tunes for the machine doing the build. That is what you want
# when you build and run on the same machine, and wrong for a binary that will
# be shipped elsewhere: gcc emits every instruction the builder supports, and
# the result dies with SIGILL on any narrower CPU. Turn this off when
# packaging, and the floor becomes TUNA_SIMD_FLAGS, which is what tuna's
# headers actually require.
# Usage: cmake .. -DTUNA_MARCH_NATIVE=OFF
option(TUNA_MARCH_NATIVE "Tune for the build machine's CPU (off for redistributable builds)" ON)

if(CMAKE_BUILD_TYPE STREQUAL "Release")
    list(APPEND TUNA_PRIVATE_FLAGS -funroll-loops -fomit-frame-pointer)
    if(TUNA_MARCH_NATIVE)
        list(APPEND TUNA_PRIVATE_FLAGS -march=native)
    endif()
endif()

# ── Targets ────────────────────────────────────────────────────────────────────

add_library(xxhash STATIC ${CMAKE_CURRENT_SOURCE_DIR}/external/xxHash/xxhash.c)
target_include_directories(xxhash PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(xxhash PRIVATE -O3)
set_target_properties(xxhash PROPERTIES C_STANDARD 11 C_STANDARD_REQUIRED ON)

# ── tuna::tuna — embeddable library target ─────────────────────────────────────
# Header-only INTERFACE target: all tuna logic lives in templates.
# Link against this to embed tuna's k-mer counting in your own project.
#
# Usage (CMake):
#   add_subdirectory(tuna)
#   target_link_libraries(my_target PRIVATE tuna::tuna)
#
# Usage (C++):
#   #include <tuna/tuna.hpp>
#   auto kmers = tuna::count_to<31>({"genome.fa"});
add_library(tuna_lib INTERFACE)
add_library(tuna::tuna ALIAS tuna_lib)
target_include_directories(tuna_lib INTERFACE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/include/helicase_cpp
)
target_include_directories(tuna_lib SYSTEM INTERFACE
    ${unordered_dense_SOURCE_DIR}/include
)
# C++ standard and definitions are propagated so users get the right dialect
# and tuna's required macros, but compile flags (warnings, optimisations) are
# not — those are tuna's internal concern.
target_compile_features(tuna_lib INTERFACE cxx_std_20)
target_compile_options(tuna_lib INTERFACE ${TUNA_SIMD_FLAGS})
# By default tuna carries one minimizer length per k, the one auto_m(k) picks,
# which is 28 template instantiations instead of 270 and most of the build
# time. -m then only accepts that value. Turn this on to carry every m for
# every k, which is what sweeping m (scripts/bench_msweep.sh, the paper's m
# experiment) needs.
# Usage: cmake .. -DTUNA_ALL_M=ON
option(TUNA_ALL_M "Instantiate every m for every k, so -m can be set freely" OFF)

target_compile_definitions(tuna_lib INTERFACE
    L1_CACHE_LINE_SIZE=${L1_CACHE_LINE_SIZE}
    TUNA_VERSION="${PROJECT_VERSION}"
    $<$<BOOL:${FIXED_K}>:FIXED_K=${FIXED_K}>
    $<$<BOOL:${FIXED_M}>:FIXED_M=${FIXED_M}>
    $<$<BOOL:${TUNA_ALL_M}>:TUNA_ALL_M>
)
target_link_libraries(tuna_lib INTERFACE xxhash ${TUNA_ISAL_TARGET} ${TUNA_ZLIB_TARGET} Threads::Threads kff_io)

# ── tuna — CLI executable (only when tuna is the top-level project) ────────────
if(CMAKE_PROJECT_NAME STREQUAL PROJECT_NAME)
    add_executable(tuna ${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp ${CMAKE_CURRENT_SOURCE_DIR}/src/CLI.cpp)
    target_compile_options(tuna PRIVATE ${TUNA_PRIVATE_FLAGS})
    target_link_libraries(tuna PRIVATE tuna_lib)

    # Unit tests (ctest). Off by default so release and conda builds are unchanged.
    option(TUNA_BUILD_TESTS "Build the unit tests" OFF)
    if(TUNA_BUILD_TESTS)
        enable_testing()
        add_executable(test_msd_radix_sort ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_msd_radix_sort.cpp)
        target_compile_options(test_msd_radix_sort PRIVATE ${TUNA_PRIVATE_FLAGS})
        target_include_directories(test_msd_radix_sort PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
        target_compile_features(test_msd_radix_sort PRIVATE cxx_std_20)
        add_test(NAME msd_radix_sort COMMAND test_msd_radix_sort --seed 42)
    endif()
endif()
