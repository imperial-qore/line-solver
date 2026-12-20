# Copyright (c) 2012-2026, QORE Lab, Imperial College London
# All rights reserved.
#
# The C ABI, built against the engine in ../../cpp.
#
# IT REACHES THE ENGINE WITH add_subdirectory AND NOT THE OTHER WAY ROUND. The
# dependency points from this binding to the port, never back, so cpp/ does not
# have to know that r/ exists and a change here can never break the C++ build.
#
# EVERY OPTIONAL TARGET IS FORCED OFF, and this is not tidiness. add_subdirectory
# puts the subproject's targets into the parent's `all`, so without these
# lines an R install would compile line-cli, the ldes engine, the doctest suite
# and the forty-two-translation-unit example gallery before it built the twelve
# kilobytes it actually needs.

cmake_minimum_required(VERSION 3.16)
project(line_capi CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# The engine's own defaults are for a development tree; a binding wants the
# opposite of most of them.
set(LINE_MP_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(LINE_MP_BUILD_BENCH OFF CACHE BOOL "" FORCE)
set(LINE_MP_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
# The binding never runs the ldes binary, and linking it would need the LAPACK
# that LINE_CAPI_R_LAPACK only names (see cpp/CMakeLists.txt).
set(LINE_MP_FACADE_BUILDS_LDES OFF CACHE BOOL "" FORCE)

# SYMENGINE IS OFF AND MUST NOT BE TURNED ON BY A configure SCRIPT. cpp's
# CMakeLists raises FATAL_ERROR when it is asked for and absent, so a probe that
# guessed wrong would not degrade, it would refuse to configure at all.
set(LINE_MP_USE_SYMENGINE OFF CACHE BOOL "" FORCE)

# HiGHS is OFF by default here even though the engine defaults it ON: no
# distribution packages a usable one (Debian's own config raises FATAL_ERROR
# from inside itself), so an install that assumed it would fail on most
# machines. A packager who HAS one turns it back on.
option(LINE_CAPI_USE_HIGHS "Link HiGHS in the binding build" OFF)
set(LINE_MP_USE_HIGHS ${LINE_CAPI_USE_HIGHS} CACHE BOOL "" FORCE)
# The shared library R loads keeps the SHARED HiGHS: a distro libhighs.a is not
# guaranteed to be position-independent, and a static libstdc++ inside an R
# package is a second C++ runtime in the process (cpp/ applies that option only
# to its own executables anyway).
set(LINE_MP_HIGHS_STATIC OFF CACHE BOOL "" FORCE)
set(LINE_MP_STATIC_GCC_RUNTIME OFF CACHE BOOL "" FORCE)

# LAPACK: ON, and R's own is preferred when the caller named one. Pre-seeding
# the cache variable cpp/CMakeLists probes for means no change to cpp/ is
# needed to accept it.
# LINKED, not loaded at run time: R hands over its own LAPACK at link time, and
# the engine's dlopen default would bypass it for whatever liblapack.so.3 is.
set(LINE_MP_LAPACK_DLOPEN OFF CACHE BOOL "" FORCE)
if(DEFINED ENV{LINE_CAPI_R_LAPACK} AND NOT "$ENV{LINE_CAPI_R_LAPACK}" STREQUAL "")
  set(LAPACK_LIB "$ENV{LINE_CAPI_R_LAPACK}" CACHE STRING "" FORCE)
  message(STATUS "line_capi: taking LAPACK from the host: $ENV{LINE_CAPI_R_LAPACK}")
endif()

add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../../cpp ${CMAKE_CURRENT_BINARY_DIR}/cpp)

# The version strings, injected rather than hard-coded so the two cannot be
# edited apart. kVersion in line_cli.cpp and the project version have already
# drifted once; reporting both is how that stays visible.
file(READ "${CMAKE_CURRENT_SOURCE_DIR}/../linesolver/DESCRIPTION" LINE_CAPI_DESCRIPTION)
string(REGEX MATCH "Version: *([0-9.]+)" _v "${LINE_CAPI_DESCRIPTION}")
set(LINE_CAPI_PROJECT_VERSION "${CMAKE_MATCH_1}")

# The CLI's own version string, READ FROM ITS SOURCE rather than restated here.
# kVersion has already drifted from the project version once, and a second copy
# in this file would be a third number to keep in step.
file(READ "${CMAKE_CURRENT_SOURCE_DIR}/../../cpp/src/cli/line_cli.cpp" _cli_src LIMIT 8000)
string(REGEX MATCH "kVersion *= *\"([0-9][^\"]*)\"" _cv "${_cli_src}")
set(LINE_CAPI_CLI_VERSION "${CMAKE_MATCH_1}")
if(NOT LINE_CAPI_CLI_VERSION)
  set(LINE_CAPI_CLI_VERSION "unknown")
endif()
message(STATUS "line_capi: cli ${LINE_CAPI_CLI_VERSION}, project ${LINE_CAPI_PROJECT_VERSION}")

# STATIC IS THE DEFAULT PRODUCT. R links one shared object, `linesolver.so`,
# which R itself owns and versions; a second shared library beside it would need
# an SOVERSION and an rpath and would be a contract with an unknown linker,
# which is exactly what the port's no-shipped-.so policy refuses. The shared
# build exists for a packager who wants one and hides everything but the six
# exported names.
option(LINE_CAPI_SHARED "Also build a shared libline_capi" OFF)

add_library(line_capi_shim STATIC src/line_capi.cpp)
target_include_directories(line_capi_shim PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(line_capi_shim PUBLIC line_cli_core line_mp_api)
target_compile_definitions(line_capi_shim PRIVATE
  LINE_CAPI_CLI_VERSION="${LINE_CAPI_CLI_VERSION}"
  LINE_CAPI_PROJECT_VERSION="${LINE_CAPI_PROJECT_VERSION}")
set_target_properties(line_capi_shim PROPERTIES
  POSITION_INDEPENDENT_CODE ON
  OUTPUT_NAME line_capi_shim)

# THE DELIVERED ARCHIVE IS A BUNDLE, BECAUSE A STATIC LIBRARY CARRIES NO
# DEPENDENCIES.
#
# `libline_capi_shim.a` holds only this binding's own object; the engine is in
# `libline_cli_core.a` and `libline_mp_api.a` beside it. CMake records that
# relationship for its OWN link steps and puts nothing in the archive, so a host
# handed the shim alone links and fails with `undefined reference to
# line::cli::run`. That is exactly what happened the first time an R install was
# pointed at it.
#
# The header's contract is that a host points at ONE file, so the file it points
# at has to be one. `ar -M` merges the three into `libline_capi.a`, which is
# then self-contained except for what a host supplies anyway: LAPACK, BLAS and
# the C++ runtime.
set(LINE_CAPI_BUNDLE ${CMAKE_CURRENT_BINARY_DIR}/libline_capi.a)
set(LINE_CAPI_MRI ${CMAKE_CURRENT_BINARY_DIR}/line_capi_bundle.mri)
# On Windows the OS layer is a fourth archive (cpp's line_mp_platform, see
# src/util/platform_win.cpp), and it goes into the bundle for the same reason
# the other two do. ws2_32 is a system import library and stays with the host.
set(LINE_CAPI_BUNDLED line_capi_shim line_cli_core line_mp_api)
set(LINE_CAPI_EXTRA_ADDLIB "")
if(WIN32)
  list(APPEND LINE_CAPI_BUNDLED line_mp_platform)
  set(LINE_CAPI_EXTRA_ADDLIB "addlib $<TARGET_FILE:line_mp_platform>\n")
endif()
file(GENERATE OUTPUT ${LINE_CAPI_MRI} CONTENT
"create ${LINE_CAPI_BUNDLE}
addlib $<TARGET_FILE:line_capi_shim>
addlib $<TARGET_FILE:line_cli_core>
addlib $<TARGET_FILE:line_mp_api>
${LINE_CAPI_EXTRA_ADDLIB}save
end
")
# THE BUNDLE IS AN OUTPUT THAT DEPENDS ON ALL THREE ARCHIVES, NOT A POST_BUILD
# STEP OF THE SHIM. A POST_BUILD command runs only when its own target relinks,
# and a static library does not relink when the libraries it names change, so a
# change confined to the engine recompiled libline_mp_api.a and left the bundle
# untouched: on 2026-11-06 `--build --target line_capi` rebuilt the dispatch
# objects of an autocov fix and the R suite and the --api doctests went on
# linking the old engine. Naming the three targets in DEPENDS makes CMake rerun
# the merge whenever any of them is rebuilt, and `line_capi` is the target that
# asks for it, so make.sh's `--target line_capi` still delivers the bundle.
# The old bundle is removed first, so an `ar -M` that writes nothing leaves no
# archive at all rather than the previous one.
#
# macOS: Apple's ar has no MRI mode (-M), so the same three archives are merged
# by Apple's libtool, which is what Xcode itself uses to combine static
# libraries. The output and its dependencies are identical.
if(APPLE)
  find_program(LINE_CAPI_LIBTOOL libtool)
  if(NOT LINE_CAPI_LIBTOOL)
    message(FATAL_ERROR "line_capi: Apple libtool not found; it bundles libline_capi.a on macOS")
  endif()
  add_custom_command(OUTPUT ${LINE_CAPI_BUNDLE}
    COMMAND ${CMAKE_COMMAND} -E remove -f ${LINE_CAPI_BUNDLE}
    COMMAND ${LINE_CAPI_LIBTOOL} -static -no_warning_for_no_symbols -o ${LINE_CAPI_BUNDLE}
            $<TARGET_FILE:line_capi_shim> $<TARGET_FILE:line_cli_core> $<TARGET_FILE:line_mp_api>
    DEPENDS ${LINE_CAPI_BUNDLED}
    COMMENT "Bundling libline_capi.a (binding + line_cli_core + line_mp_api)"
    VERBATIM)
else()
add_custom_command(OUTPUT ${LINE_CAPI_BUNDLE}
  COMMAND ${CMAKE_COMMAND} -E remove -f ${LINE_CAPI_BUNDLE}
  COMMAND ${CMAKE_AR} -M < ${LINE_CAPI_MRI}
  DEPENDS ${LINE_CAPI_BUNDLED} ${LINE_CAPI_MRI}
  COMMENT "Bundling libline_capi.a (binding + line_cli_core + line_mp_api)"
  VERBATIM)
endif()
add_custom_target(line_capi ALL DEPENDS ${LINE_CAPI_BUNDLE})

if(LINE_CAPI_SHARED)
  add_library(line_capi_shared SHARED src/line_capi.cpp)
  target_include_directories(line_capi_shared PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
  target_link_libraries(line_capi_shared PRIVATE line_cli_core line_mp_api)
  target_compile_definitions(line_capi_shared PRIVATE
    LINE_CAPI_CLI_VERSION="${LINE_CAPI_CLI_VERSION}"
    LINE_CAPI_PROJECT_VERSION="${LINE_CAPI_PROJECT_VERSION}")
  set_target_properties(line_capi_shared PROPERTIES OUTPUT_NAME line_capi)
  # The version script is what makes "the renameable interior is not part of any
  # contract" literally true rather than merely intended: six names out, every
  # C++ symbol behind them hidden.
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_link_options(line_capi_shared PRIVATE
      "-Wl,--version-script=${CMAKE_CURRENT_SOURCE_DIR}/line_capi.map")
  endif()
endif()

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/linecapi.pc.in
               ${CMAKE_CURRENT_BINARY_DIR}/linecapi.pc @ONLY)
