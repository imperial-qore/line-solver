# Copyright (c) 2012-2026, QORE Lab, Imperial College London
# All rights reserved.
#
# Multiprecision C++ port of the LINE API layer.
#
# The exact and high-precision backends are header-only Boost.Multiprecision
# (BSL-1.0). No build option links LGPL code: the former LINE_MP_USE_GMP
# (GMP/MPFR) switch was removed on 2026-11-01.

cmake_minimum_required(VERSION 3.16)

# CMake 3.30 removed the bundled FindBoost module; ask for BoostConfig.cmake
# directly where the policy exists, and keep module mode on older CMake.
if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()

project(line_mp VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# FLOATING POINT IS NOT REASSOCIATED HERE, and that is a correctness setting
# rather than a preference. GCC and Clang default to -ffp-contract=fast at -O2
# and above, which fuses a*b+c into an FMA ACROSS statements; two expression
# trees computing the same quantity then differ in the last ulp depending on
# which one the optimizer happened to contract. Measured on this port with
# -march=native: `qsys_gg1`'s general branch stopped comparing equal to
# `qsys_gig1_approx_allencunneen` (both 4.75), and `pfqn_clw` drifted from its
# documented 1e-11 aliasing floor to 9.2e-10 against the MATLAB constant -- an
# apparent regression in code nobody had touched. The tolerances in this port
# are quoted against MATLAB, which does not contract, so the port must not
# either. This costs a little speed and buys reproducibility against the
# reference; it does NOT disable vectorization or -march=native.
add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off>)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)   # keeps a pybind11 module linkable
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

option(LINE_MP_USE_LAPACK "Link LAPACK for eigenvalues and singular values (BSD-3)" ON)
# LOAD LAPACK AT RUN TIME (dlopen) INSTEAD OF LINKING IT, the default since
# 2026-11-02. A linked build names liblapack.so.3 in DT_NEEDED, so a published
# ldes/line-cli died at exec on any machine without LAPACK (stock containers,
# python:3.11-slim) for EVERY model, not only the ones that reach an eigen
# solve. Loaded at run time it starts everywhere, and only dgeev/dgesvd/dgees/
# dtrexc/dtrsyl refuse by name when no library is found. It also links nothing
# LGPL: a distro LAPACK reaches libquadmath through libgfortran. See
# include/line/util/lapack.h. OFF links it as before (r/capi does, for R's own).
option(LINE_MP_LAPACK_DLOPEN "Load LAPACK with dlopen at run time instead of linking it" ON)
option(LINE_MP_USE_HIGHS "Link HiGHS for the sparse simplex and convex QP (MIT)" ON)
# LINK ONLY PERMISSIVE CODE STATICALLY (2026-11-02), so that a shipped
# executable depends on glibc and nothing else. HiGHS is MIT and the zlib it
# reads compressed models through is under the zlib licence; libstdc++ and
# libgcc are GPLv3 WITH the GCC Runtime Library Exception, which exists so that
# a program compiled by GCC may carry them statically under any licence. glibc
# itself (LGPL) stays dynamic, as does LAPACK (loaded at run time, above),
# because a distro LAPACK reaches libquadmath (LGPL) through libgfortran.
# Before this, common/line-cli and common/line-examples NEEDED libhighs.so.1,
# which no distribution installs, and all three needed the build host's
# libstdc++ (GLIBCXX 3.4.28 on the roster floor).
option(LINE_MP_HIGHS_STATIC "Link HiGHS (MIT) and zlib statically when libhighs.a is installed" ON)
option(LINE_MP_STATIC_GCC_RUNTIME
       "Link libstdc++ and libgcc statically into line-cli, ldes and line-examples (GCC Runtime Library Exception)" ON)
option(LINE_MP_USE_SYMENGINE "Link SymEngine for exact SYMBOLIC scalars (MIT)" OFF)
# THE OPTIONAL TARGETS DEFAULT ON ONLY WHEN THIS IS THE TOP-LEVEL PROJECT. A program that pulls the
# port in with add_subdirectory(<line>/cpp) wants line_mp_api and nothing else, and before this the
# suite, the gallery and line-cli (17.9 GB peak in cc1plus) all landed in its `all`. PROJECT_IS_TOP_LEVEL
# needs CMake 3.21 and the floor is 3.16, hence the directory comparison. A consumer can still ask for any
# of them, and r/capi forces them OFF regardless.
if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  set(LINE_MP_TOP_LEVEL ON)
else()
  set(LINE_MP_TOP_LEVEL OFF)
endif()
option(LINE_MP_BUILD_TESTS "Build the doctest suite" ${LINE_MP_TOP_LEVEL})
option(LINE_MP_BUILD_BENCH "Build the arithmetic-backend benchmarks" ${LINE_MP_TOP_LEVEL})
option(LINE_MP_BUILD_EXAMPLES "Build the example gallery binary" ${LINE_MP_TOP_LEVEL})
option(LINE_MP_BUILD_CLI "Build line-cli as part of the default target" ${LINE_MP_TOP_LEVEL})

find_package(Boost REQUIRED)
# glibc 2.34 (Ubuntu 22.04) folded libpthread INTO libc, so a host that new links
# std::thread with no flag at all and hides this. glibc 2.31 (20.04) still ships
# a separate libpthread and its ld refuses the implicit dependency:
#   undefined reference to symbol 'pthread_create@@GLIBC_2.2.5'
#   /lib/x86_64-linux-gnu/libpthread.so.0: DSO missing from command line
# Carried on the INTERFACE library so every consumer inherits it.
find_package(Threads REQUIRED)

add_library(line_mp INTERFACE)
target_include_directories(line_mp INTERFACE
  ${CMAKE_CURRENT_SOURCE_DIR}/include
  ${CMAKE_CURRENT_SOURCE_DIR}/third_party
  ${Boost_INCLUDE_DIRS})
target_compile_features(line_mp INTERFACE cxx_std_17)
target_link_libraries(line_mp INTERFACE Threads::Threads)

# WINDOWS (mingw-w64, UCRT): the OS calls behind include/line/util/platform.h
# and util/subprocess.h are COMPILED, not inline, so that <windows.h> and
# <winsock2.h> never reach a header: their macros (min, max, ERROR, DELETE,
# IN, OUT, ...) collide with names all over the port. The archive is linked
# INTERFACE so every consumer of line_mp gets it, and r/capi merges it into
# libline_capi.a. _USE_MATH_DEFINES gives M_PI under -std=c++17, which glibc's
# implicit _GNU_SOURCE provides on Linux and mingw's strict ANSI mode does not.
if(WIN32)
  add_library(line_mp_platform STATIC src/util/platform_win.cpp)
  target_include_directories(line_mp_platform PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
  target_compile_features(line_mp_platform PRIVATE cxx_std_17)
  target_compile_definitions(line_mp_platform PRIVATE _USE_MATH_DEFINES)
  target_link_libraries(line_mp_platform PUBLIC ws2_32)
  target_compile_definitions(line_mp INTERFACE _USE_MATH_DEFINES)
  target_link_libraries(line_mp INTERFACE line_mp_platform)
  # BIG-OBJ COFF: a PE/COFF object holds at most 32767 sections, and with one
  # COMDAT section per template instantiation line_cli.cpp alone emits ~90k
  # (2026-11-30: `as: too many sections (90172)` / `file too big`, after the
  # translation unit had compiled for an hour). -mbig-obj lifts the limit to
  # 2^31; mingw's ld and ar read the format, so nothing downstream changes.
  if(MINGW)
    target_compile_options(line_mp INTERFACE -Wa,-mbig-obj)
  endif()
  message(STATUS "line_mp: Windows platform layer (src/util/platform_win.cpp, ws2_32)")
endif()

message(STATUS "line_mp: Boost.Multiprecision backends (BSL-1.0)")

if(LINE_MP_USE_LAPACK)
  find_library(LAPACK_LIB lapack)
  if(LAPACK_LIB)
    # The configure-time probe still decides LINE_MP_HAVE_LAPACK, so a build
    # host without LAPACK builds exactly what it built before.
    target_compile_definitions(line_mp INTERFACE LINE_MP_HAVE_LAPACK)
    if(LINE_MP_LAPACK_DLOPEN AND NOT WIN32)
      target_compile_definitions(line_mp INTERFACE LINE_MP_LAPACK_DLOPEN)
      # glibc < 2.34 (the 20.04 roster floor) keeps dlopen in libdl.
      target_link_libraries(line_mp INTERFACE ${CMAKE_DL_LIBS})
      message(STATUS "line_mp: LAPACK (BSD-3) found at ${LAPACK_LIB}, loaded at run time (dlopen), not linked")
    else()
      target_link_libraries(line_mp INTERFACE ${LAPACK_LIB})
      message(STATUS "line_mp: LAPACK enabled (BSD-3) at ${LAPACK_LIB}")
    endif()
  else()
    message(STATUS "line_mp: LAPACK not found; eig_values, svd_values, svd_full, "
                   "schur_decomposition, schur_reorder and sylvester_schur refuse by "
                   "name, which takes the fluid second-moment methods and the doctest "
                   "suite with them. Install liblapack-dev (apt), lapack-devel (dnf) "
                   "or lapack (brew, keg-only: export CMAKE_PREFIX_PATH=$(brew --prefix "
                   "lapack)).")
  endif()
endif()

# HiGHS (MIT) supplies a SPARSE simplex and a convex QP. Both are needed by the
# mapqn family: the QRF bound models run to tens of thousands of columns, which
# the built-in dense tableau in util/simplex.h cannot carry, and the QRF NLP
# entry points need a polytope projection for their prox step. Optional, and
# absent it the affected entry points refuse by name rather than run slowly.
# DO NOT use find_package(HIGHS CONFIG) here. Debian's libhighs-dev 1.10.0+ds-1
# ships a broken export: highs-targets.cmake sets the imported location of
# highs::highs to "/debian/tmp/usr/lib/x86_64-linux-gnu/libhighs.so.1.10.0", the
# packaging build root, which does not exist on an installed system. The failure
# is a FATAL_ERROR raised from inside the config file, so merely CALLING
# find_package -- even QUIET -- aborts configuration of the whole project rather
# than falling through to a fallback. Probing for the header and the library
# directly is both sufficient and immune to that bug.
if(LINE_MP_USE_HIGHS)
  find_library(HIGHS_LIB highs)
  find_path(HIGHS_INC Highs.h PATH_SUFFIXES highs)
  if(LINE_MP_HIGHS_STATIC)
    find_library(HIGHS_STATIC_LIB NAMES libhighs.a)
  endif()
  if(LINE_MP_HIGHS_STATIC AND HIGHS_STATIC_LIB AND HIGHS_INC)
    # The archive carries HiGHS's own dependencies as UNRESOLVED symbols, so
    # they follow it on the link line: zlib (inflate/deflate), dlopen, threads.
    # zlib goes in statically too when libz.a is there, so the binary does not
    # even need libz.so.1.
    find_library(HIGHS_ZLIB_STATIC NAMES libz.a)
    if(HIGHS_ZLIB_STATIC)
      set(_highs_zlib ${HIGHS_ZLIB_STATIC})
    else()
      set(_highs_zlib z)
    endif()
    target_compile_definitions(line_mp INTERFACE LINE_MP_HAVE_HIGHS)
    target_include_directories(line_mp INTERFACE ${HIGHS_INC})
    target_link_libraries(line_mp INTERFACE ${HIGHS_STATIC_LIB} ${_highs_zlib} ${CMAKE_DL_LIBS}
                          Threads::Threads)
    message(STATUS "line_mp: HiGHS enabled (MIT), linked STATICALLY from ${HIGHS_STATIC_LIB}, "
                   "zlib from ${_highs_zlib}")
  elseif(HIGHS_LIB AND HIGHS_INC)
    target_compile_definitions(line_mp INTERFACE LINE_MP_HAVE_HIGHS)
    target_include_directories(line_mp INTERFACE ${HIGHS_INC})
    target_link_libraries(line_mp INTERFACE ${HIGHS_LIB})
    message(STATUS "line_mp: HiGHS enabled (MIT) at ${HIGHS_LIB}")
  else()
    # WHAT THIS SAYS IS WHAT HAPPENS, checked against the code on 2026-09-11.
    # It used to promise that "the QRF NLP entry points refuse by name" and
    # that the dense simplex "caps the QRF bounds at a few hundred columns".
    # NEITHER IS IMPLEMENTED: `line::lp::highs_available()`
    # (util/lp_highs.h:51) has no caller outside its own test, and the primary
    # `lp_solve` template (:175-179) DISCARDS `dense_max_cols` and sends every
    # model to the dense tableau at any width. So a wide QRF bound is SLOW, not
    # refused and not capped, and nothing labels it. A promise of a refusal that
    # does not happen is worse than no promise: it invites shipping a
    # HiGHS-less build believing bad inputs would be caught.
    #
    # Implementing the refusals would change the numbers seven existing
    # consumers already return (api/mapqn/*, api/npfqn/npfqn_bnd_*,
    # api/spn/spn_lpbnd.h), which belongs in a change about those methods and
    # not in a build message. The message is corrected here; the refusals
    # remain an open item.
    message(STATUS "line_mp: HiGHS not found. The dense simplex then handles "
                   "EVERY width rather than handing wide models to the sparse "
                   "solver, so a wide QRF bound is slow rather than refused or "
                   "capped, and nothing labels it as such. The doctest suite "
                   "cannot pass without HiGHS (tests/test_lp_highs.cpp asserts "
                   "the backend is compiled in). Ubuntu has no package: build "
                   "github.com/ERGO-Code/HiGHS with -DBUILD_SHARED_LIBS=ON, or "
                   "install libhighs-dev where it is packaged.")
  endif()
endif()

# SYMENGINE, the exact symbolic scalar behind num_traits<Sym>.
#
# OFF BY DEFAULT, unlike HiGHS, and the difference is deliberate: HiGHS decides
# how well an existing method solves, so a host without it computes a worse
# answer to the same question and the suite has to say so. SymEngine ADDS a
# numeric type and nothing that exists today asks for it, so a host without it
# builds exactly the binary it always did. Turn it on where symbolic input is
# wanted; nothing else changes when it is off.
#
# BUILD IT WITH -DINTEGER_CLASS=boostmp. That drops the GMP dependency entirely
# and leaves Boost -- which this project already requires for cpp_rational -- as
# the only one, keeping every licence permissive (MIT, BSD-3, Boost) and matching
# what the roster already carries. Ubuntu packages no libsymengine-dev, so this
# is a source build into /usr/local, exactly as HiGHS 1.15.1 is.
if(LINE_MP_USE_SYMENGINE)
  find_library(SYMENGINE_LIB symengine)
  find_path(SYMENGINE_INC symengine/basic.h)
  if(SYMENGINE_LIB AND SYMENGINE_INC)
    # REFUSE AN LGPL-LINKED SYMENGINE. Its default INTEGER_CLASS is GMP, and its
    # optional MPFR/MPC/FLINT/ARB backends are LGPL too (ECM is GPL), so a
    # SymEngine built that way would carry them into this build. Its config
    # header records what it was built with; only a boostmp build is accepted.
    set(_se_cfg "${SYMENGINE_INC}/symengine/symengine_config.h")
    if(NOT EXISTS "${_se_cfg}")
      message(FATAL_ERROR "line_mp: SymEngine at ${SYMENGINE_INC} has no "
                          "symengine/symengine_config.h, so its backends cannot be "
                          "checked for LGPL code.")
    endif()
    file(STRINGS "${_se_cfg}" _se_lgpl
         REGEX "^#define[ \t]+HAVE_SYMENGINE_(GMP|MPFR|MPC|FLINT|ARB|ECM)([ \t]|$)")
    if(_se_lgpl)
      message(FATAL_ERROR "line_mp: the SymEngine at ${SYMENGINE_LIB} was built with "
                          "LGPL/GPL backends (${_se_lgpl}), which this project does "
                          "not link. Rebuild it with -DINTEGER_CLASS=boostmp "
                          "-DWITH_MPFR=OFF -DWITH_MPC=OFF -DWITH_FLINT=OFF "
                          "-DWITH_ARB=OFF -DWITH_ECM=OFF.")
    endif()
    target_compile_definitions(line_mp INTERFACE LINE_MP_USE_SYMENGINE)
    target_include_directories(line_mp INTERFACE ${SYMENGINE_INC})
    target_link_libraries(line_mp INTERFACE ${SYMENGINE_LIB})
    message(STATUS "line_mp: SymEngine enabled (MIT) at ${SYMENGINE_LIB}")
  else()
    message(FATAL_ERROR "line_mp: LINE_MP_USE_SYMENGINE was asked for and no "
                        "SymEngine was found. Ubuntu packages none: build "
                        "github.com/symengine/symengine with "
                        "-DINTEGER_CLASS=boostmp -DBUILD_SHARED_LIBS=OFF, which "
                        "needs only Boost. Or leave the option OFF, which is "
                        "the default and costs nothing.")
  endif()
endif()

# The --api dispatch table, compiled once: three arithmetics times a dozen
# templated algorithms is too much instantiation to repeat in the CLI, the test
# binary and a future pybind11 module.
# The table is split by domain group (src/reg/api_dispatch_detail.h), so that
# no single object carries every instantiation.
file(GLOB LINE_API_DISPATCH_GROUPS ${CMAKE_CURRENT_SOURCE_DIR}/src/reg/api_dispatch_*.cpp)
add_library(line_mp_api STATIC src/reg/api_dispatch.cpp ${LINE_API_DISPATCH_GROUPS}
                              src/api/mam/iltcme_table.cpp
                              src/io/line_citations.cpp
                              src/solvers/solver_facade.cpp)
target_link_libraries(line_mp_api PUBLIC line_mp)

# ONE CLI for both model kinds, as jline.cli.LineCLI is: a Network model
# (-i json) and a layered one (-i lqnx|xml) enter through the same binary. The
# layered path was a separate line-ln executable until it was folded in.
#
# THE DISPATCH IS A LIBRARY AND THE BINARY IS TEN LINES. `line_cli.cpp` is the
# only place that serves the whole vocabulary -- every solver, every -a
# analysis, every input format, --api -- and a host that wants any of it had no
# route but to spawn the process. `line_cli_core` makes that dispatch callable
# in-process through include/line/cli/cli_run.h, which is what the C ABI in
# `r/capi/` links.
#
# THE SPLIT IS TWO FILES AND NOT AN `#ifdef`, because an object file is
# indivisible: a static library carrying `main` would drag that symbol into the
# shared object a host loads beside its own `main`. A guard macro would instead
# have meant compiling this translation unit TWICE, and it is the most
# expensive one in the project by a wide margin (measured 2026-09-11 at -O2:
# 17.9 GB peak in cc1plus and a 93 MB object). It is still compiled exactly
# once.
add_library(line_cli_core STATIC src/cli/line_cli.cpp)
target_link_libraries(line_cli_core PUBLIC line_mp_api)

add_executable(line-cli src/cli/line_cli_main.cpp)
target_link_libraries(line-cli PRIVATE line_cli_core)
# OFF keeps both targets DEFINED but out of `all`: `--target line-cli` still builds them, and a consumer
# linking line_cli_core (r/capi) still pulls it in through the link.
if(NOT LINE_MP_BUILD_CLI)
  set_target_properties(line_cli_core line-cli PROPERTIES EXCLUDE_FROM_ALL ON)
endif()

# `ldes`, the simulation engine as its own binary. It is SEPARATE from line-cli
# on purpose: this is the artefact `common/ldes` ships, and MATLAB, native
# Python and the C++ client all run it as a subprocess with the argument vector
# and result document of jline.cli.LdesCLI. Folding it into line-cli would make
# every client carry the whole analytical stack to run a simulation, and would
# tie the engine's interface to line-cli's, which answers to nobody but itself.
add_executable(ldes src/cli/ldes_cli.cpp)
target_link_libraries(ldes PRIVATE line_mp)
# See LINE_MP_STATIC_GCC_RUNTIME at the top. Only the executables that SHIP take
# it; the doctest binary and the benchmarks never leave the build host, and a
# shared object (r/capi) must use the runtime of the process that loads it.
function(line_mp_static_gcc_runtime tgt)
  if(LINE_MP_STATIC_GCC_RUNTIME AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND NOT APPLE AND NOT WIN32)
    target_link_options(${tgt} PRIVATE -static-libstdc++ -static-libgcc)
  elseif(LINE_MP_STATIC_GCC_RUNTIME AND MINGW)
    # mingw: -static also takes libwinpthread, so the .exe needs no DLL beside it.
    target_link_options(${tgt} PRIVATE -static)
  endif()
endfunction()
line_mp_static_gcc_runtime(line-cli)
line_mp_static_gcc_runtime(ldes)
# SolverLDES in the facade runs this binary, so building line_mp_api builds it, and the facade looks in its
# directory last. Without both, a program linking line_mp_api from its own build tree (the primer's recipe)
# aborted its first tutorial with "no LDES engine was found".
#
# LINE_MP_FACADE_BUILDS_LDES turns both off, and r/capi is the build that does
# so: the R binding solves in-process through line_cli_core and never execs the
# engine, and linking `ldes` there needs a LAPACK the binding only NAMES (R's
# Rlapack, supplied when the package links), so the Windows cross build failed
# on `cannot find -lRlapack` at ldes.exe. OFF also drops `ldes` from `all`, so
# an R install does not compile it, and leaves no LINE_LDES_BUILD_DIR naming a
# directory that holds no engine.
option(LINE_MP_FACADE_BUILDS_LDES "Build ldes with line_mp_api and let SolverLDES find it there" ON)
if(LINE_MP_FACADE_BUILDS_LDES)
  add_dependencies(line_mp_api ldes)
  target_compile_definitions(line_mp_api PUBLIC LINE_LDES_BUILD_DIR="$<TARGET_FILE_DIR:ldes>")
else()
  set_target_properties(ldes PROPERTIES EXCLUDE_FROM_ALL ON)
endif()

# The example gallery: `matlab/examples` and `python/examples` as one binary
# that runs an example by the name its script carries. One translation unit per
# reference DIRECTORY, since each instantiates the solvers it calls.
#
# SPLIT INTO A LIBRARY AND A main() so the doctest suite can drive the same
# example bodies the binary runs, instead of only observing them through a
# subprocess as parity-static does. It is declared HERE, above the test section,
# because line_mp_tests links it.
#
# OBJECT, NOT STATIC, and the distinction is load-bearing: an example registers
# itself into line::examples::registry() from a static initializer and nothing
# ever names it, so a static archive would let the linker drop every object file
# -- leaving an empty registry and an example suite that passes having run
# nothing. An object library carries all of its objects into each consumer.
# CMake 3.24's $<LINK_LIBRARY:WHOLE_ARCHIVE> expresses the same intent, but the
# floor here is 3.16.
if(LINE_MP_BUILD_EXAMPLES)
  file(GLOB_RECURSE LINE_MP_EXAMPLE_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/examples/*.cpp)
  list(REMOVE_ITEM LINE_MP_EXAMPLE_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/examples/main.cpp)
  add_library(line_examples_lib OBJECT ${LINE_MP_EXAMPLE_SOURCES})
  # PUBLIC on both: a consumer's own translation units include examples_common.h
  # and must resolve example_data_file() against the SAME repo root the examples
  # were compiled with, or a test would read a different data file than the
  # example it is checking. It is the FALLBACK only: example_data_file() first
  # ascends from the running executable, so a shipped common/line-examples reads
  # the tree it was unpacked into, not this host's checkout.
  target_include_directories(line_examples_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/examples)
  target_compile_definitions(line_examples_lib PUBLIC
    LINE_EXAMPLES_REPO_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/..")
  target_link_libraries(line_examples_lib PUBLIC line_mp_api)

  # Unchanged behaviour for the shipped binary: main.cpp over the same objects,
  # so common/line-examples and `--record` keep working exactly as before.
  add_executable(line-examples examples/main.cpp)
  target_link_libraries(line-examples PRIVATE line_examples_lib)
  line_mp_static_gcc_runtime(line-examples)
endif()

# A DISTRIBUTED TREE CARRIES NO tests/, and must still configure. The suite is
# maintained here and stripped from every release archive by
# release/pre-release.sh, as the MATLAB, Java and Python suites already were.
# The glob is therefore evaluated BEFORE the option is consulted: an empty one
# means this is such a tree, and add_executable with no sources is a CMake ERROR
# ("No SOURCES given to target"), so an unguarded block would make a released
# tree refuse to configure for anyone running cmake by hand. cpp/make.sh passes
# LINE_MP_BUILD_TESTS=OFF, so it never saw this; a user's IDE would have.
#
# THE SUITE MOVED TO line-test.git. cpp/tests/ is empty in a development tree
# now, so the glob below is joined by a second one over the sibling checkout.
# LINE_TEST_DIR overrides the location; a checkout without the sibling simply
# builds no suite, exactly as a released tree does.
#
# The in-tree glob is KEPT rather than deleted: a released archive has neither
# directory, and keeping both makes "no sources" mean the same thing in both
# cases. It also leaves a home for a test that genuinely belongs to cpp/ alone.
if(NOT DEFINED LINE_TEST_DIR)
  if(DEFINED ENV{LINE_TEST_DIR})
    set(LINE_TEST_DIR "$ENV{LINE_TEST_DIR}")
  else()
    set(LINE_TEST_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../line-test.git")
  endif()
endif()
file(GLOB LINE_MP_TEST_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/tests/*.cpp)
# The in-tree example tests link line_examples_lib and include examples_common.h,
# neither of which exists when the gallery is switched off. Drop them by name
# rather than guarding inside the TU: without the target there is no include
# directory either, so an #ifdef would not save the compile.
if(NOT LINE_MP_BUILD_EXAMPLES)
  list(REMOVE_ITEM LINE_MP_TEST_SOURCES
       ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_examples_basic.cpp
       ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_examples_advanced.cpp
       ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_example_util_map_env.cpp)
endif()
list(LENGTH LINE_MP_TEST_SOURCES LINE_MP_TEST_LOCAL_COUNT)
file(GLOB LINE_MP_TEST_SOURCES_EXT ${LINE_TEST_DIR}/cpp/tests/*.cpp)
list(APPEND LINE_MP_TEST_SOURCES ${LINE_MP_TEST_SOURCES_EXT})
# Report BOTH halves. This message named only the external count while
# cpp/tests/ was empty, so it read as the whole story; now that the example
# suite lives here it would silently under-report the denominator, which is the
# one way a suite shrinks without anyone noticing.
if(LINE_MP_TEST_SOURCES)
  list(LENGTH LINE_MP_TEST_SOURCES_EXT LINE_MP_TEST_EXT_COUNT)
  list(LENGTH LINE_MP_TEST_SOURCES LINE_MP_TEST_ALL_COUNT)
  message(STATUS "line_mp_tests: ${LINE_MP_TEST_ALL_COUNT} sources "
                 "(${LINE_MP_TEST_EXT_COUNT} from ${LINE_TEST_DIR}/cpp/tests, "
                 "${LINE_MP_TEST_LOCAL_COUNT} in cpp/tests)")
endif()
# doctest's main() lives in line-test.git (test_main.cpp, with its progress listener). Without that
# checkout the in-tree example tests would have no main and fail to link, so generate a bare one.
if(LINE_MP_TEST_SOURCES AND NOT EXISTS ${LINE_TEST_DIR}/cpp/tests/test_main.cpp)
  set(LINE_MP_TEST_MAIN ${CMAKE_CURRENT_BINARY_DIR}/line_mp_test_main.cpp)
  file(WRITE ${LINE_MP_TEST_MAIN}
       "#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN\n#include \"doctest.h\"\n")
  list(APPEND LINE_MP_TEST_SOURCES ${LINE_MP_TEST_MAIN})
endif()
if(LINE_MP_BUILD_TESTS AND LINE_MP_TEST_SOURCES)
  enable_testing()
  add_executable(line_mp_tests ${LINE_MP_TEST_SOURCES})
  # line_cli_core as well as line_mp_api: tests/test_cli_run.cpp exercises the
  # in-process CLI seam, and it is the suite's job to prove that the binary and
  # the in-process run produce the same bytes.
  target_link_libraries(line_mp_tests PRIVATE line_cli_core line_mp_api)
  # The example bodies, so tests/test_examples_{basic,advanced}.cpp can walk the
  # registry in-process. Guarded: with the gallery off the two TUs above were
  # dropped from the glob and nothing here needs the objects.
  if(TARGET line_examples_lib)
    target_link_libraries(line_mp_tests PRIVATE line_examples_lib)
  endif()
  # LINE_MP_REPO_ROOT still points at line-dev.git: common/line-examples is
  # built here and does NOT move. LINE_MP_TEST_ROOT is where the suite and the
  # shared goldens now live. Both stay overridable at runtime by LINE_EXAMPLES
  # and LINE_GOLDENS respectively.
  target_compile_definitions(line_mp_tests PRIVATE
    LINE_MP_CLI_BINARY="$<TARGET_FILE:line-cli>"
    LINE_MP_REPO_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/.."
    LINE_MP_TEST_ROOT="${LINE_TEST_DIR}")
  add_dependencies(line_mp_tests line-cli)
  # GOLD LINKS THE SUITE, because BFD ld cannot on a small no-swap host. The -O0 objects are
  # ~4.2 GB and BFD peaks at 10.4 GB RSS (141 s) linking them, gold at 5.4 GB (17 s); measured
  # 2026-10-14 on a 32-core build host, binutils 2.34, both binaries listing the same 3947 cases. On a smaller host
  # (31 GB, no swap, /tmp tmpfs holding the objects) BFD drove MemAvailable under earlyoom's
  # 4% floor and earlyoom SIGTERMed `ld`: "ld terminated with signal 15", no tests run, twice.
  # Scoped to this target: the shipped binaries keep the system default. Probed rather than
  # assumed, so a toolchain without gold silently keeps BFD; LINE_MP_TEST_LINKER="" opts out.
  set(LINE_MP_TEST_LINKER "gold" CACHE STRING "Linker for line_mp_tests (-fuse-ld=<value>; empty = default)")
  if(LINE_MP_TEST_LINKER)
    include(CheckCXXSourceCompiles)
    set(CMAKE_REQUIRED_LINK_OPTIONS "-fuse-ld=${LINE_MP_TEST_LINKER}")
    check_cxx_source_compiles("int main() { return 0; }" LINE_MP_HAVE_LD_${LINE_MP_TEST_LINKER})
    unset(CMAKE_REQUIRED_LINK_OPTIONS)
    if(LINE_MP_HAVE_LD_${LINE_MP_TEST_LINKER})
      target_link_options(line_mp_tests PRIVATE "-fuse-ld=${LINE_MP_TEST_LINKER}")
      message(STATUS "line_mp_tests: linking with ${LINE_MP_TEST_LINKER}")
    else()
      message(STATUS "line_mp_tests: ${LINE_MP_TEST_LINKER} unavailable, default linker")
    endif()
  endif()
  add_test(NAME line_mp_tests COMMAND line_mp_tests)
endif()

# bench/ is stripped from the release archives for the same reason tests/ is, so
# the same guard applies: the option alone would name a source file that a
# distributed tree does not have.
if(LINE_MP_BUILD_BENCH AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/bench)
  add_executable(bench_backends bench/bench_backends.cpp)
  target_link_libraries(bench_backends PRIVATE line_mp)
  # Wall-clock of the native LDES engine, for comparison against the Java one
  # on the same model and the same completion budget.
  add_executable(bench_ldes_engine bench/bench_ldes_engine.cpp)
  target_link_libraries(bench_ldes_engine PRIVATE line_mp)
endif()
