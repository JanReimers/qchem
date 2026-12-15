# cmake/Dependencies.cmake -- THE PIN TABLE: every source dependency, at one exact commit, in one place
# (doc/SharedDependenciesPlan.md, ruled 2026-11-10; step 1).
#
# Each dependency is fetched by GIT at its pinned commit, named by its full 40-character SHA: the commit hash IS the integrity
# check (a GitHub archive is NOT byte-stable over time -- its compression changed in Jan 2023 and broke archive checksums across
# the ecosystem -- so no archive hash is pinned; controller, 2026-11-10).  The pins began as the commits the retired submodules held (step 3, 2026-12-01).
# The FORKS (blaze, libxc) are the user's: change the fork, push, bump the commit here.  To build against a LOCAL checkout while a
# fork patch is unpushed: -DFETCHCONTENT_SOURCE_DIR_<NAME>=/path (CMake's own override; NAME upper-case, e.g. LIBXC).
#
# THE SHARED PREFIX FIRST (step 2): QCHEM_DEPS_PREFIX (default ~/Code/deps, filled by scripts/deps-install) holds every pin's
# SOURCES at <prefix>/src/<name>-<commit> and libxc / libcint BUILT at <prefix>/<compiler>/<name>-<commit>-<flavor>/build.  A
# pin found there is used as is (no download, no rebuild); a pin missing from it is fetched here, as before -- the fallback for a
# tree with no prefix (an outsider's clone, CI).  The prefix's keys are portable -O3, never native (the invariant).
#
# What the project reads, after include():
#   QCHEM_BLAZE_DIR         blaze sources (headers; its cmake/ holds Blaze_Import)
#   QCHEM_JSON_INCLUDE      nlohmann/json single_include
#   QCHEM_BSPLINE_INCLUDE   BSplinebasis include
#   QCHEM_TABULATE_INCLUDE  tabulate include (our width-probe override first, then tabulate's)
#   QCHEM_POCKETFFT_DIR     pocketfft (pocketfft_hdronly.h)
#   QCHEM_GTEST_INCLUDE     googletest include; targets gtest / gtest_main (built here: a PIN, never the distro's -- ruling 2)
#   QCHEM_LIBXC_BUILD       libxc's BUILD dir (its generated headers); target xc
#   QCHEM_LIBCINT_SOURCE / QCHEM_LIBCINT_BUILD   libcint source and build dirs (include/ in each); target cint
#   QCHEM_DFTD3_FOUND       ON when simple-dftd3 is in the prefix (OPTIONAL): then target dftd3 (its shared library and C header,
#                           dftd3.h) and QCHEM_DFTD3_CLI (its own CLI, s-dftd3)
include(FetchContent)

set(QCHEM_DEPS_PREFIX "$ENV{HOME}/Code/deps" CACHE PATH "the shared dependency prefix (scripts/deps-install); a pin missing from it is fetched")
#! The C libraries' key: the compiler, and the flavor -- "release" (-O3 -DNDEBUG) for EVERY tree, RelChecked and Debug included,
#! exactly as the in-tree build gave them (RelChecked changes the C++ flags only).
# (the C++ compiler's id: the project requires clang++ and clang from one toolchain, and C is not enabled yet at this point)
string(TOLOWER "${CMAKE_CXX_COMPILER_ID}-${CMAKE_CXX_COMPILER_VERSION}" QCHEM_DEPS_COMPILER)
set(QCHEM_DEPS_FLAVOR release)

#  one row per dependency: name | repository (no .git) | the full 40-character commit
set(QCHEM_PINS
    "blaze|https://github.com/JanReimers/blaze|c90b4a299f3f6f74c482c890a7bb520b4ee5f4ee"
    "json|https://github.com/nlohmann/json|568b708fd46deeb23a959381393a7564f1586588"
    "BSplinebasis|https://github.com/okruz/BSplinebasis|678b28d226f781d4405ec20027489b520688d9a5"
    "tabulate|https://github.com/p-ranav/tabulate|b9026bf1e31dd561680e20cfda2a37716161aac1"
    "pocketfft|https://github.com/mreineck/pocketfft|c90e55b3d529f8efa40ed01a20de22405f45fc65"
    "googletest|https://github.com/google/googletest|175c1b55cfb3dbed519b94a370c083aac605009f"
    "libxc|https://github.com/JanReimers/libxc|d00e5d0e2696cb15d7fcf6cf01dc447334cc70e2"
    "libcint|https://github.com/sunqm/libcint|c72d30662ba08048940c9000cc352a220c867712"
    "mctc-lib|https://github.com/grimme-lab/mctc-lib|aec7f40ccf1b0dceb9156ae6dc6667fd61206916"
    "toml-f|https://github.com/toml-f/toml-f|51a26158c6d52bbc59cb482bdd13f00d7fd032a3"
    "s-dftd3|https://github.com/dftd3/simple-dftd3|84cb7cddd8d6669c4ecd59b06d53e0d373656239"
)

#! Declare every pin.  HEADER_ONLY ones are populated without add_subdirectory (SOURCE_SUBDIR points nowhere): their own
#! CMakeLists (tests, install rules, options) are not ours to configure.
set(_qchemHeaderOnly blaze json BSplinebasis tabulate pocketfft)
#! PREFIX-ONLY pins: the Fortran library simple-dftd3 and the two pins its build reads.  This project enables no Fortran, so they are
#! never fetched or built here: scripts/deps-install builds them into the prefix, and configure STOPS below when they are not there.
set(_qchemPrefixOnly mctc-lib toml-f s-dftd3)
foreach(row IN LISTS QCHEM_PINS)
    string(REPLACE "|" ";" pin "${row}")   # one row: name | repository | commit
    list(GET pin 0 name)
    list(GET pin 1 repo)
    list(GET pin 2 commit)
    set(QCHEM_PIN_${name} ${commit})
    if(name IN_LIST _qchemPrefixOnly)
        continue()
    endif()
    # A prefix SOURCE stands in for the download (CMake's own override), unless the caller already points this pin elsewhere.
    string(TOUPPER "${name}" _NAME)
    set(_inPrefix "${QCHEM_DEPS_PREFIX}/src/${name}-${commit}")
    # FetchContent caches the override, so after a PIN BUMP a reconfigure still holds the OLD commit's prefix source, which would
    # read below as a "stated local source" and silently build the old commit (the blaze bump c90b4a29, 2026-11-24, built against
    # 7478a70b this way).  A cached prefix source of THIS dependency at ANOTHER commit is our own stale pin, never a user's
    # statement: drop it, so the pin is re-resolved (prefix, else fetch).  A path outside the prefix is still the user's, untouched.
    if(FETCHCONTENT_SOURCE_DIR_${_NAME} MATCHES "^${QCHEM_DEPS_PREFIX}/src/${name}-[0-9a-f]+$"
       AND NOT FETCHCONTENT_SOURCE_DIR_${_NAME} STREQUAL _inPrefix)
        message(STATUS "dependency ${name}: the cached prefix source ${FETCHCONTENT_SOURCE_DIR_${_NAME}} is a stale pin; re-resolving at ${commit}")
        unset(FETCHCONTENT_SOURCE_DIR_${_NAME})
        unset(FETCHCONTENT_SOURCE_DIR_${_NAME} CACHE)
    endif()
    if(NOT FETCHCONTENT_SOURCE_DIR_${_NAME} AND IS_DIRECTORY "${_inPrefix}")
        set(FETCHCONTENT_SOURCE_DIR_${_NAME} "${_inPrefix}")
    endif()
    # (FetchContent caches the override, so a RECONFIGURE sees it already set: the prefix path is still the prefix route)
    if(FETCHCONTENT_SOURCE_DIR_${_NAME} STREQUAL _inPrefix)
        message(STATUS "dependency ${name}: the shared prefix's source (${_inPrefix})")
    elseif(FETCHCONTENT_SOURCE_DIR_${_NAME})
        message(STATUS "dependency ${name}: a stated local source (${FETCHCONTENT_SOURCE_DIR_${_NAME}})")
    else()
        message(STATUS "dependency ${name}: FETCHED by git at ${commit} -- not in the prefix ${QCHEM_DEPS_PREFIX} (scripts/deps-install fills it)")
    endif()
    set(_sub "")
    if(name IN_LIST _qchemHeaderOnly)
        set(_sub SOURCE_SUBDIR qchem-headers-only-no-cmake)
    endif()
    FetchContent_Declare(${name}
        GIT_REPOSITORY ${repo}.git
        GIT_TAG        ${commit}      # a full commit SHA: the integrity check (never a branch or tag that can move)
        GIT_SUBMODULES ""             # a dependency's own submodules are not ours
        ${_sub})
endforeach()

# The header-only sources.
FetchContent_MakeAvailable(blaze json BSplinebasis tabulate pocketfft)
set(QCHEM_BLAZE_DIR        ${blaze_SOURCE_DIR})
set(QCHEM_JSON_INCLUDE     ${json_SOURCE_DIR}/single_include)
set(QCHEM_BSPLINE_INCLUDE  ${bsplinebasis_SOURCE_DIR}/include)
#! tabulate's width probe is OURS (cmake/tabulate-override/tabulate/utf8.hpp: display width from the code points, no global locale
#! swap per cell; doc/Records/CleanupHistory3.md, lane G 2026-12-15).  Its directory comes FIRST, so tabulate's own
#! `#include <tabulate/utf8.hpp>` resolves to it.  The override was read against ONE pin: a pin move stops here until it is re-read.
set(_qchemTabulateOverridePin b9026bf1e31dd561680e20cfda2a37716161aac1)
if(NOT QCHEM_PIN_tabulate STREQUAL _qchemTabulateOverridePin)
    message(FATAL_ERROR "tabulate moved to ${QCHEM_PIN_tabulate}, but cmake/tabulate-override/tabulate/utf8.hpp replaces the "
                        "utf8.hpp of ${_qchemTabulateOverridePin}.  -- To fix this, please re-read the new pin's include/tabulate/utf8.hpp "
                        "(and its callers of get_sequence_length) against the override, then move _qchemTabulateOverridePin.")
endif()
set(QCHEM_TABULATE_INCLUDE ${PROJECT_SOURCE_DIR}/cmake/tabulate-override ${tabulate_SOURCE_DIR}/include)
set(QCHEM_POCKETFFT_DIR    ${pocketfft_SOURCE_DIR})

# googletest: built here, at the pin (ruling 2: test discovery broke once on a googletest/CMake change -- never the distro's).
set(BUILD_GMOCK OFF CACHE BOOL "Disable GoogleMock for this project" FORCE)
set(INSTALL_GTEST OFF CACHE BOOL "googletest: no install rules" FORCE)
FetchContent_MakeAvailable(googletest)
set(QCHEM_GTEST_INCLUDE ${googletest_SOURCE_DIR}/googletest/include)

# libxc / libcint are BUILT later (qchem_build_c_dependencies, after the project's targets), but src/ names their include
# directories before that: FetchContent's own layout says where they will be, and the macro checks it once they exist.
# From the prefix when its key is there (built by scripts/deps-install), else where FetchContent will build them.
set(_xcKey   "${QCHEM_DEPS_PREFIX}/${QCHEM_DEPS_COMPILER}/libxc-${QCHEM_PIN_libxc}-${QCHEM_DEPS_FLAVOR}/build")
set(_cintKey "${QCHEM_DEPS_PREFIX}/${QCHEM_DEPS_COMPILER}/libcint-${QCHEM_PIN_libcint}-${QCHEM_DEPS_FLAVOR}/build")
if(EXISTS "${_xcKey}/libxc.so" AND EXISTS "${_cintKey}/libcint.a")
    set(QCHEM_C_DEPS_FROM_PREFIX ON)
    set(QCHEM_LIBXC_BUILD    ${_xcKey})
    set(QCHEM_LIBCINT_SOURCE ${QCHEM_DEPS_PREFIX}/src/libcint-${QCHEM_PIN_libcint})
    set(QCHEM_LIBCINT_BUILD  ${_cintKey})
    message(STATUS "dependencies libxc, libcint: the shared prefix's builds (${QCHEM_DEPS_COMPILER}, ${QCHEM_DEPS_FLAVOR})")
else()
    message(STATUS "dependencies libxc, libcint: BUILT in this tree -- no ${QCHEM_DEPS_COMPILER} build of them in the prefix "
                   "${QCHEM_DEPS_PREFIX} (scripts/deps-install fills it)")
    set(QCHEM_C_DEPS_FROM_PREFIX OFF)
    set(QCHEM_LIBXC_BUILD    ${FETCHCONTENT_BASE_DIR}/libxc-build)
    if(FETCHCONTENT_SOURCE_DIR_LIBCINT)                       # a prefix (or local) source, built here
        set(QCHEM_LIBCINT_SOURCE ${FETCHCONTENT_SOURCE_DIR_LIBCINT})
    else()
        set(QCHEM_LIBCINT_SOURCE ${FETCHCONTENT_BASE_DIR}/libcint-src)
    endif()
    set(QCHEM_LIBCINT_BUILD  ${FETCHCONTENT_BASE_DIR}/libcint-build)
endif()

# SIMPLE-DFTD3 IS OPTIONAL (user rulings 2026-12-02 on the OpenWork §2 D3 row: "Yes we should try both.  I suggest we start by
# linking simple-dftd3 and then decide about re-implementing ourselves later."; then "if it easy to make it optional then we ca do
# that.  If it gets very complicated just make it required.").  Grimme's D3 dispersion (dftd3/simple-dftd3,
# LGPL-3.0-or-later: linked as the SHARED library, unmodified, so the licence asks only that it stays replaceable; its library
# dependency mctc-lib is Apache-2.0; toml-f, Apache-2.0 OR MIT, serves only its CLI).  It is Fortran, built into the prefix by
# scripts/deps-install (gfortran, OpenMP off: that script's header says why) under a key naming its own commit AND the commits of
# the two pins its build read.
#   ABSENT  -> QCHEM_DFTD3_FOUND OFF, a status line says D3 is off and why, the library builds as ever, Dftd3Smoke is not built.  A D3
#              term (lane A, later) must then be REFUSED by name with an Outcome ("-- To fix this, please run scripts/deps-install"),
#              never skipped: ONE place decides, a small module whose implementation TU CMake picks by QCHEM_DFTD3_FOUND (no #ifdef).
#   PRESENT -> target dftd3, and the smoke below must pass: a library that is there but broken STOPS configure (it would be wrong
#              to fall back to "off" for a prefix that claims to have it).
string(SUBSTRING "${QCHEM_PIN_mctc-lib}" 0 12 _d3Mctc)
string(SUBSTRING "${QCHEM_PIN_toml-f}" 0 12 _d3Toml)
set(_d3Key "s-dftd3-${QCHEM_PIN_s-dftd3}-mctc-lib-${_d3Mctc}-toml-f-${_d3Toml}-${QCHEM_DEPS_FLAVOR}")
file(GLOB _d3Builds LIST_DIRECTORIES true "${QCHEM_DEPS_PREFIX}/*/${_d3Key}/build")
list(SORT _d3Builds)   # several Fortran compilers' keys may coexist: the first, by name, deterministically
set(_d3Include "${QCHEM_DEPS_PREFIX}/src/s-dftd3-${QCHEM_PIN_s-dftd3}/include")
if(NOT _d3Builds OR NOT EXISTS "${_d3Include}/dftd3.h")
    set(QCHEM_DFTD3_FOUND OFF)
    message(STATUS "simple-dftd3: OFF -- not in the shared prefix ${QCHEM_DEPS_PREFIX} (want <fortran compiler>/${_d3Key}/build); "
        "D3 dispersion will be refused by name.  -- To turn it on, please run scripts/deps-install (gfortran by default).")
else()
    set(QCHEM_DFTD3_FOUND ON)
    list(GET _d3Builds 0 QCHEM_DFTD3_BUILD)
    set(QCHEM_DFTD3_CLI "${QCHEM_DFTD3_BUILD}/app/s-dftd3")
    add_library(dftd3 SHARED IMPORTED GLOBAL)
    set_target_properties(dftd3 PROPERTIES IMPORTED_LOCATION "${QCHEM_DFTD3_BUILD}/libs-dftd3.so" INTERFACE_INCLUDE_DIRECTORIES "${_d3Include}")
    # The smoke: the library loads under this toolchain, answers the pin's version, and gives a PBE D3(BJ) energy (cmake/Dftd3Smoke.cpp).
    set(_d3Rpath "-Wl,-rpath,${QCHEM_DFTD3_BUILD}")
    foreach(_d IN LISTS CMAKE_BUILD_RPATH)
        list(APPEND _d3Rpath "-Wl,-rpath,${_d}")
    endforeach()
    try_run(_d3Run _d3Compile
            SOURCES "${PROJECT_SOURCE_DIR}/cmake/Dftd3Smoke.cpp"
            CMAKE_FLAGS "-DINCLUDE_DIRECTORIES=${_d3Include};${QCHEM_JSON_INCLUDE}"
            LINK_LIBRARIES "${QCHEM_DFTD3_BUILD}/libs-dftd3.so"
            LINK_OPTIONS ${_d3Rpath}
            CXX_STANDARD 23
            COMPILE_OUTPUT_VARIABLE _d3CompileOut RUN_OUTPUT_VARIABLE _d3RunOut)
    file(READ "${QCHEM_DEPS_PREFIX}/src/s-dftd3-${QCHEM_PIN_s-dftd3}/fpm.toml" _d3Fpm)
    string(REGEX MATCH "version = \"([0-9]+)\\.([0-9]+)\\.([0-9]+)\"" _d3Ver "${_d3Fpm}")
    set(_d3VersionText "${CMAKE_MATCH_1}.${CMAKE_MATCH_2}.${CMAKE_MATCH_3}")
    math(EXPR _d3WantVersion "${CMAKE_MATCH_1}*10000 + ${CMAKE_MATCH_2}*100 + ${CMAKE_MATCH_3}")
    string(REGEX MATCH "^[0-9]+" _d3GotVersion "${_d3RunOut}")
    if(NOT _d3Compile OR NOT _d3Run EQUAL 0 OR NOT _d3GotVersion EQUAL _d3WantVersion)
        message(FATAL_ERROR "simple-dftd3 at ${QCHEM_DFTD3_BUILD} fails its smoke test: version '${_d3GotVersion}' (want ${_d3WantVersion}, "
            "the pin's), output '${_d3RunOut}'.\n${_d3CompileOut}\n-- To fix this, please rebuild it with scripts/deps-install.")
    endif()
    string(REGEX REPLACE "^[0-9]+ +" "" _d3Energy "${_d3RunOut}")
    string(STRIP "${_d3Energy}" _d3Energy)
    message(STATUS "simple-dftd3: v${_d3VersionText} (pin ${QCHEM_PIN_s-dftd3}), ${QCHEM_DFTD3_BUILD}; "
                   "smoke PBE D3(BJ) E(CoO2) = ${_d3Energy} Ha")
endif()

#! The C libraries the project builds and links (libxc, libcint), made available where the root CMakeLists asks -- AFTER its
#! own targets, with BUILD_TESTING off (their tests are not ours), exactly as the retired add_subdirectory(submodules/...) did.
#! Both compile at plain -O3 (the root applies -march=native to C++ TUs only), which step 2's portable prefix relies on.
macro(qchem_build_c_dependencies)
  if(QCHEM_C_DEPS_FROM_PREFIX)
    # The prefix's builds, as the targets the project links by name (xc shared, cint static and PIC).
    add_library(xc SHARED IMPORTED GLOBAL)
    set_target_properties(xc PROPERTIES IMPORTED_LOCATION "${QCHEM_LIBXC_BUILD}/libxc.so")
    add_library(cint STATIC IMPORTED GLOBAL)
    set_target_properties(cint PROPERTIES IMPORTED_LOCATION "${QCHEM_LIBCINT_BUILD}/libcint.a")
  else()
    set(BUILD_TESTING OFF CACHE BOOL "Disable embedded dependency tests" FORCE)
    FetchContent_MakeAvailable(libxc)
    # libcint (Apache-2.0): static, no Fortran interface (we call the C API directly).
    set(ENABLE_STATIC ON  CACHE BOOL "Build libcint as a static library" FORCE)
    set(WITH_FORTRAN  OFF CACHE BOOL "libcint Fortran interface (unused)" FORCE)
    FetchContent_MakeAvailable(libcint)
    set_property(TARGET cint PROPERTY POSITION_INDEPENDENT_CODE ON)   # qcGaussian_BS is shared, so the static cint must be PIC
    set(BUILD_TESTING ON CACHE BOOL "Enable testing for this project" FORCE)
    foreach(_p "QCHEM_LIBXC_BUILD;libxc_BINARY_DIR" "QCHEM_LIBCINT_SOURCE;libcint_SOURCE_DIR" "QCHEM_LIBCINT_BUILD;libcint_BINARY_DIR")
        list(GET _p 0 _named)
        list(GET _p 1 _actual)
        if(NOT "${${_named}}" STREQUAL "${${_actual}}")
            message(FATAL_ERROR "Dependencies.cmake: ${_named} was announced as '${${_named}}' but FetchContent put it at '${${_actual}}'")
        endif()
    endforeach()
  endif()
endmacro()
