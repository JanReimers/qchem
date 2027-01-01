cmake_minimum_required(VERSION 3.31.6)
# `import std` (user ruling 2026-11-25, with libc++ below): every target is C++23 (a C++20 TU cannot load a C++23 BMI) and may import
# std / std.compat as modules.  CMake still gates this behind an EXPERIMENTAL UUID that CHANGES with each CMake release: the one below is
# CMake 4.2's.  On another CMake configure stops here; to upgrade, take the new UUID from that CMake's Help/dev/experimental.rst.
if(NOT CMAKE_VERSION VERSION_GREATER_EQUAL 4.2 OR CMAKE_VERSION VERSION_GREATER_EQUAL 4.3)
    message(FATAL_ERROR "import std is gated by a per-release CMake UUID; this tree holds CMake 4.2's and this is CMake ${CMAKE_VERSION}.\n"
        "-- To fix this, please configure with CMake 4.2.x, or update CMAKE_EXPERIMENTAL_CXX_IMPORT_STD in the root CMakeLists.txt to this "
        "CMake's UUID (Help/dev/experimental.rst) and widen this check.")
endif()
# C++ modules build only under Ninja (or Visual Studio).  CMake's default on Linux is Unix Makefiles, and with it configure runs to the
# end and fails at the GENERATE step, one raw error per target (measured in a stock Ubuntu 26.04 container, lane G 2026-12-06); a
# CMakeLists cannot choose its own generator, so it refuses here, first.
if(NOT CMAKE_GENERATOR MATCHES "^Ninja")
    message(FATAL_ERROR "This project is C++ modules throughout, which CMake builds only with the Ninja generators; this tree uses "
        "'${CMAKE_GENERATOR}'.\n-- To fix this, please configure a FRESH (wiped) tree with -G Ninja (the ninja-build package).")
endif()
set(CMAKE_EXPERIMENTAL_CXX_IMPORT_STD "d0edc3af-4c50-42ea-a356-e2862fe7a444")
set(CMAKE_CXX_MODULE_STD ON)
set(CMAKE_CXX_STANDARD 23)
# ONE INPUT: the C++ compiler (user, 2026-11-23: "external users who try and build, just need to provide a compiler path ... and our
# cmake files handle the rest").  The C and Fortran compilers default to clang and flang BESIDE the stated clang++ (the dependencies
# build C, and Fortran is enabled below), so a tree never mixes the stated LLVM with the system cc.  A stated CC / FC / CMAKE_*_COMPILER wins.
set(_qchemCxx "${CMAKE_CXX_COMPILER}")
if(NOT _qchemCxx)
    set(_qchemCxx "$ENV{CXX}")
endif()
if(_qchemCxx MATCHES "clang\\+\\+(-[0-9]+)?$")
    get_filename_component(_qchemLLVMBin "${_qchemCxx}" DIRECTORY)
    if(NOT DEFINED CMAKE_C_COMPILER AND NOT DEFINED ENV{CC} AND EXISTS "${_qchemLLVMBin}/clang")
        set(CMAKE_C_COMPILER "${_qchemLLVMBin}/clang" CACHE FILEPATH "C compiler: clang beside the stated clang++")
    endif()
    if(NOT DEFINED CMAKE_Fortran_COMPILER AND NOT DEFINED ENV{FC} AND EXISTS "${_qchemLLVMBin}/flang")
        set(CMAKE_Fortran_COMPILER "${_qchemLLVMBin}/flang" CACHE FILEPATH "Fortran compiler: flang beside the stated clang++")
    endif()
endif()
# THE C++ STANDARD LIBRARY IS LLVM's libc++ (user ruling 2026-11-25, "Go ahead with libc++"; lane G study laneG-import-std-feasibility.md).
# It is part of the toolchain, so it is the project's choice and never an input: it goes into the INITIAL CMAKE_CXX_FLAGS (every C++
# compile AND link, try_compile and the dependencies included).  It is chosen before project() so the compiler checks run with it.  The
# check after project() refuses a tree whose cached flags predate this (a reconfigured libstdc++ tree): libc++ and libstdc++ objects
# must never mix in one binary.
string(APPEND CMAKE_CXX_FLAGS_INIT " -stdlib=libc++")
# THE WEEKLY THREAD-SANITIZER TREE (user 2026-11-26: "Maybe the TSan run could be weekly if it is much slower" -- lane G's
# ~/Code/qchem6-runs/tsan-weekly).  No routine sweep runs threaded (landings and the nightlies are serial), so nothing else sees a race
# in an OpenMP region.  -fsanitize=thread must reach EVERY C++ TU and every link (the runtime lives in the executable), so it is set
# here, before project(), where the try_run checks below see it too.  At run time point OMP_TOOL_LIBRARIES at this clang's libarcher.so
# (OpenMP's barriers and reductions made visible to TSan) and TSAN_OPTIONS at scripts/tsan.supp (libomp's own suspend/resume init).
# A TSan tree is a DIAGNOSTIC tree: its numbers and timings are never anchors.
option(QCHEM_TSAN "Thread-sanitizer build (the weekly race sweep); never an anchor tree" OFF)
if(QCHEM_TSAN)
    string(APPEND CMAKE_CXX_FLAGS_INIT " -fsanitize=thread")   # CMake puts the C++ flags on every C++ link line too; not the
                                                                # linker-flag variables, which also reach flang's links (it refuses the flag)
endif()
project(qchem VERSION 0.1.0 LANGUAGES CXX)
# Release unless stated: the tests, the anchors and the timings are all Release numbers (RelChecked is Release + QCHEM_RELCHECKED).
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type (default Release)" FORCE)
    message(STATUS "CMAKE_BUILD_TYPE not stated: Release")
endif()

if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    message(FATAL_ERROR
        "This project requires the Clang C++ toolchain. "
        "State clang++ alone (C and Fortran are derived from it), on a fresh tree, for example: "
        "cmake -S . -B build/Release -G Ninja -DCMAKE_CXX_COMPILER=/opt/LLVM-23.1.4-Linux-X64/bin/clang++"
    )
endif()
# FULL BMIs.  Clang 23 writes REDUCED BMIs by default, and those do not merge the duplicate Blaze partial specializations that
# qchem.Types and qchem.Blaze both include textually in their global-module fragments: MultTraitEval2, SolveTraitEval2 ... turn
# ambiguous and 59 objects fail (lane G, 2026-11-23).  -fno-modules-reduced-bmi restores the full BMIs clang 21 writes by default;
# clang 21 does not know the flag, so it is added only where the compiler accepts it.  A compile option (not CMAKE_CXX_FLAGS),
# so it stays off the link line.
include(CheckCXXCompilerFlag)
check_cxx_compiler_flag(-fno-modules-reduced-bmi QCHEM_CXX_HAS_NO_REDUCED_BMI)
if(QCHEM_CXX_HAS_NO_REDUCED_BMI)
    add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-fno-modules-reduced-bmi>)
endif()
# libc++: the tree must really be on it, and every binary must LOAD the libc++ of this clang (the /opt tarball keeps it in its per-target
# runtime dir, which is not on the loader's default search, so its directory joins CMAKE_BUILD_RPATH here, before any target and before
# the OpenMP runtime check below).
include(CheckCXXSourceCompiles)
check_cxx_source_compiles("#include <version>\n#ifndef _LIBCPP_VERSION\n#error not libc++\n#endif\nint main(){}" QCHEM_ON_LIBCXX)
if(NOT QCHEM_ON_LIBCXX)
    message(FATAL_ERROR "This project builds on LLVM's libc++ (user ruling 2026-11-25), and this tree compiles against another standard "
        "library (CMAKE_CXX_FLAGS='${CMAKE_CXX_FLAGS}' has no -stdlib=libc++: the tree was configured before the switch, or the flags were "
        "stated by hand).\n-- To fix this, please configure a FRESH (wiped) tree, or add -stdlib=libc++ to a stated CMAKE_CXX_FLAGS.")
endif()
execute_process(COMMAND ${CMAKE_CXX_COMPILER} -stdlib=libc++ -print-file-name=libc++.so.1 OUTPUT_VARIABLE _qchemLibcxx OUTPUT_STRIP_TRAILING_WHITESPACE)
if(NOT IS_ABSOLUTE "${_qchemLibcxx}" OR NOT EXISTS "${_qchemLibcxx}")
    message(FATAL_ERROR "libc++: ${CMAKE_CXX_COMPILER} does not ship libc++.so.1 (-print-file-name answered '${_qchemLibcxx}').\n"
        "-- To fix this, please state a clang++ whose LLVM install includes libc++ (the /opt/LLVM-23.1.4-Linux-X64 tarball does).")
endif()
get_filename_component(_qchemLibcxx "${_qchemLibcxx}" REALPATH)
get_filename_component(_qchemLibcxxDir "${_qchemLibcxx}" DIRECTORY)
list(APPEND CMAKE_BUILD_RPATH "${_qchemLibcxxDir}")
message(STATUS "C++ standard library: libc++ (${_qchemLibcxxDir}, in the build RPATH)")
# The Python bindings are a shared module, so every object linked into it is position independent: QCHEM_PYBIND implies PIC
# (without it the thread_local qchem::detail::g_outerDepth takes a local-exec TLS relocation no shared object can use).
# Declared here, before the first target, because CMAKE_POSITION_INDEPENDENT_CODE is read when a target is created.
option(QCHEM_PYBIND "Build the nanobind Python bindings (pybind/)" OFF)
if(QCHEM_PYBIND)
    set(CMAKE_POSITION_INDEPENDENT_CODE ON)
endif()

# OpenMP: used ONLY for the GPW collocate/integrate pair-loop parallelism in qcGaussian_BS
# (PG_Cart_MnD::NR_Evaluator).  Opt-in at runtime (GPW_OMP_THREADS>1) and serial by default, so it never
# changes the bit-anchors.  The code gates on our own QCHEM_OPENMP macro (set alongside the flag), a
# holdover from the -fopenmp=libgomp era (link-compat only, no _OPENMP) that remains the project-owned
# gate now that real -fopenmp defines _OPENMP everywhere.
find_package(OpenMP QUIET)
if(OpenMP_CXX_FOUND)
    # OpenMP must be TRULY GLOBAL under C++20 modules: the OpenMP language mode is part of a PCM's
    # configuration and clang refuses to MIX (importing a non-OpenMP PCM into an -fopenmp TU errors
    # "OpenMP support differs in precompiled file", and vice versa) -- so per-target scoping cannot
    # build, and a per-target option VAR is not applied uniformly enough.  (The -O/-march codegen flags
    # below learned the SAME lesson the hard way in 2026-08-20 and now live in CMAKE_CXX_FLAGS_<CONFIG>
    # for exactly this reason -- target features are part of a PCM's configuration too.)
    # Hence: the flag goes into CMAKE_CXX_FLAGS (every C++ TU, Fortran/C untouched), the define into
    # add_compile_definitions (directory-inherited everywhere), and the runtime into link_libraries
    # (every target declared after this point).  QCHEM_OPENMP gates the (opt-in via GPW_OMP_THREADS,
    # serial-by-default) parallel code.
    # The /opt LLVM 23.1.4 tarball (the project's toolchain since 2026-11-24) ships its own omp.h and libomp, and find_package finds
    # them unaided.  HISTORY: the /opt LLVM 21.1.6 tarball lacked omp.h, and its trees pointed find_package at apt's libomp-dev:
    #   cmake -DOpenMP_CXX_FLAGS="-fopenmp -I/usr/lib/llvm-21/lib/clang/21/include" \
    #         -DOpenMP_CXX_LIB_NAMES=omp -DOpenMP_omp_LIBRARY=/usr/lib/x86_64-linux-gnu/libomp.so .
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    add_compile_definitions(QCHEM_OPENMP)
    link_libraries(${OpenMP_omp_LIBRARY})
    # The libomp a binary LOADS must be the one it LINKS (2026-11-23, lane G, clang 23: the tree linked /opt's libomp by full path, CMake
    # left that directory out of RUNPATH -- it is one of the /opt clang's implicit link dirs -- and every binary silently ran on apt's older
    # /usr/lib libomp).  cmake/OpenMPRuntimeCheck.cpp is linked the tree's way and prints the libomp it loads at run time.  When the loader's
    # default search already finds the linked one (apt's libomp in /usr/lib) nothing is added: a system dir at the head of RUNPATH would
    # reorder every other library's lookup.  Otherwise the library's directory joins CMAKE_BUILD_RPATH, and the check must then pass.
    separate_arguments(_qchemOmpFlags UNIX_COMMAND "${OpenMP_CXX_FLAGS}")
    get_filename_component(_qchemOmpLinked "${OpenMP_omp_LIBRARY}" REALPATH)
    get_filename_component(_qchemOmpDir "${OpenMP_omp_LIBRARY}" DIRECTORY)
    function(qchem_omp_loaded out rpaths)
        set(_rpathOpts "")
        foreach(_d IN LISTS rpaths)
            list(APPEND _rpathOpts "-Wl,-rpath,${_d}")
        endforeach()
        try_run(_run _compile
                SOURCES "${PROJECT_SOURCE_DIR}/cmake/OpenMPRuntimeCheck.cpp" NO_CACHE
                COMPILE_DEFINITIONS ${_qchemOmpFlags}
                LINK_OPTIONS ${_qchemOmpFlags} ${_rpathOpts}
                LINK_LIBRARIES "${OpenMP_omp_LIBRARY}"
                COMPILE_OUTPUT_VARIABLE _compileOut RUN_OUTPUT_STDOUT_VARIABLE _loaded)  # stdout only: a TSan libomp WARNS on stderr
        if(NOT _compile OR NOT _run EQUAL 0)
            message(FATAL_ERROR "OpenMP: a program linked against ${OpenMP_omp_LIBRARY} with '${OpenMP_CXX_FLAGS}' does not build or run:\n"
                "${_compileOut}\n-- To fix this, please state -DOpenMP_omp_LIBRARY=<the libomp.so of this clang> (and OpenMP_CXX_FLAGS) on a fresh tree.")
        endif()
        set(${out} "${_loaded}" PARENT_SCOPE)
    endfunction()
    qchem_omp_loaded(_qchemOmpLoaded "${CMAKE_BUILD_RPATH}")
    set(_qchemOmpHow "by the loader's default search")
    if(NOT _qchemOmpLoaded STREQUAL _qchemOmpLinked)
        list(APPEND CMAKE_BUILD_RPATH "${_qchemOmpDir}")
        qchem_omp_loaded(_qchemOmpLoaded "${CMAKE_BUILD_RPATH}")
        set(_qchemOmpHow "through the build RPATH ${_qchemOmpDir}")
    endif()
    if(NOT _qchemOmpLoaded STREQUAL _qchemOmpLinked)
        message(FATAL_ERROR "OpenMP: the tree links ${_qchemOmpLinked}, but a program built the same way LOADS ${_qchemOmpLoaded} at run time, "
            "even with ${_qchemOmpDir} in its RPATH (LD_LIBRARY_PATH='$ENV{LD_LIBRARY_PATH}', which overrides RPATH).  Every binary would run "
            "silently on another OpenMP runtime.\n-- To fix this, please unset LD_LIBRARY_PATH for the build, or state "
            "-DOpenMP_omp_LIBRARY=<the libomp.so you mean to run on> on a fresh tree.")
    endif()
    message(STATUS "OpenMP runtime: ${_qchemOmpLoaded}, loaded as linked (${_qchemOmpHow})")
    # Blaze SMP must stay OFF: real -fopenmp defines _OPENMP in every TU, which flips Blaze's
    # shared-memory parallelization ON by default -- an unintended side effect of the global OpenMP
    # mode.  Blaze then wraps EVERY smpAssign (even tiny, below-threshold ones) in BLAZE_PARALLEL_SECTION,
    # whose guard flag is a GLOBAL non-atomic bool -- two of our GPW pair-loop workers doing any Blaze
    # vector copy race on it and one throws std::runtime_error("Nested parallel sections detected"),
    # which escapes the OpenMP region as std::terminate (the intermittent threaded-NaF abort,
    # doc/GPWPlan1.md).  Serial Blaze is also what every committed anchor was calibrated against, and
    # the parallelism strategy is ONE flat OpenMP region at the pair loop -- never nested regions.
    add_compile_definitions(BLAZE_USE_SHARED_MEMORY_PARALLELIZATION=0)
endif()

# Blaze -> BLAS for the dense products.  ⚠ DEFAULT **ON** -- see the "DEFAULT ON since 2026-08-15" note
# below.  (This line used to read "OFF by default; -DQCHEM_BLAZE_BLAS=ON to try it", which stayed behind
# when the option flipped and then misled doc/Records/ParallelAndOraclePlan.md 1.2 into planning a session around
# turning on something that had been on for three weeks.  Corrected 2026-09-06.)
#
# Blaze's own kernels are SIMD but build at the SSE2 baseline here (BUILD_MARCH_NATIVE is OFF), and the
# GPW hot path is now dominated by big dense products -- the XC-mesh Phi GEMMs, O(npts n^2) per SCF
# iteration (doc/GPWPlan1.md "THE RUNTIME GAP, MEASURED").  With OpenBLAS installed AND pinned to one
# thread (qchem::PinBlasToOneThread), routing those into zgemm/dgemm composes correctly with our own
# threading: OUR OpenMP region provides the parallelism, BLAS provides a fast serial kernel per block --
# one level of parallelism, deterministic reductions.
#
# It is a global define, not the Blaze cmake target's INTERFACE one: our TUs reach Blaze through
# `import qchem.Blaze` and never LINK the Blaze target, so the interface define does not reach them.
# BLAZE_BLAS_IS_PARALLEL stays 0 (its default) -- that is the pin, restated where Blaze can see it.
#
# DEFAULT ON since 2026-08-15: measured 34.1 vs 2.55 GFlop/s on the XC-mesh product, and `ctest -j8`
# is 716/716 green with it (540 s vs 615 s).  A BLAS kernel sums in a different order than Blaze's, so
# last-ULP values move -- that is the only cost, and the sweep says the anchors absorb it.  Turn it off
# with -DQCHEM_BLAZE_BLAS=OFF on a box without OpenBLAS or to reproduce pre-2026-08-15 digits exactly.
# NB the code CHOOSES ITS SHAPE from this: with BLAS mode on, PWTerms' quadrature does ONE whole-matrix
# product (Blaze only dispatches when the DESTINATION is a plain matrix -- see the note there); with it
# off, the hand-blocked threaded triangular form.  So flipping this is not purely a numerics switch.
# OpenBLAS and LAPACK are REQUIRED whatever QCHEM_BLAZE_BLAS says: qcCommon calls openblas_set_num_threads (src/Common/CMakeLists.txt)
# and Blaze_Import below asks for BLAS and LAPACK.  Checked HERE, so a box without them gets one refusal that names the fix instead of
# FindBLAS's raw error from inside Blaze's import (stock Ubuntu 26.04 container, lane G 2026-12-06).
find_library(QCHEM_OPENBLAS_LIBRARY NAMES openblas)
find_package(LAPACK QUIET)
if(NOT QCHEM_OPENBLAS_LIBRARY OR NOT LAPACK_FOUND)
    message(FATAL_ERROR "OpenBLAS and LAPACK are required (Blaze's dense products and its LAPACK calls; qchem.Parallel pins OpenBLAS's "
        "threads): OpenBLAS '${QCHEM_OPENBLAS_LIBRARY}', LAPACK found '${LAPACK_FOUND}'.\n"
        "-- To fix this, please install them (Debian/Ubuntu: libopenblas-dev liblapack-dev) and reconfigure, or state "
        "-DQCHEM_OPENBLAS_LIBRARY=<path to libopenblas.so>.")
endif()
option(QCHEM_BLAZE_BLAS "Route Blaze's dense products through the system BLAS (needs OpenBLAS)" ON)
if(QCHEM_BLAZE_BLAS)
    add_compile_definitions(BLAZE_BLAS_MODE=1 BLAZE_BLAS_IS_PARALLEL=0)
    link_libraries(openblas)      # every target declared after this point resolves cblas_* itself
endif()

set(BasisDataPath "BASISSET_DATA_PATH=\"${PROJECT_SOURCE_DIR}/BasisSetData\"" CACHE INTERNAL "BasisSet data path compile definition")
set(CommonDataPath "COMMON_DATA_PATH=\"${PROJECT_SOURCE_DIR}/src/Common/Data\"" CACHE INTERNAL "Common data path compile definition")
set(LatticeDataPath "LATTICE_DATA_PATH=\"${PROJECT_SOURCE_DIR}/src/BasisSet/Lattice/Data\"" CACHE INTERNAL "Lattice_3D (GTH pseudopotential) data path compile definition")
set(PseudoDataPath "PSEUDO_DATA_PATH=\"${PROJECT_SOURCE_DIR}/src/Pseudopotential/Data\"" CACHE INTERNAL "Pseudopotential (GTH database) data path compile definition")
set(StructureDataPath "STRUCTURE_DATA_PATH=\"${PROJECT_SOURCE_DIR}/src/Structure/Data\"" CACHE INTERNAL "Pre-defined structures (molecules/materials JSON) data path compile definition")
set(ChargeDensityDataPath "CHARGEDENSITY_DATA_PATH=\"${PROJECT_SOURCE_DIR}/src/ChargeDensity/Data\"" CACHE INTERNAL "ChargeDensity (SAD atomic-density database) data path compile definition")

enable_language (Fortran)
enable_testing()
# The source audits below (HubInterfaceAudit, BasisDataCensus, SettingsDocAudit, GetenvAudit, CrossProductAudit, NoShellAudit, FoldBorrowerAudit, OperationsOfAudit) run python3.  Without it each one fails
# in 0.01 s with "python3: command not found", a red that names no fix (stock Ubuntu 26.04 container, lane G 2026-12-06), so it is
# refused here instead.  Not skipped: a skipped gate reads green.
find_program(QCHEM_PYTHON3 NAMES python3)
if(NOT QCHEM_PYTHON3)
    message(FATAL_ERROR "The source audits ctest runs (HubInterfaceAudit, SettingsDocAudit, GetenvAudit, CrossProductAudit, NoShellAudit, FoldBorrowerAudit, OperationsOfAudit) need python3, "
        "and none is on the PATH.\n-- To fix this, please install python3 (Debian/Ubuntu: python3) and reconfigure.")
endif()
# The written module rule as a test: no PUBLIC module unit may re-export an .Internal. module (V1.20c/d).
add_test(NAME InternalReexportAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-internal-reexports ${PROJECT_SOURCE_DIR}/src)
# The doxygen LIBRARY layer (user 2026-12-23: the groups are built into the sources): every module interface unit carries `\ingroup <its
# library>`, read from the CMake FILE_SET lists (LibraryGroupAudit), and src/Libraries.dot is the CMake link graph, reduced (LibraryGraphCurrent).
add_test(NAME LibraryGroupAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/library-groups ${PROJECT_SOURCE_DIR})
add_test(NAME LibraryGraphCurrent COMMAND ${PROJECT_SOURCE_DIR}/scripts/library-graph ${PROJECT_SOURCE_DIR} --check)
# ... and a library's own page shows its module graph (src/<dir>/<lib>.dot), read from the import lines.
add_test(NAME ModuleGraphsCurrent COMMAND ${PROJECT_SOURCE_DIR}/scripts/module-graph ${PROJECT_SOURCE_DIR} --check)
# A public module's Doxygen page shows a sample that is compiled and run (qchem_add_examples), and holds no project history.  The modules without a sample
# yet are listed in scripts/doc-samples.todo, which only shrinks (user 2026-12-26; doc/ModuleReviewPlan.md, step Docs).
add_test(NAME DocSampleAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-doc-samples ${PROJECT_SOURCE_DIR})
# No NEW doxygen warning: the known ones, listed in scripts/doxygen-warnings.todo, wait for their library's review.  Skipped where doxygen 1.15.0 is missing.
add_test(NAME DoxygenWarnings COMMAND ${PROJECT_SOURCE_DIR}/scripts/doxygen-warnings ${PROJECT_SOURCE_DIR})
set_tests_properties(DoxygenWarnings PROPERTIES SKIP_RETURN_CODE 77)
# The tier-1 abstract hubs are PROTECTED faces (V-INTERFACE-TIERS step 3): each one's exported declarations and re-exports against
# the checked-in snapshot; a change fails until the snapshot is regenerated (--update) in a commit citing the design ruling.
add_test(NAME HubInterfaceAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-hub-interfaces ${PROJECT_SOURCE_DIR}/src
                                        ${PROJECT_SOURCE_DIR}/scripts/hub-interfaces.snapshot)
# Every basis-file entry and GTH potential against the checked-in, source-verified reference (scripts/basis-census): the 2024-09-26
# upload carried corrupt DZVP/DZVP2 entries that ran for two years (dzvp2 S, dzvp F and Ru, orb F).  --update re-verifies each entry
# against its source (the BSE copy in pyscf-env, CP2K's data) and refuses one that disagrees.
add_test(NAME BasisDataCensus COMMAND ${PROJECT_SOURCE_DIR}/scripts/basis-census ${PROJECT_SOURCE_DIR}/BasisSetData
                                      ${PROJECT_SOURCE_DIR}/src/Pseudopotential/Data/gth_potentials.json ${PROJECT_SOURCE_DIR}/scripts/basis-census.reference)
# Every environment variable the library reads must be on the settings reference page (src/Common/Settings.dox) -- D-ENV.
add_test(NAME SettingsDocAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-settings-doc ${PROJECT_SOURCE_DIR}/src)
add_test(NAME PPChoiceAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-pp-choice ${PROJECT_SOURCE_DIR}/src)
# D-ENV 6e: no environment variable outside the resource/diagnostics allowlist may be read anywhere (the deck is the only way to set a number)
add_test(NAME GetenvAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-getenv ${PROJECT_SOURCE_DIR})
# D-BLAZE-PERCENT: Cross / cross is the only cross-product spelling; no operator% on our types, no re-export of blaze::operator%
add_test(NAME CrossProductAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-cross-product ${PROJECT_SOURCE_DIR})
# The BasisSet G-tag rule as a test (doc/Records/BasisSetTaxonomyPlan.md §1.6 rule 2, step 3): no qchem.BasisSet.Gaussian.Point.*
# module imports a lattice; no qchem.BasisSet.Radial.* module imports a lattice or the molecular point-group symmetry.
add_test(NAME BasisSetGTagAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-basisset-gtags ${PROJECT_SOURCE_DIR}/src/BasisSet)
# The CP2K oracle runs on OUR model: every BASIS_SET entry vendored under IntegrationTests/CP2K/ equals the BasisSetData/*.bsd it is named
# after (lane S 2026-12-09: a stale Na SR transcription made every CP2K NaF SR run since 2026-07-31 another model, a 467 uHa "PP offset").
add_test(NAME CP2KBasisAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-cp2k-bases ${PROJECT_SOURCE_DIR})
# V-NO-SHELL (user 2026-12-07): no identifier may contain "shell" (any case) -- name the concept (NLManifold, LMultiplet, Contraction,
# ExponentSet, ...).  No exemptions; comments and string literals are prose and are not scanned.
add_test(NAME NoShellAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-no-shell ${PROJECT_SOURCE_DIR})
# V-PAIRPROJECTOR-D-BORROW, the seal (user ruling 2026-12-17, "(c) seal now, invert later"): a density's D lent to the k-fold (FoldBlockD) is
# read only through FoldBorrower::LentD, by the borrowers ruled; a new one fails here (ask the density instead: a hub change, bring the diff).
add_test(NAME FoldBorrowerAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-fold-borrowers ${PROJECT_SOURCE_DIR})
# Two production files take a structure's symmetry operations as a list (user ruling 2026-12-31, "Small audited module"); every other one asks StructureSymmetry.
add_test(NAME OperationsOfAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-operations-of ${PROJECT_SOURCE_DIR})
# D-FAST-TIER: every name in cmake/SlowTests.txt is a test this tree has, in the short tier, once; every twin named there is in the fast tier.
# Exit 77 = not judged: a test executable is not built, so its names cannot be checked (a partial build).
add_test(NAME SlowTestsAudit COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-slow-tests ${PROJECT_SOURCE_DIR}/cmake/SlowTests.txt ${PROJECT_BINARY_DIR} ${CMAKE_CTEST_COMMAND})
set_tests_properties(SlowTestsAudit PROPERTIES SKIP_RETURN_CODE 77)
include(CTest)
include(GoogleTest)
# qchem_discover_tests(<exe>): gtest_discover_tests with the two guards every test exe in this tree needs
# (2026-09-21, after ctest silently skipped 48 Γ-named SCF tests for five days):
#   1. DISCOVERY_EXTRA_ARGS --gtest_output=  -- TEXT-listing discovery.  CMake >= 3.30 lists through
#      --gtest_output=json and googletest escapes every non-ASCII BYTE of a name as \u00XX, so a non-ASCII
#      name comes back double-encoded and its filter matches nothing.  The trailing empty flag suppresses the
#      JSON file and the module parses the plain listing, bytes intact.
#   2. FAIL_REGULAR_EXPRESSION "no tests were run" -- googletest exits 0 when a filter matches NOTHING (it
#      only WARNS: "filter ... did not match any test; no tests were run"), which defeats the point of a test
#      runner; ctest turns that line into a FAILURE, so the next encoding or renaming accident is red, not green.
# The real fix -- a runner that cannot pass an empty selection -- is doc/ModuleToolchainPlan.md's gtest item.
#   3. THE `_Long` TIER (D-LONG, ruled 2026-10-02): a test whose name ENDS in `_Long` is over the 60 s CPU budget.
#      It is discovered by a second pass and labelled `long`, so the regression sweep is `ctest -j8 -LE long` and
#      the long gates run as `ctest -j8 -L long`.  (A plain `ctest` still runs both tiers; ctest has no
#      per-test default-off.)  The two filters are disjoint, so the ctest count is the same as one pass.
#   4. THE CONVERGENCE PANEL (doc/SCFRobustnessPlan.md §4, ruled 2026-10-29): a name ending `_Panel` is a fast panel case (label
#      `panel`, still in the regular sweep); `_Panel_Long` is the full tier (labels `long;panel`, so `-LE long` skips it).
#      `ctest -L panel` runs the panel -- ON DEMAND, under the heavy lock, and not in the routine long tier (user ruling
#      2026-10-30): the routine long tier is `ctest -j3 -L long -LE "panel|periodic"` (item 5), and a landing adds `-L panel` only when it
#      touches the SCF path (SCFAccelerator / SCFIterator / mixers / Calculation's SCF).  The `_Panel_Long` passes carry TIMEOUT
#      14400 (4 h): serial `GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_Converges_Panel_Long` outran 7200 s (4268 s at 4 threads).  The
#      plain `_Long` pass carries TIMEOUT 3600: its slowest case, `GPW_MnO.Γ_Becke_U_LMult_Shub_Pol_Smear_CP2K_Long`, took 1294-1347 s serial,
#      too close to ctest's 1500 s default -- an explicit margin until the cheap twins replace these (OpenWork §3 "Every `_Long`
#      test re-proves its claim at the cheapest resolution").
#   5. THE PERIODIC TIER (OpenWork §3 "Every `_Long` test re-proves its claim at the cheapest resolution", controller ruling
#      2026-10-30): a COLD `_Long` gate whose claim a cheap twin now carries -- an energy anchor resumed from a vendored state
#      (decks/states/), an identity at a smaller q-mesh -- is listed in QCHEM_PERIODIC below beside its twin.  It keeps the
#      claim honest end to end and is the only thing that REFRESHES a vendored state (by an explicit cp, never as a sweep side
#      effect), so it is labelled `long;periodic` and runs with the panel: `ctest -L "panel|periodic"`.  The routine long tier
#      is `ctest -j3 -L long -LE "panel|periodic"`.
#      Its TIMEOUT is 14400 (the panel's 4 h): the cold NaF relaxation takes 8659 s alone on 4 threads, rutile 3320 s (lane B 2026-11-21).
#   6. THE NIGHTLY TIER: KNOWN RED (user rulings 2026-11-08 and 2026-11-29: "Yes, specific asserts and move to nightly").  A case that FAILS
#      today for a reason an open OpenWork §3 row names, and whose gate must NOT be loosened -- a panel case or any other -- is listed in
#      QCHEM_NIGHTLY with its row.  EACH ONE ASSERTS ITS OWN KNOWN FAILURE: its gate is evaluated as stated, the test expects it to FAIL,
#      and then asserts the failure is the known one, by the known amounts (which cap the SCF stops at and its residuals there, through a
#      qchem::ExpectedCapHits scope; a moment; an energy offset inside a stated band).  So it is an ORDINARY test: it passes only on that
#      exact failure, and a fix, a different failure, a throw or an assert is red.  (The old red tiers passed on ANY "[  FAILED  ] 1 test",
#      so a new failure inside one read green: the defect the 2026-11-29 ruling closes.)  When one goes red because it is FIXED, its
#      message says so: take it off this list, restore the plain gate, and close the row.
#      Labels `long;nightly;knownRed`, TIMEOUT 14400: OUT of the landing sweep (`-LE long`) and of the panel (`-L "panel|periodic"`);
#      `scripts/nightly` runs them with the long tier (`-L long -LE "panel|periodic"`), and `ctest -L nightly` lists them.
#      A case ALSO on QCHEM_PERIODIC (a cold gate whose claim is known red) runs in BOTH those tiers and in no other: it adds the label
#      `periodicAndNightly`, which the periodic tier's `-L "panel|periodic"` and every long tier's `-LE "panel|periodic"` match as a
#      substring, so a landing or box long tier skips it, while `scripts/nightly` excludes only the EXACT labels (`-LE "^(panel|periodic)$"`)
#      and keeps it (controller 2026-12-08, user "yes move the TiO2 row ahead": the cold rutile relaxation, ~2800 s serial, alone set
#      every long tier's wall; OpenWork §4).
#      CHEAP KNOWN REDS RUN SHORT (user ruling 2026-12-03: "So I think they should move into the short tier." / "yes send it"; after the
#      2026-12-02 tier escape, when two nightly-only bands went stale unseen while the nightly was down, OpenWork G7): a known red that
#      runs in under ~60 s is listed in QCHEM_KNOWNRED_SHORT instead, labelled `knownRed` ONLY, so the landing sweep (`-LE long`) runs it
#      and `ctest -L knownRed` still lists every known red.  It asserts its known failure exactly as a nightly one does.
#   7. THE FAST TIER (user ruling 2026-12-27, "Yes to all three"; doc/Records/FastTierMeasurement.md): `ctest -LE "slow|long"`, under 5 minutes at -j4,
#      is what an ordinary landing runs.  cmake/SlowTests.txt names the short-tier tests that are OUT of it; they carry the label `slow` beside any
#      other (`slow`, `panel;slow`, `knownRed;slow`) and stay in the short tier (`-LE long`), which runs nightly and before a change to the SCF,
#      grids or defaults (scripts/needs-full-tier).  Everything not listed is fast, so a forgotten entry costs seconds, never coverage.
set(QCHEM_KNOWNRED_SHORT
    "GPW_Na2Box.Γ_Pol_Null_Linear_SpinSeed_Converges_Panel"                  # OpenWork §3 "Na₂ polarized singlet won't converge from AFM seed" (~25 s)
    "GPW_MnOBox.Γ_M6_GDM_Converges_Panel"                                    # OpenWork §3 "GDM crawls at a near-degenerate frontier" (~31 s; was _Panel_Long)
    "ResponsePolarizability.GPW_Si_Γ_Pol_OneSpinAlpha_KeepsZeroMoment_Panel" # OpenWork §3 "Polarized Γ Si JUMPS" (panel #10; ~4 s)
)
set(QCHEM_NIGHTLY
    "GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_Pulay_Converges_Panel_Long"          # OpenWork §3 "Kerker+Pulay overshoots β-MnO₂'s U = 1 eV basin"
    "GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_ConvergesAtU2eV_Panel_Long"          # same row: control U = 2 eV limit-cycles under plain Kerker
    "GPW_TiO2.k222_CP2KsCellIsStationary_Long"                               # OpenWork §3 "TiO2 k222 energy vs CP2K is MESH-limited on the stated (40,29) Becke mesh": E -142 uHa, stationarity passes
    "GPW_TiO2.k222_RelaxesToCP2KsCell_Long"                                  # the same row (controller ruling 2026-11-28): u +2.6e-4 and E -163 uHa off CP2K on the stated mesh, routing converged
)
set(QCHEM_PERIODIC
    "GPW_MnO.Γ_Becke_U_LMult_Shub_Pol_Smear_CP2K_Long"                                   # twin: GPW_MnO.Γ_Becke_U_LMult_Shub_Pol_Smear_Saved_CP2K_Long (vendored states)
    "GPW_MnO.k222_Becke_Shub_Pol_Smear_CP2K_Long"                                  # cold k-mesh oracle (~2 h serial); twin: GPW_Mn2Box.k211_Becke_Pol_Smear_SAD_EqualsItsSupercellAtGamma_Long (the k-phase identity)
    "ResponseLittleGroup.GPW_Si_k222_q222_Becke_ReducedEqualsFull_Long"     # twin: ResponseLittleGroup.GPW_Si_k222_q211_Becke_ReducedEqualsFull
    "ResponseLittleGroup.GPW_Si_k222_q211_ReducedEqualsFull_Long"           # (uniform raster) same twin: the cost is per q per solve
    "GPW_TiO2.k222_RelaxesToCP2KsCell_Long"                                 # cold rutile relaxation (55 min, 4 threads); twin: GPW_TiO2.k222_CP2KsCellIsStationary_Long (one point)
    "GPW_NaF.k222_RelaxesToCP2KsCell_Long"                                  # cold NaF relaxation (2.4 h, 4 threads); twin: GPW_NaF.k222_CP2KsCellIsStationary_Long (one point)
    "GPW_NaF.k222_CP2KsCellIsStationary_Long"                               # NOT a cheap twin: ONE point is 2328 s alone (OpenWork §4, the Becke force), past 3600 s beside two others
    "GPW_Si.k333_RelaxesToCP2KsCell_Long"                                   # cold Si relaxation on the DEFAULT accuracy (33 min, the pilot); twin: GPW_Si.k333_CP2KsCellIsStationary_Long
    "GPW_MnO.k222_Uni_Shub_Pol_Smear_Kerker_Pulay_Anchor_Long"             # cold owner of decks/states/MnO_AFM2_k222_Uni_SR.h5 (~3.5 min); twin: GPW_MnO.k222_Uni_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor (short)
    "GPW_MnO.Γ_Shub_Pol_Smear_eqSAD_Long"                                 # cold owner of decks/states/MnO_AFM2_G_Shub_IonicSAD.h5 (~6 min); twin: GPW_MnO.Γ_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor (short; land119 tier escape)
    "GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_Pulay_Anchor_Long"                 # cold owner of decks/states/MnO2_beta_A1AFM_r015_U0.h5 (controller 2026-12-11); twins: ..._Saved_eqExactResume_Panel_Long, ..._Saved_FixedDHoldsItsAnchor_Long
    "GPW_MnO2.Γ_U_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor_Long"          # fixed-D probe of a panel state (~6 min): with the panel, the tier of grid / routing / screen landings (controller 2026-11-29)
    "GPW_NiO.k222_Pol_Smear_Saved_FixedDHoldsItsAnchor_Long"               # same, NiO k222 (~15 min: the Becke Phi tables, OpenWork §4); short twin: GPW_MnO.k222_Uni_..._FixedDHoldsItsAnchor
    "GPW_AlN.k222_CP2KsCellIsStationary_Long"                               # NOT a cheap twin: ONE point on stated grids is 3205 s on 4 threads (lane B 2026-11-22), 89% of the long TIMEOUT; no cold k222 gate (OpenWork §3 AlN row)
    "GPW_SiBox.Γ_Uni_M3_SavesAnIntegerFill_Long"                              # cold owner of decks/states/SiBox16_triplet_integer_bounded20.h5 (~6 s; refresh SERIALLY); twin: GPW_SiBox.Γ_Uni_Pol_RestoredStageThatLeavesGDMsManifoldGoesCold (short)
)
set(_qchemPeriodicOnly ${QCHEM_PERIODIC})
list(REMOVE_ITEM _qchemPeriodicOnly ${QCHEM_NIGHTLY})
list(JOIN _qchemPeriodicOnly ":" _qchemPeriodic)
list(JOIN QCHEM_NIGHTLY ":" _qchemNightly)
# item 6: the known reds that are also periodic cold gates, and the rest
set(_qchemNightlyPeriodicList "")
foreach(_t IN LISTS QCHEM_NIGHTLY)
    if (_t IN_LIST QCHEM_PERIODIC)
        list(APPEND _qchemNightlyPeriodicList ${_t})
    endif()
endforeach()
set(_qchemNightlyOnlyList ${QCHEM_NIGHTLY})
if (_qchemNightlyPeriodicList)
    list(REMOVE_ITEM _qchemNightlyOnlyList ${_qchemNightlyPeriodicList})
endif()
list(JOIN _qchemNightlyPeriodicList ":" _qchemNightlyPeriodic)
list(JOIN _qchemNightlyOnlyList ":" _qchemNightlyOnly)
list(JOIN QCHEM_KNOWNRED_SHORT ":" _qchemKnownRedShort)
# item 7: the slow list, split by the label each name already carries (one discovery pass per set of labels)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${PROJECT_SOURCE_DIR}/cmake/SlowTests.txt)
file(STRINGS ${PROJECT_SOURCE_DIR}/cmake/SlowTests.txt _qchemSlowLines REGEX "^[^#]" ENCODING UTF-8)   # UTF-8: a Γ would otherwise split the line
set(_qchemSlowPlainList "")
set(_qchemSlowPanelList "")
set(_qchemSlowKnownRedList "")
foreach(_line IN LISTS _qchemSlowLines)
    string(REGEX REPLACE " *\\|.*$" "" _t "${_line}")
    if (_t IN_LIST QCHEM_KNOWNRED_SHORT)
        list(APPEND _qchemSlowKnownRedList ${_t})
    elseif (_t MATCHES "_Panel$")
        list(APPEND _qchemSlowPanelList ${_t})
    else()
        list(APPEND _qchemSlowPlainList ${_t})
    endif()
endforeach()
set(_qchemFastKnownRedList ${QCHEM_KNOWNRED_SHORT})
if (_qchemSlowKnownRedList)
    list(REMOVE_ITEM _qchemFastKnownRedList ${_qchemSlowKnownRedList})
endif()
list(JOIN _qchemSlowPlainList ":" _qchemSlowPlain)
list(JOIN _qchemSlowPanelList ":" _qchemSlowPanel)
list(JOIN _qchemSlowKnownRedList ":" _qchemSlowKnownRed)
list(JOIN _qchemFastKnownRedList ":" _qchemFastKnownRed)
# SLOW LONG gates: in the plain long tier but with TIMEOUT 7200, not 3600.  The two LiBox CP2K gates take ~3060-3130 s ALONE
# (land124 / land131 re-runs) and timed out at 3600 s under a full long sweep's load three times (OpenWork 3J, controller 2026-12-20).
# Since 2026-12-27 (no competitor gather for a one-atom cell) they take ~765-870 s; their claim's short twins are GPW_LiBox.*_Saved_FixedDMatchesCP2K.
set(QCHEM_SLOW_LONG
    "GPW_LiBox.Γ_M2_CP2K_Long"
    "GPW_LiBox.Γ_PADE_M2_CP2K_Long"
)
list(JOIN QCHEM_SLOW_LONG ":" _qchemSlowLong)
# RUN CONTROL AT A ctest TIMEOUT (ITMain only; user 2026-11-25: "for ctest runs it would be useful to be able to control ITMain ... we don't
# need it for the UT* tests").  By default ctest KILLS a timed-out case (SIGKILL: nothing can save); with these properties it sends SIGTERM,
# waits the grace, then kills.  ITMain's main maps SIGTERM to save-and-stop at the next SCF iteration's end (qchem.RunControlOS):
# the case still FAILS as a Timeout, but its state is saved and the failure names where.  THE GRACE must cover one iteration plus the
# save, but ctest REFUSES a grace of 60 s or more (measured, ctest 4.2.3: "TIMEOUT_SIGNAL_GRACE_PERIOD "300" is not less than the maximum
# of "60" seconds" -- and the case is then Not Run), so 59 s, ctest's ceiling.  The slowest per-iteration walls in the banked logs are up
# to ~193 s (an upper bound, setup included: test time / SCF iterations; GPW_MnO.Γ_Becke_U_LMult_Shub_Pol_Smear_Saved_CP2K_Long, MnO eqSAD 177 s in
# main-5cbd0f67_long.log), so on THOSE gates the kill can land before the iteration ends and nothing is saved: the case fails as a plain
# Timeout, exactly as before.  The fix for them is a watchdog that signals at (TIMEOUT - one iteration) -- an OpenWork row, not this one.
set(QCHEM_ITMAIN_TIMEOUT_GRACE 59)
function(qchem_discover_tests target)
    set(_sig "")
    if (target STREQUAL "ITMain")
        set(_sig TIMEOUT_SIGNAL_NAME SIGTERM TIMEOUT_SIGNAL_GRACE_PERIOD ${QCHEM_ITMAIN_TIMEOUT_GRACE})
    endif()
    gtest_discover_tests(${target}
        TEST_FILTER -*_Long:*_Panel:${_qchemNightly}:${_qchemKnownRedShort}:${_qchemSlowPlain}   # a short known red is discovered once, labelled knownRed
        DISCOVERY_EXTRA_ARGS --gtest_output=
        PROPERTIES FAIL_REGULAR_EXPRESSION "no tests were run" ${_sig})
    gtest_discover_tests(${target}
        TEST_FILTER *_Long-*_Panel_Long:${_qchemPeriodic}:${_qchemNightly}:${_qchemSlowLong}
        DISCOVERY_EXTRA_ARGS --gtest_output=
        PROPERTIES FAIL_REGULAR_EXPRESSION "no tests were run" LABELS long TIMEOUT 3600 ${_sig})
    gtest_discover_tests(${target}   # the slow long gates (QCHEM_SLOW_LONG): same tier, twice the TIMEOUT
        TEST_FILTER ${_qchemSlowLong}
        DISCOVERY_EXTRA_ARGS --gtest_output=
        PROPERTIES FAIL_REGULAR_EXPRESSION "no tests were run" LABELS long TIMEOUT 7200 ${_sig})
    gtest_discover_tests(${target}
        TEST_FILTER ${_qchemPeriodic}
        DISCOVERY_EXTRA_ARGS --gtest_output=
        PROPERTIES FAIL_REGULAR_EXPRESSION "no tests were run" LABELS "long\;periodic" TIMEOUT 14400 ${_sig})
    gtest_discover_tests(${target}
        TEST_FILTER *_Panel-${_qchemNightly}:${_qchemKnownRedShort}:${_qchemSlowPanel}
        DISCOVERY_EXTRA_ARGS --gtest_output=
        PROPERTIES FAIL_REGULAR_EXPRESSION "no tests were run" LABELS panel ${_sig})
    gtest_discover_tests(${target}
        TEST_FILTER *_Panel_Long-${_qchemNightly}
        DISCOVERY_EXTRA_ARGS --gtest_output=
        PROPERTIES FAIL_REGULAR_EXPRESSION "no tests were run" LABELS "long\;panel" TIMEOUT 14400 ${_sig})
    if (_qchemFastKnownRed)   # an empty TEST_FILTER would discover every test
        gtest_discover_tests(${target}   # item 6, the cheap known reds: in the short tier, each asserting its own known failure
            TEST_FILTER ${_qchemFastKnownRed}
            DISCOVERY_EXTRA_ARGS --gtest_output=
            PROPERTIES FAIL_REGULAR_EXPRESSION "no tests were run" LABELS knownRed ${_sig})
    endif()
    # item 7, the slow list: the short tier's tests that the fast tier leaves out
    foreach(_set "Plain|slow" "Panel|panel\\;slow" "KnownRed|knownRed\\;slow")
        string(REGEX REPLACE "\\|.*$" "" _which "${_set}")
        string(REGEX REPLACE "^.*\\|" "" _labels "${_set}")
        if (_qchemSlow${_which})
            gtest_discover_tests(${target}
                TEST_FILTER ${_qchemSlow${_which}}
                DISCOVERY_EXTRA_ARGS --gtest_output=
                PROPERTIES FAIL_REGULAR_EXPRESSION "no tests were run" LABELS "${_labels}" ${_sig})
        endif()
    endforeach()
    if (_qchemNightlyOnly)   # an empty TEST_FILTER would discover every test
        gtest_discover_tests(${target}   # item 6, the nightly tier: ordinary tests, each asserting its own known failure
            TEST_FILTER ${_qchemNightlyOnly}
            DISCOVERY_EXTRA_ARGS --gtest_output=
            PROPERTIES FAIL_REGULAR_EXPRESSION "no tests were run" LABELS "long\;nightly\;knownRed" TIMEOUT 14400 ${_sig})
    endif()
    if (_qchemNightlyPeriodic)
        gtest_discover_tests(${target}   # item 6, a known red that is also a periodic cold gate: the periodic tier and the nightly only
            TEST_FILTER ${_qchemNightlyPeriodic}
            DISCOVERY_EXTRA_ARGS --gtest_output=
            PROPERTIES FAIL_REGULAR_EXPRESSION "no tests were run" LABELS "long\;nightly\;knownRed\;periodicAndNightly" TIMEOUT 14400 ${_sig})
    endif()
endfunction()
# THE DOCUMENTATION SAMPLES (doc/ModuleReviewPlan.md, step Docs; user 2026-12-26: "Adopt it").  src/<dir>/examples/<name>.C is a complete program, shown on
# its module's Doxygen page by \include, so the page always shows a file that compiled.  Each one checks its own result and returns non-zero when it is
# wrong: ctest runs it as Example.<library>.<name>, in the short tier.  allTests builds them all, through allExamples.
add_custom_target(allExamples COMMENT "Build all documentation samples")
function(qchem_add_examples library)
    foreach(name IN LISTS ARGN)
        set(exe EX_${library}_${name})
        add_executable(${exe} ${name}.C)
        set_property(TARGET ${exe} PROPERTY CXX_STANDARD 23)
        target_link_libraries(${exe} PRIVATE ${library})
        target_compile_options(${exe} PRIVATE $<$<CONFIG:Release>:-O1>)   # as the test executables' own TUs
        add_test(NAME Example.${library}.${name} COMMAND ${exe})
        add_dependencies(allExamples ${exe})
    endforeach()
endfunction()
# THE SOURCE DEPENDENCIES: one pin table (cmake/Dependencies.cmake, doc/SharedDependenciesPlan.md); the submodules were retired in step 3 (2026-12-01).
include(${PROJECT_SOURCE_DIR}/cmake/Dependencies.cmake)
link_directories(${PROJECT_BINARY_DIR}/lib)
list(APPEND CMAKE_MODULE_PATH ${QCHEM_BLAZE_DIR}/cmake )
include(Blaze_Import)

add_library(qchem)  
target_sources(qchem PRIVATE )
set_property(TARGET qchem PROPERTY CXX_STANDARD 23)
# set(CMAKE_CXX_STANDARD_REQUIRED YES)
# set(CMAKE_CXX_EXTENSIONS ON)

set(CXX_SCAN_FOR_MODULES on)

# RelChecked: a Release build (optimized -O2 codegen, i.e. the production object layout) but with
# asserts LIVE and blaze bounds checking on.  It catches layout-sensitive UB that -O0 Debug reshuffles
# away and that NDEBUG'd Release/ASan hide.  Configure with -DCMAKE_BUILD_TYPE=Release -DQCHEM_RELCHECKED=ON
# (Release, not a custom config name, because libxc's safeguard rejects unknown build types).
# See project_msym_layout_ub.
option(QCHEM_RELCHECKED "Release codegen with asserts live + blaze bounds checks (no NDEBUG)" OFF)

# ENZYME IS REQUIRED (user ruling 2026-11-09: "Yes I think we make it required. Seems like a small burden for a lot of
# functionality.").  Enzyme (an LLVM plugin) differentiates the IR of the TUs that ask for a derivative (the per-file
# registrations below; doc/GeometryOptimizationPlan.md, the AD spike; doc/Records/EnzymeSpike.md).  There is no build without it:
# configure STOPS with a reason when the plugin is missing, built against another LLVM, older than the pin, or does not differentiate.
#   QCHEM_ENZYME_PLUGIN   ClangEnzyme-<LLVM major>.so, built against THIS clang (found under ~/Code/Enzyme-<pin>/build/Enzyme or
#                         ~/Code/Enzyme-<pin>/build-llvm<LLVM major>/Enzyme by default: one Enzyme checkout, one build dir per LLVM)
#   QCHEM_ENZYME_INCLUDE  <Enzyme source>/enzyme/include (found under ~/Code/Enzyme-<pin> by default)
# The default checkout is NAMED FOR THE PIN (controller ruling 2026-11-13): a pin move builds Enzyme in a new ~/Code/Enzyme-<pin> beside the
# old one, so no tree ever compiles against a plugin swapped under it; a tree whose cache still names the old checkout fails the pin
# check below LOUDLY, and `-UQCHEM_ENZYME_PLUGIN -UQCHEM_ENZYME_INCLUDE` on its reconfigure finds the new one.
# PIN: Enzyme cdd0d1c2 (v0.0.309-23, 2026-11-12; moved from 871de19f on 2026-11-13).  It holds the fixes of both upstream defects
# the user filed: EnzymeAD/Enzyme#3747 (a silently wrong reverse-mode gradient: a callee filling a loop-local array through an inner
# loop with a data-dependent trip count; fixed by cdd0d1c2 itself, #3810) and #3748 (a segfault under 256-bit vectors; fixed by
# d0cc6f5f, #3754).  Both filed repros are exact on it at -O1..-O3, with and without -march=native (doc/Records/EnzymeSpike.md §6).
# Configure checks the include tree's git checkout holds the pin.  Every Enzyme derivative keeps its finite-difference gate all the same.
# The 1a87ccc-era per-file workaround flags (-O2 -mprefer-vector-width=128) are gone with the defects (controller ruling 2026-11-13).
if(DEFINED CACHE{QCHEM_ENZYME})
    unset(QCHEM_ENZYME CACHE)
    message(STATUS "QCHEM_ENZYME is retired and ignored: Enzyme is required (user ruling 2026-11-09)")
endif()
set(QCHEM_ENZYME_PIN cdd0d1c2)
if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    message(FATAL_ERROR "Enzyme is required and is a clang plugin; this compiler is ${CMAKE_CXX_COMPILER_ID}")
endif()
string(REGEX MATCH "^[0-9]+" _qchemLLVMMajor "${CMAKE_CXX_COMPILER_VERSION}")
foreach(_v QCHEM_ENZYME_PLUGIN QCHEM_ENZYME_INCLUDE)   # an empty cached value (a tree configured before the ruling) searches again
    if(DEFINED CACHE{${_v}} AND "${${_v}}" STREQUAL "")
        unset(${_v} CACHE)
    endif()
endforeach()
find_file(QCHEM_ENZYME_PLUGIN ClangEnzyme-${_qchemLLVMMajor}.so
          HINTS "$ENV{HOME}/Code/Enzyme-${QCHEM_ENZYME_PIN}/build/Enzyme" "$ENV{HOME}/Code/Enzyme-${QCHEM_ENZYME_PIN}/build-llvm${_qchemLLVMMajor}/Enzyme"
          DOC "Enzyme's clang plugin, ClangEnzyme-<LLVM major>.so, built against this clang (required)")
find_path(QCHEM_ENZYME_INCLUDE enzyme/enzyme HINTS "$ENV{HOME}/Code/Enzyme-${QCHEM_ENZYME_PIN}/enzyme/include"
          DOC "Enzyme's C++ headers, <Enzyme source>/enzyme/include (required)")
set(_qchemEnzymeHow "Build Enzyme ${QCHEM_ENZYME_PIN} against this clang (LLVM ${_qchemLLVMMajor}) in $ENV{HOME}/Code/Enzyme-${QCHEM_ENZYME_PIN} "
    "(the build recipe: doc/Records/EnzymeSpike.md) and reconfigure with\n"
    "  -UQCHEM_ENZYME_PLUGIN -UQCHEM_ENZYME_INCLUDE   (the default finds it there), or name another checkout with\n"
    "  -DQCHEM_ENZYME_PLUGIN=<Enzyme>/build/Enzyme/ClangEnzyme-${_qchemLLVMMajor}.so -DQCHEM_ENZYME_INCLUDE=<Enzyme>/enzyme/include\n")
if(NOT EXISTS "${QCHEM_ENZYME_PLUGIN}" OR NOT EXISTS "${QCHEM_ENZYME_INCLUDE}/enzyme/enzyme")
    message(FATAL_ERROR "Enzyme is REQUIRED (user ruling 2026-11-09) and was not found:\n"
        "  QCHEM_ENZYME_PLUGIN  = '${QCHEM_ENZYME_PLUGIN}' (want ClangEnzyme-${_qchemLLVMMajor}.so)\n"
        "  QCHEM_ENZYME_INCLUDE = '${QCHEM_ENZYME_INCLUDE}' (want the directory holding enzyme/enzyme)\n" ${_qchemEnzymeHow})
endif()
# The pin: the include tree's checkout must hold QCHEM_ENZYME_PIN (Enzyme's own version number is not maintained in its CMake).
get_filename_component(_qchemEnzymeSrc "${QCHEM_ENZYME_INCLUDE}/../.." ABSOLUTE)
find_package(Git QUIET)
if(GIT_FOUND)
    execute_process(COMMAND "${GIT_EXECUTABLE}" -C "${_qchemEnzymeSrc}" merge-base --is-ancestor ${QCHEM_ENZYME_PIN} HEAD
                    RESULT_VARIABLE _qchemPinRC OUTPUT_QUIET ERROR_QUIET)
    execute_process(COMMAND "${GIT_EXECUTABLE}" -C "${_qchemEnzymeSrc}" describe --tags --always
                    OUTPUT_VARIABLE _qchemEnzymeRev OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(NOT _qchemPinRC EQUAL 0)
        message(FATAL_ERROR "Enzyme at ${_qchemEnzymeSrc} ('${_qchemEnzymeRev}') does not hold the pinned commit ${QCHEM_ENZYME_PIN} "
            "(older Enzymes silently give a wrong reverse-mode gradient, EnzymeAD/Enzyme#3747, or segfault under AVX2, #3748).\n" ${_qchemEnzymeHow})
    endif()
else()
    set(_qchemEnzymeRev "unverified: no git")
    message(WARNING "Cannot check the Enzyme pin ${QCHEM_ENZYME_PIN} (no git); the smoke test below still runs")
endif()
# The smoke test: the plugin must load into this clang and differentiate (a plugin built against another LLVM fails here, not mid-build).
# Its -O2 is the smoke program's own (Enzyme runs in the optimisation pipeline), not a flag of the tree's TUs.
# The smoke program RUNS, so it carries the tree's build RPATH (libc++, libomp): try_run does not apply CMAKE_BUILD_RPATH itself.
set(_qchemEnzymeRpath "")
foreach(_d IN LISTS CMAKE_BUILD_RPATH)
    list(APPEND _qchemEnzymeRpath "-Wl,-rpath,${_d}")
endforeach()
try_run(_qchemEnzymeRun _qchemEnzymeCompile
        SOURCES "${PROJECT_SOURCE_DIR}/cmake/EnzymeSmoke.cpp"
        COMPILE_DEFINITIONS "-fplugin=${QCHEM_ENZYME_PLUGIN}" -O2
        LINK_OPTIONS ${_qchemEnzymeRpath}
        CMAKE_FLAGS "-DINCLUDE_DIRECTORIES=${QCHEM_ENZYME_INCLUDE}"
        COMPILE_OUTPUT_VARIABLE _qchemEnzymeCompileOut RUN_OUTPUT_VARIABLE _qchemEnzymeRunOut)
if(NOT _qchemEnzymeCompile OR NOT _qchemEnzymeRun EQUAL 0)
    message(FATAL_ERROR "The Enzyme plugin ${QCHEM_ENZYME_PLUGIN} does not differentiate under this clang (LLVM ${_qchemLLVMMajor}): "
        "d(x^2)/dx at 3 gave '${_qchemEnzymeRunOut}' (want 6).\n${_qchemEnzymeCompileOut}\n" ${_qchemEnzymeHow})
endif()
message(STATUS "Enzyme: ${_qchemEnzymeRev} (pin ${QCHEM_ENZYME_PIN}), plugin ${QCHEM_ENZYME_PLUGIN}; smoke d(x^2)/dx = 6")
# qchem_enzyme_sources(<target> <source>...): the TUs that REGISTER derivatives of their own leaf functions (doc/GeometryOptimizationPlan.md,
# the AD verdict: each Imp TU differentiates its own leaves in place).  They compile with the plugin and its headers, at the TREE's codegen
# flags: the per-file -O2 -mprefer-vector-width=128 they carried until 2026-11-13 dodged EnzymeAD/Enzyme#3747 (a wrong adjoint at -O3) and
# #3748 (an AVX2 segfault), both fixed at the pin.  Per FILE, so no other TU of the target changes.
# OBJECT_DEPENDS on the plugin: ninja does not see a -fplugin= .so as an input, so without it a rebuilt plugin at the same path left these
# objects as the OLD plugin compiled them (controller ruling 2026-11-13).  A registered file asks for its derivatives through qchem.AutoDiff.Enzyme.
function(qchem_enzyme_sources target)
    set_source_files_properties(${ARGN} TARGET_DIRECTORY ${target} PROPERTIES
        COMPILE_OPTIONS "-fplugin=${QCHEM_ENZYME_PLUGIN}"
        INCLUDE_DIRECTORIES "${QCHEM_ENZYME_INCLUDE}"
        OBJECT_DEPENDS "${QCHEM_ENZYME_PLUGIN}")
endfunction()

# SPGLIB IS REQUIRED (user ruling 2026-12-11, "A: link spglib (Recommended)": the literature band path, Hinuma et al.'s HPKOT through a
# port of seekpath, rests on spglib's standardized cell and space-group number; doc/Records/SpglibBuild.md).  Built from source, like the
# oracles and Enzyme: ~/Code/spglib-<pin>/install, found by RPATH, never /usr/local or ldconfig (the box's /usr/lib libsymspg.so.2 is an
# oracle's, another version).  Configure FINDS it there by default; another build is named with
#   -DQCHEM_SPGLIB_ROOT=<prefix holding include/spglib.h and lib/libsymspg.so>
# and checks the PIN (the library's own version) and a SMOKE call (diamond Si is space group 227) before anything builds.
set(QCHEM_SPGLIB_PIN 2.8.0)
set(QCHEM_SPGLIB_ROOT "$ENV{HOME}/Code/spglib-${QCHEM_SPGLIB_PIN}/install" CACHE PATH "spglib's install prefix (include/spglib.h, lib/libsymspg.so)")
set(_qchemSpglibHow "Build spglib v${QCHEM_SPGLIB_PIN} from source (doc/Records/SpglibBuild.md):\n"
    "  mkdir ~/Code/spglib-${QCHEM_SPGLIB_PIN} && cd ~/Code/spglib-${QCHEM_SPGLIB_PIN}\n"
    "  curl -L -o v${QCHEM_SPGLIB_PIN}.tar.gz https://github.com/spglib/spglib/archive/refs/tags/v${QCHEM_SPGLIB_PIN}.tar.gz\n"
    "  mkdir src && tar xzf v${QCHEM_SPGLIB_PIN}.tar.gz -C src --strip-components=1\n"
    "  cmake -S src -B build -G Ninja -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER} -DCMAKE_BUILD_TYPE=Release -DSPGLIB_WITH_TESTS=OFF \\\n"
    "        -DSPGLIB_SHARED_LIBS=ON -DSPGLIB_INSTALL=ON -DCMAKE_INSTALL_PREFIX=$HOME/Code/spglib-${QCHEM_SPGLIB_PIN}/install\n"
    "  cmake --build build && cmake --install build\n"
    "then reconfigure (or name another prefix with -DQCHEM_SPGLIB_ROOT=...).\n")
if(NOT EXISTS "${QCHEM_SPGLIB_ROOT}/include/spglib.h" OR NOT EXISTS "${QCHEM_SPGLIB_ROOT}/lib/libsymspg.so")
    message(FATAL_ERROR "spglib is REQUIRED (user ruling 2026-12-11) and was not found under QCHEM_SPGLIB_ROOT = '${QCHEM_SPGLIB_ROOT}' "
        "(want include/spglib.h and lib/libsymspg.so).\n" ${_qchemSpglibHow})
endif()
set(_qchemSpglibRpath "-Wl,-rpath,${QCHEM_SPGLIB_ROOT}/lib")
foreach(_d IN LISTS CMAKE_BUILD_RPATH)
    list(APPEND _qchemSpglibRpath "-Wl,-rpath,${_d}")
endforeach()
try_run(_qchemSpglibRun _qchemSpglibCompile
        SOURCES "${PROJECT_SOURCE_DIR}/cmake/SpglibSmoke.cpp"
        CMAKE_FLAGS "-DINCLUDE_DIRECTORIES=${QCHEM_SPGLIB_ROOT}/include"
        LINK_LIBRARIES "${QCHEM_SPGLIB_ROOT}/lib/libsymspg.so"
        LINK_OPTIONS ${_qchemSpglibRpath}
        COMPILE_OUTPUT_VARIABLE _qchemSpglibCompileOut RUN_OUTPUT_VARIABLE _qchemSpglibRunOut)
string(STRIP "${_qchemSpglibRunOut}" _qchemSpglibRunOut)
if(NOT _qchemSpglibCompile OR NOT _qchemSpglibRun EQUAL 0)
    message(FATAL_ERROR "spglib under ${QCHEM_SPGLIB_ROOT} does not work: diamond Si gave '${_qchemSpglibRunOut}' (want '<version> 227').\n"
        "${_qchemSpglibCompileOut}\n" ${_qchemSpglibHow})
endif()
if(NOT _qchemSpglibRunOut MATCHES "^${QCHEM_SPGLIB_PIN} ")
    message(FATAL_ERROR "spglib under ${QCHEM_SPGLIB_ROOT} is '${_qchemSpglibRunOut}', not the pinned ${QCHEM_SPGLIB_PIN} (a new version can move a "
        "standardized cell, and with it every band path).\n" ${_qchemSpglibHow})
endif()
list(APPEND CMAKE_BUILD_RPATH "${QCHEM_SPGLIB_ROOT}/lib")
add_library(qchem_spglib SHARED IMPORTED GLOBAL)
set_target_properties(qchem_spglib PROPERTIES IMPORTED_LOCATION "${QCHEM_SPGLIB_ROOT}/lib/libsymspg.so"
                                              INTERFACE_INCLUDE_DIRECTORIES "${QCHEM_SPGLIB_ROOT}/include")
message(STATUS "spglib: ${_qchemSpglibRunOut} (pin ${QCHEM_SPGLIB_PIN}) under ${QCHEM_SPGLIB_ROOT}; smoke: diamond Si is 227")

# QCHEM_ARCH_EXPERIMENT: the -O3 / -march=native A/B (doc/OpenWork.md Step 3), OPT-IN and OFF by default.
# Release's -O2 is a DELIBERATE choice (below), not a flag-order accident, so the bar for changing it is a
# measurement -- and -march=native is not free: it licenses FMA CONTRACTION, so floating-point results
# MOVE (a*b+c fused rounds once, not twice).  Any bit-identical anchor must be re-checked, not assumed.
# It also pins the binary to this box's ISA.  Configure with -DQCHEM_ARCH_EXPERIMENT=ON to measure.
# ---- CODEGEN / ABI FLAGS: ONE PLACE, NO OPT-OUT (user, 2026-08-20) ------------------------------------
# These go into CMAKE_CXX_FLAGS_<CONFIG>, NOT a per-target option variable, for the reason the OpenMP flag
# above already records: "per-target option VARS are not applied uniformly enough".  That was not a style
# preference -- it is a CORRECTNESS requirement under C++20 modules, and the old per-target
# CXX_COMMON_COMPILE_OPTIONS had already drifted in three ways before anything forced the issue
# (measured 2026-08-20): qcMesh and Atom/Evaluators applied it NOWHERE and inherited a bare -O3 with no
# frame pointers (so the library owning BeckeCutoff, the hottest function in the code, was on a different
# -O from its peers by accident and was invisible in perf call graphs); qcRadial_BS kept a private -O2 copy
# missing -g.  Adding -march=native then FAILED TO BUILD outright -- "precompiled file qchem.Math.pcm was
# compiled with the target feature '+avx2' but the current translation unit is not" -- because a .pcm and
# every TU consuming it must agree on target features.  In CMAKE_CXX_FLAGS_<CONFIG> a target CANNOT opt
# out, and changing them rewrites every compile command, so the whole cosmos rebuilds.
#
# QCHEM_ARCH_EXPERIMENT picks the Release codegen.
#
# ★ NATIVE IS THE DEFAULT AS OF 2026-09-04.  The earlier reading (193.3 / 191.1 / 181.2 s single-shot,
# with an O3 repeat at 197.3) could not separate ~6% from ~3-4% whole-run noise, so it was left off.
# Re-measured on all three MnO rows with doc/Benchmark.md's OWN PRINTED COMMAND (VA span, annealed,
# serial) -- CPU seconds, O3 -> NATIVE:
#
#     ALL DEFAULTS      427.1 -> 386.1 s   -9.6%
#     QCHEM_BECKE_XC=0  169.9 -> 155.7 s   -8.4%
#     CP2K_COMPAT probe 357.9 -> 338.9 s   -5.3%
#
# and E_tot is BIT-IDENTICAL on every row (-61.40297551 / -61.40358773, both matching the 08-28 bank).
# -O3 vs -O2 remains INSIDE the noise and is still not a measured win.
#
# ⚠ AN EARLIER 09-04 READING OF "-5.2%" WAS TAKEN ON THE WRONG CONFIGURATION (default basis, single SCF
# stage -- see doc/Benchmark.md's retraction).  Same direction, wrong system; these numbers replace it.
#
# ⚠ ON THE TWO OBJECTIONS THAT KEPT IT OFF:
#   * "results move" (-march licenses FMA CONTRACTION: a*b+c rounds ONCE, not twice).  Real, but Etot came
#     out BIT-IDENTICAL across all six runs above (-61.41280709).  What it did move: three ROUNDOFF FLOORS
#     in the BSpline/DBCache tests -- checks on quantities that are mathematically EXACTLY zero, whose
#     thresholds had been fitted 1.05-1.5x above one build's rounding.  Those are widened to a few ulps
#     with the reason recorded at each site.  No physics anchor was re-pinned, and none needed to be.
#   * "the Phi bucket is ~15% worse" -- DEAD.  ALL DEFAULTS *is* the Becke/Phi route, and it is the row
#     NATIVE wins by the MOST (-9.6%).  Whatever that 2026-08-20 regression was, the profile has been
#     rewritten twice since and it no longer shows at the run level.
#
# ⚠ SCOPE: only C++ gets it (CMAKE_CXX_FLAGS_<CONFIG>).  Verified on the configured tree: 527 C++ TUs carry
# `-O3 -march=native`, while 374 .c and 1 .f TU keep plain -O3 (their languages are untouched by design)
# and googletest's 2 .cc files opt out in their own subproject -- harmless, since none of them import a
# .pcm and so none can hit the "compiled with target feature '+avx2'" mismatch this file warns about.
# (Binary PORTABILITY is not a concern here -- R&D project, no binary consumers.)
# ⚠ AN EXISTING BUILD TREE KEEPS ITS OLD VALUE.  `set(... CACHE ...)` only supplies a default when the
# entry does not exist yet, so a tree configured before 2026-09-04 stays on whatever it cached (O3) and
# this default changes NOTHING for it.  To move one over:
#     cmake -DQCHEM_ARCH_EXPERIMENT=NATIVE build/Release      # or delete the entry / the tree
# Check what a tree ACTUALLY compiles with -- never what you think it should:
#     grep -m1 QCHEM_ARCH_EXPERIMENT: build/Release/CMakeCache.txt
# and confirm the flags reach every TU with exactly ONE -O (the 2026-08-20 drift this file records):
#     python3 -c "import json,re,collections;db=json.load(open('build/Release/compile_commands.json'));\
#     print(collections.Counter(tuple(re.findall(r'(?<= )-O\w*',e.get('command') or ' '.join(e['arguments']))) for e in db))"
# A clean tree prints {('-O3',): N} -- one -O per TU, no duplicates.
set(QCHEM_ARCH_EXPERIMENT "NATIVE" CACHE STRING "Release codegen: NATIVE (default; -O3 -march=native, licenses FMA contraction) | O3 | O2")
set_property(CACHE QCHEM_ARCH_EXPERIMENT PROPERTY STRINGS O3 O2 NATIVE)
if(QCHEM_ARCH_EXPERIMENT STREQUAL "O2")
    set(QCHEM_RELEASE_CODEGEN "-O2")
elseif(QCHEM_ARCH_EXPERIMENT STREQUAL "NATIVE")
    set(QCHEM_RELEASE_CODEGEN "-O3 -march=native")
else()
    set(QCHEM_RELEASE_CODEGEN "-O3")
endif()
# -g + frame pointers keep Release PROFILABLE (perf/callgrind) at negligible cost -- that is what made the
# Step 3 cost attribution possible at all.  Dropped -pg (gprof): inaccurate on optimized code.
# -DNDEBUG here too (it also reaches the submodules' C++), but NOT under QCHEM_RELCHECKED: an unconditional one silently
# killed every assert in the "asserts live" tree (found 2026-10-31 setting up the daily RelChecked sweep).
# RelChecked also HARDENS (user ruling 2026-11-26: "I think it makes sense to turn on _LIBCPP_HARDENING_MODE_EXTENSIVE and
# -fsanitize=array-bounds for the 2:30am debug runs"):
#  - libc++'s EXTENSIVE hardening checks std::array / std::vector / std::span / string_view element access (operator[], front, back);
#  - -fsanitize=array-bounds checks a fixed-size C array INDEXED BY A RUNTIME VALUE, including one INSIDE a class: an overrun that stays
#    inside the object, which ASan cannot see (the 2026-11-03 Hermite3 LMAX overrun, which corrupted Li q3's local PP by 9-30 mHa);
#  - -fsanitize-trap=array-bounds makes a failed check a TRAP (SIGILL at the faulting line, readable in a core or gdb): no runtime library.
# Both are in the GLOBAL flags, like the codegen flags above: a macro and a sanitizer are part of a BMI's configuration, so every TU of a
# tree must agree.  Release stays unhardened (its numbers and timings are the anchors).
set(QCHEM_RELCHECKED_HARDENING "-D_LIBCPP_HARDENING_MODE=_LIBCPP_HARDENING_MODE_EXTENSIVE -fsanitize=array-bounds -fsanitize-trap=array-bounds")
if(QCHEM_RELCHECKED)
    set(CMAKE_CXX_FLAGS_RELEASE "${QCHEM_RELEASE_CODEGEN} -g -fno-omit-frame-pointer ${QCHEM_RELCHECKED_HARDENING}")
else()
    set(CMAKE_CXX_FLAGS_RELEASE "${QCHEM_RELEASE_CODEGEN} -g -fno-omit-frame-pointer -DNDEBUG")
endif()
set(CMAKE_CXX_FLAGS_DEBUG   "-g -O0")
# THE NaN TRAP IS ALWAYS ON, in every tree and every executable (user 2026-12-30: "we desire 0 nans anywhere, they are like poison";
# recipe doc/Records/FPTrap.md).  There is no option: QCHEM_FPTRAP (2026-12-20, ON in RelChecked only) is retired.  FPTrapArm.C is linked
# into every executable at the end of this file.  It changes NO codegen: the tree keeps clang's default -ffp-exception-behavior=ignore.
# maytrap (which stops the optimizer computing a lane it then discards) was tried first and REFUSED by Enzyme: it turns every FP op into a
# constrained intrinsic, which Enzyme at the pin cannot differentiate, and an Enzyme TU inherits it from every BMI it imports (qchem.Types'
# Vector3D in BeckePartition), so no per-file exemption works.  So a trap in code that guards the NaN (`x>0 ? sqrt(x) : 0`, vectorized
# with both arms computed) is a CODEGEN false positive, recognised by reading the guard at the site (doc/Records/FPTrap.md).
unset(QCHEM_FPTRAP CACHE)   # an old tree's cached choice, which nothing reads now

# A class that marks SOME overrides `override` and leaves others unmarked is an ERROR (user ruling 2026-11-19, lane H's
# warning cleanup).  clang raises -Winconsistent-missing-override only then, and in a module interface it is re-reported by
# every importing TU (956 of the 957 warnings in the b414d40a landing build, from 146 lines).  An override that exists on ONE
# template instantiation only lives in a conditional CRTP mixin (Composite_HFSystem, HamiltonianImp_RealBlock,
# PeriodicIrrepCD_RealEnergy), never as an unmarked member that overrides nothing on the other.  C++ only.
add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-Werror=inconsistent-missing-override>)

# THE WARNING SET (D-WARNINGS; user rulings 2026-12-03: "(a) the proposed set (recommended)" and, for -Woverloaded-virtual, "(i) silence
# it with a comment and fix the 6 outliers").  -Wall -Wextra on every qchem target (third-party headers arrive as system headers), and
# -Werror on our own sources since 2026-12-15 (below, at add_subdirectory(src)).  THIS is the one place a warning is turned off, by name,
# with its reason.  The four -Wno- are measured choices, not noise-hiding:
#   missing-designated-field-initializers / missing-field-initializers: they fight the house idiom `{.why="..."}` (designated init that
#     relies on member defaults) -- 113 of the ~180 sites the first count found;
#   unused-parameter: an override that ignores an argument is normal under the abstract faces;
#   overloaded-virtual: the real-block faces (HamRealBlockBase, the Step 3c-2 conditional mixins: tStatic_PC/VC_RealBlock_Of,
#     Static_HT_RealBlock_Of, the BlochFaces, DeltaPeriodicFaces, DeltaAxisFitFaces) overload by BLOCK SCALAR by design, attached to the
#     dcmplx instantiation only, and every call goes through the face, so a <dcmplx> override "hiding" the <double>-block overload is not a
#     lookup trap here; the non-pattern sites carry a `using`.
# -Wsign-compare earned the set on its first run: a B-spline loop bound wrapped to SIZE_MAX for l > 3 (an abort; BSplineTests).
add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:-Wall;-Wextra;-Wno-missing-designated-field-initializers;-Wno-missing-field-initializers;-Wno-unused-parameter;-Wno-overloaded-virtual>")

set(CXX_COMMON_COMPILE_DEFINITIONS
    $<$<CONFIG:Debug>:-DDEBUG>
)
if(QCHEM_RELCHECKED)
    # No -DNDEBUG (codebase asserts live) + blaze BLAZE_USER_ASSERT -> assert() (bounds checks live).
    list(APPEND CXX_COMMON_COMPILE_DEFINITIONS -DBLAZE_USER_ASSERTION=1)
else()
    list(APPEND CXX_COMMON_COMPILE_DEFINITIONS $<$<CONFIG:Release>:-DNDEBUG>)
endif()

# (OpenMP handling lives next to find_package(OpenMP) near the top: C++20 modules force it into
#  CMAKE_CXX_FLAGS / add_compile_definitions / link_libraries -- truly global, not per-target vars.)

target_compile_definitions(qchem PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
target_link_libraries(qchem qcState qcOptimize qcResponse qcWaveFunction qcDensityMixing qcSCFAccelerator qcOrbitals qcHamiltonian qcChargeDensity qcFitting qcFactory qcGaussian_BS qcRadial_BS qcLattice_BS qcPlaneWave_BS qcBasisSet qcLASolver qcMeshFactory qcStructure qcMesh qcSymmetry lapack blas)
# WARNINGS ARE ERRORS IN OUR OWN CODE (D-WARNINGS step 3; user 2026-12-15: "yes that is fine.  I suspect that if we simply disagree
# with a certain warning, we can just disable it.").  -Werror rides the directory property for exactly src/, IntegrationTests/ and
# CLIapps/ (a subdirectory copies its parent's options when it is added), then leaves it, so no third-party code gets it: the pinned
# libraries (googletest, libxc, libcint) are added before this point, the header-only ones arrive as system headers, and pybind/
# (nanobind's own sources) after it.  A warning we DISAGREE with is turned off BY NAME in THE WARNING SET above, with its reason
# there -- never a pragma in the source.  -DQCHEM_WERROR=OFF is for a user on another compiler whose new warnings we have not seen.
option(QCHEM_WERROR "Treat warnings in qchem's own sources (src/, IntegrationTests/, CLIapps/) as errors" ON)
if(QCHEM_WERROR)
    add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-Werror>)
endif()
add_subdirectory(src)
add_subdirectory(./IntegrationTests)
add_subdirectory(./CLIapps)
if(QCHEM_WERROR)
    get_property(_qchemDirOpts DIRECTORY PROPERTY COMPILE_OPTIONS)
    list(REMOVE_ITEM _qchemDirOpts "$<$<COMPILE_LANGUAGE:CXX>:-Werror>")
    set_property(DIRECTORY PROPERTY COMPILE_OPTIONS "${_qchemDirOpts}")
endif()

# The CLI apps ride every sweep build: a stale rundeck/valgen against a rebuilt libqchem segfaulted (lane G) or silently dropped
# its report (lane H, 2026-11-11), because no sweep or nightly relinked them.  A new app in CLIapps/ joins this list.
add_custom_target(allApps
    COMMENT "Build all CLI apps"
)
add_dependencies(allApps scfrun valgen gpwprobe rundeck gth2upf)   # add_dependencies, not DEPENDS: the executable audit below reads it
# Benchmarks and profiling drivers: not tests, but they must COMPILE on every landing (lane B 2026-11-13: MnDBench had been broken since
# c926486ca, 2026-11-04, because nothing in allTests built it -- the _NOT_BUILT trap's silent-rot class).
add_custom_target(allBenches
    COMMENT "Build all benchmark / profiling drivers"
)
add_dependencies(allBenches MnDBench readonlybench)   # add_dependencies, not DEPENDS: the executable audit below reads it
# simple-dftd3 through its C API (cmake/Dftd3Smoke.cpp, the dependency check; the D3(BJ) term that will call it is lane A's, OpenWork §2):
# the C API equals the library's own CLI, and its gradient and virial are the finite differences of its energy (~11 s, the ATM sum).
# Optional (user ruling 2026-12-02): without simple-dftd3 it is not built at all, rather than built and failing.
if(QCHEM_DFTD3_FOUND)
    add_executable(Dftd3Smoke cmake/Dftd3Smoke.cpp)
    target_link_libraries(Dftd3Smoke PRIVATE dftd3)
    target_include_directories(Dftd3Smoke PRIVATE ${QCHEM_JSON_INCLUDE})
    add_test(NAME Dftd3Smoke.CApiMatchesItsCLIAndItsDerivatives COMMAND Dftd3Smoke ${QCHEM_DFTD3_CLI})
endif()
add_custom_target(allTests
    COMMENT "Build all unit test executables"
)
add_dependencies(allTests allApps allBenches allExamples ITMain UTAutoDiff UTCommon UTMath UTState UTOptimize UTCalculation UTHamiltonian UTChargeDensity UTDensityMixing UTPseudopotential UTMesh UTMeshFactory UTStructure UTSymmetry UTElConfig UTRadial_BS UTGaussian_BS UTLattice_BS UTLASolver UTSCFAccelerator UTSCFIterator UTResponse UTWaveFunction)   # add_dependencies, not DEPENDS: the executable audit below reads it
if(QCHEM_DFTD3_FOUND)
    add_dependencies(allTests Dftd3Smoke)
endif()
# THE TEST EXECUTABLES' OWN TUs compile at -O1 in Release; the library they link stays at -O3 (user ruling 2026-12-01: "The -O1
# proposal sounds like a good idea.").  Why: lane G's -ftime-trace census (laneG-ftime-trace-census.md): the 249 test TUs were
# 58% of a full build's compile time, 763 s of it -O3 optimisation of TEST code (test bodies 64% of it); library templates
# instantiated in tests were ~1%.  The physics a test checks runs in the library's -O3 objects.  Clang's -Og is "like -O1",
# so -O1 it is.  The list is read from allTests' own dependencies, so a new test executable is covered with no second list;
# allApps / allBenches are custom targets and are skipped.  A target option follows CMAKE_CXX_FLAGS_<CONFIG> on the command
# line, so it wins over -O3; Debug trees (-O0) are untouched by the generator expression.  QCHEM_TEST_OPT="" restores -O3.
set(QCHEM_TEST_OPT "-O1" CACHE STRING "optimisation flags for the test executables' own TUs in Release (empty = the build type's -O3)")
if(QCHEM_TEST_OPT)
    get_property(_qchemTestExes TARGET allTests PROPERTY MANUALLY_ADDED_DEPENDENCIES)
    foreach(t IN LISTS _qchemTestExes)
        get_target_property(_kind ${t} TYPE)
        if(_kind STREQUAL "EXECUTABLE")
            target_compile_options(${t} PRIVATE $<$<CONFIG:Release>:${QCHEM_TEST_OPT}>)
        endif()
    endforeach()
    message(STATUS "test executables' own TUs: ${QCHEM_TEST_OPT} in Release (QCHEM_TEST_OPT); the library keeps the build type's flags")
endif()
# libxc and libcint (cmake/Dependencies.cmake), after the project's own targets, their tests off.
qchem_build_c_dependencies()

Blaze_Import(
   QUIET
   BLAS on
   LAPACK on
   #THREADING Boost
   CACHE_SIZE auto
   VECTORIZATION on
   STORAGE_ORDER rowMajor
   THRESHOLD_DMATDVECMULT 100000UL
   THRESHOLD_SMP_DVECDVECADD 1000000UL
)

# Python bindings (pybind/qchem_py) -- OFF by default so the normal build is untouched.
# Enable with: -DQCHEM_PYBIND=ON [-DPython_EXECUTABLE=<venv python>, to bind for that Python]; the option and its PIC sit near the top.
if(QCHEM_PYBIND)
    add_subdirectory(pybind)
endif()


# THE LINKER ENFORCES LIBRARY DEPENDENCIES (OpenWork "-Wl,-z,defs", 2026-11-01): every project SHARED library links with -z defs, so
# a call into a library it does not DECLARE (target_link_libraries) fails at ITS OWN link -- by default a .so may leave symbols
# undefined and the omission surfaces only, if at all, when some executable links.  The targets are walked from the project's own
# trees (the root, src/, IntegrationTests/, CLIapps/), so a new library is covered with no list to keep; submodules and pybind/ are
# not touched.  A sanitizer build (its runtime resolves only in the executable) drops it: QCHEM_TSAN.
function(qchem_shared_libs_under dir out)
    get_property(targets DIRECTORY ${dir} PROPERTY BUILDSYSTEM_TARGETS)
    get_property(subdirs DIRECTORY ${dir} PROPERTY SUBDIRECTORIES)
    set(found "")
    foreach(t IN LISTS targets)
        get_target_property(type ${t} TYPE)
        if(type STREQUAL "SHARED_LIBRARY")
            list(APPEND found ${t})
        endif()
    endforeach()
    foreach(d IN LISTS subdirs)
        qchem_shared_libs_under(${d} sub)
        list(APPEND found ${sub})
    endforeach()
    set(${out} ${found} PARENT_SCOPE)
endfunction()
get_property(qchem_root_targets DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY BUILDSYSTEM_TARGETS)
set(qchem_defs_libs "")
foreach(t IN LISTS qchem_root_targets)
    get_target_property(type ${t} TYPE)
    if(type STREQUAL "SHARED_LIBRARY")
        list(APPEND qchem_defs_libs ${t})
    endif()
endforeach()
foreach(d src IntegrationTests CLIapps)
    qchem_shared_libs_under(${CMAKE_CURRENT_SOURCE_DIR}/${d} libs)
    list(APPEND qchem_defs_libs ${libs})
endforeach()
if(NOT QCHEM_TSAN)    # a sanitizer's runtime resolves only in the executable, so a TSan tree's shared libraries cannot link -z defs
    foreach(t IN LISTS qchem_defs_libs)
        target_link_options(${t} PRIVATE "LINKER:-z,defs")
    endforeach()
endif()

# EVERY PROJECT EXECUTABLE IS BUILT BY allTests (lane B 2026-11-13).  An executable no sweep builds rots silently: MnDBench broke on
# 2026-11-04 and nobody saw it for nine days, the class the _NOT_BUILT trap belongs to (CLAUDE.md).  So configure walks the project's own
# trees (the root, src/, IntegrationTests/, CLIapps/; submodules and pybind/ are not touched) for EXECUTABLE targets and STOPS, naming
# them, when one is not reachable from allTests through the add_dependencies of the custom targets (allApps, allBenches, ...).  Fix: add it to the
# matching list above.
function(qchem_executables_under dir out)
    get_property(targets DIRECTORY ${dir} PROPERTY BUILDSYSTEM_TARGETS)
    get_property(subdirs DIRECTORY ${dir} PROPERTY SUBDIRECTORIES)
    set(found "")
    foreach(t IN LISTS targets)
        get_target_property(type ${t} TYPE)
        if(type STREQUAL "EXECUTABLE")
            list(APPEND found ${t})
        endif()
    endforeach()
    foreach(d IN LISTS subdirs)
        qchem_executables_under(${d} sub)
        list(APPEND found ${sub})
    endforeach()
    set(${out} ${found} PARENT_SCOPE)
endfunction()
set(qchem_all_exes "")
foreach(t IN LISTS qchem_root_targets)
    get_target_property(type ${t} TYPE)
    if(type STREQUAL "EXECUTABLE")
        list(APPEND qchem_all_exes ${t})
    endif()
endforeach()
foreach(d src IntegrationTests CLIapps)
    qchem_executables_under(${CMAKE_CURRENT_SOURCE_DIR}/${d} exes)
    list(APPEND qchem_all_exes ${exes})
endforeach()
set(qchem_reached "")
set(qchem_frontier allTests)
while(qchem_frontier)
    list(POP_FRONT qchem_frontier t)
    if(t IN_LIST qchem_reached OR NOT TARGET ${t})
        continue()
    endif()
    list(APPEND qchem_reached ${t})
    get_target_property(deps ${t} MANUALLY_ADDED_DEPENDENCIES)
    if(deps)
        list(APPEND qchem_frontier ${deps})
    endif()
endwhile()
set(qchem_unbuilt "")
foreach(e IN LISTS qchem_all_exes)
    if(NOT e IN_LIST qchem_reached)
        list(APPEND qchem_unbuilt ${e})
    endif()
endforeach()
if(qchem_unbuilt)
    message(FATAL_ERROR "These executables are not built by allTests, so no sweep or landing would ever compile them: ${qchem_unbuilt}.  "
        "Add each to the add_dependencies list of allApps, allBenches or allTests in the root CMakeLists.txt (the rule beside this check).")
endif()

# THE WALK ITSELF IS CHECKED: an executable target anywhere else in this source tree (a new top-level folder, pybind/) would escape both the
# check above and the NaN trap below, so configure STOPS on one.  Third-party sources live outside the tree or under the build directory.
function(qchem_all_targets_under dir out)
    set(found "")
    cmake_path(IS_PREFIX PROJECT_BINARY_DIR "${dir}" NORMALIZE isBuild)
    cmake_path(IS_PREFIX PROJECT_SOURCE_DIR "${dir}" NORMALIZE isOurs)
    if(isOurs AND NOT isBuild)
        get_property(targets DIRECTORY ${dir} PROPERTY BUILDSYSTEM_TARGETS)
        foreach(t IN LISTS targets)
            get_target_property(type ${t} TYPE)
            if(type STREQUAL "EXECUTABLE")
                list(APPEND found ${t})
            endif()
        endforeach()
    endif()
    get_property(subdirs DIRECTORY ${dir} PROPERTY SUBDIRECTORIES)
    foreach(d IN LISTS subdirs)
        qchem_all_targets_under(${d} sub)
        list(APPEND found ${sub})
    endforeach()
    set(${out} ${found} PARENT_SCOPE)
endfunction()
qchem_all_targets_under(${PROJECT_SOURCE_DIR} qchem_missed)
if(qchem_missed)
    list(REMOVE_ITEM qchem_missed ${qchem_all_exes})
endif()
if(qchem_missed)
    message(FATAL_ERROR "These executables are outside the folders the walk covers, so they would run without the NaN trap: ${qchem_missed}.  "
        "Add their folder to the walk's list (src IntegrationTests CLIapps) in the root CMakeLists.txt.")
endif()

# THE NaN TRAP, ARMED IN EVERY EXECUTABLE THE WALK ABOVE FOUND (doc/Records/FPTrap.md): a new program gets it with no line of its own.
# An object, not a library: the linker drops an archive member nobody names.  qchem_py is a shared module, which cannot carry it.
set(qchem_program_files "")
foreach(e IN LISTS qchem_all_exes)
    target_sources(${e} PRIVATE $<TARGET_OBJECTS:qcFPTrapArm>)
    string(APPEND qchem_program_files "$<TARGET_FILE:${e}>\n")
endforeach()
add_dependencies(allTests qcFPTrapCanary)
file(GENERATE OUTPUT ${PROJECT_BINARY_DIR}/fptrap-programs.txt CONTENT "${qchem_program_files}")
# The audits: every program makes a NaN and must die by the trap; ITMain and rundeck do it AFTER their own main too; and no source outside
# the trap's own touches the FP mask.
add_test(NAME FPTrapAudit.EveryProgramIsArmed COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-fptrap programs
    ${PROJECT_BINARY_DIR}/fptrap-programs.txt $<TARGET_FILE:qcFPTrapCanary>)
add_test(NAME FPTrapAudit.ITMainEndsArmed COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-fptrap after
    $<TARGET_FILE:qcFPTrapCanary> $<TARGET_FILE:ITMain> --gtest_list_tests)
add_test(NAME FPTrapAudit.RundeckEndsArmed COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-fptrap after
    $<TARGET_FILE:qcFPTrapCanary> $<TARGET_FILE:rundeck> ${PROJECT_SOURCE_DIR}/decks/Si_diamond_inline.json
    --out ${PROJECT_BINARY_DIR}/fptrap-rundeck)
add_test(NAME FPTrapAudit.NoSourceTouchesTheMask COMMAND ${PROJECT_SOURCE_DIR}/scripts/audit-fptrap source ${PROJECT_SOURCE_DIR})
