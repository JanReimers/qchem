# hand make std.pcm:
#   clang++-20 -std=c++23 -stdlib=libc++     -Wno-reserved-identifier -Wno-reserved-module-identifier     --precompile -o std.pcm /usr/lib/llvm-20/share/libc++/v1/std.cppm
# qcCommon: the non-math residue (pure utility/data).  All math lives in qcMath now (../Math).
add_library(qcCommon)
target_sources(qcCommon PRIVATE  Imp/FaceMissing.C Imp/PeriodicTable.C Imp/Reporting.C Imp/ReportingRender.C Imp/Timing.C Imp/Parallel.C Imp/Diagnostics.C Imp/Strings.C Imp/FPTrap.C)
# The NaN trap is ARMED only in a QCHEM_FPTRAP tree: the macro reaches the one TU that decides it (root CMakeLists, QCHEM_FPTRAP).
if(QCHEM_FPTRAP)
    set_source_files_properties(Imp/FPTrap.C PROPERTIES COMPILE_DEFINITIONS QCHEM_FPTRAP)
endif()
target_sources(qcCommon PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    PeriodicTable.C
    Iterators.C
    Outcome.C
    FaceMissing.C                         # RequireFace<To>(from, who, context): the checked cross-cast and its typed exception
    Strings.C
    Json.C                                # the ONE owner of nlohmann/json (the pattern of Math/Internal/BlazeCore.C)
    Reporting.C
    ReportingRender.C             # the console/json renderers and format hints (the Reporting split R3)
    Timing.C                      # the timing ledger and peak RSS (the Reporting split R2)
    FormatGuard.C                 # the stream-format RAII guard (the Reporting split R1)
    Parallel.C
    Diagnostics.C
    SlotMap.C
    FPTrap.C                              # the NaN trap: FE_INVALID armed by the mains in a QCHEM_FPTRAP tree (doc/Records/FPTrap.md)
    InstanceToken.C                       # an object's instance identity: a never-reused serial + a weak handle (IntegralCacheOwnershipPlan §3b)
    )

set_property(TARGET qcCommon PROPERTY CXX_STANDARD 23)
target_compile_definitions(qcCommon PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
target_compile_definitions(qcCommon PUBLIC ${CommonDataPath})

target_include_directories(qcCommon PRIVATE
    ${QCHEM_JSON_INCLUDE}   # PeriodicTable JSON
    ${QCHEM_TABULATE_INCLUDE}       # Strings (table formatting)
)
# openblas: PinBlasToOneThread (qchem.Parallel) calls openblas_set_num_threads.  PRIVATE -- the
# dependency is one call inside this library, not part of its interface.  Naming the DSO here is
# deliberate: if the system BLAS is ever swapped back to netlib, THIS link fails loudly instead of
# the pin silently disappearing (which is how it was lost once already, in the 2026-08 machine
# migration -- see the rationale on the declaration).
target_link_libraries(qcCommon PRIVATE openblas)

add_subdirectory(tests)
add_subdirectory(examples)
