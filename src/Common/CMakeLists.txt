# hand make std.pcm:
#   clang++-20 -std=c++23 -stdlib=libc++     -Wno-reserved-identifier -Wno-reserved-module-identifier     --precompile -o std.pcm /usr/lib/llvm-20/share/libc++/v1/std.cppm
# qcCommon: the non-math residue (pure utility/data).  All math lives in qcMath now (../Math).
add_library(qcCommon)
target_sources(qcCommon PRIVATE  Imp/FaceMissing.C Imp/PeriodicTable.C Imp/Reporting.C Imp/ReportingRender.C Imp/Timing.C Imp/Parallel.C Imp/Diagnostics.C Imp/Strings.C Imp/FPTrap.C Imp/ParseNumber.C
    FPTrapArm/FPTrapKind.C)   # also in qcFPTrapArm below; its header says why that is no clash
target_sources(qcCommon PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    PeriodicTable.C
    Iterators.C
    Outcome.C
    FaceMissing.C                         # RequireFace<To>(from, who, context): the checked cross-cast and its typed exception
    Strings.C
    ParseNumber.C                         # a number from text: finite, or refused by name (never a NaN)
    Json.C                                # the ONE owner of nlohmann/json (the pattern of Math/Internal/BlazeCore.C)
    Reporting.C
    ReportingRender.C             # the console/json renderers and format hints (the Reporting split R3)
    Timing.C                      # the timing ledger and peak RSS (the Reporting split R2)
    FormatGuard.C                 # the stream-format RAII guard (the Reporting split R1)
    Parallel.C
    Diagnostics.C
    SlotMap.C
    FPTrap.C                              # the NaN trap: is it armed, the crash note, the scoped suspension (doc/Records/FPTrap.md)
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

# THE NaN TRAP'S ARMING (doc/Records/FPTrap.md): an OBJECT the root CMakeLists links into every executable, so it needs no call and no
# library.  Not part of qcCommon: an archive member nobody names is dropped, and some samples link qcMath alone.
add_library(qcFPTrapArm OBJECT FPTrapArm/FPTrapArm.C FPTrapArm/FPTrapKind.C)
set_target_properties(qcFPTrapArm PROPERTIES CXX_STANDARD 23 CXX_MODULE_STD OFF CXX_SCAN_FOR_MODULES OFF)

add_subdirectory(tests)
add_subdirectory(examples)
