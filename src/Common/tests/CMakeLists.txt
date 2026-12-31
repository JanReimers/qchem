# Tests for qcCommon

add_executable(UTCommon gtestmain.C
    PeriodicTable.C
    Reporting.C
    Outcome.C
    ParseNumber.C
    FaceMissing.C   # RequireFace: the face, or a FaceMissing naming what, which, who and where (V-INTERFACE-TIERS R4)
    Diagnostics.C
    Scratch.C   # qchem.Testing.Scratch (qcTesting): the per-test scratch directory (CleanCode D-TEST-TMP-LEAK)
    InstanceToken.C   # an object's instance identity: a serial never reused, a weak handle that expires with it
    Parallel.C   # qchem.Parallel: how many threads each loop gets, and an outer loop's promises
    SlotMap.C   # qchem.SlotMap: the owner-held keyed cache (cache-ownership S1)
    Iterators.C   # qchem.Iterators: what the index ranges accept, and the face range that names the element without the face
    ConsoleWidth.C   # the console tables' display-width probe (cmake/tabulate-override): columns, not bytes, and no locale
    FPTrap.C   # making a NaN aborts with a backtrace, on every thread (the NaN-trap canary)
    Hardening.C   # RelChecked: an overrun of a C-array member or a std::array TRAPS (the hardening canary)
)

target_compile_definitions(UTCommon PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTCommon PROPERTY CXX_STANDARD 23)

target_include_directories(UTCommon PRIVATE
    # ${QCHEM_BLAZE_DIR}
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_GTEST_INCLUDE}
    ${QCHEM_TABULATE_INCLUDE}   # ConsoleWidth: the width probe it gates
)

target_link_libraries(UTCommon PRIVATE qcCommon qcTesting gtest openblas)   # qcCommon (+ qcTesting for the scratch dir) only: qcMath's tests are UTMath's (module review of qcCommon, E2)

qchem_discover_tests(UTCommon)

# The audit's probe (scripts/audit-fptrap), preloaded into each program; linked into none.
add_library(qcFPTrapCanary MODULE FPTrapCanary.C)
set_target_properties(qcFPTrapCanary PROPERTIES CXX_STANDARD 23 CXX_MODULE_STD OFF CXX_SCAN_FOR_MODULES OFF)
target_link_libraries(qcFPTrapCanary PRIVATE ${CMAKE_DL_LIBS} pthread)
