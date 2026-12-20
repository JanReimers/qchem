# Tests for qcCommon

add_executable(UTCommon gtestmain.C
    PeriodicTable.C
    Blaze.C
    BlasProducts.C   # qchem.BlasProducts (qcMath): the explicit BLAS products against the plain Blaze product
    FFT.C
    NUFFT.C
    Reporting.C
    Outcome.C
    FaceMissing.C   # RequireFace: the face, or a FaceMissing naming what, which, who and where (V-INTERFACE-TIERS R4)
    RunPolicy.C
    Diagnostics.C
    HDF5.C   # the saved-SCF-state carrier (CK-1)
    NanMax.C   # qchem.NanMax: the NaN-propagating max of every max-error gate
    SCFCap.C   # the convergence panel's IterationBudget / AuditSCF
    SlotMap.C   # qchem.SlotMap: the owner-held keyed cache (cache-ownership S1)
    PositionJet.C   # qchem.PositionJet (qcMath): the first-order jet in the atom positions
    SpecialFunctions.C   # qchem.SpecialFunctions (qcMath): SphericalBessel against a hard-coded reference table
    GaussianSlater.C   # qchem.Math.GaussianSlater (qcMath): the Gaussian R^k kernel against a hard-coded reference table (D-RK-ONCE)
    ReadOnly.C   # qchem.Math.ReadOnly (qcMath): the owning read-only matrix a cached or a direct accessor returns (V-CACHED-TABLE-RETURN)
    RunControl.C   # qchem.RunControl: the queued control a GUI thread posts to while the SCF polls (lane G 2026-12-12)
    Climb.C   # qchem.Climb: the one climb engine's shared rules (V-PILOT-CLIMB; its parity with the old loops is UTCalculation's ClimbParity)
    ConsoleWidth.C   # the console tables' display-width probe (cmake/tabulate-override): columns, not bytes, and no locale
    FPTrap.C   # QCHEM_FPTRAP (RelChecked): making a NaN aborts with a backtrace (the NaN-trap canary)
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

target_link_libraries(UTCommon PRIVATE qcMath qcCommon gtest)

qchem_discover_tests(UTCommon)
