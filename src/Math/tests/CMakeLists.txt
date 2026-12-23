# Tests for qcMath (moved out of UTCommon, module review of qcCommon E2: user 2026-12-21, "UTMath is reaching outside it's purview" --
# each library's unit-test exe tests its own modules and links what it tests).

add_executable(UTMath ../../Common/tests/gtestmain.C
    Blaze.C
    BlasProducts.C   # qchem.BlasProducts: the explicit BLAS products against the plain Blaze product
    FFT.C
    NUFFT.C
    NanMax.C   # qchem.NanMax: the NaN-propagating max of every max-error gate
    PositionJet.C   # qchem.PositionJet: the first-order jet in the atom positions
    SpecialFunctions.C   # qchem.SpecialFunctions: SphericalBessel against a hard-coded reference table
    Constants.C   # qchem.Constants: constexpr, bit-identical to the old runtime initialisers (qcMath review M9)
    Factorials.C   # qchem.Factorials: the n! table and its checked runtime lookup (qcMath review M4)
    Matrix3D.C   # qchem.Matrix3D: layout, negation, transpose, products, inverse, SymEigen3 (qcMath review M3)
    GaussianSlater.C   # qchem.Math.GaussianSlater: the Gaussian R^k kernel against a hard-coded reference table (D-RK-ONCE)
    Projections.C   # qchem.Projections: the MaxAbs norm in each realization, NaN kept (qcMath review finding 3)
    ReadOnly.C   # qchem.Math.ReadOnly: the owning read-only matrix a cached or a direct accessor returns (V-CACHED-TABLE-RETURN)
)

target_compile_definitions(UTMath PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTMath PROPERTY CXX_STANDARD 23)
target_include_directories(UTMath PRIVATE ${QCHEM_GTEST_INCLUDE})
target_link_libraries(UTMath PRIVATE qcMath qcCommon qcTesting gtest)   # qcCommon / qcTesting: the shared gtestmain.C imports qchem.FPTrap and qchem.Testing.Scratch

qchem_discover_tests(UTMath)
