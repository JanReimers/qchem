# Tests for qcMath (moved out of UTCommon, module review of qcCommon E2: user 2026-12-21, "UTMath is reaching outside it's purview" --
# each library's unit-test exe tests its own modules and links what it tests).

add_executable(UTMath ../../Common/tests/gtestmain.C
    Blaze.C
    BlasProducts.C   # qchem.BlasProducts: the explicit BLAS products against the plain Blaze product
    FFT.C
    NUFFT.C
    SolidHarmonics.C   # qchem.Math.SolidHarmonics: orthonormality, value against expansion, tables against the generator
    SmallVectors.C   # qchem.Vector3D, Vector2D, Matrix2D
    IntPow.C   # qchem.IntPow against exact powers of two and std::pow
    DIIS.C   # qchem.Math.DIIS: closed-form weights, the minimum property, a dependent pair
    NanMax.C   # qchem.NanMax: the NaN-propagating max of every max-error gate
    SpecialFunctions.C   # qchem.SpecialFunctions: SphericalBessel against a hard-coded reference table
    Constants.C   # qchem.Constants: constexpr, bit-identical to the old runtime initialisers (qcMath review M9)
    Factorials.C   # qchem.Factorials: the n! table and its checked runtime lookup (qcMath review M4)
    Matrix3D.C   # qchem.Matrix3D: layout, negation, transpose, products, inverse, SymEigen3 (qcMath review M3)
    Rk_Gaussian.C   # qchem.Math.Rk_Gaussian against a hard-coded reference table
    Rk_Slater.C     # qchem.Math.Rk_Slater against a hard-coded reference table
    Projections.C   # qchem.Projections: the MaxAbs norm in each realization, NaN kept (qcMath review finding 3)
    ReadOnly.C   # ReadOnly (qchem.Blaze): the owning read-only matrix a cached or a direct accessor returns (V-CACHED-TABLE-RETURN)
)

target_compile_definitions(UTMath PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTMath PROPERTY CXX_STANDARD 23)
target_include_directories(UTMath PRIVATE ${QCHEM_GTEST_INCLUDE})
target_link_libraries(UTMath PRIVATE qcMath qcCommon qcTesting gtest)   # qcCommon / qcTesting: the shared gtestmain.C imports qchem.FPTrap and qchem.Testing.Scratch

qchem_discover_tests(UTMath)
