# qcMath: the math leaf library (pulled out of qcCommon).  Independent of qcCommon.
#   - qchem.CMath  : <cmath> + Constants/IntPow/Factorials (the leaf the math core imports)
#   - qchem.Math   : lean umbrella for outside consumers (re-exports CMath)
#   - Types/Blaze, fixed Vector/Matrix 2D+3D, SpecialFunctions, FFT,
#     ScalarFunction, VectorFunction
add_library(qcMath)
# Module implementation units (no module interface; not part of the BMI file set).
target_sources(qcMath PRIVATE
    Imp/PointSet.C
    Imp/RkDerivatives.C   # the recursion under both R^k modules
    Imp/Rk_Gaussian.C
    Imp/Rk_Slater.C
    Imp/SpecialFunctions.C  # the spherical Bessel / Legendre bodies (qcMath review M5)
    Imp/NUFFT.C         # the type-2 NUFFT plan bodies (qcMath review M6)
    Imp/SolidHarmonics.C  # the generated and tabulated harmonics, RealYlm, YlmCartesian, MultiplyR2
    Imp/DIIS.C          # the DIIS bordered-system solve (M6)
    Imp/Matrix3D.C      # SymEigen3 (M6)
    Imp/FFT.C           # the FFT bodies: PocketFFT stays out of the qchem.FFT BMI
    Imp/Projections.C   # the projections record's out-of-line bodies (HeldBytes)
    Imp/BlasProducts.C  # the explicit BLAS products (cblas_*)
    )
target_sources(qcMath PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    Constants.C
    intpow.C
    Factorials.C
    BlazeCore.C
    Blaze.C
    BlasProducts.C                        # explicit BLAS products for the shapes Blaze keeps on its own kernel (n x n result, long reduction)
    Types.C
    vector2d.C
    vector3d.C
    matrix2d.C
    matrix3d.C
    SpecialFunctions.C
    Internal/RkDerivatives.C
    Rk_Gaussian.C                         # Slater integrals R^k between Gaussian densities
    Rk_Slater.C                           # Slater integrals R^k between Slater densities
    SolidHarmonics.C
    Gaussian.C
    FFT.C
    NUFFT.C
    PointSet.C
    ScalarFunction.C
    VectorFunction.C
    DIIS.C
    Projections.C
    NanMax.C                              # a max that propagates a NaN: every max-error gate (CleanCode D-NAN-SWALLOW-GATE; here since D-NANMAX-HOME)
)

set_property(TARGET qcMath PROPERTY CXX_STANDARD 23)
target_compile_definitions(qcMath PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})

target_include_directories(qcMath PRIVATE
    ${QCHEM_POCKETFFT_DIR}   # pocketfft_hdronly.h (Imp/FFT.C only: the mixed-radix engine)
)
target_include_directories(qcMath SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(qcMath PUBLIC)
target_link_libraries(qcMath PRIVATE openblas)   # qchem.BlasProducts calls cblas_* whatever QCHEM_BLAZE_BLAS says (OpenBLAS is required)

add_subdirectory(tests)
