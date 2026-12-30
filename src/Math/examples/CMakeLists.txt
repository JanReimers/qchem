# One small program per module, shown on that module's Doxygen page (\include Math/examples/<file>.C) and run by ctest as Example.qcMath.<file>.
qchem_add_examples(qcMath BlasProducts Blaze Constants DIIS FFT Factorials Gaussian IntPow Matrix2D Matrix3D NUFFT NanMax
                          PointSet Projections ReadOnly Rk_Gaussian Rk_Slater ScalarFunction Schur SolidHarmonics
                          SpecialFunctions Types Vector2D Vector3D VectorFunction)
target_link_libraries(EX_qcMath_NanMax PRIVATE qcCommon)   # qchem.FPTrap: the sample makes a NaN reach a max on purpose
