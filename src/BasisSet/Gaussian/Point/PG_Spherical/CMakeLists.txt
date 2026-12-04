target_sources(qcGaussian_BS PRIVATE
Imp/BasisSet.C
Imp/IrrepBasisSet.C
Imp/Orbital_IBS.C
Imp/Fit_IBS.C
Imp/Symmetry.C
)
target_sources(qcGaussian_BS PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    BasisSet.C
    Symmetry.C
)
target_include_directories(qcGaussian_BS SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
