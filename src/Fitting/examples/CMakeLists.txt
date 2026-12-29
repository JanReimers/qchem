# One small program per module, shown on that module's Doxygen page (\include Fitting/examples/<file>.C) and run by ctest as Example.<library>.<file>.
# ExactHartree needs orbitals to measure, so it links the Gaussian basis sets beside the fitting library.
qchem_add_examples(qcFitting ExactHartree)
target_link_libraries(EX_qcFitting_ExactHartree PRIVATE qcGaussian_BS)
