# One small program per module, shown on that module's Doxygen page (\include BasisSet/examples/<file>.C) and run by ctest as Example.qcBasisSet.<file>.
# BlockedPairProjection needs orbitals to tabulate, so it links the Gaussian basis sets beside the library.
qchem_add_examples(qcBasisSet CoulombMetricSolver HartreeExpansion BlockedPairProjection)
target_link_libraries(EX_qcBasisSet_BlockedPairProjection PRIVATE qcGaussian_BS)
