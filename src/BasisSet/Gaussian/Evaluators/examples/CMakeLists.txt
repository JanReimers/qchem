# One small program per module, shown on that module's Doxygen page (\include BasisSet/Gaussian/Evaluators/examples/<file>.C) and run by ctest as
# Example.qcGaussian_BS.<file>.
qchem_add_examples(qcGaussian_BS FunctionList IntegralEngine LibCint_Engine)
