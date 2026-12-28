# One small program per module, shown on that module's Doxygen page (\include AutoDiff/examples/<file>.C) and run by ctest as Example.qcAutoDiff.<file>.
qchem_add_examples(qcAutoDiff Jet Enzyme NoGradient)
qchem_enzyme_sources(EX_qcAutoDiff_Enzyme Enzyme.C)
target_link_libraries(EX_qcAutoDiff_NoGradient PRIVATE qcCommon)   # qchem.Outcome, in which a NoGradient travels
