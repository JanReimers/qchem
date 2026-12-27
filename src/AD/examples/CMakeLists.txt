# One small program per module, shown on that module's Doxygen page (\include AD/examples/<file>.C) and run by ctest as Example.qcAD.<file>.
qchem_add_examples(qcAD Jet Enzyme NoGradient)
qchem_enzyme_sources(EX_qcAD_Enzyme Enzyme.C)
target_link_libraries(EX_qcAD_NoGradient PRIVATE qcCommon)   # qchem.Outcome, in which a NoGradient travels
