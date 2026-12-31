# One small program per module, shown on that module's Doxygen page (\include Common/examples/<file>.C) and run by ctest as Example.qcCommon.<file>.
qchem_add_examples(qcCommon Diagnostics FPTrap FaceMissing FormatGuard InstanceToken Iterators Json Outcome Parallel ParseNumber PeriodicTable
                            Reporting ReportingRender ReportingScopes SlotMap Strings Timing)
target_include_directories(EX_qcCommon_Strings PRIVATE ${QCHEM_TABULATE_INCLUDE})
