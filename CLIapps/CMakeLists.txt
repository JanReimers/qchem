# Command-line applications (not tests).

# qcOracle: the oracle printers (qchem.Oracle: RelativeError and the Z-keyed HF/DFT/DHF ones) shared by scfrun and ITMain, over
# qchem.PeriodicTable's reference energies (moved out of PeriodicTable, user ruling 2026-12-22).  Front-end code only, like qcRunControlOS.
add_library(qcOracle)
target_sources(qcOracle PRIVATE Oracle/Imp/Oracle.C)
target_sources(qcOracle PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES Oracle/Oracle.C)
target_compile_definitions(qcOracle PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET qcOracle PROPERTY CXX_STANDARD 23)
target_link_libraries(qcOracle PUBLIC qcCommon)

# scfrun: command-line SCF driver for accelerator tuning (no recompile).  Drives qchem::AtomCalculation
# directly (no QchemTester); the RelativeHF/DHFError oracle printers come from qcOracle -- no test module imported.
add_executable(scfrun scfrun.C)
target_compile_definitions(scfrun PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET scfrun PROPERTY CXX_STANDARD 23)
target_include_directories(scfrun PRIVATE
    ${QCHEM_BSPLINE_INCLUDE}
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_TABULATE_INCLUDE}
)
target_include_directories(scfrun SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(scfrun PUBLIC qcOracle qchem qcMath qcCommon blas)

# valgen: command-line valence-basis generator (GPWPlan1 step 1).  A thin arg-parser over the
# qchem.ValenceBasisGen library; dogfoods qchem.Reporting for its console output.
add_executable(valgen valgen.C)
target_compile_definitions(valgen PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET valgen PROPERTY CXX_STANDARD 23)
target_include_directories(valgen PRIVATE
    ${QCHEM_BSPLINE_INCLUDE}
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_TABULATE_INCLUDE}
)
target_include_directories(valgen SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(valgen PUBLIC qchem qcMath qcCommon blas)

# gpwprobe: the GPW campaign INSTRUMENTS (supercell ladder, k sweep, NaF GDM-smear probe, the V2.6 Becke
# ladders, the MnO AFM-II campaign run) -- promoted out of IntegrationTests/GPW_SCF_UT.C's DISABLED_ tests
# (doc/TestSuitePlan.md §8).  Shares the gates' harness (qcGPW_Harness) so a probe and its gate build the
# same cell the same way.
add_executable(gpwprobe gpwprobe.C)
target_compile_definitions(gpwprobe PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET gpwprobe PROPERTY CXX_STANDARD 23)
target_include_directories(gpwprobe PRIVATE
    ${QCHEM_JSON_INCLUDE}
)
target_include_directories(gpwprobe SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(gpwprobe PUBLIC qcGPW_Harness qchem qcMath qcCommon blas)

# rundeck: run a periodic SCF from an input DECK (D-ENV step 6): structure NAME + options, --set overrides, a numbered resolved
# revision written before the run starts.  Thin: all of it is qchem.Deck.
# qcRunControlOS: the OS SIDE OF RUN CONTROL rundeck and ITMain share (qchem.RunControlOS: signals, the pid-keyed control directory,
# the heartbeat).  Front-end code only: libqchem never links it (the library sees qchem.RunControl's abstract face alone).
add_library(qcRunControlOS)
target_sources(qcRunControlOS PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES RunControlOS/RunControlOS.C)
target_compile_definitions(qcRunControlOS PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET qcRunControlOS PROPERTY CXX_STANDARD 23)
target_link_libraries(qcRunControlOS PUBLIC qchem qcCommon)   # qchem: the abstract qchem.RunControl face it implements (in src/Calculation since D-COMMON-RUN-SPECIFIC)

add_executable(rundeck rundeck.C)
target_compile_definitions(rundeck PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET rundeck PROPERTY CXX_STANDARD 23)
target_include_directories(rundeck PRIVATE
    ${QCHEM_JSON_INCLUDE}
)
target_include_directories(rundeck SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(rundeck PUBLIC qcRunControlOS qchem qcMath qcCommon blas)

# gth2upf: write a QE UPF for one of our GTH pseudopotentials with PP_CHI = our pseudo-atom's orbitals, so
# pw.x/hp.x (the U oracle, DFT+U increment 3) run the same PP and the same `atomic` Hubbard projector.
add_executable(gth2upf gth2upf.C)
target_compile_definitions(gth2upf PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET gth2upf PROPERTY CXX_STANDARD 23)
target_include_directories(gth2upf PRIVATE  ${QCHEM_JSON_INCLUDE})
target_include_directories(gth2upf SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(gth2upf PUBLIC qchem qcMath qcCommon blas)


# readonlybench: the V-CACHED-TABLE-RETURN prototype's micro-benchmark (qchem.Math.ReadOnly vs const rsmat_t& on
# Fit_IBS::Repulsion()-sized tables, the real accessor wrapped once).  An instrument, not a gate.
add_executable(readonlybench readonlybench.C)
target_compile_definitions(readonlybench PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET readonlybench PROPERTY CXX_STANDARD 23)
target_include_directories(readonlybench SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(readonlybench PUBLIC qchem qcMath qcCommon blas)
