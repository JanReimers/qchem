# qcOptimize: minimise any cost with any algorithm (V-OPTIMIZE-DIP, doc/Records/VOptimizeDIP_Design.md; user ruling 2026-11-09).
#   - qchem.Optimize.Cost         : the Cost face and its capability faces (Projected, ModelHessian, ValueNoise), the typed tCost<Fail>
#   - qchem.Optimize.Stepper      : one algorithm as ask/tell, and the face of one that carries its curvature from run to run
#   - qchem.Optimize.StoppingRule : the client's word on when a run is done, and the usual rule
#   - qchem.Optimize.Minimize     : the driver between the three
#   - qchem.Optimize.TrustRegion  : the trust radius and its noise rules
#   - qchem.Optimize.TrustStepper : the common half of the quasi-Newton steppers with a trust radius
#   - qchem.Optimize.BFGS_RFO     : BFGS + RFO, dense
#   - qchem.Optimize.L_BFGS       : limited-memory BFGS, matrix-free (the LSP twin of BFGS-RFO)
# No umbrella: a client's interface imports the driver, its implementation the steppers it makes.
# NO CHEMISTRY: it links qcMath (Blaze, rvec_t) and qcCommon (Outcome, Reporting) only (user ruling 2026-11-09, decision 2).  Every
# library with something to minimise depends on it, never the converse; the linker enforces that.
add_library(qcOptimize)
target_sources(qcOptimize PRIVATE Imp/Cost.C Imp/StoppingRule.C Imp/Minimize.C Imp/TrustRegion.C Imp/TrustStepper.C Imp/BFGS_RFO.C Imp/L_BFGS.C)
target_sources(qcOptimize PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    Cost.C
    Stepper.C
    StoppingRule.C
    Minimize.C
    TrustRegion.C
    TrustStepper.C
    BFGS_RFO.C
    L_BFGS.C
)
set_property(TARGET qcOptimize PROPERTY CXX_STANDARD 23)
target_include_directories(qcOptimize SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_compile_definitions(qcOptimize PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
target_link_libraries(qcOptimize PUBLIC qcMath qcCommon)

add_subdirectory(tests)
add_subdirectory(examples)
