# Tests for qcRadial_BS

add_executable(UTRadial_BS gtestmain.C
   A_Cache4.C
   A_Pool.C
   Angular.C 
   BasisSet_Atom.C
   BasisSet_DHF.C 
   BSplines.C 
   CoulombFitLadder.C
   DBCache.C
#    DiracHydrogen.C
   DiracIntegral.C 
   ERI4.C 
   GaussianIntegral.C 
   GaussianRk.C          # the Gaussian RkEngine reads Math::Rk_Gaussian
#    GaussianERIIntegral.C
   RelAngular.C 
#    OpenMP.C
   SlaterIntegral.C 
   SlaterRk.C            # the Slater RkEngine reads Math::Rk_Slater
)

target_compile_definitions(UTRadial_BS PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTRadial_BS PROPERTY CXX_STANDARD 23)

target_include_directories(UTRadial_BS PRIVATE
    ${PROJECT_SOURCE_DIR}/src   # forward.H (A_Cache4's unit-test friend)
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_BSPLINE_INCLUDE}
    ${QCHEM_GTEST_INCLUDE}
    ${googletest_SOURCE_DIR}/googlemock/include
    # ${QCHEM_TABULATE_INCLUDE}
)
target_include_directories(UTRadial_BS SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)

target_link_libraries(UTRadial_BS PRIVATE qcRadial_BS qcLASolver qcTesting gtest)

qchem_discover_tests(UTRadial_BS)
