add_library(qcRadial_BS) 
target_sources(qcRadial_BS PRIVATE 
    Imp/Factory.C
    Imp/IrrepBasisSet.C
)
target_sources(qcRadial_BS PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES 
    Factory.C
    IrrepBasisSet.C
    BasisSet.C
)
target_include_directories(qcRadial_BS PRIVATE 
    ${QCHEM_BSPLINE_INCLUDE}
    ${QCHEM_JSON_INCLUDE}
    ${PROJECT_SOURCE_DIR}/src
)
target_include_directories(qcRadial_BS SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)

# Was a PRIVATE copy of the Debug/Release -O flags, which silently diverged from the common set: it
# missed -g -fno-omit-frame-pointer (so this lib alone was absent from perf call graphs) and, under
# C++20 modules, any GLOBAL ISA flag then fails to build outright -- a .pcm and its consumer must agree
# on target features (measured 2026-08-20: "compiled with the target feature '+avx2' but the current
target_compile_definitions(qcRadial_BS PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})

set_property(TARGET qcRadial_BS PROPERTY CXX_STANDARD 23)
target_link_libraries(qcRadial_BS PUBLIC qcBasisSet qcElConfig qcStructure lapack)
add_subdirectory(Evaluators)
add_subdirectory(tests)
