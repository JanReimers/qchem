# Integrals-only microbenchmark (M&D vs libcint).  Not a unit test -- a profiling/perf driver.
add_executable(MnDBench MnDBench.C)
target_compile_definitions(MnDBench PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
target_compile_definitions(MnDBench PRIVATE ${BasisDataPath})
set_property(TARGET MnDBench PROPERTY CXX_STANDARD 23)
target_include_directories(MnDBench PRIVATE
    ${QCHEM_JSON_INCLUDE})
target_include_directories(MnDBench SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(MnDBench PRIVATE qcGaussian_BS lapack)
