target_sources(qchem PRIVATE Imp/SCFIterator.C Imp/SCFCap.C)
target_sources(qchem PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES 
    SCFIterator.C
    LoopDriver.C
    SCFParams.C
    Types.C
    Internal/Occupations.C
    SCFCap.C                              # an SCF that ends at its cap is reported; the test mains make it a failure (D-COMMON-RUN-SPECIFIC)
)



add_subdirectory(tests)
