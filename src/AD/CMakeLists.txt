# qcAD: automatic differentiation.
#   - qchem.AD        : NoGradient, the reason a function gives when it has no derivative
#   - qchem.AD.Jet    : a value and its first derivatives, carried through arithmetic (no Enzyme)
#   - qchem.AD.Enzyme : typed templates over the entry points of Enzyme, the compiler plugin (doc/Records/EnzymeSpike.md)
#
# NO LIBRARY SOURCE HERE CARRIES THE PLUGIN.  Enzyme differentiates only code it can see, so each library differentiates its own functions in its own file, by
# instantiating qchem.AD.Enzyme there (qchem_enzyme_sources, root CMakeLists.txt).  Every such derivative is gated by a finite-difference test.
add_library(qcAD)
target_sources(qcAD PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    AD.C
    Jet.C
    Enzyme.C
)
set_property(TARGET qcAD PROPERTY CXX_STANDARD 23)
target_compile_definitions(qcAD PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
set_source_files_properties(Enzyme.C PROPERTIES INCLUDE_DIRECTORIES "${QCHEM_ENZYME_INCLUDE}")   # the header only, not the plugin
target_link_libraries(qcAD PUBLIC qcMath)   # qchem.Vector3D

add_subdirectory(tests)
add_subdirectory(examples)
