# pybind/CMakeLists.txt -- Python bindings (qchem_py).  Built only when
# -DQCHEM_PYBIND=ON (the parent guards the add_subdirectory), so the normal
# build is completely unaffected.
#
# Requires PIC core libs: configure the whole project with
#   -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DQCHEM_PYBIND=ON
#   -DPython_EXECUTABLE=<your venv python>

find_package(Python 3.10 COMPONENTS Interpreter Development.Module REQUIRED)

include(FetchContent)
FetchContent_Declare(
    nanobind
    GIT_REPOSITORY https://github.com/wjakob/nanobind.git
    GIT_TAG        v2.4.0
)
FetchContent_MakeAvailable(nanobind)

# -- bridge: a C++20 MODULE UNIT that imports qchem and exposes the flat C ABI ---
add_library(qchem_bridge STATIC)
target_sources(qchem_bridge PUBLIC FILE_SET bridge_mod TYPE CXX_MODULES FILES qchem_bridge.cpp)
set_target_properties(qchem_bridge PROPERTIES
    CXX_STANDARD 23
    POSITION_INDEPENDENT_CODE ON)
target_compile_options    (qchem_bridge PRIVATE ${CXX_COMMON_COMPILE_OPTIONS})
target_compile_definitions(qchem_bridge PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
target_include_directories(qchem_bridge PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})   # qcb_api.h
target_include_directories(qchem_bridge PRIVATE
    ${QCHEM_JSON_INCLUDE})  # nlohmann/json.hpp (in the GMF)
# Linking the qchem aggregate pulls every qc* lib AND their CXX_MODULES file-sets.
target_link_libraries(qchem_bridge PUBLIC qchem)

# -- nanobind module: pure POD header, no qchem modules -------------------------
# NOSTRIP: the NaN trap's popup names function, file and line, so the debug names are kept, but in a file of their own beside the module
# (qchem_py....so.debug, found through the module's debug link).  Measured 2026-12-30: module 26 MB + names 64 MB (zstd), 3.3 s per link;
# in one file it was 252 MB.  Without the .debug file everything works and the place reads "could not be named".
nanobind_add_module(qchem_py NOSTRIP qchem_py.cpp)
add_custom_command(TARGET qchem_py POST_BUILD VERBATIM
    COMMAND ${CMAKE_OBJCOPY} --only-keep-debug --compress-debug-sections=zstd $<TARGET_FILE:qchem_py> $<TARGET_FILE:qchem_py>.debug
    COMMAND ${CMAKE_OBJCOPY} --strip-unneeded --add-gnu-debuglink=$<TARGET_FILE:qchem_py>.debug $<TARGET_FILE:qchem_py>)
set_target_properties(qchem_py PROPERTIES CXX_STANDARD 23)
target_link_libraries(qchem_py PRIVATE qchem_bridge)

# -- the fatal NaN trap for a Python process of our own (the GUI's one process per calculation): preloaded, beside the module --
add_library(qcFPTrapPreload SHARED ../src/Common/FPTrapArm/FPTrapArm.C ../src/Common/FPTrapArm/FPTrapKind.C)
set_target_properties(qcFPTrapPreload PROPERTIES CXX_STANDARD 23 CXX_MODULE_STD OFF CXX_SCAN_FOR_MODULES OFF CXX_VISIBILITY_PRESET hidden
    LIBRARY_OUTPUT_DIRECTORY $<TARGET_FILE_DIR:qchem_py>)
target_compile_definitions(qcFPTrapPreload PRIVATE QCHEM_FPTRAP_PRELOAD)
add_dependencies(qchem_py qcFPTrapPreload)

# -- the binding's own tests: plain unittest, against the module this tree built (qchem_py is not in allTests: build it first) --
add_test(NAME Pybind.CellMatrices COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cell_matrices.py)
set_tests_properties(Pybind.CellMatrices PROPERTIES ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:qchem_py>")
add_test(NAME Pybind.FatalNaNTrap COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_fatal_nan_trap.py)
set_tests_properties(Pybind.FatalNaNTrap PROPERTIES ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:qchem_py>")
add_test(NAME Pybind.NaNTrap COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_nan_trap.py)
set_tests_properties(Pybind.NaNTrap PROPERTIES ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:qchem_py>")
