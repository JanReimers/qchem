# qcState: what an object writes to keep its state, and where it reads it back (doc/StateSinkDesign.md; user ruling 2026-12-23,
# placement (b): "a new library qcState, and qchem.HDF5 moves into it from qcCommon").
#   - qchem.StateSink          : the abstract faces StateSink (write) and StateSource (read); a FORMAT is a driver
#   - qchem.StateSink.HDF5     : the HDF5 driver (the saved-state file)
#   - qchem.StateSink.Memory   : the in-memory driver (unit tests, a state kept in RAM)
#   - qchem.HDF5               : the thin RAII carrier over the serial HDF5 C library the HDF5 driver writes through
# It links qcMath (the faces' Blaze types) and qcCommon (Outcome) only: every library with a state to save sits above it.
add_library(qcState)
target_sources(qcState PRIVATE Imp/HDF5.C Imp/StateSinkHDF5.C Imp/StateSinkMemory.C)
target_sources(qcState PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    StateSink.C
    StateSinkHDF5.C
    StateSinkMemory.C
    HDF5.C
)
set_property(TARGET qcState PROPERTY CXX_STANDARD 23)
target_include_directories(qcState SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_compile_definitions(qcState PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
target_link_libraries(qcState PUBLIC qcMath qcCommon)
# qchem.HDF5 (the saved-SCF-state carrier, CK-1): the SERIAL HDF5 C library, named explicitly -- this box
# also carries the OpenMPI build (libhdf5_openmpi), which FindHDF5 can pick up instead, and an MPI-linked
# HDF5 inside a serial program is the singleton-init hang waiting to happen (CLAUDE.md, oracle codes).
find_path(HDF5_SERIAL_INCLUDE hdf5.h PATHS /usr/include/hdf5/serial NO_DEFAULT_PATH)
find_library(HDF5_SERIAL_LIB NAMES hdf5_serial)
if(NOT HDF5_SERIAL_INCLUDE OR NOT HDF5_SERIAL_LIB)
    message(FATAL_ERROR "qchem.HDF5 (saved SCF states) needs the SERIAL HDF5 C library: hdf5.h under /usr/include/hdf5/serial "
        "('${HDF5_SERIAL_INCLUDE}') and libhdf5_serial ('${HDF5_SERIAL_LIB}').\n"
        "-- To fix this, please install it (Debian/Ubuntu: libhdf5-dev) and reconfigure, or state -DHDF5_SERIAL_INCLUDE=<dir> "
        "-DHDF5_SERIAL_LIB=<libhdf5_serial.so>.")
endif()
target_include_directories(qcState PRIVATE ${HDF5_SERIAL_INCLUDE})
target_link_libraries(qcState PRIVATE ${HDF5_SERIAL_LIB})
add_subdirectory(tests)
