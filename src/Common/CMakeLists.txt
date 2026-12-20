# hand make std.pcm:
#   clang++-20 -std=c++23 -stdlib=libc++     -Wno-reserved-identifier -Wno-reserved-module-identifier     --precompile -o std.pcm /usr/lib/llvm-20/share/libc++/v1/std.cppm
# qcCommon: the non-math residue (pure utility/data).  All math lives in qcMath now (../Math).
add_library(qcCommon)
target_sources(qcCommon PRIVATE  Imp/FaceMissing.C Imp/PeriodicTable.C Imp/Reporting.C Imp/Parallel.C Imp/Diagnostics.C Imp/Environment.C Imp/RunPolicy.C Imp/HDF5.C Imp/SCFCap.C Imp/RunControl.C Imp/Strings.C Imp/Climb.C Imp/FPTrap.C)
# The NaN trap is ARMED only in a QCHEM_FPTRAP tree: the macro reaches the one TU that decides it (root CMakeLists, QCHEM_FPTRAP).
if(QCHEM_FPTRAP)
    set_source_files_properties(Imp/FPTrap.C PROPERTIES COMPILE_DEFINITIONS QCHEM_FPTRAP)
endif()
target_sources(qcCommon PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    PeriodicTable.C
    Iterators.C
    Outcome.C
    FaceMissing.C                         # RequireFace<To>(from, who, context): the checked cross-cast and its typed exception
    stl_io.C
    stream.C
    Strings.C
    Json.C                                # the ONE owner of nlohmann/json (BlazeCore.C pattern)
    Reporting.C
    Parallel.C
    Diagnostics.C
    Environment.C
    RunPolicy.C
    HDF5.C
    SCFCap.C
    RunControl.C                          # commands to a running calculation: stop, save-and-stop, checkpoint, threads
    Accuracy.C
    HandOff.C
    SlotMap.C
    Climb.C                               # the ONE climb engine: a pilot's grid ladders to eps at a fixed D (V-PILOT-CLIMB)
    NanMax.C                              # a max that propagates a NaN: every max-error gate (CleanCode D-NAN-SWALLOW-GATE)
    FPTrap.C                              # the NaN trap: FE_INVALID armed by the mains in a QCHEM_FPTRAP tree (doc/Records/FPTrap.md)
    InstanceToken.C                       # an object's instance identity: a never-reused serial + a weak handle (IntegralCacheOwnershipPlan §3b)
    )

set_property(TARGET qcCommon PROPERTY CXX_STANDARD 23)
target_compile_definitions(qcCommon PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
target_compile_definitions(qcCommon PUBLIC ${CommonDataPath})

target_include_directories(qcCommon PRIVATE
    ${QCHEM_JSON_INCLUDE}   # PeriodicTable JSON
    ${QCHEM_TABULATE_INCLUDE}       # Strings (table formatting)
)
# openblas: PinBlasToOneThread (qchem.Parallel) calls openblas_set_num_threads.  PRIVATE -- the
# dependency is one call inside this library, not part of its interface.  Naming the DSO here is
# deliberate: if the system BLAS is ever swapped back to netlib, THIS link fails loudly instead of
# the pin silently disappearing (which is how it was lost once already, in the 2026-08 machine
# migration -- see the rationale on the declaration).
target_link_libraries(qcCommon PRIVATE openblas)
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
target_include_directories(qcCommon PRIVATE ${HDF5_SERIAL_INCLUDE})
target_link_libraries(qcCommon PRIVATE ${HDF5_SERIAL_LIB})

add_subdirectory(tests)