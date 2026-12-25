# Tests for qcStructure

add_executable(UTStructure ../../Common/tests/gtestmain.C
    StructureTests.C
    MolecularMeshTests.C
    SymmetrizeMeshUT.C
    BeckeMeshUT.C
    BravaisUT.C
    SiteGroupsUT.C      # SiteRotations vs SiteEnvironmentRotations on MnO AFM-II and diamond (+U increment 2, 2026-09-21)
    StructureDataUT.C   # qchem.StructureData (D-STRUCTDATA)
    CrystalFilesUT.C    # qchem.CrystalFiles: the import/export translators (round trips, a COD CIF, the refusals)
    LatticeSumsUT.C     # SumAroundSite / SumOverReciprocalLattice by Poisson summation (lane H 2026-11-27)
    ImpositionUT.C      # ResolveImposition: the run's symmetry policy (V-BS-SYMMETRY S1)
    PointSamplingUT.C   # the point set chooses how a Fourier series is sampled on it (the rho-tilde sampler)
    CacheKeysUT.C       # a cache key is exact, never a printed double (KeyString, Structure::ID; 2026-11-12)
    StructureSaveUT.C   # Structure::Save: each kind writes itself into a saved state (user ruling 2026-12-25)
    StructureSymmetryUT.C   # Structure::MakeSymmetry: each kind issues its own Group (Group face step 2)
    SymmetrySnapUT.C    # SnapToSpaceGroup: a cell moved onto its space group's exact geometry (user ruling 2026-11-30)
    SitePartitionUT.C   # the structure's site partition at any point: the uniform raster's site moments (2026-11-28)
)

target_compile_definitions(UTStructure PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS} STRUCTURE_TEST_DATA="${CMAKE_CURRENT_SOURCE_DIR}/data")
set_property(TARGET UTStructure PROPERTY CXX_STANDARD 23)

target_include_directories(UTStructure PRIVATE
    # ${QCHEM_BLAZE_DIR}
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_GTEST_INCLUDE}
    # ${QCHEM_TABULATE_INCLUDE}
)

target_link_libraries(UTStructure PRIVATE qcStructure qcMesh qcTesting gtest)

qchem_discover_tests(UTStructure)
