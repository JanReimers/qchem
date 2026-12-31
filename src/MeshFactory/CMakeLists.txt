# qcMeshFactory: the meshes built over a structure's atoms (user ruling 2026-12-30, doc/SymmetryGroupTheory.md C2: "give lane B the four-library arrangement as the target").
add_library(qcMeshFactory)
target_sources(qcMeshFactory PRIVATE
    Imp/Maker.C
    Imp/MeshFactory.C
    Imp/SitePartition.C
    Imp/SymmetrizeMesh.C
    Internal/Imp/AtomCentred.C
    Internal/Imp/InvariantMolecularMesh.C
    Internal/Imp/MeshPlaneWaveOrtho.C
    Internal/Imp/MolecularMesh.C
    Internal/Imp/PartitionWeightMemo.C
    Internal/Imp/PeriodicBeckeMesh.C
    Internal/Imp/SiteAngularSets.C
    )
target_sources(qcMeshFactory PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    Maker.C            # qchem.MeshFactory.Maker: the abstract mesh maker, what a client holds
    MeshFactory.C      # qchem.MeshFactory: MakeMesh per concrete structure + StructureMeshMaker<S>
    SymmetrizeMesh.C   # qchem.MeshFactory.SymmetrizeMesh: a mesh made invariant, and the invariant angular rules
    Internal/AtomCentred.C
    Internal/InvariantMolecularMesh.C
    Internal/MeshPlaneWaveOrtho.C
    Internal/MolecularMesh.C
    Internal/PartitionWeightMemo.C
    Internal/PeriodicBeckeMesh.C
    Internal/SiteAngularSets.C
    )
target_include_directories(qcMeshFactory SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
set_property(TARGET qcMeshFactory PROPERTY CXX_STANDARD 23)
target_compile_definitions(qcMeshFactory PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
target_link_libraries(qcMeshFactory PUBLIC qcStructure qcMesh qcSymmetry qcMath qcCommon)

add_subdirectory(tests)
