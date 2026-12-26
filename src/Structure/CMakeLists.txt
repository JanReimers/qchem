add_library(qcStructure) 
target_sources(qcStructure PRIVATE 
    Imp/Atom.C 
    Imp/Structure.C 
    Imp/Molecule.C 
    Imp/UnitCell.C
    Imp/MeshFactory.C
    Imp/StructureData.C
    Imp/CrystalFiles.C
    Imp/StructureReport.C
    Lattice_3D/Imp/Lattice_3D.C
    Lattice_3D/Imp/Imposition.C
    Lattice_3D/Imp/SymmetrizeMesh.C
    Lattice_3D/Imp/SymmetrySnap.C
    )
target_sources(qcStructure PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    Structure.C
    UnitCell.C
    LatticePoints.C   # qchem.LatticePoints: the lattice points of a box in a sphere (images and G vectors; V-STRUCTURE-ISP F2)
    Ewald.C
    StructureData.C   # qchem.StructureData: molecules/cells from Data/{molecules,materials}.json (D-STRUCTDATA)
    CrystalFiles.C    # qchem.CrystalFiles: CIF / POSCAR / extended xyz <-> one materials.json entry (OpenWork §2, ruled 2026-11-09)
    StructureReport.C   # qchem.Structure.Report: a structure's atoms and cell in the run report (Reporting R7)
    Lattice_3D/ReciprocalLattice.C
    Lattice_3D/KMesh.C
    Lattice_3D/Lattice_3D.C
    Lattice_3D/SymmetrizeMesh.C
    Lattice_3D/SymmetrySnap.C   # qchem.Lattice_3D.SymmetrySnap: a cell moved onto its space group's exact geometry (user ruling 2026-11-30)
    Lattice_3D/Imposition.C     # qchem.Lattice_3D.Imposition: the run's symmetry imposition (V-BS-SYMMETRY)
    MeshFactory.C               # qchem.Structure.MeshFactory: MakeMesh per concrete structure + StructureMeshMaker<S> (V-MESH-FACTORY)
    )
target_include_directories(qcStructure PRIVATE 
    ${QCHEM_JSON_INCLUDE}
)
target_include_directories(qcStructure SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
set_property(TARGET qcStructure PROPERTY CXX_STANDARD 23)
target_compile_definitions(qcStructure PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
target_compile_definitions(qcStructure PRIVATE ${StructureDataPath})
# qcSymmetry (user decision 2026-08-01, doc/SymmetryUpgradePlan.md §6a): qcStructure is where Mesh
# and Symmetry MEET without depending on each other -- the crystal owns its detected SpaceGroup
# (Lattice_3D::GetSpaceGroup) and the mesh symmetry-fold helpers (SymmetrizeMesh.C) live here.
# qcState (user ruling 2026-12-25): a structure writes itself into a saved state (Structure::Save).
target_link_libraries(qcStructure PUBLIC qcMesh qcSymmetry qcMath qcCommon qcState)

add_subdirectory(tests)