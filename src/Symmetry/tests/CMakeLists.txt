# Tests for qcSymmetry

add_executable(UTSymmetry ../../Common/tests/gtestmain.C
   SymQN.C
   M_PointGroup.C 
   M_CartesianRep.C
   M_SphericalRep.C
   LMultipletRepUT.C
   IrrepColumnsUT.C         # up from a block and down again, with several partners
   IrrepBlocksUT.C          # functions sorted into partners and blocks, of molecules and of a crystal
   PointGroupIrrepsUT.C     # the irreps of 40 groups by name
   AnalyticSeedUT.C         # the functions of a basis as the symmetry sees them: the numbering, and the refusals
   SortingGroupUT.C         # the group that sorts a molecule's functions, its axes, its refusals and its blocks
   OperationOnFunctionsUT.C   # a representation matrix against the functions it moves, of a molecule and of a crystal
   L_SpaceGroup.C
   L_Fold.C
   PointIndexUT.C       # the nearest point of a set, against a look at every point
   AngularCouplingUT.C        # the angular factors asked of two labels: closed and listed m, the refusals
   AngularIntegralsUT.C       # the non-relativistic factors
   RelAngularIntegralsUT.C    # the 3j symbols and the relativistic factors
   ListedOperationsUT.C   # the operations a file lists: the notation, the places of an atom, the centring, and the comparison with a crystal's own
   L_BandPathHPKOT.C    # the HPKOT band path on known cells: Si cF2 = the fcc preset, rutile tP1 and hcp hP2 in permuted cells, a triclinic aP (2026-12-11)
   G_Group.C            # the Group face: Contains / Intersect, the continuous-family table, T(L1) ∩ T(L2) (Group-face step 1)
   IsotypicDecompositionUT.C   # a rep's irreps, projectors, branching, labelling (V1.40, moved from UTHamiltonian ManifoldSymmetry.*)
   RepresentationUT.C   # Representation<T> + the spin-pair projector on hand-built reps (V-BS-SYMMETRY S3)
   FaceMissingQN.C      # R4 gate: a QN accessor asked of another family's label is a FaceMissing naming it (lane G 2026-12-12)
   StructureSymmetryUT.C      # one object behind two faces: found groups pass whole, and what is no group is refused
   SymmetryRelatedAtomsUT.C   # each atom's image, orbits, site rotations, averages, and the refusals
   SymmetryRelatedPointsUT.C  # the points of a mesh in sets, and the means over them against the sums over the whole group
   SymmetryRelatedOrbitalsUT.C   # the blocks of a crystal's orbitals under its operations, flips included, and a group of measured operations
   SymmetryRelatedPairsUT.C      # the pairs of functions in stars, against the sums over the whole group
   SymmetricMovesUT.C   # the displacements and strains that keep the symmetry, against the group averages
   SymmetryAxesUT.C     # a molecule's perpendicular axes, sharpened on the atoms, and the refusals
   StarTableUT.C        # the cached star table against the per-op averages it replaces (lane B star-table landing)
   LabelsUT.C           # the angular and spin display labels, moved from qcCommon's qchem.Strings (qcCommon review 2026-12-22)
   BlockedMatrixUT.C    # tBlockedMatrix / BlockedMatrix: blocks by irrep, ReadOnly shares, whole-run sums (V-BLOCKED-MATRIX step A)
)

target_compile_definitions(UTSymmetry PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTSymmetry PROPERTY CXX_STANDARD 23)

target_include_directories(UTSymmetry PRIVATE
    # ${QCHEM_BLAZE_DIR}
    # ${QCHEM_JSON_INCLUDE}
    # ${QCHEM_TABULATE_INCLUDE}
    ${QCHEM_GTEST_INCLUDE}
)

target_link_libraries(UTSymmetry PRIVATE qcSymmetry qcTesting gtest)

qchem_discover_tests(UTSymmetry)
