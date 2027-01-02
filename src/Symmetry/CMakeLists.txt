add_library(qcSymmetry)
target_sources(qcSymmetry PRIVATE
    # --- root: shared sym_t spine ---
    Imp/Symmetry.C
    Imp/SymOp.C
    Imp/Irrep.C
    Internal/Imp/Labels.C # the angular labels (l letter, j, superscripts), moved from qcCommon's qchem.Strings
    Imp/BlockedMatrix.C   # BlockedMatrix's both-scalar questions (V-BLOCKED-MATRIX step A)
    Imp/Orbital_QNs.C
    Imp/Factory.C
    Internal/Imp/Unit.C
    Internal/Imp/Generator.C
    Imp/OperationsOf.C           # the list of a group's operations, for one reader (scripts/audit-operations-of)
    Imp/StructureSymmetry.C      # a structure's group with its atoms: the images, the averages, the moves that keep the symmetry
    Imp/SymmetryRelatedAtoms.C   # the mean of one expansion in spherical harmonics per atom
    Imp/SymmetryRelatedPoints.C  # the means over the points a group takes into each other
    Imp/SymmetryRelatedOrbitals.C  # which block of orbitals an operation takes a block to, and its matrix
    Imp/SymmetryRelatedPairs.C     # the pairs of a crystal's functions in stars, and the matrices over them
    Imp/PointIndex.C   # the nearest point of a set, through a sparse grid of buckets
    Imp/StarGroup.C    # the G-space requests (CountGStars, EvaluateOnGStars)
    Imp/AnalyticSeed.C   # the seed that holds its answers, and the numbering of a list's functions
    Imp/Representation.C  # the stabiliser, and the images over plane waves
    Imp/SpinPairGroup.C   # the mean of the two spins' density matrices
    Imp/IrrepColumns.C           # the sums over an irrep's partners
    Imp/IrrepBlocks.C            # the irreps in a list of matrices, and functions sorted by them
    Imp/IsotypicDecomposition.C   # irreps by clustering, isotypic projectors, branching (V1.40, from Hubbard's ManifoldSymmetry)
    Imp/Group.C        # the Group face: realizations, factories, the intersection table (Group-face step 1)
    # --- Atom/ ---
    Atom/Imp/Spherical.C
    Atom/Imp/AngularCoupling.C         # the angular factors of the repulsion between two levels
    Atom/Internal/Imp/Wigner3j.C
    Atom/Internal/Imp/RelWigner3j.C
    Atom/Internal/Imp/AngularIntegrals.C
    Atom/Internal/Imp/RelAngularIntegrals.C
    Atom/Internal/Imp/SphericalQNs.C   # merged: was Yl.C + Ylm.C + Okmj.C (all impl units of one module)
    # --- Molecule/ ---
    Molecule/Imp/Irrep.C
    Molecule/Imp/LMultipletRep.C
    Molecule/Internal/Imp/LMultipletRep.C
    Molecule/Internal/Imp/PointGroup.C   # the search for a molecule's operations
    Molecule/Imp/OperationRep.C
    Molecule/Imp/SymmetryAxes.C
    Molecule/Internal/Imp/PointGroupIrreps.C   # every irrep of a point group, with its usual name
    Molecule/Imp/SortingGroup.C   # the group that sorts a molecule's functions
    # --- Lattice_3D/ ---
    Lattice_3D/Imp/BlochQN.C
    Lattice_3D/Internal/Imp/SpaceGroup.C   # the search for a crystal's operations
    Lattice_3D/Imp/IBZMesh.C
    Lattice_3D/Internal/Imp/Fold.C
    Lattice_3D/Internal/Imp/BZReduction.C
    Lattice_3D/Imp/BlochOperationRep.C
    Lattice_3D/Imp/CrystalIdentifier.C   # the identify-and-standardize face's own implementation and shared pieces
    Lattice_3D/Imp/ListedOperations.C      # the operations that a file lists, as text
    Lattice_3D/Imp/SpglibIdentifier.C    # spglib behind the face: the ONLY file that includes spglib.h (user's shape 2026-12-11)
    Lattice_3D/Imp/BandPathHPKOT.C       # the HPKOT band path (Hinuma et al. 2017), seekpath's tables keyed on the face's identity
    )
target_sources(qcSymmetry PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    # --- root: shared sym_t spine ---
    Spin.C
    Internal/Labels.C  # the angular labels: LLabel, JLabel, Superscript (moved from qcCommon's qchem.Strings, 2026-12-22)
    SymOp.C
    AnalyticSeed.C     # functions on one centre that turn among themselves, as the symmetry sees them
    Representation.C   # Representation<T>: Image / AdjointImage, Identity / Dense / Monomial (V-BS-SYMMETRY S3)
    IrrepColumns.C            # one block's functions, for every partner
    IrrepBlocks.C             # the irreps in a list of matrices, and functions sorted by them
    IsotypicDecomposition.C   # a rep's irreps, projectors and branching against a parent group (V1.40)
    Group.C            # the Group face (Group-face note, step 1)
    SymmetryRelatedAtoms.C   # the face: which atom each operation takes each atom to (SymmetryClientsPlan cases 1, 2)
    SymmetricMoves.C         # the face: the displacements and strains that keep the symmetry (SymmetryClientsPlan case 3)
    PointIndex.C       # the nearest point of a set
    SymmetryRelatedPoints.C  # a mesh's points, sorted into sets, and the means over them
    SymmetryRelatedOrbitals.C  # the same for the blocks of a crystal's orbitals, and the face that gives their matrices
    SymmetryRelatedPairs.C     # the same for the products of two functions of its basis
    OperationsOf.C           # the list of a group's operations, for one reader (scripts/audit-operations-of)
    StructureSymmetry.C      # a structure's group with its atoms: both faces, and its makers
    StarGroup.C        # StarGroup + StarField: the density star-average (V-SYM-SEQUESTER-OPS, first piece)
    SpinPairGroup.C    # averages the density matrices of the two spins
    Imposition.C       # SymmetryImposition: what a run imposes (V-BS-SYMMETRY S3)
    Symmetry.C
    SelectionRule.C
    Irrep.C
    BlockedMatrix.C    # tBlockedMatrix<T> / BlockedMatrix: an Irrep-keyed block of ReadOnly shares (V-BLOCKED-MATRIX, ruled 2026-12-12)
    Orbital_QNs.C
    Factory.C
    Internal/Unit.C       # UnitQN, which UnitFactory makes
    Internal/Generator.C  # one operation or a family of them, as groups compare them
    # --- Atom/ ---
    Atom/Spherical.C
    Atom/AngularCoupling.C          # the angular factors of the repulsion between two levels
    Atom/Internal/SphericalQNs.C
    Atom/Internal/Wigner3j.C        # whole and half-integer angular momenta, from one formula
    Atom/Internal/RelWigner3j.C     # the same, asked with kappa
    Atom/Internal/AngularIntegrals.C
    Atom/Internal/RelAngularIntegrals.C
    # --- Molecule/ ---
    Molecule/Irrep.C
    Molecule/LMultipletRep.C
    Molecule/Internal/LMultipletRep.C   # the two kinds of functions
    Molecule/Internal/PointGroup.C      # the search for a molecule's operations
    Molecule/OperationRep.C
    Molecule/SymmetryAxes.C
    Molecule/Internal/PointGroupIrreps.C
    Molecule/SortingGroup.C
    # --- Lattice_3D/ ---
    Lattice_3D/BlochQN.C
    Lattice_3D/Internal/SpaceGroup.C   # the search for a crystal's operations
    Lattice_3D/IBZMesh.C
    Lattice_3D/Internal/Fold.C   # sorts points into stars
    Lattice_3D/Internal/BZReduction.C
    Lattice_3D/BlochOperationRep.C
    Lattice_3D/CrystalIdentifier.C
    Lattice_3D/ListedOperations.C   # the operations that a file lists, as text
    Lattice_3D/BandPathHPKOT.C
    )

target_compile_definitions(qcSymmetry PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
target_include_directories(qcSymmetry PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(qcSymmetry PRIVATE qchem_spglib)   # spglib, behind the CrystalIdentifier face (root CMakeLists: QCHEM_SPGLIB_PIN); PRIVATE: its header stays in Imp/SpglibIdentifier.C
target_include_directories(qcSymmetry SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
# This linker association is required in order for cmake/gcc to find .gcm binaru module  interfact (BMI) files!!!!!
target_link_libraries(qcSymmetry PUBLIC qcMath qcCommon)
set_property(TARGET qcSymmetry PROPERTY CXX_STANDARD 23)

add_subdirectory(tests)
add_subdirectory(examples)
