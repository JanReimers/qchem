# One small program per module, shown on that module's Doxygen page (\include Symmetry/examples/<file>.C) and run by ctest as Example.qcSymmetry.<file>.
qchem_add_examples(qcSymmetry
    Symmetry Spin Factory Irrep Orbital Spherical SelectionRule BlockedMatrix
    SymOp StructureSymmetry SymmetryRelatedAtoms SymmetryRelatedPoints SymmetricMoves Group Representation StarGroup Imposition IsotypicDecomposition
    PointGroup CharacterTable AbelianGroup SymmetryAxes MoleculeIrrep LMultipletRep CartesianRep SphericalRep OperationRep SALC
    SpaceGroup Fold IBZMesh BlochQN BlochOperationRep CrystalIdentifier BandPathHPKOT)
