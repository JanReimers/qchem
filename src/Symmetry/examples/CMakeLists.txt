# One small program per module, shown on that module's Doxygen page (\include Symmetry/examples/<file>.C) and run by ctest as Example.qcSymmetry.<file>.
qchem_add_examples(qcSymmetry
    Symmetry Spin Factory Irrep Orbital Spherical AngularCoupling SelectionRule BlockedMatrix
    SymOp StructureSymmetry OperationsOf SymmetryRelatedAtoms SymmetryRelatedPoints SymmetryRelatedOrbitals SymmetryRelatedPairs SymmetricMoves PointIndex Group Representation StarGroup SpinPairGroup Imposition IsotypicDecomposition IrrepColumns IrrepBlocks
    SortingGroup SymmetryAxes MoleculeIrrep LMultipletRep AnalyticSeed OperationRep
    IBZMesh BlochQN BlochOperationRep CrystalIdentifier ListedOperations BandPathHPKOT)
