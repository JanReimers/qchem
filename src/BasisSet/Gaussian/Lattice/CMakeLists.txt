# src/BasisSet/Gaussian/Lattice — the G = T tier of the Gaussian engine: Bloch sums of the molecular
# Gaussians.  LatticeSum1E (the periodic-1E capability a PG basis realises), LatticeScreener, the spherical
# lattice view, and GPW (GPW_Evaluator + GPW_IBS: Gaussian orbitals over a plane-wave density fit -- the
# frozen family pairing of plan §5, hence qcGaussian_BS -> qcPlaneWave_BS).
# Modules: qchem.BasisSet.Gaussian.Lattice.*
target_sources(qcGaussian_BS PRIVATE
    Imp/SphericalLatticeView.C
    Imp/GPW_Evaluator.C
    Imp/GPWTolerances.C
    Imp/GPW_IBS.C
    Imp/RasterLadder.C
    Imp/LatticeScreener.C
    Imp/GPW_OrbitalCore.C
    Imp/GpwRasterFit.C
    Imp/LocalPPLongStore.C
    Imp/KernelBounds.C
    Imp/LatticeSums.C
    Imp/Collocation.C
)
target_sources(qcGaussian_BS PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    LatticeSum1E.C
    LatticeScreener.C
    ImageWalk.C          # the one enumeration of lattice images behind every Gaussian lattice sum
    KernelBounds.C       # how far a lattice sum's images reach, from a bound on its integrals
    LatticeSums.C        # the Bloch matrices, on any integral engine
    Collocation.C        # the density on the rasters and its adjoint
    GPWTolerances.C
    SphericalLatticeView.C
    GPW_Evaluator.C
    GPW_IBS.C
    CellImages.C         # the GPW lattice-image mode alone, so naming it does not import GPW_IBS (D-BUILD-BLAST)
    RasterLadder.C       # the GPW raster ladder as ONE object, shared by every block of a point (V-BS-RASTER)
    GpwRasterFit.C       # the plane-wave fit on a ladder's density grid that carries the ladder (GridOwnershipDesign S4c)
    GPW_OrbitalCore.C    # a GPW block's grid-free tables (S, T, nuclear, short, KB), owned by the block (GridOwnershipDesign S4b, S4c step 4)
    LocalPPLongStore.C   # the point's V_loc long matrices, one per distinct V_long assembly and block (GridOwnershipDesign S3)
)
target_include_directories(qcGaussian_BS SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
