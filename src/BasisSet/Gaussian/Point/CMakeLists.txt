# src/BasisSet/Gaussian/Point — the G = P (point-group) tier of the Gaussian engine: the molecular IBS
# mixins, PG_Spherical / PG_LibCint, the SALC container, the factory and the basis-file readers.
# Modules: qchem.BasisSet.Gaussian.Point.*  (must not import a lattice -- plan step 3 audit).
# PG_Cart is NOT here: it is the family's raw AO block, the G=1 SEED both constructions act on from outside
# (SALC induces it to P here; GPW Bloch-sums it to T in ../Lattice), so it carries no G tag -- ../PG_Cart.
target_sources(qcGaussian_BS PRIVATE
    Imp/Factory.C
    Imp/IrrepBasisSet.C   # the blocks ask their engine
    Imp/SymmetryAdaptedBasisSet.C
    Imp/BasisFiles.C
    Readers/Imp/Gaussian94.C
    Readers/Imp/Gaussian94Import.C
    Imp/LMultipletTrim.C
    Imp/Reader.C         # ReadContractions: the one shell loop, and its basis.elements report rows
)
target_sources(qcGaussian_BS PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    Factory.C
    SymmetryAdaptedBasisSet.C
    IrrepBasisSet.C
    BasisFiles.C
    Reader.C
    Readers/Gaussian94.C
    Readers/Gaussian94Import.C   # a Gaussian94 basis from outside (the Basis Set Exchange) -> the BasisSetData layout
    LMultipletTrim.C          # the vet-stage basis trim (pin 22): a value + a Reader decorator
)
add_subdirectory(PG_Spherical)
add_subdirectory(PG_LibCint)
