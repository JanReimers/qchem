add_library(qcMesh)
# Module implementation units (no module interface; not part of the BMI file set).
target_sources(qcMesh PRIVATE
    Imp/Mesh.C
    Imp/Recipe.C
    Imp/BeckeClimb.C
    Imp/XCPolicy.C
    Imp/SiteMultipoles.C
    Imp/SitePartition.C
    Imp/RasterGrid.C
    Internal/MHLRadialMesh.C
    Internal/LogRadialMesh.C
    Internal/LinearRadialMesh.C
    Internal/DE2RadialMesh.C
    Internal/RadialFactory.C
    Internal/LebedevAngularMesh.C
    Internal/GaussLegendreAngularMesh.C
    Internal/AngularFactory.C
    Internal/FoldedMesh.C
    Internal/CoulombOperatorFactory.C
    Internal/Imp/RadialPoissonCoulomb.C
    Internal/Imp/CoulombOnRepresentatives.C
    )
# Module interface units (export the BMI .gcm files other modules import).
target_sources(qcMesh PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    Mesh.C
    Recipe.C   # qchem.Mesh.Recipe: MeshParams and its kinds (V-MESH-FACTORY step 1)
    Maker.C    # qchem.Mesh.Maker: the abstract MeshMaker seam (V-MESH-FACTORY step 2)
    GaussLegendre.C
    RadialMesh.C
    AngularMesh.C
    Product.C
    Quadrature.C
    Builder.C
    XCPolicy.C
    BeckeClimb.C
    BeckePartition.C
    FoldedMesh.C
    Integrator.C
    SiteMultipoles.C
    RasterGrid.C      # qchem.Mesh.RasterGrid: a periodic cell's FFT raster as an r-grid object, and the point's registry of them (GridOwnershipDesign S3b)
    SitePartition.C   # qchem.Mesh.SitePartition: the site shares of any point set (a uniform raster's site moments)
    CoulombOperator.C
    Internal/DirectSumCoulomb.C
    Internal/RadialPoissonCoulomb.C
    )
# Flag uniformity is a BUILD CORRECTNESS requirement under C++20 modules: a .pcm and every TU that
# consumes it must agree on target features, so a lib that opts out of the common set makes any
# global ISA flag unbuildable (measured 2026-08-20).  This lib previously set NO options at all and
set_property(TARGET qcMesh PROPERTY CXX_STANDARD 23)
target_include_directories(qcMesh SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
# Linking qcCommon is also what lets cmake/gcc find its exported .gcm (BMI) files.
# qcSymmetry: FoldedMesh pairs a mesh with its orbit partition (Symmetry::Lattice_3D::Fold), which is pure
# INDEX bookkeeping -- no geometry -- so the dependency is on a partition type, not on group theory.
# qcSymmetry imports nothing from qcMesh, so this closes no cycle (checked both directions 2026-09-08).
target_link_libraries(qcMesh PUBLIC qcMath qcCommon qcSymmetry qcAutoDiff)   # qcAutoDiff: the partition weight's gradient
# BeckePartition.C differentiates its own leaf (the Becke weight) in place: the Enzyme flags ride that one file.
qchem_enzyme_sources(qcMesh BeckePartition.C)

add_subdirectory(tests)
