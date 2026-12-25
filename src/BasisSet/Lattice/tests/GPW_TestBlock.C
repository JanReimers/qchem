// File: BasisSet/Lattice/tests/GPW_TestBlock.C  A bare GPW block WITH the raster ladder its fits come from (unit tests only).
//
// Since GridOwnershipDesign S4c step 3 a production GPW block holds NO ladder: every collocation reads the ladder its fit carries, and the
// block's own fit factories throw (only the whole set holds the point's ladder).  A unit test that builds one bare block is its own point,
// so this fixture builds the ladder beside the block, from the same settings the old bare constructor took, and answers the conveniences the
// tests used to ask the block for: its density grid, its levels, the no-arg 3-centre tensors, the local-PP sweep and the integrate-back on
// that ladder, and fits made over it.  Tests may cheat; a production caller asks the whole set (GPW_BasisSet) instead.
module;
export module qchem.Tests.GPW_TestBlock;
import std.compat;
export import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;        // tGPW_IBS (the block under test)
export import qchem.BasisSet.Gaussian.Lattice.GpwRasterFit;   // MakeGpwDensityFit / MakeGpwVxcFit: fits that carry the ladder
export import qchem.BasisSet.Gaussian.Lattice.GPW_Evaluator;  // GPW_Evaluator (the evaluator conveniences below forward to it)
export import qchem.BasisSet.Gaussian.Lattice.RasterLadder;   // GpwRasterLadder / MakeRasterLadder
import qchem.Symmetry.Factory;                                // BlochFactory (the BZ-index constructors)
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;          // StreamFold (the full constructor's fold param)
import qchem.BasisSet.Gaussian.Lattice.LatticeScreener;       // LatticeScreener (the full constructor's screener)

export namespace qchem::tests::gpw
{
using BasisSet::Gaussian::GpwRasterLadder;
using BasisSet::Gaussian::GPW_Evaluator;
using BasisSet::Gaussian::CellImages;
using BasisSet::Gaussian::GPWTolerances;
using BasisSet::Gaussian::RasterLevels;
using BasisSet::PlaneWave::RasterFields;

//! \brief A bare GPW block and the ladder its fits come from (the block is its own point).
template <class T> class tGpwTestBlock : public BasisSet::Gaussian::tGPW_IBS<T>
{
    using Base=BasisSet::Gaussian::tGPW_IBS<T>;
public:
    //! The old bare signature: the block, and its point's ladder at \a densityEcut (\f$<0\f$ AUTO floor, \f$0\f$ DFT tier off, \f$>0\f$ Ha).
    tGpwTestBlock(const std::shared_ptr<BasisSet::BasisCache>& cache, const UnitCell& cell, std::shared_ptr<const qcMesh::MeshMaker> meshMaker,
                  const sym_t& irrep, std::shared_ptr<const BasisSet::Real_BS> mol, std::shared_ptr<qcMesh::RasterGridRegistry> grids,
                  double densityEcut=0.0, CellImages images=CellImages::Periodic, double cutoffFactor=2.0, double ladderFactor=4.0,
                  RasterFields rasterFields=RasterFields::HartreeXC, const GPWTolerances& tol={})
        : Base(cache, cell, std::move(meshMaker), irrep, mol, grids, images, cutoffFactor, ladderFactor, rasterFields, tol)
        , itsLadder(BasisSet::Gaussian::MakeRasterLadder(cell, *mol, {.densityEcut=densityEcut, .cutoffFactor=cutoffFactor, .ladderFactor=ladderFactor,
                                                                      .rasterFields=rasterFields, .tol=tol}, grids))
    {}
    //! The same, the Bloch irrep from BZ-grid indices (\c BlochFactory(N,kIndex)).
    tGpwTestBlock(const std::shared_ptr<BasisSet::BasisCache>& cache, const UnitCell& cell, std::shared_ptr<const qcMesh::MeshMaker> meshMaker,
                  const ivec3_t& N, const ivec3_t& kIndex, std::shared_ptr<const BasisSet::Real_BS> mol,
                  std::shared_ptr<qcMesh::RasterGridRegistry> grids, double densityEcut=0.0, CellImages images=CellImages::Periodic,
                  double cutoffFactor=2.0, double ladderFactor=4.0, RasterFields rasterFields=RasterFields::HartreeXC, const GPWTolerances& tol={})
        : tGpwTestBlock(cache, cell, std::move(meshMaker), Symmetry::BlochFactory(N,kIndex), std::move(mol), std::move(grids), densityEcut, images,
                        cutoffFactor, ladderFactor, rasterFields, tol)
    {}
    //! A twin over ANOTHER block's ladder (the real / complex twins a whole set would build on one point): the ladder's settings and registry.
    tGpwTestBlock(const std::shared_ptr<BasisSet::BasisCache>& cache, const UnitCell& cell, std::shared_ptr<const qcMesh::MeshMaker> meshMaker,
                  const ivec3_t& N, const ivec3_t& kIndex, std::shared_ptr<const BasisSet::Real_BS> mol, std::shared_ptr<const GpwRasterLadder> ladder,
                  std::shared_ptr<qcMesh::RasterGridRegistry> grids=std::make_shared<qcMesh::RasterGridRegistry>())
        : Base(cache, cell, std::move(meshMaker), Symmetry::BlochFactory(N,kIndex), std::move(mol), std::move(grids), CellImages::Periodic,
               ladder->Inputs().cutoffFactor, ladder->Inputs().ladderFactor, ladder->Inputs().rasterFields, ladder->Inputs().tol)
        , itsLadder(std::move(ladder))
    {}

    //! The production block's full signature, over a ladder the test built (its screener, fold, group and tolerances stated).
    tGpwTestBlock(const std::shared_ptr<BasisSet::BasisCache>& cache, const UnitCell& cell, std::shared_ptr<const qcMesh::MeshMaker> meshMaker,
                  const sym_t& irrep, std::shared_ptr<const BasisSet::Real_BS> mol, std::shared_ptr<const GpwRasterLadder> ladder,
                  std::shared_ptr<const BasisSet::Gaussian::LatticeScreener> screener, std::shared_ptr<const BasisSet::Gaussian::StreamFold> streamFold,
                  CellImages images=CellImages::Periodic, std::shared_ptr<const Symmetry::StarGroup> group=nullptr, const GPWTolerances& tol={})
        : Base(cache, cell, std::move(meshMaker), irrep, std::move(mol),
               BasisSet::Gaussian::GpwFallbackRaster{.grids=std::make_shared<qcMesh::RasterGridRegistry>(), .cutoffFactor=ladder->Inputs().cutoffFactor,
                                                     .ladderFactor=ladder->Inputs().ladderFactor, .rasterFields=ladder->Inputs().rasterFields},
               std::move(screener), std::move(streamFold), images, std::move(group), tol)
        , itsLadder(std::move(ladder))
    {}

    //! The point's ladder (what the old block held).
    const std::shared_ptr<const GpwRasterLadder>& RasterLadder() const [[clang::lifetimebound]] {return itsLadder;}
    const BasisSet::PlaneWave::PW_Grid_Evaluator& DensityGrid() const [[clang::lifetimebound]] {return *itsLadder->DensityGrid();}
    const RasterLevels& Levels() const [[clang::lifetimebound]] {return itsLadder->Levels();}

    //! The 3-centre tensors over the ladder's own density grid.
    using GPW_Evaluator::Repulsion3CTensor;
    using GPW_Evaluator::Overlap3CTensor;
    PairProjection<dcmplx> Repulsion3CTensor() const {return GPW_Evaluator::Repulsion3CTensor(itsLadder->DensityGrid(), *itsLadder);}
    PairProjection<dcmplx> Overlap3CTensor  () const {return GPW_Evaluator::Overlap3CTensor  (itsLadder->DensityGrid(), *itsLadder);}
    //! The integrate-back and the local-PP sweep on the ladder's levels (every range: the old block swept them all on its own ladder).
    using GPW_Evaluator::OverlapMatrix;
    chmat_t OverlapMatrix(const std::function<dcmplx(const ivec3_t&)>& Vtilde) const {return GPW_Evaluator::OverlapMatrix(Vtilde, itsLadder->Levels());}
    using GPW_Evaluator::MakeLocalPP;
    chmat_t MakeLocalPP(const Structure* cl, const BasisSet::SpeciesRadialField& loc, BasisSet::FieldRange part=BasisSet::FieldRange::Full) const
    {return GPW_Evaluator::MakeLocalPP(cl, loc, itsLadder->Levels(), part);}

    //! Fits over the ladder (the production block's factories throw: S4c step 3).
    virtual BasisSet::cFIT_CD_ABS* CreateCDFitBasisSet(const Structure*, const BasisSet::FitRecipe_CD& recipe) const override
    {return BasisSet::Gaussian::MakeGpwDensityFit(itsLadder, recipe, "tGpwTestBlock::CreateCDFitBasisSet");}
    virtual BasisSet::cFIT_SF_ABS* CreateVxcFitBasisSet(const Structure*, const BasisSet::FitRecipe_Vxc& recipe) const override
    {return BasisSet::Gaussian::MakeGpwVxcFit(itsLadder, recipe, "tGpwTestBlock::CreateVxcFitBasisSet");}

private:
    std::shared_ptr<const GpwRasterLadder> itsLadder;
};

using GpwTestBlock=tGpwTestBlock<dcmplx>;

} //namespace
