// File: BasisSet/Imp/GSpaceDensityProjector.C  The ρ̃ projector's factory: where the concrete pairing lives.
module qchem.BasisSet.GSpaceDensityProjector;
import std.compat;
import qchem.BasisSet.Internal.GSpaceDensityProjector;   // the concrete class
import qchem.BasisSet.G_FieldEvaluator;                  // G_RasterTransform (the face the factory gathers)

namespace qchem::BasisSet
{

std::unique_ptr<PairProjector<dcmplx>> MakeGSpaceDensityProjector(const BasisSet_DFT<dcmplx>& orbitals, std::shared_ptr<const cFIT_SF_ABS> sf, std::string starAverageBucket)
{
    if (!sf) throw std::logic_error("MakeGSpaceDensityProjector: no fit basis");
    auto* rt=dynamic_cast<const G_RasterTransform*>(sf.get());   // the factory gathers the raster face of the same object
    if (!rt) throw std::logic_error("MakeGSpaceDensityProjector: the fit basis '"+sf->Name()+"' has no raster (G_RasterTransform)");
    auto ortho=RequireDiagonalMetric(sf, "MakeGSpaceDensityProjector (its projection is ρ̃ only on a diagonal metric)");
    return std::make_unique<GSpaceDensityProjector>(std::move(ortho), *rt, orbitals.Overlap3C(sf), std::move(starAverageBucket));
}

std::shared_ptr<const cFIT_SF_ABS> ProjectionFaceOf(const std::shared_ptr<const cFIT_CD_ABS>& densityFit)
{
    if (!densityFit) throw std::logic_error("ProjectionFaceOf: no density fit basis");
    auto* sf=dynamic_cast<const cFIT_SF_ABS*>(densityFit.get());   // abstract -> abstract: the overlap face of the same object
    if (!sf) throw std::logic_error("ProjectionFaceOf: the density fit basis '"+densityFit->Name()+"' has no overlap (projection) face");
    return std::shared_ptr<const cFIT_SF_ABS>(densityFit, sf);
}

} //namespace
