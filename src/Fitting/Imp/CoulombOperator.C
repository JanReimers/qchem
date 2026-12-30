// File: Fitting/Imp/CoulombOperator.C  The factories of the grid density route.
module qchem.Fitting.CoulombOperator;
import std.compat;
import qchem.Fitting.Internal.DeltaDensityFitter;
import qchem.Fitting.Internal.DeltaProjectionDensityFitter;
import qchem.Fitting.Internal.GSpaceDensityFitter;
import qchem.Fitting.Internal.FunctionFitterImp;   // IntegralConstrainedFF (the Gaussian Dunlap fit)
import qchem.BasisSet.G_FieldEvaluator;
import qchem.BasisSet.GSpaceDensityProjector;   // the ρ̃ projector factory (the fitter's projection half)
import qchem.BasisSet.CoulombDeltaFit_IBS;   // PointCoulombIntegrals   // the plane-wave fit basis faces the factory gathers

namespace qchem::Fitting
{

namespace
{
//! The Hartree force/virial fold's PER-BLOCK default reads each block's lent D: a \c FoldBorrower (OOD-SOLID V-PAIRPROJECTOR-D-BORROW,
//! user ruling 2026-12-17).  Calls \a f(orbital block, its D) on the face they share, the one place this default opens a lent D.
struct PerBlockRepulsion : private BasisSet::FoldBorrower
{
    template <class F> static auto Each(const BasisSet::FoldBlockRef& o, const BasisSet::FoldBlockD& D, const char* who, size_t b, F f)
    {
        const Lent d=LentD(D);
        if (o.real  && d.real ) return f(*o.real,  *d.real );
        if (o.bloch && d.bloch) return f(*o.bloch, *d.bloch);
        throw std::logic_error(std::string(who)+": block "+std::to_string(b)+"'s density matrix is not on the block's own face");
    }
};
} //anon

// The whole-density defaults (the k-fold's and the irrep fold's per-block fallback): each block through its own derivative, summed.
Outcome<rvec3vec_t,AutoDiff::NoGradient> FirstOrderDensityFit<double>::MakeRepulsionPullbackBlocks(const std::vector<const BasisSet::Orbital_1E_IBS<double>*>& blocks,
                                                                                            const std::vector<const hmat_t<double>*>& Ds, const Structure* st) const
{
    using R=Outcome<rvec3vec_t,AutoDiff::NoGradient>;
    if (blocks.size()!=Ds.size()) throw std::logic_error("MakeRepulsionPullbackBlocks: "+std::to_string(Ds.size())+" density matrices for "+std::to_string(blocks.size())+" blocks");
    rvec3vec_t F;
    for (size_t b=0;b<blocks.size();b++)
    {
        if (!blocks[b] || !Ds[b]) throw std::logic_error("MakeRepulsionPullbackBlocks: block "+std::to_string(b)+" or its density matrix is missing");
        const R r=MakeRepulsionPullback(*blocks[b], *Ds[b], st);
        if (!r) return r;
        if (F.size()==0) { F=*r; continue; }
        if (r->size()!=F.size()) throw std::logic_error("MakeRepulsionPullbackBlocks: two blocks answered for different atom counts");
        for (size_t A=0;A<F.size();A++) F[A]+=(*r)[A];
    }
    return R::Ok(std::move(F));
}
Outcome<rvec3vec_t,AutoDiff::NoGradient> FirstOrderDensityFit<dcmplx>::MakeRepulsionPullbackBlocks(const std::vector<BasisSet::FoldBlockRef>& blocks,
                                                                                            const std::vector<BasisSet::FoldBlockD>& Ds, const Structure* st) const
{
    using R=Outcome<rvec3vec_t,AutoDiff::NoGradient>;
    if (blocks.size()!=Ds.size()) throw std::logic_error("MakeRepulsionPullbackBlocks: "+std::to_string(Ds.size())+" density matrices for "+std::to_string(blocks.size())+" blocks");
    rvec3vec_t F;
    for (size_t b=0;b<blocks.size();b++)
    {
        const R r=PerBlockRepulsion::Each(blocks[b], Ds[b], "MakeRepulsionPullbackBlocks", b,
                                          [&](const auto& orb, const auto& D){return MakeRepulsionPullback(orb, D, st);});
        if (!r) return r;
        if (F.size()==0) { F=*r; continue; }
        if (r->size()!=F.size()) throw std::logic_error("MakeRepulsionPullbackBlocks: two blocks answered for different atom counts");
        for (size_t A=0;A<F.size();A++) F[A]+=(*r)[A];
    }
    return R::Ok(std::move(F));
}
Outcome<rmat3_t,AutoDiff::NoGradient> FirstOrderDensityFit<dcmplx>::MakeRepulsionVirialBlocks(const std::vector<BasisSet::FoldBlockRef>& blocks,
                                                                                        const std::vector<BasisSet::FoldBlockD>& Ds, const Structure* st) const
{
    using R=Outcome<rmat3_t,AutoDiff::NoGradient>;
    if (blocks.size()!=Ds.size()) throw std::logic_error("MakeRepulsionVirialBlocks: "+std::to_string(Ds.size())+" density matrices for "+std::to_string(blocks.size())+" blocks");
    rmat3_t V(0,0,0, 0,0,0, 0,0,0);
    for (size_t b=0;b<blocks.size();b++)
    {
        const R r=PerBlockRepulsion::Each(blocks[b], Ds[b], "MakeRepulsionVirialBlocks", b,
                                          [&](const auto& orb, const auto& D){return MakeRepulsionVirial(orb, D, st);});
        if (!r) return r;
        V+=*r;
    }
    return R::Ok(V);
}

std::unique_ptr<FirstOrderDensityFit<double>>
MakeDeltaDensityFitter(const BasisSet::BasisSet_DFT<double>& orbitals, std::shared_ptr<const BasisSet::rFIT_SF_ABS> deltaBasis, const BasisSet::FitQuadrature& quad, BasisSet::FoldPlan folds)
{
    // The factory gathers the basis's Coulomb-integral face (the concrete association lives here, not in the class).
    if (!deltaBasis) throw std::logic_error("MakeDeltaDensityFitter: no fit basis");
    auto* coulomb=dynamic_cast<const BasisSet::PointCoulombIntegrals*>(deltaBasis.get());
    if (!coulomb)
        throw std::logic_error("MakeDeltaDensityFitter: the fit basis '"+deltaBasis->Name()+"' carries no Coulomb integrals "
                               "(wrap a δ basis in BasisSet::CoulombDeltaFit_IBS with its operator)");
    if (!quad.GetMesh()) throw std::logic_error("MakeDeltaDensityFitter: no mesh for the fit basis '"+deltaBasis->Name()+"'");
    return std::make_unique<DeltaDensityFitter>(BasisSet::RequireDiagonalMetric(deltaBasis, "MakeDeltaDensityFitter"), orbitals.Overlap3C(deltaBasis), *coulomb, quad, std::move(folds));
}

std::unique_ptr<FirstOrderDensityFit<double>>
MakeDeltaProjectionDensityFitter(const BasisSet::BasisSet_DFT<double>& orbitals, std::shared_ptr<const BasisSet::rFIT_SF_ABS> deltaBasis, std::shared_ptr<const qcMesh::Mesh> mesh)
{
    if (!deltaBasis) throw std::logic_error("MakeDeltaProjectionDensityFitter: no fit basis");
    if (!mesh) throw std::logic_error("MakeDeltaProjectionDensityFitter: no mesh for the fit basis '"+deltaBasis->Name()+"'");
    return std::make_unique<DeltaProjectionDensityFitter>(BasisSet::RequireDiagonalMetric(deltaBasis, "MakeDeltaProjectionDensityFitter"), orbitals.Overlap3C(deltaBasis), std::move(mesh));
}

std::unique_ptr<DunlapDensityFit<double>> MakeDunlapDensityFitter(const BasisSet::BasisSet_DFT<double>& orbitals, std::shared_ptr<const BasisSet::rFIT_CD_ABS> fbs, DensityFitConstraint constraint)
{
    if (!fbs) throw std::logic_error("MakeDunlapDensityFitter: no fit basis");
    auto nonOrtho=std::dynamic_pointer_cast<const BasisSet::FIT_CD_NonOrtho>(fbs);   // its Coulomb metric-solve face
    if (!nonOrtho)
        throw std::logic_error("MakeDunlapDensityFitter: the fit basis '"+fbs->Name()+"' has no Coulomb metric to solve in");
    return std::make_unique<IntegralConstrainedFF<double>>(nonOrtho, orbitals.Repulsion3C(fbs), constraint==DensityFitConstraint::Charge);
}

std::unique_ptr<FirstOrderDensityFit<dcmplx>> MakeGSpaceDensityFitter(const BasisSet::BasisSet_DFT<dcmplx>& orbitals, std::shared_ptr<const BasisSet::cFIT_CD_ABS> pw)
{
    // The factory gathers the plane-wave fit basis's faces (the concrete association lives here, not in the class).
    if (!pw) throw std::logic_error("MakeGSpaceDensityFitter: no fit basis");
    auto* pk=dynamic_cast<const BasisSet::G_PoissonKernel*>(pw.get());
    auto* rt=dynamic_cast<const BasisSet::G_RasterTransform*>(pw.get());
    if (!pk || !rt)
        throw std::logic_error("MakeGSpaceDensityFitter: the fit basis '"+pw->Name()+"' lacks a G-space face (Poisson kernel, raster)");
    // The projection half: ρ̃ on the same object's overlap face (ProjectionFaceOf, shared with the ρ̃ mixers' factory).
    auto projector=BasisSet::MakeGSpaceDensityProjector(orbitals, BasisSet::ProjectionFaceOf(pw), "scf: rho-tilde IBZ star-average (SymmetrizeGMap)");
    auto tables=orbitals.Repulsion3C(pw);
    return std::make_unique<GSpaceDensityFitter>(std::move(pw), std::move(tables), *pk, *rt, std::move(projector));
}

} //namespace
