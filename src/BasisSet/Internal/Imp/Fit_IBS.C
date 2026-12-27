// File: BasisSet/Internal/Imp/Fit_IBS.C  Implement a Gaussian-family fit basis's cached metric accessors and a Vxc fit's projection.
//
// Every integral here is ANALYTIC except a Vxc fit's projection of a pointwise field, Overlap(f), which runs over the projection mesh
// that fit shares (the run's quadrature mesh, handed in at construction).  A Coulomb fit owns no mesh (user 2026-11-11).
module qchem.BasisSet.Internal.Fit_IBS;
import std.compat;
import qchem.Mesh.Quadrature;          // qcMesh::Mesh, Overlap (over qcMath Vector/ScalarFunction)
import qchem.Blaze;
import qchem.Reporting;   // report::Accumulate (the cache counters)

namespace qchem::BasisSet
{

Fit_IBS::Fit_IBS() = default;   // a Coulomb fit: no mesh

Fit_IBS::Fit_IBS(std::shared_ptr<const qcMesh::Mesh> projectionMesh)
    : itsProjectionMesh(std::move(projectionMesh))   // the run's quadrature mesh, shared
{
    // Established ONCE, here, instead of re-asserted in every numerical accessor (R2.10).  A user-reachable route (a deck stating an
    // Auxiliary Vxc fit), so it throws rather than asserts.
    if (!itsProjectionMesh || itsProjectionMesh->size()==0)
        throw std::invalid_argument("Fit_IBS: a Vxc fit projects on a quadrature mesh, and a null or empty one was handed in");
}

// THE REPORT (S6): each fill of this basis's own slots adds its bytes and a count under `cache` at the caller's cursor, as it runs.
namespace
{
    double BytesOf(const rvec_t& v) {return double(v.size())*sizeof(double);}
    template <class M> double BytesOf(const M& m) {return double(m.rows())*double(m.columns())*sizeof(double);}
    double BytesOf(const CoulombMetricSolver& s) {return s.Bytes();}
    template <class M> double BytesOf(const std::shared_ptr<const M>& m) {return BytesOf(*m);}
    //! A cached table as the storage a ReadOnly shares: built by \a make, moved in, never copied.
    template <class F> auto AsShared(F&& make) {return [make=std::forward<F>(make)]() mutable {return std::make_shared<const decltype(make())>(make());};}
    template <class F> auto Reported(const char* kind, F&& make)
    {
        return [kind, make=std::forward<F>(make)]() mutable
        {
            auto v=make();
            report::Accumulate("cache", std::string(kind)+"Bytes", BytesOf(v));
            report::Accumulate("cache", std::string(kind)+"Entries", 1.0);
            return v;
        };
    }
}

rvec_t         Fit_IBS::Charge      () const {return itsCharge      .GetOrFill(Reported("fitCharge",       [this]{return MakeCharge      ();}));}
ReadOnly<rsmat_t> Fit_IBS::Repulsion   () const {return ReadOnly<rsmat_t>(itsRepulsion   .GetOrFill(Reported("fitRepulsion",    AsShared([this]{return MakeRepulsion   ();}))));}
ReadOnly<rsmat_t> Fit_IBS::InvOverlap  () const {return ReadOnly<rsmat_t>(itsInvOverlap  .GetOrFill(Reported("fitInvOverlap",   AsShared([this]{return MakeInvOverlap  ();}))));}
rvec_t Fit_IBS::SolveRepulsion(const rvec_t& p) const {return itsRepulsionSolver.GetOrFill(Reported("fitRepulsionSolver", [this]{return MakeRepulsionSolver();})).Solve(p);}
// Norm() is ANALYTIC (2026-11-11): a property of the functions alone.  It was a mesh quadrature, keyed by the mesh as well after the same
// fit basis built on a coarse seed mesh served its Norm to a later run on a finer one (a 585 ppm drift).
const rvec_t&  Fit_IBS::Norm        () const {return itsNorm        .GetOrFill(Reported("fitNorm",         [this]{return MakeNorm        ();}));}

// The cross Coulomb against a fit basis \a b.  With itself (the only call today, ConstrainedFF) it is one of this basis's own
// integrals.  Against ANOTHER fit it is a table over this basis's functions keyed by that partner's instance token (plan §2, "fit ×
// another fit stays on the fit"), dropped when the partner dies (S6: it was the last entry of the process-wide cache).
ReadOnly<rmat_t> Fit_IBS::Repulsion(const rFIT_CD_ABS& b) const
{
    if (&b==static_cast<const rFIT_CD_ABS*>(this))
        return ReadOnly<rmat_t>(itsSelfRepulsion.GetOrFill(Reported("fitSelfRepulsion", AsShared([this,&b]{return MakeRepulsion(b);}))));
    return ReadOnly<rmat_t>(itsCrossRepulsion.GetOrFill(b.Instance(), Reported("fitCrossRepulsion", AsShared([this,&b]{ return MakeRepulsion(b); }))));
}

rvec_t Fit_IBS::MakeNorm() const
{
    const ReadOnly<rsmat_t> S=Overlap();   // analytic, in op(r)'s normalisation (the fit metric, cached: the family lists CachedOverlap)
    rvec_t n(S.rows());
    for (size_t a=0; a<n.size(); a++) n[a]=1.0/std::sqrt(S(a,a));
    return n;
}

rvec_t Fit_IBS::Overlap(const Sf& f) const
{
    if (!itsProjectionMesh)
        throw std::logic_error("Fit_IBS::Overlap(f): the Coulomb fit basis '"+Name()+"' is analytic and owns no mesh to project a field on; "
                               "a field that is only a function on space integrates itself on its own points (BasisSet::SelfIntegratingField)");
    // <f_a|f> projection, normalised: component-wise multiply by the fit-basis norms.
    return qcMesh::Overlap(*itsProjectionMesh, *this, f) * Norm();
}

rsmat_t Fit_IBS::MakeInvOverlap  () const
{
    return blazem::inv(MakeOverlap());
}
CoulombMetricSolver Fit_IBS::MakeRepulsionSolver() const
{
    auto factored=CoulombMetricSolver::Cholesky(Repulsion().Ref());
    if (!factored)
        throw CoulombMetricNotPositive("the Coulomb metric of the fit basis '"+Name()+"' ("+std::to_string(GetNumFunctions())+" functions) is not positive "
                                       "definite: "+factored.Error());
    return factored.TakeValue();
}

} //namespace
