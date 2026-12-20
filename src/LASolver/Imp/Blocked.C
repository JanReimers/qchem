// File: LASolver/Imp/Blocked.C  The bodies of Blocked_LASolver (user rulings Q1-Q4 2026-12-14; the interface comment has them).
module qchem.LASolver.Blocked;
import std.compat;
import qchem.Parallel;   // OuterFor: every block writes only its own slot, so the answer is bit-identical for any thread count
import qchem.Blaze;
import qchem.Reporting;   // ReportConditioning: cursor-relative fields, the caller's scope

namespace qchem
{

Blocked_LASolver::Blocked_LASolver(const SpatialBlockedSpectrum& spectrum, const OrthoChoice& choice)
    : itsSpectrum(spectrum), itsChoice(choice)
{
    auto build=[&]<class U>(map_t<U>& out)
    {
        for (const SpatialIrrep& g : itsSpectrum.Irreps<U>())
        {
            std::unique_ptr<LASolver<U>> s=itsChoice.MakeSolver<U>(g);
            s->SetBasisOverlap(itsSpectrum.Of<U>(g));
            out.emplace(g, std::move(s));
        }
    };
    build(itsReal);
    build(itsComplex);
}

template <class U> const LASolver<U>& Blocked_LASolver::Of(const SpatialIrrep& g) const
{
    const map_t<U>& m=Solvers<U>();
    const auto i=m.find(g);
    if (i==m.end())
        throw std::out_of_range("Blocked_LASolver: no "+std::string(std::is_same_v<U,double> ? "real" : "complex")+" solver for spatial block "
                                +g.Label()+(Has(g) ? " (it is held at the other scalar)" : ""));
    return *i->second;
}
template const LASolver<double>& Blocked_LASolver::Of<double>(const SpatialIrrep&) const;
template const LASolver<dcmplx>& Blocked_LASolver::Of<dcmplx>(const SpatialIrrep&) const;

template <class U> const LASolver<U>& Blocked_LASolver::SolverFor(const Irrep& irr, size_t n, const char* who) const
{
    const SpatialIrrep g(irr.sym);
    const LASolver<U>& s=Of<U>(g);
    const size_t ns=itsSpectrum.Of<U>(g).size();
    if (n!=ns)
        throw std::logic_error(std::string("Blocked_LASolver::")+who+": block "+irr.Label()+" is "+std::to_string(n)+" square, its spatial "
                               "block's overlap is "+std::to_string(ns));
    return s;
}

namespace
{
//! Run \a f on every block of both scalars' maps of \a M through OuterFor, each into its own slot, then hand the slots to \a take in
//! the matrix's block order (real blocks first, each map in Irrep order): serial, so the answer is the same for any thread count.
template <class R, class F, class Take> void ForEachBlock(const BlockedMatrix& M, F&& f, Take&& take)
{
    std::vector<std::pair<Irrep, const hmat_t<double>*>> real;
    std::vector<std::pair<Irrep, const hmat_t<dcmplx>*>>  cplx;
    for (const auto& [irr, b] : M.Of<double>()) real.emplace_back(irr, &b.Ref());
    for (const auto& [irr, b] : M.Of<dcmplx>()) cplx.emplace_back(irr, &b.Ref());
    std::vector<typename R::template slot_t<double>> rOut(real.size());
    std::vector<typename R::template slot_t<dcmplx>> cOut(cplx.size());
    const size_t nr=real.size();
    OuterFor(nr+cplx.size(), [&](size_t i)
    {
        if (i<nr) rOut[i]   =f.template operator()<double>(real[i].first, *real[i].second);
        else      cOut[i-nr]=f.template operator()<dcmplx>(cplx[i-nr].first, *cplx[i-nr].second);
    });
    for (size_t i=0;i<nr;i++)          take.template operator()<double>(real[i].first, std::move(rOut[i]));
    for (size_t i=0;i<cplx.size();i++) take.template operator()<dcmplx>(cplx[i].first, std::move(cOut[i]));
}
struct EigenSlots    { template <class U> using slot_t = EigenBlock<U>; };
struct TransformSlots{ template <class U> using slot_t = hmat_t<U>; };
} // namespace

BlockedEigen Blocked_LASolver::Solve(const BlockedMatrix& H) const
{
    BlockedEigen out;
    ForEachBlock<EigenSlots>(H, [&]<class U>(const Irrep& irr, const hmat_t<U>& h)
        {
            auto [C,e]=SolverFor<U>(irr, h.rows(), "Solve").Solve(h);
            return EigenBlock<U>{.C=std::move(C), .Cprime={}, .e=std::move(e)};
        },
        [&]<class U>(const Irrep& irr, EigenBlock<U>&& b){ out.Insert(irr, std::move(b)); });
    return out;
}

BlockedEigen Blocked_LASolver::SolveOrtho(const BlockedMatrix& Hprime) const
{
    BlockedEigen out;
    ForEachBlock<EigenSlots>(Hprime, [&]<class U>(const Irrep& irr, const hmat_t<U>& h)
        {
            const LASolver<U>& s=Of<U>(SpatialIrrep(irr.sym));
            if (h.rows()!=s.GetOrthoDim())
                throw std::logic_error("Blocked_LASolver::SolveOrtho: block "+irr.Label()+" is "+std::to_string(h.rows())+" square, its "
                                       "spatial block's orthonormal frame is "+std::to_string(s.GetOrthoDim()));
            auto [C,Cp,e]=s.SolveOrtho(h);
            return EigenBlock<U>{.C=std::move(C), .Cprime=std::move(Cp), .e=std::move(e)};
        },
        [&]<class U>(const Irrep& irr, EigenBlock<U>&& b){ out.Insert(irr, std::move(b)); });
    return out;
}

BlockedMatrix Blocked_LASolver::Transform(const BlockedMatrix& M) const
{
    BlockedMatrix out;
    ForEachBlock<TransformSlots>(M, [&]<class U>(const Irrep& irr, const hmat_t<U>& m)
        {
            return SolverFor<U>(irr, m.rows(), "Transform").Transform(m);
        },
        [&]<class U>(const Irrep& irr, hmat_t<U>&& b){ out.template Of<U>()[irr]=std::move(b); });
    return out;
}

namespace
{
std::string OrthoName(Ortho o)
{
    switch (o)
    {
        case Cholesky:        return "Cholesky";
        case Eigen:           return "Eigen";
        case SVD:             return "SVD";
        case Auto:            return "Auto";
        case CholeskyPivoted: return "CholeskyPivoted";
        case Orthonormal:     return "Orthonormal";
    }
    throw std::logic_error("Blocked_LASolver: an Ortho value with no name");
}
} // namespace

size_t Blocked_LASolver::DroppedModes() const
{
    size_t total=0;
    auto walk=[&]<class U>(const map_t<U>& m) {for (const auto& [g, s] : m) total+=itsSpectrum.Of<U>(g).size()-s->GetOrthoDim();};
    walk(itsReal);
    walk(itsComplex);
    return total;
}

template <class U> KeptSpectrum<U> Blocked_LASolver::Kept(const SpatialIrrep& g) const
{
    const LASolver<U>& s=Of<U>(g);
    const size_t m=s.GetOrthoDim();
    mat_t<U> I(m, m, U(0));
    for (size_t i=0;i<m;++i) I(i,i)=U(1);
    const mat_t<U> V=s.BackTransform(I);                  // the frame, n x m
    hmat_t<U> G(blazem::ctrans(V)*V);                    // V^H V = W diag(sigma^2) W^H
    rvec_t sigma2; mat_t<U> W;
    blazem::eigen(G, sigma2, W);                         // ascending sigma^2 -> descending 1/sigma^2
    KeptSpectrum<U> k{rvec_t(m), mat_t<U>(V.rows(), m)};
    for (size_t i=0;i<m;++i)                             // reverse: lambda ascending
    {
        const size_t j=m-1-i;
        if (!(sigma2[j]>0.0)) throw std::logic_error("Blocked_LASolver::Kept: block "+g.Label()+"'s frame has a null column");
        k.lambda[i]=1.0/sigma2[j];
        blazem::column(k.u, i)=(V*blazem::column(W, j))/std::sqrt(sigma2[j]);
    }
    return k;
}
template KeptSpectrum<double> Blocked_LASolver::Kept<double>(const SpatialIrrep&) const;
template KeptSpectrum<dcmplx> Blocked_LASolver::Kept<dcmplx>(const SpatialIrrep&) const;

std::map<SpatialIrrep, double> Blocked_LASolver::KeptLambdaMin() const
{
    std::map<SpatialIrrep, double> out;
    auto walk=[&]<class U>(const map_t<U>& m) {for (const auto& [g, s] : m) {const auto k=Kept<U>(g); if (k.lambda.size()>0) out[g]=k.lambda[0];}};
    walk(itsReal);
    walk(itsComplex);
    return out;
}

size_t Blocked_LASolver::ReportConditioning() const
{
    struct Drop {std::string block; size_t n, m;};
    std::vector<Drop> drops;
    auto walk=[&]<class U>(const map_t<U>& m)
    {
        for (const auto& [g, s] : m)
        {
            const size_t n=itsSpectrum.Of<U>(g).size(), k=s->GetOrthoDim();
            if (k<n) drops.push_back({g.Label(), n, k});
        }
    };
    walk(itsReal);
    walk(itsComplex);
    size_t total=0;
    for (const Drop& d : drops) total+=d.n-d.m;
    if (drops.empty()) return 0;
    namespace rpt = qchem::report;
    rpt::Set("ortho", OrthoName(itsChoice.ortho));
    rpt::Set("tol", itsChoice.tol);
    rpt::Set("droppedModes", (long)total);
    for (const Drop& d : drops)
    {
        rpt::Row row("droppingBlocks");
        rpt::Set("block", d.block);
        rpt::Set("n", (long)d.n);
        rpt::Set("m", (long)d.m);
    }
    return total;
}

} // namespace qchem
