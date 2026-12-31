// File: Symmetry/Imp/IsotypicDecomposition.C  Irreps by clustering, isotypic projectors, branching, labelling.
// Moved verbatim from Hamiltonian/Internal/Imp/Hubbard.C (ManifoldSymmetry, OOD-SOLID-Cleanup V1.40).
module;
#include <cassert>
module qchem.Symmetry.IsotypicDecomposition;
import std.compat;
import qchem.Blaze;   // blazem::eigen (the clustering's symmetric eigensolver)

namespace qchem::Symmetry
{
namespace
{
using Sig = IsotypicDecomposition::IrrepSig;

rsmat_t GenericSymmetric(size_t m)
{
    rsmat_t n(m);
    unsigned long long x=88172645463325252ULL;                       // a fixed-seed xorshift: reproducible
    auto rnd=[&]{ x^=x<<13; x^=x>>7; x^=x<<17; return double(x%1000003)/1000003.0-0.5; };
    for (size_t a=0;a<m;a++) for (size_t b=a;b<m;b++) n(a,b)=rnd();
    return n;
}
rsmat_t Symmetrise(const rsmat_t& n, const std::vector<rmat_t>& D)
{
    if (D.size()<=1) return n;
    const size_t m=n.rows();
    rmat_t acc(m,m,0.0);
    for (const rmat_t& d : D) acc += d*rmat_t(n)*blazem::trans(d);
    acc /= double(D.size());
    rsmat_t out(m);
    for (size_t a=0;a<m;a++) for (size_t b=a;b<m;b++) out(a,b)=0.5*(acc(a,b)+acc(b,a));
    return out;
}
//! Cluster the (ascending) eigenvalues by degeneracy; each cluster's members are eigen indices.
std::vector<std::vector<size_t>> ClusterDegenerate(const rvec_t& lam, double tol)
{
    std::vector<std::vector<size_t>> cl;
    for (size_t i=0;i<lam.size();i++)
    {
        if (!cl.empty() && std::abs(lam[i]-lam[cl.back().back()])<=tol*std::max(1.0,std::abs(lam[i]))) cl.back().push_back(i);
        else cl.push_back({i});
    }
    return cl;
}
rvec_t Characters(const std::vector<size_t>& members, const rmat_t& v, const std::vector<rmat_t>& D)
{
    rvec_t chi(D.size(), 0.0);
    for (size_t g=0; g<D.size(); g++)
    {
        double t=0.0;
        for (size_t i : members)
        {
            const auto vi=blazem::column(v,i);
            t += blazem::dot(vi, D[g]*vi);
        }
        chi[g]=t;
    }
    return chi;
}
bool SameSig(const rvec_t& a, const rvec_t& b, double tol=1e-6)
{
    if (a.size()!=b.size()) return false;
    for (size_t i=0;i<a.size();i++) if (std::abs(a[i]-b[i])>tol) return false;
    return true;
}
//! The irreps a representation contains, in a FIXED order (dimension, then characters lexicographically),
//! read off a generic symmetric matrix symmetrised under it -- so the table does not depend on any density.
std::vector<Sig> IrrepsOf(const std::vector<rmat_t>& D, size_t m)
{
    rsmat_t nb=Symmetrise(GenericSymmetric(m), D);
    rvec_t lam; rmat_t v; blazem::eigen(nb, lam, v);
    std::vector<Sig> out;
    for (const auto& c : ClusterDegenerate(lam, 1e-8))
    {
        Sig sg{Characters(c, v, D), c.size()};
        bool seen=false; for (const Sig& o : out) if (SameSig(o.chi, sg.chi)) seen=true;
        if (!seen) out.push_back(std::move(sg));
    }
    std::sort(out.begin(), out.end(), [](const Sig& a, const Sig& b)
    {
        if (a.dim!=b.dim) return a.dim<b.dim;
        for (size_t i=0;i<a.chi.size();i++) if (std::abs(a.chi[i]-b.chi[i])>1e-6) return a.chi[i]>b.chi[i];
        return false;
    });
    return out;
}
//! The isotypic projectors, one per irrep: A_k = Sum_g chi_k(g) D(g) is PROPORTIONAL to the projector onto
//! irrep k's isotypic component (exactly (|G|/d_k) P_k for an absolutely irreducible irrep; a complex-type
//! pair seen as one real 2-D cluster carries a different factor), so the scale is read off A itself:
//! Tr(A^2)/Tr(A) = c for A = c P.  Symmetric because the characters are real and D orthogonal.
std::vector<rmat_t> Projectors(const std::vector<Sig>& sigs, const std::vector<rmat_t>& D, size_t m)
{
    std::vector<rmat_t> P;
    for (const Sig& g : sigs)
    {
        rmat_t A(m,m,0.0);
        for (size_t o=0;o<D.size();o++) A += g.chi[o]*D[o];
        double trA=0.0, trA2=0.0;
        for (size_t a=0;a<m;a++) { trA+=A(a,a); for (size_t b=0;b<m;b++) trA2+=A(a,b)*A(b,a); }
        if (trA<=1e-12) throw std::logic_error("IsotypicDecomposition: an irrep with an empty isotypic component");
        A *= trA/trA2;
        P.push_back(std::move(A));
    }
    return P;
}
} // anonymous namespace

IsotypicDecomposition::IsotypicDecomposition(std::vector<rmat_t> D, std::vector<rmat_t> Dparent)
    : itsM(D.empty() ? 0 : D[0].rows()), itsD(std::move(D)), itsDparent(std::move(Dparent))
{
    if (itsD.empty() || itsDparent.empty()) throw std::invalid_argument("IsotypicDecomposition: an empty group (the identity is an op too)");
    itsIrreps =IrrepsOf(itsD,       itsM);
    itsParent =IrrepsOf(itsDparent, itsM);
    itsP      =Projectors(itsIrreps, itsD,       itsM);
    itsPparent=Projectors(itsParent, itsDparent, itsM);
    // THE BRANCHES, from group theory alone: dim = Tr(P_k P'_p), an integer because the two commute (G is a
    // subgroup of G') and their product is the projector onto the intersection.
    for (size_t k=0;k<itsP.size();k++)
        for (size_t p=0;p<itsPparent.size();p++)
        {
            double t=0.0;
            for (size_t a=0;a<itsM;a++) for (size_t b=0;b<itsM;b++) t+=itsP[k](a,b)*itsPparent[p](b,a);
            const long d=std::lround(t);
            if (std::abs(t-double(d))>1e-6)
                throw std::logic_error("IsotypicDecomposition: Tr(P_k P'_p) is not an integer -- the group is not a subgroup of the parent");
            if (d>0) itsBranches.push_back({k, p, size_t(d)});
        }
    std::sort(itsBranches.begin(), itsBranches.end(), [](const Branch& a, const Branch& b)
    { return a.dim!=b.dim ? a.dim<b.dim : a.parent!=b.parent ? a.parent<b.parent : a.irrep<b.irrep; });
}

IsotypicDecomposition::Labelling IsotypicDecomposition::Label(const rsmat_t& n, rvec_t& lam, rmat_t& v) const
{
    blazem::eigen(n, lam, v);
    const size_t m=lam.size();
    // A degenerate cluster's eigenbasis is arbitrary: rotate it to diagonalise the projectors, so that a
    // vector inside the cluster is EITHER in one branch or another (n = Sum lam v v^T is unchanged by any
    // rotation inside the cluster).  Q's spectrum separates every (irrep, parent) pair.
    for (const auto& c : ClusterDegenerate(lam, 1e-7))
    {
        if (c.size()<2) continue;
        rmat_t Q(c.size(), c.size(), 0.0);
        auto add=[&](const std::vector<rmat_t>& P, double scale)
        {
            for (size_t k=0;k<P.size();k++)
            {
                const double w=scale*double(k+1);
                for (size_t i=0;i<c.size();i++)
                    for (size_t j=0;j<c.size();j++)
                        Q(i,j)+=w*blazem::dot(blazem::column(v,c[i]), P[k]*blazem::column(v,c[j]));
            }
        };
        add(itsP, 1.0);
        add(itsPparent, 1.0/double(itsPparent.size()+1));   // the parent part stays below one irrep step
        rsmat_t Qs(c.size());
        for (size_t i=0;i<c.size();i++) for (size_t j=i;j<c.size();j++) Qs(i,j)=0.5*(Q(i,j)+Q(j,i));
        rvec_t mu; rmat_t Y; blazem::eigen(Qs, mu, Y);
        rmat_t Vc(m, c.size());
        for (size_t i=0;i<c.size();i++) for (size_t a=0;a<m;a++) Vc(a,i)=v(a,c[i]);
        rmat_t Vr=Vc*Y;
        for (size_t i=0;i<c.size();i++) for (size_t a=0;a<m;a++) v(a,c[i])=Vr(a,i);
        // The members' eigenvalues differ by up to the tolerance, so each named vector takes its OWN value v^T n v, not the one that stood in
        // its column before the rotation.
        for (size_t i : c) lam[i]=blazem::dot(blazem::column(v,i), n*blazem::column(v,i));
    }
    Labelling L;
    L.branch.assign(m, size_t(-1));
    L.parentage=rvec_t(itsBranches.size(), 1.0);
    auto dominant=[&](const std::vector<rmat_t>& P, size_t i, double& weight)
    {
        const auto vi=blazem::column(v,i);
        size_t best=0; weight=-1.0;
        for (size_t k=0;k<P.size();k++) { const double w=blazem::dot(vi, P[k]*vi); if (w>weight) { weight=w; best=k; } }
        return best;
    };
    for (size_t i=0;i<m;i++)
    {
        double w=0.0, wParent=0.0;
        const size_t irr   =dominant(itsP,       i, w);
        const size_t parent=dominant(itsPparent, i, wParent);
        L.purity=std::min(L.purity, w);
        // The branch (irr, parent); an impure vector whose dominant pair is not an intersection takes the
        // branch of its irrep with the heaviest allowed parent.
        size_t br=size_t(-1); double bestW=-1.0;
        for (size_t k=0;k<itsBranches.size();k++)
        {
            if (itsBranches[k].irrep!=irr) continue;
            if (itsBranches[k].parent==parent) { br=k; bestW=wParent; break; }
            const double wp=blazem::dot(blazem::column(v,i), itsPparent[itsBranches[k].parent]*blazem::column(v,i));
            if (wp>bestW) { bestW=wp; br=k; }
        }
        assert(br!=size_t(-1) && "IsotypicDecomposition::Label: every irrep has at least one branch");
        L.branch[i]=br;
        L.parentage[br]=std::min(L.parentage[br], bestW);
    }
    return L;
}

} // namespace qchem::Symmetry
