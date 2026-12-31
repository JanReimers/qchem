// File: Hamiltonian/Internal/Imp/Hubbard.C  DFT+U -- implementation.  See the module interface for the design.
module;
#include <cassert>
module qchem.Hamiltonian.Internal.Hubbard;
import std.compat;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.Energy;
import qchem.ChargeDensity;                     // cDM_CD, ChannelOf, tDM_Sourced_CD (the DM-backed source)
import qchem.BasisSet.AoLMultipletSource;
import qchem.BasisSet.BareCoulombSource;        // the bare integrals a manifold is built over (ACBN0)            // the LMultiplet layout a manifold is selected from
import qchem.Symmetry.Molecule.OperationRep;    // AoLMultiplet (+ LMultipletRep::L / Monomials)
import qchem.Symmetry.Molecule.SphericalRep;    // SphericalLMultipletRep -- the site group on a pseudo-atomic manifold's harmonics
import qchem.Math.SolidHarmonics;                      // Math::SphericalLMultiplet (the set's m convention)
import qchem.BasisSet.AtomCentredSet;           // the pseudo-atomic projector functions + the block's overlaps with them
import qchem.Reporting;                         // the term's own [+U] line (pin 17: contemporaneous)
import qchem.Timing;      // the timing ledger
import qchem.FormatGuard;   // FormatGuard
import qchem.Vector3D;                          // norm(rvec3_t) -- the site match
import qchem.Symmetry.Irrep;                    // Spin, SpinIrreps
import qchem.Blaze;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::Hamiltonian
{

namespace
{
template <class U> double RealPart(const U& x)
{
    if constexpr (std::is_floating_point_v<U>) return x; else return std::real(x);
}
}

//============================================================================================= LowdinProjector

template <class U> LowdinProjector<U>::LowdinProjector(const hmat_t<U>& S, const std::vector<std::vector<size_t>>& columns)
    : itsN(0)
{
    // S^{1/2} = V diag(sqrt w) V^dagger from the block's overlap.  A near-null direction of S (a
    // rank-deficient diffuse span) gets sqrt(w)->0 and simply does not project, which is the honest
    // answer for a function the block cannot resolve.
    const size_t n=S.rows();
    rvec_t w; mat_t<U> V;
    blazem::eigen(S, w, V);
    mat_t<U> half(n,n);
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<n;j++)
        {
            U s=U(0);
            for (size_t k=0;k<n;k++) s+=V(i,k)*std::sqrt(std::max(w[k],0.0))*blazem::conj(V(j,k));
            half(i,j)=s;
        }
    for (size_t M=0;M<columns.size();M++)
    {
        const std::vector<size_t>& cols=columns[M];
        for (size_t c : cols) if (c>=n) throw std::out_of_range("LowdinProjector: manifold column outside the block");
        const size_t m=cols.size();
        // CP2K's LOWDIN: T = S^{1/2}[:,M] (the whole block symmetrically orthogonalised, then the manifold's columns read
        // off), so T^dagger T = I.  Q is the SELECTOR -- an orbital's raw coefficients on those columns (ACBN0 eq 9).
        mat_t<U> T(n, m), Q(m, n, U(0));
        for (size_t a=0;a<m;a++) for (size_t i=0;i<n;i++) T(i,a)=half(i,cols[a]);
        for (size_t a=0;a<m;a++) Q(a,cols[a])=U(1);
        itsN+=m*m;
        itsT.push_back(std::move(T));
        itsQ.push_back(std::move(Q));
        itsCols.push_back(cols);
    }
}

template <class U> Projections LowdinProjector<U>::Forward(const hmat_t<U>& D) const
{
    rvec_t out(itsN, 0.0);
    size_t at=0;
    for (const mat_t<U>& T : itsT)
    {
        const size_t m=T.columns();
        mat_t<U> DT=D*T;                                          // n x m
        for (size_t a=0;a<m;a++)
            for (size_t b=0;b<m;b++)
            {
                U s=U(0);
                for (size_t i=0;i<T.rows();i++) s+=blazem::conj(T(i,a))*DT(i,b);   // (T^dagger D T)_{ab}
                out[at+a*m+b]=RealPart(s);   // Hermitian after the k-sum; the imaginary part is checked by the term
            }
        at+=m*m;
    }
    return Projections(std::move(out));
}

template <class U> hmat_t<U> LowdinProjector<U>::Adjoint(const rvec_t& W) const
{
    assert(W.size()==itsN && "LowdinProjector::Adjoint: one entry per occupation-matrix element");
    const size_t n=itsT.empty() ? 0 : itsT[0].rows();
    mat_t<U> V(n,n,U(0));
    size_t at=0;
    for (const mat_t<U>& T : itsT)
    {
        const size_t m=T.columns();
        mat_t<U> Wm(m,m);
        for (size_t a=0;a<m;a++) for (size_t b=0;b<m;b++) Wm(a,b)=U(W[at+a*m+b]);
        V+=T*Wm*blazem::ctrans(T);                                // T W T^dagger
        at+=m*m;
    }
    hmat_t<U> H(n);
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++) H(i,j)=U(0.5)*(V(i,j)+blazem::conj(V(j,i)));   // symmetrise the roundoff away
    return H;
}

template <class U> double LowdinProjector<U>::Integrate(const rvec_t& f) const
{
    double tr=0.0; size_t at=0;
    for (const mat_t<U>& T : itsT)
    {
        const size_t m=T.columns();
        for (size_t a=0;a<m;a++) tr+=f[at+a*m+a];
        at+=m*m;
    }
    return tr;
}

// THE ATOMIC-SET PAIR (HubbardProjectorPlan D4).  H^{-1/2} of a small Hermitian matrix by eigen-decomposition;
// a (near-)singular ortho group is two manifolds spanning the same functions -- a broken input, thrown.
template <class U> static mat_t<U> InverseSqrt(const hmat_t<U>& O, const char* what)
{
    const size_t m=O.rows();
    rvec_t w; mat_t<U> V; blazem::eigen(O, w, V);
    if (w[0]<=1e-8*w[m-1]) throw std::runtime_error(what);
    mat_t<U> R(m,m);
    for (size_t a=0;a<m;a++) for (size_t b=0;b<m;b++)
    { U t=U(0); for (size_t k=0;k<m;k++) t+=V(a,k)*(1.0/std::sqrt(w[k]))*blazem::conj(V(b,k)); R(a,b)=t; }
    return R;
}

template <class U> LowdinProjector<U> LowdinProjector<U>::Atomic(const mat_t<U>& B, const hmat_t<U>& O,
                                                              const std::vector<size_t>& sizes, const std::vector<bool>& ortho)
{
    const size_t n=B.rows();
    size_t mtot=0; for (size_t m : sizes) mtot+=m;
    if (mtot!=B.columns() || O.rows()!=B.columns())
        throw std::invalid_argument("LowdinProjector::Atomic: the manifold sizes must partition B's columns, and O must be square over them");
    if (!ortho.empty() && ortho.size()!=sizes.size())
        throw std::invalid_argument("LowdinProjector::Atomic: one ortho flag per manifold (or none)");
    std::vector<size_t> off(sizes.size(),0);
    for (size_t M=1;M<sizes.size();M++) off[M]=off[M-1]+sizes[M-1];

    LowdinProjector P;
    for (size_t M=0;M<sizes.size();M++)                         // atomic: T_M = B_M
    {
        mat_t<U> T(n, sizes[M]);
        for (size_t i=0;i<n;i++) for (size_t a=0;a<sizes[M];a++) T(i,a)=B(i,off[M]+a);
        P.itsT.push_back(std::move(T));
        P.itsCols.emplace_back();
        P.itsN+=sizes[M]*sizes[M];
    }
    std::vector<size_t> members;                                // ortho-atomic: T = B_o O~^{-1/2}
    for (size_t M=0;M<sizes.size();M++) if (M<ortho.size() && ortho[M]) members.push_back(M);
    if (!members.empty())
    {
        std::vector<size_t> c;                                  // the members' columns of B / O
        for (size_t M : members) for (size_t a=0;a<sizes[M];a++) c.push_back(off[M]+a);
        const size_t mo=c.size();
        hmat_t<U> Ot(mo);
        for (size_t a=0;a<mo;a++) for (size_t b=a;b<mo;b++) Ot(a,b)=O(c[a],c[b]);
        const mat_t<U> Oih=InverseSqrt<U>(Ot, "LowdinProjector::Atomic: the ortho-atomic set is linearly dependent (two manifolds span the same functions?)");
        mat_t<U> Bo(n,mo);
        for (size_t i=0;i<n;i++) for (size_t a=0;a<mo;a++) Bo(i,a)=B(i,c[a]);
        const mat_t<U> To=Bo*Oih;
        size_t at=0;
        for (size_t M : members)
        {
            for (size_t i=0;i<n;i++) for (size_t a=0;a<sizes[M];a++) P.itsT[M](i,a)=To(i,at+a);
            at+=sizes[M];
        }
    }
    for (const mat_t<U>& T : P.itsT) P.itsQ.push_back(blazem::ctrans(T));
    return P;
}

template <class U> hmat_t<U> LowdinProjector<U>::Represented(const mat_t<U>& B, const hmat_t<U>& S)
{
    const size_t n=S.rows(), m=B.columns();
    rvec_t w; mat_t<U> V; blazem::eigen(S, w, V);
    const double floor=1e-12*w[n-1];
    mat_t<U> X=blazem::ctrans(V)*B;                             // B in S's eigenbasis
    hmat_t<U> R(m);
    for (size_t a=0;a<m;a++) for (size_t b=a;b<m;b++)
    {
        U t=U(0);
        for (size_t k=0;k<n;k++) if (w[k]>floor) t+=blazem::conj(X(k,a))*X(k,b)/w[k];
        R(a,b)= a==b ? U(RealPart(t)) : t;   // a Hermitian diagonal is real
    }
    return R;
}

template class LowdinProjector<double>;
template class LowdinProjector<dcmplx>;

//================================================================================================= Hubbard_U

Hubbard_U::Hubbard_U(const std::shared_ptr<const Structure>& st, std::vector<HubbardManifold> manifolds, SpinGroup g,
                     std::shared_ptr<const BasisSet::GaussianAtomCentredSet> set)
    : itsSt(st), itsManifolds(std::move(manifolds)), itsGroup(g), itsEigenForm(itsManifolds.empty() || itsManifolds.front().eigenForm)
{
    if (itsManifolds.empty()) throw std::invalid_argument("Hubbard_U: no manifold -- a +U term with nothing to correct");
    for (const HubbardManifold& M : itsManifolds)   // one form per run, as one projector kind per run
        if (M.eigenForm!=itsEigenForm)
            throw std::invalid_argument("Hubbard_U: every manifold of a run must use the same +U form (eigenvalues or diagonal populations)");
    itsSt->ForEachSite([this](int Z, const rvec3_t& R, bool){itsSites.push_back(R); itsSiteZ.push_back(Z);});
    for (const HubbardManifold& M : itsManifolds)
    {
        if (M.site>=itsSites.size())
            throw std::out_of_range("Hubbard_U: manifold site "+std::to_string(M.site)+" -- the cell has "
                                    +std::to_string(itsSites.size())+" sites");
        if (M.l<0) throw std::invalid_argument("Hubbard_U: negative l");
        if ((M.alphaUp!=0.0 || M.alphaDown!=0.0) && g!=SpinGroup::Polarized)
            throw std::invalid_argument("Hubbard_U: manifold site "+std::to_string(M.site)+" sets a spin-resolved alpha on an UNPOLARIZED run");
    }
    // THE FOLDED k-SUM'S COMPLETION (CompleteKSum): every manifold carries one image per fold op, or none does; an image's source is an
    // EQUIVALENT manifold (same species, same l), the only kind whose n a crystal op can carry onto another's.  The facade builds them so;
    // a hand-built list that is not is a broken input.
    {
        const size_t nG=itsManifolds.front().kSumImages.size();
        for (const HubbardManifold& M : itsManifolds)
        {
            if (M.kSumImages.size()!=nG)
                throw std::invalid_argument("Hubbard_U: manifold site "+std::to_string(M.site)+" has "+std::to_string(M.kSumImages.size())
                                            +" k-sum images, the first manifold "+std::to_string(nG)+": one per fold op on every manifold, or none");
            for (const HubbardKSumImage& im : M.kSumImages)
            {
                if (im.source>=itsManifolds.size())
                    throw std::out_of_range("Hubbard_U: a k-sum image names manifold "+std::to_string(im.source)+" of "+std::to_string(itsManifolds.size()));
                const HubbardManifold& S=itsManifolds[im.source];
                if (S.l!=M.l || itsSiteZ[S.site]!=itsSiteZ[M.site])
                    throw std::invalid_argument("Hubbard_U: a k-sum image carries manifold (site "+std::to_string(S.site)+", l="+std::to_string(S.l)
                                                +") onto (site "+std::to_string(M.site)+", l="+std::to_string(M.l)+"): not equivalent manifolds");
            }
        }
    }
    // THE PSEUDO-ATOMIC ROUTE (HubbardProjectorPlan D6): one projector kind per run -- the two pairs are built
    // from different inputs (the block's own columns vs its overlaps with a set), so a mixed run would need a
    // joint ortho-atomic metric across both, which no physics asks for.
    size_t nAtomic=0;
    for (const HubbardManifold& M : itsManifolds) if (M.projector==HubbardProjectorKind::PseudoAtomic) nAtomic++;
    if (nAtomic>0)
    {
        if (nAtomic!=itsManifolds.size())
            throw std::invalid_argument("Hubbard_U: every manifold of a run must use the same projector kind (PseudoAtomic or SiteLMultiplets)");
        // A HANDED-IN set (the policy layer's, one per geometry point: every Hamiltonian there carries the same f) is checked exactly.
        if (set)
        {
            const std::string why=SetDiffers(set.get(), *itsSt, itsManifolds);
            if (!why.empty()) throw std::invalid_argument("Hubbard_U: the handed-in pseudo-atomic projector set is not the one these manifolds make:"+why);
            itsSet=std::move(set);
        }
        else
            itsSet=MakeSet(*itsSt, itsManifolds);
    }
    else
    {
        for (const HubbardManifold& M : itsManifolds)
            if (M.orthoAtomic)
                throw std::invalid_argument("Hubbard_U: orthoAtomic on a site-LMultiplet (LOWDIN) manifold (site "+std::to_string(M.site)
                                            +") -- LOWDIN is orthogonal over the whole block already; ortho-atomic is a pseudo-atomic option");
        if (set) throw std::invalid_argument("Hubbard_U: a pseudo-atomic projector set handed to a site-LMultiplet (LOWDIN) run, which takes none");
    }
    for (Spin s : SpinIrreps(g)) itsChannels[s];   // one slot per spin irrep, from construction (R1.0h)
    // itsNCoeff is fixed by the FIRST block seen (every block of one run has the same LMultiplet layout).
}

Hubbard_U::~Hubbard_U() = default;

//------------------------------------------------------------------------------ the pseudo-atomic projector set
namespace
{
// The set itself, untimed: MakeSet (a build, bucketed) and SetDiffers (the set it compares against) share it.
std::shared_ptr<const BasisSet::GaussianAtomCentredSet> BuildHubbardSet(const Structure& st, const std::vector<HubbardManifold>& manifolds)
{
    size_t nAtomic=0;
    for (const HubbardManifold& M : manifolds) if (M.projector==HubbardProjectorKind::PseudoAtomic) nAtomic++;
    if (nAtomic==0) return nullptr;
    if (nAtomic!=manifolds.size())
        throw std::invalid_argument("Hubbard_U::MakeSet: every manifold of a run must use the same projector kind (PseudoAtomic or SiteLMultiplets)");
    std::vector<rvec3_t> sites;
    st.ForEachSite([&](int, const rvec3_t& R, bool){sites.push_back(R);});
    auto set=std::make_shared<BasisSet::GaussianAtomCentredSet>();
    for (const HubbardManifold& M : manifolds)
    {
        if (M.site>=sites.size())
            throw std::out_of_range("Hubbard_U::MakeSet: manifold site "+std::to_string(M.site)+" -- the cell has "+std::to_string(sites.size())+" sites");
        if (M.atomicFunction.empty())
            throw std::invalid_argument("Hubbard_U: pseudo-atomic manifold (site "+std::to_string(M.site)+", l="+std::to_string(M.l)
                                        +") has no atomicFunction -- the facade fills it from the pseudo-atom");
        set->Add(sites[M.site], M.l, M.atomicFunction);
    }
    return set;
}

} //anon

std::shared_ptr<const BasisSet::GaussianAtomCentredSet> Hubbard_U::MakeSet(const Structure& st, const std::vector<HubbardManifold>& manifolds)
{
    // A bucket although it is free: a gate counts the builds HERE, wherever they happen (a Hamiltonian building its own counts too).
    qchem::report::Timed timed("setup: +U projector set (pseudo-atomic functions)");
    return BuildHubbardSet(st, manifolds);
}

std::string Hubbard_U::SetDiffers(const BasisSet::GaussianAtomCentredSet* set, const Structure& st, const std::vector<HubbardManifold>& manifolds)
{
    const auto want=BuildHubbardSet(st, manifolds);   // free: no integral, only the normalised radials on the sites
    if (!want) return set ? " these manifolds take the site-LMultiplet route, which has no set;" : "";
    if (!set) return " no set, and these manifolds are pseudo-atomic;";
    if (set->Count()!=want->Count())
        return " "+std::to_string(set->Count())+" manifolds, these make "+std::to_string(want->Count())+";";
    std::string why;
    for (size_t M=0;M<want->Count();M++)
    {
        const std::string at=" manifold "+std::to_string(M);
        if (set->L(M)!=want->L(M))                     why+=at+": l "+std::to_string(set->L(M))+", these make "+std::to_string(want->L(M))+";";
        if (norm(set->Centre(M)-want->Centre(M))!=0.0) why+=at+": another centre;";
        if (set->AsGaussians(M)!=want->AsGaussians(M)) why+=at+": another radial;";
    }
    return why;
}

//------------------------------------------------------------------------------ the manifold's functions
namespace
{
template <class U> Hubbard_U::Selection
SelectOn(const BasisSet::Orbital_1E_IBS<U>& orb, const std::vector<HubbardManifold>& manifolds,
         const std::vector<rvec3_t>& sites)
{
    // "I am built from atom-centred LMultiplets" -- an abstract face, so this is abstract->abstract.
    const auto* src=dynamic_cast<const BasisSet::AoLMultipletSource*>(&orb);
    if (!src) throw std::runtime_error("Hubbard_U: the orbital block is not built from atom-centred LMultiplets "
                                       "(no AoLMultipletSource face) -- a Hubbard manifold cannot be selected on it");
    const std::vector<Symmetry::Molecule::AoLMultiplet> lMultiplets=src->GetAoLMultiplets();
    Hubbard_U::Selection sel;
    for (const HubbardManifold& M : manifolds)
    {
        std::vector<size_t> c;
        std::vector<Symmetry::Molecule::AoLMultiplet> picked;
        for (const auto& sh : lMultiplets)
        {
            if (norm(sh.center-sites[M.site])>1e-8 || sh.rep->L()!=M.l) continue;
            // CP2K PARITY (dft_plus_u.F): the manifold is EVERY LMultiplet of angular momentum l on the site --
            // all nsb contractions, an nsb(2l+1) x nsb(2l+1) occupation matrix -- not one "3d" picked out.
            if (M.l>=2 && !sh.rep->Monomials().empty())
                throw std::runtime_error("Hubbard_U: the l="+std::to_string(M.l)+" LMultiplet at site "
                    +std::to_string(M.site)+" is CARTESIAN ("+std::to_string(sh.nComponents())
                    +" components, the s-contaminant among them) -- a Hubbard manifold needs the 2l+1 "
                     "real harmonics; run the spherical view (GPW_SPHERICAL=1)");
            for (size_t k=0;k<sh.nComponents();k++) c.push_back(sh.offset+k);
            picked.push_back(sh);
        }
        if (c.empty())
            throw std::runtime_error("Hubbard_U: no l="+std::to_string(M.l)+" LMultiplet on site "+std::to_string(M.site));
        sel.cols.push_back(std::move(c));
        sel.lMultiplets.push_back(std::move(picked));
    }
    return sel;
}

} // anonymous namespace

//================================================================================= the slot table
// The group theory (irreps, projectors, branching, labelling) is Symmetry::IsotypicDecomposition (V1.40).
std::ostream& WriteSlots(std::ostream& os, const SlotTable& T, double U, const std::vector<double>& Uirrep)
{
    qchem::FormatGuard keep(os);
    for (size_t k=0;k<T.Branches().size();k++)
    {
        const Slot& S=T.Branches()[k];
        os<<"  ["<<k<<"] dim "<<S.dim<<" (site irrep "<<S.irrep<<" dim "<<T.Irreps()[S.irrep].dim<<")";
        if (T.Graded()) os<<" < grey irrep "<<S.parent<<" dim "<<T.ParentIrreps()[S.parent].dim;
        os<<" U="<<std::setprecision(3)<<(Uirrep.empty() ? U : Uirrep[k])*27.211386245988<<" eV";
    }
    return os;
}

double DudarevInSlots(const rsmat_t& n, const rmat_t& v, const std::vector<size_t>& slot,
                      const std::vector<double>& Uirrep, double U, rmat_t& W)
{
    const size_t m=n.rows();
    rmat_t A(m,m,0.0);                                             // Sum_i U_i v_i v_i^T
    for (size_t i=0;i<m;i++)
    {
        const double Ui = (!Uirrep.empty() && i<slot.size() && slot[i]!=size_t(-1)) ? Uirrep[slot[i]] : U;
        for (size_t a=0;a<m;a++) for (size_t b=0;b<m;b++) A(a,b)+=Ui*v(a,i)*v(b,i);
    }
    const rmat_t An=A*n;
    W=0.5*(A-An-blazem::trans(An));
    double EU=0.0;                                                 // 1/2 Tr[A n] - 1/2 Tr[(A n) n]
    for (size_t a=0;a<m;a++)
    {
        EU+=0.5*An(a,a);
        for (size_t b=0;b<m;b++) EU-=0.5*An(a,b)*n(b,a);
    }
    return EU;
}

//------------------------------------------------------------------------------ the pseudo-atomic route (D6)
namespace
{
// int over the unit sphere of x^a y^b z^c: 0 unless all even, else 2 G((a+1)/2) G((b+1)/2) G((c+1)/2) / G((a+b+c+3)/2).
double SphereMoment(int a, int b, int c)
{
    if (a%2 || b%2 || c%2) return 0.0;
    return 2.0*std::tgamma(0.5*(a+1))*std::tgamma(0.5*(b+1))*std::tgamma(0.5*(c+1))/std::tgamma(0.5*(a+b+c+3));
}
}

// ONE synthetic LMultiplet per manifold: the set's functions are SphericalLMultiplet(l)[l+m] x (positive unit-sphere scale)
// x R(r) -- an AoLMultiplet over that raw harmonic with norm[m] = 1/|raw_m| describes exactly them (the radial is
// common to all m and cancels in BuildOnSiteRep's N_a/N_b), so the site group and the slots are built by
// the SAME code a basis LMultiplet uses.
std::vector<Symmetry::Molecule::AoLMultiplet> Hubbard_U::SetLMultiplets(size_t M) const
{
    const int l=itsSet->L(M);
    Symmetry::Molecule::AoLMultiplet sh;
    sh.lMultipletType=l; sh.center=itsSet->Centre(M); sh.offset=0;
    const auto harm=Math::SphericalLMultiplet(l);
    sh.rep=std::make_shared<Symmetry::Molecule::SphericalLMultipletRep>(harm);
    sh.norm=rvec_t(size_t(2*l+1));
    for (size_t c=0;c<sh.norm.size();c++)
    {
        double n2=0.0;
        for (const auto& a : harm[c]) for (const auto& b : harm[c]) n2+=a.c*b.c*SphereMoment(a.p.n+b.p.n, a.p.l+b.p.l, a.p.m+b.p.m);
        sh.norm[c]=1.0/std::sqrt(n2);
    }
    return {sh};
}

// orb's overlap: my basis's one cached copy, or the block's own when it is not one of my basis's (a band path's term reads the converged density,
// which is on the run's blocks).
template <class U> static hmat_t<U> OverlapOn(const SpatialBlockedMatrix& mine, const BasisSet::Orbital_DFT_IBS<U,dcmplx>& orb)
{
    const SpatialIrrep irr(orb.GetSymt());
    if (mine.Of<U>().Has(irr)) return mine.Of<U>()[irr].Ref();
    return orb.MakeOverlap();
}

// D4 + D6: B and O from the block (AtomCentredOverlapSource, abstract->abstract), the pair from them; the
// captured norm B^dag S^-1 B / O is said once -- how much of each projector the orbital basis spans, the number
// that made the site-LMultiplet route basis-dependent.
template <class U> LowdinProjector<U> Hubbard_U::AtomicProjector(const BasisSet::Orbital_DFT_IBS<U,dcmplx>& orb) const
{
    const auto* src=dynamic_cast<const BasisSet::AtomCentredOverlapSource<U>*>(&orb);
    if (!src) throw std::runtime_error("Hubbard_U: a pseudo-atomic +U projector needs the block's overlap with an atom-centred set "
                                       "(no AtomCentredOverlapSource face on this orbital block)");
    const mat_t<U>  B=src->MakeAtomCentredOverlap(*itsSet);
    const hmat_t<U> O=src->MakeSetOverlap(*itsSet);
    std::vector<size_t> sizes; std::vector<bool> ortho;
    for (size_t M=0;M<itsManifolds.size();M++) { sizes.push_back(itsSet->Size(M)); ortho.push_back(itsManifolds[M].orthoAtomic); }
    if (!itsCapturedSaid)
    {
        itsCapturedSaid=true;
        const hmat_t<U> R=LowdinProjector<U>::Represented(B, OverlapOn<U>(*itsOverlap, orb));   // set: Projector checked
        std::ostringstream os;
        os<<"[+U projector] pseudo-atomic (independent of the orbital basis); captured by the block, min over m of B'S^-1B/O:";
        for (size_t M=0;M<itsManifolds.size();M++)
        {
            double mn=1e300;
            for (size_t a=itsSet->Offset(M); a<itsSet->Offset(M)+itsSet->Size(M); a++) mn=qchem::NanMin(mn, RealPart(R(a,a))/RealPart(O(a,a)));
            os<<"  site "<<itsManifolds[M].site<<" l="<<itsManifolds[M].l<<(itsManifolds[M].orthoAtomic ? " (ortho)" : "")
              <<" "<<std::fixed<<std::setprecision(4)<<mn;
        }
        std::cout<<os.str()<<std::endl;
        report::Log(os.str());
    }
    return LowdinProjector<U>::Atomic(B, O, sizes, ortho);
}

//------------------------------------------------------------------------------ the manifold's functions (cont.)
Hubbard_U::Selection Hubbard_U::Select(const BasisSet::Orbital_1E_IBS<double>& orb) const {return SelectOn<double>(orb, itsManifolds, itsSites);}
Hubbard_U::Selection Hubbard_U::Select(const BasisSet::Orbital_1E_IBS<dcmplx>& orb) const {return SelectOn<dcmplx>(orb, itsManifolds, itsSites);}

void Hubbard_U::BuildSymmetry(size_t M, const std::vector<Symmetry::Molecule::AoLMultiplet>& lMultiplets) const
{
    if (itsSym.size()<itsManifolds.size()) itsSym.resize(itsManifolds.size());
    if (itsSym[M]) return;                                            // built once
    const HubbardManifold& man=itsManifolds[M];
    auto sym=std::make_shared<const SlotTable>(Symmetry::Molecule::BuildOnSiteRep(lMultiplets, man.siteOps),
                                               Symmetry::Molecule::BuildOnSiteRep(lMultiplets, man.greyOps.empty() ? man.siteOps : man.greyOps));
    if (!man.Uirrep.empty() && man.Uirrep.size()!=sym->Branches().size())
        throw std::invalid_argument("Hubbard_U: manifold (site "+std::to_string(man.site)+", l="+std::to_string(man.l)
            +") has "+std::to_string(sym->Branches().size())+" U slots (site irreps x grey parents) but Uirrep carries "
            +std::to_string(man.Uirrep.size())+" -- see the [+U] label table");
    if (!man.alphaSlot.empty() && man.alphaSlot.size()!=sym->Branches().size())
        throw std::invalid_argument("Hubbard_U: manifold (site "+std::to_string(man.site)+", l="+std::to_string(man.l)
            +") has "+std::to_string(sym->Branches().size())+" U slots but alphaSlot carries "
            +std::to_string(man.alphaSlot.size())+" -- see the [+U] label table");
    itsSym[M]=sym;
    // The functions' names, for a report that must say what a slot IS: Cartesian monomials as written, real solid
    // harmonics in SphericalLMultiplet's m = -l..l order.
    if (itsComponents.size()<itsManifolds.size()) itsComponents.resize(itsManifolds.size());
    static const std::vector<std::vector<std::string>> harmonic={{"s"},{"y","z","x"},{"xy","yz","z2","xz","x2-y2"},
        {"y(3x2-y2)","xyz","yz2","z3","xz2","z(x2-y2)","x(x2-3y2)"}};
    for (const auto& sh : lMultiplets)
    {
        const auto monos=sh.rep->Monomials();
        const int l=sh.rep->L();
        for (size_t c=0;c<sh.nComponents();c++)
        {
            std::string name;
            if (!monos.empty()) { for (int i=0;i<monos[c].n;i++) name+="x"; for (int i=0;i<monos[c].l;i++) name+="y"; for (int i=0;i<monos[c].m;i++) name+="z"; if (name.empty()) name="s"; }
            else if (l<int(harmonic.size())) name=harmonic[l][c];
            else name="m"+std::to_string(int(c)-l);
            itsComponents[M].push_back(name);
        }
    }
    // Say it once (pin 17): the table a user reads Uirrep against.  A DECLARATION, like the run banner,
    // so it goes to stdout as well as the console heartbeat.
    std::ostringstream os;
    os<<"[+U] site "<<man.site<<" l="<<man.l<<": "<<sym->Size()<<" functions, site group of "<<sym->NumOps()<<" ops (grey "
      <<sym->NumParentOps()<<");  U slots:";
    WriteSlots(os, *sym, man.U, man.Uirrep);
    std::cout<<os.str()<<std::endl;
    report::Log(os.str());
}

const std::vector<Slot>& Hubbard_U::Slots(size_t M) const
{
    static const std::vector<Slot> none;
    return (M<itsSym.size() && itsSym[M]) ? itsSym[M]->Branches() : none;
}

const SlotTable::Labelling& Hubbard_U::LastLabelling(size_t M, const Spin& s) const
{
    auto it=itsChannels.find(s);
    if (it==itsChannels.end()) throw std::logic_error("Hubbard_U::LastLabelling: no such spin channel on this term");
    if (it->second.lab.size()<=M) throw std::out_of_range("Hubbard_U::LastLabelling: no such manifold, or no refresh yet");
    return it->second.lab[M];
}

const rvec_t& Hubbard_U::OccupationByLabel(size_t M, const Spin& s) const
{
    auto it=itsChannels.find(s);
    if (it==itsChannels.end()) throw std::logic_error("Hubbard_U::OccupationByLabel: no such spin channel on this term");
    if (it->second.byLabel.size()<=M) throw std::out_of_range("Hubbard_U::OccupationByLabel: no such manifold, or no refresh yet");
    return it->second.byLabel[M];
}

template <> InstanceSlotMap<LowdinProjector<double>>& Hubbard_U::Cache<double>() const {return itsProjR;}
template <> InstanceSlotMap<LowdinProjector<dcmplx>>& Hubbard_U::Cache<dcmplx>() const {return itsProj;}

template <class U> const LowdinProjector<U>& Hubbard_U::Projector(const BasisSet::Orbital_DFT_IBS<U,dcmplx>& orb) const
{
    // LOCKED: normally the refresh's occupation pass builds every block's projector first, but the SEED iteration has no D,
    // so its (concurrent) Fock blocks are the first to ask.  std::map nodes are address-stable: the reference outlives the lock.
    std::lock_guard<std::mutex> lock(itsProjLock.m);
    // The first block seen fixes the coefficient count and the manifold sizes (Analyse reads them).
    auto first=[&](const LowdinProjector<U>& p)
    {
        if (itsNCoeff!=0) return false;
        itsNCoeff=p.NumCoefficients();
        itsManifoldSizes.clear();
        for (size_t M=0;M<itsManifolds.size();M++) itsManifoldSizes.push_back(p.Size(M));
        return true;
    };
    return Cache<U>().GetOrFill(orb.Instance(), [&]
    {
        if (!itsOverlap)
            throw std::logic_error("Hubbard_U: a block's projector asked for before the term saw the run's basis (BuildBlocks first)");
        if (PseudoAtomic())
        {
            LowdinProjector<U> p=AtomicProjector<U>(orb);
            first(p);
            return p;
        }
        const Selection sel=Select(orb);
        LowdinProjector<U> p(OverlapOn<U>(*itsOverlap, orb), sel.cols);
        if (!first(p) && itsNCoeff!=p.NumCoefficients())
            throw std::logic_error("Hubbard_U: blocks disagree on the manifold size -- the LMultiplet layout is not uniform across k");
        return p;
    });
}

const qcMesh::MatrixForward<double>& Hubbard_U::Forward(const BasisSet::Orbital_1E_IBS<double>& orb) const
{return Projector<double>(RequireFace<BasisSet::Orbital_DFT_IBS<double,dcmplx>>(orb, "Hubbard_U", "basis "+orb.GetID()));}
const qcMesh::MatrixForward<dcmplx>& Hubbard_U::Forward(const BasisSet::Orbital_1E_IBS<dcmplx>& orb) const
{return Projector<dcmplx>(RequireFace<BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>>(orb, "Hubbard_U", "basis "+orb.GetID()));}

//------------------------------------------------------------------------------------ the occupations
double Hubbard_U::Analyse(Spin s, Channel& ch) const
{
    const rvec_t& n=ch.n;
    ch.occ.clear();     ch.occ.resize(itsManifolds.size());
    ch.byLabel.clear(); ch.byLabel.resize(itsManifolds.size());
    ch.lab.clear();     ch.lab.resize(itsManifolds.size());
    ch.W=rvec_t(n.size(), 0.0);
    double EU=0.0;
    size_t at=0;
    // The manifold sizes are the projectors' -- fixed by the first block seen.
    if (NoBlockSeen()) throw std::logic_error("Hubbard_U::Analyse before any block was seen");
    const std::vector<size_t> sizes=itsManifoldSizes;
    for (size_t M=0;M<itsManifolds.size();M++)
    {
        const size_t m=sizes[M];
        rsmat_t nM(m);
        for (size_t a=0;a<m;a++) for (size_t b=a;b<m;b++) nM(a,b)=0.5*(n[at+a*m+b]+n[at+b*m+a]);
        rvec_t lam; rmat_t v;
        rsmat_t nU=nM;                                             // the occupations the functional reads
        std::vector<size_t> slot;                                  // per eigenvalue: its U slot (increment 2)
        const HubbardManifold& man=itsManifolds[M];
        if (!itsEigenForm)
        {   // CP2K parity (RunPolicy::HubbardEigen): the POPULATIONS are the "eigenvalues", the basis is the identity.
            lam=rvec_t(m); v=rmat_t(m,m,0.0);
            for (size_t a=0;a<m;a++) {lam[a]=nM(a,a); v(a,a)=1.0;}
            nU=rsmat_t(m); for (size_t a=0;a<m;a++) for (size_t b=a;b<m;b++) nU(a,b) = a==b ? nM(a,a) : 0.0;
        }
        else if (M<itsSym.size() && itsSym[M])
        {   // the density's own n, its eigenvectors NAMED by the site group (never symmetrised)
            ch.lab[M]=itsSym[M]->Label(nM, lam, v);
            slot=ch.lab[M].branch;
            rvec_t sums(itsSym[M]->Branches().size(), 0.0);
            for (size_t i=0;i<m;i++) sums[slot[i]]+=lam[i];
            ch.byLabel[M]=sums;
        }
        else blazem::eigen(nM, lam, v);                           // n = Sum_i lam_i v_i v_i^T
        ch.occ[M]=lam;
        // Dudarev (Macke eq 6) on n itself, one U per slot (Uirrep) or the manifold's U: the eigenvectors only place the U's.
        rmat_t W;
        EU+=DudarevInSlots(nU, v, slot, man.Uirrep, man.U, W);
        const double alpha=man.alpha + (s==Spin::Up ? man.alphaUp : s==Spin::Down ? man.alphaDown : 0.0);
        if (alpha!=0.0)
        {   // the STATIC shift alpha*P (QE's Hubbard_alpha): W += alpha*1, E += alpha*Tr n -- the LR-cDFT perturbation
            for (size_t a=0;a<m;a++) {W(a,a)+=alpha; EU+=alpha*nM(a,a);}
        }
        if (!man.alphaSlot.empty())
        {   // the SLOT-resolved static shift: W += alpha_k P_k on each slot's FIXED isotypic projector, E += alpha_k Tr P_k n
            if (!itsEigenForm || M>=itsSym.size() || !itsSym[M])
                throw std::logic_error("Hubbard_U: manifold site "+std::to_string(man.site)+" sets alphaSlot but has no slots (no site symmetry, or CP2K's population form)");
            const SlotTable& S=*itsSym[M];
            assert(man.alphaSlot.size()==S.Branches().size());
            for (size_t k=0;k<S.Branches().size();k++)
            {
                const double ak=man.alphaSlot[k];
                if (ak==0.0) continue;
                const rmat_t P=S.Projector(S.Branches()[k].irrep)*S.ParentProjector(S.Branches()[k].parent);
                assert(P.rows()==m && P.columns()==m);
                for (size_t a=0;a<m;a++) for (size_t b=0;b<m;b++) {W(a,b)+=ak*P(a,b); EU+=ak*P(a,b)*nM(b,a);}
            }
        }
        for (size_t a=0;a<m;a++) for (size_t b=0;b<m;b++) ch.W[at+a*m+b]=W(a,b);
        at+=m*m;
    }
    return EU;
}

namespace
{
// THE DM BEHIND A DENSITY: the density itself when it carries a D, else the DM-backed SOURCE a mixed field
// retains (cDM_Sourced_CD, one cast away -- the XC cusp-deficit route's idiom); the returned shared_ptr keeps
// a retained source alive across the call.  Null = matrix-free with no source (the seed).
const cDM_CD* DMBehind(const ρ* cd, std::vector<std::shared_ptr<const cDM_CD>>& keep)
{
    if (!cd) return nullptr;
    if (const auto* dm=dynamic_cast<const cDM_CD*>(cd)) return dm;
    if (const auto* src=dynamic_cast<const ChargeDensity::cDM_Sourced_CD*>(cd))
        if (auto held=src->DMSource()) { keep.push_back(held); return held.get(); }
    return nullptr;
}
}

// PER CHANNEL, because that is where the D lives on a polarized run: the polarized MIXED density
// (PolarizedMixCD) carries no D of its own and answers no source face -- each of its channel views does
// (the mixer seats the split D on them).  The first MnO run zeroed the occupations on every Fock build
// because it asked the total (2026-09-20); the trace read n=0 on alternate refreshes.
// An entry is EMPTY for a channel with NO source (the matrix-free seed): a density that cannot say its D says
// nothing about n.
std::map<Spin,rvec_t> Hubbard_U::DensityOccupations(const ρ* cd) const
{
    std::vector<std::shared_ptr<const cDM_CD>> keep;        // retained sources stay alive across the call
    std::map<Spin,rvec_t> out;
    for (const auto& [s,ch] : itsChannels)
    {
        const ρ* chan = (s==Spin::None) ? cd : ChargeDensity::ChannelOf(cd, s);
        const cDM_CD* dm=DMBehind(chan, keep);
        if (!dm && s!=Spin::None) dm=DMBehind(cd, keep);    // a spin-agnostic total under a polarized term
        rvec_t n;
        if (dm)
        {
            n=dm->Project(*this).Vector();   // this term is the paired implementation: its axis is an rvec_t
            if (n.size()!=NumCoefficients()) n=rvec_t(NumCoefficients(),0.0);
            if (s==Spin::None) n*=0.5;                         // the zeta=0 collapse: n_sigma = n_tot/2
            CompleteKSum(n);                                   // an imposed run summed only the irreducible blocks
        }
        out[s]=std::move(n);
    }
    return out;
}

void Hubbard_U::CompleteKSum(std::vector<rmat_t>& X) const
{
    if (!Folded()) return;
    if (itsKSumRep.size()!=itsManifolds.size() || itsManifoldSizes.size()!=itsManifolds.size())
        throw std::logic_error("Hubbard_U: a folded k-sum asked for its completion before the term saw a block (BuildBlocks first)");
    if (X.size()!=itsManifolds.size())
        throw std::logic_error("Hubbard_U::CompleteKSum: "+std::to_string(X.size())+" blocks for "+std::to_string(itsManifolds.size())+" manifolds");
    for (size_t M=0;M<X.size();M++)
        if (X[M].rows()!=itsManifoldSizes[M] || X[M].columns()!=itsManifoldSizes[M])
            throw std::logic_error("Hubbard_U::CompleteKSum: manifold "+std::to_string(M)+"'s block is not m_M x m_M");
    std::vector<rmat_t> out(X.size());
    for (size_t M=0;M<itsManifolds.size();M++)
    {
        const size_t m=itsManifoldSizes[M];
        const auto& images=itsManifolds[M].kSumImages;
        rmat_t acc(m,m,0.0);
        for (size_t g=0;g<images.size();g++)
        {
            const rmat_t& D=itsKSumRep[M][g];
            if (itsManifoldSizes[images[g].source]!=m || D.rows()!=m || D.columns()!=m)
                throw std::logic_error("Hubbard_U: a k-sum image's source block or its representation differs in size from the manifold's");
            acc+=D*X[images[g].source]*blazem::trans(D);
        }
        acc*=1.0/double(images.size());
        out[M]=std::move(acc);
    }
    X=std::move(out);
}

void Hubbard_U::CompleteKSum(rvec_t& n) const
{
    if (!Folded() || n.size()==0) return;
    if (itsManifoldSizes.size()!=itsManifolds.size())
        throw std::logic_error("Hubbard_U: a folded k-sum asked for its completion before the term saw a block (BuildBlocks first)");
    std::vector<size_t> off(itsManifolds.size()+1, 0);
    for (size_t M=0;M<itsManifolds.size();M++) off[M+1]=off[M]+itsManifoldSizes[M]*itsManifoldSizes[M];
    if (off.back()!=n.size()) throw std::logic_error("Hubbard_U: the occupation vector does not match the manifold blocks");
    std::vector<rmat_t> X(itsManifolds.size());
    for (size_t M=0;M<X.size();M++)
    {
        const size_t m=itsManifoldSizes[M];
        X[M]=rmat_t(m,m);
        for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++) X[M](i,j)=n[off[M]+i*m+j];
    }
    CompleteKSum(X);
    for (size_t M=0;M<X.size();M++)
    {
        const size_t m=itsManifoldSizes[M];
        for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++) n[off[M]+i*m+j]=X[M](i,j);
    }
}

std::vector<rvec_t> Hubbard_U::OccupationSpectra() const
{
    std::vector<rvec_t> out;
    for (const Spin& s : SpinIrreps(itsGroup))
        for (size_t M=0;M<itsManifolds.size();M++)
        {
            const auto c=itsChannels.find(s);
            if (c==itsChannels.end() || M>=c->second.occ.size()) { out.push_back(rvec_t()); continue; }
            std::vector<double> v(c->second.occ[M].begin(), c->second.occ[M].end());
            std::sort(v.begin(), v.end());
            rvec_t r(v.size());
            for (size_t i=0;i<v.size();i++) r[i]=v[i];
            out.push_back(std::move(r));
        }
    return out;
}

void Hubbard_U::EnsureOccupations(const ρ* cd) const
{
    if (!cd || itsFrozen) return;
    if (cd->Version()==itsOccVersion) return;
    // A density with NO source (the matrix-free seed) has n = 0 (V = U/2 P, E_U = 0), whatever came before: the occupations are a
    // function of THIS density alone (V1.41 Decision 2, user ruling 2026-11-06).  It used to KEEP the last n; a throw on every
    // keep of a non-zero n stayed silent over the 16 GPW Γ_U_ tests and the +U panel (lane S, 2026-11-07), so the keep only
    // ever kept zeros.  Frozen n is the one exception, and it is a parameter (above).
    const std::map<Spin,rvec_t> dn=DensityOccupations(cd);
    bool any=false;
    for (const auto& [s,n] : dn) any = any || n.size()>0;
    if (!any)
    {
        if (NoBlockSeen()) return;    // before any block: nothing to size n by (seed)
        // n = 0 in every channel; the version is NOT stamped so the first DM-backed density does the real work.
        for (auto& [s,ch] : itsChannels) { ch.n=rvec_t(NumCoefficients(),0.0); Analyse(s,ch); }
        itsEU=0.0;   // of n = 0, never the previous density's
        return;
    }
    itsEU=0.0;
    for (auto& [s,ch] : itsChannels)
    {
        const rvec_t& n=dn.at(s);
        ch.n = n.size()==NumCoefficients() ? n : rvec_t(NumCoefficients(),0.0);   // a source-less channel: n = 0
        itsEU+=Analyse(s,ch);
    }
    if (itsGroup==SpinGroup::UnPolarized) itsEU*=2.0;    // both (identical) channels
    itsOccVersion=cd->Version();
    // The term reports at its own activity (pin 17).
    {
        std::ostringstream os;
        os<<"[+U]";
        for (const auto& [s,ch] : itsChannels)
            for (size_t M=0;M<itsManifolds.size();M++)
            {
                double tr=0.0; for (double l : ch.occ[M]) tr+=l;
                double mx=0.0; for (double l : ch.occ[M]) mx=qchem::NanMax(mx,l);
                os<<"  site "<<itsManifolds[M].site<<" l="<<itsManifolds[M].l
                  <<(s==Spin::Up ? " up" : s==Spin::Down ? " dn" : "")<<": N="<<std::fixed<<std::setprecision(4)<<tr
                  <<" max(lam)="<<mx;
                if (ch.byLabel.size()>M && ch.byLabel[M].size()>0)
                {   // the orbital resolution: Sum lambda per U slot, in the [+U] label table's order
                    os<<" by slot:";
                    for (size_t k=0;k<ch.byLabel[M].size();k++) os<<" ["<<k<<"]"<<std::setprecision(4)<<ch.byLabel[M][k];
                    os<<" purity "<<std::setprecision(3)<<ch.lab[M].purity;
                    if (itsSym[M]->Graded())
                    {   // parentage: how much of each slot's eigenvectors sits in the grey parent it is named by
                        os<<" parentage";
                        for (double w : ch.lab[M].parentage) os<<" "<<std::setprecision(2)<<100*w<<"%";
                    }
                }
            }
        os<<"  E_U="<<std::setprecision(8)<<itsEU;
        // A heartbeat on the attached console; QCHEM_U_TRACE=1 puts the same line on stdout (gtest runs
        // attach no console, and the MnO gate is read by eye against CP2K's per-step occupation print).
        static const bool trace = qchem::Diagnostics::Enabled("u_trace");
        if (trace) std::cout<<os.str()<<std::endl; else report::Log(os.str());
    }
}

// The geometry-fixed pieces first (the Lowdin pairs, the manifold symmetry), then the occupations they let the first refresh
// size, then every V_k block from W.  The term's RefreshForDensity(cd) ran before this; on the very first one there were no
// pairs yet, so EnsureOccupations here is the call that does the work then, and a lookup ever after.
void Hubbard_U::BuildBlocks(const cbs_t* bs, const ρ* cd) const
{
    BuildGeometry(bs);
    if (cd)
    {
        EnsureOccupations(cd);
        itsRefreshedID=DensityID(cd);
    }
    cDynamic_HT_Imp::BuildBlocks(bs, cd);
    Dynamic_HT_RealBlock_Imp::BuildBlocks(bs, cd);
}

void Hubbard_U::BuildGeometry(const cbs_t* bs) const
{
    if (!bs) return;   // a refresh with no block list (energy evaluation): nothing geometric to build
    itsOverlap=&bs->GetOverlap();   // the projectors' S: the basis's one cached copy (Q1)
    // The mixed-aware walk (RealComplexPlan step 3c-2): the basis hands each block at its own scalar (a real TRIM block inside the
    // complex-faced set, every other block a Bloch block).  The pairs are geometry-fixed, so build them all now.
    bs->ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>* b)
        {Projector<U>(RequireFace<BasisSet::Orbital_DFT_IBS<U,dcmplx>>(*b, "Hubbard_U", "the orbital block"));});
    // The first block's selection (the LMultiplet layout is uniform across blocks), at the block's own scalar.
    auto firstBlockSelection=[&]
    {
        std::optional<Selection> sel;
        bs->ForEachBlock([&](size_t i, const auto* b) {if (i==0) sel.emplace(Select(*b));});
        return *sel;
    };
    // The site groups on the manifolds (increment 2): the LMultiplet layout is uniform across blocks, so the first
    // block's LMultiplets give every manifold's representation.
    if (bs->GetNumIBS()>0 && itsEigenForm)
    {
        if (PseudoAtomic())
            for (size_t M=0;M<itsManifolds.size();M++) BuildSymmetry(M, SetLMultiplets(M));
        else
        {
            const Selection sel=firstBlockSelection();
            for (size_t M=0;M<itsManifolds.size();M++) BuildSymmetry(M, sel.lMultiplets[M]);
        }
    }
    // The fold ops on each manifold's functions, from the SAME representation code the site group uses (either +U form needs them).
    if (bs->GetNumIBS()>0 && Folded() && itsKSumRep.empty())
    {
        std::vector<std::vector<Symmetry::Molecule::AoLMultiplet>> lm(itsManifolds.size());
        if (PseudoAtomic()) for (size_t M=0;M<itsManifolds.size();M++) lm[M]=SetLMultiplets(M);
        else
        {
            const Selection sel=firstBlockSelection();
            for (size_t M=0;M<itsManifolds.size();M++) lm[M]=sel.lMultiplets[M];
        }
        std::vector<std::vector<rmat_t>> reps(itsManifolds.size());
        for (size_t M=0;M<itsManifolds.size();M++)
        {
            std::vector<rmat3_t> R;
            for (const HubbardKSumImage& im : itsManifolds[M].kSumImages) R.push_back(im.R);
            reps[M]=Symmetry::Molecule::BuildOnSiteRep(lm[M], R);
        }
        itsKSumRep=std::move(reps);
    }
}

// Before the first BuildBlocks the term has no Lowdin pairs, so it cannot size n: the occupations wait for BuildBlocks, which
// builds the pairs first (the fold refreshes every term's state, THEN builds the blocks -- V1.41 stage 3).
void Hubbard_U::RefreshForDensity(const ρ* cd) const
{
    if (NoBlockSeen()) return;
    EnsureOccupations(cd);
    itsRefreshedID=DensityID(cd);   // what the blocks and the energy check (RequireRefreshedFor)
}

//------------------------------------------------------------------------------ HubbardProjection (ACBN0)
std::vector<size_t> Hubbard_U::EquivalentManifolds(size_t M) const
{
    std::vector<size_t> eq;
    for (size_t K=0;K<itsManifolds.size();K++)
        if (itsManifolds[K].l==itsManifolds[M].l && itsSiteZ[itsManifolds[K].site]==itsSiteZ[itsManifolds[M].site]) eq.push_back(K);
    return eq;
}
// The bare integrals pair with ManifoldCoefficients: over the functions Q_M c is expressed on.  A SITE-LMULTIPLET manifold's are
// the block's columns carried through the on-site contraction; a PSEUDO-ATOMIC manifold's are the set's own functions (one
// centre, orthonormal within the manifold, central cell -- HubbardProjectorPlan D6), which the set answers itself.
template <class U> static std::vector<BasisSet::ERI4Block> IntegralsOf(const LowdinProjector<U>& P, const BasisSet::Orbital_DFT_IBS<U,dcmplx>& orb,
                                                                      const BasisSet::GaussianAtomCentredSet* set)
{
    if (set)
    {
        std::vector<BasisSet::ERI4Block> out;
        for (size_t M=0;M<P.NumManifolds();M++)
        {
            std::vector<size_t> cols(set->Size(M));
            for (size_t a=0;a<cols.size();a++) cols[a]=set->Offset(M)+a;
            out.push_back(set->BareCoulomb(cols));
        }
        return out;
    }
    const auto* src=dynamic_cast<const BasisSet::BareCoulombSource*>(&orb);
    if (!src) throw std::runtime_error("Hubbard_U::ManifoldIntegrals: the orbital block cannot deliver bare two-electron "
                                       "integrals over a function subset (no BareCoulombSource face)");
    std::vector<BasisSet::ERI4Block> out;
    for (size_t M=0;M<P.NumManifolds();M++)
    {
        out.push_back(src->BareCoulomb(P.Columns(M)));   // a LOWDIN manifold's functions ARE its columns
    }
    return out;
}
std::vector<BasisSet::ERI4Block> Hubbard_U::ManifoldIntegrals(const BasisSet::Orbital_DFT_IBS<double,dcmplx>& orb) const
{return IntegralsOf<double>(Projector<double>(orb), orb, itsSet.get());}
std::vector<BasisSet::ERI4Block> Hubbard_U::ManifoldIntegrals(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>& orb) const
{return IntegralsOf<dcmplx>(Projector<dcmplx>(orb), orb, itsSet.get());}
template <class U> static std::vector<mat_t<U>> CoefficientsOf(const LowdinProjector<U>& P, const mat_t<U>& C)
{
    std::vector<mat_t<U>> out;
    for (size_t M=0;M<P.NumManifolds();M++) out.push_back(mat_t<U>(P.Coefficients(M)*C));   // Q_M C
    return out;
}
std::vector<mat_t<double>> Hubbard_U::ManifoldCoefficients(const BasisSet::Orbital_DFT_IBS<double,dcmplx>& orb, const mat_t<double>& C) const
{return CoefficientsOf<double>(Projector<double>(orb), C);}
std::vector<mat_t<dcmplx>> Hubbard_U::ManifoldCoefficients(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>& orb, const mat_t<dcmplx>& C) const
{return CoefficientsOf<dcmplx>(Projector<dcmplx>(orb), C);}
void Hubbard_U::SetU(size_t M, double U)
{
    if (M>=itsManifolds.size()) throw std::out_of_range("Hubbard_U::SetU: no such manifold");
    itsManifolds[M].U=U;
    for (double& u : itsManifolds[M].Uirrep) u=U;          // manifold-averaged: every slot takes the new U
    ApplyWrite();
}
void Hubbard_U::SetPerturbation(size_t M, double alpha)
{
    if (M>=itsManifolds.size()) throw std::out_of_range("Hubbard_U::SetPerturbation: no such manifold");
    itsManifolds[M].alpha=alpha;
    ApplyWrite();
}
// UNFREEZING re-arms the refresh: the version stamp is the FREEZE-time density's, and a later density must not be
// mistaken for it (nor the cached V_k blocks, built from the held n, for the density's own).
void Hubbard_U::FreezeOccupations(bool frozen)
{
    const bool was=itsFrozen;
    itsFrozen=frozen;
    if (was && !frozen)
    {
        itsOccVersion=size_t(-1);
        itsRefreshedID=DensityID(static_cast<const ρ*>(nullptr));   // the next refresh rebuilds n, W and the blocks
    }
}
// ⚠ FROZEN WAS A TRAP BEFORE 2026-09-29: EnsureOccupations returns at once when frozen, so a SetU on a frozen
// term invalidated the version stamp and the caches -- and the next refresh rebuilt the SAME old W.  The write
// reached nothing.  Frozen means "hold n", never "hold U and alpha", so the held n is re-analysed here.
void Hubbard_U::ApplyWrite()
{
    itsOccVersion=size_t(-1);                               // W depends on U/alpha: the next refresh rebuilds it from n
    itsRefreshedID=DensityID(static_cast<const ρ*>(nullptr));                         // ...and no block may read the old W before it does
    if (itsFrozen)
    {
        bool held=!itsChannels.empty();
        for (const auto& [s,ch] : itsChannels) held = held && ch.n.size()==NumCoefficients() && NumCoefficients()>0;
        if (held)
        {
            itsEU=0.0;
            for (auto& [s,ch] : itsChannels) itsEU+=Analyse(s,ch);
            if (itsGroup==SpinGroup::UnPolarized) itsEU*=2.0;
        }
    }
    // No cache to invalidate (V1.41 stage 3): the V_k blocks are rebuilt by the next refresh, which always rebuilds, so the write
    // is seen as that refresh in the run sequence.
}
template <class U> static std::vector<mat_t<U>> LowdinOf(const LowdinProjector<U>& P, const mat_t<U>& C)
{
    std::vector<mat_t<U>> out;
    for (size_t M=0;M<P.NumManifolds();M++) out.push_back(mat_t<U>(blazem::ctrans(P.T(M))*C));   // T^dagger C
    return out;
}
std::vector<mat_t<double>> Hubbard_U::ProjectorAmplitudes(const BasisSet::Orbital_DFT_IBS<double,dcmplx>& orb, const mat_t<double>& C) const
{return LowdinOf<double>(Projector<double>(orb), C);}
std::vector<mat_t<dcmplx>> Hubbard_U::ProjectorAmplitudes(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>& orb, const mat_t<dcmplx>& C) const
{return LowdinOf<dcmplx>(Projector<dcmplx>(orb), C);}
std::vector<HubbardChannel> Hubbard_U::Channels() const
{
    std::vector<HubbardChannel> out;
    for (const auto& M : itsManifolds)
    {
        bool carries = (M.U!=0.0);
        for (double u : M.Uirrep) carries = carries || (u!=0.0);
        out.push_back({M.site, M.l, carries});
    }
    return out;
}

HubbardSlots Hubbard_U::SlotProjectors(size_t M) const
{
    if (M>=itsManifolds.size()) throw std::out_of_range("Hubbard_U::SlotProjectors: no such manifold");
    HubbardSlots out;
    if (!itsEigenForm) return out;                                   // the population form: no symmetry, one subspace
    if (M>=itsSym.size() || !itsSym[M])
        throw std::logic_error("Hubbard_U::SlotProjectors: the term has not seen a basis yet (slots are built in BuildBlocks)");
    const SlotTable& S=*itsSym[M];
    out.components=itsComponents[M];
    for (const auto& s : S.Branches())
    {
        std::ostringstream lab; lab<<"Γ"<<s.irrep; if (S.Graded()) lab<<"<"<<s.parent;
        out.slots.push_back({lab.str(), S.Irreps()[s.irrep].dim, rmat_t(S.Projector(s.irrep)*S.ParentProjector(s.parent))});
    }
    return out;
}

const rvec_t& Hubbard_U::Occupations(size_t M, const Spin& s) const
{
    auto it=itsChannels.find(s);
    if (it==itsChannels.end()) throw std::logic_error("Hubbard_U::Occupations: no such spin channel on this term");
    if (it->second.occ.size()<=M) throw std::out_of_range("Hubbard_U::Occupations: no such manifold, or no refresh yet");
    return it->second.occ[M];
}

//------------------------------------------------------------------------------------------ the matrix
// A miss (no refresh, or a U/alpha write since) is a caller that skipped the refresh, a broken contract no caller can act on.
void Hubbard_U::RequireRefreshedFor(DensityID id) const
{
    if (id.IsNone() || !(id==itsRefreshedID))
        throw std::logic_error("Hubbard_U: a block or an energy asked for a density the refresh did not see (RefreshForDensity first; the "
                               "first refresh needs the basis, which gives the term its projectors)");
}
template <class U> hmat_t<U> Hubbard_U::MakeMatrixT(const tobs_t<U>* bs, const Spin& s, DensityID id) const
{
    RequireRefreshedFor(id);   // a READ (V1.41 stage 2, ruling C): the refresh built n and W for this density
    const auto& orb=RequireFace<BasisSet::Orbital_DFT_IBS<U,dcmplx>>(*bs, "Hubbard_U", "basis "+bs->GetID());
    const Spin chan = (itsGroup==SpinGroup::UnPolarized) ? Spin::None : s;
    auto it=itsChannels.find(chan);
    if (it==itsChannels.end())
        throw std::logic_error("Hubbard_U: asked for a spin block this term was not built for (SpinIrreps(g))");
    const Channel& ch=it->second;
    if (ch.W.size()==0 || ch.W.size()!=NumCoefficients()) return hmat_t<U>(bs->GetNumFunctions(), 0.0);   // before any density (both 0 on the seed)
    return Projector<U>(orb).Adjoint(ch.W);                       // V_k = T_k W T_k^dagger
}
chmat_t Hubbard_U::MakeMatrix(const cobs_t* bs, const Spin& s, DensityID id) const {return MakeMatrixT<dcmplx>(bs,s,id);}
rsmat_t Hubbard_U::MakeMatrix(const robs_t* bs, const Spin& s, DensityID id) const {return MakeMatrixT<double>(bs,s,id);}

// FROZEN, the energy is the +U functional LINEARISED about the held occupations n0:
//     E = E_U(n0) + Tr[W0 (n - n0)]      (W0 includes the alpha*1 shift)
// -- whose derivative in D is exactly the frozen Fock term W0, so the SCF's energy and its Fock matrix are the
// SAME functional again.  Reporting E_U(n0) alone (a constant) left the energy blind to the alpha*P and V_Hub
// terms the Fock carries: the energy-guarded re-damp then fought the Fock and a frozen +-alpha SCF on Si
// oscillated for 80 iterations (2026-09-29).  Unfrozen, n0 = n and the correction is identically zero.
void Hubbard_U::GetEnergy(EnergyBreakdown& te, const cDM_CD* cd) const
{
    RequireRefreshedFor(DensityID(cd));                           // a READ: the energy pass refreshed for this density (rho_out)
    double E=itsEU;
    if (itsFrozen && cd)
    {
        const std::map<Spin,rvec_t> dn=DensityOccupations(cd);
        double lin=0.0;
        for (const auto& [s,ch] : itsChannels)
        {
            const rvec_t& n=dn.at(s);
            if (n.size()!=ch.W.size() || ch.n.size()!=ch.W.size()) continue;   // no D: nothing moved
            for (size_t i=0;i<n.size();i++) lin+=ch.W[i]*(n[i]-ch.n[i]);
        }
        if (itsGroup==SpinGroup::UnPolarized) lin*=2.0;           // both (identical) channels, as itsEU
        E+=lin;
    }
    te.Add("E_U", E, EnergyRole::Potential);
}

// THE RESPONSE (R2 / H4): zero when frozen or U = 0 -- the only two cases a linear response asks for today.  Any other case REFUSES at
// Linearise, i.e. when the kernel is built (V-RESPONSE-STATE stage 2): it used to refuse at the first δ.
namespace
{
class ZeroResponse : public TermResponse<dcmplx>
{
public:
    virtual mat_t<dcmplx> GetMatrix(const cobs_t* bra, const cobs_t* ket, const Spin&) const override
    {return mat_t<dcmplx>(bra->GetNumFunctions(), ket->GetNumFunctions(), dcmplx(0.0));}
};
class ZeroLinearisation : public TermLinearisation<dcmplx>
{
public:
    virtual std::unique_ptr<const TermResponse<dcmplx>> ForDelta(const TransitionDensity<dcmplx>&) const override
    {return std::make_unique<ZeroResponse>();}
};
} // namespace

std::string Hubbard_U::MissingδF_δD() const
{
    if (!itsFrozen)
        for (const auto& M : itsManifolds)
        {
            bool zero = (M.U==0.0);
            for (double u : M.Uirrep) zero = zero && (u==0.0);
            if (!zero)
                return "the UNFROZEN +U response kernel is not built -- freeze the occupations "
                       "(Timrov eq 20: V_Hub held at its ground-state value) or run at U = 0 (the U_0 case)";
        }
    return "";
}

std::unique_ptr<const TermLinearisation<dcmplx>> Hubbard_U::Linearise(const cbs_t*, const ρ*) const
{
    if (std::string why=MissingδF_δD(); !why.empty()) throw std::logic_error("Hubbard_U: "+why);
    return std::make_unique<ZeroLinearisation>();
}

} // namespace
