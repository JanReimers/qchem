// File: BasisSet/Gaussian/Evaluators/PG_LibCint/Imp/Evaluator.C
//
// libcint packing + geometry gradients for the Cartesian PG basis.  See Evaluator.C for the why; this file
// is the how:
//   1. Regroup PGData's flattened (radial x polarization) components back into LMULTIPLETS (a run of components
//      sharing one radial and one total-L).  Each LMultiplet becomes one libcint contracted Cartesian basis
//      function (NCTR=1) with the radial's exponents + (normalization-folded) contraction coeffs.
//   2. Per LMultiplet, build the libcint-cart -> PG-order component permutation (lc2pg) by matching (lx,ly,lz).
//   3. Renormalize every component by 1/sqrt(native self-overlap) so the delivered matrices use PG's
//      unit-self-overlap convention (== PGData::ns, but computed from libcint to stay convention-free).
// Matrices are then assembled by looping libcint LMultiplet tuples (the library's natural grain), scattering
// each dense block into the PG-ordered result with the permutation + scales.
module;
#include <cassert>
extern "C" {
#include "cint_funcs.h"   // pulls cint.h: slot constants, FINT/CACHE_SIZE_T, the int*_cart functions
// cint_funcs.h omits these prototypes (the symbols are in libcint).
CINTIntegralFunction int3c1e_ip1_cart;   // <∇a b|c>: the local PP's short-part gradient
double CINTcommon_fac_sp(FINT l);      // the s/p factor libcint folds into every integral (g1e.h, not in the public header)
}
module qchem.BasisSet.Gaussian.Evaluators.PG_LibCint;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.Structure;
import qchem.Types;
import qchem.Math.SolidHarmonics;   // Math::CartGaussian

namespace qchem::BasisSet::Gaussian::Evaluators::PG_LibCint
{
using PG_Cart_MnD::PGData;
using PG_Cart_MnD::Polarization;
using PG_Cart_MnD::GaussianRF;
using IntFn = CINTIntegralFunction*;   // (out,dims,shls,atm,natm,bas,nbas,env,opt,cache)

static int ncart(int l) {return (l+1)*(l+2)/2;}

// --- internal layout ------------------------------------------------------------------------------
struct AtomRec { int Z; double x,y,z; };
// One libcint basis slot ("shell" in libcint's own vocabulary) = one LMultiplet: one Contraction of one l on one site, all m.
struct LMultipletDesc
{
    int                 atom;   // index into the (shared) atom table
    int                 l;
    std::vector<double> exp;    // primitive exponents
    std::vector<double> coef;   // PG normalization-folded contraction coefficients
    std::vector<size_t> lc2pg;  // libcint component -> global output index (PG order)
};

struct NR_Evaluator::Imp
{
    std::vector<AtomRec>   atoms;
    std::vector<LMultipletDesc> multiplets;   // libcint's "shells": one Contraction of one l on one site, all m
    rvec_t                 scale;   // per global component: 1/sqrt(native self-overlap)
    size_t                 N=0;     // number of delivered components, (l+1)(l+2)/2 per LMultiplet

    static int dim(int l) {return ncart(l);}   // components per LMultiplet

    // Build atm/bas/env for the shared atom table + a concatenation of LMultiplet lists (slots).  LMultiplet ids in
    // the returned bas run in the order the LMultipletDesc pointers are given.
    static void BuildMol(const std::vector<AtomRec>& atoms, const std::vector<const LMultipletDesc*>& sh,
                         std::vector<int>& atm, std::vector<int>& bas, std::vector<double>& env)
    {
        atm.assign(atoms.size()*ATM_SLOTS, 0);
        env.assign(PTR_ENV_START, 0.0);
        for (size_t i=0;i<atoms.size();++i)
        {
            atm[CHARGE_OF+ATM_SLOTS*i]=atoms[i].Z;
            atm[PTR_COORD+ATM_SLOTS*i]=(int)env.size();
            env.push_back(atoms[i].x); env.push_back(atoms[i].y); env.push_back(atoms[i].z);
        }
        bas.assign(sh.size()*BAS_SLOTS, 0);
        for (size_t s=0;s<sh.size();++s)
        {
            bas[ATOM_OF +BAS_SLOTS*s]=sh[s]->atom;
            bas[ANG_OF  +BAS_SLOTS*s]=sh[s]->l;
            bas[NPRIM_OF+BAS_SLOTS*s]=(int)sh[s]->exp.size();
            bas[NCTR_OF +BAS_SLOTS*s]=1;
            bas[PTR_EXP +BAS_SLOTS*s]=(int)env.size();
            for (double e:sh[s]->exp ) env.push_back(e);
            bas[PTR_COEFF+BAS_SLOTS*s]=(int)env.size();
            for (double c:sh[s]->coef) env.push_back(c);
        }
    }
};

// libcint Cartesian component order for momentum l (CINTcart_comp: lx desc, ly desc), as Polarizations.
static std::vector<Polarization> LibcintCartOrder(int l)
{
    std::vector<Polarization> v;
    for (int lx=l; lx>=0; --lx)
        for (int ly=l-lx; ly>=0; --ly)
            v.push_back(Polarization(lx, ly, l-lx-ly));   // (n,l,m) = (x,y,z) powers
    return v;
}

NR_Evaluator::NR_Evaluator(const PGData& data, const Structure* cl)
{
    static_cast<PGData&>(*this) = data;             // own the component layout + order (size/Norm/ns)
    itsImp.reset(new Imp);
    Imp& m = *itsImp;
    size_t Ncart = PGData::size();                  // # Cartesian components flattened in the PGData

    // Atom table (LMultiplet centres + nuclear charges) from the structure.
    for (const Site& a : cl->Sites()) m.atoms.push_back(AtomRec{a.Z, a.R.x, a.R.y, a.R.z});
    auto findAtom = [&](const rvec3_t& R)->int
    {
        for (size_t i=0;i<m.atoms.size();++i)
            if (std::fabs(m.atoms[i].x-R.x)+std::fabs(m.atoms[i].y-R.y)+std::fabs(m.atoms[i].z-R.z) < 1e-8)
                return (int)i;
        throw std::invalid_argument("PG_LibCint::NR_Evaluator: a function is centred at ("+std::to_string(R.x)+", "+std::to_string(R.y)+", "
                                    +std::to_string(R.z)+"), where the structure has no atom");
    };

    // Regroup the flattened Cartesian components into LMultiplets: a new LMultiplet begins when the radial pointer OR
    // the total L changes (PGData lays out block-by-block, MakePolarizations groups by L, so runs are
    // contiguous).
    for (size_t i=0;i<Ncart;)
    {
        const GaussianRF* r = radials[i];
        int L = pols[i].GetTotalL();
        size_t j=i;
        std::vector<size_t> gidx;                   // global Cartesian component indices (PG order)
        while (j<Ncart && radials[j]==r && pols[j].GetTotalL()==L) gidx.push_back(j++);
        assert((int)gidx.size()==ncart(L) && "LMultiplet is not a complete Cartesian set");

        LMultipletDesc sh;
        sh.atom = findAtom(r->GetCenter());
        sh.l    = L;
        { rvec_t es=r->GetExponents(); const rvec_t& cs=r->GetCoeffs();
          for (size_t k=0;k<es.size();++k){ sh.exp.push_back(es[k]); sh.coef.push_back(cs[k]); } }
        for (const Polarization& lp:LibcintCartOrder(L))           // libcint-cart order -> PG global index
        {
            size_t hit=gidx.size();
            for (size_t k=0;k<gidx.size();++k) if (pols[gidx[k]]==lp){ hit=k; break; }
            assert(hit<gidx.size() && "missing Cartesian component"); sh.lc2pg.push_back(gidx[hit]);
        }
        m.multiplets.push_back(std::move(sh));
        i=j;
    }
    m.N = Ncart;

    // Per-component scale = 1/sqrt(native self-overlap) (libcint does not unit-normalize Cartesians).
    m.scale.resize(m.N);
    std::vector<const LMultipletDesc*> self; for (auto& s:m.multiplets) self.push_back(&s);
    std::vector<int> atm,bas; std::vector<double> env; Imp::BuildMol(m.atoms, self, atm,bas,env);
    int natm=(int)m.atoms.size(), nbas=(int)m.multiplets.size();
    std::vector<double> buf;
    for (size_t s=0;s<m.multiplets.size();++s)
    {
        int d=m.dim(m.multiplets[s].l); buf.assign((size_t)d*d, 0.0);
        int shls[2]={(int)s,(int)s};
        int1e_ovlp_cart(buf.data(), nullptr, shls, atm.data(), natm, bas.data(), nbas, env.data(), nullptr, nullptr);
        for (int p=0;p<d;++p) m.scale[m.multiplets[s].lc2pg[p]] = 1.0/std::sqrt(buf[p+d*p]);
    }
}

NR_Evaluator::~NR_Evaluator() = default;

size_t NR_Evaluator::size() const {return itsImp ? itsImp->N     : PGData::size();}
rvec_t NR_Evaluator::Norm() const {return itsImp ? itsImp->scale : ns;}

// --- geometry gradients of the 1E matrices --------------------------------------------------------
// libcint's ip integrals differentiate the BRA function with respect to the electron coordinate: X(i,j) = <d_c i|O|j>.  A function centred
// on A has d/dA = -d/dr, so for a centre-only operator dM_ij/dR_A = -(X(i,j)[i on A] + X(j,i)[j on A]).  The nuclear operator also moves:
// with Y(i,j) = <d_c i| 1/|r - R_C| |j> (int1e_iprinv, its origin on C), translation invariance of the three-body integral gives
// d<i|1/r_C|j>/dR_C = Y(i,j) + Y(j,i), so dV/dR_C picks up -Z_C (Y + Y^T).
NR_Evaluator::GradientMatrices NR_Evaluator::BuildGradient(int which) const
{
    const Imp& m=*itsImp;
    std::vector<const LMultipletDesc*> self; for (auto& s:m.multiplets) self.push_back(&s);
    std::vector<int> atm,bas; std::vector<double> env; Imp::BuildMol(m.atoms, self, atm,bas,env);
    const int natm=(int)m.atoms.size(), nbas=(int)m.multiplets.size();
    const double pre = which==1 ? 2.0 : 1.0;   // <-nabla^2> = 2 x libcint's T
    std::vector<int> compAtom(m.N, -1);
    for (const auto& sh : m.multiplets) for (size_t g : sh.lc2pg) compAtom[g]=sh.atom;
    // X_c(i,j) = <d_c i| O |j> over every ordered LMultiplet pair (not symmetric), scaled into the delivered normalization
    auto ip=[&](IntFn fn)
    {
        std::array<rmat_t,3> X; for (auto& x : X) x=rmat_t(m.N, m.N, 0.0);
        std::vector<double> buf;
        for (size_t si=0;si<m.multiplets.size();++si)
            for (size_t sj=0;sj<m.multiplets.size();++sj)
            {
                const int di=m.dim(m.multiplets[si].l), dj=m.dim(m.multiplets[sj].l);
                buf.assign((size_t)di*dj*3, 0.0);
                int shls[2]={(int)si,(int)sj};
                fn(buf.data(), nullptr, shls, atm.data(), natm, bas.data(), nbas, env.data(), nullptr, nullptr);
                for (int c=0;c<3;++c)
                    for (int p=0;p<di;++p){ const size_t gi=m.multiplets[si].lc2pg[p];
                        for (int q=0;q<dj;++q){ const size_t gj=m.multiplets[sj].lc2pg[q];
                            X[c](gi,gj) = pre * buf[p+di*(q+dj*c)] * m.scale[gi]*m.scale[gj]; } }
            }
        return X;
    };
    GradientMatrices G(m.atoms.size());
    for (auto& a : G) for (auto& x : a) x=rmat_t(m.N, m.N, 0.0);
    IntFn fn = which==0 ? int1e_ipovlp_cart : which==1 ? int1e_ipkin_cart : int1e_ipnuc_cart;
    const std::array<rmat_t,3> X=ip(fn);
    for (int c=0;c<3;++c)
        for (size_t i=0;i<m.N;++i) for (size_t j=0;j<m.N;++j)
        {
            G[compAtom[i]][c](i,j)-=X[c](i,j);
            G[compAtom[j]][c](i,j)-=X[c](j,i);
        }
    if (which==2)   // the nuclei move too: one int1e_iprinv per nucleus, its origin on it
        for (size_t C=0;C<m.atoms.size();++C)
        {
            env[PTR_RINV_ORIG]=m.atoms[C].x; env[PTR_RINV_ORIG+1]=m.atoms[C].y; env[PTR_RINV_ORIG+2]=m.atoms[C].z;
            const std::array<rmat_t,3> Y=ip(int1e_iprinv_cart);
            const double Z=m.atoms[C].Z;
            for (int c=0;c<3;++c)
                for (size_t i=0;i<m.N;++i) for (size_t j=0;j<m.N;++j) G[C][c](i,j)-=Z*(Y[c](i,j)+Y[c](j,i));
        }
    return G;
}
// --- the lattice pieces: one ordered LMultiplet pair, the ket LMultiplet's atom translated by R (a two-atom, two-LMultiplet libcint table per call:
// the image is a new centre, so it cannot reuse the home table).  The same ip convention and scaling as BuildGradient's X.
size_t NR_Evaluator::NumLMultiplets() const {return itsImp->multiplets.size();}
const std::vector<size_t>& NR_Evaluator::LMultipletComponents(size_t s) const {return itsImp->multiplets.at(s).lc2pg;}
size_t NR_Evaluator::LMultipletAtom(size_t s) const {return size_t(itsImp->multiplets.at(s).atom);}
namespace
{
//! The two-centre table of one ordered LMultiplet pair, the ket LMultiplet's atom translated by R, run through \a fn into \a buf (ncomp components).
template <class Imp, class Fn> void LMultipletPairImage(const Imp& m, size_t si, size_t sj, const rvec3_t& R, Fn fn, int ncomp, std::vector<double>& buf,
                                                  int& di, int& dj)
{
    auto a=m.multiplets[si], b=m.multiplets[sj];
    auto B=m.atoms[b.atom]; B.x+=R.x; B.y+=R.y; B.z+=R.z;
    const std::vector<std::remove_cvref_t<decltype(B)>> atoms{m.atoms[a.atom], B};
    a.atom=0; b.atom=1;
    std::vector<int> atm,bas; std::vector<double> env; Imp::BuildMol(atoms, {&a,&b}, atm,bas,env);
    di=m.dim(a.l); dj=m.dim(b.l);
    buf.assign((size_t)di*dj*ncomp, 0.0);
    int shls[2]={0,1};
    fn(buf.data(), nullptr, shls, atm.data(), 2, bas.data(), 2, env.data(), nullptr, nullptr);
}
} // namespace
rmat_t NR_Evaluator::LMultipletPairImageValue(int which, size_t si, size_t sj, const rvec3_t& R) const
{
    const Imp& m=*itsImp;
    if (which!=0 && which!=1) throw std::invalid_argument("PG_LibCint::LMultipletPairImageValue: which is 0 (overlap) or 1 (kinetic), not "+std::to_string(which));
    if (si>=m.multiplets.size() || sj>=m.multiplets.size()) throw std::out_of_range("PG_LibCint::LMultipletPairImageValue: an LMultiplet index is past the table");
    std::vector<double> buf; int di=0, dj=0;
    LMultipletPairImage(m, si, sj, R, which==0 ? int1e_ovlp_cart : int1e_kin_cart, 1, buf, di, dj);
    const double pre = which==1 ? 2.0 : 1.0;
    const auto& P=m.multiplets[si].lc2pg; const auto& Q=m.multiplets[sj].lc2pg;
    rmat_t M(di, dj);
    for (int p=0;p<di;++p) for (int q=0;q<dj;++q) M(p,q) = pre * buf[p+di*q] * m.scale[P[p]]*m.scale[Q[q]];
    return M;
}

NR_Evaluator::GradientMatrices NR_Evaluator::OverlapGradient() const {return BuildGradient(0);}
NR_Evaluator::GradientMatrices NR_Evaluator::KineticGradient() const {return BuildGradient(1);}
NR_Evaluator::GradientMatrices NR_Evaluator::NuclearGradient() const {return BuildGradient(2);}

// --- the Dunlap force's integrals, contracted -------------------------------------------------------
// ip1 differentiates the FIRST orbital function and ip2 the fit function, with respect to the electron coordinate; a centre derivative is
// minus that.  Over ORDERED orbital pairs (i, j), the ip1 sum is the first function's derivative; the second function's is the same sum
// relabelled (D and (ij|k) are symmetric in i, j), hence the factor 2.  ip2 runs over the same ordered pairs once.
std::vector<rvec3_t> NR_Evaluator::RepulsionThreeC_Gradient(const NR_Evaluator& fit, const rmat_t& D, const rvec_t& cf) const
{
    const Imp& a=*itsImp; const Imp& c=*fit.itsImp;
    if (D.rows()!=a.N || D.columns()!=a.N || cf.size()!=c.N)
        throw std::invalid_argument("PG_LibCint::RepulsionThreeC_Gradient: D is "+std::to_string(D.rows())+"x"+std::to_string(D.columns())+" and c has "
                                    +std::to_string(cf.size())+" for "+std::to_string(a.N)+" orbital and "+std::to_string(c.N)+" fit functions");
    std::vector<const LMultipletDesc*> sh; for (auto& s:a.multiplets) sh.push_back(&s);
    const size_t cOff=sh.size();      for (auto& s:c.multiplets) sh.push_back(&s);
    std::vector<int> atm,bas; std::vector<double> env; Imp::BuildMol(a.atoms, sh, atm,bas,env);
    const int natm=(int)a.atoms.size(), nbas=(int)sh.size();
    std::vector<rvec3_t> g(a.atoms.size(), rvec3_t(0,0,0));
    std::vector<double> buf;
    for (size_t sk=0;sk<c.multiplets.size();++sk)
        for (size_t si=0;si<a.multiplets.size();++si)
            for (size_t sj=0;sj<a.multiplets.size();++sj)
            {
                const int di=a.dim(a.multiplets[si].l), dj=a.dim(a.multiplets[sj].l), dk=c.dim(c.multiplets[sk].l);
                int shls[3]={(int)si,(int)sj,(int)(cOff+sk)};
                for (int which=0; which<2; ++which)
                {
                    buf.assign((size_t)di*dj*dk*3, 0.0);
                    (which==0 ? int3c2e_ip1_cart : int3c2e_ip2_cart)(buf.data(), nullptr, shls, atm.data(), natm, bas.data(), nbas, env.data(), nullptr, nullptr);
                    const int on = which==0 ? a.multiplets[si].atom : c.multiplets[sk].atom;
                    double acc[3]={0,0,0};
                    for (int x=0;x<3;++x)
                        for (int p=0;p<di;++p){ const size_t gi=a.multiplets[si].lc2pg[p];
                            for (int q=0;q<dj;++q){ const size_t gj=a.multiplets[sj].lc2pg[q]; const double dij=D(gi,gj)*a.scale[gi]*a.scale[gj];
                                for (int r=0;r<dk;++r){ const size_t gk=c.multiplets[sk].lc2pg[r];
                                    acc[x]+=dij*cf[gk]*c.scale[gk]*buf[p+di*(q+dj*(r+dk*x))]; } } }
                    g[on]-=(which==0 ? 2.0 : 1.0)*rvec3_t(acc[0], acc[1], acc[2]);
                }
            }
    return g;
}

std::vector<rvec3_t> NR_Evaluator::RepulsionTwoC_Gradient(const rvec_t& cf) const
{
    const Imp& c=*itsImp;
    if (cf.size()!=c.N) throw std::invalid_argument("PG_LibCint::RepulsionTwoC_Gradient: c has "+std::to_string(cf.size())+" for "+std::to_string(c.N)+" fit functions");
    rsmat_t A(c.N);
    for (size_t k=0;k<c.N;++k) for (size_t l=k;l<c.N;++l) A(k,l)=cf[k]*cf[l];
    return RepulsionTwoC_Gradient(A);
}

std::vector<rvec3_t> NR_Evaluator::RepulsionTwoC_Gradient(const rsmat_t& A) const
{
    const Imp& c=*itsImp;
    if (A.rows()!=c.N) throw std::invalid_argument("PG_LibCint::RepulsionTwoC_Gradient: the adjoint is "+std::to_string(A.rows())+" square for "+std::to_string(c.N)+" fit functions");
    std::vector<const LMultipletDesc*> sh; for (auto& s:c.multiplets) sh.push_back(&s);
    std::vector<int> atm,bas; std::vector<double> env; Imp::BuildMol(c.atoms, sh, atm,bas,env);
    const int natm=(int)c.atoms.size(), nbas=(int)sh.size();
    std::vector<rvec3_t> g(c.atoms.size(), rvec3_t(0,0,0));
    std::vector<double> buf;
    for (size_t sk=0;sk<c.multiplets.size();++sk)
        for (size_t sl=0;sl<c.multiplets.size();++sl)
        {
            const int dk=c.dim(c.multiplets[sk].l), dl=c.dim(c.multiplets[sl].l);
            buf.assign((size_t)dk*dl*3, 0.0);
            int shls[2]={(int)sk,(int)sl};
            int2c2e_ip1_cart(buf.data(), nullptr, shls, atm.data(), natm, bas.data(), nbas, env.data(), nullptr, nullptr);
            double acc[3]={0,0,0};
            for (int x=0;x<3;++x)
                for (int p=0;p<dk;++p){ const size_t gk=c.multiplets[sk].lc2pg[p];
                    for (int q=0;q<dl;++q){ const size_t gl=c.multiplets[sl].lc2pg[q];
                        acc[x]+=A(gk,gl)*c.scale[gk]*c.scale[gl]*buf[p+dk*(q+dl*x)]; } }
            g[c.multiplets[sk].atom]-=2.0*rvec3_t(acc[0], acc[1], acc[2]);   // ordered (k, l): the k derivative; the l one is the same sum relabelled (A symmetric)
        }
    return g;
}

// --- the closed-form PP gradients -----------------------------------------------------------------------
// A species field's Gaussian as an AUXILIARY LMultiplet: one primitive (coefficient 1, i.e. the raw e^{-α r²}) of momentum L at atom gAtom,
// with the per-component weights the CartGaussian's terms carry, in libcint's Cartesian order.  libcint folds CINTcommon_fac_sp(L) into
// every integral over an s or p LMultiplet, so the weights take it back out.
namespace
{
struct FieldLMultiplet { LMultipletDesc multiplet; std::vector<double> w; };
FieldLMultiplet MakeFieldLMultiplet(const Math::CartGaussian& g, size_t gAtom, const std::vector<AtomRec>& atoms)
{
    if (gAtom>=atoms.size()) throw std::out_of_range("PG_LibCint: the field's atom is past the structure");
    const AtomRec& a=atoms[gAtom];
    if (std::fabs(a.x-g.center.x)+std::fabs(a.y-g.center.y)+std::fabs(a.z-g.center.z)>1e-8)
        throw std::invalid_argument("PG_LibCint: the field Gaussian is not centred on atom "+std::to_string(gAtom));
    if (g.terms.empty()) throw std::invalid_argument("PG_LibCint: an empty field Gaussian");
    const int L=g.terms[0].p.n+g.terms[0].p.l+g.terms[0].p.m;
    FieldLMultiplet f;
    f.multiplet.atom=(int)gAtom; f.multiplet.l=L; f.multiplet.exp={g.alpha}; f.multiplet.coef={1.0};
    f.w.assign(ncart(L), 0.0);
    for (const auto& t : g.terms)
    {
        if (t.p.n+t.p.l+t.p.m!=L) throw std::invalid_argument("PG_LibCint: a field Gaussian must be homogeneous in degree (one LMultiplet)");
        int k=0;   // libcint's Cartesian order: lx descending, then ly descending
        for (int lx=L; lx>=0; --lx) for (int ly=L-lx; ly>=0; --ly) { if (lx==t.p.n && ly==t.p.l) f.w[k]+=t.c; ++k; }
    }
    for (double& x : f.w) x/=CINTcommon_fac_sp(L);
    return f;
}
} // namespace

std::vector<rvec3_t> NR_Evaluator::OverlapWithGradient(const Math::CartGaussian& g, size_t gAtom, const rvec_t& w) const
{
    const Imp& a=*itsImp;
    if (w.size()!=a.N) throw std::invalid_argument("PG_LibCint::OverlapWithGradient: "+std::to_string(w.size())+" weights for "+std::to_string(a.N)+" functions");
    const FieldLMultiplet f=MakeFieldLMultiplet(g, gAtom, a.atoms);
    std::vector<const LMultipletDesc*> sh; for (auto& s:a.multiplets) sh.push_back(&s);
    const int fOff=(int)sh.size(); sh.push_back(&f.multiplet);
    std::vector<int> atm,bas; std::vector<double> env; Imp::BuildMol(a.atoms, sh, atm,bas,env);
    const int natm=(int)a.atoms.size(), nbas=(int)sh.size(), dk=ncart(f.multiplet.l);
    std::vector<rvec3_t> out(a.atoms.size(), rvec3_t(0,0,0));
    std::vector<double> buf;
    for (size_t si=0;si<a.multiplets.size();++si)
    {
        const int di=a.dim(a.multiplets[si].l);
        buf.assign((size_t)di*dk*3, 0.0);
        int shls[2]={(int)si, fOff};
        int1e_ipovlp_cart(buf.data(), nullptr, shls, atm.data(), natm, bas.data(), nbas, env.data(), nullptr, nullptr);   // <∇i|g>
        double acc[3]={0,0,0};
        for (int x=0;x<3;++x)
            for (int p=0;p<di;++p){ const size_t gi=a.multiplets[si].lc2pg[p]; const double wi=w[gi]*a.scale[gi];
                for (int k=0;k<dk;++k) acc[x]+=wi*f.w[k]*buf[p+di*(k+dk*x)]; }
        const rvec3_t v(acc[0],acc[1],acc[2]);
        out[a.multiplets[si].atom]-=v;   // ∂φ_i/∂R_i = −∇φ_i
        out[gAtom]+=v;               // and g moves the other way (translation invariance of a 2-centre integral)
    }
    return out;
}

std::vector<rvec3_t> NR_Evaluator::OperatorThreeCGradient(const Math::CartGaussian& g, size_t gAtom, const rmat_t& D) const
{
    const Imp& a=*itsImp;
    if (D.rows()!=a.N || D.columns()!=a.N)
        throw std::invalid_argument("PG_LibCint::OperatorThreeCGradient: D is "+std::to_string(D.rows())+"x"+std::to_string(D.columns())+" for "+std::to_string(a.N)+" functions");
    const FieldLMultiplet f=MakeFieldLMultiplet(g, gAtom, a.atoms);
    std::vector<const LMultipletDesc*> sh; for (auto& s:a.multiplets) sh.push_back(&s);
    const int fOff=(int)sh.size(); sh.push_back(&f.multiplet);
    std::vector<int> atm,bas; std::vector<double> env; Imp::BuildMol(a.atoms, sh, atm,bas,env);
    const int natm=(int)a.atoms.size(), nbas=(int)sh.size(), dk=ncart(f.multiplet.l);
    std::vector<rvec3_t> out(a.atoms.size(), rvec3_t(0,0,0));
    std::vector<double> buf;
    for (size_t si=0;si<a.multiplets.size();++si)
        for (size_t sj=0;sj<a.multiplets.size();++sj)
        {
            const int di=a.dim(a.multiplets[si].l), dj=a.dim(a.multiplets[sj].l);
            buf.assign((size_t)di*dj*dk*3, 0.0);
            int shls[3]={(int)si,(int)sj,fOff};
            int3c1e_ip1_cart(buf.data(), nullptr, shls, atm.data(), natm, bas.data(), nbas, env.data(), nullptr, nullptr);   // <∇i j|g>
            double acc[3]={0,0,0};
            for (int x=0;x<3;++x)
                for (int p=0;p<di;++p){ const size_t gi=a.multiplets[si].lc2pg[p];
                    for (int q=0;q<dj;++q){ const size_t gj=a.multiplets[sj].lc2pg[q]; const double dij=D(gi,gj)*a.scale[gi]*a.scale[gj];
                        for (int k=0;k<dk;++k) acc[x]+=dij*f.w[k]*buf[p+di*(q+dj*(k+dk*x))]; } }
            const rvec3_t v=2.0*rvec3_t(acc[0],acc[1],acc[2]);   // D symmetric: the j-centre's derivative is the same sum relabelled
            out[a.multiplets[si].atom]-=v;
            out[gAtom]+=v;                                       // translation invariance: the field takes the opposite
        }
    return out;
}

std::vector<rvec3_t> NR_Evaluator::GaussianRepulsionGradient(size_t gAtom, double alpha, const rmat_t& D) const
{
    const Imp& a=*itsImp;
    if (D.rows()!=a.N || D.columns()!=a.N)
        throw std::invalid_argument("PG_LibCint::GaussianRepulsionGradient: D is "+std::to_string(D.rows())+"x"+std::to_string(D.columns())+" for "+std::to_string(a.N)+" functions");
    if (gAtom>=a.atoms.size()) throw std::out_of_range("PG_LibCint::GaussianRepulsionGradient: the atom is past the structure");
    const AtomRec& at=a.atoms[gAtom];
    const FieldLMultiplet f=MakeFieldLMultiplet(Math::CartGaussian{rvec3_t(at.x,at.y,at.z), alpha, {Math::CartTerm{Math::Monomial{0,0,0},1.0}}}, gAtom, a.atoms);
    std::vector<const LMultipletDesc*> sh; for (auto& s:a.multiplets) sh.push_back(&s);
    const int fOff=(int)sh.size(); sh.push_back(&f.multiplet);
    std::vector<int> atm,bas; std::vector<double> env; Imp::BuildMol(a.atoms, sh, atm,bas,env);
    const int natm=(int)a.atoms.size(), nbas=(int)sh.size();
    std::vector<rvec3_t> out(a.atoms.size(), rvec3_t(0,0,0));
    std::vector<double> buf;
    for (size_t si=0;si<a.multiplets.size();++si)
        for (size_t sj=0;sj<a.multiplets.size();++sj)
        {
            const int di=a.dim(a.multiplets[si].l), dj=a.dim(a.multiplets[sj].l);
            int shls[3]={(int)si,(int)sj,fOff};
            for (int which=0; which<2; ++which)
            {
                buf.assign((size_t)di*dj*3, 0.0);
                (which==0 ? int3c2e_ip1_cart : int3c2e_ip2_cart)(buf.data(), nullptr, shls, atm.data(), natm, bas.data(), nbas, env.data(), nullptr, nullptr);
                double acc[3]={0,0,0};
                for (int x=0;x<3;++x)
                    for (int p=0;p<di;++p){ const size_t gi=a.multiplets[si].lc2pg[p];
                        for (int q=0;q<dj;++q){ const size_t gj=a.multiplets[sj].lc2pg[q];
                            acc[x]+=D(gi,gj)*a.scale[gi]*a.scale[gj]*f.w[0]*buf[p+di*(q+dj*x)]; } }
                const int on = which==0 ? a.multiplets[si].atom : (int)gAtom;
                out[on]-=(which==0 ? 2.0 : 1.0)*rvec3_t(acc[0],acc[1],acc[2]);   // ip1 on i (and, D symmetric, on j); ip2 on the charge
            }
        }
    return out;
}

// THE HF GRADIENT.  f = Σ Da_ij Db_kl (ij|kl) (Coulomb) or (ik|jl) (exchange), i, j on this evaluator, k, l on the other.  int2e_ip1
// differentiates the FIRST function; the symmetries (ij|kl) = (ji|kl) = (kl|ij) and real orbitals give every other position from a
// relabelling, with Da, Db symmetric:
//   Coulomb : the i and j derivatives are equal, Bra(a; Da, Db); the k and l ones are Bra(b; Db, Da);
//   exchange: (ik|jl) = (jl|ik) makes j equal i, BraX(a; Da, Db); (ik|jl) = (ki|lj) makes k (and l) BraX(b; Db, Da),
// each counted twice.  ∂φ/∂R = −∇φ.
std::vector<rvec3_t> NR_Evaluator::ERI4Gradient(const NR_Evaluator& other, const rmat_t& Da, const rmat_t& Db, bool exchange) const
{
    const Imp& A=*itsImp; const Imp& B=*other.itsImp;
    if (Da.rows()!=A.N || Da.columns()!=A.N || Db.rows()!=B.N || Db.columns()!=B.N)
        throw std::invalid_argument("PG_LibCint::ERI4Gradient: Da is "+std::to_string(Da.rows())+" and Db "+std::to_string(Db.rows())+" square, for "
                                    +std::to_string(A.N)+" and "+std::to_string(B.N)+" functions");
    if (A.atoms.size()!=B.atoms.size()) throw std::invalid_argument("PG_LibCint::ERI4Gradient: the two blocks are on different structures");
    std::vector<const LMultipletDesc*> sh; for (auto& s:A.multiplets) sh.push_back(&s);
    const size_t oB=sh.size();        for (auto& s:B.multiplets) sh.push_back(&s);
    std::vector<int> atm,bas; std::vector<double> env; Imp::BuildMol(A.atoms, sh, atm,bas,env);
    const int natm=(int)A.atoms.size(), nbas=(int)sh.size();
    std::vector<rvec3_t> g(A.atoms.size(), rvec3_t(0,0,0));
    std::vector<double> buf;
    // One side: X's LMultiplets carry the differentiated function (offset oX), Y's the other density (offset oY).
    auto side=[&](const Imp& X, size_t oX, const rmat_t& DX, const Imp& Y, size_t oY, const rmat_t& DY)
    {
        for (size_t si=0;si<X.multiplets.size();++si)
        {
            double acc[3]={0,0,0};
            const int di=X.dim(X.multiplets[si].l);
            for (size_t sj=0;sj<X.multiplets.size();++sj)
                for (size_t sk=0;sk<Y.multiplets.size();++sk)
                    for (size_t sl=0;sl<Y.multiplets.size();++sl)
                    {
                        const int dj=X.dim(X.multiplets[sj].l), dk=Y.dim(Y.multiplets[sk].l), dl=Y.dim(Y.multiplets[sl].l);
                        buf.assign((size_t)di*dj*dk*dl*3, 0.0);
                        // Coulomb (i j | k l); exchange (i k | j l): the buffer's index order follows the LMultiplet order.
                        int shls[4];
                        if (!exchange) { shls[0]=int(oX+si); shls[1]=int(oX+sj); shls[2]=int(oY+sk); shls[3]=int(oY+sl); }
                        else           { shls[0]=int(oX+si); shls[1]=int(oY+sk); shls[2]=int(oX+sj); shls[3]=int(oY+sl); }
                        int2e_ip1_cart(buf.data(), nullptr, shls, atm.data(), natm, bas.data(), nbas, env.data(), nullptr, nullptr);
                        for (int x=0;x<3;++x)
                            for (int p=0;p<di;++p){ const size_t gi=X.multiplets[si].lc2pg[p];
                                for (int q=0;q<dj;++q){ const size_t gj=X.multiplets[sj].lc2pg[q]; const double dij=DX(gi,gj)*X.scale[gi]*X.scale[gj];
                                    if (dij==0.0) continue;
                                    for (int r=0;r<dk;++r){ const size_t gk=Y.multiplets[sk].lc2pg[r];
                                        for (int t=0;t<dl;++t){ const size_t gl=Y.multiplets[sl].lc2pg[t];
                                            const size_t at = !exchange ? p+di*(q+dj*(r+dk*(t+dl*x))) : p+di*(r+dk*(q+dj*(t+dl*x)));
                                            acc[x]+=dij*DY(gk,gl)*Y.scale[gk]*Y.scale[gl]*buf[at]; } } } }
                    }
            g[X.multiplets[si].atom]-=2.0*rvec3_t(acc[0],acc[1],acc[2]);   // twice: the partner position on the same side
        }
    };
    side(A, 0,  Da, B, oB, Db);
    side(B, oB, Db, A, 0,  Da);
    return g;
}

} //namespace
