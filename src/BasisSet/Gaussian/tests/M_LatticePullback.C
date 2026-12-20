// File: BasisSet/Gaussian/tests/M_LatticePullback.C  THE LATTICE-SUM 1E PULLBACKS AND VIRIALS (GeometryOptimizationPlan §13.2;
// doc/Records/CellHalf_Design.md §5; lane B 2026-11-10): LatticeSum1E::MakeLatticeOverlapPullback / MakeLatticeKineticPullback, Enzyme's
// reverse mode over the MnD kernel per LMultiplet pair and image (since 2026-11-13; libcint's ip integrals before) over the energy series' own
// image list, against the central finite difference of what they differentiate, E = Re Tr(Ā† M) with M = MakeOverlap(phase,A) or MakeKinetic(phase,A) at a FIXED adjoint Ā and fixed fractional k:
//   - the GRADIENT: each atom moved along each axis, the basis rebuilt;
//   - the VIRIAL: the homogeneous strain A -> (1+ε)A with the fractional positions held (so every atom AND image rides it), all nine
//     components.  At fixed Ā the virial is NOT symmetric (a rotation turns the centres but not a p LMultiplet's axes), so all nine are gated;
//     a rotation costing nothing is a property of the converged total energy, gated where the stress is summed, not here.
//   - ATTRIBUTION (controller condition, 2026-11-10): libcint's VALUE integral is gated against MnD's image by image (an indicator phase
//     makes MakeOverlap return one image's matrix).  Since 2026-11-13 the force differentiates MnD's own kernel, so this is now an ORACLE
//     check on the energy engine; the kernel's own derivative is gated in M_KetGradient.
//   - TRANSLATION: Σ_A g_A = 0 to roundoff (the image list moves with the atoms, so nothing changes under a rigid shift).
// The same three fixtures as M_CollocationPullback: uncontracted Cartesian (Si SIPP_SR), CONTRACTED LMultiplets (H3 dzvp), and d LMultiplets through
// the SPHERICAL lattice view (MnO), each at a NON-TRIM k (complex phases: a sign or conjugation slip cannot hide).
#include "gtest/gtest.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <functional>
#include <memory>
#include <stdexcept>
#include <vector>

import qchem.BasisSet.Gaussian.Point.Factory;               // Factory(BasisSetData, cell, engine, angular)
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;        // LatticeSum1E
import qchem.BasisSet.Gaussian.Lattice.SphericalLatticeView;   // MakeSphericalLatticeView
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;   // the block's own PGData (a test may cheat: the libcint twin is built on it)
import qchem.BasisSet.Gaussian.Evaluators.PG_LibCint;           // LMultipletPairImageValue (the per-image attribution gate)
import qchem.BasisSet;
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.UnitCell;
import qchem.Structure;
import qchem.Types;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using namespace qchem::BasisSet::Gaussian;

namespace {

constexpr double kTwoPi=6.283185307179586476925286766559;

struct Atom { int Z; rvec3_t f; };
struct Fixture { const char* what; Matrix3D<double> A; std::vector<Atom> atoms; BasisSetData data; bool spherical; };

//! The cell, optionally strained (A -> F A, F = 1 + s e_uv, fractional positions held) or with atom \a moved displaced by \a dr.
UnitCell CellOf(const Fixture& x, size_t moved=size_t(-1), const rvec3_t& dr=rvec3_t(0,0,0), int u=-1, int v=-1, double s=0.0)
{
    Matrix3D<double> A=x.A;
    if (u>=0)
    {
        Matrix3D<double> B=x.A;
        for (int j=1;j<=3;j++) B(u+1,j)=x.A(u+1,j)+s*x.A(v+1,j);   // (F A)_uj = A_uj + s A_vj
        A=B;
    }
    UnitCell c(A);
    for (size_t a=0;a<x.atoms.size();a++)
    {
        rvec3_t f=x.atoms[a].f;
        if (a==moved || moved==size_t(-2)) f=c.ToFractional(c.ToCartesian(f)+dr);   // -2: every atom (the translation)
        c.AddAtom(x.atoms[a].Z, f);
    }
    return c;
}
struct Block { std::shared_ptr<const BasisSet::Real_BS> bs; const LatticeSum1E* ls=nullptr; size_t n=0; };
Block Make(const Fixture& x, const UnitCell& cell, double screenEps=1e-16)
{
    Block b;
    std::shared_ptr<const BasisSet::Real_BS> cart(Factory(x.data, &cell, Engine::MnD, Angular::Cartesian));
    // THE SCREEN AT 1e-16, not the 1e-10 default.  The default screens the KINETIC series on the overlap prefactor, so it drops kinetic terms
    // up to 4.4e-8 (Si SIPP_SR, measured 2026-11-10; doc/OpenWork.md row "the 1E lattice-sum screen drops kinetic terms").  A dropped term
    // that crosses the screen between the ±h geometries is a 4e-8 STEP in the screened energy, which a central difference reads as a
    // 2e-5 slope.  These gates test the derivative of the series, so they run it where no such step exists.
    {
        GPWTolerances tight; tight.screenEps=screenEps;
        auto* bind=dynamic_cast<ToleranceBinding*>(const_cast<BasisSet::Real_BS*>(cart.get()));
        if (!bind) throw std::logic_error("M_LatticePullback: the MnD Cartesian set offers no ToleranceBinding door");
        bind->BindTolerances(tight);
    }
    b.bs = x.spherical ? std::shared_ptr<const BasisSet::Real_BS>(PG_Spherical::MakeSphericalLatticeView(cart)) : cart;
    for (auto ibs : const_cast<BasisSet::Real_BS&>(*b.bs).Iterate<BasisSet::Real_OIBS>())
    {
        b.ls=dynamic_cast<const LatticeSum1E*>(ibs);
        b.n =ibs->GetNumFunctions();
        break;
    }
    return b;
}
LatticeSum1E::cellphase_t PhaseOf(const rvec3_t& k)
{ return [k](const ivec3_t& n){ const double a=kTwoPi*(k.x*n.x+k.y*n.y+k.z*n.z); return dcmplx(std::cos(a),std::sin(a)); }; }
const rvec3_t kNonTRIM(0.25,0.0,0.125);
//! A plain adjoint phased with one k, as the PAIR WEIGHTS the lattice walks read (V-BLOCK-DENSITY-SEAL): w_ij(n) = Re(conj(A_ij) phase(n)).
class PhasedWeights : public BasisSet::PairWeights
{
public:
    PhasedWeights(const chmat_t& A, LatticeSum1E::cellphase_t ph) : itsA(A), itsPh(std::move(ph)) {}
    size_t NumFunctions() const override {return itsA.rows();}
    void Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t& n, double* W) const override
    {
        const dcmplx p=itsPh(n);
        for (size_t a=0;a<ni;a++) for (size_t b=0;b<nj;b++) W[a*nj+b]=std::real(std::conj(dcmplx(itsA(i0+a,j0+b)))*p);
    }
    void Fill(size_t, size_t, size_t, size_t, dcmplx*) const override {throw std::logic_error("PhasedWeights: no complex fill");}
    BasisSet::FoldBlockD Lend() const override {return BasisSet::FoldBlockD(itsA);}
private:
    const chmat_t& itsA;
    LatticeSum1E::cellphase_t itsPh;
};

chmat_t RandomHermitian(size_t n, unsigned long long seed)
{
    unsigned long long r=seed;
    auto next=[&]{ r^=r<<13; r^=r>>7; r^=r<<17; return double(r%2000)/1000.0-1.0; };
    chmat_t D(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)= i==j ? dcmplx(0.1*next(),0.0) : 0.05*dcmplx(next(),next());
    return D;
}
//! Re Tr(Ā† M) over the full Hermitian matrices, from the upper triangles.
double ReTr(const chmat_t& D, const chmat_t& h)
{
    double e=0.0;
    for (size_t i=0;i<D.rows();i++)
    {
        e+=std::real(dcmplx(D(i,i)))*std::real(dcmplx(h(i,i)));
        for (size_t j=i+1;j<D.rows();j++) e+=2.0*std::real(std::conj(dcmplx(D(i,j)))*dcmplx(h(i,j)));
    }
    return e;
}
double Comp(const rvec3_t& v, int c) {return c==0 ? v.x : c==1 ? v.y : v.z;}

//! Both operators from ONE basis per geometry (the energies E_S, E_T).
struct Pair { double S, T; };
Pair Energies(const Fixture& x, const UnitCell& c, const chmat_t& Abar)
{
    const Block b=Make(x, c);   // a FRESH basis: no memo carries across geometries
    return {ReTr(Abar, b.ls->MakeOverlap(PhaseOf(kNonTRIM), c)), ReTr(Abar, b.ls->MakeKinetic(PhaseOf(kNonTRIM), c))};
}

void PullbacksAreTheFiniteDifference(const Fixture& x)
{
    const UnitCell cell=CellOf(x);
    const Block b=Make(x, cell);
    ASSERT_TRUE(b.ls) << x.what << ": the block realises no lattice-sum face";
    const chmat_t Abar=RandomHermitian(b.n, 0x5DEECE66DULL+b.n);
    const auto PS=b.ls->MakeLatticeOverlapPullback(PhasedWeights(Abar, PhaseOf(kNonTRIM)), cell, &cell);
    const auto PT=b.ls->MakeLatticeKineticPullback(PhasedWeights(Abar, PhaseOf(kNonTRIM)), cell, &cell);
    ASSERT_EQ(PS.gradient.size(), x.atoms.size());
    ASSERT_EQ(PT.gradient.size(), x.atoms.size());

    // RICHARDSON on the central difference (h, h/2), as M_CollocationPullback: the d LMultiplets and the contracted H core are narrow.
    auto rich=[](auto E, double h)
    {
        auto central=[&](double s){ const Pair p=E(s), m=E(-s); return Pair{(p.S-m.S)/(2*s), (p.T-m.T)/(2*s)}; };
        const Pair a=central(0.5*h), c=central(h);
        return Pair{(4.0*a.S-c.S)/3.0, (4.0*a.T-c.T)/3.0};
    };
    double bigS=0.0, bigT=0.0, worstS=0.0, worstT=0.0;
    auto tally=[&](const char* what, double anS, double anT, const Pair& fd)
    {
        std::printf("  [lattice pullback] %-22s %-10s S: analytic % .10e FD % .10e diff %.2e   T: analytic % .10e FD % .10e diff %.2e\n",
                    x.what, what, anS, fd.S, anS-fd.S, anT, fd.T, anT-fd.T);
        bigS=qchem::NanMax(bigS,std::fabs(fd.S)); worstS=qchem::NanMax(worstS,std::fabs(anS-fd.S));
        bigT=qchem::NanMax(bigT,std::fabs(fd.T)); worstT=qchem::NanMax(worstT,std::fabs(anT-fd.T));
    };
    const double h=1e-3;
    for (size_t a=0;a<x.atoms.size();a++)
        for (int c=0;c<3;c++)
        {
            const Pair fd=rich([&](double s){ rvec3_t e(0,0,0); (c==0 ? e.x : c==1 ? e.y : e.z)=s; return Energies(x, CellOf(x,a,e), Abar); }, h);
            char what[16]; std::snprintf(what, sizeof what, "atom %zu %c", a, "xyz"[c]);
            tally(what, Comp(PS.gradient[a],c), Comp(PT.gradient[a],c), fd);
        }
    for (int u=0;u<3;u++)
        for (int v=0;v<3;v++)
        {
            const Pair fd=rich([&](double s){ return Energies(x, CellOf(x,size_t(-1),rvec3_t(0,0,0),u,v,s), Abar); }, h);
            char what[16]; std::snprintf(what, sizeof what, "strain %c%c", "xyz"[u], "xyz"[v]);
            tally(what, PS.virial(u+1,v+1), PT.virial(u+1,v+1), fd);
        }
    ASSERT_GT(bigS, 1e-4) << x.what << ": a vanishing overlap pullback cannot show the walk is wired";
    ASSERT_GT(bigT, 1e-4) << x.what << ": a vanishing kinetic pullback cannot show the walk is wired";
    EXPECT_LT(worstS, 1e-7*bigS) << x.what << ": the overlap pullback / virial is not the finite difference of Re Tr(Ā† S)";
    EXPECT_LT(worstT, 1e-7*bigT) << x.what << ": the kinetic pullback / virial is not the finite difference of Re Tr(Ā† T)";

    rvec3_t sS(0,0,0), sT(0,0,0);
    for (size_t a=0;a<x.atoms.size();a++) { sS=sS+PS.gradient[a]; sT=sT+PT.gradient[a]; }
    const double tS=std::max({std::fabs(sS.x),std::fabs(sS.y),std::fabs(sS.z)}), tT=std::max({std::fabs(sT.x),std::fabs(sT.y),std::fabs(sT.z)});
    std::printf("  [lattice pullback] %-22s |Σ_A g_A|  S %.2e  T %.2e\n", x.what, tS, tT);
    EXPECT_LT(tS, 1e-12*std::max(1.0,bigS)) << x.what << ": a rigid translation moves nothing, so the overlap gradients sum to zero";
    EXPECT_LT(tT, 1e-12*std::max(1.0,bigT)) << x.what << ": a rigid translation moves nothing, so the kinetic gradients sum to zero";
}

Fixture Si()   // FCC primitive, a = 10.26, the atoms OFF the origin (no corner atom: the displaced cell must not re-wrap one)
{ return {"Si SIPP_SR cartesian", Matrix3D<double>(0.0,5.13,5.13, 5.13,0.0,5.13, 5.13,5.13,0.0), {{14,{0.1,0.05,0.12}},{14,{0.35,0.3,0.37}}},
          BasisSetData::SIPP_SR, false}; }
Fixture H3()   // CONTRACTED dzvp LMultiplets (H 1s: 4 primitives) in an orthorhombic box
{ return {"H3 dzvp (contracted)", Matrix3D<double>(9.0,0.0,0.0, 0.0,9.5,0.0, 0.0,0.0,10.0),
          {{1,{0.50,0.50,0.50}},{1,{0.60,0.52,0.50}},{1,{0.47,0.59,0.53}}}, BasisSetData::DZVP, false}; }
Fixture MnO()   // rocksalt, d LMultiplets through the spherical view's T
{ return {"MnO VA spherical view", Matrix3D<double>(0.0,4.20,4.20, 4.20,0.0,4.20, 4.20,4.20,0.0), {{25,{0.1,0.1,0.1}},{8,{0.6,0.58,0.62}}},
          BasisSetData::VALENCE_LOWQ_VA, true}; }

} // namespace

TEST(M_LatticePullback, OverlapAndKineticPullbacksAndVirialsAreTheirFiniteDifferences_Uncontracted) {PullbacksAreTheFiniteDifference(Si());}
TEST(M_LatticePullback, OverlapAndKineticPullbacksAndVirialsAreTheirFiniteDifferences_Contracted)   {PullbacksAreTheFiniteDifference(H3());}
TEST(M_LatticePullback, OverlapAndKineticPullbacksAndVirialsAreTheirFiniteDifferences_Spherical)    {PullbacksAreTheFiniteDifference(MnO());}

namespace {
void LibcintImagesAreTheEnergyEnginesImages(const Fixture& x)
{
    using LC=Evaluators::PG_LibCint::NR_Evaluator;
    const UnitCell cell=CellOf(x);
    const Block b=Make(x, cell);
    ASSERT_TRUE(b.ls);
    const auto* pg=dynamic_cast<const Evaluators::PG_Cart_MnD::PGData*>(b.ls);
    ASSERT_TRUE(pg) << x.what << ": the Cartesian block is no PGData";
    const LC lc(*pg, &cell);
    double big=0.0, worst=0.0;
    for (const ivec3_t& n0 : {ivec3_t(0,0,0), ivec3_t(1,0,0), ivec3_t(0,1,0), ivec3_t(-1,0,1), ivec3_t(1,1,-1)})
    {
        const LatticeSum1E::cellphase_t only=[n0](const ivec3_t& n){ return (n.x==n0.x && n.y==n0.y && n.z==n0.z) ? dcmplx(1.0) : dcmplx(0.0); };
        const rvec3_t R=cell.ToCartesian(rvec3_t(n0.x,n0.y,n0.z));
        for (int which=0;which<2;which++)
        {
            const chmat_t M = which==0 ? b.ls->MakeOverlap(only, cell) : b.ls->MakeKinetic(only, cell);   // the upper triangle: K_ij(n0), i <= j
            for (size_t si=0;si<lc.NumLMultiplets();si++)
                for (size_t sj=0;sj<lc.NumLMultiplets();sj++)
                {
                    const auto& P=lc.LMultipletComponents(si); const auto& Q=lc.LMultipletComponents(sj);
                    const rmat_t V=lc.LMultipletPairImageValue(which, si, sj, R);
                    for (size_t p=0;p<P.size();p++) for (size_t q=0;q<Q.size();q++)
                    {
                        if (P[p]>Q[q]) continue;   // the lower triangle holds conj(M_ji), the image -n0's
                        const double mnd=std::real(dcmplx(M(P[p],Q[q])));
                        big=qchem::NanMax(big,std::fabs(mnd));
                        worst=qchem::NanMax(worst,std::fabs(mnd-V(p,q)));
                    }
                }
        }
    }
    std::printf("  [lattice images] %-22s max|K| %.3e  max|libcint - MnD| %.2e\n", x.what, big, worst);
    ASSERT_GT(big, 1e-2) << x.what << ": no image integral to compare";
    EXPECT_LT(worst, 1e-10*std::max(1.0,big)) << x.what << ": libcint's lattice image integral is not the energy engine's (MnD)";
}
} // namespace
TEST(M_LatticePullback, LibcintsImageIntegralsAreTheEnergyEnginesImageByImage_Uncontracted) {LibcintImagesAreTheEnergyEnginesImages(Si());}
TEST(M_LatticePullback, LibcintsImageIntegralsAreTheEnergyEnginesImageByImage_Contracted)   {LibcintImagesAreTheEnergyEnginesImages(H3());}

// THE PP PRIMITIVES (lane B 2026-11-19, the GPW PP force and virial): LatticeSum1E::MakeLatticeOverlapPullback(phase, A, g, site, ū) and
// MakeLatticeLocalGaussianPullback, against the central difference of what they differentiate -- E_g = Re Σ_i ū_i* b_i with b = the lattice
// MakeOverlap(g) and g riding its site (the KB projection), and E_L = Re Tr(Ā† M) with M = MakeLocalGaussian (the short local PP), every
// operator image riding its atom -- on the same three fixtures, at the same non-TRIM k, every atom and axis and all nine strains.
namespace {
//! A polynomial Gaussian with a p, a d-like and an s part (every Cartesian kernel path), placed at \a C.
LatticeSum1E::GaussianFunction TestG(const rvec3_t& C, double alpha)
{
    LatticeSum1E::GaussianFunction g;
    g.center=C; g.alpha=alpha;
    g.terms={{{0,0,0},1.0},{{1,0,0},0.7},{{0,1,1},-0.4},{{0,0,2},0.3}};
    return g;
}
//! The short-PP-shaped operator per species: (c0 + c2 r^2) e^{-alpha r^2}, a different alpha per Z.  SHARPER than a GTH short part
//! (alpha 1/(2 rloc^2) ~ 1): the gate tests the walk's derivative, not the operator, and each operator image costs a 3-centre series.
LatticeSum1E::GaussianFunction TestOp(int Z)
{
    LatticeSum1E::GaussianFunction g;
    g.center=rvec3_t(0,0,0); g.alpha= Z==1 ? 1.1 : Z==8 ? 5.0 : Z==14 ? 3.0 : 4.0;
    g.terms={{{0,0,0},-1.0},{{2,0,0},0.4},{{0,2,0},0.4},{{0,0,2},0.4}};
    return g;
}
cvec_t RandomVector(size_t n, unsigned long long seed)
{
    unsigned long long r=seed;
    auto next=[&]{ r^=r<<13; r^=r>>7; r^=r<<17; return double(r%2000)/1000.0-1.0; };
    cvec_t u(n);
    for (size_t i=0;i<n;i++) u[i]=dcmplx(next(),next());
    return u;
}
rvec3_t SiteOf(const UnitCell& c, size_t a) {std::vector<rvec3_t> R; c.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); }); return R[a];}

// THE SCREEN AT 1e-12 here (1e-16 above): a term crossing it between the ±h geometries is a ~1e-12 step, ~1e-9 of the slope at h = 1e-3,
// far inside the 1e-7 gate (measured 2026-11-19: worst |analytic - FD| 5e-12), and the MnO local operator's images at 1e-16 cost 4 minutes.
constexpr double kPPScreen=1e-14;
//! \a full: every atom and all nine strains; otherwise atom 0's three axes and the strain xy (the spherical fixture, whose d-LMultiplet
//! local-operator series is the costly one: what it adds over the Cartesian two is the view's forwards and the d kernels, which those reach).
void PPPullbacksAreTheFiniteDifference(const Fixture& x, bool full=true)
{
    const UnitCell cell=CellOf(x);
    const Block b=Make(x, cell, kPPScreen);
    ASSERT_TRUE(b.ls) << x.what << ": the block realises no lattice-sum face";
    const size_t gSite=x.atoms.size()-1;
    const double ga=0.8;
    const cvec_t  ubar=RandomVector(b.n, 0x2545F4914F6CDD1DULL+b.n);
    const chmat_t Abar=RandomHermitian(b.n, 0x9E3779B97F4A7C15ULL+b.n);
    const auto PG=b.ls->MakeLatticeOverlapPullback(PhaseOf(kNonTRIM), cell, TestG(SiteOf(cell,gSite),ga), gSite, ubar, &cell);
    const auto PL=b.ls->MakeLatticeLocalGaussianPullback(PhasedWeights(Abar, PhaseOf(kNonTRIM)), cell, &cell, TestOp);
    ASSERT_EQ(PG.gradient.size(), x.atoms.size());
    ASSERT_EQ(PL.gradient.size(), x.atoms.size());
    // Both energies from ONE fresh basis per geometry (S = the projector's, T = the local operator's slot in Pair).
    auto energies=[&](const UnitCell& c)
    {
        const Block bb=Make(x, c, kPPScreen);
        const cvec_t bv=bb.ls->MakeOverlap(PhaseOf(kNonTRIM), c, TestG(SiteOf(c,gSite),ga));
        double eg=0.0; for (size_t i=0;i<bb.n;i++) eg+=std::real(std::conj(ubar[i])*bv[i]);
        return Pair{eg, ReTr(Abar, bb.ls->MakeLocalGaussian(PhaseOf(kNonTRIM), c, &c, TestOp))};
    };
    auto rich=[](auto E, double h)
    {
        auto central=[&](double s){ const Pair p=E(s), m=E(-s); return Pair{(p.S-m.S)/(2*s), (p.T-m.T)/(2*s)}; };
        const Pair a=central(0.5*h), c=central(h);
        return Pair{(4.0*a.S-c.S)/3.0, (4.0*a.T-c.T)/3.0};
    };
    double bigG=0.0, bigL=0.0, worstG=0.0, worstL=0.0;
    auto tally=[&](const char* what, double anG, double anL, const Pair& fd)
    {
        std::printf("  [PP pullback] %-22s %-10s g: analytic % .10e FD % .10e diff %.2e   local: analytic % .10e FD % .10e diff %.2e\n",
                    x.what, what, anG, fd.S, anG-fd.S, anL, fd.T, anL-fd.T);
        bigG=qchem::NanMax(bigG,std::fabs(fd.S)); worstG=qchem::NanMax(worstG,std::fabs(anG-fd.S));
        bigL=qchem::NanMax(bigL,std::fabs(fd.T)); worstL=qchem::NanMax(worstL,std::fabs(anL-fd.T));
    };
    const double h=1e-3;
    for (size_t a=0;a<(full ? x.atoms.size() : 1);a++)
        for (int c=0;c<3;c++)
        {
            const Pair fd=rich([&](double s){ rvec3_t e(0,0,0); (c==0 ? e.x : c==1 ? e.y : e.z)=s; return energies(CellOf(x,a,e)); }, h);
            char what[16]; std::snprintf(what, sizeof what, "atom %zu %c", a, "xyz"[c]);
            tally(what, Comp(PG.gradient[a],c), Comp(PL.gradient[a],c), fd);
        }
    for (int u=0;u<3;u++)
        for (int v=0;v<3;v++)
        {
            if (!full && !(u==0 && v==1)) continue;
            const Pair fd=rich([&](double s){ return energies(CellOf(x,size_t(-1),rvec3_t(0,0,0),u,v,s)); }, h);
            char what[16]; std::snprintf(what, sizeof what, "strain %c%c", "xyz"[u], "xyz"[v]);
            tally(what, PG.virial(u+1,v+1), PL.virial(u+1,v+1), fd);
        }
    ASSERT_GT(bigG, 1e-4) << x.what << ": a vanishing projector pullback cannot show the walk is wired";
    ASSERT_GT(bigL, 1e-4) << x.what << ": a vanishing local-Gaussian pullback cannot show the walk is wired";
    EXPECT_LT(worstG, 1e-7*bigG) << x.what << ": the overlap-with-g pullback / virial is not the finite difference of Re Σ ū* b";
    EXPECT_LT(worstL, 1e-7*bigL) << x.what << ": the local-Gaussian pullback / virial is not the finite difference of Re Tr(Ā† M)";

    rvec3_t sG(0,0,0), sL(0,0,0);   // every atom's analytic gradient, whatever subset the FD took
    for (size_t a=0;a<x.atoms.size();a++) { sG=sG+PG.gradient[a]; sL=sL+PL.gradient[a]; }
    const double tG=std::max({std::fabs(sG.x),std::fabs(sG.y),std::fabs(sG.z)}), tL=std::max({std::fabs(sL.x),std::fabs(sL.y),std::fabs(sL.z)});
    std::printf("  [PP pullback] %-22s |Σ_A g_A|  g %.2e  local %.2e\n", x.what, tG, tL);
    EXPECT_LT(tG, 1e-12*std::max(1.0,bigG)) << x.what << ": a rigid translation moves nothing (the projector)";
    EXPECT_LT(tL, 1e-12*std::max(1.0,bigL)) << x.what << ": a rigid translation moves nothing (the local operator)";
}
} // namespace
TEST(M_LatticePullback, ProjectorAndLocalGaussianPullbacksAndVirialsAreTheirFiniteDifferences_Uncontracted) {PPPullbacksAreTheFiniteDifference(Si());}
TEST(M_LatticePullback, ProjectorAndLocalGaussianPullbacksAndVirialsAreTheirFiniteDifferences_Contracted)   {PPPullbacksAreTheFiniteDifference(H3());}
TEST(M_LatticePullback, ProjectorAndLocalGaussianPullbacksAndVirialsAreTheirFiniteDifferences_Spherical)    {PPPullbacksAreTheFiniteDifference(MnO(), false);}

// THE POINT-SET QUADRATURE PULLBACK (lane B 2026-11-19, READY 4: the δ XC on the Becke mesh): LatticeCollocation::BlochPointPullback against
// the central difference of E = Σ_q c_q Re Σ_ij D_ji conj(Φ_qi) Φ_qj, Φ = BlochPointValues: the gradient (atoms moved, points held), the
// per-point term (one point moved), and the moment (the whole cell, its atoms AND the points strained together, whose derivative is the
// moment alone: each point's own term cancels its centres' by translation).  The three fixtures, the non-TRIM k.
namespace {
void PointPullbackIsTheFiniteDifference(const Fixture& x)
{
    const UnitCell cell=CellOf(x);
    const Block b=Make(x, cell, 1e-14);
    ASSERT_TRUE(b.ls);
    const auto* lc=dynamic_cast<const LatticeCollocation*>(b.ls);
    ASSERT_TRUE(lc) << x.what << ": the block realises no collocation face";
    const chmat_t D=RandomHermitian(b.n, 0xC0FFEEULL+b.n);
    std::vector<rvec3_t> fpts;   // fractional points, a deterministic scatter (strained with the cell)
    unsigned long long r=0x9E3779B97F4A7C15ULL;
    auto next=[&]{ r^=r<<13; r^=r>>7; r^=r<<17; return double(r%100000)/100000.0; };
    for (int q=0;q<24;q++) fpts.push_back(rvec3_t(next(),next(),next()));
    rvec_t c(fpts.size());
    for (size_t q=0;q<c.size();q++) c[q]=0.3+next();
    auto Cart=[&](const UnitCell& cc){ rvec3vec_t p(fpts.size()); for (size_t q=0;q<fpts.size();q++) p[q]=cc.ToCartesian(fpts[q]); return p; };
    auto energy=[&](const UnitCell& cc, const rvec3vec_t& pts)
    {
        const Block bb=Make(x, cc, 1e-14);
        const auto* l=dynamic_cast<const LatticeCollocation*>(bb.ls);
        mat_t<dcmplx> Phi; l->BlochPointValues(pts, PhaseOf(kNonTRIM), cc, Phi);
        double e=0.0;
        for (size_t q=0;q<pts.size();q++)
        {
            dcmplx s(0.0);
            for (size_t i=0;i<bb.n;i++) for (size_t j=0;j<bb.n;j++) s+=dcmplx(D(j,i))*std::conj(Phi(q,i))*Phi(q,j);
            e+=c[q]*std::real(s);
        }
        return e;
    };
    const rvec3vec_t P0=Cart(cell);
    const auto pb=lc->BlochPointPullback(P0, c, D, PhaseOf(kNonTRIM), cell, &cell);
    ASSERT_EQ(pb.gradient.size(), x.atoms.size());
    ASSERT_EQ(pb.perPoint.size(), P0.size());
    const double h=1e-3;
    double big=0.0, worst=0.0;
    auto tally=[&](const char* what, double an, double fd)
    {
        std::printf("  [point pullback] %-22s %-14s analytic % .10e  FD % .10e  diff %.2e\n", x.what, what, an, fd, an-fd);
        big=qchem::NanMax(big,std::fabs(fd)); worst=qchem::NanMax(worst,std::fabs(an-fd));
    };
    auto rich=[](auto E, double hh){ auto ce=[&](double s){ return (E(s)-E(-s))/(2*s); }; return (4.0*ce(0.5*hh)-ce(hh))/3.0; };
    for (size_t a=0;a<x.atoms.size();a++)
        for (int k=0;k<3;k++)
        {
            const double fd=rich([&](double s){ rvec3_t e(0,0,0); (k==0 ? e.x : k==1 ? e.y : e.z)=s; return energy(CellOf(x,a,e), P0); }, h);
            char what[16]; std::snprintf(what, sizeof what, "atom %zu %c", a, "xyz"[k]);
            tally(what, Comp(pb.gradient[a],k), fd);
        }
    for (size_t q : {size_t(0), size_t(7)})
        for (int k=0;k<3;k++)
        {
            const double fd=rich([&](double s){ rvec3vec_t P=P0; (k==0 ? P[q].x : k==1 ? P[q].y : P[q].z)+=s; return energy(cell, P); }, h);
            char what[16]; std::snprintf(what, sizeof what, "point %zu %c", q, "xyz"[k]);
            tally(what, Comp(pb.perPoint[q],k), fd);
        }
    for (int u=0;u<3;u++)
        for (int v=0;v<3;v++)
        {
            const double fd=rich([&](double s){ const UnitCell cc=CellOf(x,size_t(-1),rvec3_t(0,0,0),u,v,s); return energy(cc, Cart(cc)); }, h);
            char what[16]; std::snprintf(what, sizeof what, "strain %c%c", "xyz"[u], "xyz"[v]);
            tally(what, pb.moment(u+1,v+1), fd);
        }
    ASSERT_GT(big, 1e-4) << x.what << ": a vanishing pullback cannot show the walk is wired";
    // + 2e-9: the basis's VALUE screen (PGData::Reaches, 1e-10, fixed) steps under a strain where a point sits at a function's reach -- the
    // H3 box's scattered points do (measured 2026-11-19: 5.6e-10 on strain zz of a 9e-4 component; every other <= 9e-11).
    EXPECT_LT(worst, 1e-7*big+2e-9) << x.what << ": the point-set pullback is not the finite difference of its quadrature";
}
} // namespace
TEST(M_LatticePullback, ThePointSetPullbackIsItsFiniteDifference_Uncontracted) {PointPullbackIsTheFiniteDifference(Si());}
TEST(M_LatticePullback, ThePointSetPullbackIsItsFiniteDifference_Contracted)   {PointPullbackIsTheFiniteDifference(H3());}
TEST(M_LatticePullback, ThePointSetPullbackIsItsFiniteDifference_Spherical)    {PointPullbackIsTheFiniteDifference(MnO());}

// THE GGA SIBLING (GGA stage 5c, lane S 2026-11-28): LatticeCollocation::BlochPointPullbackGGA against the central difference of
// E = Σ_q [c_q ρ(r_q) + b_q·∇ρ(r_q)], ρ = Re Σ_ij D_ji conj(Φ_qi) Φ_qj on BlochPointValues, at the non-TRIM k (complex phases: the Bloch
// arithmetic the real TRIM blocks never reach).  ∇ρ in the reference is the LDA pullback's per-point term (no Hessian), so the GGA part
// under test -- the ∇∇χ b jets and the y = D conj(b·∇Φ) weights -- shares no code with it.  The same three results as the LDA test (gradient, per point,
// moment with b held), and b = 0 is BlochPointPullback.
namespace {
void PointPullbackGGAIsTheFiniteDifference(const Fixture& x)
{
    const UnitCell cell=CellOf(x);
    const Block b=Make(x, cell, 1e-14);
    ASSERT_TRUE(b.ls);
    const auto* lc=dynamic_cast<const LatticeCollocation*>(b.ls);
    ASSERT_TRUE(lc) << x.what << ": the block realises no collocation face";
    const chmat_t D=RandomHermitian(b.n, 0xBADC0DEULL+b.n);
    std::vector<rvec3_t> fpts;
    unsigned long long r=0x9E3779B97F4A7C15ULL;
    auto next=[&]{ r^=r<<13; r^=r>>7; r^=r<<17; return double(r%100000)/100000.0; };
    for (int q=0;q<16;q++) fpts.push_back(rvec3_t(next(),next(),next()));
    rvec_t c(fpts.size()); rvec3vec_t bq(fpts.size());
    for (size_t q=0;q<c.size();q++) { c[q]=0.3+next(); bq[q]=rvec3_t(next()-0.5, next()-0.5, next()-0.5); }
    auto Cart=[&](const UnitCell& cc){ rvec3vec_t p(fpts.size()); for (size_t q=0;q<fpts.size();q++) p[q]=cc.ToCartesian(fpts[q]); return p; };
    auto rhoAt=[&](const LatticeCollocation* l, const UnitCell& cc, size_t n, const rvec3vec_t& pts)
    {
        mat_t<dcmplx> Phi; l->BlochPointValues(pts, PhaseOf(kNonTRIM), cc, Phi);
        rvec_t rho(pts.size());
        for (size_t q=0;q<pts.size();q++)
        {
            dcmplx s(0.0);
            for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) s+=dcmplx(D(j,i))*std::conj(Phi(q,i))*Phi(q,j);
            rho[q]=std::real(s);
        }
        return rho;
    };
    // ∇ρ off the LDA pullback: its perPoint is c_q ∇ρ(r_q) exactly (LatticeCollocation's doc), on the same images and screens, and is
    // itself FD-gated above.  (A finite-difference ∇ρ straddles the basis's fixed 1e-10 value screen and reads its step / δ, ~1e-7:
    // measured 2026-11-28 at δ 5e-4 / 1e-3 / 2e-3, the reference wandering by 1e-7 while the analytic value held.)
    auto energy=[&](const UnitCell& cc, const rvec3vec_t& pts)
    {
        const Block bb=Make(x, cc, 1e-14);
        const auto* l=dynamic_cast<const LatticeCollocation*>(bb.ls);
        const rvec_t rho=rhoAt(l, cc, bb.n, pts);
        const auto g=l->BlochPointPullback(pts, rvec_t(pts.size(), 1.0), D, PhaseOf(kNonTRIM), cc, &cc);
        double e=0.0;
        for (size_t q=0;q<pts.size();q++) e+=c[q]*rho[q]+bq[q]*g.perPoint[q];
        return e;
    };
    const rvec3vec_t P0=Cart(cell);
    const auto pb=lc->BlochPointPullbackGGA(P0, c, bq, D, PhaseOf(kNonTRIM), cell, &cell);
    ASSERT_EQ(pb.gradient.size(), x.atoms.size());
    ASSERT_EQ(pb.perPoint.size(), P0.size());
    // b = 0 is the LDA pullback (the GGA body with its extra terms zero; the LDA body is a separate loop, so agreement is to roundoff).
    {
        const auto g0=lc->BlochPointPullbackGGA(P0, c, rvec3vec_t(P0.size(), rvec3_t(0,0,0)), D, PhaseOf(kNonTRIM), cell, &cell);
        const auto l0=lc->BlochPointPullback(P0, c, D, PhaseOf(kNonTRIM), cell, &cell);
        double d=0.0, s=0.0;
        for (size_t a=0;a<x.atoms.size();a++) for (int k=0;k<3;k++) { d=qchem::NanMax(d,std::fabs(Comp(g0.gradient[a],k)-Comp(l0.gradient[a],k))); s=qchem::NanMax(s,std::fabs(Comp(l0.gradient[a],k))); }
        for (int u=1;u<=3;u++) for (int v=1;v<=3;v++) d=qchem::NanMax(d,std::fabs(g0.moment(u,v)-l0.moment(u,v)));
        EXPECT_LT(d, 1e-13*std::max(1.0,s)) << x.what << ": at b = 0 the GGA pullback is not the LDA one";
    }
    const double h=1e-3;
    double big=0.0, worst=0.0;
    auto tally=[&](const char* what, double an, double fd)
    {
        std::printf("  [GGA point pullback] %-22s %-14s analytic % .10e  FD % .10e  diff %.2e\n", x.what, what, an, fd, an-fd);
        big=qchem::NanMax(big,std::fabs(fd)); worst=qchem::NanMax(worst,std::fabs(an-fd));
    };
    auto rich=[](auto E, double hh){ auto ce=[&](double s){ return (E(s)-E(-s))/(2*s); }; return (4.0*ce(0.5*hh)-ce(hh))/3.0; };
    for (size_t a=0;a<x.atoms.size();a++)
        for (int k=0;k<3;k++)
        {
            const double fd=rich([&](double s){ rvec3_t e(0,0,0); (k==0 ? e.x : k==1 ? e.y : e.z)=s; return energy(CellOf(x,a,e), P0); }, h);
            char what[16]; std::snprintf(what, sizeof what, "atom %zu %c", a, "xyz"[k]);
            tally(what, Comp(pb.gradient[a],k), fd);
        }
    for (size_t q : {size_t(0), size_t(7)})
        for (int k=0;k<3;k++)
        {
            const double fd=rich([&](double s){ rvec3vec_t P=P0; (k==0 ? P[q].x : k==1 ? P[q].y : P[q].z)+=s; return energy(cell, P); }, h);
            char what[16]; std::snprintf(what, sizeof what, "point %zu %c", q, "xyz"[k]);
            tally(what, Comp(pb.perPoint[q],k), fd);
        }
    for (int u=0;u<3;u++)
        for (int v=0;v<3;v++)
        {
            const double fd=rich([&](double s){ const UnitCell cc=CellOf(x,size_t(-1),rvec3_t(0,0,0),u,v,s); return energy(cc, Cart(cc)); }, h);
            char what[16]; std::snprintf(what, sizeof what, "strain %c%c", "xyz"[u], "xyz"[v]);
            tally(what, pb.moment(u+1,v+1), fd);
        }
    ASSERT_GT(big, 1e-4) << x.what << ": a vanishing pullback cannot show the walk is wired";
    // The LDA test's gate (its + 2e-9 is the value screen's step under a strain).
    EXPECT_LT(worst, 1e-7*big+2e-9) << x.what << ": the GGA point-set pullback is not the finite difference of its quadrature";
    EXPECT_THROW((void)lc->BlochPointPullbackGGA(P0, c, rvec3vec_t(2), D, PhaseOf(kNonTRIM), cell, &cell), std::invalid_argument);
}
} // namespace
TEST(M_LatticePullback, TheGGAPointSetPullbackIsItsFiniteDifference_Uncontracted) {PointPullbackGGAIsTheFiniteDifference(Si());}
TEST(M_LatticePullback, TheGGAPointSetPullbackIsItsFiniteDifference_Contracted)   {PointPullbackGGAIsTheFiniteDifference(H3());}
TEST(M_LatticePullback, TheGGAPointSetPullbackIsItsFiniteDifference_Spherical)    {PointPullbackGGAIsTheFiniteDifference(MnO());}

TEST(M_LatticePullback, RefusesAMisSizedAdjointAndAMissingStructure)
{
    const Fixture x=Si();
    const UnitCell cell=CellOf(x);
    const Block b=Make(x, cell);
    ASSERT_TRUE(b.ls);
    EXPECT_THROW((void)b.ls->MakeLatticeOverlapPullback(PhasedWeights(chmat_t(b.n+1), PhaseOf(kNonTRIM)), cell, &cell), std::invalid_argument);
    EXPECT_THROW((void)b.ls->MakeLatticeKineticPullback(PhasedWeights(chmat_t(b.n), PhaseOf(kNonTRIM)), cell, nullptr), std::invalid_argument);
}

// THE k-FOLD OF THE GGA POINT PULLBACK (the PBE row's "k-folded GGA pullback", lane S 2026-11-29): BlochPointPullbackGGAFolded over two
// blocks of one basis at two k, each its own D, is the SUM of the two single-block BlochPointPullbackGGA calls (the functions, gradients and
// Hessian products evaluated once for both is an optimisation, never a different number).  The single call is FD-gated above.
namespace {
void FoldedGGAPullbackIsTheSumOfItsBlocks(const Fixture& x)
{
    const UnitCell cell=CellOf(x);
    const Block b=Make(x, cell, 1e-14);
    const auto* lc=dynamic_cast<const LatticeCollocation*>(b.ls);
    ASSERT_TRUE(lc) << x.what << ": the block realises no collocation face";
    const chmat_t D1=RandomHermitian(b.n, 0xFEEDULL+b.n), D2=RandomHermitian(b.n, 0xBEEFULL+b.n);
    const auto P1=PhaseOf(kNonTRIM), P2=PhaseOf(rvec3_t(-0.125,0.375,0.0));
    unsigned long long r=0x9E3779B97F4A7C15ULL;
    auto next=[&]{ r^=r<<13; r^=r>>7; r^=r<<17; return double(r%100000)/100000.0; };
    rvec3vec_t pts(16); for (size_t q=0;q<pts.size();q++) pts[q]=cell.ToCartesian(rvec3_t(next(),next(),next()));
    rvec_t c(pts.size()); rvec3vec_t bq(pts.size());
    for (size_t q=0;q<c.size();q++) { c[q]=0.3+next(); bq[q]=rvec3_t(next()-0.5, next()-0.5, next()-0.5); }
    const auto s1=lc->BlochPointPullbackGGA(pts, c, bq, D1, P1, cell, &cell);
    const auto s2=lc->BlochPointPullbackGGA(pts, c, bq, D2, P2, cell, &cell);
    const auto f =lc->BlochPointPullbackGGAFolded(pts, c, bq, {{&D1,&P1}, {&D2,&P2}}, cell, &cell);
    double d=0.0, s=0.0;
    for (size_t a=0;a<x.atoms.size();a++) for (int k=0;k<3;k++)
    { d=qchem::NanMax(d,std::fabs(Comp(f.gradient[a],k)-Comp(s1.gradient[a],k)-Comp(s2.gradient[a],k))); s=qchem::NanMax(s,std::fabs(Comp(s1.gradient[a],k))); }
    for (size_t q=0;q<pts.size();q++) for (int k=0;k<3;k++)
        d=qchem::NanMax(d,std::fabs(Comp(f.perPoint[q],k)-Comp(s1.perPoint[q],k)-Comp(s2.perPoint[q],k)));
    for (int u=1;u<=3;u++) for (int v=1;v<=3;v++) { d=qchem::NanMax(d,std::fabs(f.moment(u,v)-s1.moment(u,v)-s2.moment(u,v))); s=qchem::NanMax(s,std::fabs(s1.moment(u,v))); }
    ASSERT_GT(s, 1e-4) << x.what << ": a vanishing pullback cannot show the fold is wired";
    // Roundoff only: the fold sums its terms' weights per (point, image) before one multiply, the two calls multiply then add, over
    // ~16 points x the images x the functions (~1e4 terms of eps 1e-16 each).
    EXPECT_LT(d, 1e-12*std::max(1.0,s)) << x.what << ": the folded GGA pullback is not the sum of its blocks'";
    EXPECT_THROW((void)lc->BlochPointPullbackGGAFolded(pts, c, rvec3vec_t(2), {{&D1,&P1}}, cell, &cell), std::invalid_argument);
}
} // namespace
TEST(M_LatticePullback, TheFoldedGGAPointSetPullbackIsTheSumOfItsBlocks_Uncontracted) {FoldedGGAPullbackIsTheSumOfItsBlocks(Si());}
TEST(M_LatticePullback, TheFoldedGGAPointSetPullbackIsTheSumOfItsBlocks_Contracted)   {FoldedGGAPullbackIsTheSumOfItsBlocks(H3());}
TEST(M_LatticePullback, TheFoldedGGAPointSetPullbackIsTheSumOfItsBlocks_Spherical)    {FoldedGGAPullbackIsTheSumOfItsBlocks(MnO());}
