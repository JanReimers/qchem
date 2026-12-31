// File: Hubbard.C  DFT+U unit gates -- the LowdinProjector pair on a synthetic block, no SCF.
//
// The property the term rests on is that the occupation-matrix FORWARD and the potential ADJOINT are the
// same T = S^{1/2}[:,M] contracted both ways, so H = dE/dD holds exactly; and that Loewdin occupations of
// an idempotent density (projected onto a manifold that spans it) are exactly 0 or 1.
//
// INCREMENT 2 (the SlotTable gate): a (U_eg, U_t2g) Uirrep reproduces E_U and W by hand, and equal Uirrep is
// bit-identical with the manifold-averaged U.  The group theory under the slots (irreps, branching, labelling)
// is gated in UTSymmetry IsotypicDecomposition.* (OOD-SOLID-Cleanup V1.40).
#include "gtest/gtest.h"
#include <algorithm>
#include <complex>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>
import qchem.Hamiltonian.Internal.Hubbard;   // LowdinProjector, SlotTable (unit tests may import Internal)
import qchem.Symmetry.Molecule.LMultipletRep;   // CartesianRepFactory, SphericalRepFactory
import qchem.Symmetry.Molecule.OperationRep;  // AoLMultiplet
import qchem.Math.SolidHarmonics;                    // Math::SphericalLMultiplet(2)
import qchem.Types;
import qchem.Blaze;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
import qchem.Structure;                       // Molecule: the sites a +U set lives on (the set hand-in gate)
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;   // a d basis in both kinds
import qchem.BasisSet.AtomCentredSet;        // GaussianAtomCentredSet

using namespace qchem;
using namespace qchem::Hamiltonian;

namespace
{
// A 4-function block whose overlap is a mildly non-orthogonal SPD matrix; manifold = functions {1,2}.
hmat_t<double> OverlapR()
{
    hmat_t<double> S(4);
    for (size_t i=0;i<4;i++) S(i,i)=1.0;
    S(0,1)=0.2; S(0,2)=-0.1; S(0,3)=0.05; S(1,2)=0.3; S(1,3)=-0.15; S(2,3)=0.1;
    return S;
}
hmat_t<dcmplx> OverlapC()
{
    hmat_t<dcmplx> S(4);
    for (size_t i=0;i<4;i++) S(i,i)=1.0;
    S(0,1)=dcmplx(0.2,0.05); S(0,2)=dcmplx(-0.1,0.0); S(0,3)=dcmplx(0.05,-0.02);
    S(1,2)=dcmplx(0.3,0.1);  S(1,3)=dcmplx(-0.15,0.0); S(2,3)=dcmplx(0.1,0.03);
    return S;
}
const std::vector<std::vector<size_t>> M{{1,2}};
}

//---------------------------------------------------------------------------------------------------
TEST(LowdinProjector, ForwardAndAdjointAreExactlyAdjoint_Real)
{
    const LowdinProjector<double> P(OverlapR(), M);
    EXPECT_EQ(P.NumCoefficients(), 4u);   // 2x2 flattened
    hmat_t<double> D(4); D(0,0)=1.3; D(0,1)=-0.7; D(0,2)=0.2; D(0,3)=0.1; D(1,1)=2.1; D(1,2)=0.4; D(1,3)=-0.3; D(2,2)=0.6; D(2,3)=0.05; D(3,3)=0.9;
    const rvec_t W{0.9, -0.4, -0.4, 1.7};   // a symmetric 2x2, flattened
    const rvec_t n=P.Forward(D).Vector();
    double lhs=0.0; for (size_t a=0;a<4;a++) lhs+=W[a]*n[a];
    const hmat_t<double> V=P.Adjoint(W);
    double rhs=0.0; for (size_t i=0;i<4;i++) for (size_t j=0;j<4;j++) rhs+=V(i,j)*D(i,j);
    EXPECT_NEAR(lhs, rhs, 1e-13) << "Tr(W n) != Tr(V D): the pair is not adjoint";
}

TEST(LowdinProjector, ForwardAndAdjointAreExactlyAdjoint_Complex)
{
    const LowdinProjector<dcmplx> P(OverlapC(), M);
    hmat_t<dcmplx> D(4);
    D(0,0)=1.3; D(0,1)=dcmplx(-0.7,0.2); D(0,2)=dcmplx(0.2,-0.1); D(0,3)=0.1; D(1,1)=2.1; D(1,2)=dcmplx(0.4,0.3); D(1,3)=-0.3; D(2,2)=0.6; D(2,3)=dcmplx(0.05,0.02); D(3,3)=0.9;
    const rvec_t W{0.9, -0.4, -0.4, 1.7};
    const rvec_t n=P.Forward(D).Vector();
    double lhs=0.0; for (size_t a=0;a<4;a++) lhs+=W[a]*n[a];
    const hmat_t<dcmplx> V=P.Adjoint(W);
    dcmplx rhs=0.0; for (size_t i=0;i<4;i++) for (size_t j=0;j<4;j++) rhs+=V(i,j)*std::conj(dcmplx(D(i,j)));
    // With a REAL symmetric W the forward keeps only Re(T^dag D T), so the adjoint identity holds on the
    // real part; Tr(V D) is real for Hermitian V, D.
    EXPECT_NEAR(lhs, std::real(rhs), 1e-13);
    EXPECT_NEAR(std::imag(rhs), 0.0, 1e-13);
}

//---------------------------------------------------------------------------------------------------
// An idempotent density living entirely inside the manifold: D = S^{-1/2} P S^{-1/2} with P a projector
// onto Loewdin-orthogonal functions {1}. Its Loewdin occupation matrix is P restricted -- eigenvalues {1,0}.
TEST(LowdinProjector, AnIdempotentDensityInTheManifoldHasOccupations0And1)
{
    const hmat_t<double> S=OverlapR();
    rvec_t w; rmat_t V; blazem::eigen(S, w, V);
    rmat_t Sinvh(4,4);
    for (size_t i=0;i<4;i++) for (size_t j=0;j<4;j++)
    { double s=0; for (size_t k=0;k<4;k++) s+=V(i,k)*V(j,k)/std::sqrt(w[k]); Sinvh(i,j)=s; }
    // D = S^{-1/2} e1 e1^T S^{-1/2}: one electron in Loewdin function 1 (a member of the manifold).
    hmat_t<double> D(4);
    for (size_t i=0;i<4;i++) for (size_t j=i;j<4;j++) D(i,j)=Sinvh(i,1)*Sinvh(j,1);
    const LowdinProjector<double> P(S, M);
    const rvec_t n=P.Forward(D).Vector();           // the 2x2 block over {1,2}: should be [[1,0],[0,0]]
    EXPECT_NEAR(n[0], 1.0, 1e-12);
    EXPECT_NEAR(n[1], 0.0, 1e-12);
    EXPECT_NEAR(n[2], 0.0, 1e-12);
    EXPECT_NEAR(n[3], 0.0, 1e-12);
    EXPECT_NEAR(P.Integrate(n), 1.0, 1e-12);   // the manifold charge
}

//---------------------------------------------------------------------------------------------------
TEST(LowdinProjector, TheFactoredForwardAgreesWithTheUnfactoredOne)
{
    const LowdinProjector<double> P(OverlapR(), M);
    rmat_t L(4,2); L(0,0)=1.0; L(0,1)=0.2; L(1,0)=-0.5; L(1,1)=1.5; L(2,0)=0.3; L(2,1)=-0.4; L(3,0)=0.1; L(3,1)=0.7;
    hmat_t<double> D(4);
    for (size_t i=0;i<4;i++) for (size_t j=i;j<4;j++) { double s=0; for (size_t m=0;m<2;m++) s+=L(i,m)*L(j,m); D(i,j)=s; }
    const rvec_t a=P.Forward(D).Vector(), b=P.Forward(L).Vector();
    ASSERT_EQ(a.size(), b.size());
    for (size_t k=0;k<a.size();k++) EXPECT_NEAR(a[k], b[k], 1e-13);
}

//=============================================================================== the ATOMIC-SET pair (D4)
// doc/HubbardProjectorPlan.md D4: projector functions that are NOT basis functions, handed over as B = <chi|set>
// and the set's own overlap O.  A set INSIDE the block's span (chi_set = phi X0) makes the oracle exact:
// B = S X0, O = X0^dag S X0, and the ortho-atomic functions are phi X0 O^{-1/2}.
namespace
{
// Three set functions over the 4-function complex block: manifold 0 = {0} (m=1), manifold 1 = {1,2} (m=2).
mat_t<dcmplx> SetCoefficients()
{
    mat_t<dcmplx> X0(4,3);
    X0(0,0)=0.9;              X0(0,1)=dcmplx(0.1,0.2);  X0(0,2)=0.0;
    X0(1,0)=dcmplx(0.2,-0.1); X0(1,1)=0.8;              X0(1,2)=dcmplx(-0.3,0.1);
    X0(2,0)=0.1;              X0(2,1)=dcmplx(0.0,0.3);  X0(2,2)=1.1;
    X0(3,0)=-0.2;             X0(3,1)=0.4;              X0(3,2)=dcmplx(0.2,0.2);
    return X0;
}
hmat_t<dcmplx> Gram(const mat_t<dcmplx>& X, const hmat_t<dcmplx>& S)   // X^dag S X
{
    const mat_t<dcmplx> G=blazem::ctrans(X)*mat_t<dcmplx>(S)*X;
    hmat_t<dcmplx> H(G.rows());
    for (size_t a=0;a<G.rows();a++) for (size_t b=a;b<G.rows();b++) H(a,b)= a==b ? dcmplx(std::real(G(a,a)),0.0) : G(a,b);
    return H;
}
mat_t<dcmplx> InvSqrt(const hmat_t<dcmplx>& O)
{
    rvec_t w; mat_t<dcmplx> V; blazem::eigen(O, w, V);
    mat_t<dcmplx> R(O.rows(),O.rows(),dcmplx(0.0));
    for (size_t a=0;a<O.rows();a++) for (size_t b=0;b<O.rows();b++) for (size_t k=0;k<O.rows();k++) R(a,b)+=V(a,k)*std::conj(V(b,k))/std::sqrt(w[k]);
    return R;
}
const std::vector<size_t> setSizes{1,2};
}

TEST(LowdinProjector, AtomicSet_ForwardAndAdjointAreExactlyAdjoint)
{
    const hmat_t<dcmplx> S=OverlapC();
    const mat_t<dcmplx> X0=SetCoefficients();
    const mat_t<dcmplx> B=mat_t<dcmplx>(S)*X0;
    for (const std::vector<bool>& ortho : {std::vector<bool>{}, std::vector<bool>{true,true}, std::vector<bool>{false,true}})
    {
        const auto P=LowdinProjector<dcmplx>::Atomic(B, Gram(X0,S), setSizes, ortho);
        ASSERT_EQ(P.NumCoefficients(), 5u);          // 1 + 4
        hmat_t<dcmplx> D(4);
        D(0,0)=1.3; D(0,1)=dcmplx(-0.7,0.2); D(0,2)=dcmplx(0.2,-0.1); D(0,3)=0.1; D(1,1)=2.1; D(1,2)=dcmplx(0.4,0.3); D(1,3)=-0.3; D(2,2)=0.6; D(2,3)=dcmplx(0.05,0.02); D(3,3)=0.9;
        const rvec_t W{0.7, 0.9, -0.4, -0.4, 1.7};
        const rvec_t n=P.Forward(D).Vector();
        double lhs=0.0; for (size_t a=0;a<W.size();a++) lhs+=W[a]*n[a];
        const hmat_t<dcmplx> V=P.Adjoint(W);
        dcmplx rhs=0.0; for (size_t i=0;i<4;i++) for (size_t j=0;j<4;j++) rhs+=V(i,j)*std::conj(dcmplx(D(i,j)));
        EXPECT_NEAR(lhs, std::real(rhs), 1e-13);
        // Q = T^dagger: an orbital's coefficients on the manifold functions are its projector amplitudes.
        for (size_t M=0;M<P.NumManifolds();M++)
            for (size_t a=0;a<P.Size(M);a++) for (size_t i=0;i<4;i++) EXPECT_EQ(P.Coefficients(M)(a,i), std::conj(P.T(M)(i,a)));
    }
}

// The ortho-atomic functions phi X0 O^{-1/2} are S-orthonormal AS A SET; an idempotent density holding one
// electron in the second of them gives manifold 1 the occupations {1, 0} and manifold 0 nothing -- exactly.
TEST(LowdinProjector, AtomicSet_OrthoAtomicOccupationsAre0And1)
{
    const hmat_t<dcmplx> S=OverlapC();
    const mat_t<dcmplx> X0=SetCoefficients();
    const mat_t<dcmplx> B=mat_t<dcmplx>(S)*X0;
    const hmat_t<dcmplx> O=Gram(X0,S);
    const auto P=LowdinProjector<dcmplx>::Atomic(B, O, setSizes, {true,true});

    mat_t<dcmplx> T(4,3);                                   // all the set's T columns: S X, X = X0 O^{-1/2}
    for (size_t i=0;i<4;i++) { T(i,0)=P.T(0)(i,0); T(i,1)=P.T(1)(i,0); T(i,2)=P.T(1)(i,1); }
    const hmat_t<dcmplx> I3=LowdinProjector<dcmplx>::Represented(T, S);   // X^dag S X
    for (size_t a=0;a<3;a++) for (size_t b=0;b<3;b++) EXPECT_NEAR(std::abs(I3(a,b)-dcmplx(a==b?1.0:0.0)), 0.0, 1e-12);

    const mat_t<dcmplx> X=X0*InvSqrt(O);
    hmat_t<dcmplx> D(4);
    for (size_t i=0;i<4;i++) for (size_t j=i;j<4;j++) D(i,j)= i==j ? dcmplx(std::norm(X(i,1)),0.0) : X(i,1)*std::conj(X(j,1));
    const rvec_t n=P.Forward(D).Vector();                            // [n0 | n1 (2x2)]
    EXPECT_NEAR(n[0], 0.0, 1e-12);
    EXPECT_NEAR(n[1], 1.0, 1e-12);
    EXPECT_NEAR(n[2], 0.0, 1e-12);
    EXPECT_NEAR(n[3], 0.0, 1e-12);
    EXPECT_NEAR(n[4], 0.0, 1e-12);
    EXPECT_NEAR(P.Integrate(n), 1.0, 1e-12);
}

// Represented == O for a set inside the span (the "captured" diagnostic reads 1); a set function OUTSIDE the
// span is captured only in part, and the atomic manifold's T is B itself.
TEST(LowdinProjector, AtomicSet_RepresentedOverlap)
{
    const hmat_t<dcmplx> S=OverlapC();
    const mat_t<dcmplx> X0=SetCoefficients();
    const hmat_t<dcmplx> O=Gram(X0,S);
    const hmat_t<dcmplx> R=LowdinProjector<dcmplx>::Represented(mat_t<dcmplx>(S)*X0, S);
    for (size_t a=0;a<3;a++) for (size_t b=0;b<3;b++) EXPECT_NEAR(std::abs(R(a,b)-O(a,b)), 0.0, 1e-12);

    const mat_t<dcmplx> B=mat_t<dcmplx>(S)*X0;
    const auto P=LowdinProjector<dcmplx>::Atomic(B, O, setSizes, {});
    for (size_t i=0;i<4;i++) EXPECT_EQ(P.T(1)(i,1), B(i,2));
    EXPECT_TRUE(P.Columns(0).empty());
}

TEST(LowdinProjector, AtomicSet_RefusesABrokenInput)
{
    const hmat_t<dcmplx> S=OverlapC();
    const mat_t<dcmplx> X0=SetCoefficients();
    const mat_t<dcmplx> B=mat_t<dcmplx>(S)*X0;
    EXPECT_THROW(LowdinProjector<dcmplx>::Atomic(B, Gram(X0,S), {1,1}, {}), std::invalid_argument);   // sizes != columns
    mat_t<dcmplx> Xdup=X0; for (size_t i=0;i<4;i++) Xdup(i,2)=Xdup(i,1);                              // two equal functions
    EXPECT_THROW(LowdinProjector<dcmplx>::Atomic(mat_t<dcmplx>(S)*Xdup, Gram(Xdup,S), setSizes, {true,true}), std::runtime_error);
}

//=============================================================================================== increment 2
namespace
{
using Symmetry::Molecule::AoLMultiplet;

//! ONE d LMultiplet as a basis reports it: the raw real harmonics' rep, and per-component norms N = 1/|chi_m|
//! (angular norms^2 of xy, yz, z^2-(x^2+y^2)/2, xz, x^2-y^2 are 4pi/15, 4pi/15, 4pi/5, 4pi/15, 16pi/15 --
//! the ratio 1 : 3 : 4 that makes the RAW rep non-orthogonal and the normalised one orthogonal).
AoLMultiplet DMultiplet(size_t offset=0)
{
    AoLMultiplet sh;
    sh.lMultipletType=2; sh.center=rvec3_t(0,0,0); sh.offset=offset;
    sh.rep=Symmetry::Molecule::SphericalRepFactory(2);
    sh.norm=rvec_t{1.0, 1.0, 1.0/std::sqrt(3.0), 1.0, 0.5};
    return sh;
}

//! O_h as the 48 signed permutation matrices.
std::vector<rmat3_t> Oh()
{
    std::vector<rmat3_t> ops;
    int perm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for (auto& pm : perm)
        for (int sgn=0; sgn<8; sgn++)
        {
            rmat3_t R(0,0,0, 0,0,0, 0,0,0);
            for (int r=0;r<3;r++) R(r, pm[r]) = ((sgn>>r)&1) ? -1.0 : 1.0;
            ops.push_back(R);
        }
    return ops;
}
//! A symmetric n = Sum_k c_k P_k over the site projectors (exactly site-symmetric, degenerate per irrep).
rsmat_t FromProjectors(const SlotTable& sym, const std::vector<double>& c)
{
    const size_t m=sym.Size();
    rmat_t n(m,m,0.0);
    for (size_t k=0;k<c.size();k++) n+=c[k]*sym.Projector(k);
    rsmat_t out(m);
    for (size_t a=0;a<m;a++) for (size_t b=a;b<m;b++) out(a,b)=n(a,b);
    return out;
}
double MaxAbs(const rmat_t& A) { double m=0; for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) m=qchem::NanMax(m, std::abs(A(i,j))); return m; }
}

TEST(SlotTable, AnOhSymmetricOccupationGetsATwoSlotUirrepEnergyAndPotentialByHand)
{
    const std::vector<rmat_t> D=Symmetry::Molecule::BuildOnSiteRep({DMultiplet()}, Oh());
    const SlotTable sym(D, D);
    const double b=0.35, a=0.90;                             // e_g and t2g occupations (slot order: e_g first)
    const rsmat_t n=FromProjectors(sym, {b, a});
    rvec_t lam; rmat_t v;
    const auto L=sym.Label(n, lam, v);
    ASSERT_EQ(L.branch.size(), 5u);
    EXPECT_NEAR(L.purity, 1.0, 1e-10);
    rvec_t byslot(2, 0.0); std::vector<int> count(2,0);
    for (size_t i=0;i<5;i++) { byslot[L.branch[i]]+=lam[i]; count[L.branch[i]]++; }
    EXPECT_EQ(count[0], 2); EXPECT_EQ(count[1], 3);
    EXPECT_NEAR(byslot[0], 2*b, 1e-12); EXPECT_NEAR(byslot[1], 3*a, 1e-12);
    // Hand values: E_U = 2 U_eg/2 b(1-b) + 3 U_t2g/2 a(1-a);  W = U_eg(1/2-b) P_eg + U_t2g(1/2-a) P_t2g.
    const double Ueg=0.10, Ut2g=0.20;
    rmat_t W;
    const double EU=DudarevInSlots(n, v, L.branch, {Ueg, Ut2g}, 0.0, W);
    EXPECT_NEAR(EU, Ueg*b*(1-b) + 1.5*Ut2g*a*(1-a), 1e-13);
    const rmat_t Whand=Ueg*(0.5-b)*sym.Projector(0)+Ut2g*(0.5-a)*sym.Projector(1);
    EXPECT_NEAR(MaxAbs(W-Whand), 0.0, 1e-12);
    // Equal Uirrep IS the manifold-averaged U, bit for bit.
    rmat_t W1, W2;
    const double E1=DudarevInSlots(n, v, L.branch, {0.147, 0.147}, 0.0, W1);
    const double E2=DudarevInSlots(n, v, {},     {},             0.147, W2);
    EXPECT_EQ(E1, E2);
    EXPECT_EQ(MaxAbs(W1-W2), 0.0);
}

//! Label n, then the functional on it: what Hubbard_U::Analyse does for one manifold.
double LabelledDudarev(const SlotTable& sym, const rsmat_t& n, const std::vector<double>& Uirrep, double U, rmat_t& W)
{
    rvec_t lam; rmat_t v;
    const auto L=sym.Label(n, lam, v);
    return DudarevInSlots(n, v, L.branch, Uirrep, U, W);
}

//! OCCUPATIONS THAT ARE CLOSE BUT NOT EQUAL (2026-12-30, FixedDCanary.MnO_raster_U on another CPU): the labelling treats eigenvalues within 1e-7 as
//! one cluster and rotates their vectors, which are then n's eigenvectors only to 1e-7.  Neither the energy nor the potential may notice.  Three
//! d multiplets (one slot then holds several copies, which the eigensolver may mix at will), near-empty, eigenvalues ~1e-8 apart.
//!   one U    W = U(1/2 - n), E_U = U/2 Tr(n - n^2), whatever the vectors are;
//!   two U's  n commutes with the slots' projectors P_k: W = Sum_k U_k(1/2 - n) P_k, E_U = Sum_k U_k/2 Tr[P_k(n - n^2)];
//!   both     W = dE_U/dn by central differences.  E_U is quadratic in n at fixed slots, so the difference is exact but for roundoff, u/h ~ 1e-14.
//!            Two U's differentiate along site-symmetric directions, which keep the slots; one U along any.
TEST(SlotTable, NearlyDegenerateOccupationsGiveThePotentialOfNItself)
{
    const std::vector<rmat_t> D=Symmetry::Molecule::BuildOnSiteRep({DMultiplet(0), DMultiplet(5), DMultiplet(10)}, Oh());
    const SlotTable sym(D, D);
    const size_t m=sym.Size();
    ASSERT_EQ(m, 15u);
    auto copies=[m](const double (&c)[3][3])   // c (x) 1_5: mixes the three copies, commutes with every operation
    {
        rmat_t x(m,m,0.0);
        for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++) if (i%5==j%5) x(i,j)=c[i/5][j/5];
        return x;
    };
    auto symmetric=[m](const rmat_t& x) { rsmat_t s(m); for (size_t i=0;i<m;i++) for (size_t j=i;j<m;j++) s(i,j)=0.5*(x(i,j)+x(j,i)); return s; };
    auto trace=[m](const rmat_t& x) { double t=0.0; for (size_t i=0;i<m;i++) t+=x(i,i); return t; };
    const rmat_t n=copies({{3e-8, 1e-8, -2e-8}, {1e-8, 5e-8, 1.5e-8}, {-2e-8, 1.5e-8, 4e-8}});

    rvec_t lam; rmat_t v;
    const auto L=sym.Label(symmetric(n), lam, v);
    EXPECT_NEAR(L.purity, 1.0, 1e-10);
    const rmat_t N=blazem::trans(v)*n*v;
    for (size_t i=0;i<m;i++) EXPECT_NEAR(lam[i], N(i,i), 1e-15) << "each named vector carries its own occupation";

    rmat_t half(m,m,0.0); for (size_t a=0;a<m;a++) half(a,a)=0.5;
    const rmat_t Peg=sym.Projector(0), Pt2g=sym.Projector(1), nn=n-n*n;
    const double U=0.147, Ueg=0.10, Ut2g=0.20;
    rmat_t W1, W2;
    const double E1=LabelledDudarev(sym, symmetric(n), {},          U,   W1);
    const double E2=LabelledDudarev(sym, symmetric(n), {Ueg, Ut2g}, 0.0, W2);
    EXPECT_NEAR(E1, 0.5*U*trace(nn), 1e-15);
    EXPECT_NEAR(E2, 0.5*(Ueg*trace(Peg*nn)+Ut2g*trace(Pt2g*nn)), 1e-15);
    EXPECT_LT(MaxAbs(W1-U*(half-n)), 1e-14);
    EXPECT_LT(MaxAbs(W2-(half-n)*(Ueg*Peg+Ut2g*Pt2g)), 1e-14);

    auto differs=[&](const rmat_t& dn, const std::vector<double>& Uirrep, double Uone, const rmat_t& W)
    {
        const double h=1e-2;
        rmat_t unused;
        const double slope=(LabelledDudarev(sym, symmetric(n+h*dn), Uirrep, Uone, unused)-LabelledDudarev(sym, symmetric(n-h*dn), Uirrep, Uone, unused))/(2*h);
        return std::abs(slope-trace(W*dn));
    };
    const rmat_t mix=copies({{1.0, -0.6, 0.3}, {-0.6, -0.8, 0.9}, {0.3, 0.9, 0.5}});
    rmat_t any(m,m,0.0);
    for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++) any(i,j)=std::cos(double(1+i+j+i*j));
    EXPECT_LT(differs(any, {}, U, W1), 1e-12) << "one U: W is dE/dn along any direction";
    EXPECT_LT(differs(mix, {}, U, W1), 1e-12);
    EXPECT_LT(differs(mix, {Ueg, Ut2g}, 0.0, W2), 1e-12) << "two U's: W is dE/dn along a site-symmetric direction";
    EXPECT_LT(differs(rmat_t(mix*Peg), {Ueg, Ut2g}, 0.0, W2), 1e-12);
}


// A manifold is the 2l+1 harmonics: the six Cartesian d functions have an s among them, and are refused by name.
TEST(Hubbard_U, ACartesianDSetIsNoManifold)
{
    auto st=std::make_shared<Molecule>();
    st->Insert(Site{25, rvec3_t(0,0,0)});
    HubbardManifold M{0, 2, 0.1};
    M.projector=HubbardProjectorKind::SiteLMultiplets;
    const Hubbard_U term(st, {M}, SpinGroup::UnPolarized);
    using BasisSet::Gaussian::Angular;
    auto select=[&](Angular angular)
    {
        std::unique_ptr<BasisSet::Real_BS> bs(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, st.get(), BasisSet::Gaussian::Engine::MnD, angular));
        std::vector<size_t> perSet;
        for (auto b : bs->Iterate<BasisSet::Real_OIBS>())
            for (const auto& set : term.Select(*b).lMultiplets.at(0)) perSet.push_back(set.nComponents());
        return perSet;
    };
    const std::vector<size_t> spherical=select(Angular::Spherical);
    ASSERT_FALSE(spherical.empty());
    for (size_t n : spherical) EXPECT_EQ(n, 5u);
    try {select(Angular::Cartesian); ADD_FAILURE() << "six functions were taken for a d manifold";}
    catch (const std::runtime_error& e) {EXPECT_NE(std::string(e.what()).find("is CARTESIAN (6"), std::string::npos) << e.what();}
}

// THE +U SET HAND-IN (lane S 2026-12-20): the run builds the pseudo-atomic projector set once per point and hands it to every Hamiltonian
// there, so it must be THE set the manifolds make.  Accepted: Hubbard_U::MakeSet's own.  Refused, by name: a set with another radial, one on
// another site, one with a manifold missing, and any set on a site-LMultiplet run.  A null set means "build it": the term then builds the same.
TEST(Hubbard_U, AHandedInProjectorSetIsCheckedAgainstTheManifolds)
{
    auto st=std::make_shared<Molecule>();
    st->Insert(Site{8, rvec3_t(0,0,0)});
    st->Insert(Site{8, rvec3_t(2.3,0,0)});
    auto manifold=[](size_t site, double alpha)
    {
        HubbardManifold M{site, 1, 0.1};
        M.atomicFunction={{1.0, 0, alpha}, {0.5, 0, 0.3*alpha}};
        return M;
    };
    const std::vector<HubbardManifold> two{manifold(0, 2.0), manifold(1, 2.0)};
    const auto set=Hubbard_U::MakeSet(*st, two);
    ASSERT_TRUE(set);
    EXPECT_EQ(set->Count(), 2u);
    EXPECT_EQ(Hubbard_U::SetDiffers(set.get(), *st, two), "");
    EXPECT_NO_THROW(Hubbard_U(st, two, SpinGroup::UnPolarized, set)) << "its own set";
    EXPECT_NO_THROW(Hubbard_U(st, two, SpinGroup::UnPolarized)) << "no set: built here";
    // A U move keeps the set: the set reads sites, l and radials only.
    std::vector<HubbardManifold> moved=two; moved[1].U=0.3;
    EXPECT_EQ(Hubbard_U::SetDiffers(set.get(), *st, moved), "");

    auto refused=[&](const std::vector<HubbardManifold>& ms, const std::string& word)
    {
        EXPECT_NE(Hubbard_U::SetDiffers(set.get(), *st, ms).find(word), std::string::npos) << word;
        try {Hubbard_U(st, ms, SpinGroup::UnPolarized, set); ADD_FAILURE() << "accepted a set that is not theirs ("<<word<<")";}
        catch (const std::invalid_argument& e) {EXPECT_NE(std::string(e.what()).find(word), std::string::npos) << e.what();}
    };
    refused({manifold(0, 2.0), manifold(1, 2.5)}, "radial");
    refused({manifold(0, 2.0), manifold(0, 2.0)}, "centre");
    refused({manifold(0, 2.0)},                   "manifolds");
    std::vector<HubbardManifold> lowdin=two;
    for (auto& M : lowdin) {M.projector=HubbardProjectorKind::SiteLMultiplets; M.atomicFunction.clear();}
    EXPECT_FALSE(Hubbard_U::MakeSet(*st, lowdin)) << "the site-LMultiplet route takes no set";
    try {Hubbard_U(st, lowdin, SpinGroup::UnPolarized, set); ADD_FAILURE() << "a set on a site-LMultiplet run was accepted";}
    catch (const std::invalid_argument& e) {EXPECT_NE(std::string(e.what()).find("site-LMultiplet"), std::string::npos) << e.what();}
}
