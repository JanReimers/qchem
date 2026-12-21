// File: SCFAccelerator/tests/FDFloor.C  The [F,D] roundoff floor's rigorous transform bound (OpenWork row 381, ruling A 2026-12-20).
//
// The claim: TransformRoundoffBound bounds what the double-precision F' = V^T F V (the LASolver's own Transform, the production path)
// adds to [F',D'], at EVERY element and in the gate's Frobenius measure, against the same product taken in long double from the same double
// inputs (the extended-precision probe of row 381, lane H 2026-12-20, reduced to the transform).  The case is the one that floors: an
// UNCONTRACTED geometric s pool (the radial atom's High Gaussian pool, emin 0.01, beta 1.6) under a hydrogenic Z = 54 core Fock, built
// from the closed-form integrals of normalized s Gaussians -- so its F' cancels terms ~1e5 larger than its result, as Xe's does.
#include <gtest/gtest.h>
#include <cmath>
#include <vector>
#include <memory>
import qchem.SCFAccelerator.FDFloor;
import qchem.Blaze;

using namespace qchem;
using namespace qchem::SCFAccelerators;

namespace
{
using LD=long double;

//! Normalized s Gaussians exp(-a r^2): S_ij = (2 sqrt(a_i a_j)/p)^{3/2}, T_ij = 3 a_i a_j/p S_ij (with the 1/2), <1/r>_ij = 2 sqrt(p/pi) S_ij,
//! p = a_i + a_j.  F = T - Z <1/r>: the hydrogenic core Fock, every element exact to roundoff.
struct Pool { rsmat_t S, F; };
Pool HydrogenicPool(size_t N, double emin, double beta, double Z)
{
    std::vector<double> a(N); for (size_t i=0;i<N;i++) a[i]=emin*std::pow(beta,double(i));
    Pool P{rsmat_t(N), rsmat_t(N)};
    for (size_t i=0;i<N;i++) for (size_t j=0;j<=i;j++)
    {
        const double p=a[i]+a[j], s=std::pow(2.0*std::sqrt(a[i]*a[j])/p, 1.5);
        P.S(i,j)=s; P.F(i,j)=3.0*a[i]*a[j]/p*s - Z*2.0*std::sqrt(p/M_PI)*s;
    }
    return P;
}

std::vector<LD> MulLD(const std::vector<LD>& A, const std::vector<LD>& B, size_t r, size_t k, size_t c)   // (r x k)(k x c), row-major
{
    std::vector<LD> C(r*c, 0.0L);
    for (size_t i=0;i<r;i++) for (size_t l=0;l<k;l++) { const LD x=A[i*k+l]; for (size_t j=0;j<c;j++) C[i*c+j]+=x*B[l*c+j]; }
    return C;
}

struct Measured { double worstElementRatio, commutatorDelta, bound; };
//! The transform's roundoff measured against long double: every element's |dF'| / (gamma_2n B), and ||[dF', D']||_F beside the bound.
Measured MeasureTransform(qchem::Ortho ortho, size_t N, size_t nOcc)
{
    const Pool P=HydrogenicPool(N, 0.01, 1.6, 54.0);
    std::unique_ptr<LASolver<double>> las(LASolver<double>::Factory(ortho));
    las->SetBasisOverlap(P.S);
    const size_t m=las->GetOrthoDim();
    rmat_t I(m,m,0.0); for (size_t i=0;i<m;i++) I(i,i)=1.0;
    const rmat_t V=las->BackTransform(I);
    const rsmat_t Fp=las->Transform(P.F);                       // the production product, in double
    // D' = 2 * the lowest nOcc eigenvectors of F' (a closed core), formed in long double from the double eigenvectors
    const auto [U,Up,e]=las->SolveOrtho(Fp);
    std::vector<LD> Dp(m*m, 0.0L);
    for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++) { LD s=0; for (size_t k=0;k<nOcc;k++) s+=LD(Up(i,k))*LD(Up(j,k)); Dp[i*m+j]=2.0L*s; }
    rsmat_t Dd(m); for (size_t i=0;i<m;i++) for (size_t j=0;j<=i;j++) Dd(i,j)=double(Dp[i*m+j]);
    // the exact V^T F V of the SAME double inputs, in long double
    std::vector<LD> Vl(N*m), Vt(m*N), Fl(N*N);
    for (size_t i=0;i<N;i++) for (size_t j=0;j<m;j++) { Vl[i*m+j]=V(i,j); Vt[j*N+i]=V(i,j); }
    for (size_t i=0;i<N;i++) for (size_t j=0;j<N;j++) Fl[i*N+j]=P.F(i,j);
    const std::vector<LD> Fx=MulLD(MulLD(Vt,Fl,m,N,N),Vl,m,N,m);
    // |dF'| against gamma_2n (|V|^T|F||V|), every element
    std::vector<LD> aV(N*m), aVt(m*N), aF(N*N);
    for (size_t x=0;x<N*m;x++) aV[x]=std::fabs(Vl[x]);
    for (size_t x=0;x<m*N;x++) aVt[x]=std::fabs(Vt[x]);
    for (size_t x=0;x<N*N;x++) aF[x]=std::fabs(Fl[x]);
    const std::vector<LD> Bm=MulLD(MulLD(aVt,aF,m,N,N),aV,m,N,m);
    const double g=RoundoffGamma(2.0*double(N));
    std::vector<LD> dF(m*m);
    double worst=0.0;
    for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++)
    {
        dF[i*m+j]=LD(Fp(i,j))-Fx[i*m+j];
        if (Bm[i*m+j]>0) worst=std::max(worst, double(std::fabs(dF[i*m+j])/(LD(g)*Bm[i*m+j])));
    }
    // ||[dF', D']||_F in long double
    const std::vector<LD> A=MulLD(dF,Dp,m,m,m), C=MulLD(Dp,dF,m,m,m);
    LD s2=0; for (size_t x=0;x<m*m;x++) { const LD d=A[x]-C[x]; s2+=d*d; }
    return {worst, double(std::sqrt(s2)), TransformRoundoffBound<double>(*las, P.F, Dd)};
}
} //namespace

// The bound holds at every element and in the gate's measure, on the pool that floors, for the solvers an atom or a molecule runs on.
TEST(FDFloor, TheTransformBoundCoversTheMeasuredRoundoffOfAnUncontractedCorePool)
{
    for (qchem::Ortho ortho : {qchem::Eigen, qchem::Cholesky})
        for (size_t N : {24, 32, 40})
        {
            const Measured r=MeasureTransform(ortho, N, 3);
            std::printf("  ortho %d N %zu: worst |dF'|/(gamma_2n B) %.3e   ||[dF',D']|| %.3e  <=  bound %.3e  (ratio %.2e)\n",
                        int(ortho), N, r.worstElementRatio, r.commutatorDelta, r.bound, r.commutatorDelta/r.bound);
            EXPECT_LE(r.worstElementRatio, 1.0) << "an element of the double F' is off by more than the rigorous bound allows";
            EXPECT_LE(r.commutatorDelta, r.bound) << "the transform's roundoff in [F',D'] exceeds TransformRoundoffBound";
            EXPECT_GT(r.commutatorDelta, 0.0) << "no roundoff measured: the long-double reference is not independent of the double product";
        }
}

// A V that is not n x m against F, or a D' of the wrong size, is refused with a reason.
TEST(FDFloor, ARaggedInputIsRefused)
{
    const rmat_t V(4,3,1.0); const rsmat_t F(4), D(4);
    EXPECT_THROW((void)TransformRoundoffBound<double>(V, F, D), std::invalid_argument);
}

// THE STOP MEASURE [F,D]_occ (OpenWork row 386): what it must read the same, and what it must read as the gradient per occupied orbital.
namespace
{
    double Fold(std::initializer_list<OccupiedNorm> shares) {OccupiedNorm s; for (const auto& b : shares) s+=b; return s.Value();}
}
// An integer fill, one block: ||[F',D']|| = g sqrt2 ||F_vo|| and Tr D' = g N_occ, so the measure is ||F_vo||/sqrt(N_occ).
TEST(OccupiedNorm, OneIntegerBlockReadsTheGradientPerOccupiedOrbital)
{
    const double Fvo=3.0, Nocc=5.0;
    for (const double g : {1.0, 2.0})
        EXPECT_NEAR(OccupiedNorm::Block(g*std::sqrt(2.0)*Fvo, 1.0, 1.0, g, g*Nocc).Value(), Fvo/std::sqrt(Nocc), 1e-14) << "g " << g;
}
// N copies of one block read as one block (N separated molecules, or a k mesh of identical points): the measure is intensive.
TEST(OccupiedNorm, IdenticalBlocksReadAsOne)
{
    const OccupiedNorm b=OccupiedNorm::Block(0.7, 1.0, 1.0, 2.0, 10.0);
    EXPECT_NEAR(Fold({b,b,b,b,b,b,b,b}), b.Value(), 1e-15);
}
// One state split two ways reads the same: two k points (weight 1/2 each) against the supercell that folds them into one block, whose
// commutator is block diagonal (||X||^2 = X1^2 + X2^2) and whose trace is the sum.
TEST(OccupiedNorm, AKMeshAndItsSupercellReadTheSame)
{
    const double X1=0.3, X2=0.8, tr=8.0;
    const double mesh=Fold({OccupiedNorm::Block(X1, 0.5, 1.0, 2.0, tr), OccupiedNorm::Block(X2, 0.5, 1.0, 2.0, tr)});
    const double cell=OccupiedNorm::Block(std::hypot(X1,X2), 1.0, 1.0, 2.0, 2.0*tr).Value();
    EXPECT_NEAR(mesh, cell, 1e-15);
}
// A degenerate block (an IBZ wedge point's star, an atom's 2l+1) carries its degeneracy in D' (occupations up to g d): it reads as d
// separate copies of D'/d, i.e. as the unfolded blocks.
TEST(OccupiedNorm, ADegenerateBlockReadsAsItsCopies)
{
    const double X=0.4, tr=6.0, g=2.0, d=3.0;
    const OccupiedNorm copy=OccupiedNorm::Block(X, 1.0/d, 1.0, g, tr);
    const double unfolded=Fold({copy,copy,copy});
    EXPECT_NEAR(OccupiedNorm::Block(d*X, 1.0/d, d, g*d, d*tr).Value(), unfolded, 1e-15) << "the wedge's own weight is the uniform 1/N";
    EXPECT_NEAR(OccupiedNorm::Block(d*X, 1.0, d, g*d, d*tr).Value(), unfolded, 1e-15) << "an atom's l block: weight 1";
}
// No electron in any block: nothing to converge, 0 (as the worst block of empty blocks read).  A block with no capacity is a defect.
TEST(OccupiedNorm, NoElectronsReadsZeroAndNoCapacityThrows)
{
    EXPECT_EQ(Fold({OccupiedNorm::Block(0.0, 1.0, 1.0, 2.0, 0.0)}), 0.0);
    EXPECT_THROW((void)OccupiedNorm::Block(1.0, 1.0, 1.0, 0.0, 1.0), std::logic_error);
}
// The run's floor folds its blocks' bounds with the measure's own weights (the triangle inequality in that norm), so one block's floor is
// that block's bound in the measure, and the J/K estimate is bounded only if every block's is.
TEST(FDFloor, TheRunsFloorIsTheBlocksBoundsFoldedInTheStopMeasure)
{
    const FDFloor a{.rigorousT=1e-5, .rigorousJK=1e-3}, b{.rigorousT=1e-7, .rigorousJK=1e-2, .contractionBounded=false};
    const FDFloor one=FoldedFloor({{a, 1.0, 1.0, 2.0, 10.0}});
    EXPECT_NEAR(one.rigorousT, OccupiedNorm::Block(1e-5, 1.0, 1.0, 2.0, 10.0).Value(), 1e-20);
    EXPECT_TRUE(one.contractionBounded);
    const FDFloor two=FoldedFloor({{a, 0.5, 1.0, 2.0, 10.0}, {b, 0.5, 1.0, 2.0, 10.0}});
    EXPECT_NEAR(two.rigorousT, Fold({OccupiedNorm::Block(1e-5, 0.5, 1.0, 2.0, 10.0), OccupiedNorm::Block(1e-7, 0.5, 1.0, 2.0, 10.0)}), 1e-20);
    EXPECT_NEAR(two.rigorousJK, Fold({OccupiedNorm::Block(1e-3, 0.5, 1.0, 2.0, 10.0), OccupiedNorm::Block(1e-2, 0.5, 1.0, 2.0, 10.0)}), 1e-18);
    EXPECT_FALSE(two.contractionBounded);
}

// The combination: the gate is minFD unless the calibrated floor is higher, and it says which governed.
TEST(FDFloor, TheGateIsTheLargerOfMinFDAndTheCalibratedFloor)
{
    const FDFloor f{.rigorousT=2e-5, .rigorousJK=3e-4};
    EXPECT_DOUBLE_EQ(f.Floor(), TransformFloorEta*2e-5) << "the J/K part is reported and warned, never in the gate (user ruling (c))";
    EXPECT_DOUBLE_EQ(f.Gate(1e-11), f.Floor());   EXPECT_TRUE (f.FloorGoverns(1e-11));
    EXPECT_DOUBLE_EQ(f.Gate(1e-5), 1e-5);         EXPECT_FALSE(f.FloorGoverns(1e-5));
    EXPECT_DOUBLE_EQ(f.IndicativeContractionFloor(), ContractionFloorIndicativeEta*3e-4);
    EXPECT_FALSE(f.ContractionMayFloorAbove(1e-11)) << "J/K 1.8e-10 lies under the governing transform floor 2e-9";
    EXPECT_FALSE(f.ContractionMayFloorAbove(1e-3));
    // The trigger is the GATE, not MinFD: a J/K share under the transform's governing floor is not warned (Gaussian Xe, 2026-12-21).
    const FDFloor underT{.rigorousT=4e-4, .rigorousJK=5e-2};     // floor 4e-8 (eta_T 1e-4), indicative J/K 3e-8 (eta 6e-7)
    ASSERT_LT(underT.IndicativeContractionFloor(), underT.Floor());
    EXPECT_FALSE(underT.ContractionMayFloorAbove(1e-11)) << "the transform's floor governs and lies above the J/K estimate";
    EXPECT_FALSE(underT.ContractionMayFloorAbove(1e-8));
    const FDFloor overT{.rigorousT=4e-5, .rigorousJK=5e-2};      // floor 4e-9, indicative J/K 3e-8
    EXPECT_TRUE (overT.ContractionMayFloorAbove(1e-11)) << "a J/K estimate above both MinFD and the transform floor is warned";
    const FDFloor unbounded{.rigorousT=2e-5, .contractionBounded=false};
    EXPECT_FALSE(unbounded.ContractionMayFloorAbove(1e-11)) << "no J/K estimate exists: nothing to warn on";
}
