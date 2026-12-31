// File: BeckePartitionTests.C  The molecular Becke partition weight and its geometry gradient (qchem.Mesh.BeckePartition).  The gradient is
// Enzyme's (AD of the weight, in place); it is checked against a central finite difference of the SAME weight with the point riding with
// its owner, against the HAND DERIVATION below (the ORACLE: test code only, never a production path -- the user's ruling 2026-11-08,
// derivatives are Enzyme's), and for translation invariance.  Without Enzyme the gradient refuses with NoGradient.
#include "gtest/gtest.h"
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>
import qchem.Mesh.BeckePartition;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;

namespace
{
double& C(rvec3_t& v, size_t k) {return k==0 ? v.x : k==1 ? v.y : v.z;}
double  C(const rvec3_t& v, size_t k) {return k==0 ? v.x : k==1 ? v.y : v.z;}

// THE ORACLE: the hand derivation the AD gradient replaced in qchem.Mesh.BeckePartition (lane B, 2026-11-07), kept as test code.
//   ∂|r − R_i|/∂R_D = u_i (δ_AD − δ_iD),  u_i = (r − R_i)/|r − R_i|;   ∂|R_i − R_j|/∂R_D = e_ij (δ_iD − δ_jD),  e_ij = (R_i − R_j)/|R_i − R_j|
//   ∂μ_ij/∂R_D = (∂|r − R_i| − ∂|r − R_j|)/R_ij − μ_ij ∂R_ij/R_ij, then the product and quotient rules through P and w.
//   ds/dμ = −½ Π_{i=0}^{k} f′(μ_i), μ_0 = μ, μ_{i+1} = f(μ_i).
double HandCutoffDerivative(double mu, int k)
{
    double d=1.0;
    for (int i=k; i>=0; i--) { d*=1.5*(1.0-mu*mu); mu=0.5*(3*mu - mu*mu*mu); }
    return -0.5*d;
}
std::vector<rvec3_t> HandGradient(const std::vector<rvec3_t>& R, size_t owner, const rvec3_t& r, int k)
{
    const size_t n=R.size();
    std::vector<rvec3_t> out(n, rvec3_t(0,0,0));
    if (n==1) return out;
    std::vector<double> d(n);
    std::vector<rvec3_t> u(n);
    for (size_t i=0;i<n;i++) { d[i]=norm(r-R[i]); u[i] = d[i]>0.0 ? (1.0/d[i])*(r-R[i]) : rvec3_t(0,0,0); }
    std::vector<double> s(n*n, 1.0), sp(n*n, 0.0);
    std::vector<rvec3_t> dmu(n*n*n, rvec3_t(0,0,0));   // dmu[(i*n+j)*n+D]
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) if (j!=i)
    {
        const double Rij=norm(R[i]-R[j]);
        if (!(Rij>0.0)) { s[i*n+j]=qcMesh::BeckeCutoff(0.0,k); continue; }
        const rvec3_t e=(1.0/Rij)*(R[i]-R[j]);
        const double mu=(d[i]-d[j])/Rij;
        s[i*n+j]=qcMesh::BeckeCutoff(mu,k); sp[i*n+j]=HandCutoffDerivative(mu,k);
        for (size_t D=0;D<n;D++)
        {
            const double a=(owner==D)-(i==D), b=(owner==D)-(j==D), c=double(i==D)-double(j==D);
            dmu[(i*n+j)*n+D]=(1.0/Rij)*(a*u[i]-b*u[j]) - (mu*c/Rij)*e;
        }
    }
    std::vector<double> P(n, 1.0);
    std::vector<rvec3_t> dP(n*n, rvec3_t(0,0,0));
    for (size_t i=0;i<n;i++)
    {
        for (size_t j=0;j<n;j++) if (j!=i) P[i]*=s[i*n+j];
        for (size_t j=0;j<n;j++) if (j!=i)
        {
            double others=1.0;
            for (size_t m=0;m<n;m++) if (m!=i && m!=j) others*=s[i*n+m];
            const double f=sp[i*n+j]*others;
            if (f!=0.0) for (size_t D=0;D<n;D++) dP[i*n+D]+=f*dmu[(i*n+j)*n+D];
        }
    }
    double Z=0.0; for (double p : P) Z+=p;
    if (!(Z>0.0)) return out;
    for (size_t D=0;D<n;D++)
    {
        rvec3_t dZ(0,0,0); for (size_t i=0;i<n;i++) dZ+=dP[i*n+D];
        out[D]=(1.0/Z)*dP[owner*n+D] - (P[owner]/(Z*Z))*dZ;
    }
    return out;
}
// A bent triatomic plus a fourth atom off its plane: no symmetry to hide a sign error behind
const std::vector<rvec3_t> kAtoms={rvec3_t(0.0,0.0,0.0), rvec3_t(1.43,0.0,1.11), rvec3_t(-1.43,0.0,1.11), rvec3_t(0.4,2.1,-0.7)};
const std::vector<rvec3_t> kOffsets={rvec3_t(0.3,-0.2,0.1), rvec3_t(-0.9,0.6,0.8), rvec3_t(1.4,1.1,-0.5), rvec3_t(0.05,0.02,-0.04), rvec3_t(-2.0,0.3,1.7)};
}

TEST(BeckePartition, TheOraclesCutoffDerivativeIsTheIteratedChainRule)
{
    for (int k=0;k<=3;++k)
        for (double mu : {-0.95,-0.6,-0.2,0.0,0.15,0.5,0.9})
        {
            const double h=1e-6, fd=(qcMesh::BeckeCutoff(mu+h,k)-qcMesh::BeckeCutoff(mu-h,k))/(2*h);
            EXPECT_NEAR(HandCutoffDerivative(mu,k), fd, 1e-8) << "k " << k << " mu " << mu;
        }
}

TEST(BeckePartition, TheWeightsAreAPartitionOfUnity)
{
    for (const auto& off : kOffsets)
        for (int k : {2,3})
        {
            const rvec3_t r=kAtoms[1]+off;
            double sum=0.0;
            for (size_t A=0;A<kAtoms.size();++A) sum+=qcMesh::BeckePartitionWeight(kAtoms, A, r, k);
            EXPECT_NEAR(sum, 1.0, 1e-14);
        }
    EXPECT_DOUBLE_EQ(qcMesh::BeckePartitionWeight({rvec3_t(0,0,0)}, 0, rvec3_t(1,2,3), 2), 1.0);
}

TEST(BeckePartition, TheGradientIsTheFiniteDifferenceAndTheOracleWithThePointRidingWithItsOwner)
{
    const double h=1e-5;
    double largest=0.0;   // the points must sit where the partition actually moves, or the test proves nothing
    for (int k : {2,3})
        for (size_t A=0;A<kAtoms.size();++A)
            for (const auto& off : kOffsets)
            {
                const auto g=qcMesh::BeckePartitionGradient(kAtoms, A, kAtoms[A]+off, k);
                const auto hand=HandGradient(kAtoms, A, kAtoms[A]+off, k);
                ASSERT_EQ(g.size(), kAtoms.size());
                rvec3_t sum(0,0,0);
                for (size_t D=0;D<kAtoms.size();++D)
                {
                    sum+=g[D]; largest=std::max(largest, norm(g[D]));
                    EXPECT_LT(norm(g[D]-hand[D]), 1e-13) << "the AD gradient is the oracle's: k " << k << " owner " << A << " atom " << D;
                    for (size_t x=0;x<3;++x)
                    {
                        auto Rp=kAtoms, Rm=kAtoms; C(Rp[D],x)+=h; C(Rm[D],x)-=h;
                        const double fd=(qcMesh::BeckePartitionWeight(Rp, A, Rp[A]+off, k)-qcMesh::BeckePartitionWeight(Rm, A, Rm[A]+off, k))/(2*h);
                        EXPECT_NEAR(C(g[D],x), fd, 1e-8) << "k " << k << " owner " << A << " atom " << D << " axis " << x;
                    }
                }
                EXPECT_LT(norm(sum), 1e-13) << "translation invariance: the gradient sums to zero over the atoms";
            }
    EXPECT_GT(largest, 0.1) << "the sampled points are in the partition's transition regions";
    const auto one=qcMesh::BeckePartitionGradient({rvec3_t(0,0,0)}, 0, rvec3_t(1,0,0), 2);
    ASSERT_EQ(one.size(), 1u);
    EXPECT_EQ(norm(one[0]), 0.0) << "one atom: the weight is 1 everywhere";
    const auto atNucleus=qcMesh::BeckePartitionGradient(kAtoms, 1, kAtoms[1], 3);
    for (size_t D=0;D<kAtoms.size();++D) EXPECT_LT(norm(atNucleus[D]-HandGradient(kAtoms, 1, kAtoms[1], 3)[D]), 1e-15) << "at the owner's nucleus: zero";
}

// THE PERIODIC PARTITION's GRADIENT (lane B 2026-11-19): PeriodicBeckeWeightGradient against the central difference of PeriodicBeckeWeight
// itself, the point riding its owner (r = R_ia + u), on an oblique cell with two atoms -- per CELL ATOM (every image of an atom moves with
// it: the force), and per homogeneous strain (cell, atoms and images strained, the template offset u held: the virial Σ_X g_X ⊗ X).  The
// eps screen is set at 1e-12 so no P-set member crosses it inside ±h.
namespace
{
//! A general cell: columns of A are the lattice vectors (ToCartesian(f) = A f).
struct TestCell
{
    double A[3][3];
    rvec3_t ToCartesian(const rvec3_t& f) const
    {
        return rvec3_t(A[0][0]*f.x+A[0][1]*f.y+A[0][2]*f.z, A[1][0]*f.x+A[1][1]*f.y+A[1][2]*f.z, A[2][0]*f.x+A[2][1]*f.y+A[2][2]*f.z);
    }
    rvec3_t ToFractional(const rvec3_t& r) const
    {
        const double (&a)[3][3]=A;
        const double det=a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);
        double inv[3][3];
        inv[0][0]=(a[1][1]*a[2][2]-a[1][2]*a[2][1])/det; inv[0][1]=(a[0][2]*a[2][1]-a[0][1]*a[2][2])/det; inv[0][2]=(a[0][1]*a[1][2]-a[0][2]*a[1][1])/det;
        inv[1][0]=(a[1][2]*a[2][0]-a[1][0]*a[2][2])/det; inv[1][1]=(a[0][0]*a[2][2]-a[0][2]*a[2][0])/det; inv[1][2]=(a[0][2]*a[1][0]-a[0][0]*a[1][2])/det;
        inv[2][0]=(a[1][0]*a[2][1]-a[1][1]*a[2][0])/det; inv[2][1]=(a[0][1]*a[2][0]-a[0][0]*a[2][1])/det; inv[2][2]=(a[0][0]*a[1][1]-a[0][1]*a[1][0])/det;
        return rvec3_t(inv[0][0]*r.x+inv[0][1]*r.y+inv[0][2]*r.z, inv[1][0]*r.x+inv[1][1]*r.y+inv[1][2]*r.z, inv[2][0]*r.x+inv[2][1]*r.y+inv[2][2]*r.z);
    }
    //! The minimum interplanar spacing 1/max_i |b_i|, b_i the reciprocal rows (no 2π).
    double DPlane() const
    {
        double m=0.0;   // the rows of A^-1, probed column by column: row i = ((A^-1 e_0)_i, (A^-1 e_1)_i, (A^-1 e_2)_i)
        const rvec3_t c0=ToFractional(rvec3_t(1,0,0)), c1=ToFractional(rvec3_t(0,1,0)), c2=ToFractional(rvec3_t(0,0,1));
        for (int i=0;i<3;i++)
        {
            const rvec3_t row(C(c0,i), C(c1,i), C(c2,i));
            m=std::max(m, norm(row));
        }
        return 1.0/m;
    }
};
TestCell Strained(const TestCell& c, int u, int v, double s)   // (1 + s e_uv) A
{
    TestCell o=c;
    for (int j=0;j<3;j++) o.A[u][j]=c.A[u][j]+s*c.A[v][j];
    return o;
}
} // namespace

TEST(BeckePartition, ThePeriodicWeightsGradientIsItsFiniteDifferencePerAtomAndPerStrain)
{
    const TestCell cell{{{6.0,0.9,0.4},{0.3,5.5,0.7},{-0.2,0.5,6.4}}};
    const rvec3_t f[2]={rvec3_t(0.12,0.21,0.08), rvec3_t(0.47,0.55,0.61)};
    auto sites=[&](const TestCell& c){ std::vector<rvec3_t> R; for (const auto& fi : f) R.push_back(c.ToCartesian(fi)); return R; };
    const int k=3; const double eps=1e-12;
    const size_t ia=1;
    const rvec3_t u(0.9,-0.6,1.3);   // a template offset, far enough out that the partition is not flat
    auto weight=[&](const TestCell& c, const std::vector<rvec3_t>& R)
    {
        std::vector<qcMesh::BeckeImage> im; long t=-1; qcMesh::BeckePointCost pc;
        return qcMesh::PeriodicBeckeWeight(c, R, c.DPlane(), ia, R[ia]+u, k, eps, im, t, pc, false);
    };
    const std::vector<rvec3_t> R0=sites(cell);
    std::vector<qcMesh::BeckeImage> im; long t=-1; qcMesh::BeckePointCost pc;
    const double w0=qcMesh::PeriodicBeckeWeight(cell, R0, cell.DPlane(), ia, R0[ia]+u, k, eps, im, t, pc, false);
    ASSERT_GT(w0, 1e-3); ASSERT_LT(w0, 1.0-1e-3);
    ASSERT_GE(t, 0);
    const std::vector<rvec3_t> g=qcMesh::PeriodicBeckeWeightGradient(im, size_t(t), u, k);
    ASSERT_EQ(g.size(), im.size());
    std::vector<rvec3_t> perAtom(2, rvec3_t(0,0,0));
    double V[3][3]={{0,0,0},{0,0,0},{0,0,0}};
    rvec3_t sum(0,0,0);
    for (size_t i=0;i<im.size();i++)
    {
        perAtom[im[i].atom]+=g[i]; sum+=g[i];
        for (size_t a=0;a<3;a++) for (size_t b=0;b<3;b++) V[a][b]+=C(g[i],a)*C(im[i].R,b);
    }
    EXPECT_LT(norm(sum), 1e-13) << "translation: the image gradients sum to zero";
    const double h=1e-5;
    double big=0.0, worst=0.0;
    for (size_t A=0;A<2;A++) for (size_t x=0;x<3;x++)
    {
        auto at=[&](double s){ std::vector<rvec3_t> R=R0; C(R[A],x)+=s; return weight(cell, R); };
        const double fd=(at(h)-at(-h))/(2*h), an=C(perAtom[A],x);
        big=qchem::NanMax(big,std::fabs(fd)); worst=qchem::NanMax(worst,std::fabs(an-fd));
        EXPECT_NEAR(an, fd, 1e-8) << "atom " << A << " axis " << x;
    }
    for (int a=0;a<3;a++) for (int b=0;b<3;b++)
    {
        auto at=[&](double s){ const TestCell c=Strained(cell,a,b,s); return weight(c, sites(c)); };
        const double fd=(at(h)-at(-h))/(2*h);
        big=qchem::NanMax(big,std::fabs(fd)); worst=qchem::NanMax(worst,std::fabs(V[a][b]-fd));
        EXPECT_NEAR(V[a][b], fd, 1e-8) << "strain " << a << b;
    }
    std::printf("  [periodic Becke] w %.6f  %zu images  max|dw| %.3e  worst |analytic - FD| %.2e\n", w0, im.size(), big, worst);
    EXPECT_GT(big, 1e-3) << "a flat partition cannot show the gradient is wired";
}

// THE RELATIVE SCREEN of the periodic weight (kBeckeRelativeScreen, lane B 2026-11-29): the weight build stops a P-set member's product once
// it falls below delta*P_near.  It is a bound, so the screened weight is the unscreened one -- the same gathered images, every member's
// product in full -- to |P-set|*delta relative (roundoff).  It cut the product work 2-4x while the P-set admitted ~70 members per point on
// one triangle-inequality factor; since the admission multiplies the EXACT factors against the nearest images (lane B 2026-12-08), the
// P-set holds the few members that matter, so the cut happens there: the P-set is a small fraction of the gathered images, and the screen
// has little left to cut (it must never add work).
TEST(BeckePartition, ThePeriodicWeightsRelativeScreenMovesItByRoundoffAndTheAdmissionKeepsOnlyWhatMatters)
{
    const TestCell cell{{{6.0,0.9,0.4},{0.3,5.5,0.7},{-0.2,0.5,6.4}}};
    const std::vector<rvec3_t> R={cell.ToCartesian(rvec3_t(0.12,0.21,0.08)), cell.ToCartesian(rvec3_t(0.47,0.55,0.61))};
    const int k=3; const double eps=1e-6;
    double worst=0.0; size_t screened=0, full=0, n=0, pset=0, gathered=0;
    for (size_t ia=0; ia<2; ia++)
        for (const rvec3_t& u : {rvec3_t(0.3,0.1,-0.2), rvec3_t(0.9,-0.6,1.3), rvec3_t(-1.7,1.1,0.6), rvec3_t(2.2,2.0,-1.9), rvec3_t(0.05,-0.04,0.02)})
        {
            std::vector<qcMesh::BeckeImage> im; long t=-1; qcMesh::BeckePointCost pc;
            const double w=qcMesh::PeriodicBeckeWeight(cell, R, cell.DPlane(), ia, R[ia]+u, k, eps, im, t, pc, true);
            if (!(w>0.0)) continue;
            double sum=0.0, Pt=0.0; qcMesh::BeckePointCost pf;
            for (size_t i=0; i<im.size(); i++)
            {
                if (!im[i].inPSet) continue;
                const double P=qcMesh::BeckeCellFunction(im, i, k, pf, true);   // floor 0: the full product
                sum+=P; if (long(i)==t) Pt=P;
            }
            worst=qchem::NanMax(worst, std::fabs(w-Pt/sum)/(Pt/sum));
            screened+=pc.final_; full+=pf.final_; n++;
            for (const auto& b : im) pset+=b.inPSet;
            gathered+=im.size();
        }
    ASSERT_GT(n, 5u) << "too few live points to test the screen";
    std::printf("  [relative screen] %zu points: worst |w - w_full|/w %.2e;  product factors %zu screened vs %zu in full;  P-set %zu of %zu gathered\n",
                n, worst, screened, full, pset, gathered);
    EXPECT_LT(worst, 1e-12) << "the screen is a bound: |P-set| x 1e-15 relative";
    EXPECT_LE(screened, full) << "the screen never adds work";
    EXPECT_LT(20*pset, gathered) << "the admission keeps the members that matter, a small fraction of the gathered images";
}

// THE PARTITION FAMILY (user rulings 2026-11-21 and 2026-12-08): every combination of the three axes -- cell {Becke, SSF} x normalisation
// {Plain, Laqua} x shift {None, BraggSlater, TreutlerAhlrichs} -- is buildable, and each one is a partition: unity, an atom's weight exactly
// zero on every other nucleus (the user: "any atoms weights to be near zero once you get to another atom center"), and Enzyme's weight
// gradient its finite difference (molecular and periodic).  The 12 run as one parameterized suite over qcMesh::MakeCellPartition.
namespace
{
using PC=qcMesh::PartitionCell; using PN=qcMesh::PartitionNormalisation; using PS=qcMesh::PartitionShift;
struct Combo { PC cell; PN norm; PS shift; };
std::vector<Combo> AllCombos()
{
    std::vector<Combo> c;
    for (PC a : {PC::Becke, PC::SSF}) for (PN b : {PN::Plain, PN::Laqua}) for (PS s : {PS::None, PS::BraggSlater, PS::TreutlerAhlrichs}) c.push_back({a,b,s});
    return c;
}
std::string ComboString(const Combo& c)
{
    return std::string(c.cell==PC::Becke ? "Becke" : "SSF")+"_"+(c.norm==PN::Plain ? "Plain" : "Laqua")+"_"
          +(c.shift==PS::None ? "NoShift" : c.shift==PS::BraggSlater ? "BraggSlater" : "TreutlerAhlrichs");
}
std::string ComboName(const ::testing::TestParamInfo<Combo>& i) {return ComboString(i.param);}
// gtest prints a parameter in its test listing, which ctest's discovery reads (the text parser, IntegrationTests/CMakeLists.txt's Γ fix):
// without this it printed "12-byte object <...>".
void PrintTo(const Combo& c, std::ostream* os) {*os<<ComboString(c);}
qcMesh::PartitionRecipe Recipe(const Combo& c) {qcMesh::PartitionRecipe p; p.cell=c.cell; p.normalisation=c.norm; p.shift=c.shift; return p;}
// A heteronuclear molecule whose pairs straddle Laqua's R_cut (5 bohr) without sitting within 0.3 bohr of it: Li, F, O, H.
const std::vector<rvec3_t> kHetero={rvec3_t(0,0,0), rvec3_t(2.9,0.3,0.1), rvec3_t(-0.4,3.6,0.5), rvec3_t(7.1,1.2,-0.8)};
const std::vector<int>     kHeteroZ={3, 9, 8, 1};
} // namespace

class PartitionFamily : public ::testing::TestWithParam<Combo> {};

TEST_P(PartitionFamily, IsAPartitionOfUnityExactlyZeroOnEveryOtherNucleusAndItsGradientIsItsFiniteDifference)
{
    const auto part=qcMesh::MakeCellPartition(Recipe(GetParam()), 2, kHeteroZ);
    const size_t n=kHetero.size();
    for (size_t i=0;i<n;i++) for (size_t j=i+1;j<n;j++)
        ASSERT_GT(std::fabs(norm(kHetero[i]-kHetero[j])-qcMesh::kLaquaRCut), 0.3) << "a pair near R_cut would put the FD on the kink";
    // UNITY, and Weight is Shares' owner entry.
    unsigned seed=7;
    auto rnd=[&]{ seed=seed*1103515245u+12345u; return double((seed>>8)&0xffff)/65536.0; };
    for (int t=0;t<200;t++)
    {
        const rvec3_t r(-3.0+13.0*rnd(), -3.0+9.0*rnd(), -4.0+8.0*rnd());
        const std::vector<double> sh=part->Shares(kHetero, r);
        double sum=0.0;
        for (size_t a=0;a<n;a++) { sum+=sh[a]; EXPECT_NEAR(part->Weight(kHetero, a, r), sh[a], 1e-14); }
        EXPECT_NEAR(sum, 1.0, 1e-13) << part->Name();
    }
    // EXACTLY ZERO on every other nucleus, and below 1e-10 on a 0.01-bohr ball about it.
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) if (i!=j)
    {
        EXPECT_EQ(part->Weight(kHetero, i, kHetero[j]), 0.0) << part->Name() << ": atom " << i << " at nucleus " << j;
        for (const rvec3_t& d : {rvec3_t(0.01,0,0), rvec3_t(0,-0.01,0), rvec3_t(0.006,0.006,0.0055)})
            EXPECT_LT(part->Weight(kHetero, i, kHetero[j]+d), 1e-10) << part->Name() << ": atom " << i << " near nucleus " << j;
    }
    // THE GRADIENT (Enzyme's) is the central difference, the point riding with its owner; it sums to zero over the atoms.
    const double h=1e-5;
    double big=0.0;
    for (size_t A=0;A<n;A++)
        for (const rvec3_t& u : {rvec3_t(0.9,0.4,-0.3), rvec3_t(-1.1,0.6,0.8)})
        {
            const std::vector<rvec3_t> g=part->WeightGradient(kHetero, A, kHetero[A]+u);
            rvec3_t sum(0,0,0);
            for (size_t D=0;D<n;D++)
            {
                sum+=g[D];
                for (size_t x=0;x<3;x++)
                {
                    auto at=[&](double s){ std::vector<rvec3_t> R=kHetero; C(R[D],x)+=s; return part->Weight(R, A, R[A]+u); };
                    const double fd=(at(h)-at(-h))/(2*h);
                    big=qchem::NanMax(big, std::fabs(fd));
                    EXPECT_NEAR(C(g[D],x), fd, 2e-8) << part->Name() << ": owner " << A << ", atom " << D << ", axis " << x;
                }
            }
            EXPECT_LT(norm(sum), 1e-12) << "translation";
        }
    EXPECT_GT(big, 1e-3) << "a flat partition cannot show the gradient is wired";
}

TEST_P(PartitionFamily, ThePeriodicSharesSumToOneAndThePeriodicGradientIsItsFiniteDifference)
{
    const TestCell cell{{{6.0,0.9,0.4},{0.3,5.5,0.7},{-0.2,0.5,6.4}}};
    const std::vector<rvec3_t> R={cell.ToCartesian(rvec3_t(0.12,0.21,0.08)), cell.ToCartesian(rvec3_t(0.47,0.55,0.61))};
    // Si and C: a_SiC = -0.23 (Becke) / -0.11 (Treutler-Ahlrichs), unclamped.  Not Na/F, whose a clamps at -1/2 (the boundary test above
    // covers the clamp): its size adjustment grows Na's cell so far that the gather keeps 913k images per point at eps 1e-12 and a minute
    // per case at 1e-8 (measured 2026-12-08; policy PartitionPeriodicCost warns of it).  eps 1e-8, not the Becke gradient test's 1e-12,
    // for the same reason; no P-set crossing falls inside the FD's +-h here (the gate passes at 2e-8).
    const auto part=qcMesh::MakeCellPartition(Recipe(GetParam()), 3, {14, 6});   // Si, C
    const double eps=1e-8;
    std::vector<qcMesh::BeckeImage> im; std::vector<double> share;
    for (const rvec3_t& r : {rvec3_t(1.0,2.0,0.5), rvec3_t(3.3,0.2,4.1), rvec3_t(5.0,5.0,5.0)})
    {
        qcMesh::PeriodicPartitionShares(cell, R, cell.DPlane(), r, *part, eps, im, share);
        EXPECT_NEAR(share[0]+share[1], 1.0, 1e-13) << part->Name();
    }
    const size_t ia=1;
    const rvec3_t u(0.9,-0.6,1.3);
    auto weight=[&](const std::vector<rvec3_t>& X)
    {
        std::vector<qcMesh::BeckeImage> m; long t=-1; qcMesh::BeckePointCost pc;
        return qcMesh::PeriodicPartitionWeight(cell, X, cell.DPlane(), ia, X[ia]+u, *part, eps, m, t, pc, false);
    };
    long t=-1; qcMesh::BeckePointCost pc;
    const double w0=qcMesh::PeriodicPartitionWeight(cell, R, cell.DPlane(), ia, R[ia]+u, *part, eps, im, t, pc, false);
    ASSERT_GT(w0, 1e-4) << part->Name(); ASSERT_LT(w0, 1.0-1e-4) << part->Name();
    ASSERT_GE(t, 0);
    const std::vector<rvec3_t> g=part->PeriodicWeightGradient(im, size_t(t), u);
    std::vector<rvec3_t> perAtom(2, rvec3_t(0,0,0));
    for (size_t i=0;i<im.size();i++) perAtom[im[i].atom]+=g[i];
    const double h=1e-5;
    for (size_t A=0;A<2;A++) for (size_t x=0;x<3;x++)
    {
        auto at=[&](double s){ std::vector<rvec3_t> X=R; C(X[A],x)+=s; return weight(X); };
        EXPECT_NEAR(C(perAtom[A],x), (at(h)-at(-h))/(2*h), 2e-8) << part->Name() << ": atom " << A << " axis " << x;
    }
}

// THE BATCHED ROWS (lane S 2026-12-31).  The partition evaluates its factors in batches (qcMesh::kBatch); every result must have the bits of the same
// question asked one image at a time.  OneAtATime answers the bulk questions from the face's single-image ones (PartialCellFunction over one
// partner is one pair's factor), so it is the reference for a row, for a bound, and through the gather for a whole weight.
namespace
{
class OneAtATime : public qcMesh::CellPartition
{
public:
    explicit OneAtATime(std::shared_ptr<const qcMesh::CellPartition> p) : itsP(std::move(p)) {}
    double CellFunction(const std::vector<qcMesh::BeckeImage>& im, size_t i, qcMesh::BeckePointCost& pc, bool census, double floor) const override
    {
        double P=1.0; unsigned taken=0;
        for (size_t j=0; j<im.size() && P>floor; j++)
        {
            if (j==i) continue;
            P*=itsP->PartialCellFunction(im, i, &j, 1);
            if (census) {pc.final_++; taken++;}
            if (P<1e-300) P=0.0;
        }
        if (census && P==0.0) {pc.dead++; pc.deadWork+=taken;}
        return P;
    }
    void PartialCellFunctions(const std::vector<qcMesh::BeckeImage>& im, const std::vector<size_t>& which, const size_t* subset, size_t n,
                              std::vector<double>& P) const override
    {
        P.clear();
        for (size_t i : which) P.push_back(itsP->PartialCellFunction(im, i, subset, n));
    }
    void OneFactorBounds(const std::vector<qcMesh::BeckeImage>& im, size_t near, std::vector<double>& bound) const override
    {
        bound.clear();
        const double dn=im[near].d;
        for (const auto& b : im) bound.push_back(b.d+dn>0.0 ? itsP->MaxS((b.d-dn)/(b.d+dn), b.atom, im[near].atom) : 0.0);
    }
    double UnseenImageEffect(const std::vector<qcMesh::BeckeImage>& im, const std::vector<double>& loose, double dLow, double eps) const override
    {
        double worst=0.0;
        for (size_t b=0; b<im.size(); b++) if (loose[b]>=eps) worst=std::max(worst, loose[b]*(1.0-itsP->MinS((im[b].d-dLow)/(im[b].d+dLow))));
        return worst;
    }
    double Weight(const std::vector<rvec3_t>& R, size_t o, const rvec3_t& r) const override {return itsP->Weight(R,o,r);}
    std::vector<double> Shares(const std::vector<rvec3_t>& R, const rvec3_t& r) const override {return itsP->Shares(R,r);}
    std::vector<rvec3_t> WeightGradient(const std::vector<rvec3_t>& R, size_t o, const rvec3_t& r) const override {return itsP->WeightGradient(R,o,r);}
    double MaxS(double x) const override {return itsP->MaxS(x);}
    double PartialCellFunction(const std::vector<qcMesh::BeckeImage>& im, size_t i, const size_t* s, size_t n) const override {return itsP->PartialCellFunction(im,i,s,n);}
    double MaxS(double x, size_t i, size_t j) const override {return itsP->MaxS(x,i,j);}
    double MinS(double x) const override {return itsP->MinS(x);}
    std::vector<rvec3_t> PeriodicWeightGradient(const std::vector<qcMesh::BeckeImage>& im, size_t t, const rvec3_t& o) const override {return itsP->PeriodicWeightGradient(im,t,o);}
    std::string Name() const override {return itsP->Name();}
private:
    std::shared_ptr<const qcMesh::CellPartition> itsP;
};
std::uint64_t Bits(double x) {return std::bit_cast<std::uint64_t>(x);}
const std::vector<rvec3_t> kBatchedOffsets={rvec3_t(0.3,0.1,-0.2), rvec3_t(0.9,-0.6,1.3), rvec3_t(-1.7,1.1,0.6), rvec3_t(2.2,2.0,-1.9), rvec3_t(0.05,-0.04,0.02)};
} // namespace

// Every row length from one image past three batches of 16 (each remainder, empty and full batches), every image's own row, the early stop on and off.
TEST_P(PartitionFamily, ABatchedRowHasTheBitsOfOneImageAtATime)
{
    const std::vector<int> Z={14, 6};
    for (int order : {2, 3, 4})
    {
        const auto part=qcMesh::MakeCellPartition(Recipe(GetParam()), order, Z);
        const OneAtATime one(part);
        unsigned seed=11;
        auto rnd=[&]{ seed=seed*1103515245u+12345u; return double((seed>>8)&0xffff)/65536.0; };
        size_t bent=0, stopped=0;
        for (size_t n=1; n<=50; n++)
        {
            const rvec3_t r(0.4,-0.3,0.2);
            std::vector<qcMesh::BeckeImage> im;
            for (size_t j=0; j<n; j++)
            {
                rvec3_t R(-7.0+14.0*rnd(), -7.0+14.0*rnd(), -7.0+14.0*rnd());
                if (n%5==0 && j==n-1) R=im[0].R;   // a coincident pair: mu = 0 by definition
                if (n%7==0 && j==n/2) R=r;         // the point on a nucleus
                im.push_back({R, norm(r-R), false, j%2});
            }
            std::vector<size_t> all(n), near;
            for (size_t j=0; j<n; j++) all[j]=j;
            for (size_t j=0; j<std::min<size_t>(4,n); j++) near.push_back((3*j+n/2)%n);
            for (size_t i=0; i<n; i++) for (double floor : {0.0, 1e-15, 1e-3, 0.3})
            {
                qcMesh::BeckePointCost a, b;
                const double P=part->CellFunction(im, i, a, true, floor), Q=one.CellFunction(im, i, b, true, floor);
                EXPECT_EQ(Bits(P), Bits(Q)) << part->Name() << ": row " << i << " of " << n << ", floor " << floor;
                EXPECT_EQ(a.final_, b.final_); EXPECT_EQ(a.dead, b.dead); EXPECT_EQ(a.deadWork, b.deadWork);
                bent+= P>0.0 && P<1.0; stopped+= a.final_+1<n;
            }
            std::vector<double> P, Q;
            part->PartialCellFunctions(im, all, near.data(), near.size(), P); one.PartialCellFunctions(im, all, near.data(), near.size(), Q);
            ASSERT_EQ(P.size(), n);
            for (size_t i=0; i<n; i++) EXPECT_EQ(Bits(P[i]), Bits(Q[i])) << part->Name() << ": four-factor bound " << i << " of " << n;
            size_t iNear=0;
            for (size_t j=1; j<n; j++) if (im[j].d<im[iNear].d) iNear=j;
            part->OneFactorBounds(im, iNear, P); one.OneFactorBounds(im, iNear, Q);
            ASSERT_EQ(P.size(), n);
            for (size_t i=0; i<n; i++) EXPECT_EQ(Bits(P[i]), Bits(Q[i])) << part->Name() << ": one-factor bound " << i << " of " << n;
            for (double dLow : {3.0, 9.0, 30.0}) for (double eps : {1e-7, 0.5})
                EXPECT_EQ(Bits(part->UnseenImageEffect(im, Q, dLow, eps)), Bits(one.UnseenImageEffect(im, Q, dLow, eps))) << part->Name() << ": stop test, " << n;
        }
        EXPECT_GT(bent, 100u) << "rows of 0 and 1 only cannot show a wrong factor";
        EXPECT_GT(stopped, 100u) << "the early stop was not reached";
    }
}

// The whole periodic weight: the same gathered images, the same marked members, the same census, the same bits.
TEST_P(PartitionFamily, ABatchedPeriodicWeightHasTheBitsOfOneImageAtATime)
{
    const TestCell cell{{{6.0,0.9,0.4},{0.3,5.5,0.7},{-0.2,0.5,6.4}}};
    const std::vector<rvec3_t> R={cell.ToCartesian(rvec3_t(0.12,0.21,0.08)), cell.ToCartesian(rvec3_t(0.47,0.55,0.61))};
    const auto part=qcMesh::MakeCellPartition(Recipe(GetParam()), 3, {14, 6});
    const OneAtATime one(part);
    size_t live=0;
    for (double eps : {1e-5, 1e-7}) for (size_t ia=0; ia<2; ia++) for (const rvec3_t& u : kBatchedOffsets)
    {
        std::vector<qcMesh::BeckeImage> a, b; long ta=-1, tb=-1; qcMesh::BeckePointCost ca, cb;
        const double w=qcMesh::PeriodicPartitionWeight(cell, R, cell.DPlane(), ia, R[ia]+u, *part, eps, a, ta, ca, true);
        const double v=qcMesh::PeriodicPartitionWeight(cell, R, cell.DPlane(), ia, R[ia]+u, one,   eps, b, tb, cb, true);
        EXPECT_EQ(Bits(w), Bits(v)) << part->Name() << ": " << w << " vs " << v;
        ASSERT_EQ(a.size(), b.size()); EXPECT_EQ(ta, tb);
        for (size_t i=0; i<a.size(); i++) EXPECT_EQ(a[i].inPSet, b[i].inPSet) << i;
        EXPECT_EQ(ca.final_, cb.final_); EXPECT_EQ(ca.retest, cb.retest); EXPECT_EQ(ca.layers, cb.layers);
        live+= w>1e-3 && w<1.0-1e-3;
    }
    EXPECT_GT(live, 3u) << "weights of 0 and 1 only cannot show a wrong factor";
}

INSTANTIATE_TEST_SUITE_P(AllTwelve, PartitionFamily, ::testing::ValuesIn(AllCombos()), ComboName);

// THE SIZE ADJUSTMENT moves the boundary toward the SMALLER atom by exactly what its formula says: on a two-atom bond the weights are equal
// where ν = μ + a(1 − μ²) = 0 (s(−ν) = 1 − s(ν) for both cell functions), i.e. at μ0 = (1 − sqrt(1 + 4a²))/(2a), a = ¼(1/χ − χ) clamped to
// ½.  Li (1.45 Å) and F (0.50 Å): Becke's χ = 2.9 clamps a to −½; Treutler-Ahlrichs' χ = sqrt(2.9) gives a = −0.278.
TEST(PartitionFamily, ASizeAdjustmentMovesTheBondBoundaryToItsFormulasPlace)
{
    const std::vector<rvec3_t> R={rvec3_t(0,0,0), rvec3_t(3.0,0,0)};
    const std::vector<int> Z={3, 9};
    auto boundary=[&](PC cell, PS shift)   // the μ where w_Li = ½ along the bond, by bisection
    {
        qcMesh::PartitionRecipe p; p.cell=cell; p.shift=shift;
        const auto part=qcMesh::MakeCellPartition(p, 3, Z);
        double lo=0.01, hi=2.99;   // w_Li falls from 1 to 0 along the bond
        for (int it=0;it<100;it++) { const double m=0.5*(lo+hi); (part->Weight(R, 0, rvec3_t(m,0,0))>0.5 ? lo : hi)=m; }
        const double x=0.5*(lo+hi);
        return (x-(3.0-x))/3.0;   // μ = (d_Li − d_F)/R
    };
    const double chiB=1.45/0.50, chiT=std::sqrt(chiB);
    auto a=[](double chi){ const double v=0.25*(1.0/chi-chi); return v<-0.5 ? -0.5 : v>0.5 ? 0.5 : v; };
    auto mu0=[](double aa){ return (1.0-std::sqrt(1.0+4.0*aa*aa))/(2.0*aa); };
    for (PC cell : {PC::Becke, PC::SSF})
    {
        EXPECT_NEAR(boundary(cell, PS::None), 0.0, 1e-12) << "no shift: the midpoint";
        EXPECT_NEAR(boundary(cell, PS::BraggSlater), mu0(a(chiB)), 1e-12);
        EXPECT_NEAR(boundary(cell, PS::TreutlerAhlrichs), mu0(a(chiT)), 1e-12);
        EXPECT_GT(boundary(cell, PS::BraggSlater), 0.0) << "toward F, the smaller atom (μ > 0 is nearer F)";
    }
}

// A SIZE ADJUSTMENT NEEDS EVERY RADIUS: an element the Bragg-Slater table lacks (Ar) throws in the factory, naming it (the setups refuse
// it first, policy PartitionRadii); an unshifted partition never asks.
TEST(PartitionFamily, ASizeAdjustmentRefusesAnElementWithoutARadius)
{
    qcMesh::PartitionRecipe p; p.shift=PS::BraggSlater;
    try { (void)qcMesh::MakeCellPartition(p, 3, {18, 9}); FAIL() << "Ar has no Bragg-Slater radius"; }
    catch (const std::invalid_argument& e) { EXPECT_NE(std::string(e.what()).find("Ar"), std::string::npos) << e.what(); }
    EXPECT_NO_THROW((void)qcMesh::MakeCellPartition(qcMesh::PartitionRecipe{}, 3, {18, 9}));
}
