// File: BasisSet/Gaussian/tests/M_ThreeCParity.C  THE PARITY SKIP ON THE FIT SIDE OF (ab|c) (lane S 2026-12-30, doc/Records/ThreeCentreFitCost.md).
// Repulsion3CContractR sums c's one-centre Hermite coefficients times the Hermite-Coulomb table, stepping each axis by 2 from c's parity.
// THE CLAIM is that the terms it leaves out are identically zero.  The references here are the FULL sums, written out in this file over the
// Hermite and RNLM tables, so they share none of the kernel's contraction code.
#include "gtest/gtest.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;          // GaussianRF, GaussProduct
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.Hermite;    // Hermite1, HeapHermite2 (a test may cheat)
import qchem.BasisSet.Gaussian.Evaluators.Internal.MnD;                    // RNLM
import qchem.BasisSet.Internal.PrimitiveStore;
import qchem.Constants;
import qchem.NanMax;   // a max-error gate must not drop a NaN
import qchem.Types;

using namespace qchem;
using namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;
using qchem::BasisSet::Gaussian::Evaluators::Internal::MnD::RNLM;

namespace {

std::vector<Polarization> Components(int L)
{
    std::vector<Polarization> p;
    for (int n=L;n>=0;n--) for (int l=L-n;l>=0;l--) p.push_back(Polarization(n,l,L-n-l));
    return p;
}
std::vector<Polarization> UpTo(int L)
{
    std::vector<Polarization> p;
    for (int l=0;l<=L;l++) for (const Polarization& q : Components(l)) p.push_back(q);
    return p;
}
bool UnlikeParity(const Polarization& a, const Polarization& b) {return (a.n+b.n)%2 || (a.l+b.l)%2 || (a.m+b.m)%2;}

struct Side {rvec_t c, e; rvec3_t R; int L; GaussianRF rf() const {return GaussianRF(c,e,R,L);} };
//! (ab|c) of one component triple, or with \a axis >= 0 its derivative w.r.t. centre C along that axis (R falls by one order in C): EVERY
//! Hermite term of c, the unlike-parity ones included.  \a size, if asked for, gains the same sum over the terms' absolute values: what the
//! roundoff of a cancelling sum is a fraction of.
double FullSum(const Side& A, const Side& B, const Side& C, const Polarization& pa, const Polarization& pb, const Polarization& pc, int axis=-1, double* size=nullptr)
{
    const GaussianRF ra=A.rf(), rb=B.rf(), rc=C.rf();
    const int Lab=A.L+B.L, up = axis<0 ? 0 : 1;
    const Polarization e(axis==0,axis==1,axis==2), Pab=pa+pb;
    double sum=0.0;
    for (size_t i=0;i<A.e.size();i++) for (size_t j=0;j<B.e.size();j++) for (size_t k=0;k<C.e.size();k++)
    {
        const GaussProduct ab(A.e[i],A.R,B.e[j],B.R);
        const HeapHermite2 H2(ab.p,ab.PA,ab.PB,A.L+1,B.L+1);
        const Hermite1 Hc(C.e[k],C.L);
        const RNLM R(Lab+C.L+up, ab.p*C.e[k]/(ab.p+C.e[k]), ab.P-C.R);
        double s=0.0, sAbs=0.0;
        for (int N=0;N<=Pab.n;N++) for (int L=0;L<=Pab.l;L++) for (int M=0;M<=Pab.m;M++)
        {
            const Polarization nlm(N,L,M);
            double V=0.0, VAbs=0.0;
            for (int n=0;n<=pc.n;n++) for (int l=0;l<=pc.l;l++) for (int m=0;m<=pc.m;m++)
            {
                const Polarization q(n,l,m);
                const double v=Hc(q,pc)*R(axis<0 ? nlm+q : nlm+q+e);
                V+=v; VAbs+=std::fabs(v);
            }
            s+=H2(nlm,pa,pb)*V; sAbs+=std::fabs(H2(nlm,pa,pb))*VAbs;
        }
        const double sign = (pc.GetTotalL()%2) ? -1.0 : 1.0;
        const double f=ra.GetCoeffs()[i]*rb.GetCoeffs()[j]*rc.GetCoeffs()[k]*sign*2*π52*ab.Eij/(ab.p*C.e[k]*std::sqrt(ab.p+C.e[k]));
        sum+=f*s;
        if (size) *size+=std::fabs(f)*sAbs;
    }
    return axis<0 ? sum : -sum;
}
const rvec3_t theA(0.13,-0.21,0.34), theB(1.1,0.4,-0.3), theC(-0.6,0.9,0.7);
Side  a(int L) {return {rvec_t{0.6,0.4},      rvec_t{1.9,0.45},     theA,L};}
Side  b(int L) {return {rvec_t{0.3,0.8},      rvec_t{3.1,0.57},     theB,L};}
Side  c(int L) {return {rvec_t{0.5,-0.2,0.7}, rvec_t{7.3,1.2,0.33}, theC,L};}   // contracted: the coefficients multiply whole primitives

} // namespace

//! THE RULE ITSELF, on every primitive: a one-centre coefficient of unlike parity along any axis is EXACTLY zero (== 0.0, not small), at
//! every l the table holds and at exponents from 1e-4 to 1e8; and every like-parity one is NOT zero, so the rule leaves out nothing else.
TEST(M_ThreeCParity, AOneCentreHermiteCoefficientVanishesExactlyWhenTheParitiesDiffer)
{
    size_t zero=0, kept=0;
    for (double x=1e-4; x<2e8; x*=7.3)
    {
        const Hermite1 H(x, Hermite1::LMax);
        for (const Polarization& p : UpTo(Hermite1::LMax))
            for (int n=0;n<=p.n;n++) for (int l=0;l<=p.l;l++) for (int m=0;m<=p.m;m++)
            {
                const Polarization q(n,l,m);
                const double h=H(q,p);
                if (UnlikeParity(q,p)) {++zero; ASSERT_EQ(h, 0.0) << "exponent " << x << ": a skipped coefficient is not zero";}
                else                   {++kept; ASSERT_GT(h, 0.0) << "exponent " << x << ": a kept coefficient is zero";}
            }
    }
    std::printf("  [3C parity] coefficients: %zu unlike parity, all 0.0; %zu like parity, all > 0\n", zero, kept);
    EXPECT_GT(zero, kept);   // the skip leaves out the larger part
}
//! WHY THE RULE BELONGS TO ONE CENTRE: a pair's expansion about its product centre has unlike-parity coefficients unless the two functions
//! are concentric.  The fit side cannot be such a pair: Hermite1 takes an exponent and an l, no position.
TEST(M_ThreeCParity, ATwoCentreExpansionDoesNotFollowTheRule)
{
    auto largestUnlike=[](const rvec3_t& B)
    {
        const GaussProduct ab(1.3,rvec3_t(0,0,0),0.7,B);   // the first at the origin, so a concentric pair's product centre is exact
        const HeapHermite2 H2(ab.p,ab.PA,ab.PB,3,3);
        double x=0.0;
        for (const Polarization& pa : Components(2)) for (const Polarization& pb : Components(1))
            for (const Polarization& q : UpTo(3)) if (!(q>pa+pb) && UnlikeParity(q,pa+pb)) x=NanMax(x,std::fabs(H2(q,pa,pb)));
        return x;
    };
    EXPECT_EQ(largestUnlike(rvec3_t(0,0,0)), 0.0);
    EXPECT_GT(largestUnlike(theB), 1e-3);
}
//! THE KERNELS against the full sum: the group block (scalar route of every fit tensor) and the per-element Repulsion3C, orbitals s..f, the
//! fit function at EVERY l the kernel holds, contracted, on three centres off every axis.
TEST(M_ThreeCParity, TheKernelIsTheFullSumAtEveryFitL)
{
    const BasisSet::PrimitiveStore store;
    double worst=0.0; size_t checked=0;
    for (int Lc=0;Lc<=Hermite1::LMax;Lc++) for (int La=0;La<=3;La++) for (int Lb=0;Lb<=3;Lb++)
    {
        const GaussianRF ra=a(La).rf(), rb=b(Lb).rf(), rc=c(Lc).rf();
        const std::vector<Polarization> pa=Components(La), pb=Components(Lb), pc=Components(Lc);
        const GaussianRF *A=&ra, *B=&rb, *C=&rc;
        std::vector<double> out(pa.size()*pb.size()*pc.size());
        GaussianRF::Repulsion3CGroupBlock(store,&A,1,&B,1,&C,1,pa.data(),pa.size(),pb.data(),pb.size(),pc.data(),pc.size(),out.data());
        double err=0.0, big=0.0; size_t q=0;
        for (const Polarization& x : pa) for (const Polarization& y : pb) for (const Polarization& z : pc)
        {
            const double full=FullSum(a(La),b(Lb),c(Lc),x,y,z);
            big=NanMax(big,std::fabs(full));
            err=NanMax(err,std::fabs(out[q++]-full));
            err=NanMax(err,std::fabs(rc.Repulsion3C(store,ra,rb,x,y,z)-full));
            ++checked;
        }
        ASSERT_GT(big, 0.0);
        EXPECT_LE(err, 1e-13*big) << "La " << La << " Lb " << Lb << " Lc " << Lc << ": the kernel is not the full Hermite sum";
        worst=NanMax(worst,err/big);
    }
    std::printf("  [3C parity] scalar: %zu entries, fit l 0..%d, worst %.1e of the block's largest\n", checked, Hermite1::LMax, worst);
}
//! THE DERIVATIVE ROUTE shares the contraction (GaussianRF::ThreeCentreGradient, Enzyme over PairRepulsion3C): its gradient on centre C is
//! the full sum's analytic one, and the three centres' gradients add to zero (which carries the check to A and B together).
TEST(M_ThreeCParity, TheDerivativeIsTheFullSumsAtEveryFitL)
{
    double worst=0.0, worstShift=0.0;
    for (int Lc=0;Lc<=Hermite1::LMax;Lc++) for (int La=0;La<=2;La++) for (int Lb=0;Lb<=2;Lb++)
    {
        const std::vector<Polarization> pa=Components(La), pb=Components(Lb), pc=Components(Lc);
        std::vector<double> W(pa.size()*pb.size()), ct(pc.size());
        for (size_t k=0;k<W.size();k++)  W[k] =std::sin(0.7*double(k)+0.5*La+0.25*Lb+0.3);
        for (size_t t=0;t<ct.size();t++) ct[t]=std::cos(0.9*double(t)+0.2*Lc);
        rvec3_t gA,gB,gC;
        c(Lc).rf().ThreeCentreGradient(GaussianRF::ThreeCentre::Repulsion,a(La).rf(),b(Lb).rf(),pa.data(),pa.size(),pb.data(),pb.size(),
                                       pc.data(),ct.data(),pc.size(),W.data(),gA,gB,gC);
        double g[3]={0,0,0}, big=0.0;
        for (int x=0;x<3;x++) for (size_t p=0;p<pa.size();p++) for (size_t q=0;q<pb.size();q++) for (size_t t=0;t<pc.size();t++)
        {
            const double w=W[p*pb.size()+q]*ct[t];
            double size=0.0;
            g[x]+=w*FullSum(a(La),b(Lb),c(Lc),pa[p],pb[q],pc[t],x,&size);
            big+=std::fabs(w)*size;
        }
        const double err=NanMax(NanMax(std::fabs(gC.x-g[0]),std::fabs(gC.y-g[1])),std::fabs(gC.z-g[2]));
        const rvec3_t t=gA+gB+gC;
        const double shift=NanMax(NanMax(std::fabs(t.x),std::fabs(t.y)),std::fabs(t.z));
        ASSERT_GT(big, 0.0);
        EXPECT_LE(err,   1e-13*big) << "La " << La << " Lb " << Lb << " Lc " << Lc << ": dC is not the full sum's";
        EXPECT_LE(shift, 1e-12*big) << "La " << La << " Lb " << Lb << " Lc " << Lc << ": the gradients do not add to zero";
        worst=NanMax(worst,err/big); worstShift=NanMax(worstShift,shift/big);
    }
    std::printf("  [3C parity] derivative: fit l 0..%d, dC worst %.6e, dA+dB+dC worst %.6e, of the terms' size\n", Hermite1::LMax, worst, worstShift);
}
