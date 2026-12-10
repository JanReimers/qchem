// File: ElectronConfigurations/tests/Smearing.C  The occupation smearing functions (qchem.Smearing): Fermi-Dirac, Gaussian (MP order 0),
// Methfessel-Paxton order 1 and 2, Marzari-Vanderbilt (cold).
//
// What these pin, for EVERY flavour, by quadrature or finite difference rather than by a transcribed table:
//   (1) delta = -df/dy, and delta integrates to 1 (one electron per level crossing mu);
//   (2) the -TS kernel w satisfies w' = y delta (A variational in the levels at fixed N) and w(-inf) = 0;
//   (3) the moments: M_2 = INT y^2 delta is nonzero for Fermi-Dirac and Gaussian and ZERO for MP >= 1 and cold smearing (MP order N
//       kills every even moment up to 2N) -- which is exactly when the zero-width weight is 1/2 vs 0;
//   (4) f saturates to 0 / 1 beyond Reach(), MP / cold go negative somewhere (so D is not PSD), Fermi-Dirac never does.
#include "gtest/gtest.h"
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
import qchem.ElectronConfiguration.OccupationPolicy;   // SmearedOccupancy, MakeOccupancyRule (and qchem.Smearing through OrbitalView)

using namespace qchem;

namespace
{
std::vector<Smearing> AllFlavours(double width)
{
    using K=Smearing::Kind;
    return {{K::FermiDirac,width,1}, {K::MethfesselPaxton,width,0}, {K::MethfesselPaxton,width,1}, {K::MethfesselPaxton,width,2},
            {K::MarzariVanderbilt,width,1}};
}
//! INT_{-L}^{L} g(y) dy by composite Simpson on 40000 panels (the integrands are smooth and decay like e^{-y^2} or e^{-|y|}).
template <class G> double Simpson(G g, double L)
{
    const int n=40000; const double h=2.0*L/n;
    double s=g(-L)+g(L);
    for (int i=1;i<n;i++) s+=(i%2 ? 4.0 : 2.0)*g(-L+i*h);
    return s*h/3.0;
}
} // namespace

TEST(Smearing, DeltaIsMinusTheSlopeOfFAndCarriesOneElectron)
{
    const double sigma=0.02, mu=0.1;
    for (const Smearing& s : AllFlavours(sigma))
    {
        const double L= s.kind==Smearing::Kind::FermiDirac ? 40.0 : 8.0;
        for (double y : {-3.1, -1.2, -0.4, 0.0, 0.3, 0.9, 2.5})
        {
            const double e=mu+y*sigma, h=1e-5;
            const double dfdy=(s.Occupation(e+h*sigma,mu)-s.Occupation(e-h*sigma,mu))/(2.0*h);
            EXPECT_NEAR(-dfdy, s.Delta(e,mu), 1e-8) << s.Name() << " y=" << y;
        }
        EXPECT_NEAR(Simpson([&](double y){return s.Delta(mu+y*sigma,mu);}, L), 1.0, 1e-10) << s.Name();
        EXPECT_EQ(s.Occupation(mu-1.01*s.Reach()*sigma,mu), 1.0) << s.Name();
        EXPECT_EQ(s.Occupation(mu+1.01*s.Reach()*sigma,mu), 0.0) << s.Name();
    }
}

TEST(Smearing, TheMinusTSKernelMakesTheFreeEnergyVariational)
{
    const double sigma=0.02, mu=-0.3;
    for (const Smearing& s : AllFlavours(sigma))
    {
        for (double y : {-2.7, -1.1, -0.5, 0.0, 0.2, 0.8, 1.9})
        {
            const double e=mu+y*sigma, h=1e-5;
            const double dwdy=(s.MinusTS(e+h*sigma,mu)-s.MinusTS(e-h*sigma,mu))/(2.0*h*sigma);   // MinusTS = sigma w(y)
            EXPECT_NEAR(dwdy, y*s.Delta(e,mu), 1e-8) << s.Name() << " y=" << y << ": w' must be y delta";
        }
        EXPECT_EQ(s.MinusTS(mu-1.01*s.Reach()*sigma,mu), 0.0) << s.Name();
        EXPECT_EQ(s.MinusTS(mu+1.01*s.Reach()*sigma,mu), 0.0) << s.Name();
    }
    // Fermi-Dirac's kernel IS the Mermin entropy sigma [f ln f + (1-f) ln(1-f)] <= 0.
    const Smearing fd=Smearing::FermiDirac(sigma);
    const double e=mu+0.37*sigma, f=fd.Occupation(e,mu);
    EXPECT_NEAR(fd.MinusTS(e,mu), sigma*(f*std::log(f)+(1.0-f)*std::log(1.0-f)), 1e-16);
}

TEST(Smearing, TheSecondMomentDecidesTheZeroWidthWeight)
{
    const double sigma=0.01, mu=0.0;
    for (const Smearing& s : AllFlavours(sigma))
    {
        const double L= s.kind==Smearing::Kind::FermiDirac ? 40.0 : 8.0;
        auto moment=[&](int k){ return Simpson([&](double y){return std::pow(y,k)*s.Delta(mu+y*sigma,mu);}, L); };
        const double M2=moment(2);
        if (s.SigmaToZeroWeight()==0.5) EXPECT_GT(std::fabs(M2), 0.1) << s.Name() << ": M2 " << M2;
        else                            EXPECT_NEAR(M2, 0.0, 1e-10) << s.Name() << ": a zero weight needs M2 = 0";
        if (s.kind==Smearing::Kind::MethfesselPaxton)
            for (int k=2;k<=2*s.order;k+=2) EXPECT_NEAR(moment(k), 0.0, 1e-10) << s.Name() << " M" << k;
    }
    EXPECT_EQ(Smearing::FermiDirac(0.01).SigmaToZeroWeight(), 0.5);
    EXPECT_EQ((Smearing{Smearing::Kind::MarzariVanderbilt,0.01,1}).SigmaToZeroWeight(), 0.0);
}

// WHICH flavours leave [0, 1]: Methfessel-Paxton order >= 1 dips BELOW 0 (so D = sum f |C><C| is not PSD: doc/Pins.md pin 7) and above 1;
// cold smearing stays >= 0 (both of its terms are) but overshoots 1 (to ~1.08, QE's wgauss alike), so its D stays PSD; Fermi-Dirac and
// Gaussian stay in [0, 1].  Smearing::NegativeOccupations() is the answer the rho-route policy reads.
TEST(Smearing, OnlyMethfesselPaxtonGoesNegativeColdSmearingOvershootsOne)
{
    const double sigma=0.02, mu=0.0;
    for (const Smearing& s : AllFlavours(sigma))
    {
        double fmin=1.0, fmax=0.0;
        for (double y=-8.0;y<=8.0;y+=0.01) { const double f=s.Occupation(mu+y*sigma,mu); fmin=std::min(fmin,f); fmax=std::max(fmax,f); }
        const bool mp=s.kind==Smearing::Kind::MethfesselPaxton && s.order>=1, mv=s.kind==Smearing::Kind::MarzariVanderbilt;
        EXPECT_EQ(s.NegativeOccupations(), mp) << s.Name();
        if (mp) EXPECT_LT(fmin, -1e-3) << s.Name() << ": a negative occupation (D is not PSD)";
        else    EXPECT_GE(fmin, 0.0)  << s.Name();
        if (mp || mv) EXPECT_GT(fmax, 1.0+1e-3) << s.Name();
        else          EXPECT_LE(fmax, 1.0) << s.Name();
    }
}

TEST(Smearing, AnIntegerFillIsNotASmearing)
{
    EXPECT_THROW(Smearing{}.Occupation(0.0,0.0), std::logic_error);
    EXPECT_THROW(SmearedOccupancy(Smearing{}), std::logic_error);
    EXPECT_THROW((Smearing{Smearing::Kind::MethfesselPaxton,0.01,-1}).Occupation(0.0,0.0), std::logic_error);
    EXPECT_EQ(MakeOccupancyRule({.smearing={Smearing::Kind::MarzariVanderbilt,0.01,1}})->SmearingFunction().kind,
              Smearing::Kind::MarzariVanderbilt) << "the config value builds the flavour it states";
}

// THE RESPONSE WEIGHT for every flavour (2026-12-10): the quotient (f_n - f_m)/(e_n - e_m) away from degeneracy, and within 1e-6 sigma
// of it the derivative f'(e) at the pair's mean level -- Fermi-Dirac reads it off f, MP and cold smearing evaluate -delta(y)/sigma at
// the chemical potential the caller passes.  The weight is CONTINUOUS through the branch switch (the quotient just outside agrees to
// ~1e-6 relative), and a degenerate MP / cold weight with no chemical potential (NaN) is a broken invariant: it throws.
TEST(Smearing, EveryFlavoursDegenerateResponseWeightIsItsDerivative)
{
    const double sigma=0.01, mu=0.03, kNoMu=std::numeric_limits<double>::quiet_NaN();
    for (const Smearing& s : AllFlavours(sigma))
    {
        SmearedOccupancy r(s);
        for (double y : {-2.2, -0.7, 0.0, 0.4, 1.3})
        {
            const double e=mu+y*sigma, f=s.Occupation(e,mu), exact=-s.Delta(e,mu)/sigma;
            EXPECT_NEAR(r.ResponseWeight(e,f,e,f,mu), exact, 1e-12*std::max(1.0,std::fabs(exact))) << s.Name() << " y=" << y;
            // Just outside the switch the quotient is f' at the pair's MEAN level to O(d^2) (not at e: near a zero of MP's delta the
            // half-step offset alone is 2e-5 relative, measured at MP1 y = 1.3).
            const double d=3e-6*sigma, fd=s.Occupation(e+d,mu), mid=-s.Delta(e+0.5*d,mu)/sigma;
            EXPECT_NEAR(r.ResponseWeight(e,f,e+d,fd,mu), mid, 1e-6*std::max(1.0,std::fabs(mid))) << s.Name() << " y=" << y << ": continuous";
        }
        if (s.kind!=Smearing::Kind::FermiDirac) EXPECT_THROW(r.ResponseWeight(mu,0.4,mu,0.4,kNoMu), std::logic_error) << s.Name();
    }
}
