// File: src/SCFIterator/tests/SigmaToZero.C  The Fermi rule's zero-width weight, checked on a model spectrum (OpenWork §3E).
//
// The rule states w = 1/2 (E(sigma->0) = A - w(-TS) = (E+A)/2) from the Sommerfeld expansion.  This drives the PRODUCTION Fermi kernel
// (Orbitals::FermiOccupancy, FermiLevel: the mu solve every smeared block uses) over a dense non-interacting spectrum with a CURVED density of
// states, so the claim is tested where the expansion's next order is alive: A misses E(0) by -(pi^2/6) g (kT)^2, the estimate by O(kT^4).
// Non-interacting is enough: the weight is a property of f(eps), and A's variational form is what carries it to an SCF.
#include <gtest/gtest.h>
#include <cmath>
#include <iostream>
import qchem.Orbitals;                                  // FermiOccupancy, FermiLevel: the production kernel
import qchem.ElectronConfiguration.OccupationPolicy;    // SmearedOccupancy (the rule) and its SigmaToZero
import qchem.Energy;                                    // EnergyBreakdown::AddEntropy / GetSigmaToZeroEnergy: the one combination
import qchem.Types;

namespace
{
// A free-electron-like band, g(eps) ~ sqrt(eps) on [0,1]: level i sits at eps_i = ((i+1/2)/M)^(2/3), so the spacing is ~1/M.
constexpr size_t M=200000;
constexpr double Ne=0.4*M;                 // a Fermi level inside the band, eps_F = 0.4^(2/3) ~ 0.54
struct Smeared { double A, E0est, E; };
Smeared Fill(const rvec_t& e, double kT)
{
    const rvec_t g(e.size(), 1.0);
    const double mu=qchem::Orbitals::FermiLevel(e, g, Ne, qchem::Smearing::FermiDirac(kT));
    double E=0.0, minusTS=0.0;
    for (size_t i=0;i<e.size();i++)
    {
        const double f=qchem::Orbitals::FermiOccupancy(e[i], mu, kT);
        E+=f*e[i];
        if (f>1e-15 && f<1.0-1e-15) minusTS+=kT*(f*std::log(f)+(1.0-f)*std::log(1.0-f));
    }
    const auto est=qchem::SmearedOccupancy(qchem::Smearing::FermiDirac(kT)).SigmaToZero();
    EXPECT_TRUE(est);
    qchem::EnergyBreakdown eb;
    eb.Add("Eband", E, qchem::EnergyRole::Potential, E);
    eb.AddEntropy(minusTS, est->weight, est->formula);
    return {eb.GetTotalEnergy(), *eb.GetSigmaToZeroEnergy(), E};
}
} // namespace

TEST(SigmaToZero, TheFermiRulesWeightRemovesTheKT2BiasOfTheFreeEnergy)
{
    rvec_t e(M);
    for (size_t i=0;i<M;i++) e[i]=std::pow((i+0.5)/M, 2.0/3.0);
    double E0=0.0;                                      // kT = 0: the lowest Ne levels (Ne is an integer here)
    for (size_t i=0;i<size_t(Ne);i++) E0+=e[i];

    const Smeared a=Fill(e, 0.02), b=Fill(e, 0.01);    // kT >> the level spacing (~3e-6 at eps_F), << the band width
    const double dA_a=a.A-E0, dA_b=b.A-E0, d0_a=a.E0est-E0, d0_b=b.E0est-E0;
    std::cout<<"[sigma->0] kT 0.02: A-E0 "<<dA_a<<"  estimate-E0 "<<d0_a<<";  kT 0.01: A-E0 "<<dA_b<<"  estimate-E0 "<<d0_b<<std::endl;
    // A is biased LOW by (pi^2/6) g (kT)^2 and the internal energy HIGH by the same: the free energy alone is the wrong answer.
    EXPECT_LT(dA_a, 0.0);
    EXPECT_GT(a.E-E0, 0.0);
    EXPECT_NEAR(dA_a/dA_b, 4.0, 0.1) << "A's bias is (kT)^2";
    // The estimate: what is left is O(kT^4), so it is two orders below A's bias here and falls ~16x per halving of kT.
    EXPECT_LT(std::fabs(d0_a), 1e-2*std::fabs(dA_a)) << "A-E0 " << dA_a << ", estimate-E0 " << d0_a;
    EXPECT_LT(std::fabs(d0_b), 1e-2*std::fabs(dA_b)) << "A-E0 " << dA_b << ", estimate-E0 " << d0_b;
    EXPECT_GT(std::fabs(d0_a/d0_b), 8.0) << "the residual is higher order than (kT)^2: " << d0_a << " vs " << d0_b;
}

// The kT -> 0 IDENTITY: as the width closes, the estimate, A and E all meet E(0).
TEST(SigmaToZero, AsTheWidthClosesTheEstimateTheFreeEnergyAndEMeetEOfZero)
{
    rvec_t e(2000);
    for (size_t i=0;i<e.size();i++) e[i]=std::pow((i+0.5)/e.size(), 2.0/3.0);
    // Ne = 800: a Fermi level between two levels.  kT far below their spacing leaves f exactly 0 / 1 in double precision.
    double E0=0.0;
    for (size_t i=0;i<800;i++) E0+=e[i];
    const rvec_t g(e.size(), 1.0);
    const double kT=1e-6;
    const double mu=qchem::Orbitals::FermiLevel(e, g, 800.0, qchem::Smearing::FermiDirac(kT));
    double E=0.0, minusTS=0.0;
    for (size_t i=0;i<e.size();i++)
    {
        const double f=qchem::Orbitals::FermiOccupancy(e[i], mu, kT);
        E+=f*e[i];
        if (f>1e-15 && f<1.0-1e-15) minusTS+=kT*(f*std::log(f)+(1.0-f)*std::log(1.0-f));
    }
    const auto est=qchem::SmearedOccupancy(qchem::Smearing::FermiDirac(kT)).SigmaToZero();
    ASSERT_TRUE(est);
    qchem::EnergyBreakdown eb;
    eb.Add("Eband", E, qchem::EnergyRole::Potential, E);
    eb.AddEntropy(minusTS, est->weight, est->formula);
    EXPECT_NEAR(eb.GetTotalEnergy(), E0, 1e-12*std::fabs(E0));
    EXPECT_NEAR(*eb.GetSigmaToZeroEnergy(), E0, 1e-12*std::fabs(E0));
    EXPECT_FALSE(qchem::SmearedOccupancy(qchem::Smearing::FermiDirac(kT)).SigmaToZero()->formula.empty());
}

// METHFESSEL-PAXTON AND COLD SMEARING on the same curved spectrum (2026-12-10): their free energy A carries NO sigma^2 bias (the second
// moment of their delta is 0), so A itself is the zero-width estimate (weight 0) and its residual falls faster than sigma^2; the
// bracketed mu solve still lands on the electron count although N(mu) is no longer monotone in principle.
namespace
{
struct Flavoured { double A, E0est, N; };
Flavoured FillWith(const rvec_t& e, const qchem::Smearing& s)
{
    const rvec_t g(e.size(), 1.0);
    const double mu=qchem::Orbitals::FermiLevel(e, g, Ne, s);
    double E=0.0, minusTS=0.0, N=0.0;
    for (size_t i=0;i<e.size();i++)
    {
        const double f=s.Occupation(e[i], mu);
        E+=f*e[i]; N+=f; minusTS+=s.MinusTS(e[i], mu);
    }
    const auto est=qchem::SmearedOccupancy(s).SigmaToZero();
    EXPECT_TRUE(est);
    qchem::EnergyBreakdown eb;
    eb.Add("Eband", E, qchem::EnergyRole::Potential, E);
    eb.AddEntropy(minusTS, est->weight, est->formula);
    return {eb.GetTotalEnergy(), *eb.GetSigmaToZeroEnergy(), N};
}
} // namespace

TEST(SigmaToZero, ColdAndMethfesselPaxtonFreeEnergiesHaveNoSigma2Bias)
{
    rvec_t e(M);
    for (size_t i=0;i<M;i++) e[i]=std::pow((i+0.5)/M, 2.0/3.0);
    double E0=0.0;
    for (size_t i=0;i<size_t(Ne);i++) E0+=e[i];
    const double fdBias=Fill(e, 0.02).A-E0;   // Fermi-Dirac's A at the same width: the sigma^2 bias these flavours remove
    using K=qchem::Smearing::Kind;
    for (const qchem::Smearing& s0 : {qchem::Smearing{K::MarzariVanderbilt,0.02,1}, qchem::Smearing{K::MethfesselPaxton,0.02,1},
                                      qchem::Smearing{K::MethfesselPaxton,0.02,2}})
    {
        qchem::Smearing s1=s0; s1.width=0.01;
        const Flavoured a=FillWith(e, s0), b=FillWith(e, s1);
        EXPECT_NEAR(a.N, Ne, 1e-6*Ne) << s0.Name() << ": the bracketed mu solve meets the electron count";
        EXPECT_NEAR(b.N, Ne, 1e-6*Ne) << s0.Name();
        EXPECT_EQ(a.E0est, a.A) << s0.Name() << ": weight 0, the estimate IS A";
        std::cout<<"[sigma->0] "<<s0.Name()<<": A-E0 "<<a.A-E0<<" / "<<b.A-E0<<"  (Fermi-Dirac "<<fdBias<<")"<<std::endl;
        EXPECT_LT(std::fabs(a.A-E0), 1e-2*std::fabs(fdBias)) << s0.Name() << ": no sigma^2 bias";
        // Measured: cold 8.0x per halving (sigma^3), MP1 16x (sigma^4).  MP2 sits at 6e-7 / 2e-7, the roundoff of a 2e5-term sum of
        // ~5e4: below 1e-5 the ratio is noise, so only the bias bound above applies there.
        if (std::fabs(b.A-E0)>1e-5) EXPECT_GT(std::fabs((a.A-E0)/(b.A-E0)), 6.0) << s0.Name() << ": the residual is higher order than sigma^2";
    }
}
