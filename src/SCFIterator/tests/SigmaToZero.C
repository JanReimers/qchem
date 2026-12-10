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
import qchem.ElectronConfiguration.OccupationPolicy;    // FermiOccupancy (the rule) and its SigmaToZero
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
    const double mu=qchem::Orbitals::FermiLevel(e, g, Ne, kT);
    double E=0.0, minusTS=0.0;
    for (size_t i=0;i<e.size();i++)
    {
        const double f=qchem::Orbitals::FermiOccupancy(e[i], mu, kT);
        E+=f*e[i];
        if (f>1e-15 && f<1.0-1e-15) minusTS+=kT*(f*std::log(f)+(1.0-f)*std::log(1.0-f));
    }
    const auto est=qchem::FermiOccupancy(kT).SigmaToZero();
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
    const double mu=qchem::Orbitals::FermiLevel(e, g, 800.0, kT);
    double E=0.0, minusTS=0.0;
    for (size_t i=0;i<e.size();i++)
    {
        const double f=qchem::Orbitals::FermiOccupancy(e[i], mu, kT);
        E+=f*e[i];
        if (f>1e-15 && f<1.0-1e-15) minusTS+=kT*(f*std::log(f)+(1.0-f)*std::log(1.0-f));
    }
    const auto est=qchem::FermiOccupancy(kT).SigmaToZero();
    ASSERT_TRUE(est);
    qchem::EnergyBreakdown eb;
    eb.Add("Eband", E, qchem::EnergyRole::Potential, E);
    eb.AddEntropy(minusTS, est->weight, est->formula);
    EXPECT_NEAR(eb.GetTotalEnergy(), E0, 1e-12*std::fabs(E0));
    EXPECT_NEAR(*eb.GetSigmaToZeroEnergy(), E0, 1e-12*std::fabs(E0));
    EXPECT_FALSE(qchem::FermiOccupancy(kT).SigmaToZero()->formula.empty());
}
