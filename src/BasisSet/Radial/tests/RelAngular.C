// File: UnitTests/RelAngular.C  Tests for relativistic Wigner 3j symbols.
#include "gtest/gtest.h"
#include <cmath>
#include <iostream>
#include <stdexcept>
import qchem.BasisSet.Radial.Evaluators.Internal.Wigner3j;        //Wigner::wigner3j (home-grown core)
import qchem.BasisSet.Radial.Evaluators.Internal.RelWigner3j;
import qchem.BasisSet.Radial.Evaluators.Internal.RelAngularIntegrals;
import qchem.BasisSet.Radial.Evaluators.Internal.AngularIntegrals;
import qchem.Types;                                              // rvec11_t
using namespace qchem;

using std::cout;
using std::endl;

class RelWigner3jTests : public ::testing::Test {};

// Spot-check the home-grown 3j core (integer + half-integer) against closed-form values, validating sign
// AND magnitude.  Zero in the MIDDLE column: (j1 0 j3; m 0 -m) = (-1)^(j1+j3) (-1)^(j1-m)/sqrt(2j1+1)
// (the extra (-1)^(j1+j2+j3) is the column-swap phase from the last-column form).  These pin a few exact
// values; the completeness SumRule below + the RelAngularIntegrals tests + the DHF atom energies exercise
// the table broadly.  (The exhaustive oracle sweep vs the wignerSymbols submodule validated the core, then
// was retired with the submodule.)
TEST_F(RelWigner3jTests, KnownValues)
{
    EXPECT_NEAR(Wigner::wigner3j(0.5,0.0,0.5, 0.5,0.0,-0.5), -1.0/std::sqrt(2.0), 1e-15); // j=½:  -1/√2
    EXPECT_NEAR(Wigner::wigner3j(1.5,0.0,1.5, 0.5,0.0,-0.5),  0.5,                1e-15); // j=3/2: +1/2
    EXPECT_NEAR(Wigner::wigner3j(1.0,0.0,1.0, 0.0,0.0, 0.0), -1.0/std::sqrt(3.0), 1e-15); // integer j=1
    EXPECT_EQ  (Wigner::wigner3j(0.5,0.0,0.5, 0.5,0.0, 0.5),  0.0);                       // selection rule
    // Routed through the RelWigner3j (κ-indexed) wrapper: parity symbol for s_1/2 (κ=-1).
    EXPECT_NEAR(RelWigner3j::w3j(-1,-1,0), -1.0/std::sqrt(2.0), 1e-15);
}

// Completeness sum rule: Σ_k (2k+1) * (ja k jb / ½ 0 -½)^2 = 1  [for fixed ja==jb]
// Follows from completeness of CG coefficients; k runs up to ja+jb = 2*LMax+1.
TEST_F(RelWigner3jTests, SumRule)
{
    const int LMax=4, KMax=LMax+1, KkMax=2*LMax+1;
    for (int κ=-(KMax); κ<=KMax; κ++)
    {
        if (κ==0) continue;
        double j = κ>0 ? κ-0.5 : -κ-0.5;
        double sum=0.0;
        for (int k=0; k<=KkMax; k++)
        {
            double w = RelWigner3j::w3j(κ, κ, k);
            sum += (2*k+1)*w*w;
        }
        EXPECT_NEAR(sum, 1.0, 1e-13) << "κ=" << κ << " j=" << j;
    }
}

class RelAngularIntegralsTests : public ::testing::Test {};

// For s1/2 (κ=-1, l=0): ml=0 always, all CG=1.
// Direct : RelDirect  == NR_Direct (0,0,0,0) for ALL (mja,mjc) pairs.
// Exchange: RelExchange includes the spin δ, so it is non-zero only when mja==mjc
//           (same-spin), where it equals NR_Exchange(0,0,0,0); zero otherwise.
TEST_F(RelAngularIntegralsTests, S12ExactlyNR)
{
    rvec11_t nr_coulomb  = AngularIntegrals::Direct  (0, 0, 0, 0);
    rvec11_t nr_exchange = AngularIntegrals::Exchange(0, 0, 0, 0);
    for (double mja : {-0.5, 0.5})
    for (double mjc : {-0.5, 0.5})
    {
        rvec11_t rc = RelAngularIntegrals::Direct  (-1,-1,mja,mjc);
        rvec11_t re = RelAngularIntegrals::Exchange(-1,-1,mja,mjc);
        rvec11_t re_expected = (mja==mjc) ? nr_exchange : rvec11_t(0.0);
        for (size_t k=0; k<rc.size(); k++)
        {
            EXPECT_NEAR(rc[k], nr_coulomb[k],    1e-13) << "Direct   mja=" << mja << " mjc=" << mjc << " k=" << k;
            EXPECT_NEAR(re[k], re_expected[k],   1e-13) << "Exchange mja=" << mja << " mjc=" << mjc << " k=" << k;
        }
    }
}

// Hermitian symmetry: Direct (κa,κc,mja,mjc) == Direct (κc,κa,mjc,mja)
TEST_F(RelAngularIntegralsTests, DirectSymmetry)
{
    const int LMax=3, KMax=LMax+1;
    for (int κa=-(KMax); κa<=KMax; κa++) { if (κa==0) continue;
    for (int κc=-(KMax); κc<=KMax; κc++) { if (κc==0) continue;
        double ja=κa>0?κa-0.5:-κa-0.5, jc=κc>0?κc-0.5:-κc-0.5;
        for (double mja=-ja; mja<=ja; mja+=1.0)
        for (double mjc=-jc; mjc<=jc; mjc+=1.0)
        {
            rvec11_t ac=RelAngularIntegrals::Direct (κa,κc,mja,mjc);
            rvec11_t ca=RelAngularIntegrals::Direct (κc,κa,mjc,mja);
            for (size_t k=0; k<ac.size(); k++)
                EXPECT_NEAR(ac[k], ca[k], 1e-13)
                    << "κa=" << κa << " κc=" << κc << " mja=" << mja << " mjc=" << mjc << " k=" << k;
        }
    }}
}

// Full-NLManifold sum rule via CG completeness:
// Summing RelDirect  over ALL (κa,κb) pairs in the l NLManifold (including cross terms)
// and over all mja,mjb gives exactly 4 × NR sum, because the independent CG sums
// for a and c each collapse to 1 (completeness), and the two independent ms sums
// each contribute a factor of 2.
// Σ_{κa,κb∈{κm,κp}} Σ_{mja,mjc} RelDirect (κa,κb,mja,mjc) = 4 × Σ_{ma,mc} NR_Direct (l,l,ma,mc)
TEST_F(RelAngularIntegralsTests, CombinedLMultipletsEqualNR)
{
    struct RelativisticLPair { int l, κminus, κplus; }; // κminus=l (j=l-½), κplus=-(l+1) (j=l+½)
    for (auto [l,κm,κp] : std::initializer_list<RelativisticLPair>{{1,1,-2},{2,2,-3},{3,3,-4}})
    {
        rvec11_t Ak_rel(0.0);
        for (int κa : {κm, κp})
        for (int κb : {κm, κp})  // all cross-κ pairs
        {
            double ja=κa>0?κa-0.5:-κa-0.5;
            double jb=κb>0?κb-0.5:-κb-0.5;
            for (double mja=-ja; mja<=ja; mja+=1.0)
            for (double mjc=-jb; mjc<=jb; mjc+=1.0)
                Ak_rel += RelAngularIntegrals::Direct (κa,κb,mja,mjc);
        }
        rvec11_t Ak_nr(0.0);
        for (int ma=-l; ma<=l; ma++)
        for (int mc=-l; mc<=l; mc++)
            Ak_nr += AngularIntegrals::Direct (l,l,ma,mc);

        for (size_t k=0; k<Ak_rel.size(); k++)
            EXPECT_NEAR(Ak_rel[k], 4.0*Ak_nr[k], 1e-8) << "l=" << l << " k=" << k;
    }
}

// The fixed-size 3j tables THROW beyond their bound at the entry point (CLAUDE.md "Where to check, and with what";
// OpenWork row "Fixed-size tables ... guarded by ASSERT only", 2026-11-04).  Wigner3j's table holds l <= LMax and is
// checked once at the angular evaluators' construction (NR_Angular, RKB_Angular call CheckL); RelWigner3j checks its
// κ/k bounds (the Racah core's Fact-table reach) at each lookup, which sits outside any hot loop.
TEST_F(RelWigner3jTests, TablesRefuseBeyondTheirBound)
{
    EXPECT_NO_THROW(Wigner3j::CheckL(Wigner3j::LMax));
    EXPECT_THROW   (Wigner3j::CheckL(Wigner3j::LMax+1), std::out_of_range);
    EXPECT_THROW   (Wigner3j::CheckL(-1)              , std::out_of_range);
    const int K=RelWigner3j::KMax, Kk=RelWigner3j::KkMax;
    EXPECT_NO_THROW(RelWigner3j::w3j(-K, -K, Kk-1));
    EXPECT_THROW   (RelWigner3j::w3j(K+1, -1, 0)     , std::out_of_range);
    EXPECT_THROW   (RelWigner3j::w3j(0, -1, 0)       , std::out_of_range);
    EXPECT_THROW   (RelWigner3j::w3j(-1, -1, Kk+1)   , std::out_of_range);
    EXPECT_THROW   (RelWigner3j::w3j(-K-1, -1, 0, 0.5, 0.5), std::out_of_range);
}
