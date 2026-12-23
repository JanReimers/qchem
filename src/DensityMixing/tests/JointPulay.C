// File: src/ChargeDensity/tests/JointPulay.C  ONE Pulay history over BOTH spin channels.
//
// A memoryless FILTER (Kerker's G^2/(G^2+G0^2)) is linear and channel-diagonal, so running one per spin
// channel is identical to running it jointly.  An EXTRAPOLATOR is not: its coefficients come from a
// least-squares fit over a residual HISTORY, so two independent fits give c_up != c_dn and the extrapolated
// pair (Sum c_up_i rho_up_i, Sum c_dn_i rho_dn_i) is a state that NEVER OCCURRED on the trajectory -- each
// channel still conserves its own charge, but the MOMENT comes out an arbitrary synthesised combination of
// the history moments.  That is the MnO AFM-II ejection (doc/SymmetryUpgradePlan.md sec 7 step 7): a run
// sitting at E ~ -61.25, m_stag ~ 0.35 thrown to -49 with the moment collapsed, then climbing back.
//
// The cure is one B summed over the channels and ONE coefficient vector -- spin is just another irrep,
// exactly as the Fock-space DIIS already sums its B over spatial irreps.  These tests drive GSpaceMixer with a
// PulayExtrapolation (D9: ONE extrapolator over every channel) on a hand-built trajectory and check it against an INDEPENDENT reference written here
// (its own map arithmetic, its own DIIS calls), so a change to the mixer's algebra cannot silently drag the
// oracle with it.
//
// The mixers are built with alpha=1 and G0=0, i.e. the Kerker filter is identically 1 and the step is a pure
// passthrough: the mixed state IS rho~_out*, so every assertion reads the EXTRAPOLATION directly with no
// filter algebra in the way.
#include "gtest/gtest.h"
#include <complex>
#include <memory>
#include <vector>

import qchem.DensityMixing.Internal.GSpaceMixer;          // GSpaceMixer, ChannelSpec (+ GField via FieldMixer) -- tests may import Internal
import qchem.DensityMixing.Internal.FieldExtrapolators;   // NoExtrapolation, PulayExtrapolation
import qchem.DensityMixing.FourierMixCD;   // FourierMixCD
import qchem.UnitCell;                     // UnitCell + MakeReciprocal
import qchem.ReciprocalLattice;            // ReciprocalLattice
import qchem.Math.DIIS;                    // the bordered solve (the reference's own calls)
import qchem.Blaze;                        // rsmat_t / rvec_t / blazem::zero
import qchem.Types;                        // dcmplx, ivec3_t
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using namespace qchem::ChargeDensity;
using namespace qchem::DensityMixing;

namespace
{

ReciprocalLattice Recip(double a) { UnitCell cell(a); return ReciprocalLattice(cell.MakeReciprocal()); }

const ivec3_t Z(0,0,0), A(1,0,0), B(0,1,0), C(1,1,0);

ΔG_Map Field(double z, double a, double b, double c)
{
    ΔG_Map m;
    m[Z]=dcmplx(z,0.0); m[A]=dcmplx(a,0.0); m[B]=dcmplx(b,0.0); m[C]=dcmplx(c,0.0);
    return m;
}

// --- the reference's own map arithmetic (deliberately NOT the ΔG_Map operators / ResidualInnerRe the mixers use) ---
ΔG_Map Sub(const ΔG_Map& x, const ΔG_Map& y)
{
    ΔG_Map r=x;
    for (const auto& [k,v]:y) r[k]-=v;
    return r;
}
ΔG_Map Combine(const std::vector<ΔG_Map>& maps, const rvec_t& c)
{
    ΔG_Map r;
    for (size_t i=0;i<maps.size();++i) for (const auto& [k,v]:maps[i]) r[k]+=c[i]*v;
    return r;
}
double Inner(const ΔG_Map& x, const ΔG_Map& y)      // Re Sum_{G!=0} conj(x)*y -- G=0 carries the charge
{
    double s=0.0;
    for (const auto& [k,v]:x)
        if (!(k==Z)) if (auto it=y.find(k); it!=y.end()) s+=std::real(std::conj(v)*it->second);
    return s;
}
rsmat_t Overlap(const std::vector<ΔG_Map>& res)
{
    const size_t n=res.size();
    rsmat_t Bm=blazem::zero<double>(n);
    for (size_t i=0;i<n;++i) for (size_t j=i;j<n;++j) Bm(i,j)=Inner(res[i],res[j]);
    return Bm;
}
double MaxDiff(const ΔG_Map& x, const ΔG_Map& y)
{
    double d=0.0;
    for (const auto& [k,v]:x) d=qchem::NanMax(d, std::abs(v - (y.count(k) ? y.at(k) : dcmplx(0.0))));
    for (const auto& [k,v]:y) if (!x.count(k)) d=qchem::NanMax(d,std::abs(v));
    return d;
}

//! THE TRAJECTORY: the freshly collocated rho~_out of each channel, per iteration.  Deliberately asymmetric
//! (the up channel's residual lives mostly on G=A, the down channel's on G=B) -- that asymmetry is exactly
//! what makes two independent fits disagree.
struct Trajectory
{
    std::vector<ΔG_Map> up{Field(0.520,0.20,0.14,0.030), Field(0.505,0.26,0.11,0.045), Field(0.500,0.22,0.13,0.035)};
    std::vector<ΔG_Map> dn{Field(0.510,0.16,0.22,0.040), Field(0.505,0.12,0.27,0.025), Field(0.500,0.14,0.25,0.030)};
    ΔG_Map seedUp=Field(0.50,0.30,0.10,0.05);
    ΔG_Map seedDn=Field(0.50,0.10,0.30,0.02);
    size_t Steps() const { return up.size(); }
};

//! The reference mixer: alpha=1, G0=0 (so mixed == rho~_out*), history depth 8, no priming.  \a joint
//! selects the ONE-B-summed-over-channels solve; otherwise each channel solves its own B (the defect).
struct Reference
{
    std::vector<ΔG_Map> mixedUp, mixedDn;   //!< the mixed state after each step
    std::vector<rvec_t> cUp, cDn;           //!< the coefficients used at each step (empty while n<2)

    Reference(const Trajectory& t, bool joint)
    {
        std::vector<ΔG_Map> outsU, outsD, resU, resD;
        ΔG_Map inU=t.seedUp, inD=t.seedDn;
        for (size_t k=0;k<t.Steps();++k)
        {
            outsU.push_back(t.up[k]); resU.push_back(Sub(t.up[k],inU));
            outsD.push_back(t.dn[k]); resD.push_back(Sub(t.dn[k],inD));
            rvec_t cu, cd;
            if (resU.size()>=2)
            {
                if (joint)
                {
                    rsmat_t Bj=Overlap(resU); Bj+=Overlap(resD);      // B_ij = Sum_sigma <r_i,r_j>_sigma
                    cu=cd=Math::DIIS::Coefficients(Math::DIIS::Bordered(Bj));
                }
                else
                {
                    cu=Math::DIIS::Coefficients(Math::DIIS::Bordered(Overlap(resU)));
                    cd=Math::DIIS::Coefficients(Math::DIIS::Bordered(Overlap(resD)));
                }
                inU=Combine(outsU,cu); inD=Combine(outsD,cd);          // alpha=1 => mixed == rho~_out*
            }
            else { inU=t.up[k]; inD=t.dn[k]; }                         // n<2 => the plain un-extrapolated step
            mixedUp.push_back(inU); mixedDn.push_back(inD);
            cUp.push_back(cu); cDn.push_back(cd);
        }
    }
};

//! A hand-field mixer: no ρ̃ projector (the G-space is just the lattice), so it is driven through MixFields / ReseatFields.
DensityGSpace Hand(const ReciprocalLattice& r) { return DensityGSpace{.recip=r}; }
ChannelSpec Spec(const ReciprocalLattice& r, double relax, double G0, const ΔG_Map& seed, double charge)
{ return ChannelSpec{KerkerPreconditioner(relax, G0, Hand(r)), GField{seed, rvec_t{}}, charge}; }

std::unique_ptr<GSpaceMixer> MakeMixer(std::vector<ChannelSpec> ch, std::unique_ptr<FieldExtrapolator> x, const ReciprocalLattice& r)
{
    const ChannelBasis b = ch.size()==1 ? ChannelBasis::Single : ChannelBasis::SpinChannels;
    return std::make_unique<GSpaceMixer>(std::move(ch), std::move(x), Hand(r), b);
}
std::unique_ptr<GSpaceMixer> MakePulay(const ReciprocalLattice& r, const ΔG_Map& seed, double charge, double relax=1.0, int start=0)
{   // alpha=relax, G0=0 (filter == 1), depth 8, no priming by default; no raw-raster shadow.
    std::vector<ChannelSpec> ch; ch.push_back(Spec(r, relax, 0.0, seed, charge));
    return MakeMixer(std::move(ch), std::make_unique<PulayExtrapolation>(8, start, 1), r);
}
std::unique_ptr<GSpaceMixer> MakeKerker(const ReciprocalLattice& r, const ΔG_Map& seed, double charge)
{
    std::vector<ChannelSpec> ch; ch.push_back(Spec(r, 0.4, 1.0, seed, charge));
    return MakeMixer(std::move(ch), std::make_unique<NoExtrapolation>(), r);
}
double Step(GSpaceMixer& m, const ΔG_Map& f) { return m.MixFields({GField{f, rvec_t{}}}); }

} //namespace

// The CURE: ONE extrapolator over both channels extrapolates them with ONE coefficient vector solved
// from the SUMMED B -- so the mixed pair is Sum c_i (rho_up_i, rho_dn_i), a point in the affine span of the
// PAIRS the trajectory actually visited, and its moment is Sum c_i m_i with the same weights.
TEST(JointPulay, OneHistoryOverBothChannels)
{
    const ReciprocalLattice recip=Recip(10.0);
    const Trajectory t;
    const Reference  ref(t,/*joint*/true);
    std::vector<ChannelSpec> ch;
    ch.push_back(Spec(recip,1.0,0.0,t.seedUp,8.0)); ch.push_back(Spec(recip,1.0,0.0,t.seedDn,6.0));
    auto pair=MakeMixer(std::move(ch), std::make_unique<PulayExtrapolation>(8, 0, 2), recip);

    for (size_t k=0;k<t.Steps();++k)
    {
        pair->MixFields({GField{t.up[k],rvec_t{}}, GField{t.dn[k],rvec_t{}}});
        EXPECT_LT(MaxDiff(pair->Field(0).tilde, ref.mixedUp[k]), 1e-12) << "up channel, step " << k;
        EXPECT_LT(MaxDiff(pair->Field(1).tilde, ref.mixedDn[k]), 1e-12) << "dn channel, step " << k;
    }
    // The moment of the extrapolated state is the SAME combination of history moments as the density.
    const rvec_t& c=ref.cUp.back();
    ASSERT_EQ(c.size(), t.Steps());
    std::vector<ΔG_Map> moments;
    for (size_t i=0;i<t.Steps();++i) moments.push_back(Sub(t.up[i],t.dn[i]));
    EXPECT_LT(MaxDiff(Sub(pair->Field(0).tilde, pair->Field(1).tilde), Combine(moments,c)), 1e-12);
}

// THE DEFECT, kept measurable: one single-channel Pulay mixer per channel, each with its OWN extrapolator, fits two
// DIFFERENT coefficient vectors, and the moment it synthesises is off the trajectory.  The
// first half of this test is also the regression that the single-channel path itself is unchanged.
TEST(JointPulay, SplitHistoryFitsDifferentCoefficientsAndMovesTheMoment)
{
    const ReciprocalLattice recip=Recip(10.0);
    const Trajectory t;
    const Reference  split(t,/*joint*/false), joint(t,/*joint*/true);
    auto up=MakePulay(recip,t.seedUp,8.0), dn=MakePulay(recip,t.seedDn,6.0);

    for (size_t k=0;k<t.Steps();++k)
    {
        Step(*up, t.up[k]);                              // two histories: each solves its OWN B
        Step(*dn, t.dn[k]);
        EXPECT_LT(MaxDiff(up->Field(0).tilde, split.mixedUp[k]), 1e-12) << "up channel, step " << k;
        EXPECT_LT(MaxDiff(dn->Field(0).tilde, split.mixedDn[k]), 1e-12) << "dn channel, step " << k;
    }
    // The two fits genuinely disagree on this trajectory...
    const rvec_t &cu=split.cUp.back(), &cd=split.cDn.back();
    ASSERT_EQ(cu.size(), t.Steps());
    double dc=0.0; for (size_t i=0;i<cu.size();++i) dc=qchem::NanMax(dc,std::fabs(cu[i]-cd[i]));
    EXPECT_GT(dc, 1e-3) << "the trajectory is not asymmetric enough to exercise the defect";
    // ...and the moment they synthesise is NOT the one a single fit gives -- the ejection, in miniature.
    const ΔG_Map mSplit=Sub(up->Field(0).tilde, dn->Field(0).tilde);
    const ΔG_Map mJoint=Sub(joint.mixedUp.back(), joint.mixedDn.back());
    EXPECT_GT(MaxDiff(mSplit,mJoint), 1e-4);
}

// The other half of D9: a memoryless FILTER is channel-diagonal, so with NO extrapolator a two-channel mixer is exactly two
// one-channel mixers -- splitting the filter is free, only the history must be shared.  (And the trace names the recipe.)
TEST(JointPulay, AMemorylessFilterSplitsFreely)
{
    const ReciprocalLattice recip=Recip(10.0);
    const Trajectory t;
    std::vector<ChannelSpec> ch;
    ch.push_back(Spec(recip,0.4,1.0,t.seedUp,8.0)); ch.push_back(Spec(recip,0.4,1.0,t.seedDn,6.0));
    auto pair=MakeMixer(std::move(ch), std::make_unique<NoExtrapolation>(), recip);
    auto up=MakeKerker(recip,t.seedUp,8.0), dn=MakeKerker(recip,t.seedDn,6.0);
    for (size_t k=0;k<t.Steps();++k)
    {
        pair->MixFields({GField{t.up[k],rvec_t{}}, GField{t.dn[k],rvec_t{}}});
        Step(*up, t.up[k]); Step(*dn, t.dn[k]);
        EXPECT_EQ(MaxDiff(pair->Field(0).tilde, up->Field(0).tilde), 0.0) << "up channel, step " << k;
        EXPECT_EQ(MaxDiff(pair->Field(1).tilde, dn->Field(0).tilde), 0.0) << "dn channel, step " << k;
    }
    EXPECT_STREQ(pair->Tag(), "Ker");
    EXPECT_STREQ(MakePulay(recip,t.seedUp,8.0)->Tag(), "Pul");            // G0 = 0: an unpreconditioned history
    std::vector<ChannelSpec> k1; k1.push_back(Spec(recip,0.4,1.0,t.seedUp,8.0));
    EXPECT_STREQ(MakeMixer(std::move(k1), std::make_unique<PulayExtrapolation>(8,0,1), recip)->Tag(), "Pul+K");
}

// RE-SEAT (OpenWork §3, 2026-10-27): GDM moves D without passing through Mix, so before its mixed fallback step the loop
// re-seats the field mixer on the CURRENT density.  After ReseatField the mixer must be indistinguishable from a FRESH one
// seeded there: its field IS the current one, and its next step uses none of the history it had (whose residuals were
// measured about densities the run has left).  Without it the fallback's Fock came from the LAST mix -- +2.6 mHa on NaF.
TEST(JointPulay, ReseatFieldMakesAFreshMixerAtTheCurrentDensity)
{
    const ReciprocalLattice recip=Recip(10.0);
    const Trajectory t;
    const ΔG_Map current=t.up[2], next=t.dn[0];   // any two fields: where GDM left D, and the fallback's fresh output

    auto used=MakePulay(recip, t.seedUp, 8.0, /*relax*/0.4);
    Step(*used, t.up[0]);
    Step(*used, t.up[1]);                          // two steps: a history Pulay WOULD extrapolate through
    used->ReseatFields({GField{current,rvec_t{}}});
    EXPECT_LT(MaxDiff(used->Field(0).tilde, current), 1e-15) << "the running field is the current density";
    auto fresh=MakePulay(recip, current, 8.0, /*relax*/0.4);
    Step(*used, next);
    Step(*fresh, next);
    EXPECT_LT(MaxDiff(used->Field(0).tilde, fresh->Field(0).tilde), 1e-15) << "the next step ignores the dropped history";

    auto k=MakeKerker(recip, t.seedUp, 8.0);
    Step(*k, t.up[0]);
    k->ReseatFields({GField{current,rvec_t{}}});
    auto kFresh=MakeKerker(recip, current, 8.0);
    Step(*k, next);
    Step(*kFresh, next);
    EXPECT_LT(MaxDiff(k->Field(0).tilde, kFresh->Field(0).tilde), 1e-15);
}

// R1.3 (doc/SCFRobustnessPlan.md): Pulay's priming steps giving way to its history is a HAND-OFF, decided inside the mixer and
// REPORTED to the iterator (which owns the console line): exactly once, on the first history step, and taking it clears it.  A
// mixer that starts its history at once (pulayStart 0, the exact resume) reports nothing -- the iterator said so itself.
TEST(JointPulay, PrimingToHistoryIsReportedOnceAsAHandOff)
{
    const ReciprocalLattice recip=Recip(10.0);
    const Trajectory t;
    auto p=MakePulay(recip, t.seedUp, 8.0, /*relax*/0.4, /*start*/2);
    Step(*p, t.up[0]);
    EXPECT_FALSE(p->TakeHandOff()) << "priming step 1";
    Step(*p, t.up[1]);
    EXPECT_FALSE(p->TakeHandOff()) << "priming step 2";
    Step(*p, t.up[2]);
    const auto h=p->TakeHandOff();
    ASSERT_TRUE(h) << "the first history step hands off";
    EXPECT_EQ(h->from, "Kerker priming");
    EXPECT_NE(h->to.find("Pulay history"), std::string::npos);
    EXPECT_FALSE(p->TakeHandOff()) << "taking it clears it";
    Step(*p, t.dn[0]);
    EXPECT_FALSE(p->TakeHandOff()) << "once per regime change, not per step";

    auto now=MakePulay(recip, t.seedUp, 8.0, /*relax*/0.4, /*start*/0);
    for (const auto& f : t.up) { Step(*now, f); EXPECT_FALSE(now->TakeHandOff()); }
}

// R7b (2026-12-14): a raw raster handed to a channel whose G-space has no raster filter is a WIRING defect and throws; it used to switch
// the shadow off silently.  The hand-field G-space has no filter, so the first raw answer is refused.
TEST(JointPulay, ARawRasterWithoutAFilterIsAWiringDefect)
{
    const ReciprocalLattice recip=Recip(10.0);
    const Trajectory t;
    auto m=MakeKerker(recip, t.seedUp, 8.0);
    EXPECT_THROW(m->MixFields({GField{t.up[0], rvec_t{1.0, 2.0, 3.0}}}), std::logic_error);
    EXPECT_NO_THROW(m->MixFields({GField{t.up[0], rvec_t{}}})) << "no raster: the plain ρ̃ step";
}
