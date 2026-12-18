// File StageMixer.C  SCFParams::Mixing -- what Auto and the explicit modes RESOLVE to (OpenWork §3 "Kerker/Pulay as the DEFAULT
// mixer"), and what policy StageMixer refuses.  Pure parameter logic: no SCF is run.  The resolve is the POLICY layer's (qchem.SCFRecipe
// ResolveStageMixer; OOD-SOLID G5, 2026-12-16: it moved out of the iterator, which now demands a resolved mixer); every facade resolves a
// stage's mixer through it and prints the result, so these are the rules both see.  (Until G5 these lived in UTSCFIterator as MixingMode.)
#include "gtest/gtest.h"
#include <stdexcept>
#include <string>
import qchem.SCFRecipe;
import qchem.SCFParams;
import qchem.SCFAccelerator.Factory;
import qchem.Policy;
import qchem.SetupDecisions;   // SolidAcceleratorDefaults: a full set of accelerator params to build each type with
using namespace qchem;
using M = SCFParams::Mixing;
using T = SCFAccelerators::Type;

namespace {
//! The mixer's arithmetic at the policy's own recipe (the facades pass AutoMixingRecipe() by name).
SCFParams ResolveMixing(const SCFParams& p, bool gSpace, bool fockExtrapolates=false)
{
    return qchem::ResolveMixing(p, gSpace, fockExtrapolates, AutoMixingRecipe());
}
} // namespace

TEST(MixingMode, AutoIsKerkerPulayWithItsOwnRecipeOnAPeriodicRun)
{
    SCFParams p;                     // every default: Auto, StartingRelaxRo 1.0 (linear's step), no G-space knob
    const SCFParams r=ResolveMixing(p, /*gSpace*/true);
    EXPECT_EQ(r.Mixer, M::Pulay);
    EXPECT_EQ(r.StartingRelaxRo, theAutoMixing.relax);   // NOT the 1.0 linear default
    EXPECT_EQ(r.KerkerG0,        theAutoMixing.G0);
    EXPECT_EQ(r.PulayDepth,      theAutoMixing.depth);
    EXPECT_EQ(r.PulayStart,      theAutoMixing.start);
    // A linear relax set by the caller is LINEAR's step: Auto does not carry it into the G-space recipe.
    p.StartingRelaxRo=0.3;
    EXPECT_EQ(ResolveMixing(p, true).StartingRelaxRo, theAutoMixing.relax);
}

TEST(MixingMode, AutoIsLinearWithoutGSpace)
{
    SCFParams p; p.StartingRelaxRo=0.3;
    const SCFParams r=ResolveMixing(p, /*gSpace*/false);
    EXPECT_EQ(r.Mixer, M::Linear);
    EXPECT_EQ(r.StartingRelaxRo, 0.3);
    // Today's molecular behaviour: a stray G-space knob is ignored, not an error.
    p.KerkerG0=1.0; p.PulayDepth=8;
    EXPECT_EQ(ResolveMixing(p, false).Mixer, M::Linear);
}

TEST(MixingMode, AutoKeepsAHandSetRecipe)
{
    SCFParams k; k.KerkerG0=0.7; k.StartingRelaxRo=0.3;
    const SCFParams rk=ResolveMixing(k, true);
    EXPECT_EQ(rk.Mixer, M::Kerker);
    EXPECT_EQ(rk.KerkerG0, 0.7);
    EXPECT_EQ(rk.StartingRelaxRo, 0.3);
    EXPECT_EQ(rk.PulayDepth, 0);

    SCFParams h; h.PulayDepth=4; h.PulayStart=2; h.StartingRelaxRo=0.2;   // a history with no preconditioner
    const SCFParams rh=ResolveMixing(h, true);
    EXPECT_EQ(rh.Mixer, M::Pulay);
    EXPECT_EQ(rh.KerkerG0, 0.0);
    EXPECT_EQ(rh.PulayDepth, 4);
    EXPECT_EQ(rh.PulayStart, 2);
    EXPECT_EQ(rh.StartingRelaxRo, 0.2);
}

TEST(MixingMode, AutoWithTheCuspDeficitIsTheRecipe)
{
    SCFParams p; p.XCCuspDeficit=true;   // N4 is wired on both G-space arms (pin 28), so the cusp deficit does not change the mixer
    const SCFParams r=ResolveMixing(p, true);
    EXPECT_EQ(r.Mixer, M::Pulay);
    EXPECT_EQ(r.KerkerG0, theAutoMixing.G0);
    EXPECT_EQ(r.PulayDepth, theAutoMixing.depth);
    EXPECT_TRUE(r.XCCuspDeficit);
}

TEST(MixingMode, ExplicitLinearIgnoresTheGSpaceKnobs)
{
    SCFParams p; p.Mixer=M::Linear; p.KerkerG0=1.0; p.PulayDepth=8; p.StartingRelaxRo=0.3;
    const SCFParams r=ResolveMixing(p, true);
    EXPECT_EQ(r.Mixer, M::Linear);
    EXPECT_EQ(r.StartingRelaxRo, 0.3);
}

TEST(MixingMode, ExplicitGSpaceModesNeedTheirKnobAndAPeriodicRun)
{
    SCFParams k; k.Mixer=M::Kerker;
    EXPECT_THROW(ResolveMixing(k, true), std::invalid_argument);      // KerkerG0 = 0
    k.KerkerG0=1.0; k.PulayDepth=8;
    EXPECT_EQ(ResolveMixing(k, true).PulayDepth, 0);                   // Kerker = no history
    EXPECT_THROW(ResolveMixing(k, false), std::invalid_argument);     // a molecule cannot

    SCFParams h; h.Mixer=M::Pulay;
    EXPECT_THROW(ResolveMixing(h, true), std::invalid_argument);      // PulayDepth = 0
    h.PulayDepth=8;
    EXPECT_EQ(ResolveMixing(h, true).Mixer, M::Pulay);
}

TEST(MixingMode, ResolvingIsIdempotent)
{
    for (bool g : {true, false})
    {
        const SCFParams once=ResolveMixing(SCFParams{}, g), twice=ResolveMixing(once, g);
        EXPECT_NE(once.Mixer, M::Auto);
        EXPECT_EQ(twice.Mixer, once.Mixer);
        EXPECT_EQ(twice.StartingRelaxRo, once.StartingRelaxRo);
        EXPECT_EQ(twice.KerkerG0, once.KerkerG0);
        EXPECT_EQ(twice.PulayDepth, once.PulayDepth);
        EXPECT_EQ(twice.PulayStart, once.PulayStart);
    }
}

TEST(MixingMode, AutoBesideAFockHistoryIsLinear)
{
    SCFParams p; p.StartingRelaxRo=0.3;   // the measured fight: Pulay on rho beside DIIS on F
    const SCFParams r=ResolveMixing(p, /*gSpace*/true, /*fockExtrapolates*/true);
    EXPECT_EQ(r.Mixer, M::Linear);
    EXPECT_EQ(r.StartingRelaxRo, 0.3);
    // Plain Kerker is a PRECONDITIONER, not a history: the caller's, kept beside DIIS.
    SCFParams k; k.KerkerG0=1.0;
    EXPECT_EQ(ResolveMixing(k, true, true).Mixer, M::Kerker);
}

// R1.1 (doc/SCFRobustnessPlan.md P1): at most ONE extrapolator is live.  A density history beside a Fock history THROWS, whether
// it was asked for by name or by a hand-set PulayDepth under Auto -- both used to slip through (A1: MnO free, max|ΔD| never below
// 1e-2; A2: Si k222 stalls, Si Γ diverges).  Without a Fock history the same recipes resolve.
TEST(MixingMode, R1_1_ADensityHistoryBesideAFockHistoryThrows)
{
    SCFParams h; h.Mixer=M::Pulay; h.PulayDepth=8;
    EXPECT_THROW(ResolveMixing(h, true, /*fockExtrapolates*/true), std::invalid_argument);
    EXPECT_EQ(ResolveMixing(h, true, false).Mixer, M::Pulay);
    SCFParams a; a.PulayDepth=8; a.KerkerG0=1.0;   // Auto, a hand-set Kerker-preconditioned history
    EXPECT_THROW(ResolveMixing(a, true, true), std::invalid_argument);
    EXPECT_EQ(ResolveMixing(a, true, false).Mixer, M::Pulay);
    SCFParams d; d.Mixer=M::Pulay; d.PulayDepth=8;   // Pulay on D (G0 = 0) on a molecule: still a history
    EXPECT_THROW(ResolveMixing(d, false, true), std::invalid_argument);
}

// THE TYPE'S FACT AGAINST THE BUILT INSTANCE (the design note's condition for moving the resolve up): the policy resolves a stage's mixer
// from the accelerator TYPE it chose, before anything is built, so ExtrapolatesFock(type) must be what every built accelerator of that type
// answers -- or the policy would pair a density history with a Fock history the iterator then holds (R1.1).  The Ladder in both starts.
TEST(StageMixer, ExtrapolatesFockIsTheBuiltAcceleratorsTypeByType)
{
    for (T t : {T::DIIS, T::GDM, T::Ladder, T::Null})
        for (bool startOnGDM : {false, true})
        {
            SCFAccelerators::AcceleratorParams ap=SolidAcceleratorDefaults(); ap.ladderStartOnGDM=startOnGDM;   // every type's params filled
            const std::unique_ptr<SCFAccelerators::SCFAccelerator> built(SCFAccelerators::Factory(t, ap));
            ASSERT_TRUE(built) << NameOf(t);
            EXPECT_EQ(ExtrapolatesFock(t), built->ExtrapolatesFock()) << NameOf(t) << (startOnGDM ? " (Ladder started on GDM)" : "");
        }
    EXPECT_THROW((void)ExtrapolatesFock(T::Auto), std::logic_error) << "Auto is not a type yet: the stage policy resolves it first";
}

// THE POLICY'S RESOLVE IS THE ARITHMETIC: where nothing is refused, ResolveStageMixer answers exactly ResolveMixing at the chosen type's
// Fock history, never Auto -- so moving the resolve out of the iterator moves no number.
TEST(StageMixer, AnUnrefusedStageResolvesAsTheArithmeticDoes)
{
    std::vector<SCFParams> ps(4);
    ps[1].StartingRelaxRo=0.3;
    ps[2].KerkerG0=0.7;
    ps[3].Mixer=M::Linear; ps[3].StartingRelaxRo=0.25;
    for (const SCFParams& p : ps)
        for (bool g : {true, false})
            for (T t : {T::DIIS, T::GDM, T::Ladder, T::Null})
            {
                if (!g && p.KerkerG0>0.0 && p.Mixer==M::Auto) continue;   // refused (DensityMixerGSpace): below
                const SCFParams r=ResolveStageMixer(p, g, t, AutoMixingRecipe(), "a test");
                const SCFParams a=ResolveMixing(p, g, ExtrapolatesFock(t));
                EXPECT_NE(r.Mixer, M::Auto);
                EXPECT_EQ(r.Mixer, a.Mixer) << NameOf(t);
                EXPECT_EQ(r.StartingRelaxRo, a.StartingRelaxRo);
                EXPECT_EQ(r.KerkerG0, a.KerkerG0);
                EXPECT_EQ(r.PulayDepth, a.PulayDepth);
                EXPECT_EQ(r.PulayStart, a.PulayStart);
            }
}

// WHAT THE POLICY REFUSES, by name (a policy::Refused, so a setup's Admit door turns it into a value): every case the arithmetic would throw
// on, plus the G-space knobs Auto would silently drop on a run with no G space.
TEST(StageMixer, WhatCannotRunIsRefusedByName)
{
    auto refusedBy=[](const SCFParams& p, bool g, T t) -> std::string
    {
        try { (void)ResolveStageMixer(p, g, t, AutoMixingRecipe(), "a test"); }
        catch (const policy::Refused& e) { return e.Name(); }
        return "admitted";
    };
    SCFParams kerker; kerker.Mixer=M::Kerker;
    EXPECT_EQ(refusedBy(kerker, true, T::Null), "DensityMixer") << "Kerker with no G0";
    kerker.KerkerG0=1.0;
    EXPECT_EQ(refusedBy(kerker, true, T::DIIS), "admitted") << "plain Kerker is a preconditioner, not a history: beside DIIS it runs";
    EXPECT_EQ(refusedBy(kerker, false, T::DIIS), "DensityMixerGSpace");
    SCFParams pulay; pulay.Mixer=M::Pulay;
    EXPECT_EQ(refusedBy(pulay, true, T::Null), "DensityMixer") << "Pulay with no depth";
    pulay.PulayDepth=8;
    EXPECT_EQ(refusedBy(pulay, true, T::Null), "admitted");
    EXPECT_EQ(refusedBy(pulay, false, T::GDM), "admitted") << "Pulay on D runs on a molecule beside GDM";
    EXPECT_EQ(refusedBy(pulay, true, T::DIIS), "DensityMixer") << "R1.1";
    EXPECT_EQ(refusedBy(pulay, true, T::Ladder), "DensityMixer") << "R1.1: a Ladder keeps a DIIS rung";
    SCFParams handSet; handSet.PulayDepth=8;   // Auto with a hand-set history
    EXPECT_EQ(refusedBy(handSet, true, T::Null), "admitted");
    EXPECT_EQ(refusedBy(handSet, true, T::DIIS), "DensityMixer") << "R1.1 under Auto";
    EXPECT_EQ(refusedBy(handSet, false, T::DIIS), "DensityMixerGSpace") << "Auto would drop it for linear mixing";
}
