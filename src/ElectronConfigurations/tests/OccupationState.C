// File: ElectronConfigurations/tests/OccupationState.C  The occupation seam's persistent memory (R2.21).
//
// What these pin is the SPLIT itself, not the fill arithmetic (that is exercised end-to-end by the SCF
// suite).  Three properties, each one a defect the split repairs:
//
//  1. ONE LEDGER, MANY SCALARS.  A mixed real/complex mesh runs one entropy aggregate, one fill clock and
//     one arming flag across blocks of BOTH scalars.  Before the split the ledger lived inside a
//     run-typed policy, so a <double> block in a <dcmplx> run could only reach it through a forwarding
//     view -- and forwarding is the kind of thing that is correct until someone adds a field.
//  2. REFERENCES ARE TYPED PER BLOCK.  A real block's MOM reference is a mat_t<double>, a complex block's
//     a mat_t<dcmplx>, and both live in the same map.  This is the one that unblocked MOM on a mixed
//     mesh: a run-typed reference home had nowhere to put the real block's matrix, so its capture threw.
//  3. A SCALAR MIX-UP IS LOUD.  Reading a block's reference at the wrong scalar THROWS rather than
//     reading as "no reference yet" -- which would silently restart the delayed-IMOM capture clock.
#include "gtest/gtest.h"
#include <complex>
#include <vector>
import qchem.ElectronConfiguration.OccupationPolicy;
import qchem.Symmetry.Factory;   // YFactory (a concrete Irrep to key blocks by)
import qchem.Symmetry.Irrep;
import qchem.Types;

using namespace qchem;

namespace {

//! A minimal OrbitalView: \a nocc majority-filled orbitals of length \a n, each a distinct unit vector,
//! so an adopted reference is an identity-like column set whose overlaps are exactly known.
template <class T> class FakeOrbitals : public OrbitalView<T>
{
public:
    FakeOrbitals(size_t n, size_t nocc) : itsN(n), itsNocc(nocc) {}
    size_t   NumOrbitals()        const override {return itsN;}
    double   Occupation (size_t i) const override {return i<itsNocc ? 1.0 : 0.0;}
    double   Degeneracy (size_t)   const override {return 1.0;}
    vec_t<T> CoeffPrime (size_t i) const override
    { vec_t<T> c(itsN, T(0.0)); c[i]=T(1.0); return c; }
private:
    size_t itsN, itsNocc;
};

Irrep S(Spin ms) {return Irrep(ms, Symmetry::YFactory(0));}
Irrep P(Spin ms) {return Irrep(ms, Symmetry::YFactory(1));}

} // anon

// (0) A HELD fill (the direct minimiser's) re-applies the occupations the last fill left, and -TS is a function of the occupations alone: so
// it keeps that fill's -TS.  It was reset to zero: a smeared, half-filled level read kT ln 4 too high from the first GDM step, and converged.
TEST(OccupationState, AHeldFillKeepsTheEntropyOfTheFillItHolds)
{
    OccupationState st;
    auto run=MakeOccupationPolicy<double>({}, st);
    run->BeginFill();
    run->AccumulateEntropy(-0.25);
    HeldOccupationPolicy<double> held(*run);
    for (int trial=0;trial<3;trial++)
    {
        held.BeginFill();
        held.AccumulateEntropy(0.0);   // the held blocks fill by integer count: each reports no entropy of its own
        EXPECT_DOUBLE_EQ(run->EntropyTerm(), -0.25) << "trial " << trial;
    }
    run->BeginFill();
    EXPECT_DOUBLE_EQ(run->EntropyTerm(), 0.0) << "the next real fill starts a new ledger";
}

// (1) The ledger is scalar-INDEPENDENT: entropy, fill clock and arming are shared by every policy over
// one state, whatever scalar each one serves.  This is what makes a mixed mesh's bookkeeping
// indistinguishable from its all-complex twin's.
TEST(OccupationState, OneLedgerIsSharedAcrossScalars)
{
    OccupationState st;
    auto cplxp=MakeOccupationPolicy<dcmplx>({}, st);   // the run's own scalar
    auto realp=MakeOccupationPolicy<double>({}, st);   // a real TRIM block's policy, SAME state
    OccupationPolicy<dcmplx>& cplx=*cplxp;
    OccupationPolicy<double>& real_=*realp;

    cplx.BeginFill();
    cplx.AccumulateEntropy(-0.25);
    real_.AccumulateEntropy(-0.75);          // the REAL block's -TS lands in the same aggregate
    EXPECT_DOUBLE_EQ(cplx.EntropyTerm(), -1.0);
    EXPECT_DOUBLE_EQ(real_.EntropyTerm(), -1.0) << "both policies must read ONE run's -TS";

    real_.BeginFill();                        // either side may open the next fill
    EXPECT_DOUBLE_EQ(cplx.EntropyTerm(), 0.0);

    real_.CountFill(S(Spin::Up));             // one clock per BLOCK, shared across policies
    cplx.CountFill(S(Spin::Up));
    EXPECT_EQ(st.FillCount(S(Spin::Up)), 2);
    EXPECT_EQ(st.FillCount(P(Spin::Up)), 0)   << "an untouched block's clock stays at zero";

    EXPECT_FALSE(cplx.CrossIrrepMOMArmed());
    st.ArmCrossIrrepMOM();
    EXPECT_TRUE(real_.CrossIrrepMOMArmed()) << "arming is a property of the RUN, not of one scalar";
}

// (2) THE POINT OF R2.21: blocks of different scalars hold references in one ledger, each under its own
// type.  This is the mixed-mesh MOM case -- a real TRIM block beside complex general-k blocks.
TEST(OccupationState, ReferencesAreTypedPerBlockAndCoexist)
{
    OccupationState st;
    const Irrep gamma=S(Spin::Up), kpt=P(Spin::Up);

    st.AdoptReference(gamma, FakeOrbitals<double>(4,2));   // the real TRIM block
    st.AdoptReference(kpt,   FakeOrbitals<dcmplx>(4,3));   // a complex general-k block

    EXPECT_TRUE(st.HasReference(gamma));
    EXPECT_TRUE(st.HasReference(kpt));
    ASSERT_NE(st.Reference<double>(gamma), nullptr);
    ASSERT_NE(st.Reference<dcmplx>(kpt),   nullptr);
    EXPECT_EQ(st.Reference<double>(gamma)->columns(), 2u);  // the majority-filled columns, that scalar
    EXPECT_EQ(st.Reference<dcmplx>(kpt)->columns(),   3u);

    // Scores read each block at its own scalar: an identity-like reference scores its own occupied
    // orbitals 1 and the virtuals 0 -- the property the MOM ranking is built on.
    rvec_t s=st.Scores(gamma, FakeOrbitals<double>(4,2));
    ASSERT_EQ(s.size(), 4u);
    EXPECT_NEAR(s[0], 1.0, 1e-14);
    EXPECT_NEAR(s[1], 1.0, 1e-14);
    EXPECT_NEAR(s[2], 0.0, 1e-14);

    st.ReleaseReferences();                                 // the 0h guard drops BOTH and restarts the clocks
    EXPECT_FALSE(st.HasReference(gamma));
    EXPECT_FALSE(st.HasReference(kpt));
    EXPECT_EQ(st.FillCount(gamma), 0);
}

// (3) A wrong-scalar read is a DEFECT, not a miss.  Returning null would read as "no reference yet" and
// silently restart the delayed-IMOM capture clock -- a wrong answer that looks like a fresh run.
TEST(OccupationState, WrongScalarReferenceThrows)
{
    OccupationState st;
    const Irrep q=S(Spin::Up);
    st.AdoptReference(q, FakeOrbitals<double>(3,1));
    EXPECT_NE(st.Reference<double>(q), nullptr);
    EXPECT_THROW((void)st.Reference<dcmplx>(q), std::logic_error);
    EXPECT_EQ(st.Reference<double>(S(Spin::Down)), nullptr) << "an untouched block is a plain miss, not a throw";
}

// A capture with nothing majority-filled holds NO reference (rather than an empty matrix that reads as
// "referenced"): under Fermi smearing every orbital carries a sliver of occupation, so the majority test
// is what keeps the MOM overlap meaningful.
TEST(OccupationState, NothingMajorityFilledHoldsNoReference)
{
    OccupationState st;
    const Irrep q=S(Spin::Up);
    st.AdoptReference(q, FakeOrbitals<double>(4,0));
    EXPECT_FALSE(st.HasReference(q));
    EXPECT_TRUE(st.Scores(q, FakeOrbitals<double>(4,0)).size()==0u);
}

// The delayed-IMOM capture is the RANKING's decision over the STATE's clock, reached through the single
// end-of-fill hook: no capture before the configured start iteration, exactly one after -- and none at all
// under the Bare ranking, which is a null OBJECT rather than a "MOM off" flag.
TEST(OccupationState, DelayedCaptureIsThePolicyDecisionOverTheSharedClock)
{
    const Irrep q=S(Spin::Up);
    FakeOrbitals<double> orbs(4,2);

    OccupationState st;                                            // ranking = Bare (the null object)
    auto bare=MakeOccupationPolicy<double>({.useMOM=false, .momStartIter=2}, st);
    bare->OnBlockFilled(q,orbs); bare->OnBlockFilled(q,orbs); bare->OnBlockFilled(q,orbs);
    EXPECT_FALSE(st.HasReference(q)) << "a Bare ranking never captures, however many fills pass";

    OccupationState st2;                                           // ranking = MOM(startIter=2)
    auto mom=MakeOccupationPolicy<double>({.useMOM=true, .momStartIter=2}, st2);
    mom->OnBlockFilled(q,orbs);
    EXPECT_FALSE(st2.HasReference(q)) << "before the settling delay: no reference yet";
    mom->OnBlockFilled(q,orbs);
    EXPECT_TRUE(st2.HasReference(q))  << "at the start iteration: captured once";
}
