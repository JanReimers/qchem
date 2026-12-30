// File: Calculation/tests/AtomSetup.C  The radial atom's RUN SETUP (V-FACADE-PARITY P1, user ruling R3): the decisions made once -- the
// atom's view of the options, the accelerator by name (an unknown one refused, the `directmin` alias kept), the seed and its key.
#include <gtest/gtest.h>
#include <stdexcept>
#include <nlohmann/json.hpp>
import qchem.AtomCalculation;
import qchem.Structure;
import qchem.Types;
import qchem.Hamiltonian.Factory;
import qchem.Policy;
import qchem.Reporting;
import qchem.ChargeDensity.Seed;   // SeedStrategy

using namespace qchem;
using AType=SCFAccelerators::Type;

TEST(AtomSetup, TheStructureGivesZAndTheElectronCount)
{
    const auto s=AtomSetup::Resolve(Atom(26, 1.0));
    EXPECT_EQ(s->Z, 26);
    EXPECT_EQ(s->Ne, 25) << "Fe+";
    EXPECT_DOUBLE_EQ(s->structure->GetNetCharge(), 1.0);
    EXPECT_EQ(*s->opts.model, Model::HF) << "the atom's default model";
    EXPECT_EQ(s->opts.seed, ChargeDensity::SeedStrategy::CoreGuess) << "an atom seeds from the core guess unless told otherwise";
    EXPECT_EQ(s->accelerator, AType::DIIS);
    EXPECT_FALSE(s->Polarized());
    const auto q=AtomSetup::Resolve(26, 1);
    EXPECT_EQ(q->Ne, s->Ne) << "the (Z, charge) door builds the same atom";
}

TEST(AtomSetup, TheAcceleratorIsStatedWhereEveryKindStatesIt)
{
    RunOptions gdm; gdm.accelerator=AType::GDM;
    EXPECT_EQ(AtomSetup::Resolve(8, 0, gdm)->accelerator, AType::GDM) << "the options name it (its one home, every kind)";
    EXPECT_EQ(AtomSetup::Resolve(8, 0, RunOptions{})->accelerator, AType::DIIS) << "Auto is the atom's policy: DIIS";

    // `directmin` is the type GDM with its engage gate wide open.  GDM's gate is its OWN (lane B's review 2026-12-07): a stated
    // diis.engageBelowFD moves DIIS only, so the retired alias is now gdm.engageBelowFD 1e10.
    RunOptions dm; dm.accelerator=AType::GDM;
    AcceleratorOptions wide; wide.gdm.engageBelowFD=1e10;   // the typed block: the atom's json escape hatch is retired (OOD "Atom options")
    const auto s=AtomSetup::Resolve(8, 0, dm, wide);
    EXPECT_EQ(s->accelerator, AType::GDM);
    ASSERT_TRUE(s->accParams.gdm && s->accParams.diis);
    EXPECT_EQ(s->accParams.gdm->EngageBelowFD, 1e10) << "GDM steps from the first iteration";
    EXPECT_EQ(s->accParams.diis->EngageBelowFD, 8.0*8.0*0.08/32) << "DIIS keeps its Z-scaled gate: a stated GDM gate does not move it";
}

// THE DIIS ENGAGE GATE IS THE MOLECULE'S RULE (user ruling 2026-12-15, OOD G4 "Per-kind defaults"; measured at DIISEngageGate): a
// density-functional atom engages DIIS from iteration 0, an HF atom keeps the Z-scaled gate, and GDM keeps the Z-scaled gate on both.
TEST(AtomSetup, ADensityFunctionalAtomEngagesDIISFromTheStartAsAMoleculeDoes)
{
    const auto hf=AtomSetup::Resolve(10, 0, RunOptions{});
    const auto lda=AtomSetup::Resolve(10, 0, {.model=Model::LDA});
    ASSERT_TRUE(hf->accParams.diis && lda->accParams.diis && hf->accParams.gdm && lda->accParams.gdm);
    EXPECT_DOUBLE_EQ(hf->accParams.diis->EngageBelowFD, 10.0*10.0*0.08/32) << "an HF atom: the Z-scaled gate";
    EXPECT_EQ(lda->accParams.diis->EngageBelowFD, 100.0) << "a density Fock: DIIS from iteration 0";
    EXPECT_EQ(lda->accParams.gdm->EngageBelowFD, hf->accParams.gdm->EngageBelowFD) << "GDM's gate is its own: Z-scaled on every model";
}

TEST(AtomSetup, ThePseudoAtomKeysTheSeedLibraryAtItsValence)
{
    // A pseudo-atom is stated as every kind states its pseudopotentials: the `pp` set (OOD row "Atom options", 2026-12-03; was the atom
    // block's pseudopotential bool + valence), and its charge is the ion's REAL net charge.
    const auto s=AtomSetup::Resolve(14, 0, {.pp="gth-lda-valence"});
    EXPECT_EQ(s->Ne, 4) << "neutral Si q4 carries its 4 valence electrons";
    EXPECT_TRUE(s->PseudoAtom());
    EXPECT_EQ(s->PseudoValence(), 4);
    EXPECT_EQ(s->seedKey.functional, "LDA");
    EXPECT_EQ(s->seedKey.Q(14), 4) << "the pseudo-atom at its valence";
    EXPECT_EQ(s->structure->GetNumElectrons(), 4.0) << "the structure is the VALENCE ion (the molecule's rule): every term counts q - charge";
    EXPECT_EQ(AtomSetup::Resolve(14)->seedKey.Q(14), -1) << "all-electron: unkeyed";
    ASSERT_TRUE(s->pp);
    EXPECT_EQ(s->pp->Name(), "gth-lda-valence");
    EXPECT_FALSE(AtomSetup::Resolve(14)->pp) << "all-electron: no set";
    EXPECT_FALSE(AtomSetup::Resolve(14, 0, {.pp=""})->pp) << "an empty pp states all-electron, as for every kind";
    const auto mn=AtomSetup::Resolve(25, 2, {.pp="gth-lda-valence", .species={{"Mn",7}}});
    EXPECT_EQ(mn->pp->Valence("Mn"), 7) << "species states the q";
    EXPECT_EQ(mn->Ne, 5) << "Mn2+ q7: the charge is the ion's, so 7 - 2 electrons";
}

TEST(AtomSetup, APseudoAtomTheRadialAtomCannotRealizeIsRefusedByName)
{
    auto refused=[](const RunOptions& o, int Z, int charge, const std::string& phrase)
    {
        const auto r=AtomSetup::Admit(Atom(Z, double(charge)), o);
        ASSERT_FALSE(r) << phrase;
        EXPECT_EQ(r.Error().policy, phrase=="no electrons" ? "AtomStructure" : "AtomPseudopotential") << r.Error().reason;
        if (phrase!="no electrons") EXPECT_NE(r.Error().reason.find(phrase), std::string::npos) << r.Error().reason;
    };
    refused({.pp="gth-pbe-valence"}, 14, 0, "LDA set");                    // a GGA set: no GGA route on the radial atom, never substituted
    refused({.pp="no-such-set"}, 14, 0, "known:");
    refused({.species={{"Si",4}}}, 14, 0, "state the `pp` set too");      // species without a set
    refused({.pp="gth-lda-valence", .species={{"O",6}}}, 14, 0, "name only Si");
    refused({.pp="gth-lda-valence"}, 14, 4, "no electrons");              // Si4+ q4 carries none
}

// THE PSEUDO-ATOM'S MODEL (lane G 2026-12-12; OpenWork "A pseudo-atom has no HF route").  The radial pseudo-atom built LDA (Dirac + VWN5)
// or PADE whatever the model said, and the atom's default model is HF: a pseudo-atom stating only `pp` ran LDA under the name HF.  Now an
// unstated model is LDA (said in the KindDefaults row), HF has its own route (ITMain SG_Ne / SG_Mg / SG_N .._PP_HF_MatchesPySCF), and any
// other stated model is refused by name before anything is built.
TEST(AtomSetup, APseudoAtomDefaultsToTheModelItBuildsAndRefusesOneItCannot)
{
    using Hamiltonian::Model;
    report::Begin("PseudoAtomModel");
    const RunOptions filled=AtomOptions({.pp="gth-lda-valence"});
    const report::json doc=report::CurrentRunReport();
    report::End();
    EXPECT_EQ(*filled.model, Model::LDA) << "a pseudo-atom's default is the model its route builds";
    const auto rows=policy::Rows(doc, "KindDefaults");
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_EQ(rows[0]["detail"]["model"]["value"], "LDA") << "the default says what it is";
    EXPECT_EQ(*AtomOptions({}).model, kAtomDefaultModel) << "an all-electron atom keeps its HF reference default";
    for (Model ok : {Model::LDA, Model::PADE, Model::HF})   // HF: the radial HF + PP route (lane G 2026-12-12)
        EXPECT_TRUE(AtomSetup::Admit(Atom(14, 0.0), {.model=ok, .pp="gth-lda-valence"})) << Hamiltonian::Name(ok);
    for (Model no : {Model::Xalpha, Model::DHF})
    {
        const auto r=AtomSetup::Admit(Atom(14, 0.0), {.model=no, .pp="gth-lda-valence"});
        ASSERT_FALSE(r) << Hamiltonian::Name(no) << " under a pseudopotential: the route has no such model";
        EXPECT_EQ(r.Error().policy, "AtomPseudopotentialModel");
        EXPECT_NE(r.Error().reason.find(Hamiltonian::Name(no)), std::string::npos) << r.Error().reason;
        EXPECT_NE(r.Error().reason.find("To fix this, please state model LDA"), std::string::npos) << r.Error().reason;
    }
}

//! A B-SPLINE RADIAL BASIS HAS NO DFT FACE (policy AtomBasisDFT, lane B 2026-12-06): a density-functional atom on it is refused by name before
//! anything is built.  It threw std::bad_cast inside the first Hartree fit until then.  HF on the same basis is admitted.
// The B-splines are HF-only by design (user, 2026-12-06): a density run on a basis without the DFT integrals face is refused by the
// capability, before anything is built, and HF on it is admitted.
TEST(AtomSetup, ABasisWithoutDFTIntegralsOnADensityFunctionalAtomIsRefusedByName)
{
    for (AtomType t : {AtomType::BSpline6, AtomType::BSpliner6})
    {
        ASSERT_FALSE(BasisSet::Radial::ProvidesDFTIntegrals(t)) << int(t);
        const auto r=AtomSetup::Admit(Atom(10), {.model=Model::LDA, .atom={.type=t, .basisPool=BasisSetAccuracy::High}});
        ASSERT_FALSE(r) << "LDA on a B-spline radial basis";
        EXPECT_EQ(r.Error().policy, "AtomBasisDFT") << r.Error().reason;
        EXPECT_NE(r.Error().reason.find("To fix this, please state"), std::string::npos) << r.Error().reason;
        EXPECT_TRUE(AtomSetup::Admit(Atom(10), {.model=Model::HF, .atom={.type=t, .basisPool=BasisSetAccuracy::High}})) << "HF on it runs";
    }
}

TEST(AtomSetup, ARadialOnlyMeshSpelledTheOldWayReadsAsWhatItIs)
{
    RunOptions o; o.quadratureMesh=kAtomMeshDefault; o.quadratureMesh->angular=qcMesh::AngularKind::Lebedev; o.quadratureMesh->angularDegree=0;
    const auto s=AtomSetup::Resolve(8, 0, o);
    EXPECT_EQ(s->quadratureMesh.angular, qcMesh::AngularKind::None);
    EXPECT_EQ(s->opts.quadratureMesh->angular, qcMesh::AngularKind::None);
}

TEST(AtomSetup, OnlyOneAtomIsAdmitted)
{
    Molecule two;
    two.Insert(Site{1, rvec3_t(0,0,0)});
    two.Insert(Site{1, rvec3_t(0,0,1.4)});
    const auto r=AtomSetup::Admit(two);
    ASSERT_FALSE(r);
    EXPECT_EQ(r.Error().policy, "AtomStructure");
    EXPECT_THROW((void)AtomSetup::Resolve(two), std::invalid_argument) << "the code door throws it";
}

// The radial atom's Coulomb fit is its own exponent pool's (the fit-rung ladder), so a Gaussian fit FILE is refused by name, never ignored.
TEST(AtomSetup, ACoulombFitFileIsRefused)
{
    {
        RunOptions g; g.model=Model::LDA; g.generatedFit.lMax=4;
        const auto r=AtomSetup::Admit(Atom(8,0), g);
        ASSERT_FALSE(r); EXPECT_NE(r.Error().reason.find("coulomb.generated"),std::string::npos) << r.Error().reason;
    }
    RunOptions o; o.model=Model::LDA; o.coulomb.auxBasis="A1_coul";
    const auto r=AtomSetup::Admit(Atom(8), o);
    ASSERT_FALSE(r);
    EXPECT_EQ(r.Error().policy, "ForeignOption");
}

// The per-iteration λmin column reads a molecule's orbital Hessian (MinimumCheckPlan M3b); the radial atom's is M7, so a stated column is
// refused by name, never silently dropped.
TEST(AtomSetup, TheLambdaMinColumnIsRefused)
{
    RunOptions o; o.lambdaMinColumn=true;
    const auto r=AtomSetup::Admit(Atom(8), o);
    ASSERT_FALSE(r);
    EXPECT_EQ(r.Error().policy, "ForeignOption");
}

// POLICY DiracSeed (CleanCode D-DHF-SAD-ASSERT): DHF's exact exchange needs the density MATRIX, and a matrix-free seed is bootstrapped through a
// NON-relativistic LDA sibling a Dirac basis does not have.  A stated SAD / IonicSAD under DHF is REFUSED at setup, naming the seed to state
// (it was an assert in the SCFIterator, dead in Release).  The matrix-backed seeds run, and DE1 reads no density, so its seed is not judged.
TEST(AtomSetup, ADiracRunSeededFromASuperpositionIsRefusedNamingTheSeedToState)
{
    using ChargeDensity::SeedStrategy;
    for (SeedStrategy matrixFree : {SeedStrategy::SAD, SeedStrategy::IonicSAD})
    {
        RunOptions o; o.model=Model::DHF; o.seed=matrixFree;
        const auto r=AtomSetup::Admit(Atom(10), o);
        ASSERT_FALSE(r) << "DHF from a matrix-free seed";
        EXPECT_EQ(r.Error().policy, "DiracSeed");
        EXPECT_NE(r.Error().reason.find("CoreGuess"), std::string::npos) << "the refusal names the seed to state: " << r.Error().reason;
        EXPECT_THROW((void)AtomSetup::Resolve(Atom(10), o), std::invalid_argument) << "the code door throws it";
    }
    for (SeedStrategy matrixBacked : {SeedStrategy::Default, SeedStrategy::CoreGuess, SeedStrategy::Uniform})
    {
        RunOptions o; o.model=Model::DHF; o.seed=matrixBacked;
        EXPECT_TRUE(AtomSetup::Admit(Atom(10), o)) << "a matrix-backed seed under DHF runs";
    }
    RunOptions one; one.model=Model::DE1; one.seed=SeedStrategy::SAD;
    EXPECT_TRUE(AtomSetup::Admit(Atom(10), one)) << "DE1 reads no density: its seed is not judged";
    RunOptions hf; hf.model=Model::HF; hf.seed=SeedStrategy::SAD;
    EXPECT_TRUE(AtomSetup::Admit(Atom(10), hf)) << "non-relativistic HF bootstraps a SAD seed through its LDA sibling";
}

//! ltrim drops 3 x ltrim exponents from EVERY l's list ((3-l) x ltrim smallest, l x ltrim largest).  A list it uses up leaves the occupied l
//! with no function: refused by the setup (it was an assert alone, dead in Release).
TEST(AtomSetup, AnLtrimThatUsesUpTheExponentListIsRefused)
{
    RunOptions o; o.atom.exponents={0.1, 0.4, 1.6, 6.4}; o.atom.ltrim=1;
    EXPECT_NO_THROW(AtomSetup::Resolve(3, 0, o)) << "one exponent is left";
    o.atom.exponents.pop_back();
    EXPECT_THROW(AtomSetup::Resolve(3, 0, o), policy::Refused);
}
