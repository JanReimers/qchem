// File: Calculation/tests/MoleculeSetup.C  The molecular RUN SETUP (doc/CalcNetworkReview.md §7, step 7): the decisions made
// once -- spin promotion, the valence electron count from the pseudopotential set, the parity and accelerator refusals.
#include <gtest/gtest.h>
#include <stdexcept>
#include <string>
#include <vector>
#include <functional>
#include <filesystem>
#include <fstream>
#include <nlohmann/json.hpp>
import qchem.MoleculeCalculation;
import qchem.Structure;
import qchem.Types;
import qchem.ChargeDensity.Seed;   // SeedStrategy, SeedLibrary (via AtomicDensity)
import qchem.SeedPolicy;           // SeedLibraryCovers: the Auto rule's coverage
import qchem.Vector3D;             // norm(rvec3_t)
import qchem.MeshFactory; // MakeMesh: what a point's maker must build (V-MESH-FACTORY)
import qchem.Reporting;             // report::Run / GlobalReport: the MeshSymmetry rows
import qchem.IntegralEnginePolicy;
import qchem.Policy;                            // policy::Rows: a run's policy rows, wherever they fired
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94Import;   // ImportGaussian94: a downloaded set with ECPs for other elements
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;

namespace
{
Molecule OneAtom(int Z)
{
    Molecule m;
    m.Insert(Site{Z, rvec3_t(0,0,0)});
    return m;
}
} // namespace

TEST(MoleculeSetup, AMultiplicityAboveOneIsPromotedToPolarizedAndItsParityIsChecked)
{
    const auto s=MoleculeSetup::Resolve(OneAtom(7), {.multiplicity=4, .model=Model::HF, .molecule={.basis="dzvp"}});
    EXPECT_EQ(s->opts.spin, SpinGroup::Polarized);
    EXPECT_EQ(s->Ne, 7);
    EXPECT_FALSE(s->pp) << "no pp named: all-electron";
    const auto refused=MoleculeSetup::Admit(OneAtom(7), {.multiplicity=3, .model=Model::HF, .molecule={.basis="dzvp"}});
    ASSERT_FALSE(refused) << "a triplet of 7 electrons";
    EXPECT_EQ(refused.Error().policy, "SpinMultiplicity");
    EXPECT_THROW((void)MoleculeSetup::Resolve(OneAtom(7), {.multiplicity=3, .model=Model::HF, .molecule={.basis="dzvp"}}), std::invalid_argument) << "the code door throws it";
}

TEST(MoleculeSetup, APseudopotentialSetGivesTheValenceCountAndTheValenceStructure)
{
    const Molecule na=OneAtom(11);
    const auto s=MoleculeSetup::Resolve(na, {.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="valence_lowq_sr"}});
    ASSERT_TRUE(s->pp);
    EXPECT_EQ(s->Ne, s->pp->Valence("Na"));
    const auto point=s->MakePoint().structure;
    EXPECT_EQ(int(point->GetNumElectrons()), s->Ne);
    EXPECT_EQ(int(s->structure->GetNumElectrons()), 11) << "the reference keeps the TRUE charges; only a point is valence-charged";
}

// A CHARGED molecule keeps its charge under a pseudopotential (lane G, 2026-11-21): the point structure REPLACED each site's stated
// net charge with Z - Zion, so OH- with GTH ran NEUTRAL, 7 valence electrons instead of 8 -- a silent wrong answer.  A point now ADDS
// the core charge Z - Zion to the stated one: the valence count is sum(Zion) minus the stated charge, O q6 + H q1 + 1 = 8.
TEST(MoleculeSetup, AChargedMoleculeKeepsItsChargeUnderAPseudopotential)
{
    Molecule oh;
    oh.Insert(Site{8, rvec3_t(0,0,0), -1.0});        // OH-: the anion's extra electron on the O site
    oh.Insert(Site{1, rvec3_t(0,0,1.8330)});
    const auto s=MoleculeSetup::Resolve(oh, {.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="dzvp_molopt_gth"}});
    ASSERT_TRUE(s->pp);
    const int valence=s->pp->Valence("O")+s->pp->Valence("H");
    EXPECT_EQ(s->Ne, valence+1) << "OH- carries one electron past its valence count";
    const auto point=s->MakePoint().structure;
    EXPECT_EQ(int(point->GetNumElectrons()), s->Ne);
    EXPECT_DOUBLE_EQ(point->GetNetCharge()-s->structure->GetNetCharge(), double(9-valence))
        << "a point adds the core charges Z - Zion to the stated ones";
    EXPECT_EQ(int(s->structure->GetNumElectrons()), 10) << "the reference keeps the TRUE charges: 9 + 1";
}

// A pseudopotential run seeds its OWN pseudo-atoms (OpenWork §3 "A pseudopotential run seeds from the VALENCE library for its q, on every
// structure", lane B 2026-11-12): the setup keys the seed library by each element's PP q, so a PP molecule reads the VALENCE densities at
// that q, as a solid does, and an all-electron one stays unkeyed (the all-electron library).  The tell: Si has no ALL-ELECTRON LDA entry,
// so a Si PP molecule used to take the core guess with a WARN; its q4 VALENCE entry exists, so it now takes SAD.
TEST(MoleculeSetup, APseudopotentialRunSeedsFromTheValenceLibraryAtItsQ)
{
    const Molecule si=OneAtom(14);
    const auto pp=MoleculeSetup::Resolve(si, {.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="sipp"}});
    EXPECT_EQ(pp->seedKey.Q(14), pp->pp->Valence("Si")) << "the seed key carries the run's own q";
    EXPECT_EQ(ChargeDensity::SeedLibrary(pp->seedKey, 14), "atomic_valence_densities.json");
    EXPECT_EQ(pp->opts.seed, ChargeDensity::SeedStrategy::SAD) << "the valence library holds Si q4, so the Auto rule seeds from SAD";

    const auto ae=MoleculeSetup::Resolve(OneAtom(8), {.model=Model::LDA, .molecule={.basis="dzvp"}});
    EXPECT_EQ(ae->seedKey.Q(8), -1) << "an all-electron run is unkeyed";
    EXPECT_EQ(ChargeDensity::SeedLibrary(ae->seedKey, 8), "atomic_densities.json");
}

// An ALL-ELECTRON molecule past neon seeds from SAD (OpenWork §3 "The default SAD seed stops at Ne", lane B 2026-11-13): the all-electron
// library held Z 1-10 only, so TeF6 on dzvp took the core guess with a WARN (before 3afed2228 it died on an uncaught throw).  It now holds
// every element NIST tabulates, so the Auto rule's coverage holds through uranium and the Te atom's setup picks SAD.
TEST(MoleculeSetup, AnAllElectronMoleculePastNeonSeedsFromSAD)
{
    const ChargeDensity::SeedKey unkeyed("LDA");
    for (int Z=1; Z<=92; Z++) EXPECT_TRUE(SeedLibraryCovers(unkeyed, Z)) << "Z=" << Z;
    const auto te=MoleculeSetup::Resolve(OneAtom(52), {.model=Model::LDA, .molecule={.basis="dzvp"}});
    EXPECT_EQ(ChargeDensity::SeedLibrary(te->seedKey, 52), "atomic_densities.json") << "an all-electron run reads the all-electron library";
    EXPECT_EQ(te->opts.seed, ChargeDensity::SeedStrategy::SAD) << "the library holds Te, so the Auto rule seeds from SAD";
}

TEST(MoleculeSetup, ABasisWithoutAnElementIsRefusedAtResolveNamingTheBasesThatCoverIt)
{
    try
    {
        (void)MoleculeSetup::Resolve(OneAtom(6), {.model=Model::HF, .molecule={.basis="sipp"}});
        FAIL() << "sipp has no carbon: the setup must refuse it before anything is built";
    }
    catch (const std::invalid_argument& e)
    {
        const std::string what=e.what();
        EXPECT_NE(what.find("basis sipp has no block for C"), std::string::npos) << what;
        EXPECT_NE(what.find("dzvp"), std::string::npos) << "the registered bases that cover carbon are named: " << what;
    }
}

// The accelerator is a TYPE in its one home (RunOptions::accelerator, V-FACADE-PARITY P2): an unknown NAME is refused where text becomes a
// type (AcceleratorTypeByName: a GUI form, the atom's json escape hatch; the deck's enum reader), and the type a molecule cannot run, Null,
// at Admit.
TEST(MoleculeSetup, AnAcceleratorAMoleculeCannotRunIsRefusedAtResolve)
{
    const auto refused=MoleculeSetup::Admit(OneAtom(2), {.model=Model::HF, .accelerator=SCFAccelerators::Type::Null, .molecule={.basis="dzvp"}});
    ASSERT_FALSE(refused);
    EXPECT_EQ(refused.Error().policy, "AcceleratorType");
    EXPECT_NE(refused.Error().reason.find("Null"), std::string::npos) << refused.Error().reason;
    try { (void)AcceleratorTypeByName("Anderson", "the test"); ADD_FAILURE() << "an unknown name became a type"; }
    catch (const std::exception& e) { EXPECT_NE(std::string(e.what()).find("Anderson"), std::string::npos) << e.what(); }
}

// EVERY KNOB OF THE MOLECULAR CHAIN REACHES THE FACTORY'S DOOR (2026-11-02; the typed door since V-FACADE-PARITY P0b-1): a molecule that
// states nothing runs what it always ran -- the molecular defaults over the Z-scaled gate -- and every stated knob lands in its field.
TEST(MoleculeSetup, EveryAcceleratorKnobReachesTheFactoryDoor)
{
    const SCFAccelerators::AcceleratorParams def=ResolveAcceleratorParams(AcceleratorOptions{}, MolecularAcceleratorDefaults(0.3, 0.2));
    EXPECT_EQ(def.diis->Nproj, 8u) << "every kind's depth (G4, user 2026-12-15)"; EXPECT_EQ(def.diis->EngageBelowFD, 0.3); EXPECT_EQ(def.diis->SVTol, 0.0); EXPECT_EQ(def.diis->SVTolRel, 1e-4);
    EXPECT_EQ(def.gdm->EngageBelowFD, 0.2) << "the standalone GDM gate is its OWN (a DFT molecule's DIIS engages at 100, GDM keeps the Z-scaled gate)";
    EXPECT_EQ(def.gdm->Trust, 0.1); EXPECT_EQ(def.ladderGdm->Trust, 0.5) << "every kind's rung trust (G4)"; EXPECT_EQ(def.ladderGdm->EngageBelowFD, 1e10) << "the Ladder's GDM rung always steps";
    using GDMP=SCFAccelerators::GDMParams;
    for (const auto& kind : {def, SolidAcceleratorDefaults()})   // one search direction, every kind (user ruling 2027-01-02)
        for (const std::optional<GDMP>& g : {kind.gdm, kind.ladderGdm})
        {
            ASSERT_TRUE(g);
            EXPECT_EQ(g->DirectionModel, GDMP::Direction::LBFGS); EXPECT_EQ(g->BlockPartition, GDMP::Partition::Joint);
        }
    EXPECT_EQ(def.ladderEThresh, 1e-8); EXPECT_EQ(def.ladderStall, 5); EXPECT_EQ(def.ladderFloor, 1e-8); EXPECT_EQ(def.ladderSwitchAt, 1e-6);
    EXPECT_EQ(def.ladderSignal, SCFAccelerators::ScheduleSignal::EnergyChange);
    AcceleratorOptions a; a.diis.nProj=6; a.ladder.gdm.trust=0.25; a.ladder.eThresh=2e-8; a.ladder.stall=7; a.ladder.floor=3e-8; a.ladder.switchAt=1e-6;
    const SCFAccelerators::AcceleratorParams p=ResolveAcceleratorParams(a, MolecularAcceleratorDefaults(0.5, 0.5));
    EXPECT_EQ(p.diis->Nproj, 6u); EXPECT_EQ(p.diis->EngageBelowFD, 0.5); EXPECT_EQ(p.ladderGdm->Trust, 0.25); EXPECT_EQ(p.gdm->Trust, 0.1) << "stated for the rung only";
    a.ladder.gdm.direction=GDMP::Direction::PolakRibiereCG;
    const SCFAccelerators::AcceleratorParams cg=ResolveAcceleratorParams(a, SolidAcceleratorDefaults());
    EXPECT_EQ(cg.ladderGdm->DirectionModel, GDMP::Direction::PolakRibiereCG) << "a stated direction wins";
    EXPECT_EQ(cg.ladderGdm->BlockPartition, GDMP::Partition::Joint) << "...and only the direction was stated";
    EXPECT_EQ(cg.gdm->DirectionModel, GDMP::Direction::LBFGS) << "stated for the rung only";
    EXPECT_EQ(p.ladderEThresh, 2e-8); EXPECT_EQ(p.ladderStall, 7); EXPECT_EQ(p.ladderFloor, 3e-8); EXPECT_EQ(p.ladderSwitchAt, 1e-6);
}

// THE COULOMB FIT IS A SETUP POLICY (policy CoulombFit; OpenWork "The Coulomb-fit default is a hidden policy", lane S 2026-11-21): a density
// model's unstated Hartree route resolves HERE to the Auxiliary (Dunlap) fit on a NAMED file, and every use the name cannot have is refused
// by name -- before the row, the orbital families read A1_coul.bsd themselves and nothing above them could see or change it.
TEST(MoleculeSetup, AnUnstatedCoulombFitIsNamedByTheSetup)
{
    using CF=Hamiltonian::CoulombFit;
    // Nothing stated: the route heuristic picks (policy CoulombRoute, lane S 2026-11-27) -- on one light atom, exact J (the cheaper route
    // that meets eps); route Fit stated with no fit: the delta fit, the fitted route that meets eps.
    const auto s=MoleculeSetup::Resolve(OneAtom(8), {.model=Model::LDA, .molecule={.basis="dzvp"}});
    EXPECT_EQ(s->opts.coulomb.route, Hamiltonian::HartreeRoute::Exact) << "the heuristic's pick on a small molecule";
    EXPECT_TRUE(s->opts.coulomb.auxBasis.empty());
    const auto f=MoleculeSetup::Resolve(OneAtom(8), {.model=Model::LDA, .coulomb={.route=Hamiltonian::HartreeRoute::Fit}, .molecule={.basis="dzvp"}});
    EXPECT_EQ(f->opts.coulomb.fit, CF::Delta) << "route Fit, no fit stated: the delta fit (user ruling 2026-11-22)";
    EXPECT_TRUE(f->opts.coulomb.auxBasis.empty());
    const auto aux=MoleculeSetup::Resolve(OneAtom(8), {.model=Model::LDA, .coulomb={.fit=CF::Auxiliary}, .molecule={.basis="dzvp"}});
    EXPECT_EQ(aux->opts.coulomb.auxBasis, "A2_coul") << "Auxiliary stated without a file: A2, the best Gaussian fit measured";
    const auto te=MoleculeSetup::Resolve(OneAtom(52), {.model=Model::LDA, .coulomb={.fit=CF::Auxiliary}, .molecule={.basis="dzvp"}});
    EXPECT_EQ(te->opts.coulomb.auxBasis, "A1_coul") << "A2 stops at Zn: the unnamed Auxiliary fit falls back to A1 (H-Te), said so";
    const auto a2=MoleculeSetup::Resolve(OneAtom(8), {.model=Model::LDA, .coulomb={.auxBasis="A2_coul"}, .molecule={.basis="dzvp"}});
    EXPECT_EQ(a2->opts.coulomb.fit, CF::Auxiliary) << "a stated fit file implies its route";
    EXPECT_EQ(a2->opts.coulomb.auxBasis, "A2_coul");
    const auto hf=MoleculeSetup::Resolve(OneAtom(8), {.model=Model::HF, .molecule={.basis="dzvp"}});
    EXPECT_TRUE(hf->opts.coulomb.auxBasis.empty()) << "HF reads no fit: nothing is named";
    const auto delta=MoleculeSetup::Resolve(OneAtom(8), {.model=Model::LDA, .coulomb={.fit=CF::Delta}, .molecule={.basis="dzvp"}});
    EXPECT_EQ(delta->opts.coulomb.fit, CF::Delta);
    EXPECT_TRUE(delta->opts.coulomb.auxBasis.empty());
    // V-FIT-AXES: an unstated axis on the Auxiliary route is Dunlap's (Coulomb metric, charge-constrained); a stated axis implies that route
    EXPECT_EQ(aux->opts.coulomb.metric, Hamiltonian::CoulombMetric::Coulomb);
    EXPECT_EQ(aux->opts.coulomb.constraint, Hamiltonian::ChargeConstraint::Charge);
    const auto plain=MoleculeSetup::Resolve(OneAtom(8), {.model=Model::LDA, .coulomb={.constraint=Hamiltonian::ChargeConstraint::None}, .molecule={.basis="dzvp"}});
    EXPECT_EQ(plain->opts.coulomb.fit, CF::Auxiliary) << "a stated fit axis implies the Gaussian route, as a stated file does";
    EXPECT_EQ(plain->opts.coulomb.auxBasis, "A2_coul");
    EXPECT_EQ(plain->opts.coulomb.metric, Hamiltonian::CoulombMetric::Coulomb);
    EXPECT_EQ(plain->opts.coulomb.constraint, Hamiltonian::ChargeConstraint::None);
    EXPECT_EQ(delta->opts.coulomb.constraint, Hamiltonian::ChargeConstraint::Auto) << "the δ route has no constraint axis: left unresolved";
}

TEST(MoleculeSetup, ACoulombFitFileTheRunCannotUseIsRefusedByName)
{
    using CF=Hamiltonian::CoulombFit;
    struct Case { RunOptions o; std::string policy; int Z; };
    const std::vector<Case> cases={
        {{.model=Model::LDA, .coulomb={.fit=CF::Delta, .auxBasis="A1_coul"}, .molecule={.basis="dzvp"}}, "CoulombAuxBasisUnused", 8},
        {{.model=Model::LDA, .coulomb={.fit=CF::Multipole, .auxBasis="A1_coul"}, .molecule={.basis="dzvp"}}, "CoulombAuxBasisUnused", 8},
        {{.model=Model::HF, .coulomb={.fit=CF::Delta}, .molecule={.basis="dzvp"}}, "CoulombRouteForHF", 8},      // RI-J HF is the Gaussian fit's
        {{.model=Model::HF, .coulomb={.fit=CF::Multipole}, .molecule={.basis="dzvp"}}, "CoulombRouteForHF", 8},
        {{.model=Model::LDA, .coulomb={.auxBasis="no_such_fit"}, .molecule={.basis="dzvp"}}, "CoulombAuxBasisUnknown", 8},
        {{.model=Model::LDA, .coulomb={.auxBasis="A2_coul"}, .molecule={.basis="dzvp"}}, "CoulombAuxBasisCoverage", 52},   // A2 stops at Zn
        // V-FIT-AXES: the δ fit refuses the axes (user ruling 2026-11-25), the overlap metric is not built yet, HF fits nothing
        {{.model=Model::LDA, .coulomb={.fit=CF::Delta, .constraint=Hamiltonian::ChargeConstraint::Charge}, .molecule={.basis="dzvp"}}, "AdmitCoulomb", 8},
        {{.model=Model::LDA, .coulomb={.fit=CF::Multipole, .constraint=Hamiltonian::ChargeConstraint::Charge}, .molecule={.basis="dzvp"}}, "AdmitCoulomb", 8},
        {{.model=Model::LDA, .coulomb={.fit=CF::Delta, .metric=Hamiltonian::CoulombMetric::Coulomb}, .molecule={.basis="dzvp"}}, "AdmitCoulomb", 8},
        {{.model=Model::LDA, .coulomb={.fit=CF::Auxiliary, .metric=Hamiltonian::CoulombMetric::Overlap}, .molecule={.basis="dzvp"}}, "AdmitCoulomb", 8},
        // The analytic (ij|δ) solver: the δ fit's only (lane S 2026-11-25)
        {{.model=Model::HF, .coulomb={.solver=Hamiltonian::CoulombSolver::Analytic}, .molecule={.basis="dzvp"}}, "CoulombSolverUnused", 8},
        {{.model=Model::LDA, .coulomb={.fit=CF::Auxiliary, .solver=Hamiltonian::CoulombSolver::Analytic}, .molecule={.basis="dzvp"}}, "AdmitCoulomb", 8},
        {{.model=Model::LDA, .coulomb={.fit=CF::Multipole, .solver=Hamiltonian::CoulombSolver::Analytic}, .molecule={.basis="dzvp"}}, "AdmitCoulomb", 8},
        // The exact four-centre J (coulomb.route Exact): every fit key beside it is refused by name; HF states nothing (its J is exact)
        {{.model=Model::LDA, .coulomb={.route=Hamiltonian::HartreeRoute::Exact, .fit=CF::Delta}, .molecule={.basis="dzvp"}}, "AdmitCoulomb", 8},
        {{.model=Model::LDA, .coulomb={.route=Hamiltonian::HartreeRoute::Exact, .auxBasis="A2_coul"}, .molecule={.basis="dzvp"}}, "AdmitCoulomb", 8},
        {{.model=Model::LDA, .coulomb={.route=Hamiltonian::HartreeRoute::Exact, .constraint=Hamiltonian::ChargeConstraint::None}, .molecule={.basis="dzvp"}}, "AdmitCoulomb", 8},
        {{.model=Model::HF, .coulomb={.route=Hamiltonian::HartreeRoute::Exact}, .molecule={.basis="dzvp"}}, "CoulombRouteUnused", 8},
        // The hybrid (xc.exactExchange, policy Hybrid; V-HAM-COMPOSE step 3): a in (0,1], a DFT model with a separable exchange part, an LDA
        {{.model=Model::LDA,  .exactExchange=0.0,  .molecule={.basis="dzvp"}}, "Hybrid", 8},
        {{.model=Model::LDA,  .exactExchange=1.5,  .molecule={.basis="dzvp"}}, "Hybrid", 8},
        {{.model=Model::HF,   .exactExchange=0.25, .molecule={.basis="dzvp"}}, "Hybrid", 8},
        {{.model=Model::PADE, .exactExchange=0.25, .molecule={.basis="dzvp"}}, "Hybrid", 8},
        {{.model=Model::PBE0, .exactExchange=0.3,  .molecule={.basis="dzvp"}}, "Hybrid", 8},   // PBE0's a is its own 0.25
    };
    for (const Case& c : cases)
    {
        const auto r=MoleculeSetup::Admit(OneAtom(c.Z), c.o);
        ASSERT_FALSE(r) << c.policy;
        EXPECT_EQ(r.Error().policy, c.policy);
    }
}

// PBE0 carries its own a (ModelToXC: 0.25): Resolve writes it into xc.exactExchange, so the ERI4 policy and the Hamiltonian read ONE a; a
// stated a that agrees is admitted.  A GGA with a stated a is a GGA hybrid of the user's own making (the refusal that stood before PBE0).
// The auxiliary Vxc fit's file is the setup's choice; every other fit names none, and an element the file lacks is refused before anything is built.
TEST(MoleculeSetup, TheVxcFitFileIsNamedByTheSetup)
{
    const auto resolve=[](int Z, BasisSet::VxcFit fit) {return MoleculeSetup::Resolve(OneAtom(Z), {.model=Model::LDA, .vxcFit=fit, .molecule={.basis="dzvp"}});};
    EXPECT_EQ(resolve(8, BasisSet::VxcFit::Auxiliary)->vxcFitFile, "A1_exch");
    EXPECT_TRUE(resolve(8, BasisSet::VxcFit::Delta)->vxcFitFile.empty());
    try
    {
        (void)MoleculeSetup::Resolve(OneAtom(92), {.model=Model::LDA, .pp="gth-lda-valence", .vxcFit=BasisSet::VxcFit::Auxiliary, .molecule={.basis="dzvp_molopt_sr_gth"}});
        ADD_FAILURE() << "accepted: no A1 block for uranium";
    }
    catch (const policy::Refused& e) {EXPECT_EQ(e.Name(), "VxcFitSet") << e.what();}
}

TEST(MoleculeSetup, PBE0ResolvesItsOwnExactExchangeAndAGGAAdmitsAStatedOne)
{
    const auto pbe0=MoleculeSetup::Resolve(OneAtom(8), {.model=Model::PBE0, .molecule={.basis="dzvp"}});
    ASSERT_TRUE(pbe0->opts.exactExchange.has_value());
    EXPECT_EQ(*pbe0->opts.exactExchange, 0.25);
    EXPECT_TRUE(MoleculeSetup::Admit(OneAtom(8), {.model=Model::PBE0, .exactExchange=0.25, .molecule={.basis="dzvp"}}));
    const auto pbeHybrid=MoleculeSetup::Resolve(OneAtom(8), {.model=Model::PBE, .exactExchange=0.4, .molecule={.basis="dzvp"}});
    EXPECT_EQ(*pbeHybrid->opts.exactExchange, 0.4);
    EXPECT_FALSE(MoleculeSetup::Resolve(OneAtom(8), {.model=Model::PBE, .molecule={.basis="dzvp"}})->opts.exactExchange.value_or(0.0)!=0.0)
        << "plain PBE is not a hybrid";
}

// RI-J HF (V-HAM-COMPOSE step 2): HF's J is the exact four-centre one unless a Gaussian fit is stated (the fit, a file or a fit axis); then
// it resolves as a density model's Auxiliary fit, and its row names it.
TEST(MoleculeSetup, HartreeFockTakesTheExactJUnlessAGaussianFitIsStated)
{
    using CF=Hamiltonian::CoulombFit;
    const auto exact=MoleculeSetup::Resolve(OneAtom(8), {.model=Model::HF, .molecule={.basis="dzvp"}});
    EXPECT_EQ(exact->opts.coulomb.route, Hamiltonian::HartreeRoute::Exact);
    EXPECT_FALSE(Hamiltonian::UsesCoulombFitBasis(exact->opts.coulomb)) << "the exact J reads no fit basis";
    for (const RunOptions& o : {RunOptions{.model=Model::HF, .coulomb={.fit=CF::Auxiliary}, .molecule={.basis="dzvp"}},
                                RunOptions{.model=Model::HF, .coulomb={.auxBasis="A1_coul"}, .molecule={.basis="dzvp"}},
                                RunOptions{.model=Model::HF, .coulomb={.constraint=Hamiltonian::ChargeConstraint::None}, .molecule={.basis="dzvp"}}})
    {
        const auto rij=MoleculeSetup::Resolve(OneAtom(8), o);
        EXPECT_EQ(rij->opts.coulomb.route, Hamiltonian::HartreeRoute::Fit);
        EXPECT_EQ(rij->opts.coulomb.fit, CF::Auxiliary);
        EXPECT_FALSE(rij->opts.coulomb.auxBasis.empty()) << "a fit file resolved";
        EXPECT_EQ(rij->opts.coulomb.metric, Hamiltonian::CoulombMetric::Coulomb);
        EXPECT_TRUE(Hamiltonian::UsesCoulombFitBasis(rij->opts.coulomb));
    }
}

// A GEOMETRY POINT (V-MESH-FACTORY §8 step 2): MakePoint(R) moves the reference's sites to R, keeps its charges (valence-charged under a
// pseudopotential), and its mesh maker builds over THAT point -- never over the reference -- exactly the factory's mesh for it.
TEST(MoleculeSetup, APointsMeshMakerBuildsOverThePointNotTheReference)
{
    Molecule h2;
    h2.Insert(Site{1, rvec3_t(0,0,0)});
    h2.Insert(Site{1, rvec3_t(0,0,1.4)});
    const auto s=MoleculeSetup::Resolve(h2, {.model=Model::LDA, .molecule={.basis="dzvp"}});
    const std::vector<rvec3_t> R={rvec3_t(0.1,0,0), rvec3_t(0,0.2,1.6)};
    const MoleculeSetup::Point p=s->MakePoint(R);
    ASSERT_TRUE(p.structure); ASSERT_TRUE(p.meshMaker);
    auto positions=[](const Structure& st){ std::vector<rvec3_t> r; st.ForEachSite([&](int, const rvec3_t& x, bool){ r.push_back(x); }); return r; };
    const std::vector<rvec3_t> at=positions(*p.structure), ref=positions(*s->structure);
    for (size_t a=0; a<R.size(); a++) EXPECT_EQ(norm(at[a]-R[a]), 0.0) << "the point is at R";
    EXPECT_EQ(norm(ref[1]-rvec3_t(0,0,1.4)), 0.0) << "the reference does not move";
    qcMesh::MeshParams mp=s->quadratureMesh; mp.nRadial=20; mp.angularDegree=7;
    const qcMesh::Mesh got=p.meshMaker->Make(mp), want=MakeMesh(Molecule(*p.structure), mp);
    ASSERT_EQ(got.size(), want.size());
    ASSERT_EQ(got.NSites(), size_t(2));
    for (size_t q=0; q<got.size(); q++) ASSERT_EQ(norm(got.Points()[q]-want.Points()[q]), 0.0);
    const qcMesh::Mesh atRef=MakeMesh(h2, mp);
    EXPECT_GT(norm(got.Points()[0]-atRef.Points()[0]), 0.05) << "not the reference's mesh";
}

// POLICY MeshSymmetry (OOD-SOLID V-FOLD-NEUTRAL; user ruling 2026-11-23, D1-D3): a molecule's XC mesh is made invariant under the
// D2h-type subgroup of its point group (rotated into the group's frame), folded only when the run imposes symmetry; a C1 molecule, an
// angular rule that cannot carry the frame, and a geometry symmetric only to the detection tolerance keep the lab frame, each REPORTED.
// The source is per geometry POINT: a step that breaks a mirror gets the smaller group there, and says so.
namespace
{
std::vector<report::json> PolicyRows(const std::string& run, const std::string& name)
{
    const auto& G=report::GlobalReport();
    const report::json* filed=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(run+"@",0)==0) filed=&it.value();
    if (!filed) throw std::logic_error(run+" was not filed");
    return policy::Rows(*filed, name);
}
Molecule Water(double dy=0.0)
{
    Molecule h2o;
    h2o.Insert(Site{8, rvec3_t(0,0,0)});
    h2o.Insert(Site{1, rvec3_t(0, 1.43+dy,1.11)});
    h2o.Insert(Site{1, rvec3_t(0,-1.43,1.11)});
    return h2o;
}
} //anon

// THE ENGAGE GATES REPORT THEMSELVES (policy AcceleratorEngageGates, lane A 2026-12-07; OpenWork §3D "GDM from a molecule's SAD seed"):
// a DFT molecule's DIIS engages from the start (100) while its standalone GDM keeps the Z-scaled gate; a stated GDM gate wins and says so.
TEST(MoleculeSetup, TheEngageGatesFileARowAndGDMKeepsTheZScaledGate)
{
    { report::Run run("EngageGates LDA"); (void)MoleculeSetup::Resolve(Water(), {.model=Model::LDA, .molecule={.basis="dzvp"}}); }
    const auto rows=PolicyRows("EngageGates LDA", "AcceleratorEngageGates");
    ASSERT_EQ(rows.size(), 1u);
    const std::string d=rows[0]["decided"];
    EXPECT_NE(d.find("DIIS below 100"), std::string::npos) << d;
    EXPECT_NE(d.find("standalone GDM below 0.25 (the Z-scaled gate"), std::string::npos) << "Z = 10: 100*0.08/32. " << d;
    AcceleratorOptions acc; acc.gdm.engageBelowFD=1.0;
    { report::Run run("EngageGates stated"); (void)MoleculeSetup::Resolve(Water(), {.model=Model::LDA, .molecule={.basis="dzvp"}}, acc); }
    const std::string ds=PolicyRows("EngageGates stated", "AcceleratorEngageGates").at(0)["decided"];
    EXPECT_NE(ds.find("standalone GDM below 1 (stated)"), std::string::npos) << ds;
}

// THE ROUTE HEURISTIC REPORTS ITSELF (policy CoulombRoute, lane S 2026-11-27): an unstated Hartree files ONE row naming its pick, every
// candidate with its predicted cost and why it is or is not eligible, the calibration it priced them with (the build ratio marked
// "uncalibrated" until measured), and the DETERMINISTIC budget it judged RAM against.  A stated route, or any fit key (a Hartree grid
// included), files no row: the stated choice is honoured, nothing was chosen.
TEST(MoleculeSetup, TheCoulombRouteHeuristicFilesItsCandidatesAndCalibration)
{
    { report::Run run("CoulombRoute unstated"); (void)MoleculeSetup::Resolve(Water(), {.model=Model::LDA, .molecule={.basis="dzvp"}}); }
    const auto rows=PolicyRows("CoulombRoute unstated", "CoulombRoute");
    ASSERT_EQ(rows.size(), 1u);
    const auto& d=rows[0]["detail"];
    ASSERT_TRUE(d.contains("candidates") && d["candidates"].is_array()) << rows[0].dump(1);
    bool sawExact=false, sawDelta=false;
    for (const auto& c : d["candidates"])
    {
        for (const char* k : {"route", "predictedOps", "eligible", "whyNot"}) EXPECT_TRUE(c.contains(k)) << k << " in " << c.dump();
        if (!c["eligible"].get<bool>()) EXPECT_FALSE(c["whyNot"].get<std::string>().empty()) << "an ineligible route says why: " << c.dump();
        const std::string r=c["route"];
        sawExact = sawExact || r.rfind("exact",0)==0;
        sawDelta = sawDelta || r.rfind("delta, radial",0)==0;
    }
    EXPECT_TRUE(sawExact && sawDelta);
    EXPECT_EQ(d["calibration"]["quartetBuildRatioStatus"], "uncalibrated");
    EXPECT_FALSE(d["budgetSource"].get<std::string>().empty()) << "the deterministic budget names its source";
    EXPECT_GT(d["budgetBytes"].get<double>(), 0.0);

    { report::Run run("CoulombRoute stated");
      (void)MoleculeSetup::Resolve(Water(), {.model=Model::LDA, .coulomb={.route=Hamiltonian::HartreeRoute::Exact}, .molecule={.basis="dzvp"}});
      (void)MoleculeSetup::Resolve(Water(), {.model=Model::LDA, .coulomb={.nRadial=90}, .molecule={.basis="dzvp"}}); }
    EXPECT_TRUE(PolicyRows("CoulombRoute stated", "CoulombRoute").empty()) << "a stated route or Hartree grid: nothing was chosen";
}

// THE MULTIPOLE HARTREE IS AN EXPERT ROUTE (user ruling 2026-12-08, "Multipole. b) expert option"): stated, it runs as stated and files
// ONE CoulombFit row that says so; the route heuristic never offers it (not a candidate), and an unstated run never resolves to it.
TEST(MoleculeSetup, AStatedMultipoleHartreeRunsAsAnExpertRouteAndSaysSo)
{
    using CF=Hamiltonian::CoulombFit;
    std::shared_ptr<const MoleculeSetup> mp, plain;
    { report::Run run("Multipole stated");   mp   =MoleculeSetup::Resolve(Water(), {.model=Model::LDA, .coulomb={.fit=CF::Multipole}, .molecule={.basis="dzvp"}}); }
    { report::Run run("Multipole unstated"); plain=MoleculeSetup::Resolve(Water(), {.model=Model::LDA, .molecule={.basis="dzvp"}}); }
    EXPECT_EQ(mp->opts.coulomb.fit, CF::Multipole) << "honoured as stated";
    const auto rows=PolicyRows("Multipole stated", "CoulombFit");
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_NE(rows[0].dump().find("EXPERT"), std::string::npos) << rows[0].dump(1);
    EXPECT_NE(plain->opts.coulomb.fit, CF::Multipole) << "never a default";
    for (const auto& c : PolicyRows("Multipole unstated", "CoulombRoute").at(0)["detail"]["candidates"])
        EXPECT_EQ(c["route"].get<std::string>().find("multipole"), std::string::npos) << "the heuristic never offers it: " << c.dump();
}

TEST(MoleculeSetup, AMoleculesMeshIsInvariantUnderItsD2hTypeSubgroupAndSaysSo)
{
    std::shared_ptr<const MoleculeSetup> lda, imposed, hf;
    { report::Run run("MeshSymmetry LDA");     lda    =MoleculeSetup::Resolve(Water(), {.model=Model::LDA, .molecule={.basis="dzvp"}}); }
    { report::Run run("MeshSymmetry imposed"); imposed=MoleculeSetup::Resolve(Water(), {.model=Model::LDA, .imposeSymmetry=true, .molecule={.basis="dzvp"}}); }
    { report::Run run("MeshSymmetry HF");      hf     =MoleculeSetup::Resolve(Water(), {.model=Model::HF,  .molecule={.basis="dzvp"}}); }
    const MoleculeSetup::Point p=lda->MakePoint(), q=imposed->MakePoint();
    ASSERT_TRUE(p.meshSymmetry.mesh && q.meshSymmetry.mesh);
    EXPECT_EQ(p.meshSymmetry.mesh->NumOps(), size_t(4)) << "C2v";
    EXPECT_FALSE(p.meshSymmetry.density) << "a free run: invariant, not folded (D2)";
    EXPECT_EQ(q.meshSymmetry.mesh->NumOps(), size_t(4)) << "an imposed run: the same invariant mesh";
    EXPECT_TRUE(q.meshSymmetry.mesh->SameOperations(*p.meshSymmetry.mesh));
    const auto r=PolicyRows("MeshSymmetry LDA", "MeshSymmetry");
    ASSERT_EQ(r.size(), size_t(1));
    EXPECT_NE(r[0].dump().find("C2v"), std::string::npos) << r[0].dump();
    EXPECT_NE(r[0].dump().find("not folded"), std::string::npos) << r[0].dump();
    EXPECT_NE(PolicyRows("MeshSymmetry imposed", "MeshSymmetry")[0].dump().find("FOLDED"), std::string::npos)
        << "an imposed δ-fit DFT run samples XC once per orbit (OpenWork §3, the per-orbit consumer)";
    EXPECT_TRUE(imposed->MakePoint().meshSymmetry.density);
    // A run that states a smaller group folds its mesh over that one: its density need not have the rest.  A later point with the same group has nothing to report.
    std::shared_ptr<const MoleculeSetup> plane;
    { report::Run run("MeshSymmetry Cs"); plane=MoleculeSetup::Resolve(Water(), {.model=Model::LDA, .subgroup=RunOptions::StatedSubgroup{.group="Cs", .z={}, .x={}}, .molecule={.basis="dzvp"}}); }
    MoleculeSetup::Point c;
    { report::Run run("MeshSymmetry Cs later"); c=plane->MakePoint(); }
    ASSERT_TRUE(c.meshSymmetry.mesh && c.meshSymmetry.density);
    EXPECT_EQ(c.meshSymmetry.mesh->NumOps(), size_t(2)) << "the plane, not C2v";
    EXPECT_EQ(PolicyRows("MeshSymmetry Cs",       "MeshSymmetry").size(), size_t(1));
    EXPECT_EQ(PolicyRows("MeshSymmetry Cs later", "MeshSymmetry").size(), size_t(0));
    std::shared_ptr<const MoleculeSetup> a1;
    { report::Run run("MeshSymmetry imposed A1"); a1=MoleculeSetup::Resolve(Water(), {.model=Model::LDA, .vxcFit=Hamiltonian::VxcFit::Auxiliary,
                                                                                       .imposeSymmetry=true, .molecule={.basis="dzvp"}}); }
    EXPECT_FALSE(a1->MakePoint().meshSymmetry.density) << "a Gaussian Vxc fit's functions are not invariant: not folded";
    EXPECT_NE(PolicyRows("MeshSymmetry imposed A1", "MeshSymmetry")[0].dump().find("NOT folded"), std::string::npos);
    EXPECT_TRUE(PolicyRows("MeshSymmetry HF", "MeshSymmetry").empty()) << "an all-electron HF run builds no XC mesh";
    EXPECT_FALSE(hf->MakePoint().meshSymmetry.mesh);

    Molecule nh3;   // a group that is not of D2h type: the row names it, and the subgroup that the mesh has
    nh3.Insert(Site{7, {0,0,0}});
    for (int i=0;i<3;i++) nh3.Insert(Site{1, {1.77*std::cos(2*M_PI*i/3), 1.77*std::sin(2*M_PI*i/3), 0.72}});
    { report::Run run("MeshSymmetry NH3"); (void)MoleculeSetup::Resolve(nh3, {.model=Model::LDA, .molecule={.basis="dzvp"}}); }
    EXPECT_NE(PolicyRows("MeshSymmetry NH3", "MeshSymmetry").at(0).dump().find("C3v (its D2h-type subgroup Cs)"), std::string::npos)
        << PolicyRows("MeshSymmetry NH3", "MeshSymmetry")[0].dump();
}

TEST(MoleculeSetup, AMoleculesMeshKeepsTheLabFrameWhereItMustAndSaysWhy)
{
    std::shared_ptr<const MoleculeSetup> rough, coarse;
    { report::Run run("MeshSymmetry rough"); rough=MoleculeSetup::Resolve(Water(1e-6), {.model=Model::LDA, .molecule={.basis="dzvp"}}); }
    EXPECT_FALSE(rough->MakePoint().meshSymmetry.mesh) << "symmetric to the detection tolerance only";
    const auto r=PolicyRows("MeshSymmetry rough", "MeshSymmetry");
    ASSERT_EQ(r.size(), size_t(1));
    EXPECT_NE(r[0].dump().find("lab frame"), std::string::npos) << r[0].dump();
    EXPECT_NE(r[0].dump().find("symmetric to more digits"), std::string::npos) << r[0].dump();

    RunOptions o{.model=Model::LDA, .molecule={.basis="dzvp"}};
    o.quadratureMesh=qcMesh::MeshParams{}; o.quadratureMesh->nRadial=40; o.quadratureMesh->angular=qcMesh::AngularKind::Lebedev; o.quadratureMesh->angularDegree=7;
    { report::Run run("MeshSymmetry coarse"); coarse=MoleculeSetup::Resolve(Water(), o); }
    EXPECT_FALSE(coarse->MakePoint().meshSymmetry.mesh) << "the 24-direction rule cannot carry the frame";
    EXPECT_NE(PolicyRows("MeshSymmetry coarse", "MeshSymmetry")[0].dump().find("degree 9"), std::string::npos);

    // A ROTATED rule (BeckeXCParams() carries the cubic-site calibration's angRot) is a stated orientation: kept, in the lab frame.
    std::shared_ptr<const MoleculeSetup> rotated;
    o.quadratureMesh=qcMesh::BeckeXCParams(); o.quadratureMesh->angularDegree=41;
    ASSERT_NE(o.quadratureMesh->angRot, 0.0) << "this case needs the calibrated rotation";
    { report::Run run("MeshSymmetry rotated"); rotated=MoleculeSetup::Resolve(Water(), o); }
    EXPECT_FALSE(rotated->MakePoint().meshSymmetry.mesh) << "a rotated rule cannot carry the frame";
    EXPECT_NE(PolicyRows("MeshSymmetry rotated", "MeshSymmetry")[0].dump().find("angRot"), std::string::npos);

    // A geometry step that breaks C2v's mirrors (one H moved off) keeps only the molecular plane: Cs, reported as a change of group.
    std::shared_ptr<const MoleculeSetup> lda;
    { report::Run run("MeshSymmetry step"); lda=MoleculeSetup::Resolve(Water(), {.model=Model::LDA, .molecule={.basis="dzvp"}});
      const MoleculeSetup::Point moved=lda->MakePoint({rvec3_t(0,0,0), rvec3_t(0,1.60,1.11), rvec3_t(0,-1.43,1.11)});
      EXPECT_EQ(moved.meshSymmetry.mesh->NumOps(), size_t(2)) << "Cs"; }
    const auto s=PolicyRows("MeshSymmetry step", "MeshSymmetry");
    ASSERT_EQ(s.size(), size_t(2)) << "the reference's row, and the step's change of group";
    EXPECT_NE(s[1].dump().find("this geometry point"), std::string::npos) << s[1].dump();
}

// A geometry point carries the group that the run IMPOSES, asked for on the atoms there.  What the molecule has beyond it may come and go.
TEST(MoleculeSetup, AGeometryStepIsHeldToTheGroupTheRunImposes)
{
    const std::vector<rvec3_t> oneHMoved{rvec3_t(0,0,0), rvec3_t(0,1.60,1.11), rvec3_t(0,-1.43,1.11)};   // in the molecule's plane: C2v goes, the plane stays
    auto with=[](bool impose, std::optional<RunOptions::StatedSubgroup> g)
    {
        RunOptions o{.model=Model::HF, .molecule={.basis="dzvp"}};
        o.imposeSymmetry=impose; o.subgroup=std::move(g);
        return MoleculeSetup::Resolve(Water(), o);
    };
    const auto free=with(false, {});
    EXPECT_FALSE(free->MakePoint().imposedGroup);
    EXPECT_FALSE(free->MakePoint(oneHMoved).imposedGroup);

    const auto plane=with(false, RunOptions::StatedSubgroup{.group="Cs", .z=rvec3_t(1,0,0), .x={}});
    ASSERT_TRUE(plane->MakePoint().imposedGroup);
    EXPECT_EQ(plane->MakePoint().imposedGroup->Name(), "Cs");
    const auto moved=plane->MakePoint(oneHMoved);
    ASSERT_TRUE(moved.imposedGroup) << "the C2 axis that the step breaks was never imposed";
    EXPECT_EQ(moved.imposedGroup->Name(), "Cs");
    EXPECT_NEAR(std::fabs(moved.imposedGroup->AxisZ().x), 1.0, 1e-12);

    // The other plane, which exchanges the two H, goes with the step.  That the molecule keeps a plane does not help.
    const auto across=with(false, RunOptions::StatedSubgroup{.group="Cs", .z=rvec3_t(0,1,0), .x={}});
    EXPECT_NEAR(std::fabs(across->MakePoint().imposedGroup->AxisZ().y), 1.0, 1e-12);
    EXPECT_THROW((void)across->MakePoint(oneHMoved), std::invalid_argument);

    const auto whole=with(true, {});
    const MoleculeSetup::Point reference=whole->MakePoint();
    ASSERT_TRUE(reference.imposedGroup);
    EXPECT_EQ(reference.imposedGroup->Name(), "C2v");
    try {(void)whole->MakePoint(oneHMoved); ADD_FAILURE() << "the step breaks the imposed C2v";}
    catch (const std::invalid_argument& e) {EXPECT_NE(std::string(e.what()).find("no longer have the imposed group C2v"), std::string::npos) << e.what();}

    // Straightened out, the molecule has D2h, and C2v on several axes.  The run keeps its own.
    const auto straight=whole->MakePoint({rvec3_t(0,0,0), rvec3_t(0,1.80,0), rvec3_t(0,-1.80,0)});
    ASSERT_TRUE(straight.imposedGroup);
    EXPECT_EQ(straight.imposedGroup->Name(), "C2v");
    EXPECT_NEAR(std::fabs(straight.imposedGroup->AxisZ()*reference.imposedGroup->AxisZ()), 1.0, 1e-9);
    EXPECT_NEAR(std::fabs(straight.imposedGroup->AxisX()*reference.imposedGroup->AxisX()), 1.0, 1e-9);
}

// THE PARTITION'S POLICIES (user rulings 2026-12-08).  PartitionForces: Laqua's normalisation has a kink at R_ij = R_cut, so a forces
// request is an Outcome NoGradient naming it, refused before any SCF, with its row; an unshifted energy run is untouched.  PartitionRadii:
// a size-adjusted partition on a molecule holding an element without a Bragg-Slater radius (Ar) is refused at setup, naming it.
TEST(MoleculeSetup, LaquasPartitionRefusesForcesAndASizeAdjustmentRefusesAnElementWithoutARadius)
{
    RunOptions o{.model=Model::LDA, .molecule={.basis="dzvp"}};
    MoleculeQuadratureMesh(o).partition.normalisation=qcMesh::PartitionNormalisation::Laqua;
    {
        report::Run run("Partition forces");
        MoleculeSession pes(MoleculeSetup::Resolve(Water(), o), SCFParams{});
        const auto F=pes.ConvergeAt(std::nullopt, pes.Reference().R, {.forces=true});
        ASSERT_FALSE(F);
        EXPECT_EQ(F.Error().why, PESFailure::Why::NoGradient);
        EXPECT_NE(F.Error().details.find("Laqua"), std::string::npos) << F.Error().details;
        EXPECT_NE(F.Error().details.find("To fix this"), std::string::npos) << F.Error().details;
    }
    // The point's missing-gradient preflight refuses before any SCF (the BO driver, V-PES-ISP step 3): the row is filed in this run, where it fired.
    EXPECT_FALSE(PolicyRows("Partition forces", "PartitionForces").empty()) << "the refusal files its row";

    Molecule arH;
    arH.Insert(Site{18, rvec3_t(0,0,0)});
    arH.Insert(Site{1,  rvec3_t(0,0,2.5)});
    RunOptions s{.multiplicity=2, .model=Model::LDA, .molecule={.basis="dzvp"}};
    MoleculeQuadratureMesh(s).partition.shift=qcMesh::PartitionShift::BraggSlater;
    try { (void)MoleculeSetup::Resolve(arH, s); FAIL() << "Ar has no Bragg-Slater radius"; }
    catch (const policy::Refused& e)
    {
        EXPECT_EQ(e.Name(), "PartitionRadii");
        EXPECT_NE(std::string(e.what()).find("Ar"), std::string::npos) << e.what();
    }
}

// HARTREE-FOCK UNDER A PSEUDOPOTENTIAL (OpenWork "HF with a pseudopotential on molecules", lane G 2026-12-11): admitted, HF's own exact J
// (no XC mesh, no route heuristic), the valence seed library, and the PP's fit named as a WARN (pin 31: GTH_POTENTIALS holds no HF-fitted
// entries, so every element mismatches; the PySCF gates are ITMain LOWQVB_* / MOLOPT_*).  A model with no molecular PP route is still
// refused, by name, before anything is built.
TEST(MoleculeSetup, HartreeFockUnderAPseudopotentialTakesItsExactJAndNamesThePPsFit)
{
    Molecule f2;
    f2.Insert(Site{9, rvec3_t(0,0,-1.3343)});
    f2.Insert(Site{9, rvec3_t(0,0, 1.3343)});
    const auto s=MoleculeSetup::Resolve(f2, {.model=Model::HF, .pp="gth-lda-valence", .molecule={.basis="valence_lowq_vb"}});
    EXPECT_EQ(s->Ne, 14) << "two q7 fluorines";
    EXPECT_EQ(s->opts.coulomb.route, Hamiltonian::HartreeRoute::Exact) << "HF's own J: no fit stated, no route heuristic";
    EXPECT_EQ(s->opts.seed, ChargeDensity::SeedStrategy::SAD) << "a pseudopotential run seeds from the valence library";
    const auto checks=s->PPFunctionalChecks();
    ASSERT_EQ(checks.size(), 1u) << "one species";
    EXPECT_FALSE(checks[0].match) << "no GTH entry is fitted for Hartree-Fock";
    EXPECT_TRUE(checks[0].runIDs.empty()) << "HF has no libxc functional";
    EXPECT_NE(checks[0].runLabel.find("Hartree-Fock"), std::string::npos) << checks[0].runLabel;
    EXPECT_EQ(checks[0].fittedLabel, "PADE");
    EXPECT_EQ(checks[0].matchingModel, "PADE") << "the advice names the model the fit matches";
}

// A SEED NEEDS NO FIT FILE (lane H 2026-12-30): an exact-J or HF run bootstraps its SAD seed through an LDA sibling, whose Hartree is the delta
// fit on the run's mesh.  Tungsten is in no shipped Coulomb fit file, so a sibling that read one would refuse this run on its seed alone.
TEST(MoleculeSetup, AnExactJRunSeedsAnElementNoFitFileCovers)
{
    Molecule wf;
    wf.Insert(Site{74, rvec3_t(0,0,0)});
    wf.Insert(Site{9,  rvec3_t(0,0,3.46)});
    for (const Model model : {Model::LDA, Model::HF})
    {
        RunOptions o{.multiplicity=2, .spin=SpinGroup::Polarized, .model=model, .pp="gth-lda-valence", .species={{"W",14}}, .molecule={.basis="dzvp_molopt_sr_gth"}};
        if (model!=Model::HF) o.coulomb.route=Hamiltonian::HartreeRoute::Exact;   // HF's J is the exact one, and refuses a stated route
        EXPECT_NO_THROW((void)MoleculeCalculation::Prepare(MoleculeSetup::Resolve(wf, o)).TakeValue());
    }
}

TEST(MoleculeSetup, APseudopotentialRunWithAModelThatHasNoPPRouteIsRefusedByName)
{
    try
    {
        (void)MoleculeSetup::Resolve(OneAtom(8), {.model=Model::DHF, .pp="gth-lda-valence", .molecule={.basis="valence_lowq_vb"}});
        FAIL() << "Dirac-Hartree-Fock has no pseudopotential route: refused, never another model's Hamiltonian";
    }
    catch (const policy::Refused& e)
    {
        EXPECT_EQ(e.Name(), "PseudopotentialModel");
        const std::string what=e.what();
        EXPECT_NE(what.find("DHF"), std::string::npos) << "it names the model asked for: " << what;
        EXPECT_NE(what.find("To fix this"), std::string::npos) << what;
    }
}

// PER-ELEMENT ECP ADMISSION (OpenWork "GUI: browse and download a basis" remainder; lane G 2026-12-11): a downloaded set that pairs SOME
// elements with an effective core potential (def2-SVP: Rb onward) imports the rest.  Water runs on it; a structure with a left-out element
// meets the BasisCoverage refusal, which says WHY the element is missing (the import's ECP-OMITTED preamble line).
TEST(MoleculeSetup, ASetWithECPsForOtherElementsRunsWaterAndRefusesRbByItsECP)
{
    // the Exchange's gaussian94 layout: small H and O blocks, an Rb block, then Rb's ECP section (shaped like def2-SVP's; values not def2's)
    const std::string g94 = R"(! a def2-SVP-shaped set
H     0
S    2   1.00
      0.5447178D+01          0.1562850D+00
      0.8245472D+00          0.9046910D+00
S    1   1.00
      0.1831916D+00          1.0000000
****
O     0
S    3   1.00
      0.1307093D+03          0.1543290D+00
      0.2380887D+02          0.5353280D+00
      0.6443608D+01          0.4446350D+00
S    1   1.00
      0.5033151D+00          1.0000000
P    3   1.00
      0.5033151D+01          0.1559160D+00
      0.1169596D+01          0.6076840D+00
      0.3803890D+00          0.3919570D+00
****
RB     0
S    1   1.00
      0.4000000D-01          1.0000000
****

RB     0
RB-ECP     1     28
p-ul potential
  1
2      1.0000000              0.0000000
s-ul potential
  1
2      4.4166000             89.5001980
)";
    const auto imp=BasisSet::Gaussian::ImportGaussian94(g94, "def2-SVP-shaped");
    ASSERT_TRUE(imp) << imp.Error();
    ASSERT_EQ(imp->ecpOmitted, (std::vector<std::string>{"RB"}));
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("ecp_admission.bsd");
    std::ofstream(path) << imp->bsd;

    Molecule water;
    water.Insert(Site{8, Vector3D(0.0, 0.0, 0.0)});
    water.Insert(Site{1, Vector3D(0.0, 1.431, 1.107)});
    water.Insert(Site{1, Vector3D(0.0, -1.431, 1.107)});
    const RunOptions o{.model=Model::HF, .molecule={.basis="def2-SVP-shaped", .basisFile=path}};
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, o));
    ASSERT_TRUE(calc) << "water is admitted on the set's other elements";
    EXPECT_TRUE((*calc)->Converge()) << "and runs";

    Molecule rbh;
    rbh.Insert(Site{37, Vector3D(0.0, 0.0, 0.0)});
    rbh.Insert(Site{1, Vector3D(0.0, 0.0, 4.5)});
    const auto refused=MoleculeSetup::Admit(rbh, o);
    ASSERT_FALSE(refused) << "Rb was left out: its valence basis without its ECP is a wrong model";
    EXPECT_EQ(refused.Error().policy, "BasisCoverage");
    EXPECT_NE(refused.Error().reason.find("effective core potential"), std::string::npos) << refused.Error().reason;
    std::filesystem::remove(path);
}

// POLICY MolecularMeshAtAccuracy0 (OpenWork "A molecule deck with accuracy 0 and a STATED mesh dies in the mesh pilot", lane B 2026-12-11):
// accuracy 0 states the grids and runs no pilot, as on a solid.  A stated mesh files ONE row saying it is taken as is; an unstated one has
// nothing to size it and is refused at the setup door, before any work (it used to throw from the pilot after the SCF converged).
TEST(MoleculeSetup, AtAccuracy0AStatedMeshIsTakenAsIsAndAnUnstatedOneIsRefused)
{
    RunOptions o{.model=Model::LDA, .molecule={.basis="dzvp"}};
    o.accuracy.eps=0.0;
    MoleculeQuadratureMesh(o).nRadial=kMolecularMeshEntryRadial; MoleculeQuadratureMesh(o).angularDegree=kMolecularMeshEntryDegree;
    { report::Run run("Accuracy0 stated"); (void)MoleculeSetup::Resolve(Water(), o); }
    const auto rows=PolicyRows("Accuracy0 stated", "MolecularMeshAtAccuracy0");
    ASSERT_EQ(rows.size(), 1u);
    const std::string d=rows[0]["decided"];
    EXPECT_NE(d.find("taken as is, no pilot"), std::string::npos) << d;
    EXPECT_TRUE(PolicyRows("Accuracy0 stated", "MolecularQuadratureMeshClimbs").empty()) << "nothing climbs at accuracy 0";

    RunOptions u{.model=Model::LDA, .molecule={.basis="dzvp"}};
    u.accuracy.eps=0.0;
    const auto refused=MoleculeSetup::Admit(Water(), u);
    ASSERT_FALSE(refused) << "an unstated mesh at accuracy 0 has nothing to size it";
    EXPECT_EQ(refused.Error().policy, "MolecularMeshAtAccuracy0");
    EXPECT_NE(refused.Error().reason.find("state the mesh"), std::string::npos) << refused.Error().reason;

    RunOptions hf{.model=Model::HF, .molecule={.basis="dzvp"}};
    hf.accuracy.eps=0.0;
    EXPECT_TRUE(MoleculeSetup::Admit(Water(), hf)) << "HF has no XC mesh to size: accuracy 0 refuses nothing";
}

// Policy IntegralEngines: what a run needs and its engine cannot do is refused at setup, by name, and so is a group stated for an engine that has none.
TEST(MoleculeSetup, AnIntegralGroupTheEngineLacksIsRefusedByNameAndTheEnginesAreReported)
{
    using enum BasisSet::Gaussian::IntegralGroup;
    using BasisSet::Gaussian::EngineChoice;
    const RunOptions hf{.model=Model::HF, .seed=ChargeDensity::SeedStrategy::CoreGuess, .molecule={.basis="dzvp", .engine=Engine::LibCint}};
    RunOptions fitted=hf; fitted.coulomb.auxBasis="A2_coul";
    auto refused=[](const RunOptions& o, const std::string& reason)
    {
        const auto r=MoleculeSetup::Admit(Water(), o);
        ASSERT_FALSE(r) << reason;
        EXPECT_EQ(r.Error().policy, "IntegralEngines") << r.Error().reason;
        EXPECT_NE(r.Error().reason.find(reason), std::string::npos) << r.Error().reason;
    };
    RunOptions pseudized=hf; pseudized.pp="gth-lda-valence"; pseudized.molecule.basis="dzvp_molopt_gth";
    RunOptions wrong=hf; wrong.molecule.engine=EngineChoice(Engine::MnD, {{PointCoulomb,Engine::LibCint}});
    refused(wrong, "that engine computes no point-charge Coulomb integrals");
    RunOptions analytic{.model=Model::LDA, .molecule={.basis="dzvp", .engine=Engine::LibCint}};
    analytic.coulomb.fit=Hamiltonian::CoulombFit::Delta; analytic.coulomb.solver=Hamiltonian::CoulombSolver::Analytic;
    refused(analytic, "needs the point-charge Coulomb integrals");
    refused(analytic, "basis.engine stated");
    analytic.molecule.engine.reset();   // the default engine has none either: the message says whose choice it was, and the fix
    refused(analytic, "no basis.engine stated, so the default");
    refused(analytic, "please state basis.engine MnD");
    analytic.molecule.engine={kMoleculeDefaultEngine, {{PointCoulomb,Engine::MnD}}};
    EXPECT_TRUE(MoleculeSetup::Admit(Water(), analytic)) << "our engine for that group alone is enough";

    auto engines=[](const std::string& run, const RunOptions& o)
    {
        qchem::report::Begin(run);
        const auto s=MoleculeSetup::Admit(Water(), o);
        const auto rows=policy::Rows(qchem::report::CurrentRunReport(), "IntegralEngines");
        qchem::report::End();
        EXPECT_TRUE(s) << (s ? "" : s.Error().reason);
        return rows.size()==1 ? rows.front().at("decided").get<std::string>() : std::string("not one row");
    };
    EXPECT_EQ(engines("IntegralEngines libcint", hf), "libcint: one-electron, four-centre");
    EXPECT_EQ(engines("IntegralEngines libcint fitted", fitted), "libcint: one-electron, two-centre Coulomb, three-centre, four-centre");
    EXPECT_EQ(engines("IntegralEngines libcint pseudopotential", pseudized), "libcint: one-electron, four-centre, pseudopotential");
    RunOptions ours=fitted; ours.molecule.engine=Engine::MnD;
    EXPECT_EQ(engines("IntegralEngines MnD", ours), "McMurchie-Davidson: one-electron, two-centre Coulomb, three-centre, four-centre") << "the groups the run uses, no others";

    // Several engines: each with its groups.
    ours.molecule.engine=EngineChoice(Engine::MnD, {{FourCentre,Engine::LibCint}});
    EXPECT_EQ(engines("IntegralEngines mixed", ours), "McMurchie-Davidson: one-electron, two-centre Coulomb, three-centre; libcint: four-centre");

    // The row says whether the engine was stated or is the default.
    auto reason=[](const RunOptions& o)
    {
        qchem::report::Begin("IntegralEngines origin");
        const auto s=MoleculeSetup::Admit(Water(), o);
        const auto rows=policy::Rows(qchem::report::CurrentRunReport(), "IntegralEngines");
        qchem::report::End();
        EXPECT_TRUE(s && rows.size()==1);
        return rows.empty() ? std::string() : rows.front().at("reason").get<std::string>();
    };
    RunOptions unstated=hf; unstated.molecule.engine.reset();
    EXPECT_TRUE(reason(unstated).starts_with("no basis.engine stated, so the default")) << reason(unstated);
    EXPECT_TRUE(reason(hf).starts_with("basis.engine stated")) << reason(hf);
    EXPECT_EQ(engines("IntegralEngines default", unstated), "libcint: one-electron, four-centre");
}

// ...and so is a contraction longer than an engine takes, before any integral is made.
TEST(MoleculeSetup, AContractionLongerThanTheEngineTakesIsRefusedAtSetup)
{
    const qchem::testsupport::ScratchDir scratch;
    const std::string file=scratch.File("long.bsd");
    auto writeBasis=[&file](size_t primitives)
    {
        std::ofstream f(file);
        f << "long\nKIND all-electron\n\n!\nBASIS=\"long\"\n";
        for (const char* element : {"H", "O"})
        {
            f << " " << element << "   0\n S   " << primitives << "  1.00\n";
            for (size_t i=0;i<primitives;i++) f << "      " << 0.1*std::pow(1.15,double(i)) << "      1.0\n";
            f << " ****\n";
        }
    };
    const RunOptions o{.model=Model::HF, .seed=ChargeDensity::SeedStrategy::CoreGuess, .molecule={.basis="long", .basisFile=file}};
    writeBasis(64);
    { const auto r=MoleculeSetup::Admit(Water(), o); EXPECT_TRUE(r) << (r ? "" : r.Error().reason); }
    writeBasis(65);
    const auto r=MoleculeSetup::Admit(Water(), o);
    ASSERT_FALSE(r);
    EXPECT_EQ(r.Error().policy, "IntegralEngines");
    for (const char* part : {"65 primitives", "takes 64", "please state basis.engine MnD"})
        EXPECT_NE(r.Error().reason.find(part), std::string::npos) << part << " | " << r.Error().reason;
    RunOptions ours=o; ours.molecule.engine=Engine::MnD;
    { const auto a=MoleculeSetup::Admit(Water(), ours); EXPECT_TRUE(a) << "our engine has no such limit" << (a ? "" : a.Error().reason); }
}
