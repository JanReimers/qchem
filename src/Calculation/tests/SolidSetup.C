// File: Calculation/tests/SolidSetup.C  The periodic RUN SETUP (doc/CalcNetworkReview.md §7, step 6): its basis recipe
// freezes the vet-stage trim at the reference geometry, and checks the basis's pseudopotential provenance with no deck.
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
import qchem.SolidCalculation;
import qchem.Constants;   // π
import qchem.SCFAccelerator.Factory;   // SCFAccelerators::Type (the fitted-potential cell refuses GDM / the Ladder)
import qchem.SCFParams;
import qchem.Lattice_3D;
import qchem.Structure;
import qchem.UnitCell;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.BasisSet.Lattice.BasisSet;   // VetStageTrim, LMultipletTrim
import qchem.Types;
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;   // GaussianSharpness::Tolerances (what the built basis computes at)
import qchem.BasisSet.Gaussian.Lattice.RasterLadder;   // ExponentAtCutoff, kResolutionEps: alpha_min off the basis, as the setup reads it
import qchem.Materials;   // Si_diamond (the xc.rho policy case)
import qchem.Mesh;        // UnitCellKind
import qchem.Mesh.XCPolicy;   // BeckeXCParams
import qchem.Reporting;   // the policy rows the setup files
import qchem.Policy;                            // policy::Rows: a run's policy rows, wherever they fired
import qchem.ChargeDensity.Seed;   // SeedStrategy (the Auto seed rule)
import qchem.SeedPolicy;           // ResolveSeed (the Auto rule's uncovered branch, on a stated coverage)
import qchem.MeshFactory;   // MakeMeshMaker (a GPW basis demands its cell's mesh maker, V-MESH-FACTORY §4.4)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
using BasisSet::Gaussian::BasisSetData;
using BasisSet::Gaussian::LMultipletTrim;

namespace
{
//! Two Na in a cubic cell of edge \a a: compressed (a = 5) their diffuse s/p are near-dependent, so the vet loop trims.
UnitCell TwoNa(double a)
{
    UnitCell cell(a);
    cell.AddAtom(11,{0.0,0.0,0.0});
    cell.AddAtom(11,{0.5,0.5,0.5});
    return cell;
}
const RunOptions kNa2{.Nelec=2, .pp="gth-lda-valence", .orthoTol=1e-4};
} // namespace

TEST(SolidSetup, ARecipeFreezesTheTrimTheVetLoopDecides)
{
    UnitCell cell=TwoNa(5.0);
    Lattice_3D lat(cell, ivec3_t(2,2,2));
    const auto setup=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA, .autoTrim=true}, kNa2);
    ASSERT_TRUE(setup->recipe);
    EXPECT_FALSE(setup->recipe->autoTrim) << "the vet loop runs ONCE, at the reference geometry; the recipe keeps its decision";
    // The deck's twin: the same loop, run by hand on the same cell.
    auto make=[&](const LMultipletTrim& t){ return std::shared_ptr<const BasisSet::Real_BS>(BasisSet::Gaussian::Factory(
        BasisSetData::VALENCE_LOWQ_VA, &cell, BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian, t)); };
    const auto twin=BasisSet::Lattice::VetStageTrim(lat, MakeMeshMaker(lat.GetUnitCell()), make, {}, kNa2.orthoTol);
    ASSERT_FALSE(twin.trim.empty()) << "the compressed cell must be near-dependent, or this test tests nothing";
    const LMultipletTrim& frozen=setup->recipe->trim;
    ASSERT_EQ(frozen.removed.size(), twin.trim.removed.size());
    for (const auto& s : twin.trim.removed)
        EXPECT_TRUE(frozen.Removes(s.Z, s.l, s.exponents, 0)) << "Z=" << s.Z << " l=" << s.l;
    EXPECT_EQ(setup->mol->GetNumFunctions(), twin.mol->GetNumFunctions());
    // Rebuilt from the frozen recipe -- what a geometry step does -- the basis is the trimmed one, with no second vet.
    EXPECT_EQ(setup->recipe->Make(*setup->structure, setup->lattice.GetUnitCell(), *setup->pp)->GetNumFunctions(), twin.mol->GetNumFunctions());
}

// THE CONTRACTION WHAT-IF measures as the vet stage does (one metric): the trim autoTrim froze, asked of the UNTRIMMED basis's Contraction table,
// gives the vet stage's own verdict -- its lambda_min AFTER, at the same k, and no AO drop at its orthoTol; with every Contraction kept, its
// lambda_min BEFORE and drops.  The table's autoTrim reference is the same trim, and its record is filed one level in.
TEST(SolidSetup, TheContractionWhatIfMeasuresTheFrozenTrimAsTheVetStageDid)
{
    UnitCell cell=TwoNa(5.0);
    Lattice_3D lat(cell, ivec3_t(2,2,2));
    const report::Run run("shell what-if");
    const auto setup=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA, .autoTrim=true}, kNa2);
    const auto vet=report::CurrentRunReport().at("basisTrim");   // a COPY: the scopes below grow the run document
    ASSERT_FALSE(setup->recipe->trim.empty()) << "the compressed cell must be near-dependent, or this test tests nothing";
    const auto table=setup->MakeContractionConditioning();
    const auto kept=table->KeptBy(setup->recipe->trim);
    BasisSet::Lattice::ContractionConditioning::Answer trimmed, untrimmed;
    { const report::Scope s("trimmed");   trimmed  =table->Analyze(kept, kNa2.orthoTol); }
    { const report::Scope s("untrimmed"); untrimmed=table->Analyze(std::vector<bool>(table->Contractions().size(), true), kNa2.orthoTol); }
    const double after=vet.at("lambdaMinAfter"), before=vet.at("lambdaMinBefore");
    // eigenvalue roundoff is eps*||S|| (||S|| ~ 1 here), not relative to lambda_min: an ABSOLUTE tolerance
    EXPECT_NEAR(trimmed.lambdaMin, after, 1e-12) << "deleting rows/columns of S IS the trimmed basis's overlap";
    EXPECT_EQ(trimmed.worstK, vet.at("lambdaMinAfterAt").get<std::string>());
    EXPECT_TRUE(trimmed.Healthy()) << "the vet stage stopped where no k-block drops an AO at its orthoTol";
    EXPECT_NEAR(untrimmed.lambdaMin, before, 1e-12);
    EXPECT_FALSE(untrimmed.Healthy());
    EXPECT_EQ(table->KeptBy(setup->MakeVetTrim(kNa2.orthoTol)), kept) << "the reference trim is the loop Resolve ran";
    double share=0.0; for (double p : trimmed.participation) share+=p;
    EXPECT_NEAR(share, 1.0, 1e-10) << "the near-null space is shared out over the kept Contractions";
    const auto rec=report::CurrentRunReport().at("trimmed");
    EXPECT_EQ(rec.at("contractions").size(), table->Contractions().size());
    EXPECT_EQ(rec.at("blocks").size(), trimmed.blocks.size());
    EXPECT_TRUE(rec.at("healthy").get<bool>());
}

TEST(SolidSetup, TheContractionWhatIfNeedsARecipe)
{
    UnitCell cell=TwoNa(5.0);
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    std::shared_ptr<const BasisSet::Real_BS> mol(BasisSet::Gaussian::Factory(BasisSetData::VALENCE_LOWQ_VA, &cell,
        BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian, LMultipletTrim{}));
    const auto setup=SolidSetup::Resolve(lat, mol, kNa2);
    EXPECT_THROW(setup->MakeContractionConditioning(), std::invalid_argument) << "a pre-built basis has no recipe to clear the trim of";
    EXPECT_THROW(setup->MakeVetTrim(1e-4), std::invalid_argument);
}

// The vet stage and the what-if build their Bloch blocks over a basis the recipe made at the RUN's pair-loop tolerances, so they
// must ask for those same tolerances: a stated screenEps once made every autoTrim deck throw GPW_Evaluator's mismatch (2026-11-11).
TEST(SolidSetup, AnAutoTrimAtStatedPairLoopTolerancesResolves)
{
    UnitCell cell=TwoNa(5.0);
    Lattice_3D lat(cell, ivec3_t(2,2,2));
    RunOptions o=kNa2;
    o.solid.tolerances.screenEps=1e-13;
    const auto setup=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA, .autoTrim=true}, o);
    EXPECT_FALSE(setup->recipe->trim.empty());
    EXPECT_FALSE(setup->MakeContractionConditioning()->Contractions().empty());
    EXPECT_EQ(setup->MakeVetTrim(o.orthoTol).removed.size(), setup->recipe->trim.removed.size());
}

// A TRIM MAY NOT EMPTY A CHANNEL THE ATOM OCCUPIES (OpenWork "autoTrim REMOVES AN OCCUPIED CHANNEL": LiCoO2 on TZV2P-MOLOPT lost every Li s
// function under Li q3, 1s^2 2s^1, and its energy moved 4 Ha with no word).  The smallest cell that shows it: ONE Li (bcc).  The four s
// Contractions of its TZV2P block share one exponent set, so the vet loop's first s cut takes them all.
TEST(SolidSetup, AnAutoTrimThatEmptiesAnOccupiedChannelIsRefused)
{
    const double h=3.3;   // bohr, half the bcc cube edge
    UnitCell cell(Matrix3D<double>(-h,h,h, h,-h,h, h,h,-h));
    cell.AddAtom(3,{0.0,0.0,0.0});
    Lattice_3D lat(cell, ivec3_t(2,2,2));
    const RunOptions o{.Nelec=3, .model=Hamiltonian::Model::PBE, .pp="gth-pbe-valence", .orthoTol=1e-3};
    const GaussianBasisRecipe tzv2p{.file="tzv2p_molopt_pbe.bsd", .autoTrim=true, .angular=BasisSet::Gaussian::Angular::Spherical};
    std::string why;
    try { SolidSetup::Resolve(lat, tzv2p, o); }
    catch (const policy::Refused& r) { why=r.what(); EXPECT_EQ(r.Name(), "BasisTrim"); }
    ASSERT_FALSE(why.empty()) << "the trim left Li with no s function, and the setup accepted it";
    for (const char* s : {"every s function of Li", "1s^2 2s^1", "-- To fix this, please state"})
        EXPECT_NE(why.find(s), std::string::npos) << s << " missing in: " << why;
}

//! The STATED trim is held to the same rule, and only to it: Na q1 occupies 3s, so its p may go whole; one s function left is enough.
TEST(SolidSetup, AStatedTrimMayEmptyOnlyAnUnoccupiedChannel)
{
    Lattice_3D lat(TwoNa(8.0), ivec3_t(1,1,1));
    const GaussianBasisRecipe written{.data=BasisSetData::VALENCE_LOWQ_VA};
    const auto all=SolidSetup::Resolve(lat, written, kNa2)->MakeContractionConditioning()->Contractions();
    LMultipletTrim everyS, allButOneS, everyP;
    for (const auto& c : all) (c.l==0 ? everyS : everyP).removed.push_back({c.Z, c.l, c.exponents});
    allButOneS.removed.assign(everyS.removed.begin()+1, everyS.removed.end());
    ASSERT_GT(everyS.removed.size(), 1u);
    ASSERT_FALSE(everyP.empty());
    auto resolve=[&](const LMultipletTrim& t){ GaussianBasisRecipe r=written; r.trim=t; return SolidSetup::Resolve(lat, r, kNa2); };
    EXPECT_THROW(resolve(everyS), policy::Refused);
    EXPECT_NO_THROW(resolve(allButOneS));
    EXPECT_NO_THROW(resolve(everyP));
}

TEST(SolidSetup, AnAutoTrimWithNoOrthoTolIsRefused)
{
    Lattice_3D lat(TwoNa(5.0), ivec3_t(2,2,2));
    RunOptions o=kNa2; o.orthoTol=0.0;
    EXPECT_THROW(SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA, .autoTrim=true}, o), std::invalid_argument)
        << "at orthoTol 0 it would drop nothing, silently";
}

TEST(SolidSetup, TheRungGateCalibrationReachesTheLadderTolerances)
{
    Lattice_3D lat(TwoNa(5.0), ivec3_t(1,1,1));
    RunOptions o=kNa2;
    const GaussianBasisRecipe recipe{.data=BasisSetData::VALENCE_LOWQ_VA};
    EXPECT_EQ(SolidSetup::Resolve(lat, recipe, o)->opts.solid.tolerances.rungGateC, BasisSet::Gaussian::kRungGateC);
    o.solid.accuracyCalibration.rungGateC=6.0;
    EXPECT_EQ(SolidSetup::Resolve(lat, recipe, o)->opts.solid.tolerances.rungGateC, 6.0);
}

// The pair rule's stiffness (V-BS-RASTER step 2) is ONE value read twice: the ladder's tolerances and the basis's own pair->level
// assignment.  A stated calibration must reach BOTH -- the basis is built before Decide derives the run's tolerances, and a basis bound
// with the default would make the GPW evaluator refuse the run (it checks the two agree).
TEST(SolidSetup, TheRelCutoffSafetyCalibrationReachesTheLadderAndTheBasis)
{
    Lattice_3D lat(TwoNa(5.0), ivec3_t(1,1,1));
    RunOptions o=kNa2;
    const GaussianBasisRecipe recipe{.data=BasisSetData::VALENCE_LOWQ_VA};
    auto bound=[](const SolidSetup& s)
    {
        for (auto ibs : s.mol->Iterate<BasisSet::Real_OIBS>())
            if (const auto* g=dynamic_cast<const BasisSet::Gaussian::GaussianSharpness*>(ibs)) return g->Tolerances().relCutoffSafety;
        return -1.0;
    };
    const auto d=SolidSetup::Resolve(lat, recipe, o);
    EXPECT_EQ(d->opts.solid.tolerances.relCutoffSafety, BasisSet::Gaussian::kRelCutoffSafety);
    EXPECT_EQ(bound(*d), BasisSet::Gaussian::kRelCutoffSafety);
    o.solid.accuracyCalibration.relCutoffSafety=3.0;
    const auto s=SolidSetup::Resolve(lat, recipe, o);
    EXPECT_EQ(s->opts.solid.tolerances.relCutoffSafety, 3.0) << "the ladder's";
    EXPECT_EQ(bound(*s), 3.0) << "the basis's pair rule";
    o.solid.accuracyCalibration.relCutoffSafety=0.0;
    EXPECT_THROW(SolidSetup::Resolve(lat, recipe, o), std::invalid_argument) << "a stiffness is > 0";
}

TEST(SolidSetup, APreBuiltBasisHasNoRecipe)
{
    UnitCell cell=TwoNa(20.0);
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    std::shared_ptr<const BasisSet::Real_BS> mol(BasisSet::Gaussian::Factory(BasisSetData::VALENCE_LOWQ_VA, &cell));
    const auto setup=SolidSetup::Resolve(lat, mol, kNa2);
    EXPECT_FALSE(setup->recipe) << "a caller-built basis cannot be rebuilt at moved atoms";
    EXPECT_EQ(setup->mol, mol);
}

// THE IMAGE-TAIL SCREEN reaches the basis (lane S 2026-12-14).  Its first cut derived tau in Decide, AFTER the recipe had built the basis
// with the options' undervived 0: every recipe run reported "image tail <= 2e-05" and kept the pointwise floor, and the short sweep read
// 0 movers.  So: a recipe setup with a target binds eps/eta (every block's screen reach > 0, the frozen recipe carries it for every later
// geometry), a pre-built basis keeps its floor and says so, and a run that STATES a screen on a pre-built basis is refused.
TEST(SolidSetup, ARecipeBindsTheEpsDerivedImageTailScreenAndAPreBuiltBasisKeepsItsFloor)
{
    UnitCell cell=TwoNa(20.0);
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    RunOptions o=kNa2; o.accuracy.eps=1e-5;
    auto screenReach=[](const BasisSet::Real_BS& bs)
    {
        double r=-1.0;
        for (auto ibs : bs.Iterate<BasisSet::Real_OIBS>())
            if (auto* c=dynamic_cast<const BasisSet::Gaussian::LatticeCollocation*>(ibs)) r=std::max(r, c->ImageScreenReach());
        return r;
    };
    const auto setup=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA}, o);
    ASSERT_TRUE(setup->recipe);
    // η_tail,E(alpha_min, Γ): an untrimmed recipe's run basis is the file as written, the basis the setup reads alpha_min off; a 1x1x1 mesh is Γ only.
    const double resEps=BasisSet::Gaussian::GpwRasterLadder::kResolutionEps;
    const double alphaMin=BasisSet::Gaussian::ExponentAtCutoff(setup->mol->MakeResolution(resEps).coarseCutoff, resEps);
    const double tau=GridAccuracyOf(o).ImageTailEps(BasisSet::Gaussian::ErrorMeasure::Energy, {.alphaMin=alphaMin, .gammaOnly=true});
    ASSERT_GT(tau, 0.0);
    EXPECT_EQ(setup->opts.solid.tolerances.imageTailEps, tau) << "eps / eta_tail,E: a setup resolves for an energy client";
    EXPECT_EQ(setup->recipe->tolerances.imageTailEps, tau) << "frozen with the recipe, so every geometry's basis binds it";
    EXPECT_GT(screenReach(*setup->mol), 0.0) << "the run's basis was built and NOT bound to the screen it reports";
    EXPECT_GT(screenReach(*setup->recipe->Make(*setup->structure, setup->lattice.GetUnitCell(), *setup->pp)), 0.0);

    std::shared_ptr<const BasisSet::Real_BS> mol(BasisSet::Gaussian::Factory(BasisSetData::VALENCE_LOWQ_VA, &cell));
    const auto pre=SolidSetup::Resolve(lat, mol, o);
    EXPECT_EQ(pre->opts.solid.tolerances.imageTailEps, 0.0) << "a pre-built basis cannot be bound: the run keeps the floor it was built with";
    EXPECT_EQ(screenReach(*pre->mol), 0.0);
    RunOptions stated=o; stated.solid.tolerances.imageTailEps=1e-6;
    EXPECT_THROW((void)SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, stated)), std::invalid_argument)
        << "a screen stated on a pre-built basis would be reported and not applied";
}

// η_tail,E < η_tail,H (user 2026-12-14: "I thought η_E < η_H in order to account for the much tougher max|ΔH_ij| ≤ ε. condition."): an ENERGY run
// keeps the setup's eps / η_tail,E(alpha_min, Γ), a run whose client consumes MATRIX ELEMENTS (a geometry point) re-binds eps / η_tail,H(alpha_min) on its
// recipe and its basis, with a longer reach; a stated screen is the user's and neither client moves it.
TEST(SolidSetup, AMatrixElementClientBindsEpsOverEtaHAndAnEnergyRunKeepsEpsOverEtaE)
{
    UnitCell cell=TwoNa(10.0);   // small enough that the x_delta law sits above the Γ-only energy cover: the client re-binds
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    RunOptions o=kNa2; o.accuracy.eps=1e-5;
    const auto g=GridAccuracyOf(o);
    // η_tail,H is a formula in the basis's most diffuse exponent (user ruling 2026-12-15): read alpha_min off the run's basis as the setup does.
    const auto setup0=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA}, o);
    const double resEps=BasisSet::Gaussian::GpwRasterLadder::kResolutionEps;
    const double alphaMin=BasisSet::Gaussian::ExponentAtCutoff(setup0->mol->MakeResolution(resEps).coarseCutoff, resEps);
    ASSERT_GT(alphaMin, 0.0);
    // The cell is a bcc Na lattice at a = 10 bohr (void / nearest neighbour 0.65): FILLED; its centred-cell circumradius is a sqrt(3)/2.
    // (delta as the corners give it, so the comparisons below are equal to roundoff: EXPECT_DOUBLE_EQ)
    const BasisSet::Gaussian::ImageTailInputs in{.alphaMin=alphaMin, .cellRadius=5.0*std::sqrt(3.0), .gammaOnly=true,
                                                 .regime=BasisSet::Gaussian::ImageTailRegime::FilledCell};
    const double etaH=g.cal.EtaTailMatrix(in), etaE=g.cal.EtaTailEnergy(alphaMin, /*gammaOnly=*/true);
    EXPECT_DOUBLE_EQ(etaH, g.cal.etaTailMatrixCoef*std::pow(std::max(in.XDelta(), g.cal.etaTailMatrixXMin), -g.cal.etaTailMatrixPower));
    EXPECT_DOUBLE_EQ(etaE, g.cal.etaTailEnergyCoef*std::pow(alphaMin, -g.cal.etaTailEnergyPower)*g.cal.etaTailEnergyGammaFactor);
    ASSERT_LT(etaE, etaH) << "at this cell the per-element measure is the tougher one, so the geometry client re-binds";
    // A geometry client must still meet the energy gate, so it takes the larger (tau = eps / max): never screened looser than an energy run.
    const double etaGeometry=std::max(etaH, etaE);
    EXPECT_GE(g.cal.ImageTailEta(BasisSet::Gaussian::ErrorMeasure::MatrixElements, {.alphaMin=alphaMin, .cellRadius=50.0, .gammaOnly=true}), etaE)
        << "a cell so large that the x_delta law falls under the energy cover keeps the energy screen";
    const double tauE=g.ImageTailEps(BasisSet::Gaussian::ErrorMeasure::Energy, in), tauH=g.ImageTailEps(BasisSet::Gaussian::ErrorMeasure::MatrixElements, in);
    EXPECT_DOUBLE_EQ(tauE, g.eps/etaE);
    EXPECT_DOUBLE_EQ(tauH, g.eps/etaGeometry);
    EXPECT_LE(tauH, tauE) << "a client that consumes matrix elements is never screened looser than an energy run";
    auto screenReach=[](const BasisSet::Real_BS& bs)
    {
        double r=-1.0;
        for (auto ibs : bs.Iterate<BasisSet::Real_OIBS>())
            if (auto* c=dynamic_cast<const BasisSet::Gaussian::LatticeCollocation*>(ibs)) r=std::max(r, c->ImageScreenReach());
        return r;
    };
    const auto setup=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA}, o);
    EXPECT_EQ(setup->opts.solid.tolerances.imageTailEps, tauE);
    EXPECT_FALSE(setup->ForClient(ClientConsumes::Energy)) << "already the energy client's screen: nothing to re-bind";
    const auto h=setup->ForClient(ClientConsumes::MatrixElements);
    ASSERT_TRUE(h);
    EXPECT_DOUBLE_EQ(h->opts.solid.tolerances.imageTailEps, tauH);
    EXPECT_DOUBLE_EQ(h->opts.solid.tolerances.imageTailEta, etaGeometry) << "the report names the calibration it used";
    EXPECT_DOUBLE_EQ(h->recipe->tolerances.imageTailEps, tauH) << "frozen with the recipe: every later geometry's basis binds it";
    EXPECT_GT(screenReach(*h->mol), screenReach(*setup->mol)) << "a tighter screen keeps more images";
    EXPECT_FALSE(h->ForClient(ClientConsumes::MatrixElements)) << "a re-bound setup is a fixed point";
    // THROUGH THE FACADE'S TWO DOORS: Prepare is an energy run, PrepareGeometryPoint a matrix-element client.  The rasters are stated
    // (a rigorous calibration) so each run's setup is final before any SCF (SizedSetup answers; an unconverged pilot's would not).
    RunOptions oR=o; oR.solid.accuracyCalibration.eta=BasisSet::Gaussian::AccuracyCalibration{};
    const auto setupR=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA}, oR);
    ASSERT_TRUE(setupR->rastersResolved);
    const auto energy=SolidCalculation::Prepare(setupR).TakeValue();
    const auto geometry=SolidCalculation::PrepareGeometryPoint(setupR).TakeValue();
    EXPECT_EQ(energy->Consumes(), ClientConsumes::Energy);
    EXPECT_EQ(geometry->Consumes(), ClientConsumes::MatrixElements);
    EXPECT_EQ(energy->SizedSetup()->opts.solid.tolerances.imageTailEps, tauE) << "an energy run keeps 2 eps";
    EXPECT_DOUBLE_EQ(geometry->SizedSetup()->opts.solid.tolerances.imageTailEps, tauH) << "a geometry run takes eps / eta_tail,H";
    EXPECT_GT(screenReach(*geometry->SizedSetup()->mol), screenReach(*setup->mol)) << "the geometry run built its basis at that screen";
    // A STATED screen is the user's: no client re-binds it.
    RunOptions stated=oR; stated.solid.tolerances.imageTailEps=3e-6;
    const auto s=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA}, stated);
    const auto sH=s->ForClient(ClientConsumes::MatrixElements);   // the pair routing is still derived: it re-binds, the screen does not
    EXPECT_EQ((sH ? sH : s)->opts.solid.tolerances.imageTailEps, 3e-6);
    EXPECT_EQ(SolidCalculation::PrepareGeometryPoint(s).TakeValue()->SizedSetup()->opts.solid.tolerances.imageTailEps, 3e-6);
}

// POLICY PairRoutingEps (user ruling 2026-12-12, the alpha_max rule): with an accuracy target the pair routing is eps / eta(alpha_max), eta the
// measured envelope law for what the client consumes, alpha_max the basis file's steepest primitive; an energy run resolves eta_E, a geometry
// client re-binds to eta_H (never looser: it also consumes its energy); a stated value, or no target, is never re-derived.
TEST(SolidSetup, PairRoutingIsDerivedFromTheTargetOverTheAlphaMaxLawPerClient)
{
    RunOptions o=kNa2; o.accuracy.eps=1e-5;
    Lattice_3D lat(TwoNa(10.0), ivec3_t(1,1,1));
    const BasisSet::Gaussian::GridAccuracy g=GridAccuracyOf(o);
    const auto setup=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA}, o);
    const auto& t=setup->opts.solid.tolerances;
    ASSERT_TRUE(t.PairRoutingEpsDerived());
    const double alphaMax=t.pairRoutingAlphaMax;
    ASSERT_GT(alphaMax, 0.0);
    EXPECT_DOUBLE_EQ(t.pairRoutingEps, g.eps/g.cal.PairRoutingEta(BasisSet::Gaussian::ErrorMeasure::Energy, alphaMax));
    EXPECT_EQ(t.pairRoutingEpsRigorous, g.eps) << "the rigorous per-pair map is the identity; eta carries the rest";
    EXPECT_EQ(setup->recipe->tolerances.pairRoutingEps, t.pairRoutingEps) << "the recipe binds it on every build";
    EXPECT_FALSE(setup->ForClient(ClientConsumes::Energy)) << "already the energy client's: nothing to re-bind";
    const auto h=setup->ForClient(ClientConsumes::MatrixElements);
    ASSERT_TRUE(h);
    const double etaH=g.cal.PairRoutingEta(BasisSet::Gaussian::ErrorMeasure::MatrixElements, alphaMax);
    EXPECT_GE(etaH, g.cal.PairRoutingEta(BasisSet::Gaussian::ErrorMeasure::Energy, alphaMax)) << "a geometry client is never routed looser than an energy run";
    EXPECT_DOUBLE_EQ(h->opts.solid.tolerances.pairRoutingEps, g.eps/etaH);
    EXPECT_DOUBLE_EQ(h->recipe->tolerances.pairRoutingEps, g.eps/etaH) << "frozen with the recipe: every later geometry's basis binds it";
    EXPECT_LT(h->opts.solid.tolerances.pairRoutingEps, t.pairRoutingEps);
    EXPECT_FALSE(h->ForClient(ClientConsumes::MatrixElements)) << "a re-bound setup is a fixed point";
    // STATED wins, for every client.
    RunOptions stated=o; stated.solid.tolerances.pairRoutingEps=3e-9;
    const auto s=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA}, stated);
    EXPECT_EQ(s->opts.solid.tolerances.pairRoutingEps, 3e-9);
    const auto sH=s->ForClient(ClientConsumes::MatrixElements);   // the image-tail screen is still derived: it re-binds, the routing does not
    EXPECT_EQ((sH ? sH : s)->opts.solid.tolerances.pairRoutingEps, 3e-9);
    // NO TARGET: nothing derived, the calibration kPairRoutingEps is what the pairs are routed at.
    RunOptions none=kNa2; none.accuracy.eps=0.0; none.solid.densityEcut=20.0;   // accuracy 0 states its density ball
    const auto n=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA}, none);
    EXPECT_EQ(n->opts.solid.tolerances.pairRoutingEps, 0.0);
    EXPECT_EQ(BasisSet::Gaussian::PairRoutingEps(n->opts.solid.tolerances), BasisSet::Gaussian::kPairRoutingEps);
    EXPECT_FALSE(n->ForClient(ClientConsumes::MatrixElements));
}

// THE REGIME SELECTOR (policy ImageTailScreen, kVacuumCellVoidRatio): the same two Na atoms in a 12-bohr box, as a bcc lattice (void / nearest
// neighbour 0.65) and as a 2.4-bohr dimer (ratio ~4), read the FILLED and the VACUUM η_tail,H curves -- off the structure alone.
TEST(SolidSetup, AMoleculeInABoxReadsTheVacuumEtaTailHCurveAndACrystalTheFilledOne)
{
    using BasisSet::Gaussian::ImageTailRegime;
    RunOptions o=kNa2; o.accuracy.eps=1e-5;
    const double resEps=BasisSet::Gaussian::GpwRasterLadder::kResolutionEps;
    auto etaH=[&](const UnitCell& cell)
    {
        Lattice_3D lat(cell, ivec3_t(1,1,1));
        const auto setup=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA}, o);
        const double alphaMin=BasisSet::Gaussian::ExponentAtCutoff(setup->mol->MakeResolution(resEps).coarseCutoff, resEps);
        const auto h=setup->ForClient(ClientConsumes::MatrixElements);
        return std::pair{(h ? h : setup)->opts.solid.tolerances.imageTailEta, alphaMin};
    };
    UnitCell dimer(12.0); dimer.AddAtom(11,{0.4,0.5,0.5}); dimer.AddAtom(11,{0.6,0.5,0.5});
    const auto [crystal, aC]=etaH(TwoNa(12.0));
    const auto [molecule, aM]=etaH(dimer);
    const BasisSet::Gaussian::GridAccuracy g=GridAccuracyOf(o);
    const double delta=6.0*std::sqrt(3.0);
    EXPECT_DOUBLE_EQ(crystal, g.cal.ImageTailEta(BasisSet::Gaussian::ErrorMeasure::MatrixElements, {.alphaMin=aC, .cellRadius=delta, .gammaOnly=true, .regime=ImageTailRegime::FilledCell}));
    EXPECT_DOUBLE_EQ(molecule, g.cal.ImageTailEta(BasisSet::Gaussian::ErrorMeasure::MatrixElements, {.alphaMin=aM, .cellRadius=delta, .gammaOnly=true, .regime=ImageTailRegime::VacuumCell}));
    EXPECT_NE(crystal, molecule) << "the two regimes read different curves here (both above the Γ-only energy cover)";
}

// η_tail,H(x_delta, regime) (user ruling 2026-12-15 on doc/Records/ImageTailEtaStudy.md §9.7: "I am thinking for now we should treat molecules in
// big boxes separately"): each regime's curve COVERS every point of its own survey (η_H = max over tau of max|ΔH_xc,ij|/tau at a fixed D; the
// record's §9.8 table, x_delta = delta sqrt(alpha_min) and η_H as measured), a more diffuse basis or a smaller cell gets the tighter screen, a
// stated constant replaces both, and asking without alpha_min or delta is a broken invariant.
TEST(SolidSetup, EtaTailHFormulaCoversEachRegimesMeasuredSurveyAndAStatedConstantReplacesIt)
{
    using BasisSet::Gaussian::ImageTailRegime;
    const BasisSet::Gaussian::GridCalibration g;
    auto eta=[&](double xDelta, ImageTailRegime r)   // x_delta enters only as delta sqrt(alpha_min): take alpha_min = 1
    {return g.EtaTailMatrix({.alphaMin=1.0, .cellRadius=xDelta, .regime=r});};
    const std::vector<std::pair<double,double>> filled{   // {x_delta, measured η_H}: 16 crystals, supercells included
        {0.94,1.84}, {1.58,0.47}, {1.93,0.61}, {2.05,0.83}, {2.10,0.49}, {2.13,0.69}, {2.39,0.89}, {3.34,0.50}, {3.55,0.12}, {3.74,0.17},
        {4.20,0.27}, {4.60,0.21}, {4.81,0.072}, {5.98,0.079}, {7.11,0.061}, {7.48,0.079}};
    const std::vector<std::pair<double,double>> vacuum{   // molecules in boxes: H2O 12 / 16 bohr, F2, N2, O2 triplet and unpolarised
        {1.53,0.76}, {2.04,0.60}, {7.27,0.23}, {7.59,0.15}, {8.66,0.24}, {8.66,0.23}};
    for (const auto& [x, measured] : filled)
        EXPECT_GE(eta(x, ImageTailRegime::FilledCell), measured) << "FILLED x_delta " << x << ": the calibration must cover what was delivered";
    for (const auto& [x, measured] : vacuum)
        EXPECT_GE(eta(x, ImageTailRegime::VacuumCell), measured) << "VACUUM x_delta " << x << ": the calibration must cover what was delivered";
    EXPECT_GT(eta(1.0, ImageTailRegime::FilledCell), eta(5.0, ImageTailRegime::FilledCell)) << "a larger slack gets the tighter screen";
    EXPECT_EQ(eta(0.3, ImageTailRegime::FilledCell), eta(g.etaTailMatrixXMin, ImageTailRegime::FilledCell))
        << "held flat below the measured range: never looser than anything measured";
    EXPECT_GT(eta(8.0, ImageTailRegime::VacuumCell), eta(8.0, ImageTailRegime::FilledCell))
        << "a molecule in a box delivered more per tau than a crystal at the same slack: read as FILLED it gets the tighter (safe) curve";
    EXPECT_THROW((void)g.EtaTailMatrix({.alphaMin=0.1}), std::invalid_argument) << "no delta";
    EXPECT_THROW((void)g.EtaTailMatrix({.cellRadius=5.0}), std::invalid_argument) << "no alpha_min";
    BasisSet::Gaussian::GridCalibration stated; stated.etaTailMatrix=1.5;
    EXPECT_EQ(stated.EtaTailMatrix({.alphaMin=0.03, .cellRadius=5.0}), 1.5);
    EXPECT_EQ(stated.EtaTailMatrix({}), 1.5) << "a stated constant needs neither";
    EXPECT_EQ(g.ImageTailEta(BasisSet::Gaussian::ErrorMeasure::MatrixElements, {.alphaMin=0.1, .cellRadius=5.0, .gammaOnly=true}),
              g.ImageTailEta(BasisSet::Gaussian::ErrorMeasure::MatrixElements, {.alphaMin=0.1, .cellRadius=5.0, .gammaOnly=false}))
        << "η_tail,H (a max over blocks) does not read the sampling";
}

// η_tail,E(alpha_min, Γ) = 0.025 alpha_min^-0.65 x 4.55^[Γ only] (user ruling 2026-12-15 on doc/Records/ImageTailEtaStudy.md §7, provisional):
// the formula COVERS every survey point (η_E = max over tau of |ΔE_xc|/(tau N_atoms) at a fixed D, the record's §4 table), Γ only is the
// looser of the two samplings, a stated constant replaces it, and asking it without an alpha_min is a broken invariant.
TEST(SolidSetup, EtaTailEFormulaCoversTheMeasuredSurveyAndAStatedConstantReplacesIt)
{
    const BasisSet::Gaussian::GridCalibration g;
    struct Point {double alphaMin; bool gammaOnly; double measured;};
    const std::vector<Point> survey{
        {0.022,true,0.41}, {0.030,false,0.015}, {0.030,false,0.061}, {0.033,false,0.050}, {0.033,true,0.153}, {0.060,false,0.022},
        {0.100,false,0.015}, {0.100,true,0.118}, {0.100,true,0.106}, {0.100,false,0.035}, {0.100,false,0.074}, {0.160,false,0.031},
        {0.160,true,0.069}, {0.245,false,0.005}, {0.391,true,0.031},
        // §9.7-9.8, molecules in boxes (one η_E serves both regimes): H2O 16 bohr, F2, N2, O2 unpolarised
        {0.022,true,0.32}, {0.275,true,0.16}, {0.300,true,0.010}, {0.391,true,0.031}};
    for (const auto& p : survey)
        EXPECT_GE(g.EtaTailEnergy(p.alphaMin, p.gammaOnly), p.measured)
            << "alpha_min " << p.alphaMin << (p.gammaOnly ? " Gamma" : " k mesh") << ": the calibration must cover what was delivered";
    EXPECT_GT(g.EtaTailEnergy(0.1, true), g.EtaTailEnergy(0.1, false)) << "Γ's equal phases cancel nothing: the looser calibration";
    EXPECT_GT(g.EtaTailEnergy(0.03, false), g.EtaTailEnergy(0.245, false)) << "a more diffuse basis gets the tighter screen";
    EXPECT_THROW((void)g.EtaTailEnergy(0.0, true), std::invalid_argument);
    BasisSet::Gaussian::GridCalibration stated; stated.etaTailEnergy=0.5;
    EXPECT_EQ(stated.EtaTailEnergy(0.03, true), 0.5);
    EXPECT_EQ(stated.EtaTailEnergy(0.0, false), 0.5) << "a stated constant needs no alpha_min";
    EXPECT_EQ(stated.ImageTailEta(BasisSet::Gaussian::ErrorMeasure::Energy, {}), 0.5);
}

// D-ENV-TOL option A (2026-10-31): the recipe BINDS the run's pair-loop tolerances on the basis it builds -- at the reference and
// on every rebuild from the frozen recipe -- and the GPW evaluator only checks them, so a pre-built (default) basis under a run
// that asks for others is REFUSED rather than silently re-tuned.
TEST(SolidSetup, ARecipeBindsTheRunsGPWTolerancesAndAPreBuiltBasisCannotTakeOthers)
{
    UnitCell cell=TwoNa(20.0);
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    RunOptions o=kNa2; o.solid.tolerances.screenEps=1e-8; o.solid.tolerances.densityEps=1e-11;
    auto bound=[](const BasisSet::Real_BS& bs)
    {
        for (auto ibs : bs.Iterate<BasisSet::Real_OIBS>())
            if (auto* g=dynamic_cast<const BasisSet::Gaussian::GaussianSharpness*>(ibs)) return g->Tolerances();
        ADD_FAILURE() << "no Gaussian block"; return BasisSet::Gaussian::GPWTolerances{};
    };
    const auto setup=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA}, o);
    ASSERT_TRUE(setup->recipe);
    EXPECT_EQ(setup->recipe->tolerances.screenEps, 1e-8) << "frozen with the trim";
    EXPECT_EQ(bound(*setup->mol).screenEps, 1e-8);
    EXPECT_EQ(bound(*setup->mol).densityEps, 1e-11);
    EXPECT_EQ(bound(*setup->recipe->Make(*setup->structure, setup->lattice.GetUnitCell(), *setup->pp)).screenEps, 1e-8) << "a geometry step's basis computes at the same setting";

    std::shared_ptr<const BasisSet::Real_BS> mol(BasisSet::Gaussian::Factory(BasisSetData::VALENCE_LOWQ_VA, &cell));
    EXPECT_EQ(bound(*mol).screenEps, BasisSet::Gaussian::GPWTolerances{}.screenEps) << "a pre-built basis carries the defaults";
    EXPECT_THROW((void)SolidCalculation::Prepare(SolidSetup::Resolve(lat, mol, o)), std::invalid_argument)
        << "the run asks for tolerances its pre-built basis was not built with";
}

// THE MAGNITUDE SCREENS follow the accuracy target (policy MagnitudeScreens, lane S 2026-12-26): eps over the empirical calibration for both, screenEps
// tightened further only where the rigorous overlap check at the run's orthoTol binds; a stated screen wins on its own; without a target, or on a
// pre-built basis, the no-target value.
TEST(SolidSetup, TheMagnitudeScreensFollowTheTargetAndTheOverlapCheck)
{
    namespace G=BasisSet::Gaussian;
    UnitCell cell=TwoNa(20.0);
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    const GaussianBasisRecipe recipe{.data=BasisSetData::VALENCE_LOWQ_VA};
    auto tolerances=[&](const RunOptions& o){ return SolidSetup::Resolve(lat, recipe, o)->recipe->tolerances; };
    RunOptions o=kNa2; o.accuracy.eps=1e-5; o.orthoTol=1e-3;
    const double matrix=GridAccuracyOf(o).MatrixScreenEps();
    const G::GPWTolerances t=tolerances(o);
    EXPECT_EQ(t.densityEps, matrix); EXPECT_EQ(t.screenEps, matrix);
    EXPECT_TRUE(t.ScreensDerived());
    EXPECT_EQ(t.overlapDropLimit, 1e-5); EXPECT_LE(t.overlapDropBound, t.overlapDropLimit);

    RunOptions tight=o; tight.orthoTol=1e-9;   // a threshold the matrix-element screen's overlap drop would cross
    const G::GPWTolerances b=tolerances(tight);
    EXPECT_EQ(b.densityEps, matrix) << "the overlap check is screenEps's alone";
    EXPECT_LT(b.screenEps, matrix);
    EXPECT_LE(b.overlapDropBound, b.overlapDropLimit); EXPECT_DOUBLE_EQ(b.overlapDropLimit, GridAccuracyOf(tight).OverlapDropLimit(1e-9));

    RunOptions keepsAll=o; keepsAll.orthoTol=0.0;
    EXPECT_EQ(tolerances(keepsAll).screenEps, G::kScreenEpsNoTarget) << "no orthoTol: never looser than the old floor";
    EXPECT_EQ(tolerances(keepsAll).densityEps, matrix);

    RunOptions stated=o; stated.solid.tolerances.screenEps=1e-10;
    EXPECT_EQ(tolerances(stated).screenEps, 1e-10); EXPECT_EQ(tolerances(stated).densityEps, matrix);

    RunOptions none=o; none.accuracy.eps=0.0; none.solid.cutoffFactor=2.0;
    EXPECT_EQ(G::ScreenEps(tolerances(none)), G::kScreenEpsNoTarget); EXPECT_EQ(G::DensityEps(tolerances(none)), G::kScreenEpsNoTarget);
    std::shared_ptr<const BasisSet::Real_BS> mol(G::Factory(BasisSetData::VALENCE_LOWQ_VA, &cell));
    EXPECT_EQ(G::ScreenEps(SolidSetup::Resolve(lat, mol, o)->opts.solid.tolerances), G::kScreenEpsNoTarget) << "a pre-built basis keeps what it was built with";
}

// The screens are decided ONCE, at the reference geometry, and frozen with the recipe, so E, the force and the stress of a geometry series share
// one surface (pin 22's rule for the trim).  The RIGOROUS overlap bound is then met at the reference cell only: a compressed cell brings more
// images past the held reach.  The share of orthoTol the policy keeps in hand (screenOverlapShare) is what covers it.
TEST(SolidSetup, TheHeldScreensKeepTheDroppedOverlapUnderOrthoTolOnACompressedCell)
{
    namespace G=BasisSet::Gaussian;
    struct Case {const char* name; std::function<UnitCell(double)> cell; GaussianBasisRecipe recipe; RunOptions opts;};
    auto li=[](double x)
    {
        const double h=3.260725*x;
        UnitCell c(Matrix3D<double>(-h,h,h, h,-h,h, h,h,-h));
        c.AddAtom(3,{0,0,0});
        return c;
    };
    auto mno2=[](double x)   // beta-MnO2, the experimental cell of materials.json
    {
        UnitCell c(Matrix3D<double>(8.322543*x,0,0, 0,8.322543*x,0, 0,0,5.435797*x));
        for (const rvec3_t& f : {rvec3_t(0,0,0), rvec3_t(0.5,0.5,0.5)}) c.AddAtom(25,f);
        for (const rvec3_t& f : {rvec3_t(0.3046,0.3046,0), rvec3_t(0.8046,0.1954,0.5), rvec3_t(0.1954,0.8046,0.5), rvec3_t(0.6954,0.6954,0)}) c.AddAtom(8,f);
        return c;
    };
    const RunOptions liOpts{.Nelec=1, .pp="gth-lda-valence", .orthoTol=1e-7};
    RunOptions mnOpts{.Nelec=38, .pp="gth-lda-valence", .orthoTol=1e-7};
    const Case cases[]={{"Li bcc", li, {.data=BasisSetData::VALENCE_LOWQ_VA}, liOpts},
                        {"beta-MnO2 dense d", mno2, {.file=std::string(DECKS_DIR)+"/panel/MnO2_p5f3_dD.bsd", .angular=G::Angular::Spherical}, mnOpts}};
    for (const Case& c : cases)
    {
        SCOPED_TRACE(c.name);
        const UnitCell reference=c.cell(1.0);
        const Lattice_3D lat(reference, ivec3_t(1,1,1));
        const auto setup=SolidSetup::Resolve(lat, c.recipe, c.opts);
        const G::GPWTolerances& t=setup->recipe->tolerances;
        ASSERT_LT(t.screenEps, t.densityEps) << "the overlap check must bind, or this tests nothing";
        auto bound=[&](double x)
        {
            const UnitCell cell=c.cell(x);
            const auto basis=setup->recipe->Make(cell, cell, *setup->pp);   // what a geometry step builds: the frozen recipe on the new cell
            for (auto ibs : basis->Iterate<BasisSet::Real_OIBS>())
                if (const auto* l=dynamic_cast<const G::LatticeSum1E*>(ibs)) return l->DroppedSeriesBound(G::SeriesKernel::Overlap, cell, t.screenEps).norm;
            throw std::logic_error("no lattice sums");
        };
        const double b0=bound(1.0);
        EXPECT_DOUBLE_EQ(b0, t.overlapDropBound);
        for (const double x : {0.97, 0.95, 0.90, 1.05})
        {
            const double b=bound(x);
            std::printf("[held screens] %s: screenEps %.3g, linear strain %+.0f%%: ||dS|| <= %.3g = %.3f of the reference's, %.3f orthoTol (1/V %.3f)\n", c.name,
                        t.screenEps, 100*(x-1), b, b/b0, b/c.opts.orthoTol, 1/(x*x*x));
            EXPECT_LE(b, c.opts.orthoTol) << "linear strain " << x-1;
        }
    }
}

TEST(SolidSetup, ARecipeChecksTheBasisProvenanceWithNoDeck)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("na9.bsd");
    { std::ofstream f(path); f<<"title\nPP-PROVENANCE NA=9\n\n!\nBASIS=\"t\"\n"; }
    UnitCell cell=TwoNa(20.0);
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    try { (void)SolidSetup::Resolve(lat, GaussianBasisRecipe{.file=path}, kNa2); FAIL() << "a q1 run on a q9 file must throw"; }
    catch (const std::runtime_error& e)
    {
        const std::string m=e.what();
        EXPECT_NE(m.find("Na"),std::string::npos) << m;
        EXPECT_NE(m.find("q9"),std::string::npos) << m;
        EXPECT_NE(m.find("q1"),std::string::npos) << m;
    }
}

// THE ELECTRON COUNT IS THE SPECIES' (2026-10-31): a stated count that disagrees with sum(q) - charge is REFUSED, naming both.  The
// old silent +8: a stated SEMICORE Na q9 with the material's q1 count (8 for NaF instead of 16) ran a charged cell without a word.
TEST(SolidSetup, AnElectronCountThatDisagreesWithTheSpeciesIsRefused)
{
    UnitCell cell(8.0);
    cell.AddAtom(11,{0.0,0.0,0.0});
    cell.AddAtom( 9,{0.5,0.5,0.5});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    const GaussianBasisRecipe q9{.file="valence_lowq_sr2_naq9.bsd"};
    const RunOptions semicore{.pp="gth-lda-valence", .species={{"Na",9},{"F",7}}};
    RunOptions old=semicore; old.Nelec=8;   // the q1 count, the bug
    {   // the user door (a deck's): a refusal is a VALUE naming its policy
        const auto refused=SolidSetup::Admit(lat, q9, old);
        ASSERT_FALSE(refused) << "a stated Nelec 8 against Na q9 + F q7 must be refused";
        EXPECT_EQ(refused.Error().policy, "ElectronCount");
        const std::string& w=refused.Error().reason;
        EXPECT_NE(w.find("Nelec 8"), std::string::npos) << w;
        EXPECT_NE(w.find("16"), std::string::npos) << "names the species' count: " << w;
    }
    EXPECT_THROW((void)SolidSetup::Resolve(lat, q9, old), std::invalid_argument) << "the code door throws the same refusal";
    EXPECT_TRUE(SolidSetup::Admit(lat, q9, semicore)) << "a count the species agree with is admitted";
    EXPECT_EQ(SolidSetup::Resolve(lat, q9, semicore)->Ne, 16) << "unstated: derived from the species";
    RunOptions stated=semicore; stated.Nelec=16;
    EXPECT_NO_THROW((void)SolidSetup::Resolve(lat, q9, stated)) << "a stated count that agrees";
    RunOptions cation=semicore; cation.charge=2;
    EXPECT_EQ(SolidSetup::Resolve(lat, q9, cation)->Ne, 14) << "a STATED charge is a legal charged cell";
    cation.Nelec=14;
    EXPECT_NO_THROW((void)SolidSetup::Resolve(lat, q9, cation));
}

namespace
{
//! Resolve Si (Gamma, stated grids) on a Becke mesh or the raster at \a rho in a run named \a tag; the `decided` lines of its XCRhoProjected rows.
enum class XCRhoCell { Becke, GPWRaster, PlaneWaveRaster };   // the solid cells the rho axis splits on
std::vector<std::string> XCRhoRows(XCRhoCell cell, Hamiltonian::XCρ rho, const std::string& tag, Hamiltonian::VxcFit fit=Hamiltonian::VxcFit::Auto,
                                   const std::string& rowName="XCRhoProjected")
{
    const auto mat=Materials::Get("Si_diamond");
    RunOptions o; o.Nelec=8; o.solid.densityEcut=20.0; o.accuracy.eps=0.0; o.xcRho=rho; o.vxcFit=fit;
    if (cell==XCRhoCell::Becke) o.quadratureMesh=qcMesh::BeckeXCParams(20, -1.0, 11);   // a small recipe: only the setup runs
    else                        SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;
    if (cell==XCRhoCell::PlaneWaveRaster) { o.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; o.solid.planeWaveEcut=4.0; }
    { report::Run run(tag);
      (void)SolidSetup::Resolve(Lattice_3D(*mat.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=BasisSetData::SIPP_SR}, o); }
    const auto& G=report::GlobalReport();
    const report::json* filed=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(tag+"@",0)==0) filed=&it.value();
    std::vector<std::string> out;
    if (!filed) throw std::logic_error(tag+" was not filed");
    for (const auto& r : policy::Rows(*filed, rowName)) out.push_back(r.value("decided",""));
    return out;
}
} // namespace

//! THE XC rho AXIS ON A CELL (user ruling 2026-11-09, V-XC-ONE-TERM): a stated `xc.rho fit` is ACCEPTED, and the setup files the
//! choice on the fit the Hamiltonian RESOLVES -- Auto on a Becke mesh is the delta fit ("fit is exact here"), on the raster the
//! plane-wave fit (its G-ball's projection).  The default (exact) files no rho row.
TEST(SolidSetup, AStatedXCRhoFitIsAcceptedAndReportedOnTheResolvedFit)
{
    const auto becke=XCRhoRows(XCRhoCell::Becke, Hamiltonian::XCρ::Fit, "Si rho fit Becke");
    ASSERT_EQ(becke.size(), 1u);
    EXPECT_NE(becke[0].find("fit is exact here"), std::string::npos) << becke[0];
    // Plane-wave orbitals: the Vxc ball is >= 4 Ecut, so it holds every orbital pair and P rho = rho[D] -- the row says so.
    const auto pw=XCRhoRows(XCRhoCell::PlaneWaveRaster, Hamiltonian::XCρ::Fit, "Si rho fit PW raster");
    ASSERT_EQ(pw.size(), 1u);
    EXPECT_NE(pw[0].find("fit is exact here"), std::string::npos) << pw[0];
    EXPECT_TRUE(XCRhoRows(XCRhoCell::GPWRaster, Hamiltonian::XCρ::Exact, "Si rho exact raster").empty()) << "the default files no rho row";
}

// GPW orbitals on the plane-wave Vxc fit: no ball holds a Gaussian pair product, and the realized route collocates rho[D] -- so a stated
// xc.rho fit has no realization there.  It must be REFUSED by name, never run as rho[D] (the silent substitution; controller 2026-11-10).
TEST(SolidSetup, AStatedXCRhoFitOnTheGPWBallIsRefusedByName)
{
    try { (void)XCRhoRows(XCRhoCell::GPWRaster, Hamiltonian::XCρ::Fit, "Si rho fit GPW raster"); FAIL() << "xc.rho fit on the GPW ball ran"; }
    catch (const std::invalid_argument& e)
    {
        const std::string what=e.what();
        EXPECT_NE(what.find("xc.rho fit on the plane-wave Vxc fit over Gaussian (GPW) orbitals"), std::string::npos) << what;
        EXPECT_NE(what.find("state xc.rho exact"), std::string::npos) << what;
    }
}

// THE AUTO SEED RULE ON A LATTICE (user rulings 2026-11-12, qchem.SeedPolicy): the default seed is resolved into the setup -- a lattice whose
// species the valence library holds takes IonicSAD (its Madelung field holds the ionic charge states); a species the library lacks takes the
// core guess with a WARN row, where until 2026-11-12 it threw at seed time (Al has no library entry).  A stated seed is honoured as stated.
namespace
{
//! The \a name policy rows a run \a tag filed (anywhere under it).
std::vector<report::json> PolicyRows(const std::string& tag, const std::string& name)
{
    const auto& G=report::GlobalReport();
    const report::json* filed=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(tag+"@",0)==0) filed=&it.value();
    if (!filed) throw std::logic_error(tag+" was not filed");
    return policy::Rows(*filed, name);
}

std::vector<report::json> AutoSeedRows(const std::string& material, BasisSetData data, ChargeDensity::SeedStrategy seed,
                                       const std::string& tag, ChargeDensity::SeedStrategy& resolved)
{
    const auto mat=Materials::Get(material);
    RunOptions o; o.solid.densityEcut=20.0; o.accuracy.eps=0.0; SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform; o.seed=seed;
    { report::Run run(tag);
      resolved=SolidSetup::Resolve(Lattice_3D(*mat.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=data}, o)->opts.seed; }
    return PolicyRows(tag, "AutoSeed");
}
} // namespace

// ONE SOURCE FOR THE MAGNETIC ORDERING (OpenWork §3, 2026-11-12): a stated siteSpins is what the seed reads (the seed key carries
// it), and where its flips differ from the structure's -- an inline cell sent without atom spins -- the setup reports the override.
TEST(SolidSetup, AStatedMagneticOrderingIsTheSeedsAndOverridesTheStructuresSpins)
{
    const auto mno=Materials::Get("MnO_AFM2");
    UnitCell spinless(mno.cell->GetCellMatrix());
    for (Site s : mno.cell->Sites()) { s.spinFlip=false; spinless.Insert(s); }
    auto resolve=[](const UnitCell& cell, std::vector<int> spins, const std::string& tag)
    {
        RunOptions o; o.solid.densityEcut=20.0; o.accuracy.eps=0.0; SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;
        o.multiplicity=1; o.spin=SpinGroup::Polarized; o.imposeSymmetry=true; o.spins=std::move(spins);
        report::Run run(tag);
        return SolidSetup::Resolve(Lattice_3D(cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_SR}, o);
    };
    const std::vector<int> afm{+1,-1,0,0};
    const auto stated=resolve(spinless, afm, "MnO spinless stated");
    EXPECT_EQ(stated->seedKey.siteSpins, afm) << "the seed key carries the stated ordering";
    const auto kept=stated->KeptSymmetry(stated->lattice);
    EXPECT_EQ(kept->NumOps(), 24u) << "a relaxation keeps the magnetic group";
    EXPECT_EQ(kept->SpinPreserving()->NumOps(), 12u);
    const auto rows=PolicyRows("MnO spinless stated", "SeedSpins");
    ASSERT_EQ(rows.size(), 1u) << "a stated ordering whose flips differ from the structure's is reported";
    EXPECT_NE(rows[0].value("decided","").find("override"), std::string::npos) << rows[0].dump();
    EXPECT_NE(rows[0].value("decided","").find("Mn2(-)"), std::string::npos) << "it names the site that differs: " << rows[0].dump();

    EXPECT_EQ(resolve(*mno.cell, afm, "MnO named stated")->seedKey.siteSpins, afm);
    EXPECT_TRUE(PolicyRows("MnO named stated", "SeedSpins").empty()) << "the material's own spins agree: nothing to report";
}

TEST(SolidSetup, TheAutoSeedIsIonicOnACoveredLatticeAndTheCoreGuessWithAWarnOnAnUncoveredOne)
{
    using ChargeDensity::SeedStrategy;
    SeedStrategy s=SeedStrategy::Default;
    const auto si=AutoSeedRows("Si_diamond", BasisSetData::DZVP, SeedStrategy::Default, "Si auto seed", s);
    EXPECT_EQ(s, SeedStrategy::IonicSAD) << "a covered lattice";
    ASSERT_EQ(si.size(), 1u);
    EXPECT_EQ(si[0].value("verdict",""), "choose");
    EXPECT_NE(si[0].value("reason","").find("Madelung"), std::string::npos) << si[0].dump();

    // The uncovered branch, stated through the rule's own coverage question so it does not hang on what the library holds today (Al had no
    // valence entry until row 189 filled the library, 2026-11-15, and this case named Al_fcc for that).
    const auto mat=Materials::Get("Al_fcc");
    { report::Run run("Al uncovered seed");
      s=ResolveSeed(SeedStrategy::Default, *mat.cell, {.densityFock=true, .periodic=true, .chargesStated=false, .covered=[](int Z){ return Z!=13; }}); }
    EXPECT_EQ(s, SeedStrategy::CoreGuess) << "a species the seed library lacks: the core guess, not a throw";
    const auto al=PolicyRows("Al uncovered seed", "AutoSeed");
    ASSERT_EQ(al.size(), 1u);
    EXPECT_EQ(al[0].value("verdict",""), "warn");
    EXPECT_NE(al[0].value("decided","").find("Al"), std::string::npos) << "the warning names the missing species: " << al[0].dump();

    const auto alLib=AutoSeedRows("Al_fcc", BasisSetData::VALENCE_LOWQ_SR, SeedStrategy::Default, "Al auto seed", s);
    EXPECT_EQ(s, SeedStrategy::IonicSAD) << "the valence library covers Al q3: a covered lattice";
    ASSERT_EQ(alLib.size(), 1u);
    EXPECT_EQ(alLib[0].value("verdict",""), "choose") << alLib[0].dump();

    EXPECT_TRUE(AutoSeedRows("Al_fcc", BasisSetData::VALENCE_LOWQ_SR, SeedStrategy::Uniform, "Al stated seed", s).empty()) << "a stated seed files no Auto row";
    EXPECT_EQ(s, SeedStrategy::Uniform);
}

// THE k-SAMPLING POLICY (controller ruling 2026-11-13, from the NiO GUI report): every solid run files ONE `KSampling` row stating the mesh's
// spacing (rigorous: max_i |b_i|/N_i) and the calibrated threshold; a coarser mesh is a WARN naming the mesh that meets the threshold.
// Si's FCC primitive cell: |b_i| = 2π√3/a = 1.0607 bohr^-1 at a = 10.26, so Γ (1.061) and 2x2x2 (0.530) are coarse, 3x3x3 (0.354) is not.
TEST(SolidSetup, AKMeshCoarserThanTheCalibratedSpacingIsWarnedNamingTheMeshThatMeetsIt)
{
    const auto si=Materials::Get("Si_diamond");
    auto rows=[&](const ivec3_t& k, const std::string& tag)
    {
        RunOptions o; o.solid.densityEcut=20.0; o.accuracy.eps=0.0; SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;
        { report::Run run(tag); (void)SolidSetup::Resolve(Lattice_3D(*si.cell, k), GaussianBasisRecipe{.data=BasisSetData::SIPP}, o); }
        return PolicyRows(tag, "KSampling");
    };
    const auto g=rows(ivec3_t(1,1,1), "Si k111");
    ASSERT_EQ(g.size(), 1u) << "one KSampling row per run";
    EXPECT_EQ(g[0].value("verdict",""), "warn");
    const double b=2*π*si.cell->InverseInterplanarSpacings().x;
    EXPECT_NEAR(g[0]["detail"]["spacing"].get<double>(), b, 1e-12) << "Γ only: the spacing is |b| itself";
    EXPECT_GT(g[0]["detail"]["threshold"].get<double>(), 0.0);
    EXPECT_NE(g[0].value("decided","").find("a 3x3x3 mesh meets it"), std::string::npos) << g[0].dump();

    const auto k2=rows(ivec3_t(2,2,2), "Si k222");
    ASSERT_EQ(k2.size(), 1u);
    EXPECT_EQ(k2[0].value("verdict",""), "warn") << k2[0].dump();
    EXPECT_NEAR(k2[0]["detail"]["spacing"].get<double>(), b/2, 1e-12);

    const auto k3=rows(ivec3_t(3,3,3), "Si k333");
    ASSERT_EQ(k3.size(), 1u);
    EXPECT_EQ(k3[0].value("verdict",""), "choose") << "a mesh within the threshold is reported, not warned: " << k3[0].dump();
}

// I3 (V-XC-ONE-TERM step 4): the plane-wave Vxc fit on a Becke mesh over GPW orbitals has NO runnable rho cell.  xc.rho fit is refused by pin 28
// (the rho axis retired 2026-11-15: the ball's synthesis is the raster's rho[D] truncated to the ball), and XC of rho[D] there is the delta
// cell, so xc.rho exact is refused by name too (user ruling 2026-11-14).  Each refusal names the cell that runs instead.
TEST(SolidSetup, ThePlaneWaveFitOnABeckeMeshOverGPWOrbitalsRefusesBothRhoCells)
{
    try { (void)XCRhoRows(XCRhoCell::Becke, Hamiltonian::XCρ::Fit, "Si PW ball at Becke rho fit", Hamiltonian::VxcFit::PlaneWave);
          FAIL() << "the GPW ball at Becke points ran at xc.rho fit"; }
    catch (const std::invalid_argument& e)
    {
        const std::string what=e.what();
        EXPECT_NE(what.find("pin 28"), std::string::npos) << what;
        EXPECT_NE(what.find("xc.fit Delta"), std::string::npos) << what;
    }
    try { (void)XCRhoRows(XCRhoCell::Becke, Hamiltonian::XCρ::Exact, "Si PW ball at Becke rho exact", Hamiltonian::VxcFit::PlaneWave);
          FAIL() << "the GPW ball at Becke points ran at xc.rho exact"; }
    catch (const std::invalid_argument& e)
    {
        const std::string what=e.what();
        EXPECT_NE(what.find("state xc.fit Delta"), std::string::npos) << what;
        EXPECT_NE(what.find("uniform XC mesh"), std::string::npos) << what;
    }
}

// THE PERIODIC A1 FIT (V-XC-ONE-TERM step 6) at the policy layer: xc.fit Auxiliary is admitted on a GPW solid, at xc.rho exact (the
// fitted-potential warning, pin 32); xc.rho fit is refused by pin 28 (the rho axis retired 2026-11-15), over GPW and plane-wave orbitals alike:
// the A1 set is incomplete whatever the orbitals.
TEST(SolidSetup, ThePeriodicA1FitIsAdmittedAtRhoExactAndRefusedAtRhoFit)
{
    using Hamiltonian::VxcFit; using Hamiltonian::XCρ;
    const auto wRows=XCRhoRows(XCRhoCell::GPWRaster, XCρ::Exact, "Si A1 rho exact", VxcFit::Auxiliary, "XCRhoFittedPotential");
    ASSERT_EQ(wRows.size(), 1u) << "the fitted-potential cell warns";
    for (auto cell : {XCRhoCell::Becke, XCRhoCell::PlaneWaveRaster})
        try { (void)XCRhoRows(cell, XCρ::Fit, "Si A1 rho fit", VxcFit::Auxiliary); FAIL() << "xc.rho fit on the A1 fit ran"; }
        catch (const std::invalid_argument& e) { EXPECT_NE(std::string(e.what()).find("pin 28"), std::string::npos) << e.what(); }
}

// ... and what descends E along H refuses on the fitted-potential cell (H is not dE/dD, pin 32): a stated GDM or Ladder is refused by name
// when the run is built, before any SCF.
TEST(SolidSetup, ThePeriodicA1FittedPotentialCellRefusesGDMAndTheLadder)
{
    const auto mat=Materials::Get("Si_diamond");
    RunOptions o; o.Nelec=8; o.solid.densityEcut=12.0; o.accuracy.eps=0.0; o.xcRho=Hamiltonian::XCρ::Exact; o.vxcFit=Hamiltonian::VxcFit::Auxiliary;
    o.quadratureMesh=qcMesh::BeckeXCParams(20, -1.0, 11);
    for (auto t : {SCFAccelerators::Type::GDM, SCFAccelerators::Type::Ladder})
    {
        o.accelerator=t;
        const auto setup=SolidSetup::Resolve(Lattice_3D(*mat.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=BasisSetData::SIPP_SR}, o);
        auto built=SolidCalculation::Prepare(setup);   // refused while built: Prepare's BuildRefusal (R9), its policy named
        ASSERT_FALSE(built) << "a gradient descent was built on the fitted-potential cell";
        EXPECT_EQ(built.Error().policy, "XCRhoFittedPotentialGradient");
        EXPECT_NE(built.Error().reason.find("xc.rho exact"), std::string::npos) << built.Error().reason;
    }
}

// The A1 file has no iodine and no caesium: refused when the run is built, naming both.  No orbital basis we ship has them either.
TEST(SolidSetup, ThePeriodicA1FitRefusesElementsItsFileLacksByName)
{
    const qchem::testsupport::ScratchDir scratch;   // the basis file, removed after the test
    const std::string file=scratch.File("CsI.bsd");
    std::ofstream(file) << "BASIS=\"one s function each\"\n CS  0\n S   1  1.00\n   0.2  1.0\n ****\n I   0\n S   1  1.00\n   0.3  1.0\n ****\n";
    const auto mat=Materials::Get("CsI_cscl");
    RunOptions o; o.Nelec=mat.Nelec(); o.species=mat.species; o.solid.densityEcut=12.0; o.accuracy.eps=0.0; o.xcRho=Hamiltonian::XCρ::Exact; o.vxcFit=Hamiltonian::VxcFit::Auxiliary;
    o.quadratureMesh=qcMesh::BeckeXCParams(20, -1.0, 11);
    const auto setup=SolidSetup::Resolve(Lattice_3D(*mat.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.file=file}, o);
    auto built=SolidCalculation::Prepare(setup);
    ASSERT_FALSE(built);
    EXPECT_EQ(built.Error().policy, "PeriodicA1Species") << built.Error().reason;
    EXPECT_NE(built.Error().reason.find("no block for I, Cs"), std::string::npos) << built.Error().reason;
}

// THE A1 FIT OVER PLANE-WAVE ORBITALS IS ADMITTED (a refusal flipped, step 6 READY 2, controller 2026-11-15): the fit samples rho[D] through the
// delta basis on the XC points, which any orbital family serves.  At xc.rho exact it files the fitted-potential warning.
TEST(SolidSetup, ThePeriodicA1FitOverPlaneWaveOrbitalsIsAdmitted)
{
    using Hamiltonian::VxcFit; using Hamiltonian::XCρ;
    EXPECT_EQ(XCRhoRows(XCRhoCell::PlaneWaveRaster, XCρ::Exact, "Si A1 over PW", VxcFit::Auxiliary, "XCRhoFittedPotential").size(), 1u);
}

// THE ANSATZ IS DECIDED ONCE, from k AND q (OpenWork "LR on REAL TRIM blocks", option 1, user ruling 2026-11-18): TRIM blocks run real
// unless a linear response is planned (no knob forces complex: forceComplex retired 2026-11-19, OpenWork G4); a planned response
// files the `Ansatz` policy row saying why.
TEST(SolidSetup, APlannedResponseBuildsEveryBlockComplexAndSaysWhy)
{
    UnitCell cell=TwoNa(20.0);
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    std::shared_ptr<const BasisSet::Real_BS> mol(BasisSet::Gaussian::Factory(BasisSetData::VALENCE_LOWQ_VA, &cell));
    auto resolve=[&](RunOptions o, const std::string& tag) {report::Run run(tag); return SolidSetup::Resolve(lat, mol, o)->realTRIMBlocks;};
    EXPECT_TRUE(resolve(kNa2, "ansatz free")) << "no response, nothing forced: a TRIM block runs real";
    EXPECT_TRUE(PolicyRows("ansatz free", "Ansatz").empty()) << "nothing decided against the default: nothing to report";
    RunOptions lr=kNa2; lr.solid.responseQMeshes={ivec3_t(1,1,1)};
    EXPECT_FALSE(resolve(lr, "ansatz lr")) << "q = 0 alone too: the response face is complex-only";
    const auto rows=PolicyRows("ansatz lr", "Ansatz");
    ASSERT_FALSE(rows.empty()) << "a planned response files its policy row";
    for (const auto& r : rows) EXPECT_NE(r.value("decided","").find("[1,1,1]"), std::string::npos) << "it names the q-mesh: " << r.dump();
}

// POLICY QECompat (user ruling 2026-12-22, doc/Records/QECompatInventory.md): the umbrella files ONE row naming each route it resolved
// (here beckeXC off, so the Becke mesh is vetoed onto the uniform grid; an LDA's correlation PZ81), and refuses BY NAME what pw.x has
// and we cannot match yet: its dense FFT grid on plane waves.  Never a silent difference.
TEST(SolidSetup, QECompatReportsEachRouteItResolvedAndRefusesWhatItCannotMatchByName)
{
    const auto mat=Materials::Get("Si_diamond");
    const Lattice_3D lat(*mat.cell, ivec3_t(1,1,1));
    RunOptions o; o.Nelec=8; o.solid.densityEcut=20.0; o.accuracy.eps=0.0; o.model=Hamiltonian::Model::PADE; o.solid.policy.qeCompat=true;
    o.quadratureMesh=qcMesh::BeckeXCParams(20, -1.0, 11);   // a Becke mesh asked for: the umbrella's beckeXC off vetoes it
    { report::Run run("qeCompat GPW"); (void)SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::SIPP_SR}, o); }
    const auto rows=PolicyRows("qeCompat GPW", "QECompat");
    ASSERT_EQ(rows.size(), 1u);
    const auto& beckeXC=rows[0].at("detail").at("routes").at("policy.beckeXC");
    EXPECT_FALSE(beckeXC.at("value").get<bool>()) << rows[0].dump();
    EXPECT_EQ(beckeXC.at("source").get<std::string>(), "qeCompat");
    EXPECT_FALSE(PolicyRows("qeCompat GPW", "SolidQuadratureMeshVetoed").empty()) << "the Becke mesh went to the uniform grid, and said so";

    auto refusal=[&](RunOptions r, const std::string& tag)
    {
        try { report::Run run(tag); (void)SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::SIPP_SR}, r); }
        catch (const policy::Refused& e) { EXPECT_EQ(e.Name(), "QECompat"); return std::string(e.what()); }
        return std::string("ran");
    };
    // An LDA's correlation: unstated, it takes pw.x's (PZ81); stated, it wins.  Another model refuses the option by name.
    RunOptions lda=o; lda.model=Hamiltonian::Model::LDA;
    std::optional<Hamiltonian::LDACorrelation> c;
    { report::Run run("qeCompat LDA"); c=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::SIPP_SR}, lda)->opts.ldaCorrelation; }
    EXPECT_EQ(c, Hamiltonian::LDACorrelation::PZ81);
    EXPECT_EQ(PolicyRows("qeCompat LDA", "QECompat").at(0).at("detail").at("routes").at("xc.ldaCorrelation").at("source").get<std::string>(), "qeCompat");
    RunOptions vwn=lda; vwn.ldaCorrelation=Hamiltonian::LDACorrelation::VWN5;
    { report::Run run("qeCompat LDA VWN5"); c=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::SIPP_SR}, vwn)->opts.ldaCorrelation; }
    EXPECT_EQ(c, Hamiltonian::LDACorrelation::VWN5) << "a stated correlation wins over qeCompat";
    RunOptions pade=o; pade.ldaCorrelation=Hamiltonian::LDACorrelation::PZ81;
    try { report::Run run("PADE PZ81"); (void)SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::SIPP_SR}, pade); ADD_FAILURE() << "PADE took an LDA correlation"; }
    catch (const policy::Refused& e) { EXPECT_EQ(e.Name(), "LDACorrelation") << e.what(); }
    RunOptions pw=o; pw.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; pw.solid.planeWaveEcut=4.0; pw.quadratureMesh={};
    const std::string whyPW=refusal(pw, "qeCompat PW");
    EXPECT_NE(whyPW.find("nr1, nr2, nr3"), std::string::npos) << whyPW;
}

// SELECTOR A's HOME-CELL RULE (lane B, 2026-11-28): an unstated xc.mesh on an energy run the pilot measures tries the uniform route first,
// EXCEPT on a home-cell-only basis (solid.images HomeCellOnly, the finite-molecule mode), which keeps Becke: the uniform XC raster is
// periodic and does not honour that model (the Si atom in a box: 151 uHa from Becke and the finite molecule; Periodic images agree to
// 0.4 uHa).  One row each, and the setup's mesh is the route the row names.
TEST(SolidSetup, AHomeCellOnlyEnergyRunKeepsTheBeckeXCRouteAndAPeriodicOneTriesUniformFirst)
{
    const auto si=Materials::Get("Si_diamond");
    auto route=[&](BasisSet::Gaussian::CellImages images, const std::string& tag)
    {
        RunOptions o; o.solid.densityEcut=20.0; o.solid.images=images;   // xc.mesh unstated, accuracy at its default: the pilot measures
        qcMesh::UnitCellKind kind;
        { report::Run run(tag);
          kind=SolidSetup::Resolve(Lattice_3D(*si.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=BasisSetData::SIPP}, o)->quadratureMesh.cellKind; }
        const auto rows=PolicyRows(tag, "SolidXCRoute");
        EXPECT_EQ(rows.size(), 1u) << tag;
        return std::make_pair(kind, rows.empty() ? report::json() : rows[0]);
    };
    const auto [kHome, rHome]=route(BasisSet::Gaussian::CellImages::HomeCellOnly, "Si home cell only");
    EXPECT_EQ(kHome, qcMesh::UnitCellKind::Becke);
    EXPECT_EQ(rHome.value("decided",""), "the Becke XC route") << rHome.dump();
    EXPECT_NE(rHome.value("reason","").find("HomeCellOnly"), std::string::npos) << "the row says why: " << rHome.dump();
    const auto [kPer, rPer]=route(BasisSet::Gaussian::CellImages::Periodic, "Si periodic");
    EXPECT_EQ(kPer, qcMesh::UnitCellKind::Uniform);
    EXPECT_NE(rPer.value("decided","").find("the uniform XC route"), std::string::npos) << rPer.dump();
}

//---------------------------------------------------------------------------------------------------
//  THE SYMMETRY SNAP POLICY (user ruling 2026-11-30): one Cartesian symmetryTol, and the cell snapped onto the group it carries within it
//  before anything is built.
namespace
{
//! Lane H's LiCoO₂ geometry (R-3m) as its deck stated it on 2026-11-29, to 8 digits (√3 to 4e-9), with Na on the cation sites and F on
//! the anion sites so a cheap valence basis covers it (the group depends only on the geometry and which sites share a species).
UnitCell EightDigitR3m(const rvec3_t& moveF={0,0,0})
{
    Matrix3D<double> A;   // columns are the lattice vectors
    const double v[3][3]={{2.65771281,-1.53443121,8.83585468},{0.0,3.06886242,8.83585468},{-2.65771281,-1.53443121,8.83585468}};
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) A(j,i)=v[i][j];
    UnitCell cell(A);
    cell.AddAtom(11, {0.5,0.5,0.5}); cell.AddAtom(11, {0.0,0.0,0.0});
    cell.Insert(Site{9, cell.ToCartesian({0.2396,0.2396,0.2396})+moveF});
    cell.AddAtom(9,  {0.7604,0.7604,0.7604});
    return cell;
}
const GaussianBasisRecipe kNaF{.data=BasisSetData::VALENCE_LOWQ_VA};
RunOptions NaFOn(const UnitCell&) {RunOptions o; o.pp="gth-lda-valence"; o.solid.densityEcut=20.0; return o;}

//! max |RᵀR - I| over the lattice's Cartesian ops.
double OrthogonalityError(const Lattice_3D& lat)
{
    double e=0.0;
    for (const Matrix3D<double>& R : lat.DetectSymmetry()->Rotations())
    {
        const Matrix3D<double> RtR=Transpose(R)*R;
        for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) e=qchem::NanMax(e, std::abs(RtR(i,j)-(i==j ? 1.0 : 0.0)));
    }
    return e;
}

//! The SymmetrySnap policy rows of the filed run \a runName (the report's \c policy arrays, any depth).
std::vector<report::json> SnapRows(const std::string& runName)
{
    const auto& G=report::GlobalReport();
    const report::json* last=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(runName+"@",0)==0) last=&it.value();
    if (!last) throw std::logic_error("no filed run "+runName);
    return policy::Rows(*last, "SymmetrySnap");
}
} // namespace

// THE CASE THE SNAP EXISTS FOR: a cell symmetric only to its stated 8 digits is snapped onto R-3m before anything is built, so the setup's
// lattice carries the group EXACTLY (its Cartesian ops orthogonal to roundoff; the stated cell's are off by 3.6e-9), the move is reported
// as a choice (it is below the warning), and a free run keeps its symmetric numerics.
TEST(SolidSetup, ACellSymmetricToItsStatedDigitsIsSnappedBeforeAnythingIsBuilt)
{
    const UnitCell stated=EightDigitR3m();
    ASSERT_GT(OrthogonalityError(Lattice_3D(stated, ivec3_t(1,1,1))), 1e-9) << "the stated cell must be inexact, or this test proves nothing";
    report::Begin("SnapEightDigit");
    const auto setup=SolidSetup::Resolve(Lattice_3D(stated, ivec3_t(1,1,1)), kNaF, NaFOn(stated));
    report::End();
    EXPECT_EQ(setup->lattice.DetectSymmetry()->NumOps(), 12u) << "R-3m";
    EXPECT_LT(OrthogonalityError(setup->lattice), 1e-14) << "the setup's lattice carries the group exactly";
    EXPECT_EQ(setup->lattice.GetSymmetryTol(), RunOptions{}.symmetryTol) << "the lattice carries the run's tolerance";
    EXPECT_EQ(setup->opts.solid.quadratureMeshSymmetric, std::optional<bool>(false)) << "a snapped free run with nothing consuming invariance: the plain mesh (policy QuadratureMeshInvariance)";
    const auto rows=SnapRows("SnapEightDigit");
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_EQ(rows[0]["verdict"], "choose") << rows[0].dump();
    EXPECT_LT(rows[0]["detail"]["maxLatticeVectorMove"].get<double>(), 1e-7) << rows[0].dump();
    EXPECT_GT(rows[0]["detail"]["maxLatticeVectorMove"].get<double>(), 1e-10) << rows[0].dump();
}

// A snap that moves the structure by more than 1e-6 bohr changes the model the deck states, so it WARNS: an F moved 1e-5 bohr (below
// symmetryTol 1e-4) snaps back, with a warning row.
TEST(SolidSetup, ASnapThatMovesAnAtomPastAMicroBohrWarns)
{
    const UnitCell stated=EightDigitR3m({1e-5, 0.0, 0.0});
    report::Begin("SnapWarns");
    const auto setup=SolidSetup::Resolve(Lattice_3D(stated, ivec3_t(1,1,1)), kNaF, NaFOn(stated));
    report::End();
    EXPECT_EQ(setup->lattice.DetectSymmetry()->NumOps(), 12u);
    const auto rows=SnapRows("SnapWarns");
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_EQ(rows[0]["verdict"], "warn") << rows[0].dump();
    EXPECT_GT(rows[0]["detail"]["maxAtomMove"].get<double>(), 1e-6) << rows[0].dump();
}

// NOT SNAPPED (snapToSymmetry false, the GUI's override): a cell that is not exactly symmetric runs the PLAIN XC mesh on a free run (no
// exact invariant rule exists for its ops), and an IMPOSED run is refused naming the measured error.  A stated symmetryTol is the
// lattice's own (the solid no longer refuses the key).
TEST(SolidSetup, AnUnsnappedInexactCellRunsThePlainMeshAndRefusesImposition)
{
    const UnitCell stated=EightDigitR3m();
    RunOptions o=NaFOn(stated); o.snapToSymmetry=false; o.symmetryTol=2e-4;
    const auto setup=SolidSetup::Resolve(Lattice_3D(stated, ivec3_t(1,1,1)), kNaF, o);
    EXPECT_EQ(setup->opts.solid.quadratureMeshSymmetric, std::optional<bool>(false)) << "no exact invariant rule for an inexact cell: the plain mesh";
    EXPECT_EQ(setup->lattice.GetSymmetryTol(), 2e-4) << "the stated tolerance is the lattice's";
    EXPECT_GT(OrthogonalityError(setup->lattice), 1e-9) << "not snapped: the stated cell";
    RunOptions imposed=o; imposed.imposeSymmetry=true;
    const auto refused=SolidSetup::Admit(Lattice_3D(stated, ivec3_t(1,1,1)), kNaF, imposed);
    ASSERT_FALSE(refused) << "imposing a group the cell carries only to 4e-9 must be refused";
    EXPECT_EQ(refused.Error().policy, "SymmetrySnap");
    EXPECT_NE(refused.Error().reason.find("bohr"), std::string::npos) << "names the measured error: " << refused.Error().reason;
    imposed.snapToSymmetry=true;
    EXPECT_TRUE(SolidSetup::Admit(Lattice_3D(stated, ivec3_t(1,1,1)), kNaF, imposed)) << "snapped, the same imposition is admitted";
}

namespace
{
//! The `elements` arrays anywhere in a filed run's tree, by their parent key (the report path one level up).
std::vector<std::pair<std::string,report::json>> ElementsArrays(const std::string& tag)
{
    const auto& G=report::GlobalReport();
    const report::json* filed=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(tag+"@",0)==0) filed=&it.value();
    if (!filed) throw std::logic_error(tag+" was not filed");
    std::vector<std::pair<std::string,report::json>> out;
    std::function<void(const std::string&, const report::json&)> walk=[&](const std::string& parent, const report::json& x)
    {
        if (x.is_object())
            for (auto it=x.begin(); it!=x.end(); ++it)
            {
                if (it.key()=="elements" && it.value().is_array()) out.emplace_back(parent, it.value());
                walk(it.key(), it.value());
            }
        else if (x.is_array()) for (const auto& y : x) walk(parent, y);
    };
    walk("", *filed);
    return out;
}
} // namespace

//! A SOLID FILES basis.elements (OpenWork G5 "The basis report has nFunctions per irrep but no shells per element", the solid remainder):
//! the plain build and the vet-trimmed one each file ONE row per element under `basis`, and the vet's trial builds (under basisTrim)
//! file none.  The rows are the RUN's basis: the trim is applied as the file is read, so the trimmed Na carries fewer functions.
TEST(SolidSetup, BothBasisPathsFileOneElementsRowPerElementUnderBasis)
{
    UnitCell cell=TwoNa(5.0);
    const Lattice_3D lat(cell, ivec3_t(2,2,2));
    std::map<bool,long> naFunctions;
    for (bool autoTrim : {false, true})
    {
        const std::string tag=std::string("solid basis.elements ")+(autoTrim ? "vet" : "plain");
        { report::Run run(tag);
          const auto setup=SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSetData::VALENCE_LOWQ_VA, .autoTrim=autoTrim}, kNa2);
          if (autoTrim) { ASSERT_TRUE(setup->recipe); EXPECT_FALSE(setup->recipe->trim.empty()) << "compressed Na2 trims (the vet case)"; } }
        const auto arrays=ElementsArrays(tag);
        ASSERT_EQ(arrays.size(), 1u) << tag << ": one elements array in the run (no trial build files one)";
        EXPECT_EQ(arrays.front().first, "basis") << tag << ": filed under the run's basis section";
        const report::json& rows=arrays.front().second;
        ASSERT_EQ(rows.size(), 1u) << tag << ": one element, one row";
        for (const char* k : {"element", "Z", "atoms", "contractions", "nFunctions"}) EXPECT_TRUE(rows[0].contains(k)) << tag << ": " << k;
        EXPECT_EQ(rows[0]["element"], "Na");
        EXPECT_EQ(rows[0]["atoms"].get<long>(), 2);
        naFunctions[autoTrim]=rows[0]["nFunctions"].get<long>();
    }
    EXPECT_LT(naFunctions[true], naFunctions[false]) << "the trimmed run's row is its trimmed basis, not the file's";
}

// POLICY QuadratureMeshInvariance (lane S 2026-12-02, PARKED for the user's ruling): a FREE run's unstated quadratureMeshSymmetric resolves PLAIN unless a
// little-group response consumes the invariance; a stated value wins; an imposed run's mesh is its group's, so the policy neither decides
// nor files a row.  The row names the consumer and both meshes' modelled point counts on the resolved recipe.
TEST(SolidSetup, AFreeRunsUnstatedQuadratureMeshIsPlainUnlessALittleGroupResponseConsumesTheInvariance)
{
    const auto si=Materials::Get("Si_diamond");
    auto resolve=[&](const std::string& tag, std::optional<bool> stated, bool littleGroup, bool imposed)
    {
        RunOptions o; o.solid.densityEcut=20.0; o.quadratureMesh=qcMesh::BeckeXCParams();
        o.solid.quadratureMeshSymmetric=stated; o.solid.littleGroupResponse=littleGroup; o.imposeSymmetry=imposed;
        std::shared_ptr<const SolidSetup> s;
        { report::Run run(tag);
          s=SolidSetup::Resolve(Lattice_3D(*si.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=BasisSetData::SIPP}, o); }
        return std::make_pair(s, PolicyRows(tag, "QuadratureMeshInvariance"));
    };
    {
        const auto [s, rows]=resolve("xcinv free unstated", std::nullopt, false, false);
        EXPECT_EQ(s->opts.solid.quadratureMeshSymmetric, std::optional<bool>(false));
        EXPECT_FALSE(s->InvariantQuadratureMesh());
        ASSERT_EQ(rows.size(), 1u);
        EXPECT_NE(rows[0].value("decided","").find("PLAIN"), std::string::npos) << rows[0].dump();
        EXPECT_EQ(rows[0]["detail"].value("consumer",""), "none") << rows[0].dump();
        ASSERT_TRUE(rows[0]["detail"].contains("pointsInvariantModel")) << rows[0].dump();
        EXPECT_GT(rows[0]["detail"]["pointsInvariantModel"].get<long>(), rows[0]["detail"]["pointsPlainModel"].get<long>()) << rows[0].dump();
    }
    {
        const auto [s, rows]=resolve("xcinv free little group", std::nullopt, true, false);
        EXPECT_EQ(s->opts.solid.quadratureMeshSymmetric, std::optional<bool>(true));
        EXPECT_TRUE(s->InvariantQuadratureMesh());
        ASSERT_EQ(rows.size(), 1u);
        EXPECT_NE(rows[0].value("decided","").find("INVARIANT"), std::string::npos) << rows[0].dump();
    }
    for (bool stated : {false, true})
    {
        const auto [s, rows]=resolve(std::string("xcinv free stated ")+(stated ? "true" : "false"), stated, !stated, false);
        EXPECT_EQ(s->opts.solid.quadratureMeshSymmetric, std::optional<bool>(stated)) << "a stated value wins over the consumer rule";
        EXPECT_TRUE(rows.empty()) << "a stated value: the policy does not fire";
    }
    {
        const auto [s, rows]=resolve("xcinv imposed unstated", std::nullopt, false, true);
        EXPECT_TRUE(s->InvariantQuadratureMesh()) << "an imposed run's mesh is its group's";
        EXPECT_TRUE(rows.empty());
    }
}

// POLICY InvariantAngularRule (lane B 2026-12-12; moved out of the mesh library, OOD row "A stated angular rule ... REPLACED in the library"): an
// invariant Becke mesh cannot honour a Lebedev / GaussLegendre scheme, so the site-adapted rule of the same degree stands in.  The decision is
// the setup's and files a row on EVERY run that meets it, naming the scheme replaced, the degree and which user choice caused it (an imposed
// group, or a free run's symmetric numerics); a plain Becke mesh and a uniform route file none.  An unset degree is resolved in the same row.
TEST(SolidSetup, AnInvariantBeckeMeshNamesTheAngularRuleItReplacesAndWhy)
{
    const auto si=Materials::Get("Si_diamond");
    auto resolve=[&](const std::string& tag, qcMesh::MeshParams mesh, bool imposed, std::optional<bool> symmetric)
    {
        RunOptions o; o.solid.densityEcut=20.0; o.quadratureMesh=mesh; o.imposeSymmetry=imposed; o.solid.quadratureMeshSymmetric=symmetric;
        std::shared_ptr<const SolidSetup> s;
        { report::Run run(tag);
          s=SolidSetup::Resolve(Lattice_3D(*si.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=BasisSetData::SIPP}, o); }
        return std::make_pair(s, PolicyRows(tag, "InvariantAngularRule"));
    };
    const qcMesh::MeshParams becke=qcMesh::BeckeXCParams();   // degree 29: a Lebedev rule
    ASSERT_EQ(becke.angular, qcMesh::AngularKind::Lebedev);
    {
        const auto [s, rows]=resolve("angrule imposed", becke, true, std::nullopt);
        ASSERT_EQ(rows.size(), 1u) << "an imposed Becke mesh: one row";
        const auto& d=rows[0]["detail"];
        EXPECT_EQ(d.value("replaced",""), "Lebedev") << rows[0].dump();
        EXPECT_EQ(d.value("degree",0), becke.angularDegree) << rows[0].dump();
        EXPECT_EQ(d.value("because",""), "imposed symmetry") << rows[0].dump();
        EXPECT_TRUE(d.value("recipeStated",false)) << "the deck stated the recipe, so the row is a warning" << rows[0].dump();
        EXPECT_NE(rows[0].value("decided","").find("site-adapted invariant angular rule of degree "+std::to_string(becke.angularDegree)), std::string::npos) << rows[0].dump();
    }
    {
        const auto [s, rows]=resolve("angrule free symmetric", becke, false, true);
        ASSERT_EQ(rows.size(), 1u) << "a free run with symmetric numerics builds the invariant mesh too";
        EXPECT_EQ(rows[0]["detail"].value("because",""), "symmetric numerics") << rows[0].dump();
    }
    {
        qcMesh::MeshParams gl=becke; gl.angular=qcMesh::AngularKind::GaussLegendre; gl.angularDegree=0;
        const auto [s, rows]=resolve("angrule imposed unset degree", gl, true, std::nullopt);
        ASSERT_EQ(rows.size(), 1u);
        EXPECT_EQ(rows[0]["detail"].value("replaced",""), "GaussLegendre") << rows[0].dump();
        EXPECT_TRUE(rows[0]["detail"].value("degreeWasUnset",false)) << rows[0].dump();
        EXPECT_GT(s->quadratureMesh.angularDegree, 0) << "the policy resolved the unset degree: the builder never sees one";
        EXPECT_EQ(rows[0]["detail"].value("degree",0), s->quadratureMesh.angularDegree) << rows[0].dump();
    }
    {
        const auto [s, rows]=resolve("angrule free plain", becke, false, false);
        EXPECT_FALSE(s->InvariantQuadratureMesh());
        EXPECT_TRUE(rows.empty()) << "a plain Becke mesh honours its scheme: no row";
    }
    {
        const auto [s, rows]=resolve("angrule imposed uniform", qcMesh::MeshParams{.cellKind=qcMesh::UnitCellKind::Uniform}, true, std::nullopt);
        EXPECT_TRUE(rows.empty()) << "a uniform route has no angular rule to replace";
    }
}

// THE HOUSE FORM (OOD [G5] (d), lane A 2026-12-04): a solid's refusal names the DECK keys a user states, not C++ fields, and says how to
// fix it.  Each case below is cheap (refused before a basis is built).
TEST(SolidSetup, ARefusalNamesTheDeckKeysAndHowToFixIt)
{
    UnitCell cell(8.0);
    cell.AddAtom(11,{0.0,0.0,0.0});
    cell.AddAtom( 9,{0.5,0.5,0.5});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    const GaussianBasisRecipe q9{.file="valence_lowq_sr2_naq9.bsd"};
    const RunOptions base{.pp="gth-lda-valence", .species={{"Na",9},{"F",7}}};
    auto refused=[&](RunOptions o, const std::string& policyName, const std::string& key)
    {
        const auto r=SolidSetup::Admit(lat, q9, o);
        ASSERT_FALSE(r) << policyName << " was admitted";
        EXPECT_EQ(r.Error().policy, policyName);
        const std::string& w=r.Error().reason;
        EXPECT_NE(w.find(key), std::string::npos) << "names the deck key " << key << ": " << w;
        EXPECT_NE(w.find("To fix this, please"), std::string::npos) << "the house form: " << w;
        EXPECT_EQ(w.find("RunOptions"), std::string::npos) << "names no C++ type: " << w;
    };
    { RunOptions o=base; o.spins={1}; refused(o, "SiteSpins", "spins"); }
    { RunOptions o=base; o.solid.siteCharges={1,1}; refused(o, "SiteCharges", "solid.siteCharges"); }
    { RunOptions o=base; o.Nelec=8; refused(o, "ElectronCount", "Nelec"); }
    { RunOptions o=base; o.solid.numBands=2; refused(o, "NumBands", "solid.numBands"); }
    { RunOptions o=base; o.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; refused(o, "PlaneWaveEcut", "basis.ecut"); }
    { RunOptions o=base; o.spin=SpinGroup::Polarized; o.imposeSymmetry=true; refused(o, "StatedMagneticOrdering", "spins"); }
}

// POLICY DensityBall (user ruling 2026-12-10, "cutoffFactor counts (Recommended)"): accuracy 0 runs no pilot, so an AUTO density ball
// (neither solid.densityEcut nor solid.cutoffFactor stated) would be the pilot's unjudged START (Si SIPP_SR: 4 Ha, 2.6 mHa off CP2K).  It is
// refused at the Admit door, naming both keys (and a stated factor <= 0 is refused too); either key stated, a positive accuracy, or a plane-wave run (no ball) passes it.
TEST(SolidSetup, AnUnstatedDensityBallAtAccuracyZeroIsRefusedNamingBothKeys)
{
    UnitCell cell(8.0);
    cell.AddAtom(11,{0.0,0.0,0.0});
    cell.AddAtom( 9,{0.5,0.5,0.5});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    RunOptions o{.pp="gth-lda-valence", .species={{"Na",9},{"F",7}}};
    o.accuracy.eps=0.0;
    const auto r=SolidSetup::Admit(lat, GaussianBasisRecipe{.file="valence_lowq_sr2_naq9.bsd"}, o);
    ASSERT_FALSE(r) << "an unjudged ball at accuracy 0 was admitted";
    EXPECT_EQ(r.Error().policy, "DensityBall");
    const std::string& w=r.Error().reason;
    EXPECT_NE(w.find("solid.densityEcut"), std::string::npos) << "names the first key: " << w;
    EXPECT_NE(w.find("solid.cutoffFactor"), std::string::npos) << "names the second key: " << w;
    EXPECT_NE(w.find("To fix this, please"), std::string::npos) << "the house form: " << w;
    EXPECT_EQ(w.find("RunOptions"), std::string::npos) << "names no C++ type: " << w;
    auto passes=[](const RunOptions& x, const char* why){ EXPECT_NO_THROW((void)SolidOptions(x)) << why; };
    { RunOptions x=o; x.solid.cutoffFactor=2.0;  passes(x, "a stated factor states the ball"); }
    { RunOptions x=o; x.solid.densityEcut=20.0;  passes(x, "a stated Ecut states the ball"); }
    { RunOptions x=o; x.accuracy.eps=1e-5;       passes(x, "a target: the pilot judges the ball"); }
    { RunOptions x=o; x.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; passes(x, "a plane-wave run has no density ball"); }
    { RunOptions x=o; x.solid.cutoffFactor=0.0;  EXPECT_THROW((void)SolidOptions(x), std::invalid_argument) << "a stated ball must be > 0"; }
}

// POLICY PartitionPeriodicCost (lane B 2026-12-08; text 2026-12-09): a size-adjusted site partition on a solid RUNS, and files a Warn row with
// the measured per-point cost of the widened image gather; an unshifted one files nothing.
TEST(SolidSetup, ASizeAdjustedPartitionOnASolidRunsAndWarnsOfItsGatherCost)
{
    const auto si=Materials::Get("Si_diamond");
    for (const auto shift : {qcMesh::PartitionShift::None, qcMesh::PartitionShift::TreutlerAhlrichs})
    {
        RunOptions o; o.solid.densityEcut=20.0; o.quadratureMesh=qcMesh::BeckeXCParams(); o.solid.quadratureMeshSymmetric=false;
        o.quadratureMesh->partition.shift=shift;
        const std::string tag=std::string("partition cost ")+(shift==qcMesh::PartitionShift::None ? "none" : "TA");
        { report::Run run(tag); (void)SolidSetup::Resolve(Lattice_3D(*si.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=BasisSetData::SIPP}, o); }
        const auto rows=PolicyRows(tag, "PartitionPeriodicCost");
        if (shift==qcMesh::PartitionShift::None) { EXPECT_TRUE(rows.empty()); continue; }
        ASSERT_EQ(rows.size(), 1u);
        EXPECT_EQ(rows[0].value("verdict",""), "warn") << rows[0].dump();
        // it quotes the MEASURED per-point build cost (Records/PartitionTable.md §5), not the loose bound's image count
        EXPECT_NE(rows[0].dump().find("Treutler-Ahlrichs mesh build measured x2.8-6.7"), std::string::npos) << rows[0].dump();
    }
}

// THE PARTITION IS NOT A SIZE (lane B 2026-12-08, found by the partition table: every NaF partition gave the same energy): a solid setup that
// swaps the run's mesh for the calibrated Becke recipe -- the kind alone sized by eps, an Auto resolved to Becke -- keeps the stated partition.
TEST(SolidSetup, ACalibratedBeckeRecipeKeepsTheStatedPartition)
{
    const auto si=Materials::Get("Si_diamond");
    for (const bool kindAlone : {true, false})
    {
        RunOptions o; o.solid.densityEcut=20.0; o.solid.quadratureMeshSymmetric=false;
        o.quadratureMesh=qcMesh::QuadratureMeshDefault();   // cellKind Auto
        if (kindAlone) { o.quadratureMesh->cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke); o.quadratureMeshKindOnly=true; }
        o.quadratureMesh->partition.cell=qcMesh::PartitionCell::SSF;
        std::shared_ptr<const SolidSetup> s;
        { report::Run run(kindAlone ? "partition kept: kind alone" : "partition kept: Auto");
          s=SolidSetup::Resolve(Lattice_3D(*si.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=BasisSetData::SIPP}, o); }
        EXPECT_EQ(s->quadratureMesh.partition.cell, qcMesh::PartitionCell::SSF) << (kindAlone ? "kind alone" : "Auto");
    }
}
