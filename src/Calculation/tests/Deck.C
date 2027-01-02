// Unit tests of the input deck's data layer (D-ENV step 6): typed options <-> JSON, --set, numbered revisions.
#include <gtest/gtest.h>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <nlohmann/json.hpp>
#include "forward.H"   // DeckTests: the restart fingerprint of a built calculation (SolidCalculation::Fingerprint is private)
import qchem.Hamiltonian.Factory;   // HubbardProjectorKind (the manifold projector-kind round trip)
import qchem.Deck;
import qchem.SolidCalculation;
import qchem.SCFParams;
import qchem.SCFAccelerator.Factory;   // AcceleratorParams (the acceleratorOptions round trip)
import qchem.SetupDecisions;          // SolidAcceleratorDefaults: the solid's recipe
import qchem.Mesh;
import qchem.Mesh.Recipe;          // UnitCellKind (the kind-alone xc.mesh test)
import qchem.Mesh.XCPolicy;        // QuadratureMeshDefault: a cell's stated mesh fills from it
import qchem.MoleculeSetup;        // kMolecularMeshDefault: a molecule's stated mesh fills from it
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)
import qchem.AtomSetup;            // kAtomMeshDefault: an atom's
import qchem.Materials;
import qchem.BasisSet.Gaussian.Point.BasisFiles;   // BasisFile: the shipped file the numbered-trim gate edits
import qchem.StructureData;   // MoleculeNames
import qchem.ChargeDensity.Seed;
import qchem.LASolver;
import qchem.SolidState;          // StateFingerprint, CompareSolidFingerprints
import qchem.SCFCap;              // BoundedSCF: the vlocRouting test builds the evaluator with one iteration
import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;   // AccuracyCalibration: the vlocRouting test states eta (no pilot)
import qchem.Reporting;           // the filed run: its grids.audit* rows (the write-only gate)
import qchem.Policy;              // policy::Rows: the run report's policy rows, in the saved record
import qchem.FaceMissing;         // FaceMissing: PrepareAs refuses a deck of another kind
import qchem.Parallel;            // ScopedWorkerThreads, WorkerThreads, BlasThreads: the run's threads key
// Two runs of the same deck agree to roundoff, not to the bit: a threaded reduction may sum in a different order on each run
// (7 ULP measured at 6 OpenMP threads on the 2026-12-08 cloud box).  User ruling 2026-12-08: fix the claim, not the summation order.
constexpr double kSameRunRoundoff=1e-12;   // relative

using namespace qchem;
using qchem::deck::json;
namespace fs = std::filesystem;

namespace {
}

TEST(Deck, DefaultOptionsRoundTripExactlyAndAreComplete)
{
    RunOptions o;
    const json j=deck::ToJson(o);
    RunOptions back; deck::FromJson(j,back);
    EXPECT_EQ(deck::ToJson(back), j);
    EXPECT_TRUE(j.at("solid").contains("tolerances")); EXPECT_TRUE(j.at("solid").at("tolerances").contains("screenEps"));   // a resolved deck lists every field
    EXPECT_EQ(j.at("seed"), "Default") << "the Auto rule, resolved by the setup (a lattice: IonicSAD)";
    SCFParams p; EXPECT_EQ(deck::ToJson([&]{SCFParams q; deck::FromJson(deck::ToJson(p),q); return q;}()), deck::ToJson(p));
}

// THE SMEARING (2026-12-10): `scf.smearing {kind, width[, order]}` names the flavour; `scf.smearingkT` is the width alone (a Fermi-Dirac
// kT on its own, as every deck before).  A Fermi-Dirac record keeps writing `smearingkT` exactly as it did, another flavour writes
// `smearing`; both round-trip.  Both keys in one object, an unknown kind, an order on a flavour without one: refused, naming the key.
TEST(Deck, SmearingNamesItsFlavourAndSmearingkTStaysTheFermiDiracWidth)
{
    auto read=[](const json& j){ SCFParams q; deck::FromJson(j,q); return q; };
    const SCFParams fd=read(json{{"smearingkT",0.01}});
    EXPECT_EQ(fd.SmearingKind, Smearing::Kind::FermiDirac);
    EXPECT_EQ(fd.SmearingkT, 0.01);
    EXPECT_TRUE(deck::ToJson(fd).contains("smearingkT"));
    EXPECT_FALSE(deck::ToJson(fd).contains("smearing")) << "a Fermi-Dirac record is unchanged";

    const SCFParams mv=read(json{{"smearing",{{"kind","mv"},{"width",0.005}}}});
    EXPECT_EQ(mv.SmearingKind, Smearing::Kind::MarzariVanderbilt);
    EXPECT_EQ(mv.SmearingkT, 0.005);
    const json jmv=deck::ToJson(mv);
    EXPECT_FALSE(jmv.contains("smearingkT"));
    EXPECT_EQ(jmv.at("smearing").at("kind"), "mv");
    EXPECT_EQ(deck::ToJson(read(jmv)), jmv) << "round trip";

    const SCFParams mp=read(json{{"smearing",{{"kind","mp"},{"width",0.01},{"order",2}}}});
    EXPECT_EQ(mp.SmearingFunction(), (Smearing{Smearing::Kind::MethfesselPaxton,0.01,2}));
    EXPECT_EQ(deck::ToJson(read(deck::ToJson(mp))), deck::ToJson(mp));
    EXPECT_EQ(read(json{{"smearing",{{"kind","mp"},{"width",0.01}}}}).SmearingOrder, 1) << "MP's default order";
    const SCFParams g=read(json{{"smearing",{{"kind","gaussian"},{"width",0.01}}}});
    EXPECT_EQ(g.SmearingFunction(), (Smearing{Smearing::Kind::MethfesselPaxton,0.01,0}));
    EXPECT_EQ(deck::ToJson(g).at("smearing").at("kind"), "gaussian");

    // A stage's smearingkT on a base that named a flavour re-states only the width.
    SCFParams staged=mv; deck::FromJson(json{{"smearingkT",0.002}}, staged);
    EXPECT_EQ(staged.SmearingKind, Smearing::Kind::MarzariVanderbilt);
    EXPECT_EQ(staged.SmearingkT, 0.002);

    auto refused=[&](const json& j){ try { (void)read(j); return std::string("NO THROW"); } catch (const std::exception& e) { return std::string(e.what()); } };
    EXPECT_NE(refused(json{{"smearingkT",0.01},{"smearing",{{"kind","mv"},{"width",0.01}}}}).find("both stated"), std::string::npos);
    EXPECT_NE(refused(json{{"smearing",{{"kind","cold"},{"width",0.01}}}}).find("fd, gaussian, mp, mv"), std::string::npos);
    EXPECT_NE(refused(json{{"smearing",{{"kind","mv"},{"width",0.01},{"order",1}}}}).find("order"), std::string::npos);
    EXPECT_NE(refused(json{{"smearing",{{"kind","mv"}}}}).find("width"), std::string::npos);
    EXPECT_NE(refused(json{{"smearing",{{"kind","mp"},{"width",0.01},{"order",6}}}}).find("order 6"), std::string::npos);
    EXPECT_NE(refused(json{{"smearing",{{"kind","mv"},{"width",0.01},{"sigma",1}}}}).find("unknown key"), std::string::npos);
}

// THE XC CHOICES are the run's `xc` object (user ruling 2026-11-09, V-XC-ONE-TERM step 3): `xc.fit` (the Vxc fit basis) and `xc.rho`
// ("exact" = rho[D], "fit" = the fit's projection P rho) round-trip, `--set xc.rho=fit` reads the same way, the record always states
// both, and the old flat `solid.vxcFit` is refused BY NAME (never silently ignored), as `basis.vet` was.
TEST(Deck, TheXCObjectHoldsTheFitAndTheRhoAndTheFlatVxcFitIsRetired)
{
    deck::RunSpec def; deck::FromJson(json{{"structure","Si_diamond"}}, def);
    EXPECT_EQ(deck::ToJson(def).at("xc").at("fit"),"Auto"); EXPECT_EQ(deck::ToJson(def).at("xc").at("rho"),"exact") << "the record states both, at their defaults";
    EXPECT_TRUE(deck::ToJson(def).contains("mesh")) << "the quadrature mesh is the run's: the top-level `mesh` (the quadratureMesh rename)";
    EXPECT_FALSE(deck::ToJson(def).at("xc").contains("mesh")) << "the record never writes the mesh's old place";
    json d={{"structure","Si_diamond"},{"xc",{{"fit","Delta"}}}};
    deck::ApplySet(d, "xc.rho=fit");
    deck::RunSpec r; deck::FromJson(d, r);
    EXPECT_EQ(r.opts.vxcFit, Hamiltonian::VxcFit::Delta);
    EXPECT_EQ(r.opts.xcRho, Hamiltonian::XCρ::Fit);
    const json j=deck::ToJson(r); deck::RunSpec back; deck::FromJson(j, back); EXPECT_EQ(deck::ToJson(back), j);
    EXPECT_FALSE(j.at("solid").contains("vxcFit")) << "the record never writes the retired key";
    deck::RunSpec bad;
    EXPECT_THROW(deck::FromJson(json{{"structure","Si_diamond"},{"xc",{{"rho","projected"}}}}, bad), std::runtime_error) << "rho is exact | fit";
    EXPECT_THROW(deck::FromJson(json{{"structure","Si_diamond"},{"xc",{{"fitt","Delta"}}}}, bad), std::runtime_error) << "typo guard";
    try { deck::FromJson(json{{"structure","Si_diamond"},{"solid",{{"vxcFit","Delta"}}}}, bad); FAIL() << "solid.vxcFit is retired, not ignored"; }
    catch (const std::runtime_error& e)
    {
        const std::string w=e.what();
        EXPECT_NE(w.find("solid.vxcFit"),std::string::npos) << w;
        EXPECT_NE(w.find("\"xc\": {\"fit\": \"Delta\"}"),std::string::npos) << "the refusal spells the replacement: " << w;
    }
}

// xc.mesh's KIND ALONE (controller ruling 2026-11-26): {"cellKind": "Becke"} with no recipe field is the Becke route sized by eps
// (RunOptions::quadratureMeshKindOnly), and the record writes it back as the kind alone; any recipe field beside it is a stated mesh.
TEST(Deck, TheBeckeKindAloneIsSizedByEpsAndRoundTripsAsTheKindAlone)
{
    deck::RunSpec k; deck::FromJson(json{{"structure","Si_diamond"},{"xc",{{"mesh",{{"cellKind","Becke"}}}}}}, k);
    EXPECT_TRUE(k.opts.quadratureMeshKindOnly);
    ASSERT_TRUE(k.opts.quadratureMesh);
    EXPECT_EQ(qcMesh::UnitCellKind(k.opts.quadratureMesh->cellKind), qcMesh::UnitCellKind::Becke);
    const json j=deck::ToJson(k);
    EXPECT_EQ(j.at("mesh"), (json{{"cellKind","Becke"}})) << "the kind alone, not a recipe that would read back as stated";
    deck::RunSpec back; deck::FromJson(j, back); EXPECT_TRUE(back.opts.quadratureMeshKindOnly); EXPECT_EQ(deck::ToJson(back), j);

    deck::RunSpec r; deck::FromJson(json{{"structure","Si_diamond"},{"xc",{{"mesh",{{"cellKind","Becke"},{"nRadial",40}}}}}}, r);
    EXPECT_FALSE(r.opts.quadratureMeshKindOnly) << "a recipe field beside the kind: a stated mesh";
    deck::RunSpec pk; deck::FromJson(json{{"structure","Si_diamond"},{"mesh",{{"cellKind","Becke"},{"partition","SSF"}}}}, pk);
    EXPECT_TRUE(pk.opts.quadratureMeshKindOnly) << "the partition is not a size: the kind and a partition are still sized by eps";
    EXPECT_EQ(pk.opts.quadratureMesh->partition.cell, qcMesh::PartitionCell::SSF);
    { const json j=deck::ToJson(pk); deck::RunSpec back; deck::FromJson(j, back);
      EXPECT_TRUE(back.opts.quadratureMeshKindOnly && back.opts.quadratureMesh->partition.cell==qcMesh::PartitionCell::SSF) << "round-trips: " << j.at("mesh").dump(); }
    deck::RunSpec u; deck::FromJson(json{{"structure","Si_diamond"},{"xc",{{"mesh",{{"cellKind","Uniform"}}}}}}, u);
    EXPECT_FALSE(u.opts.quadratureMeshKindOnly) << "the kind-alone form is Becke's (a uniform mesh has no climb)";
    deck::RunSpec d; deck::FromJson(json{{"structure","Si_diamond"}}, d);
    EXPECT_FALSE(d.opts.quadratureMeshKindOnly) << "unstated is not the kind alone";
}

// THE SITE PARTITION in the deck (user rulings 2026-12-08): `mesh.partition` is the three axes as an object {cell, normalisation, shift,
// laquaRCut}, or a published paper's name as the shorthand; the record writes the object; a typo, an unknown paper and a beckeOrder stated
// beside SSF (which has no order) are refused; a gradient or relax on Laqua's normalisation is refused before its SCF (policy PartitionForces).
TEST(Deck, AMeshStatesItsPartitionByAxesOrByPaperName)
{
    using PC=qcMesh::PartitionCell; using PN=qcMesh::PartitionNormalisation; using PS=qcMesh::PartitionShift;
    auto read=[](const json& mesh){ deck::RunSpec r; deck::FromJson(json{{"structure","Si_diamond"},{"mesh",mesh}}, r); return r; };
    auto msg=[](const json& d) -> std::string
    { try { deck::RunSpec r; deck::FromJson(d,r); deck::Resolve(r); return "NO THROW"; } catch (const std::runtime_error& e) { return e.what(); } };
    struct Paper { const char* name; PC c; PN n; PS s; };
    for (const Paper& p : {Paper{"Becke",PC::Becke,PN::Plain,PS::None}, Paper{"BeckeSizeAdjusted",PC::Becke,PN::Plain,PS::BraggSlater},
                           Paper{"TreutlerAhlrichs",PC::Becke,PN::Plain,PS::TreutlerAhlrichs}, Paper{"SSF",PC::SSF,PN::Plain,PS::None},
                           Paper{"ModifiedBecke",PC::Becke,PN::Laqua,PS::None}})
    {
        const deck::RunSpec r=read({{"cellKind","Becke"},{"nRadial",40},{"partition",p.name}});
        ASSERT_TRUE(r.opts.quadratureMesh) << p.name;
        const qcMesh::PartitionRecipe& q=r.opts.quadratureMesh->partition;
        EXPECT_TRUE(q.cell==p.c && q.normalisation==p.n && q.shift==p.s) << p.name;
        const json j=deck::ToJson(r);
        EXPECT_TRUE(j.at("mesh").at("partition").is_object()) << "the record writes the axes";
        deck::RunSpec back; deck::FromJson(j, back); EXPECT_EQ(deck::ToJson(back), j) << p.name << " round-trips";
    }
    const deck::RunSpec o=read({{"cellKind","Becke"},{"nRadial",40},{"partition",{{"cell","SSF"},{"normalisation","Laqua"},{"shift","TreutlerAhlrichs"},{"laquaRCut",6.0}}}});
    EXPECT_EQ(o.opts.quadratureMesh->partition.laquaRCut, 6.0);
    EXPECT_EQ(o.opts.quadratureMesh->partition.shift, PS::TreutlerAhlrichs);
    EXPECT_FALSE(deck::ToJson(o).at("mesh").contains("beckeOrder")) << "SSF has no order: the record writes none";
    EXPECT_NE(msg({{"structure","Si_diamond"},{"mesh",{{"partition","Voronoi"}}}}).find("not a published partition"), std::string::npos);
    EXPECT_NE(msg({{"structure","Si_diamond"},{"mesh",{{"partition",{{"cel","SSF"}}}}}}).find("cel"), std::string::npos) << "typo guard";
    EXPECT_NE(msg({{"structure","Si_diamond"},{"mesh",{{"partition","SSF"},{"beckeOrder",3}}}}).find("no order"), std::string::npos);
    const std::string relax=msg({{"structure","Si_diamond"},{"solid",{{"meshSymmetric",false}}},{"mesh",{{"cellKind","Becke"},{"partition","ModifiedBecke"}}},
                                 {"scf",{{"minFD",2e-7}}},{"postSCF",{{{"gradient",json::object()}}}}});
    EXPECT_NE(relax.find("Laqua"), std::string::npos) << relax;
}

// THE RUN'S QUADRATURE MESH IS THE TOP-LEVEL `mesh` (user 2026-12-07, "yes rename it, quadratureMesh is fine": the mesh also carries the
// Hartree, the pseudopotential, the seed and the Δρ measure).  The old names keep reading as aliases -- `xc.mesh`, `solid.xcMeshSymmetric`,
// the postSCF `xcMeshAudit` -- to the SAME run; the record writes the new names; a deck stating both spellings is refused.
TEST(Deck, TheMeshIsTopLevelAndItsOldNamesReadAsAliases)
{
    auto msg=[](const json& d) -> std::string
    { try { deck::RunSpec r; deck::FromJson(d,r); return "NO THROW"; } catch (const std::runtime_error& e) { return e.what(); } };
    const json mesh={{"cellKind","Becke"},{"nRadial",60},{"angularDegree",35}};
    for (const char* structure : {"Si_diamond","H2O"})
    {
        deck::RunSpec top; deck::FromJson(json{{"structure",structure},{"mesh",mesh}}, top);
        deck::RunSpec old; deck::FromJson(json{{"structure",structure},{"xc",{{"mesh",mesh}}}}, old);
        ASSERT_TRUE(top.opts.quadratureMesh && old.opts.quadratureMesh) << structure;
        EXPECT_EQ(deck::ToJson(top), deck::ToJson(old)) << structure << ": the alias reads to the same run";
        EXPECT_EQ(top.opts.quadratureMesh->nRadial, 60);
        const json j=deck::ToJson(old);
        EXPECT_TRUE(j.contains("mesh")) << structure;
        EXPECT_FALSE(j.contains("xc") && j.at("xc").contains("mesh")) << structure << ": the record writes the new place only";
        const std::string both=msg({{"structure",structure},{"mesh",mesh},{"xc",{{"mesh",mesh}}}});
        EXPECT_NE(both.find("'mesh' and 'xc.mesh' are both stated"), std::string::npos) << both;
    }
    deck::RunSpec s; deck::FromJson(json{{"structure","Si_diamond"},{"solid",{{"xcMeshSymmetric",false}}}}, s);
    EXPECT_EQ(s.opts.solid.quadratureMeshSymmetric, std::optional<bool>(false)) << "solid.xcMeshSymmetric reads as meshSymmetric";
    EXPECT_TRUE(deck::ToJson(s).at("solid").contains("meshSymmetric"));
    EXPECT_FALSE(deck::ToJson(s).at("solid").contains("xcMeshSymmetric")) << "the record writes the new name only";
    EXPECT_NE(msg({{"structure","Si_diamond"},{"solid",{{"xcMeshSymmetric",false},{"meshSymmetric",false}}}}).find("both stated"), std::string::npos);
    deck::RunSpec a; deck::FromJson(json{{"structure","NaF_rocksalt"},{"postSCF",{{{"xcMeshAudit",json::object()}}}}}, a);
    ASSERT_EQ(a.postSCF.size(), 1u);
    EXPECT_EQ(a.postSCF[0].kind, deck::RunSpec::PostAction::Kind::MeshAudit);
    EXPECT_TRUE(deck::ToJson(a).at("postSCF").at(0).contains("meshAudit")) << "the record writes the action's new name";
}

// SCFParams gates (2026-11-02): an OFF gate is spelled "off" -- in the deck and in the record it writes (the 1e30 sentinel is retired);
// a number >= 1e30, which every record wrote before, still reads as off; anything else that is not a number is refused.  The step
// floor minRelaxRo rides the same round trip.
TEST(Deck, AnOffGateIsSpelledOffAndTheRetiredSentinelStillReadsAsOff)
{
    SCFParams p;
    deck::FromJson(json{{"minDeltaE","off"},{"minFD",1e30},{"minVirial",4e-2},{"minRelaxRo",0.1}}, p);
    EXPECT_FALSE(p.MinΔE);
    EXPECT_FALSE(p.MinFD) << "the retired sentinel reads as off";
    ASSERT_TRUE(p.MinVirial); EXPECT_EQ(*p.MinVirial, 4e-2);
    EXPECT_EQ(p.MinRelaxRo, 0.1);
    const json j=deck::ToJson(p);
    EXPECT_EQ(j.at("minDeltaE"), "off");
    EXPECT_EQ(j.at("minFD"), "off") << "the record spells it, never 1e30";
    EXPECT_EQ(j.at("minDeltaFD"), "off") << "off by default";
    EXPECT_EQ(j.at("minRelaxRo"), 0.1);
    SCFParams back; deck::FromJson(j, back);
    EXPECT_EQ(deck::ToJson(back), j);
    EXPECT_THROW(deck::FromJson(json{{"minDeltaE","none"}}, p), std::runtime_error);
    EXPECT_THROW(deck::FromJson(json{{"minFD",true}}, p), std::runtime_error);
}

// A NaN cannot reach a run through a JSON file (a deck, a potential, a density, a structure): JSON has no NaN, and a number past the
// double's range is refused rather than read as inf.  So the JSON readers need no check of their own (the text and HDF5 readers have one).
TEST(Deck, JSONTextHoldsNoNaNAndNoOverflow)
{
    for (const char* text : {R"({"smearingkT": NaN})", R"({"smearingkT": nan})", R"({"smearingkT": -Infinity})", R"({"smearingkT": 1e999})"})
        EXPECT_THROW((void)json::parse(text), json::exception) << text;
    SCFParams p;
    EXPECT_THROW(deck::FromJson(json::parse(R"({"smearingkT": null})"), p), std::exception) << "null, which is how a NaN is WRITTEN, is not a number";
}

// THE ACCELERATOR CHAIN'S KNOBS ARE DECK KEYS (2026-11-02, OpenWork §3 "Accelerator knobs unreachable from the facades"): every field of
// AcceleratorParams but the facade's own ladderStartOnGDM, set to a NON-default value, survives FromJson -> ToJson; a deck that
// omits the section keeps the production defaults; a misspelled key is refused (the typo guard reaches the nested objects).
TEST(Deck, AcceleratorOptionsAreDeckKeysAndRoundTrip)
{
    const json a={{"diis",{{"nProj",6},{"engageBelowFD",0.05},{"svTol",2e-9},{"svTolRel",3e-4}}},
                  {"gdm",{{"engageBelowFD",0.5},{"trust",0.2},{"trustBackoff",0.3},{"trustMin",2e-4},{"pcFloor",0.05},{"aufbauTol",1e-5},{"aufbauMaxRepicks",4},
                         {"direction","LBFGS"},{"partition","Joint"},{"lbfgsDepth",5}}},
                  {"ladder",{{"gdm",{{"engageBelowFD",2.0},{"trust",0.4},{"trustBackoff",0.5},{"trustMin",1e-3},{"pcFloor",0.2},{"aufbauTol",2e-5},{"aufbauMaxRepicks",3},
                                     {"direction","LBFGS"},{"partition","PerBlock"},{"lbfgsDepth",12}}},
                             {"eThresh",2e-8},{"stall",7},{"floor",3e-8},{"switchAt",2e-6},{"signal","Error"}}}};
    SCFAccelerators::AcceleratorParams o; deck::FromJson(a, o);
    EXPECT_EQ(o.diis->Nproj, 6u); EXPECT_EQ(o.diis->SVTolRel, 3e-4); EXPECT_EQ(o.gdm->AufbauMaxRepicks, 4); EXPECT_EQ(o.ladderGdm->Trust, 0.4);
    EXPECT_EQ(o.gdm->DirectionModel, SCFAccelerators::GDMParams::Direction::LBFGS); EXPECT_EQ(o.gdm->BlockPartition, SCFAccelerators::GDMParams::Partition::Joint);
    EXPECT_EQ(o.ladderGdm->LBFGSDepth, 12u);
    EXPECT_EQ(o.ladderStall, 7); EXPECT_EQ(o.ladderSwitchAt, 2e-6); EXPECT_EQ(o.ladderSignal, SCFAccelerators::ScheduleSignal::Error);
    EXPECT_EQ(deck::ToJson(o), a) << "every key written back, none dropped or renamed";
    const SCFAccelerators::AcceleratorParams def=SolidAcceleratorDefaults();   // the solid's recipe: the policy layer's, not the library struct's
    deck::RunSpec r; deck::FromJson(json{{"structure","Si_diamond"}}, r);
    EXPECT_EQ(deck::ToJson(r).at("acceleratorOptions"), deck::ToJson(def)) << "an omitted section is the production recipe";
    deck::FromJson(json{{"structure","Si_diamond"},{"acceleratorOptions",a}}, r);
    EXPECT_EQ(deck::ToJson(r).at("acceleratorOptions"), a) << "the record carries the run's knobs";
    EXPECT_THROW(deck::FromJson(json{{"diis",{{"nproj",6}}}}, o), std::runtime_error);
    EXPECT_THROW(deck::FromJson(json{{"ladder",{{"signal","Energy"}}}}, o), std::runtime_error);
    EXPECT_THROW(deck::FromJson(json{{"gdm",{{"direction","BFGS"}}}}, o), std::runtime_error);
}

TEST(Deck, NonDefaultValuesSurviveTheRoundTrip)
{
    RunOptions o;
    o.Nelec=48; o.multiplicity=1; o.spin=SpinGroup::Polarized; o.species={{"Mn",15},{"O",6}}; o.solid.kShift=rvec3_t(0.25,0,0.5);
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform; o.ortho=qchem::CholeskyPivoted; o.imposeSymmetry=true; o.spins={1,-1,0,0};
    o.solid.siteCharges={2,2,-2,-2};
    o.solid.tolerances.screenEps=1e-8; o.solid.tolerances.mgridEcuts={53.3,17.8}; SolidQuadratureMesh(o).beckeEps=1e-7; SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    o.solid.hubbard.push_back(HubbardU_OrthoAtomic(0,2,4.0));
    const json j=deck::ToJson(o);
    RunOptions back; deck::FromJson(j,back);
    EXPECT_EQ(deck::ToJson(back), j);
    EXPECT_EQ(back.species.size(),2u); EXPECT_EQ(back.species[0].first,"Mn"); EXPECT_EQ(back.solid.tolerances.screenEps,1e-8);
    EXPECT_EQ(back.solid.siteCharges,(std::vector<int>{2,2,-2,-2}));
    ASSERT_EQ(back.solid.hubbard.size(),1u); EXPECT_TRUE(back.solid.hubbard[0].orthoAtomic); EXPECT_NEAR(back.solid.hubbard[0].U,4.0/27.211386245988,1e-15);
}

// HubbardProjectorPlan D7 + increment 5: a manifold names its projector kind; the DEFAULT is pseudo-atomic, siteLMultiplets
// is said, the name round-trips, and a misspelled kind is refused.  The retired site-LMultiplet contraction: an old record's
// inert defaults ("radial": [], "atomicRadial": false) still load; asking for a contraction is refused, naming the fix.
TEST(Deck, AHubbardManifoldNamesItsProjectorKind)
{
    using qchem::Hamiltonian::HubbardProjectorKind;
    RunOptions o;
    deck::FromJson(json{{"solid",json{{"hubbard",{{{"site",0},{"l",2},{"U_eV",4.0}},{{"site",1},{"l",1},{"projector","siteLMultiplets"}}}}}}}, o);
    ASSERT_EQ(o.solid.hubbard.size(),2u);
    EXPECT_EQ(o.solid.hubbard[0].projector, HubbardProjectorKind::PseudoAtomic) << "the default since increment 5";
    EXPECT_EQ(o.solid.hubbard[1].projector, HubbardProjectorKind::SiteLMultiplets);
    const json j=deck::ToJson(o).at("solid").at("hubbard");
    EXPECT_EQ(j[0].at("projector"), "pseudoAtomic");
    EXPECT_EQ(j[1].at("projector"), "siteLMultiplets");
    RunOptions back; deck::FromJson(json{{"solid",json{{"hubbard",j}}}}, back);
    EXPECT_EQ(back.solid.hubbard[1].projector, HubbardProjectorKind::SiteLMultiplets);
    RunOptions alias; deck::FromJson(json{{"solid",json{{"hubbard",{{{"site",0},{"l",1},{"projector","siteShells"}}}}}}}, alias);
    EXPECT_EQ(alias.solid.hubbard[0].projector, HubbardProjectorKind::SiteLMultiplets) << "the pre-V-NO-SHELL value keeps reading as an alias";
    EXPECT_THROW(deck::FromJson(json{{"solid",json{{"hubbard",{{{"site",0},{"projector","pseudoatomic"}}}}}}}, o), std::runtime_error);
    EXPECT_NO_THROW(deck::FromJson(json{{"solid",json{{"hubbard",{{{"site",0},{"radial",json::array()},{"atomicRadial",false}}}}}}}, o));
    EXPECT_THROW(deck::FromJson(json{{"solid",json{{"hubbard",{{{"site",0},{"atomicRadial",true}}}}}}}, o), std::runtime_error);
    EXPECT_THROW(deck::FromJson(json{{"solid",json{{"hubbard",{{{"site",0},{"radial",{0.5,0.5}}}}}}}}, o), std::runtime_error);
}

TEST(Deck, AMissingKeyKeepsTheDefaultAndAnUnknownKeyThrowsNamingTheLegalOnes)
{
    RunOptions o; deck::FromJson(json{{"Nelec",8}}, o);
    EXPECT_EQ(o.Nelec,8); EXPECT_FALSE(o.solid.cutoffFactor.has_value()) << "an unstated ball factor stays unstated: the solid fills it (and refuses it at accuracy 0)";
    try { deck::FromJson(json{{"solid",json{{"tolerances",{{"screenEPS",1e-8}}}}}}, o); FAIL() << "a typo'd key must throw"; }
    catch (const std::runtime_error& e)
    {
        const std::string m=e.what();
        EXPECT_NE(m.find("tolerances.screenEPS"),std::string::npos) << m;
        EXPECT_NE(m.find("screenEps"),std::string::npos) << "the message names the legal keys: " << m;
    }
    EXPECT_THROW(deck::FromJson(json{{"seed","IonicSAd"}}, o), std::runtime_error);      // an enum name is exact
    EXPECT_THROW(deck::FromJson(json{{"solid",json{{"kShift",{1,2}}}}}, o), std::runtime_error);
    EXPECT_THROW(deck::FromJson(json{{"species",{{"Si"}}}}, o), std::runtime_error);
}

TEST(Deck, SetAppliesADottedPathAndParsesTheValue)
{
    json d=deck::ToJson(RunOptions{});
    deck::ApplySet(d,"solid.tolerances.screenEps=1e-8");
    deck::ApplySet(d,"imposeSymmetry=true");
    deck::ApplySet(d,"seed=Uniform");                 // a bare word is a string
    deck::ApplySet(d,"solid.kShift.1=0.5");                 // an array index
    RunOptions o; deck::FromJson(d,o);
    EXPECT_EQ(o.solid.tolerances.screenEps,1e-8); EXPECT_TRUE(o.imposeSymmetry);
    EXPECT_EQ(o.seed,qchem::ChargeDensity::SeedStrategy::Uniform); EXPECT_EQ(o.solid.kShift.y,0.5);
    EXPECT_THROW(deck::ApplySet(d,"noequals"),std::runtime_error);
    EXPECT_THROW(deck::ApplySet(d,"a..b=1"),std::runtime_error);
    EXPECT_THROW(deck::ApplySet(d,"solid.kShift.7=1"),std::runtime_error);
    json bad=d; deck::ApplySet(bad,"solid.tolerances.nope=1");
    EXPECT_THROW(deck::FromJson(bad,o),std::runtime_error) << "a --set typo is caught when the result is read";
}

TEST(Deck, RevisionsAreNumberedNeverReusedAndTheFileIsTheCompleteRecord)
{
    qchem::testsupport::ScratchDir scratch("rev");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    const fs::path a=deck::ClaimRevision(dir,"MnO"), b=deck::ClaimRevision(dir,"MnO"), c=deck::ClaimRevision(dir,"NaF");
    EXPECT_EQ(a.filename(),"MnO.r001.json"); EXPECT_EQ(b.filename(),"MnO.r002.json"); EXPECT_EQ(c.filename(),"NaF.r001.json");
    EXPECT_TRUE(fs::exists(a)) << "a claim creates the file, so a parallel job sees the number as taken";

    RunOptions o; o.Nelec=96; o.solid.tolerances.screenEps=1e-8;
    deck::Provenance pv; pv.commandLine="gpwprobe --deck in.json --set tolerances.screenEps=1e-8"; pv.overrides={"tolerances.screenEps=1e-8"};
    pv.codeVersion="abc123"; pv.ignoredEnvironment={"GPW_SCREEN_EPS"};
    deck::WriteRevision(b, json{{"solid",deck::ToJson(o)}}, pv);

    const json raw=json::parse(std::ifstream(b));
    EXPECT_EQ(raw.at("deck").at("schema"),deck::kSchemaVersion);
    EXPECT_EQ(raw.at("provenance").at("overrides")[0],"tolerances.screenEps=1e-8");
    EXPECT_EQ(raw.at("provenance").at("ignoredEnvironment")[0],"GPW_SCREEN_EPS");
    EXPECT_TRUE(raw.at("provenance").contains("activeEnvironment"));
    EXPECT_FALSE(raw.at("provenance").contains("parent")) << "no input deck, no parent";

    // a run that starts FROM a revision names it as its parent
    deck::Provenance child=pv; child.inputDeck=b;
    const fs::path c2=deck::ClaimRevision(dir,"MnO");
    deck::WriteRevision(c2, json{{"solid",deck::ToJson(o)}}, child);
    EXPECT_EQ(json::parse(std::ifstream(c2)).at("provenance").at("parent"),"MnO.r002.json");

    const json run=deck::LoadDeck(b,"abc123");          // header stripped; same code version = silent
    RunOptions back; deck::FromJson(run.at("solid"),back);
    EXPECT_EQ(back.Nelec,96); EXPECT_EQ(back.solid.tolerances.screenEps,1e-8);
    fs::remove_all(dir);
}

TEST(Deck, ALaterSchemaIsRefusedAndAHandWrittenDeckIsThePayload)
{
    qchem::testsupport::ScratchDir scratch("schema");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    { std::ofstream(dir/"new.json") << R"({"deck":{"schema":999},"run":{}})"; }
    EXPECT_THROW(deck::LoadDeck(dir/"new.json","x"),std::runtime_error);
    { std::ofstream(dir/"hand.json") << R"({"solid":{"Nelec":8}})"; }
    EXPECT_EQ(deck::LoadDeck(dir/"hand.json","x").at("solid").at("Nelec"),8);
    fs::remove_all(dir);
}

// ---- the structure section is a NAME ----
TEST(Deck, TheStructureIsANameAndTheMaterialSuppliesSpeciesAndElectrons)
{
    deck::RunSpec r; deck::FromJson(json{{"structure","Si_diamond"},{"scf",{{"NMaxIter",50}}}}, r);
    EXPECT_EQ(r.opts.scf.NMaxIter,50u);
    EXPECT_EQ(r.opts.Nelec,0); EXPECT_TRUE(r.opts.species.empty()) << "unstated = derive";
    const auto m=deck::Resolve(r);
    EXPECT_EQ(r.opts.Nelec,8); ASSERT_EQ(r.opts.species.size(),1u); EXPECT_EQ(r.opts.species[0].first,"Si");
    EXPECT_EQ(m.cell->GetNumAtoms(),2u);
    const json resolved=deck::ToJson(r);                       // the record: complete, and it reloads to the same thing
    EXPECT_EQ(resolved.at("structure"),"Si_diamond"); EXPECT_EQ(resolved.at("Nelec"),8) << "schema 2: the electron count is a top-level key";
    deck::RunSpec again; deck::FromJson(resolved,again); EXPECT_EQ(deck::ToJson(again),resolved);
}

// A stated per-element valence (a SEMICORE pseudopotential) changes the electron count the run derives: NaF with Na q9 holds 9+7
// electrons, not the material's 1+7 (2026-10-31: until then Nelec was taken from the material's species, a cell charged +8, silently).
TEST(Deck, AStatedSpeciesValenceSetsTheDerivedElectronCount)
{
    deck::RunSpec r; deck::FromJson(json{{"structure","NaF_rocksalt"},{"species",json::array({json::array({"Na",9}),json::array({"F",7})})}}, r);
    deck::Resolve(r);
    EXPECT_EQ(r.opts.Nelec,16);
    deck::RunSpec plain; deck::FromJson(json{{"structure","NaF_rocksalt"}}, plain);
    deck::Resolve(plain);
    EXPECT_EQ(plain.opts.Nelec,8) << "the material's own q1 Na";
}

TEST(Deck, AStatedValenceOverridesTheMaterialAndBadStructuresAreRefused)
{
    deck::RunSpec r; deck::FromJson(json{{"structure","Si_diamond"},{"Nelec",6}}, r);
    deck::Resolve(r); EXPECT_EQ(r.opts.Nelec,6) << "an explicit Nelec (a charged cell) is honoured";
    EXPECT_THROW(deck::FromJson(json{{"solid",json::object()}}, r), std::runtime_error);                 // structure is required
    EXPECT_THROW(deck::FromJson(json{{"structure","Si_diamond"},{"lattice",{{"a",10.0}}}}, r), std::runtime_error);   // no restating the structure
    deck::RunSpec bad; bad.structure="NoSuchMaterial";
    try { deck::Resolve(bad); FAIL(); }
    catch (const std::runtime_error& e)
    {
        EXPECT_NE(std::string(e.what()).find("Si_diamond"),std::string::npos) << "lists the known names";
        EXPECT_NE(std::string(e.what()).find("a user material must be inlined in the deck"),std::string::npos) << "a deck never names a user material: it says to inline it (controller ruling 2026-11-09)";
    }
    deck::RunSpec mol; mol.structure=StructureData::MoleculeNames().front();
    EXPECT_THROW(deck::Resolve(mol), std::runtime_error);
}

// ---- a molecule and an atom are decks too (V-FACADE-PARITY P0c): the structure decides the kind, each kind reads its own keys ----
TEST(Deck, TheStructureDecidesTheKindAndEachKindReadsItsOwnKeys)
{
    auto read=[](const json& j){ deck::RunSpec r; deck::FromJson(j,r); return r; };
    EXPECT_EQ(deck::KindOf(read({{"structure","Si_diamond"}})), deck::RunKind::Solid);
    EXPECT_EQ(deck::KindOf(read({{"structure","H2O"}})),        deck::RunKind::Molecule);
    EXPECT_EQ(deck::KindOf(read({{"structure","B"}})),          deck::RunKind::Atom) << "a molecules.json entry of ONE atom is the radial atom";

    // the molecule's `basis` is the solid's key, read into RunOptions::Molecule; the record reloads to the same spec
    const deck::RunSpec m=read({{"structure","H2O"},{"basis",{{"data","dzvp"},{"engine","MnD"}}},{"symmetryTol",1e-3}});
    EXPECT_EQ(m.opts.molecule.basis,"dzvp"); EXPECT_EQ(m.opts.molecule.engine,Engine::MnD); EXPECT_EQ(m.opts.symmetryTol,1e-3);
    // a stated mix of integral engines: a default, and the groups another engine computes
    const json mixed={{"structure","H2O"},{"basis",{{"data","dzvp"},{"engine",{{"default","MnD"},{"fourCentre","LibCint"}}}}}};
    const BasisSet::Gaussian::EngineChoice fourCentreOnLibcint(Engine::MnD, {{BasisSet::Gaussian::IntegralGroup::FourCentre,Engine::LibCint}});
    EXPECT_EQ(read(mixed).opts.molecule.engine, fourCentreOnLibcint);
    EXPECT_EQ(read(deck::ToJson(read(mixed))).opts.molecule.engine, fourCentreOnLibcint) << "the record states the same mix";
    const deck::RunSpec unstated=read({{"structure","H2O"},{"basis",{{"data","dzvp"}}}});
    EXPECT_FALSE(unstated.opts.molecule.engine) << "an engine the deck does not state is not stated";
    EXPECT_EQ(deck::ToJson(unstated).at("basis").at("engine"), "LibCint") << "the record names the engine the run has";
    const json oneGroup={{"structure","H2O"},{"basis",{{"data","dzvp"},{"engine",{{"fourCentre","MnD"}}}}}};
    const BasisSet::Gaussian::EngineChoice fourCentreOnOurs(Engine::LibCint, {{BasisSet::Gaussian::IntegralGroup::FourCentre,Engine::MnD}});
    EXPECT_EQ(read(oneGroup).opts.molecule.engine, fourCentreOnOurs) << "the other groups have the default engine";
    EXPECT_THROW(read({{"structure","H2O"},{"basis",{{"data","dzvp"},{"engine",{{"fourCenter","LibCint"}}}}}}), std::runtime_error) << "an unknown group";
    const json mj=deck::ToJson(m);
    EXPECT_EQ(mj.at("model"),"PBE0") << "the molecule's record writes ITS default model";
    EXPECT_EQ(mj.at("pp"),"") << "...and all-electron";
    for (const char* k : {"solid","kmesh","Nelec","charge","ortho","orthoTol","atom"}) EXPECT_FALSE(mj.contains(k)) << k << ": a molecule refuses it, so its record never writes it";
    EXPECT_FALSE(mj.contains("spins")) << "unstated: a molecule writes its spins (a widening restore's seed) only when stated";
    EXPECT_EQ(deck::ToJson(read(mj)), mj) << "the molecule's record reloads to itself";

    // the atom's block, every field round-tripped
    const json aj={{"structure","B"},{"model","LDA"},{"atom",{{"type","Gaussian"},{"basisPool","High"},{"N",12},{"emin",0.05},{"emax",5e3},
                   {"exponentsByL",{{{"l",1},{"exponents",{0.3,1.2}}}}},{"configuration","[He]2s2 2p1"},
                   {"xc",{{"kind","SlaterXalpha"},{"alpha",0.7},{"libxcId",1}}}}}};
    const deck::RunSpec a=read(aj);
    EXPECT_EQ(a.opts.atom.type,AtomType::Gaussian); EXPECT_EQ(a.opts.atom.N,12); EXPECT_EQ(a.opts.atom.exponentsByL.size(),1u);
    ASSERT_TRUE(a.opts.atom.xc); EXPECT_EQ(a.opts.atom.xc->alpha,0.7);
    const json arec=deck::ToJson(a);
    for (const char* k : {"basis","solid","kmesh","multiplicity","imposeSymmetry"}) EXPECT_FALSE(arec.contains(k)) << k << ": an atom refuses it";
    EXPECT_EQ(arec.at("pp"),"") << "an atom writes its pp (all-electron unless stated), as every kind does";
    EXPECT_EQ(deck::ToJson(read(arec)), arec) << "the atom's record reloads to itself";

    // refused by name: the periodic-only keys, the solid-only basis keys, a basis for the radial atom
    auto refuses=[&](const json& j, const std::string& phrase)
    {
        try { read(j); ADD_FAILURE() << j.dump() << " was accepted"; }
        catch (const std::runtime_error& e) { EXPECT_NE(std::string(e.what()).find(phrase),std::string::npos) << e.what(); }
    };
    refuses({{"structure","H2O"},{"kmesh",{2,2,2}}}, "no Brillouin zone");
    refuses({{"structure","H2O"},{"postSCF",json::array()}}, "periodic run");
    refuses({{"structure","H2O"},{"basis",{{"data","dzvp"},{"autoTrim",true}}}}, "unknown key 'basis.autoTrim'");
    refuses({{"structure","B"},{"basis",{{"data","dzvp"}}}}, "its 'atom' block");
    refuses({{"structure","B"},{"atom",{{"accelerator",{{"NProj",6}}}}}}, "'acceleratorOptions'");   // the retired json escape hatch, its new home named
    refuses({{"structure","B"},{"atom",{{"pseudopotential",true}}}}, "REAL net charge");   // retired with the charge's old meaning: never reread
    refuses({{"structure","B"},{"atom",{{"valence",4}}}}, "'species'");
    // the options a kind does not consume are refused by ITS view when the run is prepared (policy ForeignOption)
    deck::RunSpec x=read({{"structure","Si_diamond"},{"xalpha",0.6}});
    EXPECT_THROW(deck::Prepare(x), std::exception) << "a solid refuses xalpha";
}

// ---- a deck RUNS, and runs exactly what the options say (the Si CP2K anchor, GPW_Si.Γ_Imp_CP2K's recipe) ----
import qchem.Lattice_3D;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;
TEST(Deck, ADeckRunMeetsTheCP2KAnchorAndItsRecordReloads_Si_Gamma)
{
    const json payload={
        {"structure","Si_diamond"}, {"basis",{{"data","SIPP_SR"}}},
        {"imposeSymmetry",true},{"solid",{{"densityEcut",20.0}}},
        {"scf",{{"NMaxIter",60},{"minDeltaRhoPerElectron",1e-3},{"minDeltaE",1e-6},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"},{"startingRelaxRo",0.3},{"mergeTol",1e-4}}}};
    deck::RunSpec spec; deck::FromJson(payload,spec);

    qchem::testsupport::ScratchDir scratch("run");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    deck::Provenance pv; pv.commandLine="test"; pv.codeVersion="t";
    const deck::RunOutcome out=deck::Run(spec,pv,dir);
    ASSERT_TRUE(out.converged) << out.summary;
    ASSERT_TRUE(out.energy.has_value());
    EXPECT_NEAR(*out.energy, -7.11506, 2e-3) << "the CP2K FCC-Si Gamma anchor (grid-gap tolerance)";

    // the record exists, is r001, and reloads to the SAME deck (defaults filled in, structure still a name)
    EXPECT_EQ(out.revision.filename(),"Si_diamond.r001.json");
    deck::RunSpec again; deck::FromJson(deck::LoadDeck(out.revision,"t"),again);
    EXPECT_EQ(again.structure,"Si_diamond"); EXPECT_EQ(again.opts.Nelec,8) << "the resolved deck records the derived electron count";

    // "the deck path adds nothing" is TWO claims, each at its own seam, neither an SCF twin: the deck and the by-hand route resolve the
    // same inputs bit for bit (TheDeckAndTheByHandRouteResolveTheSameInputsBitForBit_Si_Gamma, no SCF), and Run is Prepare + Converge
    // (PrepareStopsBeforeTheSCFAndRunIsPreparePlusConverge).  The by-hand SCF that stood here compared a pre-built basis's UNSNAPPED cell with
    // the deck's snapped one: a different input by 2e-15 bohr, 4-7 ULP in E by thread count (the day-20 box, 2026-12-08).
    fs::remove_all(dir);
}

// ---- THE DECK ROUTE AND THE BY-HAND ROUTE RESOLVE THE SAME INPUTS, bit for bit, with no SCF (user 2026-12-08: "a demarcation point between
// setting up all the input structs (SCFParams, Grid params, structure, basis sets) and starting the run.  A unit test could then check
// that all the input structs/objects are bit identical between the two routes, and skip the SCF part.").  The seam is deck::Setup, what
// Prepare hands SolidCalculation::Prepare; deck::ToJson(SolidSetup) records every input at full precision, so == is a bit comparison.
// The by-hand twin hands the setup a basis RECIPE, as the deck does: the setup snaps the cell onto its group, THEN builds the basis on
// the snapped atoms.  A PRE-BUILT basis is centred on the stated atoms, which the setup cannot move, so it does not snap (SnappedToSymmetry's
// basisBuilt): a different input, by ~2e-15 bohr -- the day-20 box's 7-ULP SCF miss (2026-12-08), which this test names in a second.
TEST(Deck, TheDeckAndTheByHandRouteResolveTheSameInputsBitForBit_Si_Gamma)
{
    const json payload={
        {"structure","Si_diamond"}, {"basis",{{"data","SIPP_SR"}}},
        {"imposeSymmetry",true},{"solid",{{"densityEcut",20.0}}},
        {"scf",{{"NMaxIter",60},{"minDeltaRhoPerElectron",1e-3},{"minDeltaE",1e-6},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"},{"startingRelaxRo",0.3},{"mergeTol",1e-4}}}};
    deck::RunSpec spec; deck::FromJson(payload,spec);
    const json viaDeck=deck::ToJson(*deck::Setup(spec));

    const auto mat=Materials::Get("Si_diamond");
    Lattice_3D lat(*mat.cell, ivec3_t(1,1,1));
    RunOptions o; o.Nelec=8; o.species=mat.species; o.solid.densityEcut=20.0; o.imposeSymmetry=true; o.scf=spec.opts.scf;
    const json byHand=deck::ToJson(*SolidSetup::Resolve(lat, GaussianBasisRecipe{.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o));
    EXPECT_EQ(viaDeck, byHand) << "the routes resolved different inputs; the difference (JSON patch, deck -> by hand):\n" << json::diff(viaDeck, byHand).dump(1);
    for (const char* k : {"options","structure","lattice","basis","quadratureMesh","accelerator","routes"})
        EXPECT_TRUE(viaDeck.contains(k) && !viaDeck.at(k).is_null()) << k << ": the record is not vacuous";

    // ...and a pre-built basis is a DIFFERENT input: the stated (unsnapped) geometry, and nothing else
    std::shared_ptr<const BasisSet::Real_BS> mol(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, mat.cell.get()));
    const json prebuilt=deck::ToJson(*SolidSetup::Resolve(lat, mol, o));
    // ... and keeps the pointwise image screen, the pair routing and the magnitude screens it was built with: only a recipe's basis is bound to the eps-derived
    // ones (policies ImageTailScreen, lane S 2026-12-14, PairRoutingEps, 2026-12-12, and MagnitudeScreens, 2026-12-26), so the options differ in those tolerances only.
    std::set<std::string> differ, options;
    for (const auto& op : json::diff(viaDeck, prebuilt))
    {
        const std::string path=op.at("path");
        differ.insert(path.substr(0, path.find('/',1)));
        if (path.starts_with("/options")) options.insert(path);
    }
    EXPECT_EQ(differ, (std::set<std::string>{"/basis","/lattice","/options","/recipe","/structure"}))
        << "a pre-built basis keeps the stated atoms (no snap), carries no recipe and keeps its image screen; any other difference is a route defect";
    for (const std::string& path : options)
        EXPECT_TRUE(path.ends_with("/imageTailEps") || path.ends_with("/pairRoutingEps") || path.ends_with("/screenEps") || path.ends_with("/densityEps"))
            << path << ": a pre-built basis's options differ from the recipe's only in the tolerances a recipe binds";
    EXPECT_FALSE(options.empty()) << "the recipe route derives the image screen from eps; the pre-built route cannot bind it";
}

TEST(Deck, ScfAndScheduleTogetherAreAmbiguousAndAScheduleRoundTrips)
{
    deck::RunSpec r;
    EXPECT_THROW(deck::FromJson(json{{"structure","Si_diamond"},{"scf",json::object()},{"schedule",json::array({json::object()})}},r),std::runtime_error);
    deck::FromJson(json{{"structure","Si_diamond"},{"kmesh",{2,2,2}},{"schedule",{{{"accelerator","GDM"},{"scf",{{"smearingkT",0.01}}}},{{"accelerator","DIIS"}}}}},r);
    ASSERT_EQ(r.schedule.size(),2u); EXPECT_EQ(r.schedule[0].scf.SmearingkT,0.01); EXPECT_EQ(r.kmesh.x,2);
    const json j=deck::ToJson(r); EXPECT_TRUE(j.contains("schedule")); EXPECT_FALSE(j.contains("scf"));
    deck::RunSpec back; deck::FromJson(j,back); EXPECT_EQ(deck::ToJson(back),j);
}

// ---- D-ENV 6b: the declared CP2K deviations are the deck's `policy` block; only STATED routes are recorded ----
import qchem.RunPolicy;
TEST(Deck, PolicyRecordsOnlyWhatWasStatedSoTheUmbrellaStillMeansWhatItSays)
{
    RunOptions o;
    EXPECT_EQ(deck::ToJson(o).at("solid").at("policy"), json({{"cp2kCompat",false}})) << "nothing stated: only the umbrella";
    deck::FromJson(json{{"solid",json{{"policy",{{"cp2kCompat",true},{"streamFold",true}}}}}}, o);
    EXPECT_TRUE(o.solid.policy.cp2kCompat); ASSERT_TRUE(o.solid.policy.streamFold.has_value()); EXPECT_TRUE(*o.solid.policy.streamFold);
    EXPECT_FALSE(o.solid.policy.dmLowRank.has_value());
    EXPECT_EQ(deck::ToJson(o).at("solid").at("policy"), json({{"cp2kCompat",true},{"streamFold",true}}));
    qchem::RunPolicy p(o.solid.policy);
    EXPECT_TRUE(p.StreamFold()) << "stated beats the umbrella"; EXPECT_FALSE(p.DMLowRank()) << "unstated follows the umbrella";
    EXPECT_THROW(deck::FromJson(json{{"solid",json{{"policy",{{"cp2kcompat",true}}}}}}, o), std::runtime_error);   // a typo'd route is refused
    // 6c: the xcFromDM route's controls ride the policy block (were QCHEM_XC_DM_MIX / _BOOST)
    RunOptions c; deck::FromJson(json{{"solid",json{{"policy",{{"xcFromDM",true},{"xcDMMix",1.0},{"xcDMBoost",2.0}}}}}}, c);
    qchem::RunPolicy pc(c.solid.policy);
    EXPECT_EQ(pc.XCDMMixOverride(),1.0); EXPECT_EQ(pc.XCDMBoost(),2.0); EXPECT_TRUE(pc.XCFromDM());
    EXPECT_EQ(qchem::RunPolicy{}.XCDMMixOverride(),-1.0) << "unset = no override"; EXPECT_EQ(qchem::RunPolicy{}.XCDMBoost(),1.0);
    EXPECT_EQ(deck::ToJson(c).at("solid").at("policy"), json({{"cp2kCompat",false},{"xcFromDM",true},{"xcDMMix",1.0},{"xcDMBoost",2.0}}));
    json d=deck::ToJson(RunOptions{}); deck::ApplySet(d,"solid.policy.cp2kCompat=true"); deck::ApplySet(d,"solid.policy.beckeXC=true");
    RunOptions viaSet; deck::FromJson(d,viaSet);
    EXPECT_TRUE(viaSet.solid.policy.cp2kCompat); EXPECT_TRUE(viaSet.solid.policy.beckeXC.value_or(false)) << "--set policy.<route> states it";
}

// policy.qeCompat (user ruling 2026-12-22): recorded only when stated (an older record reloads unchanged), and refused beside cp2kCompat
// with the reason and the fix.
TEST(Deck, QECompatAndTheLDACorrelationAreRecordedWhenStated)
{
    RunOptions o;
    EXPECT_FALSE(deck::ToJson(o).at("solid").at("policy").contains("qeCompat")) << "unstated: not written";
    deck::FromJson(json{{"solid",json{{"policy",{{"qeCompat",true}}}}}}, o);
    EXPECT_TRUE(o.solid.policy.qeCompat);
    EXPECT_EQ(deck::ToJson(o).at("solid").at("policy"), json({{"cp2kCompat",false},{"qeCompat",true}}));
    RunOptions both;
    try { deck::FromJson(json{{"solid",json{{"policy",{{"cp2kCompat",true},{"qeCompat",true}}}}}}, both); ADD_FAILURE() << "both umbrellas ran"; }
    catch (const std::runtime_error& e) { EXPECT_NE(std::string(e.what()).find("To fix this"), std::string::npos) << e.what(); }
    // xc.ldaCorrelation (the LDA's correlation, by its literature name): written only when stated, read back, an unknown name refused.
    RunOptions pz; deck::FromJson(json{{"xc",{{"ldaCorrelation","PZ81"}}}}, pz);
    EXPECT_EQ(pz.ldaCorrelation, Hamiltonian::LDACorrelation::PZ81);
    EXPECT_EQ(deck::ToJson(pz).at("xc").at("ldaCorrelation"), "PZ81");
    EXPECT_FALSE(deck::ToJson(RunOptions{}).at("xc").contains("ldaCorrelation")) << "unstated: not written (the umbrella re-decides it)";
    EXPECT_THROW(deck::FromJson(json{{"xc",{{"ldaCorrelation","PW92"}}}}, pz), std::runtime_error);
}

// ---- D-ENV 6d.1: eV in the file / a.u. in RAM, basis trim+autoTrim, saved states with lineage ----
TEST(Deck, UIsEvInTheFileAndAtomicUnitsInRamAndTheRecordReproducesTheBits)
{
    RunOptions o;
    deck::FromJson(json{{"solid",json{{"hubbard",{{{"site",0},{"l",2},{"U_eV",4.0},{"Uirrep_eV",{3.0,4.5}},{"alpha_eV",0.1},{"alphaUp_eV",0.25},{"alphaSlot_eV",{0.0,0.05}}}}}}}}, o);
    ASSERT_EQ(o.solid.hubbard.size(),1u);
    EXPECT_DOUBLE_EQ(o.solid.hubbard[0].U, 4.0/27.211386245988) << "RAM is atomic units";
    EXPECT_DOUBLE_EQ(o.solid.hubbard[0].Uirrep[1], 4.5/27.211386245988);
    const json j=deck::ToJson(o).at("solid").at("hubbard")[0];
    EXPECT_EQ(j.at("U_eV"),4.0) << "the record writes the eV the user wrote (shortest value that converts back to the same double)";
    EXPECT_EQ(j.at("Uirrep_eV")[1],4.5);
    RunOptions back; deck::FromJson(deck::ToJson(o),back);
    EXPECT_EQ(back.solid.hubbard[0].U, o.solid.hubbard[0].U) << "bit-for-bit: a revision file re-runs with the SAME U";
    EXPECT_EQ(back.solid.hubbard[0].Uirrep, o.solid.hubbard[0].Uirrep);
    EXPECT_EQ(back.solid.hubbard[0].alpha, o.solid.hubbard[0].alpha);
    EXPECT_DOUBLE_EQ(o.solid.hubbard[0].alphaUp, 0.25/27.211386245988); EXPECT_EQ(o.solid.hubbard[0].alphaDown, 0.0);
    EXPECT_EQ(back.solid.hubbard[0].alphaUp, o.solid.hubbard[0].alphaUp);
    ASSERT_EQ(o.solid.hubbard[0].alphaSlot.size(), 2u); EXPECT_DOUBLE_EQ(o.solid.hubbard[0].alphaSlot[1], 0.05/27.211386245988);
    EXPECT_EQ(back.solid.hubbard[0].alphaSlot, o.solid.hubbard[0].alphaSlot);
    EXPECT_THROW(deck::FromJson(json{{"solid",json{{"hubbard",{{{"site",0},{"U_Ha",0.1}}}}}}},o), std::runtime_error) << "the old spelling is refused, not guessed";
    // an arbitrary value round-trips exactly too
    for (double eV : {3.1,5.27,0.0,1e-3,7.123456789})
    {
        RunOptions a; deck::FromJson(json{{"solid",json{{"hubbard",{{{"site",0},{"U_eV",eV}}}}}}},a);
        RunOptions b; deck::FromJson(deck::ToJson(a),b);
        EXPECT_EQ(a.solid.hubbard[0].U,b.solid.hubbard[0].U) << eV;
    }
}

namespace
{
//! One Li (bcc, half the cube edge 3.3 bohr) on TZV2P-MOLOPT, whose four Li s contractions share one exponent set; k222 holds the
//! near-dependent k = (1/2,1/2,1/2).
json LiBccDeck()
{
    const double h=3.3;
    return {{"structure",{{"name","Li_bcc"},{"lattice",{{"vectors_bohr",{{-h,h,h},{h,-h,h},{h,h,-h}}}}},{"atoms",{{{"el","Li"},{"frac",{0,0,0}}}}}}},
            {"model","PBE"},{"pp","gth-pbe-valence"},{"kmesh",{2,2,2}},{"basis",{{"data","TZV2P_MOLOPT_PBE"},{"angular","spherical"}}}};
}
json LiBccDeck(const json& trim) {json j=LiBccDeck(); j["basis"]["trim"]=trim; return j;}
std::shared_ptr<const SolidSetup> SetupOfDeck(const json& j) {deck::RunSpec s; deck::FromJson(j,s); return deck::Setup(s);}
//! Why the deck \a j is refused, read or set up; empty when it is not.
std::string WhyRefused(const json& j)
{
    try { SetupOfDeck(j); } catch (const std::exception& e) { return e.what(); }
    return {};
}
void ExpectNames(const std::string& why, std::initializer_list<const char*> parts)
{
    ASSERT_FALSE(why.empty()) << "accepted";
    for (const char* p : parts) EXPECT_NE(why.find(p), std::string::npos) << "'" << p << "' missing in: " << why;
}
//! The LMultiplets a saved state is fingerprinted by (AddSolidKeys files these same ones).
StateFingerprint BasisFingerprint(const SolidSetup& s)
{
    StateFingerprint fp;
    std::vector<const BasisSet::Orbital_1E_IBS<double>*> blocks;
    for (auto ibs : s.mol->Iterate<BasisSet::Real_OIBS>()) blocks.push_back(ibs);
    AddLMultiplets(fp, blocks);
    return fp;
}
} // namespace

// ONE CONTRACTION NAMED (user ruling 2026-12-27): element, l and its number in the file.  The same run as a basis file without those lines,
// and each number is the file's own: the four Li s share their exponents, so only the coefficients tell them apart.
TEST(Deck, ABasisTrimNamesOneContractionByItsNumberInTheFile)
{
    std::ifstream in(BasisSet::Gaussian::BasisFile("tzv2p_molopt_pbe.bsd"));
    std::vector<std::string> file; for (std::string line; std::getline(in,line); ) file.push_back(line);
    const size_t li=std::ranges::find_if(file, [](const auto& l){ return l.starts_with(" LI"); })-file.begin();
    ASSERT_LT(li, file.size());
    const auto whole=SetupOfDeck(LiBccDeck());
    std::vector<StateFingerprint> cut;
    for (int n=1;n<=4;n++)
    {
        const auto trimmed=SetupOfDeck(LiBccDeck({{{"el","Li"},{"l","s"},{"contraction",n}}}));
        EXPECT_EQ(trimmed->mol->GetNumFunctions()+1, whole->mol->GetNumFunctions());
        json j=LiBccDeck();
        std::vector<std::string> edited=file;
        edited.erase(edited.begin()+li+1+6*(n-1), edited.begin()+li+1+6*n);   // a header line and five primitives each
        j["basis"]["inline"]=edited;
        const auto byHand=SetupOfDeck(j);
        cut.push_back(BasisFingerprint(*trimmed));
        EXPECT_TRUE(CompareFingerprints(BasisFingerprint(*byHand), cut.back())) << "Li s " << n << " is not the file's";
    }
    // A RESTART across two trims is refused: the saved D is a matrix over other functions.
    EXPECT_FALSE(CompareFingerprints(BasisFingerprint(*whole), cut[1]));
    for (size_t a=0;a<cut.size();a++) for (size_t b=0;b<a;b++) EXPECT_FALSE(CompareFingerprints(cut[a], cut[b])) << a+1 << " " << b+1;
}

TEST(Deck, ABasisTrimThatNamesNoContractionIsRefusedWithTheOnesThatExist)
{
    ExpectNames(WhyRefused(LiBccDeck({{{"el","Li"},{"l","s"},{"contraction",5}}})), {"Li s 5", "Li s 1", "Li s 4", "Li p 2", "Li d 1", "To fix this, please state"});
    ExpectNames(WhyRefused(LiBccDeck({{{"el","Li"},{"l","f"},{"contraction",1}}})), {"Li f 1", "Li d 1"});
    ExpectNames(WhyRefused(LiBccDeck({{{"el","O"}, {"l","s"},{"contraction",1}}})), {"no O"});
    // the deck's own reading: one name for the function, a real element, a number that counts from 1
    for (const json& t : {json{{"el","Li"},{"l","s"},{"contraction",2},{"alpha",0.1}}, json{{"el","Li"},{"l","s"}}, json{{"el","Lx"},{"l","s"},{"contraction",2}},
                          json{{"el","Li"},{"l","q"},{"contraction",2}}, json{{"el","Li"},{"l","s"},{"contraction",0}}, json{{"l","s"},{"contraction",2}}})
        ExpectNames(WhyRefused(LiBccDeck(json::array({t}))), {"basis.trim.0"});
    // round trip, and the earlier form as it was
    const json both={{{"el","Li"},{"l","s"},{"contraction",2}}, {{"Z",3},{"l",0},{"alpha",0.06}}};
    deck::RunSpec s; deck::FromJson(LiBccDeck(both),s);
    EXPECT_EQ(deck::ToJson(s)["basis"]["trim"], both);
}

// The occupied-channel rule holds for the numbered form: Li q3 occupies 1s and 2s, so its last s function stays, and fewer than two s warn.
TEST(Deck, ANumberedTrimKeepsAnOccupiedLAndWarnsBelowItsOccupiedLevels)
{
    auto s=[](std::initializer_list<int> ns){ json t=json::array(); for (int n : ns) t.push_back({{"el","Li"},{"l","s"},{"contraction",n}}); return t; };
    ExpectNames(WhyRefused(LiBccDeck(s({1,2,3,4}))), {"every s function of Li", "1s^2 2s^1"});
    auto warnings=[&](const json& trim)
    {
        const report::Run run("trim warning");
        SetupOfDeck(LiBccDeck(trim));
        std::vector<std::string> w;
        for (const auto& r : policy::Rows(report::CurrentRunReport(),"BasisTrim")) if (r.at("verdict")=="warn") w.push_back(r.at("decided").get<std::string>()+" "+r.at("reason").get<std::string>());
        return w;
    };
    EXPECT_TRUE(warnings(s({2,3})).empty()) << "two s functions for two occupied s levels";
    const auto one=warnings(s({2,3,4}));
    ASSERT_EQ(one.size(), 1u);
    ExpectNames(one[0], {"1 s function", "Li", "1s^2 2s^1"});
}

// autoTrim cuts by exponents, so a set that several contractions share would go at once.  It refuses, whether or not the atom occupies that l,
// lists what each cut alone would do, and shows the deck line; that line, with a number put in, runs.
TEST(Deck, AnAutoTrimThatWouldTakeSeveralContractionsAtOnceIsRefusedWithTheCandidates)
{
    auto autoTrim=[](json j){ j["basis"]["autoTrim"]=true; j["orthoTol"]=1e-3; return j; };
    const std::string occupied=WhyRefused(autoTrim(LiBccDeck()));
    ExpectNames(occupied, {"4 s contractions of Li", "every s function of Li", "1s^2 2s^1", "Li s 1: min eig S", "Li s 4: min eig S", "AO drop",
                           R"("trim": [{"el": "Li", "l": "s", "contraction": N}])", "every phase"});
    // An l the atom does NOT occupy: two p that share diffuse exponents, over one tight s.
    json p=LiBccDeck();
    p["basis"]["inline"]={"Li, two p contractions on one diffuse exponent set (a test)","KIND pp-valence gth-pbe-valence","PP-PROVENANCE Li=3","!","BASIS=\"Li p pair\"",
                          " LI  0"," S   1  1.00","  1.2 1.0"," P   2  1.00","  0.10 0.7","  0.04 0.4"," P   2  1.00","  0.10 -0.6","  0.04 0.9"," ****"};
    const std::string unoccupied=WhyRefused(autoTrim(p));
    ExpectNames(unoccupied, {"2 p contractions of Li", "Li p 1: min eig S", "Li p 2: min eig S", R"({"el": "Li", "l": "p", "contraction": N})"});
    EXPECT_EQ(unoccupied.find("every p function"), std::string::npos) << "Li does not occupy p: " << unoccupied;

    // the line shown, N = 2, pasted into the deck in place of autoTrim
    const size_t open=occupied.find("\"trim\": "), close=occupied.find("}]", open);
    ASSERT_NE(close, std::string::npos);
    std::string line=occupied.substr(open+8, close+2-open-8);
    line.replace(line.find("N}"), 1, "2");
    EXPECT_EQ(WhyRefused(LiBccDeck(json::parse(line))), "") << line;
}

// The what-if's autoTrim reference on such a basis: autoTrim refuses, so it removes nothing, and the record says why.
TEST(Deck, TheContractionTableListsEachContractionAndSaysWhenAutoTrimWouldRefuse)
{
    json j=LiBccDeck({{{"el","Li"},{"l","s"},{"contraction",2}}}); j["orthoTol"]=1e-3;
    deck::RunSpec s; deck::FromJson(j,s);
    const report::Run run("contraction table");
    const auto table=deck::MakeBasisContractions(s);
    size_t nS=0, off=0;
    for (size_t k=0;k<table.table->Contractions().size();k++)
    {
        const auto& c=table.table->Contractions()[k];
        nS+=c.l==0;
        if (!table.deckKept[k]) { off++; EXPECT_EQ(c.l, 0); EXPECT_EQ(c.number, 2u); }
    }
    EXPECT_EQ(nS, 4u);
    EXPECT_EQ(off, 1u);
    EXPECT_EQ(std::ranges::count(table.autoTrimKept, false), 0);
    EXPECT_NE(table.autoTrimRefused.find("4 s contractions of Li"), std::string::npos) << table.autoTrimRefused;
}

TEST(Deck, BasisTrimVetAndStateRoundTripAndAreValidated)
{
    deck::RunSpec r;
    deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"data","VALENCE_LOWQ_VA"},{"angular","spherical"},{"trim",{{{"Z",25},{"l",0},{"alpha",0.06}}}}}},
                        {"state",{{"save","auto"},{"restartFrom","MnO_AFM2.r003"}}}}, r);
    ASSERT_EQ(r.basis.trim.size(),1u); EXPECT_EQ(r.basis.trim[0].Z,25); EXPECT_EQ(r.basis.trim[0].alpha,0.06);
    EXPECT_EQ(r.state.save,"auto"); EXPECT_EQ(r.state.restartFrom,"MnO_AFM2.r003");
    const json j=deck::ToJson(r); deck::RunSpec back; deck::FromJson(j,back); EXPECT_EQ(deck::ToJson(back),j);
    EXPECT_FALSE(deck::ToJson(deck::RunSpec{}).contains("state")) << "no state requested: no state block";

    deck::RunSpec both; deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"autoTrim",true},{"trim",{{{"Z",25},{"l",0},{"alpha",0.06}}}}}}}, both);
    EXPECT_THROW(deck::Resolve(both), std::runtime_error) << "autoTrim and a stated trim are exclusive";
    deck::RunSpec noTol; deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"autoTrim",true}}}}, noTol);
    EXPECT_THROW(deck::Resolve(noTol), std::runtime_error) << "an autoTrim with no orthoTol would drop nothing";
    deck::RunSpec retired;
    EXPECT_THROW(deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"vet",true}}}}, retired), std::runtime_error) << "basis.vet is retired, not ignored";
    deck::RunSpec sph; deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"data","VALENCE_LOWQ_SR"},{"angular","spherical"}}}}, sph);
    try { deck::Resolve(sph); FAIL() << "spherical + the SR transition-metal block must be refused"; }
    catch (const std::runtime_error& e) { EXPECT_NE(std::string(e.what()).find("VALENCE_LOWQ_VA"),std::string::npos) << e.what(); }
    // The refusal judges the FILE the run reads, by its CARTESIAN-ONLY preamble line, never the label in basis.data (2026-11-14): the SR
    // span under the VA label is refused, and the VA file under the SR label is admitted.
    deck::RunSpec srAsVA; deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"data","VALENCE_LOWQ_VA"},{"file","valence_lowq_sr.bsd"},{"angular","spherical"}}}}, srAsVA);
    try { deck::Resolve(srAsVA); FAIL() << "the SR file's Mn block is CARTESIAN-ONLY whatever basis.data says"; }
    catch (const std::runtime_error& e) { EXPECT_NE(std::string(e.what()).find("Mn block is CARTESIAN-ONLY"),std::string::npos) << e.what(); }
    deck::RunSpec vaAsSR; deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"data","VALENCE_LOWQ_SR"},{"file","valence_lowq_va.bsd"},{"angular","spherical"}}}}, vaAsSR);
    EXPECT_NO_THROW(deck::Resolve(vaAsSR)) << "a spherical-safe file is admitted whatever it is labelled";
    deck::RunSpec ok; deck::FromJson(json{{"structure","Si_diamond"},{"basis",{{"data","SIPP_SR"},{"spherical",true}}}}, ok);
    EXPECT_NO_THROW(deck::Resolve(ok)) << "a file that declares no CARTESIAN-ONLY block is spherical-safe";
    // The ONE angular option (user, 2026-11-12): written as basis.angular; the old bool spelling still reads, so a record runs.
    EXPECT_EQ(ok.basis.angular, BasisSet::Gaussian::Angular::Spherical) << "the old basis.spherical spelling reads as basis.angular";
    EXPECT_EQ(deck::ToJson(ok)["basis"]["angular"], "spherical");
    EXPECT_FALSE(deck::ToJson(ok)["basis"].contains("spherical")) << "only the new spelling is written";
    deck::RunSpec clash;
    EXPECT_THROW(deck::FromJson(json{{"structure","Si_diamond"},{"basis",{{"angular","cartesian"},{"spherical",true}}}}, clash), std::runtime_error)
        << "the two spellings disagreeing is refused";
    EXPECT_THROW(deck::FromJson(json{{"structure","Si_diamond"},{"state",{{"restore","x"}}}}, ok), std::runtime_error);
}

// basis.file: a path overrides the registered data file -- recorded in the resolved deck, honoured by the build, and a bad path fails loudly.
TEST(Deck, BasisFileOverridesTheRegisteredDataFileAndABadPathFails)
{
    const std::string va = (std::filesystem::path(DECKS_DIR).parent_path()/"BasisSetData"/"valence_lowq_va.bsd").string();
    deck::RunSpec reg, over;
    deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"data","VALENCE_LOWQ_SR"}}}}, reg);
    deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"data","VALENCE_LOWQ_SR"},{"file",va}}}}, over);
    EXPECT_FALSE(deck::ToJson(reg)["basis"].contains("file")) << "no override: no key";
    EXPECT_EQ(deck::ToJson(over)["basis"]["file"].get<std::string>(), va) << "the record carries the file actually used";
    deck::RunSpec back; deck::FromJson(deck::ToJson(over),back); EXPECT_EQ(deck::ToJson(back),deck::ToJson(over));
    const auto nfun=[](const deck::RunSpec& r){ return deck::Vet(r,std::filesystem::temp_directory_path()).summary; };
    EXPECT_NE(nfun(reg), nfun(over)) << "the override built a different basis (SR vs VA files)";
    deck::RunSpec bad; deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"file","/nonexistent/x.bsd"}}}}, bad);
    EXPECT_ANY_THROW(deck::Vet(bad,std::filesystem::temp_directory_path()));
}

// PIN 30 AT --check (Group face step 3b; the user's condition on ruling 2026-11-21: Vet keeps refusing a bad deck before Run): Vet asks the
// setup's cheap pre-flight of the cell's group -- nothing built -- so a multipole Vxc fit (no periodic form) and the radial-only XC point
// set (O(3) about one centre: a cell has none) is refused at vet, as is angular none on a uniform cell mesh (a mesh option the uniform
// mesh would ignore), by the same reasons the setup gives, and the default deck passes.  (A deck cannot state the multipole fit.)  The
// cell's refusal row is the same policy AdmitVxc the molecule and atom setups file (below).
TEST(Deck, VetRefusesAPin30CellBeforeRun)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const auto tmp=scratch.Path();
    const json si={{"data","SIPP_SR"}};
    deck::RunSpec ok;  deck::FromJson(json{{"structure","Si_diamond"},{"basis",si}}, ok);
    EXPECT_NO_THROW(deck::Vet(ok, tmp));
    deck::RunSpec uni; deck::FromJson(json{{"structure","Si_diamond"},{"basis",si},{"xc",{{"mesh",{{"cellKind","Uniform"},{"angular","none"}}}}}}, uni);
    try { deck::Vet(uni, tmp); ADD_FAILURE() << "angular none on a uniform cell mesh passed vet"; }
    catch (const std::exception& e) {std::cout << "[vet refusal] " << e.what() << "\n"; EXPECT_NE(std::string(e.what()).find("reads no angular rule"), std::string::npos) << e.what();}
    // A molecule and an atom deck run their own setup's Admit at vet (nothing built): the radial-only set on H2O (no one centre: O(3)), and
    // the plane-wave fit on the radial atom B (no lattice: T).  The printed refusal is the setup's policy row.
    auto refusedAtVet=[&](const json& j, const char* imposed)
    {
        deck::RunSpec r; deck::FromJson(j, r);
        try { deck::Vet(r, tmp); ADD_FAILURE() << j.dump() << " passed vet"; }
        catch (const std::exception& e)
        {
            std::cout << "[vet refusal] " << e.what() << "\n";
            EXPECT_NE(std::string(e.what()).find("policy AdmitVxc"), std::string::npos) << e.what();
            EXPECT_NE(std::string(e.what()).find(imposed),          std::string::npos) << e.what();
            EXPECT_NE(std::string(e.what()).find("pin 30"),          std::string::npos) << e.what();
        }
    };
    refusedAtVet(json{{"structure","Si_diamond"},{"basis",si},{"xc",{{"mesh",{{"cellKind","Becke"},{"angular","none"}}}}}}, "H_R = O(3)");
    refusedAtVet(json{{"structure","H2O"},{"model","LDA"},{"basis",{{"data","dzvp"}}},{"xc",{{"mesh",{{"angular","none"}}}}}}, "H_R = O(3)");
    refusedAtVet(json{{"structure","B"},  {"model","LDA"},{"xc",{{"fit","PlaneWave"}}}},           "H_R = T");
    {
        deck::RunSpec h2o; deck::FromJson(json{{"structure","H2O"},{"model","LDA"},{"basis",{{"data","dzvp"}}}}, h2o);
        EXPECT_NO_THROW(deck::Vet(h2o, tmp)) << "the default molecule deck passes vet";
        deck::RunSpec b; deck::FromJson(json{{"structure","B"},{"model","LDA"}}, b);
        EXPECT_NO_THROW(deck::Vet(b, tmp)) << "the default atom deck passes vet";
    }
}

// A NON-SHIPPED BASIS IS INLINED (user ruling 2026-11-10: "the more self contained the decks are the better"): Resolve turns a
// basis.file outside BasisSetData into basis.inline -- the preamble (the attribution) and only the blocks of the material's
// elements -- so the record runs without the file; the build is the same basis; a file AND inline text, or a file missing an
// element the material uses, is refused.
TEST(Deck, ANonShippedBasisFileIsInlinedForTheElementsItUsesWithItsAttribution)
{
    namespace fs=std::filesystem;
    const fs::path shipped=fs::path(DECKS_DIR).parent_path()/"BasisSetData"/"valence_lowq_va.bsd";
    qchem::testsupport::ScratchDir scratch("inline_basis");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    const fs::path mine=dir/"mine.bsd";
    {
        std::ifstream in(shipped); std::ofstream out(mine);
        out<<"MY DOWNLOAD (attribution: Basis Set Exchange, version 1, fetched 2026-11-10)\n"<<in.rdbuf();
    }
    deck::RunSpec reg, over;
    deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"data","VALENCE_LOWQ_VA"}}}}, reg);
    deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"data","VALENCE_LOWQ_VA"},{"file",mine.string()}}}}, over);
    (void)deck::Resolve(over);
    const json b=deck::ToJson(over)["basis"];
    EXPECT_FALSE(b.contains("file")) << "the record must not name the per-user file";
    ASSERT_TRUE(b.contains("inline"));
    std::string text; for (const auto& l : b["inline"]) text+=l.get<std::string>()+"\n";
    EXPECT_NE(text.find("attribution: Basis Set Exchange"), std::string::npos) << "the attribution rides along";
    EXPECT_NE(text.find(" MN   0"), std::string::npos);
    EXPECT_NE(text.find(" O   0"), std::string::npos);
    EXPECT_EQ(text.find(" NA   0"), std::string::npos) << "only the elements the deck uses";
    deck::RunSpec back; deck::FromJson(deck::ToJson(over), back);
    EXPECT_EQ(deck::ToJson(back), deck::ToJson(over)) << "an inline deck round-trips";
    fs::remove(mine);                                    // the record runs without the file
    std::string inl=deck::Vet(back, fs::temp_directory_path()).summary;
    const auto at=inl.find(" (inline)");
    ASSERT_NE(at, std::string::npos) << "the summary says the basis is inline: " << inl;
    EXPECT_EQ(inl.erase(at, 9), deck::Vet(reg, fs::temp_directory_path()).summary)
        << "the inlined blocks are the same basis as the shipped file's (the same function count)";

    deck::RunSpec both;
    EXPECT_ANY_THROW(deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"file",shipped.string()},{"inline",json::array({"x"})}}}}, both));
    { std::ofstream(dir/"h_only.bsd")<<"t\n!\nBASIS=\"t\"\n H   0\n S   1  1.00\n   1.0   1.0\n ****\n"; }
    deck::RunSpec lacks; deck::FromJson(json{{"structure","MnO_AFM2"},{"basis",{{"file",(dir/"h_only.bsd").string()}}}}, lacks);
    try { (void)deck::Resolve(lacks); FAIL() << "a basis with no Mn block was inlined"; }
    catch (const std::runtime_error& e) { EXPECT_NE(std::string(e.what()).find("no block for"), std::string::npos) << e.what(); }
    fs::remove_all(dir);
}

// D-BASIS-REGISTRY: basis.data is a file STEM, any case -- an unregistered file is usable by name; a name that is not in the data
// directory is refused when the deck is read, listing the names; the record keeps the name as written.
// A deck is USER INPUT, so the setup's refusal is an OUTCOME at the deck's door (OpenWork "SolidSetup refusals are throws", 2026-11-14):
// Run returns it as the run's verdict and files it in the record it claimed; Prepare, whose signature carries no refusal, throws it naming
// the policy.  The probe: a stated Nelec the species disagree with (Si diamond holds 8) -- a choice only the setup can judge.
TEST(Deck, ASetupRefusalIsTheRunsOutcomeAndItsRecordNamesThePolicy)
{
    const json payload={{"structure","Si_diamond"}, {"basis",{{"data","SIPP_SR"}}}, {"Nelec",6},{"solid",{{"densityEcut",20.0}}}};
    deck::RunSpec spec; deck::FromJson(payload,spec);
    qchem::testsupport::ScratchDir scratch("refused");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    deck::Provenance pv; pv.commandLine="test"; pv.codeVersion="t";
    const deck::RunOutcome out=deck::Run(spec,pv,dir);
    EXPECT_FALSE(out.converged);
    EXPECT_FALSE(out.energy.has_value());
    EXPECT_NE(out.summary.find("REFUSED (policy ElectronCount)"), std::string::npos) << out.summary;
    std::ifstream in(out.revision); const json rec=json::parse(in);
    ASSERT_TRUE(rec.contains("results")) << "the refused run's record files its verdict";
    EXPECT_EQ(rec["results"]["refused"]["policy"], "ElectronCount");
    EXPECT_FALSE(rec["results"]["converged"].get<bool>());
    {   // the refusal's own policy row rides in the record's run report (lane B 2026-12-09)
        const report::json full=report::json::parse(std::ifstream(out.revision));
        ASSERT_TRUE(full.at("results").contains("report"));
        const auto rows=policy::Rows(full.at("results").at("report"), "ElectronCount");
        ASSERT_FALSE(rows.empty()) << "the refused run's report files the refusing policy";
        EXPECT_EQ(rows.back().value("verdict",""), "refuse") << rows.back().dump();
    }
    try { (void)deck::Prepare(spec); FAIL() << "Prepare carries no refusal in its signature: it throws it"; }
    catch (const std::runtime_error& e) { EXPECT_NE(std::string(e.what()).find("policy ElectronCount"), std::string::npos) << e.what(); }
}

TEST(Deck, TheBasisIsAFileStemAndAnUnknownOneIsRefusedListingTheNames)
{
    deck::RunSpec r;
    EXPECT_NO_THROW(deck::FromJson(json{{"structure","Si_diamond"},{"basis",{{"data","valence_lowq_tm"}}}}, r)) << "unregistered, still a name";
    EXPECT_EQ(deck::ToJson(r)["basis"]["data"], "valence_lowq_tm");
    EXPECT_NO_THROW(deck::FromJson(json{{"structure","Si_diamond"},{"basis",{{"data","sipp_sr"}}}}, r)) << "any case";
    try { deck::FromJson(json{{"structure","Si_diamond"},{"basis",{{"data","SIPP_SRR"}}}}, r); FAIL() << "a typo must throw"; }
    catch (const std::runtime_error& e) { EXPECT_NE(std::string(e.what()).find("sipp_sr"), std::string::npos) << e.what(); }
}

TEST(Deck, ASavedStateRestartsAndTheRevisionNamesItsParent)
{
    qchem::testsupport::ScratchDir scratch("restart");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    const json base={{"structure","Si_diamond"},{"basis",{{"data","SIPP_SR"}}},{"imposeSymmetry",true},{"solid",{{"densityEcut",20.0}}},
        {"scf",{{"NMaxIter",60},{"minDeltaRhoPerElectron",1e-6},{"minDeltaE",1e-10},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"},{"startingRelaxRo",0.3}}}};
    json d1=base; d1["state"]={{"save","auto"}};
    deck::RunSpec s1; deck::FromJson(d1,s1);
    deck::Provenance pv; pv.codeVersion="t";
    const auto r1=deck::Run(s1,pv,dir);
    ASSERT_TRUE(r1.converged) << r1.summary;
    ASSERT_TRUE(fs::exists(dir/"states"/"Si_diamond.r001.h5")) << "save:auto writes states/<stem>.h5";

    // ... and a bare save NAME (restartFrom's rule: no '/', no .h5) is <out>/states/<name>.h5, the portable spelling (OpenWork §3, 2026-11-28).
    json d2=base; d2["state"]={{"restartFrom","Si_diamond.r001"},{"save","si_named"}}; d2.erase("scf");
    d2["schedule"]={{{"accelerator","GDM"},{"scf",base.at("scf")}}};          // a restart runs the FINAL stage; GDM starts at the answer
    deck::RunSpec s2; deck::FromJson(d2,s2);
    const auto r2=deck::Run(s2,pv,dir);
    ASSERT_TRUE(r2.converged) << r2.summary;
    EXPECT_EQ(r2.revision.filename(),"Si_diamond.r002.json");
    EXPECT_NEAR(*r2.energy,*r1.energy,1e-8) << "a restart from the converged state stays at the answer";
    EXPECT_TRUE(fs::exists(dir/"states"/"si_named.h5")) << "a bare save name writes states/<name>.h5";
    EXPECT_EQ(json::parse(std::ifstream(r2.revision)).at("provenance").at("restartedFrom"),"Si_diamond.r001.json");
    // D-BASIS-REGISTRY: the record names the basis FILE and the checksum of its contents (a name is not an identity).
    const json pv2=json::parse(std::ifstream(r2.revision)).at("provenance");
    EXPECT_EQ(pv2.at("basisFile"),"sipp_sr.bsd");
    EXPECT_EQ(pv2.at("basisChecksum").get<std::string>().size(),16u);

    json d3=base; d3["state"]={{"restartFrom","Si_diamond.r099"}};
    deck::RunSpec s3; deck::FromJson(d3,s3);
    EXPECT_THROW(deck::Run(s3,pv,dir),std::runtime_error) << "a missing state is refused before any revision is claimed";
    EXPECT_FALSE(fs::exists(dir/"Si_diamond.r003.json"));
    fs::remove_all(dir);
}

// OpenWork §3H (2026-12-12): a relative state.restartFrom PATH resolves from the DECK's directory, not the process cwd, so rundeck and
// --check find the same state from any working directory.  The deck sits in <dir>/decks/, names "../out/states/<stem>.h5", and is
// loaded (by a path relative to the cwd), vetted and run from an unrelated working directory.  A bare name stays a name (<out>/states/).
TEST(Deck, ADeckRelativeRestartFromResolvesBesideTheDeckFromAnyWorkingDirectory)
{
    qchem::testsupport::ScratchDir scratch("relrestart"), scratchCwd("relrestart_cwd");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path(), elsewhere=scratchCwd.Path();
    const json base={{"structure","Si_diamond"},{"basis",{{"data","SIPP_SR"}}},{"imposeSymmetry",true},{"solid",{{"densityEcut",20.0}}},
        {"scf",{{"NMaxIter",60},{"minDeltaRhoPerElectron",1e-6},{"minDeltaE",1e-10},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"},{"startingRelaxRo",0.3}}}};
    json d1=base; d1["state"]={{"save","auto"}};
    deck::RunSpec s1; deck::FromJson(d1,s1);
    deck::Provenance pv; pv.codeVersion="t";
    const auto r1=deck::Run(s1,pv,dir/"out");
    ASSERT_TRUE(r1.converged) << r1.summary;
    ASSERT_TRUE(fs::exists(dir/"out"/"states"/"Si_diamond.r001.h5"));

    json d2=base; d2.erase("scf");
    d2["schedule"]={{{"accelerator","GDM"},{"scf",base.at("scf")}}};          // a restart runs the FINAL stage; GDM starts at the answer
    d2["state"]={{"restartFrom","../out/states/Si_diamond.r001.h5"}};
    fs::create_directories(dir/"decks");
    { std::ofstream(dir/"decks"/"d.json")<<d2.dump(); }
    json bare=base; bare["state"]={{"restartFrom","Si_diamond.r001"}};
    { std::ofstream(dir/"decks"/"bare.json")<<bare.dump(); }

    struct Cwd { fs::path was=fs::current_path(); ~Cwd() { fs::current_path(was); } } restore;   // the test's cwd, restored on any exit
    fs::current_path(elsewhere);
    const fs::path deckFromHere=fs::relative(dir/"decks"/"d.json", elsewhere);
    ASSERT_TRUE(deckFromHere.is_relative());
    const json payload=deck::LoadDeck(deckFromHere,"t");
    EXPECT_EQ(fs::path(payload["state"]["restartFrom"].get<std::string>()), (dir/"out"/"states"/"Si_diamond.r001.h5").lexically_normal())
        << "resolved beside the deck";
    EXPECT_EQ(deck::LoadDeck(dir/"decks"/"bare.json","t")["state"]["restartFrom"], "Si_diamond.r001") << "a bare name stays a name";

    deck::RunSpec s2; deck::FromJson(payload,s2);
    const deck::VetReport v=deck::Vet(s2, elsewhere/"out");
    for (const std::string& n : v.notes) EXPECT_EQ(n.find("no saved state"), std::string::npos) << "--check found the state: " << n;
    const auto r2=deck::Run(s2,pv,elsewhere/"out");
    ASSERT_TRUE(r2.converged) << r2.summary;
    EXPECT_NEAR(*r2.energy,*r1.energy,1e-8) << "the restart read the deck-relative state";
    fs::current_path(restore.was);
    fs::remove_all(dir); fs::remove_all(elsewhere);
}

// OpenWork §3J (2026-12-12, the eps_route campaign): LiF rocksalt on VALENCE_LOWQ_VA at the solid's default ortho (plain Cholesky) has a
// NUMERICALLY SINGULAR S at Gamma (lambda_min -6.6e-11, under its roundoff floor n eps lambda_max ~2e-13) and died in the seed's Cholesky
// with a raw "Decomposition of non-positive-definite matrix failed".  It is REFUSED at setup now (policy BasisConditioning), before the
// seed, naming lambda_min and the deck keys that cure it; the record files the refusal.
TEST(Deck, ANumericallySingularOverlapOnTheDefaultOrthoIsRefusedWithItsCure)
{
    qchem::testsupport::ScratchDir scratch("singular_S");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    const json d={{"structure",{{"name","LiF_rocksalt"},
                                {"lattice",{{"vectors_bohr",{{0,3.80765,3.80765},{3.80765,0,3.80765},{3.80765,3.80765,0}}}}},
                                {"atoms",{{{"el","Li"},{"frac",{0,0,0}}},{{"el","F"},{"frac",{0.5,0.5,0.5}}}}},
                                {"pp","gth-lda-valence"}}},
                  {"spin","UnPolarized"},{"imposeSymmetry",true},{"seed","IonicSAD"},{"kmesh",{2,2,2}},
                  {"basis",{{"data","VALENCE_LOWQ_VA"},{"angular","spherical"}}},{"mesh",{{"cellKind","Uniform"}}},
                  {"scf",{{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-7}}},{"accelerator","Null"}};
    deck::RunSpec spec; deck::FromJson(d,spec);
    deck::Provenance pv; pv.codeVersion="t";
    const auto r=deck::Run(spec,pv,dir);
    EXPECT_FALSE(r.converged);
    for (const char* want : {"REFUSED (policy BasisConditioning)", "numerically singular", "lambda_min -", "To fix this",
                             "basis.autoTrim true with an orthoTol > 0", "ortho CholeskyPivoted"})
        EXPECT_NE(r.summary.find(want), std::string::npos) << want << " in: " << r.summary;
    EXPECT_EQ(json::parse(std::ifstream(r.revision)).at("results").at("refused").at("policy"), "BasisConditioning");
    fs::remove_all(dir);
}

// ---- D-ENV 6d.2: postSCF actions: JSON, pre-flight validation, and a real run ----
TEST(Deck, PostSCFRoundTripsAndIsStrict)
{
    deck::RunSpec r;
    deck::FromJson(json{{"structure","NiO_AFM2"},{"postSCF",{
        {{"estimateHubbardU",json::object()}},
        {{"hubbardLoop",{{"maxOuter",8},{"tolU_eV",1e-3}}}},
        {{"independentResponse",{{"nq",2}}}},
        {{"hubbardLinearResponse",{{"nq",{2,1,1}},{"perturb",{0,1}},{"maxIter",300},{"restart",30},{"tol",1e-9}}}},
        {{"hubbardFiniteDifference",{{"perturb",{0}},{"alpha_eV",0.1}}}}}}}, r);
    ASSERT_EQ(r.postSCF.size(),5u);
    EXPECT_EQ(r.postSCF[1].maxOuter,8u); EXPECT_EQ(r.postSCF[2].nq,ivec3_t(2,2,2)); EXPECT_EQ(r.postSCF[3].perturb, (std::vector<size_t>{0,1}));
    EXPECT_EQ(r.postSCF[3].nq,ivec3_t(2,1,1)) << "nq as [n1,n2,n3], like kmesh: a non-cubic q-mesh (the supercell gate's 2x1x1)";
    EXPECT_EQ(deck::ToJson(r)["postSCF"][2]["independentResponse"]["nq"],json(2)) << "a cubic q-mesh is written back as the integer shorthand";
    EXPECT_DOUBLE_EQ(r.postSCF[4].alpha, 0.1/27.211386245988) << "alpha is eV in the file, Hartree in RAM";
    const json j=deck::ToJson(r); deck::RunSpec back; deck::FromJson(j,back);
    EXPECT_EQ(deck::ToJson(back),j); EXPECT_TRUE(back.postSCF==r.postSCF);
    EXPECT_FALSE(deck::ToJson(deck::RunSpec{}).contains("postSCF"));

    deck::RunSpec bad;
    EXPECT_THROW(deck::FromJson(json{{"structure","x"},{"postSCF",{{{"hubbardLop",json::object()}}}}},bad), std::runtime_error) << "an unknown action name";
    EXPECT_THROW(deck::FromJson(json{{"structure","x"},{"postSCF",{{{"hubbardLoop",{{"maxOuters",8}}}}}}},bad), std::runtime_error) << "an unknown parameter";
    EXPECT_THROW(deck::FromJson(json{{"structure","x"},{"postSCF",{{{"hubbardLoop",json::object()},{"estimateHubbardU",json::object()}}}}},bad), std::runtime_error) << "two actions in one entry";
}

// R4: the outer loop's estimator.  linearResponse reads the response keys; under ACBN0 they are UNKNOWN keys (a recipe typo cannot be silently ignored).
TEST(Deck, HubbardLoopEstimatorRoundTripsAndOwnsItsKeys)
{
    deck::RunSpec r;
    deck::FromJson(json{{"structure","NiO_AFM2"},{"postSCF",{
        {{"hubbardLoop",{{"estimator","linearResponse"},{"nq",2},{"perturb",{0,1}},{"tol",1e-9},{"maxOuter",6}}}},
        {{"hubbardLoop",json::object()}}}}}, r);
    ASSERT_EQ(r.postSCF.size(),2u);
    using Est=SolidCalculation::HubbardLoop::Estimator;
    EXPECT_EQ(r.postSCF[0].estimator, Est::LinearResponse);
    EXPECT_EQ(r.postSCF[0].nq, ivec3_t(2,2,2));
    EXPECT_EQ(r.postSCF[0].perturb, (std::vector<size_t>{0,1}));
    EXPECT_EQ(r.postSCF[1].estimator, Est::ACBN0) << "ACBN0 stays the default: no deck moves";
    const json j=deck::ToJson(r); deck::RunSpec back; deck::FromJson(j,back);
    EXPECT_EQ(deck::ToJson(back),j); EXPECT_TRUE(back.postSCF==r.postSCF);
    EXPECT_FALSE(j["postSCF"][1]["hubbardLoop"].contains("nq")) << "an ACBN0 loop writes no response keys";

    deck::RunSpec bad;
    EXPECT_THROW(deck::FromJson(json{{"structure","x"},{"postSCF",{{{"hubbardLoop",{{"nq",2}}}}}}},bad), std::runtime_error) << "nq under ACBN0";
    EXPECT_THROW(deck::FromJson(json{{"structure","x"},{"postSCF",{{{"hubbardLoop",{{"estimator","LR"}}}}}}},bad), std::runtime_error) << "an unknown estimator";

    auto msg=[](json d){ try { deck::RunSpec s; deck::FromJson(d,s); deck::Resolve(s); } catch (const std::runtime_error& e) { return std::string(e.what()); } return std::string("NO THROW"); };
    const json hub={{"hubbard",{{{"site",0},{"l",2},{"U_eV",0.0}}}}};
    json cplx=hub; cplx["forceComplex"]=true;
    auto deckWith=[](json solid, json loop, json kmesh){ return json{{"structure","NiO_AFM2"},{"kmesh",kmesh},{"solid",solid},{"postSCF",{{{"hubbardLoop",loop}}}}}; };
    const json lr={{"estimator","linearResponse"}};
    EXPECT_EQ(msg(deckWith(hub,lr,{1,1,1})),"NO THROW") << "an LR loop needs no complex demand: its setup decides the ansatz from k and q";
    EXPECT_NE(msg(deckWith(cplx,lr,{1,1,1})).find("RETIRED"),std::string::npos) << "solid.forceComplex is refused by name (OpenWork G4)";
    EXPECT_NE(msg(deckWith(hub,{{"estimator","linearResponse"},{"nq",2}},{3,3,3})).find("incommensurate"),std::string::npos);
    EXPECT_EQ(msg(deckWith(hub,json::object(),{1,1,1})),"NO THROW") << "an ACBN0 loop needs no complex ansatz";
    json smeared={{"structure","NiO_AFM2"},{"kmesh",{2,2,2}},{"solid",hub},{"scf",{{"smearingkT",0.01}}},{"postSCF",{{{"independentResponse",{{"nq",2}}}}}}};
    EXPECT_EQ(msg(smeared),"NO THROW") << "one Fermi level across k is the default (D-FERMI-DEFAULT)";
    smeared["solid"]["perKFermiLevels"]=true;
    EXPECT_NE(msg(smeared).find("perKFermiLevels"),std::string::npos) << "a smeared q-mesh response needs one Fermi level";
    smeared["solid"].erase("perKFermiLevels"); smeared["solid"]["globalFermi"]=true;
    EXPECT_NE(msg(smeared).find("RETIRED"),std::string::npos) << "the old key is refused, never re-read with the opposite default";
}

TEST(Deck, PostSCFPreflightRejectsADeckThatCannotWorkBeforeAnySCF)
{
    auto resolve=[](json d){ deck::RunSpec s; deck::FromJson(d,s); deck::Resolve(s); };
    const json H={{"site",0},{"l",2},{"U_eV",4.0}};
    auto base=[&](json post, json solid, json kmesh=json::array({1,1,1}), json top=json::object())
    { json d={{"structure","NiO_AFM2"},{"kmesh",kmesh},{"solid",solid},{"postSCF",post}}; d.update(top); return d; };
    const json hub={{"hubbard",{H}}};
    auto msg=[&](json d){ try { resolve(d); } catch (const std::runtime_error& e) { return std::string(e.what()); } return std::string("NO THROW"); };

    EXPECT_NE(msg(base({{{"estimateHubbardU",json::object()}}},json::object())).find("no Hubbard manifold"),std::string::npos);
    EXPECT_EQ(msg(base({{{"estimateHubbardU",json::object()}}},hub)),"NO THROW");
    EXPECT_EQ(msg(base({{{"hubbardLinearResponse",json::object()}}},hub)),"NO THROW") << "no complex demand: the setup builds a response run complex";
    EXPECT_EQ(msg(base({{{"hubbardLinearResponse",json::object()}}},hub,json::array({1,1,1}),{{"imposeSymmetry",true}})),"NO THROW")
        << "imposition does not always reduce the mesh (NiO AFM-II 2x2x2: 8 -> 8): the response decides at run time, Vet() notes it";
    EXPECT_NE(msg(base({{{"independentResponse",{{"nq",2}}}}},hub,json::array({3,3,3}))).find("incommensurate"),std::string::npos);
    EXPECT_EQ(msg(base({{{"independentResponse",{{"nq",2}}}}},hub,json::array({4,4,2}))),"NO THROW");
    EXPECT_NE(msg(base({{{"hubbardLinearResponse",{{"nq",2}}}}},hub,json::array({2,1,1}))).find("incommensurate"),std::string::npos) << "the q loop shares the pre-flight";
    EXPECT_EQ(msg(base({{{"hubbardLinearResponse",{{"nq",{2,1,1}}}}}},hub,json::array({2,1,1}))),"NO THROW");
    {
        json lg=base({{{"hubbardLinearResponse",{{"littleGroupK",true}}}}},hub);
        EXPECT_NE(msg(lg).find("minDeltaRhoPerElectron <= 1e-9"),std::string::npos) << "littleGroupK on a reference converged only to the default gate";
        lg["scf"]={{"minDeltaRhoPerElectron",1e-9}};
        EXPECT_EQ(msg(lg),"NO THROW");
    }
    EXPECT_NE(msg(base({{{"hubbardLinearResponse",{{"nq",{2,1}}}}}},hub)).find("must be n or [n1,n2,n3]"),std::string::npos);
    EXPECT_NE(msg(base({{{"hubbardFiniteDifference",{{"perturb",{5}},{"alpha_eV",0.1}}}}},hub)).find("past the 1 manifolds"),std::string::npos);
    EXPECT_NE(msg(base({{{"hubbardFiniteDifference",json::object()}}},hub)).find("alpha_eV must be nonzero"),std::string::npos);
    EXPECT_NE(msg(base({{{"hubbardLoop",{{"maxOuter",0}}}}},hub)).find("maxOuter >= 1"),std::string::npos);
    EXPECT_NE(msg(base({{{"hubbardLoop",json::object()}}},json::object())).find("postSCF.0 (hubbardLoop)"),std::string::npos) << "the message names the entry and the action";
}

// The grid audit (doc/GridEpsilonPlan.md §3) is the one postSCF action that is not about +U: it needs no Hubbard manifold, only a raster.
// A relative basis.file beside the deck wins, so rundeck, --check and the panel read the same file; a bare name with nothing beside the
// deck stays for the basis reader's shipped directory.
TEST(Deck, ARelativeBasisFileResolvesBesideTheDeck)
{
    namespace fs=std::filesystem;
    qchem::testsupport::ScratchDir scratch("basis_file");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    { std::ofstream(dir/"beside.bsd")<<"# a stand-in\n"; }
    json beside={{"basis",{{"file","beside.bsd"}}}}, shipped={{"basis",{{"file","valence_lowq_va.bsd"}}}}, none=json::object();
    deck::ResolveBasisFile(beside, dir);
    deck::ResolveBasisFile(shipped, dir);
    deck::ResolveBasisFile(none, dir);
    EXPECT_EQ(beside["basis"]["file"], (dir/"beside.bsd").string());
    EXPECT_EQ(shipped["basis"]["file"], "valence_lowq_va.bsd");
    EXPECT_EQ(none, json::object());
    { std::ofstream(dir/"deck.json")<<R"({"structure":"Si_diamond","basis":{"file":"beside.bsd"}})"; }
    EXPECT_EQ(deck::LoadDeck(dir/"deck.json","any")["basis"]["file"], (dir/"beside.bsd").string()) << "a load applies the rule";
    // A path with a directory part resolves from the REPO ROOT next; a shipped one stays its bare name (no machine path in a record).
    json repo={{"basis",{{"file","BasisSetData/valence_lowq_va.bsd"}}}};
    deck::ResolveBasisFile(repo, dir);
    EXPECT_EQ(repo["basis"]["file"], "valence_lowq_va.bsd");
    fs::remove_all(dir);
}

// OpenWork §3 (2026-11-28): 11 campaign decks named /home/janr/Code/qchem6/BasisSetData/... or a per-user states directory, and
// failed on the cloud cpx62.  A load REFUSES an absolute path into the repo, or into any checkout's BasisSetData/, naming the
// portable spelling; an absolute path elsewhere (a downloaded basis, a run-data state) is the user's to state.
TEST(Deck, AnAbsolutePathIntoTheRepoIsRefusedWithItsPortableSpelling)
{
    qchem::testsupport::ScratchDir scratch("abspath");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path(), repo=fs::weakly_canonical(fs::path(DECKS_DIR).parent_path());
    auto load=[&](const json& payload) -> std::string
    {
        { std::ofstream(dir/"d.json")<<payload.dump(); }
        try { deck::LoadDeck(dir/"d.json","x"); return ""; }
        catch (const std::runtime_error& e) { return e.what(); }
    };
    const json base={{"structure","Si_diamond"}};
    json other=base; other["basis"]={{"file","/elsewhere/qchem-old/BasisSetData/valence_lowq_tm.bsd"}};
    const std::string w1=load(other);
    EXPECT_NE(w1.find("To fix this"), std::string::npos) << w1;
    EXPECT_NE(w1.find("\"valence_lowq_tm.bsd\""), std::string::npos) << "another checkout's shipped file: the bare name. " << w1;
    json inRepo=base; inRepo["basis"]={{"file",(repo/"decks"/"panel"/"x.bsd").string()}};
    const std::string w2=load(inRepo);
    EXPECT_NE(w2.find("\"decks/panel/x.bsd\""), std::string::npos) << "a repo file: its repo-relative path. " << w2;
    json st=base; st["state"]={{"restartFrom",(repo/"decks"/"states"/"x.h5").string()}};
    EXPECT_NE(load(st).find("state.restartFrom"), std::string::npos);
    json outside=base; outside["basis"]={{"file","/tmp/downloaded.bsd"}}; outside["state"]={{"save","/tmp/runs/states/x.h5"}};
    EXPECT_EQ(load(outside), "") << "outside the repo is not refused";
    json revision={{"deck",{{"schema",1}}},{"run",other}};
    EXPECT_NE(load(revision).find("To fix this"), std::string::npos) << "a revision record is held to the same rule";
}

// The shipped decks carry NO absolute path at all (file / save / restartFrom, at any depth): an absolute run-data path outside the repo
// is legal for a user's own deck, but a shipped one must run on any machine.
TEST(Deck, NoShippedDeckStatesAnAbsolutePath)
{
    size_t n=0;
    std::function<void(const json&, const fs::path&)> scan=[&](const json& j, const fs::path& deck)
    {
        if (j.is_object())
            for (const auto& [k,v] : j.items())
            {
                if ((k=="file" || k=="save" || k=="restartFrom") && v.is_string())
                    EXPECT_FALSE(fs::path(v.get<std::string>()).is_absolute()) << deck << ": " << k << " = " << v;
                scan(v, deck);
            }
        else if (j.is_array()) for (const auto& v : j) scan(v, deck);
    };
    for (const auto& e : fs::recursive_directory_iterator(fs::path(DECKS_DIR)))
        if (e.path().extension()==".json") { scan(json::parse(std::ifstream(e.path())), e.path()); ++n; }
    EXPECT_GE(n,1u);
}

// C2 step 3: its reference is the run's own rasters plus an alias-exponent MARGIN (the named BallOnly/AliasFree rasters are gone).
TEST(Deck, GridAuditRoundTripsItsReferenceMargin)
{
    auto msg=[](json d){ try { deck::RunSpec s; deck::FromJson(d,s); deck::Resolve(s); } catch (const std::runtime_error& e) { return std::string(e.what()); } return std::string("NO THROW"); };
    auto base=[](json post, json solid) { return json{{"structure","NaF_rocksalt"},{"solid",solid},{"postSCF",post}}; };
    deck::RunSpec r;
    deck::FromJson(json{{"structure","NaF_rocksalt"},{"postSCF",{{{"gridAudit",json::object()}}, {{"gridAudit",{{"referenceMargin",12.0}}}}}}}, r);
    ASSERT_EQ(r.postSCF.size(),2u);
    EXPECT_EQ(r.postSCF[0].referenceMargin, 8.0) << "the default margin: the reference's own tail ~1e-3 of the run's";
    EXPECT_EQ(r.postSCF[1].referenceMargin, 12.0);
    const json j=deck::ToJson(r); deck::RunSpec back; deck::FromJson(j,back);
    EXPECT_EQ(deck::ToJson(back),j); EXPECT_TRUE(back.postSCF==r.postSCF);
    EXPECT_EQ(msg(base({{{"gridAudit",json::object()}}},json::object())),"NO THROW") << "no Hubbard manifold needed";
    EXPECT_NE(msg(base({{{"gridAudit",{{"referenceMargin",0.0}}}}},json::object())).find("referenceMargin"),std::string::npos) << "the reference must be finer";
    EXPECT_NE(msg(base({{{"gridAudit",{{"reference","AliasFree"}}}}},json::object())).find("retired"),std::string::npos) << "a named raster is refused, saying why";
    EXPECT_NE(msg(base({{{"gridAudit",json::object()}}},json{{"raster","AliasFree"}})).find("retired"),std::string::npos) << "so is solid.raster";
}

// The ONE grid accuracy target (doc/GridEpsilonPlan.md §1), through its deprecated solid.accuracy alias, and the expert calibration round-trip; eps defaults to
// 1e-5 with NO calibration stated (C2 step 3: the run's pilot audit self-calibrates), eps = 0 states the rasters, a negative is refused.
TEST(Deck, GridAccuracyTargetRoundTripsAndRefusesNonPositive)
{
    auto read=[](json solid){ deck::RunSpec s; deck::FromJson(json{{"structure","Si_diamond"},{"solid",solid}},s); return s; };
    auto msg=[&](json solid){ try { read(solid); } catch (const std::runtime_error& e) { return std::string(e.what()); } return std::string("NO THROW"); };
    const deck::RunSpec d=read(json::object());
    EXPECT_EQ(d.opts.accuracy.eps, 1e-5);
    EXPECT_FALSE(d.opts.solid.accuracyCalibration.eta.has_value()) << "the default self-calibrates";
    EXPECT_FALSE(deck::ToJson(d).at("solid").contains("accuracyCalibration")) << "an unstated calibration is not written as if stated";
    const deck::RunSpec r=read({{"accuracy",1e-6},{"accuracyCalibration",{{"vlocLong",0.1},{"density",0.01}}}});
    EXPECT_EQ(r.opts.accuracy.eps, 1e-6);
    ASSERT_TRUE(r.opts.solid.accuracyCalibration.eta.has_value());
    EXPECT_EQ(r.opts.solid.accuracyCalibration.eta->vlocLong, 0.1);
    EXPECT_EQ(r.opts.solid.accuracyCalibration.eta->density, 0.01);
    const json j=deck::ToJson(r); deck::RunSpec back; deck::FromJson(j,back);
    EXPECT_EQ(deck::ToJson(back),j);
    EXPECT_TRUE(back.opts.accuracy==r.opts.accuracy);
    const deck::RunSpec z=read({{"accuracy",0.0},{"tolerances",{{"rasterX",16.0}}}});
    EXPECT_EQ(z.opts.accuracy.eps, 0.0) << "0 = no target: the rasters as stated";
    EXPECT_EQ(z.opts.solid.tolerances.rasterX, 16.0);
    EXPECT_NE(msg({{"accuracy",-1.0}}).find("solid.accuracy"),std::string::npos);
    EXPECT_NE(msg({{"accuracyCalibration",{{"density",-1.0}}}}).find("accuracyCalibration"),std::string::npos);
    EXPECT_NE(msg({{"accuracyCalibration",{{"vlocLong",2.0}}}}).find("delivered/bound"),std::string::npos) << "eta > 1 would claim the bound is optimistic";
    EXPECT_NE(msg({{"accuracyCalibration",{{"xc",1.0}}}}).find("xc"),std::string::npos) << "the XC raster has no rigorous bound to calibrate";
}

// THE ACCURACY TARGET IS THE RUN'S (V-FACADE-ACCURACY, user ruling 2026-11-03): the top-level `accuracy` reaches the facade the deck
// builds; `solid.accuracy` is its deprecated alias (read, and warned about); stating both is refused; the record writes the top level.
TEST(Deck, TheAccuracyTargetIsTopLevelAndSolidAccuracyIsAWarnedAlias)
{
    auto read=[](json j){ j["structure"]="Si_diamond"; deck::RunSpec s; deck::FromJson(j,s); return s; };
    const deck::RunSpec top=read({{"accuracy",3e-6}});
    EXPECT_EQ(top.opts.accuracy.eps, 3e-6) << "the top-level key reaches the solid facade's options";
    const json rec=deck::ToJson(top);
    EXPECT_EQ(rec.at("accuracy").get<double>(), 3e-6) << "the record states it at the top level";
    EXPECT_FALSE(rec.at("solid").contains("accuracy")) << "and never as solid.accuracy";
    deck::RunSpec back; deck::FromJson(rec,back);
    EXPECT_EQ(deck::ToJson(back), rec) << "the record round-trips";

    testing::internal::CaptureStderr();
    const deck::RunSpec alias=read({{"solid",{{"accuracy",2e-6}}}});
    const std::string err=testing::internal::GetCapturedStderr();
    EXPECT_EQ(alias.opts.accuracy.eps, 2e-6) << "the deprecated alias still works";
    EXPECT_NE(err.find("'solid.accuracy' is deprecated"), std::string::npos) << err;
    EXPECT_FALSE(deck::ToJson(alias).at("solid").contains("accuracy")) << "a re-written record migrates to the top level";

    bool threw=false;
    try { (void)read({{"accuracy",1e-6},{"solid",{{"accuracy",1e-6}}}}); }
    catch (const std::runtime_error& e) { threw=true; EXPECT_NE(std::string(e.what()).find("both stated"), std::string::npos) << e.what(); }
    EXPECT_TRUE(threw) << "both stated is refused, even when they agree";
    threw=false;
    try { (void)read({{"accuracy",-1.0}}); }
    catch (const std::runtime_error& e) { threw=true; EXPECT_NE(std::string(e.what()).find("'accuracy'"), std::string::npos) << e.what(); }
    EXPECT_TRUE(threw) << "a negative target is refused";
}

// V_loc long's routing tolerance = the rigorous per-pair map (eps) corrected by a MEASURED calibration (expert
// `solid.accuracyCalibration.vlocRouting`, eta = delivered/bound, default 10): a non-default calibration reaches GridAccuracy::VlocEps(),
// the setup writes it into the tolerances the evaluator is built from (marked derived), the evaluator reports the value and its source,
// and a STATED absolute `tolerances.vlocEps` wins over it.
TEST(Deck, AVlocRoutingCalibrationReachesTheEvaluatorAndAStatedVlocEpsWins)
{
    auto read=[](json solid){ deck::RunSpec s; deck::FromJson(json{{"structure","Si_diamond"},{"solid",solid}},s); return s; };
    const deck::RunSpec d=read(json::object());
    EXPECT_EQ(d.opts.solid.accuracyCalibration.vlocRoutingEta, 10.0);
    EXPECT_EQ(GridAccuracyOf(d.opts).VlocEps(), 1e-5/10.0) << "the default is bit-identical to the old eps/10";
    const deck::RunSpec f=read({{"accuracyCalibration",{{"vlocRouting",2.0}}}});
    EXPECT_EQ(f.opts.solid.accuracyCalibration.vlocRoutingEta, 2.0);
    EXPECT_FALSE(f.opts.solid.accuracyCalibration.eta.has_value()) << "vlocRouting alone states no raster eta: the rasters stay self-calibrated";
    EXPECT_EQ(d.opts.solid.accuracyCalibration.rungGateC, 8.0) << "the rung gate's default";
    const deck::RunSpec g=read({{"accuracyCalibration",{{"rungGateC",6.0}}}});
    EXPECT_EQ(g.opts.solid.accuracyCalibration.rungGateC, 6.0);
    EXPECT_FALSE(g.opts.solid.accuracyCalibration.eta.has_value()) << "rungGateC alone states no raster eta either";
    deck::RunSpec back; deck::FromJson(deck::ToJson(g),back);
    EXPECT_EQ(back.opts.solid.accuracyCalibration.rungGateC, 6.0) << "the record carries it";
    EXPECT_EQ(d.opts.solid.accuracyCalibration.relCutoffSafety, 2.0) << "the pair rule's stiffness, default";
    const deck::RunSpec rs=read({{"accuracyCalibration",{{"relCutoffSafety",3.0}}}});
    EXPECT_EQ(rs.opts.solid.accuracyCalibration.relCutoffSafety, 3.0);
    EXPECT_FALSE(rs.opts.solid.accuracyCalibration.eta.has_value()) << "relCutoffSafety alone states no raster eta";
    { deck::RunSpec b2; deck::FromJson(deck::ToJson(rs),b2); EXPECT_EQ(b2.opts.solid.accuracyCalibration.relCutoffSafety, 3.0) << "the record carries it"; }
    EXPECT_ANY_THROW(read({{"accuracyCalibration",{{"relCutoffSafety",0.0}}}})) << "a stiffness is > 0";
    EXPECT_DOUBLE_EQ(GridAccuracyOf(f.opts).VlocEps(), 5e-6);
    { const json j=deck::ToJson(f); deck::RunSpec back; deck::FromJson(j,back); EXPECT_TRUE(back.opts.accuracy==f.opts.accuracy); }
    EXPECT_FALSE(deck::ToJson(d).at("solid").contains("accuracyCalibration")) << "the default calibration is not written";
    EXPECT_FALSE(deck::ToJson(d).at("solid").contains("beckeLadder")) << "nor the default Becke ladder";
    const deck::RunSpec bl=read({{"beckeLadder",{{"angRot",1.1},{"angularFactor",0.5}}}});
    EXPECT_EQ(bl.opts.solid.beckeLadder.angRot, 1.1);
    { deck::RunSpec back; deck::FromJson(deck::ToJson(bl),back); EXPECT_TRUE(back.opts.solid.beckeLadder==bl.opts.solid.beckeLadder) << "the record carries it"; }
    EXPECT_ANY_THROW(read({{"beckeLadder",{{"angularFactor",1.0}}}})) << "a fall per rung is below 1";
    deck::RunSpec bad;
    EXPECT_THROW(deck::FromJson(json{{"structure","Si_diamond"},{"solid",{{"accuracyCalibration",{{"vlocRouting",0.0}}}}}},bad),std::runtime_error);

    const auto mat=Materials::Get("Si_diamond");
    Lattice_3D lat(*mat.cell, ivec3_t(1,1,1));
    std::shared_ptr<const BasisSet::Real_BS> mol(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, mat.cell.get()));
    RunOptions o; o.Nelec=8; o.species=mat.species; o.solid.densityEcut=20.0; o.label="vlocRouting";
    o.accuracy.eps=1e-5; o.solid.accuracyCalibration.eta=BasisSet::Gaussian::AccuracyCalibration{}; o.solid.accuracyCalibration.vlocRoutingEta=2.0;   // stated raster eta: no pilot
    const auto s=SolidSetup::Resolve(lat, mol, o);
    EXPECT_DOUBLE_EQ(s->opts.solid.tolerances.vlocEps, 5e-6) << "the evaluator is built from these tolerances";
    EXPECT_TRUE(s->opts.solid.tolerances.VlocEpsDerived());
    {   // the same options through a deck run, which files its report: the evaluator's grids section names the vlocEps that ran
        qchem::testsupport::ScratchDir scratch("vlocrouting");   // the files this test writes, removed after it (kept on failure)
        const fs::path dir=scratch.Path();
        json dj={{"structure","Si_diamond"},{"basis",{{"data","SIPP_SR"}}},{"accuracy",1e-5},
                 {"solid",{{"densityEcut",20.0},{"accuracyCalibration",{{"vlocLong",1.0},{"density",1.0},{"vlocRouting",2.0}}}}},
                 {"scf",{{"NMaxIter",1},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"}}}};
        deck::RunSpec spec; deck::FromJson(dj,spec);
        deck::Provenance pv; pv.codeVersion="t";
        qchem::BoundedSCF bounded("the grids report's vlocEps row is the subject: one iteration builds the evaluator");
        const auto out=deck::Run(spec,pv,dir);
        const qchem::report::json* grids=nullptr;
        for (auto it=qchem::report::GlobalReport().begin(); it!=qchem::report::GlobalReport().end(); ++it)
            if (it.key().rfind(out.revision.stem().string()+"@",0)==0 && it.value().contains("grids")) grids=&it.value()["grids"];
        ASSERT_NE(grids, nullptr) << "no filed run named " << out.revision.stem() << " with a grids section";
        ASSERT_TRUE(grids->contains("vlocEps"));
        EXPECT_DOUBLE_EQ((*grids)["vlocEps"]["value"].get<double>(), 5e-6);
        EXPECT_EQ((*grids)["vlocEps"]["source"].get<std::string>(), "derived");
        EXPECT_EQ((*grids)["vlocEps"]["rigorous"].get<double>(), 1e-5) << "the rigorous piece";
        EXPECT_EQ((*grids)["vlocEps"]["etaRouting"].get<double>(), 2.0) << "the calibration";
        fs::remove_all(dir);
    }

    o.solid.tolerances.vlocEps=3e-7;   // STATED: wins over the fraction
    const auto t=SolidSetup::Resolve(lat, mol, o);
    EXPECT_EQ(t->opts.solid.tolerances.vlocEps, 3e-7);
    EXPECT_FALSE(t->opts.solid.tolerances.VlocEpsDerived());
}

// The egg-box action (doc/GridEpsilonPlan.md §5 verdict 5): round-trips its shift, defaults to a generic 0.037 bohr, and is refused
// before the SCF wherever a rigid translation cannot be compared function for function (an imposed group, +U) or measures nothing.
TEST(Deck, EggBoxRoundTripsAndRefusesWhatCannotTranslate)
{
    auto msg=[](json d){ try { deck::RunSpec s; deck::FromJson(d,s); deck::Resolve(s); } catch (const std::runtime_error& e) { return std::string(e.what()); } return std::string("NO THROW"); };
    auto base=[](json post, json solid, json top=json::object()) { json d={{"structure","NaF_rocksalt"},{"solid",solid},{"postSCF",post}}; d.update(top); return d; };
    deck::RunSpec r;
    deck::FromJson(json{{"structure","NaF_rocksalt"},{"postSCF",{{{"eggBox",json::object()}}, {{"eggBox",{{"shift",{0.1,0,0}}}}}}}}, r);
    ASSERT_EQ(r.postSCF.size(),2u);
    EXPECT_GT(norm(r.postSCF[0].shift), 0.0) << "a default shift that measures something";
    EXPECT_EQ(r.postSCF[1].shift.x, 0.1);
    const json j=deck::ToJson(r); deck::RunSpec back; deck::FromJson(j,back);
    EXPECT_EQ(deck::ToJson(back),j); EXPECT_TRUE(back.postSCF==r.postSCF);
    EXPECT_EQ(msg(base({{{"eggBox",json::object()}}},json::object())),"NO THROW");
    EXPECT_NE(msg(base({{{"eggBox",{{"shift",{0,0,0}}}}}},json::object())).find("zero shift"),std::string::npos);
    EXPECT_NE(msg(base({{{"eggBox",json::object()}}},json::object(),{{"imposeSymmetry",true}})).find("free twin"),std::string::npos);
    EXPECT_NE(msg(base({{{"eggBox",json::object()}}},json{{"hubbard",{{{"site",0},{"l",1},{"U_eV",0.0}}}}})).find("U = 0 twin"),std::string::npos);
    EXPECT_NE(msg(base({{{"eggBox",{{"shift",{0.1,0}}}}}},json::object())).find("[x,y,z]"),std::string::npos);
}

// The XC-mesh audit action (doc/OpenWork.md §3 "A curvature needs an XC-MESH ladder"): round-trips its reference mesh, defaults to lane B's
// (80, 48), and is refused before the SCF where it cannot work (a plane-wave run has no Becke mesh) or names no mesh.
TEST(Deck, MeshAuditRoundTripsAndRefusesANonPositiveMesh)
{
    auto msg=[](json d){ try { deck::RunSpec s; deck::FromJson(d,s); deck::Resolve(s); } catch (const std::runtime_error& e) { return std::string(e.what()); } return std::string("NO THROW"); };
    auto base=[](json post) { return json{{"structure","NaF_rocksalt"},{"postSCF",post}}; };
    deck::RunSpec r;
    deck::FromJson(base({{{"meshAudit",json::object()}}, {{"xcMeshAudit",{{"nRadial",60},{"angularDegree",35}}}}}), r);   // xcMeshAudit: the old name, an alias
    ASSERT_EQ(r.postSCF.size(),2u);
    EXPECT_EQ(r.postSCF[0].xcRefNRadial, 80); EXPECT_EQ(r.postSCF[0].xcRefAngularDegree, 48);
    EXPECT_EQ(r.postSCF[1].xcRefNRadial, 60); EXPECT_EQ(r.postSCF[1].xcRefAngularDegree, 35);
    const json j=deck::ToJson(r); deck::RunSpec back; deck::FromJson(j,back);
    EXPECT_EQ(deck::ToJson(back),j); EXPECT_TRUE(back.postSCF==r.postSCF);
    EXPECT_EQ(msg(base({{{"meshAudit",json::object()}}})),"NO THROW");
    EXPECT_NE(msg(base({{{"meshAudit",{{"nRadial",0}}}}})).find("> 0"),std::string::npos);
    EXPECT_NE(msg(base({{{"meshAudit",{{"angularDeg",40}}}}})).find("angularDeg"),std::string::npos) << "a typo is refused, not ignored";
}

// The displace action (OpenWork F): its points round-trip, and a deck is refused before the SCF where ONE SolidSession could not run
// them -- the free run's mesh still the symmetric one, an atom past the structure, a zero delta, no points at all.
TEST(Deck, DisplaceRoundTripsAndRefusesWhatASessionCannotRun)
{
    auto msg=[](json d){ try { deck::RunSpec s; deck::FromJson(d,s); deck::Resolve(s); } catch (const std::runtime_error& e) { return std::string(e.what()); } return std::string("NO THROW"); };
    const json plain={{"meshSymmetric",false}};
    auto base=[](json pts, json solid, json top=json::object())
    { json d={{"structure","NaF_rocksalt"},{"solid",solid},{"postSCF",{{{"displace",{{"points",pts}}}}}}}; d.update(top); return d; };
    const json pts={{{"atoms",{1}},{"delta",{0.1,0,0}}}, {{"atoms",json::array()},{"delta",{0.1,0,0}}}};   // one ion, then the rigid twin
    deck::RunSpec r; deck::FromJson(base(pts,plain), r);
    ASSERT_EQ(r.postSCF.size(),1u); ASSERT_EQ(r.postSCF[0].points.size(),2u);
    EXPECT_EQ(r.postSCF[0].points[0].atoms, std::vector<size_t>{1});
    EXPECT_TRUE(r.postSCF[0].points[1].atoms.empty()) << "empty = every atom";
    EXPECT_EQ(r.postSCF[0].points[0].delta.x, 0.1);
    const json j=deck::ToJson(r); deck::RunSpec back; deck::FromJson(j,back);
    EXPECT_EQ(deck::ToJson(back),j); EXPECT_TRUE(back.postSCF==r.postSCF);
    EXPECT_EQ(msg(base(pts,plain)),"NO THROW");
    EXPECT_NE(msg(base(pts,{{"meshSymmetric",true}})).find("meshSymmetric false"),std::string::npos) << "a stated invariant free mesh switches along a path";
    EXPECT_EQ(msg(base(pts,json::object())),"NO THROW") << "unstated resolves plain on a path (policy QuadratureMeshInvariance: no little-group response)";
    EXPECT_EQ(msg(base(pts,json::object(),{{"imposeSymmetry",true}})),"NO THROW") << "an imposed run's mesh is the group's: the session refuses a point that breaks it";
    EXPECT_NE(msg(base({{{"atoms",{2}},{"delta",{0.1,0,0}}}},plain)).find("past the structure"),std::string::npos);
    EXPECT_NE(msg(base({{{"atoms",{0}},{"delta",{0,0,0}}}},plain)).find("zero delta"),std::string::npos);
    EXPECT_NE(msg(base(json::array(),plain)).find("no points"),std::string::npos);
    EXPECT_NE(msg(base({{{"atoms",{0}},{"delta",{0.1,0}}}},plain)).find("[x,y,z]"),std::string::npos);
    EXPECT_NE(msg(base({{{"atom",0},{"delta",{0.1,0,0}}}},plain)).find("unknown key"),std::string::npos);
    // An audit reads the deck's own positions: after a displace it would pass for the displaced point's, before one it says what it is.
    const json audit={{"meshAudit",{{"nRadial",120},{"angularDegree",53}}}}, move={{"displace",{{"points",pts}}}};
    auto listed=[&](json post) { return json{{"structure","NaF_rocksalt"},{"solid",plain},{"postSCF",post}}; };
    EXPECT_NE(msg(listed({move,audit})).find("not a displaced point"),std::string::npos);
    EXPECT_EQ(msg(listed({audit,move})),"NO THROW");
}

TEST(Deck, APolarizedPlusUDeckMustStateItsMagneticOrdering)
{
    auto msg=[](json opts)
    {
        deck::RunSpec s; json d={{"structure","NiO_AFM2"}}; d.update(opts); deck::FromJson(d,s);
        try { deck::Resolve(s); } catch (const std::runtime_error& e) { return std::string(e.what()); }
        return std::string("NO THROW");
    };
    const json H={{"site",0},{"l",2},{"U_eV",4.0}};
    EXPECT_NE(msg({{"multiplicity",1},{"spin","Polarized"},{"solid",{{"hubbard",{H}}}}}).find("please state spins"),std::string::npos) << "never derived from the seed any more; the deck key is named";
    EXPECT_NE(msg({{"multiplicity",1},{"spin","Polarized"},{"solid",{{"hubbard",{H}}}}}).find("Ni Ni O O"),std::string::npos) << "the message names the sites";
    EXPECT_EQ(msg({{"multiplicity",1},{"spin","Polarized"},{"spins",{1,-1,0,0}},{"solid",{{"hubbard",{H}}}}}),"NO THROW");
    EXPECT_EQ(msg({{"multiplicity",1},{"spin","Polarized"},{"solid",{{"hubbard",{H}},{"greyImposition",true}}}}),"NO THROW") << "the erasure control states 'no decoration'";
    EXPECT_EQ(msg({{"solid",{{"hubbard",{H}}}}}),"NO THROW") << "unpolarized: nothing to order";
    EXPECT_EQ(msg({{"multiplicity",1},{"spin","Polarized"}}),"NO THROW") << "no +U: the imposed-without-U path is not (yet) covered";
    EXPECT_NE(msg({{"multiplicity",1},{"spin","Polarized"},{"spins",{1,-1}},{"solid",{{"hubbard",{H}}}}}).find("2 entries for 4 sites"),std::string::npos);
    EXPECT_NE(msg({{"spins",{2,-1,0,0}}}).find("-1, 0 or +1"),std::string::npos);
}

// multiplicity 1 is the two-channel SINGLET, nUp = nDown (OpenWork §3, lane H 2026-11-01): an odd electron count cannot hold it, and it
// once ran a silent doublet (bcc Li, 53 mHa off, CONVERGED).  Refused at resolve -- unless one Fermi level sets the channels.
TEST(Deck, MultiplicityOneOnAnOddCountIsRefusedUnlessTheSpinsShareAFermiLevel)
{
    auto msg=[](json opts)
    {
        deck::RunSpec s; json d={{"structure","NaF_rocksalt"}}; d.update(opts); deck::FromJson(d,s);   // 8 electrons (Na q1, F q7)
        try { deck::Resolve(s); } catch (const std::runtime_error& e) { return std::string(e.what()); }
        return std::string("NO THROW");
    };
    EXPECT_EQ(msg({{"multiplicity",1},{"spin","Polarized"}}),"NO THROW") << "an even count holds the singlet";
    EXPECT_NE(msg({{"multiplicity",1},{"spin","Polarized"},{"charge",1}}).find("SINGLET"),std::string::npos) << "7 electrons: refused, not a silent doublet";
    EXPECT_NE(msg({{"multiplicity",1},{"spin","Polarized"},{"charge",1}}).find("odd Nelec 7"),std::string::npos) << "the message names the count";
    EXPECT_EQ(msg({{"multiplicity",1},{"spin","Polarized"},{"charge",1},{"solid",{{"spinsShareFermi",true}}}}),"NO THROW") << "one Fermi level: the counts float";
    EXPECT_EQ(msg({{"multiplicity",2},{"spin","Polarized"},{"charge",1}}),"NO THROW") << "the doublet, stated";
    EXPECT_EQ(msg({{"charge",1}}),"NO THROW") << "minimal spin";
    EXPECT_NE(msg({{"multiplicity",2},{"spin","Polarized"}}).find("parity"),std::string::npos) << "a doublet of 8 electrons";
    EXPECT_NE(msg({{"multiplicity",10},{"spin","Polarized"}}).find("parity"),std::string::npos) << "2S = 9 > 8 electrons";
}

// The IonicSAD charge order is STATED or derived (OpenWork §3 "Spinel charge order is CHOSEN by atom index", 2026-10-30): a stated
// order is one charge per site, conserves the cell's charge, and seeds an IonicSAD run -- else the deck is refused at resolve.
TEST(Deck, AStatedChargeOrderIsOnePerSiteNeutralAndIonicSAD)
{
    auto msg=[](json opts)
    {
        deck::RunSpec s; json d={{"structure","NiO_AFM2"}}; d.update(opts); deck::FromJson(d,s);
        try { deck::Resolve(s); } catch (const std::runtime_error& e) { return std::string(e.what()); }
        return std::string("NO THROW");
    };
    EXPECT_EQ(msg({{"solid",{{"siteCharges",{2,2,-2,-2}}}}}),"NO THROW") << "IonicSAD is the default seed";
    { const std::string m=msg({{"solid",{{"siteCharges",{2,-2}}}}}); EXPECT_NE(m.find("deck: solid.siteCharges has 2 entries for 4 sites (Ni Ni O O)"),std::string::npos) << m; }
    EXPECT_NE(msg({{"solid",{{"siteCharges",{3,2,-2,-2}}}}}).find("sum to 1, not 0"),std::string::npos);
    EXPECT_NE(msg({{"seed","SAD"},{"solid",{{"siteCharges",{2,2,-2,-2}}}}}).find("not IonicSAD"),std::string::npos) << "nothing else reads it";
}

//! A grid field set beside cellKind Auto used to be DROPPED (Auto resolves to a calibrated recipe): a β-MnO₂ mesh-convergence run came
//! back bit-identical.  Resolve refuses it, naming the field, so --check catches it before a revision is claimed.
TEST(Deck, AQuadratureMeshRecipeFieldUnderAutoIsRefusedAtResolve)
{
    auto msg=[](json quadratureMesh)
    {
        deck::RunSpec s; deck::FromJson(json{{"structure","Si_diamond"},{"xc",{{"mesh",quadratureMesh}}}},s);
        try { deck::Resolve(s); } catch (const std::runtime_error& e) { return std::string(e.what()); }
        return std::string("NO THROW");
    };
    EXPECT_NE(msg({{"nRadial",60}}).find("nRadial"),std::string::npos);
    EXPECT_EQ(msg({{"cellKind","Becke"},{"nRadial",60}}),"NO THROW") << "a stated kind takes its recipe";
    EXPECT_EQ(msg(json::object()),"NO THROW") << "Auto with nothing set";
}

//! `rundeck --check` once passed a Pulay mixer with no pulayDepth, which the run then refused at its first iteration (OpenWork §3, lane H
//! 2026-11-03).  Resolve now runs the run's own stage policy (StageMixer, qchem.SCFRecipe ResolveStageMixer), so the deck is refused with
//! the run's message, naming the stage.
TEST(Deck, AMixerTheRunWouldRefuseIsRefusedAtResolve)
{
    auto msg=[](json extra)
    {
        json d={{"structure","Si_diamond"}}; d.update(extra);
        deck::RunSpec s; deck::FromJson(d,s);
        try { deck::Resolve(s); } catch (const std::runtime_error& e) { return std::string(e.what()); }
        return std::string("NO THROW");
    };
    EXPECT_NE(msg({{"scf",{{"mixer","Pulay"}}}}).find("deck: scf.mixer -- scf.mixer Pulay with no scf.pulayDepth"),std::string::npos);
    EXPECT_EQ(msg({{"scf",{{"mixer","Pulay"},{"pulayDepth",8}}}}),"NO THROW") << "the stated recipe";
    EXPECT_NE(msg({{"scf",{{"mixer","Kerker"}}}}).find("scf.mixer Kerker with no scf.kerkerG0"),std::string::npos);
    EXPECT_NE(msg({{"scf",{{"mixer","Pulay"},{"pulayDepth",8}}},{"accelerator","DIIS"}}).find("R1.1"),std::string::npos)
        << "a density history beside a stated Fock history";
    EXPECT_EQ(msg({{"scf",{{"mixer","Pulay"},{"pulayDepth",8}}},{"accelerator","GDM"}}),"NO THROW");
    EXPECT_NE(msg({{"schedule",{{{"accelerator","Null"},{"scf",{{"mixer","Linear"}}}},{{"accelerator","Null"},{"scf",{{"mixer","Pulay"}}}}}}})
              .find("deck: schedule.1.scf.mixer -- "),std::string::npos) << "the message names the stage";
    EXPECT_EQ(msg(json::object()),"NO THROW") << "Auto";
}

TEST(Deck, PostSCFRunsOnTheConvergedCalculationAndTheRecordKeepsTheResults)
{
    qchem::testsupport::ScratchDir scratch("post");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    json d={{"structure","Si_diamond"},{"basis",{{"data","SIPP_SR"}}},
        {"solid",{{"densityEcut",20.0},{"hubbard",{{{"site",0},{"l",1},{"U_eV",0.0}},{{"site",1},{"l",1},{"U_eV",0.0}}}}}},
        {"scf",{{"NMaxIter",60},{"minDeltaRhoPerElectron",1e-3},{"minDeltaE",1e-6},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"},{"startingRelaxRo",0.3}}},
        {"postSCF",{{{"estimateHubbardU",json::object()}}}}};
    deck::RunSpec spec; deck::FromJson(d,spec);
    deck::Provenance pv; pv.codeVersion="t";
    const auto out=deck::Run(spec,pv,dir);
    ASSERT_TRUE(out.converged) << out.summary;
    ASSERT_EQ(out.postSCF.size(),1u);
    EXPECT_EQ(out.postSCF[0].action,"estimateHubbardU"); EXPECT_TRUE(out.postSCF[0].ok) << out.postSCF[0].summary;
    const json rec=json::parse(std::ifstream(out.revision));
    ASSERT_TRUE(rec.contains("results"));
    EXPECT_TRUE(rec.at("results").at("converged"));
    EXPECT_NEAR(rec.at("results").at("energy").get<double>(), *out.energy, 1e-12);
    const json est=rec.at("results").at("postSCF")[0].at("estimates");
    ASSERT_EQ(est.size(),2u) << "one estimate per manifold";
    EXPECT_TRUE(est[0].contains("Ueff_eV"));
    EXPECT_TRUE(rec.contains("run")) << "the deck part of the record is intact beside the results";
    fs::remove_all(dir);
}

// THE RUN'S THREADS (OpenWork §2 "Per-run thread count", user 2026-11-12): the deck key `threads` round-trips, is stated-only in the
// record, refuses a negative count; ONE process runs the same deck at 1 and at 4 OpenMP threads, each run's report files the counts
// it ran on, the energies agree to 1e-12, and leaving the scope restores the process's counts.
TEST(Deck, TheRunsThreadsAreScopedReportedAndMoveNoEnergy)
{
    {
        deck::RunSpec r; deck::FromJson({{"structure","Si_diamond"},{"threads",{{"openmp",3},{"blas",2}}}}, r);
        EXPECT_EQ(r.threads, (ThreadCounts{3,2}));
        deck::RunSpec back; deck::FromJson(deck::ToJson(r), back);
        EXPECT_EQ(back.threads, r.threads);
        deck::RunSpec none; deck::FromJson({{"structure","Si_diamond"}}, none);
        EXPECT_FALSE(deck::ToJson(none).contains("threads")) << "absent = the process's own counts; the record states only a stated one";
        EXPECT_THROW({ deck::RunSpec bad; deck::FromJson({{"structure","Si_diamond"},{"threads",{{"openmp",-1}}}}, bad); }, std::runtime_error);
        EXPECT_THROW({ deck::RunSpec bad; deck::FromJson({{"structure","Si_diamond"},{"threads",{{"cores",4}}}}, bad); }, std::runtime_error);
    }
    const int ompBefore=WorkerThreads(), blasBefore=BlasThreads();
    const json payload={
        {"structure","Si_diamond"}, {"basis",{{"data","SIPP_SR"}}},
        {"imposeSymmetry",true},{"solid",{{"densityEcut",20.0}}},
        {"scf",{{"NMaxIter",60},{"minDeltaRhoPerElectron",1e-3},{"minDeltaE",1e-6},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"},{"startingRelaxRo",0.3},{"mergeTol",1e-4}}}};
    std::map<int,double> energy;
    for (int n : {1, 4})
    {
        json p=payload; p["threads"]={{"openmp",n},{"blas",1}};
        deck::RunSpec spec; deck::FromJson(p, spec);
        const report::Run run("threads"+std::to_string(n));
        const ScopedWorkerThreads threads(spec.threads);
        EXPECT_EQ(WorkerThreads(), n);
        auto calc=deck::PrepareAs<SolidCalculation>(spec);
        ASSERT_TRUE(calc->Converge(deck::ScheduleToRun(spec)));
        energy[n]=calc->Result()->Energy();
        const json& rec=report::CurrentRunReport();
        ASSERT_TRUE(rec.contains("scf")) << rec.dump().substr(0,400);
        EXPECT_EQ(rec["scf"]["advanced"]["threads"], (json{{"openmp",n},{"blas",1}})) << "each run files the counts it ran on";
    }
    EXPECT_EQ(WorkerThreads(), ompBefore) << "leaving the scope restores the process's OpenMP count";
    EXPECT_EQ(BlasThreads(), blasBefore) << "... and its BLAS count";
    // 1e-12, not bit identity: a threaded reduction sums in another order (bit identity is gated only for the ERI4 / 3C fills)
    EXPECT_NEAR(energy[4], energy[1], 1e-12) << "Etot at 4 threads vs 1: " << energy[4]-energy[1];
    std::printf("[threads] Etot(1) %.15f  Etot(4) %.15f  diff %.3e\n", energy[1], energy[4], energy[4]-energy[1]);
}

// solid.orthoTol IS ONE FLOOR WITH TWO READERS (OpenWork §3, user feedback 36, 2026-11-12): the trim always, the ortho solver only when it
// truncates.  The solid default (Cholesky) is handed no tolerance -- so it prints no "ignores TruncationTolerance" warning -- and the
// report says the solver does not read the floor; a stated truncating ortho still receives it.
TEST(Deck, OrthoTolIsTheTrimFloorAndReachesTheSolverOnlyWhenItTruncates)
{
    RunOptions o; o.orthoTol=1e-6;
    EXPECT_EQ(o.SolverTruncation(), 0.0) << "Cholesky (the default) does not truncate";
    for (Ortho t : {Eigen, SVD, CholeskyPivoted}) { o.ortho=t; EXPECT_EQ(o.SolverTruncation(), 1e-6) << int(t); }
    for (Ortho t : {Auto, Orthonormal})          { o.ortho=t; EXPECT_EQ(o.SolverTruncation(), 0.0) << int(t); }

    const json payload={
        {"structure","Si_diamond"}, {"basis",{{"data","SIPP_SR"},{"autoTrim",true}}},
        {"imposeSymmetry",true},{"orthoTol",1e-6},{"solid",{{"densityEcut",20.0}}},
        {"scf",{{"NMaxIter",60},{"minDeltaRhoPerElectron",1e-3},{"minDeltaE",1e-6},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"},{"startingRelaxRo",0.3},{"mergeTol",1e-4}}}};
    deck::RunSpec spec; deck::FromJson(payload, spec);
    const report::Run run("orthoTol");
    testing::internal::CaptureStderr();
    auto calc=deck::Prepare(spec);
    const std::string err=testing::internal::GetCapturedStderr();
    EXPECT_EQ(err.find("ignores TruncationTolerance"), std::string::npos) << err;
    const json& rec=report::CurrentRunReport();
    ASSERT_TRUE(rec.contains("basis") && rec["basis"].contains("orthoTol")) << rec.dump().substr(0,400);
    EXPECT_EQ(rec["basis"]["orthoTol"], (json{{"value",1e-6},{"solverTruncates",false}}));
}

// A DECK REFUSED WHILE IT IS READ OR RESOLVED FILES ITS ROW (OOD-SOLID G5 (a)): the driver opens its run before the deck is read (the GUI
// bridge's `<name> build`), so an unknown key, a malformed value or an unknown structure leaves ONE `Deck` refuse row in the run -- the
// refused record says why -- and the caller still sees the std::runtime_error it always did.  A key refused deep in a nested block (the
// RunSpec reader -> the solid block -> its tolerances) is filed once, where it fired, not again at each reader on the way out.
TEST(Deck, ARefusalWhileReadingOrResolvingTheDeckFilesOneDeckRowInTheOpenRun)
{
    auto refusedRows=[](const json& deckJson, bool resolve)
    {
        const report::Run run("deck refused");
        deck::RunSpec spec;
        std::string what;
        try { deck::FromJson(deckJson, spec); if (resolve) (void)deck::Resolve(spec); }
        catch (const std::runtime_error& e) { what=e.what(); }
        EXPECT_FALSE(what.empty()) << deckJson.dump() << ": the deck should have been refused";
        const auto rows=policy::Rows(report::CurrentRunReport(), "Deck");
        for (const auto& r : rows)
        {
            EXPECT_EQ(r.at("verdict"), "refuse");
            EXPECT_EQ(r.at("reason"), what) << "the row says what the caller was told";
        }
        return rows.size();
    };
    EXPECT_EQ(refusedRows(json{{"structure","Si_diamond"},{"noSuchKey",1}}, false), 1u) << "an unknown top-level key";
    EXPECT_EQ(refusedRows(json{{"structure","Si_diamond"},{"solid",{{"tolerances",{{"noSuchTolerance",1e-6}}}}}}, false), 1u)
        << "a key refused three readers deep is filed once";
    EXPECT_EQ(refusedRows(json{{"structure","Si_diamond"},{"Nelec","eight"}}, false), 1u) << "a malformed value (the json library's type error)";
    EXPECT_EQ(refusedRows(json{{"structure","NoSuchCrystal"}}, true), 1u) << "an unknown structure, at resolve";
    // A deck that reads and resolves files no Deck row.
    {
        const report::Run run("deck accepted");
        deck::RunSpec spec; deck::FromJson(json{{"structure","Si_diamond"}}, spec); (void)deck::Resolve(spec);
        EXPECT_TRUE(policy::Rows(report::CurrentRunReport(), "Deck").empty());
    }
}

import qchem.MoleculeCalculation;   // the Pulay-on-D gate converges the prepared molecule
// THE GUI'S SIX COPIED REFUSALS ARE THE LIBRARY'S, FROM A DECK (OOD-SOLID G5 (b); lane G's survey #15, #17-#21): each combination the GUI
// refused with its own copy is refused by the library's setup when the deck is prepared, with ONE policy row in the open run worded
// "what is wrong -- To fix this, please ...", so the GUI can drop its copy and show the library's.  Two of the six are NOT refusals in the
// library -- molecular HF with a pseudopotential (the molecular PP route builds LDA, PADE or HF) and molecular smearing (the fill is
// structure-neutral) -- nor is molecular Pulay on the density matrix: those GUI copies refuse runs the library takes, so they PREPARE here.
TEST(Deck, TheGuisCopiedRefusalsAreTheLibrarysFromADeck)
{
    auto refusedBy=[](const json& deckJson, const std::string& name)
    {
        SCOPED_TRACE(name+": "+deckJson.dump());
        const report::Run run("gui copy "+name);
        deck::RunSpec spec; deck::FromJson(deckJson, spec);
        std::string what;
        try { (void)deck::Prepare(spec); }
        catch (const std::exception& e) { what=e.what(); }
        ASSERT_FALSE(what.empty()) << "the library prepared it";
        const auto rows=policy::Rows(report::CurrentRunReport(), name);
        ASSERT_EQ(rows.size(), 1u) << "refused, but not by " << name << ": " << what;
        EXPECT_EQ(rows[0].at("verdict"), "refuse");
        const std::string sentence=rows[0].at("decided").get<std::string>()+" -- "+rows[0].at("reason").get<std::string>();
        EXPECT_NE(sentence.find("To fix this, please"), std::string::npos) << sentence;
    };
    const json hub={{{"site",0},{"l",2},{"U_eV",4.0}},{{"site",1},{"l",2},{"U_eV",4.0}}};
    // #15 polarized +U with no stated magnetic ordering
    refusedBy({{"structure","MnO_AFM2"},{"kmesh",{1,1,1}},{"basis",{{"data","VALENCE_LOWQ_SR"}}},{"spin","Polarized"},{"solid",{{"hubbard",hub}}}},
              "StatedMagneticOrdering");
    // #17 molecular DFT+U
    refusedBy({{"structure","H2O"},{"basis",{{"data","dzvp"}}},{"solid",{{"hubbard",{{{"site",0},{"l",1},{"U_eV",4.0}}}}}}}, "ForeignOption");
    // #19 molecular Kerker (G-space) mixing
    refusedBy({{"structure","H2O"},{"basis",{{"data","dzvp"}}},{"scf",{{"mixer","Pulay"},{"kerkerG0",1.0}}}}, "DensityMixerGSpace");
    // #21 a basis without every element
    refusedBy({{"structure","TeF6"},{"basis",{{"data","valence_lowq_vb"}}},{"model","LDA"},{"pp","gth-lda-valence"}}, "BasisCoverage");
    // ... and the GUI copies that refuse what the library runs: #18 molecular smearing, #19 molecular Pulay on D, #20 molecular HF + PP
    for (const json& ok : {json{{"structure","H2O"},{"basis",{{"data","dzvp"}}},{"model","LDA"},{"scf",{{"smearing",{{"kind","fd"},{"width",0.005}}}}}},
                           json{{"structure","O2"},{"basis",{{"data","valence_lowq_vb"}}},{"model","HF"},{"pp","gth-lda-valence"}}})
    {
        deck::RunSpec spec; deck::FromJson(ok, spec);
        EXPECT_NO_THROW((void)deck::Prepare(spec)) << ok.dump() << ": the library runs it, so the GUI's copy is a stale refusal";
    }
    // Molecular Pulay on D RUNS, to convergence -- beside GDM, its one partner on a molecule (Null is refused, pin 32; DIIS is a second
    // extrapolator, policy DensityMixer).  Preparing it was not enough: lane G's re-run found the two forms that prepared and then threw at
    // the first Iterate (TheLibrariesOwnRefusalsFireInThePolicyLayerFromADeck gates those).
    {
        deck::RunSpec spec;
        deck::FromJson(json{{"structure","H2O"},{"basis",{{"data","dzvp"}}},{"model","LDA"},{"accelerator","GDM"},
                            {"scf",{{"mixer","Pulay"},{"kerkerG0",0.0},{"pulayDepth",8}}}}, spec);
        auto calc=deck::Prepare(spec);
        auto* m=dynamic_cast<MoleculeCalculation*>(calc.get());   // a test may cast to the concrete facade (CLAUDE.md)
        ASSERT_TRUE(m);
        EXPECT_TRUE(m->Converge()) << "molecular Pulay on D beside GDM converges";
    }
}

// THE LIBRARIES' OWN REFUSALS NOW FIRE IN THE POLICY LAYER (OOD-SOLID G5 (c)): three combinations a deck could reach were refused only by a
// library throw with no row -- a partial eigensolve on a non-orthonormal basis (LASolver::Factory), a Lebedev degree past the tabulated
// menu (ResolveLebedev), a mesh recipe field beside cellKind Auto (the Mesh library's check).  Each is now a setup policy, so the deck's
// run files EXACTLY ONE refuse row, the policy's own, worded "... -- To fix this, please ..."; and a setup refusal the deck's resolve
// re-throws (StatedMagneticOrdering) is not filed a second time as a Deck row.
TEST(Deck, TheLibrariesOwnRefusalsFireInThePolicyLayerFromADeck)
{
    auto oneRefusal=[](const json& deckJson, const std::string& name, bool prepare)
    {
        SCOPED_TRACE(name+": "+deckJson.dump());
        const report::Run run("library refusal "+name);
        std::string what;
        try { deck::RunSpec spec; deck::FromJson(deckJson, spec); if (prepare) (void)deck::Prepare(spec); else (void)deck::Resolve(spec); }
        catch (const std::exception& e) { what=e.what(); }
        ASSERT_FALSE(what.empty()) << "it was not refused";
        std::vector<report::json> refusals;
        for (const auto& r : policy::Rows(report::CurrentRunReport())) if (r.at("verdict")=="refuse") refusals.push_back(r);
        ASSERT_EQ(refusals.size(), 1u) << what;
        EXPECT_EQ(refusals[0].at("name"), name) << what;
        const std::string sentence=refusals[0].at("decided").get<std::string>()+" -- "+refusals[0].at("reason").get<std::string>();
        EXPECT_NE(sentence.find("To fix this, please"), std::string::npos) << sentence;
    };
    const json si={{"structure","Si_diamond"},{"basis",{{"data","SIPP_SR"}}},{"solid",{{"densityEcut",20.0}}}};
    json bands=si; bands["solid"]["numBands"]=12;
    oneRefusal(bands, "NumBands", true);
    oneRefusal({{"structure","H2O"},{"basis",{{"data","dzvp"}}},{"model","LDA"},{"mesh",{{"angularDegree",9999}}}}, "AngularRule", true);
    json auto_=si; auto_["mesh"]={{"nRadial",60}};
    oneRefusal(auto_, "MeshRecipeUnderAuto", false);
    const json hub={{{"site",0},{"l",2},{"U_eV",4.0}},{{"site",1},{"l",2},{"U_eV",4.0}}};
    oneRefusal({{"structure","MnO_AFM2"},{"kmesh",{1,1,1}},{"basis",{{"data","VALENCE_LOWQ_SR"}}},{"spin","Polarized"},{"solid",{{"hubbard",hub}}}},
               "StatedMagneticOrdering", false);
    // The iterator's own mixer resolve threw these at the FIRST ITERATE with no row (lane G's GUI re-run, 2026-12-16): now
    // policy DensityMixer at prepare -- Pulay with no depth, and Pulay beside the molecule's default DIIS (R1.1, one extrapolator).
    oneRefusal({{"structure","H2O"},{"basis",{{"data","dzvp"}}},{"model","LDA"},{"scf",{{"mixer","Pulay"}}}}, "DensityMixer", true);
    oneRefusal({{"structure","H2O"},{"basis",{{"data","dzvp"}}},{"model","LDA"},{"scf",{{"mixer","Pulay"},{"pulayDepth",8}}}}, "DensityMixer", true);
    oneRefusal({{"structure","B"},{"model","LDA"},{"scf",{{"mixer","Pulay"},{"pulayDepth",8}}}}, "DensityMixer", true);
}

TEST(Deck, KeysStartingWithAnUnderscoreAreCommentsAndShippedDecksLoad)
{
    deck::RunSpec r;
    deck::FromJson(json{{"_doc","a note"},{"structure","Si_diamond"},{"Nelec",8},{"solid",{{"_why","x"}}}}, r);
    EXPECT_EQ(r.opts.Nelec,8);
    EXPECT_FALSE(deck::ToJson(r).contains("_doc")) << "a record does not keep comments";
    // every deck shipped in decks/ parses and resolves (so a stale key in a recipe is caught by ctest, not by the next campaign)
    size_t n=0;
    for (const auto& e : fs::recursive_directory_iterator(fs::path(DECKS_DIR)))
        if (e.path().extension()==".json")
        {
            deck::RunSpec d; ASSERT_NO_THROW(deck::FromJson(deck::LoadDeck(e.path(),"x"),d)) << e.path();
            ASSERT_NO_THROW(deck::Resolve(d)) << e.path();
            ++n;
        }
    EXPECT_GE(n,6u) << "decks/ and decks/bench/";
}

// Every shipped deck VETS: it resolves (postSCF pre-flight included) and its lattice and basis build -- no SCF.  The campaign decks
// (decks/campaigns, reconstructed from the old logs) are the reason: a stale key, a basis file with no block for an element, or a
// postSCF the run could not honour is caught by ctest, not by the first hour of the re-run.
//! Vets every shipped deck whose path under decks/ (generic form, e.g. "campaigns/NiO/x.json") \a in accepts; returns how many.  The set is
//! split across several TESTs by folder (the controller, 2026-12-16): Vet runs the solid setup's Admit, so one test over all 82 decks took
//! 36 s under ctest -j4 load; split, the scheduler spreads it.  The five filters below partition decks/: every deck is vetted exactly once.
static size_t VetShippedDecks(const std::function<bool(const std::string&)>& in)
{
    size_t n=0;
    for (const auto& e : fs::recursive_directory_iterator(fs::path(DECKS_DIR)))
        if (e.path().extension()==".json" && in(fs::relative(e.path(), fs::path(DECKS_DIR)).generic_string()))
        {
            json j=deck::LoadDeck(e.path(),"x");
            // a panel deck vendors its basis beside itself (decks/panel/, resolved by IntegrationTests/GPW/Panel.C the same way)
            if (j.contains("basis") && j["basis"].contains("file"))
            {
                const fs::path f=j["basis"]["file"].get<std::string>(), beside=e.path().parent_path()/f;
                if (f.is_relative() && fs::exists(beside)) j["basis"]["file"]=beside.string();
            }
            deck::RunSpec d; EXPECT_NO_THROW(deck::FromJson(j,d)) << e.path();
            deck::VetReport v;
            EXPECT_NO_THROW(v=deck::Vet(d, fs::temp_directory_path())) << e.path();
            EXPECT_FALSE(v.summary.empty()) << e.path();
            ++n;
        }
    return n;
}
static bool Under(const std::string& rel, const std::string& dir) {return rel.starts_with(dir+"/");}
TEST(Deck, EveryShippedDeckVets)   // everything outside decks/campaigns (the top level, bench, ladder, panel, probes)
{ EXPECT_GE(VetShippedDecks([](const std::string& r){ return !Under(r,"campaigns"); }), 1u); }
// NiO in two (32 s as one test under -j4 load): its four free frozen-chi decks, the heaviest, apart from the rest
TEST(Deck, EveryShippedNiOFrozenChiCampaignDeckVets)
{ EXPECT_GE(VetShippedDecks([](const std::string& r){ return r.starts_with("campaigns/NiO/nio_free_frozen_chi"); }), 1u); }
TEST(Deck, EveryOtherShippedNiOCampaignDeckVets)
{
    EXPECT_GE(VetShippedDecks([](const std::string& r)
                              { return Under(r,"campaigns/NiO") && !r.starts_with("campaigns/NiO/nio_free_frozen_chi"); }), 1u);
}
TEST(Deck, EveryShippedSrVO3CampaignDeckVets)
{ EXPECT_GE(VetShippedDecks([](const std::string& r){ return Under(r,"campaigns/SrVO3"); }), 1u); }
TEST(Deck, EveryOtherShippedCampaignDeckVets)
{
    EXPECT_GE(VetShippedDecks([](const std::string& r)
                              { return Under(r,"campaigns") && !Under(r,"campaigns/NiO") && !Under(r,"campaigns/SrVO3"); }), 1u);
}

// --check REFUSES WHAT THE RUN REFUSES (OpenWork G4, lane S 2026-11-20): a solid deck's Vet runs the setup's own Admit, the entry Prepare
// uses, so each solid setup refusal fires in both with the same policy name.  Before, Vet hand-picked GGARoute and the pin-30 pre-flight,
// and `rundeck --check` printed OK on every deck below.
TEST(Deck, VetRefusesEverySolidSetupRefusalThatPrepareDoes)
{
    const json si={{"structure","Si_diamond"},{"basis",{{"data","SIPP_SR"}}},{"solid",{{"densityEcut",20.0}}}};
    // atSetup false: the deck's own reader refuses it first (a setup check passed through unclipped, 49830931c), in the setup's words
    auto refusedByBoth=[](const json& deckJson, const std::string& name, bool atSetup=true)
    {
        SCOPED_TRACE(name+": "+deckJson.dump());
        deck::RunSpec spec; ASSERT_NO_THROW(deck::FromJson(deckJson, spec)) << "the deck itself reads (the refusal is the setup's)";
        auto refusal=[&](auto&& call) -> std::string
        {
            try { call(); } catch (const std::exception& e) { return e.what(); }
            return {};
        };
        const std::string byVet    =refusal([&]{ (void)deck::Vet(spec, fs::temp_directory_path()); });
        const std::string byPrepare=refusal([&]{ (void)deck::Prepare(spec); });
        ASSERT_FALSE(byPrepare.empty()) << "Prepare admitted it";
        EXPECT_EQ(byVet, byPrepare) << "Vet and Prepare refuse it in the same words";
        if (atSetup) EXPECT_NE(byVet.find("(policy "+name+")"), std::string::npos) << byVet;
    };
    auto with=[&](std::initializer_list<std::pair<const char*, json>> edits)
    {
        json j=si;
        for (const auto& [k,v] : edits)
        {
            const std::string key=k;
            if (const auto dot=key.find('.'); dot!=std::string::npos) j[key.substr(0,dot)][key.substr(dot+1)]=v; else j[key]=v;
        }
        return j;
    };
    refusedByBoth(with({{"model","HF"}}),                                         "SolidFunctional");
    refusedByBoth(with({{"basis.family","planeWave"}}),                            "PlaneWaveEcut");
    refusedByBoth(with({{"basis.family","planeWave"},{"basis.ecut",10.0},{"kmesh",{2,2,2}}}), "PlaneWaveGammaOnly");
    refusedByBoth(with({{"spins",{1}}}),                                           "SiteSpins", false);
    refusedByBoth(with({{"solid.siteCharges",{1,1}}}),                             "SiteCharges", false);
    refusedByBoth(with({{"Nelec",7}}),                                             "ElectronCount");
    refusedByBoth(with({{"solid.numBands",12}}),                                   "NumBands");
    refusedByBoth(with({{"solid.cellStrainAllowance",0.5}}),                       "CellStrainAllowance");
    refusedByBoth(with({{"basis.autoTrim",true},{"orthoTol",0.0}}),                "BasisTrim", false);
    {
        json ball=si; ball["solid"].erase("densityEcut"); ball["accuracy"]=0.0;
        refusedByBoth(ball, "DensityBall");
    }
}

// ---- an INLINE structure (2026-10-31, the GUI's door): the deck states the cell instead of naming it ----
//! THE FRIEND (src/forward.H): the restart fingerprint a built calculation would save -- what "the same run" means to a restart.
class DeckTests
{
public:
    static StateFingerprint Fingerprint(const SolidCalculation& c) { return c.Fingerprint(qchem::Smearing{}); }
};

namespace {
// Si_diamond stated inline in the shape lane G's translator writes: explicit lattice vectors (CubicF a = 10.26: the a/2 columns),
// no name, no pp (solid.pp's default, gth-lda-valence, is the material's set).  Copied, not read: the test states what it means.
json SiInline()
{
    return {{"lattice",{{"vectors_bohr",{{0.0,5.13,5.13},{5.13,0.0,5.13},{5.13,5.13,0.0}}}}},
            {"atoms",json::array({{{"el","Si"},{"frac",{0.0,0.0,0.0}}}, {{"el","Si"},{"frac",{0.25,0.25,0.25}}}})}};
}
const json kSiRecipe={{"basis",{{"data","SIPP_SR"}}},{"imposeSymmetry",true},{"solid",{{"densityEcut",20.0}}},
                      {"scf",{{"NMaxIter",60},{"minDeltaRhoPerElectron",1e-3},{"minDeltaE",1e-6},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"},{"startingRelaxRo",0.3},{"mergeTol",1e-4}}}};
deck::RunSpec SiDeck(const json& structure)
{
    json d=kSiRecipe; d["structure"]=structure;
    deck::RunSpec r; deck::FromJson(d,r); return r;
}
}

TEST(Deck, AnInlineStructureIsTheStructureKeyAsAnObjectAndRoundTrips)
{
    deck::RunSpec r;
    EXPECT_THROW(deck::FromJson(json{{"kmesh",{1,1,1}}},r),std::runtime_error) << "no structure";
    EXPECT_THROW(deck::FromJson(json{{"structure",42}},r),std::runtime_error) << "a name or an object";
    EXPECT_THROW(deck::FromJson(json{{"structure","Si_diamond"},{"inlineStructure",SiInline()}},r),std::runtime_error) << "no second key";
    deck::RunSpec both=SiDeck("Si_diamond"); both.inlineStructure=SiInline();
    EXPECT_THROW((void)deck::Resolve(both),std::runtime_error) << "a name AND an inline cell, built in C++";

    deck::RunSpec in=SiDeck(SiInline());
    EXPECT_TRUE(in.structure.empty());
    EXPECT_EQ(in.StructureName(),"inline") << "an inline cell with no name";
    json named=SiInline(); named["name"]="Si_mine";
    EXPECT_EQ(SiDeck(named).StructureName(),"Si_mine");
    const json j=deck::ToJson(in);
    EXPECT_TRUE(j.at("structure").is_object()) << "the record states the cell, not a name it does not have";
    deck::RunSpec back; deck::FromJson(j,back); EXPECT_EQ(deck::ToJson(back),j);

    // resolved like a named one: the species and Nelec are derived from the set (solid.pp here; the entry's own `pp` if it has one)
    deck::RunSpec ref=SiDeck("Si_diamond");
    const auto mi=deck::Resolve(in), mn=deck::Resolve(ref);
    EXPECT_EQ(in.opts.Nelec,ref.opts.Nelec); EXPECT_EQ(in.opts.species,ref.opts.species); EXPECT_EQ(in.opts.pp,ref.opts.pp);
    EXPECT_EQ(mi.cell->GetNumAtoms(),mn.cell->GetNumAtoms());

    // strict: a typo in the entry would build a DIFFERENT cell silently
    auto refused=[](json entry, const std::string& what)
    {
        deck::RunSpec x=SiDeck(entry);
        try { (void)deck::Resolve(x); ADD_FAILURE() << "no throw for " << what; }
        catch (const std::runtime_error& e) { EXPECT_NE(std::string(e.what()).find(what),std::string::npos) << e.what(); }
    };
    json both2=SiInline(); both2["lattice"]["type"]="CubicF";      refused(both2,"unknown key 'type'");
    json bravais=SiInline(); bravais["lattice"]={{"type","CubicF"},{"alfa",60.0}}; refused(bravais,"unknown key 'alfa'");
    json short3=SiInline(); short3["lattice"]["vectors_bohr"]={{1,0,0},{0,1,0}}; refused(short3,"three 3-vectors");
    json extra=SiInline(); extra["kmesh"]={2,2,2};                  refused(extra,"unknown key 'kmesh'");
    json badAtom=SiInline(); badAtom["atoms"][0]["fracs"]={0,0,0};  refused(badAtom,"unknown key 'fracs'");
    json badName=SiInline(); badName["name"]="a/b";                 refused(badName,"file stem");
}

// The claim lane G binds to: an inline deck -- in lane G's shape, explicit lattice vectors -- and its named twin are the SAME run:
// the fingerprint a saved state would carry, built by deck::Prepare (which stops before the SCF), agrees with no difference at all,
// so either one's state resumes the other EXACTLY.
//! OpenWork §3 "A deck cannot name Te with a PP" (2026-11-11): the default set (gth-lda-valence) once listed 18 elements by hand and refused
//! every other one, so a Te deck needed the json edited.  The set now resolves any element the GTH database covers to its smallest q.
TEST(Deck, AnyElementTheGTHDatabaseCoversResolvesOnTheDefaultSet)
{
    json te={{"lattice",{{"vectors_bohr",{{12.0,0.0,0.0},{0.0,12.0,0.0},{0.0,0.0,12.0}}}}},
             {"atoms",json::array({{{"el","Te"},{"frac",{0.0,0.0,0.0}}}, {{"el","F"},{"frac",{0.15,0.0,0.0}}}})}};
    deck::RunSpec r; deck::FromJson(json{{"structure",te}},r);
    (void)deck::Resolve(r);
    std::map<std::string,int> q; for (const auto& [el,v] : r.opts.species) q[el]=v;
    EXPECT_EQ(q.at("Te"),6) << "GTH-PADE-q6, the only LDA Te";
    EXPECT_EQ(q.at("F"),7);
    EXPECT_EQ(r.opts.Nelec,13);
}

TEST(Deck, AnInlineDeckAndItsNamedTwinBuildTheSameFingerprint)
{
    const auto a=deck::PrepareAs<SolidCalculation>(SiDeck("Si_diamond"));
    const auto b=deck::PrepareAs<SolidCalculation>(SiDeck(SiInline()));
    auto cmp=CompareSolidFingerprints(DeckTests::Fingerprint(*a), DeckTests::Fingerprint(*b));
    ASSERT_TRUE(cmp) << cmp.Error().details;
    EXPECT_TRUE(cmp->empty()) << "a warm difference: " << (cmp->empty() ? "" : cmp->front());
    // and a moved atom IS a different cell (the comparison is not vacuous)
    json moved=SiInline(); moved["atoms"][1]["frac"]={0.25,0.25,0.26};
    const auto c=deck::PrepareAs<SolidCalculation>(SiDeck(moved));
    auto cmp2=CompareSolidFingerprints(DeckTests::Fingerprint(*a), DeckTests::Fingerprint(*c));
    EXPECT_TRUE(!cmp2 || !cmp2->empty()) << "a moved atom left the fingerprint unchanged";
}

// THE CURRENT ITERATE OF A CRYSTAL, SAMPLED MID-RUN (lane G 2026-11-10, the twin of the molecular facade's): from the observer,
// SolidCalculation::MakeIterateDensity builds the latest diagonalisation's density; before any iteration there is none (a refusal);
// mid-run it is not the answer; after the last iteration it IS the converged Density(), point for point.
TEST(Deck, ACrystalsCurrentIterateIsSampledFromTheObserverAndEndsAsTheConvergedDensity)
{
    deck::RunSpec spec=SiDeck("Si_diamond");
    const rvec3_t bond(1.2825, 1.2825, 1.2825), interstitial(5.13, 5.13, 5.13);
    std::vector<double> mid;
    const std::unique_ptr<SolidCalculation> calc=deck::PrepareAs<SolidCalculation>(spec);
    calc->OnIteration([&](const auto& row)
    {
        if (row.iteration==2) { const auto rho=calc->MakeIterateDensity(); mid={(*rho)(bond), (*rho)(interstitial)}; }
        EXPECT_EQ(calc->MakeIterateSpinDensity()->operator()(bond), 0.0) << "unpolarized: the zero field";
    });
    EXPECT_THROW((void)calc->MakeIterateDensity(), std::logic_error) << "no iteration has run: nothing to sample";
    auto R=calc->Converge(deck::ScheduleToRun(spec));
    ASSERT_TRUE(R);
    ASSERT_EQ(mid.size(), 2u);
    EXPECT_NE(mid[0], R->Density()(bond)) << "a mid-run iterate is not the answer";
    const auto last=calc->MakeIterateDensity();
    EXPECT_DOUBLE_EQ((*last)(bond),         R->Density()(bond));
    EXPECT_DOUBLE_EQ((*last)(interstitial), R->Density()(interstitial));
}

// deck::Prepare STOPS BEFORE THE SCF, and Run is Prepare + Converge: the observer has seen nothing until the caller converges, and the
// converged energy is Run's own, to roundoff (ONE path).
TEST(Deck, PrepareStopsBeforeTheSCFAndRunIsPreparePlusConverge)
{
    deck::RunSpec spec=SiDeck("Si_diamond");
    size_t seen=0;
    const auto calc=deck::PrepareAs<SolidCalculation>(spec);
    calc->OnIteration([&](const auto&){ ++seen; });   // the neutral observer face, attached before the caller converges
    EXPECT_EQ(seen,0u) << "Prepare ran an SCF";
    EXPECT_FALSE(calc->DidConverge());
    auto R=calc->Converge(deck::ScheduleToRun(spec));
    ASSERT_TRUE(R);
    EXPECT_GT(seen,0u) << "the observer was not attached before the first iteration";

    qchem::testsupport::ScratchDir scratch("build");   // the files this test writes, removed after it (kept on failure)

    const fs::path dir=scratch.Path();
    deck::Provenance pv; pv.commandLine="test"; pv.codeVersion="t";
    const deck::RunOutcome out=deck::Run(spec,pv,dir);
    ASSERT_TRUE(out.converged) << out.summary;
    EXPECT_NEAR(R->Energy(), *out.energy, kSameRunRoundoff*std::abs(*out.energy)) << "the deck path adds nothing (to threaded roundoff)";
    fs::remove_all(dir);

    deck::RunSpec stem=spec; stem.state.restartFrom="Si_diamond.r001";
    EXPECT_THROW((void)deck::Prepare(stem),std::runtime_error) << "a revision stem needs Run's outDir";
    deck::RunSpec missing=spec; missing.state.restartFrom="/nonexistent/x.h5";
    EXPECT_THROW((void)deck::Prepare(missing),std::runtime_error);
    EXPECT_EQ(deck::ScheduleToRun(stem).size(),1u) << "a restart runs the final stage only";
}

// PrepareAs is Prepare answered as the kind's facade: the SAME object for a cell, and a deck of another kind THROWS FaceMissing naming the
// structure (the one checked cast lives in the factory module, never in the callers).
TEST(Deck, PrepareAsAnswersTheKindsFacadeAndRefusesAnotherKindByName)
{
    EXPECT_TRUE(deck::PrepareAs<SolidCalculation>(SiDeck("Si_diamond"))) << "a cell's Prepare is a SolidCalculation";
    deck::RunSpec water;
    deck::FromJson(json{{"structure","H2O"},{"basis",{{"data","dzvp"}}},{"model","LDA"}}, water);
    try { (void)deck::PrepareAs<SolidCalculation>(water); FAIL() << "a molecule deck answered as a SolidCalculation"; }
    catch (const FaceMissing& e) { EXPECT_NE(std::string(e.what()).find("H2O"), std::string::npos) << e.what(); }
}

//! THE REPORT IS WRITE-ONLY (V-REPORT-WRITEONLY, 2026-11-02): library code never reads the run report back to decide.  On Si k222 (eight
//! k-blocks sharing ONE raster ladder, V-BS-RASTER) the run files each raster verdict ONCE and renders it once -- the ladder reports
//! itself once, no dedup needed -- and the grid audit's recorded verdicts are what the rasters' owner (the ladder) answers, which are the
//! rows the run filed.
TEST(Deck, AK222RunFilesEachRasterVerdictOnceAndTheAuditAsksTheBasisForIt)
{
    qchem::testsupport::ScratchDir scratch("writeonly");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    json d={{"structure","Si_diamond"},{"kmesh",{2,2,2}},{"basis",{{"data","SIPP_SR"}}},{"solid",{{"densityEcut",20.0}}},
        {"scf",{{"NMaxIter",60},{"minDeltaRhoPerElectron",1e-6},{"minDeltaE",1e-8},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"}}},
        {"postSCF",{{{"gridAudit",json::object()}}}}};
    deck::RunSpec spec; deck::FromJson(d,spec);
    deck::Provenance pv; pv.codeVersion="t";
    testing::internal::CaptureStdout();
    const auto out=deck::Run(spec,pv,dir);
    const std::string console=testing::internal::GetCapturedStdout();
    ASSERT_TRUE(out.converged) << out.summary;

    auto count=[&](const std::string& what) { size_t n=0; for (size_t i=console.find(what); i!=std::string::npos; i=console.find(what,i+1)) n++; return n; };
    // The point's ONE ladder files both rows inside its grids section (V-BS-RASTER), so each verdict's term renders once.
    EXPECT_EQ(count("V_loc long (integrate-back)"), 1u) << "the V_long verdict renders once, not once per k-block";
    EXPECT_EQ(count("density collocation (Hartree + XC raster)"), 1u);

    const qchem::report::json* run=nullptr;
    for (auto it=qchem::report::GlobalReport().begin(); it!=qchem::report::GlobalReport().end(); ++it)
        if (it.key().rfind(out.revision.stem().string()+"@",0)==0) run=&it.value();
    ASSERT_NE(run, nullptr) << "no filed run named " << out.revision.stem();
    ASSERT_TRUE(run->contains("grids"));
    std::ifstream in(out.revision); const json rec=json::parse(in);
    const auto& verdicts=rec["results"]["postSCF"][0]["verdicts"];
    for (const char* k : {"auditDensity","auditVlocLong"})
    {
        ASSERT_TRUE((*run)["grids"].contains(k)) << k;
        ASSERT_TRUE(verdicts.contains(k)) << k << " missing from the audit's verdicts: " << verdicts.dump();
        EXPECT_EQ(verdicts[k]["status"], (*run)["grids"][k]["status"].get<std::string>()) << k;
        EXPECT_EQ(verdicts[k]["alias"].get<double>(), (*run)["grids"][k]["alias"].get<double>()) << k << ": the basis's answer is the filed row";
    }
    fs::remove_all(dir);
}

// ---- V-FACADE-PARITY P0 (2026-11-17): deck schema 2; the schema-1 translator RETIRED 2026-11-18 ----
// Schema 2 states the structure-neutral options at the top; schema 1 kept them inside `solid` (and read solid.multiplicity >= 1 as a
// POLARIZED solid).  Once the GUI's writer wrote schema 2 (qchem-GUI c38d196) the translator went: an old place, or a stated schema 1, is
// REFUSED by name, naming its home and doc/InputDeck.md -- never read with a guessed meaning.
TEST(Deck, ASchemaOneDeckIsRefusedNamingEachKeysHome)
{
    auto msg=[](const json& d) -> std::string
    { try { deck::RunSpec r; deck::FromJson(d,r); return "NO THROW"; } catch (const std::runtime_error& e) { return e.what(); } };
    const std::string one=msg({{"schema",1},{"structure","Si_diamond"}});
    EXPECT_NE(one.find("schema 1 is RETIRED"), std::string::npos) << one;
    EXPECT_NE(one.find("doc/InputDeck.md"), std::string::npos) << one;
    EXPECT_NE(msg({{"schema",3},{"structure","Si_diamond"}}).find("'schema' is 2"), std::string::npos);
    for (const auto& [old, home] : std::vector<std::pair<std::string,std::string>>{{"multiplicity","multiplicity"}, {"seed","seed"},
                                       {"siteSpins","spins"}, {"xcMesh","mesh"}, {"Nelec","Nelec"}, {"accelerator","accelerator"}})
    {
        const std::string m=msg({{"structure","Si_diamond"},{"solid",{{old, json::object()}}}});
        EXPECT_NE(m.find("'solid."+old+"' is the RETIRED schema-1 place of '"+home+"'"), std::string::npos) << m;
        EXPECT_NE(m.find("doc/InputDeck.md"), std::string::npos) << m;
    }
    EXPECT_NE(msg({{"structure","Si_diamond"},{"solid",{{"multiplicity",1}}}}).find("\"spin\": \"Polarized\""), std::string::npos)
        << "the polarized meaning schema 1 gave it is named";

    const json v2={{"schema",2},{"structure","Si_diamond"},{"multiplicity",1},{"spin","Polarized"},{"seed","SAD"},{"spins",{0,0}},
                   {"xc",{{"mesh",{{"cellKind","Becke"},{"nRadial",50}}}}},{"solid",{{"densityEcut",30.0}}}};
    deck::RunSpec a; deck::FromJson(v2,a);
    EXPECT_EQ(a.opts.spin, SpinGroup::Polarized);
    const json rec=deck::ToJson(a);
    EXPECT_EQ(rec.at("schema"), 2) << "a record is written in schema 2";
    EXPECT_FALSE(rec.at("solid").contains("multiplicity")) << "never written at its old place";
    deck::RunSpec again; deck::FromJson(rec,again); EXPECT_EQ(deck::ToJson(again), rec) << "a schema-2 record reloads to itself";
    deck::RunSpec u; deck::FromJson(json{{"structure","Si_diamond"},{"multiplicity",1}}, u);
    EXPECT_EQ(u.opts.spin, SpinGroup::UnPolarized) << "R6: a top-level multiplicity 1 is S = 0, nothing more";
}

// The GUI's AFM deck in its schema-2 shape (qviz/backends/solid2_deck.py `to_deck` since qchem-GUI c38d196): the moments in `spins`, the
// polarized singlet stated, a Hubbard manifold per magnetic site in `solid`.  Its schema-1 spelling is refused.
TEST(Deck, TheGuiWritersAfmDeckIsThePolarizedRun)
{
    const json hub={{{"site",0},{"l",2},{"U_eV",4.0}},{{"site",1},{"l",2},{"U_eV",4.0}}};
    const json v2={{"schema",2},{"structure","MnO_AFM2"},{"kmesh",{1,1,1}},{"basis",{{"data","VALENCE_LOWQ_SR"}}},
                   {"multiplicity",1},{"spin","Polarized"},{"spins",{1,-1,0,0}},{"accelerator","Null"},{"imposeSymmetry",true},{"seed","IonicSAD"},
                   {"solid",{{"hubbard",hub}}},{"scf",{{"smearingkT",0.005},{"NMaxIter",200}}},{"acceleratorOptions",{{"diis",{{"nProj",8}}}}}};
    deck::RunSpec a; deck::FromJson(v2,a);
    EXPECT_EQ(a.opts.spin, SpinGroup::Polarized);
    EXPECT_EQ(a.opts.spins, (std::vector<int>{1,-1,0,0}));
    (void)deck::Resolve(a);
    EXPECT_NO_THROW(RequireStatedMagneticOrdering(a.opts, *Materials::Get("MnO_AFM2").cell)) << "its ordering is stated: the setup admits it";
    const json v1={{"structure","MnO_AFM2"},{"solid",{{"multiplicity",1},{"siteSpins",{1,-1,0,0}},{"hubbard",hub}}}};
    deck::RunSpec b; EXPECT_THROW(deck::FromJson(v1,b), std::runtime_error) << "the old GUI spelling";
}

// A molecule's Hartree route is a deck key (policy CoulombFit, lane S 2026-11-21): `coulomb.fit` and `coulomb.auxBasis` read into the
// options and the molecule's record writes them back, so a record reloads to the same fit.
TEST(Deck, AMoleculesCoulombBlockReadsAndRoundTrips)
{
    deck::RunSpec r; deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"fit","Auxiliary"},{"auxBasis","A2_coul"}}}}, r);
    EXPECT_EQ(r.opts.coulomb.fit, Hamiltonian::CoulombFit::Auxiliary);
    EXPECT_EQ(r.opts.coulomb.auxBasis, "A2_coul");
    const json j=deck::ToJson(r);
    EXPECT_EQ(j.at("coulomb").at("auxBasis"), "A2_coul");
    deck::RunSpec back; deck::FromJson(j, back); EXPECT_EQ(deck::ToJson(back), j);
    deck::RunSpec bad;
    EXPECT_THROW(deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"fit","Gaussian"}}}}, bad), std::runtime_error) << "an unknown route name";
    EXPECT_THROW(deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"auxbasis","A1_coul"}}}}, bad), std::runtime_error) << "typo guard";
    // A generated fit set (lane H 2026-12-29): the block names it, each setting on its own, and only what was stated is written back
    deck::RunSpec g; deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"generated",{{"lMax",5}}}}}}, g);
    EXPECT_EQ(g.opts.coulomb.auxBasis, "generated");
    EXPECT_EQ(g.opts.generatedFit, (GeneratedFitOptions{.lMax=5}));
    const json jg=deck::ToJson(g);
    EXPECT_EQ(jg.at("coulomb").at("generated"), (json{{"lMax",5}}));
    deck::RunSpec gBack; deck::FromJson(jg, gBack); EXPECT_EQ(deck::ToJson(gBack), jg);
    deck::RunSpec empty; deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"generated",json::object()}}}}, empty);
    EXPECT_EQ(empty.opts.coulomb.auxBasis, "generated") << "an empty block still names the set";
    EXPECT_FALSE(j.at("coulomb").contains("generated")) << "a run on a fit file does not mention it";
    EXPECT_THROW(deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"auxBasis","A2_coul"},{"generated",json::object()}}}}, bad), std::runtime_error);
    EXPECT_THROW(deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"generated",{{"lmax",5}}}}}}, bad), std::runtime_error) << "typo guard";
    deck::RunSpec audit; deck::FromJson(json{{"structure","H2O"},{"postSCF",{{{"coulombAudit",{{"route","Fit"},{"fit","Auxiliary"},{"auxBasis","generated"},
                                             {"generated",{{"tau",1e-6},{"lMax",4},{"addedL",1}}}}}}}}}, audit);
    EXPECT_EQ(audit.postSCF[0].coulombReferenceFit, (GeneratedFitOptions{.tau=1e-6,.lMax=4,.addedL=1}));
    deck::RunSpec auditBack; deck::FromJson(deck::ToJson(audit), auditBack); EXPECT_EQ(deck::ToJson(auditBack), deck::ToJson(audit));
    EXPECT_THROW(deck::FromJson(json{{"structure","H2O"},{"postSCF",{{{"coulombAudit",{{"route","Fit"},{"fit","Auxiliary"},{"auxBasis","generated"},
                                {"generated",{{"tau",1e-6}}}}}}}}}, bad), std::runtime_error) << "no policy chooses in an audit";
    // V-FIT-AXES: the fit's metric and charge constraint are deck keys too, and round-trip
    deck::RunSpec ax; deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"fit","Auxiliary"},{"metric","Coulomb"},{"constraint","None"}}}}, ax);
    EXPECT_EQ(ax.opts.coulomb.metric, Hamiltonian::CoulombMetric::Coulomb);
    EXPECT_EQ(ax.opts.coulomb.constraint, Hamiltonian::ChargeConstraint::None);
    const json ja=deck::ToJson(ax);
    EXPECT_EQ(ja.at("coulomb").at("constraint"), "None");
    deck::RunSpec axBack; deck::FromJson(ja, axBack); EXPECT_EQ(deck::ToJson(axBack), ja);
    EXPECT_THROW(deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"constraint","Yes"}}}}, bad), std::runtime_error) << "an unknown constraint name";
    // The δ fit's solver is a deck key (the analytic (ij|δ) route, lane S 2026-11-25), and round-trips
    deck::RunSpec an; deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"fit","Delta"},{"solver","Analytic"}}}}, an);
    EXPECT_EQ(an.opts.coulomb.solver, Hamiltonian::CoulombSolver::Analytic);
    const json jn=deck::ToJson(an);
    EXPECT_EQ(jn.at("coulomb").at("solver"), "Analytic");
    deck::RunSpec anBack; deck::FromJson(jn, anBack); EXPECT_EQ(deck::ToJson(anBack), jn);
    EXPECT_THROW(deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"solver","Exact"}}}}, bad), std::runtime_error) << "an unknown solver name";
    // The fitted Hartree's grid knobs (lane B 2026-12-07): the Poisson l cut and the Hartree's radial count, read and written back; a
    // negative count is refused, and the Exact route refuses either BY ITS DECK NAME (AdmitCoulomb's wording, now reachable from a deck).
    deck::RunSpec lg; deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"fit","Delta"},{"lMax",24},{"nRadial",160}}}}, lg);
    EXPECT_EQ(lg.opts.coulomb.lMax, 24);
    EXPECT_EQ(lg.opts.coulomb.nRadial, 160);
    const json jl=deck::ToJson(lg);
    EXPECT_EQ(jl.at("coulomb").at("lMax"), 24);
    EXPECT_EQ(jl.at("coulomb").at("nRadial"), 160);
    deck::RunSpec lgBack; deck::FromJson(jl, lgBack); EXPECT_EQ(deck::ToJson(lgBack), jl);
    EXPECT_THROW(deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"lMax",-1}}}}, bad), std::runtime_error) << "a negative l cut";
    try
    {
        deck::RunSpec ex; deck::FromJson(json{{"structure","H2O"},{"model","LDA"},{"basis",{{"data","dzvp"}}},{"coulomb",{{"route","Exact"},{"lMax",12}}}}, ex);
        (void)deck::Prepare(ex); ADD_FAILURE() << "an Exact route with a stated lMax was accepted";
    }
    catch (const std::exception& e) { EXPECT_NE(std::string(e.what()).find("coulomb.lMax"),std::string::npos) << e.what(); }
    // The exact four-centre J is a Hartree ROUTE, not a fit (controller ruling 2026-11-25), and round-trips
    deck::RunSpec ex; deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"route","Exact"}}}}, ex);
    EXPECT_EQ(ex.opts.coulomb.route, Hamiltonian::HartreeRoute::Exact);
    const json je=deck::ToJson(ex);
    EXPECT_EQ(je.at("coulomb").at("route"), "Exact");
    deck::RunSpec exBack; deck::FromJson(je, exBack); EXPECT_EQ(deck::ToJson(exBack), je);
    EXPECT_THROW(deck::FromJson(json{{"structure","H2O"},{"coulomb",{{"route","FourCentre"}}}}, bad), std::runtime_error) << "an unknown route name";
}

// A STATED xc.mesh fills what it leaves unstated from ITS RUN KIND's default (lane B 2026-12-07).  It used to fill from the SOLID's recipe
// (QuadratureMeshDefault) for every kind: a molecule deck stating only nRadial silently ran beckeOrder 3 and the solid's rotated rule (angRot 0.5),
// and MeshSymmetry keeps a rotated rule in the lab frame, so an imposed point group lost its mesh fold (TeF6, multipole plan step 4).
TEST(Deck, AStatedQuadratureMeshFillsTheRestFromItsKindsDefault)
{
    const json mesh={{"mesh",{{"nRadial",90}}}};
    const auto resolved=[&](const char* structure)
    {
        deck::RunSpec r; deck::FromJson(json{{"structure",structure},{"xc",mesh}}, r);
        EXPECT_TRUE(r.opts.quadratureMesh.has_value()) << structure;
        return r.opts.quadratureMesh.value_or(qcMesh::MeshParams{});
    };
    const auto withN=[](qcMesh::MeshParams m) { m.nRadial=90; return m; };
    const qcMesh::MeshParams mol=resolved("SF6");
    EXPECT_EQ(mol, withN(kMolecularMeshDefault)) << "a molecule: the molecule's mesh, every unstated field";
    EXPECT_EQ(mol.beckeOrder, kMolecularMeshDefault.beckeOrder) << "the molecule's partition order, not the solid's";
    EXPECT_EQ(mol.angRot, 0.0) << "a lab-frame rule, so an imposed group can fold the mesh";
    const qcMesh::MeshParams atom=resolved("B");
    EXPECT_EQ(atom, withN(kAtomMeshDefault)) << "an atom: the radial-only set";
    EXPECT_EQ(atom.angular, qcMesh::AngularKind::None);
    EXPECT_EQ(resolved("Si_diamond"), withN(qcMesh::QuadratureMeshDefault())) << "a cell keeps the solid's recipe";
    // And the record reads back to the same run.
    deck::RunSpec r; deck::FromJson(json{{"structure","SF6"},{"xc",mesh}}, r);
    const json j=deck::ToJson(r); deck::RunSpec back; deck::FromJson(j, back); EXPECT_EQ(deck::ToJson(back), j);
}

// THE gradient ACTION (lane A 2026-12-01; lane H's stationarity check as a deck).  Its pre-flight: a Hellmann-Feynman gradient needs a
// STATIONARY density, so a final stage gating neither [F,D] nor Δρ is refused (controller ruling 2026-12-01, priority 1), and a +U
// projector with no derivative yet (orthoAtomic, siteLMultiplets) is refused by name.  It round-trips.
TEST(Deck, AGradientNeedsAStationarityGateAndAPlusUProjectorWithADerivative)
{
    auto msg=[](json d){ try { deck::RunSpec s; deck::FromJson(d,s); deck::Resolve(s); } catch (const std::runtime_error& e) { return std::string(e.what()); } return std::string("NO THROW"); };
    auto base=[](json top){ json d={{"structure","Si_diamond"},{"postSCF",{{{"gradient",{{"cell",true}}}}}}}; d.update(top); return d; };
    deck::RunSpec r; deck::FromJson(base(json::object()), r);
    ASSERT_EQ(r.postSCF.size(),1u); EXPECT_TRUE(r.postSCF[0].cell);
    const json j=deck::ToJson(r); deck::RunSpec back; deck::FromJson(j,back); EXPECT_EQ(deck::ToJson(back),j);
    EXPECT_EQ(msg(base(json::object())),"NO THROW") << "the default final stage gates [F,D] and Δρ";
    EXPECT_EQ(msg(base({{"scf",{{"minFD","off"}}}})),"NO THROW") << "Δρ alone certifies a stationary density";
    EXPECT_EQ(msg(base({{"scf",{{"minDeltaRhoPerElectron","off"}}}})),"NO THROW") << "[F,D] alone does too";
    const std::string energyOnly=msg(base({{"scf",{{"minFD","off"},{"minDeltaRhoPerElectron","off"},{"minDeltaE",1e-8}}}}));
    EXPECT_NE(energyOnly.find("stationary density"),std::string::npos) << energyOnly;
    EXPECT_NE(energyOnly.find("To fix this, please state scf.minFD"),std::string::npos) << energyOnly;
    const json ortho={{"site",0},{"l",1},{"U_eV",2.0},{"orthoAtomic",true}}, siteLMultiplets={{"site",0},{"l",1},{"U_eV",2.0},{"projector","siteLMultiplets"}};
    EXPECT_NE(msg(base({{"solid",{{"hubbard",{ortho}}}}})).find("orthoAtomic"),std::string::npos);
    EXPECT_NE(msg(base({{"solid",{{"hubbard",{siteLMultiplets}}}}})).find("siteLMultiplets"),std::string::npos);
    EXPECT_EQ(msg(base({{"solid",{{"hubbard",{{{"site",0},{"l",1},{"U_eV",2.0}}}}}}})),"NO THROW") << "the pseudo-atomic default has its derivative";
    EXPECT_NE(msg(json{{"structure","Si_diamond"},{"postSCF",{{{"gradient",{{"cel",true}}}}}}}).find("unknown key"),std::string::npos);
}

// THE relax ACTION's pre-flight (lane A 2026-12-02; lane H items 2 and 4): every refusal at --check, before an SCF is spent, each naming
// what to change; the action round-trips.  The run itself is gated by Deck.TheRelaxActionStepsADisplacedAtomTowardItsSiteAndACappedRelaxLeavesItsDeck (short) and
// Deck.TheRelaxActionReturnsADisplacedAtomToItsSiteFromTheConvergedRun_Long.
TEST(Deck, ARelaxIsRefusedAtCheckWhenItCannotRun)
{
    auto msg=[](json d){ try { deck::RunSpec s; deck::FromJson(d,s); deck::Resolve(s); } catch (const std::runtime_error& e) { return std::string(e.what()); } return std::string("NO THROW"); };
    auto base=[](json relax, json top){ json d={{"structure","Si_diamond"},{"solid",{{"meshSymmetric",false}}},{"postSCF",{{{"relax",relax}}}}}; d.update(top); return d; };
    deck::RunSpec r; deck::FromJson(base({{"cell",true},{"eps",3e-5},{"algorithm","lbfgs"},{"maxSteps",7},{"group","none"}}, json::object()), r);
    ASSERT_EQ(r.postSCF.size(),1u);
    EXPECT_EQ(r.postSCF[0].kind, deck::RunSpec::PostAction::Kind::Relax);
    EXPECT_EQ(r.postSCF[0].eps, std::optional<double>(3e-5));
    EXPECT_EQ(r.postSCF[0].maxSteps, 7u);
    EXPECT_EQ(r.postSCF[0].algorithm, deck::RunSpec::PostAction::RelaxAlgorithm::L_BFGS);
    EXPECT_EQ(r.postSCF[0].group, deck::RunSpec::PostAction::RelaxGroup::None);
    const json j=deck::ToJson(r); deck::RunSpec back; deck::FromJson(j,back); EXPECT_EQ(deck::ToJson(back),j) << "it round-trips";
    EXPECT_EQ(msg(base(json::object(), json::object())),"NO THROW") << "a free GPW relax on the plain mesh";
    auto refused=[&](json relax, json top, const char* what)
    {
        const std::string m=msg(base(relax, top));
        EXPECT_NE(m.find(what),std::string::npos) << m;
    };
    refused(json::object(), {{"solid",{{"meshSymmetric",true}}}}, "meshSymmetric false");
    refused({{"positions",false}}, json::object(), "cell-only relax");
    refused({{"pressure_GPa",1.0}}, json::object(), "nonzero target pressure");
    refused({{"maxSteps",0}}, json::object(), "maxSteps");
    refused({{"eps",0.0}}, json::object(), "eps must be > 0");
    refused(json::object(), {{"accuracy",0.0}}, "state relax.eps");
    refused({{"group","none"}}, {{"imposeSymmetry",true}}, "group none");
    refused(json::object(), {{"scf",{{"minFD","off"},{"minDeltaRhoPerElectron","off"},{"minDeltaE",1e-8}}}}, "stationary density");
    const std::string notLast=msg(json{{"structure","Si_diamond"},{"solid",{{"meshSymmetric",false}}},
                                       {"postSCF",{{{"relax",json::object()}},{{"gradient",{{"cell",true}}}}}}});
    EXPECT_NE(notLast.find("LAST postSCF action"),std::string::npos) << notLast;
    EXPECT_NE(msg(base({{"cel",true}}, json::object())).find("unknown key"),std::string::npos);
}

// The action on a converged run: Si diamond COMPRESSED (a = 10.0 bohr against ~10.2), so by symmetry the forces vanish and the cell's one
// free strain is the isotropic one (E = I/√3): g_cell = (Ω/L) tr σ / √3 from the reported σ, L = Ω^{1/3} -- independent arithmetic on
// the record.  A compressed cell pushes out: P > 0 and dE/dq_cell < 0.  The record carries the run's gates (what certified the gradient).
// The force and stress themselves are FD-gated per term in ForceFacade (UTCalculation); this gates the action's composition and record.
// MEASURED 2026-12-01 (lane A, rundeck at a = 9.98 / 10.02, the same deck): (E₊ − E₋)/Δq_cell = −6.940e-3 Ha / 0.04365 bohr = −0.1590
// against the action's g_cell −0.159002 Ha/bohr -- the whole chain (stress sign, strain basis, units) agrees with the energy.  The 68 GPa
// is real: this Γ-only cell's equilibrium a is far from the k-converged ~10.2 bohr.
TEST(Deck, TheGradientActionReportsTheConvergedRunsGradientOverTheDetectedGroup)
{
    namespace fs=std::filesystem;
    const double a=10.0, h=a/2;
    const json d={{"structure",{{"name","Si_compressed"},{"lattice",{{"vectors_bohr",{{0,h,h},{h,0,h},{h,h,0}}}}},
                                {"atoms",{{{"el","Si"},{"frac",{0,0,0}}},{{"el","Si"},{"frac",{0.25,0.25,0.25}}}}}}},
                  {"basis",{{"data","sipp_sr"}}},{"scf",{{"minDeltaRhoPerElectron",1e-8}}},
                  {"postSCF",{{{"gradient",{{"cell",true}}}}}}};
    deck::RunSpec spec; deck::FromJson(d, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_ut_gradient");
    fs::remove_all(dir);
    deck::Provenance pv; pv.codeVersion="ut";
    const auto out=deck::Run(spec, pv, dir);
    ASSERT_TRUE(out.converged) << out.summary;
    ASSERT_EQ(out.postSCF.size(),1u);
    EXPECT_TRUE(out.postSCF[0].ok) << out.postSCF[0].summary;
    std::ifstream in(out.revision); const json rec=json::parse(in);
    fs::remove_all(dir);
    const json g=rec.at("results").at("postSCF").at(0);
    std::cout<<"[gradient] "<<g.dump()<<std::endl;
    ASSERT_TRUE(g.contains("gates")); EXPECT_FALSE(g.at("gates").empty()) << "the run's gates ride with the gradient";
    EXPECT_EQ(g.at("map").at("groupOrder").get<size_t>(), 48u) << "Fd-3m detected on a free run";
    EXPECT_EQ(g.at("map").at("strains").get<size_t>(), 1u) << "cubic: one free strain";
    for (const auto& f : g.at("forces")) for (const auto& x : f) EXPECT_LT(std::fabs(x.get<double>()), 1e-6) << "the diamond site is fixed by symmetry";
    const json& s=g.at("stress");
    const double tr=s[0][0].get<double>()+s[1][1].get<double>()+s[2][2].get<double>();
    const double Omega=a*a*a/4.0, L=std::cbrt(Omega);
    const json gv=g.at("g");
    ASSERT_EQ(gv.size(), g.at("map").at("wyckoffParameters").get<size_t>()+1);
    const double gcell=gv.back().get<double>();
    EXPECT_NEAR(gcell, (Omega/L)*tr/std::sqrt(3.0), 1e-10*std::max(1.0,std::fabs(gcell))) << "g_cell = (Ω/L) tr σ / √3 at q₀ (F = 1)";
    EXPECT_GT(g.at("pressure_GPa").get<double>(), 0.0) << "a compressed cell pushes out";
    EXPECT_LT(gcell, 0.0) << "expanding lowers the energy";
    EXPECT_NEAR(g.at("maxAbsG").get<double>(), std::fabs(gcell), 1e-12) << "the strain is the only nonzero coordinate";
    EXPECT_LT(g.at("offGroup").at("maxStress").get<double>(), 1e-8) << "a cubic stress is isotropic";
}


// The SHORT twin of Deck.TheRelaxActionReturnsADisplacedAtomToItsSiteFromTheConvergedRun_Long (controller ruling 2026-12-02: the full
// return to the site costs ~6 min, so it rides the long tier): the same displaced Si at a looser accuracy, capped at ONE step.  It still
// fails if the action is broken -- point 0 must be the held run (no SCF), the step must lower E and move the atom TOWARD its site on the
// frozen rasters, and a capped relax must report NOT CONVERGED yet leave a written deck that resolves at the lowest point (the resume path).
// relax.eps is stated: accuracy 1e-3's own thresholds already pass at point 0.  MEASURED 2026-12-02 (lane A): 115 s serial (the deck's pilot
// and SCF ~85 s; Γ-only does not converge the displaced cell), E -7.77767 -> -7.77838, max|g| 2.4e-2 -> 6.2e-3.
TEST(Deck, TheRelaxActionStepsADisplacedAtomTowardItsSiteAndACappedRelaxLeavesItsDeck)
{
    namespace fs=std::filesystem;
    const double h=5.13, off=0.255;
    const json d={{"structure",{{"name","Si_off"},{"lattice",{{"vectors_bohr",{{0,h,h},{h,0,h},{h,h,0}}}}},
                                {"atoms",{{{"el","Si"},{"frac",{0,0,0}}},{{"el","Si"},{"frac",{off,off,off}}}}}}},
                  {"kmesh",{2,2,2}},{"basis",{{"data","sipp_sr"}}},{"accuracy",1e-3},{"scf",{{"minDeltaRhoPerElectron",1e-7}}},
                  {"solid",{{"meshSymmetric",false}}},{"postSCF",{{{"relax",{{"cell",false},{"maxSteps",1},{"eps",1e-5}}}}}}};
    deck::RunSpec spec; deck::FromJson(d, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_ut_relax1");
    fs::remove_all(dir);
    deck::Provenance pv; pv.codeVersion="ut";
    const auto out=deck::Run(spec, pv, dir);
    ASSERT_TRUE(out.converged) << out.summary;
    ASSERT_EQ(out.postSCF.size(),1u);
    EXPECT_FALSE(out.postSCF[0].ok) << "one step does not converge the relax: " << out.postSCF[0].summary;
    EXPECT_NE(out.postSCF[0].summary.find("NOT CONVERGED"),std::string::npos) << out.postSCF[0].summary;
    std::ifstream in(out.revision); const json rec=json::parse(in); in.close();
    const json g=rec.at("results").at("postSCF").at(0);
    const json& hist=g.at("history");
    ASSERT_GE(hist.size(), 2u);
    EXPECT_EQ(hist[0].at("rasters"), "held") << "point 0 is the converged run itself";
    EXPECT_EQ(hist[0].at("scfIterations").get<size_t>(), 0u) << "no second SCF of the deck's geometry";
    EXPECT_NEAR(hist[0].at("energy").get<double>(), *out.energy, 1e-12) << "point 0's energy is the run's";
    EXPECT_EQ(hist[1].at("rasters"), "frozen") << "point 1 samples on the run's rasters";
    EXPECT_LT(hist[1].at("energy").get<double>(), hist[0].at("energy").get<double>()) << "the step goes downhill";
    ASSERT_TRUE(g.contains("deck")) << "a capped relax still leaves its deck to resume from";
    std::ifstream din(g.at("deck").get<std::string>()); const json rd=json::parse(din); din.close();
    deck::RunSpec relaxed; deck::FromJson(rd, relaxed);
    EXPECT_NO_THROW(deck::Resolve(relaxed)) << "the written deck runs as it stands";
    const json& at=rd.at("structure").at("atoms");
    ASSERT_EQ(at.size(), 2u);
    for (size_t i=0;i<3;++i)
    {
        const double sep=at[1].at("frac")[i].get<double>()-at[0].at("frac")[i].get<double>();
        EXPECT_LT(std::fabs(sep-0.25), 0.5*(off-0.25)) << "the step closes at least half the displacement";
    }
    // THE RESUME it carries (lane H item 6): its first SCF restarts from the lowest point's saved state, its BFGS from the curvature so far.
    EXPECT_EQ(rd.at("state").at("restartFrom"), fs::path(out.revision).stem().string()+".relaxed") << "the deck names the point's state";
    EXPECT_TRUE(fs::exists(dir/"states"/(fs::path(out.revision).stem().string()+".relaxed.h5"))) << "and the state is there";
    const json& rel=rd.at("postSCF").at(0).at("relax");
    ASSERT_TRUE(rel.contains("hessian")) << "the curvature BFGS learned";
    ASSERT_EQ(rel.at("hessian").size(), 1u) << "one Wyckoff parameter";
    EXPECT_GT(rel.at("hessian")[0][0].get<double>(), 0.0) << "a minimum's curvature";
    EXPECT_NO_THROW({ deck::RunSpec again; deck::FromJson(rd, again); (void)deck::Vet(again, dir); }) << "--check admits the resume";
    fs::remove_all(dir);
}

// A CAPPED RELAX RESUMED FROM ITS WRITTEN DECK (lane H item 6; controller 2026-12-02): the displaced Si of the _Long gate below, stopped after
// ONE step, then its written deck run as it stands.  The resume must be EXACT -- its point 0 is the saved lowest point on the grids it ran on
// (PrepareGeometryRestart adopts the rasters, the ball and the Becke rung), a converged state, so its SCF is a couple of iterations -- and
// it must start BFGS from the carried curvature, and finish where the uncapped relax does (the site, by symmetry) in no more points than
// the uncapped run plus one (MEASURED uncapped: 3 points).
TEST(Deck, ACappedRelaxResumedFromItsWrittenDeckIsExactCarriesItsCurvatureAndFinishes_Long)
{
    namespace fs=std::filesystem;
    const double h=5.13;
    const json d={{"structure",{{"name","Si_off"},{"lattice",{{"vectors_bohr",{{0,h,h},{h,0,h},{h,h,0}}}}},
                                {"atoms",{{{"el","Si"},{"frac",{0,0,0}}},{{"el","Si"},{"frac",{0.255,0.255,0.255}}}}}}},
                  {"kmesh",{2,2,2}},{"basis",{{"data","sipp_sr"}}},{"accuracy",1e-4},{"scf",{{"minDeltaRhoPerElectron",1e-8}}},
                  {"solid",{{"meshSymmetric",false}}},{"postSCF",{{{"relax",{{"cell",false},{"maxSteps",1}}}}}}};
    deck::RunSpec spec; deck::FromJson(d, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_ut_relaxresume");
    fs::remove_all(dir);
    deck::Provenance pv; pv.codeVersion="ut";
    const auto capped=deck::Run(spec, pv, dir);
    ASSERT_TRUE(capped.converged) << capped.summary;
    EXPECT_FALSE(capped.postSCF.at(0).ok) << "capped: " << capped.postSCF[0].summary;
    std::ifstream in(capped.revision); const json rec=json::parse(in); in.close();
    const json g1=rec.at("results").at("postSCF").at(0);
    const size_t cappedPoints=g1.at("history").size();
    std::ifstream din(g1.at("deck").get<std::string>()); const json rd=json::parse(din); din.close();
    deck::RunSpec resumeSpec; deck::FromJson(rd, resumeSpec);
    resumeSpec.postSCF.at(0).maxSteps=50;   // the resume runs to the end (the written deck keeps the capped run's maxSteps)
    const auto resumed=deck::Run(resumeSpec, pv, dir);
    ASSERT_TRUE(resumed.converged) << resumed.summary;
    EXPECT_TRUE(resumed.postSCF.at(0).ok) << resumed.postSCF[0].summary;
    std::ifstream in2(resumed.revision); const json rec2=json::parse(in2); in2.close();
    const json g2=rec2.at("results").at("postSCF").at(0);
    std::cout<<"[relax resume] capped "<<cappedPoints<<" points; resume "<<g2.at("resume").dump()<<", curvature "<<g2.at("curvature")
             <<", "<<g2.at("history").size()<<" points; "<<resumed.postSCF[0].summary<<std::endl;
    ASSERT_TRUE(g2.contains("resume"));
    EXPECT_TRUE(g2.at("resume").at("exact").get<bool>()) << "the deck's structure IS the saved point's: an exact resume, " << g2.at("resume").dump();
    EXPECT_LE(g2.at("resume").at("scfIterations").get<size_t>(), 3u) << "a converged state on its own grids re-converges at once";
    EXPECT_NEAR(g2.at("history")[0].at("energy").get<double>(), g1.at("history").back().at("energy").get<double>(), 1e-6)
        << "point 0 of the resume is the capped run's lowest point (an exact resume, to the SCF's own gate)";
    EXPECT_EQ(g2.at("curvature"), "carried") << "BFGS starts from what it learned";
    EXPECT_LE(cappedPoints+g2.at("history").size()-1, 3u+1u) << "no more points than the uncapped relax plus one (the shared point counted once)";
    std::ifstream fin(g2.at("deck").get<std::string>()); const json fd=json::parse(fin); fin.close();
    const json& at=fd.at("structure").at("atoms");
    for (size_t i=0;i<3;++i)
        EXPECT_NEAR(at[1].at("frac")[i].get<double>()-at[0].at("frac")[i].get<double>(), 0.25, 1e-3) << "back on the diamond site";
    fs::remove_all(dir);
}

// THE relax ACTION's run (lane A 2026-12-02; lane H items 2, 3 and 5).  Si diamond at k222 with the second atom moved along [111] to
// (0.255,0.255,0.255): the detected group keeps its one Wyckoff parameter, and the oracle is SYMMETRY -- the relaxed pair is back 1/4
// apart, where the force vanishes by symmetry.  Point 0 is the deck's converged run itself (no second SCF, "held"), every later point
// samples on its rasters ("frozen"), and the written deck carries the lowest point's structure.  MEASURED 2026-12-02 (lane A): 3 points,
// separation within 1e-4 of 1/4.
TEST(Deck, TheRelaxActionReturnsADisplacedAtomToItsSiteFromTheConvergedRun_Long)
{
    namespace fs=std::filesystem;
    const double h=5.13;
    const json d={{"structure",{{"name","Si_off"},{"lattice",{{"vectors_bohr",{{0,h,h},{h,0,h},{h,h,0}}}}},
                                {"atoms",{{{"el","Si"},{"frac",{0,0,0}}},{{"el","Si"},{"frac",{0.255,0.255,0.255}}}}}}},
                  {"kmesh",{2,2,2}},{"basis",{{"data","sipp_sr"}}},{"accuracy",1e-4},{"scf",{{"minDeltaRhoPerElectron",1e-8}}},
                  {"solid",{{"meshSymmetric",false}}},{"postSCF",{{{"relax",{{"cell",false}}}}}}};
    deck::RunSpec spec; deck::FromJson(d, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_ut_relax");
    fs::remove_all(dir);
    deck::Provenance pv; pv.codeVersion="ut";
    const auto out=deck::Run(spec, pv, dir);
    ASSERT_TRUE(out.converged) << out.summary;
    ASSERT_EQ(out.postSCF.size(),1u);
    EXPECT_TRUE(out.postSCF[0].ok) << out.postSCF[0].summary;
    std::ifstream in(out.revision); const json rec=json::parse(in); in.close();
    const json g=rec.at("results").at("postSCF").at(0);
    EXPECT_EQ(g.at("map").at("wyckoffParameters").get<size_t>(), 1u) << "the [111] displacement keeps one free parameter";
    const json& hist=g.at("history");
    ASSERT_GE(hist.size(), 2u);
    EXPECT_EQ(hist[0].at("rasters"), "held") << "point 0 is the converged run itself";
    EXPECT_EQ(hist[0].at("scfIterations").get<size_t>(), 0u) << "no second SCF of the deck's geometry";
    EXPECT_NEAR(hist[0].at("energy").get<double>(), *out.energy, 1e-12) << "point 0's energy is the run's";
    for (size_t k=1;k<hist.size();++k) EXPECT_EQ(hist[k].at("rasters"), "frozen") << "point "<<k<<" samples on the run's rasters";
    // The written deck: re-readable, its structure the relaxed one (the pair 1/4 apart along [111]).
    ASSERT_TRUE(g.contains("deck"));
    std::ifstream din(g.at("deck").get<std::string>()); const json rd=json::parse(din); din.close();
    deck::RunSpec relaxed; deck::FromJson(rd, relaxed);
    EXPECT_NO_THROW(deck::Resolve(relaxed)) << "the written deck runs as it stands";
    const json& at=rd.at("structure").at("atoms");
    ASSERT_EQ(at.size(), 2u);
    for (size_t i=0;i<3;++i)
        EXPECT_NEAR(at[1].at("frac")[i].get<double>()-at[0].at("frac")[i].get<double>(), 0.25, 1e-3) << "back on the diamond site";
    EXPECT_EQ(rd.at("structure").at("name"), "Si_off_relaxed");
    fs::remove_all(dir);
}

// A CELL relax (lane H item 2) and its written deck re-run (item 3): Si diamond at k222 compressed to a = 10.0 bohr relaxes its one free
// strain; the default strain allowance applies (policy RelaxCellStrainAllowance, 5 %).  The oracle is INDEPENDENT of the optimizer: the
// written deck, re-run on its OWN sizing with a gradient action, finds the cell stress-free (|P| under the force threshold's equivalent)
// and the same energy to the grids' accuracy.  MEASURED 2026-12-02 (lane A): 5 points, a 10.0 -> 10.47 bohr; relax E -7.7803059, re-run
// -7.7803087 (eps 1e-7 reference -7.7803036), re-run P 0.004 GPa.  THE GATE THAT CAUGHT pin 31: adopting the deck's ENERGY run (rasters
// sized on |dE|/atom) put the relaxed E 2.6e-4 Ha off; the deck's run is now a geometry client (PrepareGeometryPoint) when it relaxes.
TEST(Deck, ACellRelaxsWrittenDeckReRunsStressFree_Long)
{
    namespace fs=std::filesystem;
    const double h=5.0;
    const json d={{"structure",{{"name","Si_cmp"},{"lattice",{{"vectors_bohr",{{0,h,h},{h,0,h},{h,h,0}}}}},
                                {"atoms",{{{"el","Si"},{"frac",{0,0,0}}},{{"el","Si"},{"frac",{0.25,0.25,0.25}}}}}}},
                  {"kmesh",{2,2,2}},{"basis",{{"data","sipp_sr"}}},{"scf",{{"minDeltaRhoPerElectron",1e-8}}},
                  {"solid",{{"meshSymmetric",false}}},{"postSCF",{{{"relax",{{"cell",true}}}}}}};
    deck::RunSpec spec; deck::FromJson(d, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_ut_relaxcell");
    fs::remove_all(dir);
    deck::Provenance pv; pv.codeVersion="ut";
    const auto out=deck::Run(spec, pv, dir);
    ASSERT_TRUE(out.converged) << out.summary;
    ASSERT_TRUE(out.postSCF.at(0).ok) << out.postSCF[0].summary;
    std::ifstream in(out.revision); const json rec=json::parse(in); in.close();
    const json g=rec.at("results").at("postSCF").at(0);
    EXPECT_EQ(g.at("map").at("strains").get<size_t>(), 1u) << "cubic: one free strain";
    EXPECT_DOUBLE_EQ(g.at("map").at("strainAllowance").get<double>(), 0.05) << "the policy's default, the deck stating none";
    const double Erelax=g.at("energy").get<double>();
    // The re-run: the written deck, its relax replaced by a gradient action.
    std::ifstream din(g.at("deck").get<std::string>()); json rd=json::parse(din); din.close();
    rd["postSCF"]=json::array({{{"gradient",{{"cell",true}}}}});
    deck::RunSpec again; deck::FromJson(rd, again);
    const auto o2=deck::Run(again, pv, dir);
    ASSERT_TRUE(o2.converged) << o2.summary;
    std::ifstream in2(o2.revision); const json rec2=json::parse(in2); in2.close();
    fs::remove_all(dir);
    const json g2=rec2.at("results").at("postSCF").at(0);
    std::cout<<"[relax cell] E relax "<<std::setprecision(12)<<Erelax<<", re-run "<<*o2.energy<<"; re-run max|g| "<<g2.at("maxAbsG")
             <<", P "<<g2.at("pressure_GPa")<<" GPa"<<std::endl;
    const double threshold=g.at("thresholds").at("maxGradient").get<double>();
    EXPECT_LT(g2.at("maxAbsG").get<double>(), 3.0*threshold) << "the relaxed cell is stress-free on its own sizing too";
    EXPECT_NEAR(*o2.energy, Erelax, 2e-5) << "the same point, up to the two sizings' grid error (the run's target, eps 1e-5 x 2 atoms)";
}

// ---- a MOLECULE or an ATOM deck RUNS (OOD "Deck: Run / Vet / View for a molecule or an atom", 2026-12-04) ----
import qchem.MoleculeCalculation;
import qchem.AtomCalculation;
TEST(Deck, AMoleculeDeckRunsWritesItsRecordAndEqualsTheSameRunBuiltByHand)
{
    const json payload={{"structure","H2O"},{"model","LDA"},{"pp","gth-lda-valence"},{"basis",{{"data","dzvp"}}}};
    deck::RunSpec spec; deck::FromJson(payload,spec);
    ASSERT_EQ(deck::KindOf(spec), deck::RunKind::Molecule);
    qchem::testsupport::ScratchDir scratch("molrun");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    deck::Provenance pv; pv.commandLine="test"; pv.codeVersion="t";
    const deck::RunOutcome out=deck::Run(spec,pv,dir);
    ASSERT_TRUE(out.converged) << out.summary;
    ASSERT_TRUE(out.energy.has_value());
    EXPECT_EQ(out.revision.filename(),"H2O.r001.json");
    const json rec=json::parse(std::ifstream(out.revision));
    EXPECT_TRUE(rec.at("results").at("converged").get<bool>()) << "a molecule's record files its verdict";
    EXPECT_DOUBLE_EQ(rec.at("results").at("energy").get<double>(), *out.energy);
    EXPECT_EQ(rec.at("provenance").at("basisFile"),"dzvp.bsd") << "the record names the molecule's basis FILE";
    // THE RUN SUMMARY (q2probe's line, now every kind's): the walls, the iterations, the peak RSS, a molecule's mesh / pilot / E_ee
    const json& run=rec.at("results").at("run");
    EXPECT_EQ(run, out.run);
    for (const char* k : {"setupSeconds","scfSeconds","peakRSS_MB"}) EXPECT_GT(run.at(k).get<double>(), 0.0) << k;
    EXPECT_GT(run.at("iterations").get<long>(), 0);
    EXPECT_GT(run.at("mesh").at("nRadial").get<int>(), 0);
    EXPECT_TRUE(run.contains("pilotRounds"));
    EXPECT_TRUE(run.at("Eee").is_number());
    EXPECT_EQ(rec.at("provenance").at("basisChecksum").get<std::string>().size(),16u);
    deck::RunSpec again; deck::FromJson(deck::LoadDeck(out.revision,"t"),again);
    EXPECT_EQ(deck::ToJson(again), deck::ToJson(spec)) << "the record reloads to the deck that ran";
    // THE RUN REPORT IN THE RECORD (lane B 2026-12-09): the run's own report, copied as the run ends, so a reader of the saved file checks
    // the mesh choice at the live report's paths: the built mesh, the pilot's verdict, the timing ledger, the policy rows.
    {
        const report::json full=report::json::parse(std::ifstream(out.revision));
        ASSERT_TRUE(full.at("results").contains("report")) << "the record carries the run report";
        const report::json& rep=full.at("results").at("report");
        const report::json& mesh=rep.at("hamiltonian").at("nonlinearMesh");
        EXPECT_GT(mesh.at("points").get<long>(), 0);
        EXPECT_NE(mesh.at("partition").get<std::string>().find("Becke"), std::string::npos) << mesh.dump();
        EXPECT_TRUE(rep.at("gridPilot").at("settled").is_boolean());
        EXPECT_TRUE(rep.at("gridPilot").contains("mesh"));
        EXPECT_GT(rep.at("timing").at("setup: molecular XC mesh build (invariant points + the image check)").at("calls").get<long>(), 0);
        EXPECT_FALSE(policy::Rows(rep, "MolecularQuadratureMeshClimbs").empty()) << "the policy rows ride along";
        // a COPY, not a rebuild: the same ledger the filed run holds
        std::string key;
        for (auto it=report::GlobalReport().begin(); it!=report::GlobalReport().end(); ++it)
            if (it.key().rfind(out.revision.stem().string()+"@",0)==0) key=it.key();
        ASSERT_FALSE(key.empty()) << "the run was filed under its revision stem";
        EXPECT_EQ(rep.at("timing"), report::GlobalReport().at(key).at("timing"));
        // THE NESTED RUNS beside it (lane B 2026-12-10): the pilot's reference runs filed their own reports; the record carries them under
        // their GlobalReport keys, each naming the run it began in, so what a reference built (its mesh) is in the saved file too.
        const report::json& subs=full.at("results").at("subRuns");
        ASSERT_TRUE(subs.is_object());
        size_t pilotReferences=0;
        for (auto it=subs.begin(); it!=subs.end(); ++it)
        {
            ASSERT_TRUE(report::GlobalReport().contains(it.key())) << "a copy of a filed run, under its key: " << it.key();
            EXPECT_EQ(it.value(), report::GlobalReport().at(it.key())) << "a COPY, not a rebuild: " << it.key();
            ASSERT_TRUE(it.value().at("filed").contains("parent")) << it.key();
            const std::string parent=it.value().at("filed").at("parent").get<std::string>();
            EXPECT_TRUE(parent==key || subs.contains(parent)) << it.key() << " began in " << parent << ", neither this run nor a run beside it";
            if (it.value().contains("reference") && it.value().at("reference").at("by")=="gridPilot")
            {
                ++pilotReferences;
                EXPECT_GT(it.value().at("hamiltonian").at("nonlinearMesh").at("points").get<long>(), 0) << it.key();
            }
        }
        EXPECT_GT(pilotReferences, 0u) << "the grid pilot's reference runs are in the record: " << subs.dump().substr(0, 400);
    }

    // the SAME run through the facade: the deck path adds nothing
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"), spec.opts, spec.accel)).TakeValue();
    (void)calc->Converge();
    auto R=calc->Result(); ASSERT_TRUE(R);
    EXPECT_NEAR(R->Energy(), *out.energy, kSameRunRoundoff*std::abs(*out.energy)) << "the deck path adds nothing (to threaded roundoff)";
    EXPECT_EQ(run.at("iterations").get<size_t>(), calc->IterationCount());
    EXPECT_NEAR(run.at("Eee").get<double>(), calc->EnergyTerms()["Eee"], kSameRunRoundoff*std::abs(calc->EnergyTerms()["Eee"]));
    fs::remove_all(dir);
}

TEST(Deck, AMoleculesCoulombAuditIsAPostSCFActionAndEqualsTheFacadesAudit)
{
    const json payload={{"structure","H2O"},{"model","LDA"},{"pp","gth-lda-valence"},{"basis",{{"data","dzvp"}}},
                        {"postSCF",{{{"coulombAudit",json::object()}}}}};
    deck::RunSpec spec; deck::FromJson(payload,spec);
    ASSERT_EQ(spec.postSCF.size(),1u);
    EXPECT_EQ(spec.postSCF[0].coulombReference.route, Hamiltonian::HartreeRoute::Exact) << "the default reference: the four-centre J";
    EXPECT_EQ(deck::ToJson(spec).at("postSCF"), json::array({{{"coulombAudit",{{"route","Exact"},{"fit","Auto"},{"auxBasis",""},{"lMax",0},{"nRadial",0}}}}}))
        << "the record states it whole";
    deck::RunSpec again; deck::FromJson(deck::ToJson(spec),again);
    EXPECT_EQ(deck::ToJson(again), deck::ToJson(spec));
    // a fitted reference states its own l cut and radial count (the step-4 lMax scan: one converged D, one mesh, every cut)
    deck::RunSpec cut; deck::FromJson(json{{"structure","H2O"},{"postSCF",{{{"coulombAudit",{{"route","Fit"},{"fit","Multipole"},{"lMax",8},{"nRadial",100}}}}}}}, cut);
    EXPECT_EQ(cut.postSCF[0].coulombReference.lMax, 8);
    EXPECT_EQ(cut.postSCF[0].coulombReference.nRadial, 100);
    deck::RunSpec cutBack; deck::FromJson(deck::ToJson(cut),cutBack); EXPECT_EQ(deck::ToJson(cutBack), deck::ToJson(cut));

    qchem::testsupport::ScratchDir scratch("molaudit");   // the files this test writes, removed after it (kept on failure)

    const fs::path dir=scratch.Path();
    deck::Provenance pv; pv.codeVersion="t";
    const auto out=deck::Run(spec,pv,dir);
    ASSERT_TRUE(out.converged) << out.summary;
    ASSERT_EQ(out.postSCF.size(),1u); EXPECT_TRUE(out.postSCF[0].ok) << out.postSCF[0].summary;
    const json a=json::parse(std::ifstream(out.revision)).at("results").at("postSCF").at(0);
    EXPECT_EQ(a.at("action"),"coulombAudit");
    for (const char* k : {"EH_run","EH_ref","dE_H","maxAbsDJ","wallSeconds"}) EXPECT_TRUE(a.at(k).is_number()) << k;

    // the same audit through the facade, at the same converged D
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"), spec.opts, spec.accel)).TakeValue();
    (void)calc->Converge();
    const auto A=calc->CoulombAudit({.route=Hamiltonian::HartreeRoute::Exact});
    EXPECT_DOUBLE_EQ(a.at("dE_H").get<double>(), A.ΔE_H);
    EXPECT_DOUBLE_EQ(a.at("maxAbsDJ").get<double>(), A.maxAbsΔJ);
    fs::remove_all(dir);

    // refused where it does not run: an atom ("not yet"), a cell (its J is the G-space Poisson solve), an Auto reference (no policy in an audit)
    auto refuses=[](const json& j, const std::string& phrase, bool resolve)
    {
        try { deck::RunSpec r; deck::FromJson(j,r); if (resolve) (void)deck::Resolve(r); ADD_FAILURE() << j.dump() << " was accepted"; }
        catch (const std::runtime_error& e) { EXPECT_NE(std::string(e.what()).find(phrase),std::string::npos) << e.what(); }
    };
    refuses({{"structure","B"},{"postSCF",{{{"coulombAudit",json::object()}}}}}, "postSCF coulombAudit: not yet", false);
    refuses({{"structure","Si_diamond"},{"basis",{{"data","SIPP_SR"}}},{"postSCF",{{{"coulombAudit",json::object()}}}}}, "a molecule's audit", true);
    refuses({{"structure","H2O"},{"postSCF",{{{"coulombAudit",{{"route","Auto"}}}}}}}, "an audit's reference is STATED", false);
}

TEST(Deck, AMoleculeScheduleSavesAndAStemRestartIsAnExactResumeWithItsViewDrawn)
{
    qchem::testsupport::ScratchDir scratch("molrestart");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    deck::Provenance pv; pv.codeVersion="t";
    const json base={{"structure","H2O"},{"model","LDA"},{"pp","gth-lda-valence"},{"basis",{{"data","dzvp"}}}};
    json d1=base; d1["state"]={{"save","auto"}};
    d1["schedule"]={{{"accelerator","DIIS"}},{{"accelerator","GDM"}}};   // each stage on ITS accelerator (OOD per-stage accelerator)
    deck::RunSpec s1; deck::FromJson(d1,s1);
    const auto r1=deck::Run(s1,pv,dir);
    ASSERT_TRUE(r1.converged) << r1.summary;
    const fs::path state=dir/"states"/"H2O.r001.h5";
    ASSERT_TRUE(fs::exists(state)) << "save:auto writes states/<stem>.h5 for a molecule too";

    json d2=base; d2["state"]={{"restartFrom","H2O.r001"}};
    deck::RunSpec s2; deck::FromJson(d2,s2);
    const auto r2=deck::Run(s2,pv,dir);
    ASSERT_TRUE(r2.converged) << r2.summary;
    EXPECT_NEAR(*r2.energy,*r1.energy,1e-8) << "a stem restart of the converged state stays at the answer";
    EXPECT_EQ(json::parse(std::ifstream(r2.revision)).at("provenance").at("restartedFrom"),"H2O.r001.json");

    auto v=deck::View(s1, state.string());
    ASSERT_TRUE(v) << v.Error().details;
    EXPECT_TRUE((*v)->Judgement().exact) << "the deck's own spec views its own state as an exact match";
    fs::remove_all(dir);
}

TEST(Deck, AnAtomDeckRunsAndEqualsTheSameRunBuiltByHand)
{
    const json payload={{"structure","B"},{"model","LDA"},{"atom",{{"type","Gaussian"}}}};
    deck::RunSpec spec; deck::FromJson(payload,spec);
    ASSERT_EQ(deck::KindOf(spec), deck::RunKind::Atom);
    qchem::testsupport::ScratchDir scratch("atomrun");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    deck::Provenance pv; pv.codeVersion="t";
    const deck::RunOutcome out=deck::Run(spec,pv,dir);
    ASSERT_TRUE(out.converged) << out.summary;
    const json rec=json::parse(std::ifstream(out.revision));
    EXPECT_FALSE(rec.at("provenance").contains("basisChecksum") && !rec.at("provenance").at("basisChecksum").get<std::string>().empty())
        << "a radial atom reads no basis file";
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(StructureData::GetMolecule("B"), spec.opts, spec.accel)).TakeValue();
    (void)calc->Converge();
    auto R=calc->Result(); ASSERT_TRUE(R);
    EXPECT_NEAR(R->Energy(), *out.energy, kSameRunRoundoff*std::abs(*out.energy)) << "the deck path adds nothing (to threaded roundoff)";
    fs::remove_all(dir);
}

TEST(Deck, AMoleculeOrAnAtomStatingACellsKeyIsRefusedBeforeAnythingIsClaimed)
{
    // A RunSpec built in code (the reader refuses these in a file): refused by Run before a revision is claimed, by Vet and by View.
    deck::RunSpec m; deck::FromJson(json{{"structure","H2O"},{"model","LDA"},{"pp","gth-lda-valence"},{"basis",{{"data","dzvp"}}}}, m);
    deck::RunSpec post=m; post.postSCF.push_back({});
    deck::RunSpec k=m; k.kmesh=ivec3_t(2,2,2);
    qchem::testsupport::ScratchDir scratch("molrefused");   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path();
    deck::Provenance pv; pv.codeVersion="t";
    auto refuses=[](auto f, const std::string& phrase)
    {
        try { f(); ADD_FAILURE() << "accepted; expected '" << phrase << "'"; }
        catch (const std::runtime_error& e) { EXPECT_NE(std::string(e.what()).find(phrase),std::string::npos) << e.what(); }
    };
    refuses([&]{ (void)deck::Run(post,pv,dir); }, "postSCF estimateHubbardU: a cell's today");
    deck::RunSpec relax=m; relax.postSCF.push_back({.kind=deck::RunSpec::PostAction::Kind::Gradient});
    refuses([&]{ (void)deck::Run(relax,pv,dir); }, "postSCF gradient: not yet: a molecule's forces");
    try { deck::RunSpec r; deck::FromJson(json{{"structure","B"},{"postSCF",{{{"gradient",json::object()}},{{"eggBox",json::object()}}}}}, r);
          ADD_FAILURE() << "an atom deck FILE with postSCF actions was accepted"; }
    catch (const std::runtime_error& e)
    {   // the file reader names EACH action, with why
        const std::string w=e.what();
        EXPECT_NE(w.find("postSCF gradient: a lone atom has no geometry"),std::string::npos) << w;
        EXPECT_NE(w.find("postSCF eggBox: a cell's"),std::string::npos) << w;
    }
    refuses([&]{ (void)deck::Run(k,pv,dir); }, "no Brillouin zone");
    refuses([&]{ (void)deck::Vet(post,dir); }, "postSCF action");
    refuses([&]{ (void)deck::View(k,"none.h5"); }, "no Brillouin zone");
    refuses([&]{ (void)deck::MakeBasisContractions(m); }, "it is a CELL's");
    EXPECT_FALSE(fs::exists(dir/"H2O.r001.json")) << "a refused deck claims no revision";
    fs::remove_all(dir);
}

// THE EXPERT λmin TRACE COLUMN (MinimumCheckPlan M3b; user ruling 2026-12-20 (2): "This opt-in would one of the expert type flags."): a deck
// key, OFF unless stated, written to the record only when on, and the record reloads it.
TEST(Deck, TheLambdaMinColumnIsAnExpertKeyOffByDefaultThatRoundTrips)
{
    auto read=[](const json& j){ deck::RunSpec r; deck::FromJson(j,r); return r; };
    EXPECT_FALSE(read({{"structure","H2O"}}).opts.lambdaMinColumn);
    EXPECT_FALSE(deck::ToJson(read({{"structure","H2O"}})).contains("lambdaMinColumn")) << "an unstated expert key stays out of the record";
    const deck::RunSpec on=read({{"structure","H2O"},{"lambdaMinColumn",true}});
    EXPECT_TRUE(on.opts.lambdaMinColumn);
    EXPECT_TRUE(read(deck::ToJson(on)).opts.lambdaMinColumn) << "the record reloads it";
    // its neighbour, a stated minimumCheck, reloads from a molecule's record too (the record left it out until M3b: a stated false came back ON)
    const deck::RunSpec off=read({{"structure","H2O"},{"minimumCheck",false}});
    ASSERT_TRUE(off.opts.minimumCheck.has_value());
    const deck::RunSpec back=read(deck::ToJson(off));
    ASSERT_TRUE(back.opts.minimumCheck.has_value()) << "a stated minimumCheck must survive the record";
    EXPECT_FALSE(*back.opts.minimumCheck);
}
