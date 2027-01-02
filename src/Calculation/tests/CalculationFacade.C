// File: Calculation/tests/CalculationFacade.C  What the molecular facade hands a front end (lane G, 2026-10-30): the
// constructor's own SCF observed from its first iteration, every MO as a level, and the spin density -- a zero field when
// the run is unpolarized, never an absence.
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <type_traits>
#include <vector>
#include <set>
#include <map>
#include <memory>
#include <string>
#include <stdexcept>
#include <filesystem>
#include <fstream>
#include <iomanip>
import qchem.MoleculeCalculation;
import qchem.AtomCalculation;   // AtomCalculation::Prepare (the atom's Build -> Run)
import qchem.Structure;         // Atom (the atom's report ID)
import qchem.StructureData;
import qchem.SCFParams;
import qchem.SCFIterator;
import qchem.SCFState;   // ReadState (a saved state's fingerprint)
import qchem.Types;
import qchem.SCFCap;   // BoundedSCF: the failure arm runs a deliberately bounded SCF
import qchem.BasisSet.Gaussian.Point.BasisFiles;   // BasisFile / BasisFileChecksum (a stated basis file)
import qchem.Reporting;   // the run report the molecular mesh files itself into
import qchem.Policy;      // policy::Rows: a run's policy rows, wherever they fired
import qchem.Mesh;        // qcMesh::AngularKind (the atom's radial-only XC set)
import qchem.SolidCalculation;   // the GPW twin of the no-PP-quadrature gate
import qchem.Materials;
import qchem.BasisUsageHistory;   // policy::BasisUsageHistory: the basis-usage history's cap
import qchem.Lattice_3D;
import qchem.UnitCell;
import qchem.BasisSet.Gaussian.Point.Factory;   // BasisSetData::SIPP_SR
import qchem.Parallel;            // ScopedWorkerThreads (the blocked step's thread-count gate)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
using StructureData::GetMolecule;

TEST(CalculationFacade, ThePreparedObserverSeesTheSCFFromTheFirstIteration)
{
    std::vector<SCFIterator::IterationRow> steps;
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}}), [&steps](const SCFIterator::IterationRow& p){ steps.push_back(p); }).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->IsConverged());
    ASSERT_FALSE(steps.empty()) << "the observer handed to Prepare must see the first Converge";
    EXPECT_EQ(steps.front().iteration, 1u) << "iteration 1: the SCF from its start";
    EXPECT_EQ(steps.size(), calc->IterationCount()) << "every iteration, none skipped";
    EXPECT_NEAR(steps.back().ValueOf("Etotal").value(), calc->Energy(), 1e-10);
}

//! A molecular DFT run's report holds its XC mesh BEFORE the SCF iterates, at hamiltonian.nonlinearMesh -- the path a solid files:
//! the facade builds the Hamiltonian in its "hamiltonian" context, the nonlinear mesh opens "nonlinearMesh", the mesh builder writes
//! one level in (OpenWork §3 "A molecule's mesh never reports itself", user rulings 2026-11-02, 2026-11-04).
TEST(CalculationFacade, AMoleculesQuadratureMeshIsInTheRunReportByIterationOne)
{
    bool seen=false, checked=false;
    qchem::report::Run run("H2O");   // the test is the driver: it opens the run the facade writes into (user ruling D, 2026-11-02)
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .molecule={.basis="dzvp"}}), [&](const SCFIterator::IterationRow& p)
                     {
                         if (p.iteration!=1) return;
                         checked=true;
                         const auto& doc=qchem::report::CurrentRunReport();
                         if (!doc.contains("hamiltonian") || !doc["hamiltonian"].contains("nonlinearMesh")) return;
                         const auto& xc=doc["hamiltonian"]["nonlinearMesh"];
                         seen = xc.contains("points") && xc["points"].get<long>()>0 && xc["natom"].get<long>()==3;
                     }).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->IsConverged());
    ASSERT_TRUE(checked) << "the observer saw no iteration 1";
    EXPECT_TRUE(seen) << "at iteration 1 the run report must already hold hamiltonian.nonlinearMesh (the molecule's XC mesh)";
}

//! A PSEUDOPOTENTIAL run's PP quadrature is built in the Hamiltonian's own build phase, so it files at hamiltonian.ppQuadrature -- not
//! under basis.*, where the terms' lazy first-matrix build inside the SCF iterator's construction used to put it (CLAUDE.md "the
//! run report": fix the run sequence, never the path; OpenWork, the mesh-report remainder, 2026-11-02).
// A Gaussian basis assembles the PP terms in closed form, so a molecular PP run builds no PP mesh at all.
TEST(CalculationFacade, APseudopotentialOnAGaussianBasisBuildsNoPPQuadrature)
{
    bool built=true, stray=true;
    qchem::report::Run run("H2O");   // the driver's run (user ruling D, 2026-11-02)
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="dzvp"}}), [&](const SCFIterator::IterationRow& p)
                     {
                         if (p.iteration!=1) return;
                         const auto& doc=qchem::report::CurrentRunReport();
                         built = !doc.contains("hamiltonian") || doc["hamiltonian"].contains("ppQuadrature");
                         stray = doc.contains("basis") && (doc["basis"].contains("ppLocal") || doc["basis"].contains("ppNonLocal")
                                                           || doc["basis"].contains("ppQuadrature"));
                     }).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->IsConverged());
    EXPECT_FALSE(built) << "a PP quadrature was built for a basis that assembles the PP terms in closed form";
    EXPECT_FALSE(stray) << "a PP mesh filed under basis";
}

namespace
{
//! Is \a key a member of any object at any depth of \a j?  (A report scope nests where the run sequence calls in, so a gate that a scope
//! is ABSENT searches the whole report rather than one path, which would rot with the sequence.)
template <class J> bool HasKeyAnywhere(const J& j, const std::string& key)
{
    if (j.is_object())
    {
        if (j.contains(key)) return true;
        for (auto it=j.begin(); it!=j.end(); ++it) if (HasKeyAnywhere(it.value(), key)) return true;
    }
    else if (j.is_array())
        for (const auto& e : j) if (HasKeyAnywhere(e, key)) return true;
    return false;
}
}

//! The GPW twin (V-MESH-FACTORY step 1, controller 2026-11-21): a GTH projector set has a closed-Gaussian face, so the GPW basis assembles
//! the nonlocal PP analytically (GPW_Evaluator's SpeciesProjectorSet_Gaussian branch) and builds NO `ppNonLocal` mesh.  The mesh is the
//! fallback for a projector model without that face; this gate keeps the analytic path from silently falling back when the PP mesh's
//! construction moves (its fallback arm is gated by GPW.AnalyticSeparablePPMatchesMesh).
TEST(CalculationFacade, AGTHPseudopotentialOnGPWBuildsNoPPNonLocalMesh)
{
    bool reached=false, built=true;
    qchem::report::Run run("Si gpw gth");
    RunOptions o; o.Nelec=8; o.solid.densityEcut=20.0; o.label="gpw gth no pp mesh"; o.accuracy.eps=0.0;   // stated raster: no pilot
    auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(Lattice_3D(UnitCell(*Materials::Get("Si_diamond").cell), ivec3_t(1,1,1)),
                                                            {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o),
                                        [&](const SCFIterator::IterationRow& p)
                                        {
                                            if (p.iteration!=1) return;
                                            const auto& doc=qchem::report::CurrentRunReport();
                                            reached=doc.contains("hamiltonian");
                                            built  =HasKeyAnywhere(doc, "ppNonLocal");
                                        }).TakeValue();
    ASSERT_TRUE(calc->Converge());
    ASSERT_TRUE(reached) << "the report never got to the Hamiltonian, so the absence below would prove nothing";
    EXPECT_FALSE(built) << "a GTH run built the ppNonLocal mesh: the analytic KB path fell back to the mesh quadrature";
}

TEST(CalculationFacade, LevelsListEveryMOAscendingAndTheOccupiedOnesAreTheOrbitals)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->IsConverged());
    const auto& levels=calc->GetLevels();
    ASSERT_GT(levels.size(), calc->NumOccupied()) << "the virtuals are listed too";
    double ne=0; size_t nocc=0;
    for (size_t i=0;i<levels.size();i++)
    {
        ASSERT_NE(levels[i].phi, nullptr);
        if (i>0) EXPECT_LE(levels[i-1].e, levels[i].e) << "ascending";
        ne+=levels[i].occupation;
        if (levels[i].occupation>0.5) nocc++;
        EXPECT_EQ(levels[i].spin, Spin::None) << "an unpolarized run";
    }
    EXPECT_NEAR(ne, 10.0, 1e-12);
    ASSERT_EQ(nocc, calc->NumOccupied());
    EXPECT_EQ(levels[nocc-1].phi, &calc->HOMO()) << "the highest occupied level IS the facade's HOMO";
    EXPECT_GT(levels[nocc].e, levels[nocc-1].e) << "a gap to the LUMO";
}

// The batch op(rvec3vec_t) of the spin density (the GUI samples a box in one call) is its pointwise value at every point, bit for bit.
TEST(CalculationFacade, APolarizedSpinDensityInOneBatchIsItsPointwiseValues)
{
    auto triplet=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("O2"), {.multiplicity=3, .model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)triplet->Converge();
    ASSERT_TRUE(triplet->IsConverged());
    const auto& m=triplet->Result()->SpinDensity();
    const size_t n=12;
    rvec3vec_t rs(n*n*n);
    size_t q=0;
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<n;j++)
            for (size_t k=0;k<n;k++) rs[q++]=rvec3_t(-2.0+4.0*i/(n-1), -2.0+4.0*j/(n-1), -1.0+4.3*k/(n-1));
    const rvec_t batch=m(rs);
    ASSERT_EQ(batch.size(), rs.size());
    double peak=0;
    for (size_t p=0;p<rs.size();p++)
    {
        EXPECT_EQ(batch[p], m(rs[p])) << "point " << p;
        peak=qchem::NanMax(peak, std::abs(batch[p]));
    }
    EXPECT_GT(peak, 1e-3) << "the box holds the moment (around the atoms), so the check is not on zeros";
}

TEST(CalculationFacade, AnUnpolarizedSpinDensityIsTheZeroFieldAndAPolarizedOneIsNot)
{
    auto closed=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)closed->Converge();
    ASSERT_TRUE(closed->IsConverged());
    EXPECT_EQ(closed->Result()->SpinDensity()(rvec3_t(0.0, 0.0, 0.3)), 0.0);

    auto triplet=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("O2"), {.multiplicity=3, .model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)triplet->Converge();
    ASSERT_TRUE(triplet->IsConverged());
    // The two unpaired π* electrons put the moment off the bond axis, around the atoms.
    EXPECT_GT(triplet->Result()->SpinDensity()(rvec3_t(0.8, 0.0, 1.141)), 1e-3);
    size_t up=0, down=0; double nUp=0, nDown=0;
    for (const auto& L : triplet->GetLevels())
    {
        if (L.spin==Spin::Up)   { up++;   nUp+=L.occupation; }
        if (L.spin==Spin::Down) { down++; nDown+=L.occupation; }
    }
    EXPECT_EQ(up, down) << "both channels listed";
    EXPECT_NEAR(nUp-nDown, 2.0, 1e-12) << "2S = multiplicity - 1";
}

// THE OUTCOME DOOR (2026-10-31): Converge and Result hand back the answers only on a PROOF of convergence, and a failure
// carries the SCFFailure both facades share -- never a plausible energy as "the answer".
TEST(CalculationFacade, ConvergeIsAnOutcomeTheAnswersLiveOnTheProof)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << R.Error().details;
    EXPECT_EQ(R->Energy(), calc->Energy());
    EXPECT_EQ(R->IterationCount(), calc->IterationCount());
    EXPECT_EQ(&R->Density(), &calc->LastAttemptDensity()) << "a converged run's last attempt IS its answer";

    auto again=calc->Converge([](SCFParams& p){ p.NMaxIter=60; });
    ASSERT_TRUE(again);
    EXPECT_NEAR(again->Energy(), R->Energy(), 1e-8) << "a re-converge from the converged state stays there";

    qchem::BoundedSCF bounded("the failure arm is the subject: one iteration cannot converge water");
    auto cut=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .scf={.NMaxIter=1},.molecule={.basis="dzvp"}})).TakeValue();
    EXPECT_THROW((void)cut->LastAttemptDensity(),     std::logic_error) << "no attempt has run: nothing to draw";
    EXPECT_THROW((void)cut->LastAttemptSpinDensity(), std::logic_error) << "no attempt has run: nothing to draw";
    (void)cut->Converge();
    auto F=cut->Result();
    ASSERT_FALSE(F);
    // A failed run has no answers, but it still has a PICTURE (user 2026-12-10: "Users will expect to see something").
    EXPECT_GT(cut->LastAttemptDensity()(rvec3_t(0.0, 0.0, 0.0)), 0.0) << "the last attempt's rho is drawable at the oxygen";
    const qchem::ChargeDensity::ρ& rho=cut->LastAttemptDensity();   // no T: rho, its gradient and its charge
    EXPECT_NEAR(rho.GetTotalCharge(), 10.0, 1e-8) << "the picture still holds water's 10 electrons";
    EXPECT_EQ(cut->LastAttemptSpinDensity()(rvec3_t(0.0, 0.0, 0.3)), 0.0) << "unpolarized: the zero field";
    EXPECT_EQ(F.Error().why, SCFFailure::Why::NotConverged);
    EXPECT_EQ(F.Error().iterations, 1u);
    EXPECT_TRUE(std::isfinite(F.Error().lastEnergy)) << "the last iterate is kept as a DIAGNOSTIC";
    EXPECT_FALSE(F.Error().details.empty());
}

//! A STATED linear ceiling beside the Fock DIIS converges (lane G's GUI case, 2026-11-11: water LDA dzvp at a stated start 0.2 and
//! ceiling 0.3 hit the 100-iteration cap on fa324a0b, [F,D] wandering 1e-3 .. 0.7 at Lin 0.30 with DIIS at depth 2-3; unstated it
//! converges in 8).  A user-reachable combination: it must converge or be refused at Resolve, never cap.
TEST(CalculationFacade, AStatedLinearCeilingBesideTheFockDIISConverges)
{
    SCFParams p; p.StartingRelaxRo=0.2; p.MaxRelaxRo=0.3;
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .scf=p, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << R.Error().details;
    auto free=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .molecule={.basis="dzvp"}})).TakeValue(); (void)free->Converge();
    ASSERT_TRUE(free->Result());
    EXPECT_NEAR(R->Energy(), free->Energy(), 1e-8) << "the ceiling changes the path, never the answer";
}

namespace
{
//! The newest FILED run whose key starts with \a prefix ("<ID> build@<time>"); null when none.
const qchem::report::json* FiledRun(const std::string& prefix)
{
    const auto& G=qchem::report::GlobalReport();
    const qchem::report::json* last=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(prefix,0)==0) last=&it.value();
    return last;
}
}

//! THE RESULT FILES EVERY GATE, OFF ONES INCLUDED (lane G, 2026-11-30; OpenWork "GUI: teach the difference between ENERGY convergence and
//! STATIONARITY", user: the grad student learns E vs [F,D]/ρ convergence, and the GUI guides them).  result.gates is
//! {name, threshold, last, met} for each gate cell of the last iterate; a gate that is OFF has a null threshold and a null met, and
//! still files its last value -- a run converged on ΔE/E alone says what its [F,D] was.  Water LDA dzvp: the default ([F,D] 1e-5 on)
//! and an energy-only run ([F,D] and Δρ off, ΔE/E 1e-9).
TEST(CalculationFacade, TheResultFilesEveryGateAndAnEnergyOnlyRunsFDAsOff)
{
    auto gatesOf=[](const std::string& id, const SCFParams& p)
    {
        {
            qchem::report::Run run(id);
            auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .scf=p, .molecule={.basis="dzvp"}})).TakeValue();
            EXPECT_TRUE(calc->Converge()) << id;
        }
        const auto* filed=FiledRun(id+"@");
        EXPECT_TRUE(filed) << id;
        qchem::report::json result;
        std::function<void(const qchem::report::json&)> find=[&](const qchem::report::json& x)
        {
            if (!x.is_object()) return;
            for (auto it=x.begin(); it!=x.end(); ++it) { if (it.key()=="result" && it.value().is_object()) result=it.value(); find(it.value()); }
        };
        if (filed) find(*filed);
        std::map<std::string, qchem::report::json> byName;
        if (result.contains("gates")) for (const auto& g : result["gates"]) byName[g.at("name").get<std::string>()]=g;
        return byName;
    };
    const auto on=gatesOf("gates FD on", SCFParams{});
    ASSERT_TRUE(on.count("[F,D]") && on.count("ΔE/E")) << "result.gates lists [F,D] and ΔE/E";
    EXPECT_EQ(on.at("[F,D]")["threshold"].get<double>(), DefaultMinFD) << "the default MinFD, in the stop measure [F,D]_occ (OpenWork row 386)";
    EXPECT_TRUE(on.at("[F,D]")["met"].get<bool>());
    EXPECT_LT(on.at("[F,D]")["last"].get<double>(), DefaultMinFD);
    EXPECT_TRUE(on.at("ΔE/E")["threshold"].is_null()) << "ΔE/E is off by default";
    EXPECT_TRUE(on.at("ΔE/E")["met"].is_null());
    EXPECT_TRUE(on.at("ΔE/E")["last"].is_number()) << "an off gate still files its last value";

    SCFParams energyOnly; energyOnly.MinFD=std::nullopt; energyOnly.MinΔρPerElectron=std::nullopt; energyOnly.MinΔE=1e-9;
    const auto off=gatesOf("gates FD off", energyOnly);
    ASSERT_TRUE(off.count("[F,D]") && off.count("ΔE/E"));
    EXPECT_TRUE(off.at("[F,D]")["threshold"].is_null()) << "[F,D] is off: the run converged on the energy alone";
    EXPECT_TRUE(off.at("[F,D]")["met"].is_null());
    ASSERT_TRUE(off.at("[F,D]")["last"].is_number()) << "the energy-only run still says what its [F,D] was";
    EXPECT_GT(off.at("[F,D]")["last"].get<double>(), 0.0);
    EXPECT_EQ(off.at("ΔE/E")["threshold"].get<double>(), 1e-9);
    EXPECT_TRUE(off.at("ΔE/E")["met"].get<bool>());
    for (const auto& [name, g] : off) if (g["threshold"].is_null()) EXPECT_TRUE(g["met"].is_null()) << name;
}

//! BUILD, THEN RUN (OpenWork "A molecule has no build-only step", user 2026-11-02: "the GUI needs a trigger to read all setup
//! panels and start the actual work").  Prepare files the whole setup -- basis.perIrrep, every grids.* entry -- into the build run
//! its CALLER opened (a facade never opens one, user ruling D 2026-11-02; the GUI's Build opens "<ID> build"), BEFORE any SCF
//! iteration; the first Converge then reuses that graph and lands on the constructor's answer bit for bit.
TEST(CalculationFacade, PrepareFilesTheWholeSetupInItsCallersBuildRunBeforeAnySCF)
{
    const auto setup=MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="dzvp"}});
    size_t rows=0;
    std::unique_ptr<MoleculeCalculation> calc;
    { qchem::report::Run run(GetMolecule("H2O").ID()+" build"); calc=MoleculeCalculation::Prepare(setup, [&](const SCFIterator::IterationRow&){ rows++; }).TakeValue(); }
    EXPECT_EQ(rows, 0u) << "Prepare ran an SCF iteration";
    const auto* build=FiledRun(GetMolecule("H2O").ID()+" build@");
    ASSERT_NE(build, nullptr) << "no filed '<ID> build' run";
    ASSERT_TRUE(build->contains("basis") && (*build)["basis"].contains("perIrrep")) << build->dump(1);
    EXPECT_FALSE((*build)["basis"]["perIrrep"].empty());
    ASSERT_TRUE(build->contains("hamiltonian")) << build->dump(1);
    const auto& ham=(*build)["hamiltonian"];
    EXPECT_TRUE(ham.contains("nonlinearMesh") && ham["nonlinearMesh"]["points"].get<long>()>0) << "hamiltonian.nonlinearMesh missing from the build run";
    // THE TERM LIST AND THE STRUCTURE (Reporting R7): the pseudopotential terms by name, and the ions the USER stated -- the valence ions this
    // PP run is built on carry the core Z - Zion in their net charge, which the section takes off again.
    ASSERT_TRUE(ham.contains("terms")) << ham.dump(1);
    for (const char* name : {"Kinetic", "Ven_PP_Local", "Ven_PP_NonLocal", "IonIon", "Vxc_DFT"})
        EXPECT_EQ(std::ranges::count(ham["terms"], qchem::report::json(name)), 1) << name << ": " << ham["terms"].dump();
    ASSERT_TRUE(build->contains("structure")) << build->dump(1);
    EXPECT_FALSE((*build)["structure"].contains("cell")) << "a molecule has no cell";
    std::string elements;
    for (const auto& a : (*build)["structure"]["atoms"])
    {
        elements+=a["element"].get<std::string>();
        EXPECT_EQ(a["netCharge"].get<double>(), 0.0) << a.dump();
    }
    EXPECT_EQ(elements, "OHH");
    // V-NONLINEAR-MESH (user ruling 2026-11-20 1(a)): the HAMILTONIAN holds the mesh and lists what uses it; the XC term is one client.
    if (ham.contains("nonlinearMesh"))
    {
        const auto& nm=ham["nonlinearMesh"];
        ASSERT_TRUE(nm.contains("clients")) << nm.dump(1);
        std::set<std::string> clients;
        for (const auto& c : nm["clients"]) clients.insert(c.get<std::string>());
        for (const char* c : {"Vxc_DFT", "DeltaRho", "SiteMoments"}) EXPECT_TRUE(clients.count(c)) << "nonlinearMesh does not list " << c;
    }
    // The Coulomb term, found by its OPERATOR (D-REPORT-TREE-REVIEW D4: the section is the term's rule name, the route's own).
    const auto vee=std::find_if(ham.begin(), ham.end(), [](const auto& t){ return t.is_object() && t.value("operator","")=="Vee"; });
    ASSERT_NE(vee, ham.end()) << build->dump(1);
    // A Coulomb fit has no integration grid (doc/Pins.md, user 2026-11-11): the Hartree term files its fit basis and NO mesh; the SAD seed
    // owns the points it projects itself on, and files them under its own section, never under a term.
    EXPECT_FALSE(vee->contains("auxiliaryFit")) << "the Coulomb term files a mesh: " << vee->dump(1);
    EXPECT_FALSE(ham.contains("seedDensity")) << "the seed's grid files under the Hamiltonian";
    std::vector<std::string> seedAt;   // every path at which a "seedDensity" section sits
    using J=std::remove_cvref_t<decltype(*build)>;
    std::function<void(const J&, const std::string&)> find=[&](const J& j, const std::string& path)
    {
        if (!j.is_object()) return;
        for (auto it=j.begin(); it!=j.end(); ++it) { if (it.key()=="seedDensity") seedAt.push_back(path+it.key()); find(it.value(), path+it.key()+"."); }
    };
    find(*build, "");
    ASSERT_FALSE(seedAt.empty()) << "the SAD seed's grid is not filed: " << build->dump(1);
    for (const auto& at : seedAt)
    {
        EXPECT_EQ(at.find("hamiltonian"), std::string::npos) << at;
        EXPECT_EQ(at.find("basis"), std::string::npos) << at << ": the seed is the run's, not the basis's (D-REPORT-TREE-REVIEW B2)";
    }
    // THE SEED THE RUN TOOK (OpenWork "The run report never files the SEED a run took"): `seed` at the run's level, its role filed by
    // the facade and its strategy by the seed itself, one level into the same scope -- and its grid inside it.
    ASSERT_TRUE(build->contains("seed")) << build->dump(1);
    const auto& seed=(*build)["seed"];
    EXPECT_EQ(seed.value("role",""), "Guess") << seed.dump(1);
    EXPECT_EQ(seed.value("strategy",""), "SAD") << seed.dump(1);
    EXPECT_FALSE(seed.value("polarized",true)) << seed.dump(1);
    EXPECT_FALSE(seed.contains("restoredFrom")) << "a fresh run restored nothing: " << seed.dump(1);
    EXPECT_TRUE(seed.contains("seedDensity")) << "the seed's grid files inside the seed: " << seed.dump(1);
    // No SCF ran: no scf header (Converge files it) -- an "scf" key may hold a setup fact the seed build files (xcRhoRoutes)
    EXPECT_FALSE(build->contains("scf") && (*build)["scf"].contains("standard")) << "the build run holds an SCF: " << (*build)["scf"].dump(1);

    auto r=calc->Converge();
    ASSERT_TRUE(r) << r.Error().details;
    EXPECT_GT(rows, 0u) << "the observer attached at Prepare sees the first Converge";
    auto once=MoleculeCalculation::Prepare(setup).TakeValue(); (void)once->Converge();
    EXPECT_DOUBLE_EQ(r->Energy(), once->Energy()) << "Prepare + Converge must be the constructor, bit for bit";
    EXPECT_EQ(r->IterationCount(), once->IterationCount());
}

//! THE CURRENT ITERATE, SAMPLED MID-RUN (OpenWork §2 "grab 3D plot data", user GUI pass 2026-11-02): from the observer -- the
//! compute thread between iterations, the binding's row callback -- \c MakeIterateDensity builds the density of the latest
//! diagonalisation.  Before any iteration there is none (a refusal, not garbage); mid-run it is a density of N electrons that is
//! not yet the answer; after the last iteration it IS the converged \c Converged::Density(), point for point.
TEST(CalculationFacade, TheCurrentIteratesDensityIsSampledFromTheObserverAndEndsAsTheConvergedOne)
{
    const auto setup=MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}});
    const rvec3_t on(0.0, 0.0, 0.3), off(0.0, 1.0, 1.2);
    std::vector<double> mid;
    std::unique_ptr<MoleculeCalculation> calc;
    calc=MoleculeCalculation::Prepare(setup, [&](const SCFIterator::IterationRow& row)
    {
        const auto rho=calc->MakeIterateDensity();
        if (row.iteration==2) mid={(*rho)(on), (*rho)(off)};
        EXPECT_EQ(calc->MakeIterateSpinDensity()->operator()(off), 0.0) << "unpolarized: the zero field";
    }).TakeValue();
    EXPECT_THROW((void)calc->MakeIterateDensity(), std::logic_error) << "no iteration has run: nothing to sample";
    auto r=calc->Converge();
    ASSERT_TRUE(r) << r.Error().details;
    ASSERT_EQ(mid.size(), 2u) << "the observer sampled at iteration 2";
    EXPECT_NE(mid[1], r->Density()(off)) << "a mid-run iterate is not the answer";
    const auto last=calc->MakeIterateDensity();
    EXPECT_DOUBLE_EQ((*last)(on),  r->Density()(on));
    EXPECT_DOUBLE_EQ((*last)(off), r->Density()(off));
}

//! EVERY DEFAULT BUILDS (controller ruling 2026-11-07, after the sto-3g default that had no file): a molecule stating ONLY its basis
//! -- and, for the DFT defaults (XC mesh, Vxc fit, Hartree route), only its model besides -- builds its whole graph.  A default that
//! cannot build is a silent trap; this is the test that would have caught it.  The basis itself has no default: unstated, it is
//! refused at Resolve, naming the registered bases that cover the structure.
TEST(CalculationFacade, EveryDefaultBuildsAndAnUnstatedBasisIsRefusedNamingTheBasesThatCoverIt)
{
    for (const RunOptions& opts : {RunOptions{.molecule={.basis="dzvp"}}, RunOptions{.model=Model::HF, .molecule={.basis="dzvp"}},
                                   RunOptions{.model=Model::LDA, .molecule={.basis="dzvp"}}})   // the unstated model first (the kind's default)
    {
        std::unique_ptr<MoleculeCalculation> calc;
        EXPECT_NO_THROW(calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), opts)).TakeValue())
            << "model " << (opts.model ? Hamiltonian::Name(*opts.model) : std::string("unstated")) << ": a default failed to build";
    }
    try
    {
        (void)MoleculeSetup::Resolve(GetMolecule("H2O"), {});
        FAIL() << "an unstated basis must be refused";
    }
    catch (const std::invalid_argument& e)
    {
        const std::string what=e.what();
        EXPECT_NE(what.find("no basis stated"), std::string::npos) << what;
        EXPECT_NE(what.find("H, O: "), std::string::npos) << "the elements are named: " << what;
        EXPECT_NE(what.find("dzvp"), std::string::npos) << "the bases that cover them are named: " << what;
    }
}

//! THE ACCURACY TARGET IS RECORDED, NOT COMPARED (OOD row "fingerprint entries that classify REPRESENTATION", ruled 2026-12-03): eps
//! sizes the meshes, and the meshes are compared entry by entry, so a restart at another eps on the SAME (stated) mesh is the same
//! Hamiltonian -- an exact resume.  The state still carries eps (SizedBySavedState adopts a pilot's mesh only at the eps it was made for).
TEST(CalculationFacade, AnAccuracyTargetIsRecordedNotComparedTheMeshesJudgeIt)
{
    auto opts=[](double eps)
    {
        RunOptions o; o.molecule.basis="dzvp"; o.accuracy.eps=eps;
        o.quadratureMesh=qcMesh::MeshParams{}; o.quadratureMesh->nRadial=40; o.quadratureMesh->angular=qcMesh::AngularKind::Lebedev; o.quadratureMesh->angularDegree=11;
        return o;
    };
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string state=scratch.File("qchem_UT_epsRecorded.h5");
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), opts(1e-5))).TakeValue();
    ASSERT_TRUE(c->Converge());
    c->SaveState(state);
    const auto saved=ReadState(state);
    ASSERT_TRUE(saved) << saved.Error().details;
    EXPECT_EQ(saved->fingerprint.recordNum.at("accuracy.eps").at(0), 1e-5);
    EXPECT_FALSE(saved->fingerprint.warmNum.count("accuracy.eps")) << "recorded, not compared";
    const auto judged=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), opts(1e-6))).TakeValue()->JudgeState(state);
    std::filesystem::remove(state);
    ASSERT_TRUE(judged) << judged.Error().details;
    for (const std::string& l : *judged) ADD_FAILURE() << "another eps on the same mesh differs: " << l;
}

//! Two Gaussian auxiliary fits in one run: each files its fit basis and its private mesh in its own term, so neither overwrites the other
//! (one grids.auxiliaryFit key did, until the terms got scopes; user ruling 2026-11-04).
//! A STATED BASIS FILE (RunOptions::basisFile, lane G 2026-11-10: the GUI's Basis Set Exchange downloads): the same file
//! contents at another path build the same calculation bit for bit; the report states the path and the checksum.  A saved state is
//! judged on the basis CONTENTS (its LMultiplets), not its labels (ruled 2026-12-03): an edit that leaves every LMultiplet alone (a comment), or
//! the shipped name with the same contents, is an exact resume; an edit that changes an LMultiplet refuses by its basis.shell* key, not the checksum.
TEST(CalculationFacade, AStatedBasisFileIsItsContentsAndASavedStateRefusesAChangedBasisByItsLMultiplets)
{
    namespace fs=std::filesystem;
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_UT_basisFile");
    fs::remove_all(dir); fs::create_directories(dir);
    const fs::path copy=dir/"mine.bsd", edited=dir/"edited.bsd", changed=dir/"changed.bsd", state=dir/"water.h5";
    fs::copy_file(BasisSet::Gaussian::BasisFile("dzvp.bsd"), copy, fs::copy_options::overwrite_existing);
    fs::copy_file(copy, edited, fs::copy_options::overwrite_existing);
    std::ofstream(edited, std::ios::app) << "\nan edit after the last block\n";
    {   // the hydrogen diffuse s exponent moved: a different basis for H2O
        std::ifstream in(copy); std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        const std::string from="       0.15411000      1.00000000";
        const size_t at=text.find(from);
        ASSERT_NE(at, std::string::npos) << "dzvp.bsd's hydrogen diffuse s Contraction moved: update this test";
        text.replace(at, from.size(), "       0.16411000      1.00000000");
        std::ofstream(changed) << text;
    }

    auto named=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)named->Converge();
    std::unique_ptr<MoleculeCalculation> mine;
    { qchem::report::Run run("H2O basisFile"); mine=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp", .basisFile=copy.string()}})).TakeValue(); (void)mine->Converge(); }
    ASSERT_TRUE(named->IsConverged() && mine->IsConverged());
    EXPECT_DOUBLE_EQ(mine->Energy(), named->Energy()) << "the same contents are the same basis";
    EXPECT_EQ(mine->IterationCount(), named->IterationCount());
    const auto* run=FiledRun("H2O basisFile@");
    ASSERT_NE(run, nullptr);
    EXPECT_EQ((*run)["basis"]["file"].get<std::string>(), copy.string());
    EXPECT_EQ((*run)["basis"]["checksum"].get<std::string>(), BasisSet::Gaussian::BasisFileChecksum(copy.string()));

    mine->SaveState(state.string());
    auto judged=[&](const RunOptions& o){ return MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), o)).TakeValue()->JudgeState(state.string()); };
    const auto same=judged({.model=Model::HF, .molecule={.basis="dzvp", .basisFile=copy.string()}});
    ASSERT_TRUE(same) << same.Error().details;
    EXPECT_TRUE(same->empty()) << "the same file: an exact resume";
    const auto ed=judged({.model=Model::HF, .molecule={.basis="dzvp", .basisFile=edited.string()}});
    ASSERT_TRUE(ed) << "an edit that changes no LMultiplet is the same basis: " << ed.Error().details;
    EXPECT_TRUE(ed->empty()) << "another checksum, the same LMultiplets: an exact resume";
    const auto shipped=judged({.model=Model::HF, .molecule={.basis="dzvp"}});
    ASSERT_TRUE(shipped) << "the shipped name holds the same contents: " << shipped.Error().details;
    EXPECT_TRUE(shipped->empty()) << "the same LMultiplets under the shipped name: an exact resume";
    const auto ch=judged({.model=Model::HF, .molecule={.basis="dzvp", .basisFile=changed.string()}});
    ASSERT_FALSE(ch) << "a changed exponent passed as the same basis";
    EXPECT_NE(ch.Error().details.find("basis.exponents"), std::string::npos) << ch.Error().details;
    EXPECT_EQ(ch.Error().details.find("basis.fileChecksum"), std::string::npos) << "refused by the LMultiplets, not the label: " << ch.Error().details;
    EXPECT_EQ(ch.Error().details.find("basis.name"), std::string::npos) << ch.Error().details;
    fs::remove_all(dir);
}

TEST(CalculationFacade, EachAuxiliaryFitFilesInItsOwnTerm)
{
    const auto setup=MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .vxcFit=Hamiltonian::VxcFit::Auxiliary, .coulomb={.fit=Hamiltonian::CoulombFit::Auxiliary}, .molecule={.basis="dzvp"}});
    { qchem::report::Run run("H2O fits build"); ASSERT_TRUE(MoleculeCalculation::Prepare(setup)); }
    const auto* build=FiledRun("H2O fits build@");
    ASSERT_NE(build, nullptr) << "no filed build run";
    ASSERT_TRUE(build->contains("hamiltonian")) << build->dump(1);
    const auto& ham=(*build)["hamiltonian"];
    for (const auto& [term,name] : {std::pair{"Vee_Fit_Dunlap","A2_coul"}, std::pair{"Vxc_DFT","A1_exch"}})
    {
        ASSERT_TRUE(ham.contains(term)) << term;
        EXPECT_EQ(ham[term]["fitbasis"].front()["name"].get<std::string>(), name) << term;
        EXPECT_GT(ham[term]["fitbasis"].front()["nFunctions"].get<long>(), 0) << term;
    }
    // The Vxc fit projects v_xc on the run's nonlinear mesh, SHARED (V-MESH-FACTORY §4.2: it used to build a private copy at the same
    // recipe, filed as "auxiliaryFit"); the Coulomb fit is analytic and files none (doc/Pins.md, user 2026-11-11).  So exactly one
    // mesh is filed, and neither term builds a second.
    ASSERT_TRUE(ham.contains("nonlinearMesh")) << ham.dump(1);
    EXPECT_GT(ham["nonlinearMesh"]["points"].get<long>(), 0) << ham["nonlinearMesh"].dump(1);
    for (const char* term : {"Vxc_DFT", "Vee_Fit_Dunlap"})
        EXPECT_FALSE(ham[term].contains("auxiliaryFit") || ham[term].contains("nonlinearMesh")) << term << ": a second mesh\n" << ham[term].dump(1);
}

//! A run that ASKED for a state and could not write it must not read green (doc/OpenWork.md "state.save into a missing directory",
//! 2026-11-22): the base's Checkpoint used to catch the writer's throw and only warn, so the facade answered CONVERGED with no file.
//! The SCF itself converges here; only the save fails, and the answer says which.
TEST(CalculationFacade, ARunWhoseStateCannotBeSavedIsNotGreen)
{
    // PER PROCESS: a fixed name let a concurrent sweep's remove_all take this run's saved file (OpenWork §3J, 2026-12-04).
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string dir=scratch.File("qchem_no_such_dir_StateNotSaved");
    std::filesystem::remove_all(dir);
    const std::string path=dir+"/o_atom.h5";
    RunOptions opts{.model=Model::LDA, .atom={.type=AtomType::Gaussian}};
    opts.saveStateTo=path;
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(8, 0, opts)).TakeValue();
    const auto r=calc->Converge();
    ASSERT_FALSE(r) << "a run whose state was not saved read CONVERGED";
    EXPECT_EQ(r.Error().why, SCFFailure::Why::StateNotSaved) << r.Error().details;
    EXPECT_NE(r.Error().details.find(path), std::string::npos) << r.Error().details;
    EXPECT_GT(r.Error().iterations, 0u);
    EXPECT_FALSE(std::filesystem::exists(path));
    // The same run, its directory now there: the next Converge saves, and the answer is green again.
    std::filesystem::create_directories(dir);
    EXPECT_TRUE(calc->Converge());
    EXPECT_TRUE(std::filesystem::exists(path));
    std::filesystem::remove_all(dir);
}

//! The atom's Build -> Run twin.
TEST(CalculationFacade, AnAtomsPrepareFilesItsSetupBeforeAnySCF)
{
    const RunOptions opts{.model=Model::LDA, .atom={.type=AtomType::Gaussian}};
    std::unique_ptr<AtomCalculation> calc;
    { qchem::report::Run run(Atom(8, 0.0, rvec3_t(0,0,0)).ID()+" build"); calc=AtomCalculation::Prepare(AtomSetup::Resolve(8, 0, opts)).TakeValue(); }
    const auto* build=FiledRun(Atom(8, 0.0, rvec3_t(0,0,0)).ID()+" build@");
    ASSERT_NE(build, nullptr) << "no filed '<ID> build' run";
    EXPECT_TRUE(build->contains("basis") && (*build)["basis"].contains("perIrrep")) << build->dump(1);
    EXPECT_TRUE(build->contains("hamiltonian") && (*build)["hamiltonian"].contains("nonlinearMesh")) << build->dump(1);
    EXPECT_FALSE(build->contains("scf") && (*build)["scf"].contains("standard")) << "the build run holds an SCF";
    ASSERT_TRUE(calc->Converge());
    auto once=AtomCalculation::Prepare(AtomSetup::Resolve(8, 0, opts)).TakeValue(); (void)once->Converge();
    EXPECT_DOUBLE_EQ(calc->Energy(), once->Energy());
    EXPECT_EQ(calc->IterationCount(), once->IterationCount());
}

//! THE ONE ACCURACY TARGET ON EVERY FACADE (V-FACADE-ACCURACY, user ruling 2026-11-03): an atom and a molecule carry eps in their
//! options, answer what their client consumes through the shared base (an energy), and -- since no term of theirs reads eps yet --
//! say so in the run report ("consumed by: none yet"), never silently.  The atom's exponent-pool preset is `basisPool`, not accuracy.
TEST(CalculationFacade, EveryFacadeCarriesTheAccuracyTargetAndSaysWhoConsumesIt)
{
    auto expectReported=[](const std::string& id, double eps)
    {
        const auto* run=FiledRun(id+"@");
        ASSERT_NE(run, nullptr) << "no filed '" << id << "' run";
        ASSERT_TRUE(run->contains("scf") && (*run)["scf"].contains("accuracy")) << run->dump(1);
        EXPECT_EQ((*run)["scf"]["accuracy"]["eps"].get<double>(), eps);
        EXPECT_NE((*run)["scf"]["accuracy"]["consumedBy"].get<std::string>().find("none yet"), std::string::npos);
    };
    {
        qchem::report::Run run("eps atom");
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(2, 0, {.accuracy=AccuracyTarget(3e-6), .atom={.type=AtomType::Slater, .basisPool=BasisSetAccuracy::Low}})).TakeValue(); (void)calc->Converge();
        const Calculation& base=*calc;
        EXPECT_EQ(base.Consumes(), ClientConsumes::Energy);
    }
    expectReported("eps atom", 3e-6);
    {
        qchem::report::Run run("eps molecule");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .accuracy=AccuracyTarget(4e-6), .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
        const Calculation& base=*calc;
        EXPECT_EQ(base.Consumes(), ClientConsumes::Energy);
    }
    expectReported("eps molecule", 4e-6);
}

//! THE XC ρ AXIS'S POLICY (user ruling 2026-11-09, V-XC-ONE-TERM step 3): the Gaussian x δ cell (the A1 Vxc fit at xc.rho exact) RUNS
//! WITH A WARNING, and what needs H = dE/dD refuses on it by name -- GDM and the Ladder (its GDM rung).  The variational A1 cell
//! (xc.rho fit) is retired: refused at setup by pin 28 (user 2026-11-15).
TEST(CalculationFacade, TheGaussianDeltaXCCellWarnsAndRefusesGDM)
{
    const auto water=GetMolecule("H2O");
    { qchem::report::Run run("H2O A1 rhoD resolve"); MoleculeSetup::Resolve(water, {.model=Model::LDA, .vxcFit=Hamiltonian::VxcFit::Auxiliary, .molecule={.basis="dzvp"}}); }
    const auto* warned=FiledRun("H2O A1 rhoD resolve@");
    ASSERT_NE(warned, nullptr);
    const auto w=qchem::policy::Rows(*warned, "XCRhoFittedPotential");
    ASSERT_FALSE(w.empty()) << warned->dump(1);
    for (const auto& r : w)
    {
        EXPECT_EQ(r["verdict"].get<std::string>(), "warn");
        EXPECT_NE(r["reason"].get<std::string>().find("pin 32"), std::string::npos) << "the warning names the pin it departs from";
    }

    for (const char* type : {"GDM", "Ladder"})
    {
        try
        {
            MoleculeSetup::Resolve(water, {.model=Model::LDA, .vxcFit=Hamiltonian::VxcFit::Auxiliary, .accelerator=AcceleratorTypeByName(type, "the test"), .molecule={.basis="dzvp"}});
            ADD_FAILURE() << type << " on the Gaussian x δ cell was not refused";
        }
        catch (const std::invalid_argument& e)
        {
            EXPECT_NE(std::string(e.what()).find("not dE/dD"), std::string::npos) << e.what();
        }
    }
    // The A1 P rho cell is RETIRED (user 2026-11-15, pin 28): xc.rho fit on the incomplete A1 fit is refused at setup, naming the pin, and the
    // refusal files its row.
    { qchem::report::Run run("H2O A1 Prho resolve");
      try
      {
          MoleculeSetup::Resolve(water, {.model=Model::LDA, .vxcFit=Hamiltonian::VxcFit::Auxiliary, .xcRho=Hamiltonian::XCρ::Fit, .molecule={.basis="dzvp"}});
          ADD_FAILURE() << "xc.rho fit on the A1 fit was not refused";
      }
      catch (const std::invalid_argument& e) { EXPECT_NE(std::string(e.what()).find("pin 28"), std::string::npos) << e.what(); } }
    const auto* refused=FiledRun("H2O A1 Prho resolve@");
    ASSERT_NE(refused, nullptr);
    const auto c=qchem::policy::Rows(*refused, "XCRhoProjectedRefused");
    ASSERT_FALSE(c.empty()) << refused->dump(1);
    for (const auto& r : c) EXPECT_EQ(r["verdict"].get<std::string>(), "refuse");
}

//! THE MULTIPOLE VXC IS THE SAME FITTED-POTENTIAL CELL (lane B 2026-12-19, OpenWork §3 "the multipole Vxc's H is not dE/dD"; user: "yes, refuse
//! GDM on multipole routes like A1.").  Its H misses dE/dD by 4.7e-7 on water LDA dzvp (HamiltonianForces.TheMultipoleVxcsHDeparts..._Long),
//! and standalone GDM CONVERGED on it (to [F,D] 6e-9, at the fitted H's fixed point): nothing declined, so the departure was silent.  Now the
//! cell warns as A1 does, and GDM and the Ladder are refused by name; the default accelerator (DIIS) runs it.
TEST(CalculationFacade, TheMultipoleDeltaXCCellWarnsAndRefusesGDM)
{
    const auto water=GetMolecule("H2O");
    const RunOptions multipole{.model=Model::LDA, .vxcFit=Hamiltonian::VxcFit::Multipole, .molecule={.basis="dzvp"}};
    { qchem::report::Run run("H2O multipole rhoD resolve"); MoleculeSetup::Resolve(water, multipole); }
    const auto* warned=FiledRun("H2O multipole rhoD resolve@");
    ASSERT_NE(warned, nullptr);
    const auto w=qchem::policy::Rows(*warned, "XCRhoFittedPotential");
    ASSERT_FALSE(w.empty()) << warned->dump(1);
    for (const auto& r : w)
    {
        EXPECT_EQ(r["verdict"].get<std::string>(), "warn");
        EXPECT_NE(r["decided"].get<std::string>().find("multipole"), std::string::npos) << "the row names the multipole cell, not A1";
        EXPECT_NE(r["reason"].get<std::string>().find("pin 32"), std::string::npos) << "the warning names the pin it departs from";
    }

    for (const char* type : {"GDM", "Ladder"})
    {
        const std::string runName=std::string("H2O multipole ")+type+" resolve";
        { qchem::report::Run run(runName);
          RunOptions o=multipole; o.accelerator=AcceleratorTypeByName(type, "the test");
          try
          {
              MoleculeSetup::Resolve(water, o);
              ADD_FAILURE() << type << " on the multipole x δ cell was not refused";
          }
          catch (const std::invalid_argument& e)
          {
              EXPECT_NE(std::string(e.what()).find("not dE/dD"), std::string::npos) << e.what();
              EXPECT_NE(std::string(e.what()).find("multipole"), std::string::npos) << e.what();
          } }
        const auto* refused=FiledRun(runName+"@");
        ASSERT_NE(refused, nullptr);
        const auto rows=qchem::policy::Rows(*refused, "XCRhoFittedPotentialGradient");
        ASSERT_FALSE(rows.empty()) << refused->dump(1);
        for (const auto& r : rows) EXPECT_EQ(r["verdict"].get<std::string>(), "refuse");
    }
}

//! THE RADIAL-ONLY SET'S OLD SPELLING (V-XC-ONE-TERM step 5, controller 2026-11-14: backward compatibility, gated).  The atom's XC mesh
//! is the radial-only point set, AngularKind::None.  Before it had a name the atom spelled it Lebedev at degree 0 (the 1-direction
//! rule, the same points), so a caller stating that spelling must read exactly as before: the same mesh, bit for bit.  And None is
//! one mesh whatever angularDegree says (the rule does not read it).
TEST(CalculationFacade, AnAtomStatingLebedevDegreeZeroIsTheRadialOnlySetBitForBit)
{
    auto run=[](qcMesh::AngularKind angular, int degree)
    {
        RunOptions o{.model=Model::LDA, .atom={.type=AtomType::Gaussian, .basisPool=BasisSetAccuracy::Low}};
        AtomQuadratureMesh(o).angular=angular; AtomQuadratureMesh(o).angularDegree=degree;
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(2, 0, o)).TakeValue(); (void)calc->Converge();
        return std::pair{calc->Energy(), calc->IterationCount()};
    };
    const auto none  =run(qcMesh::AngularKind::None,    0);
    const auto legacy=run(qcMesh::AngularKind::Lebedev, 0);
    const auto loose =run(qcMesh::AngularKind::None,    7);
    EXPECT_EQ(legacy.first, none.first)   << "Lebedev at degree 0 on the atom must read as the radial-only set, bit for bit";
    EXPECT_EQ(legacy.second, none.second);
    EXPECT_EQ(loose.first, none.first)    << "the radial-only set does not read angularDegree";
    EXPECT_EQ(kAtomMeshDefault.angular, qcMesh::AngularKind::None) << "the atom's default XC mesh is the radial-only set";
}

// A STATED CONFIGURATION (OpenWork row "All-electron ION seeds", 2026-11-15).  The atom refuses, before any SCF, a stated configuration
// that cannot run: the wrong electron count, a hole the radial atom cannot hold, a core that is not the pseudopotential's, a Dirac model.
// The SETUP refuses it (OOD row "The common Setup", seam (1), 2026-12-03): Admit returns a SetupRefusal naming the policy and its reason,
// so no calculation is built; a right one builds.
TEST(AtomConfiguration, AStatedConfigurationThatCannotRunIsRefusedBeforeAnySCF)
{
    auto refused=[](int Z, int charge, const RunOptions& o, const char* expect)
    {
        const auto admitted=AtomSetup::Admit(Atom(Z, double(charge)), o);
        if (admitted) { ADD_FAILURE() << "must be refused: " << o.atom.configuration; return; }
        EXPECT_EQ(admitted.Error().policy, "AtomConfiguration");
        EXPECT_NE(admitted.Error().reason.find(expect), std::string::npos) << admitted.Error().reason;
    };
    const RunOptions lda{.spin=SpinGroup::Polarized, .model=Model::LDA, .atom={.type=AtomType::Slater, .basisPool=BasisSetAccuracy::Low}};
    RunOptions o=lda;
    o.atom.configuration="[Ar] 3d^6 4s^2"; refused(26, 1, o, "holds 26 electrons where the run carries 25");
    o.atom.configuration="[Ne] 3s^1 4s^1"; refused(12, 0, o, "open below the occupied 4s");
    o.atom.configuration="[Ar] 3d^6 4s^";  refused(26, 1, o, "has no electron count");
    RunOptions dirac=lda; dirac.model=Model::DHF; dirac.atom.configuration="[Ar] 3d^6 4s^1";
    refused(26, 1, dirac, "Dirac");
    RunOptions pp=lda; pp.atom.type=AtomType::Gaussian; pp.pp="gth-lda-valence"; pp.species={{"Mn",7}};   // Mn2+ q7: 5 valence electrons, charge +2
    pp.atom.configuration="[Ne] 3s^2 3p^6 3d^5"; refused(25, 2, pp, "the pseudopotential replaces 18");
    pp.atom.configuration="[Ar] 3d^5";
    EXPECT_TRUE(AtomCalculation::Prepare(AtomSetup::Resolve(25, 2, pp))) << "Mn2+ q7 stated as its valence over the PP's own [Ar] core";
    o.atom.configuration="[Ar] 3d^6 4s^1";
    EXPECT_TRUE(AtomCalculation::Prepare(AtomSetup::Resolve(26, 1, o))) << "Fe+ in NIST's configuration";
}

// AN UNSTATED ALL-ELECTRON CATION (row 196 step 3, controller ruling 2026-11-16): Fe+ is NIST's 3d^6 4s^1 (not Mn's 3d^5 4s^2), Fe2+ the
// removal rule's 3d^6, each at Hund's multiplicity, and the policy row names the branch that fired with that multiplicity.  An anion keeps
// the isoelectronic neutral.  Built only (Prepare): the configuration and its row are filed before any SCF.
TEST(AtomConfiguration, AnUnstatedCationTakesNISTsFirstCationOrTheRemovalRuleAndSaysWhich)
{
    std::map<std::string, std::pair<int,int>> channels;   // the setup's nUp / nDown: the configuration's spin channels
    auto row=[&](const std::string& runName, int Z, int charge)
    {
        {
            qchem::report::Run run(runName);
            const auto setup=AtomSetup::Resolve(Z, charge, {.spin=SpinGroup::Polarized, .model=Model::LDA, .atom={.type=AtomType::Slater, .basisPool=BasisSetAccuracy::Low}});
            channels[runName]={setup->nUp, setup->nDown};
            EXPECT_TRUE(AtomCalculation::Prepare(setup));
        }
        const auto* filed=FiledRun(runName+"@");
        return filed ? qchem::policy::Rows(*filed, "AtomConfiguration") : std::vector<qchem::report::json>{};
    };
    const auto fe1=row("cation Fe+", 26, 1);
    ASSERT_EQ(fe1.size(), 1u);
    EXPECT_EQ(fe1[0]["decided"], "Fe 1s^2 2s^2 2p^6 3s^2 3p^6 3d^6 4s^1 (multiplicity 6)") << fe1[0].dump(1);
    EXPECT_EQ(fe1[0]["detail"]["branch"], "NISTFirstCation");
    EXPECT_NE(fe1[0]["reason"].get<std::string>().find("NIST's first cation"), std::string::npos);
    const auto fe2=row("cation Fe2+", 26, 2);
    ASSERT_EQ(fe2.size(), 1u);
    EXPECT_EQ(fe2[0]["decided"], "Fe 1s^2 2s^2 2p^6 3s^2 3p^6 3d^6 (multiplicity 5)") << fe2[0].dump(1);
    EXPECT_EQ(fe2[0]["detail"]["branch"], "RemovalRule");
    EXPECT_EQ(fe2[0]["detail"]["multiplicity"], 5);
    const auto f1=row("anion F-", 9, -1);
    ASSERT_EQ(f1.size(), 1u);
    EXPECT_EQ(f1[0]["decided"], "F 1s^2 2s^2 2p^6");
    EXPECT_NE(f1[0]["reason"].get<std::string>().find("isoelectronic neutral"), std::string::npos);
    // the setup carries the spin channels the configuration occupies: Hund's multiplicity 2S + 1 over N electrons
    EXPECT_EQ(channels["cation Fe+"],  std::make_pair(15, 10)) << "Fe+ 3d^6 4s^1, multiplicity 6, 25 electrons";
    EXPECT_EQ(channels["cation Fe2+"], std::make_pair(14, 10)) << "Fe2+ 3d^6, multiplicity 5, 24 electrons";
    EXPECT_EQ(channels["anion F-"],    std::make_pair(5, 5))   << "F- 2p^6, closed, 10 electrons";
}

// THE ATOM'S ITERATION COUNT IS THE RUN'S (OpenWork row "After the atom pilot re-converges", 2026-11-14): the pilot rebuilds the iterator on
// the grids it raised and re-converges, so the iterator's own count is only the last SCF's.  The Mn GTH q7 pseudo-atom (the +U
// projector's) raises xcRadial 50 -> 75 in round 0 and re-converges: IterationCount() and the run's `scfTotal` must count every iteration
// the observer saw, with the pilot's share beside it; each SCF files its OWN `scf.result` where it ran (user ruling 2026-12-17, option (c)):
// the entry SCF's at the run, each re-convergence's in its `gridPilot.rounds[i]` row, so the per-SCF results sum to the total.
TEST(AtomPilot, TheIterationCountIsTheRunsTotalAndEachSCFFilesItsOwn)
{
    size_t seen=0;
    RunOptions o{.pp="gth-lda-valence", .species={{"Mn",7}}, .atom={.type=AtomType::Gaussian}};   // PseudoAtomOrbital's own recipe (src/Calculation/Imp/PseudoAtomOrbital.C)
    o.vxcFit=Hamiltonian::VxcFit::Auxiliary;
    std::vector<double> pool;   // its 16-exponent pool, 0.05 .. 200
    for (int i=0;i<16;i++) pool.push_back(0.05*std::pow(200.0/0.05, i/15.0));
    for (int l=0;l<=2;l++) o.atom.exponentsByL.push_back({l, pool});
    o.scf.MinVirial=std::nullopt; o.scf.NMaxIter=120;
    std::unique_ptr<AtomCalculation> calc;
    {
        qchem::report::Run run("atom pilot iterations");
        calc=AtomCalculation::Prepare(AtomSetup::Resolve(25, 0, o), [&seen](const auto&){ ++seen; }).TakeValue();
        ASSERT_TRUE(calc->Converge());
    }
    const auto* filed=FiledRun("atom pilot iterations@");
    ASSERT_TRUE(filed);
    ASSERT_TRUE(filed->contains("scfTotal")) << "the run's total, filed once where the run ends";
    const auto& total=(*filed)["scfTotal"];
    ASSERT_TRUE(total.contains("pilotIterations")) << "the case must raise a grid, or it does not test the pilot: " << total.dump(1);
    const size_t pilot=total["pilotIterations"].get<long>();
    EXPECT_GT(pilot, 0u);
    EXPECT_LT(pilot, seen) << "the entry SCF ran too";
    EXPECT_EQ(calc->IterationCount(), seen) << "every iteration the observer saw, the entry SCF's and the pilot's";
    EXPECT_EQ(total["iterations"].get<long>(), (long)seen);
    ASSERT_TRUE(filed->contains("scf") && (*filed)["scf"].contains("result")) << "the entry SCF files its own result at the run";
    const long entry=(*filed)["scf"]["result"]["iterations"].get<long>();
    long rounds=0;
    for (const auto& r : (*filed)["gridPilot"]["rounds"])
        if (r.contains("scf") && r["scf"].contains("result")) rounds+=r["scf"]["result"]["iterations"].get<long>();
    EXPECT_EQ(rounds, (long)pilot) << "each re-convergence files its own result in its round's row";
    EXPECT_EQ(entry+rounds, (long)seen) << "the per-SCF results sum to the run's total";
    EXPECT_DOUBLE_EQ(total["Etot"].get<double>(), calc->Energy()) << "the total carries the ANSWER's energy";
}

// A CAPPED ATOM STAGE IS NOT CONVERGED, AND ITS GRID PILOT DOES NOT RUN (lane B 2026-12-23, a7ff74563; controller: "fixes a real bug that no
// test reaches"): the atom's stage answered Iterate's return, which reads the drho gate ALONE, so a stage that stopped at its cap with drho met
// but [F,D] missed filed CONVERGED and RunStage piloted the grids on that density.  The same Mn q7 pseudo-atom as above (its pilot raises
// xcRadial when it runs): a loose drho gate the cap meets, an [F,D] gate it cannot, and a small cap.  The result must say NOT converged, its
// gates must show the case (drho met, [F,D] missed), and no pilot may have run.
TEST(AtomPilot, AStageCappedWithDrhoMetIsNotConvergedAndIsNotPiloted)
{
    constexpr double kLooseDrho=0.5, kUnreachableFD=1e-14;
    RunOptions o{.pp="gth-lda-valence", .species={{"Mn",7}}, .atom={.type=AtomType::Gaussian}};
    o.vxcFit=Hamiltonian::VxcFit::Auxiliary;
    std::vector<double> pool;
    for (int i=0;i<16;i++) pool.push_back(0.05*std::pow(200.0/0.05, i/15.0));
    for (int l=0;l<=2;l++) o.atom.exponentsByL.push_back({l, pool});
    o.scf.MinVirial=std::nullopt; o.scf.NMaxIter=6; o.scf.MinΔρPerElectron=kLooseDrho; o.scf.MinFD=kUnreachableFD;
    std::unique_ptr<AtomCalculation> calc;
    {
        qchem::report::Run run("atom capped drho met");
        calc=AtomCalculation::Prepare(AtomSetup::Resolve(25, 0, o)).TakeValue();
        qchem::BoundedSCF bounded("the cap is the subject: [F,D] 1e-14 is out of reach in 6 iterations, drho 0.5 is met");
        EXPECT_FALSE(calc->Converge()) << "a stage stopped at its cap is not converged";
    }
    const auto* filed=FiledRun("atom capped drho met@");
    ASSERT_TRUE(filed);
    ASSERT_TRUE(filed->contains("scf") && (*filed)["scf"].contains("result")) << "the stage files its own result";
    const auto& result=(*filed)["scf"]["result"];
    EXPECT_EQ(result["iterations"].get<long>(), 6) << "the stage ran to its cap";
    std::optional<bool> drhoMet, fdMet;
    for (const auto& g : result["gates"])
    {
        if (g["threshold"].is_null() || g["met"].is_null()) continue;
        const double th=g["threshold"].get<double>();
        if (th==kLooseDrho)     drhoMet=g["met"].get<bool>();
        if (th==kUnreachableFD) fdMet  =g["met"].get<bool>();
    }
    ASSERT_TRUE(drhoMet && fdMet) << "both gates measured on the last iterate: " << result["gates"].dump(1);
    ASSERT_TRUE(*drhoMet)  << "the case needs drho MET at the cap (Iterate answers true), or it does not test the bug";
    ASSERT_FALSE(*fdMet)   << "[F,D] missed";
    EXPECT_FALSE(result["converged"].get<bool>()) << "the result is the iterator's verdict, every gate, not drho alone";
    EXPECT_FALSE(filed->contains("gridPilot")) << "no grid pilot on an unconverged density";
    EXPECT_FALSE((*filed)["scfTotal"].contains("pilotIterations")) << "no pilot re-convergence counted: " << (*filed)["scfTotal"].dump(1);
}

// AN EXACT RESUME KEEPS THE GRIDS THE PILOT SIZED (V-FACADE-HOIST (b), controller's facade survey 2026-11-25): the molecule and the solid
// adopt a saved state's sized grids (their SizedBySavedState) and fingerprint the grids they RAN on.  The atom fingerprinted the ENTRY
// mesh (opts.quadratureMesh) and adopted nothing, so its own state read as an exact resume and then re-piloted from 50 radial points.  The same Mn
// q7 pseudo-atom as above (its pilot raises xcRadial 50 -> 75): saved, restarted on the same setup, it must resume on the raised grids
// with no pilot, at the saved energy, in at most 3 iterations, and the state must name the grids it was converged on.
// ONE NAME FOR ONE ROLE (D-REPORT-TREE-REVIEW B4): every facade's grid pilot files `gridPilot` (was atomPilot / xcMeshPilot / rasterPilot)
// with `sizes` naming its grid, `rounds` the ARRAY of its round rows (the molecule's count overwrote it; the count is `auditRounds`).
// The solid's is gated with its re-convergence nesting (GPW_Na2Box.Γ_Null_Linear_SAD_PilotNestsItsReconvergence).
TEST(AtomPilot, EveryFacadesGridPilotFilesUnderOneName)
{
    auto pilotOf=[](const std::string& prefix) -> const qchem::report::json*
    {
        const auto& G=qchem::report::GlobalReport();
        const qchem::report::json* p=nullptr;
        for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(prefix,0)==0 && it.value().contains("gridPilot")) p=&it.value()["gridPilot"];
        return p;
    };
    // THE PILOT'S REFERENCES (D-REPORT-TREE-REVIEW item 1 + B1): each is a reference run (report::SubRun) that says, one level in, that the
    // pilot started it and where; its Hamiltonian files under its own `hamiltonian`, as a build's does.
    auto expectReferences=[](const std::string& parentPrefix)
    {
        size_t n=0;
        const auto& G=qchem::report::GlobalReport();
        for (auto it=G.begin(); it!=G.end(); ++it)
        {
            const std::string& key=it.key(); const auto& run=it.value();
            if (!run.contains("reference") || run["reference"].value("parent", std::string()).rfind(parentPrefix,0)!=0) continue;
            ++n;
            const auto& ref=run["reference"];
            EXPECT_EQ(ref["by"], "gridPilot") << key;
            EXPECT_EQ(ref.value("at", std::string()).rfind("gridPilot",0), 0u) << key << ": started inside the pilot's own scope, not at " << ref.dump();
            EXPECT_TRUE(run.contains("hamiltonian") && run["hamiltonian"].is_object()) << key << ": the reference Hamiltonian's own level (B1)";
        }
        EXPECT_GT(n, 0u) << parentPrefix << ": the pilot built at least one reference";
    };
    {
        qchem::report::Run run("pilot name H2O");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .molecule={.basis="dzvp"}})).TakeValue();
        ASSERT_TRUE(calc->Converge());
    }
    const auto* mol=pilotOf("pilot name H2O");
    ASSERT_NE(mol, nullptr) << "the molecule's mesh pilot files gridPilot";
    EXPECT_EQ((*mol)["sizes"], "mesh");
    EXPECT_TRUE((*mol)["rounds"].is_array()) << "rounds is the array of round rows, never overwritten by a count";
    EXPECT_TRUE((*mol)["auditRounds"].is_number()) << "the count has its own key";
    expectReferences("pilot name H2O@");
    {
        qchem::report::Run run("pilot name Mn");
        RunOptions o{.pp="gth-lda-valence", .species={{"Mn",7}}, .atom={.type=AtomType::Gaussian}};
        o.vxcFit=Hamiltonian::VxcFit::Auxiliary;
        std::vector<double> pool;
        for (int i=0;i<16;i++) pool.push_back(0.05*std::pow(200.0/0.05, i/15.0));
        for (int l=0;l<=2;l++) o.atom.exponentsByL.push_back({l, pool});
        o.scf.MinVirial=std::nullopt; o.scf.NMaxIter=120;
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(25, 0, o)).TakeValue();
        ASSERT_TRUE(calc->Converge());
    }
    const auto* atom=pilotOf("pilot name Mn");
    ASSERT_NE(atom, nullptr) << "the atom's pilot files gridPilot";
    EXPECT_EQ((*atom)["sizes"], "atomRadial");
    EXPECT_TRUE((*atom)["rounds"].is_array());
    expectReferences("pilot name Mn@");
}

TEST(AtomPilot, AnExactResumeAdoptsTheGridsThePilotSized)
{
    RunOptions o{.pp="gth-lda-valence", .species={{"Mn",7}}, .atom={.type=AtomType::Gaussian}};
    o.vxcFit=Hamiltonian::VxcFit::Auxiliary;
    std::vector<double> pool;
    for (int i=0;i<16;i++) pool.push_back(0.05*std::pow(200.0/0.05, i/15.0));
    for (int l=0;l<=2;l++) o.atom.exponentsByL.push_back({l, pool});
    o.scf.MinVirial=std::nullopt; o.scf.NMaxIter=120;
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("atom_resume_grids.h5");
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(25, 0, o)).TakeValue();
    ASSERT_TRUE(calc->Converge());
    calc->SaveState(path);
    auto saved=ReadState(path);
    ASSERT_TRUE(saved) << saved.Error().details;
    const auto& w=saved->fingerprint.warmNum;
    ASSERT_TRUE(w.count("grids.mesh")) << "the atom fingerprints its quadrature mesh";
    EXPECT_EQ(w.at("grids.mesh").at(0), 75.0) << "the state names the XC radial count it CONVERGED on (the pilot's 75), not the entry 50";

    std::optional<Outcome<std::unique_ptr<AtomCalculation>, RestartRefusal>> R;
    {
        qchem::report::Run run("atom resume on sized grids");
        R.emplace(AtomCalculation::Restart(path, AtomSetup::Resolve(25, 0, o)));
    }
    std::filesystem::remove(path);
    ASSERT_TRUE(*R) << (*R).Error().details;
    const AtomCalculation& again=*R->Value();
    ASSERT_TRUE(again.RestartedFrom());
    EXPECT_TRUE(again.RestartedFrom()->exact) << "an exact resume of its own state";
    EXPECT_TRUE(again.IsConverged());
    EXPECT_NEAR(again.Energy(), calc->Energy(), 1e-8) << "the saved energy: the resume runs on the grids the state was converged on";
    EXPECT_LE(again.IterationCount(), 3u) << "an exact resume, not a re-pilot (the run counts the pilot's re-convergences)";
    const auto* filed=FiledRun("atom resume on sized grids@");
    ASSERT_TRUE(filed);
    bool piloted=false;
    std::function<void(const qchem::report::json&)> find=[&](const qchem::report::json& x)
    {
        if (!x.is_object()) return;
        for (auto it=x.begin(); it!=x.end(); ++it) { if (it.key()=="gridPilot") piloted=true; find(it.value()); }
    };
    find(*filed);
    EXPECT_FALSE(piloted) << "the resume re-ran the atom pilot: " << filed->dump(1).substr(0, 2000);
}

//! THE BASIS USAGE (CleanCode D-EMITAT-LOOP, the heat-map spec): every iteration ROW carries its basis usage, and the facade files the
//! LAST row's at full precision as scf.basisUsage.usage, every row's (rounded) as scf.basisUsage.usageHistory, and the iterate's own
//! fields (XC ρ, the site moments) under scf.result -- no EmitAt.  Filed one level in, under the scf that produced it (D-REPORT-TREE-REVIEW,
//! controller 2026-12-03); the labels (basis.functions) describe the basis and are filed once, by the build.
namespace
{
const qchem::report::json* FindKey(const qchem::report::json& x, const std::string& key)   // the first object holding key, depth first
{
    if (!x.is_object()) return nullptr;
    if (x.contains(key)) return &x;
    for (auto it=x.begin(); it!=x.end(); ++it) if (const auto* f=FindKey(it.value(), key)) return f;
    return nullptr;
}
//! As \c FindKey, but only a holder whose own key is \a holder (a policy row's detail may hold the same key), also returning the
//! holder's path ("/a/b[2]/c"), for a test that pins WHERE a fact files.
const qchem::report::json* FindKeyAt(const qchem::report::json& x, const std::string& key, const std::string& holder, std::string& path,
                                     const std::string& at="")
{
    if (x.is_object())
    {
        if (x.contains(key) && at.ends_with("/"+holder)) { path=at; return &x; }
        for (auto it=x.begin(); it!=x.end(); ++it) if (const auto* f=FindKeyAt(it.value(), key, holder, path, at+"/"+it.key())) return f;
    }
    else if (x.is_array())
        for (size_t i=0;i<x.size();++i) if (const auto* f=FindKeyAt(x[i], key, holder, path, at+"["+std::to_string(i)+"]")) return f;
    return nullptr;
}
//! The SCF's basis usage: one level in, at <...>/scf/basisUsage (never a run's "basis", which describes the basis).
const qchem::report::json* FiledUsage(const qchem::report::json& run)
{
    std::string at;
    const auto* u=FindKeyAt(run, "usageHistory", "basisUsage", at);
    EXPECT_TRUE(u && at.ends_with("/scf/basisUsage")) << "the usage files under the scf that produced it, not at '" << at << "'";
    EXPECT_TRUE(!u || u->contains("usage")) << "usage and usageHistory sit side by side";
    return u;
}
//! The basis's function labels: filed once, by the build, in its "basis" (beside nFunctions), never under an scf.
const qchem::report::json* FiledFunctions(const qchem::report::json& run)
{
    std::string at;
    const auto* b=FindKeyAt(run, "functions", "basis", at);
    EXPECT_TRUE(b && at.ends_with("/basis") && at.find("/scf")==std::string::npos) << "basis.functions files in the build's basis, not at '" << at << "'";
    return b ? &(*b)["functions"] : nullptr;
}
}


// basis.functions (CleanCode D-USAGE-LABELS, option A): every usage block's SPATIAL label (its label less its spin arrow) has an
// entry, and a named block has one row per function -- the heat map's rows -- each naming the run's sites by index and element.
static void ExpectFunctionsLabelTheUsage(const qchem::report::json* functions, const std::vector<qchem::WaveFunction::BasisUsageBlock>& usage,
                                         const std::set<std::string>& elements, size_t& named)
{
    ASSERT_TRUE(functions) << "the build files basis.functions";
    const auto& fns=*functions;
    named=0;
    for (const auto& b : usage)
    {
        std::string key=b.irrep;
        EXPECT_FALSE(key.ends_with(" ")) << "'" << b.irrep << "': a report label is never padded (Irrep::Label, not the console's Write)";
        for (const char* spin : {"↑","↓"})   // the spin suffix
            if (key.ends_with(spin)) { key.resize(key.size()-std::string(spin).size()); break; }
        ASSERT_TRUE(fns.contains(key)) << "no labels for usage block '" << b.irrep << "' (key '" << key << "'): " << fns.dump().substr(0,300);
        const auto& f=fns[key];
        if (f.is_string()) { EXPECT_EQ(f.get<std::string>(), "none"); continue; }
        ++named;
        ASSERT_EQ(f.size(), b.pop.size()) << key << ": one label per function";
        for (size_t i=0;i<f.size();++i)
        {
            EXPECT_EQ(f[i]["index"].get<long>(), (long)i);
            ASSERT_FALSE(f[i]["sites"].empty()) << key << " " << i;
            for (const auto& a : f[i]["sites"])    EXPECT_GE(a.get<long>(), 0) << key << " " << i << ": a centre off the run's sites";
            for (const auto& e : f[i]["elements"]) EXPECT_TRUE(elements.contains(e.get<std::string>())) << e.dump();
            EXPECT_GE(f[i]["l"].get<int>(), 0);
            EXPECT_TRUE(f[i].contains("exponents")) << key << " " << i << ": a Gaussian function names its primitives";
        }
    }
}

// ONE RESULT SCHEMA, ONE LEVEL IN (user rulings 2026-12-03, D-REPORT-TREE-REVIEW A1): Calculation::ReportResult -- the one writer every SCF
// path calls -- files the common keys under the caller's `scf` scope, never a `result` at the caller's own level.
namespace { struct ResultWriter : Calculation { using Calculation::ReportResult; }; }   // a test may reach the protected writer
TEST(CalculationFacade, EverySCFResultIsOneSchemaOneLevelIn)
{
    {
        qchem::report::Run run("result schema");
        qchem::EnergyBreakdown E;
        ResultWriter::ReportResult("schema", true, 7, 10.0, E, nullptr);
        qchem::report::Row row("geometryPoints");             // a path's own scope: the result nests in IT, not at the run
        ResultWriter::ReportResult("schema point", false, 3, 10.0, E, nullptr);
    }
    const auto* filed=FiledRun("result schema@");
    ASSERT_TRUE(filed);
    EXPECT_FALSE(filed->contains("result")) << "no run-root result";
    ASSERT_TRUE((*filed)["scf"].contains("result"));
    for (const char* k : {"converged","iterations","charge","Eelec","Etot"}) EXPECT_TRUE((*filed)["scf"]["result"].contains(k)) << k;
    EXPECT_EQ((*filed)["scf"]["result"]["iterations"].get<long>(), 7);
    const auto& point=(*filed)["geometryPoints"][0];
    EXPECT_FALSE(point.contains("result"));
    ASSERT_TRUE(point["scf"].contains("result")) << "the point's SCF files under the point's own scf";
    EXPECT_EQ(point["scf"]["result"]["iterations"].get<long>(), 3) << "the same key spelling on every path";
}

// A SMEARED RESULT FILES ITS ENERGIES beside Etot (OpenWork §3E): -TS, the internal energy E and the zero-width E(sigma->0) with its formula,
// all off the one breakdown (E = A - (-TS), E(sigma->0) = A - w(-TS)); an integer fill files none of them (its Etot IS E).
TEST(CalculationFacade, ASmearedResultFilesMinusTSTheInternalEnergyAndTheZeroWidthEnergy)
{
    {
        qchem::report::Run run("result smeared");
        qchem::EnergyBreakdown E;
        E.Add("Kinetic", 3.0, qchem::EnergyRole::Kinetic, 3.0);
        E.Add("Een",   -10.0, qchem::EnergyRole::Potential, -10.0);
        ResultWriter::ReportResult("integer", true, 7, 3.0, E, nullptr);
        qchem::report::Row row("stages");
        E.AddEntropy(-0.004, 0.5, "(E+A)/2");
        ResultWriter::ReportResult("smeared", true, 7, 3.0, E, nullptr);
    }
    const auto* filed=FiledRun("result smeared@");
    ASSERT_TRUE(filed);
    const auto& plain=(*filed)["scf"]["result"];
    for (const char* k : {"minusTS","Einternal","Esigma0","Esigma0Formula"}) EXPECT_FALSE(plain.contains(k)) << k << ": an integer fill's Etot is E";
    const auto& r=(*filed)["stages"][0]["scf"]["result"];
    EXPECT_DOUBLE_EQ(r["Etot"].get<double>(),      -7.004) << "Etot stays A";
    EXPECT_DOUBLE_EQ(r["minusTS"].get<double>(),   -0.004);
    EXPECT_DOUBLE_EQ(r["Einternal"].get<double>(), -7.0);
    EXPECT_DOUBLE_EQ(r["Esigma0"].get<double>(),   -7.002);
    EXPECT_EQ(r["Esigma0Formula"].get<std::string>(), "(E+A)/2");
}

// A FOLD FILES UNDER ITS BUILDER (D-REPORT-TREE-REVIEW A2): a molecule builds two XC meshes -- the SCF's (under its Hamiltonian) and the
// seed's δ fit -- and each announces "XC mesh".  At the run root the later (the seed's) overwrote the SCF's row; at the builder's cursor
// both rows survive, in different scopes, with their own point counts.
TEST(CalculationFacade, EachFoldFilesUnderTheBuilderThatMadeIt)
{
    {
        qchem::report::Run run("folds H2O");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .molecule={.basis="dzvp"}})).TakeValue();
        ASSERT_TRUE(calc->Converge());
    }
    std::vector<std::pair<std::string,long>> xc;   // (where, raw points) of every "XC mesh" row
    std::function<void(const qchem::report::json&, const std::string&)> walk=[&](const qchem::report::json& x, const std::string& at)
    {
        if (x.is_object())
            for (auto it=x.begin(); it!=x.end(); ++it)
            {
                if (it.key()=="folds" && it.value().is_array())
                    for (const auto& r : it.value()) if (r.value("site",std::string())=="XC mesh") xc.push_back({at, r["raw"].get<long>()});
                walk(it.value(), at+"/"+it.key());
            }
        else if (x.is_array()) for (size_t i=0;i<x.size();++i) walk(x[i], at+"["+std::to_string(i)+"]");
    };
    for (auto it=qchem::report::GlobalReport().begin(); it!=qchem::report::GlobalReport().end(); ++it)
        if (it.key().rfind("folds H2O",0)==0) walk(it.value(), it.key());
    ASSERT_GE(xc.size(), 2u) << "the SCF's mesh and the seed's each file their own XC-mesh fold row";
    std::set<std::string> where; std::set<long> raws;
    for (const auto& [w,r] : xc) { where.insert(w); raws.insert(r); }
    EXPECT_EQ(where.size(), xc.size()) << "each row in its own builder's scope, none overwriting another";
    EXPECT_GE(raws.size(), 2u) << "the two meshes keep their own point counts";
}

// A FIT BASIS FILES ITS OWN ELEMENTS INSIDE ITS ROW (D-REPORT-TREE-REVIEW B3): a term's fit (H2O's Gaussian v_xc fit) reads its file
// while it builds, and the element rows it announces land in its `fitbasis` row -- never beside it, where they read as the orbital basis's.
TEST(CalculationFacade, AFitBasisFilesItsElementsInsideItsOwnRow)
{
    {
        qchem::report::Run run("fit elements H2O");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .vxcFit=Hamiltonian::VxcFit::Auxiliary, .molecule={.basis="dzvp"}})).TakeValue();
        ASSERT_TRUE(calc->Converge());
    }
    size_t rows=0, withElements=0;
    std::function<void(const qchem::report::json&, const std::string&)> walk=[&](const qchem::report::json& x, const std::string& at)
    {
        if (x.is_object())
        {
            if (x.contains("fitbasis") && x["fitbasis"].is_array())
            {
                EXPECT_FALSE(x.contains("elements")) << at << ": a fit's element rows sit beside its fitbasis row";
                for (const auto& r : x["fitbasis"]) { ++rows; if (r.contains("elements")) ++withElements; }
            }
            for (auto it=x.begin(); it!=x.end(); ++it) walk(it.value(), at+"/"+it.key());
        }
        else if (x.is_array()) for (size_t i=0;i<x.size();++i) walk(x[i], at+"["+std::to_string(i)+"]");
    };
    for (auto it=qchem::report::GlobalReport().begin(); it!=qchem::report::GlobalReport().end(); ++it)
        if (it.key().rfind("fit elements H2O",0)==0) walk(it.value(), it.key());
    ASSERT_GT(rows, 0u) << "the run builds term fits";
    EXPECT_GT(withElements, 0u) << "a Gaussian fit files its own element rows inside its row";
}

// A MESH'S FOLD ROW NAMES ITS OWN MESH (lane G 2026-12-03): the radial atom's Hartree route builds its own mesh, and its δ fit announced it
// as "XC mesh" beside the real XC mesh's row.  The quadrature's builder names it (FoldedMesh::WithRole), so it files as "Hartree mesh".
TEST(CalculationFacade, TheHartreeRoutesMeshFilesUnderItsOwnName)
{
    {
        qchem::report::Run run("hartree mesh Ne");
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(10, 0, {.model=Model::LDA, .atom={.type=AtomType::Slater, .basisPool=BasisSetAccuracy::Low}})).TakeValue();
        ASSERT_TRUE(calc->Converge());
    }
    size_t hartree=0;
    std::function<void(const qchem::report::json&, const std::string&)> walk=[&](const qchem::report::json& x, const std::string& at)
    {
        if (x.is_object())
            for (auto it=x.begin(); it!=x.end(); ++it)
            {
                if (it.key()=="folds" && it.value().is_array() && at.find("/Vee_")!=std::string::npos)   // under the Coulomb term (its fitbasis row: B3; the section is its rule name, D4)
                    for (const auto& r : it.value()) { ++hartree; EXPECT_EQ(r.value("site",std::string()), "Hartree mesh") << at; }
                walk(it.value(), at+"/"+it.key());
            }
        else if (x.is_array()) for (size_t i=0;i<x.size();++i) walk(x[i], at+"["+std::to_string(i)+"]");
    };
    for (auto it=qchem::report::GlobalReport().begin(); it!=qchem::report::GlobalReport().end(); ++it)
        if (it.key().rfind("hartree mesh Ne",0)==0) walk(it.value(), it.key());
    EXPECT_GT(hartree, 0u) << "the Hartree term's mesh files its fold row";
}

TEST(CalculationFacade, EveryRowCarriesItsBasisUsageAndTheResultFilesTheLast)
{
    std::vector<SCFIterator::IterationRow> rows;
    {
        qchem::report::Run run("usage H2O");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .molecule={.basis="dzvp"}}),
                                               [&](const SCFIterator::IterationRow& r){ rows.push_back(r); }).TakeValue();
        ASSERT_TRUE(calc->Converge());
    }
    ASSERT_FALSE(rows.empty());
    for (const auto& r : rows)   // every row: the populations sum to the electrons, whatever the iterate
    {
        ASSERT_FALSE(r.usage.empty()) << "iteration " << r.iteration;
        double n=0.0; for (const auto& b : r.usage) for (size_t i=0;i<b.pop.size();++i) n+=b.pop[i];
        EXPECT_NEAR(n, 10.0, 1e-8) << "iteration " << r.iteration;
    }
    const auto* filed=FiledRun("usage H2O@");
    ASSERT_TRUE(filed);
    const auto* basis=FiledUsage(*filed);
    ASSERT_TRUE(basis);
    const auto& last=rows.back();
    size_t k=0;
    for (const auto& b : last.usage)   // scf.basisUsage.usage IS the last row's, at full precision, in block order
        for (size_t i=0;i<b.pop.size();++i,++k)
        {
            const auto& u=(*basis)["usage"][k];
            EXPECT_EQ(u["irrep"].get<std::string>(), b.irrep);
            EXPECT_EQ(u["index"].get<long>(), (long)i);
            EXPECT_EQ(u["pop"].get<double>(), b.pop[i]);
        }
    EXPECT_EQ(k, (*basis)["usage"].size());
    size_t named=0;
    ExpectFunctionsLabelTheUsage(FiledFunctions(*filed), last.usage, {"O","H"}, named);
    const auto& h=(*basis)["usageHistory"];
    EXPECT_EQ(h["every"].get<long>(), 1) << "a molecule is far below the history's cap";
    ASSERT_EQ(h["iterations"].size(), rows.size()) << "one history entry per row";
    for (size_t r=0;r<rows.size();++r)
    {
        EXPECT_EQ(h["iterations"][r].get<long>(), (long)rows[r].iteration);
        for (size_t b=0;b<rows[r].usage.size();++b)
            for (size_t i=0;i<rows[r].usage[b].pop.size();++i)
                EXPECT_NEAR(h["pop"][r][b][i].get<double>(), rows[r].usage[b].pop[i], 0.5e-4+1e-12) << "rounded to 1e-4";
    }
    const auto* result=FindKey(*filed, "xcRho");
    ASSERT_TRUE(result) << "the result files the last iterate's XC ρ";
    EXPECT_EQ((*result)["xcRho"].get<std::string>(), last.eb.charge.xcRho);
    EXPECT_FALSE(FindKey(*filed, "xcRhoRoutes")) << "the EmitAt sequence is gone";
}

//! A CRYSTAL's k-blocks fold into ONE usage block per spin, the size of the cell's basis: sum_k w_k P_k,i, the per-cell population.
// A SALC-blocked molecule names its SALCs (D-USAGE-LABELS): each from the AOs its column touches, so an H 1s SALC of H2O spans the
// orbit of BOTH H sites -- the label is the orbit, not one atom.
TEST(CalculationFacade, ASALCBlockedMoleculeNamesItsSALCsByTheirOrbit)
{
    std::vector<SCFIterator::IterationRow> rows;
    {
        qchem::report::Run run("usage H2O blocked");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .imposeSymmetry=true, .molecule={.basis="dzvp"}}),
                                               [&](const SCFIterator::IterationRow& r){ rows.push_back(r); }).TakeValue();
        ASSERT_TRUE(calc->Converge());
    }
    ASSERT_FALSE(rows.empty());
    ASSERT_GT(rows.back().usage.size(), 1u) << "imposed: one usage block per irrep";
    const auto* filed=FiledRun("usage H2O blocked@");
    ASSERT_TRUE(filed);
    ASSERT_TRUE(FiledUsage(*filed));
    const auto* functions=FiledFunctions(*filed);
    size_t named=0;
    ExpectFunctionsLabelTheUsage(functions, rows.back().usage, {"O","H"}, named);
    EXPECT_EQ(named, rows.back().usage.size()) << "every SALC block names its functions";
    bool anHOrbit=false;
    const auto& fns=*functions;
    for (auto it=fns.begin(); it!=fns.end(); ++it)
        if (it.value().is_array())
            for (const auto& row : it.value())
                if (row["sites"].size()==2u && row["elements"][0]=="H" && row["elements"][1]=="H") anHOrbit=true;
    EXPECT_TRUE(anHOrbit) << "an H SALC's label is the orbit of both H sites";
}

// An atom's radial blocks name their functions (D-USAGE-LABELS): each sits on the atom (site 0), with its block's l and its exponent.
TEST(CalculationFacade, AnAtomsRadialBlocksNameTheirFunctionsOnTheAtom)
{
    std::vector<SCFIterator::IterationRow> rows;
    {
        qchem::report::Run run("usage Ne");
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(10, 0, {.model=Model::HF, .atom={.type=AtomType::Slater, .basisPool=BasisSetAccuracy::Low}}),
                                           [&](const SCFIterator::IterationRow& r){ rows.push_back(r); }).TakeValue();
        ASSERT_TRUE(calc->Converge());
    }
    ASSERT_FALSE(rows.empty());
    const auto* filed=FiledRun("usage Ne@");
    ASSERT_TRUE(filed);
    ASSERT_TRUE(FiledUsage(*filed));
    const auto* functions=FiledFunctions(*filed);
    size_t named=0;
    ExpectFunctionsLabelTheUsage(functions, rows.back().usage, {"Ne"}, named);
    EXPECT_EQ(named, rows.back().usage.size()) << "every radial block names its functions";
}

// ONE BASIS WRITTEN TWO WAYS.  "SP" in a basis file is an s and a p contraction on one exponent, so a file that writes the two gives the same
// run: the same basis.functions (a p function of an SP contraction was filed as l = 0, with no name), rows that pair with scf.basisUsage,
// the same usage and the same energy.
TEST(CalculationFacade, AnSPContractionAndItsTwoPartsGiveTheSameTablesAndEnergy)
{
    const qchem::testsupport::ScratchDir scratch;
    auto written=[&](const std::string& name, bool together)
    {
        auto sp=[&](double e) {const std::string x=std::to_string(e);
                               return together ? " SP   1  1.00\n "+x+" 1.0 1.0\n" : " S   1  1.00\n "+x+" 1.0\n P   1  1.00\n "+x+" 1.0\n";};
        auto s =[&](double e) {return " S   1  1.00\n "+std::to_string(e)+" 1.0\n";};
        const auto path=scratch.Path()/(name+".bsd");
        std::ofstream(path) << "header\n!\nBASIS=\"UT: "<<name<<"\"\n H   0\n"<<s(4.0)<<s(0.8)<<sp(0.3)<<"****\n O   0\n"
                            << s(300.0)<<s(60.0)<<s(15.0)<<sp(4.0)<<sp(1.1)<<sp(0.35)<<"****\n";
        return path.string();
    };
    for (bool imposed : {false, true})
    {
        SCOPED_TRACE(imposed ? "imposed" : "free");
        std::vector<qchem::report::json> functions;
        std::vector<qchem::WaveFunction::BasisUsage> usage;
        std::vector<double> E;
        for (bool together : {true, false})
        {
            const std::string name=std::string(together ? "SP" : "S and P")+(imposed ? " imposed" : " free");
            std::vector<SCFIterator::IterationRow> rows;
            {
                qchem::report::Run run(name);
                auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"),
                              {.model=Model::HF, .imposeSymmetry=imposed, .molecule={.basis="dzvp", .basisFile=written(together ? "sp" : "s_p", together)}}),
                              [&](const SCFIterator::IterationRow& r) {rows.push_back(r);}).TakeValue();
                ASSERT_TRUE(calc->Converge());
                E.push_back(calc->Energy());
            }
            const auto* filed=FiledRun(name+"@");
            ASSERT_TRUE(filed);
            size_t named=0;
            if (!imposed) ExpectFunctionsLabelTheUsage(FiledFunctions(*filed), rows.back().usage, {"O","H"}, named);   // a symmetry function may mix l (-1)
            ASSERT_TRUE(FiledFunctions(*filed));
            functions.push_back(*FiledFunctions(*filed));
            usage.push_back(rows.back().usage);
        }
        EXPECT_EQ(functions[0], functions[1]);
        size_t p=0;
        for (const auto& block : functions[0]) for (const auto& f : block) if (f["l"]==1) p++;
        EXPECT_GT(p, 0u) << "no p function was filed";
        ASSERT_EQ(usage[0].size(), usage[1].size());
        for (size_t b=0;b<usage[0].size();b++)
        {
            EXPECT_EQ(usage[0][b].irrep, usage[1][b].irrep);
            ASSERT_EQ(usage[0][b].pop.size(), usage[1][b].pop.size());
            for (size_t i=0;i<usage[0][b].pop.size();i++) EXPECT_NEAR(usage[0][b].pop[i], usage[1][b].pop[i], 1e-6) << usage[0][b].irrep << " " << i;
        }
        EXPECT_NEAR(E[0], E[1], 1e-9);
    }
}

TEST(CalculationFacade, ACrystalsBasisUsageSumsItsKBlocksToTheCellsBasis)
{
    std::vector<SCFIterator::IterationRow> rows;
    {
        qchem::report::Run run("usage Si k222");
        RunOptions o; o.Nelec=8; o.solid.densityEcut=20.0; o.label="usage Si k222"; o.accuracy.eps=0.0;   // stated raster: no pilot
        auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(Lattice_3D(UnitCell(*Materials::Get("Si_diamond").cell), ivec3_t(2,2,2)),
                                                                {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o),
                                            [&](const SCFIterator::IterationRow& r){ rows.push_back(r); }).TakeValue();
        ASSERT_TRUE(calc->Converge());
    }
    ASSERT_FALSE(rows.empty());
    const auto& u=rows.back().usage;
    ASSERT_EQ(u.size(), 1u) << "an unpolarized crystal: one block, its k-blocks summed";
    EXPECT_EQ(u[0].irrep.rfind("Σk",0), 0u) << u[0].irrep;
    double n=0.0; for (size_t i=0;i<u[0].pop.size();++i) n+=u[0].pop[i];
    EXPECT_NEAR(n, 8.0, 1e-8) << "per cell: the k-weights sum to one";
    const auto* filed=FiledRun("usage Si k222@");
    ASSERT_TRUE(filed);
    ASSERT_TRUE(FiledUsage(*filed));
    const auto* functions=FiledFunctions(*filed);
    size_t named=0;
    ExpectFunctionsLabelTheUsage(functions, u, {"Si"}, named);
    EXPECT_EQ(named, 1u) << "the cell's Bloch functions are labelled once, as Σk (GPW blocks name their LMultiplets)";
    // The SCF's energy facts (a D-mixer's first-order E_T and its final gap) are the SCF's: under its scf, never the run root.
    size_t energyFacts=0;
    std::function<void(const qchem::report::json&, const std::string&)> walk=[&](const qchem::report::json& x, const std::string& at)
    {
        if (x.is_object())
            for (auto it=x.begin(); it!=x.end(); ++it)
            {
                if (it.key()=="energyPerIteration" || it.key()=="energyTaylorGap")
                    { ++energyFacts; EXPECT_TRUE(at.ends_with("/scf")) << it.key() << " at '" << at << "'"; }
                walk(it.value(), at+"/"+it.key());
            }
        else if (x.is_array()) for (size_t i=0;i<x.size();++i) walk(x[i], at+"["+std::to_string(i)+"]");
    };
    walk(*filed, "");
    EXPECT_EQ(energyFacts, 2u) << "Kerker/Pulay mixes D: the trace's E is E_T, and the final E_KS's gap is filed";
}

//! POLICY BasisUsageHistory: past its ~1 MB cap the history keeps every n-th row plus the last, n doubling, and says so.
TEST(CalculationFacade, TheBasisUsageHistoryKeepsEveryNthRowPlusTheLastPastItsCap)
{
    using H=policy::BasisUsageHistory;
    const size_t perRow=10000, nRows=101;   // 101 x 10^4 values x 8 bytes ~ 8 MB: thinned
    qchem::report::Run run("usage cap");
    H h;
    for (size_t it=1; it<=nRows; ++it)
    {
        SCFIterator::IterationRow r{it, {}, EnergyBreakdown{}, {{"s", rvec_t(perRow, 0.123456)}}};
        h.Add(r);
    }
    h.ReportThinning();
    { qchem::report::Scope usage("basisUsage"); h.File(); }
    const auto& doc=qchem::report::CurrentRunReport();
    const auto& hist=doc["basisUsage"]["usageHistory"];
    const long every=hist["every"].get<long>();
    EXPECT_GT(every, 1);
    EXPECT_EQ(every & (every-1), 0) << "the stride doubles";
    const auto& its=hist["iterations"];
    EXPECT_EQ(its.front().get<long>(), 1);
    EXPECT_EQ(its.back().get<long>(), (long)nRows) << "the last row always closes the history";
    for (size_t r=0;r+1<its.size();++r) EXPECT_EQ((its[r].get<long>()-1)%every, 0) << "every n-th, from the first";
    EXPECT_LE(double(its.size())*perRow*H::kBytesPerValue, H::kCapBytes+perRow*H::kBytesPerValue) << "under the cap, give or take the last";
    EXPECT_LE(hist.dump().size(), size_t(1.1*H::kCapBytes)) << "the estimate holds for the json itself";
    EXPECT_EQ(hist["pop"].back()[0][0].get<double>(), 0.1235) << "rounded to 1e-4";
    EXPECT_EQ(doc["basisUsage"]["usage"].size(), perRow) << "usage is the last row whole";
    ASSERT_TRUE(doc.contains("policy"));
    bool reported=false; for (const auto& p : doc["policy"]) reported|=p["name"]=="BasisUsageHistory";
    EXPECT_TRUE(reported) << "the policy reports itself when it fires";
}

// THE BLOCKED STEP IS BIT-IDENTICAL AT ANY THREAD COUNT (lane B stage c2).  The next-orbitals step diagonalises every block's F' in ONE
// Blocked_LASolver::SolveOrtho, threaded over blocks with each block in its own slot.  Water C2v, polarized HF, imposed symmetry: 4 irreps
// x 2 spins = 8 blocks, so at 4 workers the blocked solve (and the Fock loop before it) really does run threaded.  Every iterate's energy
// and [F,D], and the iteration count, must be the serial run's to the BIT: a reduction whose order followed the threads would show here.
TEST(BlockedSCFStep, ASymmetryBlockedPolarizedRunIsBitIdenticalAtOneAndFourThreads)
{
    struct Trace {std::vector<double> E, FD; double Etot=0;};
    auto runAt=[](int threads)
    {
        const ScopedWorkerThreads scope(threads);
        Trace t;
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"),
                      {.spin=SpinGroup::Polarized, .model=Model::HF, .imposeSymmetry=true, .molecule={.basis="dzvp"}}),
                      [&t](const SCFIterator::IterationRow& r){ t.E.push_back(r.ValueOf("Etotal").value()); t.FD.push_back(r.ValueOf("[F,D]").value()); }).TakeValue();
        (void)calc->Converge();
        EXPECT_TRUE(calc->IsConverged()) << threads << " threads";
        t.Etot=calc->Energy();
        return t;
    };
    const Trace serial=runAt(1), threaded=runAt(4);
    ASSERT_GT(serial.E.size(), 2u) << "an SCF of several steps";
    ASSERT_EQ(threaded.E.size(), serial.E.size()) << "the iteration count";
    for (size_t i=0;i<serial.E.size();i++)
    {
        EXPECT_EQ(std::bit_cast<std::uint64_t>(threaded.E [i]), std::bit_cast<std::uint64_t>(serial.E [i])) << "iterate " << i << " E";
        EXPECT_EQ(std::bit_cast<std::uint64_t>(threaded.FD[i]), std::bit_cast<std::uint64_t>(serial.FD[i])) << "iterate " << i << " [F,D]";
    }
    EXPECT_EQ(std::bit_cast<std::uint64_t>(threaded.Etot), std::bit_cast<std::uint64_t>(serial.Etot));
}

// A SAME-GEOMETRY WARM RESTORE STARTS THE LADDER ON ITS GDM RUNG (OpenWork §3H; the user's ruling of 2026-12-16, "(a)"; lane B).  A molecule's
// or an atom's restore at kT 0 whose atoms did not move -- exact, or WARM by a finer mesh -- arms the rung, as the solid's does; a restore
// after an atom moved stays on the Ladder's first rung.  Lane A's measured cases (~/Code/qchem6-runs/anchors/lane-a-3h/): H2O and the O2
// triplet, LDA/DZVP, saved on a 50/17 mesh and restored on 70/23; the O atom, LDA, radial 30 -> 120.  Armed, each ran GDM from iteration 2
// and converged in 3, 3 and 4 iterations (unarmed: DIIS at 2, then 3, 3 and 5).  THE CLAIM: GDM at iteration 2 within those budgets, landing
// on the cold answer at the restore's own mesh; and H2O with its O moved 0.02 bohr is NOT on GDM at iteration 2.
// POLICY RestoredOffDirectMinManifold ON A MOLECULE (OOD-SOLID V-FACADE-HOIST row 290, controller 2026-12-20: "a molecule (O2 Shared)
// restored onto the Ladder at kT 0 takes the cold recipe and files the row").  O2 singlet under LDA with the Shared fill: its pi_g* pair holds
// two electrons over four spin orbitals, so D' is not idempotent and GDM, armed by the same-geometry rule, cannot engage.  Restored warm
// (the mesh raised 50/17 -> 70/23) the Ladder retreats at iteration 1.  That row's DIIS rung computed no [F,D]; every other gate passes,
// so the iterator measures it at D_out (4e-5, over the gate: not converged -- before 2026-12-20 R2.7 THREW here), the watch stops the
// stage at that boundary, and a cold stage (Null) reaches the cold answer at the restore's own mesh (measured: 5 + 1 stopped iterations).
TEST(CalculationFacade, AWarmRestoredSharedFillOffGDMsManifoldGoesCold)
{
    using SCFAccelerators::Type;
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string file=scratch.File("offmanifold_o2.h5");
    auto opts=[](int nR, int L)
    {
        RunOptions o{.model=Model::LDA, .accelerator=Type::Ladder, .molecule={.basis="dzvp"}};
        o.multiplicity=1; o.scf.DegenerateLevels=SCFParams::DegenerateLevelFill::Shared;
        qcMesh::MeshParams m=kMolecularMeshDefault; m.nRadial=nR; m.angularDegree=L; o.quadratureMesh=m;
        o.accuracy.eps=0.0;   // the stated mesh, never climbed: the warm difference IS the mesh
        return o;
    };
    const Molecule o2=StructureData::GetMolecule("O2");
    { auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(o2, opts(50, 17))).TakeValue(); ASSERT_TRUE(calc->Converge()); calc->SaveState(file); }
    double Ecold=0.0;
    { auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(o2, opts(70, 23))).TakeValue(); ASSERT_TRUE(calc->Converge()); Ecold=calc->Energy(); }
    std::optional<report::json> filed;
    size_t stoppedAsked=0;   // the run's own answer (what rundeck's run summary files), beside the report's share below
    {
        report::Run run("off-manifold o2 shared restore");
        auto R=MoleculeCalculation::Restart(file, MoleculeSetup::Resolve(o2, opts(70, 23)));
        std::filesystem::remove(file);
        ASSERT_TRUE(R) << R.Error().details;
        ASSERT_TRUE((*R)->RestartedFrom() && !(*R)->RestartedFrom()->exact && !(*R)->RestartedFrom()->moved) << "a same-geometry WARM restore";
        ASSERT_TRUE((*R)->IsConverged());
        EXPECT_NEAR((*R)->Energy(), Ecold, 1e-8) << "the cold answer at the restore's own mesh";
        stoppedAsked=(*R)->StoppedStageIterations();
    }
    const auto& G=report::GlobalReport();
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind("off-manifold o2 shared restore",0)==0) filed=it.value();
    ASSERT_TRUE(filed);
    const auto rung=policy::Rows(*filed, "RestoredStartRung");
    ASSERT_FALSE(rung.empty());
    EXPECT_NE(rung.front()["decided"].get<std::string>().find("GDM rung"), std::string::npos) << "the same-geometry rule armed GDM";
    const auto cold=policy::Rows(*filed, "RestoredOffDirectMinManifold");
    ASSERT_EQ(cold.size(), 1u) << "the watch stopped the restored stage and started the cold recipe";
    EXPECT_NE(cold[0]["decided"].get<std::string>().find("COLD recipe"), std::string::npos);
    // ONE SHAPE FOR EVERY KIND (controller 2026-12-22, under the user's ruling (c) of 2026-12-17, "scf.result is THIS SCF's own in every
    // kind"): the stopped stage files its own result, then the cold stage, a full stage, files ITS own; the stopped stage's iterations are
    // a share of the run's total, never folded into the cold stage's result (as the solid has always filed them).
    ASSERT_TRUE(filed->contains("scfTotal") && filed->contains("scf") && (*filed)["scf"].contains("result"));
    const auto& total=(*filed)["scfTotal"];
    const long stopped=total.value("stoppedStageIterations", 0L);
    EXPECT_GE(stopped, 1L) << "the stopped stage's iterations are the run's: " << total.dump();
    EXPECT_TRUE((*filed)["scf"]["result"]["converged"].get<bool>()) << "the last result filed is the cold stage's";
    EXPECT_EQ(total["iterations"].get<long>(), (*filed)["scf"]["result"]["iterations"].get<long>()+stopped)
        << "the cold stage's result counts THIS SCF's own iterations: " << total.dump();
    EXPECT_EQ((long)stoppedAsked, stopped) << "the run summary's stopped share is the run's own, every kind (it was the solid's alone)";
}

TEST(CalculationFacade, ASameGeometryWarmRestoreStartsTheLadderOnItsGDMRung)
{
    using SCFAccelerators::Type;
    auto accelAt=[](const std::vector<SCFIterator::IterationRow>& rows, size_t it) -> std::string
    {
        for (const auto& r : rows)
            if (r.iteration==it)
                for (const auto& c : r.cells) if (c.title.find("acc")!=std::string::npos) return c.text;
        return "(no such iteration)";
    };
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    auto path=[&](const char* tag){ return scratch.File(std::string(tag)+".h5"); };
    auto water=[](double dz)
    {
        Molecule w;
        w.Insert(Site{8, Vector3D<double>(0.0, 0.0, dz)});
        w.Insert(Site{1, Vector3D<double>(0.0, 1.431, 1.107)});
        w.Insert(Site{1, Vector3D<double>(0.0, -1.431, 1.107)});
        return w;
    };
    auto molOpts=[](int mult, int nR, int L)
    {
        RunOptions o{.model=Model::LDA, .accelerator=Type::Ladder, .molecule={.basis="dzvp"}};
        o.multiplicity=mult;
        qcMesh::MeshParams m=kMolecularMeshDefault; m.nRadial=nR; m.angularDegree=L; o.quadratureMesh=m;
        o.accuracy.eps=0.0;   // the stated mesh, never climbed: the warm difference IS the mesh
        return o;
    };
    struct MolCase { const char* name; Molecule save, restore; int mult; size_t budget; bool onGDM; };
    const Molecule o2=StructureData::GetMolecule("O2");
    for (const MolCase& c : std::vector<MolCase>{{"H2O warm (mesh)", water(0.0), water(0.0), 1, 3, true},
                                                 {"O2 triplet warm (mesh)", o2, o2, 3, 3, true},
                                                 {"H2O moved O 0.02 bohr", water(0.0), water(0.02), 1, 6, false}})
    {
        const std::string file=path("warm_gdm_mol");
        { auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(c.save, molOpts(c.mult, 50, 17))).TakeValue(); ASSERT_TRUE(calc->Converge()) << c.name; calc->SaveState(file); }
        const int nR = c.onGDM ? 70 : 50, L = c.onGDM ? 23 : 17;
        double Ecold=0.0;
        { auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(c.restore, molOpts(c.mult, nR, L))).TakeValue(); ASSERT_TRUE(calc->Converge()) << c.name << " cold"; Ecold=calc->Energy(); }
        std::vector<SCFIterator::IterationRow> rows;
        auto R=MoleculeCalculation::Restart(file, MoleculeSetup::Resolve(c.restore, molOpts(c.mult, nR, L)), {}, [&rows](const SCFIterator::IterationRow& r){ rows.push_back(r); });
        std::filesystem::remove(file);
        ASSERT_TRUE(R) << c.name << ": " << R.Error().details;
        ASSERT_TRUE((*R)->RestartedFrom() && !(*R)->RestartedFrom()->exact) << c.name << ": a WARM start (the mesh or the geometry differs)";
        EXPECT_EQ((*R)->RestartedFrom()->moved, !c.onGDM) << c.name;
        ASSERT_TRUE((*R)->IsConverged()) << c.name;
        EXPECT_LE((*R)->IterationCount(), c.budget) << c.name;
        EXPECT_NEAR((*R)->Energy(), Ecold, 1e-8) << c.name << ": the cold answer at the restore's own mesh";
        if (c.onGDM) EXPECT_EQ(accelAt(rows, 2), "GDM") << c.name << ": a same-geometry warm restore runs GDM from iteration 2";
        else         EXPECT_NE(accelAt(rows, 2), "GDM") << c.name << ": a restore after an atom moved stays on the Ladder's first rung";
    }
    // THE ATOM: O (open-shell triplet), LDA, Gaussian pool; warm by its radial mesh.
    auto atomOpts=[](int nR)
    {
        RunOptions o{.model=Model::LDA, .accelerator=Type::Ladder, .atom={.type=AtomType::Gaussian}};
        qcMesh::MeshParams m=kAtomMeshDefault; m.nRadial=nR; o.quadratureMesh=m;
        o.accuracy.eps=0.0;
        return o;
    };
    const std::string file=path("warm_gdm_atom");
    { auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(8, 0, atomOpts(30))).TakeValue(); ASSERT_TRUE(calc->Converge()); calc->SaveState(file); }
    double Ecold=0.0;
    { auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(8, 0, atomOpts(120))).TakeValue(); ASSERT_TRUE(calc->Converge()); Ecold=calc->Energy(); }
    std::vector<SCFIterator::IterationRow> rows;
    auto R=AtomCalculation::Restart(file, AtomSetup::Resolve(8, 0, atomOpts(120)), {}, [&rows](const SCFIterator::IterationRow& r){ rows.push_back(r); });
    std::filesystem::remove(file);
    ASSERT_TRUE(R) << R.Error().details;
    ASSERT_TRUE((*R)->RestartedFrom() && !(*R)->RestartedFrom()->exact) << "the O atom: a WARM start (the radial mesh differs)";
    ASSERT_TRUE((*R)->IsConverged());
    EXPECT_LE((*R)->IterationCount(), 4u);
    EXPECT_NEAR((*R)->Energy(), Ecold, 1e-8) << "the O atom: the cold answer at the restore's own mesh";
    EXPECT_EQ(accelAt(rows, 2), "GDM") << "the O atom, radial 30 -> 120: a same-geometry warm restore runs GDM from iteration 2";
}

// EVERY STAGE'S GDM SEARCHES WITH L-BFGS x Joint, AND A STATED DIRECTION WINS (user rulings 2026-12-23 to 2027-01-02, "I agree with your lbfgs
// recomendation").  Read off the run's `accelerators` rows: what each accelerator was built with.  H2O LDA on the Ladder: cold (its state
// carries the L-BFGS pairs), restored at the same geometry, cold with PR-CG stated (its state carries none), and restored from that one.
namespace qchem::testsupport
{
//! "L-BFGS(8) x Joint" per GDM \a filed records being built (standalone, or a Ladder's rung; a pilot round's sits inside its own round).
//! SolidSession.C and SolidState.C read a run with it too.
std::vector<std::string> GDMDirectionsRun(const report::json& filed)
{
    std::vector<std::string> out;
    auto walk=[&](this auto&& self, const report::json& x) -> void
    {
        if (x.is_object() && x.contains("type") && x["type"]=="GDM" && x.contains("partition"))
            out.push_back(x.at("direction").get<std::string>()+" x "+x.at("partition").get<std::string>());
        if (x.is_structured()) for (const auto& y : x) self(y);
    };
    walk(filed);
    return out;
}
}
using qchem::testsupport::GDMDirectionsRun;
// A SMEARED, HALF-FILLED LEVEL KEEPS ITS ENTROPY ON GDM (lane A 2027-01-02).  An unpolarized level holding one electron of two is D' = P, which
// passes GDM's integer-occupation test at capacity 1, so GDM runs on a fill whose -TS is -kT ln 4.  The held fills dropped it: the run
// converged to the right density with the energy kT ln 4 too high.  The reference is the same run on DIIS, which never holds a fill.
TEST(CalculationFacade, ASmearedHalfFilledLevelKeepsItsEntropyOnGDM)
{
    using SCFAccelerators::Type;
    const double kT=0.005, minusTS=-kT*std::log(4.0);
    RunOptions o{.model=Model::LDA};
    o.scf.NMaxIter=100; o.scf.MinFD=1e-6; o.scf.SmearingkT=kT;
    auto energies=[&](Type accelerator, const std::string& runName)
    {
        o.accelerator=accelerator;
        qchem::report::Run run(runName);
        auto c=AtomCalculation::Prepare(AtomSetup::Resolve(5, 0, o)).TakeValue();   // B: 2p^1, unpolarized
        EXPECT_TRUE(c->Converge()) << runName;
        return std::pair{c->Energy(), c->EnergyTerms()["MinusTS"]};
    };
    const auto diis=energies(Type::DIIS, "B smeared DIIS");
    EXPECT_NEAR(diis.second, minusTS, 1e-7);
    for (const auto& [type, name] : {std::pair{Type::Ladder,"B smeared Ladder"}, std::pair{Type::GDM,"B smeared GDM"}})
    {
        const auto gdm=energies(type, name);
        EXPECT_FALSE(GDMDirectionsRun(*FiledRun(name)).empty()) << name << ": this gate is about a run that reaches GDM";
        EXPECT_NEAR(gdm.second, minusTS,    1e-7) << name;
        EXPECT_NEAR(gdm.first,  diis.first, 1e-7) << name;
    }
}
namespace { const std::string kLBFGSJoint="L-BFGS(8) x Joint"; }
TEST(CalculationFacade, EveryStagesGDMRunsLBFGSJointAndAStatedDirectionWins)
{
    using SCFAccelerators::Type;
    using GDMP=SCFAccelerators::GDMParams;
    qchem::testsupport::ScratchDir scratch;
    const std::string file=scratch.File("stage_gdm_direction.h5");
    Molecule w;
    w.Insert(Site{8, Vector3D<double>(0.0, 0.0, 0.0)});
    w.Insert(Site{1, Vector3D<double>(0.0, 1.431, 1.107)});
    w.Insert(Site{1, Vector3D<double>(0.0, -1.431, 1.107)});
    const RunOptions o{.model=Model::LDA, .accelerator=Type::Ladder, .molecule={.basis="dzvp"}};
    auto filedRow=[](const std::string& runName) -> std::string
    {
        std::optional<report::json> filed;
        const auto& G=report::GlobalReport();
        for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(runName,0)==0) filed=it.value();
        if (!filed) return "(no run filed)";
        const auto directions=GDMDirectionsRun(*filed);
        return directions.size()==1 ? directions.front() : "("+std::to_string(directions.size())+" GDMs built)";
    };
    {
        report::Run run("stage gdm direction cold");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(w, o)).TakeValue();
        ASSERT_TRUE(calc->Converge());
        calc->SaveState(file);
    }
    EXPECT_EQ(filedRow("stage gdm direction cold"), kLBFGSJoint);
    {
        report::Run run("stage gdm direction restored");
        auto R=MoleculeCalculation::Restart(file, MoleculeSetup::Resolve(w, o));
        ASSERT_TRUE(R) << R.Error().details;
        ASSERT_TRUE((*R)->IsConverged());
    }
    EXPECT_EQ(filedRow("stage gdm direction restored"), kLBFGSJoint);
    const std::string noHistory=scratch.File("stage_gdm_direction_prcg.h5");
    {
        AcceleratorOptions acc;
        acc.ladder.gdm.direction=GDMP::Direction::PolakRibiereCG;
        report::Run run("stage gdm direction stated");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(w, o, acc)).TakeValue();
        ASSERT_TRUE(calc->Converge());
        calc->SaveState(noHistory);
    }
    EXPECT_EQ(filedRow("stage gdm direction stated"), "PR-CG x Joint");
    {
        auto saved=ReadState(noHistory);
        ASSERT_TRUE(saved);
        ASSERT_FALSE(saved->gdmHistory.has_value()) << "a PR-CG run keeps no pairs, so its state carries no history";
        report::Run run("stage gdm direction restored without history");
        auto R=MoleculeCalculation::Restart(noHistory, MoleculeSetup::Resolve(w, o));
        ASSERT_TRUE(R) << R.Error().details;
        ASSERT_TRUE((*R)->IsConverged());
    }
    EXPECT_EQ(filedRow("stage gdm direction restored without history"), kLBFGSJoint);
}

// A PILOT ROUND IS ONE RULE IN EVERY KIND (user ruling 2026-12-26, "Yes, L-BFGS"; controller: "One rule in every kind"): on a stated Ladder
// the entry stage and every round the grid pilot re-converges build a GDM rung on L-BFGS x Joint (the solid's gate:
// SolidSession.APilotRoundRunsLBFGSByDefaultWithAndWithoutMOM), and no round is offered a saved history.
namespace
{
    void ExpectPilotRoundsRunLBFGSJoint(const std::string& runPrefix)
    {
        const auto* filed=FiledRun(runPrefix);
        ASSERT_TRUE(filed);
        ASSERT_TRUE((*filed)["scfTotal"].contains("pilotIterations")) << "the case must raise a grid, or it does not test the pilot";
        size_t reconverged=0;
        for (const auto& r : (*filed)["gridPilot"]["rounds"]) if (r.contains("scf") && r["scf"].contains("result")) ++reconverged;
        EXPECT_GT(reconverged, 0u);
        const auto directions=GDMDirectionsRun(*filed);
        EXPECT_EQ(directions.size(), 1+reconverged) << "the entry stage's GDM rung and one per re-converged round";
        for (const std::string& d : directions) EXPECT_EQ(d, kLBFGSJoint);
        EXPECT_TRUE(policy::Rows(*filed, "RestoredGDMHistory").empty()) << "nothing was restored";
    }
}
TEST(CalculationFacade, AMoleculesPilotRoundsRunLBFGSJoint)
{
    {
        report::Run run("pilot round direction molecule");
        const RunOptions o{.model=Model::LDA, .accuracy=AccuracyTarget(1e-8), .accelerator=SCFAccelerators::Type::Ladder, .molecule={.basis="dzvp"}};
        ASSERT_TRUE(MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), o)).TakeValue()->Converge());
    }
    ExpectPilotRoundsRunLBFGSJoint("pilot round direction molecule@");
}
TEST(CalculationFacade, AnAtomsPilotRoundsRunLBFGSJoint)
{
    {
        report::Run run("pilot round direction atom");
        const RunOptions o{.model=Model::LDA, .accuracy=AccuracyTarget(1e-8), .accelerator=SCFAccelerators::Type::Ladder,
                           .atom={.type=AtomType::Gaussian, .basisPool=BasisSetAccuracy::Low}};
        ASSERT_TRUE(AtomCalculation::Prepare(AtomSetup::Resolve(10, 0, o)).TakeValue()->Converge());
    }
    ExpectPilotRoundsRunLBFGSJoint("pilot round direction atom@");
}

// THE SAVED GDM HISTORY (OpenWork [G7], user rulings 2026-12-23 "Grid + small moves" and 2026-12-24 "Yes, use L-BFGS"): the warm
// restores above, on the DEFAULT direction.  The state file carries the producer's L-BFGS pairs (format 2.1) and policy
// RestoredGDMHistory KEEPS them for a changed grid or a move inside GDMHistoryPolicy's bound, so the restored stage runs L-BFGS starting
// with that curvature.  Without it L-BFGS took 8 (H2O moved) and 5 (the O atom) where PR-CG took 6 and 4 (lane A 2026-12-23, prototype).
// A move past the bound DROPS them, says so, and the stage's L-BFGS starts with none.  The comparison states PR-CG (which drops the history).
TEST(CalculationFacade, AWarmRestoreOnLBFGSStartsFromTheSavedGDMHistory)
{
    using SCFAccelerators::Type;
    using GDMP=SCFAccelerators::GDMParams;
    qchem::testsupport::ScratchDir scratch;
    auto water=[](double dz)
    {
        Molecule w;
        w.Insert(Site{8, Vector3D<double>(0.0, 0.0, dz)});
        w.Insert(Site{1, Vector3D<double>(0.0, 1.431, 1.107)});
        w.Insert(Site{1, Vector3D<double>(0.0, -1.431, 1.107)});
        return w;
    };
    auto molOpts=[](int mult, int nR, int L)
    {
        RunOptions o{.model=Model::LDA, .accelerator=Type::Ladder, .molecule={.basis="dzvp"}};
        o.multiplicity=mult;
        qcMesh::MeshParams m=kMolecularMeshDefault; m.nRadial=nR; m.angularDegree=L; o.quadratureMesh=m;
        o.accuracy.eps=0.0;
        return o;
    };
    AcceleratorOptions prcgStated; prcgStated.ladder.gdm.direction=GDMP::Direction::PolakRibiereCG;
    auto historyRow=[](const std::string& runName) -> std::string
    {
        std::optional<report::json> filed;
        const auto& G=report::GlobalReport();
        for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(runName,0)==0) filed=it.value();
        if (!filed) return "(no run filed)";
        const auto rows=policy::Rows(*filed, "RestoredGDMHistory");
        return rows.empty() ? "(no RestoredGDMHistory row)" : rows.front()["decided"].get<std::string>();
    };
    // Each case restores twice from one file: on a stated PR-CG (the comparison) and on the default (the claim: L-BFGS with the kept
    // history, or with none); a kept history must come in at or under PR-CG.  O2 imposed is the open-shell MULTI-BLOCK case: D2h irreps x two spins in one Joint space.
    struct MolCase { const char* name; Molecule save, restore; int mult; bool impose; bool sameGeometry; bool kept; };
    const Molecule o2=StructureData::GetMolecule("O2");
    for (const MolCase& c : std::vector<MolCase>{{"H2O warm (mesh)", water(0.0), water(0.0), 1, false, true, true},
                                                 {"O2 triplet warm (mesh)", o2, o2, 3, false, true, true},
                                                 {"O2 triplet imposed D2h warm (mesh)", o2, o2, 3, true, true, true},
                                                 {"H2O moved O 0.02 bohr", water(0.0), water(0.02), 1, false, false, true},
                                                 {"H2O moved O 0.3 bohr", water(0.0), water(0.3), 1, false, false, false}})
    {
        const std::string file=scratch.File("history_mol.h5");
        RunOptions so=molOpts(c.mult, 50, 17); so.imposeSymmetry=c.impose;
        { auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(c.save, so)).TakeValue(); ASSERT_TRUE(calc->Converge()) << c.name; calc->SaveState(file); }
        auto saved=ReadState(file);
        ASSERT_TRUE(saved) << c.name;
        ASSERT_TRUE(saved->gdmHistory && saved->gdmHistory->Pairs()>0) << c.name << ": the cold L-BFGS run's state carries its pairs";
        RunOptions ro = c.sameGeometry ? molOpts(c.mult, 70, 23) : molOpts(c.mult, 50, 17); ro.imposeSymmetry=c.impose;
        auto restore=[&](const AcceleratorOptions& acc, const std::string& run) -> size_t
        {
            report::Run r(run);
            auto R=MoleculeCalculation::Restart(file, MoleculeSetup::Resolve(c.restore, ro, acc));
            EXPECT_TRUE(R) << c.name << ": " << (R ? std::string() : R.Error().details);
            if (!R) return 0;
            EXPECT_TRUE((*R)->IsConverged()) << c.name;
            return (*R)->IterationCount();
        };
        const size_t prcg=restore(prcgStated, std::string("gdm history PR-CG ")+c.name);
        const std::string run=std::string("gdm history ")+c.name;
        const size_t iterations=restore({}, run);
        std::filesystem::remove(file);
        const std::string row=historyRow(run);
        EXPECT_EQ(row.rfind(c.kept ? "KEEP" : "DROP", 0), 0u) << c.name << ": " << row;
        const std::string statedRow=historyRow(std::string("gdm history PR-CG ")+c.name);
        if (c.kept) EXPECT_EQ(statedRow, "DROP: the restored stage's GDM is stated PR-CG") << c.name << ": a stated direction wins";
        if (c.kept) EXPECT_LE(iterations, prcg) << c.name << ": the carried history at or under PR-CG";
        std::cout << "[gdm history] " << c.name << ": PR-CG " << prcg << ", default " << iterations << " iterations, " << row << std::endl;
    }
    // THE ATOM: O (open-shell triplet), LDA, Gaussian pool; warm by its radial mesh 30 -> 120.
    auto atomOpts=[](int nR)
    {
        RunOptions o{.model=Model::LDA, .accelerator=Type::Ladder, .atom={.type=AtomType::Gaussian}};
        qcMesh::MeshParams m=kAtomMeshDefault; m.nRadial=nR; o.quadratureMesh=m;
        o.accuracy.eps=0.0;
        return o;
    };
    const std::string file=scratch.File("history_atom.h5");
    { auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(8, 0, atomOpts(30))).TakeValue(); ASSERT_TRUE(calc->Converge()); calc->SaveState(file); }
    size_t iterations=0;
    {
        report::Run r("gdm history O atom");
        auto R=AtomCalculation::Restart(file, AtomSetup::Resolve(8, 0, atomOpts(120)));
        ASSERT_TRUE(R) << R.Error().details;
        ASSERT_TRUE((*R)->IsConverged());
        iterations=(*R)->IterationCount();
    }
    std::filesystem::remove(file);
    const std::string row=historyRow("gdm history O atom");
    EXPECT_EQ(row.rfind("KEEP", 0), 0u) << row;
    EXPECT_LE(iterations, 4u) << "the O atom, radial 30 -> 120: the carried history meets PR-CG's warm budget";
    std::cout << "[gdm history] O atom radial 30->120: " << iterations << " iterations, " << row << std::endl;
}

// A PERBLOCK SAVER RESTORED WITH NOTHING STATED (controller review 2026-12-24): the saved pairs live in one space per block, the restored
// stage runs the recipe's Joint, so the spaces do not map.  Policy RestoredGDMHistory DROPS them at the restart (it judges the partition the
// stage WILL run, not only a stated one) and its L-BFGS starts with none; before, it KEPT them and the hand-over refused every
// PerBlock space, so L-BFGS started cold under rows that said it carried the saved curvature.  O2 triplet imposed D2h: irreps x two spins.
TEST(CalculationFacade, APerBlockSavedGDMHistoryRestoredWithNothingStatedIsDropped)
{
    using SCFAccelerators::Type;
    using GDMP=SCFAccelerators::GDMParams;
    qchem::testsupport::ScratchDir scratch;
    auto opts=[](int nR, int L)
    {
        RunOptions o{.model=Model::LDA, .accelerator=Type::Ladder, .molecule={.basis="dzvp"}};
        o.multiplicity=3; o.imposeSymmetry=true;
        qcMesh::MeshParams m=kMolecularMeshDefault; m.nRadial=nR; m.angularDegree=L; o.quadratureMesh=m;
        o.accuracy.eps=0.0;
        return o;
    };
    const Molecule o2=StructureData::GetMolecule("O2");
    const std::string file=scratch.File("history_perblock.h5");
    AcceleratorOptions perBlock; perBlock.ladder.gdm.partition=GDMP::Partition::PerBlock;
    {
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(o2, opts(50, 17), perBlock)).TakeValue();
        ASSERT_TRUE(calc->Converge());
        calc->SaveState(file);
    }
    auto saved=ReadState(file);
    ASSERT_TRUE(saved && saved->gdmHistory && saved->gdmHistory->Pairs()>0) << "the PerBlock L-BFGS saver carries its pairs";
    const std::string run="gdm history PerBlock saver, nothing stated";
    {
        report::Run r(run);
        auto R=MoleculeCalculation::Restart(file, MoleculeSetup::Resolve(o2, opts(70, 23)));
        ASSERT_TRUE(R) << R.Error().details;
        EXPECT_TRUE((*R)->IsConverged());
    }
    std::filesystem::remove(file);
    std::optional<report::json> filed;
    const auto& G=report::GlobalReport();
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(run,0)==0) filed=it.value();
    ASSERT_TRUE(filed);
    const auto history=policy::Rows(*filed, "RestoredGDMHistory");
    ASSERT_FALSE(history.empty());
    EXPECT_EQ(history.front()["decided"].get<std::string>(), "DROP: this stage's partition is not the saving run's");
    EXPECT_EQ(GDMDirectionsRun(*filed), std::vector<std::string>{kLBFGSJoint});
}

// A PREPARED RESTART ARMED AT kT 0, THEN A SMEARED CONVERGE (OpenWork §3H, lane B 2026-12-16).  An atom's or a molecule's PrepareRestart
// arms the Ladder's GDM rung at ITS params' kT (an exact resume at kT 0), and the first stage then runs on that prepared graph without
// comparing kT: through the C++ facade, PrepareRestart's default params ({}: kT 0) under a smeared setup, or a schedule whose stage 0 is
// smeared on the same accelerator.  (A deck arms at stage 0's own params; the GUI arms and converges on the setup's opts.scf.)  GDM must
// not minimise a smeared stage on integer occupations (the solid's 6 mHa, SolidState.LadderRestart_Smeared_StartsOnDIIS).  THE CLAIM: both
// routes land on the cold smeared answer.  Since the standing-graph rule (lane B 2026-12-16, APreparedGraphAtKT0DoesNotStandForASmearedStage)
// the armed graph does not run the smeared stage: it is rebuilt at the stage's kT, so the armed GDM rung (built, printed) never iterates and
// the Ladder never retreats.  (Before the rule the armed rung ran and the Ladder's occupation-manifold guard retreated it to DIIS at
// iteration 1, to the same answer.)
TEST(CalculationFacade, APreparedRestartArmedAtKT0ThenASmearedConvergeLandsOnTheSmearedAnswer)
{
    using SCFAccelerators::Type;
    auto setup=[](double kT, const std::string& save)
    {
        RunOptions o{.model=Model::LDA, .pp="gth-lda-valence", .accelerator=Type::Ladder, .saveStateTo=save, .molecule={.basis="dzvp"}};
        o.scf.SmearingkT=kT;
        return MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"), o);
    };
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const double kT=0.05;   // H2O's gap is ~0.25 Ha: at 0.05 the smeared answer lies 12.6 mHa below the integer one (measured)
    const std::string path=scratch.File("prepared_kt0.h5");
    double E0=0.0, Eref=0.0;
    { auto c=MoleculeCalculation::Prepare(setup(0.0, path)).TakeValue(); ASSERT_TRUE(c->Converge()); E0=c->Energy(); }
    { auto c=MoleculeCalculation::Prepare(setup(kT, "")).TakeValue(); ASSERT_TRUE(c->Converge()) << "the cold smeared reference"; Eref=c->Energy(); }
    ASSERT_GT(std::fabs(E0-Eref), 1e-3) << "the smearing must move the answer, or the gate below sees nothing";
    auto check=[&](const char* route, auto&& run)
    {
        testing::internal::CaptureStdout();
        auto [c, r]=run();
        const std::string out=testing::internal::GetCapturedStdout();
        ASSERT_TRUE(c) << route;
        ASSERT_TRUE(c->RestartedFrom() && c->RestartedFrom()->exact) << route << ": the kT 0 state at kT 0 params is an exact resume (the rung arms)";
        ASSERT_TRUE(r) << route << ": the smeared stage must converge";
        EXPECT_NEAR(r->Energy(), Eref, 1e-8) << route << ": the cold smeared answer, not the integer one (" << E0 << ")";
        EXPECT_EQ(out.find("ladder RETREAT"), std::string::npos) << route << ": the graph armed at kT 0 ran the smeared stage (the standing-graph "
                                                                     "rule rebuilds it at the stage's kT, so GDM never starts on it)";
    };
    check("PrepareRestart's default params, then the setup's smeared Converge", [&]
    {
        auto R=MoleculeCalculation::PrepareRestart(path, setup(kT, ""));
        std::unique_ptr<MoleculeCalculation> c=R ? R.TakeValue() : nullptr;
        std::optional<Outcome<MoleculeCalculation::Converged, SCFFailure>> r;
        if (c) r.emplace(c->Converge());
        return std::pair{std::move(c), r ? *r : Outcome<MoleculeCalculation::Converged, SCFFailure>::Fail(SCFFailure{})};
    });
    check("PrepareRestart at kT 0, then a schedule whose stage 0 is smeared", [&]
    {
        auto R=MoleculeCalculation::PrepareRestart(path, setup(0.0, ""), SCFParams{});
        std::unique_ptr<MoleculeCalculation> c=R ? R.TakeValue() : nullptr;
        std::optional<Outcome<MoleculeCalculation::Converged, SCFFailure>> r;
        if (c)
        {
            SCFStage st; st.params=setup(0.0, "")->opts.scf; st.params.SmearingkT=kT; st.accelerator=Type::Ladder;
            r.emplace(c->Converge(std::vector<SCFStage>{st}));
        }
        return std::pair{std::move(c), r ? *r : Outcome<MoleculeCalculation::Converged, SCFFailure>::Fail(SCFFailure{})};
    });
    std::filesystem::remove(path);
}

// THE STANDING-GRAPH RULE (OOD-SOLID V-CALC-IMP step E open item (2), lane B 2026-12-16; CalculationImp::GraphStandsFor, every kind): a
// graph stands for ONE stage -- its accelerator, recipe and the kT its build read -- until it iterates.  A molecule's PrepareRestart at
// kT 0 arms the Ladder's GDM rung; a schedule whose stage 0 is SMEARED must not run on that graph (until this rule it did, and the Ladder's
// occupation guard retreated GDM to DIIS at iteration 1): it rebuilds from the same restored start at the stage's own kT.  Seen as the
// accelerators the run files (one `accelerators` row per accelerator built) and the absence of the retreat.  The control: the same restore
// with a kT 0 stage 0 runs on the armed graph (one accelerator), so the count can tell the two apart.
TEST(CalculationFacade, APreparedGraphAtKT0DoesNotStandForASmearedStage)
{
    using SCFAccelerators::Type;
    auto setup=[](const std::string& save)
    {
        RunOptions o{.model=Model::LDA, .pp="gth-lda-valence", .accelerator=Type::Ladder, .saveStateTo=save, .molecule={.basis="dzvp"}};
        return MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"), o);
    };
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("standing_kt0.h5");
    { auto c=MoleculeCalculation::Prepare(setup(path)).TakeValue(); ASSERT_TRUE(c->Converge()); }
    // Every accelerator a filed run built, wherever its `accelerators` row sits.
    std::function<size_t(const report::json&)> built=[&](const report::json& j) -> size_t
    {
        size_t n=0;
        if (j.is_object())
            for (auto it=j.begin(); it!=j.end(); ++it) n += it.key()=="accelerators" && it->is_array() ? it->size() : built(*it);
        else if (j.is_array()) for (const auto& e : j) n+=built(e);
        return n;
    };
    struct Seen { size_t accelerators=0; bool retreat=false, converged=false, exact=false; };
    auto run=[&](double kT, const std::string& id)
    {
        Seen s;
        report::Run filed(id);
        testing::internal::CaptureStdout();
        auto R=MoleculeCalculation::PrepareRestart(path, setup(""), SCFParams{});   // armed at kT 0: an exact resume on the Ladder's GDM rung
        if (R)
        {
            s.exact=(*R)->RestartedFrom() && (*R)->RestartedFrom()->exact;
            SCFStage st; st.params=setup("")->opts.scf; st.params.SmearingkT=kT; st.accelerator=Type::Ladder;
            s.converged=bool((*R)->Converge(std::vector<SCFStage>{st}));
        }
        const std::string out=testing::internal::GetCapturedStdout();
        s.retreat=out.find("ladder RETREAT")!=std::string::npos;
        s.accelerators=built(report::CurrentRunReport());
        return s;
    };
    const Seen same=run(0.0, "standing graph, kT 0 stage");
    const Seen smeared=run(0.05, "standing graph, smeared stage");
    std::filesystem::remove(path);
    ASSERT_TRUE(same.exact && smeared.exact) << "the kT 0 state at kT 0 params is an exact resume (the rung arms)";
    ASSERT_TRUE(same.converged && smeared.converged);
    EXPECT_EQ(same.accelerators, 1u) << "a kT 0 stage 0: the armed graph stands for it, nothing is rebuilt";
    EXPECT_EQ(smeared.accelerators, 2u) << "a smeared stage 0: the graph armed at kT 0 must NOT stand for it -- rebuilt from the restored start";
    EXPECT_FALSE(smeared.retreat) << "the rebuilt stage starts at its own kT: GDM never starts, so the Ladder never retreats";
}

//! THE nnW COLUMN ON A MOLECULE (lane S 2026-12-19; controller, the user's "no odd man out across kinds": a diffuse molecular basis has the
//! same near-null overlap problem as a solid's).  H2O on dzvp with a second hydrogen s exponent 0.1525 beside its 0.15411: two near-copies,
//! so S gets a direction near 2e-5, under policy NearNullTrace's level, and every row carries an nnW cell, a weight in [0, 1].  The shipped
//! dzvp has no direction under the level, so its rows carry none.
TEST(CalculationFacade, AMoleculeWithANearNullOverlapDirectionShowsTheNnWColumn)
{
    namespace fs=std::filesystem;
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_UT_nnW");
    fs::remove_all(dir); fs::create_directories(dir);
    const fs::path diffuse=dir/"dzvp_nearcopy.bsd";
    {
        std::ifstream in(BasisSet::Gaussian::BasisFile("dzvp.bsd")); std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        const std::string from="       0.15411000      1.00000000\n";
        const size_t at=text.find(from);
        ASSERT_NE(at, std::string::npos) << "dzvp.bsd's hydrogen diffuse s Contraction moved: update this test";
        text.insert(at+from.size(), " S   1  1.00\n       0.15250000      1.00000000\n");
        std::ofstream(diffuse) << text;
    }
    auto rowsOf=[](const RunOptions& o)
    {
        std::vector<SCFIterator::IterationRow> rows;
        auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), o), [&rows](const SCFIterator::IterationRow& r){rows.push_back(r);}).TakeValue();
        (void)c->Converge();
        EXPECT_TRUE(c->IsConverged());
        return rows;
    };
    auto hasNnW=[](const SCFIterator::IterationRow& r){return std::ranges::any_of(r.cells, [](const auto& c){return c.title=="nnW";});};
    const auto near=rowsOf({.model=Model::HF, .molecule={.basis="dzvp", .basisFile=diffuse.string()}});
    ASSERT_FALSE(near.empty());
    for (const auto& r : near)
    {
        ASSERT_TRUE(hasNnW(r)) << "iteration " << r.iteration << ": a basis with a near-null direction shows the nnW column";
        const double w=r.ValueOf("nnW").value();
        EXPECT_TRUE(w>=0.0 && w<=1.0+1e-12) << "iteration " << r.iteration << ": nnW " << w << " is a weight";
    }
    const auto plain=rowsOf({.model=Model::HF, .molecule={.basis="dzvp"}});
    ASSERT_FALSE(plain.empty());
    for (const auto& r : plain) EXPECT_FALSE(hasNnW(r)) << "iteration " << r.iteration << ": dzvp has no direction under the near-null level";
    fs::remove_all(dir);
}

// THE PRECISION FLOOR KEEPS WHAT THE GAP RULE THREW AWAY (policy OrthoDropFloor; user 2026-12-19: "I agree Precision floor 1e-8, keep gap
// rule as expert option").  H2O HF on dzvp plus a 1 % near-copy of H's diffuse s (overlap eigenvalues to ~6e-6): the old 30x gap rule, the
// library's Auto until 2026-12-19, dropped 2 modes there and cost 1.1 mHa (lane S's probe: -76.022902 against -76.024008), a conditioning
// (1e5) double precision holds.  Now the default keeps every function (Auto finds nothing under 1e-8: plain Cholesky, so a stated
// Cholesky gives the same bits), and the gap rule, stated as the expert key, still drops them and lands ~1.1 mHa higher.  The row says
// which rule ran, the floor, the drops and the kept block's actual lambda_min.
TEST(CalculationFacade, ThePrecisionFloorKeepsANearCopyTheGapRuleDropped)
{
    namespace fs=std::filesystem;
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_UT_orthoFloor");
    fs::remove_all(dir); fs::create_directories(dir);
    const fs::path diffuse=dir/"dzvp_nearcopy.bsd";
    {
        std::ifstream in(BasisSet::Gaussian::BasisFile("dzvp.bsd")); std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        const std::string from="       0.15411000      1.00000000\n";
        const size_t at=text.find(from);
        ASSERT_NE(at, std::string::npos) << "dzvp.bsd's hydrogen diffuse s Contraction moved: update this test";
        text.insert(at+from.size(), " S   1  1.00\n       0.15250000      1.00000000\n");
        std::ofstream(diffuse) << text;
    }
    struct Out {double E; qchem::report::json row;};
    auto run=[&](const std::string& name, RunOptions o)
    {
        o.model=Model::HF; o.molecule={.basis="dzvp", .basisFile=diffuse.string()};
        double E=0.0;
        {
            qchem::report::Run r(name);
            auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), o)).TakeValue();
            (void)c->Converge();
            EXPECT_TRUE(c->IsConverged()) << name;
            E=c->Energy();
        }
        const auto* filed=FiledRun(name+"@");
        EXPECT_NE(filed, nullptr) << name;
        const auto rows=filed ? qchem::policy::Rows(*filed, "OrthoDropFloor") : std::vector<qchem::report::json>{};
        EXPECT_FALSE(rows.empty()) << name << ": the frames file their floor";
        return Out{E, rows.empty() ? qchem::report::json() : rows.back()};
    };
    const Out def=run("orthoFloor default", {});
    const Out chol=run("orthoFloor Cholesky", {.ortho=qchem::Cholesky});
    const Out gap=run("orthoFloor gap rule", {.orthoGapRule=policy::OrthoGapRule{}});
    ASSERT_TRUE(def.row.is_object() && gap.row.is_object());
    EXPECT_EQ(def.row["detail"]["rule"], "precision floor") << def.row.dump(1);
    EXPECT_EQ(def.row["detail"]["droppedModes"], 0) << "the precision floor keeps the near-copy";
    EXPECT_GT(def.row["detail"]["keptLambdaMin"].get<double>(), policy::kOrthoPrecisionFloor) << "the kept block honours the floor";
    EXPECT_LT(def.row["detail"]["keptLambdaMin"].get<double>(), 1e-4) << "and the near-copy's mode is among what it keeps";
    EXPECT_EQ(gap.row["detail"]["rule"], "gap rule (expert)") << gap.row.dump(1);
    EXPECT_EQ(gap.row["detail"]["droppedModes"], 2) << "the gap rule drops the near-copy's 2 modes";
    EXPECT_NEAR(def.E, chol.E, 1e-10) << "Auto with nothing under its floor IS plain Cholesky";
    EXPECT_NEAR(gap.E-def.E, 1.106e-3, 2e-5) << "what the gap rule's drop costs (MEASURED 2026-12-19: 1.106 mHa)";
    fs::remove_all(dir);
}

// THE 'n' FLAG ON A REAL SCF TRACE (OpenWork §3 row 218, remainder (1); controller 2026-12-19, option B).
// ⚠ A CONTRIVED NEAR-NULL, NOT A PHYSICS CASE: two H nuclei 0.05 bohr apart, each carrying only s exponents 0.01 and 0.05, with an
// excitation held by the stated fill.  Nothing physical is claimed for this "H2"; it exists because no suite case parks a hole level in
// the near-null space (the natural one is LiCoO2 TZV2P with the derived routing stated at 1.47e-4, a cloud-only state: the row's (A)).
// How it gets there: in D2h the Ag block holds the SUMS of the two sites' functions (well conditioned) and the B1u block only their
// DIFFERENCES, phi(r-d/2) - phi(r+d/2) ~ d dphi/dz: smooth p-like functions whose overlap eigenvalues are ~ alpha d^2/2 (9.1e-6 and
// 6.6e-5 here), both under the trace's 1e-4 level and with no clean gap between them, so a molecule's Auto ortho KEEPS them.  (A lone
// near-duplicate pair on one centre does not work: its mode sits >30x under the rest of its block and Auto drops it, so no level lives
// there.  At 0.008 bohr the molecular SALC build segfaults: its own OpenWork row.)  Every B1u level then weighs 1 in the near-null space.
// The fill holds sigma_u up OCCUPIED above an EMPTY sigma_g up: a non-aufbau iterate whose hole lives in the near-null space, the shape of
// the TZV2P failure.  Measured: nnW 1.0 'n' on all 6 iterations.
TEST(CalculationFacade, AHoleLevelHeldInTheNearNullDirectionsFlagsN)
{
    namespace fs=std::filesystem;
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_UT_nnWn");
    fs::remove_all(dir); fs::create_directories(dir);
    const fs::path basis=dir/"h_two_s.bsd";
    std::ofstream(basis) << "H two s (contrived: CalculationFacade.AHoleLevelHeldInTheNearNullDirectionsFlagsN)\nKIND all-electron\n\n!\n"
                            "BASIS=\"H two s\"\n H   0\n S   1  1.00\n       0.01000000      1.00000000\n"
                            " S   1  1.00\n       0.05000000      1.00000000\n ****\n";
    Molecule h2;
    h2.Insert(Site{1, rvec3_t(0,0, 0.025)});
    h2.Insert(Site{1, rvec3_t(0,0,-0.025)});
    RunOptions o{.multiplicity=1, .spin=SpinGroup::Polarized, .model=Model::HF, .molecule={.basis="h-two-s", .basisFile=basis.string()}};
    o.imposeSymmetry=true;
    o.occupations={{"Ag",0,1}, {"B1u",1,0}};   // sigma_u up OCCUPIED above an empty sigma_g up: the held excitation
    std::vector<SCFIterator::IterationRow> rows;
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2, o), [&rows](const SCFIterator::IterationRow& r){rows.push_back(r);}).TakeValue();
    (void)c->Converge();
    EXPECT_TRUE(c->IsConverged());
    ASSERT_FALSE(rows.empty());
    for (const auto& r : rows)
    {
        const auto cell=std::ranges::find_if(r.cells, [](const auto& x){return x.title=="nnW";});
        ASSERT_NE(cell, r.cells.end()) << "iteration " << r.iteration << ": the B1u block is all near-null directions";
        EXPECT_GT(cell->value, 0.5)    << "iteration " << r.iteration << ": the occupied sigma_u hole lives in the near-null space";
        EXPECT_LE(cell->value, 1.0+1e-12);
        EXPECT_TRUE(cell->text.ends_with("n")) << "iteration " << r.iteration << ": a hole level in the near-null space flags 'n': '" << cell->text << "'";
    }
    fs::remove_all(dir);
}

// THE SALC SEGFAULT AT 0.008 BOHR, end to end (lane S 2026-12-19; the reader's own gate is Gaussian94Reader.TwoSitesCloserThanThe
// RadialMatchEachKeepTheirContractions).  The same contrived pair at 0.008 bohr apart with s 0.4 and 2.0: the basis reader dropped the second
// H's functions (GaussianRF's 0.01-bohr centre match, scanned over every site), and the imposed run's SALC build dereferenced a null image
// in Release.  Now both sites keep their basis and the run converges.
// ⚠ Its energy is no anchor: S's smallest eigenvalue is 9.4e-6, and roundoff in the integrals alone scatters E by 7e-7 Ha; the pair above scatters by 1e-8 (doc/Records/ModuleReview_qcMath.md).
TEST(CalculationFacade, TwoSitesCloserThanTheRadialMatchBuildAWholeImposedBasis)
{
    namespace fs=std::filesystem;
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_UT_closeH");
    fs::remove_all(dir); fs::create_directories(dir);
    const fs::path basis=dir/"h_two_s.bsd";
    std::ofstream(basis) << "H two s (contrived: CalculationFacade.TwoSitesCloserThanTheRadialMatchBuildAWholeImposedBasis)\nKIND all-electron\n\n!\n"
                            "BASIS=\"H two s\"\n H   0\n S   1  1.00\n       0.40000000      1.00000000\n"
                            " S   1  1.00\n       2.00000000      1.00000000\n ****\n";
    Molecule h2;
    h2.Insert(Site{1, rvec3_t(0,0, 0.004)});
    h2.Insert(Site{1, rvec3_t(0,0,-0.004)});
    RunOptions o{.multiplicity=3, .model=Model::HF, .molecule={.basis="h-two-s", .basisFile=basis.string()}};
    o.imposeSymmetry=true;
    o.occupations={{"Ag",1,0}, {"B1u",1,0}};
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2, o)).TakeValue();
    (void)c->Converge();
    EXPECT_TRUE(c->IsConverged());
    fs::remove_all(dir);
}
