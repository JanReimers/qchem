// File: UnitTests/M_Calculation.C  Tests for the qchem::MoleculeCalculation front-door facade.
//
// The facade is meant to BE the production recipe -- so its job here is to reproduce, through the
// public front door alone, the converged HF/dzvp water energy that M_HF_U checks via the QchemTester
// scaffold.  Same geometry, same basis, same anchor.  Also a quick smoke of the ScalarFunction
// sampling surface (Density/HOMO/Orbital), the win the API-ergonomics review highlighted.
#include "gtest/gtest.h"
#include <set>
#include <cmath>
#include <filesystem>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include <cstdio>      // sscanf: the GDM trace lines (DZVP_Si repick gate)
#include <sstream>

import qchem.MoleculeCalculation;
import qchem.AtomCalculation;     // a molecule state offered to an atom run (refused by kind)
import qchem.SCFIterator;         // IterationRow (a restart's iterates)
import qchem.SCFParams;
import qchem.ChargeDensity.Seed;   // SeedStrategy (HF from a SAD seed)
import qchem.StructureData;        // GetMolecule("H2O") -- the shared water geometry (D-MAKEWATER)
import qchem.Structure;
import qchem.Types;        // Vector3D
import qchem.Reporting;    // report:: -- the run report the facade emits (scf section)
import qchem.Hamiltonian.Types;   // CoulombRoute / CoulombFit (the δ-fit sharing gate)
import qchem.Mesh;                // qcMesh::MeshParams
import qchem.Diagnostics;         // Diagnostics::Scoped (the GDM trace, DZVP_Si repick gate)
import qchem.Policy;               // policy::Rows (the MinimumCheck row)
import qchem.MinimumCheckPolicy;   // kSaddleDirectionRatio
import qchem.SCFCap;               // BoundedSCF
import qchem.Tests.MoleculeHarness;   // MakeBoron, MakeO2Along, ExpectO2SharedFromBothSeeds, Iterates
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)
using namespace qchem;
using namespace qchem::tests;

using qchem::MoleculeCalculation;

// Regression anchor: the converged HF/dzvp total energy (-76.022903; PySCF agrees, scripts/pyscf_molecule_oracle.py).  The exact
// duplicate M_HF_U.Water was deleted when molecules entered the test grammar (2026-11-29).
TEST(DZVP_H2O, HF_Anchor)
{
    Molecule water = qchem::StructureData::GetMolecule("H2O");
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();            // Setup -> Prepare -> Converge

    const double E_ref = -76.022903;
    EXPECT_LT(std::fabs((E_ref - calc->Energy()) / E_ref), 1e-5);
    EXPECT_GT(calc->IterationCount(), 0u);
}

// The scf run-report SCHEMA CHECK (RunReportPlan step 1).  The provider (MoleculeCalculation::Converge)
// builds the `scf` section json directly; here we drive one Converge and assert the emitted shape --
// this is the typo-catcher that replaces the compile-time key-safety we traded for "the report IS json".
TEST(DZVP_H2O, HF_ReportsItsScfSchema)
{
    Molecule water = qchem::StructureData::GetMolecule("H2O");
    { report::Run run(water.ID()); auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge(); }   // the test opens the run (user ruling D, 2026-11-02); Converge files scf into it

    // Find this run's scf section (the run key carries a timestamp, so scan for it).
    const report::json* scf = nullptr;
    const report::json& all = report::GlobalReport();
    for (auto it = all.begin(); it != all.end(); ++it)
        if (it.value().contains("scf")) scf = &it.value()["scf"];
    ASSERT_NE(scf, nullptr) << "no run emitted an scf section";

    ASSERT_TRUE(scf->contains("standard"));
    ASSERT_TRUE(scf->contains("advanced"));
    const report::json& std_ = (*scf)["standard"];
    for (const char* k : { "nMaxIter", "minDrho", "minDFD", "minDE", "minFD",
                           "mixer", "kerkerG0", "accelerator", "smearingkT" })
        EXPECT_TRUE(std_.contains(k)) << "scf.standard missing key: " << k;
    EXPECT_EQ(std_["accelerator"].get<std::string>(), "DIIS");   // facade default
    EXPECT_EQ(std_["mixer"].get<std::string>(), "Lin");          // no Kerker/Pulay by default

    const report::json& adv = (*scf)["advanced"];
    for (const char* k : { "pulayDepth", "pulayStart", "useMOM", "momStartIter", "momSmearPenalty" })
        EXPECT_TRUE(adv.contains(k)) << "scf.advanced missing key: " << k;
    ASSERT_TRUE(adv.contains("guard"));
    EXPECT_TRUE(adv["guard"].contains("holePersistence"));
    EXPECT_TRUE(adv["guard"].contains("maxReleases"));
}

// The basis run-report SCHEMA CHECK (RunReportPlan step 2).  This is the cross-layer / cursor path:
// the orchestrator stamps the scalars, while basis.perIrrep is filled by the LASolver's conditioning
// write five layers down (MakeIrrepWFs owns the row).  Symmetry ON so C2v water yields several irreps
// -> perIrrep is a genuine multi-row table, and each row must carry the LASolver-supplied conditioning.
TEST(DZVP_H2O, HF_Imp_ReportsItsBasisSchema)
{
    report::ClearGlobal();                                // isolate: only this test's run(s) remain
    { report::Run run("H2O"); auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .imposeSymmetry=true, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge(); }

    const report::json& all = report::GlobalReport();
    const report::json* basis = nullptr;
    for (auto it = all.begin(); it != all.end(); ++it)
        if (it.value().contains("basis")) basis = &it.value()["basis"];
    ASSERT_NE(basis, nullptr) << "no run emitted a basis section";

    EXPECT_EQ((*basis)["name"].get<std::string>(), "dzvp");
    EXPECT_EQ((*basis)["engine"].get<std::string>(), "libcint");
    EXPECT_EQ((*basis)["angular"].get<std::string>(), "cartesian");
    EXPECT_GT((*basis)["nFunctions"].get<int>(), 0);

    ASSERT_TRUE(basis->contains("perIrrep"));
    ASSERT_TRUE((*basis)["perIrrep"].is_array());
    EXPECT_GE((*basis)["perIrrep"].size(), 2u) << "C2v water should split into several irreps";
    for (const report::json& row : (*basis)["perIrrep"])
        for (const char* k : { "irrep", "nFunctions", "lambdaMin", "lambdaMax", "cond" })
            EXPECT_TRUE(row.contains(k)) << "perIrrep row missing key: " << k;   // cond came from the LASolver

    // basis.elements: the file's Contractions per element, filed by the reader as it builds (OpenWork "The basis report has nFunctions per
    // irrep but no shells per element", lane B 2026-11-18) -- one row per element, even through the SALC route, and the rows' functions
    // times atoms are the basis.
    ASSERT_TRUE(basis->contains("elements") && (*basis)["elements"].is_array()) << "no basis.elements rows";
    long total=0;
    std::set<long> seen;
    for (const report::json& row : (*basis)["elements"])
    {
        for (const char* k : { "element", "Z", "atoms", "contractions", "nFunctions" })
            EXPECT_TRUE(row.contains(k)) << "elements row missing key: " << k;
        EXPECT_TRUE(seen.insert(row["Z"].get<long>()).second) << "two rows for one element: " << row.dump();
        total+=row["atoms"].get<long>()*row["nFunctions"].get<long>();
    }
    EXPECT_EQ(total, (*basis)["nFunctions"].get<long>()) << "the elements rows do not add up to the basis";
}

// The cache run-report SCHEMA CHECK (doc/IntegralCacheOwnershipPlan.md S6).  There is no process-wide cache to snapshot: every owner-held
// table reports its OWN bytes as it is filled, under `cache` at whatever scope its caller had open (the run-report rule: the callee writes one
// level in, as it runs).  So the check walks the run's tree for every `cache` object and requires, for HF over dzvp: the ERI4 Coulomb and
// exchange bytes, the overlap and the primitive store's growth, each a positive number, with a positive entry count beside each table kind.
// On our own engine: libcint keeps no primitive store.
TEST(DZVP_H2O, MnD_HF_ReportsItsCacheSchema)
{
    report::ClearGlobal();
    { report::Run run("H2O"); auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp", .engine=Engine::MnD}})).TakeValue(); (void)calc->Converge(); }

    std::map<std::string,double> total;   // every key of every `cache` object in the run, summed over the scopes it landed in
    size_t nCache=0;
    std::function<void(const report::json&)> walk=[&](const report::json& j)
    {
        if (j.is_object())
            for (auto it=j.begin(); it!=j.end(); ++it)
            {
                if (it.key()=="cache" && it.value().is_object())
                {
                    nCache++;
                    for (auto c=it.value().begin(); c!=it.value().end(); ++c)
                    {
                        ASSERT_TRUE(c.value().is_number()) << "cache." << c.key() << " is not a number";
                        EXPECT_GE(c.value().get<double>(), 0.0) << "cache." << c.key();
                        total[c.key()]+=c.value().get<double>();
                    }
                }
                else walk(it.value());
            }
        else if (j.is_array()) for (const auto& e : j) walk(e);
    };
    walk(report::GlobalReport());
    ASSERT_GT(nCache, 0u) << "no table reported its bytes";
    // Not "kinetic" (BasisSet stage 2, group 2b): the kinetic term builds its block from MakeKinetic and holds the run's ONE copy of
    // 1/2 T in its own static cache, so an HF run fills no IBS kinetic table.
    for (const char* kind : {"eri4Direct", "eri4Exchange", "overlap"})
    {
        EXPECT_GT(total[std::string(kind)+"Bytes"],   0.0) << kind << ": no bytes reported (HF/dzvp builds it)";
        EXPECT_GE(total[std::string(kind)+"Entries"], 1.0) << kind << ": no fill counted";
    }
    EXPECT_GT(total["primitiveBytes"], 0.0) << "the parent's primitive store grew during the fills (Ω of dzvp's primitive pairs)";
    for (const auto& [k,v] : total)   // every Bytes key has its Entries partner, and vice versa
    {
        const auto cut=[&](const std::string& suf){return k.size()>suf.size() && k.compare(k.size()-suf.size(), suf.size(), suf)==0;};
        if (k=="primitiveBytes" || k=="rkBytes") continue;
        if (cut("Bytes"))   EXPECT_TRUE(total.count(k.substr(0,k.size()-5)+"Entries")) << k << " has no Entries partner";
        if (cut("Entries")) EXPECT_TRUE(total.count(k.substr(0,k.size()-7)+"Bytes"))   << k << " has no Bytes partner";
    }
}

// THE δ FIT'S Φ IS HELD ONCE PER HAMILTONIAN (lane H 2026-11-15, the basis-on-grid survey P2, controller ruling).  A δ-fit Hartree route
// (CoulombFit::Delta) on the XC mesh's own parameters used to build a second quadrature and a second δ fit beside the Vxc term's, so
// every orbital block's Φ (npts x n) was filled and held twice.  The factory now shares one: the run's deltaPhiBytes with BOTH terms on
// δ equal the Vxc-only run's (Gaussian Hartree), and a Hartree mesh of its own (a different nRadial) still builds its own, more.
// The mesh is STATED, so the pilot does not climb it and all three runs fill on one (or, for the third, two) meshes.
TEST(DZVP_H2O, DeltaFit_LDA_HoldsEachBlocksPhiOnce)
{
    const qcMesh::MeshParams mesh{.radial=qcMesh::RadialKind::MHL, .nRadial=40, .mhl_m=3, .mhl_alpha=2.0,
                                  .angular=qcMesh::AngularKind::Lebedev, .angularDegree=17, .beckeOrder=2};
    auto phiBytes=[&](Hamiltonian::CoulombRoute coulomb, double& energy)
    {
        report::ClearGlobal();
        {
            report::Run run("H2O");
            auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"),
                                     {.model=Model::LDA, .quadratureMesh=mesh, .coulomb=coulomb, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
            EXPECT_TRUE(calc->Result());
            energy=calc->Energy();
        }
        double total=0.0;
        std::function<void(const report::json&)> walk=[&](const report::json& j)
        {
            if (j.is_object())
                for (auto it=j.begin(); it!=j.end(); ++it)
                    if (it.key()=="cache" && it.value().is_object() && it.value().contains("deltaPhiBytes"))
                        total+=it.value()["deltaPhiBytes"].get<double>();
                    else walk(it.value());
            else if (j.is_array()) for (const auto& e : j) walk(e);
        };
        // The run's OWN document only: a reference's nested run is filed beside it, and its Φ is not the run's.
        for (auto it=report::GlobalReport().begin(); it!=report::GlobalReport().end(); ++it)
            if (it.key().starts_with("H2O@")) walk(it.value());
        return total;
    };
    double eVxc=0.0, eBoth=0.0, eOwn=0.0;
    const double vxcOnly=phiBytes({.fit = Hamiltonian::CoulombFit::Auxiliary}, eVxc);           // Gaussian (Dunlap) Hartree, δ Vxc
    const double both   =phiBytes({.fit = Hamiltonian::CoulombFit::Delta}, eBoth);              // δ Hartree on the XC mesh: shared
    const double own    =phiBytes({.fit = Hamiltonian::CoulombFit::Delta, .nRadial = 60}, eOwn);   // a Hartree mesh of its own
    ASSERT_GT(vxcOnly, 0.0) << "the δ Vxc fit reported no Φ bytes";
    EXPECT_EQ(both, vxcOnly) << "a δ Hartree on the XC mesh must share the Vxc term's δ fit, not hold a second Φ";
    EXPECT_GT(own, vxcOnly) << "a Hartree mesh of its own must build its own δ fit (the gate is not vacuous)";
    EXPECT_NE(eBoth, eVxc);   // the routes are different physics; the energies only show all three ran
    EXPECT_NE(eOwn, eBoth);
}

// Parameter-free LDA molecular DFT through the facade (Dirac exchange + VWN5 correlation).  The facade
// auto-selects the SAD seed and DIIS-from-start for DFT; RunOptions.mesh defaults to molecular values.
// "Did E move" regression sentinel, like the HF anchor (NOT a physical-accuracy claim).
TEST(DZVP_H2O, LDA_Anchor)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=qchem::Model::LDA, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    // Converged parameter-free LDA total energy (Dirac exchange + VWN5 correlation), with the facade's
    // auto DIIS-from-start + SAD seed.  Bit-stable at -75.9324615507 and now ORDER-INDEPENDENT: the
    // ~585 ppm HF-before-DFT drift was a fit-basis Normalization cached without a mesh key (the HF SAD
    // bootstrap's coarse seed mesh poisoned the production run); fixed by mesh-keying Fit_IBS::Norm().
    // So the anchor can stay tight (1e-5) -- if it moves, something regressed.
    // THE LDA MOLECULE ANCHOR AT A CONVERGED MESH (2026-10-31): the default mesh is MHL 80 / Lebedev 29, the default Vxc fit the
    // δ basis (user ruling "δ default, A1 kept"), and the fit bases keep their d LMultiplets.  Was -75.9324615507 on the 30/5 mesh
    // (60 mHa LOW) and -75.8726517 on the A1 Vxc fit with a d-less Coulomb fit.  Independent route: PySCF with the SAME A1_coul
    // Coulomb fit and exact XC, -75.879447 (8 μHa); PySCF exact J -75.877299 (the Coulomb fit itself lowers 2.1 mHa).
    // RE-JUDGED 2026-11-22 (pin 10, lane S; user ruling "Yes, δ default"): the Hartree is the δ fit.  From -75.8794551388 (the A1_coul
    // Coulomb fit); PySCF EXACT J and XC -75.87729931, 9.3 μHa away.
    // RE-JUDGED 2026-11-28 (pin 10, lane S; user ruling 2026-11-27, policy CoulombRoute): nothing stated now takes the route heuristic's pick, exact J.
    // From -75.8773086479 (δ): +8.92 μHa = -ΔE_H(δ audit) +9.53 + the XC mesh ((100, 29) -> (80, 29)) -0.61; PySCF exact J 0.43 μHa away,
    // the XC mesh's alone (== DZVP_H2O.ExactJ_LDA_MatchesPySCF's anchor, to the bit).
    const double E_ref = -75.8772997308;
    EXPECT_LT(std::fabs((E_ref - calc->Energy()) / E_ref), 1e-5);
    EXPECT_NEAR(calc->Energy(), -75.87729931, 3e-5) << "ORACLE: PySCF lda,vwn/dzvp, exact J and XC";
    EXPECT_GT(calc->IterationCount(), 0u);
}

// THE DECK'S ORIENTATION DOES NOT REACH THE ANSWER (OOD-SOLID V-FOLD-NEUTRAL, policy MeshSymmetry; user ruling 2026-11-23): the XC mesh
// is rotated into the point group's frame, so water turned through an arbitrary rotation (and moved off the origin) converges to the
// unrotated run's energy.  Before, each orientation carried its own lab-frame mesh error.  The twin agrees to the SCF's stop, not to
// roundoff: the two runs start from SAD seeds sampled on the plain (lab-frame) seed mesh, so their iterates differ before convergence.
TEST(DZVP_H2O, LDA_eqRotated)
{
    const Molecule water=qchem::StructureData::GetMolecule("H2O");
    const double c=std::cos(0.9), sn=std::sin(0.9);
    const rvec3_t n=rvec3_t(0.3,-0.7,0.5)/norm(rvec3_t(0.3,-0.7,0.5));
    auto rotate=[&](const rvec3_t& r)   // Rodrigues: about n by 0.9 rad, then moved by (0.4, -1.1, 2.3)
    {
        return r*c+Cross(n,r)*sn+n*((n*r)*(1.0-c))+rvec3_t(0.4,-1.1,2.3);
    };
    std::vector<rvec3_t> R;
    water.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(rotate(r)); });
    Molecule turned=water; turned.MoveSites(R);
    const RunOptions o{.model=qchem::Model::LDA, .molecule={.basis="dzvp"}};
    auto a=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water,  o)).TakeValue(); (void)a->Converge();
    auto b=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(turned, o)).TakeValue(); (void)b->Converge();
    EXPECT_NEAR(b->Energy(), a->Energy(), 1e-8);
}

// (The imposed-vs-free water HF claim lives in M_Sym.C as DZVP_H2O.HF_Imp_eqFree: in process, at 1e-6, with its virial.  The facade
// copy here, against the stored anchor at 1e-5, was the same point and claim: deleted 2026-12-15, lane G, the test grammar.)

// Our engine + {.imposeSymmetry=true}: the symmetry-adapted blocks are combinations of the raw block's functions, whichever engine integrates
// those, so this converges to the energy of the un-blocked run.
TEST(DZVP_H2O, MnD_HF_Imp_eqLibCint)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .imposeSymmetry=true, .molecule={.basis="dzvp", .engine=Engine::MnD}})).TakeValue(); (void)calc->Converge();

    const double E_ref = -76.022903;                       // DZVP_H2O.HF_Anchor's
    EXPECT_LT(std::fabs((E_ref - calc->Energy()) / E_ref), 1e-5);
    EXPECT_GT(calc->IterationCount(), 0u);
}
TEST(DZVP_H2O, MnD_Sph_HF_Imp_eqLibCint)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .imposeSymmetry=true, .molecule={.basis="dzvp", .engine=Engine::MnD, .angular=Angular::Spherical}})).TakeValue(); (void)calc->Converge();
    EXPECT_LT(std::fabs(calc->Energy()/-76.020277-1.0), 1e-5);   // DZVP_H2O.Sph_HF_Anchor's
}

// The caller's Molecule is deep-copied: it survives being passed in and may be used afterwards.
TEST(DZVP_H2O, HF_OwnsItsOwnStructure)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();      // temporary destroyed at the semicolon
    EXPECT_EQ(calc->GetStructure().GetNumAtoms(), 3u);
    EXPECT_NEAR(calc->GetStructure().GetNumElectrons(), 10.0, 1e-12);
}

// Density and every occupied MO are sampleable ScalarFunction<double>s through one interface.
TEST(DZVP_H2O, HF_SamplesItsDensityAndOrbitals)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();

    // Water has 10 electrons -> 5 doubly-occupied MOs in the unpolarized wave function.
    EXPECT_EQ(calc->NumOccupied(), 5u);

    const Vector3D<double> rO(0, 0, 0);                    // at the oxygen nucleus
    EXPECT_GT(calc->Result().Value().Density()(rO), 0.0);                    // rho > 0 where the atoms are
    EXPECT_GT(std::fabs(calc->HOMO()(rO)) + std::fabs(calc->Orbital(0)(rO)), 0.0);
}

// ===== The GDM/Ladder molecular path, stressed with BORON (feedback pin: B, not Be) =================
// Boron's open 2p^1 doublet is the light-atom SCF stress case: plain aufbau+DIIS limit-cycles on the
// degenerate p NLManifold, which is exactly the regime the DIIS->GDM ladder exists for -- and until this
// test the molecular GDM/Ladder path had NO gtest coverage at all (it was reachable only through the
// facade's accelerator option).  Runs UHF (multiplicity=2 promotes to Polarized) on dzvp through the
// public front door with {.type="Ladder"}, and pins the converged energy as a did-E-move anchor.
// This is ALSO the behavioural anchor for the scalar-agnostic accelerator-manager face
// (doc/RealComplexPlan.md §6): one non-template manager driving the real molecular path.
TEST(DZVP_B, HF_M2_Ladder_Anchor)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeBoron(), {.multiplicity=2, .model=Model::HF, .accelerator=qchem::SCFAccelerators::Type::Ladder, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();

    const double E_ref = -24.525932;   // pinned converged UHF/dzvp did-E-move anchor (measured 2026-08-17;
                                       // ~3 mHa above the HF limit -24.529061 = dzvp basis incompleteness)
    EXPECT_LT(std::fabs((E_ref - calc->Energy()) / std::fabs(E_ref)), 1e-5);
    EXPECT_GT(calc->IterationCount(), 0u);
}

// The same anchor under standalone GDM (no DIIS rung in front): the direct minimizer alone must land
// on the same UHF energy.  Locks the second previously-uncovered accelerator type.
TEST(DZVP_B, HF_M2_GDM_eqLadder)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeBoron(), {.multiplicity=2, .model=Model::HF, .accelerator=qchem::SCFAccelerators::Type::GDM, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();

    const double E_ref = -24.525932;   // same anchor as the Ladder run (the two agree to ~1e-12 Ha)
    EXPECT_LT(std::fabs((E_ref - calc->Energy()) / std::fabs(E_ref)), 1e-5);
    EXPECT_GT(calc->IterationCount(), 0u);
}

// HF with degenerateLevelFill: Shared STATED, from a SAD seed: the symmetric (shared) UHF state, -24.40769 on dzvp, 118 mHa above the
// integer state (the same-spin self-interaction a fractional HF occupation pays).  A matrix-free (SAD) seed reaches HF through an LDA
// sibling whose own fill is integer; the stated rule must refill that seed, or the run starts symmetry-broken and STAYS there.
// DISCRIMINATES (lane A 2026-11-09): without the sibling's refill this run lands on the integer state -24.5259316 (8 iterations).
// The seed must be stated: HF's default seed is the core guess, which never takes the sibling path.
TEST(DZVP_B, HF_M2_Shared_SAD_TakesTheSharedState)
{
    SCFParams shared; shared.DegenerateLevels=SCFParams::DegenerateLevelFill::Shared;
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeBoron(), {.multiplicity=2, .model=Model::HF, .seed=qchem::ChargeDensity::SeedStrategy::SAD, .scf=shared, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    EXPECT_NEAR(calc->Energy(), -24.40769, 1e-5) << "the shared state, not the integer one (-24.525932)";
}

// Singlet O2 (2.282 bohr) HF/dzvp with a STATED Shared fill: the pi_g^2 pair shared, 1/2 per spin-orbital, -149.2962220 -- from the SAD
// seed as from the core guess.  The symmetric state is a SADDLE (the integer-filled broken state is 0.25 Ha below it), so it holds
// only if the seed is symmetric: the SCF keeps a symmetric start symmetric to roundoff (core guess: pi_g degenerate to 1e-8 every
// iteration).  HF reaches its first D from SAD through one LDA Fock; that Fock's mesh was a hidden 12-direction Lebedev rule (an
// icosahedron, no C4 axis), which split pi_g by 13.4 mHa at the seed, and the run converged to the broken -149.5438874 (8 iterations).
// It is the run's own XC mesh now (lane A 2026-11-10).  Measured with the sibling's angular degree as the only change, SAD seed:
//     degree 5 (today's old default)  split 13.4 mHa   -> -149.5438874 (broken)
//     degree 7 / 11, axis-aligned     split 0          -> -149.2962220
//     degree 11, grid rotated 0.37    split 0.096 mHa  -> -149.2962220 (just inside MergeTol 1e-4)
//     degree 29, grid rotated 0.37    split 0.002 mHa  -> -149.2962220
// Both orientations are gated: aligned with z (symmetry-blocked, pi_g split over b2g/b3g) and along a generic axis (one block), where no
// finite angular rule is symmetric and only a fine one keeps the split far inside MergeTol.
TEST(DZVP_O2, HF_Imp_Shared_ReachesTheSharedStateFromBothSeeds)
{
    ExpectO2SharedFromBothSeeds(MakeO2Along(Vector3D<double>(0, 0, 1)), true);
}
TEST(DZVP_O2, HF_Shared_ReachesTheSharedStateFromBothSeedsOffAxis)
{
    ExpectO2SharedFromBothSeeds(MakeO2Along(Vector3D<double>(1, 2, 3)), false);
}

// D-DEGEN-FILL x GDM (user ruling 2026-11-08, item 3): under DFT the facade's default SHARES boron's partly filled 2p level (one up
// electron, 1/3 per orbital), so D' is not idempotent and GDM must decline it.  The Ladder then stays on its DIIS rung; standalone
// GDM's every step becomes a mixed fixed-point step, and its linear mixer runs under the declined ceiling (0.25, CLAUDE.md: never
// the 1.0 passthrough).  Both reach the SAME shared state -- the energy is the claim that the decline is harmless.
TEST(DZVP_B, LDA_M2_Shared_GDM_DeclinesAndMatchesTheLadder)
{
    // The facade converges in its constructor, so the capture brackets the construction.
    testing::internal::CaptureStdout();
    auto ladder=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeBoron(), {.multiplicity=2, .model=qchem::Model::LDA, .accelerator=qchem::SCFAccelerators::Type::Ladder, .molecule={.basis="dzvp"}})).TakeValue(); (void)ladder->Converge();
    const std::string outL=testing::internal::GetCapturedStdout();
    testing::internal::CaptureStdout();
    // GDM with the fill UNSTATED takes the integer fill (user 2026-11-08: guide the user); the shared state is stated here.
    SCFParams shared; shared.DegenerateLevels=SCFParams::DegenerateLevelFill::Shared;
    auto gdm=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeBoron(), {.multiplicity=2, .model=qchem::Model::LDA, .accelerator=qchem::SCFAccelerators::Type::GDM, .scf=shared, .molecule={.basis="dzvp"}})).TakeValue(); (void)gdm->Converge();
    const std::string outG=testing::internal::GetCapturedStdout();
    ASSERT_TRUE(ladder->Result()) << outL;
    ASSERT_TRUE(gdm->Result())    << outG;
    EXPECT_NE(outL.find("is NOT ENGAGEABLE"), std::string::npos) << "the Ladder must veto GDM on a shared (fractional) D'";
    EXPECT_NE(outG.find("linear mixing capped at relax 0.25"), std::string::npos) << "a declined GDM's fallback runs under the ceiling";
    EXPECT_NEAR(ladder->Energy(), gdm->Energy(), 1e-5) << "one shared state, whichever accelerator declined (to the run's eps)";
}

// Unpolarized (folded-doublet D'=2P) GDM: closed-shell water under standalone GDM must reach the DIIS
// anchor.  GDM used to decline every unpolarized run and silently diagonalize (same energy, no GDM) -- so
// the energy alone cannot tell; the console must carry no "DECLINING" line (checked by hand via ITMain -v).
TEST(DZVP_H2O, HF_GDM_eqDIIS)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .accelerator=qchem::SCFAccelerators::Type::GDM, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();

    const double E_ref = -76.022903;                       // DZVP_H2O.HF_Anchor's
    EXPECT_LT(std::fabs((E_ref - calc->Energy()) / E_ref), 1e-5);
}

// THE LADDER'S GDM RUNG TRUST IN PLAY ON A MOLECULE (OOD-SOLID G4 "Per-kind defaults", lane A 2026-12-15): the rung trust is 0.5 for every
// kind.  At the default hand-off (|dE/E| < 1e-6) the rung enters so close to the answer that no step reaches either radius (no molecule or
// atom test clipped one at 0.1 or 0.5), so this run hands off at the SEED ([F,D] < 10, signal Error), where the trust binds.  Measured with a
// temporary clip counter: H2O HF 42 clipped steps / 54 iterations at 0.1, 6 / 59 at 0.5; the same energy to 1e-10.  Claim: a rung entered
// that far out still reaches the DIIS answer, inside a budget sized on the 59 (+5 for a thread-count path change), and ends on a MINIMUM.
// The walk passes the seed-rung saddle (-75.2124, DZVP_H2O.HF_Ladder_TheSeedRungSaddleIsSteppedOffToTheDIISAnswer below) and leaves it by
// roundoff at this default gate, so on this box the minimum check finds a minimum and takes no step; a path where roundoff does not carry
// it off converges ON the saddle, and the check's step (M4) then carries it to the same answer -- the energy gate holds either way.
TEST(DZVP_H2O, HF_Ladder_ARungEnteredAtTheSeedStepsInsideItsTrustToTheDIISAnswer)
{
    const Molecule water=qchem::StructureData::GetMolecule("H2O");
    auto diis=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue();
    ASSERT_TRUE(diis->Converge());
    qchem::AcceleratorOptions a; a.ladder.switchAt=10.0; a.ladder.signal=qchem::SCFAccelerators::ScheduleSignal::Error;
    auto ladder=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, {.model=Model::HF, .accelerator=qchem::SCFAccelerators::Type::Ladder, .molecule={.basis="dzvp"}}, a)).TakeValue();
    report::ClearGlobal();
    { report::Run run("H2O rung from the seed"); ASSERT_TRUE(ladder->Converge()); }
    const auto rows=qchem::policy::Rows(report::GlobalReport(), "MinimumCheck");
    ASSERT_FALSE(rows.empty());
    EXPECT_EQ(rows.back()["detail"]["verdict"].get<std::string>(), "minimum") << rows.back().dump();
    EXPECT_NEAR(ladder->Energy(), diis->Energy(), 1e-8) << "the rung from the seed lands on another state";
    EXPECT_LE(ladder->IterationCount(), 64u) << "the rung's trust-clipped walk from the seed took longer than measured";
}

//====================================================================================================
//  POLICY MinimumCheck (doc/MinimumCheckPlan.md M3; user ruling 2026-12-20): is the converged state a MINIMUM?
//====================================================================================================
namespace
{
//! The run's MinimumCheck rows (the test opens the run, so GlobalReport holds only it after ClearGlobal).
std::vector<report::json> MinimumCheckRows() {return qchem::policy::Rows(report::GlobalReport(), "MinimumCheck");}
}

// THE SEED-RUNG SADDLE, CONVERGED (OpenWork G7): the Ladder's GDM rung entered at the seed walks to E = -75.2123728962 Ha, a stationary
// point whose LUMO sits below its HOMO, and main leaves it only by roundoff growing along the descent direction
// (DZVP_H2O.HF_Ladder_ARungEntered... above).  A [F,D] gate of 1e-4 -- one decade looser than the default, so a stationary point
// passes it before roundoff takes it away (measured: 18 iterations at 1e-4 and 5e-5; at 3e-5 the walk reaches the DIIS answer
// in 57) -- converges ON the saddle, as any faster convergence would.  Claim (M3 + M4): the check reports it a SADDLE, its soft rotation
// the HOMO -> LUMO pair (orbital 4 -> 5), proven at the first application (the diagonal's negative gap); the final stage then STEPS off it
// along that rotation (one kick, E falling) and re-converges to the DIIS answer, which the second check reports a MINIMUM.
// No vendored state: the 18-iteration producer IS the cheap route here.  Measured: 18 + 22 iterations, E -76.0229031956 (the 1e-4 gate:
// 3e-10 above the tight answer; gated 1e-8).
// Under imposed C2v the same Ladder converges to the same E as a within-symmetry MINIMUM (lambda_min +0.472, 28 rotations): its descent
// direction mixes irreps -- an EXTERNAL saddle there, the M5 gate.
TEST(DZVP_H2O, HF_Ladder_TheSeedRungSaddleIsSteppedOffToTheDIISAnswer)
{
    const Molecule water=qchem::StructureData::GetMolecule("H2O");
    qchem::AcceleratorOptions a; a.ladder.switchAt=10.0; a.ladder.signal=qchem::SCFAccelerators::ScheduleSignal::Error;
    SCFParams loose; loose.MinFD=1e-5;
    report::ClearGlobal();
    double E=0.0;
    {
        report::Run run("H2O seed-rung saddle");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, {.model=Model::HF, .accelerator=qchem::SCFAccelerators::Type::Ladder, .scf=loose, .molecule={.basis="dzvp"}}, a)).TakeValue();
        ASSERT_TRUE(calc->Converge());
        E=calc->Energy();
    }
    const auto rows=MinimumCheckRows();
    ASSERT_EQ(rows.size(), 2u) << "the saddle's check, then the stepped run's";
    const report::json& d=rows[0]["detail"];
    EXPECT_EQ(d["verdict"].get<std::string>(), "saddle") << rows[0].dump();
    EXPECT_EQ(rows[0]["verdict"].get<std::string>(), "warn") << "a saddle is a warning: the answer is not the model's ground state";
    EXPECT_LT(d["lambdaMin"].get<double>(), -0.1) << "measured -0.4337 Ha: a Ritz value bounds lambda_min from above";
    EXPECT_EQ(d["soft"]["i"].get<long>(), 4); EXPECT_EQ(d["soft"]["a"].get<long>(), 5);
    EXPECT_GT(d["soft"]["share"].get<double>(), 0.9);
    const auto steps=qchem::policy::Rows(report::GlobalReport(), "MinimumCheckStep");
    ASSERT_EQ(steps.size(), 1u) << "one kick";
    const report::json& st=steps[0]["detail"];
    std::cout << "[minimum check] step " << st.dump() << std::endl;
    EXPECT_EQ(steps[0]["verdict"].get<std::string>(), "choose") << steps[0].dump();
    EXPECT_NEAR(st["e0"].get<double>(), -75.2123728962, 1e-6) << "the line search starts at the saddle";
    EXPECT_LT(st["e"].get<double>(), st["e0"].get<double>()-0.1) << "the step lowers E by a lot (the saddle sits 0.81 Ha up)";
    EXPECT_EQ(rows[1]["detail"]["verdict"].get<std::string>(), "minimum") << rows[1].dump();
    EXPECT_NEAR(E, -76.0229031959, 1e-8) << "the stepped run reaches another state, not the DIIS answer";
}

// A SADDLE WHOSE FIRST NEGATIVE RITZ VALUE IS A POOR DIRECTION (lane A 2026-12-27, doc/Records/MinimumCheckDesign.md §8.4): N2 at 2.30 bohr
// as a Polarized run converges on the restricted solution, a spin-breaking saddle (lambda_min -0.058).  The check's first negative Ritz value
// is -0.0014 at residual 0.12, and a step along that vector finds nothing lower: the run stayed at -108.896458, 8.9 mHa too high.  Claim: the
// direction is resolved first (kSaddleDirectionRatio), one step leaves the saddle, and the run ends on the MINIMUM a GDM run also reaches.
TEST(DZVP_N2, HF_Pol_AStretchedBondsSaddleIsLeftAlongAResolvedDirection)
{
    Molecule n2;
    n2.Insert(Site{7, Vector3D<double>(0,0,0)});
    n2.Insert(Site{7, Vector3D<double>(0,0,2.30)});
    report::ClearGlobal();
    double E=0.0;
    {
        report::Run run("N2 2.30 Polarized");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(n2, {.multiplicity=1, .spin=SpinGroup::Polarized, .model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue();
        ASSERT_TRUE(calc->Converge());
        E=calc->Energy();
    }
    const auto rows=MinimumCheckRows();
    ASSERT_EQ(rows.size(), 2u) << "the saddle's check, then the stepped run's";
    const report::json& d=rows[0]["detail"];
    EXPECT_EQ(d["verdict"].get<std::string>(), "saddle") << rows[0].dump();
    EXPECT_LE(d["residual"].get<double>(), qchem::policy::kSaddleDirectionRatio*std::abs(d["lambdaMin"].get<double>())) << rows[0].dump();
    EXPECT_GT(d["applications"].get<long>(), d["verdictApplications"].get<long>()) << "the first negative Ritz value was already a good direction: this case no longer tests the resolution";
    const auto steps=qchem::policy::Rows(report::GlobalReport(), "MinimumCheckStep");
    ASSERT_EQ(steps.size(), 1u) << "one kick";
    EXPECT_EQ(steps[0]["verdict"].get<std::string>(), "choose") << steps[0].dump();
    EXPECT_NEAR(steps[0]["detail"]["e0"].get<double>(), -108.896457601, 1e-6) << "the line search starts at the saddle";
    EXPECT_EQ(rows[1]["detail"]["verdict"].get<std::string>(), "minimum") << rows[1].dump();
    EXPECT_NEAR(E, -108.905346001, 1e-6) << "the GDM run's minimum";
}

// AN OPEN SHELL FREE TO TURN IN SPACE IS A FLAT POINT (doc/Records/MinimumCheckDesign.md §8.7; user 2026-12-27, "Yes use it."): an unblocked atom's p
// shell can be rotated at no cost, so the Hessian has an exact zero mode, which a converged run reads as the SCF's leftover, of either sign.  Claim: the
// check calls it flat, within its own [F,D] margin, as information; nothing is stepped, so the stage runs once and its E is the anchor's.
namespace
{
void ExpectAFlatPoint(int Z, int multiplicity, double E)
{
    Molecule atom; atom.Insert(Site{Z, Vector3D<double>(0,0,0)});
    for (const auto acc : {SCFAccelerators::Type::Ladder, SCFAccelerators::Type::GDM})
    {
        report::ClearGlobal();
        {
            report::Run run("partly filled p manifold");
            auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(atom, {.multiplicity=multiplicity, .model=Model::HF, .accelerator=acc, .molecule={.basis="dzvp"}})).TakeValue();
            ASSERT_TRUE(calc->Converge());
            EXPECT_NEAR(calc->Energy(), E, 1e-8);
        }
        const auto rows=MinimumCheckRows();
        ASSERT_EQ(rows.size(), 1u) << "a flat point is not stepped off, so the stage is checked once";
        const report::json& d=rows[0]["detail"];
        std::cout << "[flat] " << rows[0]["decided"].get<std::string>() << std::endl;
        EXPECT_EQ(d["verdict"], "flat") << rows[0].dump();
        EXPECT_EQ(rows[0]["verdict"], "choose") << "information, not a warning";
        EXPECT_LE(std::abs(d["lambdaMin"].get<double>()), d["margin"].get<double>()) << rows[0].dump();
        EXPECT_LE(d["residual"].get<double>(), d["margin"].get<double>()) << rows[0].dump();
        EXPECT_TRUE(qchem::policy::Rows(report::GlobalReport(), "MinimumCheckStep").empty());
    }
}
}
TEST(DZVP_B, HF_M2_ThePartlyFilledPManifoldStopsOnAFlatPoint) {ExpectAFlatPoint(5, 2, -24.5259316138);}
TEST(DZVP_C, HF_M3_ThePartlyFilledPManifoldStopsOnAFlatPoint) {ExpectAFlatPoint(6, 3, -37.6826340152);}
TEST(DZVP_O, HF_M3_ThePartlyFilledPManifoldStopsOnAFlatPoint) {ExpectAFlatPoint(8, 3, -74.7936071035);}

// THE MARGIN HIDES NO WEAK SADDLE: the weakest true one found (lane A 2026-12-27), water with both bonds stretched 1.37x, just past the onset of its
// RHF -> UHF instability.  Its external lambda_min is -1.3e-4 Ha, 42 times the margin.
TEST(DZVP_H2O, HF_TheWeakestStretchedBondSaddleIsNotCalledFlat)
{
    Molecule stretched;
    const Molecule water=qchem::StructureData::GetMolecule("H2O");
    const rvec3_t O=(*water.Sites().begin()).R;   // the first site, about which both bonds stretch
    for (Site s : water.Sites()) { s.R=O+1.37*(s.R-O); stretched.Insert(s); }
    report::ClearGlobal();
    {
        report::Run run("H2O stretched");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(stretched, {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue();
        ASSERT_TRUE(calc->Converge());
        EXPECT_NEAR(calc->Energy(), -75.8835435189, 1e-7);
    }
    const auto external=qchem::policy::Rows(report::GlobalReport(), "MinimumCheckExternal");
    ASSERT_EQ(external.size(), 1u);
    const report::json& d=external[0]["detail"];
    std::cout << "[weak saddle] " << external[0]["decided"].get<std::string>() << std::endl;
    EXPECT_EQ(d["verdict"], "saddle") << external[0].dump();
    EXPECT_LT(d["lambdaMin"].get<double>(), -10.0*d["margin"].get<double>()) << external[0].dump();
}

// THE PER-ITERATION λmin COLUMN (MinimumCheckPlan M3b; user ruling 2026-12-20 (2), an expert trace option).  The seed-rung Ladder under the
// loose gate (the run above) walks onto the saddle, is stepped off it and re-converges to the DIIS answer.  Claim: with the column ON every row
// carries the iterate's λ_min; it is NEGATIVE on the rows where the walk sits at the saddle (measured: on every row of the saddle stage,
// settling at -0.443 from row 8) and POSITIVE at the answer (PySCF's 0.3693164687); the SCF itself is the same (the column only reads).
// OFF: no such cell.  Cost here: 41 rows, 2.3 ms each (one HF kernel build + 1-3 Hessian applications), the ledger's "scf: λmin column".
namespace
{
struct LambdaRow { size_t iteration; std::optional<double> FD, lambda; std::string text; };
std::vector<LambdaRow> SeedRungRows(bool column, double& E)
{
    const Molecule water=qchem::StructureData::GetMolecule("H2O");
    qchem::AcceleratorOptions a; a.ladder.switchAt=10.0; a.ladder.signal=qchem::SCFAccelerators::ScheduleSignal::Error;
    SCFParams loose; loose.MinFD=1e-5;
    std::vector<LambdaRow> rows;
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, {.model=Model::HF, .accelerator=qchem::SCFAccelerators::Type::Ladder, .scf=loose, .lambdaMinColumn=column, .molecule={.basis="dzvp"}}, a)).TakeValue();
    calc->OnIteration([&rows](const qchem::SCFIterator::IterationRow& r)
    {
        LambdaRow l{r.iteration, std::nullopt, std::nullopt, "(none)"};
        for (const auto& c : r.cells)
        {
            if (c.title=="[F,D]") l.FD=c.value;
            if (c.title=="λmin") { l.lambda=c.value; l.text=c.text; }
        }
        rows.push_back(l);
    });
    EXPECT_TRUE(calc->Converge());
    E=calc->Energy();
    return rows;
}
}
TEST(DZVP_H2O, HF_Ladder_TheLambdaMinColumnIsNegativeAtTheSeedRungSaddleAndPositiveAtTheAnswer)
{
    double E=0.0;
    const auto rows=SeedRungRows(true, E);
    ASSERT_FALSE(rows.empty());
    for (const auto& r : rows) ASSERT_TRUE(r.lambda) << "row " << r.iteration << " has no λmin: " << r.text;
    for (const auto& r : rows) std::cout << "[lambda column] " << r.iteration << " [F,D] " << (r.FD ? std::format("{:.6g}", *r.FD) : "unmeas.") << " lambda " << std::setprecision(10) << *r.lambda << " " << r.text << std::endl;
    // The saddle stage is the first run of rows (iteration numbers restart with the stepped run's iterator).
    size_t lastOfSaddle=0;
    while (lastOfSaddle+1<rows.size() && rows[lastOfSaddle+1].iteration>rows[lastOfSaddle].iteration) ++lastOfSaddle;
    ASSERT_LT(lastOfSaddle+1, rows.size()) << "the saddle was not stepped off (no second run of rows)";
    // At the saddle the M3 check stops on the SIGN (its -0.43367 is a Ritz value, an upper bound on lambda_min); the column converges its
    // root to residual 1e-3, so it lies BELOW that bound -- measured -0.4428333 (the band: the column's own residual, far above roundoff).
    EXPECT_LT(*rows[lastOfSaddle].lambda, -0.43367) << "a converged lowest root cannot lie above the check's Ritz upper bound";
    EXPECT_NEAR(*rows[lastOfSaddle].lambda, -0.4428333, 1e-3);
    // At the answer: PySCF's lowest eigenvalue, to the last iterate's own distance from the fixed point ([F,D] 1e-5 moves the iterate's
    // Hessian by O(1e-5); measured +8e-6).
    EXPECT_NEAR(*rows.back().lambda, 0.3693164687, 3e-5) << "at the DIIS answer the column reads PySCF's lowest eigenvalue";
    EXPECT_NEAR(E, -76.0229031959, 1e-8) << "the column changed the SCF";
}
TEST(DZVP_H2O, HF_Ladder_TheLambdaMinColumnOffPrintsNoColumn)
{
    double E=0.0;
    const auto rows=SeedRungRows(false, E);
    ASSERT_FALSE(rows.empty());
    for (const auto& r : rows) EXPECT_EQ(r.text, "(none)") << "row " << r.iteration << " carries a λmin cell with the column off";
    EXPECT_NEAR(E, -76.0229031959, 1e-8);
}

// The column on the molecular DEFAULT model (PBE0: fitted Hartree, the ALDA / GGA kernels and the exact-exchange share all rebuilt at each
// iterate's D): its last row reads PySCF's lowest eigenvalue at the answer (0.3297608074; the mesh and fit move it ~1e-6, M2), and the
// column changes nothing (the same energy as the run without it).
TEST(DZVP_H2O, TheLambdaMinColumnReadsAPBE0Run)
{
    const Molecule water=qchem::StructureData::GetMolecule("H2O");
    auto plain=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, {.molecule={.basis="dzvp"}})).TakeValue();
    ASSERT_TRUE(plain->Converge());
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, {.lambdaMinColumn=true, .molecule={.basis="dzvp"}})).TakeValue();
    std::optional<double> last;
    size_t n=0;
    calc->OnIteration([&](const qchem::SCFIterator::IterationRow& r)
    {
        for (const auto& c : r.cells) if (c.title=="λmin") { last=c.value; ++n; }
    });
    ASSERT_TRUE(calc->Converge());
    EXPECT_EQ(n, calc->IterationCount()) << "every row carries the column";
    ASSERT_TRUE(last);
    EXPECT_NEAR(*last, 0.3297608074, 1e-4) << "the last iterate's lowest eigenvalue (the default gate leaves it ~1e-5 from the fixed point)";
    EXPECT_NEAR(calc->Energy(), plain->Energy(), 1e-10) << "the column changed the SCF";
}

// AT THE DIIS ANSWER every molecular run reports a MINIMUM, with the lowest eigenvalue of the singlet stability matrix (PySCF 2.14, the
// same dzvp file: scripts/m2_h2o_orbital_hessian.py; the M2 gates hold these to 1e-7 at Davidson tol 1e-9).  The check stops at residual
// 1e-4, so lambda_min is good to ~ r^2/gap ~ 1e-8 (HF); PBE0's mesh and fit move it ~1e-6 (M2: 4e-7).
TEST(DZVP_H2O, HF_TheMinimumCheckFindsPySCFsLowestEigenvalue)
{
    report::ClearGlobal();
    { report::Run run("H2O HF"); auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); ASSERT_TRUE(calc->Converge()); }
    const auto rows=MinimumCheckRows();
    ASSERT_EQ(rows.size(), 1u);
    const report::json& d=rows[0]["detail"];
    EXPECT_EQ(d["verdict"].get<std::string>(), "minimum") << rows[0].dump();
    EXPECT_NEAR(d["lambdaMin"].get<double>(), 0.3693164687, 1e-6);
    EXPECT_EQ(d["rotations"].get<long>(), 70) << "5 occupied x 14 virtual: dzvp H2O, C1, unpolarized";
}
TEST(DZVP_H2O, TheMinimumCheckFindsPySCFsLowestEigenvalue)
{
    report::ClearGlobal();
    { report::Run run("H2O PBE0"); auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.molecule={.basis="dzvp"}})).TakeValue(); ASSERT_TRUE(calc->Converge()); }
    const auto rows=MinimumCheckRows();
    ASSERT_EQ(rows.size(), 1u);
    const report::json& d=rows[0]["detail"];
    EXPECT_EQ(d["verdict"].get<std::string>(), "minimum") << rows[0].dump();
    EXPECT_NEAR(d["lambdaMin"].get<double>(), 0.3297608074, 1e-5);
}

// THE EXTERNAL CHECK RHF -> UHF (doc/MinimumCheckPlan.md M5 (a); user ruling 2026-12-20: "giving user info on External saddles is critically
// important").  An UnPolarized run at a MINIMUM is also checked along its spin-polarising rotations (kappa_up = -kappa_down), with the same
// Davidson, and files a MinimumCheckExternal row: STABLE (choose) or UNSTABLE toward Polarized (warn), never acting on it (doc/Pins.md pin
// 31).  Oracle: PySCF's triplet stability matrix, scripts/m5_external_stability.py (PySCF 2.14.0, 2026-12-21; the dzvp file and geometry as
// here).  The check stops at residual 1e-4, so lambda_min is good to ~ r^2/gap ~ 1e-8; gated at 1e-6, as the internal gates.
namespace
{
std::vector<report::json> ExternalRows() {return qchem::policy::Rows(report::GlobalReport(), "MinimumCheckExternal");}
Molecule HydrogenMolecule(double R)
{
    Molecule h2;
    h2.Insert(Site{1, Vector3D<double>(0,0,0)});
    h2.Insert(Site{1, Vector3D<double>(0,0,R)});
    return h2;
}
//! H2 HF/dzvp at bond length \a R (bohr), UnPolarized: its run's MinimumCheck and MinimumCheckExternal rows.
std::pair<std::vector<report::json>, std::vector<report::json>> StretchedH2(double R, double& E)
{
    report::ClearGlobal();
    {
        report::Run run("H2 HF R="+std::to_string(R));
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(HydrogenMolecule(R), {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue();
        EXPECT_TRUE(calc->Converge());
        E=calc->Energy();
    }
    return {MinimumCheckRows(), ExternalRows()};
}
}
TEST(DZVP_H2O, HF_TheExternalCheckFindsPySCFsTripletRoot)
{
    report::ClearGlobal();
    { report::Run run("H2O HF"); auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); ASSERT_TRUE(calc->Converge()); }
    const auto rows=ExternalRows();
    ASSERT_EQ(rows.size(), 1u);
    const report::json& d=rows[0]["detail"];
    EXPECT_EQ(rows[0]["verdict"].get<std::string>(), "choose") << rows[0].dump();
    EXPECT_EQ(d["verdict"].get<std::string>(), "minimum") << rows[0].dump();
    EXPECT_NEAR(d["lambdaMin"].get<double>(), 0.2894759026, 1e-6) << "PySCF's lowest triplet root";
    EXPECT_EQ(d["widened"].get<std::string>(), "Polarized (UHF / UKS)");
}
// PBE0 (the molecular default): the UnPol XC term answers the spin-polarising rotations with f^{σσ'} at ζ = 0 (M5 (a), 2026-12-22), so the
// row reads STABLE at PySCF's lowest PBE0 triplet root (scripts/m5_external_stability.py, grid level 5).  Our energy agrees with PySCF to
// ~1e-6 relative (the mesh and fit), so the gate is 1e-5 relative, as the internal PBE0 gate; measured 2.6e-6.
TEST(DZVP_H2O, TheExternalCheckFindsPySCFsTripletRoot)
{
    report::ClearGlobal();
    { report::Run run("H2O PBE0"); auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.molecule={.basis="dzvp"}})).TakeValue(); ASSERT_TRUE(calc->Converge()); }
    const auto rows=ExternalRows();
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_EQ(rows[0]["verdict"].get<std::string>(), "choose") << rows[0].dump();
    EXPECT_EQ(rows[0]["detail"]["verdict"].get<std::string>(), "minimum") << rows[0].dump();
    EXPECT_NEAR(rows[0]["detail"]["lambdaMin"].get<double>(), 0.2723085136, 1e-5*0.2723085136) << "PySCF's lowest PBE0 triplet root";
}
// M5 (b) R1: a hybrid's exact exchange sees an imaginary δD (above: no real -> complex row, its scope says not checked); a pure GGA does not,
// so its real -> complex Hessian is the gap diagonal and the row says STABLE BY CONSTRUCTION at the smallest gap (within an irrep block).
TEST(DZVP_H2O, PBE_RealToComplexIsStableByConstruction)
{
    report::ClearGlobal();
    { report::Run run("H2O PBE"); auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::PBE, .molecule={.basis="dzvp"}})).TakeValue(); ASSERT_TRUE(calc->Converge()); }
    const auto rows=ExternalRows();
    ASSERT_EQ(rows.size(), 2u) << "RHF -> UHF, then real -> complex";
    EXPECT_NEAR(rows[0]["detail"]["lambdaMin"].get<double>(), 0.2566183479, 1e-5*0.2566183479) << "PySCF's lowest PBE triplet root";
    EXPECT_EQ(rows[1]["verdict"].get<std::string>(), "choose") << rows[1].dump();
    EXPECT_EQ(rows[1]["detail"]["verdict"].get<std::string>(), "stable by construction") << rows[1].dump();
    std::cout << "[R1] H2O PBE smallest gap " << rows[1]["detail"]["minGap"].get<double>() << " Ha" << std::endl;
    EXPECT_GT(rows[1]["detail"]["minGap"].get<double>(), 0.1) << "H2O's PBE HOMO-LUMO gap is ~0.2 Ha";
    const auto in=MinimumCheckRows();
    ASSERT_EQ(in.size(), 1u);
    EXPECT_NE(in[0]["reason"].get<std::string>().find("stable by construction"), std::string::npos) << in[0].dump();
}
// STRETCHED H2 (the textbook case): RHF is a minimum of the RESTRICTED model at every R, but past the Coulson-Fischer point (~2.3 bohr) a
// spin-broken UHF state lies lower.  At R = 1.4 the triplet root is +0.2689 (stable); at R = 2.5 it is -0.0527: the run keeps its RHF
// answer, its internal check says minimum, and the external row WARNS that a lower energy exists as Polarized.  (The widened run itself
// is DZVP_H2.HF_Pol_Saved_WidenedBreaksTheStretchedBond.)
TEST(DZVP_H2, HF_AtItsBondTheExternalCheckFindsRHFStable)
{
    double E=0.0;
    const auto [internal, external]=StretchedH2(1.4, E);
    EXPECT_NEAR(E, -1.1271966381, 1e-7) << "PySCF's RHF energy";
    ASSERT_EQ(internal.size(), 1u);
    EXPECT_EQ(internal[0]["detail"]["verdict"].get<std::string>(), "minimum");
    ASSERT_EQ(external.size(), 1u);
    EXPECT_EQ(external[0]["detail"]["verdict"].get<std::string>(), "minimum") << external[0].dump();
    EXPECT_NEAR(external[0]["detail"]["lambdaMin"].get<double>(), 0.2688947004, 1e-6);
}
TEST(DZVP_H2, HF_StretchedTheExternalCheckWarnsThatAPolarizedStateLiesLower)
{
    double E=0.0;
    const auto [internal, external]=StretchedH2(2.5, E);
    EXPECT_NEAR(E, -1.0317675363, 1e-7) << "the RHF answer is kept: an external instability is warned, never substituted";
    ASSERT_EQ(internal.size(), 1u);
    EXPECT_EQ(internal[0]["detail"]["verdict"].get<std::string>(), "minimum") << "a minimum of the RESTRICTED model";
    ASSERT_EQ(external.size(), 1u);
    const report::json& row=external[0];
    std::cout << "[external check] " << row["decided"].get<std::string>() << std::endl;
    EXPECT_EQ(row["verdict"].get<std::string>(), "warn") << row.dump();
    EXPECT_EQ(row["detail"]["verdict"].get<std::string>(), "saddle") << row.dump();
    // The check stops on the SIGN (Davidson's Stop::Sign): its lambda is a Ritz value, an UPPER bound on PySCF's -0.0527433975 (measured -1.04e-2).
    EXPECT_LT(row["detail"]["lambdaMin"].get<double>(), 0.0);
    EXPECT_GT(row["detail"]["lambdaMin"].get<double>(), -0.0527433975-1e-6) << "a Ritz value bounds lambda_min from ABOVE";
    EXPECT_NE(row["decided"].get<std::string>().find("UNSTABLE toward Polarized (UHF / UKS)"), std::string::npos) << row.dump();
}

// Further out (R = 4.0 bohr, PySCF's RHF energy -0.9021284640) the spin-broken state is deeper (PySCF's triplet root -0.2588746754), and the
// row warns the same way: the claim is the SIGN at both stretched bonds, never a substitution.
TEST(DZVP_H2, HF_FurtherStretchedTheExternalCheckStillWarns)
{
    double E=0.0;
    const auto [internal, external]=StretchedH2(4.0, E);
    EXPECT_NEAR(E, -0.9021284640, 1e-7) << "the RHF answer is kept";
    ASSERT_EQ(internal.size(), 1u);
    EXPECT_EQ(internal[0]["detail"]["verdict"].get<std::string>(), "minimum");
    ASSERT_EQ(external.size(), 1u);
    EXPECT_EQ(external[0]["verdict"].get<std::string>(), "warn") << external[0].dump();
    EXPECT_EQ(external[0]["detail"]["verdict"].get<std::string>(), "saddle") << external[0].dump();
    EXPECT_LT(external[0]["detail"]["lambdaMin"].get<double>(), 0.0);
    EXPECT_GT(external[0]["detail"]["lambdaMin"].get<double>(), -0.2588746754-1e-6) << "a Ritz value bounds lambda_min from ABOVE";
}

// EVERY STAGE END IS CHECKED (user ruling 2026-12-20 (1)): a two-stage schedule whose first stage stops on the seed-rung saddle (the
// Ladder under the loose 1e-4 gate, as above) and whose second runs DIIS on from it.  Claim: the saddle is flagged at the end of stage 0,
// before stage 1 carries it on, and stage 1's answer is reported a minimum -- one row per stage, in its `stages` row.
TEST(DZVP_H2O, HF_Ladder_ASaddleAtAnIntermediateStageIsFlaggedBeforeTheNextStage)
{
    const Molecule water=qchem::StructureData::GetMolecule("H2O");
    qchem::AcceleratorOptions a; a.ladder.switchAt=10.0; a.ladder.signal=qchem::SCFAccelerators::ScheduleSignal::Error;
    SCFParams loose; loose.MinFD=1e-5;
    std::vector<qchem::SCFStage> schedule(2);
    schedule[0].params=loose;
    schedule[1].accelerator=qchem::SCFAccelerators::Type::DIIS;
    report::ClearGlobal();
    double E=0.0;
    {
        report::Run run("H2O saddle, then DIIS");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, {.model=Model::HF, .accelerator=qchem::SCFAccelerators::Type::Ladder, .molecule={.basis="dzvp"}}, a)).TakeValue();
        ASSERT_TRUE(calc->Converge(schedule));
        E=calc->Energy();
    }
    EXPECT_NEAR(E, -76.0229031959, 1e-8) << "stage 1 must leave the saddle for the DIIS answer";
    const auto rows=MinimumCheckRows();
    ASSERT_EQ(rows.size(), 2u) << "one MinimumCheck row per stage end";
    EXPECT_EQ(rows[0]["detail"]["verdict"].get<std::string>(), "saddle")  << rows[0].dump();
    EXPECT_EQ(rows[1]["detail"]["verdict"].get<std::string>(), "minimum") << rows[1].dump();
}

// minimumCheck false skips it (no row); a restored stage is the run's answer, so a Restart is checked like Converge's final stage.
TEST(DZVP_H2O, HF_MinimumCheckOffFilesNoRowAndARestartIsChecked)
{
    const Molecule water=qchem::StructureData::GetMolecule("H2O");
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("h2o_mincheck.h5");
    report::ClearGlobal();
    {
        report::Run run("H2O HF, check off");
        RunOptions o; o.model=Model::HF; o.molecule.basis="dzvp"; o.minimumCheck=false;
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, o)).TakeValue();
        ASSERT_TRUE(calc->Converge());
        calc->SaveState(path);
    }
    EXPECT_TRUE(MinimumCheckRows().empty()) << "minimumCheck false must file no row";
    report::ClearGlobal();
    {
        report::Run run("H2O HF restart");
        auto r=MoleculeCalculation::Restart(path, MoleculeSetup::Resolve(water, {.model=Model::HF, .molecule={.basis="dzvp"}}));
        std::filesystem::remove(path);
        ASSERT_TRUE(r) << r.Error().details;
        ASSERT_TRUE((*r)->Result());
    }
    const auto rows=MinimumCheckRows();
    ASSERT_EQ(rows.size(), 1u) << "a restart's stage is the run's answer: checked once";
    EXPECT_EQ(rows[0]["detail"]["verdict"].get<std::string>(), "minimum");
}

//====================================================================================================
//  SAVE / RESTART (V-FACADE-STATE, lane A 2026-11-09)
//====================================================================================================
// THE SPIN WIDENING, molecule (OOD-SOLID G4 spinGroup row; user ruling 2026-12-03; structure neutral, controller 2026-12-03): the stretched
// H2 bond, saved RESTRICTED (RHF, both spins sharing each orbital), restored into a polarized run seeded up on one H and down on the other
// -- the broken-symmetry singlet, the state the bond really dissociates to.  Opposite site signs, which a triplet seed would not test.
// Claims: (1) the restore reaches the broken-symmetry UHF energy (PySCF, scripts/pyscf_molecule_oracle.py's import of this dzvp file,
// broken-symmetry guess: UHF -0.9994840713, far below RHF -0.9021284640 at R = 4 bohr); (2) an unstated seed is REFUSED naming `spins`;
// (3) a cold molecular run that states `spins` is REFUSED (no spin-resolved cold seed consumes it yet).
TEST(DZVP_H2, HF_Pol_Saved_WidenedBreaksTheStretchedBond)
{
    Molecule h2;
    h2.Insert(Site{1, Vector3D<double>(0, 0, 0)});
    h2.Insert(Site{1, Vector3D<double>(0, 0, 4.0)});
    auto options=[](SpinGroup g, std::vector<int> spins)
    {
        RunOptions o;
        o.model=Model::HF; o.molecule.basis="dzvp";
        o.spin=g; o.multiplicity=1; o.spins=std::move(spins);
        return o;
    };
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("h2_rhf.h5");
    double Erhf=0.0;
    {
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2, options(SpinGroup::UnPolarized, {}))).TakeValue(); (void)calc->Converge();
        ASSERT_TRUE(calc->Result());
        Erhf=calc->Energy();
        calc->SaveState(path);
    }
    EXPECT_NEAR(Erhf, -0.9021284640, 1e-8) << "RHF/dzvp at R = 4 bohr (PySCF)";
    {
        auto r=MoleculeCalculation::Restart(path, MoleculeSetup::Resolve(h2, options(SpinGroup::Polarized, {})));
        ASSERT_FALSE(r) << "an unpolarized state must not widen without a stated seed";
        EXPECT_NE(r.Error().details.find("please state `spins`"), std::string::npos) << r.Error().details;
    }
    {
        auto cold=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2, options(SpinGroup::Polarized, {1,-1})));
        ASSERT_FALSE(cold) << "a cold molecular run has no spin-resolved seed to consume `spins`";
        EXPECT_EQ(cold.Error().policy, "SpinsUnconsumed");
    }
    auto r=MoleculeCalculation::Restart(path, MoleculeSetup::Resolve(h2, options(SpinGroup::Polarized, {1,-1})));
    std::filesystem::remove(path);
    ASSERT_TRUE(r) << r.Error().details;
    ASSERT_TRUE((*r)->RestartedFrom());
    EXPECT_FALSE((*r)->RestartedFrom()->exact) << "a widened state is a WARM start";
    ASSERT_TRUE((*r)->Result());
    EXPECT_NEAR((*r)->Energy(), -0.9994840713, 1e-8) << "the broken-symmetry UHF singlet (PySCF); RHF is "<<Erhf;
}


// CLAIM: an EXACT resume starts AT the saved answer -- the saved D drives the first Fock (SeedRole::AtSavedState) and the Ladder
// starts on its GDM rung -- so its first iterate is the saved energy, as the NaF gates show for the solid.  Boron UHF/dzvp is the
// open shell (a degenerate 2p level filled by the integer rule).
TEST(DZVP_B, HF_M2_Ladder_AnExactResumeStartsAtTheSavedAnswer)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("boron_uhf.h5");
    const auto setup=[]{ return MoleculeSetup::Resolve(MakeBoron(), {.multiplicity=2, .model=Model::HF, .accelerator=qchem::SCFAccelerators::Type::Ladder, .molecule={.basis="dzvp"}}); };
    auto calc=MoleculeCalculation::Prepare(setup()).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    calc->SaveState(path);
    Iterates it;
    auto r=MoleculeCalculation::Restart(path, setup(), {}, it.Sink());
    std::filesystem::remove(path);
    ASSERT_TRUE(r) << r.Error().details;
    ASSERT_TRUE((*r)->RestartedFrom());
    EXPECT_TRUE((*r)->RestartedFrom()->exact);
    ASSERT_TRUE((*r)->Result());
    ASSERT_FALSE(it.E.empty());
    EXPECT_NEAR(it.E.front(), calc->Energy(), 1e-9) << "the first iterate left the saved answer";
    EXPECT_NEAR((*r)->Energy(), calc->Energy(), 1e-9);
    EXPECT_LE((*r)->IterationCount(), 2u);
}

// The same claim for a closed shell under DFT on a symmetry-blocked (SALC) basis: H2O LDA/dzvp, C2v.
TEST(DZVP_H2O, LDA_Imp_AnExactResumeStartsAtTheSavedAnswer)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("h2o_lda_c2v.h5");
    const auto setup=[]{ return MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"),
                                                       {.model=qchem::Model::LDA, .imposeSymmetry=true, .molecule={.basis="dzvp"}}); };
    auto calc=MoleculeCalculation::Prepare(setup()).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    calc->SaveState(path);
    Iterates it;
    auto r=MoleculeCalculation::Restart(path, setup(), {}, it.Sink());
    std::filesystem::remove(path);
    ASSERT_TRUE(r) << r.Error().details;
    ASSERT_TRUE((*r)->RestartedFrom());
    EXPECT_TRUE((*r)->RestartedFrom()->exact) << "the fresh setup must adopt the saved state's XC mesh";
    ASSERT_TRUE((*r)->Result());
    ASSERT_FALSE(it.E.empty());
    EXPECT_NEAR(it.E.front(), calc->Energy(), 1e-9) << "the first iterate left the saved answer";
    EXPECT_NEAR((*r)->Energy(), calc->Energy(), 1e-9);
    EXPECT_LE((*r)->IterationCount(), 2u);
}

// CLAIM (ruled 2026-12-03, OOD row "fingerprint entries that classify REPRESENTATION"): the ENGINE is not the basis.  A saved D is a
// matrix over the functions in their order and convention, which are the block's own under either engine, so a state saved under MnD resumes
// EXACTLY under libcint, Cartesian and spherical alike: the first iterate is the saved answer.
static void AnMnDStateResumesUnderLibcint(Angular angular)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("h2o_hf_mnd.h5");
    const auto setup=[angular](Engine e){ return MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=qchem::Model::HF, .molecule={.basis="dzvp", .engine=e, .angular=angular}}); };
    auto calc=MoleculeCalculation::Prepare(setup(Engine::MnD)).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    calc->SaveState(path);
    Iterates it;
    auto r=MoleculeCalculation::Restart(path, setup(Engine::LibCint), {}, it.Sink());
    std::filesystem::remove(path);
    ASSERT_TRUE(r) << r.Error().details;
    ASSERT_TRUE((*r)->RestartedFrom());
    EXPECT_TRUE((*r)->RestartedFrom()->exact) << "an engine switch is the same D";
    ASSERT_TRUE((*r)->Result());
    ASSERT_FALSE(it.E.empty());
    EXPECT_NEAR(it.E.front(), calc->Energy(), 1e-9) << "the first iterate left the saved answer: the engines' D layouts differ";
    EXPECT_NEAR((*r)->Energy(), calc->Energy(), 1e-9);
    EXPECT_LE((*r)->IterationCount(), 2u);
}
TEST(DZVP_H2O, HF_Saved_AnMnDStateResumesExactly)     {AnMnDStateResumesUnderLibcint(Angular::Cartesian);}
TEST(DZVP_H2O, Sph_HF_Saved_AnMnDStateResumesExactly) {AnMnDStateResumesUnderLibcint(Angular::Spherical);}

// CLAIM (lane A, 2026-11-10): a SALC state identifies its basis by its LMultiplets, as an AO state does.  A SALC block is a combination of
// the LMultiplets and cannot report them, so the state used to record only the basis name, irreps and sizes: a .bsd edited under the same
// name with the same block sizes restarted without a refusal.  Now the facade records its unsymmetrized basis's LMultiplets, the very keys
// that refuse an edited basis on an AO run -- so the two states of one basis carry them EQUAL.
TEST(DZVP_H2O, HF_ASymmetryBlockedStateIdentifiesItsBasisByItsLMultiplets)
{
    const auto lMultipletKeys=[](bool symmetry)
    {
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const std::string path=scratch.File(symmetry ? "h2o_salc_id.h5" : "h2o_ao_id.h5");
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .imposeSymmetry=symmetry, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
        EXPECT_TRUE(calc->Result());
        calc->SaveState(path);
        auto st=qchem::ReadState(path);
        std::filesystem::remove(path);
        EXPECT_TRUE(st) << (st ? "" : st.Error().details);
        return st ? st.Value().fingerprint.refuseNum : std::map<std::string, std::vector<double>>{};
    };
    const auto salc=lMultipletKeys(true), ao=lMultipletKeys(false);
    for (const char* key : {"basis.shellL", "basis.shellComponents", "basis.shellPrimitives", "basis.exponents", "basis.coefficients"})
    {
        ASSERT_TRUE(salc.contains(key)) << "a SALC state does not record " << key;
        ASSERT_TRUE(ao.contains(key)) << key;
        EXPECT_EQ(salc.at(key), ao.at(key)) << key;
    }
}

// CLAIM (controller note 1, 2026-11-09, revised on the measurement the same day): POSITIONS ARE WARM.  A restart at a displaced H2O
// carries the saved D onto the new basis as AO coefficients (CarryRule::AO, the measured best first iterate: the N-exact
// carries started further away, the table at its declaration in qchem.SCFState), its FIRST iterate is within 1e-5 Ha of the converged energy, and it
// converges to the fresh run's energy.  Tr(D S') is a diagnostic: 9.99506086599 at this 0.064 bohr step.  DISCRIMINATING: a run
// seeded afresh at the displaced atoms starts 4.1 Ha out (MoleculeSession.EveryStepsFirstIterateStartsNearItsAnswer, carry off).
TEST(DZVP_H2O, HF_ARestartAtMovedAtomsStartsNearItsAnswer)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("h2o_moved.h5");
    const Molecule water=qchem::StructureData::GetMolecule("H2O");
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    calc->SaveState(path);

    std::vector<Vector3D<double>> R;
    water.ForEachSite([&](int, const Vector3D<double>& r, bool){ R.push_back(r); });
    ASSERT_EQ(R.size(), 3u);
    R[1]=R[1]+Vector3D<double>(0.0, 0.05, -0.04);   // one hydrogen, 0.064 bohr
    Molecule moved=water;   // the concrete geometry: a Molecule copies, and Molecule(const Structure&) is explicit (ruling 2026-11-23)
    moved.MoveSites(R);
    const auto setupMoved=MoleculeSetup::Resolve(moved, {.model=Model::HF, .molecule={.basis="dzvp"}});

    std::vector<double> E;
    auto r=MoleculeCalculation::PrepareRestart(path, setupMoved, {},
                                               [&](const qchem::SCFIterator::IterationRow& row){ E.push_back(row.eb.GetTotalEnergy()); });
    std::filesystem::remove(path);
    ASSERT_TRUE(r) << r.Error().details;
    const auto& how=(*r)->RestartedFrom();
    ASSERT_TRUE(how);
    EXPECT_FALSE(how->exact);
    EXPECT_NEAR(how->maxDisplacement, std::sqrt(0.05*0.05+0.04*0.04), 1e-12);
    EXPECT_NEAR(how->electrons, 10.0, 1e-2) << "Tr(D S') on the moved basis, a diagnostic";
    bool named=false;
    for (const auto& w : how->warm) named |= w.rfind("structure.positions:",0)==0;
    EXPECT_TRUE(named) << "the warm list names the move";

    auto out=(*r)->Converge();
    ASSERT_TRUE(out) << out.Error().details;
    ASSERT_FALSE(E.empty());
    EXPECT_LT(std::abs(E.front()-(*r)->Energy()), 1e-5) << "the first iterate of the carried restart";
    auto fresh=MoleculeCalculation::Prepare(setupMoved).TakeValue(); (void)fresh->Converge();
    ASSERT_TRUE(fresh->Result());
    EXPECT_NEAR((*r)->Energy(), fresh->Energy(), 1e-8) << "the carried start reaches the same ground state";
}

// The refusals and the warm differences a binding reads back (JudgeState), one per class: another BASIS is refused (the saved D is
// a matrix over other functions), another MODEL is a warm start (named), and a molecule's state offered to an atom run is refused
// by KIND.
TEST(DZVP_H2O, HF_ASavedStateIsJudgedByClass)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("h2o_judged.h5");
    const Molecule water=qchem::StructureData::GetMolecule("H2O");
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    calc->SaveState(path);

    auto same=calc->JudgeState(path);
    ASSERT_TRUE(same) << same.Error().details;
    EXPECT_TRUE(same->empty()) << "the run that saved it judges it an exact resume";

    auto otherBasis=MoleculeCalculation::Restart(path, MoleculeSetup::Resolve(water, {.model=Model::HF, .molecule={.basis="dzvp2"}}));
    ASSERT_FALSE(otherBasis);
    EXPECT_EQ(otherBasis.Error().why, qchem::RestartRefusal::Why::Mismatch);
    EXPECT_NE(otherBasis.Error().details.find("basis.exponents"), std::string::npos) << otherBasis.Error().details;   // the LMultiplets ARE the basis; its name is a label (2026-12-03)

    auto otherModel=MoleculeCalculation::PrepareRestart(path, MoleculeSetup::Resolve(water, {.model=qchem::Model::LDA, .molecule={.basis="dzvp"}}));
    ASSERT_TRUE(otherModel) << otherModel.Error().details;
    ASSERT_TRUE((*otherModel)->RestartedFrom());
    bool named=false;
    for (const auto& w : (*otherModel)->RestartedFrom()->warm) named |= w.rfind("functional:",0)==0;
    EXPECT_TRUE(named) << "an HF state seeding an LDA run is a WARM start that names the functional";

    auto atom=qchem::AtomCalculation::Restart(path, AtomSetup::Resolve(8, 0));
    std::filesystem::remove(path);
    ASSERT_FALSE(atom);
    EXPECT_EQ(atom.Error().why, qchem::RestartRefusal::Why::Kind);
}


// A GDM STEP CARRIES ITS E(t = 0) ONLY WHEN t = 0 IS THE COMMITTED DENSITY (OpenWork [G7] "GDM below the energy floor", lane B's review
// 2026-12-07).  The next step's E(t=0) is the row's E, carried, so no density is built for it -- but the aufbau re-pick runs INSIDE the
// next BuildFockAndComputeSteps and swaps columns into the occupied block, so t = 0 then sits on another manifold and the carried E is
// the OLD manifold's.  Silicon's LDA triplet in dzvp re-picks on steps 2-5 (a 3p crossing of 2-6 mHa, ‖ΔD‖_F 1.09 of 3.75), then the
// re-pick gives up (the frontier crosses back) and every later step carries (‖ΔD‖_F ~1e-15: the pseudo-canonical rotation's roundoff).
// Without aufbauTol nothing re-picks and nothing is measured.  (The case was carbon's triplet until 2026-12-07: its crossing sat on a
// first line search from the raw seed orbitals, which GDM no longer takes -- OpenWork §3D "GDM from a molecule's SAD seed".)
// The trace states which path each step took.
TEST(DZVP_Si, LDA_M3_GDM_ARepickedStepMeasuresItsE0)
{
    qchem::AcceleratorOptions acc; acc.gdm.aufbauTol=1e-6;
    Molecule c; c.Insert(Site{14, Vector3D<double>(0,0,0)});
    qchem::Diagnostics::Scoped trace("gdm_trace");
    testing::internal::CaptureStdout();
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(c, {.multiplicity=3, .model=Model::LDA,
        .accelerator=qchem::SCFAccelerators::Type::GDM, .molecule={.basis="dzvp"}}, acc)).TakeValue();
    (void)calc->Converge();
    const std::string out=testing::internal::GetCapturedStdout();
    ASSERT_TRUE(calc->IsConverged()) << out;
    // Each "[gdm] t=0 vs committed D: |dD|_F x of |D|_F y -- E(0) carried|measured" line: a carried step's t = 0 is the committed D to
    // roundoff, a measured one after a committed step moved by a whole orbital (the re-pick).
    std::istringstream is(out); std::string line; int carried=0, measured=0;
    while (std::getline(is,line))
    {
        double dD=0, D=0;
        if (std::sscanf(line.c_str(), "[gdm] t=0 vs committed D: |dD|_F %lf of |D|_F %lf", &dD, &D)!=2) continue;
        if (line.find("E(0) carried")!=std::string::npos) { carried++;  EXPECT_LT(dD, 1e-12*D) << line; }
        else                                              { measured++; EXPECT_GT(dD, 0.1*D)   << line << ": measured without a re-pick"; }
    }
    EXPECT_GE(measured, 1) << "a re-pick must make its step MEASURE its E(0)\n" << out;
    EXPECT_GE(carried, 5)  << "every later step starts at its committed D and carries E(0)\n" << out;
}

// GDM FROM A MOLECULE'S SAD SEED (OpenWork §3D "GDM from a molecule's SAD seed builds a broken first iterate", lane A 2026-12-07).
// H2O LDA gth-lda-valence dzvp on GDM from the default seed was refused at its first iterate (+35 Ha above the structure constants)
// while DIIS converged the same setup.  The claim: GDM from the seed converges, to the DIIS energy.
TEST(DZVP_H2O, LDA_GDM_ConvergesFromItsSADSeed)
{
    const auto setup=[](qchem::SCFAccelerators::Type t)
    { return MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::LDA, .pp="gth-lda-valence", .accelerator=t,
                                                                              .molecule={.basis="dzvp"}}); };
    auto diis=MoleculeCalculation::Prepare(setup(qchem::SCFAccelerators::Type::DIIS)).TakeValue();
    auto rd=diis->Converge();
    ASSERT_TRUE(rd) << rd.Error().details;
    auto gdm=MoleculeCalculation::Prepare(setup(qchem::SCFAccelerators::Type::GDM)).TakeValue();
    auto rg=gdm->Converge();
    ASSERT_TRUE(rg) << rg.Error().details;
    EXPECT_NEAR(rg->Energy(), rd->Energy(), 1e-6) << "GDM from the SAD seed lands on the DIIS energy";
}
