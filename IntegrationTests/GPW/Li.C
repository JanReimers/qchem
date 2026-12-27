// File: IntegrationTests/GPW/Li.C  GPW bcc Li (q1, imposed Oh, Becke XC, smeared metal): the THREADED multi-k run is a run, not a guess.
//
// OpenWork_History5 "THREADED multi-k run HANGS FOREVER" (closed 2026-11-02, lane A): before the delta fitter's per-block caches locked, a
// threaded multi-k Becke run either spun forever in a corrupted std::map or -- what this gate is for -- CONVERGED to a silently WRONG
// energy: lane H's Li_bcc_q1_k4_u at 8 threads read Etot -0.272725 vs -0.252040 serial (-20.7 mHa, almost all E_xc, no warning).  The
// Si k311 Fock bit-identity gates (UTResponse) passed through that defect, so this one runs the real thing: the deck, to convergence.
#include "gtest/gtest.h"
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <filesystem>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <nlohmann/json.hpp>
import qchem.Deck;
import qchem.Parallel;     // ScopedWorkerThreads -- one process runs the same deck at two thread counts
import qchem.Tests.Panel;  // panel::BasisDataDir (the in-tree VALENCE_LOWQ_VA file); VendoredState / RefreshPath (decks/states/)
import qchem.Tests.FixedD; // the fixed-D probe: a vendored state's energy with no SCF (IntegrationTests/GPW/FixedD.C)
import qchem.Reporting;    // the PP / functional policy rows the Li box runs file
import qchem.Policy;                            // policy::Rows: a run's policy rows, wherever they fired
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

namespace
{
namespace fs=std::filesystem;
// lane H's ~/Code/qchem6-runs/Li/mu/Li_bcc_q1_k4_u.json, inline: bcc a = 6.52145 bohr, Li q1, k444 (8 irreducible of 64), stated x 8 rasters.
nlohmann::json LiDeck()
{
    const double h=3.260725;
    return {
        {"structure",{{"name","Li_bcc"},{"lattice",{{"vectors_bohr",{{-h,h,h},{h,-h,h},{h,h,-h}}}}},{"atoms",{{{"el","Li"},{"frac",{0.0,0.0,0.0}}}}}}},
        {"kmesh",{4,4,4}},
        {"basis",{{"data","VALENCE_LOWQ_VA"},{"file",(qchem::panel::BasisDataDir()/"valence_lowq_va.bsd").string()},{"autoTrim",false}}},
        {"imposeSymmetry",true},{"xc",{{"mesh",{{"cellKind","Becke"}}}}},{"species",nlohmann::json::array({nlohmann::json::array({"Li",1})})},
        {"ortho","CholeskyPivoted"},{"orthoTol",1e-7},
        {"solid",{{"tolerances",{{"rasterX",8.0},{"vlocRasterX",8.0},{"xcRasterX",8.0}}},{"cutoffFactor",2.0}}},   // the ball stated (policy DensityBall): the start it always ran on
        {"accuracy",0},
        {"scf",{{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-7},{"smearingkT",0.001}}}};
}
double RunAt(int workers, const std::string& tag)
{
    qchem::ScopedWorkerThreads scope(workers);
    qchem::deck::RunSpec spec; qchem::deck::FromJson(LiDeck(), spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_li_thr_"+tag);
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    const auto out=qchem::deck::Run(spec, pv, dir);
    fs::remove_all(dir);
    EXPECT_TRUE(out.converged) << out.summary;
    return out.energy.value_or(0.0);
}
} // namespace

// Measured 2026-11-02 (lane A, rundeck): 1 / 2 / 8 / 8 threads -0.2520403163 / -0.2520403162 / -0.2520403180 / -0.2520403180, 10 iterations
// each.  The SAME thread count is bit-identical (the run-to-run fix holds); a DIFFERENT count is a different collocation partition, so it
// legitimately moves the last digits (OpenWork row 160's thread-count remainder) -- 1e-8 holds that and fails the 20.7 mHa defect 2e6 times over.
TEST(GPW_Li, k444_Becke_Imp_Smear_ThreadedRunIsReproducibleAndMatchesSerial_Long)
{
    const double e8a=RunAt(8, "8a"), e8b=RunAt(8, "8b"), e1=RunAt(1, "1");
    EXPECT_EQ(e8a, e8b) << "two runs at the SAME thread count must be bit-identical";
    EXPECT_NEAR(e8a, e1, 1e-8) << "threaded vs serial: only the partition's rounding (row 160) may separate them";
    // RE-JUDGED 2026-11-24 (lane A, the absolute pair routing): -0.2520403163 -> -0.2520400975 (+219 nHa; the thread figures above predate it).
    // Pin 10: eps 1e-12 gives -0.2520400975, every pair on the finest level -0.2520400974 -- the old value carried the relative rule's
    // routing error (~/Code/qchem6-runs/anchors/lane-a-pin10).
    // RE-JUDGED 2026-12-11 (lane A, pin 10; the static V_long route's quadrature floor on the absolute pair bound): -0.2520400975 ->
    // -0.2520401195 (-22 nHa).  The same deck with vlocEps + pairRoutingEps 1e-12: -0.2520401205, 1 nHa from the new value, 23 nHa from the
    // old (the static floor had left V_long lean).  ~/Code/qchem6-runs/anchors/lane-a-pairrouting/judge2/li_tight.log.
    EXPECT_NEAR(e1, -0.2520401195, 1e-8) << "the serial bcc Li q1 k444 state, routing-converged";
}

// ---------------------------------------------------------------------------------------------------------------------------------------
// GPW_LiBox: the Li ATOM with GTH-PADE-q3 (1s² 2s¹ in the valence) in a 12 bohr box -- the only SCF gate on a C3/C4 local PP.
//
// OpenWork §3 "Li GTH-PADE-q3 is NON-VARIATIONAL in GPW" (closed 2026-11-04, lane H; doc/Records/HubbardUHistory.md): Hermite3 sized its
// McMurchie-Davidson table by a fixed LMAX=3, and the C3/C4 short-range local terms (r⁴, r⁶ ⇒ per-axis powers 4 and 6) indexed past it.
// The analytic V_short matrix was 38% wrong and the atom fell 9-30 mHa BELOW CP2K ATOM's complete-basis value.  No suite test used a
// C3/C4 GTH (only Li q3 and Be q4 carry them), so a 1263-test sweep never saw it; GPW_UT LocalPPShortAnalyticMatchesGrid_C3C4 guards the
// operator, this guards the energy.
//
// THE ORACLES (2026-11-04; the like-for-like one re-run 2026-11-11 with OUR functional, lane H):
//   CP2K ATOM, complete basis, PADE   -7.3007906   a VARIATIONAL floor for any finite basis: falling below it is the defect's
//                                                  signature (PADE, not VWN5: the functionals differ by ~0.6 mHa here, the margin is 15 mHa).
//   CP2K QS GPW, this basis, L=12,    -7.2857130   XALPHA 2/3 + VWN5, i.e. OUR LDA (Dirac + VWN5); EPS_DEFAULT 1e-14, CUTOFF 2000/150.
//     Dirac + VWN5
//   ours, default grids               -7.2857135   0.5 μHa below it (grid-converged Becke 100/35: -7.2857129, 0.1 μHa).  Since
//                                                  D-BECKE-ENERGY-AUDIT (2026-11-24) the pilot sizes the Becke mesh from eps on an energy run
//                                                  too ((40,L29) -> (60,L29) here); on the old entry mesh the run sat 12.5 μHa above CP2K.
// The 0.64 mHa "gap" this gate once sat above was the FUNCTIONAL, not the code: the old oracle ran CP2K's XC_FUNCTIONAL PADE (the
// Goedecker-Teter-Hutter Padé LDA the GTH-PADE PPs are fitted with), -7.2850821, unchanged to 2e-10 at EPS_PGF_ORB 1e-30 / CUTOFF
// 3000/300.  With VWN5 on both sides q1 on this basis agrees to 15 μHa too (-0.1840431 vs CP2K -0.1840584).  OpenWork §3 row closed
// 2026-11-11; decks + outputs ~/Code/cp2k-runs/Li/atom/qs/li_q3_qs_L12{,_tight,_vwn5}.{inp,out}.
namespace
{
//! The Li q3 box deck under \a model ("LDA" | "PADE"): the same basis, box and grids for both oracles.
nlohmann::json LiBoxDeck(const std::string& model)
{
    return {
        {"structure",{{"name","Li_atom"},{"lattice",{{"vectors_bohr",{{12.0,0.0,0.0},{0.0,12.0,0.0},{0.0,0.0,12.0}}}}},
                      {"atoms",{{{"el","Li"},{"frac",{0.0,0.0,0.0}}}}}}},
        {"kmesh",{1,1,1}},
        {"basis",{{"data","VALENCE_LOWQ_VA"},{"file",(qchem::panel::BasisDataDir()/"valence_lowq_va_liq3.bsd").string()},{"autoTrim",true}}},
        {"species",nlohmann::json::array({nlohmann::json::array({"Li",3})})},{"multiplicity",2},{"model",model},
        {"ortho","CholeskyPivoted"},{"orthoTol",1e-7},
        {"scf",{{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-7}}}};
}
//! The PPFittedFunctional rows of the LAST filed run whose name starts with \a prefix (the deck files its run under its stem).
size_t PPFunctionalRows(const std::string& prefix)
{
    const auto& G=qchem::report::GlobalReport();
    const qchem::report::json* last=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(prefix,0)==0) last=&it.value();
    if (!last) throw std::logic_error("no filed run "+prefix);
    return qchem::policy::Rows(*last, "PPFittedFunctional").size();
}
//! The vendored state of the box under \a model (decks/states/<name>.h5), written by that model's cold gate below.
std::string LiBoxState(const std::string& model) {return "Li_q3_box12_"+model;}
//! Run the Li q3 box COLD under \a model; returns its outcome and how many PP / functional warnings its run filed.  It writes the state its
//! fixed-D twin restores, and prints the cp that refreshes it.
std::pair<qchem::deck::RunOutcome,size_t> RunLiBox(const std::string& model)
{
    nlohmann::json deck=LiBoxDeck(model);
    const std::string written=qchem::panel::RefreshPath(LiBoxState(model));
    deck["state"]={{"save",written}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_libox_q3_"+model);
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    auto out=qchem::deck::Run(spec, pv, dir);
    fs::remove_all(dir);
    qchem::panel::PrintRefresh(LiBoxState(model), written);
    return {out, PPFunctionalRows("Li_atom")};
}
} // namespace

TEST(GPW_LiBox, Γ_M2_CP2K_Long)
{
    const auto [out, warned]=RunLiBox("LDA");
    ASSERT_TRUE(out.converged) << out.summary;
    const double e=out.energy.value_or(0.0);
    EXPECT_GT(e, -7.3007906) << "below CP2K ATOM's complete-basis energy: the q3 local PP is non-variational again (the Hermite3 overrun class)";
    EXPECT_NEAR(e, -7.2857130, 5e-5) << "CP2K QS GPW on the same basis + box + functional (Dirac + VWN5); default grids sit 0.5 μHa off (12.5 before the pilot sized the Becke mesh)";
    // The policy fires once per Hamiltonian BUILD (the solid schedule builds one per SCF stage: two here), so the claim is that the
    // mismatch is REPORTED, not how many builds the schedule makes (no count pins).
    EXPECT_GE(warned, 1u) << "a GTH-PADE PP under LDA (Dirac + VWN5) files a PPFittedFunctional warn row (user ruling 2026-11-12)";
}

// THE PADE TWIN (user ruling 2026-11-12, OpenWork PADE row): the functional the GTH-PADE PPs were fitted with, stated, against the OLD
// oracle -- CP2K QS GPW, this basis, L=12, XC_FUNCTIONAL PADE: -7.2850821 (unchanged to 2e-10 at EPS_PGF_ORB 1e-30 / CUTOFF 3000/300;
// ~/Code/cp2k-runs/Li/atom/qs/li_q3_qs_L12{,_tight}.out).  Same grids as the VWN5 gate: 0.4 μHa off since the pilot sizes the Becke mesh (12.4 before).
// And the PP now MATCHES the run's functional, so the run files no PPFittedFunctional row.
TEST(GPW_LiBox, Γ_PADE_M2_CP2K_Long)
{
    const auto [out, warned]=RunLiBox("PADE");
    ASSERT_TRUE(out.converged) << out.summary;
    const double e=out.energy.value_or(0.0);
    std::printf("  [Li q3 PADE] E %.10f  CP2K PADE -7.2850821  diff %+.2e Ha\n", e, e+7.2850821);
    EXPECT_GT(e, -7.3007906) << "below CP2K ATOM's complete-basis PADE energy: non-variational";
    EXPECT_NEAR(e, -7.2850821, 5e-5) << "CP2K QS GPW, XC_FUNCTIONAL PADE, on the same basis + box";
    EXPECT_EQ(warned, 0u) << "a GTH-PADE PP under PADE matches: no PPFittedFunctional row";
}

// THE SHORT FIXED-D TWINS of the two gates above (lane A 2026-12-27; OpenWork "The two LiBox M2 CP2K long gates").  The cold gates take 13 min
// each, nearly all of it the grid pilot's audits and re-convergences.  Their CLAIM is an operator's: with a C3/C4 local PP, our Hamiltonian gives
// CP2K's energy on this basis, box and functional.  So it is read at the cold gate's converged D (decks/states/Li_q3_box12_<model>.h5) in ONE step.
//
// ONE DIFFERENCE from the producer, stated: raster x 10.55, the pilot's FIRST raise, where the producer ended on x 22 (45 s and 4.2 GB for this
// step; 20 s and 2.1 GB here).  The cold run says what that costs: its energy converged on x 10.55 is 1.33 uHa below the one on x 22, against the
// 5e-5 gate.  Every other tolerance is restated as the pilot settled it, so any OTHER difference refuses the restore by name.
//
// WHAT THE TWINS CANNOT SEE, and the cold gates (long tier, nightly) keep:
//   - the SCF PATH: the seed, the trim's effect on convergence, the Ladder, the basin, iteration counts.  An SCF that no longer reaches this D
//     leaves the twins green.
//   - the GRID PILOT: its raises 4.6 -> 10.55 -> 16.8 -> 22, the conditioning verdict behind the last two, its audits; and the policies that derive
//     vlocEps, the image tail, the pair routing and the screens from eps.  The twins STATE all of these.
//   - an error that x 22 would show and x 10.55 hides, or the reverse, below the 1.33 uHa between them.
// THE COLD GATES OWN THE STATES: refresh one only by the cp its gate prints, after a pin-10 re-judge.
namespace
{
//! One fixed-D step on the box under \a model: the probe, and how many PP / functional warnings its run filed.
std::pair<qchem::fixedD::Probe,size_t> ProbeLiBox(const std::string& model)
{
    nlohmann::json deck=LiBoxDeck(model);
    deck["accuracy"]=0;   // the grids are stated: no pilot
    deck["solid"]={{"cutoffFactor",2.0},{"tolerances",{{"rasterX",10.55},{"vlocRasterX",10.55},                                      // the difference
                   {"xcRasterX",8.22467033424113},{"vlocEps",1.0000000000000002e-06},{"imageTailEps",1.9681064954446942e-05},        // the producer's
                   {"pairRoutingEps",4.643035088574339e-06},{"densityEps",2e-9},{"screenEps",2e-9}}}};
    deck["mesh"]={{"cellKind","Uniform"},{"eCut",123.125}};
    deck["state"]={{"restartFrom",qchem::panel::VendoredState(LiBoxState(model))}};
    const std::string name="Li_q3_box12_fixed_D_"+model;
    qchem::fixedD::Probe p;
    {
        const qchem::report::Run run(name);
        p=qchem::fixedD::MeasureDeck(deck, {"gpw.rasterX", "gpw.vlocRasterX", "grids.raster"}, /*withRoutes*/false);
    }
    return {p, PPFunctionalRows(name)};
}
} // namespace

TEST(GPW_LiBox, Γ_Uni_M2_Saved_FixedDMatchesCP2K)
{
    const auto [p, warned]=ProbeLiBox("LDA");
    EXPECT_NEAR(p.E1, -7.2857130, 5e-5) << "CP2K QS GPW on the same basis + box + functional (Dirac + VWN5): the cold gate's claim, at its D";
    EXPECT_NEAR(p.E1, -7.2857144028, 1e-8) << "the Hamiltonian at the vendored D moved: re-judge by pin 10, never refresh";
    EXPECT_GE(warned, 1u) << "a GTH-PADE PP under LDA (Dirac + VWN5) files a PPFittedFunctional warn row";
}

TEST(GPW_LiBox, Γ_Uni_PADE_M2_Saved_FixedDMatchesCP2K)
{
    const auto [p, warned]=ProbeLiBox("PADE");
    EXPECT_NEAR(p.E1, -7.2850821, 5e-5) << "CP2K QS GPW, XC_FUNCTIONAL PADE, on the same basis + box: the cold gate's claim, at its D";
    EXPECT_NEAR(p.E1, -7.2850834408, 1e-8) << "the Hamiltonian at the vendored D moved: re-judge by pin 10, never refresh";
    EXPECT_EQ(warned, 0u) << "a GTH-PADE PP under PADE matches: no PPFittedFunctional row";
}

// THE LOWER SIDE OF THE FIRST-ITERATE REFUSAL (OpenWork "The periodic first-iterate refusal is a SCALE", lane H 2026-11-25).  The case that
// earned it: bcc Li q3 on a diffuse-augmented basis (s 0.04, p 0.06 kept; lambda_min(S) 7.6e-8 at Γ, the p 0.06 triplet) collapsed to -1418 Ha
// at iteration 1 on 2026-11-02 and iterated 24 h without complaint (~/Code/qchem6-runs/Li/mu/aug/).  Today's main gives a healthy first iterate
// on that deck (Γ -7.448 against the free pseudo-atom's -7.301: the S and Hamiltonian defects behind it were fixed in between), so the gate
// STATES a zero margin -- the floor is then the free atom itself, which a bonded cell's first iterate lies BELOW -- and asserts that the run is
// refused through the facade's Outcome, before a second iteration, naming the floor.  Before the lower side existed, this run converged.
namespace
{
const char* kLiQ3Aug =
    "Li q3 valgen block + a diffuse s 0.04 and p 0.06 (lane H 2026-11-01, ~/Code/qchem6-runs/Li/mu/aug/liq3_aug.bsd)\n"
    "PP-PROVENANCE Li=3\n!\nBASIS=\"Li q3 aug\"\n LI   0\n"
    " S   1  1.00\n  0.04 1.0\n P   1  1.00\n  0.06 1.0\n S   1  1.00\n  0.10 1.0\n S   1  1.00\n  0.24938984 1.0\n"
    " S   1  1.00\n  0.62195290 1.0\n S   1  1.00\n  1.55108733 1.0\n S   1  1.00\n  3.86825415 1.0\n S   1  1.00\n  9.64703269 1.0\n"
    " S   1  1.00\n  24.05871903 1.0\n S   1  1.00\n  60.00000000 1.0\n P   1  1.00\n  0.15 1.0\n P   1  1.00\n  0.40716264 1.0\n"
    " P   1  1.00\n  1.10520945 1.0\n P   1  1.00\n  3.00000000 1.0\n ****\n";
}
TEST(GPW_Li, Γ_Becke_Imp_RefusesAFirstIterateBelowTheFreeAtoms)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_li_floor");
    fs::remove_all(dir); fs::create_directories(dir);
    { std::FILE* f=std::fopen((dir/"liq3_aug.bsd").c_str(), "w"); ASSERT_TRUE(f); std::fputs(kLiQ3Aug, f); std::fclose(f); }
    const double h=3.260725;
    const nlohmann::json deck={
        {"structure",{{"name","Li_bcc"},{"lattice",{{"vectors_bohr",{{-h,h,h},{h,-h,h},{h,h,-h}}}}},{"atoms",{{{"el","Li"},{"frac",{0.0,0.0,0.0}}}}}}},
        {"kmesh",{1,1,1}},
        {"basis",{{"data","VALENCE_LOWQ_VA"},{"file",(dir/"liq3_aug.bsd").string()},{"autoTrim",false}}},
        {"imposeSymmetry",true},{"xc",{{"mesh",{{"cellKind","Becke"}}}}},{"species",nlohmann::json::array({nlohmann::json::array({"Li",3})})},
        {"ortho","CholeskyPivoted"},{"orthoTol",1e-7},
        {"solid",{{"tolerances",{{"rasterX",8.0},{"vlocRasterX",8.0},{"xcRasterX",8.0}}},{"firstIterateMargin",0.0},{"cutoffFactor",2.0}}},   // ball stated (DensityBall)
        {"accuracy",0},
        {"scf",{{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-7},{"smearingkT",0.001}}}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    const auto out=qchem::deck::Run(spec, pv, dir/"out");
    fs::remove_all(dir);
    EXPECT_FALSE(out.converged) << "a first iterate below the stated floor (the free atom, margin 0) is refused, not iterated";
    EXPECT_NE(out.summary.find("BELOW"), std::string::npos) << out.summary;
    EXPECT_NE(out.summary.find("free pseudo-atoms"), std::string::npos) << "the refusal names how its floor was derived: " << out.summary;
    EXPECT_NE(out.summary.find("To fix this"), std::string::npos) << out.summary;
}

// ---------------------------------------------------------------------------------------------------------------------------------------
// GPW_Li k666 PBE, Fermi-Dirac at kT 0.01 and 0.005 Ha: the ZERO-WIDTH ENERGY E(sigma->0) a smeared run reports (OpenWork §3E).
//
// Under smearing Etot is the free energy A = E - TS, which carries the width's bias: bcc Li at kT 0.01 Ha sits 57 meV/atom below
// E(sigma->0, k->inf) at every k (QE).  The run reports E(sigma->0) = A + TS/2 (Fermi-Dirac, Sommerfeld) as `Esigma0` and the record's
// `results.energySigma0`; a voltage reads that.  THE ORACLE is QE on the same PP, geometry, k mesh and widths (pw.x 400 Ry, Li.pbe-gth-q3,
// a = 3.44 A, Gamma-centred 6x6x6, smearing 'fd' degauss 0.02 / 0.01 Ry; ~/Code/qe-runs/Li/smear/scf_400_k6_fd_*.out), per atom:
//                         kT 0.01 Ha        kT 0.005 Ha
//   QE  A (F)            -7.47512659 Ha    -7.47314763 Ha
//   QE  -TS              -4.55954 mHa      -1.72454 mHa
//   QE  E(sigma->0)      -7.47284682       -7.47228536
// The basis (DZVP vs plane waves) and the stated grids move the ABSOLUTE energy by mHa, so the gate compares what the smearing owns:
// -TS at each width, and how A and E(sigma->0) move between the widths.  MEASURED 2026-12-10 (lane H, serial, ~70 s per run):
// -TS -4.41809 / -1.69120 mHa (-3.1 % / -1.9 % from QE: the basis's DOS at eps_F); dA -1.92973 mHa (QE -1.97896); dE(sigma->0) -0.56628
// mHa (QE -0.56146, 4.8 uHa apart).  At k6 the width still moves E(sigma->0) (the k error grows as kT falls, in both codes), so the claim is
// code-vs-code at a FIXED mesh, never "E(sigma->0) is width-independent" (that needs k16: QE's own k8 pair is 6 meV apart).
namespace
{
//! The deck at Fermi-Dirac \a kT, or with \a smearing (a `scf.smearing` object) when it is not null.
nlohmann::json LiPBEDeck(double kT, const nlohmann::json& smearing=nullptr)
{
    const double h=3.2503289343563244;   // a = 3.44 A, as QE's celldm(1) 6.500658
    return {
        {"structure",{{"name","Li_bcc"},{"lattice",{{"vectors_bohr",{{-h,h,h},{h,-h,h},{h,h,-h}}}}},{"atoms",{{{"el","Li"},{"frac",{0.0,0.0,0.0}}}}}}},
        {"model","PBE"},{"pp","gth-pbe-valence"},{"kmesh",{6,6,6}},
        {"basis",{{"data","DZVP_MOLOPT_SR_PBE"},{"angular","spherical"}}},
        {"imposeSymmetry",true},{"xc",{{"mesh",{{"cellKind","Becke"}}}}},
        {"solid",{{"tolerances",{{"rasterX",8.0},{"vlocRasterX",8.0},{"xcRasterX",8.0}}},{"cutoffFactor",2.0}}},   // the ball stated (policy DensityBall): the start it always ran on
        {"accuracy",0},
        {"scf", smearing.is_null() ? nlohmann::json{{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-7},{"smearingkT",kT}}
                                   : nlohmann::json{{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-7},{"smearing",smearing}}}};
}
struct Smeared { double A, E0; };
Smeared RunLiPBE(double kT, const std::string& tag, const nlohmann::json& smearing=nullptr)
{
    qchem::deck::RunSpec spec; qchem::deck::FromJson(LiPBEDeck(kT, smearing), spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_li_sigma0_"+tag);
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    const auto out=qchem::deck::Run(spec, pv, dir);
    nlohmann::json rec;
    { std::FILE* f=std::fopen(out.revision.c_str(), "r"); if (f) { rec=nlohmann::json::parse(f); std::fclose(f); } }
    fs::remove_all(dir);
    EXPECT_TRUE(out.converged) << out.summary;
    EXPECT_TRUE(out.energySigma0) << "a smeared run reports its zero-width energy";
    EXPECT_FALSE(out.energySigma0Formula.empty());
    EXPECT_TRUE(rec["results"].contains("energySigma0")) << "the record carries it for the voltage scripts";
    if (rec["results"].contains("energySigma0")) EXPECT_EQ(rec["results"]["energySigma0"].get<double>(), out.energySigma0.value_or(0.0));
    return {out.energy.value_or(0.0), out.energySigma0.value_or(0.0)};
}
} // namespace

TEST(GPW_Li, k666_Becke_PBE_Imp_Smear_TheZeroWidthEnergyMatchesQE_Long)
{
    const Smeared a=RunLiPBE(0.01, "010"), b=RunLiPBE(0.005, "005");
    const double mTS_a=2.0*(a.A-a.E0), mTS_b=2.0*(b.A-b.E0);   // E(sigma->0) = A + TS/2  =>  -TS = 2(A - E(sigma->0))
    std::cout<<std::setprecision(10)<<"[sigma->0] -TS "<<mTS_a<<" / "<<mTS_b<<"  dA "<<a.A-b.A<<"  dE0 "<<a.E0-b.E0<<std::endl;
    // -TS: the DOS at eps_F, a basis property (DZVP vs PW): 6 % holds the measured 3.1 % with room and fails a missing or doubled entropy.
    EXPECT_NEAR(mTS_a/-4.55954e-3, 1.0, 0.06);
    EXPECT_NEAR(mTS_b/-1.72454e-3, 1.0, 0.06);
    // A moves 3.5x more than E(sigma->0) between the widths, in both codes: the free energy's kT^2 bias, removed.
    EXPECT_NEAR((a.A-b.A)/-1.97896e-3, 1.0, 0.06);
    EXPECT_NEAR(a.E0-b.E0, -0.56146e-3, 3e-5) << "E(sigma->0) moves with the width as QE's does (the k6 k error), 1 meV";
}

// METHFESSEL-PAXTON (order 1) AND COLD SMEARING on the same deck, sigma 0.01 Ha, against QE's `mp` / `mv` at degauss 0.02 Ry, k6
// (~/Code/qe-runs/Li/smear/scf_400_k6_{mp,mv}_0.02.out), per atom:  QE A(mv) -7.47230249, -TS -0.67753 mHa; A(mp) -7.47215591,
// -TS -0.55745 mHa; A(fd, kT 0.01) -7.47512659.  The basis moves the absolute energies, so the gate compares each flavour's -TS and its
// A minus the Fermi-Dirac A at the same mesh, both codes.  MEASURED 2026-12-10 (lane H, stated grids): -TS mv -0.66496 / mp -0.54743 mHa
// (-1.9 / -1.8 %); A(mv) - A(fd) 2.7617 mHa (QE 2.8241), A(mp) - A(fd) 2.9007 (QE 2.9707).  Their E(sigma->0) IS A (weight 0).
TEST(GPW_Li, k666_Becke_PBE_Imp_Smear_ColdAndMethfesselPaxtonMatchQE_Long)
{
    const Smeared fd=RunLiPBE(0.01, "fd");
    const Smeared mv=RunLiPBE(0.01, "mv", {{"kind","mv"},{"width",0.01}});
    const Smeared mp=RunLiPBE(0.01, "mp", {{"kind","mp"},{"width",0.01},{"order",1}});
    EXPECT_EQ(mv.E0, mv.A) << "cold smearing's zero-width estimate is A itself";
    EXPECT_EQ(mp.E0, mp.A) << "MP order 1's zero-width estimate is A itself";
    std::cout<<std::setprecision(10)<<"[sigma->0] A(mv)-A(fd) "<<mv.A-fd.A<<"  A(mp)-A(fd) "<<mp.A-fd.A<<std::endl;
    EXPECT_NEAR((mv.A-fd.A)/2.82410e-3, 1.0, 0.05) << "cold vs Fermi-Dirac at the same mesh, as QE";
    EXPECT_NEAR((mp.A-fd.A)/2.97068e-3, 1.0, 0.05) << "MP1 vs Fermi-Dirac at the same mesh, as QE";
}
