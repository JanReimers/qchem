// File: UnitTests/M_DFT.C  Molecular un-polarized Xalpha-DFT total-energy tests (facade-driven).
//
// Production path: qchem::MoleculeCalculation builds the BasisSet::Gaussian::Factory PolarizedGaussian (M&D)
// basis; the Xalpha DFT Hamiltonian adds the fitted Coulomb + Xalpha exchange on a numerical mesh.  We
// drive a full SCF for N2 and water through the facade and check the converged total energy against a
// reference -- the same total-energy check used for the atom A_DFT tests.
//
// Migrated off the QchemTester/TestMolecule scaffold (OpenWork D).  The facade auto-selects the SAD seed
// AND DIIS-from-start for DFT (RunOptions: model is DFT -> EMax=100 so the [F,D] gate never blocks DIIS),
// which is exactly the DIIS_FromStart + SAD recipe the scaffold set by hand here -- so anchors are
// byte-for-byte the scaffold values.
//
// RE-ANCHORED TWICE on 2026-10-31 (lane B), each move judged per pin 10 against PySCF (scripts/pyscf_molecule_oracle.py):
//   1. the CONVERGED default XC mesh (MHL 80 / Lebedev 29; 30 / 5 was 20 mHa/atom low on water);
//   2. the fit bases keep their d LMultiplets (they dropped them: the Coulomb fit 4-62 mHa low) AND the Vxc default is the δ basis
//      (user ruling "δ default, A1 kept").  The INDEPENDENT ROUTE is PySCF with the SAME A1_coul Coulomb fit and exact XC: the
//      default (δ) anchors sit on it to 6-16 μHa.  The A1 Vxc fit (VxcFit::Auxiliary) keeps its own gates below, 1-6 mHa off.
#include "gtest/gtest.h"
#include <cmath>
#include <stdexcept>
#include <iostream>
#include <iomanip>
#include <string>

import qchem.MoleculeCalculation;            // MoleculeCalculation, RunOptions, Model, Angular
import qchem.SCFCap;                             // IterationBudget: the convergence PANEL's budget (doc/SCFRobustnessPlan.md §4)
import qchem.Policy;                 // Rows
import qchem.Reporting;
import qchem.SCFParams;              // SCFParams (the O2 runs converge once, on their own recipe)
import qchem.StructureData;        // GetMolecule("H2O") -- the shared water geometry (D-MAKEWATER)
import qchem.Structure;              // Molecule, Atom
import qchem.Types;                  // Vector3D
import qchem.Hamiltonian.Types;   // VxcFit
import qchem.ChargeDensity.Seed;   // SeedStrategy (the Ionic SAD gates)
import qchem.Tests.MoleculeHarness;   // the molecule makers, kTight60/80, and the run-and-compare drivers
import qchem.Tests.Panel;             // VendoredState / RefreshPath / PrintRefresh (decks/states/: the TeF6 fixed-D gate)
using namespace qchem;
using namespace qchem::tests;

// Anchors are the converged Xalpha total energies (deterministic regression sentinels -- "did E
// move", NOT the physical energy; exchange-only Xalpha at these alphas is not calibrated to it).
TEST(DZVP_N2, Xalpha_MatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeN2(), {.model=Model::Xalpha, .xalpha=0.75197, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    // RE-JUDGED 2026-11-22 (pin 10, lane S; user ruling "Yes, δ default"): the Hartree is the δ fit now, not A1_coul.  From -109.2281129068
    // (the A1_coul Coulomb fit, 0.92 mHa low); PySCF EXACT J and XC -109.22719891, 6.1 μHa away.  Earlier: -109.225960 (A1 Vxc fit, d-less
    // Coulomb fit) and -109.21679 at 2e-3 RELATIVE (0.2 Ha!) on the 30/5 mesh.
    // RE-JUDGED 2026-11-28 (pin 10, lane S; user ruling 2026-11-27, policy CoulombRoute): nothing stated now takes the route heuristic's pick, exact J.
    // From -109.2271928297 (δ): -9.19 μHa = -ΔE_H(δ audit) -6.50 + the XC mesh (the δ run's Poisson audit climbed to (120, 35)) -2.69;
    // PySCF exact J 3.1 μHa away (was 6.1).
    EXPECT_NEAR(calc->Energy(), -109.2272020160, 1e-5);
    EXPECT_NEAR(calc->Energy(), -109.22719891, 2e-5) << "ORACLE: PySCF, exact J and XC";
}

TEST(DZVP_H2O, Xalpha_MatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::Xalpha, .xalpha=0.74000, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    // CONVERGED Xalpha total energy (the facade's auto DIIS-from-start): [F,D] and Δρ reach ~1e-13 by
    // ~iter 14, virial V/K = -2.006 (the correct ~-2, vs the buggy -2.11).  A true converged regression
    // sentinel.  (Was -76.123348 interim limit-cycle, -79.414120 stale-cache, -76.149301 on the 30/5 mesh -- 48 mHa low, inside
    // the old 2e-3 relative -- and -76.100897 on the A1 Vxc fit with a d-less Coulomb fit.)
    // RE-JUDGED 2026-11-22 (pin 10, lane S; user ruling "Yes, δ default"): from -76.1069880486 (the A1_coul Coulomb fit, 2.2 mHa low);
    // PySCF EXACT J and XC -76.10476847, 9.6 μHa away.
    // RE-JUDGED 2026-11-28 (pin 10, lane S; user ruling 2026-11-27, policy CoulombRoute): nothing stated now takes the route heuristic's pick, exact J.
    // From -76.1047780883 (δ): +9.29 μHa = -ΔE_H(δ audit) +9.74 + the XC mesh ((100, 29) -> (80, 29)) -0.45; PySCF exact J 0.33 μHa away.
    EXPECT_NEAR(calc->Energy(), -76.1047687980, 1e-5);
    EXPECT_NEAR(calc->Energy(), -76.10476847, 3e-5) << "ORACLE: PySCF, exact J and XC";
}

// --- The spherical-Gaussian (PG_Spherical) basis through the DFT path -----------------------------
// angular=Spherical selects the real-solid-harmonic orbital basis AND a spherical fit (auxiliary) basis
// (PG_Spherical::EFit_IBS, via the orbital IBS's CreateCDFit/CreateVxcFit).  The spherical Xalpha energy
// lands ~0.09 Ha ABOVE the Cartesian -- larger than HF's ~3 mHa orbital-only gap because the FIT basis
// also goes spherical (contaminant-free -> fewer auxiliary functions -> a different, poorer density fit).
// That gap is a genuine basis difference, not an error: the fit kernels are validated correct by
// M_Spherical.fit_kernels.  So this is purely a "did E move" regression anchor, with a loose sanity bound.
TEST(DZVP_H2O, Sph_Xalpha_MatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::Xalpha, .xalpha=0.74000, .molecule={.basis="dzvp", .angular=Angular::Spherical}})).TakeValue(); (void)calc->Converge();
    EXPECT_NEAR(calc->Energy(), -76.1069880486, 0.05);                 // sanity: same ballpark as Cartesian
    // RE-JUDGED 2026-11-22 (pin 10, lane S; user ruling "Yes, δ default"): the Hartree is the δ fit, so no spherical view of a Cartesian fit
    // file is involved any more.  From -76.1075980849 (the spherical A1_coul view, 3.5 mHa low); PySCF spherical dzvp, EXACT J and XC
    // -76.10410443, 9.8 μHa away.  0.66 mHa ABOVE the Cartesian (the spherical orbital space is the smaller one).
    // RE-JUDGED 2026-11-28 (pin 10, lane S; user ruling 2026-11-27, policy CoulombRoute): nothing stated now takes the route heuristic's pick, exact J.
    // From -76.1041141992 (δ): +9.44 μHa = -ΔE_H(δ audit) +9.89 + the XC mesh ((100, 29) -> (80, 29)) -0.45; PySCF exact J 0.33 μHa away.
    EXPECT_NEAR(calc->Energy(), -76.1041047565, 1e-5);
    EXPECT_NEAR(calc->Energy(), -76.10410443, 3e-5) << "ORACLE: PySCF spherical, exact J and XC";
}

// Polarized Xalpha water through the facade's DEFAULT (auto SAD) seed.  This used to SEGFAULT: the SAD seed
// is a spin-agnostic total density, and the polarized Vxc null-derefed when its dynamic_cast<Polarized_CD>
// of the seed failed (the assert was compiled out in Release).  Fixed in FittedVxcPol::GetMatrix -- a
// spin-unpolarized seed (rho_up=rho_down=rho/2) maps each channel's iteration-0 Vxc to the unpolarized Vxc
// of the total density.  Water is closed shell, so with the SAME alpha the polarized run must converge to
// the SAME energy as the unpolarized anchor -- and it does, to ~1e-11 (confirming a correct seed Fock).
TEST(DZVP_H2O, Xalpha_Pol_eqUnPol)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.spin=SpinGroup::Polarized, .model=Model::Xalpha, .xalpha=0.74000, .scf=kTight60, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    // Polarized water Xalpha is the oscillatory case (commutator ~2-4; see M_Sym RunDFT) -- it needs more
    // iterations + damping than the facade's quick default, so re-Converge with tight params (DIIS already
    // drives from the start for DFT).
    ASSERT_TRUE(calc->Converge());
    EXPECT_NEAR(calc->Energy(), -76.1047687980, 1e-5);   // == the unpolarized Xalpha anchor (re-judged 2026-11-28, the route heuristic's exact J)
}

// Spin-native (polarized) parameter-free LDA water (Dirac exchange + spin-native VWN5 correlation) through
// the facade's auto SAD seed -- OpenWork B2: Ham_DFTcorr_P + FittedVcorrPol.  Water is closed shell, so at
// convergence zeta=0 everywhere and the polarized run must collapse to the UNPOLARIZED LDA anchor
// (DZVP_H2O.LDA_Anchor = -75.8794551).  This exercises the new polarized correlation term end to end:
// the SAD-seed fallback (rho_up=rho_down=rho/2), the per-spin v_c^sigma fit, and the two-channel E_c.
TEST(DZVP_H2O, LDA_Pol_eqUnPol)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.spin=SpinGroup::Polarized, .model=Model::LDA, .scf=kTight60, .molecule={.basis="dzvp"}})).TakeValue();
    ASSERT_TRUE(calc->Converge());
    EXPECT_NEAR(calc->Energy(), -75.8772997308, 1e-6);   // collapses to the unpolarized LDA anchor (closed shell; re-judged 2026-11-28, the route heuristic's exact J)
}

// OPEN-SHELL through the facade multiplicity knob (OpenWork B4): triplet O2 (16 e-, multiplicity 3 =>
// nUp=9, nDown=7).  multiplicity>1 auto-promotes the calc to SpinGroup::Polarized, builds Molecule_EC(9,7), and
// runs spin-native LDA.  The spin texture is real here (the half-filled pi* gives the triplet), so this
// genuinely exercises zeta!=0 -- not the closed-shell collapse the WaterPolarized tests hit.  "Did E move"
// regression sentinel (converged spin-native LDA total energy).
TEST(DZVP_O2, LDA_M3_MatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeO2(), {.multiplicity=3, .model=Model::LDA, .scf=kTight80, .molecule={.basis="dzvp"}})).TakeValue();
    ASSERT_TRUE(calc->Converge());
    // RE-JUDGED 2026-11-22 (pin 10, lane S; user ruling "Yes, δ default"): from -149.3006843396 (the A1_coul Coulomb fit, 1.5 mHa low);
    // PySCF UKS EXACT J and XC -149.29917753, 20 μHa away (eps x N_atoms = 2e-5).  Earlier -149.263716 on the A1 per-spin Vxc fit with a
    // d-less Coulomb fit -- 35.5 mHa above PySCF exact, which a row once blamed on the polarized machinery; it was the fit.
    // RE-JUDGED 2026-11-28 (pin 10, lane S; user ruling 2026-11-27, policy CoulombRoute): nothing stated now takes the route heuristic's pick, exact J.
    // From -149.2991575707 (δ): -25.5 μHa = -ΔE_H(δ audit) -20.1 + the XC mesh ((120, 47) -> (80, 29)) -5.2 (+0.2 left, second order in
    // D); PySCF UKS exact J 5.5 μHa away (was 20).
    EXPECT_NEAR(calc->Energy(), -149.2991830548, 1e-4);
    EXPECT_NEAR(calc->Energy(), -149.29917753, 3e-5) << "ORACLE: PySCF UKS, exact J and XC";
}

// THE SPIN-RESOLVED MOLECULAR SAD SEED on the O2 triplet (OpenWork §2 "Molecular spin-resolved SAD seed", lane B 2026-11-16).  The O entry of
// each seed library carries its Hund pair (moment 2): the valence O q6 under the GTH pseudopotential, the all-electron O since the light
// open-shell neutrals were regenerated with their pairs (the same day).  So the polarized run's Auto seed (SAD) plants each O's triplet, scaled
// by one factor to the run's moment nUp - nDown = 2 (two O triplets plant 4).  The claim: it reaches the triplet the core guess reaches.
TEST(LOWQVB_O2, LDA_M3_TheSpinResolvedSeedReachesTheCoreGuessState)
{
    SpinResolvedSeedReachesTheCoreGuessState({.multiplicity=3, .model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="valence_lowq_vb"}}, "PP");
}
TEST(DZVP_O2, LDA_M3_TheSpinResolvedSeedReachesTheCoreGuessState)
{
    SpinResolvedSeedReachesTheCoreGuessState({.multiplicity=3, .model=Model::LDA, .molecule={.basis="dzvp"}}, "all-electron");
}

// REGRESSION for the O2-HF-triplet SEGV: the polarized level display (tBlocked_WF::DisplayEigenPolarized) crashed on
// an open-shell level present in only ONE spin channel (find() is UB-in-Release on a miss).  Fixed via
// EnergyLevels::FindOrNull + labelling from the always-valid combined el.qns.  This runs it with Verbose ON
// (the crash path) and pins the converged HF triplet energy.  "Did E move" + no-crash.
TEST(DZVP_O2, HF_M3_DisplaysItsOneChannelLevels)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeO2(), {.multiplicity=3, .model=Model::HF, .scf=kTightHF_Verbose, .molecule={.basis="dzvp"}})).TakeValue();
    ASSERT_TRUE(calc->Converge());   // Verbose => DisplayEigen (the crash path)
    EXPECT_NEAR(calc->Energy(), -149.6295470276, 1e-4);   // converged HF triplet O2
}

// Physics check that the spin channel is doing real work: the triplet ground state must lie BELOW the
// closed-shell singlet (Hund's rule).  A flat/zero gap would mean the open-shell occupation silently
// collapsed to closed shell -- the failure mode B3/B4 exist to prevent.
TEST(DZVP_O2, LDA_M3_LiesBelowTheSinglet_Panel)   // PANEL case 11: a degenerate partly filled level (smeared singlet)
{
    qchem::IterationBudget budget(55, "O2 triplet + smeared singlet (molecular, degenerate pi*; 46 measured at kT 1e-2, 2026-10-31 -- "
                                      "was 26 at kT 1e-4 with the d-less Coulomb fit)");
    // The closed-shell SINGLET has two electrons for the exactly degenerate pi*x / pi*y pair: a single integer determinant
    // flips them between the two every iteration and never converged (2026-10-29, the cap guard).  A smearing occupies the
    // pair EVENLY -- the symmetric closed-shell singlet, still above the triplet by the exchange the triplet gains.  kT 1e-2,
    // NOT a fudge (2026-10-31): an exactly degenerate open shell has no integer-aufbau fixed point, and kT must exceed the
    // splitting the anisotropic Hartree re-opens -- kT 1e-4 converged only while the fit basis lacked its d LMultiplets (a spherical
    // Hartree); with them it sloshes at kT 1e-4 and 1e-3 under DIIS, GDM and Ladder alike ("smear wider than the splitting you
    // are curing", GPW_SiBox).  Compared on the INTERNAL energy E = A - (-TS), the free energy's entropy left out.
    // Integer occupations for the triplet (pi*x up, pi*y up: no tie).
    auto run = [](int mult) {
        SCFParams p{.NMaxIter = 100, .MinΔρPerElectron = 1e-7, .MinVirial = 1e2, .MinFD = 2e-8,
                    .StartingRelaxRo = 0.5, .MergeTol = 1e-4, .Verbose = false};
        if (mult==1) p.SmearingkT=1e-2;   // open row: doc/OpenWork.md §3 "Molecular SCF cannot converge a DEGENERATE open-shell density at small kT"
        auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeO2(), {.multiplicity=mult, .model=Model::LDA, .scf=p, .molecule={.basis="dzvp"}})).TakeValue(); (void)c->Converge();
        EXPECT_TRUE(c->IsConverged()) << "multiplicity " << mult;
        const auto E=c->EnergyTerms();
        return E.GetTotalEnergy()-E["MinusTS"];   // the internal energy (the -TS of a smeared run left out; 0 for the triplet)
    };
    const double triplet = run(3);   // nUp=9, nDown=7  (SpinGroup::Polarized, auto)
    const double singlet = run(1);   // nUp=8, nDown=8  (closed shell)
    EXPECT_LT(triplet, singlet - 0.01);   // triplet is the ground state, by a clear margin
}

// A multiplicity whose parity disagrees with Ne must be rejected, not silently miscounted: water has 10
// electrons (even), so a doublet (multiplicity 2 => 2S=1, odd) is impossible.  Refused at the setup's user door (B4 validation).
// (Until 2026-11-14 this asked for basis "sto-3g", which is not registered, so it passed on the BASIS lookup's throw and never reached
// the multiplicity check.)
TEST(DZVP_H2O, LDA_M2_IsRefused)
{
    const auto refused=MoleculeSetup::Admit(qchem::StructureData::GetMolecule("H2O"), {.multiplicity=2, .model=Model::LDA, .molecule={.basis="dzvp"}});
    ASSERT_FALSE(refused);
    EXPECT_EQ(refused.Error().policy, "SpinMultiplicity");
}

// TeF6 SPHERICAL under a pseudopotential -- the case the OpenWork row "a spherical molecular PP run dies on its first H at radial
// meshes of 50 points or more" was filed on (lane B, 2026-11-05: "Invalid setup of symmetric matrix" at the first diagonalisation for
// (50,17) (50,29) (80,29) (150,29) (200,35); (30..40,17) ran, Cartesian ran every rung).  FIXED AT HEAD, CAUSE UNIDENTIFIED (lane B,
// 2026-11-12, doc/Records/OpenWork_History5.md): every rung converges in 11 iterations, and no spherical orbital or A1 fit function is
// non-finite at any mesh point or at a nucleus.  This is the crash recipe itself: the core seed, DIIS, the first failing mesh, stated.
TEST(MOLOPTSR_TeF6, Sph_RIJ_LDA_CoreGuess_Converges_Long)
{
    RunOptions o{.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="dzvp_molopt_sr_gth"}};
    o.species = {{"Te", 6}};                                    // the basis's Te block is q6 (its PP-PROVENANCE line)
    o.molecule.angular    = Angular::Spherical;
    o.seed       = ChargeDensity::SeedStrategy::CoreGuess;
    MoleculeQuadratureMesh(o).nRadial = 50; MoleculeQuadratureMesh(o).angularDegree = 17;                // the first rung that died
    o.coulomb.auxBasis = "A1_coul";   // the recipe's Hartree, STATED: the δ default (user ruling 2026-11-22) on this coarse mesh is 35 mHa off
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeTeF6(), o)).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result()) << "the 2026-11-05 crash recipe must converge";
    EXPECT_NEAR(calc->Energy(), -153.4149661057, 1e-5);             // anchor at the stated (50,17)
    EXPECT_NEAR(calc->Energy(), -153.4140873524, 2e-3) << "the (200,35) value: (50,17) is 0.9 mHa off it, the coarse mesh's own error";
}

// AN ALL-ELECTRON MOLECULE PAST NEON STARTS FROM SAD (OpenWork §3 "The default SAD seed stops at Ne", lane B 2026-11-13): the all-electron
// seed library held Z 1-10 only, so these took the core guess with a WARN (before 3afed2228 they died on an uncaught throw).  The library
// now holds every element NIST tabulates (scripts/gen-ae-seeds), and the Auto seed reads it: the SAD start reaches the SAME converged
// state as the core guess -- a seed changes the path, never the answer.
TEST(DZVP_H2S, LDA_eqCoreGuess)    { ExpectSADMatchesCoreGuess(MakeH2S(),  "dzvp", 1e-6); }
// The TeF6 run is also the COLD OWNER of decks/states/TeF6_LDA_dzvp.h5 (its SAD run's converged state), the D of the fixed-D gate below.
TEST(DZVP_TeF6, LDA_eqCoreGuess_Long)
{
    const std::string written=qchem::panel::RefreshPath("TeF6_LDA_dzvp");
    ExpectSADMatchesCoreGuess(MakeTeF6(), "dzvp", 1e-6, written);
    qchem::panel::PrintRefresh("TeF6_LDA_dzvp", written);
}

// TeF6 ALL-ELECTRON AT A FIXED D AGAINST PySCF (lane G 2026-12-21; OpenWork §3 history "TeF6 misses eps", a misreading: the run's first
// CONVERGED line is the stage on the pilot's starting mesh, the answer is the pilot's re-convergence).  No other test checks TeF6's
// absolute energy.  The vendored state (the cold owner above) restores EXACTLY, its XC mesh with it (the pilot's (120, 29)), so the first
// iterate is the energy at the saved D: a change to any term at that D moves it, with no SCF in between.
// ORACLE: PySCF 2.14 RKS lda,vwn, Cartesian, the same dzvp.bsd text (Te, F), exact J, atom grid 400x1202: -7203.364776397 (300x974
// -7203.364776534, 200x590 -7203.364768833: converged < 1 uHa); ~/Code/pyscf-runs/TeF6/tef6_lda_dzvp_grid.py.  Ours -7203.3647798, -3.4 uHa,
// inside eps = 1e-5 (the run's own target; its mesh pilot sized the XC mesh for it).
// LONG, not short: 131 s, most of it the exact-J ERI4 tensor build (75 s), and exact J is what PySCF's number is (the delta Hartree misses
// eps on all-electron TeF6, OpenWork §3).  The times are our own engine's.  Still 2.6x
// cheaper than its cold owner (337 s), and it needs no SCF: one iteration at the restored D.
TEST(DZVP_TeF6, LDA_Saved_MatchesPySCF_Long)
{
    constexpr double kPySCF=-7203.364776397, kAnchor=-7203.364779812;
    Iterates it;
    auto r=MoleculeCalculation::Restart(qchem::panel::VendoredState("TeF6_LDA_dzvp"),
                                        MoleculeSetup::Resolve(MakeTeF6(), {.model=Model::LDA, .molecule={.basis="dzvp"}}), {}, it.Sink());
    ASSERT_TRUE(r) << r.Error().details;
    ASSERT_TRUE((*r)->RestartedFrom());
    EXPECT_TRUE((*r)->RestartedFrom()->exact) << "the vendored state must resume exactly: its XC mesh and every setting";
    ASSERT_TRUE((*r)->Result());
    ASSERT_FALSE(it.E.empty());
    std::cout << "[fixed D] TeF6 LDA/dzvp first iterate E = " << std::setprecision(12) << it.E.front() << ", converged " << (*r)->Energy() << std::endl;
    EXPECT_NEAR(it.E.front(), kAnchor, 1e-7) << "the energy at the vendored D (anchor; re-judge against the oracle, pin 10)";
    EXPECT_NEAR(it.E.front(), kPySCF, 1e-5) << "ORACLE: PySCF at the grid-converged limit, within eps";
    EXPECT_NEAR((*r)->Energy(), it.E.front(), 1e-7) << "the restored D is converged: the restart stays at it";
}

// THE AUXILIARY Vxc FIT (VxcFit::Auxiliary -- the Gaussian A1 set), kept as a strategy since δ became the default (user ruling
// "δ default, A1 kept"; pin 30: it keeps the ONE XC term honest over every fit basis).  At xc.rho exact (the W cell) the one XC term
// runs it as the fitted-potential sampler: E is the exact XC of rho[D], H the A1 fit of v.  Until FittedVxc's retirement (2026-11-15)
// eps was fitted for E as well, 1-6 mHa off PySCF with the SAME A1_coul Coulomb fit and exact XC; now 2-80 μHa, second order.
TEST(DZVP_H2O, RIJ_AuxVxc_LDA_MatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::LDA, .vxcFit=Hamiltonian::VxcFit::Auxiliary, .coulomb={.auxBasis="A1_coul"}, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    // The Hartree is STATED as A1_coul so the oracle (PySCF's A1_coul J-fit route) stays like-for-like: the δ default (user ruling 2026-11-22)
    // would move this cell by the A1 Coulomb fit's own 2.1 mHa.
    // RE-JUDGED 2026-11-15 (pin 10, lane S): FittedVxc retired.  The cell's E is now the exact XC of rho[D] on the run's mesh (FittedVxc fitted eps
    // for E too, the -1.4 mHa it sat off PySCF); only H still sees the A1 fit of v, a second-order error in E.  From -75.8808368818.  Independent
    // route: PySCF's exact XC, 2.1 μHa away (was 1.39 mHa).
    EXPECT_NEAR(calc->Energy(), -75.8794494584, 1e-5);   // anchor
    EXPECT_NEAR(calc->Energy(), -75.87944736, 2e-5) << "ORACLE: PySCF A1_coul J-fit route, exact XC; the gap is the A1 fit of v in H (second order)";
}

// V-FIT-AXES step 1 (lane S 2026-11-25): the deck's charge-constraint axis reaches the run's Hartree fit.  Unconstrained, the Coulomb
// least-squares fit has (ρ|ρ̃) = (ρ̃|ρ̃) at EVERY density, so the run's diagnostics EeeFit and EeeFitFit agree to roundoff; under the
// default (Dunlap's charge constraint) they part.  Neither run pins an energy: this gate is that the stated axis is the one that ran.
TEST(DZVP_H2O, RIJ_LDA_TheChargeConstraintAxisReachesTheRun)
{
    auto run=[](Hamiltonian::ChargeConstraint con)
    {
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"),
                      {.model=Model::LDA, .coulomb={.fit=Hamiltonian::CoulombFit::Auxiliary, .constraint=con, .auxBasis="A1_coul"},
                       .molecule={.basis="dzvp"}})).TakeValue();
        (void)calc->Converge();
        EXPECT_TRUE(calc->IsConverged());
        const auto E=calc->EnergyTerms();
        return std::pair{E.Diagnostic("EeeFit"), E.Diagnostic("EeeFitFit")};
    };
    const auto [uFit, uFitFit]=run(Hamiltonian::ChargeConstraint::None);
    const auto [cFit, cFitFit]=run(Hamiltonian::ChargeConstraint::Auto);
    ASSERT_GT(uFit, 1.0) << "the diagnostics are filed";
    EXPECT_NEAR(uFit, uFitFit, 1e-10*uFit) << "unconstrained: the robust and plain energies are one";
    EXPECT_GT(std::fabs(cFit-cFitFit), 1e-8) << "the default (constrained) fit is not the unconstrained one";
}

TEST(DZVP_O2, RIJ_AuxVxc_LDA_M3_MatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeO2(), {.multiplicity=3, .model=Model::LDA, .vxcFit=Hamiltonian::VxcFit::Auxiliary, .coulomb={.auxBasis="A1_coul"}, .scf=kTight80, .molecule={.basis="dzvp"}})).TakeValue();
    ASSERT_TRUE(calc->Converge());
    // RE-JUDGED 2026-11-15 (pin 10, lane S): FittedVxc retired (see DZVP_H2O.RIJ_AuxVxc_LDA_MatchesPySCF).  From -149.3018824495.  Independent routes: our δ cell
    // (DZVP_O2.LDA_M3_MatchesPySCF) -149.3006843397, 7.5 μHa BELOW (the variational minimum: the fitted v only perturbs D), and PySCF 2.2 μHa away.
    EXPECT_NEAR(calc->Energy(), -149.3006768238, 1e-4);   // anchor
    EXPECT_NEAR(calc->Energy(), -149.30067460, 2e-5) << "ORACLE: PySCF UKS A1_coul J-fit route, exact XC; the gap is the A1 fit of v in H (second order)";
}

// F2 GTH q7 (the case the "Molecular PP route is 4 mHa/atom off CP2K" row was filed on) on BOTH routes: the δ default is CP2K's
// number to 1.4 mHa (PySCF's own A1_coul J-fit route to 57 μHa) -- the PP route was never the defect.
TEST(LOWQVB_F2, LDA_MatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeF2(), {.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="valence_lowq_vb"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    // RE-JUDGED 2026-11-22 (pin 10, lane S; user ruling "Yes, δ default"): the Hartree is the δ fit.  From -48.2018945557 (the A1_coul Coulomb
    // fit, 1.35 mHa low); PySCF EXACT J and XC -48.20054460, 1.6 μHa away; CP2K -48.20058, 37 μHa.  (2026-11-05: the closed-form PP
    // integrals moved it +4.2e-5.)
    // RE-JUDGED 2026-11-28 (pin 10, lane S; user ruling 2026-11-27, policy CoulombRoute): nothing stated now takes the route heuristic's pick, exact J.
    // From -48.2005429519 (δ): -3.86 μHa = -ΔE_H(δ audit) -1.20 + the XC mesh ((120, 35) -> (80, 29)) -2.66; PySCF exact J 2.2 μHa away.
    EXPECT_NEAR(calc->Energy(), -48.2005468142, 1e-5);   // anchor (the route heuristic's exact J)
    EXPECT_NEAR(calc->Energy(), -48.20054460, 2e-5) << "ORACLE: PySCF, exact J and XC (CP2K -48.20058)";
}
TEST(LOWQVB_F2, RIJ_AuxVxc_LDA_MatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeF2(), {.model=Model::LDA, .pp="gth-lda-valence", .vxcFit=Hamiltonian::VxcFit::Auxiliary, .coulomb={.auxBasis="A1_coul"}, .molecule={.basis="valence_lowq_vb"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    // RE-JUDGED 2026-11-15 (pin 10, lane S): FittedVxc retired (see DZVP_H2O.RIJ_AuxVxc_LDA_MatchesPySCF).  From -48.1970563871 (+4.8 mHa off PySCF: the eps fit
    // of a PP valence density).  Independent route: our δ cell (LOWQVB_F2.LDA_MatchesPySCF) -48.2018945557, 93 μHa BELOW (variational); PySCF 78 μHa away.  The
    // larger second-order gap than water's is A1_exch's poorer fit of v on a pseudo-valence density (its P-rho is 29% negative, OpenWork).
    EXPECT_NEAR(calc->Energy(), -48.2018018561, 1e-5);   // anchor
    EXPECT_NEAR(calc->Energy(), -48.20187971, 1e-4) << "ORACLE: PySCF A1_coul J-fit route, exact XC; the gap is the A1 fit of v in H (second order)";
}

// THE A1 Pρ CELL IS RETIRED (user 2026-11-15, pin 28): XC must see ρ[D], and the A1 fit's projection of it is not ρ[D] (water's Pρ held 9.958
// of 10 electrons; F₂'s PP valence density went negative over 29% of the points).  Its last anchors (water -75.8990130799, F₂ PP
// -48.2067928423) and their PySCF first-order Pρ oracle (scripts/pyscf_prho_oracle.py) are in doc/OOD-SOLID-Cleanup.md V-XC-ONE-TERM.
// The setup now refuses the cell by name; the unit gate CalculationFacade.TheGaussianDeltaXCCellWarnsAndRefusesGDM holds the refusal.
TEST(LOWQVB_F2, AuxVxc_LDA_FitXC_IsRefused)
{
    try
    {
        MoleculeSetup::Resolve(MakeF2(), {.model=Model::LDA, .pp="gth-lda-valence", .vxcFit=Hamiltonian::VxcFit::Auxiliary, .xcRho=Hamiltonian::XCρ::Fit, .molecule={.basis="valence_lowq_vb"}});
        ADD_FAILURE() << "xc.rho fit on the A1 fit ran";
    }
    catch (const std::invalid_argument& e) { EXPECT_NE(std::string(e.what()).find("pin 28"), std::string::npos) << e.what(); }
}

// THE δ HARTREE ROUTE (CoulombFit::Delta): ρ on the XC mesh, the direct Coulomb sum, first-order energy, through the same FittedVee.
// The direct sum is coarse, by measurement (TeF₆ prototype: J to about 1e-2), so the oracle tolerance says so.
TEST(DZVP_H2O, DeltaFit_DirectSum_LDA_Anchor_Long)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::LDA, .coulomb={.fit = Hamiltonian::CoulombFit::Delta, .solver = Hamiltonian::CoulombSolver::DirectSum}, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    // The mesh pilot sizes XC and leaves this Hartree out (its error does not fall with the mesh, HartreeConvergesWithMesh): chasing it
    // walked the ladder at O(N²) per rung and ran ~10 h (2026-11-08).  A settled climb is the proof it was not chased.
    EXPECT_TRUE(calc->PilotCost().settled);
    EXPECT_NEAR(calc->Energy(), -75.8917526160, 1e-5);   // anchor
    EXPECT_NEAR(calc->Energy(), -75.87729931, 2e-2) << "ORACLE: PySCF, exact J and XC; the gap (-14.5 mHa) is the direct sum";
}

// ...and with the radial Poisson solve, the route to use: the same mesh, the operator at the mesh's own limit.  It sits 15x closer
// to exact J than the Gaussian A1 fit does (-2.1 mHa, the PySCF A1_coul row).  RE-JUDGED 2026-11-08 (pin 10, lane B): the unstated mesh
// now climbs to eps (GeometryOptimizationPlan §14): δ-ρ Hartree rides it and misses eps x N at (80, 29), so the pilot raises it to
// (100, 29), and the energy moves -39.9 μHa, from +30.6 to -9.3 μHa off the exact-J oracle.
// RE-JUDGED 2027-01-01 (pin 10, lane S; the climb judges the SUM of its two errors, GridSearchCost §11): at (100, 29) the radial 1.0e-5 and the
// angular 2.3e-5 add up to more than 3e-5, so the mesh is (120, 35): +12.8 μHa, from -9.3 to +3.5 μHa off the exact-J oracle.  A second route
// agrees: E_H against the exact J at the run's own D (DeltaFit_LDA_eqExactJAtFixedD) goes from -9.5 to +3.1 μHa.
// Whole runs at stated meshes: this model at (180, 65) is +1.6 μHa off the oracle, exact J on that mesh 0.01, so the old miss was the mesh's.
TEST(DZVP_H2O, DeltaFit_LDA_MatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::LDA, .coulomb={.fit = Hamiltonian::CoulombFit::Delta}, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    EXPECT_NEAR(calc->Energy(), -75.8772958409, 1e-6);   // anchor (re-judged 2027-01-01, above)
    EXPECT_NEAR(calc->Energy(), -75.87729931, 5e-5) << "ORACLE: PySCF, exact J and XC; the gap (+3.5 μHa) is the mesh's, inside eps x N";
}

// ...and with the ANALYTIC potential (lane S 2026-11-25, the Q2 arm; coulomb.solver Analytic): ṽ_g = Σ D_kl (kl|δ_g) at the same points,
// E = ½(ρ|ρ̃), so the operator's error is gone and one leg of the mesh's is left, in the charges.  Same oracle as the Poisson twin.
// A SAD seed has no D, so the term RequiresDensityMatrix and the SCF's matrix-free-seed bootstrap (the HF path) hands it D0.
TEST(DZVP_H2O, MnD_DeltaFit_Analytic_LDA_MatchesPySCF_Long)   // 90 s alone: every iteration builds (kl|delta_g) on all mesh points (the Q2 cost)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::LDA, .coulomb={.fit = Hamiltonian::CoulombFit::Delta, .solver = Hamiltonian::CoulombSolver::Analytic}, .molecule={.basis="dzvp", .engine=Engine::MnD}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    EXPECT_NEAR(calc->Energy(), -75.8772909692, 1e-6);   // anchor (lane S 2026-11-25; the SAD seed reaches it through the D0 bootstrap)
    EXPECT_NEAR(calc->Energy(), -75.87729931, 5e-5) << "ORACLE: PySCF, exact J and XC: +8.3 μHa (the Poisson twin -9.3), the mesh's charges";
}

// THE EXACT FOUR-CENTRE J in the density model (coulomb.route Exact; lane S 2026-11-25, the Q2 accuracy oracle): HF's Vee in the LDA
// Hamiltonian, no fit and no Hartree mesh, so the only gap to PySCF's exact-J LDA is the XC mesh's.  A SAD seed has no D: the term is a
// whole-system one, so the SCF bootstraps D0 as an HF run does.  The policy row ExactCoulomb warns on every use.
TEST(DZVP_H2O, ExactJ_LDA_MatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::LDA, .coulomb={.route = Hamiltonian::HartreeRoute::Exact}, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    EXPECT_NEAR(calc->Energy(), -75.8772997308, 1e-6);   // anchor (lane S 2026-11-25)
    EXPECT_NEAR(calc->Energy(), -75.87729931, 2e-6) << "ORACLE: PySCF, exact J and XC on (200, 590): -0.43 μHa, the XC mesh's alone";
}

// The integral engines are interchangeable, all of them at once: a hybrid on a fitted Hartree term reads the one-, two-, three- and four-centre integrals.
// The same run on our engine, on libcint and on a stated mix gives one energy after one path; only the order of sums differs.
static void ThisEngineGivesTheMnDRun(RunOptions o, const BasisSet::Gaussian::EngineChoice& engine, const std::string& reported, const std::string& molecule="H2O")
{
    struct Ran {double E; size_t iterations; std::string engines;};
    auto run=[&o,&molecule](const BasisSet::Gaussian::EngineChoice& e)
    {
        qchem::report::Begin("engines");
        o.molecule.engine=e;
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule(molecule), o)).TakeValue();
        (void)calc->Converge();
        EXPECT_TRUE(calc->Result());
        const auto rows=policy::Rows(qchem::report::CurrentRunReport(), "IntegralEngines");
        qchem::report::End();
        return Ran{calc->Energy(), calc->IterationCount(), rows.empty() ? "no row" : rows.front().at("decided").get<std::string>()};
    };
    const Ran ours=run(Engine::MnD), other=run(engine);
    std::printf("  [engines] %s: E %.12f, MnD %.12f, diff %.1e\n", other.engines.c_str(), other.E, ours.E, other.E-ours.E);
    EXPECT_EQ(other.engines, reported);
    EXPECT_NEAR(other.E, ours.E, 1e-10);   // a sum of terms up to 1e2 Ha to roundoff
    EXPECT_NEAR(double(other.iterations), double(ours.iterations), 1.0);   // roundoff at the last gate can move the stop by one
}
static RunOptions FittedHybrid()
{
    return {.model=Model::LDA, .exactExchange=0.25, .quadratureMesh=qcMesh::MeshParams{.nRadial=40, .angularDegree=17}, .coulomb={.auxBasis="A2_coul"}, .molecule={.basis="dzvp"}};
}
TEST(DZVP_H2O, RIJ_LDA_TheHybridIsTheMnDRun)
{
    ThisEngineGivesTheMnDRun(FittedHybrid(), Engine::LibCint, "libcint: one-electron, two-centre Coulomb, three-centre, four-centre");
}
TEST(DZVP_H2O, MixedEngines_RIJ_LDA_TheHybridIsTheMnDRun)
{
    using enum BasisSet::Gaussian::IntegralGroup;
    ThisEngineGivesTheMnDRun(FittedHybrid(), {Engine::MnD, {{TwoCentre,Engine::LibCint}, {FourCentre,Engine::LibCint}}}, "McMurchie-Davidson: one-electron, three-centre; libcint: two-centre Coulomb, four-centre");
}
// Under a pseudopotential, with the generated Coulomb fit: libcint computes everything such a run reads, in Cartesian and in spherical functions.
static RunOptions PseudizedOnTheGeneratedFit(BasisSet::Gaussian::Angular angular)
{
    return {.model=Model::LDA, .pp="gth-lda-valence", .quadratureMesh=qcMesh::MeshParams{.nRadial=40, .angularDegree=17}, .coulomb={.auxBasis="generated"},
            .molecule={.basis="dzvp_molopt_gth", .angular=angular}};
}
TEST(MOLOPT_H2O, GeneratedRIJ_LDA_eqMnD)
{
    ThisEngineGivesTheMnDRun(PseudizedOnTheGeneratedFit(BasisSet::Gaussian::Angular::Cartesian), Engine::LibCint, "libcint: one-electron, two-centre Coulomb, three-centre, pseudopotential");
}
TEST(MOLOPT_H2O, Sph_GeneratedRIJ_LDA_eqMnD)
{
    ThisEngineGivesTheMnDRun(PseudizedOnTheGeneratedFit(BasisSet::Gaussian::Angular::Spherical), Engine::LibCint, "libcint: one-electron, two-centre Coulomb, three-centre, pseudopotential");
}
// A larger molecule, in symmetry blocks.
TEST(MOLOPT_CH4, GeneratedRIJ_LDA_Imp_eqMnD)
{
    RunOptions o=PseudizedOnTheGeneratedFit(BasisSet::Gaussian::Angular::Cartesian);
    o.imposeSymmetry=true;
    ThisEngineGivesTheMnDRun(o, Engine::LibCint, "libcint: one-electron, two-centre Coulomb, three-centre, pseudopotential", "CH4");
}

// THE LDA HYBRID (xc.exactExchange; V-HAM-COMPOSE step 3, the mixer term): a K_HF + (1-a) E_x^Slater + E_c^VWN5.  On the exact J, so the
// Hartree route's own error is out of the comparison and what is left is the XC mesh's (-0.43 uHa for pure LDA above).  ORACLE: PySCF RKS,
// xc "a*HF + (1-a)*LDA, VWN", the same DZVP file, Cartesian, XC grid (200, 590) (~/Code/qchem6-runs/Q2/xcheck/hybrid.py, 2026-11-26).
TEST(DZVP_H2O, ExactJ_LDA_TheHybridMatchesPySCF)
{
    for (const auto& [a, oracle] : {std::pair{0.25, -76.0785074238}, std::pair{1.0, -76.6866235640}})
    {
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"),
            {.model=Model::LDA, .exactExchange=a, .coulomb={.route = Hamiltonian::HartreeRoute::Exact}, .molecule={.basis="dzvp"}})).TakeValue();
        (void)calc->Converge();
        ASSERT_TRUE(calc->Result()) << "a=" << a;
        std::printf("  [hybrid] a=%.2f E=%.10f PySCF %.10f diff %.3e\n", a, calc->Energy(), oracle, calc->Energy()-oracle);
        EXPECT_NEAR(calc->Energy(), oracle, 2e-6) << "ORACLE: PySCF, a=" << a << " (the XC mesh's error alone, as pure LDA's -0.43 uHa)";
    }
}

// The hybrid on the delta Hartree route (radial Poisson, STATED: the route policy picks exact J for water): the same functional, its J the fitted one, so it sits within
// the Poisson route's own J error of the exact-J hybrid above (the audit gate below bounds that at 3e-5 on water).
TEST(DZVP_H2O, DeltaFit_LDA_TheHybridMatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"),
        {.model=Model::LDA, .exactExchange=0.25, .coulomb={.fit=Hamiltonian::CoulombFit::Delta}, .molecule={.basis="dzvp"}})).TakeValue();   // δ STATED
    (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    EXPECT_NEAR(calc->Energy(), -76.0785074238, 3e-5) << "ORACLE: PySCF's exact-J hybrid, within the Poisson route's J error";
}

// THE COULOMB AUDIT (MoleculeCalculation::CoulombAudit; the Q2 fixed-D column): at the converged D of a Poisson run, the run against itself
// is zero to the bit (the reference is the same Hamiltonian rebuilt), and against the exact J it is the Poisson route's own J error.
TEST(DZVP_H2O, DeltaFit_LDA_eqExactJAtFixedD)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::LDA, .coulomb={.fit = Hamiltonian::CoulombFit::Delta}, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    const auto self=calc->CoulombAudit(calc->SizedSetup()->opts.coulomb);
    EXPECT_EQ(self.ΔE_H, 0.0) << "the run against its own route";
    EXPECT_EQ(self.maxAbsΔJ, 0.0);
    const auto exact=calc->CoulombAudit({.route = Hamiltonian::HartreeRoute::Exact});
    EXPECT_NE(exact.ΔE_H, 0.0);
    EXPECT_LT(std::fabs(exact.ΔE_H), 3e-5) << "the Poisson route's J error at its own D, inside eps x N";
    EXPECT_LT(exact.maxAbsΔJ, 1e-3);
    EXPECT_THROW(calc->CoulombAudit({.fit = Hamiltonian::CoulombFit::Auxiliary}), std::invalid_argument) << "a Gaussian-fit reference states its file";
}

// THE GENERATED COULOMB FIT (lane H 2026-12-29): made from the run's own orbital basis at the settings its accuracy picks.  At the exact-J run's D
// its error is that of doc/Records/GeneratedFitBasis.md (the script's 2.6e-6 all-electron, 6.4e-7 with the pseudopotential, each at PySCF's own
// density), one-signed, and far inside eps x N; a tighter tau can only lower it.  Its own SCF, on the same mesh, then lands at or below the
// exact-J energy within the target, and reads that error itself (fit/eps).
// The pseudopotential case is the fixed-D half alone (7-primitive contractions: 10 s a fit).
static std::unique_ptr<MoleculeCalculation> GeneratedFitAtFixedD(RunOptions o, std::initializer_list<double> τs, double δEMax)
{
    const auto water=qchem::StructureData::GetMolecule("H2O");
    o.coulomb.route=Hamiltonian::HartreeRoute::Exact;
    auto exact=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, o)).TakeValue(); (void)exact->Converge();
    if (!exact->Result()) {ADD_FAILURE() << "the exact-J run"; return exact;}
    const Hamiltonian::CoulombRoute generated{.fit=Hamiltonian::CoulombFit::Auxiliary, .auxBasis=kGeneratedCoulombFit};
    double before=1.0;
    for (double τ : τs)
    {
        const auto a=exact->CoulombAudit(generated, {.tau=τ, .lMax=4, .addedL=1});
        EXPECT_GE(a.ΔE_H, -1e-9) << "the fitted J is at or below the exact one at the same D";
        EXPECT_LT(a.ΔE_H, before) << "a tighter tau only adds functions";
        before=a.ΔE_H;
    }
    EXPECT_LT(before, δEMax);
    return exact;
}
TEST(MOLOPT_H2O, GeneratedRIJ_LDA_eqExactJAtFixedD)
{
    (void)GeneratedFitAtFixedD({.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="dzvp_molopt_gth"}}, {1e-6}, 1e-6);
}
// Spherical orbitals: the fit is still whole Cartesian products, so the same bound holds.
TEST(MOLOPT_H2O, Sph_GeneratedRIJ_LDA_eqExactJAtFixedD)
{
    (void)GeneratedFitAtFixedD({.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="dzvp_molopt_gth", .angular=BasisSet::Gaussian::Angular::Spherical}}, {1e-6}, 1e-6);
}
// The generated fit's own SCF, on the mesh the exact-J run ended on, so the two differ in the Hartree alone.
static void GeneratedFitSCFAgreesWithExactJ(const char* molecule, RunOptions o, const MoleculeCalculation& exact)
{
    const auto structure=qchem::StructureData::GetMolecule(molecule);
    const double target=o.accuracy.eps*structure.GetNumAtoms();
    o.coulomb={.fit=Hamiltonian::CoulombFit::Auxiliary, .auxBasis=kGeneratedCoulombFit};
    o.quadratureMesh=exact.SizedSetup()->quadratureMesh;
    auto fitted=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(structure, o)).TakeValue(); (void)fitted->Converge();
    ASSERT_TRUE(fitted->Result());
    EXPECT_NEAR(fitted->Energy(), exact.Energy(), target);
    EXPECT_LT(fitted->Energy(), exact.Energy()+1e-8) << "a fitted J lowers the energy";
}
TEST(DZVP_H2O, GeneratedRIJ_LDA_eqExactJ)
{
    RunOptions o{.model=Model::LDA, .molecule={.basis="dzvp"}};
    const auto exact=GeneratedFitAtFixedD(o, {1e-3,1e-6}, 4e-6);
    ASSERT_TRUE(exact->Result());
    const Hamiltonian::CoulombRoute generated{.fit=Hamiltonian::CoulombFit::Auxiliary, .auxBasis=kGeneratedCoulombFit};
    EXPECT_THROW(exact->CoulombAudit(generated, {.tau=1e-6}), std::invalid_argument) << "no policy chooses in an audit";

    GeneratedFitSCFAgreesWithExactJ("H2O", o, *exact);
}
// The other Q2 molecules, whole runs on both routes (the survey they come from: doc/Records/GeneratedFitBasis.md section 13).
static void GeneratedFitAgainstExactJ(const char* molecule, RunOptions o)
{
    o.coulomb={.route=Hamiltonian::HartreeRoute::Exact};
    auto exact=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule(molecule), o)).TakeValue(); (void)exact->Converge();
    ASSERT_TRUE(exact->Result()) << "the exact-J run";
    GeneratedFitSCFAgreesWithExactJ(molecule, o, *exact);
}
TEST(DZVP_CH4, GeneratedRIJ_LDA_eqExactJ)        {GeneratedFitAgainstExactJ("CH4",  {.model=Model::LDA, .molecule={.basis="dzvp"}});}
TEST(DZVP_SF6, GeneratedRIJ_LDA_eqExactJ_Long)   {GeneratedFitAgainstExactJ("SF6",  {.model=Model::LDA, .molecule={.basis="dzvp"}});}
TEST(DZVP_TeF6, GeneratedRIJ_LDA_eqExactJ_Long)  {GeneratedFitAgainstExactJ("TeF6", {.model=Model::LDA, .molecule={.basis="dzvp"}});}
TEST(MOLOPT_CH4, GeneratedRIJ_LDA_eqExactJ_Long) {GeneratedFitAgainstExactJ("CH4",  {.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="dzvp_molopt_gth"}});}
TEST(MOLOPT_TeF6, GeneratedRIJ_LDA_eqExactJ_Long)
{
    GeneratedFitAgainstExactJ("TeF6", {.model=Model::LDA, .pp="gth-lda-valence", .species={{"Te",6}}, .molecule={.basis="dzvp_molopt_sr_gth"}});
}

// The multipole operator on the δ fit: δ x Poisson's unsymmetrized potential Kq (the δ route answers ½(K + Kᵀ)q since 2026-11-23, so the
// two SCFs differ at 1e-6) and the energy's second leg.  Re-judged with the δ case above (2026-11-08): the pilot's (100, 29) moves it
// -39.5 μHa, from +32 to -7.9 μHa off the oracle.  X-a (2026-12-06) moved it from a fit basis to an operator: the same numbers.
// Re-judged 2026-12-31: with the degree-41 Lebedev rule (590 directions, before: Gauss-Legendre 882) the pilot's look past 35 reads 7.1 μHa,
// not 3.6, and it settles on (100, 35), not (100, 29): +13.4 μHa, from -7.9 to +5.5 μHa off the oracle.  This model's own converged mesh
// (140, 65) gives -75.8772978: 9.4 μHa off before, 4.0 now.
TEST(DZVP_H2O, MultipoleJ_LDA_MatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::LDA, .coulomb={.fit = Hamiltonian::CoulombFit::Multipole}, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    EXPECT_NEAR(calc->Energy(), -75.8772938231, 1e-6);   // anchor (re-judged 2026-12-31, above)
    EXPECT_NEAR(calc->Energy(), -75.87729931, 5e-5) << "ORACLE: PySCF, exact J and XC: delta's level, +5.5 μHa.  This rung was 530 out when rho-tilde was synthesized onto the mesh";
}

// The multipole route's energy depends less on the l cut than δ's: at 150/35, 11 μHa between l = 12 and 16 where δ moves 35.
TEST(DZVP_H2O, MultipoleJ_LDA_IsConvergedInItsLCut_Long)
{
    auto energy=[](int lMax)
    {
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"),
            {.model=Model::LDA, .quadratureMesh=qcMesh::MeshParams{.radial = qcMesh::RadialKind::MHL, .nRadial = 150, .mhl_m = 3, .mhl_alpha = 2.0,
                                                      .angular = qcMesh::AngularKind::Lebedev, .angularDegree = 35, .beckeOrder = 2}, .coulomb={.fit = Hamiltonian::CoulombFit::Multipole, .lMax = lMax}, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
        EXPECT_TRUE(calc->Result());
        return calc->Energy();
    };
    const double e12=energy(12);
    EXPECT_NEAR(e12, energy(16), 2e-5);
    EXPECT_NEAR(e12, -75.87729931, 2e-5) << "ORACLE: PySCF, exact J and XC";
}

// THE MULTIPOLE VXC UNDER A GRADIENT CONSUMER: the GDM gate that stood here (DZVP_H2O.DeltaFit_MultipoleVxc_LDA_GDM_ReachesTightFD_Long, GDM
// to [F,D] 6e-9 at the fitted H's fixed point) is RETIRED with the user's ruling "yes, refuse GDM on multipole routes like A1." (lane B
// 2026-12-19): the multipole Vxc's H is not dE/dD (4.7e-7, pin 32a), so GDM and the Ladder are refused by name on it, gate
// CalculationFacade.TheMultipoleDeltaXCCellWarnsAndRefusesGDM.  The DIIS run of the same cell is the next test.

// Multipole for Vxc, through the fitter as the A1 route is.  The Hartree stays on the default route, so only the XC term changed.
// 2026-11-28 (lane S, policy CoulombRoute): that default is now the route heuristic's pick, exact J for water; -0.6 μHa off the oracle.
// RE-JUDGED 2026-11-22 (pin 10, lane S; user ruling "Yes, δ default"): the default Hartree is the δ fit now, so the oracle is PySCF's EXACT J
// (-75.87729931); this run sits -9.3 μHa off it (it sat -2.14 mHa off it, i.e. on the A1_coul J-fit value, before the flip).
// RE-JUDGED 2026-11-08 (pin 10, lane B): the gap was the MESH's, not the multipole Vxc's.  At (80, 29) this run sat -140 μHa off the
// A1-Hartree value; the mesh pilot (GeometryOptimizationPlan §14) climbs it to (100, 41 GL), and it sits -5.1 μHa off, inside eps x N.
TEST(DZVP_H2O, MultipoleVxc_LDA_MatchesPySCF)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::LDA, .vxcFit=Hamiltonian::VxcFit::Multipole, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    EXPECT_NEAR(calc->Energy(), -75.87729931, 3e-5) << "ORACLE: PySCF, exact J and XC; eps x N_atoms, the run's own target";
}

// --- Ionic SAD on a molecule (user, 2026-11-12: "we should strive to make seeding ... structure neutral") -------------------------
// The SAD superposition at each site's formal charge, from the ONE charge rule the periodic seed uses (ChargeDensity::IonicFormalCharges).
// A seed is a starting point, so the claim is that it reaches the SAME state as the neutral SAD seed: a closed-shell covalent molecule
// (water: the rule makes it H+ O2-, the hardest case for a seed), an ionic one (LiF: Li+ F-), and a charged one (OH-, whose extra
// electron only the fit's charge constraint carries).  The iteration counts print, so a seed that converges slower is visible.
TEST(DZVP_H2O, LDA_IonicSADReachesTheSADState)     { IonicSADReachesTheSADState(qchem::StructureData::GetMolecule("H2O"), "H2O"); }
TEST(DZVP_LiF, LDA_IonicSADReachesTheSADState)      { IonicSADReachesTheSADState(MakeLiF(), "LiF"); }
TEST(DZVP_Hydroxide, LDA_IonicSADReachesTheSADState) { IonicSADReachesTheSADState(MakeHydroxide(), "OH-"); }

// A CHARGED molecule under a PSEUDOPOTENTIAL keeps its charge (lane G, 2026-11-21): MoleculeSetup's point structure REPLACED each site's
// stated net charge with Z - Zion, so OH- with GTH ran as NEUTRAL OH (7 valence electrons), silently.  The oracle is PySCF 2.14 on the same
// model: CP2K's DZVP-MOLOPT-GTH read from BASIS_MOLOPT (spherical), GTH-PADE, LDA "lda,vwn" (Dirac + VWN5), grids level 7, conv 1e-11:
// OH- (8 e) -16.5335495587; the uncharged run (7 e) landed at -16.4651900 on today's code before the fix.  The Hartree term runs the
// DELTA route (rho on the mesh, 150/47) because the default A1 Coulomb fit is too small for this basis, 1.9 mHa LOW (4.4 on H2O; OpenWork
// row "The Coulomb-fit default is a hidden policy"); on the delta route ours is 0.4 uHa from PySCF (H2O at the same settings: 1.3 uHa).
TEST(MOLOPT_Hydroxide, Sph_DeltaFit_LDA_KeepsItsChargeVsPySCF)
{
    RunOptions o{.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="dzvp_molopt_gth"}};
    o.molecule.angular=Angular::Spherical;
    o.coulomb.fit=Hamiltonian::CoulombFit::Delta;
    MoleculeQuadratureMesh(o).nRadial=150; MoleculeQuadratureMesh(o).angularDegree=47;
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeHydroxide(), o)).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result()) << "OH- with GTH must converge";
    std::cout << "[charged PP] OH- E = " << std::setprecision(12) << calc->Energy() << std::endl;
    EXPECT_NEAR(calc->Energy(), -16.5335495587, 1e-5) << "PySCF, same basis / PP / functional";
}


// HARTREE-FOCK UNDER A GTH PSEUDOPOTENTIAL (OpenWork "HF with a pseudopotential on molecules", lane G 2026-12-11).  Until then the
// molecular PP route built the LSDA valence Hamiltonian whatever the model (HF + PP ran LDA, identical energies), then refused HF.  Now the
// PP door takes the model: the pseudized one-electron part (kinetic, Zion ion-ion, V_loc, KB projectors) with HF's own exact J and K.
// THE ORACLE: PySCF 2.14 RHF/UHF on the SAME GTH-PADE entries gth-lda-valence resolves (smallest q), the SAME basis file, exact J and K
// (`scripts/pyscf_hf_pp_oracle.py`, conv_tol 1e-12).  No grid in either code (a Gaussian block assembles both PP terms in closed form), so
// the two agree to the SCF's own convergence; its LDA row reproduces LOWQVB_F2.LDA_MatchesPySCF to 2.2 uHa (grid), which checks the import.
// Cartesian valence_lowq_vb (F2 q7, O2 q6 triplet) and DZVP-MOLOPT-GTH (OH- and water, O q6 / H q1): closed and open shells, a charged
// molecule; OH- and water also spherical.  The O2 triplet needs the SAD seed: its core guess lands on an excited UHF state
// 0.245 Ha high (PySCF's '1e' guess lands on it too).
TEST(LOWQVB_F2, HF_MatchesPySCF)
{
    EXPECT_NEAR(HFUnderPP(MakeF2(), {.molecule={.basis="valence_lowq_vb"}}, "F2"), -47.7851419195, kHFPPvsPySCF);
}
// The O2 triplet's anchor was -31.3099453627 until 2026-12-20: PySCF's plain UHF and ours both converged on an internal SADDLE there.  The
// minimum check's step (MinimumCheckPlan M4) left it, 0.235 mHa down, and PySCF's own stability analysis agrees: following it reaches
// -31.3101801842 (the oracle script now follows it), ours to 1e-10.  Measured: 8 + 19 iterations, one kick.
TEST(LOWQVB_O2, HF_M3_MatchesPySCF)
{
    EXPECT_NEAR(HFUnderPP(MakeO2(), {.multiplicity=3, .molecule={.basis="valence_lowq_vb"}}, "O2 triplet"), -31.3101801842, kHFPPvsPySCF);
}
// THE O2 TRIPLET UNDER THE GTH q6 PP, LDA (OpenWork row 401, opened 2026-10-30 by lane G S4: DIIS, GDM and Ladder all hit the cap, ending
// non-aufbau, GDM at [F,D] ~4e-4).  CLOSED 2026-12-22 (lane A): today's default recipe converges it in ~7 iterations from the SAD seed, every
// accelerator lands on the same energy, and the minimum check reads a minimum.  Oracle: CP2K GPW, `~/Code/cp2k-runs/O2/O2.r001.inp` (the
// same basis transcribed, GTH-PADE-q6, LDA_X + LDA_C_VWN, UKS triplet, R = 2.283 bohr as here, 200 Ry, PERIODIC NONE + MT Poisson):
// -31.698100634.  Ours (exact molecular J, the Becke XC mesh) -31.6977090, +0.39 mHa: CP2K's own 200 Ry grid and MT box against our
// quadrature, a cross-code gate at 1 mHa.  The tight independent route is PySCF (scripts/pyscf_lowq_o2_oracle.py: UKS lda,vwn, exact J,
// gth-pade-q6, the same .bsd, (200, 590) grid): -31.69770836, 0.7 μHa from ours.  The twins pin each accelerator to the default's fixed
// point at the SCF's own convergence level.  (valence_lowq_sph lands 136 mHa lower, -31.83339758, and PySCF agrees to 0.8 μHa,
// -31.83339681: its restored diffuse O s/p shells, 42 functions against 34 -- basis completeness, a model choice, not a defect.)
namespace
{
Molecule MakeO2AsCP2K() { Molecule m; m.Insert(Site{8, Vector3D<double>(0,0,-1.1415)}); m.Insert(Site{8, Vector3D<double>(0,0,1.1415)}); return m; }
double O2TripletLDAUnderPP(qchem::SCFAccelerators::Type acc)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeO2AsCP2K(), {.multiplicity=3, .model=Model::LDA, .pp="gth-lda-valence",
                                                                                  .accelerator=acc, .molecule={.basis="valence_lowq_vb"}})).TakeValue();
    EXPECT_TRUE(bool(calc->Converge()));
    return calc->Energy();
}
}
TEST(LOWQVB_O2, LDA_M3_CP2K)
{
    qchem::IterationBudget budget(15, "O2 triplet LDA under GTH q6 (7 measured 2026-12-22; the row-401 failure hit the cap of 100)");
    EXPECT_NEAR(O2TripletLDAUnderPP(qchem::SCFAccelerators::Type::Auto), -31.698100634, 1e-3);
}
TEST(LOWQVB_O2, LDA_M3_MatchesPySCF)
{
    EXPECT_NEAR(O2TripletLDAUnderPP(qchem::SCFAccelerators::Type::Auto), -31.69770836, 1e-5);   // the Becke mesh vs PySCF's (200, 590): 0.7 μHa measured
}
TEST(LOWQVB_O2, LDA_M3_GDM_eqDefault)
{
    EXPECT_NEAR(O2TripletLDAUnderPP(qchem::SCFAccelerators::Type::GDM), O2TripletLDAUnderPP(qchem::SCFAccelerators::Type::Auto), 1e-7);
}
TEST(LOWQVB_O2, LDA_M3_Ladder_eqDefault)
{
    EXPECT_NEAR(O2TripletLDAUnderPP(qchem::SCFAccelerators::Type::Ladder), O2TripletLDAUnderPP(qchem::SCFAccelerators::Type::Auto), 1e-7);
}
TEST(MOLOPT_Hydroxide, HF_MatchesPySCF)
{
    EXPECT_NEAR(HFUnderPP(MakeHydroxide(), {.molecule={.basis="dzvp_molopt_gth"}}, "OH-"), -16.3122690804, kHFPPvsPySCF);
}
TEST(MOLOPT_H2O, HF_MatchesPySCF)
{
    EXPECT_NEAR(HFUnderPP(qchem::StructureData::GetMolecule("H2O"), {.molecule={.basis="dzvp_molopt_gth"}}, "H2O"), -16.9711900825, kHFPPvsPySCF);
}
// SPHERICAL, the one angular form with d LMultiplets here (valence_lowq_vb has none).  Short since the spherical ERI4 group blocks (lane G
// 2026-12-12, OpenWork §4 "The spherical ERI4 build"): water's J + K went 640 s -> 7.7 s, the same tensors to roundoff.
TEST(MOLOPT_Hydroxide, Sph_HF_MatchesPySCF)
{
    RunOptions o{.molecule={.basis="dzvp_molopt_gth"}};
    o.molecule.angular=Angular::Spherical;
    EXPECT_NEAR(HFUnderPP(MakeHydroxide(), o, "OH- spherical"), -16.3122432115, kHFPPvsPySCF);
}
TEST(MOLOPT_H2O, Sph_HF_MatchesPySCF)
{
    RunOptions o{.molecule={.basis="dzvp_molopt_gth"}};
    o.molecule.angular=Angular::Spherical;
    EXPECT_NEAR(HFUnderPP(qchem::StructureData::GetMolecule("H2O"), o, "H2O spherical"), -16.9711752828, kHFPPvsPySCF);
}
