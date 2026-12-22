// File: IntegrationTests/ValenceBasisGen_UT.C
//
// The valence-basis generator (doc/GPWPlan.md sec 1): point it at an element + its GTH pseudopotential and
// get back a well-conditioned, GPW-usable valence Gaussian .bsd, validated by an atomic pseudo-atom SCF.
// These tests exercise F (from the F- closed shell -- the ionic state in NaF) and Na (neutral 3s^1), and
// PRINT the emitted .bsd so it can be captured into BasisSetData/.  The energies are "did-it-move" anchors
// (near the radial oracle, but oracle-matching is explicitly NOT the objective -- see doc/GPWPlan.md).
#include "gtest/gtest.h"
#include <optional>   // std::nullopt: an OFF SCF gate
#include <fstream>
#include <iterator>
#include <map>
#include <cmath>
#include <iostream>
#include <iostream>
#include <memory>
#include <vector>
#include <string>
#include <utility>
#include <sstream>
#include <filesystem>
#include <stdexcept>
#include "nlohmann/json.hpp"      // read report::GlobalReport() values (get<double>) across the module boundary

import qchem.ValenceBasisGen;
import qchem.PseudoAtomOrbital;          // the +U projector's pseudo-atom orbital (HubbardProjectorPlan D5)
import qchem.BasisSet.AtomCentredSet;    // GaussianAtomCentredSet::RadialNorm2 (the radial's normalisation)
import qchem.AtomCalculation;            // the pseudo-atom vs CP2K ATOM gate
import qchem.SCFParams;
import qchem.Symmetry.Atom.Spherical;     // AtomicSymmetry::Getl
import qchem.Symmetry.Irrep;
import qchem.Structure;                  // Molecule, Atom
import qchem.BasisSet;                   // Real_BS
import qchem.BasisSet.Gaussian.Point.Factory;  // Gaussian::Factory, BasisSetData
import qchem.Reporting;                  // report::GlobalReport -- inspect the recorded scf.basisUsage.usage
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;

TEST(ValenceBasisGen, Fluorine_q7)
{
    // F- (2s^2 2p^6, the ionic state in NaF): validate against 8 valence electrons over an s+p window.
    // Emit s over the full window; p over a less-tight window (a p need not reach exp 40).
    ValenceBasisRecipe r;
    r.element        = "F";
    r.Zion           = 7;
    r.electrons      = 8;                                   // F-
    // The DIIS->GDM Ladder.  The 2p is unbound in this window (eps +0.07).  Under the old Dunlap fit (the atom's Hartree until
    // 2026-11-14) DIIS jittered at 5e-6 Ha, so the recipe stated GDM.  Under the exact radial-Poisson Hartree, standalone GDM sat in a
    // hand-off limit cycle ([F,D] 0.13-0.85, never under its engage gate) until its waiting phase took the DeclinedDirectMinRelax cap
    // (2026-11-17, the twin below); DIIS, the Ladder, directmin and now GDM all converge to -24.2047246 (the fit gave -24.2047251).
    r.accelerator    = "Ladder";
    r.exponentSets         = { {0, EvenTemperedWindow(8, 0.12, 40.0)},
                         {1, EvenTemperedWindow(6, 0.14, 12.0)} };
    GeneratedBasis g = GenerateValenceBasis(r, /*TMPTRACE*/true);
    std::cout << "[gen F] E=" << g.energy << " conv=" << g.converged << "\n" << g.block << std::endl;
    // ORACLE-PINNED (2026-08-06, after the KB radial-assembly fix): CP2K's numerically-exact ATOM code
    // gives -24.213540 for this F- pseudo-ion (deck ~/Code/cp2k-runs/fminus_q7.inp); we land 29 mHa above
    // it in this 8s+6p window (basis incompleteness).  The OLD bounds (-19 .. -22, "oracle ~ -20.93") were
    // set against the BROKEN 3-D-mesh KB route -- see A_PP.PerLKleinmanBylanderOracle.
    EXPECT_NEAR(g.energy, -24.2135, 0.10);   // vs the CP2K pseudo-ion oracle (window incompleteness)
    EXPECT_GT (g.energy, -24.3);             // not a variational collapse (below the complete-basis oracle)
}

// THE WAITING-PHASE RELAX CAP (OpenWork row "Standalone GDM cycles at its handoff on F-", lane B 2026-11-17).  On standalone GDM the
// F- pseudo-ion (2p unbound in this window) never engaged: its linear mixer grew to relax 0.97 and limit-cycled [F,D] around the 0.20
// engage gate until the 100 cap.  A seeded GDM that waits now mixes under DeclinedDirectMinRelax, engages, and lands on the Ladder's
// answer; the hand-off line names why.
TEST(ValenceBasisGen, Fluorine_q7_StandaloneGDMWaitsUnderTheRelaxCapAndReachesTheLadder)
{
    auto recipe=[](const char* acc)
    {
        ValenceBasisRecipe r;
        r.element="F"; r.Zion=7; r.electrons=8; r.accelerator=acc;
        r.exponentSets = { {0, EvenTemperedWindow(8, 0.12, 40.0)}, {1, EvenTemperedWindow(6, 0.14, 12.0)} };
        return r;
    };
    const GeneratedBasis ladder=GenerateValenceBasis(recipe("Ladder"));
    testing::internal::CaptureStdout();
    const GeneratedBasis gdm=GenerateValenceBasis(recipe("GDM"));
    const std::string out=testing::internal::GetCapturedStdout();
    std::cout << out;
    ASSERT_TRUE(ladder.converged);
    EXPECT_TRUE(gdm.converged) << "standalone GDM on F- must engage and converge, not limit-cycle at its hand-off";
    EXPECT_NEAR(gdm.energy, ladder.energy, 1e-6);
    EXPECT_NE(out.find("WAITING to engage"), std::string::npos) << "the cap's hand-off line names the waiting phase";
}

TEST(ValenceBasisGen, Sodium_q1)
{
    // Na neutral (3s^1): diffuse s window (validated) + one diffuse p polarization ExponentSet (bonding in NaF).
    ValenceBasisRecipe r;
    r.element        = "Na";
    r.Zion           = 1;
    r.electrons      = 1;
    r.exponentSets         = { {0, EvenTemperedWindow(5, 0.03, 2.0)},
                         {1, EvenTemperedWindow(2, 0.05, 0.3)} };   // p polarization
    GeneratedBasis g = GenerateValenceBasis(r);
    std::cout << "[gen Na] E=" << g.energy << " conv=" << g.converged << "\n" << g.block << std::endl;
    // ORACLE-PINNED (2026-08-06, after the KB radial-assembly fix): CP2K ATOM gives -0.184065 (deck
    // ~/Code/cp2k-runs/na_atom_q1.inp) and we land 100 uHa away -- Na q1 carries BOTH an l=0 and an l=1
    // projector, so it was doubly wrong before (l=1 deleted, l=0 leaking).  Old bounds assumed -0.1446.
    EXPECT_NEAR(g.energy, -0.184065, 5e-3);  // vs the CP2K pseudo-atom oracle
    EXPECT_GT (g.energy, -0.20);             // not a variational collapse
}

// V3.1/V3.2 (doc/CleanupCandidates.md): the fully-polarized ONE-electron pseudo-atom (Na q1 doublet,
// nUp=1 nDown=0) and the riding-along unoccupied p window.  The library Na entry was hand-constructed to
// dodge exactly this, so these are the regression anchors for the empty-minority-channel atom SCF.
TEST(ValenceBasisGen, SodiumSeedDensityUnpolarizedWithPolarizationExponentSet)
{
    ValenceBasisRecipe r;
    r.element="Na"; r.Zion=1; r.electrons=1;
    r.exponentSets={ {0, EvenTemperedWindow(5, 0.03, 2.0)}, {1, EvenTemperedWindow(2, 0.09, 0.3)} };
    GeneratedSeedDensity g = GenerateSeedDensity(r);
    EXPECT_NEAR(g.charge, 1.0, 0.01);
    EXPECT_EQ(g.moment, 0.0);
}

// electrons UNSET is the neutral pseudo-atom; 0 is a fully-stripped ion (Na+ at q1, Sr2+ at q2) and is
// REFUSED.  Until 2026-10-21 0 was the "unset" sentinel, so Sr2+ silently came back neutral (charge 2.0003).
TEST(ValenceBasisGen, ElectronsUnsetIsNeutralAndZeroIsRefused)
{
    ValenceBasisRecipe r;
    r.element="Na"; r.Zion=1;                                        // electrons left unset
    r.exponentSets={ {0, EvenTemperedWindow(5, 0.03, 2.0)} };
    EXPECT_NEAR(GenerateSeedDensity(r).charge, 1.0, 0.01);          // neutral Na q1
    r.electrons=0;                                                   // Na+: nothing to validate or seed
    EXPECT_THROW(GenerateSeedDensity(r),  std::invalid_argument);
    EXPECT_THROW(GenerateValenceBasis(r), std::invalid_argument);
    EXPECT_THROW(GenerateFloorEnergy(r),  std::invalid_argument);
}

TEST(ValenceBasisGen, SodiumSeedDensitySpinResolved)             // V3.1: empty minority channel
{
    ValenceBasisRecipe r;
    r.element="Na"; r.Zion=1; r.electrons=1;
    r.exponentSets={ {0, EvenTemperedWindow(5, 0.03, 2.0)} };
    r.spinResolved=true;
    GeneratedSeedDensity g = GenerateSeedDensity(r);
    EXPECT_NEAR(g.charge, 1.0, 0.01);
    EXPECT_NEAR(g.moment, 1.0, 0.05);   // one unpaired electron, all of it in the up channel
}

TEST(ValenceBasisGen, SodiumSeedDensitySpinResolvedWithPolarizationExponentSet)   // V3.2 on the polarized path
{
    ValenceBasisRecipe r;
    r.element="Na"; r.Zion=1; r.electrons=1;
    r.exponentSets={ {0, EvenTemperedWindow(5, 0.03, 2.0)}, {1, EvenTemperedWindow(2, 0.09, 0.3)} };
    r.spinResolved=true;
    GeneratedSeedDensity g = GenerateSeedDensity(r);
    EXPECT_NEAR(g.charge, 1.0, 0.01);
    EXPECT_NEAR(g.moment, 1.0, 0.05);
}

// SEED DENSITY generation (the offline library for IonicSAD): the SAME pseudo-atom SCF that makes the basis
// also emits a spherical rho(r) for the seed-density library.  THE POINT: an anion (F-) valence density is
// spatially DIFFUSE -- its <r> exceeds the neutral atom's -- which is exactly why a proper F- seed converges
// where the old neutral-density-scaled-x8/7 IonicSAD (too compact) did not (PlaneWaveDFTUT / doc/GPWPlan §0).
// This asserts that physics (charge conserved, F- more diffuse than neutral F) and PRINTS the F- library entry
// so it can be captured into atomic_valence_densities.json.
TEST(ValenceBasisGen, FluorineSeedDensityAnionIsDiffuse)
{
    auto window = []{ return std::vector<std::pair<int,std::vector<double>>>{
        {0, EvenTemperedWindow(8, 0.12, 40.0)}, {1, EvenTemperedWindow(6, 0.14, 12.0)} }; };
    ValenceBasisRecipe neutral; neutral.element="F"; neutral.Zion=7; neutral.electrons=7; neutral.exponentSets=window();
    ValenceBasisRecipe anion;   anion.element  ="F"; anion.Zion  =7; anion.electrons  =8; anion.exponentSets  =window(); anion.accelerator="Ladder";   // see Fluorine_q7

    GeneratedSeedDensity n = GenerateSeedDensity(neutral);
    GeneratedSeedDensity a = GenerateSeedDensity(anion);
    std::cout << "[seed F ] neutral: charge="<<n.charge<<" <r>="<<n.meanR<<" conv="<<n.converged<<"\n"
              << "[seed F-] anion:   charge="<<a.charge<<" <r>="<<a.meanR<<" conv="<<a.converged<<std::endl;
    std::cout << "[F- seed entry] " << a.jsonEntry.substr(0, 180) << " ...rho[400]... }" << std::endl;

    EXPECT_NEAR(n.charge, 7.0, 0.1);          // neutral F: 7 valence e-
    EXPECT_NEAR(a.charge, 8.0, 0.1);          // F-: 8 valence e- (charge conserved by construction)
    EXPECT_GT(a.meanR, n.meanR);              // THE POINT: the anion density is more diffuse than the neutral
    const nlohmann::json e=nlohmann::json::parse(a.jsonEntry);
    EXPECT_EQ(e.at("q"), 7) << "the entry names its pseudopotential variant: the seed lookup's key (--seed-into)";
    EXPECT_EQ(e.at("Nelec"), 8);
}

// Assemble the full valence_lowq.bsd (organised by TYPE, all elements in one file, per the BasisSetData
// convention).  Prints the file so it can be captured into BasisSetData/valence_lowq.bsd.  Grows one block
// per element (F, Na today; Si, Cs, I to follow).
TEST(ValenceBasisGen, AssembleValenceLowqFile)
{
    ValenceBasisRecipe f;
    f.element="F"; f.Zion=7; f.electrons=8; f.accelerator="Ladder";   // F-: see Fluorine_q7
    f.exponentSets={ {0, EvenTemperedWindow(8, 0.12, 40.0)}, {1, EvenTemperedWindow(6, 0.14, 12.0)} };
    ValenceBasisRecipe na;
    na.element="Na"; na.Zion=1; na.electrons=1;
    na.exponentSets={ {0, EvenTemperedWindow(5, 0.03, 2.0)}, {1, EvenTemperedWindow(2, 0.05, 0.3)} };
    ValenceBasisRecipe al;                          // Al metal (3s^2 3p^1), generated via CLIapps/valgen
    al.element="Al"; al.Zion=3; al.electrons=3;     // window tuned via the basis-usage heat map (0.75 mHa above the PP floor)
    al.exponentSets={ {0, EvenTemperedWindow(6, 0.04, 4.0)}, {1, EvenTemperedWindow(5, 0.05, 2.5)} };

    std::vector<std::string> blocks = { GenerateValenceBasis(f).block, GenerateValenceBasis(na).block,
                                        GenerateValenceBasis(al).block };
    const std::string file = AssembleBasisFile(
        "Low-q GTH-pseudopotential valence basis, generated from atomic pseudo-atom SCFs (doc/GPWPlan sec 1)",
        blocks);
    std::cout << "===== BEGIN valence_lowq.bsd =====\n" << file << "===== END valence_lowq.bsd =====" << std::endl;
    EXPECT_NE(file.find(" F   0"),  std::string::npos);
    EXPECT_NE(file.find(" NA   0"), std::string::npos);
    EXPECT_NE(file.find(" AL   0"), std::string::npos);
}

// The basis-USAGE heat map (doc/GPWPlan1 §1): the pseudo-atom SCF records per-function occupation-weighted
// Mulliken populations P_i=(DS)_ii into the run report's scf.basisUsage.usage.  Their SUM over all functions is
// Tr(DS)=the valence electron count (the S-orthonormal orbitals make each occupied orbital contribute its
// occupation) -- the correctness anchor for the whole heat-map pipeline (Orbitals -> IrrepWF -> SCFIterator
// -> Reporting).  Al q3 (3s^2 3p^1) => 3 valence electrons.
TEST(ValenceBasisGen, BasisUsageSumsToElectronCount)
{
    namespace rpt = qchem::report;
    rpt::ClearGlobal();
    ValenceBasisRecipe r;
    r.element="Al"; r.Zion=3; r.electrons=3;
    r.exponentSets={ {0, EvenTemperedWindow(6, 0.04, 4.0)}, {1, EvenTemperedWindow(5, 0.05, 2.5)} };
    { rpt::Run run("valgen Al validate"); GenerateValenceBasis(r); }   // the test is the driver: its run records the atom's scf.basisUsage.usage

    double sum=0.0; size_t nrows=0; bool found=false;
    for (auto& [key, run] : rpt::GlobalReport().items())   // the SCF's usage, one level in under its scf (D-REPORT-TREE-REVIEW)
        if (run.contains("scf") && run["scf"].contains("basisUsage"))
        {
            found=true;
            for (auto& row : run["scf"]["basisUsage"]["usage"]) { sum += row["pop"].template get<double>(); nrows++; }
        }
    std::cout << "[scf.basisUsage.usage] found=" << found << " rows=" << nrows << " sum(pop)=" << sum << std::endl;
    EXPECT_TRUE(found);
    EXPECT_EQ(nrows, 11u);              // 6 s + 5 p functions
    EXPECT_NEAR(sum, 3.0, 1e-6);       // Sum_i (DS)_ii = Tr(DS) = N valence electrons
    rpt::ClearGlobal();
}

// End-to-end: the COMMITTED BasisSetData/valence_lowq.bsd parses through the molecular factory and yields the
// expected function counts (F: 8 s + 8 p = 32 Cartesian; Na: 5 s + 2 p = 11).  This closes the loop
// generator -> file -> loader, and guards the committed .bsd against drift from the generator above.
TEST(ValenceBasisGen, ValenceLowqFileLoads)
{
    using namespace qchem::BasisSet::Gaussian;
    auto nfun=[](int Z, BasisSetData d){
        Molecule m; m.Insert(Site{Z, {0,0,0}});
        std::unique_ptr<qchem::BasisSet::Real_BS> bs(Factory(d, &m, Engine::MnD, Angular::Cartesian));
        return bs->GetNumFunctions();
    };
    std::cout << "[valence_lowq N] F="<<nfun(9,BasisSetData::VALENCE_LOWQ)
              << " Na="<<nfun(11,BasisSetData::VALENCE_LOWQ)
              << " Al="<<nfun(13,BasisSetData::VALENCE_LOWQ)
              << "   (calib: Si sipp="<<nfun(14,BasisSetData::SIPP)
              << " sipp_sr="<<nfun(14,BasisSetData::SIPP_SR)<<")" << std::endl;
    EXPECT_EQ(nfun(13, BasisSetData::VALENCE_LOWQ), 21u);   // Al (valgen): 6 s + 5 p = 6 + 15 Cartesian
    Molecule naf;
    naf.Insert(Site{9, {0,0,0}});       // F
    naf.Insert(Site{11, {3,0,0}});       // Na
    std::unique_ptr<qchem::BasisSet::Real_BS> bs(
        Factory(BasisSetData::VALENCE_LOWQ, &naf, Engine::MnD, Angular::Cartesian));
    std::cout << "[valence_lowq N] NaF total = " << bs->GetNumFunctions() << std::endl;
    EXPECT_EQ(bs->GetNumFunctions(), 26u + 11u);   // F(8s+6p=26) + Na(5s+2p=11), Cartesian (disjoint exponents)

}

// THE PSEUDO-ATOM AGAINST CP2K's ATOM CODE (DFT+U increment 3, 2026-09-21).  The atomic +U radial (and the
// UPF for the hp.x oracle) is our GTH pseudo-atom's own l orbital, so its spectrum must be the pseudo-atom's.
// Oracle: `cp2k.psmp` PROGRAM_NAME ATOM, Mn GTH-PADE-q7, CORE [Ar] 4s2 3d5, PADE LDA, 30 geometrical GTOs
// per l (scratch input `cp2katom/mn.inp`, 2026-09-21): E = -14.241357 Ha, eps(4s) = -0.194010 Ha,
// eps(3d) = -0.257385 Ha.  In a LARGE pool ours reproduces that to 3 / 0.3 / 0.1 mHa (the next test: the
// pseudopotential is right).  THIS test pins what the VA basis's OWN 7 s + 7 d exponents do to the FREE atom:
// the span was trimmed of the diffuse 0.18 d LMultiplet for the SOLID, so it cannot hold the free 3d -- E 46 mHa
// high, eps(4s) 34 mHa and eps(3d) 77 mHa too shallow (a too-compact 3d).  That is why the atomic +U radial
// is the complete-pool 3d PROJECTED onto the site's LMultiplets, never the pseudo-atom run in the LMultiplets themselves.
TEST(ValenceBasisGen, MnQ7PseudoAtomInTheVAExponentsShowsTheDiffuseTrim)
{
    RunOptions o;
    o.atom.type=AtomType::Gaussian; o.pp="gth-lda-valence"; o.species={{"Mn",7}};
    o.atom.exponentsByL={{0,{0.1,0.24928829,0.62144650,1.54919334,3.86195754,9.62740780,24.0}},
                    {2,{0.38369936,0.81791778,1.74352515,3.71660826,7.92255676,16.88822203,36.0}}};
    SCFParams p; p.MinVirial=std::nullopt;
    o.scf=p; auto atom=AtomCalculation::Prepare(AtomSetup::Resolve(25, 0, o)).TakeValue(); (void)atom->Converge();
    ASSERT_TRUE(atom->IsConverged());
    EXPECT_NEAR(atom->Energy(), -14.1949, 0.005) << "46 mHa above CP2K ATOM: the VA span's incompleteness for the free atom";
    std::map<int,double> eps;                                   // lowest occupied eigenvalue per l
    for (const Irrep& ir : atom->GetIrreps(Spin::None))
    {
        const auto* as=dynamic_cast<const Symmetry::Atom::AtomicSymmetry*>(ir.sym.get());
        ASSERT_TRUE(as);
        const auto* os=atom->Orbitals(ir);
        for (const auto* orb : os->Iterate())
            if (orb->IsOccupied()) { const int l=int(as->Getl()); if (!eps.count(l) || orb->GetEigenEnergy()<eps[l]) eps[l]=orb->GetEigenEnergy(); }
    }
    ASSERT_TRUE(eps.count(0) && eps.count(2));
    std::cout << "[Mn q7 pseudo-atom] E=" << atom->Energy() << " eps(4s)=" << eps[0] << " eps(3d)=" << eps[2]
              << "   (CP2K ATOM: -14.241357, -0.194010, -0.257385)" << std::endl;
    EXPECT_NEAR(eps[0], -0.1596, 0.005) << "4s: 34 mHa shallower than CP2K's -0.194";
    EXPECT_NEAR(eps[2], -0.1802, 0.005) << "3d: 77 mHa shallower than CP2K's -0.257 -- the trimmed 0.18 d LMultiplet";
}

// The same pseudo-atom in a LARGE even-tempered pool (16 s + 16 d, 0.05..200): separates basis
// incompleteness from the pseudopotential itself.  If eps(3d) stays 77 mHa above CP2K's here, the GTH d
// channel differs between the codes -- and that is a candidate for the 100 mHa MnO offset.
TEST(ValenceBasisGen, MnQ7PseudoAtomInALargePool)
{
    auto pool=[](int n, double emin, double emax){ std::vector<double> e; for (int i=0;i<n;i++) e.push_back(emin*std::pow(emax/emin, double(i)/(n-1))); return e; };
    RunOptions o;
    o.atom.type=AtomType::Gaussian; o.pp="gth-lda-valence"; o.species={{"Mn",7}};
    o.atom.exponentsByL={{0,pool(16,0.05,200.0)},{2,pool(16,0.08,200.0)}};
    SCFParams p; p.MinVirial=std::nullopt;
    o.scf=p; auto atom=AtomCalculation::Prepare(AtomSetup::Resolve(25, 0, o)).TakeValue(); (void)atom->Converge();
    ASSERT_TRUE(atom->IsConverged());
    std::map<int,double> eps;
    for (const Irrep& ir : atom->GetIrreps(Spin::None))
    {
        const auto* as=dynamic_cast<const Symmetry::Atom::AtomicSymmetry*>(ir.sym.get());
        for (const auto* orb : atom->Orbitals(ir)->Iterate())
            if (orb->IsOccupied()) { const int l=int(as->Getl()); if (!eps.count(l) || orb->GetEigenEnergy()<eps[l]) eps[l]=orb->GetEigenEnergy(); }
    }
    std::cout << "[Mn q7 pseudo-atom, 16+16 pool] E=" << atom->Energy() << " eps(4s)=" << eps[0] << " eps(3d)=" << eps[2]
              << "   (CP2K ATOM: -14.241357, -0.194010, -0.257385)" << std::endl;
    EXPECT_NEAR(atom->Energy(), -14.241357, 0.02);
    EXPECT_NEAR(eps[0], -0.194010, 0.01) << "4s";
    EXPECT_NEAR(eps[2], -0.257385, 0.01) << "3d";
}

// HubbardProjectorPlan D5: the +U projector IS this pseudo-atom's l orbital, in its own pool.  The builder must
// reproduce the CP2K ATOM eigenvalue (the same gate as above, through the cached builder), hand back a radial
// that is unit-normalised in the AtomCentredSet convention, and build each (element, valence, l) once.
TEST(ValenceBasisGen, PseudoAtomOrbitalIsTheProjectorFunction)
{
    const qchem::PseudoAtomOrbital& d=qchem::PseudoAtomOrbitalOf("Mn", 7, 2);
    std::cout << "[pseudo-atom Mn 3d] eps=" << d.eps << " E=" << d.Eatom << "   (CP2K ATOM: -0.257385, -14.241357)" << std::endl;
    EXPECT_NEAR(d.eps,  -0.257385, 0.01);
    EXPECT_NEAR(d.Eatom, -14.241357, 0.02);
    EXPECT_NEAR(qchem::BasisSet::GaussianAtomCentredSet::RadialNorm2(2, d.Radial()), 1.0, 1e-9);
    EXPECT_EQ(&qchem::PseudoAtomOrbitalOf("Mn", 7, 2), &d) << "one pseudo-atom per (element, valence, l, pool)";
    const qchem::PseudoAtomOrbital& p=qchem::PseudoAtomOrbitalOf("O", 6, 1);
    std::cout << "[pseudo-atom O 2p] eps=" << p.eps << "  radial (c n alpha):";
    for (const auto& t : p.Radial()) std::cout << " " << t.c << " " << t.n << " " << t.alpha;   // for a PP_CHI comparison by hand
    std::cout << std::endl;
    EXPECT_NEAR(qchem::BasisSet::GaussianAtomCentredSet::RadialNorm2(1, p.Radial()), 1.0, 1e-9);
    EXPECT_THROW(qchem::PseudoAtomOrbitalOf("O", 6, 2), std::runtime_error) << "O has no occupied d";
}

// valgen --seed-into (OpenWork §3 "valgen cannot add a seed entry diff-friendly"): one entry is inserted or replaced AS TEXT, so
// every other byte of the library is unchanged -- checked on the SHIPPED library, whose entries are hand-formatted.
TEST(ValenceBasisGen, SeedIntoChangesTheEntryAndNoOtherByte)
{
    const std::string path=std::string(DECKS_DIR)+"/../src/ChargeDensity/Data/atomic_valence_densities.json";
    std::ifstream in(path);
    ASSERT_TRUE(in) << path;
    const std::string lib((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const nlohmann::json all=nlohmann::json::parse(lib);
    ASSERT_TRUE(all.is_array());

    // INSERT a new identity: the old text is untouched up to the end of the last entry, and the tail ("\n]\n") follows the new one.
    nlohmann::json fresh={{"symbol","Xx"},{"Z",9},{"q",7},{"Nelec",99},{"functional","LDA"},{"rho",{1.5,0.25}}};
    const auto ins=SpliceSeedEntry(lib, fresh.dump());
    EXPECT_FALSE(ins.replaced);
    const size_t tail=lib.rfind('}')+1;
    EXPECT_EQ(ins.text.substr(0,tail), lib.substr(0,tail)) << "every byte before the insertion is kept";
    EXPECT_EQ(ins.text.substr(ins.text.size()-(lib.size()-tail)), lib.substr(tail)) << "and the file's tail after it";
    const nlohmann::json after=nlohmann::json::parse(ins.text);
    ASSERT_EQ(after.size(), all.size()+1);
    EXPECT_EQ(after.back()["Nelec"], 99);
    EXPECT_NE(ins.text.find(",\n\t{\n\t\t\"Nelec\": 99,\n"), std::string::npos) << "the entry is in the file's tab indentation, keys in the entry's order";

    // REPLACE it: same identity, new rho -- the entry count does not grow, and only the entry changes.
    fresh["rho"]={2.0};
    const auto rep=SpliceSeedEntry(ins.text, fresh.dump());
    EXPECT_TRUE(rep.replaced);
    const nlohmann::json again=nlohmann::json::parse(rep.text);
    ASSERT_EQ(again.size(), after.size());
    EXPECT_EQ(again.back()["rho"].size(), 1u);
    EXPECT_EQ(rep.text.substr(0,tail), lib.substr(0,tail));
    // ...and replacing it back with the first version is the insertion's text exactly (the splice is its own inverse).
    fresh["rho"]={1.5,0.25};
    EXPECT_EQ(SpliceSeedEntry(rep.text, fresh.dump()).text, ins.text);

    // REPLACE an EXISTING shipped entry with itself: every OTHER entry is byte-identical (only its own formatting may change).
    nlohmann::json first=all.front();
    ASSERT_TRUE(first.contains("q")) << "every shipped entry carries q";
    const auto self=SpliceSeedEntry(lib, first.dump());
    EXPECT_TRUE(self.replaced);
    EXPECT_EQ(nlohmann::json::parse(self.text), all) << "the same data";
    const size_t second=lib.find("\n\t{", lib.find("\n\t{")+1);
    EXPECT_EQ(self.text.substr(self.text.size()-(lib.size()-second)), lib.substr(second)) << "every entry after the replaced one is untouched";

    // A spin-resolved entry is not downgraded by an unpolarized one with the same identity.
    for (const auto& x : all)
        if (x.contains("rho_up") && x.contains("q"))
        {
            nlohmann::json flat=x; flat.erase("rho_up"); flat.erase("rho_dn"); flat.erase("moment");
            EXPECT_THROW((void)SpliceSeedEntry(lib, flat.dump()), std::runtime_error) << "Z " << x["Z"];
            break;
        }

    nlohmann::json noQ=fresh; noQ.erase("q");
    EXPECT_THROW((void)SpliceSeedEntry(lib, noQ.dump()), std::runtime_error) << "an entry without q has no identity";
}

// OpenWork §3 "Stale 'KEEP EXPONENTS DISJOINT ACROSS l' advice" (2026-11-11): a SHARED window -- s and p on the SAME exponents, an
// SP-style set (valgen --shell 0,1:N:emin:emax) -- validates, is emitted with both l on the same list, and reads back through the
// molecular reader with EVERY l's functions (e7cd6cab's KeepEachL; the old rule worked around the reader merging them).
TEST(ValenceBasisGen, ASharedSPWindowValidatesAndReadsBackWithEveryL)
{
    const std::vector<double> w=EvenTemperedWindow(6, 0.04, 4.0);
    ValenceBasisRecipe al;
    al.element="Al"; al.Zion=3; al.electrons=3;
    al.exponentSets={ {0, w}, {1, w} };
    const GeneratedBasis g=GenerateValenceBasis(al);
    EXPECT_TRUE(g.converged);
    EXPECT_GT(g.energy, -2.5) << "not a variational collapse";
    // the emitted block: each S and each P primitive line carries one of the window's exponents, each exponent once per l
    std::map<char,std::vector<double>> byL; char cur=0;
    std::istringstream in(g.block); std::string line;
    while (std::getline(in,line))
    {
        std::istringstream ls(line); std::string a; ls>>a;
        if (a=="S" || a=="P") { cur=a[0]; continue; }
        double e; std::istringstream es(a); if (cur && (es>>e)) byL[cur].push_back(e);
    }
    ASSERT_EQ(byL['S'].size(), w.size());
    ASSERT_EQ(byL['P'].size(), w.size());
    for (size_t i=0; i<w.size(); i++) { EXPECT_NEAR(byL['S'][i], w[i], 1e-6*w[i]); EXPECT_NEAR(byL['P'][i], w[i], 1e-6*w[i]); }
    // read back: every l of every shared exponent (6 s + 6x3 p Cartesian)
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("al_shared_sp.bsd");
    std::ofstream(path) << AssembleBasisFile("shared SP test", {g.block});
    Molecule m; m.Insert(Site{13, {0,0,0}});
    std::unique_ptr<qchem::BasisSet::Real_BS> bs(qchem::BasisSet::Gaussian::FactoryFromFile(path, &m));
    EXPECT_EQ(bs->GetNumFunctions(), w.size()*(1+3));
    std::filesystem::remove(path);
}
