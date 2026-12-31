// File: IntegrationTests/GPW/Boxes.C  Atoms and molecules in a periodic box (CellImages::HomeCellOnly) -- the oracle is the MOLECULAR facade on the same basis + PP.
//
// THE GRID (doc/TestSuitePlan.md §3): TEST(<Basis>_<Material>, <k>_[Grid]_[Fit]_[Sym]_[Spin]_[Occ]_[Machinery]_[Ansatz]_[Seed]_<Claim>)
// -- axis tokens in fixed order, the facade's defaults elided (k always named); the claim is CP2K (oracle anchor),
// Anchor (did-E-move), eq<Token> (a ONE-axis twin: this point equals the same point with that axis moved) or a
// property verb.  Tests are laid out in axis order.  `scripts/testgrid` renders the coverage table from these names.
//
//   GPW_SiBox.Γ_Uni_Imp_eqFinite
//   GPW_SiBox.Γ_Imp_Smear_eqFinite
//   GPW_SiBox.Γ_Uni_Imp_eqUnfolded
//   GPW_NaBox.Γ_Imp_M2_eqFinite
//   GPW_O2Box.Γ_Imp_M3_eqFinite
//   GPW_O2Box.Γ_Imp_M3_Pulay_Anchor
//   GPW_MnBox.Γ_M6_Smear_eqFinite
//   GPW_Mn2Box.Γ_Becke_Shub_Pol_Smear_SAD_KeepsOrder
//   GPW_Mn2Box.Γ_Becke_Shub_Pol_Smear_SAD_RowMomentsAreTheIterates
//   GPW_Na2Box.Γ_Becke_Shub_Pol_OrderLostThrows
//   GPW_Na2Box.Γ_Uni_Shub_Pol_OrderLostThrows

#include "gtest/gtest.h"
#include <optional>   // std::nullopt: an OFF SCF gate
#include <memory>
#include <vector>
#include <cmath>
#include <cstdlib>   // std::getenv/std::atof (the NaF mixing-tuning env knobs)
#include <complex>
#include <cstdio>
#include <fstream>   // /proc/self/statm (the RSS breadcrumb bisect)
#include <filesystem>
#include <map>
#include <tuple>
#include <stdexcept>
#include <algorithm>
#include <functional>
#include <string>
#include <iomanip>      // setprecision (the order-parameter trajectory line)

import qchem.Structure;                          // Molecule, Atom
import qchem.SCFCap;                             // BoundedSCF (a deliberately bounded symmetry gate)
import qchem.Tests.Panel;                        // panel::VendoredState / RefreshPath / PrintRefresh (decks/states/)
import qchem.Tests.Panel;                        // the convergence PANEL's deck runner (doc/SCFRobustnessPlan.md §4)
import qchem.UnitCell;                           // UnitCell, FCCUnitCell
import qchem.Matrix3D;                           // Matrix3D<double> (the rhombohedral AFM-II cell matrix)
import qchem.Lattice_3D;                         // Lattice_3D
import qchem.BasisSet;                           // Complex_BS, Real_BS
import qchem.BasisSet.Orbital_1E_IBS;            // Complex_OIBS (the overlap-spectrum diagnostic)
import qchem.BasisSet.PlaneWave.PlaneWave_IBS;   // PlaneWave_IBS (the seed's CD fit basis)
import qchem.BasisSet.Lattice.BasisSet;       // GPWFactory (the GPW basis container)
import qchem.BasisSet.Gaussian.Point.Factory;          // Gaussian::Factory, BasisSetData/Engine/Angular
import qchem.BasisSet.Gaussian.Lattice.SphericalLatticeView;  // MakeSphericalLatticeView (GPW_SPHERICAL=1)
import qchem.Outcome;                           // Outcome<Converged,SCFFailure> -- the facade's result
import qchem.RunPolicy;                         // RunOptions::policy -- the declared-deviation A/B hatch (N5)
import qchem.SolidCalculation;                    // the NAMED periodic facade (Step 4 3/3)
import qchem.Tests.GPW_Harness;                   // THE HARNESS (IntegrationTests/GPW/Harness.C): Materials cells, gates, recipes, the XC probes
import qchem.Materials;                           // Materials::Get -- the cells come from src/Structure/Data/materials.json (row MD)
import qchem.ChargeDensity.DensitySampler;  // the XC sampling engine (its own module
                                                  // since 2026-09-08; .Internal. modules are
                                                  // never re-exported, so name it directly)
import qchem.BasisSet.G_FieldEvaluator;           // G_RasterTransform -- the uniform probe's own point count
import qchem.Mesh.Angular;                        // MakeAngular (the rotated-Lebedev bond-angle probe)
import qchem.Mesh;                                // qcMesh::MeshParams / UnitCellKind (the Becke XC quadrature)
import qchem.Mesh.XCPolicy;                       // BeckeXCParams / QuadratureMeshSharpness (the grid calibrations)
import qchem.SCFIterator;                        // cSCFIterator, SCFParams
import qchem.SCFParams;                          // SCFParams
import qchem.ChargeDensity.Seed;                 // SeedStrategy
import qchem.SCFAccelerator.Factory;              // the PUBLIC complex accelerator door (Step 4)
import qchem.WaveFunction;                       // cWaveFunction (the converged state)
import qchem.Energy;                             // EnergyBreakdown
import qchem.Symmetry.Irrep;                     // Irrep
import qchem.Reporting;                          // report:: -- bracket the GPW run so grids/basis sections land
import qchem.Timing;      // the timing ledger
import qchem.Policy;                            // policy::Rows: a run's policy rows, wherever they fired
import qchem.Symmetry.Spin;                      // Spin
import qchem.LASolver;                           // qchem::Ortho (Cholesky | Eigen | SVD -- basis orthogonalisation)
import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;         // GPW_IBS (build a concrete block for the collocation diagnostic)
import qchem.BasisSet.GMap;              // PairProjection<dcmplx> (the collocation weight tensor); SymmetryDefects (§3 diagnostic)
import qchem.Pseudopotential.GTH_Potentials;      // GetGTH, GTH_PP (the PP model, for the matrix-trace probe)
import qchem.MoleculeCalculation;                        // qchem::MoleculeCalculation, RunOptions (finite reference)
import qchem.AtomCalculation;                    // AtomCalculation, AtomType, BasisSetAccuracy (Slater/High pseudo-atom ref)
import qchem.Types;
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
using BasisSet::Real_BS;
using BasisSet::Complex_BS;
using qchem::BasisSet::Gaussian::BasisSetData;

using namespace qchem::tests::gpw;   // the harness: Materials cells, gates, recipes, probes (IntegrationTests/GPW/Harness.C)


// (2) THE TIGHT CROSS-CHECK: the isolated Si pseudo-atom in a box vs the finite molecular DFT on the SAME
// SIPP basis + GTH-LDA PP.  With the G-space local PP the GPW total is box-independent and reproduces the
// finite SIPP energy (-3.74 vs -3.759) to grid tolerance -- the doc/GPWPlan sec 3.4 correctness gate.
// NOTE: at Gamma the atom has NO point group, so its half-filled 3p NLManifold is degenerate -- the ENERGY converges
// (-3.736, grid-stable) but the density rotates freely within that degenerate NLManifold, so |Delta rho| never
// reaches the tolerance (not a bug: integer occupation of a degenerate open shell).  A dcmplx GDM/Ladder
// energy-minimiser would converge it (today GDM/Ladder are <double>-only); the crystal above sidesteps it with
// a gap.  So this pins the CONVERGED ENERGY + charge as a did-E-move anchor, without a Converged() guard.
TEST(GPW_SiBox, Γ_Uni_Imp_eqFinite)
{
    // Basis-MATCHED reference: the SAME SIPP Gaussian basis + GTH-LDA PP as a finite molecule (density-fit
    // Hartree, Becke XC).  This is the tight cross-check: GPW-in-box == finite molecular DFT (doc/GPWPlan sec 3.4).
    Molecule si; si.Insert(Site{14, {0,0,0}});
    // The finite twin at kT 1e-2 (2026-10-31): its degenerate 3p^2 has no integer-aufbau fixed point either -- it "converged"
    // unsmeared only while the fit bases lacked their d LMultiplets (a spherical Hartree).  Compared on its INTERNAL energy, which is
    // what an integer-occupation box approaches (PySCF, the same basis/PP/Coulomb fit: -3.743668).
    // Open row: doc/OpenWork.md §3 "Molecular SCF cannot converge a DEGENERATE open-shell density at small kT".
    auto cSipp=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(si, {.model=Model::LDA, .pp="gth-lda-valence", .scf=SCFParams{.SmearingkT = 1e-2}, .molecule={.basis="sipp"}})).TakeValue(); (void)cSipp->Converge();
    ASSERT_TRUE(cSipp->Result());
    const double Esipp=cSipp->EnergyTerms().GetTotalEnergy()-cSipp->EnergyTerms()["MinusTS"];
    // Physical oracle (near-complete Slater/High, for context -- a different basis, not the GPW-correctness gate).
    auto cHi=AtomCalculation::Prepare(AtomSetup::Resolve(14, 0, {.pp="gth-lda-valence", .species={{"Si",4}}, .atom={.type=AtomType::Slater, .basisPool=BasisSetAccuracy::High}})).TakeValue(); (void)cHi->Converge();
    std::cout << "[Si finite] sipp="<<Esipp<<"  Slater/High="<<cHi->Energy()<<std::endl;

    // Box a=16 (was 11): the analytic collocation always includes the screened cross-cell pair products, so
    // the box must be large enough that they are negligible for the finite-molecule comparison (SIPP's most
    // diffuse alpha=0.06 pair prefactor: e^{-0.03 a^2} = 2.7e-2 at a=11 -- visible; 4.6e-4 at a=16).
    const Material box=qchem::Materials::Get("Si_box16");
    const Lattice_3D lat=LatticeOf(box);
    // XC route pinned UNIFORM (the gate's calibrated arrangement): under the Becke default this
    // DEGENERATE half-filled 3p atom exposed a real open question — the freely-rotating degenerate
    // density has orientation-DEPENDENT quadrature error on the fixed-axis Becke angular grid (V_xc is
    // nonlinear, so an anisotropic rho's error rotates with it), turning the energy-neutral rotation
    // into a ~Ha-scale E oscillation.  The SMEARED sibling (GPW_SiBox.Γ_Imp_Smear_eqFinite) is fine
    // under Becke — fractional occupation restores the symmetric density.  Recorded in doc/GPWPlan1.md
    // (Becke remaining increments); this gate's PURPOSE is the PP box-independence check, so it keeps
    // its historical route.
    RunOptions o=OptionsFor(box, "Si atom-in-box");
    o.solid.densityEcut=10.0; o.imposeSymmetry=true;
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform;
    o.solid.images=BasisSet::Gaussian::CellImages::HomeCellOnly;    // the finite-molecule mode
    SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;
    SCFParams par=TightGates(40);
    GpwReport report("Si "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasis(*box.cell), o)).TakeValue(); (void)calc->Converge();

    // Energy-converged; the density is degenerate at Gamma (see the note above), so these are the LAST
    // ITERATE's numbers by design -- the facade names them so, and this gate asks for exactly that.
    EXPECT_NEAR(calc->LastIterateCharge(), 4.0, 1e-6);         // 4 valence electrons (Zion=4), charge conserved
    // GPW-in-box (G-space local PP -> box-independent) reproduces the finite SIPP DFT energy to grid tolerance.
    EXPECT_NEAR(calc->LastIterateTerms().GetTotalEnergy(), Esipp, 5e-2) << "GPW-in-box total vs finite SIPP molecular DFT";
}


// (4b-iii) FERMI SMEARING CONVERGES A DEGENERATE OPEN SHELL (doc/GPWPlan1.md 4b, gate iii + the cure).  The
// Si pseudo-atom in a box has 4 valence electrons in a 3s²3p² configuration; at Gamma the atom has NO point
// group, so its three 3p orbitals are EXACTLY degenerate and half-filled.  Integer aufbau must pick 2 of the
// 6 p-states arbitrarily -> the density rotates freely within the degenerate NLManifold and |Δρ| never converges
// (the documented behaviour of GPW_SiBox.Γ_Uni_Imp_eqFinite, iters=40/Δρ=0.08/"DENSITY-DEGENERATE", which
// pins only the energy).  Fermi smearing is the cure: μ lands in the degenerate manifold, each 3p orbital
// takes the SAME fractional occupation, the density is symmetric and STATIONARY, and the SCF converges Δρ
// (iters=24, Δρ=9e-7, "CONVERGED").  The Mermin −TS<0, so the total GetTotalEnergy() reported IS the free
// energy A=E−TS, which sits below the internal energy E -- the finite-T thermodynamic ordering (gate iii).
// kT MUST exceed the near-degenerate splitting to stabilise: kT=1e-2 converges, kT=1e-3 still slosh-rotates
// (measured) -- the honest recipe is "smear wider than the frontier splitting you are curing".
TEST(GPW_SiBox, Γ_Imp_Smear_eqFinite)
{
    Molecule si; si.Insert(Site{14, {0,0,0}});
    // The finite twin at the SAME kT 1e-2 (2026-10-31), so free energy compares with free energy (see Γ_Uni_Imp_eqFinite above).
    auto cSipp=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(si, {.model=Model::LDA, .pp="gth-lda-valence", .scf=SCFParams{.SmearingkT = 1e-2}, .molecule={.basis="sipp"}})).TakeValue(); (void)cSipp->Converge();
    ASSERT_TRUE(cSipp->Result());
    const double Asipp=cSipp->Energy();   // the finite free energy A = E - TS: -3.781860
    const double Esipp=Asipp-cSipp->EnergyTerms()["MinusTS"];   // ...and its internal energy: -3.743669

    const Material box=qchem::Materials::Get("Si_box16");
    const Lattice_3D lat=LatticeOf(box);
    RunOptions o=OptionsFor(box, "Si atom-in-box +smear");
    o.solid.densityEcut=10.0; o.imposeSymmetry=true;
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform;
    o.solid.images=BasisSet::Gaussian::CellImages::HomeCellOnly;
    SCFParams par=TightGates(60);
    par.SmearingkT=1e-2;
    GpwReport report("Si "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasis(*box.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << "Fermi smearing should converge Δρ where integer aufbau cannot (degenerate 3p): " << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 4.0, 1e-6);
    const qchem::EnergyBreakdown E=R->EnergyTerms();
    // did-E-move anchor: the converged free energy A=E−TS at kT=1e-2 (internal E≈-3.744; the ~38 mHa gap to A
    // is the 3p NLManifold's entropy −TS at this kT, which lowers A below E and below Esipp).  (Re-pinned when the
    // field-sharpness density rule landed -- doc/GPWPlan1.md 4b: the sharper XC grid moved it -3.779 -> -3.783.)
    EXPECT_NEAR(E.GetTotalEnergy(), -3.78260, 3e-3);
    EXPECT_LT(E["MinusTS"], 0.0);                               // −TS<0 => A=GetTotalEnergy() sits below internal E (gate iii)
    EXPECT_NEAR(E.GetTotalEnergy()-E["MinusTS"], Esipp, 3e-2) << "internal E=A−(−TS) vs finite SIPP molecular DFT";
    EXPECT_NEAR(E.GetTotalEnergy(), Asipp, 3e-2) << "free energy vs the finite free energy at the same kT";
}


// (T3.5, doc/SymmetryUpgradePlan.md §6b) THE ARMING GATE: the case that FORCED the 2026-08-03 default-on
// retraction, re-run as a standing A/B.  The Si pseudo-atom in a box at Γ is a DEGENERATE OPEN SHELL --
// 3s²3p² with three exactly-degenerate p orbitals holding two electrons, at integer aufbau (no smearing).
// Its density therefore rotates freely inside the degenerate manifold and NEVER converges Δρ (the documented
// GPW_SiBox.Γ_Uni_Imp_eqFinite behaviour; this gate pins ENERGY, like that one, and does not assert
// convergence).  Under the OLD fold the reduced replay SAMPLED each pair orbit's representative D element,
// which asserts a symmetric D that this run breaks permanently: the armed run flipped out of the benign
// rotating-ρ mode into charge-transfer sloshing, ~0.26 Ha off, and default-on was withdrawn.  With the
// replay reading the ORBIT-PROJECTED D (T3.5) the folded and unfolded imposed runs solve the same equations
// -- P ρ_red[D] = ρ[P D] = P ρ_full[D] for ANY iterate -- so the two arms must now agree to the band-limit
// class ON EXACTLY THIS CELL.  That agreement is the whole licence for arming the fold by default; if this
// gate ever reopens the 0.26 Ha gap, the default goes back to opt-in.
TEST(GPW_SiBox, Γ_Uni_Imp_eqUnfolded)
{
    const Material box=qchem::Materials::Get("Si_box16");     // Pm-3m box, 48 ops; the atom sits on the cube centre
    const Lattice_3D lat=LatticeOf(box);                      // Γ-only: the T3.2 arming condition
    RunOptions o=OptionsFor(box, "Si atom-in-box Γ open-shell fold A/B");
    o.solid.densityEcut=10.0; o.imposeSymmetry=true;
    o.solid.images=BasisSet::Gaussian::CellImages::HomeCellOnly;    // the finite-molecule mode of the parent gate
    SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;            // ditto: the rotating degenerate density and
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform;         //   a fixed-axis Becke grid do not mix
    SCFParams par=TightGates(40); par.SmearingkT=0.0;           // INTEGER AUFBAU -- the symmetry-broken D
    struct Arm { double charge, E; };
    auto arm=[&](const char* fold) -> Arm                       // last iterates: this gate pins ENERGY, not convergence
    {
        o.solid.policy.streamFold=(std::string(fold)=="1");   // the A/B arm states its route (D-ENV 6b)
        GpwReport report("Si "+o.label, false);
        o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasis(*box.cell), o)).TakeValue(); (void)calc->Converge();
        return {calc->LastIterateCharge(), calc->LastIterateTerms().GetTotalEnergy()};
    };
    const Arm R0=arm("0"), R1=arm("1");

    std::cout << "[open-shell fold A/B] E(full)=" << R0.E << "  E(folded)=" << R1.E << "  dE=" << R1.E-R0.E << std::endl;
    EXPECT_NEAR(R1.charge, 4.0, 1e-6);
    EXPECT_NEAR(R0.charge, 4.0, 1e-6);
    EXPECT_NEAR(R1.E, R0.E, 1e-3)
        << "a DEGENERATE OPEN SHELL must not care whether the streams are folded (the retracted 0.26 Ha)";
}


namespace
{
//! The restore gate's input state: the Si atom-in-box INTEGER TRIPLET after 20 bounded Ladder iterations (decks/states/<name>.h5).
//! VENDORED (OpenWork 3A, lane A's land101 finding, 2026-12-16): the producer is bounded and unconverged, so its D carries the thread
//! count's roundoff (Etot -3.7683465152 serial, -3.7683432895 on 4 threads), and from the 4-thread D the cold stage capped at 58
//! iterations.  Restored from ONE vendored D the gate is bit-identical at 1, 4, 12 and the default thread count (2 + 14 iterations, the
//! same Etot to every printed digit), so the restore's claim no longer rides on the producer's roundoff.  Converging the producer was
//! measured and rejected: 130 s, and the converged triplets still differ by 1.5e-5 Ha between 1 and 4 threads.
constexpr const char* kSiTripletState="SiBox16_triplet_integer_bounded20";

RunOptions SiBoxRestoreOptions(const Material& box, const std::string& label, int multiplicity, SCFParams::DegenerateLevelFill fill)
{
    RunOptions o=OptionsFor(box, label);
    o.solid.densityEcut=10.0;
    o.solid.images=BasisSet::Gaussian::CellImages::HomeCellOnly;
    SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform;
    o.spin=SpinGroup::Polarized; o.multiplicity=multiplicity;
    SCFParams par=TightGates(60); par.SmearingkT=0.0; par.DegenerateLevels=fill;
    o.scf=par;
    return o;
}

//! Every saved occupation is empty or full.
void ExpectIntegerFill(const std::string& path)
{
    auto st=qchem::ReadState(path);
    ASSERT_TRUE(st);
    for (const auto& b : st->blocks)
        for (double f : b.f) EXPECT_TRUE(std::fabs(f)<1e-8 || std::fabs(f-1.0)<1e-8) << "saved occupation " << f;
}
} // namespace

// THE COLD GATE that OWNS the vendored triplet (QCHEM_PERIODIC, beside its twin below): it writes the state and prints the one cp that
// refreshes decks/states/SiBox16_triplet_integer_bounded20.h5.  Refresh it SERIALLY (QCHEM_OPENMP_THREADS=1), and only if the twin is
// re-judged: the state is an unconverged iterate, so another thread count writes other bits.
TEST(GPW_SiBox, Γ_Uni_M3_SavesAnIntegerFill_Long)
{
    const Material box=qchem::Materials::Get("Si_box16");
    const Lattice_3D lat=LatticeOf(box);
    const std::string written=qchem::panel::RefreshPath(kSiTripletState);
    {
        RunOptions o=SiBoxRestoreOptions(box, "Si atom-in-box triplet, integer fill, saved", 3, SCFParams::DegenerateLevelFill::OrbitalByOrbital);
        o.saveStateTo=written;
        o.accelerator=qchem::SCFAccelerators::Type::Ladder;   // an integer open shell: GDM's manifold (the cold Pulay recipe flips p orbitals)
        o.scf.NMaxIter=20;
        GpwReport report("Si "+o.label, false);
        // The saved state need only be INTEGER, not converged: this degenerate open shell on the uniform raster crawls at [F,D] ~1e-4
        // (the rotating-density quadrature note above), and the claim is the restore's.
        qchem::BoundedSCF bounded("the integer triplet is only the restore's input: its D must be integer-filled, not converged");
        auto c=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasis(*box.cell), o)).TakeValue(); (void)c->Converge();
    }
    ExpectIntegerFill(written);   // the saved D is INTEGER: no fact of the saved D alone sends the twin's restore cold
    qchem::panel::PrintRefresh(kSiTripletState, written);
}

// POLICY RestoredOffDirectMinManifold, THE BOUNDARY STOP (OpenWork 3A [G2][G7]; user ruling 2026-12-16, "(A) go with the cold recipe.
// Follow the data."; controller: correct only at the next SCF boundary).  A restored density can be INTEGER, with an integer first fill,
// and still leave GDM's manifold one step later: LiCoO2's raster-pilot round 1.  Here the change is the spin state, a WARM difference: the
// Si atom's integer TRIPLET restarts as a polarized SINGLET.  Init's levels put one occupied p 2.5 mHa below an empty degenerate pair (the
// first fill is integer), and iteration 2's Fock brings the up p level together, so its fill shares 1 electron over two orbitals
// (Tr D'^2 1.5 of 2).  The Ladder retreats off GDM there; the restored stage must END at that boundary (its health row) and a NEW stage
// run on the COLD recipe (accelerator Null, Pulay on D; the policy row) and converge.  The triplet is the VENDORED state (kSiTripletState).
TEST(GPW_SiBox, Γ_Uni_Pol_RestoredStageThatLeavesGDMsManifoldGoesCold)
{
    const Material box=qchem::Materials::Get("Si_box16");
    const Lattice_3D lat=LatticeOf(box);
    const std::string path=qchem::panel::VendoredState(kSiTripletState);
    ExpectIntegerFill(path);
    RunOptions o=SiBoxRestoreOptions(box, "Si atom-in-box singlet, restored from the integer triplet", 1, SCFParams::DegenerateLevelFill::Shared);
    GpwReport report("Si "+o.label, false);
    const auto setup=SolidSetup::Resolve(lat, MakeBasis(*box.cell), o);
    // Gates the cold stage can meet: E settles to 1e-8 by its iteration 16, while drho wanders in 1e-5..3e-4 (the rotating degenerate density
    // on the uniform raster, as above); the claim is the stop and the cold stage, not this shell's tight density.
    SCFParams gates=ProductionGates(); gates.SmearingkT=0.0; gates.DegenerateLevels=SCFParams::DegenerateLevelFill::Shared;
    auto c=qchem::SolidCalculation::Restart(path, setup, gates);
    ASSERT_TRUE(c) << c.Error().details;
    const auto rows=qchem::policy::Rows(qchem::report::CurrentRunReport(), "RestoredOffDirectMinManifold");
    ASSERT_EQ(rows.size(), 1u) << "the restored stage left GDM's manifold: one cold stage, once";
    EXPECT_EQ(rows.front()["verdict"], "choose");
    EXPECT_NE(qchem::report::CurrentRunReport().dump().find("restoredStageStopped"), std::string::npos) << "the stopped stage files its health";
    auto r=(*c)->Result();
    ASSERT_TRUE(r) << Why(r);
    EXPECT_NEAR(r->TotalCharge(), 4.0, 1e-6);
}

// THE WAITING-GDM CAP ON A CARRIED STAGE'S FIRST STEP (lane S 2026-12-16, controller; CLAUDE.md restart rule: "If GDM is declined ... or is
// WAITING to engage ([F,D] above its gate) ... the linear relax is capped at 0.2-0.3").  The iterator's top-of-loop WAITING test skips
// iteration 1, a cold stage's seed; a CARRIED stage's iteration 1 is not a seed, and the voltage box's LiCoO2 PBE+U k222 TZV2P restored stage
// read [F,D] 122 there and stepped 1.0 (E -185.02 -> -173.6 -> -227.6).  Here: the Si atom-in-box triplet saved after ONE cold iteration,
// restored WARM (densityEcut 10 -> 11, as the pilot moves the grids) at kT 0 onto the Ladder's GDM rung.  Its first output reads [F,D] ~1e-2,
// under the solid rung's gate of 1.0, so the gate is STATED below that reading: the claim is the rule's mechanics (above the gate at a
// restored stage's first output -> the capped step), which the TZV2P case reaches at 122 against 1.0.  The plain Restart's own linear step is
// 0.30, so the cap reads 0.25.
TEST(GPW_SiBox, Γ_Uni_M3_RestoredAboveTheGDMGateTakesACappedFirstStep)
{
    const Material box=qchem::Materials::Get("Si_box16");
    const Lattice_3D lat=LatticeOf(box);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("si_triplet_iter1.h5");
    {
        RunOptions o=SiBoxRestoreOptions(box, "Si atom-in-box triplet, one iteration, saved", 3, SCFParams::DegenerateLevelFill::OrbitalByOrbital);
        o.saveStateTo=path;
        o.scf.NMaxIter=1;
        GpwReport report("Si "+o.label, false);
        qchem::BoundedSCF bounded("the restore's input is one cold iteration: far from converged by design");
        auto c=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasis(*box.cell), o)).TakeValue(); (void)c->Converge();
    }
    RunOptions o=SiBoxRestoreOptions(box, "Si atom-in-box triplet, restored from one iteration", 3, SCFParams::DegenerateLevelFill::OrbitalByOrbital);
    o.solid.densityEcut=11.0;   // a WARM restore (the raster pilot's case: the grids moved), not an exact resume
    GpwReport report("Si "+o.label, false);
    AcceleratorOptions acc; acc.ladder.gdm.engageBelowFD=1e-3;   // below the restored stage's first-output [F,D] (~1e-2): GDM WAITS there
    const auto setup=SolidSetup::Resolve(lat, MakeBasis(*box.cell), o, acc);
    SCFParams gates=ProductionGates(); gates.SmearingkT=0.0; gates.DegenerateLevels=SCFParams::DegenerateLevelFill::OrbitalByOrbital;
    std::string console;
    {
        qchem::BoundedSCF bounded("the claim is the restored stage's FIRST step, not its convergence");
        gates.NMaxIter=3;
        testing::internal::CaptureStdout();
        auto c=qchem::SolidCalculation::Restart(path, setup, gates);
        console=testing::internal::GetCapturedStdout();
        ASSERT_TRUE(c) << c.Error().details;
    }
    std::cout << console;
    EXPECT_NE(console.find("a RESTORED stage's first output reads [F,D]"), std::string::npos)
        << "the restored stage's first step waited above GDM's gate uncapped";
}

// THE STATED SUBGROUP SPLITS THE TRIPLET'S p SHELL (user ruling 2026-12-17, "(A) build both keys, for all kinds"; lane S).  The free
// integer triplet above has a FLAT direction: its two occupied p (and the empty one, 2.5 mHa BELOW them: no aufbau fixed point) rotate
// freely in the cubic box, and it crawls to the iteration cap ([F,D] 2e-5 at 200; its roundoff-nudged twin ends 1.1e-4 Ha away).  The
// stated abelian subgroup D2h (Cartesian frame) pins the shell to the cube axes: CONVERGED in 23 iterations at -3.76833605107, the same
// energy as a box strained 0.5% along z (-3.7683393, the strain's own 3 uHa apart), and bit-for-bit its nudged twin's.  MEASURED serial,
// lane S 2026-12-17: D2h 23, C2v 26, the face-diagonal D2h 28 iterations, all -3.76833605107.
namespace
{
UnitCell CubicSiBox(double a)
{
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    return cell;
}
double StatedD2hTriplet(double a, size_t& iterations)
{
    const Material box=qchem::Materials::Get("Si_box16");
    const UnitCell cell=CubicSiBox(a);
    const Lattice_3D lat(cell, ivec3_t(1,1,1));
    RunOptions o=SiBoxRestoreOptions(box, "Si atom-in-box triplet, stated subgroup D2h", 3, SCFParams::DegenerateLevelFill::OrbitalByOrbital);
    o.subgroup=RunOptions::StatedSubgroup{"D2h"};
    o.spins={1};
    o.accelerator=qchem::SCFAccelerators::Type::Ladder;
    o.scf.MinFD=3e-7; o.scf.NMaxIter=60;
    o.accuracy.eps=0.0;   // the grids stated (densityEcut 10, the uniform raster), as measured: no pilot re-sizes them
    GpwReport report("Si "+o.label, false);
    auto c=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasis(cell), o)).TakeValue(); (void)c->Converge();
    auto r=c->Result();
    EXPECT_TRUE(r) << Why(r);
    iterations=c->IterationCount();
    const auto rows=qchem::policy::Rows(qchem::report::CurrentRunReport(), "ImposedGroup");
    EXPECT_FALSE(rows.empty()) << "the imposed group files its row";
    return r ? r->EnergyTerms().GetTotalEnergy() : 0.0;
}
} // namespace

TEST(GPW_SiBox, Γ_Uni_Sub_M3_Ladder_StatedSubgroupConvergesWhereTheFreeTripletCrawls)
{
    size_t n=0, nNudged=0;
    const double E=StatedD2hTriplet(16.0, n);
    const double Enudged=StatedD2hTriplet(16.0*(1.0+1e-12), nNudged);
    std::cout << "[stated D2h] E=" << std::setprecision(12) << E << " (" << n << " iterations), nudged twin " << Enudged << " (" << nNudged << ")" << std::endl;
    EXPECT_LE(n, 35u) << "measured 23: the axis the subgroup pins leaves no flat direction to crawl";
    EXPECT_NEAR(Enudged, E, 1e-9) << "a roundoff nudge lands in the same basin (the free triplet's twins differ by 1.1e-4)";
    EXPECT_NEAR(E, -3.76833605107, 1e-7) << "did-E-move anchor; the box strained 0.5% along z gives -3.7683393 (its strain 3 uHa)";
}

// THE WARNING AND THE HEALTH REPORT (ruling "(b) with (c), warn not refuse ... should also advise"): the FREE integer triplet's first fill
// splits the degenerate p level by integers -> policy DegenerateIntegerFill WARNS, naming the stated subgroup; stopped unconverged, policy
// FlatDirection files the energy it may still be off by.  Bounded: the crawl is the subject.
TEST(GPW_SiBox, Γ_Uni_M3_Ladder_FreeTripletWarnsOfAFlatDirection)
{
    const Material box=qchem::Materials::Get("Si_box16");
    const Lattice_3D lat=LatticeOf(box);
    RunOptions o=SiBoxRestoreOptions(box, "Si atom-in-box triplet, free", 3, SCFParams::DegenerateLevelFill::OrbitalByOrbital);
    o.accelerator=qchem::SCFAccelerators::Type::Ladder;
    o.scf.MinFD=3e-7; o.scf.NMaxIter=30;
    o.accuracy.eps=0.0;
    GpwReport report("Si "+o.label, false);
    qchem::BoundedSCF bounded("the free triplet's crawl along its flat direction is the subject: the stop's health row is the claim");
    auto c=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasis(*box.cell), o)).TakeValue(); (void)c->Converge();
    const auto warn=qchem::policy::Rows(qchem::report::CurrentRunReport(), "DegenerateIntegerFill");
    ASSERT_EQ(warn.size(), 1u);
    EXPECT_EQ(warn.front()["verdict"], "warn");
    EXPECT_NE(warn.front()["reason"].get<std::string>().find("\"subgroup\""), std::string::npos) << "it advises the stated subgroup";
    const auto flat=qchem::policy::Rows(qchem::report::CurrentRunReport(), "FlatDirection");
    ASSERT_EQ(flat.size(), 1u) << "stopped unconverged on the flat direction";
    EXPECT_GT(flat.front()["detail"]["energyUncertainty"].get<double>(), 0.0);
}

// (tier 4b, gate a) THE POLARIZED SOLID PIPELINE: Na pseudo-atom in a box, DOUBLET (doc/SymmetryUpgradePlan.md
// §4).  The minimal end-to-end TWO-CHANNEL GPW run: Na q1 GTH PP, S=1/2, moment 1 -- spin-resolved D through
// Crystal_EC(nUp=1,nDown=0), the dcmplx composite WF under SpinGroup::Polarized (two Bloch channels), and the spin-native Becke XC
// term.  Cross-anchored against the finite molecular facade doublet on the SAME
// valence basis + PP (the spin sibling of GPW_SiBox.Γ_Uni_Imp_eqFinite).
//
// SEED PIN (the 2026-08-04 root-cause campaign): this gate MUST seed from IonicSAD.  From the Uniform seed
// the lone ↑ electron converges to a GENUINE self-consistent excited basin 72 mHa above the minimum
// (diffuse 3s; DIIS honors it, GDM -- a local descender -- stays in it; total is box/grid/route-independent,
// so it looks "converged" by every health metric).  The functional itself was proven correct everywhere:
// fixed-density term probes (DISABLED_NaFixedDensityTermProbe) match analytic kinetic, the exact discrete
// G!=0 lattice-sum Hartree, and the ζ=1 Dirac/VWN values exactly, and E_GPW[D*]=−0.1420 at the independent
// radial same-basis oracle's minimizer (oracle E=−0.1416; complete-basis −0.1922).  A ONE-ELECTRON system
// is uniquely basin-fragile: no other electrons pull the density into the core basin (Na2, O2-triplet and
// F-doublet all escape Uniform fine).  IonicSAD lands in-basin: −0.1419, 4.8 mHa from the facade.
// SPIN-SAD (§10 increment B): the polarized run now seeds the TWO-CHANNEL PolarizedSeedCD, and Na's library
// pair is exact (1 e-: up=total, dn=0), so iteration 0 starts FULLY polarized -- same basin, same pin
// (-0.141933 to the digit), 21 iters vs the rho/2-collapse seed's 14 (the staggered start makes DIIS
// reorganize more; basin selection, not speed, is what the seed pin protects).
TEST(GPW_NaBox, Γ_Imp_M2_eqFinite)
{
    // Basis-MATCHED finite reference: the SAME valence_lowq_sr Na basis + GTH-LDA q1 PP through the
    // molecular facade, spin-native LSDA doublet (Ham_PP polarized: FittedVxcPol + FittedVcorrPol).
    // The gth-lda-valence set gives Na its q1 entry (the GTH DEFAULT-valence entry is the SEMICORE q9) -- q1 is
    // the valence_lowq bases' convention.  (The Slater/High atom path is NOT a good oracle here: Slater
    // functions fit the smooth nodeless pseudo-orbitals poorly -- same reason the Si gate anchors on the
    // basis-matched sipp facade run.)
    Molecule na; na.Insert(Site{11, {0,0,0}});
    auto cRef=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(na, {.multiplicity=2, .model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="valence_lowq_sr"}})).TakeValue(); (void)cRef->Converge();
    const double Eref=cRef->Energy();
    std::cout << "[Na finite] valence_lowq_sr LSDA doublet (q1)="<<Eref<<std::endl;

    // Box a=16 (the Si gate's size: cross-cell products of the most diffuse pair negligible).
    const Material box=qchem::Materials::Get("Na_box16");
    const Lattice_3D lat=LatticeOf(box);
    RunOptions o=OptionsFor(box, "Na atom-in-box doublet");
    o.imposeSymmetry=true;   // V1.30: was the DEFAULT; now stated, because an imposition you did not ask for is invisible in the result
    o.multiplicity=2;                                          // S=1/2: nUp=1, nDown=0
    o.spins={+1}; // stated (R2.5): the decoration the seed used to derive
    o.solid.images=BasisSet::Gaussian::CellImages::HomeCellOnly;   // the finite-molecule mode
    o.seed=qchem::ChargeDensity::SeedStrategy::IonicSAD;       // SEED PIN: Uniform has a stable wrong basin (header)
    GpwReport report("Na "+o.label, false);
    o.scf=TightGates(40); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*box.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << "3s^1 is non-degenerate: Δρ converges -- " << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 1.0, 1e-6);                // 1 valence electron (Zion=1), charge conserved
    // GPW-in-box (two-channel) reproduces the finite molecular LSDA doublet (measured 4.8 mHa; the gap is
    // the two stacks' fit/quadrature tech -- the facade Dunlap-fits J and fits v_xc, the GPW is fit-free).
    EXPECT_NEAR(R->Energy(), Eref, 2e-2) << "GPW-in-box doublet vs finite molecular LSDA doublet";
    EXPECT_NEAR(R->Energy(), -0.141933, 1e-4);               // did-E-move anchor (== the same-basis oracle -0.1416)
}


// (tier 4b, gate b) O2 in a box, TRIPLET: the multi-electron polarized solid pipeline vs the finite
// molecular facade on the SAME sipp O-q6 basis + GTH PP (the spin sibling of GPW_SiBox.Γ_Uni_Imp_eqFinite,
// cross-anchored to the facade's spin-native triplet machinery -- doc/SymmetryUpgradePlan.md §4 tier 4b).
TEST(GPW_O2Box, Γ_Imp_M3_eqFinite)
{
    const double d=2.282;   // O2 bond (au)
    Molecule o2mol;
    o2mol.Insert(Site{8, {-d/2,0,0}});
    o2mol.Insert(Site{8, { d/2,0,0}});
    // The finite twin is the δ route (2026-10-31; the molecular default since, stated here anyway): no Vxc fit, like the GPW it is
    // compared with.  With the fit bases' d LMultiplets back it is PySCF's A1_coul J-fit value (-29.999454) and within ~0.7 mHa of the
    // box (CP2K -29.998761); the auxiliary (A1) route sits ~0.1 Ha above it on this soft basis.
    auto cRef=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(o2mol, {.multiplicity=3, .model=Model::LDA, .pp="gth-lda-valence", .vxcFit=Hamiltonian::VxcFit::Delta, .molecule={.basis="sipp"}})).TakeValue(); (void)cRef->Converge();
    const double Eref=cRef->Energy();
    {
        auto E=cRef->EnergyTerms();
        std::cout << "[O2 finite] sipp GTH-q6 LSDA triplet="<<Eref
                  << "  (Ekin="<<E["Kinetic"]<<" Een="<<E["Een"]<<" Eee="<<E["Eee"]<<" Exc="<<E["Exc"]
                  << " Enn="<<E["Enn"]<<")"<<std::endl;
    }

    const Material box=qchem::Materials::Get("O2_box16");   // the same d=2.282 dimer, centred in a 16-bohr box
    const Lattice_3D lat=LatticeOf(box);
    RunOptions o=OptionsFor(box, "O2 in-box triplet");
    o.imposeSymmetry=true;   // V1.30: was the DEFAULT; now stated, because an imposition you did not ask for is invisible in the result
    o.multiplicity=3;                                  // S=1: nUp=7, nDown=5
    // THE DENSITY CUTOFF IS STATED (2026-10-31): AUTO picks 4 Ha here -- from the basis's alpha_max = 2, ignoring the PP core
    // (alpha_pp = 8.15) and running past its own grid audit's UNDER (alias 3.9e-3) -- and the box landed 0.711 Ha LOW (-30.71018,
    // non-variational), which this gate "matched" only because the old 30/5 molecular mesh was as wrong (-30.736).  Measured:
    // 60 Ha -29.998793, 120 / 240 Ha -29.998767 = CP2K's -29.998761 (GPW, the same sipp O + GTH-PADE-q6, 16-bohr box, 400 Ry;
    // ~/Code/cp2k-runs/O2/O2_sipp_box16_*).  The auto rule is OpenWork §3 "Auto densityEcut ignores the PP core".
    o.solid.densityEcut=120.0;
    o.spins={+1,+1}; // stated (R2.5): the decoration the seed used to derive (the triplet's two O, parallel)
    o.solid.images=BasisSet::Gaussian::CellImages::HomeCellOnly;
    GpwReport report("O "+o.label, false);
    o.scf=TightGates(60); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasis(*box.cell), o)).TakeValue(); (void)calc->Converge();
    // No convergence guard (as before): the box's energy is what is compared, and it is compared as the
    // last iterate, which is what this gate has always read.
    EXPECT_NEAR(calc->LastIterateCharge(), 12.0, 1e-6);
    EXPECT_NEAR(calc->LastIterateTerms().GetTotalEnergy(), Eref, 5e-2) << "GPW-in-box triplet vs finite molecular LSDA triplet (δ)";
    EXPECT_NEAR(calc->LastIterateTerms().GetTotalEnergy(), -29.998761, 1e-4) << "ORACLE: CP2K GPW, the same basis + PP + box";
}


// PULAY WITHOUT KERKER MIXES D (OpenWork §3, 2026-10-26; pin 28).  Mixing::Pulay at KerkerG0 = 0 is the D-space Pulay
// (PulayDMixer): its history is density matrices, so V_xc sees rho[D_mix] through the DM route on EVERY iteration -- no fit,
// no rho-tilde, no cusp deficit -- and the fixed point is the rho[D] one.  The O2 box is the instrument that SEPARATED the two:
// a fitted rho-tilde fed to XC lands +7.72 mHa high (-30.70246), rho[D] gives -30.71018173 (linear D-mixing, GDM, and Kerker
// with the N4 cusp deficit all agree; doc/Pins.md pin 28).  Measured 2026-10-26: -30.7101817389 in 21 iterations, XC ρ = DM x21.
namespace
{
RunOptions O2PulayOnDOptions(const Material& box, const std::string& label)
{
    RunOptions o=OptionsFor(box, label);
    o.imposeSymmetry=true; o.multiplicity=3;
    o.spins={+1,+1}; // stated (R2.5): the decoration the seed used to derive (the triplet's two O, parallel)
    o.solid.images=BasisSet::Gaussian::CellImages::HomeCellOnly;
    o.accelerator=qchem::SCFAccelerators::Type::Null;   // no Fock history beside a density history
    return o;
}
SCFParams O2PulayOnDParams()
{
    SCFParams par=Gates(150, 1e-8, std::nullopt);
    par.Mixer=SCFParams::Mixing::Pulay; par.KerkerG0=0.0;   // Pulay WITHOUT Kerker -> the D-space mixer
    par.PulayDepth=8; par.PulayStart=5; par.StartingRelaxRo=0.45;
    return par;
}
//! The rasters this case's pilot settles on (C2 step 3, 2026-10-31: density x 20.56 from the ball's 5.55, where Hartree read 1.3 Ha).
constexpr double kO2PulayRasterX=19.20214115779529;   // 20.5590805 under the relative pair rule (2026-11-02); re-sized 2026-11-24, the absolute pair routing
//! The density ball it ends on (2026-11-02, the ball judged: Hartree 1.5 Ha, 4.7e-3, 2.3e-4, 1.1e-4 against twice the ball at cutoffFactor
//! 2, 4, 8, 16 -- the pilot's four rounds run out still OVER the 2e-5 target, and the run keeps 16 and says so; OpenWork §3 row).
//! RESOLVED 2026-11-24 (lane A, the absolute pair routing): that slow "O tail" was the RELATIVE pair rule, whose level choice scaled with the
//! ball's own ecut_0, so doubling the ball re-routed the pairs and the audit read the routing change.  Under ecut >= 2 p ln(1/eps) the ball
//! reads 0.42, 7.2e-3, 9.9e-12 Ha at cutoffFactor 2, 4, 8: it settles on 8 in 3 rounds.
//! RE-JUDGED 2026-12-11 (lane B, controller ruling A; pin 10): that 9.9e-12 at "8 vs 16" was an EMPTY certificate.  Below the ladder's rung
//! gate a completion level at 2 x L0 carries the density's top |G| layer, so cutoffFactor 8 reaches effective 16 -- exactly what 16 reaches.
//! Against a truly larger ball (effective 16 vs 32, one raster) cutoffFactor 8 reads 1.67e-4 Ha, 8x over the 2e-5 target; the climb, on
//! effective balls, settles on 12.75 (effective 25.5: 8.5e-7 against 32, round 1 5.2e-7 against x 4).
constexpr double kO2PulayCutoffFactor=12.75;
//! The energy on them (the pilot's re-converged point, 2026-11-02).
//! RE-BANKED 2026-11-24 (lane A, the absolute pair routing): -29.9988768296 -> -29.9988878897 (-11.1 uHa).  Not routing error: the
//! stated cutoffFactor 16 / x 20.56 grid still reads -29.9988768 under the new routing (the ball is converged to 1e-11 between 8 and 16);
//! the 11 uHa is the density raster at the pilot's new x 19.20 (Hartree delivered 1.4e-5 against the 2e-5 target, inside eps).  Against
//! CP2K's converged -29.998767: 0.121 mHa (was 0.110), the auto densityEcut row's residual, not this change.
//! RE-JUDGED 2026-12-11 (lane B, controller ruling A; pin 10): -29.9988878897 -> -29.9987785737 (+109.3 uHa).  The old point sat on
//! cutoffFactor 8, whose "converged to 1e-11 between 8 and 16" compared two balls that reach ONE G set (cf 8's completion level at 2 x L0
//! IS cf 16's top level); against a truly larger ball cf 8 reads 1.67e-4 Ha.  On the climb's 12.75 (effective 25.5, 8.5e-7) the panel case
//! and the pilot agree to 7e-13.  Against CP2K's converged -29.998767 (120/240 Ha): 11.6 uHa, was 0.121 mHa -- toward the oracle, so the
//! 0.12 mHa "auto densityEcut residual" above was this coincident ball.
//! RE-JUDGED 2026-12-11 (lane A, pin 10; the static V_long route's quadrature floor on the absolute pair bound): -29.9988878897 ->
//! -29.9988901527 (-2.26 uHa).  The independent route on an O2_box16 deck (vlocEps + pairRoutingEps 1e-12, at its converged D) reads the new
//! code 54 nHa off: the old relative floor left V_long lean by ~2.3 uHa.  ~/Code/qchem6-runs/anchors/lane-a-pairrouting/judge/o2box.log.
//! MERGED 2026-12-12 (land66 + lane A, pin 10): the two moves do NOT add (-2.26 uHa on cf 8, +9.6 uHa on cf 12.75): the floor lifts other
//! V_long pairs on the larger ball.  Merged -29.9987690097 (13 iterations).  At its converged D every pair on the finest level (pairRoutingEps
//! 1e-300, which also floors the static route) reads -5.7 nHa, max|dH| 3.1e-9; a cold run at vlocEps 1e-12 reads -29.9987670708 (1.9 uHa,
//! inside the stated vlocEps 1e-6).  Lane B's -29.9987785737 carried the lean static floor.  ~/Code/qchem6-runs/anchors/lane-a-pairrouting/
//! merge67/o2judge{,3}.log.  Against CP2K's converged -29.998767: 2.0 uHa (was 11.6).
constexpr double kO2PulayE=-29.9987690097;
//! The V_loc long routing tolerance the pilot's target derives (GridAccuracy::VlocEps, eps/10): the panel case states it too.
constexpr double kO2PulayVlocEps=1e-6;
} // namespace

TEST(GPW_O2Box, Γ_Imp_M3_Pulay_Anchor_Panel)   // PANEL case 4 (regime 1, Pulay on D)
{
    qchem::IterationBudget budget(32, "O2 box triplet, Pulay on D (regime 1; 25 measured, 2026-10-29 panel baseline)");
    const Material box=qchem::Materials::Get("O2_box16");
    const Lattice_3D lat=LatticeOf(box);
    RunOptions o=O2PulayOnDOptions(box, "O2 in-box triplet, Pulay on D");
    // THE GRID IS A CONTROLLED VARIABLE ON THE PANEL (controller ruling 2026-10-31): the panel's subject is the accelerator, so the
    // rasters are STATED at what the pilot settles on (Γ_Becke_Imp_M3_Pulay_PilotSizesTheRaster gates the pilot and its cost).
    o.accuracy.eps=0.0; o.solid.tolerances.rasterX=kO2PulayRasterX; o.solid.cutoffFactor=kO2PulayCutoffFactor; o.solid.tolerances.vlocEps=kO2PulayVlocEps;
    std::vector<std::string> xcRho;
    const SCFParams par=O2PulayOnDParams();
    GpwReport report("O "+o.label, false);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasis(*box.cell), o), [&xcRho](const qchem::SCFIterator::IterationRow& p){ xcRho.push_back(p.eb.charge.xcRho); }).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    ASSERT_FALSE(xcRho.empty());
    for (size_t i=0;i<xcRho.size();i++) EXPECT_EQ(xcRho[i], "DM") << "iteration " << i+1 << ": V_xc must see rho[D] (pin 28)";
    // RE-BANKED 2026-10-31 (C2 step 3): -30.71018173 was the ball raster's (Hartree 1.3 Ha off at fixed D: the pilot's audit); on the rasters the
    // pilot settles -30.1051713, re-judged against CP2K's -29.998761 (GPW, 16-bohr box, 400 Ry): 0.106 Ha, was 0.711 -- the rest is the auto
    // densityEcut ignoring the PP core (OpenWork §3), not the raster.  The rho[D] / fitted-rho-tilde comparison above is the 2026-10-26 one.
    // RE-JUDGED 2026-11-02 (pin 10; the density ball judged): on the ball the pilot now also sizes (cutoffFactor 16) it was -29.9989028,
    // 0.14 mHa from CP2K's -29.998761 (was 106 mHa) -- that 0.106 Ha WAS the ball.  With V_loc long's routing at the derived eps/10
    // (vlocEps 1e-6, was 1e-5) it is kO2PulayE, -29.9988768: 0.11 mHa from CP2K -29.998761 (120/240 Ha -29.998767) -- toward it.
    EXPECT_NEAR(R->Energy(), kO2PulayE, 2e-8) << "the rho[D] fixed point on the sized rasters and ball";
}

// THE PILOT, AND WHAT IT COSTS (C2 step 3; the controller's condition: a user pays the re-convergence, so it is gated, not hidden): the
// same case auto-sized.  On the ball's rasters (density x 5.55) Hartree is 1.3 Ha off at fixed D, so the energy run's pilot raises the
// density raster once and re-converges from the audited D; it lands where the stated-raster panel case lands, and its cost is pinned.
// THE BECKE KIND STATED (lane B selector A, 2026-11-28): the panel case above leaves the XC mesh unstated and has no pilot, so the point-count
// selector puts it on Becke; an unstated mesh on THIS pilot run now tries the uniform route first and settles there (4 rounds, L0 x 72.07,
// -29.9988811457: 6.7 uHa from the Becke point kO2PulayE, inside the 2e-5 target, 0.120 mHa from CP2K's -29.998761 against Becke's 0.127;
// pin 10, the two routes judged against each other).  The twin claim is the RASTER sizing on the panel case's route, so this states Becke's
// kind alone (sized by eps, as main's Auto -> Becke was) and keeps it.
TEST(GPW_O2Box, Γ_Becke_Imp_M3_Pulay_PilotSizesTheRaster)
{
    const Material box=qchem::Materials::Get("O2_box16");
    const Lattice_3D lat=LatticeOf(box);
    RunOptions o=O2PulayOnDOptions(box, "O2 in-box triplet, Pulay on D, pilot");
    o.quadratureMesh=qcMesh::BeckeXCParams(); o.quadratureMeshKindOnly=true;   // the Becke kind alone: the panel case's route, its mesh sized by eps
    GpwReport report("O "+o.label, false);
    qchem::report::TimingWindow window("O2 pilot table count", /*driver*/false);
    o.scf=O2PulayOnDParams(); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasis(*box.cell), o)).TakeValue(); (void)calc->Converge();
    const qchem::report::json ledger=window.Breakdown();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    const auto cost=calc->PilotCost();
    // ONE QUADRATURE AND ONE TABLE SET PER DISTINCT MESH over the whole pilot (hub option B stage 3, lane A 2026-12-01): the run's Becke mesh
    // and the two rung-up meshes its per-round references audit on (angular, radial) are the SAME every round while the mesh holds, so each
    // is built ONCE (before: once per round, 3 x 3 = 9).  Counted from the TIMING LEDGER, which every build charges wherever it happens --
    // not from the stores' own bookkeeping (stage 1's lesson; mutation-checked 2026-12-01: rebuilding per round reads 9 and fails).
    auto calls=[&](const std::string& bucket)
    {
        return ledger.contains(bucket) ? ledger.at(bucket).at("calls").get<size_t>() : size_t(0);   // keyed by the bucket's name (D-REPORT-TREE-REVIEW C1)
    };
    const size_t quadratures=calls("setup: XC quadrature build (mesh + fold are its children)"), phi=calls("setup: XC-mesh Phi tables");
    std::cout<<"[table store] O2: rounds "<<cost.rounds<<"; ledger: quadratures "<<quadratures<<", Phi "<<phi<<"; stores: Phi "<<cost.phiBuilds<<std::endl;
    // FOUR distinct meshes since the angular look-ahead (lane S 2026-12-03, the NaF PBE tier escape): the run's (40, L29), its two rungs up
    // (L35, nR 60), and the angular rung PAST L35 (L41) that a first angular measurement now reads its ratio from -- each still built once.
    // FOUR again since the default beckeEps 1e-7 (lane B 2026-12-10): the gather's tight P-set bound at eps 1e-6 (2026-12-08) had raised round
    // 0's angular tail estimate to 5.4e-7 (from 1.9e-7) and sent round 1's look-ahead one rung further (L47, five meshes); at 1e-7 the
    // partition's jumps fall back under the climb's differences and the pilot builds the four it did before.  Each distinct mesh once.
    // THREE since the early bound (user ruling 2026-12-13, "Allow it" / "Settled by the bound"): round 0's angular d1 (L29 vs L35, 1.7e-7)
    // + its rungs left x d1 stays under the target, so the angular axis settles by the bound and the look-ahead mesh (L41) is never built.
    EXPECT_EQ(quadratures, 3u) << "the run's mesh and its two rungs, each built once over the 2 rounds (the early bound needs no look-ahead)";
    EXPECT_EQ(phi, 3u) << "one block on each of the three point sets, built once";
    EXPECT_EQ(cost.phiBuilds, phi) << "every table went through the run's stores";
    EXPECT_EQ(cost.retiredPhiStoresAlive, 0u) << "the pilot's end frees the rungs' tables";
    // 2026-11-02 (the density ball judged): the raster settles in round 1 as before, but the ball doubles in every round and the pilot's
    // four rounds end with it still over (1.1e-4 at cutoffFactor 16 against the 2e-5 target, the tail not yet geometric): NOT settled,
    // said so, and the run keeps cutoffFactor 16.  Pinned as measured; when the ball's slow O tail is understood this goes back to settled.
    // UNDERSTOOD 2026-11-24 (lane A): the tail was the relative pair rule re-routing with the ball (kO2PulayCutoffFactor); under the absolute
    // pair routing the pilot SETTLES in 3 rounds on cutoffFactor 8, 22 re-convergence iterations.
    // THE BALL CLIMBS AT ROUND 0'S D (lane B 2026-12-04, qchem.RasterPilotBall, policy row PilotBallClimb): round 0's ball misses by 0.42 Ha,
    // over 25x the target, so it climbs 2 -> 4 -> 8 through two more references at that D (4 vs 8: 2.2e-2 over; 8 vs 16: 1.8e-11, meets)
    // and the run re-converges ONCE at cutoffFactor 8; round 1 confirms the ball and reads the Hartree raster clean.  2 rounds, not 3, on
    // the same grids.
    EXPECT_TRUE(cost.settled) << "the raster and the ball both meet the 2e-5 target";
    EXPECT_EQ(cost.rounds, 2) << "round 0 climbs the ball at its D, round 1 confirms";
    EXPECT_EQ(cost.xcQuadratureBuilds, 1u) << "the Becke mesh never moves in this pilot, so its rounds keep the run's one quadrature (hub option B stage 3 (1))";
    EXPECT_LE(cost.reconvergeIterations, 30u) << "one re-convergence from the audited D (two, 22 iterations, before the climb; 37 under the relative rule)";
    EXPECT_EQ(calc->SizedSetup()->opts.solid.cutoffFactor, kO2PulayCutoffFactor) << "the ball it ends on";
    // THE BALL BEFORE THE HARTREE RASTER (lane B 2026-12-01; policy rows PilotHartreeAtWrongBall / PilotHartreeAtSettledBall): this case's
    // round 0 is the LiCoO2 pattern -- the ball 0.42 Ha off at cutoffFactor 2 while the Hartree row, read through it, demands x 19.2.
    // Round 0's ball climbs to cutoffFactor 8, so its Hartree demand (x 19.2) is DEFERRED, not applied; round 1's ball meets eps, its
    // Hartree reading is clean, and the ball's own raster at cutoffFactor 8 (x 19.52) already meets it, so the raster stays the ball's.
    // That is the grid the panel case states (rasterX 19.2 at cutoffFactor 8 rounds to the same x 19.52), and the energy below is its.
    const auto deferred=qchem::policy::Rows(qchem::report::CurrentRunReport(), "PilotHartreeAtWrongBall");
    const auto settled =qchem::policy::Rows(qchem::report::CurrentRunReport(), "PilotHartreeAtSettledBall");
    ASSERT_EQ(deferred.size(), 1u) << "one deferral per round whose ball rises (round 0, which climbs)";
    for (const auto& r : deferred)
    {
        EXPECT_GT(r["detail"]["ballMiss"].get<double>(), 2e-5) << "a deferral needs a ball over its target";
        EXPECT_GT(r["detail"]["deferredDemand"].get<double>(), 0.0) << "and a Hartree demand to defer";
    }
    EXPECT_EQ(deferred[0]["detail"]["round"].get<int>(), 0);
    ASSERT_EQ(settled.size(), 1u) << "the clean judgement, once, at the first round whose ball meets eps";
    const auto& s=settled[0]["detail"];
    EXPECT_EQ(s["round"].get<int>(), 1);
    EXPECT_EQ(s["replacesDeferred"]["round"].get<int>(), 0) << "it names the deferred demand it replaces";
    const auto climbs=qchem::policy::Rows(qchem::report::CurrentRunReport(), "PilotBallClimb");
    ASSERT_EQ(climbs.size(), 1u) << "round 0 climbs, once";
    EXPECT_EQ(climbs[0]["detail"]["to"].get<double>(), kO2PulayCutoffFactor) << "to the ball the doubling rounds reached";
    EXPECT_TRUE(climbs[0]["detail"]["settled"].get<bool>()) << "it met eps at that D";
    // ... or than the CONDITIONING VERDICT demanded (policy ConditioningVerdict, lane S 2026-12-17): it reads the near-null overlap directions
    // the Hartree row cannot, and raised this box's rasters (round 0) on its own measure.
    double verdictX=0.0;
    for (const auto& v : qchem::policy::Rows(qchem::report::CurrentRunReport(), "ConditioningVerdict"))
        if (v["detail"].contains("xRaster")) verdictX=std::max(verdictX, v["detail"]["xRaster"].get<double>());
    EXPECT_LE(s["rasterAfter"].get<double>(), std::max(s["cleanDemand"].get<double>(), verdictX)+1e-9)
        << "the raster is no finer than the clean demand or the conditioning verdict's";
    EXPECT_LE(calc->SizedSetup()->opts.solid.tolerances.rasterX, kO2PulayRasterX) << "never above the panel case's stated raster";
    EXPECT_NEAR(R->Energy(), kO2PulayE, 1e-6) << "the pilot's re-converged point is the stated-grid panel case's";
}

// THE RETENTION POLICY'S OTHER ANSWER (hub option B stage 3 (2); controller 2026-12-01, the RAM condition): with `xcPointsRetention rebuild`
// stated -- what `auto` answers when the meshes held would not fit the memory budget -- the pilot keeps ONLY the run's points and builds,
// uses and frees each round's two rung-up meshes as before the registry, plus round 0's angular look-ahead (L41): 1 + 2 x 2 rounds + 1 = 6
// quadratures and 6 Phi tables (one block), and nothing retired stays alive.  (2 rounds since the ball climbs at round 0's D, lane B
// 2026-12-04; its references are on the run's own mesh, so they build no quadrature.)  The confirming rounds CARRY round 0's look past (lane S
// 2026-12-04, OpenWork §4 lever (c)), so L41 is built once, not once per round (10 before).  The default (`auto`, this small box fits) is the
// test above: 4 of each.  The same pilot, the same numbers.
TEST(GPW_O2Box, Γ_Becke_Imp_M3_Pulay_PilotRebuildsItsReferencesWhenRetentionSaysSo)
{
    const Material box=qchem::Materials::Get("O2_box16");
    const Lattice_3D lat=LatticeOf(box);
    RunOptions o=O2PulayOnDOptions(box, "O2 in-box triplet, Pulay on D, pilot, rebuild");
    o.quadratureMesh=qcMesh::BeckeXCParams(); o.quadratureMeshKindOnly=true;
    o.solid.xcPointsRetention=qchem::policy::XCPointsRetention::Rebuild;
    GpwReport report("O "+o.label, false);
    qchem::report::TimingWindow window("O2 pilot table count, rebuild", /*driver*/false);
    o.scf=O2PulayOnDParams(); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasis(*box.cell), o)).TakeValue(); (void)calc->Converge();
    const qchem::report::json ledger=window.Breakdown();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    const auto cost=calc->PilotCost();
    auto calls=[&](const std::string& bucket)
    {
        return ledger.contains(bucket) ? ledger.at(bucket).at("calls").get<size_t>() : size_t(0);   // keyed by the bucket's name (D-REPORT-TREE-REVIEW C1)
    };
    const size_t quadratures=calls("setup: XC quadrature build (mesh + fold are its children)"), phi=calls("setup: XC-mesh Phi tables");
    std::cout<<"[table store] O2 rebuild: rounds "<<cost.rounds<<"; ledger: quadratures "<<quadratures<<", Phi "<<phi<<std::endl;
    ASSERT_EQ(cost.rounds, 2);
    // At the default beckeEps 1e-7 (lane B 2026-12-10) the confirming round carries the look-ahead again, as before the tight P-set bound
    // (at eps 1e-6 that bound's partition sent round 1 one rung further, L47: eight builds).
    // ... and since the early bound (user ruling 2026-12-13) round 0 builds no look-ahead at all: its bound settles the angular axis.
    EXPECT_EQ(quadratures, 1u+2u*2u) << "the run's points kept, each round's two rung meshes rebuilt; no look-ahead (the early bound settles the axis)";
    EXPECT_EQ(phi, 1u+2u*2u);
    EXPECT_EQ(cost.retiredPhiStoresAlive, 0u) << "a rebuilt reference's tables are freed with it";
    EXPECT_NEAR(R->Energy(), kO2PulayE, 1e-6) << "retention moves no number";
}

// THE SITE PARTITION ON THE UNIFORM ROUTE (controller ruling 2026-11-28, gate i): the uniform XC raster answers the integrated site moments
// through the structure's site partition (qcMesh::SitePartition: the periodic Becke partition at the voxels), so they must be the
// Becke mesh's site-block moments of the same model.  The O2 triplet: two parallel moments, each exactly 1 by symmetry (both routes,
// any partition), so the case checks the WIRING (a site per atom, the sum, no NaN) and the two quadratures' agreement; the AFM case
// whose moments a broken partition cannot fake is GPW_MnO's twin.
// The model: the box's triplet with PERIODIC images (HomeCellOnly is the uniform route's open defect, OpenWork §3), densityEcut 60 Ha
// (the box's measured near-converged cutoff: -29.998793, 32 uHa from 120 Ha's), grids stated (accuracy 0).  Only the XC mesh differs.
namespace
{
// MEASURED 2026-11-28 (lane B): uniform 0.9999999876 x2 (E -29.9988207776), Becke 0.9999992664 x2 (E -29.9987930716): 7.2e-7 e apart,
// most of it the Becke mesh's own quadrature (its moments sum 1.5e-6 short of 2; the raster's tile the cell, 2.5e-8).  The tolerance 1e-5
// is 14x that; a thread-count change moves the moments ~1e-9 e (SCF roundoff), four decades inside.
constexpr double kO2SiteMomentTol=1e-5;
rvec_t O2BoxSiteMoments(bool uniform)
{
    const Material box=qchem::Materials::Get("O2_box16");
    const Lattice_3D lat=LatticeOf(box);
    RunOptions o=OptionsFor(box, uniform ? "O2 box triplet, uniform XC" : "O2 box triplet, Becke XC");
    o.imposeSymmetry=true; o.multiplicity=3; o.spins={+1,+1};
    o.solid.images=BasisSet::Gaussian::CellImages::Periodic;
    o.solid.densityEcut=60.0;
    o.accuracy.eps=0.0;
    if (uniform) SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;
    else
    {
        o.quadratureMesh=qcMesh::BeckeXCParams(40, -1.0, 29);
        SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    }
    GpwReport report("O "+o.label, false);
    o.scf=TightGates(60);
    auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasis(*box.cell), o)).TakeValue();
    (void)calc->Converge();
    auto R=calc->Result();
    EXPECT_TRUE(R) << o.label << ": " << Why(R);
    const rvec_t mu=calc->LastIterateTerms().charge.siteMoments;
    std::printf("[O2 site moments] %s:", o.label.c_str());
    for (size_t a=0; a<mu.size(); a++) std::printf(" %.10f", mu[a]);
    std::printf("  E %.10f\n", calc->LastIterateTerms().GetTotalEnergy());
    return mu;
}
} // namespace
TEST(GPW_O2Box, Γ_Uni_Imp_M3_eqBecke_Long)
{
    const rvec_t mu=O2BoxSiteMoments(true), mb=O2BoxSiteMoments(false);
    ASSERT_EQ(mu.size(), 2u) << "the uniform raster answers one integrated moment per site";
    ASSERT_EQ(mb.size(), 2u);
    for (size_t a=0; a<2; a++)
    {
        EXPECT_TRUE(std::isfinite(mu[a]));
        EXPECT_NEAR(mu[a], mb[a], kO2SiteMomentTol) << "site " << a << ": the uniform route's moment is the Becke route's";
    }
    EXPECT_NEAR(mu[0]+mu[1], 2.0, 1e-6) << "the shares tile the cell: the moments sum to the triplet's 2 unpaired electrons";
}


// Mn PSEUDO-ATOM IN A BOX through the CRYSTAL (GPW) path vs the molecular facade -- the d-channel sibling
// of GPW_SiBox.Γ_Uni_Imp_eqFinite, and the cheap localiser for MnO's ~356 Ha over-binding.  Both
// real-space KB routes are now oracle-matched on this very PP (atomic radial -14.230 unpolarised /
// molecular Cartesian -14.668 polarised, vs CP2K ATOM -14.243986 restricted), so if the GPW path also
// lands near the facade the crystal KB is exonerated and the MnO defect lives elsewhere (multi-species,
// O, Ewald/alignment); if it does not, this is the l=2 crystal defect, isolated to ONE atom and one hour
// instead of the 4-atom magnetic cell.
// MEASURED 2026-08-06 -- THE ANSWER IS BASIS CONDITIONING, not the KB:
//   * CARTESIAN d carries the s contaminant (x^2+y^2+z^2), so our Mn window (7 s + 8 d LMultiplets x 6
//     Cartesian components = 55 functions) is RANK-DEFICIENT before any physics: lambdaMin 1.15e-07,
//     cond 8.2e7, and the GPW vet ABORTS.  The molecular facade only survives it by dropping modes --
//     its own log says "[ortho] dropped 5 near-null overlap mode(s) of 55".  A near-null direction that
//     the SCF can occupy is the classic variational-collapse mechanism, and MnO's 4-atom cell (154
//     functions, cond 7e8) sits in exactly that regime -- which fits -417 Ha vs the -61.47 oracle far
//     better than the 3e-2 analytic-vs-mesh KB discrepancy does.
//   * SPHERICAL d (5 pure components, no contaminant) is the natural cure but is NOT AVAILABLE on the
//     GPW path: it throws "the orbital basis is not a molecular Gaussian basis (no Gaussian::LatticeSum1E)"
//     -- the spherical lineage does not implement the lattice-sum face (cf. the parked S3b spherical work).
//   => CURED 2026-08-06 (user's insight): keep the d set and drop the s window to TWO functions.  The
//      contaminants already span the mid/tight s space, so only the DIFFUSE 4s tail (0.10) and one tight
//      s (24) are needed -- 2s+8d gives lambdaMin 3.0e-03 / cond 2.1e3 (from 1.15e-07 / 8.2e7) at a cost
//      of just 2 mHa (facade -14.6661 vs the rank-deficient 7s+8d's -14.6681).  Trimming the d count
//      instead "fixes" conditioning but costs 0.55 Ha (7s+4d -> -14.11): the d set is the physics, the
//      s window was the redundancy.  NB CP2K solves this same LMultiplet list SPHERICALLY (its log: 55
//      Cartesian vs 47 spherical functions) and never sees the contaminant -- apples-to-oranges when
//      comparing its oracles.  GPW_MN_SPHERICAL=1 re-runs the (throwing) spherical arm.
// THIS IS NOW A GATE: the first OCCUPIED-d species validated end to end through the crystal path.
TEST(GPW_MnBox, Γ_M6_Smear_eqFinite)
{
    // (The spherical arm -- GPW_MN_SPHERICAL / GPW_BASIS_SPH environment switches, doc/SphericalLatticePlan.md I1/I3 -- is a CAMPAIGN A/B, not a gate:
    //  env switches are retired (D-ENV 6d.4), so this gate runs the Cartesian SR arm; the spherical arm is a deck with basis.angular "spherical".)
    const bool spherical=false;
    const bool sphBasis =false;
    Molecule mnmol; mnmol.Insert(Site{25, {0,0,0}});
    // The finite twin is the δ route (2026-10-31; the molecular default since, stated here anyway): no Vxc fit, like the GPW.  With
    // the fit bases' d LMultiplets back it lands 1.5 mHa from the box at its auto cutoff and 0.03 mHa from the box's converged-cutoff
    // value (-14.63650); the auxiliary (A1) route sits 35 mHa above (the A1 Vxc fit on this sextet).
    auto cRef=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(mnmol, {.multiplicity=6, .model=Model::LDA, .pp="gth-lda-valence", .vxcFit=Hamiltonian::VxcFit::Delta, .molecule={.basis=sphBasis?"valence_lowq_sph":"valence_lowq_sr", .angular=spherical ? Angular::Spherical : Angular::Cartesian}})).TakeValue(); (void)cRef->Converge();
    const double Eref=cRef->Energy();
    std::cout << "[Mn finite] "<<(sphBasis?"valence_lowq_sph":"valence_lowq_sr")<<" LSDA sextet (q7, "
              <<(spherical?"SPHERICAL":"CARTESIAN")
              <<")="<<Eref<<"   (CP2K ATOM UKS sextet oracle -14.674425)"<<std::endl;

    const Material box=qchem::Materials::Get("Mn_box16");
    const Lattice_3D lat=LatticeOf(box);
    RunOptions o=MnBoxOptions(box, "Mn atom-in-box sextet");   // S=5/2 Hund: nUp=6, nDown=1
    SCFParams par=Gates(40, 1e-5, std::nullopt); par.SmearingkT=5e-3;
    // CARTESIAN d carries the s CONTAMINANT (x^2+y^2+z^2), so 8 d LMultiplets duplicate the 7-function s space
    // -- measured lambdaMin 1.15e-07 / cond 8.2e7 on this one-atom box, i.e. the basis is rank-deficient
    // BEFORE any physics runs.  SPHERICAL d (5 pure components) removes the contaminant; GPW_MN_SPHERICAL=1
    // selects it for the A/B -- via the SPHERICAL LATTICE VIEW (doc/SphericalLatticePlan.md I1): the
    // NATIVE Angular::Spherical family has no LatticeSum1E capability (the historical blocker -- feeding
    // it here died on the GPW cross-cast), so the view over the Cartesian engine is the working door.
    std::shared_ptr<const Real_BS> mnbasis(
        BasisSet::Gaussian::Factory(sphBasis?BasisSetData::VALENCE_LOWQ_SPH:BasisSetData::VALENCE_LOWQ_SR,
                                    box.cell.get(), BasisSet::Gaussian::Engine::MnD,
                                    BasisSet::Gaussian::Angular::Cartesian));
    if (spherical) mnbasis=BasisSet::Gaussian::PG_Spherical::MakeSphericalLatticeView(mnbasis);
    std::cout << "[Mn in-box] angular=" << (spherical?"SPHERICAL":"CARTESIAN") << std::endl;
    GpwReport report("Mn "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, mnbasis, o)).TakeValue(); (void)calc->Converge();
    const double E=calc->LastIterateTerms().GetTotalEnergy();   // as before: the energy is pinned, convergence is not asserted
    std::cout << "[Mn in-box] GPW="<<E<<"  facade="<<Eref<<"  diff="<<(E-Eref)<<std::endl;
    EXPECT_NEAR(calc->LastIterateCharge(), 7.0, 1e-6);
    EXPECT_NEAR(E, Eref, 3e-2) << "GPW d-channel vs the molecular facade, δ route (measured 1.5 mHa)";
    // did-E-move anchor (2s+7d, the SR-trimmed cell basis).  RE-BANKED 2026-10-31 (C2 step 3): -14.6380 carried the ball raster (Hartree 2.4
    // mHa off at fixed D); on the rasters the pilot settles -14.63653, re-judged against the finite twin above (-14.6365281: 4e-6, was 1.5e-3).
    if (!spherical)
        EXPECT_NEAR(E, -14.63653, 1e-4);
}


// SHUBNIKOV S4, THROUGH SCF (doc/SymmetryUpgradePlan.md §7 step 7): the imposed magnetic star-average
// confines the magnetization to the STAGGERED sector by construction -- every iterate's m is projected
// onto the Shubnikov-symmetric cone, so the AFM order cannot leak into a net moment and the sublattice
// mirror holds EXACTLY at every iteration, converged or not.  Fixture: the cheapest genuinely staggered
// crystal -- two neutral Mn (the d5s2 Hund pair) in a cubic box, CsCl/B2 arrangement, AFM flip on the
// second.  Bounded iterations (this gate tests SYMMETRY through the live SCF loop, not convergence).
// The through-SCF GREY negative control lives on MnO (MNO_IMPOSE=2): THIS cell's detected grey group is
// all site-preserving (every cubic W admits tau=0), so grey imposition here would be a vacuous control.
TEST(GPW_Mn2Box, Γ_Becke_Shub_Pol_Smear_SAD_KeepsOrder)
{
    const Material box=qchem::Materials::Get("Mn2_box7");     // Mn +m at 0, Mn -m at 1/2 (the AFM flip), a=7
    const Lattice_3D lat=LatticeOf(box);
    RunOptions o=OptionsFor(box, "Mn2 B2 AFM imposed");
    o.multiplicity=1; o.spin=SpinGroup::Polarized;
    o.spins={+1,-1}; // stated (R2.5): the decoration the seed used to derive (Mn up, Mn down)
    o.seed=qchem::ChargeDensity::SeedStrategy::SAD;      // neutral Mn: the library's d5s2 spin pair
    o.imposeSymmetry=true;                                // S3 resolves the SHUBNIKOV group from the flips
    o.ortho=qchem::CholeskyPivoted; o.orthoTol=1e-4;
    o.quadratureMesh=qcMesh::BeckeXCParams(20, -1.0, 11);         // coarse quadrature: symmetry, not accuracy
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    SCFParams par=Gates(6, 1e-9, std::nullopt);                   // BOUNDED: this gate tests symmetry through the loop, not convergence
    par.SmearingkT=5e-3;                                  // the open-d-manifold tie smoother
    par.StartingRelaxRo=0.45;
    GpwReport report("Mn "+o.label, par.Verbose);
    qchem::BoundedSCF bounded("the gate tests symmetry THROUGH the loop (6 iterations), not convergence");
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*box.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue(); (void)calc->Converge();
    const GpwHandles h=LastIterateHandles(*calc);
    ASSERT_TRUE(h.cd) << "the run must produce a final density";

    // The final density through the spin-resolved face: the order must be ALIVE and EXACTLY mirrored.
    const auto* pol=dynamic_cast<const qchem::ChargeDensity::SpinResolved_CD*>(h.cd);
    ASSERT_NE(pol, nullptr);
    // The INTEGRATED site moments, in electrons, over the Becke basins this gate's mesh pins.
    const rvec_t mu=calc->LastIterateTerms().charge.siteMoments;
    ASSERT_EQ(mu.size(), box.cell->GetNumAtoms()) << "a Becke mesh has one basin per site";
    const double m1=mu[0], m2=mu[1];
    {   // its own precision, stated: it read 10 digits only while an earlier print leaked setprecision(10) onto cout
        const std::streamsize prec=std::cout.precision(10);
        std::cout << "[Mn2 imposed] after "<<calc->IterationCount()<<" iterations: m1="<<m1<<" m2="<<m2
                  << " m1+m2="<<m1+m2<<" Etot="<<calc->LastIterateTerms().GetTotalEnergy()<<std::endl;
        std::cout.precision(prec);
    }
    EXPECT_GT(std::abs(m1), 2.0) << "the AFM order must SURVIVE the imposed SCF loop";   // measured 3.94 e
    // Measured 2026-11-05 at the 6-iteration cap: m1+m2 = 0 on these moments, and 4e-16 for the D-density
    // integrated on a 2 bohr sphere round each Mn.  The mirror is exact, not merely driven toward.
    EXPECT_NEAR(m1+m2, 0.0, 1e-8*std::abs(m1))
        << "the imposed SCF must keep the sublattice mirror";
    EXPECT_NEAR(pol->GetTotalSpin(), 0.0, 1e-8) << "an imposed AFM pair carries zero net moment";
}

// THE IMPOSED GGA UNDER A MAGNETIC (SHUBNIKOV) GROUP (lane S 2026-12-02): grad m is ODD under the flip ops -- its star average carries the
// character chi on every edge and the stabiliser projector P_H^chi, and it is NOT zeroed at the flip-fixed points (m is, its slope need
// not be).  Claim: PBE imposed reproduces PBE free on the same invariant mesh, converged in the same AFM basin, with the same moments,
// and the adjoint's health reads roundoff.  The cheapest staggered crystal (Γ_Becke_Shub_Pol_Smear_SAD_KeepsOrder's fixture).
TEST(GPW_Mn2Box, Γ_Becke_PBE_Shub_Pol_Smear_SAD_eqFree)
{
    const Material box=qchem::Materials::Get("Mn2_box7");     // Mn +m at 0, Mn -m at 1/2 (the AFM flip), a=7
    const Lattice_3D lat=LatticeOf(box);
    RunOptions o=OptionsFor(box, "Mn2 B2 AFM PBE free");
    o.model=qchem::Hamiltonian::Model::PBE;
    o.multiplicity=1; o.spin=SpinGroup::Polarized;
    o.spins={+1,-1};
    o.seed=qchem::ChargeDensity::SeedStrategy::SAD;
    o.ortho=qchem::CholeskyPivoted; o.orthoTol=1e-4;
    o.quadratureMesh=qcMesh::BeckeXCParams(20, -1.0, 11);
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    o.solid.quadratureMeshSymmetric=true;   // STATED: both arms on the same invariant mesh (unstated is policy QuadratureMeshInvariance: plain)
    struct Arm {double E, m1, m2; std::optional<double> health;};
    auto run=[&]{
        SCFParams par=TightGates(100);
        par.SmearingkT=5e-3;
        par.StartingRelaxRo=0.45;
        GpwReport report("Mn "+o.label, par.Verbose);
        o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*box.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue(); (void)calc->Converge();
        auto r=calc->Result(); EXPECT_TRUE(r) << Why(r);
        const rvec_t mu=calc->LastIterateTerms().charge.siteMoments;
        EXPECT_EQ(mu.size(), 2u);
        return Arm{r ? r->Energy() : 0.0, mu.size()>1 ? mu[0] : 0.0, mu.size()>1 ? mu[1] : 0.0, calc->LastIterateTerms().charge.xcAdjointResidual};
    };
    o.imposeSymmetry=false;
    const Arm F=run();
    o.label="Mn2 B2 AFM PBE imposed"; o.imposeSymmetry=true;
    const Arm R=run();
    {
        const std::streamsize prec=std::cout.precision(12);
        std::cout<<"[imposed GGA, Shubnikov] free E="<<F.E<<" m=("<<F.m1<<", "<<F.m2<<")  imposed E="<<R.E<<" m=("<<R.m1<<", "<<R.m2
                 <<")  dE="<<R.E-F.E<<" health="<<(R.health ? *R.health : -1.0)<<std::endl;
        std::cout.precision(prec);
    }
    EXPECT_GT(std::abs(F.m1), 2.0) << "the free arm must land in the AFM basin for the comparison to mean anything";
    // Measured 2026-12-02: 3.5e-10, moments 3.9620735 on both arms; the gate is the TightGates convergence class.
    EXPECT_NEAR(R.E, F.E, 3e-8) << "imposed PBE under the Shubnikov group must be free PBE on the same invariant mesh";
    EXPECT_NEAR(R.m1, F.m1, 1e-5);
    EXPECT_NEAR(R.m1+R.m2, 0.0, 1e-8*std::abs(R.m1)) << "the imposed run keeps the sublattice mirror exactly";
    ASSERT_TRUE(R.health);
    EXPECT_LT(*R.health, 1e-12) << "the GGA adjoint w is covariant under the magnetic group too (grad m odd)";
}

// THE ROW'S SITE MOMENTS ARE THE ITERATE'S, ON EVERY MIXER (OpenWork §3, 2026-11-12).  A D-mixer's row carries the first-order
// energy E_T, whose breakdown is E[D_in]'s, and its moments used to come with it: the MIXED D_in's, while a field mixer's row read
// D_out's.  NiO iteration 1 then read m_site 2.48 under D-Pulay and 0.076 under Kerker from the SAME D_out (0.0761 on both), which
// was reported as "Kerker erases the magnetization".  The claim: on D-space Pulay and on Kerker+Pulay alike, the last row's
// moments are exactly the final iterate's (the facade's exact E_KS[D_out] refresh).  Bounded: a reporting gate, not convergence.
TEST(GPW_Mn2Box, Γ_Becke_Shub_Pol_Smear_SAD_RowMomentsAreTheIterates)
{
    const Material box=qchem::Materials::Get("Mn2_box7");
    const Lattice_3D lat=LatticeOf(box);
    for (const bool kerker : {false, true})
    {
        RunOptions o=OptionsFor(box, kerker ? "Mn2 rows, Kerker+Pulay" : "Mn2 rows, Pulay on D");
        o.multiplicity=1; o.spin=SpinGroup::Polarized;
        o.spins={+1,-1};
        o.seed=qchem::ChargeDensity::SeedStrategy::SAD;
        o.imposeSymmetry=true;
        o.ortho=qchem::CholeskyPivoted; o.orthoTol=1e-4;
        o.quadratureMesh=qcMesh::BeckeXCParams(20, -1.0, 11);
        SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
        SCFParams par=Gates(3, 1e-9, std::nullopt);
        par.SmearingkT=5e-3;
        par.StartingRelaxRo=0.45;
        par.Mixer=SCFParams::Mixing::Pulay; par.KerkerG0=kerker ? 1.0 : 0.0;   // G0 = 0: the D-space Pulay (an E_T row)
        par.PulayDepth=8; par.PulayStart=2;                                     // the history engages inside the 3 rows
        GpwReport report("Mn "+o.label, par.Verbose);
        qchem::BoundedSCF bounded("a reporting gate on the rows (3 iterations), not convergence");
        std::vector<rvec_t> rows;
        o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*box.cell, BasisSetData::VALENCE_LOWQ_SR), o), [&rows](const qchem::SCFIterator::IterationRow& p){ rows.push_back(p.eb.charge.siteMoments); }).TakeValue(); (void)calc->Converge();
        ASSERT_FALSE(rows.empty());
        const rvec_t last=rows.back(), final=calc->LastIterateTerms().charge.siteMoments;
        ASSERT_EQ(last.size(), box.cell->GetNumAtoms()) << o.label << ": a Becke mesh has one basin per site";
        ASSERT_EQ(final.size(), last.size());
        EXPECT_GT(std::abs(final[0]), 0.1) << o.label << ": the instrument -- an order to report";
        for (size_t a=0;a<last.size();a++)
            EXPECT_NEAR(last[a], final[a], 1e-10*std::abs(final[0])) << o.label << ": site " << a << " -- the row must report D_out";
    }
}

// THE SPIN WIDENING, solid (OOD-SOLID G4 spinGroup row; user ruling 2026-12-03, mechanism (A)): an UNPOLARIZED converged state restored
// into a POLARIZED run, seeded by the STATED per-site spins (the restored rho split rho/2 each way, then each stated site's own block split
// by the library's Hund polarization).  Claim: from one unpolarized save, the AFM [+1,-1] and the FM [+1,+1] restores each CONVERGE, KEEP
// their arrangement with the cold start's moment, and RANK as the cold SAD starts seeded the same way do.  And an unstated seed is REFUSED,
// naming the key.  FREE (no imposition: the grey state's blocks are not the magnetic group's).
// NOT claimed: the same stationary state as the cold start.  MEASURED 2026-12-03 (one stated recipe on every arm): each restore converges
// ABOVE its cold twin -- AFM -29.24082 vs -29.25592 (15 mHa), FM -29.18937 vs -29.19403 (4.7 mHa) -- with the same moments (3.940 vs 3.953;
// 4.972 both).  The widened seed carries the unpolarized state's d-orbital anisotropy and the cold SAD seed is spherical: on this open d5
// dimer they settle in different local minima (CLAUDE.md: a basin-sensitive case restates its claim).  The mechanism's exact check is the
// molecule's: DZVP_H2.HF_Pol_Saved_WidenedBreaksTheStretchedBond reaches PySCF's broken-symmetry UHF to 1e-8.  _Long: five SCFs.
TEST(GPW_Mn2Box, Γ_Becke_Pol_Smear_Saved_WidenedKeepsEachOrder_Long)   // ~3 min serial (five SCFs)
{
    const Material box=qchem::Materials::Get("Mn2_box7");
    const Lattice_3D lat=LatticeOf(box);
    auto basis=MakeBasisLowQ(*box.cell, BasisSetData::VALENCE_LOWQ_SR);
    auto options=[&](const std::string& label)
    {
        RunOptions o=OptionsFor(box, label);
        o.seed=qchem::ChargeDensity::SeedStrategy::SAD;
        o.ortho=qchem::CholeskyPivoted; o.orthoTol=1e-4;
        o.quadratureMesh=qcMesh::BeckeXCParams(20, -1.0, 11);
        SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
        SCFParams par=TightGates(100);
        par.SmearingkT=5e-3;
        par.StartingRelaxRo=0.45;
        // ONE stated recipe for every arm, cold and restored (D-space Pulay, no Fock accelerator): the Auto recipe differs between a cold
        // start (a Pulay pilot, then DIIS) and a restored stage (DIIS from the first step), and on this free dimer the restored DIIS hit
        // the cap (AFM) or settled 10 mHa off (FM) -- measured 2026-12-03.  The claim is the widening's, so the recipe is held fixed.
        par.Mixer=SCFParams::Mixing::Pulay; par.KerkerG0=0.0; par.PulayDepth=8; par.PulayStart=5;
        o.accelerator=qchem::SCFAccelerators::Type::Null;
        o.scf=par;
        return o;
    };
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("mn2_unpol.h5");
    {
        RunOptions o=options("Mn2 unpolarized, saved");
        o.spin=SpinGroup::UnPolarized; o.multiplicity=1;
        o.saveStateTo=path;
        auto c=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, basis, o)).TakeValue(); (void)c->Converge();
        auto r=c->Result(); ASSERT_TRUE(r) << Why(r);
    }
    auto polarized=[&](const std::string& label, std::vector<int> spins, int multiplicity)
    {
        RunOptions o=options(label);
        o.spin=SpinGroup::Polarized; o.multiplicity=multiplicity; o.spins=std::move(spins);
        return SolidSetup::Resolve(lat, basis, o);
    };
    {   // the seed unstated: refused, the key named
        auto c=qchem::SolidCalculation::Restart(path, polarized("Mn2 widen, no spins", {}, 1), TightGates(100));
        ASSERT_FALSE(c) << "an unpolarized state must not widen without a stated seed";
        EXPECT_NE(c.Error().details.find("please state `spins`"), std::string::npos) << c.Error().details;
    }
    struct Arm {double E; double m1, m2;};
    auto arm=[&](qchem::SolidCalculation& c)
    {
        auto r=c.Result(); EXPECT_TRUE(r) << Why(r);
        const rvec_t mu=c.LastIterateTerms().charge.siteMoments;
        EXPECT_EQ(mu.size(), 2u);
        return Arm{r ? r->Energy() : 0.0, mu.size()>1 ? mu[0] : 0.0, mu.size()>1 ? mu[1] : 0.0};
    };
    std::map<std::string, std::pair<Arm,Arm>> arms;   // arrangement -> (widened restore, cold seeded start)
    for (const auto& [name, spins, mult] : std::vector<std::tuple<std::string, std::vector<int>, int>>{{"AFM", {1,-1}, 1}, {"FM", {1,1}, 11}})
    {
        auto setup=polarized("Mn2 widened "+name, spins, mult);
        auto w=qchem::SolidCalculation::Restart(path, setup, setup->opts.scf);
        ASSERT_TRUE(w) << name << ": " << (w ? std::string() : w.Error().details);
        const Arm W=arm(**w);
        auto cold=qchem::SolidCalculation::Prepare(polarized("Mn2 cold "+name, spins, mult)).TakeValue(); (void)cold->Converge();
        const Arm C=arm(*cold);
        arms[name]={W, C};
        const std::streamsize prec=std::cout.precision(10);
        std::cout<<"[Mn2 widen] "<<name<<": widened E="<<W.E<<" m=("<<W.m1<<", "<<W.m2<<")  cold E="<<C.E<<" m=("<<C.m1<<", "<<C.m2<<")"<<std::endl;
        std::cout.precision(prec);
        EXPECT_GT(std::abs(W.m1), 2.0) << name << ": the seeded moment must survive the restore";
        EXPECT_EQ(W.m1*W.m2>0.0, spins[0]*spins[1]>0) << name << ": the widened run must keep its stated arrangement";
        EXPECT_NEAR(std::abs(W.m1), std::abs(C.m1), 0.05) << name << ": the widened restore must carry the cold start's moment";
    }
    EXPECT_EQ(arms.at("AFM").first.E<arms.at("FM").first.E, arms.at("AFM").second.E<arms.at("FM").second.E)
        << "the widened restores must rank as the cold starts do";
    std::filesystem::remove(path);
}

// THE SUPERCELL IDENTITY with d LMultiplets, two spin channels and k-phases (lane B, 2026-11-13; the instrument that cleared the NiO "k-step"
// suspicion -- OpenWork §3 NiO row): the primitive cell on a [2,1,1] k-mesh and its 2x1x1 supercell at Γ are the SAME infinite crystal
// sampled the same way, so the supercell's energy is exactly twice the primitive's -- at EVERY iterate, not just the fixed point: the
// supercell's seed is the primitive's replicated, its spectrum is the union of the primitive's k = 0 and k = 1/2 spectra (one μ over k
// either way, the smeared default), and its extra G-vectors carry no density.  So the gate is BOUNDED (3 iterations; the free AFM dimer
// does not converge on any recipe tried, measured: 150 iterations of Kerker+Pulay) and compares the last iterates.  Si's gates never put
// d LMultiplets or a polarized density through this identity.  EXACT by construction: FREE (no imposition, so no group-dependent mesh), the
// PLAIN Becke mesh (quadratureMeshSymmetric=false: the supercell's atom-centred mesh is the primitive's replicated,
// BeckeMesh.FreeSupercellMeshIsThePrimitiveMeshReplicated), the same stated recipe on both sides, and a CONVERGED density grid: the
// supercell's raster is not the primitive's replicated (an isotropic N from the longest edge), and at the auto 72 Ha the two cells'
// discretizations differ by 1.4 mHa -- which is all the 0.35 mHa NiO supercell gap of 2026-11-13 was.
TEST(GPW_Mn2Box, k211_Becke_Pol_Smear_SAD_EqualsItsSupercellAtGamma_Long)   // ~4.5 min serial, 2.8 GB (the 288 Ha rasters)
{
    const Material box=qchem::Materials::Get("Mn2_box7");     // Mn +m at 0, Mn -m at 1/2 (B2 AFM), a=7
    auto recipe=[&](const std::string& label, std::vector<int> spins, int nelec)
    {
        RunOptions o=OptionsFor(box, label);
        o.Nelec=nelec;
        o.multiplicity=1; o.spin=SpinGroup::Polarized;
        o.spins=std::move(spins);
        o.seed=qchem::ChargeDensity::SeedStrategy::SAD;
        o.imposeSymmetry=false;
        o.solid.quadratureMeshSymmetric=false;                              // the plain mesh: replicated exactly in the supercell
        o.ortho=qchem::CholeskyPivoted; o.orthoTol=1e-4;
        o.accelerator=qchem::SCFAccelerators::Type::Null;
        o.quadratureMesh=qcMesh::BeckeXCParams(20, -1.0, 11);
        SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
        o.solid.densityEcut=288.0;   // the two cells' rasters are NOT replicas (isotropic N from the longest edge: (27)^3 vs (54)^3), so the identity
                               // holds only as the density grid converges -- MEASURED at iteration 1: auto 72 Ha 1.4e-3, 144 Ha 5.8e-6, 288 Ha 7.7e-8
        return o;
    };
    SCFParams par=Gates(3, 1e-12, std::nullopt);
    par.Mixer=SCFParams::Mixing::Pulay; par.KerkerG0=1.0; par.PulayDepth=8; par.PulayStart=2;
    par.SmearingkT=5e-3; par.StartingRelaxRo=0.45; par.UseMOM=false;
    qchem::BoundedSCF bounded("the identity holds at every iterate; 3 suffice to carry the k = 1/2 block through Fock, fill and mix");

    RunOptions op=recipe("Mn2 B2 AFM primitive k211", {+1,-1}, box.Nelec());
    op.scf=par; auto prim=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(LatticeOf(box, ivec3_t(2,1,1)), MakeBasisLowQ(*box.cell, BasisSetData::VALENCE_LOWQ_SR), op)).TakeValue(); (void)prim->Converge();
    const UnitCell super=qchem::Supercell(*box.cell, ivec3_t(2,1,1));   // replica-major: Mn+ Mn- Mn+ Mn-
    RunOptions os=recipe("Mn2 B2 AFM 2x1x1 supercell Γ", {+1,-1,+1,-1}, 2*box.Nelec());
    os.scf=par; auto sup=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(Lattice_3D(super, ivec3_t(1,1,1)), MakeBasisLowQ(super, BasisSetData::VALENCE_LOWQ_SR), os)).TakeValue(); (void)sup->Converge();
    ASSERT_EQ(prim->IterationCount(), sup->IterationCount());
    const double Ep=prim->LastIterateTerms().GetTotalEnergy(), Es=sup->LastIterateTerms().GetTotalEnergy();
    {
        const std::streamsize prec=std::cout.precision(12);
        std::cout << "[Mn2 supercell identity] after " << prim->IterationCount() << " iterations: primitive k211 " << Ep
                  << "  supercell Γ / 2 " << Es/2 << "  diff " << Es/2-Ep << std::endl;
        std::cout.precision(prec);
    }
    EXPECT_NEAR(Es/2, Ep, 1e-6) << "the supercell is the same crystal: E(2x1x1, Γ) = 2 E(prim, k211), iterate by iterate";
    const rvec_t mp=prim->LastIterateTerms().charge.siteMoments, ms=sup->LastIterateTerms().charge.siteMoments;
    ASSERT_EQ(ms.size(), 2*mp.size());
    for (size_t i=0;i<mp.size();i++)
    {
        EXPECT_NEAR(ms[i],           mp[i], 1e-6) << "site " << i << ": the supercell's first replica carries the primitive's moment";
        EXPECT_NEAR(ms[i+mp.size()], mp[i], 1e-6) << "site " << i << ": and so does its second";
    }
    EXPECT_GT(std::abs(mp[0]), 2.0) << "the AFM order must be alive (else the identity is trivial)";
}


// ★ T2's POSITIVE PATH (doc/OpenWork.md N1/T2, built 2026-08-26).  The OrderLost postcondition shipped
// with only its negative side exercised: every order-losing run measured on 2026-08-25 ALSO ran out of
// iterations, so NotConverged tripped first and the branch that MINTS an OrderLost had never once run.
// An unexercised guard is a guess, so this is the case that fires it.
//
// THE FIXTURE, and why each ingredient is load-bearing:
//   - Na2 in a box at its bond length.  Two neutral Na, so the SAD seed plants the library's spin pair on
//     each site (+-1 e), while the GROUND STATE is the closed-shell sigma^2 singlet -- m=0 is the honest
//     answer here, which is exactly the contradiction T2 exists to catch when it is asked for beside an
//     imposition.  It is also the cheapest such cell: two valence electrons.
//   - AFM FLIP on the second atom -- without it the decoration is ferromagnetic and the seed carries no
//     STAGGERING for the imposed Shubnikov group to preserve.
//   - imposeSymmetry -- T2 is gated on it (a FREE run finding m=0 is physics and must never be touched).
//   - The XC mesh STATED, on BOTH routes.  The postcondition reads the INTEGRATED site moment: on a Becke mesh its site blocks, on the
//     uniform raster the structure's site partition read at the voxels (since 2026-11-28, controller ruling: before it the raster had
//     none, SiteMoments returned empty and the check silently skipped).  So the gate runs twice, one arm per route.
// The mirror-image gate is GPW_Mn2Box.Γ_Becke_Shub_Pol_Smear_SAD_KeepsOrder above: same shape, real magnet,
// order SURVIVES.  The two together say the detector discriminates rather than always firing.
namespace {
void Na2OrderLostGate(bool uniform)
{
    // THE MESH IS STATED PER ARM (the header above says why).  The Becke arm once skipped when the PROCESS policy vetoed Becke (QCHEM_BECKE_XC=0 /
    // CP2K_COMPAT=1); the run now states its own policy in \c o below (the default: Becke allowed), and there is no process policy to veto it.
    const Material box=qchem::Materials::Get("Na2_box16");   // Na2 at d=5.8 in the Si gate's 16-bohr box, +m/-m: the AFM flip the SAD seed plants
    const Lattice_3D lat=LatticeOf(box);

    SCFParams par;
    // THE RECIPE IS INSTRUMENTAL: this gate needs a run that CONVERGES -- one that hits the cap trips NotConverged first and
    // leaves the OrderLost postcondition unexercised.  The detector RULES are unit-tested on synthetic trajectories
    // (src/Calculation/tests/RunDiagnostics.C); what remains here is the WIRING.  Linear D-mixing at alpha 0.7, Null
    // accelerator, 400 iterations: the moment dies (~step 66) and the slow density tail converges at ~210.
    //
    // ⚠ HISTORY, because this was "a flaky test" for two months (2026-08-27 ... 2026-10-29) and the diagnosis was wrong.  It
    // swept alpha over {0.7, 0.8, 0.65, 0.5} as "a coin flip on the truncation" -- but the linear mixer adapts alpha from
    // [F,D], and the Null accelerator REPORTED 0: the first iteration's "improvement" (FDold 1e10 -> 0) grew alpha x1.5,
    // clamped, and it never moved again.  So the sweep ran undamped (1.0, 1.0, 0.975) or at 0.75, never what it named, and
    // whether a run escaped its symmetric 2-cycle hung on roundoff asymmetry.  The exact Shubnikov pair projection (3b2a163a)
    // removed that asymmetry: 400 + 400 + 400 + 145 iterations.  With the Null accelerator measuring [F,D] (OpenWork §3, the
    // [F,D] row) the mixer damps as designed: every alpha of the old sweep converges in 208-211 iterations.
    par.NMaxIter=400; par.MinΔρPerElectron=1e-6; par.MinΔE=std::nullopt;
    par.MinΔFD=std::nullopt; par.MinVirial=std::nullopt; par.MinFD=std::nullopt;
    par.MergeTol=1e-4;
    par.PulayDepth=0; par.PulayStart=5;
    par.KerkerG0=0.0;
    par.Mixer=SCFParams::Mixing::Linear;
    par.StartingRelaxRo=0.7;

    qchem::RunOptions o;
    o.label="Na2 AFM-seeded singlet";
    o.Nelec=2; o.multiplicity=1; o.spin=SpinGroup::Polarized;                              // the explicit two-channel singlet, nUp=nDn=1
    o.spins={+1,-1}; // stated (R2.5): the decoration the seed used to derive (the AFM +m/-m pair)
    o.species={{"Na",1}};
    o.seed=qchem::ChargeDensity::SeedStrategy::SAD;           // neutral Na: the library's 3s^1 spin pair
    o.imposeSymmetry=true;                                    // S3 resolves the SHUBNIKOV group from the flips
    if (uniform)
    {
        SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;   // the raster: its moments through the structure's site partition
        // ...and its grids STATED (no raster pilot), as the Becke arm states its mesh: a piloted run re-converges on each finer raster
        // FROM the carried density, so the diagnostics' seed would be the last stage's (the dead order, 1.4e-5 e, MEASURED 2026-11-28),
        // not the raw SAD seed's staggering (+-0.47 e on this raster, as on the Becke mesh) this gate asserts below.
        o.accuracy.eps=0.0;
        o.solid.cutoffFactor=2.0;   // the ball stated (policy DensityBall): the start it always ran on
    }
    else
    {
        o.quadratureMesh=qcMesh::BeckeXCParams(20, -1.0, 11);             // coarse: this gate tests the POSTCONDITION
        SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);            // PINNED -- see the header
    }

    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*box.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue(); (void)calc->Converge();
    auto r=calc->Result();
    std::cout << "[Na2 T2] converged="<<calc->DidConverge()<<" iters="<<calc->IterationCount()
              << " E(last iterate)="<<calc->LastIterateTerms().GetTotalEnergy()
              << "\n[Na2 T2] "<<calc->Diagnostics().Summary() << std::endl;

    // THE RUN MUST CONVERGE -- otherwise this gate silently stops testing what it is named for.
    ASSERT_TRUE(calc->DidConverge()) << "the run did not converge, so the postcondition below is "
                                       "unexercised again: " << calc->Diagnostics().Summary();
    ASSERT_FALSE(r) << "an imposed, magnetically-seeded run that relaxes to m=0 must NOT hand back an energy";
    EXPECT_EQ(r.Error().why, qchem::SCFFailure::Why::OrderLost)
        << "the failure must be the POSTCONDITION and nothing else: " << r.Error().details;

    // ...and the diagnostics must AGREE with the verdict, measured on the INTEGRATED site moment: the
    // seed carried real order (~0.47 e in the Becke basins), the answer carries none.
    const auto& diag=calc->Diagnostics();
    EXPECT_TRUE(diag.HasOrder())      << "the seed must be measurably magnetic, or the check has no teeth";
    EXPECT_GT(diag.OrderPeak(), 0.2)  << "the RAW seed's staggering, before Init's first fill eats it";
    EXPECT_TRUE(diag.OrderCollapsed());
    EXPECT_LT(diag.OrderFinal(), 0.01*diag.OrderPeak());
    // The charge channel must stay QUIET on a run that is merely non-magnetic -- the two detectors have
    // to discriminate, or the more specific one is worthless.
    EXPECT_FALSE(diag.ChargeSloshed()) << "a healthy converged run must not read as a charge runaway";
}
} // namespace
TEST(GPW_Na2Box, Γ_Becke_Shub_Pol_OrderLostThrows_Panel)   // PANEL case 9: a cheap witness of the linear step (G3)
{
    qchem::IterationBudget budget(290, "Na2 box Shubnikov order-lost (232 measured, 2026-10-29 panel baseline)");
    Na2OrderLostGate(false);
}
// The same postcondition on the UNIFORM route (controller ruling 2026-11-28, gate ii of the site-partition step): the collapse detector
// fires there too, on the integrated moment the raster now answers.
TEST(GPW_Na2Box, Γ_Uni_Shub_Pol_OrderLostThrows)
{
    Na2OrderLostGate(true);
}


// ============================ THE CONVERGENCE PANEL (doc/SCFRobustnessPlan.md §4): the box cases ============================

// PANEL case 15, RED (QCHEM_PANEL_RED; OpenWork §3 "GDM crawls at a near-degenerate frontier"): the Mn-O dimer at kT = 0,
// multiplicity 6, standalone GDM from the seed.  User: "GDM should only take 5-10 iterations to hit the noise floor"; the budget
// 15 is that TARGET, not a measurement.
// THE STATE (lane A, 2026-11-13, controller ruling: target = B).  Two states, told apart by the Becke Mn moment:
//   A  -30.342192, Mn +5.35 / O -0.35: NOT a minimum -- E falls through it, with no barrier, into
//   B  -30.34914696, Mn +4.948 / O +0.052: the minimum (Δρ 1.7e-6, [F,D] 2.5e-6 at iteration 150, E still moving ~1e-11 per step,
//      so the energy is good to ~1e-9 Ha; ~/Code/qchem6-runs/MnO_box16/laneA_crawl_ext_pc3.log, PCFloor 1e-3).
// INDEPENDENT ROUTE (doc/Pins.md pin 10): CP2K OT on the same deck at a MATCHED grid (CUTOFF 1152 Ry = our densityEcut 576 Ha)
// gives -30.348521, Hirshfeld Mn 4.966 / O +0.034 -- B's state; B - CP2K = -0.63 mHa, the banked one-Mn offset (-0.71 mHa).  CP2K's
// 144 Ry -30.34790 (the old provisional target) is GRID-LIMITED (doc/Records/CP2Kresults.md, Mn-O dimer box16, 2026-11-13).
// MEASURED with the parabolic line minimum (1c3ec5b81) at the default PCFloor 0.1: A at iteration 16, then a crawl that never
// leaves it in 60+; at PCFloor 1e-3, A at 16, out at ~60, B at ~100 (SCFRobustnessPlan B6(b) decides the floor on the whole panel).
// KNOWN RED (root CMakeLists QCHEM_KNOWNRED_SHORT: user rulings 2026-11-29 "Yes, specific asserts and move to nightly", 2026-12-03 "So I think they should move into the short tier"; ~31 s, renamed from _Panel_Long): the gate below is the
// claim as stated, never loosened, and this case asserts that it still FAILS AS KNOWN: GDM stops at its cap of 15 on state A (Mn 5.35),
// ~7 mHa above B, its density still moving.  Measured on main 662b1164 / 7cc66bd3 / 9acca3c3 (panel, 4 threads), identical in all three:
// drho/N 1.97e-3, [F,D] 3.44e-3, E -30.341605123, Mn 5.3473.  Re-judged 2026-12-03 (pin 10, lane B): the deck now STATES that measurement's
// Becke (40, 29) mesh; unstated, selector A ran it on the uniform route (-30.3422209, drho/N 4.46e-3) and the tie-stable pivot (23b57452f;
// the deck states CholeskyPivoted) then moved the crawl's cap state at roundoff (-30.34188101, 6.63e-4).  On the stated mesh: -30.3416041,
// Mn 5.347, drho/N 2.04e-3, [F,D] 3.15e-3.  Converged (fixed) or failing any other way (another state, another cap, a throw) is red.
TEST(GPW_MnOBox, Γ_M6_GDM_Converges_Panel)
{
    qchem::ExpectedCapHits red("OpenWork §3 \"GDM crawls at a near-degenerate frontier\": GDM stops at its cap on state A");
    const auto o=qchem::panel::Run(qchem::panel::LoadDeck("MnO_box16_GDM.json"), 15,
                                   "Mn-O dimer, kT 0, multiplicity 6, GDM (regime 2'; OpenWork §3 GDM crawls)");
    // The STATE first: a run that stops on A fails because it is in the wrong state, not merely because it is 7 mHa high.
    const auto& G=qchem::report::GlobalReport();
    const qchem::report::json* last=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind("MnO_box16",0)==0) last=&it.value();
    ASSERT_NE(last, nullptr) << "the deck files its run under its structure's stem";
    ASSERT_TRUE(last->contains("scf") && (*last)["scf"].contains("result") && (*last)["scf"]["result"].contains("siteMoments"))
        << "a Becke run reports its site moments (in its SCF's result, scf.result)";
    const auto& mu=(*last)["scf"]["result"]["siteMoments"]["mu"];   // the last iterate's (CleanCode D-EMITAT-LOOP; was scf.siteMoments)
    ASSERT_EQ(mu.size(), 2u) << "one Becke basin per site (Mn, O)";
    const double muMn=mu[0].get<double>();
    // THE GATE, as stated: state B's Mn moment (state A, the slope GDM crawls on, has 5.35), converged, at state B's energy (CP2K's
    // state; the independent route is in the comment above).
    const bool gate=std::fabs(muMn-4.948)<=0.05 && o.run.converged && o.run.energy && std::fabs(*o.run.energy-(-30.34914696))<=1e-4;
    EXPECT_FALSE(gate) << "FIXED: GDM reaches state B -- take this case off QCHEM_KNOWNRED_SHORT, restore the plain gate and close the row";
    // THE KNOWN FAILURE.
    ASSERT_EQ(red.Hits().size(), 1u) << "known: the ONE SCF ends at its cap (" << o.run.summary << ")";
    const qchem::SCFCapHit& h=red.Hits()[0];
    EXPECT_EQ(h.nMaxIter, 15u)                     << "known: the cap is the budget, 15";
    EXPECT_NEAR(muMn, 5.347, 0.03)                 << "known: stopped on state A (Mn 5.35), not B (4.948)";
    EXPECT_NEAR(h.energy, -30.341605, 5e-4)        << "known: state A's slope, ~7.5 mHa above B";
    // ONE-SIDED, NOT A BAND (controller 2026-12-03, a cross-CPU failure): the residual at the cap of a crawl is a TRAJECTORY reading, not a
    // property of the state -- drho/N 2.0e-3 / 2.4e-3 on janr2, 5.6e-3 on the cloud's AMD Genoa, with the cap, the Mn moment and the energy
    // inside their bands on both.  The claim is that the density is still MOVING, far above its gate, so the assert is a floor tied to the
    // gate (MinΔρPerElectron 1e-6 in the deck), never a band widened to cover both CPUs.  The Mn moment and the energy stay banded: they say
    // WHICH state the run stopped on (A vs B, 7.5 mHa and 0.4 e apart), a basin property.
    EXPECT_GT(h.dRhoPerElectron, 100*1e-6)          << "known: the density still moving, far above its gate 1e-6";
    std::cout << "[known red] GPW_MnOBox.Γ_M6_GDM_Converges_Panel: cap " << h.nMaxIter << ", Mn " << muMn << ", E "
              << std::setprecision(10) << h.energy << std::setprecision(3) << ", drho/N " << h.dRhoPerElectron << ", [F,D] " << h.fd.value() << std::endl;
}

// THE PILOT FILES ITS RE-CONVERGENCE UNDER ITSELF (D-REPORT-TREE-REVIEW A1, lane G's review, controller 2026-12-03): the unpolarized Na2 box on
// an UNSTATED grid converges, its raster pilot raises the XC raster and re-converges.  The report must keep the two SCFs apart: the run's own
// at the root, each re-convergence (with the basis, grids and Hamiltonian it rebuilt) under `rasterPilot.reconvergences[i]` -- one writer
// per key, the nesting the run sequence.  Before, the rebuild wrote at the root and the re-converged `result` overwrote the first.
TEST(GPW_Na2Box, Γ_Null_Linear_SAD_PilotNestsItsReconvergence)
{
    const Material box=qchem::Materials::Get("Na2_box16");
    const Lattice_3D lat=LatticeOf(box);
    SCFParams par;
    par.NMaxIter=100; par.MinΔρPerElectron=1e-6; par.MinΔE=std::nullopt;
    par.MinΔFD=std::nullopt; par.MinVirial=std::nullopt; par.MinFD=std::nullopt;
    par.MergeTol=1e-4;
    par.Mixer=SCFParams::Mixing::Linear; par.StartingRelaxRo=0.3;
    qchem::RunOptions o;
    o.label="Na2 pilot nests"; o.Nelec=2; o.multiplicity=0; o.spin=qchem::SpinGroup::UnPolarized;
    o.species={{"Na",1}};
    o.seed=qchem::ChargeDensity::SeedStrategy::SAD;
    o.accelerator=qchem::SCFAccelerators::Type::Null;
    o.scf=par;
    size_t pilotIters=0;
    {
        qchem::report::Run run("Na2 pilot nests");
        auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*box.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue();
        (void)calc->Converge();
        ASSERT_TRUE(calc->Result()) << "the twin converges";
        pilotIters=calc->PilotCost().reconvergeIterations;
    }
    ASSERT_GT(pilotIters, 0u) << "the case's premise: its pilot raises a raster and re-converges";
    const auto& G=qchem::report::GlobalReport();
    const qchem::report::json* run=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind("Na2 pilot nests",0)==0) run=&it.value();
    ASSERT_NE(run, nullptr);
    EXPECT_FALSE(run->contains("result")) << "no run-root result (user ruling 2026-12-03): every SCF files one level in";
    ASSERT_TRUE(run->contains("scf") && (*run)["scf"].contains("result")) << "the run's own SCF files scf.result";
    ASSERT_TRUE(run->contains("gridPilot")) << "the grid pilot, under its one name (B4)";
    const auto& pilot=(*run)["gridPilot"];
    EXPECT_EQ(pilot["sizes"], "rasters");
    ASSERT_TRUE(pilot.contains("reconvergences") && pilot["reconvergences"].is_array() && !pilot["reconvergences"].empty())
        << "each round's rebuild and re-convergence nest under the pilot: " << pilot.dump().substr(0,300);
    long nested=0;
    for (const auto& r : pilot["reconvergences"])
    {
        ASSERT_TRUE(r.contains("scf") && r["scf"].contains("result")) << "a re-convergence files its own result (its scf.result)";
        EXPECT_TRUE(r.contains("grids")) << "... and the grids it rebuilt on";
        // ... the grids it RAN (OpenWork §3G, lane B 2026-12-18): its ball is the one its own ladder decided (LadderDensityBall), not round 0's.
        if (r.contains("policy"))
            for (const auto& row : r["policy"])
                if (row["name"]=="LadderDensityBall")
                    EXPECT_EQ(r["grids"]["cutoffFactor"], row["detail"]["cutoffFactor"]) << "the round's grids record is the ladder it built";
        nested+=r["scf"]["result"]["iterations"].get<long>();
    }
    EXPECT_EQ(nested, (long)pilotIters) << "the nested results ARE the pilot's re-convergences";
    EXPECT_EQ(pilot["reconvergeIterations"].get<long>(), (long)pilotIters);
    const long first=(*run)["scf"]["result"]["iterations"].get<long>();
    EXPECT_NE(first, pilot["reconvergences"].back()["scf"]["result"]["iterations"].get<long>())
        << "the run's own scf.result is its own SCF, not the last re-convergence written over it";
    // D5 (lane G's review): the pilot is a SCOPE now, not a root-anchored EmitSection, so its timeline entry carries when it OPENED.
    bool stamped=false;
    for (const auto& e : (*run)["timeline"])
        if (e["item"]=="gridPilot") { stamped=true; EXPECT_TRUE(e.contains("t0")) << "the pilot's timeline entry has its t0: " << e.dump(); }
    EXPECT_TRUE(stamped) << "the pilot is on the run's timeline";
}

// PANEL case 8, RED (OpenWork §3 "Na₂ polarized singlet won't converge from AFM seed at α=0.3"): the two-channel singlet of a
// zeta = 0 system, seeded +m/-m, FREE, linear D-mixing at alpha 0.3 on the Null accelerator.  Measured 2026-08 (History4 "TWO
// SMALLER LOOSE ENDS"): drho parks at ~1e-2 and oscillates while E is flat to 1e-9, on every accelerator; alpha 0.5 converges
// in 66; the UNPOLARIZED twin converges in 30 at alpha 0.3.  Target: within 1.25x the unpolarized twin, at its energy.
TEST(GPW_Na2Box, Γ_Pol_Null_Linear_SpinSeed_Converges_Panel)
{
    const Material box=qchem::Materials::Get("Na2_box16");
    const Lattice_3D lat=LatticeOf(box);
    SCFParams par;
    par.NMaxIter=38; par.MinΔρPerElectron=1e-6; par.MinΔE=std::nullopt;
    par.MinΔFD=std::nullopt; par.MinVirial=std::nullopt; par.MinFD=std::nullopt;
    par.MergeTol=1e-4;
    par.Mixer=SCFParams::Mixing::Linear; par.StartingRelaxRo=0.3;
    auto options=[](int mult, const char* label)
    {
        qchem::RunOptions o;
        o.label=label;
        o.Nelec=2; o.multiplicity=mult; o.spin=mult>=1 ? qchem::SpinGroup::Polarized : qchem::SpinGroup::UnPolarized;   // 1 = the explicit two-channel singlet (R6)
        o.species={{"Na",1}};
        o.seed=qchem::ChargeDensity::SeedStrategy::SAD;      // neutral Na: the library's 3s^1 spin pair, the +m/-m seed
        o.accelerator=qchem::SCFAccelerators::Type::Null;
        // THE GRID IS STATED (lane B, 2026-12-03): the band compares the CAPPED polarized run with the converged twin, so both must sit on ONE
        // XC mesh.  Unstated, selector A (b32d69eac, merged 0a12c03df) runs the uniform route first and the raster pilot raises the TWIN's XC
        // raster (3375 -> 13824 points), while the capped run SKIPS its pilot: E - E_twin read 1.47e-4, a cross-grid difference.  On one grid it
        // is 3.03e-6, the measured failure.  The mesh is the calibrated Becke (40, 2.0, 29) the band was measured on (Auto picked it then).
        o.quadratureMesh=qcMesh::BeckeXCParams();
        return o;
    };
    double Eunpol=0.0;
    {
        qchem::RunOptions o=options(0, "Na2 UNPOLARIZED twin");   // multiplicity 0 = the zeta = 0 collapse
        SCFParams p=par; p.NMaxIter=100;
        o.scf=p; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*box.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue(); (void)calc->Converge();
        auto r=calc->Result();
        ASSERT_TRUE(r) << "the unpolarized twin must converge: " << Why(r);
        Eunpol=r->Energy();
    }
    qchem::IterationBudget budget(38, "Na2 box, polarized singlet from the AFM seed, linear 0.3 (OpenWork §3 Na2 row)");
    qchem::RunOptions o=options(1, "Na2 AFM-seeded singlet, free");   // 1 = the EXPLICIT two-channel singlet
    o.spins={1,-1};                                                       // the +m/-m seed, stated
    o.scf=par;
    qchem::ExpectedCapHits red("OpenWork §3 \"Na₂ polarized singlet won't converge from AFM seed\": the staggered moment flips sign every iteration");
    auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*box.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue(); (void)calc->Converge();
    auto r=calc->Result();
    // THE GATE, as stated: the polarized run converges, and a zeta = 0 singlet's polarized fixed point is its unpolarized one.
    const bool gate=bool(r) && std::fabs(r->Energy()-Eunpol)<=1e-6;
    // KNOWN RED (root CMakeLists QCHEM_KNOWNRED_SHORT: user rulings 2026-11-29 "Yes, specific asserts and move to nightly", 2026-12-03 "So I think they should move into the short tier"): the polarized run
    // ends at its cap of 38 in a period-2 cycle -- the staggered moment flips sign every iteration (+-0.035) -- with drho/N parked at
    // ~2.4e-3 and the energy 3 uHa above the unpolarized twin's.  Measured on main 662b1164 / 7cc66bd3 / 9acca3c3 (panel, 4 threads),
    // identical: drho/N 2.44e-3, E -0.3299810832 vs the twin's -0.3299841177.  Re-judged 2026-12-03 (pin 10, lane B): unchanged
    // on its stated mesh (3.03453e-6, drho/N 2.44e-3, bit-identical to 3930cbcad); the 1.47e-4 the nightly saw was the cross-grid read above.
    // Converged, or failing any other way, is red.
    EXPECT_FALSE(gate) << "FIXED: the AFM-seeded singlet converges to the twin -- take this case off QCHEM_KNOWNRED_SHORT, restore the plain gate and close the row";
    ASSERT_EQ(red.Hits().size(), 1u) << "known: the polarized SCF ends at its cap (" << Why(r) << ")";
    const qchem::SCFCapHit& h=red.Hits()[0];
    EXPECT_EQ(h.nMaxIter, 38u)                     << "known: the cap, 38 (1.25x the twin's 30)";
    // FLOORS, NOT BANDS (controller 2026-12-03, after the MnOBox cross-CPU failure): both are read at the cap of a period-2 cycle, so both
    // are TRAJECTORY readings (where in the cycle the cap lands), not properties of a state -- janr2 reads drho/N 2.44e-3 and E - E_twin
    // 3.03e-6 at 1 and 4 threads alike, but another CPU may stop elsewhere in the cycle.  The claims: the density is still moving, far above
    // its gate 1e-6; and the run did NOT reach the twin's energy.  The energy floor is on |E - E_twin|, not on its SIGN: the cap records
    // E_KS[D_out] (the Fock eigenvectors' density), but the polarized run minimizes over a LARGER space than the restricted twin (it may
    // break the spin symmetry and go below it), so "above the twin" is not a theorem here.  The floor 1e-8 Ha is far above the twin's own
    // convergence error (drho/N 1e-6 -> ~1e-12 Ha, second order) and roundoff, and far below the measured 3e-6.  Never a band widened to
    // cover CPUs.
    EXPECT_GT(h.dRhoPerElectron, 100*1e-6)          << "known: drho/N parked far above its gate 1e-6 (the staggered moment flips)";
    EXPECT_GT(std::fabs(h.energy-Eunpol), 1e-8)     << "known: the cycling run never reaches the twin's energy";
    std::cout << "[known red] GPW_Na2Box.Γ_Pol_Null_Linear_SpinSeed_Converges_Panel: cap " << h.nMaxIter << ", drho/N " << h.dRhoPerElectron
              << ", E - E_twin " << h.energy-Eunpol << std::endl;
}
