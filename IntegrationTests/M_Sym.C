// File: UnitTests/M_Sym.C  Molecular symmetry-adapted SCF integration tests (SALC end-to-end, facade-driven).
//
// Drives an SCF for water two ways through qchem::MoleculeCalculation -- {.imposeSymmetry=false} (a plain single-IBS
// basis) and {.imposeSymmetry=true} (a SymmetryAdaptedBasisSet: one IBS per C2v irrep, global aufbau) -- and
// checks the total energies agree.  {.imposeSymmetry=true} runs exactly the production SALC path the scaffold
// used to wire by hand (PG::SymmetryAdapt over the raw PolarizedGaussian basis, Omega_ab shared across
// irreps via the global Cache2).  Covers HF and Xalpha-DFT (un/polarized) plus rigid rotation/translation
// invariance -- the "water-moved" cases that proved important for catching geometry-key / cache bugs.
//
// Migrated off the direct-SCFIterator scaffold (OpenWork D): the facade IS the SALC recipe now.  The
// invariance tolerances need a tightly converged SCF, so each setup states the tight params the scaffold used.
#include "gtest/gtest.h"
#include <cmath>

import qchem.MoleculeCalculation;            // MoleculeCalculation, RunOptions, Model, SpinGroup
import qchem.StructureData;        // GetMolecule("H2O") -- the shared water geometry (D-MAKEWATER)
import qchem.Structure;              // Molecule, Atom
import qchem.SCFIterator;            // SCFParams, EnergyBreakdown
import qchem.Types;                  // Vector3D
import qchem.Tests.MoleculeHarness;  // kSymTight, RunSymCase, CheckWater*, MakeWaterMoved
using namespace qchem;
using namespace qchem::tests;

// Symmetry-adapted Xalpha-DFT water (fitted Coulomb + fitted Vxc) must equal the non-symmetric DFT run:
// the decorator transforms the 3-centre integrals by O, like J/K, building each from the raw basis's
// *cached* 3C (re-entrant integral cache) -- so the raw 3C is shared across irreps.  (xalpha defaults to
// 0.7, == the scaffold's RunDFT alpha; the facade auto-runs DFT with DIIS-from-start.)
TEST(DZVP_H2O, RIJ_Xalpha_Imp_eqFree) { CheckWaterDFT(SpinGroup::UnPolarized, 1e-5); }
// Polarized (unrestricted) Xalpha: with DIIS driving from the start the non-symmetric and SALC runs
// converge to the SAME stationary point to ~12 digits -- the SALC transform is exact.  (See
// memory project_msym_layout_ub: the old loose 1e-3 was masking a non-convergent run.)
TEST(DZVP_H2O, RIJ_Xalpha_Imp_Pol_eqFree)   { CheckWaterDFT(SpinGroup::Polarized, 1e-6); }

// Symmetry-adapted water HF (real DZVP basis) must equal the non-symmetric run, both for the closed-shell
// unpolarized and (since water is closed shell) the polarized Hamiltonian -- and the absolute energy /
// virial must be physical.
TEST(DZVP_H2O, HF_Imp_eqFree) { CheckWaterHF(SpinGroup::UnPolarized); }
TEST(DZVP_H2O, HF_Imp_Pol_eqFree)   { CheckWaterHF(SpinGroup::Polarized); }

// SPHERICAL SALC end-to-end (OpenWork A, S3a-S5): the in-house MnD-spherical basis (real solid harmonics;
// water/dzvp carries the O d LMultiplet, so the harmonic path is genuinely exercised) symmetry-adapted must
// equal the un-adapted spherical run.  This drives ExtractAoLMultiplets(SphData) and its SphericalRepFactory through the
// SALC pipeline and the SymmetryAdapt SphData dispatch.  We assert only adapted == un-adapted (the SALC
// invariant); the spherical absolute energy differs from Cartesian by the dropped d s-contaminant (see
// DZVP_H2O.Sph_Xalpha_MatchesPySCF), so we bound it loosely for physical sanity.
TEST(DZVP_H2O, Sph_HF_Imp_eqFree) { CheckWaterHFSpherical(SpinGroup::UnPolarized); }
TEST(DZVP_H2O, Sph_HF_Imp_Pol_eqFree)   { CheckWaterHFSpherical(SpinGroup::Polarized); }

// Symmetric == non-symmetric HF for a water displaced off the canonical frame, AND equal to the canonical
// -76.0229 (HF is invariant under rigid rotation/translation).  Exercises the whole pipeline -- detection,
// SALCs and the 2-e decorator -- in a generic orientation.  (Relies on the 2-electron integral cache being
// geometry-aware; the canonical run is in the same process.)
TEST(DZVP_H2O, HF_Imp_eqTranslated)         { CheckMovedWaterHF(MakeWaterMoved(0,0,0,      Vector3D<double>(2.0,-3.0,1.5))); }
TEST(DZVP_H2O, HF_Imp_eqRotated)            { CheckMovedWaterHF(MakeWaterMoved(0.7,1.1,0.3, Vector3D<double>(0,0,0)));       }
TEST(DZVP_H2O, HF_Imp_eqRotatedTranslated) { CheckMovedWaterHF(MakeWaterMoved(0.7,1.1,0.3, Vector3D<double>(2.0,-3.0,1.5)));}

// THE STATED SUBGROUP AND THE STATED PER-IRREP FILL on a molecule (user ruling 2026-12-17, "(A) build both keys, for all kinds"; lane S).
// O2 (D-inf-h, blocked in D2h; all-electron LDA, dzvp).  Its pi* pair is B2g + B3g.  Measured serial 2026-12-17:
//   triplet, aufbau and the same fill STATED: -149.299183055 (6 iterations each); the stated C2v subgroup: the same;
//   singlet, aufbau (the Shared default puts 1/2 in each pi*):                -149.261631650;
//   singlet with the closed-shell pi*^2 STATED in B2g (B3g empty):            -149.239549564 -- 22 mHa above, and HELD although the empty
//   B3g lies 44 mHa BELOW the occupied B2g: a fill aufbau would never choose (it would move the pair down into B3g, or share it).
namespace
{
std::shared_ptr<const MoleculeSetup> O2Setup(int multiplicity, const std::vector<RunOptions::IrrepOccupation>& fill,
                                             std::optional<RunOptions::StatedSubgroup> subgroup={})
{
    RunOptions o{.multiplicity=multiplicity, .spin=SpinGroup::Polarized, .model=Model::LDA, .imposeSymmetry=true, .molecule={.basis="dzvp"}};
    o.occupations=fill;
    o.subgroup=subgroup;
    return MoleculeSetup::Resolve(StructureData::GetMolecule("O2"), o);
}
double ConvergedEnergy(std::shared_ptr<const MoleculeSetup> s)
{
    auto c=MoleculeCalculation::Prepare(s).TakeValue();
    (void)c->Converge();
    EXPECT_TRUE(c->Result()) << "the SCF converges";
    return c->Energy();
}
using Occ=RunOptions::IrrepOccupation;
const std::vector<Occ> kO2Core={{"Ag",3,3},{"B1u",2,2},{"B2u",1,1},{"B3u",1,1}};
std::vector<Occ> With(std::vector<Occ> base, const std::vector<Occ>& more) {base.insert(base.end(), more.begin(), more.end()); return base;}
}

TEST(DZVP_O2, LDA_Imp_M3_Stated_eqAufbau)
{
    const double aufbau=ConvergedEnergy(O2Setup(3, {}));
    const double stated=ConvergedEnergy(O2Setup(3, With(kO2Core, {{"B2g",1,0},{"B3g",1,0}})));
    EXPECT_NEAR(stated, aufbau, 1e-9) << "stating the ground state's own fill changes nothing";
    EXPECT_NEAR(aufbau, -149.299183055, 1e-6) << "did-E-move anchor";
}

TEST(DZVP_O2, LDA_Sub_M3_eqImp)
{
    const double d2h=ConvergedEnergy(O2Setup(3, {}));
    const double c2v=ConvergedEnergy(O2Setup(3, {}, RunOptions::StatedSubgroup{"C2v"}));
    EXPECT_NEAR(c2v, d2h, 1e-8) << "a stated subgroup of the ground state's symmetry finds the same triplet";
}

TEST(DZVP_O2, LDA_Imp_Pol_Stated_HoldsAFillAufbauWouldNotChoose)
{
    const double aufbau=ConvergedEnergy(O2Setup(1, {}));
    const double delta =ConvergedEnergy(O2Setup(1, With(kO2Core, {{"B2g",1,1}})));
    EXPECT_GT(delta-aufbau, 0.01) << "the closed-shell pi*^2 lies above the aufbau singlet (measured 22 mHa)";
    EXPECT_NEAR(delta, -149.239549564, 1e-6) << "did-E-move anchor: the HELD fill (B3g empty, 44 mHa below B2g)";
}
