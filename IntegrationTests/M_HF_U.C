// File: UnitTests/M_HF_U.C  Molecular un-polarized Hartree-Fock total-energy tests (facade-driven).
//
// Production path: qchem::MoleculeCalculation builds the BasisSet::Gaussian::Factory PolarizedGaussian (M&D)
// basis and runs the canonical SCF.  Here we drive a full SCF for N2 and water through the facade and
// check the converged total energy against a reference -- the same total-energy check used for the atom
// A_HF tests.  (Integral correctness to machine precision is covered separately by M_PG_Oracle.)
//
// Migrated off the QchemTester/TestMolecule scaffold (OpenWork D): the facade IS the production recipe,
// so the tests now read like end-user code.  Anchors are byte-for-byte the scaffold values -- the
// facade's default SCFParams are identical to the old `scf` literal, so convergence is unchanged.
#include "gtest/gtest.h"
#include <cmath>

import qchem.MoleculeCalculation;            // MoleculeCalculation, RunOptions (+ Model/Pol/Engine/Angular)
import qchem.StructureData;        // GetMolecule("H2O") -- the shared water geometry (D-MAKEWATER)
import qchem.Structure;              // Molecule, Atom
import qchem.Types;                  // Vector3D
import qchem.ChargeDensity.Seed;     // SeedStrategy
import qchem.Oracle;                 // RelativeError
import qchem.Tests.MoleculeHarness;  // MakeN2
using namespace qchem;
using namespace qchem::tests;

#ifndef DEBUG
// Anchors are the converged HF/DZVP total energies (pinned to catch movement -- "did E move",
// not a physical-accuracy claim).
TEST(DZVP_N2, HF_Anchor)            // slow in Debug (~80s); Release-only
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeN2(), {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    EXPECT_LT(fabs(RelativeError(calc->Energy(), -108.94524)), 1e-4);
}
#endif


// --- HF from a SAD seed: the matrix-free-seed bootstrap --------------------------------------------
// HF's exact-exchange K needs the density MATRIX, so a matrix-free SAD (superposition-of-atomic-densities)
// seed can't build the iteration-0 Fock directly.  The SCFIterator bootstraps it: runs the SAD rho through
// a default LDA DFT sibling for one step to manufacture a real D0, then seeds HF with D0.  The converged
// energy is seed-independent, so it must land on the SAME CoreGuess anchor -- that equality is the proof
// the bootstrap produced a valid density.  See project_numericcd_refactor.
TEST(DZVP_H2O, HF_SAD_eqCoreGuess)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .seed=ChargeDensity::SeedStrategy::SAD, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
    EXPECT_LT(fabs(RelativeError(calc->Energy(), -76.022903)), 1e-5);  // identical converged E to CoreGuess
}

// --- The Cartesian basis integrated by libcint through the same SCF --------------------------------
// engine=LibCint selects the PG_LibCint matrix-delivery evaluator (same dzvp data, same Cartesian
// component set as the M&D path).  Since libcint's integrals match M&D to <1e-10 element-wise (M_LibCint
// guard), the converged HF energy must equal the Cartesian anchor -- the end-to-end cross-check of the
// external engine through a real SCF.
TEST(DZVP_H2O, LibCint_HF_eqMnD)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp", .engine=Engine::LibCint}})).TakeValue(); (void)calc->Converge();
    EXPECT_LT(fabs(RelativeError(calc->Energy(), -76.022903)), 1e-5);  // same converged E as the M&D path
}

// libcint with native real-spherical functions (engine=libcint + spherical) -- the INDEPENDENT spherical
// oracle PG_Spherical lacked.  The HF energy is basis-ordering invariant, so even though libcint's harmonic
// order/convention differs from PG_Spherical's it must converge to the same -76.020277 (the M&D spherical
// value), validating the spherical basis end-to-end against a second engine.
TEST(DZVP_H2O, LibCint_Sph_HF_eqMnD)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp", .engine=Engine::LibCint, .angular=Angular::Spherical}})).TakeValue(); (void)calc->Converge();
    EXPECT_LT(fabs(RelativeError(calc->Energy(), -76.020277)), 1e-5);  // == PG_Spherical (M&D) spherical HF
}

// --- The spherical-Gaussian (PG_Spherical) basis through the same SCF ------------------------------
// angular=Spherical selects the real-solid-harmonic basis.  The 5 spherical d's are a strict subset of
// the 6 Cartesian d's (the missing 6th, xx+yy+zz, is an l=0 contaminant), so the spherical basis is
// variationally a SUBSET: E_sph >= E_cart, by only the small contaminant gap.  That inequality
// (oracle-free) validates the new basis end-to-end through the production SCF; the pinned value is the
// usual "did E move" regression anchor.
TEST(DZVP_H2O, Sph_HF_Anchor)
{
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp", .angular=Angular::Spherical}})).TakeValue(); (void)calc->Converge();
    const double E_cart = -76.022903;          // the Cartesian-DZVP anchor (water has one O d LMultiplet)
    const double E_sph  = calc->Energy();
    EXPECT_GT(E_sph, E_cart);                  // variational subset: dropping the d contaminant raises E
    EXPECT_LT(E_sph - E_cart, 0.05);           // ... but only slightly (the contaminant is a minor fn)
    EXPECT_LT(fabs(RelativeError(E_sph, -76.020277)), 1e-5);  // regression anchor (just above E_cart)
}

// RI-J HF (V-HAM-COMPOSE step 2; controller ruling 2026-11-25: gated against Ham_HF at fixed D): a stated Gaussian fit makes HF's J a fitted
// one while the exchange stays exact.  At the exact-J run's converged D, the audit rebuilds the Hamiltonian on the RI-J route and THROWS if any
// term but the Hartree moves (so K is identical), and the Hartree moves by the Dunlap fit's error: second order and one-signed, J_fit <= J.
// Then the RI-J run converges on its own, and lands within the fit's error of the exact one.
TEST(DZVP_H2O, RIJ_HF_eqExactJAtFixedD)
{
    using CF=Hamiltonian::CoulombFit;
    auto exact=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}})).TakeValue();
    (void)exact->Converge();
    ASSERT_TRUE(exact->Result());
    const auto self=exact->CoulombAudit({.route=Hamiltonian::HartreeRoute::Exact});
    EXPECT_EQ(self.ΔE_H, 0.0) << "the exact-J run against its own route";
    EXPECT_EQ(self.maxAbsΔJ, 0.0);
    const auto rij=exact->CoulombAudit({.fit=CF::Auxiliary, .auxBasis="A2_coul"});   // throws if K (or any other term) moved
    EXPECT_GT(rij.ΔE_H, 0.0) << "Dunlap: the fitted J is below the exact one at the same D";
    EXPECT_LT(rij.ΔE_H, 5e-3);
    EXPECT_LT(rij.maxAbsΔJ, 1e-2);
    EXPECT_THROW(exact->CoulombAudit({.fit=CF::Delta}), std::invalid_argument) << "an HF run sizes no mesh for a δ reference";

    auto fitted=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(qchem::StructureData::GetMolecule("H2O"),
                                                                    {.model=Model::HF, .coulomb={.fit=CF::Auxiliary}, .molecule={.basis="dzvp"}})).TakeValue();
    (void)fitted->Converge();
    ASSERT_TRUE(fitted->Result());
    EXPECT_LT(fitted->Energy(), exact->Energy()) << "the fitted J is variationally low";
    EXPECT_LT(exact->Energy()-fitted->Energy(), 5e-3) << "within the fit's own error";
}

// RI-J HF on the fit set made from the orbital basis: within the run's energy target of the exact J.
TEST(DZVP_H2O, GeneratedRIJ_HF_eqExactJ)
{
    const auto water=qchem::StructureData::GetMolecule("H2O");
    RunOptions o{.model=Model::HF, .molecule={.basis="dzvp"}};
    auto exact=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, o)).TakeValue(); (void)exact->Converge();
    o.coulomb.auxBasis=kGeneratedCoulombFit;
    auto fitted=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(water, o)).TakeValue(); (void)fitted->Converge();
    ASSERT_TRUE(exact->Result() && fitted->Result());
    EXPECT_LT(fitted->Energy(), exact->Energy()+1e-8) << "a fitted J lowers the energy";
    EXPECT_NEAR(fitted->Energy(), exact->Energy(), o.accuracy.eps*water.GetNumAtoms());
}
