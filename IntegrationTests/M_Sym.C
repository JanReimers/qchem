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
// equal the un-adapted spherical run.  This drives ExtractAoLMultiplets(SphData) + SphericalLMultipletRep through the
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
