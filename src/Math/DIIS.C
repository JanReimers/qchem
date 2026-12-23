// File: DIIS.C  Pulay's DIIS bordered-system solve — the shared extrapolator engine.
//! \file Math/DIIS.C
//! \brief Pulay's DIIS bordered-system solve — the shared extrapolator engine.
//! \ingroup qcMath
//
// DIIS (Direct Inversion of the Iterative Subspace): P. Pulay, Chem. Phys. Lett. 73, 393 (1980);
// P. Pulay, J. Comput. Chem. 3, 556 (1982).  This is the ONE paper-faithful engine that serves BOTH
// Fock-space DIIS (extrapolate F from a history of [F,D] errors) and density-space Pulay/Broyden mixing
// (extrapolate ρ̃ from a history of ρ_out−ρ_in residuals).  Only the *residual stream* differs (its vectors
// and inner product); the linear algebra here is identical — see doc/SCFStrategyPlan.md §4.
//
// Given the error-overlap matrix B (Bᵢⱼ = ⟨eᵢ,eⱼ⟩, symmetric, n×n) of a history of n residual vectors,
// find the coefficients c (Σ cᵢ = 1) that minimise ‖Σ cᵢ eᵢ‖².  The Lagrange condition is the BORDERED
// system (Pulay 1980, Eq (6)):
//     ⎡ B   1 ⎤ ⎡ c ⎤   ⎡ 0 ⎤
//     ⎣ 1ᵀ  0 ⎦ ⎣ λ ⎦ = ⎣ 1 ⎦      (B_bordered is (n+1)×(n+1): B top-left, a border of 1, a 0 corner)
// Solve, then drop λ.  The caller owns the history + builds B with ITS OWN inner product.
module;
export module qchem.Math.DIIS;
import qchem.Blaze;   // rsmat_t / rmat_t / rvec_t + blazem::{zero,svd,solve,subvector}

export namespace qchem::Math::DIIS
{

//! Build the (n+1) BORDERED matrix from the raw n×n error-overlap B (Pulay 1980, Eq (6)).
rsmat_t Bordered(const rsmat_t& B);
//! Smallest singular value of the bordered system — the DIIS conditioning gauge (prune history when it drops).
double MinSV(const rsmat_t& Bb);
//! Solve the bordered system for the coefficients c (Pulay 1980, Eq (6)).  RHS = e_last (the Σcᵢ=1 row).
rvec_t Coefficients(const rsmat_t& Bb);

} //namespace
