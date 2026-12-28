# Forces, stress and response with one-step-old orbital energies: what it costs, and the smallest change

Lane A, 2026-12-27.  MEASUREMENT AND DESIGN, nothing is built.  Recommendation: leave it a row in `doc/OpenWork.md`.
Data and scripts: `~/Code/qchem6-runs/MinimumCheck/lane-a-ownw` (`w.py`, `w2.py` PySCF; `st.py`, `fstat.py`; `instrument.patch`) and `lane-a-stopfd` (forces).

After the last SCF step the wave function's orbital energies belong to the density the step started from.  The Pulay term's W = Σ f ε c c† and the response's
gaps read them.  "Own" below means taken from the Fock matrix of the returned state's own density.

## 1. Error at the default gate (2e-6), against the same run at a tight gate

| | runs | stored: median, worst | own: median, worst | own closer |
|---|---|---|---|---|
| force, Ha/bohr: H2O N2 O2 CH4 LiF, HF and PBE0 | 30 | 7e-8, 7.9e-7 | 3e-8, 4.7e-7 | 23 |
| force, Ha/bohr: displaced Si, Gamma and k211 | 8 | 2e-8, 5.2e-8 | 2e-9, 1.9e-8 | 7 |
| stress, Ha/bohr^3: Si Gamma, Si k211, Al k222 kT 0.01, NaF | 14 | worst 8.6e-10 | worst 6.3e-10 | -- |
| polarizability, RELATIVE: H2O N2 CH4 LiF, HF and PBE | 24 | 4.3e-7, 2.3e-6 | 5.7e-8, 1.6e-6 | 21 |

- Force and stress are below 1e-6 everywhere (the stresses themselves are 3e-4 to 2e-3).
- The polarizability is not: 7 of 24 runs exceed 1e-6 relative with stored energies, 2 with own.
- Tight gate: 1e-7 for the molecules' and Si's forces, 1e-8 for the rest.  NaF: GDM and Null only.  The stress reference is our own code, not a finite difference in the cell.
- The solid's response (χ, U, J) was not measured.

Own energies do not remove the error.  What is left is the density's own first-order error, which only a tighter gate removes: at a gate of 1e-3 both forms are off by up to 1e-3
or more in the polarizability.

## 2. The right W, checked by finite differences

Carry an UNCONVERGED state to moved atoms, orbitals kept orthonormal and occupations fixed.  Then dE/dR = dE/dR at fixed D - Tr(S' W) holds exactly for one W.  PySCF,
independent of our code; H2O and triplet O2 with HF, O2 with HF at kT 0.05, H2O with PBE at kT 0.1; largest [F,D] element 5e-3 to 0.3.  Error of each W, Ha/bohr:

| W | integer fills | smeared |
|---|---|---|
| pairs: Σ_ij (f_i+f_j)/2 F_ij c_i c_j† over the orbitals that hold electrons | 1e-10 | 2e-10 |
| D F D | 1e-10 | **8e-3 to 0.19: wrong** |
| (S^-1 F D + D F S^-1)/2, for orbitals carried in the whole space | 6e-10 | 6e-10 |
| stored energies | 2e-4 to 5e-3 | 8e-3 to 0.22 |

D F D weighs a pair by f_i f_j, right only when f is 0 or 1.  The S^-1 form needs an inverse that a near-dependent or trimmed basis makes unsafe.  So: the pair form.
It needs no eigenvalues, but it does need the orbitals, not only F and D.

Exact for the unconverged state does NOT mean closest to the converged force: in PySCF, against finite differences of the CONVERGED energy, the pair form was closer than the
stored energies in 5 of 11 states.

## 3. The smallest change, if it is wanted

- `tCalculation::MakeForces`, `SolidCalculation::MakeStress` and `ForceVirial`: refresh first (they do it anyway), then build W by the pair form from the refreshed Hamiltonian's blocks and
  `OrbitalBlocks()`.  About 30 lines in the facade; the solid keeps its spin-pair projection and the k weights.
- NO extra Fock build, with or without option (b) of `ReturnedStateGate.md`: `RefreshFor(basis, D)` already builds every block at the returned density.  The two topics do not
  need each other, and nothing has to be handed from the iterator to the facade.
- No hub change that way.  The hub's `MakeEnergyWeightedDensity()` would lose its last production caller; giving it the Hamiltonian as an argument instead is cleaner and
  needs the user's word.
- Polarizability: `MakeReference` and `MakeOrbitalFrame` already take `CanonicalOrbitals`: three lines, one Fock build.

## 4. Recommendation

Leave it a row.  Force and stress are below 1e-6; for the polarizability the change takes the worst case from 2.3e-6 to 1.6e-6 only, and a tighter gate does more.  Worth
building when forces or stress are used from loosely converged states.
