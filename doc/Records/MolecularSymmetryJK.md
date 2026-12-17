# Molecular HF J/K and the point group: what the code does, why, and the levers left (lane H 2026-12-17)

RECORD for the OpenWork §4 row "Molecular HF J/K does not use the point group" (logged, not scheduled: user 2026-12-17, *"I agree, leave
as a logged row.  Please capture some of the background you dug up in that row."*).  Holds no open work; the row does.

## 1. What the code does (checked 2026-12-17)

An imposed molecule's SALC blocks (`SymmetryAdapted_IBS`) have **no per-irrep ERI4**.  Each SCF iteration:

1. every irrep's density is folded up to AO, D_AO = Σ_Γ O_Γ D_Γ O_Γᵀ (`src/BasisSet/Internal/Imp/SymmetryAdapted_IBS.C:32-53`, `AddAODensity`);
2. ONE whole-AO J and K are built from the raw basis's cached full AO ERI4, contracted over every AO quartet (`MakeAOFock` →
   `src/BasisSet/Internal/Imp/Orbital_ERI4_IBS.C`, `AccumulateDirect` / `AccumulateExchange`, `MatMul`);
3. each irrep's block is sliced out, F_Γ = O_Γᵀ F_AO O_Γ (`SliceAOFock`).

The composite density takes that route instead of the irrep-pair loop (`src/ChargeDensity/Imp/Blocked_CD.C:135-170`, `WholeSystemAll`;
V1.31, 627a4ff90, 2026-08-10, which replaced N whole-AO builds per iteration, one per irrep, by one).  The irrep-pair loop
(`AccumulateDirectBoth` over canonical pairs) serves only bases with real per-irrep ERI4 blocks: the atoms' per-l blocks.

So: no symmetry-unique integral list, no skeleton Fock, no Γi⊗Γj⊗Γk⊗Γl ∋ A1 selection rule.  Every AO quartet is built, and the
dense folded D_AO is contracted in full.  The user's recollection (*"I think we decided to build the full F and do SALC transform
afterwards"*) is right.

## 2. The June decision

Commit 4d20e9efd (2026-06-19, "Molecular symmetry stage 4 (2-electron): SALC Coulomb/exchange via AO + slice"); plan
`doc/OldPlans/MolecularSymmetryPlan.md`, "Decision locked (the 2-electron fork): Option 1 — the decorator":

> (4-index ERI transform rejected on RAM — transformed ERIs ≈ raw ERI tables.)

> Skipping symmetry-zero ERIs (the "skeleton / petite list" speedup) is a separate, later optimization on the engine — do **not**
> couple it to this.

So the petite list was NAMED and deliberately DEFERRED, not overlooked.  What the decorator bought instead was the block-diagonal
eigenproblem with zero changes to the integral engine, and the per-irrep SCF stack (Mulliken labels, per-irrep DIIS/GDM) for free.

## 3. Measured: an imposed run costs what a free one does

Serial, HF, `kSymTight`, the run's own timing window (temporary `SymProbe.*` probe in `IntegrationTests/M_Sym.C`, not committed):

| case | group | ERI4 build J / K (s) | J / K contraction per call | SCF total | peak RSS | E |
|---|---|---|---|---|---|---|
| SF₆ DZVP, free | — | 29.2 / 1.8 | 0.065 / 0.062 s | 2.36 s (17 its) | 1336 MB | −985.3537959175 |
| SF₆ DZVP, imposed | D₂h (8 irreps) | 32.4 / 1.8 | 0.064 / 0.062 s | 2.54 s (16 its) | 1333 MB | −985.3537959175 |
| CH₄ TZVP, free | — | 0.27 / 0.03 | 1.7 / 1.7 ms | 0.08 s | 64 MB | −40.2088730171 |
| CH₄ TZVP, imposed | (abelian subgroup) | 0.43 / 0.05 | 1.8 / 1.8 ms | 0.09 s | 63 MB | −40.2088730171 |

Imposition buys nothing in the two-electron part.  **The molecular cost is the ERI BUILD, not the contraction** (SF₆: 31 s of build
against 2 s for the whole SCF), so the lever that would show first on molecules is (i) below.

## 4. The three levers (separate; do not conflate them)

| lever | saving | needs | status |
|---|---|---|---|
| (i) symmetry-UNIQUE integrals (build only the quartets unique under the group) | ~h fewer quartets in the build (and its RAM) | an orbit enumeration of shell quartets | not done |
| (ii) a block-diagonal D CONTRACTION | ~h² for an abelian group (Σ_Γ n_Γ² ≈ n²/h D elements) | integrals in a form the blocks can see (skeleton/petite list, or SALC-native 2-e blocks); an AO ERI4 against the folded D cannot | not done |
| (iii) per-irrep diagonalisation, DIIS, GDM | smaller eigenproblems, better-conditioned acceleration | the SALC decorator | **DONE** (June 2026) |

## 5. The route to read first: the petite list / skeleton Fock

(Citations from memory, **verify when the row is picked up**.)

- Dupuis & King, Int. J. Quantum Chem. 11, 613 (1977): the petite list.  Work in AO: contract only the symmetry-UNIQUE shell
  quartets, each weighted by its orbit size, with the full D into a SKELETON Fock, then symmetrise that once.  That gives levers (i)
  and (ii) with NO 4-index transform, so June's RAM objection does not apply.
- Dupuis & King, J. Chem. Phys. (1978): the same for HF gradients (our force path would need it too).
- Implementations: HONDO, GAMESS; Psi4's libmints `PetiteList` class (the most readable modern one).

Fit to our code: the skeleton build is an ENGINE change beside `Orbital_ERI4_IBS` (an orbit-weighted quartet walk), and the
symmetrisation is the decorator's existing `O_Γᵀ F O_Γ` slice (a skeleton F_AO sliced per irrep IS the symmetrised Fock's blocks).
`WholeSystemAll`'s one-build shape survives unchanged.

## 6. Solids

- CRYSTAL (Dovesi et al.): space-group-unique integrals plus symmetry-adapted crystalline orbitals, the periodic prior art.
- PySCF pbc: Gaussian k-point HF (k-point symmetry, the reference for a Python-side comparison).
- Lane S's "solid symmetry-adapted blocks" row (not yet landed on 2026-12-17) carries the periodic question; link the two rows when it lands.
