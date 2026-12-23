# MinimumCheck M5 (b): the real → complex external check — RECORD (PARKED 2026-12-22)

**Status: PARKED** (user 2026-12-22, verbatim: *"I am leaning towards parking it ... we have it well spec'd out, so we won't lose that.  I still think this is a very useful feature for experienced users investigating atom/megnetic structures.  But I think we have high priorities right now."*).
R1 (stable by construction where no term sees an imaginary δD) is BUILT (lane-a-m5b, `doc/MinimumCheckPlan.md` M5 (b)).  **Restart at R2, ~6-7 working days** (§3 below: ~4 d basis layer + 2-3 d the rest of R2); R3-R7 after.

This record banks three lane-A notes written 2026-12-22 in the controller's shared notes folder (outside the repo), verbatim below:
§1 the design note the user ruled on ("A: complex δD"), §2 the controller-approved stepped plan R1-R7, §3 the R2 basis-layer design with the
antisymmetric-exchange finding and the per-family estimates.  References inside them to `side-session-notes/…` mean these sections.
One controller note: the cost found in §3 is forced by the physics, not by option A — option B's antisymmetric leaf would sit on the same tensor.

---

## §1 Design note (ruled: A)

## M5 (b) real → complex check: how to carry δD = iA (lane A, 2026-12-22, for the user's ruling)

No code until the user rules.  OpenWork row: "The real → complex external check (MinimumCheckPlan M5 (b)) is blocked".

### The physics, which decides more than the plumbing does

An imaginary rotation κ = i k on a REAL block gives δD = i A, with A real and ANTISYMMETRIC.

- **δρ(r) = Σ φ_μ φ_ν δD_μν = 0 exactly.**  So J, fitted Hartree and every local or semi-local XC response vanish.
- **Exact exchange does not vanish.**  K[A]_μν = Σ (μλ|νσ) A_λσ is itself antisymmetric (swap μ↔ν, use the ERI symmetry), so δF = i K[A].
- **+U does not vanish either** (found writing this note).  The occupation matrix n = P D Pᵀ of an antisymmetric δD is antisymmetric
  and nonzero, and the +U potential is linear in n.  So a real → complex check with +U is NOT "K only".  `LowdinProjector::Forward` takes an
  `hmat_t`, so today it cannot even receive the antisymmetric δn.
- **Consequence:** for LDA / GGA without +U, the real → complex Hessian is just the gap diagonal: λ_min = the smallest gap > 0, so it is
  stable by construction.  The check matters only for HF, hybrids and +U.  Pure-DFT solids (the TRIM case) never need it unless they use +U
  or a hybrid.

The real question is therefore: who decides which terms respond to an antisymmetric δD?
- In (A), every term does, by being general.
- In (B) and (C), someone classifies each term, and one miss (+U today; a current-dependent meta-GGA tomorrow) is a silent zero.

### (A) Carry iA as what it is: a complex HERMITIAN δD on a real-basis block

This is the 2026-12-14 orthogonality ruling applied to δD: the basis scalar (double) and the perturbation's scalar (dcmplx) are separate.

**Faces touched:**
- **Hamiltonian hub** (protected): `ResponseKernel<T>::InducedFock`, `TermLinearisation<T>::ForDelta` and `tResponse_HT<T>` are typed by
  ONE scalar today.  They need a second parameter for the δ scalar: a kernel on a real Hamiltonian that accepts `TransitionDensity<dcmplx>`
  and returns `TransitionFock<dcmplx>`.  That is either an overload beside each method or a retemplate `<T basis, U delta>`.
- **ChargeDensity hub** (protected): `tHF_System_CD<T>` sweeps a `tBlockedMatrixBuilder<T>`.  A complex δD on a real basis needs a
  `tHF_System_CD<dcmplx>` face on a real-basis transition density (complex coefficients, real ERIs).
- **`TransitionDensity.C`** (re-exported by the Hamiltonian hub, so protected):
  - the factory makes a complex transition density over real blocks;
  - `PairProjectableTransition::Project(PairProjector<double>)` and `tTransitionProjector<T>::Forward(tobs_t<T>, tobs_t<T>, mat_t<T>)` need
    a (real basis, complex δD) signature.
- **BlockedMatrix:** "an irrep in exactly one map" still holds per matrix (δF's blocks sit in the complex map).  But a whole-run product
  pairing a real-map block with a complex-map block of the same irrep, such as Tr(D₀ δF), needs a cross-map rule that does not exist.
- **Every dynamic term:**
  - HF / Mixed: the exact-exchange contraction with a complex δD;
  - Vee_Fit, Vee_DFT, Vxc LDA / GGA, PW XC: their projections of a complex Hermitian δD (the real part only, which is exactly zero here,
    so δρ = 0 falls out of the arithmetic);
  - Hubbard: an `hmat_t<dcmplx>` δn.
- **Response, not a hub:** `OrbitalFrame<double>::ToAO` gains a complex-δD form.

**What it buys:**
- every term answers correctly by generality, +U included, with nothing asserted;
- the same door is the first-order MAGNETIC response on a real basis (a uniform B field is an imaginary perturbation: CPHF NMR shielding
  and magnetizability have exactly this δD = iA shape);
- a real → complex check on a solid's real TRIM block.

**Cost:** the largest of the three.  Two protected hubs' response faces change, plus a mixed-scalar path through every dynamic term.  In
HF the complex contraction over real ERIs is either a native complex loop (about 2× the arithmetic) or K[Re] + i K[Im].  The second form
contains (B)'s antisymmetric real contraction anyway, so (B) is a subset of (A)'s implementation.

**Relation to V-BLOCKED-MATRIX step C:** none needed.  iA is Hermitian, so `hmat_t<dcmplx>` carries it and the existing Hermitian
builders hold it.

### (B) A real ANTI-HERMITIAN leaf: J / XC projections answer zero by construction, K only (my row's sketch)

**Faces touched:**
- **ChargeDensity hub** (protected): the leaf implements `tHF_System_CD<double>`, but `AccumulateExchangeAll(tBlockedMatrixBuilder<double>&)`
  builds HERMITIAN blocks and K[A] is antisymmetric.  So it needs a new member, an exchange accumulation into an ANTISYMMETRIC blocked
  builder.  `AccumulateDirectAll` answers nothing (J[A] = 0).
- **`TransitionDensity.C`** (protected through the Hamiltonian hub): a capability face marking the leaf anti-Hermitian, so the HF term
  routes K[A] there.  The leaf's `PairProjectableTransition` / `tProjectableTransition` answer zero vectors; those are implementations,
  not face changes.
- **Hamiltonian hub:** none.  The kernel's term loop and `TransitionFock<double>` (general `mat_t`, already able to hold an antisymmetric
  δF) are unchanged; the response layer reads the result as i·K.
- **BlockedMatrix:** needs the anti-Hermitian blocked type, which IS step C's `tBlockedCommutator` (blocks of general `mat_t<T>` with the
  anti-Hermitian property in the type).  So (B) makes step C a prerequisite, and gives it a second client beside the accelerators'
  [F', D'].  The commutator's frame ruling (orthonormal) would need widening: K[A] is an AO-frame object.
- **Every other term:** must answer zero, and that holds only where the term reads δD through the leaf's projection faces.  Hubbard reads
  its own occupation matrix from δD and would be WRONG, either by throwing (an `hmat_t` Forward) or by silently zeroing.  So "J / XC zero
  by construction" needs a per-term audit, and +U needs a real antisymmetric response of its own.

**Cost:** the smallest hub change: one ChargeDensity member and one capability face, plus BlockedMatrix step C.

**Risks:**
- δρ = 0 is ASSERTED by the leaf, not computed;
- every new term must remember the leaf;
- the shape serves imaginary perturbations on real blocks only.  That does cover first-order B on a real basis and the solid TRIM case,
  but not a complex-basis block.

### (C) The response layer peels off the i and asks only exact-exchange terms for K[A] through a K-only door

**Faces touched:**
- **Hamiltonian hub** (protected): the response layer never sees the term list (the kernel folds the terms), so a K-only door must be a
  NEW hub member, e.g. `MakeExchangeKernel` / an `InducedExchange` on the kernel, folded over terms with a new "exchange response"
  capability.  `MissingδF_δD`'s twin is needed for it too.
- **ChargeDensity hub:** the same antisymmetric exchange sweep as (B), unless the door hands the term A directly and the term contracts
  it without a transition density (a term-level face taking a matrix: the "client hands B its internals" shape).
- **BlockedMatrix:** as (B): the antisymmetric carrier (step C).

**Every other term:** silently excluded.  That is wrong for +U and for any future current-dependent functional; the door would need an
allow-list, which is the policy-in-a-library smell.

**Cost:** about (B)'s, but the classification moves to the hub face, where it is hardest to see and to change.

### Summary

|                         | Hamiltonian hub | ChargeDensity hub | BlockedMatrix | other terms | +U right? |
|---|---|---|---|---|---|
| (A) complex Hermitian δD | response faces take a δ scalar | complex sweep on a real basis | cross-map Tr rule | all go mixed-scalar | yes, by generality |
| (B) anti-Hermitian leaf | none | one antisymmetric exchange member | step C type (prerequisite) | must answer 0 via the leaf; Hubbard needs its own | only with its own path |
| (C) K-only door | new kernel member | as (B), or a matrix door | step C type | excluded | no |

**Recommendation:** (A) is the design the orthogonality ruling points at.
- It is the only one where δρ = 0 and K ≠ 0 come out of the arithmetic, and +U is right without a special case.
- It is the door magnetic response needs later.

(B) is the cheap interim.  Its antisymmetric real contraction is a piece (A) can reuse (K[Re] + i K[Im]), so it is not throwaway.  But it
asserts δρ = 0 and needs a +U path of its own.

(C) I would not do: it puts physics classification on a hub face.

**Either way, the policy layer can skip the check for LDA / GGA without +U**, with a row ("stable by construction: no exact exchange,
no +U"), since there λ_min = the smallest gap.  That part needs no ruling and no hub change.

---

## §2 Stepped plan R1-R7 (controller-approved 2026-12-22)

## M5 (b) (A) stepped plan — lane A (approved by the controller 2026-12-22, after M7)

USER RULING 2026-12-22: "A: complex δD".  Every hub snapshot commit cites it, and only in the step that changes a protected face.
A protected-face change not in laneA-M5b-realcomplex-DESIGN.md goes to the controller BEFORE it is coded.

R1  "stable by construction" policy row (no hub).  The row quotes the smallest gap and says stable ONLY if it is > 0; a held or
    non-aufbau fill with a negative gap says "the internal check's business", never stable.
R2  HF on the protected faces (Hamiltonian response faces take a δ scalar; mixed transition-density factory; tHF_System_CD complex
    sweep on a real basis).  Gates: real-as-complex == real path, tolerance DERIVED from the sum sizes; δD = iA -> i K[A] vs dense
    ERI, J = 0, δF Hermitian; the fitted/Dunlap route; a THREAD-COUNT variant of one complex sweep (a new reduction).
    Measure K[Re] + i K[Im] vs a native loop; keep the split only if it pays.
R3  the other dynamic terms (Vee_Fit, Vee_DFT, Vxc LDA/GGA, Mixed): real-as-complex equality (derived tolerance); iA -> exact 0.
R4  OrbitalFrame<double>::ToAO complex δD; RotationKind::Imaginary.  Gates: symmetric; PySCF λ (HF 0.3374968605, PBE0 0.3041191661).
    Optional (<= 1 h): the same real-block H at a real TRIM point forced complex (M6's OrbitalHessian<dcmplx>) vs the mixed path, λ_min.
R5  +U: answer FIRST where +U runs on a real block; tell the controller before coding if it shrinks.
R6  the check + MinimumCheckExternal "complex orbitals" (WARN, pin 31), on an internal minimum only.  Unstable case from a PySCF
    complex-stability scan, the script in scripts/ beside m5_external_stability.py, numbers banked.
R7  solid real TRIM blocks: with OpenWork row C, unscheduled.

---

## §3 R2 basis layer: the antisymmetric exchange tensor

## M5 (b) R2, basis layer: the ANTISYMMETRIC exchange tensor (lane A, design 2026-12-22)

Rulings: user "A: complex δD" (2026-12-22).  Controller 2026-12-22:
- the complex-Hermitian overload on `Orbital_HF_IBS<double>`, beside `AccumulateExchangeBoth`;
- option 1: every family, no temporary hole;
- sequencing: the Gaussian Point generic branch, the cache slot and the C1/H2O gates come first.

### Why a new tensor (physics-forced)

Exchange on a partner block j: K_ac = Σ_bd (ab|cd) D_bd, with a,c in block i and b,d in block j.

The cached exchange ERI4 stores Kac(b,d) = ½[(ab|cd) + (ad|cb)], symmetric in (b,d).  Every family packs it this way: Gaussian generic,
self-block and LMultiplet; libcint's `NR_Evaluator::ExchangeMatrix`; PG_Cart_MnD; Radial.  That is enough for a symmetric D.

For D = A antisymmetric (the imaginary part of a complex Hermitian δD = S + iA):

    K[A]_ac = Σ_bd (ab|cd) A_bd = 2 Σ_{b<d} X_ac(b,d) A_bd,      X_ac(b,d) = ½[(ab|cd) − (ad|cb)]

X is antisymmetric in (b,d), and in (a,c) too, since (cb|ad) = (ad|cb).  ERI symmetry does not relate (ab|cd) to (ad|cb).  The diagonal
pair i = j could read X off the direct J(i,i), which holds every in-block integral.  An off-diagonal pair cannot: neither J(i,i;j,j) nor the
symmetric K holds it.  Option B's antisymmetric leaf would sit on the same tensor.

### Shapes

- **`ERI4A`** (`qchem.BasisSet.Internal.ERI4`, beside `ERI4` / `M4`): `ERI4T<double, mat_t>`.
  - The outer index runs over a < c only; the a = c slots stay empty (zero).  The inner block is a full `rmat_t`, kept exactly
    antisymmetric by construction (X(d,b) = −X(b,d), diagonal 0).
  - RAM: Blaze's dense `SymmetricMatrix` stores both halves, so the inner blocks match the symmetric K byte for byte.  The outer is
    Na(Na−1)/2 against Na(Na+1)/2.  So it costs about the symmetric K again, and only while a response holds it.
  - `ScatterBoth(rmat_t& Ki, rmat_t& Kj, const rmat_t& Ai, const rmat_t& Aj)`:
    - Ki(a,c) += Σ_bd X_ac(b,d) Aj(b,d), and Ki(c,a) = −Ki(a,c);
    - Kj += 2 Ai(a,c) X_ac, over a < c (Ai is antisymmetric: the (c,a) term equals the (a,c) one).
    - Same orientation rule as `ERI4::ScatterBoth`: localized over the inner block, a scalar times the whole block for the partner.
  - `ScatterBothAbs` (the roundoff-bound twin): the same loop with |X| and |A|.  It also feeds the gate tolerance.
- **Cache slot** `BasisCache::Pair::ExchangeAnti`: `Orbital_ERI4_IBS<T>::ExchangeAnti(c)`, with the same Get/canonical logic as `Exchange(c)`.
  - Built on first ask: tensor builds are pure functions of fixed inputs, so lazy caching is allowed (CLAUDE.md lazy-cache rule).
  - Timed `setup: ERI4 Exchange antisymmetric (K_A) tensor build`; its bytes go in the `cache` report like K's.
  - Release: whatever `Release`-style hook the K slot has, if any.  Otherwise it lives with the basis, like K.  To check in code.
- **Substrate face** `Orbital_ERI4_IBS<T>`: a pure `virtual ERI4A MakeExchangeAnti(const Orbital_ERI4_IBS<T>& c) const=0;` beside
  `MakeExchange`.  Every family must answer: a missing one is a compile error, never a silent zero.
- **The approved overload**, on `Orbital_HF_IBS<double>`:
  `virtual void AccumulateExchangeBoth(hmat_t<dcmplx>& Ki, hmat_t<dcmplx>& Kj, const hmat_t<dcmplx>& Di, const hmat_t<dcmplx>& Dj, const Orbital_HF_IBS<double>* cd) const=0;`
  - `Orbital_ERI4_IBS<double>` implements it as K_sym[Re D] + i K_anti[Im D]: the existing `Exchange(e).ScatterBoth` on Re, and the new
    `ExchangeAnti(e).ScatterBoth` on Im, with the same canonical swap.
  - `SymmetryAdapted_IBS` implements its whole-AO twin: Oᵀ(K_anti over the raw AO)O per block.
  - Is `hmat_t<dcmplx>` the right type for Ki/Kj?  It is Hermitian, so yes, provided Blaze's HermitianMatrix accepts the split write.
    Check whether `rsmat_t& Ki` (the real face's out type) has a Hermitian complex twin in `qchem.Types`.

### Families (estimates sent to the controller 2026-12-22)

| family | where | est. |
|---|---|---|
| shared core: ERI4A, the slot, the overload | Internal/ERI4.C, Internal/Orbital_ERI4_IBS.C | 1 d |
| Gaussian Point generic | Point/IrrepBasisSet.C, the `else` branch of MakeExchange | 0.25 |
| Gaussian Point self-block (UniqueQuartets) | same, `&aE==&bE` | 0.25 |
| Gaussian Point LMultiplet / group (threaded) | same; keep the task ownership of K(a,c) for bit-identity | 0.5 |
| libcint NR_Evaluator::ExchangeMatrixAnti | PG_LibCint/Imp/Evaluator.C | 0.25 |
| PG_Cart_MnD + the test mock M_MEvaluator | | 0.25 |
| Radial | Radial/IrrepBasisSet.C, the same Ak/R^k loop with a −½ | 0.5 |
| SALC decorator | Internal/Imp/SymmetryAdapted_IBS.C | 0.75 |

### Gates (the controller's list)

1. **Dense oracle, unit level** (UTBasisSet / M_LibCint style).  On a small C1 basis and a two-irrep pair, build the dense (ab|cd) from
   `FourC`, then contract K[A]_ac = Σ (ab|cd) A_bd directly for a random antisymmetric A.  `ScatterBoth` must equal it within a tolerance
   derived from `ScatterBothAbs` (Higham: γ_n Σ|g||A|, n = Nb²).
2. **Real-as-complex**: the overload with Im D = 0 must equal the real `AccumulateExchangeBoth`, the same sum in the same order, so
   bit-identical or within a few ulps of Σ|g||D|.
3. **Purely imaginary**: D = iA gives i·K[A] (gate 1's oracle), with Re K = 0 exactly.
4. **J of an antisymmetric part is zero**: at the transition-density level (R2's next piece), J[iA] = 0, because the direct tensor's
   symmetric (c,d) packing sums A_cd + A_dc.  Gate it there.
5. **Thread count**: the LMultiplet branch's ExchangeAnti at 1 and N threads, bit-identical (the same task ownership as K).
6. Then, at R4: PySCF H₂O HF 0.3374968605 / PBE0 0.3041191661, both C1 and C2v, plus an atom.

### Order of work (after the restart)

1. ERI4A + ScatterBoth(+Abs) + a unit test against a hand-built dense tensor (no basis).
2. MakeExchangeAnti as a pure virtual.  Implement the generic Gaussian branch.  The other families get a stub that THROWS ("not built
   yet: M5 (b) R2"), so it is never a silent zero; each family replaces its stub in its own commit.  Option 1 = no hole lands: READY only once every stub is gone.
3. The cache slot, then the overload on `Orbital_HF_IBS<double>`.
4. Gates 1-3 on H₂O dzvp, C1 and C2v.
5. The other families, one commit each, each with gate 1 on its own basis.  The SALC decorator is checked against the AO route.
