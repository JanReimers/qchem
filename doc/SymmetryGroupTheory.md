# The group theory behind the mesh, and the classes it gives

Lane B, 2026-12-30.  **Reviewed by the user the same day**: *"OK I read the whole SymmetryGroupTheory.md doc.  Very nice work and planning."*  Route 1 (K = G for molecules) is the direction; the order is at the end.
Built since: step 3a, M1 to M3, R1 and R2 ([SymmetryClientsPlan.md](SymmetryClientsPlan.md)).  **Part F is the design of R3, approved by the user (2027-01-01, *"Yes build R3"*), and it is built** (F14).

User, 2026-12-30: *"I suspect if you can couch what you just wrote in the language of formal group theory [...] I suspect the correct design will then emerge."* and *"\"our molecules D2h type\" this sounds like
a historical accident.  We need to handle any molecule, including \"C2v inside Td\"."*

## In short

1. **A run has two groups, and they should be the same one.**  The IMPOSED group G is what the density must have.  The SORTING group K cuts the orbitals into blocks.  **Where K is smaller than G, that is software not yet written, never
   physics**: whatever has the symmetry of G can be sorted by all of G.  For molecules we did not write the groups whose operations do not commute, nor complex irreps, and cut G down to one of eight small groups to match.  For crystals we do
   not yet sort further at special k points, so K = the translations and G = the space group.  That stays for now.
2. **Every block has its own group**: the operations that take the block into itself.  The block is sampled at one point per set of points that ITS OWN group relates.  Two blocks share a mesh exactly when their
   own groups are the same.
3. **No new kind of mesh is needed for degenerate orbitals, and no template on the degeneracy.**  The number of partners is a run-time count, and it already exists: `GetDegeneracy()`.
4. **Recommended for molecules: K = G, the whole point group**, as the atom does already with the whole sphere.  Then all blocks have the same own group, one mesh serves them all, and no question of normality
   arises.  Crystals sort by the translations alone until SALCs at special k points are written; then K = G there too (A9).  The sampler and the mesh classes are the same code for all of it.
5. **The order**: 3a, the chart, the moves M1 to M3, the review of qcSymmetry with R1 and R2 as its last rounds.  (Planned then as the end of that review.  It is not: the user has more refactoring in mind, 2027-01-01.)  The rest follows as feature work (B4, "Decisions").
6. **Four libraries** (ruled as the target, 2026-12-30): qcSymmetry and qcMesh know nothing of each other, qcStructure knows qcSymmetry, and a small library above all three makes the meshes (C2).  Both leftover uses of
   symmetry in qcMesh can go.

The user's questions, answered:

| Question | Answer |
|---|---|
| "does that mean the carrier space of the irrep is 1D?" | Yes.  Each function of such a block goes to a number times itself. |
| "So we need a more sophisticated mesh type when the irrep carrier space >1D?" | No.  The mesh stays the same.  The product to integrate becomes a sum over the partners (A3). |
| "SHould we use an integer template parameter to express carrier space D in code?" | No.  D is 1 to 5 for a molecule, 2l+1 for an atom, and known only at run time.  It is a longer loop, not another type. |
| "k points are just irreps ... but they can grouped .. by symmetry?" | Yes.  They are the irreps of the translations.  The rotations carry one to another; such a set is a star. |
| "Each irrep has its own folding?" | Yes, by its own group. |
| "Sometime irreps can share a mesh because the folding lands in same place?" | Yes, exactly when their own groups are equal.  When one own group is part of another, the smaller mesh is part of the larger one. |
| "We also need a way to average (I think this just minimizes numerical noise?)" | Partly.  For the density matrix of a normal SCF step, yes.  For the Fock matrix, no: without its average it is wrong by up to 100 % (A8). |
| "Can we use this to decide how the dependency flow of Structure, Symmetry and Mesh libraries should be arranged?" | Yes: C2. |

![two groups, blocks, own groups, meshes](diagrams/symmetry_blocks.svg)

---

## A. The theory

### A1. The words

| Symbol | Meaning |
|---|---|
| G | the imposed group: the operations g that map the structure onto itself and that the density is made to have.  \|G\| is their number |
| M(g) | what g does to the orbitals: a matrix over the basis functions.  `Representation::Image` applies it |
| K | the sorting group, a subgroup of G |
| irrep | an irreducible representation of a group: a kind of behaviour under the operations that cannot be split further.  Its functions come in sets of d partners that turn into each other |
| d | the dimension of the irrep: the dimension of its carrier space, the number of partners.  "s" has 1, "p" has 3 |
| χ | the label of a block: which irrep of K its functions belong to.  For d = 1 it is a number χ(k) of size 1 for each k in K |
| gχ | the label that a block gets when g is applied to its functions |
| star of χ | all the different labels gχ |
| own group of χ, G_χ | the operations with gχ = χ.  The books say "little group" (crystals) or "inertia group" |
| N | the number of points of the full mesh, which G maps onto itself |

### A2. Which operations a block has

K sorts the orbitals.  An operation g of G carries block χ to block gχ, with (gχ)(k) = χ(g⁻¹kg).  So the blocks fall into stars, and

    (blocks in the star of χ) × |G_χ| = |G|.

All blocks of one star hold the same information.  Solve one, and the operations give the others.  This is what a crystal does when it solves one k-point of each star; it is just as true for a molecule.

**The rule for the mesh.**  The density of block χ, ρ_χ(r) = Σ_ij D_ij φ_i(r) φ_j(r)*, is to be averaged over G in the end.  Averaging first over the own group changes nothing, because the own group is part of G:

    average_G of ρ_χ[D]  =  average_G of ρ_χ[D̄],     D̄ = the average of M(g) D M(g)⁺ over g in G_χ.

ρ_χ[D̄] has the full symmetry of G_χ.  So it is enough to know it at one point of each set that G_χ relates.  In the other direction, the matrix of a symmetric potential v,

    F_ij = Σ_points w v φ_i* φ_j  =  the same average over G_χ of the sum over one point per set, with the summed weights of the set.

Both are exact for ANY D, symmetric or not.  Both averages use matrices that the block already has.

**When the averages are free.**  An operation of K multiplies every function of a one-dimensional block by the same χ(k), and χ(k)χ(k)* = 1: it leaves every product alone.  So only the operations of G_χ that are
not in K do any work.  Today's molecules have G = K, so there is nothing to average.  At Γ of a crystal every rotation works, because we sort by the translations only (A9).

### A3. More than one partner (d > 1)

Let the block be sorted by an irrep with d partners: functions φ_im, with i the copy and m = 1..d the partner.  An operation mixes partners with a unitary d × d matrix and never touches i.  Two facts follow:

- **The sum over partners is symmetric.**  Σ_m φ_im(r) φ_jm(r)* is unchanged by every operation, because the matrix is unitary.  So one point per set is again enough.
- **All partners have the same matrix, and different irreps do not mix** (Schur's lemma).  So one n × n matrix is solved for all d partners, with n the number of copies:

        F_ij = (1/d) Σ_m Σ_sets w v φ_im φ_jm*

  Here is all that d changes in the code: the table of orbital values has d columns per point instead of one.  One partner alone is wrong.

**The atom has done this all along.**  Its group is every rotation, K = G, d = 2l+1, and all directions are one set: one direction is left, the radial mesh.  The density in an l block is the sum over m.

### A4. k and −k, and spin flips

- **Time reversal.**  Without a magnetic field and without spin-orbit coupling the orbitals at −k are the complex conjugates of those at k, with the same density.  So an operation that takes k to −k also belongs to the
  own group, with a complex conjugation in D̄ and F̄.  In a crystal with inversion that doubles the saving at every k that is not its own opposite.
- **Spin flips.**  In an antiferromagnet some operations also exchange up and down.  A block then has the label (χ, spin).  Its own group holds the operations that keep both.  An operation with a flip carries
  the up block to a down block: the down density need not be sampled at all, it is read off the up block at the related points.

### A5. Two examples side by side

They have the same shape: K has 8 elements in both, and G has 48.

| | crystal: fcc, 2×2×2 k mesh | molecule: SF₆ |
|---|---|---|
| G | 48 rotations (O_h), with the translations | 48 operations (O_h) |
| K | the 8 translations | the 8 operations of D₂h |
| blocks | 8 k-points | 8 irreps |
| stars and own groups | Γ: 1 block, 48<br>X: 3 blocks, 16<br>L: 4 blocks, 12 | A_g: 1 block, 48<br>A_u: 1 block, 48<br>B₁g, B₂g, B₃g: 3 blocks, 16<br>B₁u, B₂u, B₃u: 3 blocks, 16 |
| solved today | 3 blocks, each on all N points | 8 blocks, each on N/8 points |
| the theory asks for | 3 blocks, on N/48 + N/16 + N/12 = N/6 | 4 blocks, on N/48 + N/48 + N/16 + N/16 = N/6 |

So today the crystal uses the stars and not the own groups, and the molecule uses neither.  The same class can serve both.  The K of both columns is what our code can do today, not what the systems ask for: with K = G each becomes smaller
blocks on the same number of points.

### A6. When K is not normal: C₂v inside T_d

gχ needs g⁻¹kg to lie in K again.  When that holds for every g in G, K is called normal in G.  The translations of a crystal always are.  C₂v in T_d is not: a three-fold turn moves its axis elsewhere.

This does **not** make anything wrong.  Take only the operations that do map K onto itself (the normaliser of K) and proceed as before.  A2 holds, since those operations are still part of G.  One only saves less.
For methane:

| sorting group K | normal in T_d? | blocks, with the order of the own group | blocks to solve | samples, orbitals × points |
|---|---|---|---|---|
| C₂v (today's choice) | no, its normaliser is D₂d (8 operations) | A₁: 8, A₂: 8, B₁ and B₂ exchanged: 4 each | 3 | 4.3 N |
| D₂ | yes | A: 24, B₁ B₂ B₃ exchanged: 8 each | 2 | 1.4 N |
| T_d itself | yes | every block: 24 | 4 small ones | 1.4 N |

### A7. Corrections to what was said before

- "conjugating irreps of K needs K normal in G": needed for the whole star, not for a correct result (A6).
- "partner-summed products are invariant, Schur": the invariance comes from the matrices being unitary.  Schur's lemma gives the other half: equal matrices for all partners.
- "one-dimensional **real** irreps": complex ones do as well.
- **New, and it matters: averaging over G asks more of the density than sorting by K does.**  With a closed shell the answer is the same.  With a partly filled degenerate level (CH₄⁺) G spreads the electrons evenly over the
  partners, as our open-shell atoms do, while K may leave the hole in one of them: another state, with another energy.  So G is a choice of MODEL and must be stated and reported.  K is only a matter of speed.

### A8. When is averaging real work, and when does it only remove roundoff?

User, 2026-12-30: *"We also need a way to average (I think this just minimizes numerical noise?)."*  It depends on what is averaged.

| What is averaged | Real work | Only roundoff, or nothing |
|---|---|---|
| a block's density matrix D, before the sum over points | D lacks the symmetry of the block's own group: a degenerate level filled in part, or a D that did not come from a symmetric Fock matrix (a restored one, an optimizer's trial step) | D made by filling the levels of a symmetric Fock matrix, equally within each degenerate level: the normal step, smeared or not |
| a block's Fock matrix, after the sum over points | **always**, when the own group has operations that K lacks: one point per set gives only a part of the matrix | the own group is K itself |
| the d partners of a block (their sum) | **always**: one partner alone is 40 to 120 % wrong | d = 1 |
| the density over the whole of G | a star has several blocks and only one was solved (k-points); the down density read off the up block | every block has G as its own group: atoms, molecules on route (i), a crystal at Γ |
| the gradient of the density | carrying it from one point to the others of its set | at a point that an operation leaves in place |
| forces, stress | summed from one point per set | summed over the full mesh |
| the multipoles of a charge, for the Coulomb solve on the mesh | the charge is given at one point per set | it is given at every point |
| anything in a free run | | nothing is averaged |

Measured on CH₄, SF₆ and NH₃, sorted by their small groups, one point per set of the block's own group (`laneB-averaging-check.py`, same models as below):

| Error, for blocks whose own group is larger than K | random D | levels filled completely | a degenerate level filled in part |
|---|---|---|---|
| density, D not averaged | 1 to 100 % | 2e-14 or less | 3 to 30 % |
| Fock matrix, not averaged (it does not depend on D) | 0.5 to 100 % | | |
| Fock matrix, averaged | 1e-14 or less | | |

So D could be left alone in most steps.  I would still average it always: it costs little beside the sampling, and the cases where it matters give no sign of it.

**None of these acts on a mesh.**  They act on a block's matrices, on one vector per atom, or on the coefficients of the multipoles, and the group does each of them.  The sum over a star works on values at points; for that the sampler asks
qcSymmetry which points are related (`SymmetryRelatedPoints`), and the mesh is not involved.

### A9. K = G for a crystal: SALCs at special k points

User, 2026-12-30: *"I think K < G is purely an issue of incomplete software implementation.  For molecules K was < G only because we initially do not code up for non-abelian point group, and complex irreps.  For solids it simply that we do no
(yet) support SALC at special k points.  We can keep K < G for solids for now."*

That is right, and it holds for every space group.  An irrep of the whole space group is a pair: **a star of k points, and an irrep of the own group of one of them**.  Its partners are the k points of the star, times the d partners at each k.
So sorting by the translations is the first half of the job, and sorting each k block by its own group is the second.

What the second half takes:

| | What is new | Remark |
|---|---|---|
| **Columns** | O_k for each irrep of the own group of k, over the Bloch functions at k, complex in general.  Then F and S of the k block fall into blocks of n × n, n the number of copies | what `BuildSALCs` does for a molecule |
| **Phase factors** | with glides and screws, on the boundary of the zone, the matrices follow M(g)M(h) = phase × M(gh).  The irreps are then not those in the tables of the point group.  Diamond at X has only d = 2: all bands come in pairs there.  In the garnet group Ia-3d d goes up to 6.  Inside the zone, and without glides and screws, the ordinary irreps serve | the matrices exist: `BlochOperationRep` has the phases.  A builder that finds the irreps from the matrices needs no tables |
| **k and −k** | time reversal is no ordinary operation: it conjugates.  Where one of our operations takes k to −k, it does one of three things to an irrep: the block can be made real; or two different irreps have the same levels; or an irrep is there twice.  In the last two cases the number of partners doubles | the C₃h pair of B2 is the second case.  Where no operation takes k to −k, −k is simply one more member of the star, as now |
| **Labels and counts** | (k, irrep), with star × d as the degeneracy | `BlochQN` counts the star alone |
| **G** | the operations that keep the k mesh, as now (`KeepingKMesh`) | |
| **Spin flips** | up and down are partners, like the k points of a star | A4 |

What disappears, and what stays:

| Average | With K = G |
|---|---|
| D over the own group, before the sum over points | **gone**: the sum over the d partners has the symmetry for any D |
| F over the own group, after the sum | **gone**: the mean over the partners, on one point per set, is the whole matrix |
| D and F over k → −k | **gone** as an average: a real block, or the doubled partners, do it |
| the density over the star of k | stays, but it is not a mean: it is the sum over the partners at the other k points, read at the related points because those k were not solved |
| gradients, forces, multipoles | stay, exactly as for molecules (A8): they put back what was summed at one point per set |

The meshes stay too: one k point is still sampled at one point per set of its own group, so the number of points does not change.  What gets smaller is the matrices, and with them the diagonalisations.  One partner alone is wrong here as well.

Checked with a two-dimensional crystal that has glides (p4g, 8 operations, 4×4 k mesh, 42 functions): at each of its six kinds of k point, without any average, the density of a random D and the matrix of a symmetric potential from one point
per set equal the full ones to 3e-11 or better, and different irreps do not mix.  On the boundary the point (0, 1/2) has the one irrep d = 2.  The sizes for diamond and the garnet were computed from the operations and their phases
(`laneB-solid-small-irreps-check.py`).

---

## B. Any point group for molecules

### B1. What stops us today

| Where | The limit | A real limit? |
|---|---|---|
| `CharacterTable`, `AbelianGroup` | eight groups with characters +1 and −1 | convenience.  `IsotypicDecomposition` already finds the irreps and characters of any group from the matrices alone, without tables (made for +U) |
| `DetectPointGroup` | returns the name and some counts, not the list of operations | convenience.  The axes and planes it finds generate the list |
| `SALCs` | one column per function, no partners | convenience |
| `Molecule::Irrep::GetDegeneracy()` | always 1 | convenience.  Filling, energies and gates already work with 2l+1 for atoms and the star for crystals |
| integrals | none.  J, K and the one-electron matrices are made over the raw functions and then cut into blocks | no limit |
| the mesh: `SymmetryAxes` | only operations that change signs along three axes; one Lebedev set in one orientation for all atoms | half.  See B3 |

The reason written down at the time (`OldPlans/MolecularSymmetryPlan.md`, decision 2) was convenience: "no degenerate-irrep / partner-function bookkeeping".  It also asked for a design that lets the other groups in later.

### B2. The two routes

| | (i) K = G | (ii) K a small group, then average over the own group |
|---|---|---|
| blocks | one per irrep of G; partners never solved twice | one per star, larger |
| meshes | one for all blocks | one per different own group |
| averages of D and F | none | needed, with M(g) of each block |
| normality (A6) | no question | decides how much is saved |
| C₃, C₅, C₆ axes | included | K would need complex characters, so complex orbitals; or K stays small and the saving is lost (NH₃, BF₃, benzene gain nothing) |
| levels | named by the true irrep, exactly degenerate | split into pieces that are equal only to roundoff |
| new code | partner columns; naming of irreps; the fill of a degenerate level (exists for atoms) | averages and stars for molecules |
| who does it today | the atom | the crystal (stars, not yet the own groups) |

**Recommendation: (i) for molecules.**  Crystals stay on (ii) for now, because the second half of their sorting is not written.  With it they are on (i) too (A9).  That is a separate step and nothing here blocks it.

What changes for a block in route (i) is small, because everything two-electron and one-electron goes over the raw functions:
- the one-electron and Fock blocks, OᵀFO, need the columns O of ONE partner: as now;
- the density handed up, O D Oᵀ, becomes a sum over the partners;
- the table on the mesh gets d columns per point.

One trap: groups with a turn and no mirror through it (C₃, C₃h, T, T_h) have pairs of irreps that are each other's complex conjugates.  With real functions such a pair looks like one irrep with d = 2, but its matrices may have an
extra, antisymmetric part.  Treat the pair as one real block of size 2n, or as one complex block of size n.  It is the same thing as k and −k.  A check for it is in the test set.

**Linear molecules** (C∞v, D∞h).  The group is infinite, but the functions stop at some l.  A C_nv or D_nh with n > 2·l_max then sorts exactly as the infinite group does, for the orbitals and for their products.  So: a finite group, with
n chosen from the basis.  The names σ, π, δ come from the character.  On the mesh it is one or two values of the angle around the axis.

**Icosahedral** (I_h): d goes up to 5, 120 operations.  Nothing special in the theory.  The mesh needs B3.

### B3. The mesh for any group

A mesh around the atoms has the symmetry of G when each atom's directions have the symmetry of the operations that fix THAT ATOM, and the atoms of one set carry turned copies of each other.  So only the site groups matter:

| Site group | Directions | Examples |
|---|---|---|
| part of O_h, in any orientation (C₂v, C₃v, C₄v, D₃d, T_d, ...) | the Lebedev set, turned to fit the site | every atom of NH₃, CH₄, SF₆ and benzene; the F of BF₃ |
| not part of O_h (D₃h, C₅v, C₆v, C∞v, ...) | a rule made for the group (`MakeInvariantAngularMesh`, which the crystals use), or a product rule around the axis | the B of BF₃; icosahedral clusters; every atom of a linear molecule |

So benzene needs no new directions, although its own group D₆h is not part of O_h.  `MakeInvariantAngularMesh` takes any list of rotations; so far it has served the sites of crystals only.

### B4. The landings of the whole group

**When they come** (decided 2026-12-30, "Decisions" below): R1 and R2 are the last rounds of the qcSymmetry review.  R3 to R8 are feature work after it.  Their numbers give the order among themselves.

User, 2026-12-30: *"I also suspect route 1 is the right way to go.  \"the abelian subgroup now, the full group as a follow-up\" yes I had forgotten about that.  It was pragmatic at the time ... but now it could lead us down the
wrong path for our design."*  Does the comparison go the other way anywhere?  I looked for it.  Three things cost more on this route, none of them decides against it: a partly filled degenerate level becomes a fractional one (A7), the
irreps need names, and the complex pairs need their own rule.

The smallest useful step is **Hartree-Fock, because it has no mesh at all**.  So the blocks can be proved right in full SCF runs before any mesh question comes up.

A convention first.  The density matrix D of a block holds the electrons of all d partners, as an atom's does.  Then Tr(DS) and Tr(DF) keep their form, and going up to the raw functions and coming down are exact mirror images:

    up:    D_raw = Σ_blocks (1/d) Σ_m O_m D O_mᵀ          down:   F_block = (1/d) Σ_m O_mᵀ F_raw O_m

For a symmetric F_raw one partner would do on the way down.  The mean over partners keeps the matrix the exact derivative of the energy when the mesh is not quite symmetric, so H = dE/dD holds in every step below.

| | Landing | What it touches | What you can do after it | Proof |
|---|---|---|---|---|
| R1 ✅ 2026-12-31, built as design 3 of [SymmetryClientsPlan.md](SymmetryClientsPlan.md); n is stated by `WithAxisOrder(n)` | **The group itself**: every operation of any point group, from the axes and planes that `DetectPointGroup` finds; linear molecules with n from the basis | qcSymmetry | a `StructureSymmetry` of the whole group for any molecule | unit tests on all groups of D2 |
| R2 ✅ 2027-01-01, built as design 4 of [SymmetryClientsPlan.md](SymmetryClientsPlan.md): `SortingGroup` and `IrrepBlocks` | **The blocks**: columns per partner, copies × partners, the names of the irreps | qcSymmetry: a general builder in place of `BuildSALCs`, written so that a crystal can use it (C5); `Molecule::Irrep` gets d and an id for any group | nothing yet for a run | unit tests: the blocks fill the basis; partners give equal matrices; the C₃h pair |
| R3 ✅ 2027-01-01, designed in part F, as built in F14 | **Hartree-Fock, every level full or empty in each spin**: the density up, the Fock matrix down, filling d levels at once, energies, labels, and the forces | `SymmetryAdapted_IBS` (`AddAODensity`, `AddSlice`, `Transform`), `IrrepFoldTransform::SALC` and `SALCPairWeights` (hub), the block's convergence measures.  The deck asks for it; the default stays | NH₃, CH₄, SF₆ in HF with true irreps, exact degeneracies, smaller matrices | imposed = free, energy and force; the force against the finite difference |
| R4 | **Density functionals on the full mesh**: the orbital table gets d columns per point, no fold | `ParentRows` / `FromParent`, the δ fits | LDA, PBE and hybrids for any group, at today's mesh cost | the same, and H against dE/dD |
| R5 | **The mesh with the whole symmetry, and its fold**: sites inside O_h first, then D₃h, C₅v and linear | 3b and 3c, `FoldedMesh` out, `MeshPerGroup` | the saving of section E; folded forces | folded = unfolded, energy, matrices, force |
| R6 | **Open shells**: fractional filling of a degenerate level, and stated fills per irrep | `Molecule_EC`, the policy `StatedOccupations`, the report that says a level is shared | O₂, CH₄⁺; the atom's rule, now for molecules | O₂ triplet = today's D₂h result; CH₄⁺ says that it is shared |
| R7 | **Around the run**: saved states, geometry steps, the minimum check | see below | everything a molecule can do today | restart starts at its answer; the check finds the same modes |
| R8 | **The default**: "impose symmetry" means the whole group; the eight-group code goes | `SymmetryAxes`, and the list of eight in `SortingGroup`; a stated subgroup stays, and is then simply G | one route | the imposed tests of today, on the new route |

**R2 should replace, not add.**  If the new builder only stands beside `BuildSALCs`, then `CharacterTable`, `AbelianGroup` and `BuildSALCs` stay in use until R8, and the review closes with two ways to sort a molecule.  The new builder can serve today's
runs at once: given one of the eight groups it finds blocks with d = 1.  Then those three go in R2 (outside qcSymmetry seven production files use them), and only `SymmetryAxes` waits, for the mesh (R5).  Two things to hold: the names
of the irreps (saved states, stated occupations), and no number beyond the last digits.

Until R7, a run with the whole group REFUSES what is not ready, by name: saving a state, stepping the geometry, the minimum check.

What reading the code showed for R3 to R7:
- **Forces come almost free in R3.**  Every derivative of a block already goes up to the raw functions (`FoldUp`, `SALCPairWeights`), so a sum over the partners in one place serves them all.
- **Filling exists.**  Orbitals, the Fermi level, the residual norms and the GDM weights all read `GetDegeneracy()`; atoms have used that with 2l+1.  A molecule's answer is fixed at 1 in one line.
- **Saved states.**  The file knows only "SALC" or "AO" for the blocks (`basis.blocks`).  It must also hold the group, and enough to tell the partner convention.  Old files stay readable by the old route until R8; after R8 they can be carried
  over through the raw functions.
- **Geometry steps** compare the name of the eight-group subgroup before and after a step (`MoleculeGeometryModel.C:44`).  That must become the imposed group.
- **The minimum check** refuses a block that stands for copies, unless the caller says that each block couples only to itself (`FoldedBlocks::SelfPaired`, made for atoms).  Rotations that break the symmetry, such as those between partners, are then not checked.
  The report must say so.  Today's small group sees some of them.
- **Block labels.**  An irrep's key is its row in one of eight tables.  The new key is the group's name, any group, and the irrep's place in a fixed order.

---

## C. The classes and the libraries

### C1. The classes

| Class | Library | Its one job |
|---|---|---|
| `StructureSymmetry` (exists) | qcSymmetry | the group G with its atoms.  A block's own group is again one of these |
| `SymmetryRelatedPoints` (3a) | qcSymmetry | which points a group relates; averages values over them |
| `Mesh` (exists) | qcMesh | points and weights, nothing else.  The mesh of the representatives is a plain `Mesh` |
| `MeshPerGroup` (new, replaces `FoldedMesh`) | the mesh factory (C2) | owns the full mesh and one reduced mesh per different own group |
| the sorted blocks (today `SALCs`) | qcSymmetry | K's work: the columns per block, the number of partners, the own group, one block per star |
| `Representation` (exists; every orbital block is one) | qcSymmetry | what an operation does to the block's matrices: D̄ and F̄ |

**The one question a block asks**: "which points do I need, with my own group?"

```cpp
class MeshPerGroup
{
public:
    MeshPerGroup(std::shared_ptr<const Mesh> full, StructureSymmetryPtr imposed, const std::vector<StructureSymmetryPtr>& ownGroups);
    std::shared_ptr<const Mesh> MeshFor(const StructureSymmetry& own) const;   // equal own groups get the same object
    ...                                                          // and the related points of G, for the final average
};
```

All reduced meshes are made in the constructor, from the list of blocks.  Equal groups are found by comparing the operations (`SameOperations`, in the plan already), not by pointer.  Each set is represented by its lowest point number, which makes the meshes of
nested groups nested.  Fields such as ρ and v then live on the representatives of G only: a block with a smaller own group adds the points of one G set together, weighted by the size of its own sets.

How each kind fills it in:

| | own groups | d | averages |
|---|---|---|---|
| free run | the identity | 1 | none; every point |
| atom | all rotations | 2l+1 | none; one direction |
| molecule, route (i) | G for every block | 1 to 5 | none |
| crystal, sorted by translations (now) | that of k, and of k → −k | 1 | over the own group |
| crystal, K = G (A9) | the same | 1 to 6, doubled where k → −k asks for it | none |

No branch on the kind is left in the samplers.

**Does any class or name here fix "a crystal sorts by translations"?**  I went through them with A9 in hand.  No: `MeshPerGroup` gets the own groups from the blocks and never asks how the blocks were sorted, and `StructureSymmetry`,
`SymmetryRelatedPoints` and `Representation` know no K at all.  Three places would have gone wrong later, and are written down here instead:
- **Two counts, not one.**  "The number of partners" is two numbers: those the block has columns for (d), and those reached by an operation (the star).  An atom has only the first, a crystal today only the second, a crystal with K = G both.
  `GetDegeneracy()` is their product.  So the sorted blocks answer both, by different names; the sampler reads the first.
- **R2's builder takes the matrices, not a group table.**  It may assume neither that they are real nor that M(g)M(h) = M(gh) without a phase (C5).
- **H3 has real columns.**  Right for a molecule without a magnetic field, too narrow for a k block.  The record holds one of several realizations, so columns over Bloch functions can join it as a third one without a change to the others.
  But a name must not claim more than the molecule: see H3.

### C2. The four libraries

User, 2026-12-30: *"Can we use this to decide how the dependency flow of Structure, Symmetry and Mesh libraries should be arranged?"* and, on the arrangement below, *"Yes, give lane B the four-library arrangement as the target."*

![the libraries today and in the target](diagrams/mesh_libraries.svg)

| Library | What it holds | Links (beside qcMath and qcCommon) |
|---|---|---|
| qcSymmetry | groups, irreps, stars, own groups, related points, every average | nothing |
| qcMesh | points and weights, the radial and angular rules, the partition of space among atoms given as numbers | qcAutoDiff |
| qcStructure | atoms and cell; asks qcSymmetry for its group | qcSymmetry, qcState |
| qcMeshFactory (new, `src/MeshFactory`) | the atoms' mesh, and one reduced mesh per different own group | the three above |

qcSymmetry and qcMesh can be built side by side.  Then come qcStructure, qcMeshFactory, qcBasisSet and the rest.  qcBasisSet links the factory because the crystal basis holds a mesh maker, and everything above gets it from there.  What a client holds is an
abstract maker, in a module of its own: it sees no structure and no factory code.

I read the imports of qcMesh and qcStructure, and who uses the modules that move.  **No cycle, and nobody loses anything**: the libraries that link qcStructure without qcMesh either name no mesh (qcSCFAccelerator, qcPseudopotential, qcOrbitals, qcWaveFunction) or get it from qcBasisSet.

**The two leftovers: both can go.**

*1. The group that a set of points forces on a field* (pin 30; `Mesh::Forces`, and the function `Forces(MeshParams, Frame)` in `Recipe.C`).
- Who reads the record on the mesh: **one place in production**, the check that the finished points fit the structure's group (`RequireForcedWithinG`, `Hamiltonian/Internal/TermFactories.C:89`).  `FoldedMesh` copies it, and one test file reads it
  (`VxcProductSpace.C`).
- Who writes it: only the mesh factory, and it writes what the function answers.  So the record tells nothing that the factory does not know.
- **So the factory keeps it.**  `MeshPerGroup` answers `Forces()`, and the check asks that.  The function moves to the factory library too: it is the one question that needs a mesh recipe and a frame together.  `AdmitVxc` in `Model.C`
  goes on asking it before anything is built.
- What is lost: somebody holding a bare `Mesh` can no longer ask.  Nobody does.

*2. `SiteMultipoles`* (the expansion of a field on the mesh in spherical harmonics around each atom).
- It is not only Coulomb code: the multipole fit of the XC potential uses it too (`MultipoleFitSpace`, qcChargeDensity).  It belongs with a mesh that has directions, and **it stays in qcMesh**.
- Only two members know about symmetry, `MakeChannelAction` and `SymmetrizeChannels`: the average of one expansion per atom.  qcSymmetry already averages a vector and a tensor per atom, `SymmetryRelatedAtoms::Average`.  This is the same thing for any l,
  so **it moves there**.  The caller gives its own harmonics, because their order and signs are the caller's.
- The Coulomb solve on one point per set then takes the average as a function, and the related points as plain numbers:

```cpp
// qchem.Mesh.CoulombOperator: no symmetry type in it
std::unique_ptr<CoulombOperator> MakeCoulombOnRepresentatives(std::unique_ptr<CoulombOperator> full, const Mesh& mesh,
                                                              std::vector<size_t> representativeOf, std::function<void(SiteMultipoles::channels_t&)> average);
```

  Its caller is `Hamiltonian/Internal/Imp/TermFactories.C`, which knows both sides already.
- `CoulombOperator` and the radial Poisson solve are Coulomb code in a library of points and weights, true.  But they use only the mesh, so no arrow depends on where they live.  They sit below qcBasisSet for a reason: the fit basis on the mesh points
  answers its own Coulomb integrals with them (`VOneOfN_D2Design.md`, ruling (f)).  I would leave them until the qcBasisSet review.

**One thing that the plain meshes must still carry.**  For forces a mesh answers how its weights change when atoms move (`MeshWeightResponse`).  For a reduced mesh the weight of a point is the sum over its set, and that needs the full mesh and the group.  The
factory installs such an answer on each reduced mesh when it makes it.  The mesh holds it behind an abstract face, as today, and the callers no longer reach for the parent mesh (the XC sampler and the density fit on the mesh points do now).

**Where each file ends up**

| File today | Goes to | In |
|---|---|---|
| `Structure/MeshFactory.C`, `Imp/MeshFactory.C` | qcMeshFactory, split by subject as you asked on 2026-12-28 (built) | M3 |
| `Structure/Lattice_3D/SymmetrizeMesh.C`, `Imp/` | qcMeshFactory: the invariant angular rules.  Its sorting of points goes to qcSymmetry; `Symmetrize` and the `SpaceGroup` overloads, called only by tests, go away | sorting 3a, the rest M3 |
| `Structure/Lattice_3D/Imposition.C`, `Imp/` | stays; has lost `SymmetrySource` and with it the mesh import (built) | M2 |
| `Mesh/Maker.C` | `MeshMaker` and `MeshGeometry` to qcMeshFactory; `SymmetrySource` and `NoSymmetry` replaced by the record with two groups | M2, M3 |
| `Mesh/Recipe.C`, `Imp/` | stays; the function `Forces` to qcMeshFactory (built) | M3 |
| `Mesh/Mesh.C`, `Imp/` | stays; loses `Forces` and `InstallForces` | M4 |
| `Mesh/FoldedMesh.C`, `Internal/FoldedMesh.C` | gone: the averages to qcSymmetry, the reduced mesh to `MeshPerGroup` | averages 3a, the rest M4 |
| `Mesh/SiteMultipoles.C`, `Imp/` | stays; the average to qcSymmetry | M1 |
| `Mesh/CoulombOperator.C`, `Internal/RadialPoissonCoulomb.C`, `Internal/Imp/CoulombOnRepresentatives.C` (was `FoldedCoulomb.C`) | stay; plain numbers instead of a `FoldedMesh` (M1, built) | M1, M4 |
| all other files of qcMesh, qcStructure, qcSymmetry | stay | |
| `MolecularPointGroupSource` (`Calculation/Imp/MoleculeSetup.C`), `InvariantOnly` (`TermFactories.C`) | gone, with `SymmetrySource` | M2 |
| Tests: `BeckeMeshUT`, `MolecularMeshTests`, `SymmetrizeMeshUT`, `SitePartitionUT`, `PointSetUT`, and the mesh parts of `ImpositionUT` and `SymmetrySnapUT` | a new `UTMeshFactory` | M3 |
| `FoldedMeshUT.C` | its claims to the tests of `SymmetryRelatedPoints` and `MeshPerGroup` | 3a, M4 |

**The landings of the moves**, beside R1 to R8:

| | Landing | Arrow that goes | Numbers | Hub |
|---|---|---|---|---|
| M1 | the average of the multipoles into qcSymmetry.  **Built** (ec547e0a1): `SymmetryRelatedAtoms::MakeExpansionAverage` and `MakeCoulombOnRepresentatives` | | last digits at most | none |
| M2 | **Built.**  3b in its new form: a record with two groups, `qcMesh::MeshSymmetry {mesh, density}`, `SymmetrySource` out.  `MeshFactory.C`'s `FoldOrbits` then sorts the points with the density's group, asked again on the maker's own atoms (`At`).  Two things differ from section C4: `WithAllImages` came here from 3c, because the raster's mesh needs the group and no longer has a list; and `WhyChanged` is still there, until R5 takes away the question it answers | | none move | none |
| M3 | **Built.**  The new library, with modules `qchem.MeshFactory`, `qchem.MeshFactory.Maker` and `qchem.MeshFactory.SymmetrizeMesh`.  The files moved as they were; then `Imp/MeshFactory.C` (1480 lines) was split: it keeps the choice of the mesh and the uniform raster (230 lines), and the builds are modules of their own under `Internal/`.  `Symmetrize` and the `SpaceGroup` overloads, which only tests call, are left for 3c | **qcStructure → qcMesh** | none move | none |
| M4 | `FoldedMesh` out, `MeshPerGroup` in, `Forces` off the mesh.  This is the start of R5, or of the crystals' own groups if they come first | **qcMesh → qcSymmetry** | last digits | `Fit_Types` |

M1 to M3 come right after 3a and the chart (decided 2026-12-30).  M1 needs only 3a.  M3 needs M2, because `Imposition.C` in qcStructure could not import a maker that lives above it.  3c is best done after M3, inside the new library.  M4 needs M1 to M3, 3c and the hub ruling.  M1 to M3 and R1 to R4 do not wait for each other.

### C3. Hub changes, each for its own ruling, none in 3a

No hub names `MeshMaker` or `SymmetrySource`, so M1, M2 and M3 change no hub.  The lines below are those of `scripts/hub-interfaces.snapshot`.  They are drafts: not compiled.

**H1. `qchem.BasisSet.Fit_Types`, with M4.**  A fit basis gets plain points.  The report line on the fold moves to the factory, which is the one that folds.

```diff
 export import qchem.Mesh;
-export import qchem.Mesh.Folded;
-export import qchem.Symmetry.Lattice_3D.Fold;
 export import qchem.BasisSet.PointImages;
 namespace qchem::BasisSet {
-    using FitQuadrature = qcMesh::FoldedMesh;
...
     struct FitRecipe_Vxc {
-        const FitQuadrature* quad = nullptr;
+        std::shared_ptr<const qcMesh::Mesh> points = {};
```

A run whose blocks have different own groups makes one such fit basis per different mesh.

**H2. `qchem.BasisSet.IrrepBasisSet`, with the first crystal that uses own groups.**

```diff
     template <class T> class IrrepBasisSet : public virtual IrrepBasisSet_IDs , public virtual Symmetry::Representation<T> {
     public:
         virtual const Symmetry::Symmetry& GetSymmetry() const=0;
         virtual const sym_t & GetSymt () const=0;
+        virtual Symmetry::StructureSymmetryPtr OwnGroup() const=0;
```

**H3. `qchem.BasisSet.IrrepFoldRecord` and `qchem.BasisSet.PairWeights`, with R3.**  The columns of all partners instead of one: the diff is in F8.  Real, as today: the raw functions of a molecule are real.  A crystal's SALCs at k are
complex columns over Bloch functions, which carry the phases themselves.  They will need a template on the scalar, or a member beside these two; that is for their own ruling, and `SALC` stays the name for both.

**H4. `qchem.Symmetry.Representation`, later.**  For k → −k; saves up to a factor 2.

```diff
         virtual mat_t<T> Image (const SymOp& g, const hmat_t<T>& O) const=0;
         virtual mat_t<T> AdjointImage(const SymOp& g, const hmat_t<T>& X) const=0;
+        virtual mat_t<T> ConjugateImage (const SymOp& g, const hmat_t<T>& O) const=0;
+        virtual mat_t<T> AdjointConjugateImage(const SymOp& g, const hmat_t<T>& X) const=0;
```

### C4. What of step 3 survives

| Part | Verdict | Why |
|---|---|---|
| **3a** `SymmetryRelatedPoints`, `RelatedPoints` | **survives, finish it** | needed on either route, and by crystals with 48 operations today |
| 3b: `At`, "the same group on the maker's own atoms" | survives | the maker still owns the geometry |
| 3b: `SameOperations` | survives | `MeshPerGroup` finds equal own groups with it |
| 3b (now M2): the five classes behind `SymmetrySource` become one record | survives, **with other members** | `{group, averagesDensity}` says "one group, used or not".  What the maker needs is two groups: the one the MESH has, and the one the DENSITY is made to have (none in a free run) |
| 3b: `WhyChanged` | **goes** in R5; built in M2, since the check it makes is needed until then | it asks whether the average may be skipped.  With own groups the block says what is needed, and nothing hangs on the answer |
| 3b: the group handed over for a molecule | redone in R5 | today one of the eight, then the whole group |
| 3c: `DirectionsAbout(atom)`, `WithAllImages` | survive, and matter more | the site group is what the directions must fit, for molecules as for crystals (B3) |
| 3c: its tests | widened | add a D₃h and a C₅v site |
| `SymmetryAxes` (built, case 4) | goes in R8 | it holds only operations that change signs along three axes |

**The checks on 3a's draft**, by reading it, before it is built:
- *Any subgroup*: yes.  `RelatedPoints` is a question to a `StructureSymmetry`, and every subgroup is one.  It numbers the operations of that subgroup.
- *One object per own group, several alive at once*: yes.  Each is made separately, holds its own data and shares nothing.
- *Not abelian*: the mean of vectors uses W(kh) = W(k)W(h) in the right order, and takes the mean over the operations that leave the representative in place first.  No step swaps two operations.
- *Not the eight groups*: rotations are full matrices; nothing is read as a sign.
- *Complete*: members × operations that leave the point in place must equal the order of the group, for each set.  This holds for every finite group.

- *The four libraries*: the draft takes points as numbers and names no mesh and no structure.  Until M4, `FoldedMesh` holds one of these objects, so 3a adds no arrow that is not there today.

So the interface stays.  The tests of 3a will run C₃v, T_d and O_h and several of their subgroups on one set of points.  Two functions can be added later without changing it: the own group of a k-point or an irrep, as a new way to pick a
subgroup, and the related points of a subgroup from those of G without a second search.

### C5. Crystals: close the gap, or code around it?

User, 2026-12-30: *"to keep K < G for solids for now, and to list what closing the gap would take" yes and if closing that gap is easier than coding around it ... by all means you are welcome to do so.*  Before that, on 2026-12-17: *"I think we don't
want to implement solid SALC right now (unless you say it is easy)"* (OpenWork §2, "Solid symmetry-adapted blocks").

**Both ways need the same things first**: the own group of each k, one mesh per own group (M4, H1, H2), the directions of 3c, and the star of k.  Both sample the same number of points.  A k point whose own group is the identity gains nothing on
either way; on the cubic meshes counted here every k point has more than that.

| | Code around it (K = translations, then average) | Close it (K = G) |
|---|---|---|
| **Exists** | the matrices of the operations at k, with their phases (`tGPW_IBS::MakeRepMatrix`), in both directions (`Image`, `AdjointImage`).  The average of D over the own group, spin flips included, but only at Γ of a magnetic run (`ProjectSpinPair`, about 20 lines).  The averages of forces, stress and multipoles | the same matrices.  Filling with any degeneracy.  The sums over the star |
| **From R1 to R4** | nothing | R2: the columns.  R3: folding D up and cutting F out, for d partners.  R4: d columns per point in the samplers.  R1 does not matter: a crystal has its operations |
| **Still to build** | D averaged at every k.  F averaged, in each route that samples.  k → −k with conjugated matrices (H4) | the columns for complex matrices, and the rule for k → −k.  A block class over a k block: `SymmetryAdapted_IBS` does this for a molecule in about 680 lines, and a GPW block answers more questions than a molecule's.  The label (k, irrep).  The code that expects ONE block per k: the response, +U, band plots, `SaveBlock` |
| **Forces and stress** | the existing pullbacks take the averaged D: the matrices do not change along a move that keeps the symmetry.  Then the existing averages | the existing pullbacks take D folded up |
| **Restarts** | nothing | the file keeps D of the whole k block, folded up as before.  Reading cuts it into irreps.  So the file does not change |
| **Fill** | nothing | star × d.  Nothing new after R6 |
| **Tests** | D and F averaged = not averaged on the full mesh; flips; −k; the derivative H = dE/dD.  They go when the averages go | the blocks fill the basis; imposed = free; restart; glides at the zone boundary |
| **Hubs** | H4 | `SALCPairWeights` for complex columns; the composite basis set, which must fold the irreps of one k together before the raster code sees them |
| **Size, my estimate** | a few hundred lines, one or two landings | three to five times that, several landings |
| **When it pays** | as soon as M4 and 3c are in | also needs R2 to R4 |
| **If it is forgotten somewhere** | F is wrong by up to 100 %, with no sign of it (A8) | a partner missing in the density shows in the count of electrons; one missing in F does not show either |
| **What it gives besides** | nothing | fills stated per irrep on a cell (refused today), bands named by irrep, exact degeneracies, no mixing of irreps in the optimizer |

What each k point then costs.  Counted for fcc and for diamond, 48 operations, −k not used, in units of today's work at one k point; the last column assumes a basis so large that every irrep occurs in proportion to its size:

| k mesh | k points solved | points sampled, both ways | work for D and F with averages | the same with K = G |
|---|---|---|---|---|
| Γ | 1 | 0.021 | 0.021 | 0.0012 |
| 2×2×2 | 3 | 0.17 | 0.17 | 0.019 to 0.021 |
| 4×4×4 | 8 | 1.3 | 1.3 | 0.42 to 0.43 |
| 6×6×6 | 16 | 4.5 | 4.5 | 1.8 to 1.9 |

The averages themselves cost 2 |G_χ| n / (points sampled) times the sampling, if the matrices are used as dense ones.  For 48 operations and n = 30 that is 0.17 of the sampling on today's largest NaF mesh (16 772 points sampled) and as much as
the sampling on a small one (2 326).  The matrices are mostly zeros, so this can be cut.  The diagonalisations play no part: below 0.6 s in the long solid tests, 4 s in one long cell relaxation.  And beside the first step down, from 1 to 0.02 at Γ, the second one is small for the whole run (E2).

**What stays at K = G**: the star of k, solved once and summed over the related points; the own group of each k and its mesh; the averages of forces, stress, multipoles and gradients; the raster route, which folds D of the whole k block as it does now.
Exchange over four functions does not get faster by itself either: its lever is integrals unique under the group, a separate matter.

**So: is closing easier?**  No.  Coding around it is the smaller job, by a factor of three to five, because half of it exists.  Closing it is the cleaner job: nothing that must be remembered in every sampler, no H4, and three things users can see.
Most of what makes it large (partners in the samplers, in the fold and in the fill) will exist for molecules by R4.

**Recommendation: close it, and do not build the averages.  Decide for good after R2, before the crystals' own groups are coded.**  R2 will have shown on real cases whether the general builder is as simple as I think.  Then:
1. Γ and the points with k = −k first.  There the blocks are real, so nothing new is asked of the scalar, and on 1×1×1 and 2×2×2 meshes those are all the points.
2. The other k points after that, with complex columns.
3. What needs one block per k (response, +U, band plots) gets the whole k block, folded up from the irreps, until its own turn comes.

What would change my mind: if the time of large crystal runs is wanted before R4, the averages give it sooner; or if the block class over a k block cannot stay small.  In both cases the averages are the fallback, built in one place.

**What this asks of R1 and R2 now.**  Yes, R2 should be written differently from a plain extension of `BuildSALCs`.  None of it costs the molecules anything:
1. **It takes the matrices M(g), not a group.**  It averages a matrix over them, finds the irreps from the degenerate levels, compares them by their characters, and turns the copies until their matrices are equal.  No step multiplies two operations, so the phases of glides cancel by
   themselves.  My check of A9 is written this way and treats Γ and the zone boundary alike.
2. **Its scalar is a template parameter**, `double` and `dcmplx`, one body.  Structure and scalar are separate questions in this project.  The complex one is tested in qcSymmetry at once, on a k point of a crystal with glides.
3. **It cannot be `IsotypicDecomposition` as it is.**  That one takes real matrices that form a group, and it finds irreps but not matching partners.  R2 should either grow it or share its clustering, not make a second one.
4. **The answer holds no molecule's label.**  Columns by partner, d, the characters.  Who asks wraps it: a molecule's irrep, or (k, irrep).
5. **M(g) need not be orthogonal.**  With Cartesian d functions it is not, for molecules and crystals alike.  So the average is taken in a metric that the operations keep.
6. **R3's fold up and cut out** (D = Σ (1/d) Σ_m O_m D O_m⁺ and back) goes into a small class of its own with the same template parameter, which `SymmetryAdapted_IBS` uses.  A crystal can then use it without that class.

R1 needs no change.  A crystal has its operations already; what it lacks is the own group of one k, as a new way to pick a subgroup, and that belongs to M4.

---

## D. The tests

### D1. What we have

| Molecule (group) | Tests | What they exercise |
|---|---|---|
| CH₄ (T_d), SF₆, TeF₆ (O_h) | 8 SCF tests in `IntegrationTests/M_DFT.C` | FREE runs: no blocks, no fold.  They test the Coulomb fit, the seed and the energy |
| CH₄ (T_d → C₂v) | `FoldAudit...CH4_LDA` | the only imposed SCF I found on a molecule whose group is neither one of the eight nor linear: energy and matrices, folded against unfolded |
| O₂, N₂ (D∞h → D₂h) | imposed O₂ and N₂ runs, two O₂ fold audits, the folded XC force | energies, a triplet, a force; always through D₂h |
| NH₃ (C₃v → C_s), SF₆ (O_h → D₂h) | `MolecularPointGroupMesh` | the mesh alone.  The NH₃ test asserts that a three-fold axis is REFUSED: it turns round with this work |
| CH₄, BF₃, allene, XeOF₄, SF₆, NH₃ | `M_SALC.C` | the blocks alone, for the small subgroup, in many orientations |
| CH₄, NH₃, benzene, CO₂, C₆₀'s shape | `M_PointGroup.C` | naming the group and finding axes |

So no test runs an SCF with a three-fold or higher axis imposed, none has a block with partners, and none has an imposed force on a molecule beyond the eight groups and the linear ones.

### D2. Proposed molecules

| Molecule | Group | Why this one |
|---|---|---|
| NH₃ | C₃v, 6 | the smallest with d = 2 |
| BF₃ | D₃h, 12 | a site that no Lebedev set fits |
| CH₄ | T_d, 24 | d = 3; C₂v inside T_d, the case that is not normal |
| SF₆ | O_h, 48 | the largest saving of the common groups; the same shape as an fcc crystal |
| C₆H₆ | D₆h, 24 | sites that fit although the group does not.  Long tier, or a fixed density |
| C₂H₂ | D∞h | linear, with a π level; O₂ triplet beside it as the open shell |
| He₁₂ on an icosahedron | I_h, 120 | cheap: no physics in it, only the group, d up to 5.  Fixed geometry, not a minimum |
| CH₄⁺ | T_d | the partly filled degenerate level: imposed and free are different states, and the run says so |
| B(OH)₃ | C₃h | the pair of complex irreps |

### D3. What each test claims

1. **Theory, in qcSymmetry's own unit tests**, for every group above, with s, p and d functions, no SCF: the blocks add up to the basis; density and matrix from the reduced mesh equal the full sums for a random D.
2. **Mesh**: every operation maps it onto itself; the molecule in a random orientation gives the same integral.
3. **SCF, closed shell**: imposed = free, within the run's ε; partners exactly degenerate; the same in a random orientation.
4. **Force**: imposed = free at the same geometry, and equal to the finite difference of the energy.
5. **Most of 3 and 4 on a saved density**, by the rule on fixed-D tests; one full SCF per claim that needs one.

Planted errors that must turn a test red: one partner left out of the sum; G used for a block that only a part of G keeps; the average over the own group left out; the weights not summed over the set; the set's turned copy of
the directions left unturned; a complex pair treated as an ordinary d = 2; a level with d partners filled as if d were 1.

---

## E. The saving

### E1. Counted

Model sets: s, p and d functions on the heavy atoms, s and p on hydrogen and helium.  "Work" is n² × points for the density and matrix on the mesh, in units of N.  The last columns are the sum of n³, for the diagonalisations.

| Molecule | functions | work: free | today, small group | small group + own groups + stars | whole group (i) | n³ today | n³ (i) |
|---|---|---|---|---|---|---|---|
| NH₃ | 29 | 841 | 230 | 230 | 44 | 7859 | 1730 |
| BF₃ | 56 | 3136 | 242 | 242 | 45 | 19136 | 3806 |
| CH₄ | 34 | 1156 | 90 (C₂v) | 45 (C₂v), 12 (D₂) | 8.1 | 4426 | 568 |
| SF₆ | 102 | 10404 | 212 | 35 | 17 | 33534 | 3459 |
| C₆H₆ | 114 | 12996 | 254 | 254 | 48 | 41202 | 7996 |
| CO₂ (as D₈h) | 42 | 1764 | 39 | 20 | 8.0 | 2844 | 1710 |
| He₁₂ | 60 | 3600 | 63 | 21 | 1.5 | 4590 | 186 |

The table of orbital values (memory) shrinks from N × n/|K| to N × n/|G|: a factor 3 for NH₃, BF₃ and benzene, 6 for CH₄ and SF₆.

Crystals, from the own groups alone (samples today / samples needed; 48 rotations, k and −k counted): Γ 48, 2×2×2 18, 3×3×3 14, 4×4×4 11, 6×6×6 7.  For general points; real meshes at Γ reach NaF 44, Si 45, Li 34 (of 48), and MnO 23 of 24, MnO₂ 15.6 of 16.

### E2. What a whole run gains: much less

- **Crystals.**  The XC mesh takes 51 % of the wall time of a NaF Γ run, 33 % of MnO, 28 % of Li k666 and 24 % of MnO₂ + U (nightly log of 2026-12-30, read, not run by me).  So the whole run gains at most a factor 1.3 to 2.
- **Molecules.**  For SF₆ with exact exchange, building the integrals takes 31 s and the whole SCF 2.5 s (`Records/MolecularSymmetryJK.md`): there the gain is nearly nothing, and integrals unique under the group would be the lever.  With a local functional
  and the Coulomb field on the mesh the share is larger; I have not measured it.
- So for molecules the reasons are mostly correctness and the interface: true irreps, exact degeneracies, any molecule.  For crystals it is time and memory.

### E3. How to measure it

The same deck three times: free, the small group, the whole group; serial, on a quiet box.  From the run's own report: points and sets per own group, the time of the orbital tables, of the density and matrix on the mesh, of the diagonalisations, of the whole run,
and the peak memory.  First NH₃, CH₄ and SF₆ with LDA, then NaF Γ and Li k666.

---

## F. The design of R3: Hartree-Fock with the whole group

Lane B, 2027-01-01.  **Approved by the user the same day: *"Yes build R3."***  With it the hub change of F8 and the two recommendations of F12.

### F1. In short

- **Today** a run that imposes symmetry on NH₃ sorts its orbitals by one mirror, and on CH₄ by C₂ᵥ.  The two E levels of NH₃ land in different blocks.  They are equal only as far as the run converged.
- **After R3** a Hartree-Fock run can sort by the molecule's whole group.  The E level is one level with two partners.  One block gives it, and its degeneracy is exact.
- **Nothing changes for a run that does not ask for it.**  The eight groups of today have one partner everywhere, and there the new formulas are the old ones, multiplied by 1.
- **One hub change**, at two places (F8).
- R3 covers Hartree-Fock where each degenerate level is either full or empty, in each spin.  Other runs with the whole group are refused, with the reason.

### F2. The rule, tried in Python

The rule is the one of B4.  A block's density matrix D holds the electrons of all d partners:

    up:    D_raw = Σ_blocks (1/d) Σ_m O_m D O_mᵀ          down:   F_block = (1/d) Σ_m O_mᵀ F_raw O_m

A level with d partners takes d electrons per spin.  I ran this with PySCF's integrals, in a random orientation, with the same solver for the free and the blocked run.  "Free" is one block with every function.

| Molecule | Group | Functions | Blocks (size × partners) | Σ n³, free → whole | Energy, whole − PySCF (Ha) | Iterations, free / whole |
|---|---|---|---|---|---|---|
| NH₃ | C₃ᵥ | 21 | A1 9×1, E 6×2 | 9261 → 945 | 1e-14 | 14 / 14 |
| CH₄ | T_d | 23 | A1 6×1, E 1×2, T2 5×3 | 12167 → 342 | 1e-14 or less | 12 / 12 |
| B(OH)₃ | C₃ₕ | 66 | A′ 18, E′ 32, A″ 6, E″ 10, all ×1 | 287496 → 39816 | 7e-13 | 15 / 15 |
| C₂H₂ | D₈ₕ for D∞ₕ | 34 | 2 of 9×1, 2 of 3×2, 2 of 1×2 | 39304 → 1514 | 1e-13 | 13 / 13 |
| O₂, triplet | D₈ₕ for D∞ₕ | 30 | 2 of 7×1, 2 of 3×2, 2 of 1×2 | 27000 → 742 | 3e-13 | 14 / 14 |
| SF₆ | O_h | 39 | six, up to 6×3 | 59319 → 462 | 2e-12 | 11 / 11 |
| He₁₂ | I_h | 60 | eight, up to 4×5 | 216000 → 186 | 6e-14 | 7 / 7 |

The density matrices agree with PySCF's to 2e-9 or better, which is the convergence of the runs.  The Σ n³ column is the cost of the diagonalisations only.  Building the integrals dominates a run, and R3 does not touch that (E2).

Two more things came out of it:
- **O₂ works.**  B4 says "closed shell" for R3.  The real condition is weaker: every level full or empty **in each spin channel**.  The two π* electrons of the triplet fill one spin-up level of two partners.  So R3 takes polarized runs too.
- **B(OH)₃ must keep one partner.**  Its pairs are one block of double size with equal levels in twos (to 8e-13).  Counted as two partners, the same run converges quietly, 86 Ha too low.

### F3. What changes in the classes

| Class | Library | Change |
|---|---|---|
| `IrrepColumns<T>`, new, module of its own | qcSymmetry | the columns of one block, for all its partners.  It owns the sum and the factor 1/d, in both directions |
| `IrrepBlocks<T>` | qcSymmetry | `Partners(b)` becomes `Columns(b)` and returns an `IrrepColumns<T>` |
| `SortingGroup` | qcSymmetry | takes the molecule's whole group as well as the eight.  The irreps and their names of any group are there since R2, and the exact operations since R1 |
| `SymmetryAdapted_IBS` | qcBasisSet | its one matrix of columns becomes an `IrrepColumns`.  Today the product with that matrix is written in about six places: the density up, the Fock matrix down, the one-electron matrices, the three-centre tables and the two sums for the forces |
| `SymmetryAdaptedBasisSet` | qcBasisSet | hands over every partner; the check that refuses more than one goes |
| `IrrepFoldTransform`, `SALCPairWeights` | qcBasisSet, **hub** | take the same object (F8) |
| `IrrepCD` | qcChargeDensity | the density at a point (F6) |
| `MoleculeSetup`, `MoleculeCalculation` | policy | which groups may be asked for, and what is refused (F5) |

```cpp
//! \brief The functions of one irrep's block: the same combinations once per partner, as columns over the functions they are made of.
template <class T> class IrrepColumns
{
public:
    explicit IrrepColumns(std::vector<mat_t<T>> partners);   // throws for an empty list, and for partners of different shapes
    size_t NumFunctions() const;     //!< of the block: the columns of one partner
    size_t NumUnsorted () const;     //!< the functions they are made of: the rows
    size_t NumPartners () const;
    const mat_t<T>& OfFirstPartner() const;             //!< the block's own functions, for their values at points
    hmat_t<T> Unsorted(const hmat_t<T>& D) const;       //!< the density of a block that holds the electrons of all partners
    hmat_t<T> Block   (const hmat_t<T>& F) const;       //!< a block of an operator: the mean over the partners
};
```

**Why a class and not a list of matrices.**  Two of the errors I planted in Python give the right energy (F7).  With a list, the sum and the factor are written in each of those places, and each could go wrong in that quiet way.  With the class they are written
once and tested once.  Point 6 of C5 asked for this class too, so that a crystal can use it later; that is why it is a template.

**What needs no change**, because it already asks the irrep for its degeneracy: the filling, the Fermi level, the convergence measure [F,D], DIIS, the GDM's capacity, the charge check, and the energy-weighted density of the forces.  Atoms have used all
of these with 2l + 1 partners.  What changes is that the setup lets a molecule's irrep say 2 or 3.

**Forces** come with it: every derivative of a block already goes up to the raw functions through the places listed above.  The report and the level list show a level once, with its degeneracy, as for an atom; the orbital they offer is the first partner's.

### F4. Occupation and stated fills

1. **A level is filled whole.**  An E level takes 4 electrons in an unpolarized run, and 2 per spin in a polarized one.
2. **A partly filled level cannot be "orbital by orbital".**  Hartree-Fock runs do that today: they put an electron into one of the equal orbitals, and the symmetry breaks.  A block with partners has no way to say which partner got the electron.  It can
   only share, and for Hartree-Fock that is a worse state: CH₄⁺ comes out **148 mHa higher** shared than with the electron in one orbital (6-31G*, the T_d geometry).
   So R3 does not decide it silently.  During the iterations a level may be partly filled.  **When the converged state has such a level, the run fails**, names the level, and says what to do: state a smaller group, or impose none.  R6 then makes sharing a
   choice that one can state.
3. **Stated fills.**  `occupations` keeps its meaning: electrons per irrep and spin, over all partners, as "p" holds for an atom.  For NH₃ that is A1 3 up and 3 down, E 2 up and 2 down.  In R3 each count must be a multiple of the partners.  Anything else is refused
   at setup, with the nearest counts that fit.

### F5. What one can ask for, and what is refused

**No new deck key.**  `"subgroup": "C3v"` for NH₃ or `"subgroup": "Td"` for CH₄ states the whole group.  Today these names are refused.  `"imposeSymmetry": true` alone keeps its meaning, the small group, until R8.

- **A linear molecule** is stated as `"Dinfh"` or `"Cinfv"`.  The run takes the turns by 2π/n, with n the smallest even number above 2 l_max of the basis, and reports it.  Then the blocks are exactly those of the infinite group, for these functions.
- **Groups between the two**, such as C₃ᵥ inside T_d, are refused by name: not one of the eight and not the whole group.  Nothing in the classes stands against them.

| Refused with a group outside the eight | Where | Until |
|---|---|---|
| a density functional or a hybrid | setup | R4, R5 |
| a converged level that is partly filled | end of the run | R6 |
| a stated fill that is not whole levels | setup | R6 |
| saving, restarting from, or viewing a saved state | setup for the key that asks for it; a save asked for during the run fails with the reason | R7 |
| geometry steps | setup of the optimisation | R7 |
| the minimum check | on by default, so it is not refused: the row says "not checked" and why.  Asked for by name, it is refused | R7 |
| the static polarizability | the call | R7 |

All of these are policies, so they live in the setup and the facade and write a `policy` row.  The libraries refuse nothing but what they cannot do.

### F6. The density at a point

A block gives the density at a point from its own functions: ρ(r) = φ(r)ᵀ D φ(r).  With partners that is only the first partner's share, counted d times.  For CH₄ it is wrong by up to 33 % of the largest density.  Nothing in the
Hartree-Fock energy uses it, so no energy would show it, but the plots and cubes do.

So in R3 the block sends D up to the raw functions and evaluates there.  The interfaces it needs are there (`IrrepFoldForward`), and no hub changes.  Blocks with one partner keep today's formula.

### F7. Saved states with the blocks of today

- **Old files stay valid, for the runs they are valid for today.**  A file holds the blocks of a small group.  Runs with the small group write and read the same files, unchanged.
- **The names alone cannot tell two groups apart**: C₃ᵥ and D₃ both have A1, A2 and E.  A file says only that its blocks are symmetry blocks (`basis.blocks` = "SALC"), not of which group.  As long as only small groups are saved, their own risk is the known row in `OpenWork.md` §3
  ("A molecule's irrep NAMES depend on its frame").  So R3 refuses to save or read with any other group, and no wrong file can come to exist.
- **In R7** the file also names the group and its axes.  An old file is then read through the raw functions: blocks of the small group → raw density matrix → blocks of the whole group.  Tried on CH₄: a C₂ᵥ state carried over to T_d comes back with an error of 1e-12,
  and its electrons fall on A1 4 and T2 6.

### F8. The hub change

Two hub modules, one change of type.  It replaces H3 of C3, which had a list of matrices there.  Not compiled yet.

```diff
 ### qchem.BasisSet.IrrepFoldRecord
+export import qchem.Symmetry.IrrepColumns;
     class IrrepFoldTransform {
-        static IrrepFoldTransform SALC (const rmat_t& O);
+        static IrrepFoldTransform SALC (const Symmetry::IrrepColumns<double>& columns);
-        const rmat_t& SALC() const;
+        const Symmetry::IrrepColumns<double>& SALC() const;
-        const rmat_t* itsSALC =nullptr;
+        const Symmetry::IrrepColumns<double>* itsSALC =nullptr;

 ### qchem.BasisSet.PairWeights
+export import qchem.Symmetry.IrrepColumns;
     class SALCPairWeights : public PairWeights {
-        SALCPairWeights(const hmat_t<double>& D, const rmat_t& O);
+        SALCPairWeights(const hmat_t<double>& D, const Symmetry::IrrepColumns<double>& columns);
```

**Why.**  This record tells the forces and the energy-weighted density how a block goes up to the raw functions.  It holds one matrix of columns, and a block with partners has d of them.

**Why not without it.**  Passing the first partner alone compiles and gives wrong forces.  Putting the partners side by side in one matrix needs a density matrix d times as large, which the caller does not have.

**Who sees it.**  In production code one class, `SymmetryAdapted_IBS`, makes the record and reads its columns back.  Everyone else asks the record for its weights, and that call stays as it is.  One test compares addresses of the old matrix and changes with it.

`WholeSystemFock_IBS`, which carries the density up and the Fock matrix down, is not a hub and keeps its signatures.

### F9. Which numbers move

| Runs | Move? | Why |
|---|---|---|
| free runs, atoms, crystals | no | they have no such blocks |
| molecules with one of the eight groups, all of today's imposed runs | no, to the last bit | d = 1: a sum of one term, divided by 1 |
| runs that state the whole group | new | today they are refused |

The check on the second line: the full numbers of the landing sweep against those of main, tolerance 1e-10, and the block matrices of water and CH₄ bit for bit.  Any mover is a defect.

Three tests change on purpose.  Two assert the words of a refusal, "not one of the abelian groups": `SortingGroup.AStatedGroupThatTheAtomsDoNotHaveIsRefusedByName`, and `StatedSymmetry.AMoleculeRefusesANonAbelianOrForeignSubgroup`, where
D₄ₕ stays refused for O₂, as a group between the small ones and the whole.  The third is the address test in `M_GeometryDerivatives.C`.  The tests and samples that call `Partners(b)` follow its new name.  For crystals nothing changes: a stated group is still one of the eight.

### F10. Tests and planted errors

**The tests.**  Each SCF claim is made once; the rest is at a fixed density.

1. `IrrepColumns`, without a basis: the two directions are mirror images, Tr(Block(X)·Y) = Tr(X·Unsorted(Y)), **for an X without any symmetry**; and a block of a symmetric matrix is the same for every partner.
2. Each group of D2, on the real basis, for a random density with the symmetry: up and down again gives it back; the Fock matrix in blocks has the levels of the free one, each d times.
3. SCF, whole group = free: NH₃, CH₄, B(OH)₃, C₂H₂, and O₂ as a triplet.  SF₆ and He₁₂ at a fixed density.
4. Force, whole group = free for NH₃ and CH₄, and equal to the finite difference of the energy.
5. The density of CH₄ at 200 points, whole group = free.
6. Stated fills: NH₃ with A1 3/3 and E 2/2 gives the same state; E 1/1 is refused.  CH₄⁺ fails at the end and names T2.
7. One test per refusal of F5.

**The planted errors**, and what I found for them in Python:

| Planted error | Converged energy | What catches it |
|---|---|---|
| up: one partner gets all the electrons | wrong by 0.8 to 1.8 Ha | tests 1 and 3 |
| up: 1/d left out | wrong by 0.3 to 11 Ha, too many electrons | the charge check of the run |
| a level with d partners filled as if d were 1 | wrong by 1 to 3 Ha | test 3 |
| a conjugate pair counted as two partners | wrong by 86 Ha, and it converges | test 3, B(OH)₃ |
| **down: the first partner alone** | **right, to 2e-12** | **only test 1**, with an X without symmetry (error 7 against 5e-15) |
| **down: 1/d left out** | **right, to 2e-12; the levels are d times too large** | tests 1 and 2 |
| the density at a point from the first partner | right | test 5 |
| the energy-weighted density with the first partner | right | test 4 |

The two in bold are the reason for test 1 and for the class in F3: no energy test sees them.  The first of them does no harm in Hartree-Fock.  It would on a mesh (R4): there the mean over the partners is what keeps the matrix the exact derivative of the energy.

### F11. How it would be built

1. `IrrepColumns`, with `SortingGroup` still at its eight groups and the hub change in place.  Nothing can move, and a landing can prove that.
2. The whole group in `SortingGroup`, the setup with its refusals, the density at a point, and the SCF and force tests.

It touches these files of qcBasisSet: `SymmetryAdapted_IBS`, `SymmetryAdaptedBasisSet`, `IrrepFoldRecord` and `PairWeights`.  Not the SCF loop, the accelerators or the mixers.

### F12. Questions for the user (answered: yes to all three)

1. The hub change of F8.
2. Asking for the whole group with `"subgroup": "Td"`, until it becomes the default in R8?  I recommend it: no key is added that R8 would have to take away.
3. A converged level that is partly filled: the run fails, as in F4?  The other way is to share and warn.  I recommend failing, because in Hartree-Fock the shared state is not the one that today's runs give.

### F13. Not checked when the design was written

Nothing here was compiled.  The forces, the GDM with partners in a molecule, and the starting density are read from the code, not run.  The Python runs used DIIS only.

### F14. As built

Built as designed, in the two steps of F11.  What the design did not say or had wrong:

- **Linear molecules carry the names of the infinite group** from the start: Σg+, Πu, Δ, the same for every basis.  The reported turns are by 2π/n with n = 2 l_max + 2, and at least 6.
- **B(OH)₃'s pairs need a flag.**  Its E levels are two equal levels of one block, so each is full or empty by itself and a per-level check sees nothing.  The run counts the electrons of the block, and a stated fill of such an irrep must be even.
- **The symmetric state can be a saddle.**  The O₂ triplet under a pseudopotential converges with D∞h to -31.3099453627 Ha, where PySCF's plain UHF also stops.  A free run goes on to a less symmetric state 0.235 mHa lower, which its minimum check finds.
  With the whole group there is no such check before R7, and the MinimumCheck row of the run says so.
- **Rounded coordinates.**  The whole group is sorted with its exact operations, which may miss an atom by twice the tolerance.
- **Forces came free**, as read from the code: NH₃ and CH₄ equal the free run, and CH₄ the slope of the energy.  GDM runs too.
- **One planted error is quieter than F10 says.**  "Up: one partner gets all the electrons" leaves the energy and the levels right here, because the Fock matrix on the way down is the mean over the partners.  The forces, the density at a point and the two fixed-density tests catch it.
- **The density at a point belongs to the molecule's density class.**  A first version asked every block whose irrep has more than one partner, and a crystal's k block counts its star there.
- Measured: whole group = free run within 1e-8 Ha, and every level within 1e-5 Ha, for NH₃, CH₄, B(OH)₃, C₂H₂ and the O₂ triplet.

---

## What was checked, and how

Small Python models with the real group operations, a random mesh made complete under G, and a random density matrix without any symmetry:

- the seven molecules of E1: density and matrix from the own groups equal the full sums to 1e-10 or better, for each block, normal K or not; for route (i) the matrix agrees to 3e-12 or better, and with one partner alone it is wrong by 40 to 120 %;
- a two-dimensional crystal with 8 operations and 4 k-points: density to 3e-14, matrix to 1e-15;
- when averaging matters: the numbers of A8;
- crystals sorted by the whole space group: the numbers of A9;
- a one-dimensional crystal with inversion: k and −k to 3e-15 (2.6 off without the average); the down density read off the up block to 4e-15.

For C2, the imports and links of qcMesh, qcStructure and the users of the moving modules were read.  Nothing was moved or compiled.

Not checked: anything in our own C++ code; the three cases of k → −k in A9 (that part is the textbook's); the complex pair beyond seeing that it appears as d = 2.

## Decisions

**Decided, 2026-12-30**
- **Route 1, K = G, is the direction for molecules** (the user, after the review).  K smaller than G is unfinished software in both kinds; for crystals it stays for now (A9).
- **The four libraries** are the target (the user).
- **The order** (the user: *"As for ordering of even I will let you and B decide that.  I just want to clarify that this started from refactoring qcSymmetry library.  SO at some point we need to get back to that refactoring and finish it."*):

| | What | Why there |
|---|---|---|
| a | 3a lands | |
| b | The chart of qcSymmetry's modules drawn again, and one line of proposal for each class that sits badly on it.  On the list whatever the chart says: `StructureSymmetry:RelatedPoints` is a partition only because its private constructor needs a friend, and the user prefers modules to partitions for shared helpers | the review starts from it |
| c | M1, M2, M3: the four libraries take their places, no result changes | M2 and M3 also make smaller what the review has to judge |
| d | The review of qcSymmetry and its rounds of refactoring, on the classes that route 1 does not replace | |
| e | R1 and R2, as the last rounds of that refactoring | they rewrite the molecular half (`PointGroup`, `AbelianGroup`, `CharacterTable`, `SALC`, `SymmetryAxes`, the molecule's `Irrep`), which is then reviewed once, in its new form |
| f | The review of qcSymmetry was to close here.  **It stays open** (user 2027-01-01): the symmetry operations first, then the `Irrep` class | |
| g | Feature work: R3 onward, M4, 3c, and the crystals' own groups | their order is settled then |

`SymmetryAxes` is the exception in (e): the molecular mesh needs it until R5, so R1 and R2 do not remove it.

**Open, each when its step comes**
1. (Proposed for R3 in F5: the deck states it, until R8.)  When a molecule's G is not one of the eight: does "impose symmetry" mean the whole group from then on, or must the deck ask for it?  It matters only for open shells (A7).
2. The four hub changes (C3).  H1 decides whether `FoldedMesh` can go.
3. Crystals: K = G, or averages over the own group?  Decided after R2 and before either is coded (C5).  I recommend K = G.
4. The order inside (g).  The crystals' own groups gain the most time.  They need M4 and 3c, and with K = G also R3 and R4.
