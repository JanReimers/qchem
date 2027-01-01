# What the clients do with an irrep and its numbers (survey, 2027-01-01)

Evidence for the row V-IRREP-LABELS (`doc/OOD-SOLID-Cleanup.md`).  Read from the code at ca5a86597 (branch `lane-b-symmetry-mesh`, before R3); counts are of production source, without
tests and samples.  The user's question (2027-01-01): is `Irrep`, a spatial label plus a spin, the wrong class; can its quantum numbers stay inside; and if not, how are they given out?

## 1. `Irrep` is space and spin, and a Dirac atom has to pretend

- `struct Irrep {Spin ms; sym_t sym;}`: the key of a block of orbitals.  Its dimension is the label's times 2 for `Spin::None`, times 1 for `Up` and `Down`.
- So a relativistic label has to answer with HALF its dimension.  `Ωκ::GetDegeneracy()` is j+1/2, "the degeneracy of one spin state", where the level holds 2j+1.  The label with listed m_j
  (`Ωκmj`) answers with their number, not halved: two conventions side by side.
- `AtomDirac_EC` fills `Irrep(Spin::Up, κ)` and `Irrep(Spin::Down, κ)`.  For a spinor these are the two halves of a level, not spins.  One electron in 2p½ is "up".
- `Symmetry::CarriesSpin()` was written for this.  No production code asks it.
- `Spin::None` has two meanings: both spins share the orbitals (capacity 2), and the matrix does not depend on spin (`CacheSpin`, `GetIrrep(Spin::None)`).  `SpatialIrrep` exists because of it.
- The capacity `ms==None ? 2 : 1` is written by hand in three more places (`SolidCalculation.C` twice, `StateView.C`).
- About 50 lines read `.ms`.  They choose the density or the potential of a channel, count electrons, or save and print the key.

The abstract class that is called `Symmetry` today is in truth the label of an irrep.  Of its questions, dimension, realness, name and order belong to an irrep.  `GetPrincipleOffset` (for
printing "2p"), `GetWeight` (a k point's share of the mesh) and `MergeAcrossIrreps` (equal levels at two k points are one) are bookkeeping of the clients.

## 2. Who reads a number out of a label

27 lines outside qcSymmetry:

| where | lines | what for |
|---|---|---|
| the atom's radial functions (`BasisSet/Radial`) | 12 | l, κ and the lists of m_l or m_j, read once, while the object is built |
| k-point bases, the response, two places of a solid's run | 10 | the wave vector: phases, plane waves, band plots, saved states |
| an atom's run | 5 | l and m_l of a level: to draw it, to pick the pseudo-atom's orbital |

Inside the evaluators l is then everywhere, but it is the evaluator's own number.  It has two uses, and they part cleanly:

1. **The radial function.**  l is the power of r in r^l exp(-a r²), and the l(l+1)/r² of the kinetic energy.  κ enters the small component through (l+1+κ)/r.  None of this is group theory.
2. **The angular factors of the repulsion.**  `NR_Angular` and `RKB_Angular` turn the pair (l, {m_l}), (l', {m_l'}), or (κ, {m_j}), (κ', {m_j'}), into the coefficients A_k of the direct and the
   exchange integrals, by 3j symbols.  They know nothing of a radial function, and the modules under them (`Wigner3j`, `RelWigner3j`, `AngularIntegrals`, `RelAngularIntegrals`) import only
   constants, factorials and the label's own statics.  This is the coupling of two irreps of the rotations, and it is the only reader of m_l and m_j in the evaluators.

A molecule has split the two already: `LMultipletRep`, in qcSymmetry, is the angular half of a Gaussian (how the 2l+1 or the Cartesian components rotate), and the exponents stay with the basis.

## 3. Molecules have no such numbers

`Molecule::Irrep` has a name ("B1g"), the row of the table, and its number of partners.  The row is a place in a list, not a physical number.  Exceptions: Λ with g or u in a linear molecule, and m
modulo n in a group with one axis.  `SortingGroup` uses both to make the names, and no client asks.

## 4. Two things are called a product

| | the factors | the result | where it occurs |
|---|---|---|---|
| **of two groups** | irreps of two groups that act on different things | one irrep; the dimensions multiply | space and spin without relativity; the three directions of a lattice; inversion added to a point group (g, u) |
| **of two irreps of one group** | both of the same group | falls apart into a sum | selection rules (`SelectionRule`: k and q give k+q); the A_k above (l and l' give k); l and spin ½ give j = l±½, the Dirac labels |

The three directions are a product only for the translations.  Once rotations join, k points are grouped into stars and no direction stands alone.  No client asks for one component of k.
