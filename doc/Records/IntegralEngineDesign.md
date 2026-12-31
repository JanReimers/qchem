# The Gaussian integral engine as an abstract interface: the approved design

Lane H, 2026-12-30.  Row V-ENGINE-ONCE.  Written from reading the code, before any of it was built or timed.

**APPROVED by the user, 2026-12-30.**  Asked by the controller *"Shall lane H go ahead with this design, including the new member on those two records"*, the user answered:
*""libcint's separate basis classes should no longer be needed." Not sure what you mean by "basis classes". We need a class that implements the integral engine abstract
interface, using libCint.  But yes go ahead."*
- What is built: one class that implements the engine's faces with libcint, and one that implements them with our MnD.
- What goes: the block, fit and set classes under `PG_LibCint`, which exist only because an engine is not an object today.
- What the yes covers (the controller's reading): sections 2-7, and the one new member on `FitRecipe_CD` and on `FitRecipe_Vxc` (section 4).  Any other hub change is a new question.

The user, 2026-12-30: *"The integral engine should be injected as and abstract interface at the higher level (Calculation classes).  All code below that
level should only see the abstract interface."* and *"If the orbtial basis has the integral engine interface pointer/reference, then just pass on that
integral engine interface when creating the fit basis set in Create{CD,Vxc}FitBasisSet."*  The same layer was described on 2026-08-12
(`doc/Records/SphericalLatticePlan.md`, "The second axis") and not built.

## 1. Today

A block IS its evaluator (it inherits it), and the shared code (`Point/IrrepBasisSet.C`) is templated on that evaluator.  So there is no engine object to pass on.
There are three evaluators for two questions: MnD Cartesian, MnD spherical, and libcint in both forms.  libcint therefore needs its own block, fit and set
classes, and a block that meets a partner casts it to its own evaluator class.

## 2. The design

    Calculation            makes ONE engine from the deck's `engine` key
      basis set            holds it; hands it to every block and every fit it creates
        block, fit         the functions (Cartesian or spherical); asks the engine for matrices
          IntegralEngine   <- abstract
            MnD, libcint   the only code that knows how an integral is computed

**The function list** is what a block hands to the engine: for each LMultiplet its range of functions, its contracted radial (centre, exponents, coefficients), its
Cartesian monomials, a matrix S from monomials to functions, and the norms (kept beside S, so that MnD multiplies in its present order).  A Cartesian block's S is
MARKED as the identity, never multiplied (lane S: a dense unit matrix would cost time and could move bits); a spherical one's holds the harmonics.  Almost this record exists already (`HermiteDensity::Functions`); it moves to a neutral module.  The engine reads both partners as lists, so nothing is cast to an engine's class.

**The faces.**  Not one wide class: each group is its own small abstract face, and an engine inherits the ones it can do.  All derive from a data-free base `IntegralEngine`
(`Name()`), which is what the Calculation level and the sets pass around.  Every method is one whole matrix or table, so there is one virtual call per matrix.
`a`, `b` are orbital lists, `f`, `g` fit lists.

| face | methods | who asks for it |
|---|---|---|
| `OneElectronIntegrals` | `Overlap(a)`, `Kinetic(a)`, `Nuclear(a, structure)` | every block (a fit block for its overlap) |
| `CoulombFitIntegrals` | `Coulomb2C(f)`, `Coulomb2C(f, g)`, `Overlap3C(a, f)`, `Coulomb3C(a, f)`, `MaxCoulombL()` | orbital block with any fit; fit block; the fit generator |
| `FourCentreIntegrals` | `Quartets(a)` (the unique ones; J and K both read it), `Direct(a, b)`, `Exchange(a, b)`, `Coulomb4C(a, columns)` (ACBN0) | orbital block |
| `PseudopotentialIntegrals` | `GaussianField(a, fields)`, `GaussianCharges(a, charges)`, `OverlapWith(a, gaussians)`: whole lists of centred Gaussians | orbital block |
| `PointCoulombIntegrals` | `PointCoulomb(a, points)` -> `PairProjection` | the analytic delta Coulomb |
| `...Gradients`, one beside each of the first four | the pullback of each method above it | the force terms |

**What an engine can do is which faces it has.**  A client asks by a cast from the abstract base to the abstract face, which fails by name (`RequireFace`), and the setup asks the
same question before it builds anything.  libcint has the first three faces at first; no method exists only to refuse.  The block's own public queries
(`CanPullback...`, `CanMakePointCoulomb`), which are hub methods and stay, answer from the engine's faces.

Two costs, both small.  Gradients are split per group, because an engine will gain them one group at a time (libcint's 1-electron before its pseudopotential).  And a face says
nothing about the DATA it is given: whether a pseudopotential has a closed Gaussian form stays a question to the field, as today (`CanAssembleField`).

The parent's primitive store (MnD's table of pair data) is passed with the list; libcint ignores it.  The fit's own primitives
keep going to a scratch store that dies with the fill.  `PointCoulomb` returns a closure that computes later, so it
holds the list and the engine by shared handle, where today it holds a bare pointer to the block.

**Spherical order is part of the contract.**  The list's S says which function is which; an engine must deliver that order, sign and norm.  MnD applies S itself.  libcint
uses its native spherical integrals when its harmonics are ours up to order and sign.  It checks that once per l, and otherwise integrates monomials and applies S.
Consequences: the two engines' matrices can be compared element by element; a Cartesian fit beside spherical orbitals is no special case; and the refusal
"libcint spherical with imposed symmetry" loses its reason.

**Not in the engine**, because they are not two-way choices: values of functions at points; charges of fit functions; norms (a closed form; today they come from an MnD overlap
at construction, `PGData.C:29`, and keep that value); and the exact Hartree energy
through Hermite Gaussians, a separate algorithm that already takes the function list.

## 3. Who makes it, who holds it

- `MakeIntegralEngine(Engine)` is called once, in the molecule's setup.  The enum is seen by the deck reader and this function only.
- `Factory` / `FactoryFromFile` take the engine object instead of the enum.  The set keeps a shared handle and gives it to each block.
- `CreateCDFitBasisSet` and `CreateVxcFitBasisSet` build their fit **with the set's own engine**, for every fit: read from a file, generated, or any later kind.  A fit on
  another engine than its orbitals cannot be written.  Their signatures do not change.  A symmetry-adapted set forwards to its raw set, as today.
- `CoulombFitFromFile(engine, ...)` leaves the public factory.  `ProvidesDFTIntegrals` and `CoulombIntegralLMax` become questions to the engine object
  (does it have `CoulombFitIntegrals`, and its `MaxCoulombL()`).

**What goes away**: the block, fit and set classes under `PG_LibCint` (libcint itself becomes one engine class); `PG_Spherical::CartesianEFit_IBS`; the evaluator template arguments and concepts; the casts to an evaluator; the
`kMnD` branches (they become MnD's answers).  `PG_Cart` and `PG_Spherical` stay, as the two families of functions.

**The generator** moves out of `PG_Cart` to a neutral module.  Its only integrals are (P|Q) between products on one centre, which is `Coulomb2C`, so it uses the run's
engine like everything else.  It keeps or drops a function at a threshold, so two engines that differ in the last digit could in a rare case pick different sets.  A test
compares the two engines' sets on the fifteen molecules of the loose-epsilon study.  A difference would be a defect of the generator's threshold, and is fixed there.

## 4. Which functions a fit has (separate from the engine)

The recipe should say this, for both fits and for any set, as data: a named fit file, or "generated" with its numbers; exactly one.  Today `FitRecipe_CD` has only the second, and the
Gaussian sets read A1_coul or A1_exch by themselves when nothing is stated: a choice hidden in a library.  Then an empty recipe THROWS in the Gaussian sets, and
the unit tests that pass `{}` name their file.  **This is a HUB CHANGE** (`Fit_Types`: one member on each recipe).  Steps 1-4 do not need it; step 5 does.

## 5. Hub changes

- The engine itself: **none**.  No tier-1 face gains, loses or changes a method.
- Section 4: one member on `FitRecipe_CD` and one on `FitRecipe_Vxc`.  Approved 2026-12-30; the commit that updates the hub snapshot (step 5) cites it.

## 6. Speed

The MnD loops and kernels move into the engine unchanged; they are still compiled together, so the inner loops still inline.  The new cost is one virtual call and one
function list per matrix.  Where I expect trouble, if any: a kernel that loses inlining when it changes files, and the spherical fit path, whose Cartesian special case disappears.

Lane S (2026-12-30) confirms that one call with both whole lists is enough for its 3- and 4-centre work, and expects no signature change there.  How to measure, on its advice:
- **user-space instructions, one thread**: the 3-centre fill and the whole run, on lane S's H2O, CH4 and TeF6 decks with the generated fit.  They repeat to 0.2% there;
- added by me: one spherical deck, one all-electron Hartree-Fock molecule (the 4-centre fill, whose scatter is not measured yet), the pseudopotential matrices, one force
  evaluation, and one comparison at 4 threads;
- one confirmation in cycles, with the two programs run alternately, because instructions do not show cache misses.  Cycles scattered by 20-70% on the shared box, so this needs quiet;
- **the rule: a step that raises any of these instruction counts by more than 1% does not land until it is explained and fixed.**

## 7. Steps

Each lands alone, green, with MnD numbers unchanged (the loops keep their order, so I expect bit-identical energies; `anchordiff` decides).

1. The neutral function list, filled by both families.  No integral changes hands.
2. The base, the first two faces and the MnD engine for them; the blocks hold the engine.
3. The other faces.  The templates and casts go.
4. The libcint engine, from the evaluator whose new integrals step 1 of the libcint job is testing now.  Element-by-element tests of both engines, one test body for both.  The
   `PG_LibCint` classes go; Hartree-Fock on libcint runs through the engine.
5. The Calculation level makes the engine once; the set makes every fit; the recipe of section 4.  Density-functional runs on libcint open, each with a run on both
   engines that must agree.
6. Later: libcint's pseudopotential integrals, then its gradients, then its speed.

Steps 1-3 touch the files lane S works in, so step 1 starts when lane S's parity skip is on main.

## 8. Scope: molecules first

The lattice code inherits the MnD evaluator (`PG_Cart::Orbital_IBS` is one, for `LatticeSum1E`, the collocation and the periodic gradients).  It stays so.  Solids are built with the
MnD engine and nothing else, and the setup says so.  What solids need later:
- overlap, kinetic and centred-Gaussian matrices between a block and its shifted copy, as LMultiplet pairs over a LIST of lattice offsets, and their pullbacks with the virial;
- the image screens and bounds, which need only exponents and norms: they can read the function list and belong to no engine;
- collocation and its adjoint: their own kernels on rasters.  Not an engine question.

Atoms (radial sets) have their own evaluators and are outside this design.
