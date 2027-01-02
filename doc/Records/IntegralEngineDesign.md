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

    Calculation            chooses the engine from the deck's `engine` key and checks that it has what the run needs
      basis set            holds the record of handles; hands every block and every fit its own
        block, fit         the functions (Cartesian or spherical); asks its handles for matrices
          one face for each group of integrals   <- abstract
            MnD, libcint   the only code that knows how an integral is computed

**The function list** is what a block hands to the engine: the basis's `ExponentSetTable` (section 2a), and for each LMultiplet its range of functions, its set, its contracted radial, its
Cartesian monomials, a matrix S from monomials to functions, and the norms (kept beside S, so that MnD multiplies in its present order).  A Cartesian block's S is
MARKED as the identity, never multiplied (lane S: a dense unit matrix would cost time and could move bits); a spherical one's holds the harmonics.  Almost this record exists already (`HermiteDensity::Functions`); it moves to a neutral module.  The engine reads both partners as lists, so nothing is cast to an engine's class.

**The faces.**  Not one wide class: each group is its own small abstract face, and an engine inherits the ones it can do.  All derive from a data-free base `IntegralEngine`
(`Name()`), which only reports read.  Every method is one whole matrix or table, so there is one virtual call per matrix.
`a`, `b` are orbital lists, `f`, `g` fit lists.

| face | methods | who asks for it |
|---|---|---|
| `OneElectronIntegrals` | `Overlap(a)`, `Kinetic(a)`, `Nuclear(a, structure)` | every block (a fit block for its overlap) |
| `TwoCentreIntegrals` | `Coulomb2C(f)`, `Coulomb2C(f, g)`, `MaxL()` | fit block |
| `ThreeCentreIntegrals` | `Overlap3C(a, f)`, `Coulomb3C(a, f)`, `MaxL()` | orbital block, with any fit |
| `FourCentreIntegrals` | `Quartets(a)` (the unique ones; J and K both read it), `Direct(a, b)`, `Exchange(a, b)`, `Coulomb4C(a, columns)` (ACBN0) | orbital block |
| `PseudopotentialIntegrals` | `GaussianField(a, fields)`, `GaussianCharges(a, charges)`, `OverlapWith(a, gaussians)`: whole lists of centred Gaussians | orbital block |
| `PointCoulombIntegrals` | `PointCoulomb(a, points)` -> `PairProjection` | the analytic delta Coulomb |
| `...Gradients`, one beside each of the first five | the pullback of each method above it | the force terms |

**A client is given a handle to each face it uses** (changed 2026-12-31; until then it held the engine and asked for a face by a cast).  The user: *"We can also split out 3 and 4 index
integrals as well.  Clients only see what they need to see.  The big question is how to cleanly distribute all these different faces for one instance?  Or can we just make multiple
instances because they carry no state?"*, and to the controller's proposal of a record of typed handles: *"Yes if we can easily do it so that dynamic casting is avoided then that is
preferred.  Yes mixing engines is also good.  Please proceed."*
- The record is `IntegralHandles`: one `shared_ptr<const Face>` for each face.  `HandlesOf(engine)` fills it from the engine's type when the code is compiled; a face the engine does not
  have stays null.  Nothing is cast.
- The orbital set holds the whole record, because it makes the fits.  Its blocks' classes take only their own two handles (integrals and gradients).  A fit takes `FitIntegrals`: one-electron,
  2-centre and its gradient.
- The orbital block owns the 3-centre handle: the table belongs to its pairs, and the fit is an argument.
- The highest l is a question to each of the two faces a fit function meets.  The record gives the lower one (`MaxCoulombFitL()`), which the generator and the setup use.
- A missing group is refused at setup, by name and with what needs it (policy `IntegralEngines`).  A null handle that is used anyway throws, naming the group.  No method exists only to refuse.
- The block's own public queries (`CanPullback...`, `CanPointCoulomb`) are hub methods and stay.  They answer from the handles.

**Several engines in one record are allowed.**  The user, 2026-12-31: *"More specifically: the *ability* to mix engines is good."*  The controller's reading: handles may point to different
engines and no client can tell, but nothing in the code picks a mix by itself.  A run uses the engine it states, or the default, for every group; if that engine lacks a group, the setup
refuses.  A user may state a mix.  Whether a policy should ever choose one by measured speed is a later question for the user.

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

## 2a. Shared exponents (added 2026-12-30)

The user, 2026-12-30: *"If I recall the hard part was taking advantage of shared exponents between contractions or various angular momenta."*  An ExponentSet is one exponent list on one
centre, shared by several contractions of any l.  Whatever depends only on exponents and centres need be computed once per set.

**The target (user, 2026-12-30):** *"A reasonable initial target is just support the degree of sharing libCint is set up to support.  That seems to accepted in the qchem community."*
libcint's interface shares several contractions of ONE l on one exponent list, on every slot, and nothing across l (its source, below).  So:
- the libcint engine does this from its first version: one entry per one-l group, not one per contraction;
- MnD loses nothing it shares today;
- sharing across l is not in this job.  The table still travels with the list: the groups come from it, and the later step stays possible.
Three rows of the MnD column below were under that level: nuclear, 2-centre Coulomb, and the pseudopotential fields.  The target covers both engines (the controller's reading,
2026-12-30), so they are in scope, but only where they cost something: steps 2 and 3 move them unchanged, then step 3a measures them and the ones that matter are raised.

**The list carries the sets.**  The function list holds the basis's `ExponentSetTable` (`qchem.BasisSet.Gaussian.ExponentSets`, which imports no engine).  Each contraction names its set and
brings its own coefficients, monomials and S; the exponents and the centre are the SET's.  The table is built once, from the basis as flattened, orbital and fit alike, and no engine looks for
sharing itself.  Two gaps to close in step 1:
- the table must also answer a set's centre (today it uses it while building and drops it);
- the spherical family has no table: it finds its groups by comparing primitives (`SphData::BuildLMultiplets`).  It gets one, and that comparison goes.

**What is shared, in a molecule** (read from the code; "one l" = between consecutive contractions of one l on one set):

| methods | MnD before step 3a | libcint today | libcint after step 4 |
|---|---|---|---|
| overlap, kinetic | one l: the primitive pair's data, by a store lookup per component pair | nothing | one l |
| nuclear | one l: the pair's data only.  The R table is rebuilt for every component pair, on every nucleus | nothing | one l |
| 2-centre Coulomb | nothing: one contraction pair at a time | nothing | one l |
| 3-centre Coulomb | one l: everything up to the contraction, on all three slots | nothing | one l |
| 3-centre overlap | one l, the same | nothing | one l |
| 4-centre | one l, the same, on all four slots | nothing | one l |
| pseudopotential fields | nothing: spherical works by contraction pair, Cartesian by component pair | not there | one l (step 6) |
| point Coulomb | one l | not there | not planned |
| gradients | nothing: one contraction pair, triple or quartet at a time | nothing | one l (step 6) |

- **Between different l nothing is shared, in any row.**  Not in the primitive caches either: their key contains l, because an R table built to a higher order differs in its last bits
  (`PrimitiveStore::KeyOf`).  One exception: an SP block read as one contraction (one coefficient list for s and p) is computed at once by MnD.
- Whole sets across l are used today only outside this list: values at points, and the solids' kernels (the GPW pair walk, the short-range local field `Overlap3CSetBlock`).
- "Consecutive" matters.  The generated fit is therefore placed in order of l; in the Cholesky's own order the 3-centre kernel took 1.6 to 3.1 times the instructions
  (lane S, `ThreeCentreFitCost.md`, on its branch).
- The steps move MnD's loops unchanged, so its column improves only through step 3a.  They must not make it worse.

**The fit side.**  Where an atom's orbitals sit on one exponent list (every MOLOPT element lane S counted), all functions of its generated fit, of every l, do too: one set per atom.
So the fit is where sharing across l has the most to share.  The table says so to the engine.

**Room for blocks across l later, with no change of signature.**  Such a block takes a whole set pair and writes functions that are not neighbours.  The faces allow it because:
- a call gets both whole lists and their tables, so the engine cuts its own tasks: by contraction, by one-l group, or by set;
- a call returns a whole matrix, or a table indexed by function, so the order of the work never shows;
- the one place where the order shows today is the quartet store, whose layout is one-l group by group.  Its layout becomes private to the record that `Quartets` returns, and clients read it
  only by function indices.
The sums are then done in another order, so numbers would move by roundoff; that later job needs its own `anchordiff`, not bit identity.

**What libcint supports** (read from its source, version c72d30662; paths in its own tree):
- *One l, every slot.*  A basis entry has a number of primitives (`NPRIM_OF`), a number of contractions (`NCTR_OF`) and a matrix of coefficients over one exponent list
  (`doc/program_ref.txt`, the `bas` slots 2, 3, 5, 6), up to 64 of each (`NPRIM_MAX`, `NCTR_MAX`, `include/cint.h.in:128`).  All the integrals we use read it for each slot: 1-electron
  `src/g1e.c:31`, 2-centre `src/g2c2e.c:31`, 3-centre overlap `src/g3c1e.c:30`, 3-centre Coulomb `src/g3c2e.c:38`, 4-centre `src/g2e.c:39`.  The primitive integral is computed once and
  contracted slot by slot (`src/cint3c2e.c:160`).
- *Us:* one entry per one-l group since step 4 (`LibCint_Engine`); a group longer than 64 is split.  Before, one contraction per entry, so nothing was shared.
- *Across l: nothing.*  An entry has ONE angular momentum (`ANG_OF`, `include/cint.h.in:60`; `src/g3c2e.c:34`).
- *The optimizer* is an optional argument that we do not pass today.  It keeps no pair data when the entries hold more than 2048 primitives in total (`MAX_PGTO_FOR_PAIRDATA`).  Repeating a list for every contraction reaches that
  sooner; one entry per group reaches it later.  It holds that data per pair of entries (`src/optimizer.c:344`), so entries of different l on one list get their own copies.

**Is sharing across l worth a later job?**  Probably, for the ORBITAL slots of the 3-centre Coulomb kernel.  Lane S's estimate (2026-12-30, operation counts times measured cycles per operation; nothing
was built or run), MOLOPT orbitals with the generated ε 1e-5 fit, cost of the kernel relative to the one that already has lane S's parity skip:

| whole sets on | H2O | CH4 | TeF6 |
|---|---|---|---|
| the fit slot only | 0.84 | 0.83 | 0.87 |
| the two orbital slots only | 0.60 | 0.59 | 0.58 |
| all three slots | 0.55 | 0.52 | 0.55 |

- Why the orbital slots: the R table and the fit side's sum are then done once per primitive triple, not once per pair of orbital l.  The fit slot shares widely but saves little on its own.
- How far to trust it: read "all three" as 0.45-0.65.  The method came within 7% on these molecules for the parity skip, and was 23% off on one looser fit set.  It leaves out the summing
  into contractions and extra memory traffic.
- The whole run: roughly 17-21% fewer instructions with that fit, less with a looser or hand-made one.
- It needs s, p and d on ONE list, as MOLOPT has.  A basis with separate lists per l gains nothing on the orbital slots.
- 4-centre: lane S has no estimate.  Lane H's cycle counts of 2026-11-11 (`PerformanceRowEvidence.md`) bound the gain at 8% on MOLOPT and at 1.2-1.5 times on an uncontracted set
  shared across l.  They predate the one-l groups, which raised the share of the R tables, so they need repeating.
- Before such a job: lane S's parity skip measured in cycles (running), a throw-away kernel for one centre triple timed both ways, and for the 4-centre kernel counts and a profile.
- What it would change: an R table's low orders differ at about 1e-14 when it is built to a higher order (small arguments only), so numbers move by roundoff, and the primitive store's
  "exact bits" promise no longer holds across l.  That needs its own test.  Lane S read this from the code; it is not tested.

It is not part of steps 1-6; it is an unscheduled row in `doc/OpenWork.md` §4 ("Sharing primitive work across l").

## 3. Who makes it, who holds it

- The record is made once, in the molecule's setup (step 5).  The enum is then seen by the deck reader and that one function only.
- `Factory` / `FactoryFromFile` take the record.  A second form of each takes the enum and makes a record for that one basis: a basis outside a run (tests, probes, the solid's cell basis).
- `CreateCDFitBasisSet` and `CreateVxcFitBasisSet` build their fit **with the set's own engine**, for every fit: read from a file, generated, or any later kind.  A fit on
  another engine than its orbitals cannot be written.  Their signatures do not change.  A symmetry-adapted set forwards to its raw set, as today.
- `CoulombFitFromFile(engine, ...)` has left the public factory; so have `IntegralsProvided` and `CoulombIntegralLMax`, which are the record's `Engines()` and `MaxCoulombFitL()`.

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
- Section 4: one member, `fitFile`, on `FitRecipe_CD` and one on `FitRecipe_Vxc`.  Approved 2026-12-30; the commit that updates the hub snapshot (step 5) cites it.
- Found in step 5: `XCRoute::auxBasis`, the partner of `CoulombRoute::auxBasis`.  A molecule's Vxc fit is made by the Hamiltonian's term factory, so the name the setup chose must reach it.  Approved 2026-12-31 (user: *"Yes, add it"*).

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

Each lands alone, green, with MnD numbers unchanged except in 3a (the loops keep their order, so I expect bit-identical energies; `anchordiff` decides).

1. The neutral function list with its `ExponentSetTable` and an offset (section 8), filled by both families.  No integral changes hands.
   **BUILT 2026-12-31** (branch `lane-h-engine-step1`): `qchem.BasisSet.Gaussian.FunctionList`, tests `M_FunctionList.C`.
   - It is plain data.  MnD can make its radials from it: the primitive store finds an entry by the primitive's content, so a radial made again meets the same entries.
   - A Cartesian SP contraction stays ONE entry with monomials of two degrees; the spherical form of it is two entries.  libcint wants one l per entry, so its engine cuts the first kind.
   - The coefficients include the primitives' norms, as `GaussianRF::GetCoeffs` gives them.  To make a radial from them, step 2 needs a constructor that does not normalize again.
   - `HermiteDensity` is its first client.  Until then it took a contraction's l from its first function, so an SP or SPD contraction in a Cartesian basis lost its p and d parts
     (H2O on `A2_coul`: 53.4 instead of 81.3 for a random D).  What that touched: `OpenWork_History5.md`, last section.
2. The base, the first two faces and the MnD engine for them; the blocks hold the engine.
   **BUILT 2026-12-31** (branch `lane-h-engine-step2`): `qchem.BasisSet.Gaussian.IntegralEngine` (the faces), `qchem.BasisSet.Gaussian.MnD_Engine`, tests `M_IntegralEngine.C`.
   - The engine makes a light evaluator from each list, once per call, and runs the old loops on it.  All lists Cartesian: the Cartesian kernels.  Any list spherical: the
     transforming kernels for all of them.  So any mix of the two kinds is taken, and a shifted list is integrated where it sits.
   - A block shows its functions, its engine and its parent's pair table through one small face, `EngineBlock`.  That face is all a fit needs to be paired with an orbital block.
   - `CartesianEFit_IBS` is gone: spherical orbitals get the generated Cartesian fit itself.  Its `Repulsion()` had to be routed around the spherical loops by hand; now the lists decide.
   - The geometry pullbacks and the 4-centre integrals still use the evaluator (step 3), the libcint blocks still deliver their own matrices (step 4).
   - User instructions, one thread, against the commit before: H2O, CH4 and TeF6 with the generated fit 0.0, 0.0, -0.1 %; H2O spherical -0.2 %; CH4 and H2O Hartree-Fock 0.0 %; the force test 0.0 %.
     Energies the same in every printed digit; no fast-tier test moved by more than 1e-10 Ha.
3. The other faces.  The templates and casts go.
   **BUILT 2026-12-31** (branch `lane-h-engine-step3`): the faces for 4 centres, pseudopotentials and point charges, and a `...Gradients` face beside each of the first four groups.
   - `UniqueQuartets` is a class of its own, with a private layout.  A block asks for it once and makes both tables from it, as before.
   - A gradient face answers `CanDifferentiate(list)`.  Ours says yes to Cartesian lists only, so spherical forces are refused as before.  Methods return plain vectors; the block makes the `Outcome`.
   - The blocks' shared classes have no template argument and no cast to an evaluator; their bodies are in `Point/Imp/IrrepBasisSet.C`.
   - The pseudopotential's field goes over in two calls, Gaussians and then charges, so its sum is ordered differently: roundoff.
   - The libcint blocks forward to their own evaluator until step 4.
   - Solids reach these faces in one place: `Coulomb4C`, for the U of ACBN0.  Their pseudopotentials go through `LatticeSum1E` (section 8).
   - User instructions, one thread, against step 2 (generated fit unless named): H2O +0.2 %, CH4 -1.4 %, TeF6 -0.4 %, H2O spherical -0.4 %, H2O with the delta fit 0.0 %; Hartree-Fock CH4 -0.5 %, H2O
     -0.1 %; the force test 0.0 %.  The first version cost CH4 Hartree-Fock +2.7 %: it looked a stored block up once per number.  Now it does so once per four contractions.
   **3a.** Measure what part of a whole run nuclear attraction, the 2-centre Coulomb integrals and the pseudopotential fields each take, on the decks of section 6.  The numbers go to the
   controller; the ones that matter get the one-l sharing of section 2a, the 2-centre integrals first.  That re-orders sums, so numbers may move by roundoff.
   **Measured 2026-12-31**, inclusive share of a whole run's user instructions, one thread (`perf`, a sample every 2e7 instructions):

   | run | 3-centre Coulomb | 2-centre Coulomb | field: Gaussians | field: charges | nuclear | 4-centre |
   |---|---|---|---|---|---|---|
   | H2O, generated fit | 37.6 % | **32.7 %** | 4.0 % | 2.1 % | - | - |
   | CH4, generated fit | 45.2 % | **30.5 %** | 4.7 % | 2.4 % | - | - |
   | TeF6, generated fit | 40.7 % | **21.8 %** | **9.4 %** | **5.7 %** | - | - |
   | H2O spherical, generated fit | 37.2 % | **32.4 %** | 0.3 % | 0.3 % | - | - |
   | CH4 Hartree-Fock, all electrons | - | - | - | - | 0.4 % | 57.3 % |

   So the 2-centre integrals and the Cartesian pseudopotential field matter; nuclear attraction does not.
   **Raised 2026-12-31** (branch `lane-h-one-l-sharing`):
   - 2-centre Coulomb, Cartesian and spherical: a pair of one-l groups at a time.  Each pair of primitives is integrated once for all contraction pairs, then contracted on one side at a time.
     Threads share out pairs of groups, not rows.
   - The pseudopotential's Gaussians and charges, Cartesian: the same, by pairs of groups, with one table of primitive pairs for all charges.
   - Left as they were: nuclear attraction; the spherical pseudopotential field, by contraction pair (0.6 % of the H2O run); the set generator's own integrals, one contraction pair at a time (below
     1 % on TeF6 and 10 % of what is left on H2O, where it is a constant per element).
   - User instructions, one thread, against step 2b: H2O **-31 %**, CH4 **-27 %**, TeF6 **-35 %**, H2O spherical **-25 %**, H2O with the delta fit -0.4 %.  The metric is now 13 % of the H2O run and 3 % of
     TeF6's.
   **2b, the record of handles. BUILT 2026-12-31** (branch `lane-h-engine-handles`), after step 3, so it covers every face at once.
   - New: `IntegralHandles`, `FitIntegrals`, the enum `IntegralGroup` that names the groups, and the policy `IntegralEngines` (`src/Calculation/IntegralEnginePolicy.C`).
   - Gone: the plain engine handle, every cast on an engine, `EngineBlock::Engine()`.  What is left of that face is `GaussianBlock`: a block's functions and its pair table.  A partner block or a
     fit is still cast to it, because the hub methods hand it over as a hub type.
   - The setup asks for: one-electron always; 4-centre for Hartree-Fock, a hybrid or the exact Hartree; 2- and 3-centre for a Gaussian Coulomb fit; 3-centre for a Gaussian Vxc fit;
     pseudopotential and point charges when used.  It does not ask for gradients: a force run without them is refused through `CanPullback...`, as before.
   - New refusals at setup, on libcint: a pseudopotential, and Hartree-Fock with a fitted Coulomb term.
   - libcint's basis sets still compute their own integrals, so `IntegralsProvided` states their two groups by hand until step 4, and a stated mix waited for step 4.  A test already runs a mixed record of two engine classes.
   - Solids: built with MnD as before; the policy row is a molecule's only.
   - User instructions, one thread, against step 3: H2O, CH4, TeF6, H2O spherical and H2O with the delta fit 0.0 to +0.1 %; the force test 0.0 %; CH4 Hartree-Fock +0.4 %, H2O Hartree-Fock
     **+1.1 %**.  That is one constant, 1.7e7 instructions: printing the new policy row.  The table library looked the user's locale up in the environment several times for every printed cell.
     The next commit states the "C" locale (`qchem::MeasureDisplayWidth`; the text is the same): H2O Hartree-Fock is then -42 % and CH4 -14 %, against step 3.
4. The libcint engine, from the evaluator whose new integrals step 1 of the libcint job is testing now.  Element-by-element tests of both engines, one test body for both.  One libcint entry
   per one-l group (section 2a).  The `PG_LibCint` classes go; Hartree-Fock on libcint runs through the engine.
   **BUILT 2026-12-31** (branch `lane-h-libcint-engine`): `qchem.BasisSet.Gaussian.LibCint_Engine`, tests `M_IntegralEngine.C`.
   - It takes any function list: Cartesian, spherical (any order, signs and norms), combinations.  Where a function is one of libcint's up to a factor it asks libcint for spherical integrals;
     otherwise it takes Cartesian ones and combines them.
   - The tests of step 2 run on both engines.  Every group libcint has is also compared with ours element by element: DZVP blocks with p in y, z, x order; l = 6 for the one- and two-centre
     integrals, 4 4 6 for the three-centre, 4 for the four-centre, which are our engine's highest.
   - `EngineChoice`: one engine, or one with others stated for some groups (deck key `basis.engine`).  Nothing picks a mix.  A stated group its engine lacks is refused at setup.
   - Taken from step 5, because nothing stood in the way once the blocks were gone: a Coulomb fit, and so density-functional runs, on libcint.  A hybrid on a fitted Hartree term, which reads all
     four groups, gives one energy on MnD, on libcint and on a stated mix, to 3e-13 Ha (water, DZVP).
   - Gone: the `Point/PG_LibCint` classes, `ProvidesDFTIntegrals(Engine)`, the policy `MoleculeBasisDFT`, and the refusals of libcint with a Coulomb fit, a generated fit, or spherical functions
     under imposed symmetry.  A saved state moves between engines, spherical too.
   - User instructions, one thread, our engine, against step 3a: H2O, CH4, TeF6, H2O spherical and CH4 Hartree-Fock 0.0 %, the force test +0.15 %.
   - **libcint against ours**, user instructions of whole runs, one thread, no optimizer passed yet, same energy and iterations: CH4 Hartree-Fock (TZVP) 1.95e9 against 3.90e9; CH4 with the
     generated fit, everything but the pseudopotential on libcint, 3.8e10 against 1.36e11.  Two decks, instructions and not time.
   - Left for step 6: `Evaluators/PG_LibCint` keeps libcint's Cartesian gradients, used by tests only.  A libcint run gets forces when the gradient groups are stated for MnD (tested against the MnD run).
5. The Calculation level makes the engine once; the set makes every fit; the recipe of section 4.  **BUILT 2026-12-31** (branch `lane-h-engine-once`).
   - `MakeIntegrals(EngineChoice)` is the one function from the deck's choice to the record.  `MoleculeSetup::integrals` holds it: the setup asks it what is there and how far it reaches, and
     every basis and fit of the run, at every geometry, computes with it.
   - A Gaussian set asked for a fit reads the file the recipe names, or generates the set; a recipe that names neither, or both, throws.  Families that read no file refuse one.
   - The names are the molecule's setup's: policy `CoulombFit` as before, and the new policy `VxcFitSet` (always DGauss A1, as before), which also refuses an element A1 does not have (it
     ends at Te) before anything is built.
   - The generator is `qchem.BasisSet.Gaussian.AtomicCholeskyFit`.  It takes the orbital functions as a `FunctionList` and its integrals from the engine it is given.
   - **The two engines generate the same sets**: same functions, same order, for every element of the fifteen molecules, at τ 1e-3 and 1e-5 with l ≤ 3 and τ 1e-5 and 1e-6 with l ≤ 4.  No
     threshold defect found.  The shipped bases are tested (`AtomicCholeskyFit.BothEnginesMakeTheSameSet`, `...WhenTight`); the sets in bases we do not ship (I₂, H₂O cc-pVTZ,
     OH⁻ aug-cc-pVDZ) were checked once by the same test body.
   - User instructions, one thread, our engine, against step 4: H2O -6.4 %, CH4 -2.3 %, TeF6 -0.4 %, H2O spherical -5.9 %, CH4 Hartree-Fock and the force test 0.0 %.  The gain is the
     generator's: its (P|Q) come from the engine's `Coulomb2C`, which works on groups that share their primitives, where it used to go pair by pair (H2O: 10.0 % of the run, now 3.8 %).
6. libcint's pseudopotential integrals, then its gradients, then its speed.
   **6a, the pseudopotential. BUILT 2026-12-31** (branch `lane-h-libcint-pp`).  A pseudopotential run needs no mix any more: `basis.engine` "LibCint" is enough.
   - The field's Gaussians become extra entries of libcint's table, one for each centre, exponent and degree, and its charges one s entry for each centre.  The integrals are the 3-centre
     overlap, the 3-centre Coulomb and the overlap, so there is no new libcint function.  Projectors of one atom, exponent and degree go over together.
   - Tested element by element against ours: r^0 to r^6 times a Gaussian, harmonics to l = 3 with r^2, mixed degrees, 70 charges on one centre, orbitals to l = 4.  Water with the
     generated fit gives the MnD run's energy to 2e-13 Ha, Cartesian and spherical.
   - User instructions of whole runs, one thread, generated fit, same energies and iterations (`~/Code/qchem6-runs/Q2/engine`, rundeck.step6):

   | run | MnD | libcint, pseudopotential from MnD | all libcint |
   |---|---|---|---|
   | H2O | 46.15e9 | 13.03e9 | 12.93e9 |
   | H2O spherical | 50.82e9 | 18.28e9 | 17.89e9 |
   | CH4 | 132.63e9 | 33.27e9 | 32.22e9 |
   | TeF6 | 389.52e9 | 149.85e9 | 145.09e9 |

   - Not used: libcint's own r^2, r^4, r^6 operators (`int3c1e_r2_origk`, ...), which would save the sum over the components of r^2n.

   **6b, the gradients. BUILT 2026-12-31** (branch `lane-h-libcint-gradients`).  libcint's engine has all five gradient groups, for any list of functions.
   - One libcint function for each integral: the gradient of its first function.  The last centre's part is minus the sum of the others', because an integral does not change when all its
     centres move together; the other functions' parts follow from the symmetry of the integral and the weights.
   - **Forces over spherical functions are new**: ours has gradients of Cartesian lists only.  They reach every term but the exchange-correlation term, whose functions' own derivatives on
     the mesh are still Cartesian only.  So a spherical Hartree-Fock force is complete on libcint, and a spherical DFT force is still refused, naming that term.
   - Tested against ours for every gradient method: Cartesian lists, harmonics, reordered harmonics and general combinations (for these ours is taken over the monomials, with the weights
     carried over), the DZVP blocks, a fit function of l 6.  They agree to 1e-11 of the largest force.  And as forces of whole runs on spherical DZVP water against finite differences:
     each term of an LDA run with a pseudopotential and a Coulomb fit (all but exchange-correlation), and the whole Hartree-Fock force.
   - `Evaluators/PG_LibCint` is deleted.  Its tests against libcint are now the engine tests.
   - Checked on the merge with land204 (1b21b55e4), 2027-01-01: full short tier 3333 tests, no failure and no energy or iteration count moved; 108 engine and force tests with asserts on.
     User instructions, one thread, against main 16bc11359: H2O, CH4, TeF6 on both engines, H2O spherical and CH4 HF on ours, all within 0.012 %; the force test on our engine 106.90e9 to
     106.75e9 (`~/Code/qchem6-runs/Q2/engine/logs/count.land204-vs-6b.out`).
   - Left: point charges, the optimizer.

   **The engines timed, 2026-12-31 22:28-22:31, quiet box.**  Intel i7-10700 (8 cores, 16 threads), 4 threads, single-threaded BLAS; binary of step 6a (code commit 8338b314d, file sha256
   `ee55e0b9e986dbce...`; 6b adds only gradients, which these decks do not use).  Medians of 5 runs taken alternately (min-max); load average 3.8 at the start, falling from earlier sweeps.
   Energies and iterations are the same on both engines.  Driver `~/Code/qchem6-runs/Q2/engine/time.sh`, results `logs/quiet.out`.

   | deck | engine | wall s | CPU s | peak MB |
   |---|---|---|---|---|
   | H2O HF | MnD | 0.08 (0.07-0.12) | 0.09 (0.08-0.11) | 30 |
   | | libcint | 0.06 (0.06-0.08) | 0.06 (0.05-0.07) | 30 |
   | CH4 HF | MnD | 0.34 (0.32-0.35) | 0.53 (0.48-0.54) | 60 |
   | | libcint | 0.31 (0.31-0.33) | 0.36 (0.36-0.38) | 60 |
   | H2O LDA | MnD | 1.74 (1.71-1.78) | 4.13 (4.06-4.21) | 171 |
   | | libcint | 1.14 (1.12-1.16) | 1.97 (1.92-2.02) | 171 |
   | | libcint, pseudopotential from MnD | 1.16 (1.14-1.19) | 1.95 (1.92-2.09) | 171 |
   | CH4 LDA | MnD | 3.95 (3.94-3.96) | 11.30 (11.30-11.35) | 293 |
   | | libcint | 2.24 (2.21-2.24) | 4.82 (4.77-4.84) | 291 |
   | | libcint, pseudopotential from MnD | 2.34 (2.31-2.37) | 5.00 (4.95-5.05) | 292 |
   | TeF6 LDA | MnD | 12.39 (12.34-12.47) | 38.97 (38.91-39.22) | 687 |
   | | libcint | 8.46 (8.38-8.52) | 24.53 (24.17-24.73) | 679 |
   | | libcint, pseudopotential from MnD | 8.84 (8.79-8.90) | 25.11 (24.98-25.28) | 681 |

   The LDA decks have a pseudopotential and the generated Coulomb fit.

   **Where the time is now** (the time ledgers of run 3 of each; CPU = wall x cores).  Instructions fell 2.7 to 4.1 times on the LDA decks, CPU time only 1.6 to 2.3 times.
   - libcint did its part: the 3-centre Coulomb table of TeF6 takes 1.1 CPU s instead of 15.2, and that is nearly the whole saving.  It is 5 % of what is left (CH4 10 %, H2O 7 %).
   - What is left is mostly work on the exchange-correlation mesh, which no integral engine touches.  TeF6: the minimum check's transition densities (38-39 kernel builds, forward and
     adjoint) 13.0 CPU s, H_xc 3.1, the density on the mesh 1.9: 73 % of the run.  CH4: 1.2, 0.5 and 0.4.
   - Why the two ratios differ: on TeF6 the instructions saved ran at about 17e9 for each CPU second, and the ones left run at 6e9 (one-thread counts against four-thread CPU time).  Memory
     traffic and wide-vector matrix products would both look like this; which it is has not been measured.
   - **Later levers**, in this order: the minimum check's transition forward and adjoint (53 % of TeF6), then H_xc.  libcint's optimizer can win at most the 5-10 % above, and what it can
     win in the graph build (the generator's and the one-electron integrals).

Steps 1-3 touch the files lane S works in, so step 1 starts when lane S's parity skip is on main.

## 8. Scope: molecules first, and what solids need

The user, 2026-12-30: *"Solids with DFT do use the 3 center integrals.  And 4 center integrals seem to creep (hybrid Vxc, Crystal package) into solid calculation as well."*

Molecules come first.  Today the lattice code inherits the MnD evaluator (`PG_Cart::Orbital_IBS` is one), and solids are built with the MnD engine and nothing else.  That inheritance
ends: the user ruled on 2027-01-01 about the lattice sums, *"it should built on the interface, not on any specific engine."*  Collocation is not an engine question and keeps its own kernels.
But the faces built now must be able to serve solids later.

**Used by solids today** (paths under `src/BasisSet/`)

| centres | what | where | an engine question later? |
|---|---|---|---|
| 2 | overlap and kinetic; a projector or field Gaussian against an orbital | `LatticeSum1E` (`Gaussian/Lattice/LatticeSum1E.C`) | yes |
| 3 | the short-range local pseudopotential: <a\|gaussian\|b>, summed over images of b AND of the Gaussian | `LatticeSum1E::MakeLocalGaussian`; by whole ExponentSet pairs | yes |
| 3 | nuclear attraction, summed over images of b | `LatticeSum1E::MakeNuclear` | yes |
| 3 | <ab\|c> with c a plane wave: the density on the rasters, and its adjoint | `LatticeCollocation` | no: its own kernels |
| 4 | (ab\|cd) on one site, no lattice sum: the U of ACBN0 | `BareCoulombSource`, through the molecular block | it already is: `Coulomb4C(a, columns)` |

**Later**
- 3-centre Coulomb <ab|c> with atom-centred fits in a crystal (Gaussian density fitting), and the fit's 2-centre Coulomb metric between a cell and its images.
- 4-centre integrals for periodic exact exchange, as in CRYSTAL: OpenWork "Hybrids / periodic exact exchange".  In both, up to all but one centre sit in other cells.

**Can the faces of section 2 grow to that by adding?  Yes.**  No method in the table of section 2 would change.  Each solid use is a new small face, which an engine has or has not:
- *Shifted partners are new methods.*  Today's methods take one list and return symmetric matrices.  A block against its shifted copy is not symmetric, so its result is another type
  in any case.  The new methods take the lists and a list of image offsets.
- *One call takes a whole list of (pair, offset) blocks* (user 2027-01-01: *"Yes, whole lists"*, instead of the one virtual call per block that was approved on 2026-11-21).  An engine keeps
  nothing between calls, so libcint would otherwise build its tables again for every image; and contractions that share exponents are computed together.
- *They return real blocks, one per offset.*  The caller multiplies by the Bloch phases and sums, as the lattice series does today (`LatticeSeries`).  So the engine never sees k, and never
  needs complex numbers.
- *The caller chooses the offsets* from an ε bound, never from a radius (`doc/Pins.md` pin 1).  For the Coulomb integrals the engine must add a method for the Schwarz bounds, (ab|ab) per
  offset.
- *The Coulomb sums do not converge by themselves.*  Neutralizing, Ewald, or a short-range operator is decided above the engine.  A short-range operator (HSE needs it, in molecules too) is a
  new method: libcint takes it as a setting (`PTR_RANGE_OMEGA`), MnD needs another Boys table.
- *The 4-centre integrals of a crystal cannot be stored.*  The new method contracts with the density as it goes and returns J or K blocks.  A direct SCF for molecules needs the same
  (V-DIRECT-SCF), so the two should be designed together.  `Quartets(a)`, the stored form, stays for molecules.

**Built so far** (steps 1 to 4 are on main)
- *Step 1:* one enumeration of lattice images, `ForEachImage` (`Gaussian/Lattice/ImageWalk.C`).
- *Step 2:* overlap, kinetic and nuclear.  The face is `LatticeOneElectronIntegrals`, whole lists of blocks a call (`ImageList`).  `LatticeSums` (`Gaussian/Lattice/`) picks the images,
  calls the engine in packages, keeps the integrals and sums the phases; `KernelBounds` holds the reaches and the bound on what is left out.  Neither names an engine.  Our engine is the
  only one behind the face; libcint has none, and a use of it is refused by name.  The same step builds each primitive pair's Hermite table once for all components.

  | LiCoO₂ PBE+U k222 DZVP, setup of S, T and V | before | after |
  |---|---|---|
  | 1 thread | 25.1 s | 2.1 s |
  | 4 threads | 7.1 s | 0.7 s |

  Fastest of several runs each, on a box that others were using.  Local pseudopotential, separable pseudopotential and +U projectors: no change outside the scatter.
  Package size 2^20 integrals; on 4 threads the time is flat from 2^18 up and 4 times longer at 2^8 (table at `kLatticeIntegralsPerCall`).  Provisional until libcint is behind the face.
- *Step 3:* the pseudopotential sums.  The face is `LatticePseudopotentialIntegrals`: `GaussianField`, `<a|` field `|b>` with a list of the field's Gaussians for each
  entry, and `OverlapWith`, `<a|g>`.  `<g|h>` needs no method: g goes in as a list of functions, one contraction for each degree of its polynomial.  `LatticeSums` answers
  them all, the finite forms (no cell) too.  Our engine computes consecutive entries of one pair of ExponentSets together, so each primitive triple's Hermite table is still
  built once.  `KernelBounds` now holds the field's images, its screen and the reach of `<a|g>`; the force code reads them there, so energy and force cannot differ.

  | LiCoO₂ PBE+U k222 DZVP, setup | 1 thread, step 2 | step 3 | 4 threads, step 2 | step 3 |
  |---|---|---|---|---|
  | local pseudopotential, short part | 26.5 s | 25.4 s | 8.4 s | 7.2 s |
  | separable pseudopotential | 2.25 s | 0.22 s | 0.63 s | 0.07 s |
  | +U projectors against the basis | 10.3 s | 0.93 s | 2.9 s | 0.27 s |
  | +U projectors against each other | 0.76 s | 0.35 s | 0.26 s | 0.12 s |

  Fastest of three runs each.  The projectors gain from one Hermite table per primitive pair for all components, and from keeping each reach instead of searching for it again.
- *Step 4:* the forces and virials.  Two faces, `LatticeOneElectronGradients` (overlap, kinetic) and `LatticePseudopotentialGradients` (the field, `<a|g>`), take the same
  lists of blocks with one weight for each integral.  `LatticeSums` walks the images ONCE for a sum and for its derivative: only what it asks the engine differs, so a force
  reads the energy's images and screens by construction.  It gathers the site gradients and the virial.  Overlap and kinetic now use the pairs a <= b with a factor 2, as the
  energy does, instead of every ordered pair.  The engine threads the derivatives, which ran on one thread before; the order of the additions does not depend on the thread count.
  There is no nuclear lattice derivative, as before.

  | NaF k333, force and stress | 1 thread, step 3 | step 4 | 4 threads, step 3 | step 4 |
  |---|---|---|---|---|
  | local pseudopotential, short part | 2.27 s | 2.15 s | 2.56 s | 0.71 s |
  | separable pseudopotential | 0.23 s | 0.25 s | 0.29 s | 0.13 s |

  Fastest of three runs on 1 thread, one run on 4.  The overlap and kinetic derivatives alone, on MnO and 1 thread: 0.15 -> 0.07 s and 0.19 -> 0.09 s.
  Against step 3's numbers the largest difference in any gradient or virial is 2e-15.
- *After step 4:* the three-centre derivative kernels allocate nothing inside the differentiated function (`GaussianRF_AD.C`).  The overlap kernel needs only the N = 0
  coefficients, so it fills three small tables of powers by Obara and Saika's recursion.  Largest change in a gradient or virial: 2e-16.

  | short-range local pseudopotential, force and stress | before | after |
  |---|---|---|
  | NaF k333, 1 thread | 2.79 s | 0.24 s |
  | NaF k333, 4 threads | 1.09 s | 0.17 s |
  | LiCoO₂ LDA+U k222 DZVP, 4 threads | not finished after 65 minutes | 94 s |

  One run each, on a box that others were using.
- *Step 5:* collocation and its adjoint, a pure move.  They integrate on rasters, so no engine is involved, and they left the MnD evaluator for `Collocation`
  (`Gaussian/Lattice/Collocation.C`).  A Cartesian block holds one beside its `LatticeSums`; the faces above (`LatticeCollocation` and its neighbours) did not change, so
  neither did GPW.  The MnD evaluator now imports nothing of `Lattice/`.  `Collocation` still reads the block's functions as `PGData`, the MnD family's flat arrays:
  reading the engine-free `FunctionList` instead would change the kernels' inputs, which a pure move does not.
  NaF k333 on 1 thread, two runs each, before and after: a gather 0.141 -> 0.137 s, a scatter 0.284 -> 0.274 s; the same total energy.

**What must be right from step 1**, because changing it later would touch everything:
1. **A shifted copy is the same list plus an offset.**  Sets, coefficients, S and norms are shared, not copied, and set membership is the same.  Only the centres move.
2. **So an engine reads every centre from the LIST, never from the radial.**  Today each MnD radial holds its own centre in every primitive (`GaussianRF::AtCenter` makes a moved clone).
   An engine that read the centre there would compute a shifted copy as unshifted, silently.  In the shifted methods MnD makes the clones itself, as `LatticeSum1E` does today, for a set at a
   time.  In a molecule the offset is zero and nothing is cloned.
3. **The kernels keep one list per slot.**  The MnD group blocks already take a separate evaluator for each centre; the move into the engine must not narrow them to "a block against itself".
4. **The primitive store holds only the owner's primitives.**  Images go to a scratch store that dies with the fill, as today.

Points 1 and 2 are additions to step 1's list; the other two are rules for steps 2 and 3.  A test in step 1 checks that a list with an offset has the centres of the moved functions and the same
sets.  I found nothing else in the faces that would have to change.  This comes from reading our code; I have not checked CRYSTAL's or PySCF's source.

**Not engine questions:** the image screens and reaches, which need only exponents and norms and can read the list; and collocation with its adjoint.

Atoms (radial sets) have their own evaluators and are outside this design.
