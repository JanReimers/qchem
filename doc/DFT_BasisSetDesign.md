# BasisSet_DFT: the 3-index integrals and the fit factories on a set-level face (design note)

*Lane S, 2026-12-24, written after GridOwnershipDesign S4c step 4 (the point's blocks).  OOD-SOLID row V-DFT-BASISSET.  A DESIGN NOTE
FOR A RULING: tier-1 hubs change (`qchem.BasisSet`'s `tBasisSet`, `Orbital_DFT_IBS`, and through the 3-centre arguments
`Fitting.FunctionFitter` and `ChargeDensity`), so nothing here was coded until the user ruled on the shape and the stages: RULED 2026-12-29, section 5.  Sections 1-4 are the
note as ruled on; where they differ from section 5 or section 6, the later section holds (the face is `BasisSet_DFT`, the common part
`BasisSet_DFTImp`).*

## 1. Where it stands

- **The block hub carries both.**  `Orbital_DFT_IBS<T,TFit>` holds `Overlap3C(fit)` / `Repulsion3C(fit)` (a `PairProjection<TFit>` per
  block, cached by `CachedFit3C` in the parent's `BasisCache`, keyed by block index and fit serial), the repulsion pullback, and
  `CreateCDFitBasisSet` / `CreateVxcFitBasisSet`.
- **The set forwards the factories.**  `tBasisSet::Create{CD,Vxc}FitBasisSet` forward to the first DFT block (`FirstRealDFT` /
  `FirstPeriodicDFT`, `src/BasisSet/Imp/BasisSet.C`) after taking the Delta / Auxiliary representation choice themselves.
  `PW_BasisSet` and `GPW_BasisSet` override them.
- **After S4c the factories are set facts, and the GPW block shows it.**  A GPW fit carries the point's raster ladder, and only the set
  holds that (S4c step 1).  So the GPW block's two factories throw (S4c step 3, D1 stage 1), and since step 4 one block serves every
  raster recipe at the point, so it cannot know which recipe to build.  The plane-wave block's factories read the point's registry
  from the recipe; a molecular Gaussian or radial fit reads only the structure and the quadrature.  None of them reads anything only a
  block has.
- **The 3-index integrals are per block, and their clients loop over blocks.**  The density (`IrrepCD`) contracts its own D with its
  own block's tensor; the fitters (`FunctionFitterImp`, `ConstrainedFF`, `GSpaceDensityFitter`) and the samplers (`DensitySampler_Pair`,
  `GSpaceDensityProjector`) each ask one block at a time, keyed by that block's instance.

## 2. The proposed face

```cpp
// qchem.BasisSet (tier-1): a face only the DFT-capable sets inherit.
template <class T, class TFit=T> class BasisSet_DFT
{
public:
    // The fit factories, moved off Orbital_DFT_IBS and tBasisSet (the set makes the fit; S4c showed it is the only place that can).
    virtual FIT_CD_ABS<TFit>* CreateCDFitBasisSet (const Structure*, const FitRecipe_CD&) const=0;
    virtual FIT_SF_ABS<TFit>* CreateVxcFitBasisSet(const Structure*, VxcFit, const FitRecipe_Vxc&) const=0;
    // The 3-index integrals over EVERY block against one fit, as one blocked object (section 3).
    virtual const BlockedPairProjection<TFit>& Overlap3C  (const FIT_SF_ABS<TFit>&) const=0;
    virtual const BlockedPairProjection<TFit>& Repulsion3C(const FIT_CD_ABS<TFit>&) const=0;
    // ... the repulsion pullback beside it (pre-approved derivative face).
};
```

- **Who inherits it**: the molecular Gaussian sets (PG_Cart, PG_Spherical), the radial atom set, the SALC set (forwarding to its raw
  set), `PW_BasisSet`, `GPW_BasisSet`.  Not the 1E/HF-only, RKB or libcint sets, so the one refusal left is the cast at setup.
- **How clients reach it**: the composition root (the Hamiltonian term factories, the density/seed factories, the mixer factory)
  casts the run's `tBasisSet` to `BasisSet_DFT` ONCE, refusing with an Outcome if the set has no DFT face, and hands the reference to
  the terms and fitters.  Today 72 files name a factory (about 36 outside tests) and about 34 non-test files call a 3-centre integral.
- **A default implementation** `BasisSet_DFTImp<Block>` assembles the blocked object from each block's own tensor (no copy: it holds the
  block's cached `PairProjection` by reference) and forwards the factories to the first block through its CONCRETE type.  So the first
  stage is a re-plumbing with every number bit-identical.

## 3. To design (the questions behind the shape)

1. **The blocked 3-index object.**  One `PairProjection<TFit>` per block, keyed by spatial irrep as `SpatialBlockedMatrix` is.  The
   realization stays per block (dense, plane-wave columns, matrix-free closure: V-ONE-OF-N), and a real TRIM block sits beside complex
   ones (`<double,dcmplx>`).  Contracting it with a `BlockedMatrix` density (`Contract`, `ContractAdjoint`) replaces the clients' block
   loops.  Open: does the record hold references into the blocks' caches (cheap, but tied to the blocks' life) or shared handles?
   The BasisCache sweeps a dead fit's entries on the next insert, so a held reference would dangle: recommend shared handles.
2. **Delta fits run the call the other way.**  A delta (quadrature) fit builds its tables FROM the blocks (`FIT_SF_ABS::Overlap3C(orb)`,
   `DeltaFit_IBS::RealTensor(orb)`).  Either the set-level call dispatches to the fit per block (the fit keeps its per-block face), or
   the fit gains a set-level face of its own.  Recommend the first: the fit's per-block face is not a hub, and the blocked object is
   assembled the same way whichever side built each block's tensor.
3. **What a set-level pass would save is not measured.**  A SALC set could answer every irrep from one raw pass; a periodic set could
   share one image walk across k-blocks.  Neither is measured, so stage C below is conditional on a measurement, never assumed.
4. **The density keeps D.**  The pin that D never enters qcBasisSet stands: the blocked object is D-free, and the contraction is the
   density's.

## 4. Stages

- **A. The face with the factories only** (the partial face the user pre-approved 2026-12-24).  `BasisSet_DFT` with the two factories;
  they come off `Orbital_DFT_IBS` and `tBasisSet`; the composition root casts once.  It deletes the GPW block's two throws and
  `FirstRealDFT` / `FirstPeriodicDFT`.  0 movers by construction.
- **B. The blocked 3-index object** on the same face, assembled from the blocks (`BasisSet_DFTImp`); the clients move from block loops
  to the blocked contraction one family at a time (density, fitters, samplers); `Overlap3C` / `Repulsion3C` leave `Orbital_DFT_IBS`
  when the last client has moved.  0 movers expected (same tensors, possibly a re-ordered sum: judged against ε, pin 10).
- **C. Set-level implementations where a measurement pays** (section 3.3).  Each its own row.

## 5. What the user decided (2026-12-29)

The four questions were: the face's shape (a separate face, or the factories left on `tBasisSet`); one campaign or a wait; shared handles or
references in the blocked record; and whether the delta fit keeps a per-block face.  The user's words:

> "1. I prefer BasisSet_DFT, 2. & 3. I will go with your recommendations.  I forgot the name of data structure we use for <ij|f> tables, call
> it Projector3 for this discussion.  I think we want a BlockedProjector3 class that mirrors BlockedMatrix.  This will be easy for people to
> understand.   4. What is the motivation for keeping the delta-function fit separate?  It needs to be a good reason.  If you think
> BlockedProjector3 doesnot work for delta-function fit then we should discuss the details."

and, to the controller's answer on question 4: *"Yes that sounds really good.  Please start."*  So:

1. A separate face, named **`BasisSet_DFT`**, inherited only by the sets that serve density fits, reached by one cast.
2. One campaign, two landings: A (the factories), then B (the 3-index object).
3. The blocked object holds **shared handles**, not references.
4. **Nothing separate for the delta fit.**  `BasisSet_DFT::Overlap3C(fit)` returns the blocked object for EVERY fit; that a delta fit builds its
   own tables from the blocks is a private detail of filling it.  The delta fit's `GradOverlap3C` takes the same blocked form.
5. The blocked class mirrors `BlockedMatrix`: keyed by spatial irrep, a real and a complex map with each key in exactly one, a missing block
   throws, whole-run `Contract` / `ContractAdjoint`.  The code's per-block type is `PairProjection`, so it is `BlockedPairProjection`.

## 6. Stage A as built (lane S, 2026-12-29)

- `BasisSet_DFT<T>` sits in `qchem.BasisSet`, with the two factories only.  Its parameter is the FIT's scalar, which is the set's own.
- `BasisSet::RequireDFT(set, who)` is the one cast.  It throws `FaceMissing` on a set without the face, which no user reaches: the setups
  refuse that choice by name first, `AtomBasisDFT` (existing) and `MoleculeBasisDFT` (new; gone again 2026-12-31 with the libcint engine class, which has the integrals: the libcint engine under a density functional, or
  under a Hartree-Fock run seeded from atomic densities, both of which used to throw inside the first Fock build).
- `BasisSet_DFTImp<T>` (internal) holds the one choice of the Vxc fit's representation and builds the delta fit over the set's blocks; a family
  supplies its Coulomb fit and its own Vxc fit.
- The Gaussian A1 fits are made by the set, not a block.  The SALC set is two classes: `SymmetryAdaptedBasisSet` over a Hartree-Fock-only raw
  set, `SymmetryAdaptedBasisSet_DFT` over one with the face.
- Gone: the factories on `Orbital_DFT_IBS` and `tBasisSet`, `FirstRealDFT` / `FirstPeriodicDFT`, the GPW block's two throwing factories.
- Measured: the full short tier against land184, 0 of 3125 compared tests moved (1e-10 Ha, iteration counts).

## 7. Stage B as built (lane S, 2026-12-30)

The hub diffs were approved by the user 2026-12-30: *"Approve."*  The fit is passed as a `shared_ptr`, and the user on why: *"because the
returned object keeps the fit after the call ends." ok that settles it.*

- `BasisSet_DFT<T>` gains `Overlap3C(fit)`, `Repulsion3C(fit)` and `GradOverlap3C(fit)`, each returning a `BlockedPairProjection<T>` by value.
- `BlockedPairProjection<TFit>` (`qchem.BasisSet.BlockedPairProjection`) follows section 5 point 5.  The two maps go by the ORBITAL block's scalar,
  as H's and D's do; the table's own scalar can differ (a real TRIM block has a real table against a delta fit, a complex one against a plane-wave
  fit), so an entry is one of two and `Table<S>(block)` throws on the wrong one.
- **It refuses a block it was not built from**: the same irrep label on another basis set's block throws, naming both.  Step 1 (d870f1dd1) put that
  check on the fits first; the class carries it now, and `OneBlockSet`, step 1's holder of it, is gone.
- The k-fold is `Contract` itself: blocks whose tables share a fold domain are summed before the grid, the rest go one by one.  `FoldedForward` is
  gone.  The two agree to the collocation's screen (`densityEps`, which drops a term after weighting it with D: 8e-9 relative at the default 1e-10
  on the unit rig), and to 1e-12 with the screen at 1e-15.
- A fitter, sampler or projector takes the orbital set as its first constructor argument and asks for its tables once, there.  So the tables are
  built at construction, no longer at the first Fock build.
- **Public members of `BlockedPairProjection` beyond the approved draft** (the class is on the hub surface through `qchem.BasisSet`), ruled by the user
  2026-12-30.  Kept: the constructor and `Insert` (the per-block source fills the tables), `Realizes` (does every block give this route), and the
  free enum `ProjectionRoute` (drafted as a nested `Route`).  *"Drop them"*: `Share`, `CanPullback`, `CanVirial`, which only the unit test called.
  `Share` also handed out a table without the fit that a delta table's closures call back into.
- **A band path is the one place where a term meets two orbital sets.**  Its Fock matrix is on the path's blocks and the converged density on the
  run's.  The path's basis names the run's (`GPWParams::densityBasis`), and that set's blocks join its tables.  On the run's own mesh the two sets
  have different blocks at one k label (the run's carry star weights), so the path is then labelled on the doubled grid.  Step 1's check alone
  would, by its rule, have refused that path (read from the code, not run); no test had a reduced mesh and a path on it.  Two gates were added to
  `Bands.*`.
- Found on the way, and on main before this: the +U term read its overlaps from the path's set only, so a +U band path off the run's mesh would
  throw there (read from the code; the new gate has not been run on main, whose +U band gates are all on the mesh).  Fixed here (`OverlapOn`), because the doubled labels would have carried it to the reduced mesh.
- Gone: `Overlap3C` / `Repulsion3C` on `Orbital_DFT_IBS`, the faces `Integrals_Overlap3C` and `Integrals_GradOverlap3C`, and the second scalar on
  `FitContraction`.  What fills the tables is internal (`ThreeCentreSource`): an analytic fit asks the block, a delta fit builds from it.
- Gates: `BlockedPairProjection.*` in UTLattice_BS, eight cases.  Seven errors were planted in the class one at a time (a foreign block accepted, a
  duplicate irrep, a null table, a fold that drops the real block, unchecked list lengths, a derivative of the lead block only, a doubled real
  adjoint), and the suite fails on each.

### Time and memory, before against after (2026-12-30)

Main ae55c7275 against stage B merged with it (f4f7777db); serial, five rounds, the two builds back to back with the order swapped each round, on a
quiet box.  Medians; energies and iteration counts are identical to every printed digit in all 40 runs.

| deck | wall s | setup s | peak MB | average MB |
|---|---|---|---|---|
| H₂O LDA, delta fit | 15.60 → 15.60 | 0.50 → 0.50 | 184 → 206 | 129 → 128 |
| SF₆ PBE, Gaussian fit A2, D2h blocks | 11.59 → 11.49 | 2.26 → 2.26 | 354 → 353 | 216 → 265 |
| Si k222 (CP2K-parity deck) | 6.72 → 6.77 | 0.65 → 0.67 | 130 → 131 | 88 → 89 |
| NaF Γ, real blocks (CP2K-parity deck) | 91.2 → 84.0 | 0.76 → 0.78 | 829 → 881 | 443 → 445 |

- **Time: no regression.**  Setup gains about 0.02 s on the two solids, whose tables moved there from the first Fock build.  NaF's shorter wall time is
  not claimed as a gain: the two builds' ranges overlap (84-97 s against 82-93 s), and both make the same calls.
- **Memory, SF₆ average and H₂O peak: the allocator, not held tables.**  With glibc told to return freed blocks at once
  (`MALLOC_MMAP_THRESHOLD_=131072`, one run each) SF₆ sits at 208-212 MB after the pilot in both builds, and H₂O's peak is 192 → 183 MB.
- **Memory, NaF peak: real, about 45 MB (805 → 850 MB under the same setting).**  It is short-lived, once in each raster-pilot reference round; between
  rounds the two builds hold the same.  Read as: a reference's terms now build their tables together at construction, where main built each at its first use.
