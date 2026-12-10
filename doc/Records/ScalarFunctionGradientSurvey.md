# V-SCALARFUNCTION-GRADIENT: survey and split sketch

Lane A, 2026-12-09, for the controller's design discussion with the user (OOD-SOLID-Cleanup row V-SCALARFUNCTION-GRADIENT, user 2026-12-09
"Yes, log it").  NO code has landed: the change touches the ChargeDensity tier-1 hub (`tChargeDensity`'s base class).  Tree: lane-a-floorlinear
at main b6095d899.

## 0. Two interfaces share the name

| interface | `Gradient` returns | overrides | status |
|---|---|---|---|
| `ScalarFunction<T>` (`src/Math/ScalarFunction.C`) | `vec3_t<T>`: ∇f at r | **53** (27 production, 26 test) | the subject of this row |
| `VectorFunction<T>` (`src/Math/VectorFunction.C`) | `vec3vec_t<T>`: ∇χ_i at r, one per basis function | ~25 (every orbital basis and evaluator) | **every one implements**, apart from one test stub (`IntegratorUT.C:35`). Every caller is a density/orbital contraction or an FD gate (`HandGradientUT`, `M_GeometryDerivatives`). Not in scope. |

The ~78 in the row is the sum of the two.

## 1. Every `ScalarFunction::Gradient` override, classified

"Reached" was found by grep of every `.Gradient(` / `->Gradient(` call in `src`, `CLIapps`, `IntegrationTests` and `pybind` (§2), and
then by following which objects each caller is handed.

### 1a. Production (27)

| # | class (file:line) | kind | reached by |
|---|---|---|---|
| 1 | `FiniteIrrepCD` (`ChargeDensity/Internal/Imp/IrrepCD.C:631`) | **implements**: Σ D ∇φ φ via the basis's `VectorFunction::Gradient` | composite → GUI `qcb_gradient`; `ForceFacade` hand-gradient test |
| 2 | `tComposite_CD<T>` (`Imp/CompositeCD.C:592`) | forwards (sum over blocks) | GUI `qcb_gradient` (molecule `Density()`); `ForceFacade` test |
| 3 | `tSpinDensity<T>` (`Imp/ChargeDensity.C:44`) | forwards (up − down) | `ForceFacade` test (`GetSpinDensity`, polarized) |
| 4 | `NumericCD` (`Imp/NumericCD.C:43`) | **implements** (sum of #12) | **GGA**: the molecular seed's first iteration (`ProjectGradField`); `SeedHandGradient` test |
| 5 | `PolarizedNumericCD` (`Imp/NumericCD.C:71`) | forwards | GGA, polarized seed |
| 6 | `SeedCD` (`Imp/SeedCD.C:239`) | **implements** (cell images × #12/#15) | **GGA**: periodic seed on the Becke δ route; `SeedHandGradient` test |
| 7 | `PolarizedSeedCD` (`Imp/SeedCD.C:285`) | forwards | GGA, polarized periodic seed |
| 8 | `RecentredAtomicDensity` (`Imp/AtomicDensity.C:181`) | **implements**, but as a CENTRAL DIFFERENCE (h = 1e-4) of its radial table | through #4, #6 |
| 9 | `ScaledAtomicDensity` (`Imp/Seed.C:88`) | forwards (× scale) | through #6 (IonicSAD seed sites) |
| 10 | `TOrbital<T>` (`Orbitals/Internal/Imp/TOrbital.C:60`) | **implements** (Σ c ∇φ) | `ForceFacade` test only (GUI orbital sampling reads values) |
| 11 | `GaussianRF` (`PG_Cart_MnD/Imp/GaussianRF_AD.C:46`) | **implements** (Enzyme, p = 0) | no caller of the 1-argument face: every caller uses the polarized `Gradient(p, r)` |
| 12 | `OrthoNormalFunctionFitter`'s fitted field (`Fitting/Internal/OrthoNormalFunctionFitter.C:114`) | **implements** (`EvalFieldGradient`) | never |
| 13 | `ZeroField` (`Calculation/Calculation.C:249`) | implements (0, honestly: it is the zero field) | never (the unpolarized spin density; the GUI's gradient reads `Density()` only) |
| 14 | `ChannelDifference` (`Calculation/Imp/StateView.C:18`) | forwards | never (the GUI's gradient goes to `h->calc`, not the saved-state view) |
| 15 | `SavedRealOrbital` (`Calculation/Imp/StateView.C:33`) | **implements** | never |
| 16 | `SizedField<T>` (`Math/ScalarFunction.C:43`) | forwards | never: the XC sampler's slot decorator, which samples values only |
| 17 | `Coordinate` (`Response/Imp/Response.C:54`) | implements (unit vector) | never (a dipole field handed to a value projector) |
| 18 | `Coordinate` (`Calculation/Imp/SolidCalculation.C:3363`) | implements (unit vector) | never (same) |
| 19 | `CoordinateField` (`ChargeDensity/Internal/Imp/DensitySampler_Pair.C:307`) | implements (unit vector) | never (same) |
| 20 | **`PeriodicIrrepCD<T>`** (`Internal/Imp/IrrepCD.C:668`) | **THROWS** | never.  The periodic GGA reaches a DM density through `Project(itsGrad)`, which contracts D and never calls `Gradient`; the GUI's gradient is molecule-only |
| 21 | **`FourierMixCD`** (`Imp/FourierMixCD.C:101`) | **THROWS** | never: policy `GGARoute` REFUSES Kerker mixing for a GGA (`SolidSetup.C`, `RouteSolidGradient`) |
| 22 | `PolarizedDensityMixer`'s field (`Internal/PolarizedDensityMixer.C:108`) | forwards to #21 (throws) | never (same refusal) |
| 23 | **`SampledField`** (`Internal/DensitySampler.C:1024`) | **THROWS**; its pointwise `operator()` throws too | never: a grid-bound field the ortho fitter samples in bulk |
| 24 | **`VlocField`** (`Hamiltonian/Internal/Imp/PP_Local.C:37`) | **THROWS** | never (`MatrixOverlap` samples values) |
| 25 | **`BetaYlmField`** (`Hamiltonian/Internal/Imp/PP_NonLocal.C:42`) | **THROWS** | never (same) |
| 26 | **`BetaYlmField`** (`BasisSet/Gaussian/Lattice/Imp/GPW_Evaluator.C:86`) | **THROWS** | never (the KB projection samples values) |
| 27 | `ValenceDensity` (`CLIapps/scfrun.C:51`) | **a SILENT 0** ("unused by the radial sampler") | never.  This is the R1.4 shape the hand-gradient audit removed elsewhere |

### 1b. Tests (26)

Each is a value-only field written for a fitter, an integrator or a mesh test, with a `return rvec3_t(0,0,0)` stub that is **never
called**:

- `M_Gaussian94Reader.C:153`
- `BSplines.C:33,38`
- `BasisSet_Atom.C:36,41`
- `GaussianIntegral.C:32,37`
- `SlaterIntegral.C:35,40`
- `DiracIntegral.C:24`
- `GPW_UT.C:1656`
- `MeshPrimitives.C:35,42,49`
- `MolecularMeshTests.C:38,49,121,134,221`
- `IonicSADSeed.C:419`
- `M_PP_ClosedForm.C:89,102`
- `PW_Fields.C:62,71`
- `PointSamplingUT.C:71`

`KerkerMix.C:273` forwards, and is also never called.

### 1c. Totals

| | implements | forwards | throws | silent / stub 0 | never called |
|---|---|---|---|---|---|
| production (27) | 12 (#1, 4, 6, 8, 10–13, 15, 17–19; #13 is an honest 0) | 8 (#2, 3, 5, 7, 9, 14, 16, 22) | 6 (#20, 21, 23–26) | 1 (#27) | 17 (#11–27) |
| tests (26) | 0 | 1 | 0 | 25 | 26 |

So **43 of 53 overrides are never called**, and 32 exist only because the pure virtual demands them: 6 throws, 1 silent 0 and 25 test
zero stubs.  Every override whose `Gradient` a caller actually reaches (#1–10) implements it honestly or forwards to one that does.

## 2. The gradient CONSUMERS (callers of `ScalarFunction::Gradient`)

| consumer | what it is handed, and how it gets it |
|---|---|
| **`DeltaGradientProjector<T>::ProjectField`** (`ChargeDensity/Internal/Imp/DensitySampler_Singles.C:798`): ∇ρ at the δ points for a density with NO matrix | `tSinglesGradientSampler::ProjectGradField(const tChargeDensity<T>&)` calls `itsGrad.ProjectField(cd)` **directly** (not through the density's `Project`) for a matrix-free channel; `GradRhoPol` reaches it after `refuseMixed`.  In practice: the seed (#4–9) on iteration 1.  The DM channels take `ProjectGradDM` → `dm.Project(itsGrad)`, which contracts D and never calls `Gradient`.  **The only PRODUCTION consumer.** |
| GUI `qcb_gradient` (`pybind/qchem_bridge.cpp:699`) | `h->calc->Density()`: `MoleculeCalculation::Density()`, typed `const ScalarFunction<double>&` (a `tComposite_CD<double>`).  Binding-owned: flag, do not edit. |
| `ForceFacade.C:2144` (`HandGradient` FD audit) | `c->Density()`, `c->GetSpinDensity()`, each level's `L.phi`, all typed `ScalarFunction<double>`. |
| `IonicSADSeed.C:224` (`SeedHandGradient` FD audit) | `NumericCD`, `SeedCD`, `PolarizedSeedCD` built in the test. |
| forwarders (#2, 3, 5, 7, 9, 14, 16, 22, KerkerMix) | each holds its children as `ScalarFunction<double>` / `tDM_CD<T>` / `tChargeDensity<dcmplx>`, and asks them. |

The raster GGA (lane S, 2026-12-09) never calls `Gradient`: ∇ρ = FFT⁻¹[iG ρ(G)] of the collocated ρ.  So **no Hamiltonian term, mixer or
fitter calls `ScalarFunction::Gradient`**.  The only production path is the seed's first GGA iteration on the δ route.

## 3. What the survey says about the design

1. **The throwing densities are not "cannot"; they are "not written".**
   - `PeriodicIrrepCD` has everything it needs: `Lattice_IBS::Gradient` (`GPW_Evaluator::EvalGradient`) is implemented and
     FD-gated (`HandGradientUT`).  The contraction is #1's `GradientContraction`, with 2 Re for a complex block.
   - `FourierMixCD`'s own comment calls ∇ρ = Σ iG ρ̃(G) e^{iG·r} "a two-line addition", left unwritten only because nothing tested it.
   - Once both are written, **every density can differentiate**, so the hub's promise (`tChargeDensity` IS a differentiable field) can be
     made TRUE rather than weakened.
2. **The real ISP violators are the NON-density fields.** These are #16–19 and #23–27, plus 25 test stubs: values handed to a
   projector, fitter or overlap that never differentiates.  For them `Gradient` is pure noise.
3. **A third face hides in #23.** `SampledField` cannot answer a POINTWISE value either: it is bulk-only (`ProjectedScalar_R`).  That
   is the same defect one level down.  It stays out of this row, but it is worth a line in the discussion.
4. **#8 is a hand derivative by central difference** (h = 1e-4, its gate tolerance set by that step).  It stays as it is under any
   option; an analytic radial-table derivative is a separate row if the GGA seed's ∇ρ ever matters beyond iteration 1.

## 4. The split: concrete diff sketch

### 4a. Faces (`src/Math/ScalarFunction.C`, not a hub)

```cpp
template <class T> class ScalarFunction              // THE VALUE FACE: every field
{
public:
    virtual ~ScalarFunction() {}
    virtual T        operator()(const rvec3_t&)    const=0;
-   virtual vec3_t<T> Gradient (const rvec3_t&)    const=0;
    virtual vec_t<T> operator()(const rvec3vec_t&) const;      // unchanged default
    virtual vec_t<T> SampleOn  (const PointSampling&) const;   // unchanged default
};

+//! THE GRADIENT FACE: a field that can differentiate itself.  A consumer that needs grad f DEMANDS this type (constructor or argument),
+//! so a field without a gradient is a compile error or a setup refusal, never a run-time throw.
+template <class T> class DifferentiableFunction      // name for the user: DifferentiableField? ScalarFieldWithGradient?
+    : public virtual ScalarFunction<T>
+{
+public:
+    virtual vec3_t<T> Gradient(const rvec3_t&) const=0;
+};
```

`SizedField<T>` loses its `Gradient` (#16).

### 4b. Who inherits what

| class | today | after |
|---|---|---|
| `tChargeDensity<T>` **(HUB)** | `: public virtual ScalarFunction<double>` | `: public virtual DifferentiableFunction<double>` (Option H1, recommended) |
| `PeriodicIrrepCD<T>` | throws | implements (#1's contraction over `Lattice_IBS::Gradient`; FD gate beside `HandGradient`) |
| `FourierMixCD` | throws | implements (Σ iG ρ̃ e^{iG·r}, beside its value loop; FD gate) |
| `PolarizedDensityMixer` field, `tComposite_CD`, `tSpinDensity`, `NumericCD`, `SeedCD` and their Polarized forms | override | unchanged (they ARE densities) |
| `RecentredAtomicDensity`, `ScaledAtomicDensity` | `ScalarFunction<double>` | `DifferentiableFunction<double>`; `ScaledAtomicDensity` holds its `itsF` as one |
| `TOrbital<T>` | `ScalarFunction<T>` | `DifferentiableFunction<T>` (implements) |
| `GaussianRF` | `ScalarFunction<double>` | `DifferentiableFunction<double>` (implements; or drop the face: no caller) |
| `ZeroField`, `ChannelDifference`, `SavedRealOrbital` | override | `DifferentiableFunction<double>` IF the facades' `Density` / `SpinDensity` / `Orbital` return the gradient face (§4c); otherwise drop |
| `OrthoNormalFunctionFitter` field | implements, never called | keep the honest implementation on the gradient face, or drop it (no consumer): the user's call |
| `VlocField`, both `BetaYlmField`s, `SampledField`, the three `Coordinate` fields, `SizedField`, scfrun's `ValenceDensity` | override (6 throw, 1 silent 0) | `ScalarFunction` only: **the throws and the silent 0 are deleted** |
| 25 test fields | stub `return 0` | the stub lines are deleted (26 lines; `KerkerMix`'s test density stays a density) |

**Option H2** (rejected below) leaves `tChargeDensity` on the value face and lets each density that can differentiate add the gradient face.

- The consumer must then CAST abstract→abstract per density.
- `tComposite_CD`'s capability is a run-time property of the blocks inserted into it.
- The throw only moves from `Gradient` to the cast.

It also keeps two densities with no gradient, when §3.1 shows they are a few lines each.  **H1 is recommended.**  Its hub diff is ONE
base-class line, and `tChargeDensity`'s own member list does not change, so `scripts/hub-interfaces.snapshot` moves by that line only.

### 4c. How consumers ask

| consumer | after |
|---|---|
| `DeltaGradientProjector<T>` | adds a non-virtual `Projections ProjectGradient(const DifferentiableFunction<double>&) const` (today's `ProjectField` body), and `ProjectGradField(const tChargeDensity<T>&)` calls it: a static bind, no cast.  Its `PairProjector` override `ProjectField(const ScalarFunction<double>&)` is reachable only through a matrix-free density's `Project(itsGrad)`, which no code path takes.  Options: (i) it throws, naming `ProjectGradient` (a marker on a dead path); or (ii) `PairProjector::ProjectField` takes `const DifferentiableFunction<double>&`.  Its ONLY caller is `tChargeDensity::Project`, whose `*this` is one under H1, and `qchem.ScalarFunction` sits below `qchem.BasisSet`, so there is no cycle; the cost is one test field (`IonicSADSeed.C:416`) gaining a gradient.  (ii) leaves no throw at all, but touches `PairProjector` (in qchem.BasisSet, a hub), so it is the user's call; (i) is the smaller diff. |
| GUI `qcb_gradient` | `MoleculeCalculation::Density()` (and `GetSpinDensity`, `Orbital`, `HOMO`) return `const DifferentiableFunction<double>&`.  The binding compiles unchanged (it calls `.Gradient`); **flag the binding owner anyway**: the sf_t typedef in `qchem_bridge.cpp:71` names the return type. |
| `ForceFacade` and `IonicSADSeed` audits | their `check` lambdas take `const DifferentiableFunction<double>&`.  The audits then FAIL TO COMPILE on a field that cannot differentiate, which is the point. |
| forwarders | hold their children as `DifferentiableFunction` (`StateView`'s `up` / `down`, `ScaledAtomicDensity::itsF`) or as `tDM_CD` / `tChargeDensity` (already one under H1). |

`SolidCalculation::Density()` and `AtomCalculation::Density()` may stay on the value face or move with the molecule's.  Under H1 every
density can answer, so there is no reason to keep them apart.

### 4d. Size

- About 60 files are touched; most are one-line deletions of stubs and throws.
- Two new implementations, each needing an FD gate: `PeriodicIrrepCD::Gradient` and `FourierMixCD::Gradient`.
- One hub base-class line, and the snapshot regenerated in a commit citing the ruling.
- No number moves: no production path calls `Gradient` on a field whose behaviour changes.  The seed's GGA iteration 1 keeps its exact
  call chain.
- Order: (1) the faces, with `tChargeDensity` on the new face and the two implementations plus their gates; (2) delete the throws, the
  silent 0 and the stubs (compile-driven); (3) the consumer signatures (§4c).

## 5. Questions for the user

1. H1 (every density differentiates: write the two missing gradients) or H2 (densities opt in)?  Lane A recommends H1.
2. The face's name: `DifferentiableFunction<T>`, `DifferentiableField<T>`, or another?
3. `DeltaGradientProjector::ProjectField`: keep a throw on the dead path (i), or move `PairProjector::ProjectField` onto the gradient
   face (ii, a qchem.BasisSet hub signature)?
4. Never-called honest implementations (`GaussianRF`'s 1-argument face, the ortho fitter's field): keep them on the gradient face or
   drop them?
