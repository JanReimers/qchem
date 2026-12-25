# Objects that save themselves: StateSink / StateSource (a design note)

DESIGN NOTE, RULED 2026-12-23 (see the end): now the plan, under execution by lane B.  No code is changed by the note itself.  It generalizes OOD V-STATE-SELF-SAVE and replaces the
`qchem.HDF5.Blaze` helper of OpenWork 3J (held at the user's word, below).  If the ruling is "go", it becomes the plan and moves to
`doc/Records/` when the last step lands.

The user, 2026-12-23: *"last week we discussed something like void ρ::Save(ostream& or file& or something generic like that) const;  The
same should apply for other classes that need to save internal/encapsulated data."*  And on the abstract sink: *"Yes that looks good.
StateSink& is our abs. interface?  If yes that is perfect.  Then when in compatible HDF6 comes out we just write a new driver derived from
StateSink and we have SOLID::OCP working for us."*  Earlier (2026-12-14, V-STATE-SELF-SAVE): *"don't try pry the D/W out of the CD, do
Chargednsity->SaveMe(some HF5 file handle)."*

## 1. What the code does today (facts, file:line on lane-b-solid-iterate)

- ONE writer and ONE reader, both in the policy layer: `WriteState` / `ReadState` (`src/Calculation/SCFState.C:183`, `:189`; bodies in
  `Imp/SCFState.C`), the only `qchem.HDF5` client.  The writer is handed `StateBlock`s (`SCFState.C:92`: the irrep, the basis block, the
  orbitals, the basis's cached S, the weight, a solid's extras) built by `tCalculation::StateBlocks` (`Imp/Calculation.C:713`).
- The writer PRIES: it casts each block's orbitals to `Orbitals::TOrbitals<U>` (`Imp/SCFState.C:258`), reads C, ε, f through
  `TOrbital<U>`, and rebuilds D = Σ f c c† itself (`:319-347`; `BlockD`, `:266-295`).  It never asks the density.
- The reader returns ONE all-complex record: `SavedBlock` holds `mat_t<dcmplx>` D, S and C (`SCFState.C:117`), because
  `H5::Group::ReadComplex` promotes a real dataset (`src/Common/Imp/HDF5.C:219`).  A real block is narrowed back later, behind a realness
  refusal (`CheckedBlockDensities`, `Imp/SCFState.C:716-733`).  So a real molecule's D, S and C live as complex in memory in between --
  against the 2026-12-14 ruling that structure and scalar type are orthogonal.  ON DISK it is already right: each block carries a `real`
  attribute and D, C, S are written at the block's own scalar (`Imp/SCFState.C:319`, `:350`, `:409`).
- The restore: one shared core (`CalculationImp::RestoreStart`, `Imp/Calculation.C:1029`: judge the fingerprint, then
  `CheckedBlockedDensity`), then a per-kind tail: atom `PrepareRestart` (`AtomCalculation.C:649`), molecule (`MoleculeCalculation.C:1337`,
  `MakeDensityFrom` `:682`), solid `RestoreDensity` (`Imp/SolidState.C:241`, with the Shubnikov `ProjectSpinPairs`).  All three end in
  `DensityOnBlocks<T>` (`Imp/StateDensity.C:10`), which builds a `tBlocked_CD<T>` through the `ChargeDensity::DensityMaker`.
- The geometry carry (`CarryToMovedAtoms`, `LowdinCarry`, `CarryOnto`, `SCFState.C:220-237`) and `SnapshotState` work on the same
  all-complex record.
- Producer settings: the facade builds a `StateFingerprint` (refuse / warm / record maps, `SCFState.C:70`) from free functions that read
  the structure, the electrons and the basis (`AddStructure`, `AddElectrons`, `AddBlocks`, `AddLMultiplets`, `:151-161`), plus each
  kind's own keys (atom `:546`, molecule `:1236`, solid `Imp/SolidState.C:60-148`).  `CompareFingerprints` refuses on any refuse-key
  difference and reports warm ones (`Imp/SCFState.C:218-240`).
- The file: format `qchem-state 2.0` (`Imp/SCFState.C:14`); root attributes (format, kind, summary), `/fingerprint/{refuse,warm,record}`,
  `/blocks/<b>` (attributes ms, irrep, weight, real, n, nmo; datasets D, C, eps, f, S, one per extra).  The reader also takes any `2.x`
  and the solid's `qchem-solid-state 1.x`, with fingerprint migrations (`RecordOnlyLegacy` `:433-455`, `MigrateSolidFingerprint`
  `Imp/SolidState.C:152-200`).  Nine vendored states in `decks/states/` (50 kB to 6.4 MB), read by `src/Calculation/tests/SolidState.C`
  (`:597`, and every file in the directory at `:621-640`), the GPW panel (`IntegrationTests/GPW/Panel.C:28-41`) and three panel decks.

## 2. The faces

```
// qchem.StateSink: where an object writes what it must keep.  Abstract, data-free; a FORMAT is a driver.
class StateSink
{
public:
    virtual ~StateSink() = default;
    //! A named sub-scope (a group, a directory): the CALLER opens it, the object writes one level in.
    virtual std::unique_ptr<StateSink> Open(const std::string& name) = 0;
    virtual void Write(const std::string& name, const rvec_t&) = 0;
    virtual void Write(const std::string& name, const cvec_t&) = 0;
    virtual void Write(const std::string& name, const rmat_t&) = 0;     // row-major on disk, whatever Blaze's storage order
    virtual void Write(const std::string& name, const mat_t<dcmplx>&) = 0;     // {r,i} compound in the HDF5 driver (h5py: complex128)
    virtual void Write(const std::string& name, const std::vector<std::int64_t>&) = 0;
    virtual void SetAttr(const std::string& name, double) = 0;
    virtual void SetAttr(const std::string& name, std::int64_t) = 0;
    virtual void SetAttr(const std::string& name, const std::string&) = 0;
};
// qchem.StateSource: the matching read face.
class StateSource
{
public:
    virtual ~StateSource() = default;
    virtual std::unique_ptr<StateSource> Open(const std::string& name) const = 0;     // THROWS if absent (Has first)
    virtual bool Has(const std::string& name) const = 0;
    virtual std::vector<std::string> Children() const = 0;
    virtual bool IsComplex(const std::string& name) const = 0;
    template <class T> mat_t<T> ReadMatrix(const std::string& name) const;   // over the virtuals below; see the scalar rule (§5)
    virtual rmat_t ReadRealMatrix   (const std::string& name) const = 0;     // THROWS on a complex dataset: never narrows
    virtual mat_t<dcmplx> ReadComplexMatrix(const std::string& name) const = 0;     // a real dataset is PROMOTED (stated: §5)
    ... vectors, int64, attributes, AttrNames, the same way
};
```

- **The writes are typed, not flat buffers** (`rmat_t` = `mat_t<double>`; a Hermitian `hmat_t<T>` such as D passes as its dense copy, or
  gets its own overload if the copy shows in a profile).  The saver hands its Blaze matrix; the driver owns the on-disk order (row-major, h5py's) and
  the complex layout.  No saver flattens by hand (today's `C[a*nmo+i]=c[a]`).
- **No HDF5 type in either face**, and no `Outcome`: past the opening of the file, a missing dataset in a file that claims to be ours is a
  broken file and THROWS with the path (today's rule).  Opening is the driver's factory and returns an `Outcome` (a missing or foreign file
  is the ordinary "nothing saved yet").
- **Drivers**: `H5StateSink` / `H5StateSource` over `qchem.HDF5` (today's layout, §7); `MemoryStateSink` / `MemoryStateSource` (a tree of
  maps in RAM) for unit tests: every saver gets a save → load round trip with no file, and a test can assert what was written by name.  A
  new format is one new driver pair and nothing else: the user's "HDF6" OCP case.
- **Where the faces and drivers live**: §6.

## 3. The pattern: the run report's, with the sink passed explicitly

The caller opens the scope; the object writes one level in and never chooses a path above its own.  Unlike the report the sink is an
explicit argument, not a process global: a state file is an object the caller owns (a checkpoint, a geometry series, two states open at
once to compare), and `void Save(StateSink&) const` is the shape the user named.

```
void tCalculation<T>::SaveState(const std::string& path) const        // the facade: the file, the root, the order
{
    auto file = H5StateSink::CreateFile(path);                         // the driver, chosen in the policy layer
    WriteSummary(*file);                                               // format, kind, summary (root attributes)
    Fingerprint().Save(*file->Open("fingerprint"));
    auto blocks = file->Open("blocks");
    for (const auto& [b, irrep] : Blocks())                            // the facade knows the block order and keys
    {
        auto blk = blocks->Open(std::to_string(b));
        Basis().SaveBlock(irrep, *blk);                                // ms, irrep, weight, real, n, S, a solid's k
        Density().SaveBlock(irrep, *blk);                              // D, at its own scalar
        WaveFunction().SaveBlock(irrep, *blk);                         // C, eps, f (nmo)
    }
}
```

## 4. Who saves what (and the hub faces it touches)

| object | writes | face | tier-1 hub? |
|---|---|---|---|
| the facade (`Calculation`) | file, root attributes, block order, the fingerprint's kind keys | policy layer | no |
| the CHARGE DENSITY (`tBlocked_CD` → each `IrrepCD`) | D per block, at its scalar | `ChargeDensity` / `tDM_CD<T>`: `SaveBlock(Irrep, StateSink&) const` | **yes** |
| the WAVE FUNCTION → its `Orbitals` | C, ε, f per block | `WaveFunction`: `SaveBlock(Irrep, StateSink&) const`; `Orbitals::Save(StateSink&) const` | **yes** (WaveFunction); Orbitals no |
| the BASIS SET → its irrep block | n, the cached S, the block's identity (ms, irrep label, weight, a solid's k) | `BasisSet` / `IrrepBasisSet`: `SaveBlock(Irrep, StateSink&) const` | **yes** |
| the STRUCTURE | Z, positions; a cell's matrix; a lattice's k divisions | `Structure::Save(StateSink&) const`, `Lattice_3D::Save` (not a hub) | **yes** (ruled 2026-12-25, "Yes, add it"; §8 step 4) |
| the basis's fingerprint | shellL, exponents, coefficients, components (today `AddBlocks`, `AddLMultiplets`) | through the basis's `Save` (a `fingerprint` scope) | **yes** (same face) |

- **The density first**: it is the restore's payload (every restore ends in `DensityOnBlocks`), it closes V-STATE-SELF-SAVE's "pry" (no
  cast to `TOrbitals<U>`, no Σ f c c† outside the density's own contraction engine: the IrrepCD ruling of 2026-12-19, V-BLOCK-DENSITY-SEAL),
  and the density already holds D.  Then the orbitals (the GUI's and `AdoptSavedOrbitals`'s), then the basis (S and identity), then the
  fingerprint pieces.
- **Three hub faces change** (`ChargeDensity`, `WaveFunction`, `BasisSet`): a DESIGN DISCUSSION per CLAUDE.md, which this note is.  Each
  gains a const `Save...` member and the matching restore entry (§5); nothing is removed in the same step.
- **An open physics question the density step must answer**: today the saved D is Σ f c c† of the FINAL ORBITALS.  The SCF's charge
  density at the end of the loop may be the MIXER's output (Pulay on D), not that sum.  Which D is "the state" (the restart restores it, so
  a converged run must restore at its answer)?  Proposal: the density saves the D it holds, and the facade saves only a CONVERGED density's
  state or the D the run's final orbitals made (the same as today, through the density's own contraction); the step measures the
  difference on the vendored states before it lands.
- **W is not saved** today and stays unsaved (forces recompute it).

## 5. The restore side, and the scalar per block

(As proposed.  §8 step 5 says what was built, and why there is no `Load`.)

- **A factory from a source**: `ChargeDensity::DensityMaker::Load(const StateSource& block, basis block, Irrep)` returns the
  `tDM_CD<U>` at the RUN block's scalar U (the factory owns the concrete wiring, CLAUDE.md "constructors pass concrete objects").  The
  orbitals likewise (`Orbitals::Load`).  The three per-kind restore tails collapse onto one: read, judge, load per block, and the kind adds
  only what is truly its own (the solid's k match and the Shubnikov spin-pair projection).
- **Producer-settings refusals stay** where they are and run FIRST: the facade reads `/fingerprint`, `CompareFingerprints` refuses or
  warns, and only then are blocks loaded.  The realness refusal (a complex saved D restored onto a real run block whose imaginary part
  exceeds 1e-12 of its scale) moves into the density's `Load`, the one place that knows both scalars.
- **Each saver writes its own scalar** (a real block writes `rmat_t`, a complex one `mat_t<dcmplx>`), which the file already does.  On read:
  - saved real, run real: `ReadRealMatrix`, never promoted (today's promotion goes);
  - saved complex, run complex: `ReadComplexMatrix`;
  - saved real, run complex (a forced-complex restart, a TRIM block now complex): promoted, by the reader, stated in the restore record;
  - saved complex, run real: the realness refusal above, else the real part.
  This REPLACES the scalar fix that was folded into the `qchem.HDF5.Blaze` helper (OpenWork 3J).  Gate: a molecule save → restore keeps
  `double` blocks end to end (no `mat_t<dcmplx>` on the path), a solid keeps `dcmplx`, and a real-at-TRIM solid keeps `double`.
- **The carry and the snapshot** (`CarryToMovedAtoms`, `LowdinCarry`, `SnapshotState`) move off the all-complex `SavedState` record onto
  per-block typed data (a `MemoryStateSource` is a natural in-RAM carrier for a snapshot).  `SavedBlock`'s three `mat_t<dcmplx>` go.

## 6. Where the faces, the drivers and the Blaze overloads live (revisits the 3J placement)

The 3J ruling ("go with the helper beside SCFState") was made when the only caller was SCFState.  With self-save the CALLERS are the
density (qcChargeDensity), the wave function (qcWaveFunction), the orbitals (qcOrbitals), the basis (qcBasisSet) and the structure
(qcStructure), so the face must sit below all of them, and it carries Blaze types (§2).  **The 3J placement needs re-asking.**

| option | faces | HDF5 driver | memory driver | new arrows in the library graph |
|---|---|---|---|---|
| (a) faces in qcMath | `qchem.StateSink` in src/Math (std + Blaze only, no HDF5) | policy layer, beside SCFState (the 3J ruling survives for the driver) | qcMath | **none** (every saver already links qcMath; the policy layer already links qcCommon) |
| (b) a new library `qcState` (src/State) | qcState | qcState, and `qchem.HDF5` MOVES there from qcCommon | qcState | qcState → qcMath, qcState → qcCommon; qcChargeDensity, qcWaveFunction, qcOrbitals, qcBasisSet, qcStructure → qcState (most collapse in the reduced graph through qcBasisSet) |
| (c) faces in qcCommon | flat buffers + shape (no Blaze) | qcCommon | qcCommon | none, but every saver flattens by hand again: the problem 3J was opened for |
| (d) faces in qcCommon with Blaze | qcCommon imports qcMath | qcCommon | qcCommon | qcCommon → qcMath: qcCommon stops being the leaf |

Lane B's reading: **(b)**, then (a).  (b) names the concept, keeps serialization out of the math library, and puts the format and its one
system dependency (`hdf5_serial`) in one place, where a second format's driver obviously goes; HDF5 leaving qcCommon also lightens the
leaf every library links.  (a) is the cheapest (no arrow at all) but asks a reader to look for a file-format face in qcMath.  (c) undoes
the point; (d) breaks the leaf.  The decision is the user's.

## 7. The file layout, and the states already on disk

- **The HDF5 driver writes TODAY's layout, name for name** (`qchem-state 2.0`: root attributes, `/fingerprint`, `/blocks/<b>` with D, C,
  eps, f, S and the extras).  Each object's scope is a group that already exists (the block group), and the names it writes are the
  dataset names already used, so the self-saved file is the same file.  No version bump is needed; the format string stays `2.0` until a
  field is ADDED (a minor bump, read optionally, as now).
- **Every existing file keeps reading**: the 2.x and solid 1.x readers, and the fingerprint migrations (`RecordOnlyLegacy`,
  `MigrateSolidFingerprint`), stay in the facade's read path; they are fingerprint-level and format-level, not per object.  The nine
  vendored states in `decks/states/` need no refresh (none is rewritten; CLAUDE.md: a refresh is an explicit `cp` the cold gate prints).
- **Gate**: `src/Calculation/tests/SolidState.C`'s every-file read (`:621-640`) runs before and after each step; a save → load of each
  vendored state through the new path gives the same D, S, C, ε, f to the bit (a re-ordered row-major copy is exact), and a file written
  by the new path reads in the OLD reader (byte layout aside, the same groups, datasets and attributes; checked with the HDF5 driver's
  `Children` / `AttrNames`).

## 8. Steps, if the ruling is "go"

1. The faces, the memory driver and the HDF5 driver (placement per §6); `WriteState` / `ReadState` route through them with no change to
   the file.  Gate §7.  (No hub change.)
   ✅ BUILT 8fd4e3fcb (2026-12-23): `src/State` = `qchem.StateSink` (faces), `qchem.StateSink.HDF5` (the factories are
   `H5StateSink::CreateFile` / `H5StateSource::OpenFile`: a static `Open(path)` would hide the scope `Open(name)`), `qchem.StateSink.Memory`,
   and `qchem.HDF5` moved in from qcCommon; UTState 7 tests; every vendored state reads unchanged (short 0 moved of 2708).
2. The scalar per block (§5): the typed reads, `SavedBlock` per scalar, the carry and the snapshot per block.  Gate §5.
   ✅ BUILT 1cf6f352e (2026-12-24): `SavedMatrix`, a one-of-N record (real or complex, exactly one filled), holds a `SavedBlock`'s D, S and C;
   `ReadState` reads each at the scalar it was written in, and `CheckedBlockDensities` answers at the RUN block's scalar (a complex save on a
   real run must pass |Im D| <= 1e-12 x max(1, largest |D|)).  The file is unchanged (qchem-state 2.0, no format bump).  Gates:
   `SolidState.EachBlockReadsBackAtTheScalarItWasSavedIn`, `SolidState.EveryVendoredStateReadsEachMatrixAtItsWrittenScalar` (9 files, 37 blocks
   real, 0 complex), `SavedStateKeys.AMoleculesRealBlocksStayRealFromTheFileToTheRestoredDensity`.  Movers, all roundoff from the restored
   blocks' real arithmetic: 3 short (|dE| <= 3e-10 Ha, iterations +-2), 1 panel (beta-MnO2 raster pilot, 1e-10 Ha: the cold stage is
   identical, the first restored iterate differs by 9e-12).
3. The density saves and loads itself (hub `ChargeDensity`, after the user's yes on §4): `WriteState`'s cast and Σ f c c† go; the
   "which D" measurement (§4) first.  Closes V-STATE-SELF-SAVE's pry.
   WHICH D (read 2026-12-24, before any code): the two candidates are ONE density.  Since 2026-11-09 the iterator's working density is the
   diagonalisation's output C f C† on every driver (a D-mixer keeps its mixed D_in to itself), and the reported E is E_KS of that density
   (`SCFIterator.C`, "THE ENERGY OF THE IDEMPOTENT D_out").  `EnergyDensityIsTheOutput` asserts held D = Σ f c c† to 1e-10 N where the energy
   is evaluated; the RelChecked tier of 2026-12-24 (b005b302, asserts live) passes 2748/2748.  The GDM line-search row reads its energy without that
   assert before 2026-12-24 (added with the gate below).
   MEASURED 2026-12-24 (`SavedDensity.*`, UTCalculation; E at the D read back from the file, on the run's own Hamiltonian, against the
   reported E): O atom HF / LDA, O₂ triplet PBE0 under DIIS / GDM / Ladder, Si k222 Null / GDM / kT 0.02, Si k311 (complex blocks), each
   converged AND stopped after 4 iterations (where E is first order in dD): |dE| <= 6e-14 Ha, |saved D - held D| <= 5e-16 in all 18.
   Control: a D 0.1% off in one block moves E by >= 1.5e-4 Ha.  So either is the state, and nothing about the file changes.
   THE SAVE HALF (built 2026-12-24): `tDM_CD<T>::SaveBlock(const Irrep&, StateSink&) const` (hub, ruling below, point 3) writes the block's
   "D" at its own scalar, without the Brillouin-zone weight a held block carries (the file's convention); the composite forwards to the
   block of that label, whatever its scalar.  The facade hands `WriteState` a `BlockSaver` (`Calculation::MakeBlockSaver`), which builds the
   density ONCE per save from the CURRENT orbitals (`WaveFunction::MakeChargeDensity`) and lets it save itself.  It must not be the kept
   stage density: a runctl checkpoint comes mid-SCF, where an atom still keeps the PREVIOUS stage's (a file whose D is not its C's, written
   with no error) and a molecule or solid keeps none.  Gate `SavedDensity.ASaveInsideALaterStageHoldsTheDensityOfItsOwnOrbitals`
   (O atom, O₂, Si k311: |D - Σ f c c†| <= 3e-16, stage 1's D is >= 3e-3 away), red on that version.
   THE LOAD HALF moves to step 5: `DensityMaker::Load` (§5; not a hub) has no caller until the three restore tails collapse onto it.
   Until then the realness refusal stays in `CheckedBlockDensities`.
   FULL TIERS (bbf20af3e, merged with land159, whose file is qchem-state 2.1): short 2774/2774, panel|periodic 33/33.  Movers against
   land159, both restarts from a file: `GPW_NaF.Γ_Imp_eqColdStart_Panel` 3e-10 Ha, `SolidState.GDMResumeReadsTheRowEnergyItsLineSearchJustBuilt`
   12 -> 11 iterations.  Roundoff, by experiment: six nudges of the saved D by <= 1.5 units of 2.2e-16 per element (uncommitted code, step 3's own D as
   the start) gave 12-17 iterations and up to 2.3e-8 Ha on the same two, every run passing.
4. The orbitals and the wave function (hub `WaveFunction`); the basis block and its fingerprint (hub `BasisSet`); the structure.
   BUILT 2026-12-24.  `WriteState` writes the framing and the fingerprint and opens one scope per irrep; the run's objects fill it
   (`Calculation::MakeBlockSaver`): `BasisSet::SaveBlock` (ms, irrep, weight, real, n; a Bloch set's k), `tDM_CD::SaveBlock` (D),
   `tWaveFunction::SaveBlock` → `Orbitals::Save` (nmo, C, eps, f).  The writer's cast to `TOrbitals<U>` is gone.  The basis's LMultiplets
   write themselves (`AoLMultipletSource::SaveLMultiplets`); which of their keys must match on a restart stays in `SCFState`.
   A block's description holds nothing that depends on a raster: one GPW block serves several basis sets.
   S IS NO LONGER WRITTEN, NOR READ (format 2.2; §4's table had the basis save it).  MEASURED first: the saved S against the run's own at
   the restore, max |dS| over every block: 0 on five of the seven vendored states that hold one, 4.0e-15 on MnO2 dD_U0, 2.0e-14 on NiO k222
   (the other two are 1.x files, with none); 0 on every state UTCalculation writes and restores.  Its one reader in a live path,
   `SolidCalculation::AdoptSavedOrbitals`, takes the run's own S.  `LowdinCarry` and `CarryOnto` on a SAVED state, the only code that
   needed the OLD basis's S, had no caller and are deleted; a geometry step moves its live density (`tDM_CD::MoveOnto`, both rules).
   THE FILE IS OTHERWISE UNCHANGED: B atom, H2O C2v, H2O molopt PP, Si k311 written by the old and the new writer agree in every
   dataset and attribute bit for bit, but for `created`, `format` and the missing S.
   Gates: `BasisSaveBlock.*` (UTGaussian_BS, UTLattice_BS), `SavedStateKeys.EveryBlockHoldsTheBasisTheDensityAndTheOrbitalsAndTheyAgree`,
   `SolidState.EachBlockHoldsItsKItsDensityAndItsOrbitalsAndTheyAgree` (the saved C and f make the saved D to 1e-12: different objects wrote them).
   Sweeps, on the merge with land162: short 0 of 2747 compared tests moved against land162's own log; `panel|periodic` 33/33.  The layout gate
   `SolidState.FileLayoutIsWhatTheDocSays` still expected 2.1, the short tier's one failure; it now expects 2.2 and no S.
   THE STRUCTURE, 2026-12-25 (its own commits after step 4).  `qchem.Structure` is a protected face (joined 2026-11-04), so §4's "tier-1 hub? no" was
   wrong and it was asked separately; user 2026-12-25, "A Save member seems cleaner than external code iterating over atoms.  How does UnitCell get
   saved?", then "Yes, add it".  `Structure::Save` writes `Z` and `positions`; `UnitCell` overrides it and adds `cell` (rows = a_i), which the solid's
   `AddSolidKeys` used to pull out by hand.  "Also Lattice has Nx,Ny,Nz which decide the k grid.  SO these should also be saved.": `Lattice_3D::Save` =
   its unit cell + `kMesh`.  The facade's hook `SaveStructure` writes the structure, a solid's its lattice; `AddStructure` files what was written by class.
   One NEW key: `lattice.kMesh`, REFUSE.  Before it only the resulting `blocks.k` / `blocks.weight` were recorded, which already refused another mesh;
   a file without the key is judged by those, as before.  Not saved per site, by either route: `Site::netCharge`, `Site::spinFlip` (OpenWork §3, the
   restart-fingerprint row).
5. The three restore tails collapse (§5).
   BUILT 2026-12-25 (e8b549917).  ONE RESTORE for every kind, in the facade's typed base: `tCalculation<T>::RestoreStart` judges the state
   (`JudgeRestart`), builds its density on the run's basis, records the restart, keeps the saved GDM history, and holds the state and the density
   as the RESTORED START (`TakeRestoredStart` / `ReturnToRestoredStart` / `DropRestoredStart`).  It replaces the atom's blocked D, the
   molecule's saved-state carry and the solid's `restoredD`.  A density from a saved state is one function, `RestoredDensity<T>`
   (`qchem.StateDensity`): the shared checks, the kind's composition (`ComposeRestored`: the solid's Shubnikov pairs, nothing for the
   others), then `DensityOnBlocks`.  The three `ViewState` bodies share `MakeViewParts`.
   `DensityMaker::Load` AND `Orbitals::Load` ARE NOT BUILT, against §5's sketch.  Three things act on the D between the file and a density:
   a spinless save widened onto a polarized run (`WidenSavedSpin`), the Shubnikov pair projection, and a band view's D, which comes from no file.  So
   a matrix has to exist first, and `SavedMatrix` (step 2) already is that matrix at its own scalar; a `Load` would be a second path
   beside it.  The realness refusal therefore stays in `CheckedBlockDensities`, the one place that knows both scalars.
   THE k CHECK IS EVERY KIND'S: the solid's own match moved into `CheckedBlockDensities` (size, spin and k; a mismatch throws).  It matters
   for a state without irrep labels (1.x), whose blocks pair by position.  Gate
   `SavedStateKeys.AnUnlabelledBlockAtAnotherKIsABrokenInvariantNotARestore`.
   `SavedBlock::S` IS GONE, with `CarryToMovedAtoms` and `WithOverlaps`, whose only work was to fill it: under `CarryRule::AO` a restart at moved
   atoms leaves D as it is.  The fixed-D audit reads S from the run's basis.  The carry's measurement table moved to `CarryRule` (`qchem.SCFState`).
   FULL TIERS (tested tree = e8b549917, on land163): short 2789/2789, 0 of 2752 compared tests moved against land163's log; `panel|periodic`
   33/33, 0 of 31 moved against step 4's; RelChecked saved-state / density / GDM / restart / facade suites 537/537.  The state files of B atom,
   H2O C2v, H2O molopt PP and Si k311 equal the previous writer's in everything but `created`.
   REMAINDER: the in-memory snapshot (`SnapshotState`) still forms its D from the orbitals (`doc/OOD-SOLID-Cleanup.md` V-STATE-SELF-SAVE).

Each step: short tier + `ctest -L "panel|periodic"` (the restores are panel anchors) + RelChecked, the vendored-state reads unchanged.

## RULED 2026-12-23 (user, through the controller)

Verbatim: *"1. looks good, what is the question? 2. b, 3) 3. Agree with those hub changes. 4. All I can say on this one  is whichever D
ends being least confusing for the user.  I suspect that does not help you though.  Too vague!"*

1. The faces of §2: approved.
2. Placement: **(b)**, a new library `qcState` (src/State), and `qchem.HDF5` moves into it from qcCommon.
3. The hub changes of §4 (`ChargeDensity`, `WaveFunction`, `BasisSet`), in §8's order: approved, the BasisSet one with the user aware it
   meets the basis-has-three-faces rule.  The controller's reading for the basis step: keep its part to SELF-DESCRIPTION (n, identity,
   fingerprint), and RECOMPUTE S on restore rather than save it, unless the measurement shows saving S matters.
4. Which D: "whichever D ends being least confusing for the user".  The controller's reading, adopted as the density step's GATE: a
   restore of a converged state reproduces the energy the saved run REPORTED, at its first iterate, to roundoff.  Step 3 measures both
   candidates (the density's own D, the final orbitals' Σ f c c†) on the vendored states, reports the first-iterate E beside the
   producer's printed Etot, and takes the one that matches; if neither matches for some kind, the numbers go back to the user.

Execution: after R5, steps 1-5 of §8, each its own landing with a short + `panel|periodic` sweep and the vendored states read unchanged;
the hub snapshot commit cites this ruling.

## Questions for the user (answered above)

1. The faces as sketched in §2 (typed Blaze writes, nested `Open` scopes, throw past the file's opening)?
2. Placement (§6): (b) a new `qcState` library with HDF5 moved into it, (a) faces in qcMath with the HDF5 driver beside SCFState, or other?
3. The three hub faces (§4: `ChargeDensity`, `WaveFunction`, `BasisSet` each gain a const `Save...` and a restore entry), in the order of §8?
4. Which D is the state (§4): the density's own D, or the final orbitals' Σ f c c† computed by the density?
