# Density mixing's home, and a Hamiltonian term's name (design note, lane B, 2026-12-22)

Two OOD rows, one note, because the second is a prerequisite of the Reporting split's R7 and both touch the SCF layer:
**V-MIXER-HOME** (the density mixers live in the density library, so `qchem.HandOff` sits in qcCommon) and **V-TERM-NAME-FROM-WRITE**
(a Hamiltonian term is named by printing it).  Asks at the end.  Part 1 BUILT 2026-12-22 on lane-b-density-mixing (a973d8935): module names below are the pre-move ones.

## 1. The mixers leave qcChargeDensity

### Why HandOff is in qcCommon (the user's question: a DAG reason, or a design flaw higher up?)

`qchem.HandOff` (a 3-string `HandOffRequest` and the one `[handoff]` print line) says it lives in qcCommon "because both
qcSCFAccelerator and qcChargeDensity report through it and neither may see the other".  The qcChargeDensity reporters are the MIXERS.
A mixer is SCF iteration machinery: it extrapolates between iterates, keeps a history, and hands off between regimes.  The density
library's job is ρ[D] and its contractions.  So the DAG tension is real, and its source is the mixers' home, not the DAG.

### What the mixer cluster is (measured on lane-b-c-light)

| module | what it is | imports from qcChargeDensity |
|---|---|---|
| `qchem.ChargeDensity.DensityMixer` (+ Imp) | `tDensityMixer<T>`, `tAdaptiveMixer<T>`, `MixSignals`, `KerkerParams`/`PulayParams`, the factories | `qchem.ChargeDensity` (hub) |
| `…Internal.LinearMixer` | linear and Pulay D-mixers | none beyond DensityMixer |
| `…Internal.FieldMixer` (+ Imp) | `GField`, `DensityGSpace`, `KerkerPreconditioner`, `FieldExtrapolator` (takes a hand-off) | hub, FourierMixCD |
| `…Internal.FieldExtrapolators` (+ Imp) | `NoExtrapolation`, `PulayExtrapolation` | FieldMixer |
| `…Internal.GSpaceMixer` (+ Imp) | the ρ̃ mixer (per-channel filters, one extrapolator) | DensityMixer, FieldMixer, PolarizedMixCD |
| `…Internal.PolarizedMixCD` | the (ρ,m) / (↑,↓) channel pair presented as a density | FieldMixer |
| `qchem.ChargeDensity.FourierMixCD` (+ Imp) | the mixed field presented as a density (ρ, AnalyticFourier, RasterValuedField, cDM_Sourced_CD, cDM_SourceSink) | hub |

About 975 interface lines + 640 Imp lines; 3 test files (KerkerMix 17 tests, JointPulay 6, MixerParity 3).

- **Self-contained.** Nothing else in qcChargeDensity imports any of these; outside it, only the SCF iterator does
  (`SCFIterator.C`, `LoopDriver.C` import `qchem.ChargeDensity.DensityMixer`), and Calculation through it.
- **Never needs D.**  The D-mixers work through the hub's `tMixableDensity<T>` (Axpy, Dot, MakeCopy, GetChangeFrom); the field mixers
  are SEATED with D through `cDM_SourceSink` (the write side).  No mixer reads a density matrix out of a density (IrrepCD never hands
  D out, and nothing here asks it to).
- **Crosses no other library's internals.**  From qcBasisSet it imports only exported faces (`GSpaceDensityProjector`,
  `RasterDensityProjector`, `G_FieldEvaluator`, `Orbital_DFT_IBS`); the rest is qcMath, qcMesh, qcStructure, qcCommon.
- **No hub change.**  The hub `qchem.ChargeDensity` re-exports none of these modules, and every face the cluster uses or implements
  (`tMixableDensity`, `ρ`, `SpinResolved_CD`, `cDM_Sourced_CD`, `cDM_SourceSink`, BasisSet's `AnalyticFourier` / `RasterValuedField`)
  stays where it is.  Implementing a hub face from another library is ordinary.  `HubInterfaceAudit` should not move.

### The proposal: a library qcDensityMixing; HandOff to qcSCFAccelerator

1. **New library qcDensityMixing** (`src/DensityMixing/`), linking qcChargeDensity and qcSCFAccelerator.  The whole cluster moves into it as a
   unit, the three test files into a `UTDensityMixing` (added to `allTests`).  Module names `qchem.DensityMixing.*`, namespace
   `qchem::DensityMixing`; the iterator's two imports change.
2. **`qchem.HandOff` moves into qcSCFAccelerator**, its lowest remaining user; qcDensityMixing and the qchem library see it there.  qcCommon
   loses the module.  `PrintHandOff`'s `std::cout` goes with R5 (one console sink) wherever it lands.
3. **Ordering:** after the small qcCommon branch (RunPolicy, Accuracy), before the Reporting split; delete-and-move only, 0 movers.

**Why a library and not the alternatives:**
- *Into the qchem library, beside the iterator:* shorter, but the qchem library is the POLICY layer (CLAUDE.md: framework vs policy).
  Kerker/Pulay mixing is framework: any SCF can use it, and the stage recipe (`ResolveStageMixer`) is the policy that picks one.
- *Into qcSCFAccelerator:* one "SCF convergence" library, but it would make the Fock accelerators depend on qcChargeDensity, which they
  do not need today (they link only qcLASolver, qcSymmetry, qcStructure, qcMath, qcCommon).
- *Leave FourierMixCD / PolarizedMixCD behind as "densities":* they ARE ρ faces, but only the mixers make them, and FieldMixer and
  GSpaceMixer import them; leaving them would keep a qcChargeDensity → mixer-internals edge or need them renamed out of `.Internal.`.

**Larger question, NOT proposed now:** the SCF iterator itself (`src/SCFIterator`) is compiled into the qchem library.  It is machinery
too, and a qcSCF library (iterator + mixers + accelerators) would be the end state.  Noted only so this step does not block it.

## 2. A Hamiltonian term's name (V-TERM-NAME-FROM-WRITE; prerequisite of Reporting R7)

`CollectResponse` (`src/Hamiltonian/Internal/Imp/HamiltonianImp.C`) and `Mixed.C`'s missing-response list stream a term through
`Streamable::Write` into a string to name it in a refusal.  What `Write` prints is prose for a console listing, with indentation,
newlines and sometimes run state: `"    Kinetic energy 1/2<p^2>.\n"`, `"    Coulomb potential ro(r_2)/r_12\n"`, `"    Dispersion
D3(BJ) (... fit): E_disp = ... Ha"`.  So a refusal message carries that layout, and rewording a listing changes a user-facing error.

**The proposal:** a pure `virtual std::string Name() const` on the term faces (the three in `qchem.Hamiltonian` that carry `Role()`),
returning the canonical `<Operator>_<Theory>[_<Variant>]` name (`Vee_HF`, `Vxc_DFT`, `Ven_PP_Local`, CLAUDE.md naming); a composite
(`Mixed`) answers its own name, not a concatenation.  The two refusal sites use it.  It is a tier-1 hub change (Hamiltonian): it needs
your ruling, and the snapshot commit cites it.  Then R7 can remove `Write` without losing the refusals' names.

**Not proposed:** deriving the name from `Role()` (a role is several terms: Exchange is Vxc_HF, Slater, a libxc part) or from the
class name (types are not user vocabulary).

## Rulings (user, 2026-12-22, lane B's session)

- Both asks: "Yes for both."
- The library's NAME: the user asked whether qcDensityMixing is more specific and accurate, "or are we mixing other things in addition to
  ρ?"  Checked: every mixer mixes a DENSITY in one of its representations -- the density matrix D (the linear and Pulay D-mixers, through
  `tMixableDensity`), the field ρ̃(G) (Kerker, the G-space mixer), and the spin channels (ρ,m) or (↑,↓) (PolarizedMixCD).  No potential
  is mixed (V_H is only presented from the mixed ρ), and the Fock-matrix DIIS lives in qcSCFAccelerator.  So the library is
  **qcDensityMixing** (`src/DensityMixing/`, `qchem.DensityMixing.*`, namespace `qchem::DensityMixing`, `UTDensityMixing`); the name
  also separates it cleanly from the Fock accelerators.

## Asks (answered above)

1. The mixers move as one cluster into a new library **qcDensityMixing** (above qcChargeDensity and qcSCFAccelerator), and `qchem.HandOff`
   moves into **qcSCFAccelerator**: yes / another home?
2. **`Name()`** on the Hamiltonian term faces, the canonical term name, used by the two refusal sites: yes (a tier-1 hub addition)?
