// File: Calculation/SetupDecisions.C  The STRUCTURE-NEUTRAL decisions of a run setup, in ONE place every setup calls
// (doc/OOD-SOLID-Cleanup.md V-FACADE-SETUP).
//
// MoleculeSetup and SolidSetup each re-derived the same decisions in their own words, so a fix to one (the multiplicity-1 odd-count
// refusal, f59c7f65) had to be checked by hand against the other.  What is decided here reads PROPERTIES of the run -- an electron
// count, a multiplicity, whether the structure repeats, the run's pseudopotential set, an accelerator's name -- never the structure's
// type.  What stays in each setup is what is truly structure-specific: the k mesh, the cell and its strain box, the imposed group and
// its magnetic decoration, the XC-mesh sizing (an entry rung on a molecule, the sharpness gather on a cell), the basis recipe.
//
// Each decision is a policy of the policy layer: a refusal files its row (policy::RefuseAs) at the caller's report cursor, as before.
// The bodies live in Imp/SetupDecisions.C.
export module qchem.SetupDecisions;
import std.compat;
export import qchem.SeedPolicy;              // ResolveSeed, SeedKeyOf, SeedLibraryCovers: the seed's Auto rule (re-exported: one door)
import qchem.ChargeDensity.Seed;             // SeedStrategy
import qchem.ChargeDensity.AtomicDensity;    // SeedKey
import qchem.Structure;                      // Structure::MakeSymmetry (does the structure repeat?  HasLattice)
import qchem.Symmetry.Group;                 // HasLattice, kAdmissionTolerance
import qchem.Mesh;                           // qcMesh::MeshParams
import qchem.Pseudopotential.Set;            // PseudopotentialSet: the run's pseudo-atoms key the seed library
export import qchem.SCFAccelerator.Factory;  // SCFAccelerators::Type, AcceleratorParams (the accelerator block resolves to it)
export import qchem.SCFRecipe;               // SCFRecipe (AcceleratorOptions::recipe)
export import qchem.RunOptions;              // AcceleratorOptions (the block ResolveAcceleratorParams reads)
import qchem.Hamiltonian.Model;              // AdmitVxc, VxcFit
export import qchem.Symmetry.Spin;           // SpinGroup: ResolveSpinGroup's answer

export namespace qchem
{

//=== SPIN BOOKKEEPING ===================================================================================================================
//! The electron count of each spin channel.
struct SpinChannels {int nUp = 0, nDown = 0;};

//! \brief THE MULTIPLICITY -> (nUp, nDown) RULE, every structure: 2S = nUp - nDown, nUp + nDown = \a nel.
//!   - \a multiplicity <= 0: MINIMAL spin -- 2S = nel mod 2 (a closed shell for an even count, a doublet for an odd one).
//!   - 1: the SINGLET, nUp = nDown, which an odd count cannot hold -- REFUSED there (until 2026-11-01 the solid mapped 1 to nel mod 2
//!     like 0, so the check could never fire: bcc Li, 1 e/cell, ran a fully spin-up doublet 53 mHa off and reported CONVERGED).
//!   - > 1: 2S = multiplicity - 1 as stated; REFUSED when 2S > nel or nel - 2S is odd (fail loud, never a silent miscount).
//! \a spinsShareFermi -- an option only where the structure has it (a solid's metal: ONE Fermi level sets the channels, so the counts
//! are only the split the occupations start from); \c nullopt where it is not one -- when true keeps the nel mod 2 split for a singlet
//! on an odd count instead of refusing it, and when false the refusal names it as the way out.  \a who prefixes the refusal (the options
//! struct the caller states).  Whether the run is then spin-POLARIZED is \c ResolveSpinGroup, below.
SpinChannels ResolveSpinChannels(int multiplicity, int nel, std::optional<bool> spinsShareFermi, const std::string& who);

//! \brief THE SPIN-GROUP RULE, every structure (user ruling R6, 2026-11-17, V-FACADE-PARITY): TWO ORTHOGONAL KNOBS.  The stated spin
//! group says whether the channels may differ (\c Polarized: two independent channels, so a local moment m(r) may be nonzero with zero
//! total moment -- an AFM crystal, a broken-symmetry dimer); the multiplicity says only S.  ONE rule ties them: a multiplicity > 1 is an
//! open shell, which an unpolarized run cannot hold, so it FORCES \c Polarized.  A broken-symmetry or AFM singlet, molecule or solid,
//! states \c Polarized with multiplicity 1.  (Until R6 the solid read multiplicity >= 1 as polarized and had no spin knob; a schema-1
//! deck's \c solid.multiplicity keeps that meaning through the deck's translator.)
SpinGroup ResolveSpinGroup(SpinGroup stated, int multiplicity);

//=== THE ACCELERATOR BLOCK ============================================================================================================
//! The accelerator BLOCK (\c AcceleratorOptions) lives in \c qchem.RunOptions; its resolution is here.

//! \brief \a p (the kind's defaults) with every knob \a acc STATES laid over it: the one place an accelerator block becomes concrete parameters.
SCFAccelerators::AcceleratorParams ResolveAcceleratorParams(const AcceleratorOptions& acc, SCFAccelerators::AcceleratorParams p);

//! \brief The MOLECULE's and the ATOM's defaults (the chain they always ran): Nproj 4, the absolute SV floor off, the relative prune
//! 1e-4, DIIS engaging at \a diisGate, standalone GDM at \a gdmGate, trust 0.1, a Ladder GDM rung that always steps (gate 1e10).
//! TWO GATES (OpenWork §3D "GDM from a molecule's SAD seed", lane A 2026-12-07): a density Fock engages DIIS from iteration 0
//! (\c DIISEngageGate, EMax 100), but GDM's geodesic is a LOCAL quadratic model, and the same 100 let a standalone GDM step from the raw
//! seed orbitals (H2O LDA: [F,D] 23, refused at +42 Ha).  So GDM keeps the Z-scaled gate on every model, as the atom always did.
SCFAccelerators::AcceleratorParams MolecularAcceleratorDefaults(double diisGate, double gdmGate);
//! \brief POLICY AcceleratorEngageGates: files the [F,D] gates below which DIIS and standalone GDM engage on a molecule or an atom (\a kind),
//! and why each has its value -- \a diisGate / \a gdmGate as resolved, stated or not in \a acc; \a densityFock: the DIIS gate is the
//! density-Fock 100 (\c DIISEngageGate).  GDM's is its own: see \c MolecularAcceleratorDefaults.
void ReportEngageGates(const std::string& kind, double diisGate, double gdmGate, const AcceleratorOptions& acc, bool densityFock);
//! \brief The SOLID's defaults: the GPW production recipe (Nproj 8, the relative SV prune 1e-4, a Ladder whose GDM rung polishes at trust
//! 0.5 and hands off on the ENERGY change).  The library's \c AcceleratorParams holds no recipe (a knob unstated is refused), so a solid
//! run and the deck writer start from this one.
SCFAccelerators::AcceleratorParams SolidAcceleratorDefaults();

//=== THE SEED ===========================================================================================================================
//! The run's resolved seed and the key of the seed library it reads.
struct RunSeed
{
    ChargeDensity::SeedStrategy seed = ChargeDensity::SeedStrategy::Default;
    ChargeDensity::SeedKey      key;
};
//! \brief THE SEED DECISION, every structure: the library key is the run's own pseudo-atoms' (\c SeedKeyOf; the unkeyed all-electron
//! library when \a pp is null), carrying the stated charge order and magnetic ordering, and the seed is \a stated or the Auto rule
//! (\c ResolveSeed) over the run's properties: does its iteration-0 Fock read a density (\a densityFock), does the structure repeat, are
//! formal charges stated, does the library hold every species.  Files the AutoSeed row when the rule runs.
RunSeed ResolveRunSeed(ChargeDensity::SeedStrategy stated, const Structure& st, const Pseudopotential::PseudopotentialSet* pp,
                              bool densityFock, const std::vector<int>& siteCharges = {}, const std::vector<int>& siteSpins = {});
//! \brief POLICY DiracSeed (CleanCode D-DHF-SAD-ASSERT): a DHF run whose seed is MATRIX-FREE (SAD, IonicSAD) is REFUSED, naming the seed
//! to state.  DHF's exact exchange needs the density MATRIX, so the SCF bootstraps a matrix-free seed through a NON-relativistic LDA
//! sibling, and a Dirac (large + small component) basis has none.  Until 2026-12-02 an assert in the SCFIterator was the only guard,
//! dead in Release.  Every setup calls it on its resolved seed (DE1, the one-electron Dirac model, reads no density: not refused).
void RefuseMatrixFreeSeedUnderDirac(Hamiltonian::Model model, ChargeDensity::SeedStrategy seed);

//! \brief POLICY DensityMixerGSpace (OOD [G5] (b), lane A 2026-12-04; until then a GUI copy, and in the library an invalid_argument from
//! \c ResolveMixing at the first Iterate, after the whole build, with no policy row): a run with NO G-space density -- a molecule or an
//! atom -- states a mixer it cannot run: Kerker, Kerker-preconditioned Pulay (\c KerkerG0 > 0), or an \c Auto mixer with a stated
//! \c KerkerG0 or \c PulayDepth, which \c Auto would silently drop for linear D-mixing.  REFUSED before anything is built, naming the
//! mixers that do run there (\c Linear, \c Pulay with \c KerkerG0 0: Pulay on D).  \a where names the run and the stage.
void RefuseGSpaceMixing(const SCFParams& p, const std::string& where);
//! \brief POLICY DensityMixer (lane G's GUI survey re-run, relayed 2026-12-16; OOD-SOLID G5 (c)): a molecule's or an atom's stated Pulay mixer
//! that the iterator's own resolve (\c qchem::ResolveMixing) would THROW on at the first Iterate, with no row -- REFUSED here, before
//! anything is built, in the house form: \c scf.mixer Pulay with no \c scf.pulayDepth (the history has no length), and Pulay beside a
//! Fock-extrapolating accelerator \a accel (DIIS, the Ladder, or Auto = the molecule's DIIS), which R1.1 forbids (at most one
//! extrapolator: doc/SCFRobustnessPlan.md A1, A2).  REFUSED, not chosen: a run with no depth stated is the same refusal the solid's deck
//! resolve gives, and beside DIIS the fix (GDM, or Linear) is the user's choice.  A matrix run never mixes in G space
//! (\c RefuseGSpaceMixing).  \a where names the run and the stage.
void RefuseUnrunnableDensityMixer(const SCFParams& p, SCFAccelerators::Type accel, const std::string& where);

//=== THE ACCELERATOR ====================================================================================================================
//! \brief The accelerator a run STATES BY NAME: DIIS | GDM | Ladder.  Any other name is REFUSED (row AcceleratorType), naming the three
//! -- never a silent DIIS.  \a who prefixes the refusal.
SCFAccelerators::Type AcceleratorTypeByName(const std::string& name, const std::string& who);
//! \brief THE MOLECULE'S AND THE ATOM'S ACCELERATOR, from its ONE home (\c RunOptions::accelerator, V-FACADE-PARITY P2): \c Auto is
//! their policy, \c DIIS; \c Null is REFUSED (policy AcceleratorType): with no Fock extrapolation a molecular SCF steps on the bare
//! diagonalization, and it has no density mixer to pair \c Null with, as the solid does.
SCFAccelerators::Type MolecularAcceleratorType(SCFAccelerators::Type asked, const std::string& who);
//! \brief DIIS's ENGAGE GATE (EMax, on [F,D]): \a stated when > 0, else the run's default.  A model whose Fock reads a density (DFT, a
//! pseudopotential run; \a densityFock) engages DIIS from iteration 0 (EMax 100): the Z-scaled gate keeps it off and the SCF limit-cycles
//! to a non-converged snapshot (the "M_Sym layout UB" mechanism, M_DFT).  Otherwise the proven Z-scaled gate \f$Z^2\cdot 0.08/32\f$
//! (0.08, was 0.1: the [F,D] it compares against changed UNIT on 2026-10-29 to the worst irrep, and on Kr the two differ by ~0.8 at
//! the engage step -- unrescaled, DIIS engaged one step early and the Kr libxc run went chaotic).
//!
//! THE ATOM TAKES THE SAME RULE (user ruling 2026-12-15, OOD G4 "Per-kind defaults"; it kept the Z-scaled gate on DFT until then).  MEASURED
//! (lane A, two short sweeps + \c scripts/anchordiff): summed SCF iterations 3131 -> 2282 (-27%), 79 tests down, 3 up (the worst,
//! ValenceBasisGen fluorine +5: an unbound 2p on a limit-cycling linear mixer), no atom energy moved past 3e-10; solid +U energies moved
//! <= 5.5e-8 through their in-test pseudo-atom projectors; the Xe pilot re-convergence went 8 -> 9.  The Kr libxc chaos did not recur.
//! DISCOVERED BEST PRACTICE, scoped to our atom set (core-guess seeds), not a law: the literature habit of holding DIIS until [F,D] < ~0.1,
//! to keep junk error vectors out of the subspace, did not pay on these atoms.  A seed far from the answer may still favour a gate.
//!
//! THE HF / DFT SPLIT IN THE DIIS START IS A HISTORICAL FLUKE, NOT PHYSICS (user 2026-12-15: "Can we just add a comment that the HF/DFT
//! DIIS start distinction is a historical fluke, and leave at that?").  The Z-scaled gate was tuned on HF atoms first, and DIIS from
//! iteration 0 was later measured on DFT only.  The reason given for it ("DIIS extrapolates harmlessly from far away") does not depend on
//! the model, and HF has never been measured from iteration 0.  Left as is by the user's choice (atom convergence is low priority).
//! GDM's separate gate is NOT this fluke: its reason is real (\c MolecularAcceleratorDefaults).
double DIISEngageGate(double stated, int Z, bool densityFock);

//=== THE Vxc ADMISSION (pin 30) =========================================================================================================
//! \brief Ask the Hamiltonian's admission rule (\c Hamiltonian::AdmitVxc) of the stated Vxc fit and XC mesh on \a st, BEFORE the basis
//! and the Hamiltonian are built: REFUSED (row AdmitVxc) with the rule's own reason.  \a where names the structure in the refusal.
void RequireVxcAdmitted(const Structure& st, Hamiltonian::VxcFit fit, const qcMesh::MeshParams& mesh, const std::string& where);

//=== THE ANGULAR RULE'S MENU ==========================================================================================================
//! \brief POLICY AngularRule (OOD-SOLID G5 (c): the Mesh library's \c ResolveLebedev was the only refusal, reachable from a deck with no
//! row): a STATED Lebedev \c angularDegree above the tabulated menu (\c qcMesh::LebedevMenu, degree 65) is REFUSED with its row, naming
//! the menu's top and the Gauss-Legendre alternative.  \a where names the run's kind.  The library keeps its throw as a guard.
void RefuseUntabulatedAngularRule(const qcMesh::MeshParams& mesh, const std::string& where);

} //namespace qchem
