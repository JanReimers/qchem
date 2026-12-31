// File: Calculation/AtomSetup.C
//! \file Calculation/AtomSetup.C
//! \brief qchem::AtomSetup -- THE RUN SETUP of a radial-atom calculation (V-FACADE-PARITY P1, user ruling R3 2026-11-17: "OK Yes we need
//! AtomSetup even if it seems trivial"), the twin of MoleculeSetup and SolidSetup: the options as asked, and every decision RESOLVED from
//! them ONCE -- the atom's view of the options, the accelerator by name (an unknown one REFUSED, where the atom used to run DIIS silently),
//! its engage gate, the seed and the seed library's key.
//! \ingroup qchem
//
// qchem::AtomSetup -- THE RUN SETUP of a radial-atom calculation (V-FACADE-PARITY P1, user ruling R3 2026-11-17: "OK Yes we need
// AtomSetup even if it seems trivial"), the twin of MoleculeSetup and SolidSetup: the options as asked, and every decision RESOLVED
// from them ONCE -- the atom's view of the options, the accelerator by name (an unknown one REFUSED, where the atom used to run DIIS
// silently), its engage gate, the seed and the seed library's key.  An immutable value, shared: an AtomCalculation is built FROM it.
// The atom's loose (Z, charge, opts, acc) constructor arguments are this setup now.
export module qchem.AtomSetup;
import std.compat;

export import qchem.Setup;   // Setup: what every run setup holds
export import qchem.MeshFactory.Maker;   // qcMesh::MeshMaker (meshMaker)
export import qchem.ElectronConfiguration;   // ElectronConfiguration (ec)
import qchem.Hamiltonian.Model;     // Hamiltonian::Model (the view's default)

export namespace qchem
{

//! The atom's DEFAULT XC mesh (unstated \c RunOptions::quadratureMesh): the RADIAL-ONLY set (\c AngularKind::None, one direction at 4 pi), exact
//! because the atom's density is spherical by construction; \c nRadial 0 = unstated: the run enters at 50 MHL points and climbs to eps.
inline const qcMesh::MeshParams kAtomMeshDefault = {.radial = qcMesh::RadialKind::MHL, .nRadial = 0, .mhl_m = 3, .mhl_alpha = 2.0,
                                                    .angular = qcMesh::AngularKind::None, .angularDegree = 0, .beckeOrder = 2};
//! The atom's DEFAULT MODEL (unstated \c RunOptions::model): HF, the radial atom's reference model (Saito's HF tables are its oracle; user
//! ruling 2026-11, "atoms keep HF", beside the molecule's PBE0 and the solid's LDA).  A PSEUDO-atom takes LDA instead, the functional its
//! GTH potentials were fitted for (\c AtomOptions).  The deck writer reads it too, so a record reloads to the same run.
inline constexpr Hamiltonian::Model kAtomDefaultModel = Hamiltonian::Model::HF;
//! The atom's DEFAULT ORTHOGONALISATION (unstated \c RunOptions::ortho): Auto, the solver finds its own gap in the exponent pool's overlap.
//! WHY NOT THE SOLID'S Cholesky (OOD G4 "Per-kind defaults", measured 2026-12-15, short tier with the atom and the molecule on Cholesky): an
//! atom's basis is not vetted at setup, and its even-tempered pools reach near-null overlap modes that Auto drops and Cholesky keeps --
//! Slater ET24 Ne / Ar (A_DFT_precise): 5 + 2 + 3 modes below 1e-8, min eigenvalue 8.3e-12, so Cholesky factors an S of condition ~1e12
//! (0.1-0.6 uHa lower, the one mover of 2407).  The solid can take Cholesky because its setup vets and trims the basis (\c kSolidDefaultOrtho).
inline constexpr qchem::Ortho kAtomDefaultOrtho = qchem::Auto;
//! The atom's DEFAULT SEED (unstated \c RunOptions::seed): the core-Hamiltonian guess.  A per-kind default, unlike the molecule's and the
//! solid's seed, which is no default at all but the structure-neutral Auto rule (\c qchem.SeedPolicy, policy AutoSeed) reading the run's
//! species and periodicity: the radial atom never takes the SAD superposition unless it is stated.
inline constexpr ChargeDensity::SeedStrategy kAtomDefaultSeed = ChargeDensity::SeedStrategy::CoreGuess;
//! THE FUNCTIONAL A RADIAL PSEUDO-ATOM REALIZES (OOD row "Atom options", 2026-12-03): a pseudo-atom is stated as every kind states its
//! pseudopotentials, the top-level \c pp set (+ \c species for its q), and the radial atom builds the GTH potentials of an LDA set only
//! (its GGA route is not built: GGA stage 1).  A set made for another functional is REFUSED (policy AtomPseudopotential), never substituted.
inline constexpr const char* kAtomPseudoAtomFunctional = "LDA";
//! A relativistic (j-coupled) model: the atom's configuration is the Dirac one, with no spin channels.
inline constexpr bool IsDirac(Hamiltonian::Model m) {return m==Hamiltonian::Model::DE1 || m==Hamiltonian::Model::DHF;}
//! THE ATOM'S VIEW of the options tree: \a asked with the atom's defaults filled (\c kAtomDefaultModel, \c kAtomMeshDefault, \c kAtomDefaultOrtho, \c kAtomDefaultSeed; policy KindDefaults names each one filled) and what an
//! atom does not consume REFUSED (policy ForeignOption): the molecule and solid blocks, Nelec / charge / multiplicity (the atom's Z and
//! charge are its structure's, its spin from the configuration), the imposition, orthoTol, label.  (\c pp / \c species state a
//! pseudo-atom, as they state every kind's pseudopotentials.)  (\c saveStateTo is every kind's checkpoint, V-FACADE-PARITY P3.)
RunOptions AtomOptions(const RunOptions& asked);
//! A caller that edits ONE field of an atom's XC mesh starts from the atom's default (\c kAtomMeshDefault), filled on first use.
inline qcMesh::MeshParams& AtomQuadratureMesh(RunOptions& o) { if (!o.quadratureMesh) o.quadratureMesh=kAtomMeshDefault; return *o.quadratureMesh; }

//! \brief THE RUN SETUP of a radial atom: \c RunOptions as asked, plus every decision resolved from them ONCE.
//!
//! The shared decisions are the base's (\c Setup): \c opts (the atom's view; \c seed filled by the view: \c kAtomDefaultSeed unless
//! told otherwise; the old radial-only spelling, Lebedev at degree 0, read as \c AngularKind::None), \c acc, \c accParams (over the molecular
//! defaults at the atom's Z-scaled DIIS engage gate), \c accelerator, \c structure (the lone atom at the origin, its net charge), \c Ne,
//! \c pp (a pseudo-atom's: the stated set with \c species over it; empty all-electron), \c seedKey (the pseudo-atom's
//! valence density at the set's functional, else unkeyed) and \c quadratureMesh (\c *opts.quadratureMesh; the radial count the run climbs to is the
//! calculation's grid policy).  NOT decided here: \c imposed and \c spins (an atom's symmetry is spherical by construction).  \c nUp /
//! \c nDown are the configuration's (\c ec): its spin channels, both 0 for a j-coupled (Dirac) one.
struct AtomSetup : Setup
{
    //! \brief THE ONE RESOLVE PHASE, as an OUTCOME: the door for USER INPUT (a deck, a GUI form, a command line).  \a atom must hold ONE
    //! atom; its Z and net charge are the run's.  An option an atom does not consume, an unknown accelerator name, a gradient consumer
    //! on a route that is not dE/dD come back as a \c SetupRefusal naming the policy that refused.  A broken invariant still throws.
    static Outcome<std::shared_ptr<const AtomSetup>, SetupRefusal> Admit(const Structure& atom, const RunOptions& opts = {},
                                                                     const AcceleratorOptions& acc = {});
    //! \brief \c Admit, THROWING its refusal.  For CODE that states its own options (tests, probes, the valence-basis generator), where a
    //! refusal is the caller's programming error (CLAUDE.md).
    static std::shared_ptr<const AtomSetup> Resolve(const Structure& atom, const RunOptions& opts = {}, const AcceleratorOptions& acc = {});
    //! \c Resolve for the atom of nuclear charge \a Z and net charge \a charge, at the origin: the ion's REAL charge, every kind's meaning
    //! (electrons = Z - charge all-electron, q - charge for a pseudo-atom of valence q; until 2026-12-03 a pseudo-atom spelled Z minus its
    //! valence electrons here, with the retired \c atom.pseudopotential).
    static std::shared_ptr<const AtomSetup> Resolve(int Z, int charge = 0, const RunOptions& opts = {}, const AcceleratorOptions& acc = {});

    int  Z = 0;               //!< the nuclear charge
    //! The mesh maker over \c structure (a \c StructureMeshMaker<Atom>, V-MESH-FACTORY §3): the atom never moves, so its one geometry
    //! point is the reference and the setup can hold the maker.  Every mesh the atom run builds at a recipe comes from it.
    std::shared_ptr<const qcMesh::MeshMaker> meshMaker;
    //! \brief THE ELECTRON CONFIGURATION the SCF occupies (policy AtomConfiguration, resolved by \c Resolve; OOD row "The common Setup",
    //! seam (1)): \c opts.atom.configuration STATED and checked, or derived (the isoelectronic neutral, NIST's first cation or the removal
    //! rule for an unstated cation, the pseudo-ion rule under a pseudopotential, the j-coupled one for Dirac).  One that cannot run is
    //! REFUSED here, so \c Admit returns it as a \c SetupRefusal before any calculation is built.
    std::shared_ptr<const ElectronConfiguration> ec;

    //! A pseudo-atom (\c pp holds its set), not an all-electron one.
    bool PseudoAtom() const {return pp.has_value();}
    //! The pseudo-atom's valence q (its element's in \c pp); 0 all-electron.
    int PseudoValence() const;
    //! The iteration-0 Fock reads a density: a pseudo-atom, an \c atom.xc override, or a DFT model (the gradient consumers' pin-32 question).
    bool DensityFock() const;
    //! \brief THE ACCELERATOR ADMISSION, one door for the setup and every schedule stage (OOD "Per-stage accelerator on a molecule or an
    //! atom", 2026-12-04): \a asked (\c Auto = DIIS) as this kind runs it, with the refusals the setup's own type met -- Null (policy
    //! \c AcceleratorType: no density mixer to pair it with), a gradient consumer (GDM, the Ladder) on a route whose H is not dE/dD (pin 32).
    //! THROWS \c policy::Refused; \a who names the caller in the refusal.
    SCFAccelerators::Type AdmitAccelerator(SCFAccelerators::Type asked, const std::string& who) const;

    //! \brief GRIDS A PILOT ALREADY SIZED for this setup's eps (V-FACADE-HOIST (b), 2026-11-25): set only by a restart or a view of a
    //! state that was made at the same eps (\c AtomCalculation's \c SizedBySavedState, the molecule's and the solid's twin).  The run
    //! adopts them for its UNSTATED axes and runs no pilot: an exact resume stays exact instead of re-entering at 50 radial points and
    //! climbing again.  A stated axis stays as stated.
    struct SizedGrids
    {
        int xcRadial      = 0;   //!< the XC radial count
        int hartreeRadial = 0;   //!< the Multipole route's radial-Poisson count (0: another route)
        int fitRung       = 0;   //!< the Dunlap fit's rung (0 when the route is not Auxiliary)
    };
    std::optional<SizedGrids> sizedGrids;
};

} // namespace qchem
