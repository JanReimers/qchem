// File: Calculation/SCFState.C  An SCF state ON DISK, for every kind of calculation (atom, molecule, solid): what is saved, the
//! \file Calculation/SCFState.C
//! \brief An SCF state ON DISK, for every kind of calculation (atom, molecule, solid): what is saved, the fingerprint that decides whether
//! a later run may start from it, the file framing, and the carry of a density across a moved basis.
//! \ingroup qchem
// fingerprint that decides whether a later run may start from it, the file framing, and the carry of a density across a moved basis.
//
// V-FACADE-STATE (doc/OOD-SOLID-Cleanup.md; user ruling via lane G 2026-11-02, executed by lane A 2026-11-09): the abstract
// \c Calculation saves and restores what every kind SHARES -- the wave-function blocks (D, C, ε, f per Irrep), the run summary, the
// basis identity, the framing -- and each facade adds its own fingerprint entries.  This module is that shared half, moved out of
// \c qchem.SolidState (which keeps only the periodic parts: the k-blocks, the cell, the GPW knobs, the Shubnikov spin-pair restore).
//
// WHAT IS SAVED, per block (spin irreps outer, basis blocks inner -- the order a composite wave function builds its children in):
//   D     the block's AO density matrix, PHYSICAL occupations (a solid's BZ weight is stored beside it, never in it)
//   C,ε,f ALL orbitals (occupied and virtual): a WaveFunction read from disk (χ₀ / ACBN0 / gaps on a stored state with no SCF)
//   S     the block's overlap (2.0): what a carry onto a basis at MOVED atoms may need (\c LowdinCarry); the default carry
//         (\c CarryToMovedAtoms) needs only the new one
// plus the FINGERPRINT and the run's own summary.  No mixer or accelerator history: a restart is a FRESH STAGE (the 2026-09-21
// stale-Pulay lesson).
//
// THE FINGERPRINT has two COMPARED classes, and the split IS the design:
//   REFUSE  the saved D is a matrix over THESE functions for THIS many electrons: the atom kinds, the orbital basis, the blocks,
//           Nelec, the spin group.  Any difference and the state means nothing here -- a REFUSED Outcome, never a wrong start.
//   WARM    a restart ACROSS these is what the mechanism is FOR: the functional, the multiplicity, the meshes, the atom POSITIONS (a
//           geometry step: the density is carried onto the moved basis by a \c CarryRule, AO coefficients by default).  No difference at
//           all = an EXACT RESUME, which starts AT the saved answer.
// and a third, RECORDED, that is written and read but NEVER compared: a fact a reader or a later run uses whose difference says
// nothing about the saved D -- a label beside the content that IS compared (basis.name, basis.fileChecksum when the LMultiplets are
// reported), or a target whose effect other entries judge (accuracy.eps: the grids.* entries; SizedBySavedState reads it).  (OOD row
// "fingerprint entries that classify REPRESENTATION, not physics", ruled 2026-12-03 from the user's blocks.real ruling.)
export module qchem.SCFState;
import std.compat;
export import qchem.Outcome;
import qchem.Types;
import qchem.Structure;
import qchem.Symmetry.Irrep;             // Irrep (a block's spin and symmetry)
export import qchem.Symmetry.BlockedMatrix;   // BlockedMatrix: a restored density, keyed by irrep (CheckedBlockedDensity)
import qchem.Symmetry.Spin;              // SpinGroup
import qchem.BasisSet.Orbital_1E_IBS;    // the per-block bases (real and complex)
import qchem.Orbitals;                   // Orbitals (a block's C, ε, f)
export import qchem.StateSink;           // StateSink: what a BlockSaver writes into
import qchem.SCFAccelerator;             // GDMHistory: the GDM curvature history a state may carry (format 2.1)
export import qchem.ChargeDensity.Carry;  // CarryRule (re-exported: every client of the carry speaks it), LowdinFrame

export namespace qchem
{

//! \brief WHY a saved state may not seed this run.  A value, not a throw: a campaign that finds no usable state falls back to a
//! fresh seed, which is a decision only the caller can make.
struct RestartRefusal
{
    enum class Why
    {
        Unreadable,   //!< absent, not HDF5, or not a qchem state
        Format,       //!< a qchem state of a format version this build does not read
        Kind,         //!< a state of another KIND of calculation (a molecule's state offered to an atom run)
        Mismatch,     //!< a REFUSE-class fingerprint entry differs (details name every one)
        Realness,     //!< a COMPLEX saved block restarting into a REAL block whose D is not real
        //! The STATE is usable, but a policy refused to BUILD this run from it (a resource refusal such as RunRasterMemory on a machine
        //! smaller than the one that saved it, a term outside its rigorous range, ...): \c policy names the row.  A caller cannot fall
        //! back to a fresh seed here, since the same build would be refused (OpenWork "The restart and view doors carry a
        //! RunRasterMemory refusal as an EXCEPTION", lane B 2026-12-11).
        RunRefused
    };
    Why         why = Why::Unreadable;
    std::string details;
    std::string policy;   //!< \c RunRefused only: the refusing policy row's name (as \c BuildRefusal::policy), empty otherwise
};

//! \brief What identifies a run to a saved state, in the two classes the file header explains.  Plain named arrays: each entry is
//! its own dataset, so a Python reader sees them by name, and a new entry is one line in a facade's fingerprint.
struct StateFingerprint
{
    std::map<std::string, std::vector<double>> refuseNum, warmNum, recordNum;   //!< record*: written and read, never compared
    std::map<std::string, std::string>         refuseStr, warmStr, recordStr;
};

//! What the run reports about itself beside the state (echoed into the file, read back on restart).
struct StateSummary
{
    std::string label;
    bool        converged  = false;
    size_t      iterations = 0;
    double      energy     = 0.0;     //!< total energy, hartree (the LAST iterate's when not converged)
    double      charge     = 0.0;
    double      commutator = std::numeric_limits<double>::quiet_NaN();   //!< the final [F,D] (NaN = unmeasured: a density-MIXED run)
    std::string recipe;               //!< the last stage's SCF banner facts, human-readable
    //! The final iteration's relative density change -- the residual the state was SAVED at.  NaN in a state that did not record it.
    double      densityChange = std::numeric_limits<double>::quiet_NaN();
};

//! \brief ONE BLOCK OF THE RUN, as the facade hands it to the shared half: its Irrep, its basis (exactly one of \c real / \c cplx),
//! the orbitals the wave function holds for it, and the per-block identity only its kind knows (\c extras: a solid's k).
struct StateBlock
{
    Irrep                                    irrep;
    const BasisSet::Orbital_1E_IBS<double>*  real     = nullptr;   //!< set on a REAL block, else null
    const BasisSet::Orbital_1E_IBS<dcmplx>*  cplx     = nullptr;   //!< set on a complex block, else null
    const Orbitals::Orbitals*                orbitals = nullptr;   //!< null on a walk that needs no orbitals (a fingerprint, a restore)
    //! The RUN's whole-basis overlap (\c tBasisSet::GetOverlap, user ruling Q1 2026-12-13): the producer hands it in, so every reader of
    //! a block's S reads the basis's ONE cached copy.  Never null on a producer's block; \c Overlap reads this block's share of it.
    const SpatialBlockedMatrix*              overlap  = nullptr;
    double                                   weight   = 1.0;       //!< the block's BZ weight (1 for a molecule or an atom)
    std::map<std::string, std::vector<double>> extras;             //!< written as datasets of the block, read back into \c SavedBlock
    size_t n() const;                                              //!< the block's function count
    std::string Label() const;                                     //!< the spatial irrep's label (the spin is \c irrep.ms)
    //! This block's S, at the block's own scalar (\a U = double on a real block): a share of \c overlap.  THROWS when the producer
    //! handed no overlap or \a U is not the block's scalar.
    template <class U> ReadOnly<hmat_t<U>> Overlap() const
    {
        const auto* b=[&]{ if constexpr (std::is_same_v<U,double>) return real; else return cplx; }();
        if (!overlap) throw std::logic_error("StateBlock::Overlap: the producer handed no overlap");
        if (!b)       throw std::logic_error("StateBlock::Overlap: asked at the scalar the block does not run at");
        return overlap->template Of<U>()[SpatialIrrep(b->GetSymt())];
    }
};

//! \brief ONE SAVED MATRIX AT ITS BLOCK'S OWN SCALAR (doc/StateSinkDesign.md §5, step 2; structure and scalar are orthogonal, user
//! 2026-12-14): a one-of-N record, EXACTLY ONE of its real and complex realizations populated, or neither (nothing saved: a 1.x file's S,
//! a snapshot's C).  A real block's D, S and C stay \c double from the file (or the snapshot) to the run's density: nothing promotes them
//! on the way.
//!
//! Its OWN clients -- the reader, the snapshot, the carry and the restore checks of this module -- read a realization through `Of<U>`,
//! which THROWS at the other scalar.  Every client above asks through the dispatchers and never tests which one is filled: the size, an
//! element (\c operator(), exact at either scalar), `As<U>` (a real matrix promotes exactly; a complex one NEVER narrows here -- that
//! is the restore's realness refusal, \c CheckedBlockDensities), \c Weighted, and the free \c ReTrace / \c BandDensity.
class SavedMatrix
{
public:
    SavedMatrix() = default;
    explicit SavedMatrix(mat_t<double> m);
    explicit SavedMatrix(mat_t<dcmplx> m);
    bool   empty  () const {return itsHeld==Held::None;}
    size_t rows   () const;
    size_t columns() const;
    //! Element (i, j), complex at either scalar (a real element widens exactly).  THROWS on an empty record.
    dcmplx operator()(size_t i, size_t j) const;
    //! TRUE when the real realization is populated.  For this record's OWN clients (the carry picks its arithmetic, the restore check
    //! knows a complex save needs judging); a client above that branches on it is a defect (CLAUDE.md, V-ONE-OF-N).
    bool   HoldsReal() const {return itsHeld==Held::Real;}
    //! \brief The populated realization, for this record's own clients: THROWS when \a U is not the scalar it holds.
    template <class U> const mat_t<U>& Of() const
    {
        constexpr Held want=std::is_same_v<U,double> ? Held::Real : Held::Complex;
        if (itsHeld!=want) throw std::logic_error(std::string("SavedMatrix::Of: asked for the ")+(want==Held::Real ? "real" : "complex")
                                                  +" realization of a matrix that holds "+HeldName());
        if constexpr (std::is_same_v<U,double>) return itsReal; else return itsComplex;
    }
    //! \brief The matrix at scalar \a U, built: the same scalar copies, a real one promotes to complex exactly.  THROWS when asked to
    //! narrow a complex matrix to real (the restore judges that, \c CheckedBlockDensities).  An empty record gives an empty matrix.
    template <class U> mat_t<U> As() const
    {
        if (itsHeld==Held::None) return mat_t<U>();
        if constexpr (std::is_same_v<U,double>) return Of<double>();
        else
        {
            if (itsHeld==Held::Complex) return itsComplex;
            mat_t<dcmplx> c(itsReal.rows(), itsReal.columns());
            for (size_t i=0;i<c.rows();i++) for (size_t j=0;j<c.columns();j++) c(i,j)=dcmplx(itsReal(i,j));
            return c;
        }
    }
    //! Every element (a, c) times the real weight \a w(a, c), at the record's own scalar (a spin split of a density).
    SavedMatrix Weighted(const std::function<double(size_t,size_t)>& w) const;
    //! Equal: the same scalar, the same shape, every element equal (an empty record equals only an empty one).
    friend bool operator==(const SavedMatrix&, const SavedMatrix&);
    friend double      ReTrace    (const SavedMatrix& A, const SavedMatrix& B);
    friend SavedMatrix BandDensity(const SavedMatrix& C, const rvec_t& w);
private:
    enum class Held { None, Real, Complex };
    std::string HeldName() const;
    Held          itsHeld = Held::None;
    mat_t<double> itsReal;
    mat_t<dcmplx> itsComplex;
};
//! \f$\mathrm{Re\,Tr}(AB)\f$, in real arithmetic when both are real.  THROWS on mismatched shapes.
double ReTrace(const SavedMatrix& A, const SavedMatrix& B);
//! \brief \f$\sum_i w_i\,c_i c_i^\dagger\f$ over the columns of \a C, at \a C's own scalar (a band-resolved D from saved orbitals).
//! THROWS when \a w does not have one weight per column.
SavedMatrix BandDensity(const SavedMatrix& C, const rvec_t& w);

//! One saved block, as read back: D, S and C each at the scalar the file (or the snapshot) holds them in (\c SavedMatrix).
struct SavedBlock
{
    std::int64_t          ms = 0;         //!< the Spin, as its enum value
    std::string           irrep;          //!< the spatial irrep's label (empty in a solid 1.x state, which did not record it)
    double                weight = 1.0;   //!< the block's BZ weight
    bool                  real = false;   //!< the SAVING run's working type for this block
    std::map<std::string, std::vector<double>> extras;   //!< a solid's "k" (fractional)
    SavedMatrix           D;              //!< physical (unweighted) AO density matrix
    //! The SAVING basis's overlap: in a 2.0 file, and in an in-memory snapshot.  EMPTY from a solid 1.x file -- \c LowdinCarry
    //! cannot move such a block (\c CarryToMovedAtoms can).
    SavedMatrix           S;
    //! \name THE ORBITALS AS SAVED (read back since lane G 2026-11-13, for \c StateView: a level's orbital and the levels list of a
    //! state with no live run).  Every orbital, occupied and virtual, in the saving block's order: C is n x nmo (AO coefficients,
    //! column i = orbital i, at the scalar it was saved in, as D), \c eps and \c f its energies and PHYSICAL occupations.  ALL EMPTY when the
    //! file holds none (an in-memory snapshot, which needs only D); nmo may be below n (a truncated orthonormal basis).
    //!@{
    SavedMatrix           C;
    std::vector<double>   eps, f;
    //!@}
};

//! A state read from disk (or snapshot in memory).
struct SavedState
{
    std::string             path;
    std::string             kind;         //!< "atom" | "molecule" | "solid"
    StateFingerprint        fingerprint;
    StateSummary            summary;
    std::vector<SavedBlock> blocks;       //!< in the canonical order (spin irreps outer, basis blocks inner)
    //! The run's GDM curvature history (format 2.1, user ruling 2026-12-23): EMPTY in an older file, or when the run's GDM held no
    //! L-BFGS pair.  Whether a restore USES it is the restore's policy (\c RestoredGDMHistory).
    std::optional<SCFAccelerators::GDMHistory> gdmHistory;
};

//! \name THE BASE FINGERPRINT: what every kind records the same way (the keys a solid state has always carried)
//!@{
//! REFUSE structure.Z; WARM structure.positions.
void AddStructure(StateFingerprint&, const Structure&);
//! REFUSE electrons.Nelec, spinGroup; WARM functional, spin.multiplicity.
void AddElectrons(StateFingerprint&, int Nelec, SpinGroup, int multiplicity, const std::string& functional);
//! REFUSE blocks.ms, blocks.n, blocks.irrep (the spatial labels, joined).  No entry for a block's working type: representation, not
//! physics (a real block widens exactly; a complex one narrows only when Im D is zero to round-off, judged on load).
void AddBlocks(StateFingerprint&, const std::vector<StateBlock>&);
//! The orbital LMULTIPLETS of an atom-centred Gaussian basis (\c AoLMultipletSource), in the order given: REFUSE basis.shellL / Components /
//! Primitives / exponents / coefficients, WARM basis.shellCenters (they follow the atoms).  THROWS if \a blocks is empty or a
//! block does not report its LMultiplets.
void AddLMultiplets(StateFingerprint&, const std::vector<const BasisSet::Orbital_1E_IBS<double>*>& blocks);
void AddLMultiplets(StateFingerprint&, const BasisSet::Orbital_1E_IBS<dcmplx>& block);
//!@}

//! \brief A migration of a saved fingerprint written under an older schema of one KIND, given this run's (\a now), applied before the
//! comparison.  Additive: an old file keeps loading.  Each kind owns its own (the solid's: \c SolidState's \c MigrateSolidFingerprint).
//! The order and convention of a Gaussian basis's functions, which a saved D is a matrix over: "pg-cartesian" under either engine
//! (libcint's Cartesian components are permuted into PG order), "pg-spherical" or "libcint-spherical" (libcint's own spherical order).
std::string ComponentConvention(bool libcint, bool spherical);

using FingerprintMigration = std::function<StateFingerprint(StateFingerprint saved, const StateFingerprint& now)>;

//! \brief The outcome of comparing a saved fingerprint against this run's: REFUSED on any refuse-class difference, else the
//! warm-class differences (EMPTY = an exact resume), one readable line each, each with what it MEANS for the restart.  A moved atom
//! is one line (the max displacement), not one per coordinate.  \a migrate, when given, is applied to \a saved first.
Outcome<std::vector<std::string>, RestartRefusal> CompareFingerprints(const StateFingerprint& saved, const StateFingerprint& now,
                                                                     const FingerprintMigration& migrate = nullptr);
//! The largest atom displacement between the two fingerprints' positions (bohr), 0 when either has none.
double MaxDisplacement(const StateFingerprint& saved, const StateFingerprint& now);

//! \brief The run's objects saving their part of one block (its irrep, its open scope): \c Calculation::MakeBlockSaver.
using BlockSaver = std::function<void(const Irrep&, StateSink&)>;

//! \brief SAVE: the framing (format, kind, the summary), the fingerprint, and every block's D, C, ε, f, S (every \a blocks entry
//! needs its orbitals).  \a saveBlock writes D: the density saves itself (\c tDM_CD::SaveBlock), nothing here rebuilds it.  Written to \a path + ".tmp", flushed, then RENAMED into place -- a crash mid-write never destroys the
//! previous good state.  THROWS on an I/O failure.
//! \a gdm, when given, is the run's GDM curvature history (\c SCFAccelerator::MakeGDMHistory), written under \c /gdmHistory.
void WriteState(const std::string& path, const std::string& kind, const StateFingerprint&, const StateSummary&,
                const std::vector<StateBlock>& blocks, const BlockSaver& saveBlock,
                const std::optional<SCFAccelerators::GDMHistory>& gdm = std::nullopt);

//! \brief LOAD.  Reads every "qchem-state 2.x", and a "qchem-solid-state 1.x" as kind "solid" (its block k into \c extras, no
//! irrep labels, no S).  FAILS on an absent/foreign file or an unreadable format; THROWS on a file that claims to be a qchem state
//! and is internally inconsistent (a broken invariant: somebody edited it).
Outcome<SavedState, RestartRefusal> ReadState(const std::string& path);

//! \brief The IN-MEMORY half of \c WriteState: every block's D and S, exactly as a restore reads them.  The fingerprint and summary
//! are left empty (the caller built both points from one setup, which is the comparison a file's fingerprint stands in for).  (The
//! energy-weighted W is the wave function's own, \c tWaveFunction::MakeEnergyWeightedDensity, since 2026-12-14.)
SavedState SnapshotState(const std::vector<StateBlock>& blocks, const std::string& kind);
//! \brief A BAND-RESOLVED snapshot: block b's D slot holds \f$\sum_i w_{bi}\,c_i c_i^\dagger\f$ over the block's orbitals in their own
//! order, \a weights[b][i] in place of the occupation (a crystal's band density, \c SolidCalculation::MakeBandDensity), so the restore
//! path that builds ρ from a snapshot builds it too.  THROWS when \a weights does not match the blocks' orbital counts.
SavedState SnapshotState(const std::vector<StateBlock>& blocks, const std::string& kind, const std::vector<rvec_t>& weights);
//! \brief A RESTORED state's D with each block's overlap read off \a blocks' basis (a fixed-D probe of a saved state, which holds no
//! wave function to snapshot): block b's S is \a blocks[b]'s, its D the state's.  A 1.x state recorded no S; a 2.x state's S is replaced
//! by the basis's own (the same function for function, the fingerprint judged it).  THROWS when the block counts or sizes differ.
SavedState WithOverlaps(SavedState st, const std::vector<StateBlock>& blocks);

//! \brief THE MOVED-ATOM CARRY, shared by a file restart at moved atoms and a geometry session's step: each block's D goes to
//! \a blocks' basis (the SAME recipe at moved atoms) AS AO COEFFICIENTS, unchanged -- the AOs follow their atoms -- and the carry
//! now holds the new overlap.  Tr D S' is then N only to first order in the move (H2O, one H moved 0.064 bohr: 9.99506 of 10): a
//! DIAGNOSTIC (\c RestartSummary::electrons), not a defect -- the first diagonalisation fills exactly N.
//!
//! MEASURED (lane A, 2026-11-09; H2O dzvp, one step from the converged reference, first-iterate E1 - E_final in Ha):
//! |            | LDA O 0.02 | LDA H 0.064 | LDA H 0.137 | HF O 0.02 | HF H 0.064 | HF H 0.137 |
//! | verbatim AO (this) | 1.3e-5 | 4.6e-6 | 2.0e-5 | 5.8e-7 | 1.7e-6 | 1.6e-5 |
//! | Löwdin frame (\c LowdinCarry) | 1.4e-4 | 9.0e-6 | 1.4e-4 | 3.2e-6 | 4.3e-6 | 4.5e-5 |
//! | natural orbitals re-orthonormalised in S' (= McWeeny of the verbatim D) | 1.2e-4 | 2.4e-5 | 1.2e-4 | 2.1e-6 | 1.5e-6 | 1.3e-5 |
//! | projection S'^{-1}<new|old>C, re-orthonormalised | 1.5e-4 | 1.9e-4 | 7.8e-4 | 6.3e-6 | 5.5e-6 | 3.3e-5 |
//! Every N-exact carry starts LDA about 10x further from the answer; with the Hartree term on the mesh (no fixed-N Gaussian fit)
//! the same, so the fit does not explain it.  The projection, which keeps the density where it WAS in space, is worst: the
//! density follows its nuclei.  Iteration counts were measured too but are accelerator noise (a DIIS period-2 cycle; 11 to 85).
//! Earlier, on solids (\c CarryRule on a \c SolidSession, 2026-10-30): AO vs Löwdin, Si 41 vs 42 iterations, NaF 110 vs 96 -- no lever.
//! THROWS if a block's size differs.
void CarryToMovedAtoms(SavedState& carry, const std::vector<StateBlock>& blocks);

//! \brief THE LÖWDIN CARRY (\c CarryRule::Lowdin; NOT the default, see \c CarryToMovedAtoms' measurement):
//! take each block's D from the basis it was saved on to \a blocks' -- the SAME recipe at moved atoms --
//! through the Löwdin-orthonormal frame, \f$D' = A D A^\dagger,\ A = S_{new}^{-1/2} S_{old}^{1/2}\f$.  The orbitals' Löwdin
//! coefficients \f$S^{1/2}C\f$ are held fixed, so \f$\mathrm{Tr}\,D'S' = \mathrm{Tr}\,DS = N\f$ for ANY occupations, and D' stays
//! idempotent in the new metric where D was in the old -- which the verbatim AO carry is not once the centres move.  THROWS if a
//! block has no saved overlap (a solid 1.x file) or its size differs.
void LowdinCarry(SavedState& carry, const std::vector<StateBlock>& blocks);

//! \brief HOW A CARRIED DENSITY REACHES A MOVED BASIS: the ONE rule every kind's geometry model holds (V-PES-ISP step 5a), declared since
//! step 5b in \c qchem.ChargeDensity.Carry, beside the density's own \c MoveOnto that speaks it.  \c AO is \c CarryToMovedAtoms here
//! (the measured best first iterate of a Born-Oppenheimer step, so the default for every kind); \c Lowdin is \c LowdinCarry.
using ChargeDensity::CarryRule;
using ChargeDensity::CarryRuleName;
//! A SAVED state moved onto \a blocks' basis (the SAME recipe at moved atoms) by \a rule: \c CarryToMovedAtoms or \c LowdinCarry.  The
//! file-restart path; a geometry step moves its live density instead (\c tDM_CD::MoveOnto).
void CarryOnto(SavedState& carry, const std::vector<StateBlock>& blocks, CarryRule rule);

//! \brief WHAT A RESTART DID, for the run's clients (a GUI shows it; a gate checks it): where it came from, whether it resumed
//! exactly, every warm difference (one line each, with what it means), how far the atoms moved, and the electrons the restored
//! density holds on THIS run's basis, \f$\sum_b w_b\,\mathrm{Re\,Tr}(D_b S'_b)\f$ -- N at the saved geometry, N to first order in
//! the move after \c CarryToMovedAtoms (a diagnostic).
struct RestartSummary
{
    std::string              path;
    bool                     exact = false;
    std::vector<std::string> warm;                  //!< empty = an exact resume
    double                   maxDisplacement = 0.0; //!< bohr
    bool                     moved = false;         //!< an atom moved (the judge carried D onto the moved basis); false = same geometry
    double                   electrons = 0.0;       //!< Σ_b w_b Re Tr(D_b S'_b) of the restored density, on this run's basis
};

//! \f$\sum_b w_b\,\mathrm{Re\,Tr}(D_b S_b)\f$ of \a st's densities over \a blocks' overlaps (the block weights are \a blocks').
double Electrons(const SavedState& st, const std::vector<StateBlock>& blocks);

//! \brief THE SAVED BLOCK THAT IS run block \a b of \a blocks: matched by its KEY -- the spin, the spatial irrep's label and a solid's
//! k -- never by position, so a state whose blocks sit in another order restores each irrep's D onto THAT irrep (two same-size irreps
//! swapped used to pass every size check and restore each onto the other; found by V-BLOCKED-MATRIX's census, lane B 2026-12-12).
//! Every restore helper below pairs blocks through it.  Blocks that share a key (none in any banked state) pair in their order.  A solid
//! 1.x state recorded no labels: it pairs by position, the order its fingerprint judged.  THROWS when no saved block has the key (the
//! fingerprint, or the snapshot's own run, should have refused).
size_t SavedIndexFor(const SavedState& st, const std::vector<StateBlock>& blocks, size_t b);

//! \brief THE RESTORE CHECKS every kind shares, on a state whose fingerprint has been compared: one saved block per run block, with
//! its size and spin (a disagreement here is a fingerprint missing an entry: a THROW), and the REALNESS of a block restarting real
//! from a complex save (a REFUSAL: |Im D| above 1e-12 x max(1, the block's largest |D|)).  Hands back each run block's D, hermitised, AT THE
//! RUN BLOCK'S SCALAR: real on a real block (a complex save narrowed only past the realness check), complex on a complex one (a real save
//! promoted exactly).  A real save restoring onto a real block is never promoted on the way.
Outcome<std::vector<SavedMatrix>, RestartRefusal> CheckedBlockDensities(const SavedState&, const std::vector<StateBlock>& blocks);
//! \brief THE RESTORED DENSITY THE RUN USES: \c CheckedBlockDensities' blocks, each times its run block's BZ weight, as the Hermitian
//! block its run block works in (real on a real block, complex otherwise), keyed by the run block's \c Irrep -- so every client finds a
//! block by WHAT it is, never by where it sits (V-BLOCKED-MATRIX step A; the position-indexed carries it replaces trusted block order).
//! A molecule's or an atom's blocks are all real (\c Of<double>()); a solid's mix TRIM-real and complex.
Outcome<BlockedMatrix, RestartRefusal> CheckedBlockedDensity(const SavedState&, const std::vector<StateBlock>& blocks);

//  THE FILE LAYOUT (format "qchem-state 2.1"; the reader takes any 2.x, and the solid's 1.x):
//    /                     attrs format, kind, created (UTC), label, converged, iterations, energy, charge, commutator, recipe,
//                                densityChange
//    /fingerprint/refuse   one dataset per numeric entry; string entries as attributes
//    /fingerprint/warm     the same
//    /blocks/<b>           attrs ms, irrep, weight, real, n, nmo; datasets D[n,n], C[n,nmo], eps[nmo], f[nmo], S[n,n], and one per
//                          block extra (a solid block: k[3])
//                          (C order; complex as the {r,i} compound; f physical occupations)
//    /gdmHistory           (2.1, OPTIONAL) attrs model; blocks/<k> attrs irrep, n, nocc, real, dataset frame[n,nocc];
//                          spaces/<j> datasets blocks, rho, pairs/<p>/s<i>[n,nocc], y<i>[n,nocc] -- the GDM's L-BFGS pairs
//  The solid's 1.x layout is this one without kind, irrep and S (and format "qchem-solid-state 1.x").

} //export namespace qchem
