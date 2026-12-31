//! \file SCFAccelerator/SCFAccelerator.C
//! \ingroup qcSCFAccelerator
// FIle: SCFAccelerator.C  Interface for an SCF accelerator alogrithm
export module qchem.SCFAccelerator;
import std.compat;
export import qchem.Symmetry.Irrep;
export import qchem.LASolver;
export import qchem.HandOff;   // HandOffRequest (TakeHandOff, R1.3)
export import qchem.SCFAccelerator.FDFloor;   // OccupiedNorm: the stop measure's block sum, which every manager folds
import qchem.Blaze;   // the gradient below is a TEMPLATE using Blaze operators: its definition context must see them

export namespace qchem::SCFAccelerators
{

//! \brief THE ORBITAL GRADIENT of one irrep block: the commutator \f$E=[F',D']=F'D'-D'F'\f$ in the orthonormal basis
//! (anti-Hermitian; zero exactly at a self-consistent block).  ONE definition for every accelerator -- DIIS keeps E for
//! its B matrix, GDM and Null only its norm (OpenWork §3 "[F,D] has no single home", 2026-10-28/29).
template <class T> mat_t<T> OrbitalGradient(const hmat_t<T>& Fp, const hmat_t<T>& Dp) {return mat_t<T>(Fp*Dp-Dp*Fp);}
//! Its size, the per-irrep [F,D] every accelerator reports: the Frobenius norm of \c OrbitalGradient.
template <class T> double GradientNorm(const mat_t<T>& E) {return std::real(blazem::norm(E));}
//! \brief THE ONE IRREP COMBINATION (user ruling 2026-10-28): a convergence metric is judged on its WORST irrep -- for
//! [F,D] the max over the blocks, in every manager.  Fold one block's norm into the running worst.
inline double WorstIrrep(double worst, double blockNorm) {return blockNorm>worst ? blockNorm : worst;}
//! \brief One block's share of THE STOP MEASURE [F,D]_occ (\c OccupiedNorm; OpenWork row 386), read off its \a irrep: its weight, spatial
//! degeneracy and orbital capacity, its \a blockNorm = \c GradientNorm and its D'.  Every per-irrep accelerator keeps the share of its last
//! \c UseFD; the managers fold them (\c SCFAccelerator::GetErrorPerOccupied) beside the worst block (\c GetError).
OccupiedNorm BlockShare(const Irrep& irrep, double blockNorm, double traceDp);
//! The real trace of an orthonormal-basis density block (Hermitian: the imaginary parts of its diagonal are roundoff).
template <class T> double TraceOf(const hmat_t<T>& Dp) {double t=0.0; for (size_t i=0;i<Dp.rows();i++) t+=std::real(Dp(i,i)); return t;}

// The PER-IRREP accelerator is templated on the BLOCK's matrix element type T (rX/cX convention); the
// run-level manager below is NON-template (doc/RealComplexPlan.md §6).  For T=double, hmat_t<double> IS
// smat_t<double>=rsmat_t, so the real path is unchanged.
template <class T> class tSCFIrrepAccelerator
{
public:
    virtual ~tSCFIrrepAccelerator() {};
    // Feed the current (AO) Fock matrix and the (orthonormal-basis) density matrix.
    virtual void UseFD(const hmat_t<T>& F, const hmat_t<T>& DPrime)=0;
    // Produce the next set of orbital coefficients (U, U', e), as SolveOrtho returns.
    // A Fock-extrapolator (DIIS) extrapolates F then diagonalizes; a direct minimizer
    // (GDM) rotates the current orbitals along the Grassmann manifold instead.
    virtual typename LASolver<T>::UUd_t NextOrbitals()=0;

    //! \name THE BLOCKED STEP (lane B stage c2, user rulings Q1-Q5 2026-12-14): \c NextOrbitals split at its diagonalisation, so the
    //! wave function diagonalises every block's F' in ONE \c Blocked_LASolver::SolveOrtho (threaded over blocks, bit-identical at any
    //! thread count).  For every child,
    //! \code NextOrbitals() == F=DiagonalisingFock() ? (AdoptDiagonalised(t=SolveOrtho(*F)), t) : SelfStep() \endcode
    //! The defaults keep a child that overrides none of the three on its own \c NextOrbitals (it steps itself).
    //!@{
    //! The F' (orthonormal frame) this block wants diagonalised this step -- DIIS its extrapolation, Null its F', GDM its seed or forced
    //! diagonalisation -- or nothing when the block takes its own step (a geodesic).  Called once per step, before either of the next two.
    virtual std::optional<hmat_t<T>> DiagonalisingFock() {return std::nullopt;}
    //! The SolveOrtho of the F' \c DiagonalisingFock gave: the child records what it keeps of it (GDM: the orbitals, a CG restart).
    virtual void AdoptDiagonalised(const typename LASolver<T>::UUd_t&) {}
    //! The block's own step, when \c DiagonalisingFock gave nothing.
    virtual typename LASolver<T>::UUd_t SelfStep() {return NextOrbitals();}
    //!@}

    // Direct-minimization line-search hooks (only GDM-style minimizers implement these).
    //   ComputeStep(): compute the search direction/geodesic for the current Fock without
    //     moving the orbitals.  Returns false if the accelerator does not support a line
    //     search, or wants the caller to fall back to NextOrbitals() (e.g. its seed step).
    //   OrbitalsAt(t,commit): orbitals at geodesic fraction t; commit=false is a pure trial
    //     (for evaluating the energy), commit=true takes the step.
    virtual bool ComputeStep() {return false;}
    virtual typename LASolver<T>::UUd_t OrbitalsAt(double t, bool commit) {return NextOrbitals();}
    //! STEP REJECTION (the bail-out callback; see the aggregate's twin for the full contract).
    virtual bool RejectStep() {return false;}
};

//! \brief ONE block's tangent vector: an ambient (n x nocc) matrix at the block's current point, real OR complex (the block's
//! scalar).  A one-of-N record (CLAUDE.md V-ONE-OF-N): exactly one realization is populated -- an empty matrix of the populated
//! kind is a PASSIVE block (no occupied-virtual pair).  Its own clients (the GDM block that made it) read it through \c As<T>(),
//! which THROWS on a mismatch; everyone above them (the direction models) uses only the space's Dot / Axpy.
struct BlockTangent
{
    mat_t<double> real;
    mat_t<dcmplx> cplx;
    bool          isComplex=false;
    BlockTangent() {}
    explicit BlockTangent(mat_t<double> m) : real(std::move(m)) {}
    explicit BlockTangent(mat_t<dcmplx> m) : cplx(std::move(m)), isComplex(true) {}
    template <class T> const mat_t<T>& As() const;
};
template <> inline const mat_t<double>& BlockTangent::As<double>() const
{ if (isComplex)  throw std::logic_error("BlockTangent: a complex block's tangent read as real");  return real; }
template <> inline const mat_t<dcmplx>& BlockTangent::As<dcmplx>() const
{ if (!isComplex) throw std::logic_error("BlockTangent: a real block's tangent read as complex"); return cplx; }

//! \brief THE GDM CURVATURE HISTORY, as a restore carries it (user ruling 2026-12-23, OpenWork [G7] "Save GDM's L-BFGS curvature
//! history"): an L-BFGS direction model's stored (s, y) pairs, each tangent ambient (n x nocc) at the point the pairs were last formed,
//! with that point's pseudo-canonical occupied orbitals (\c frame, the orthonormal basis), so a later run at the same density can carry
//! them onto its own frame.  A value record: the accelerator makes one (\c SCFAccelerator::MakeGDMHistory) and adopts one
//! (\c AdoptGDMHistory); the state file stores it.  EMPTY \c spaces = nothing learned.
struct GDMHistory
{
    //! One GDM block, in the manager's block order: its identity (the irrep's label, n, the occupied count) and its frame (EMPTY for a
    //! passive block, which holds no occupied-virtual pair).
    struct Block
    {
        std::string  irrep;
        size_t       n=0, nocc=0;
        BlockTangent frame;
    };
    //! One direction model's history over its space: the blocks it covers (indices into \c blocks), 1/<s,y> per pair, and s and y per
    //! pair, one \c BlockTangent per covered block.  Oldest pair first.
    struct Space
    {
        std::vector<size_t>                    blocks;
        std::vector<double>                    rho;
        std::vector<std::vector<BlockTangent>> s, y;
    };
    std::string        model;   //!< the direction model's name ("L-BFGS(8)")
    std::vector<Block> blocks;
    std::vector<Space> spaces;
    size_t Pairs() const { size_t m=0; for (const auto& sp:spaces) m+=sp.rho.size(); return m; }
};

//! \brief The RUN-LEVEL accelerator manager -- deliberately NON-template (doc/RealComplexPlan.md §6,
//! settled 2026-08-17).  Every block-typed object (DIIS \f$F'\f$/\f$E\f$ history, GDM orbitals/CG
//! tangents) lives in the per-irrep accelerator \c Create hands out, typed by the BLOCK's scalar;
//! the manager's own cross-block state (the DIIS B matrix and coefficients, error norms, trust/rung
//! counters) is REAL by construction.  So one manager serves real and complex blocks -- including,
//! eventually, BOTH IN ONE RUN (a mixed TRIM/general-k mesh) -- through the two typed \c Create
//! overloads, and a real block's history is stored real: the memory win needs no widening anywhere.
class SCFAccelerator
{
public:
    virtual ~SCFAccelerator() {};
    //! Create the per-irrep accelerator for one block, TYPED BY THE BLOCK (its \c LASolver's scalar).
    //! The manager registers the child on its scalar aggregation face and keeps no other reference.
    virtual tSCFIrrepAccelerator<double>* Create(const LASolver<double>*,const Irrep&, int occ)=0;
    virtual tSCFIrrepAccelerator<dcmplx>* Create(const LASolver<dcmplx>*,const Irrep&, int occ)=0;
    virtual bool CalculateProjections()=0;
    virtual void ShowLabels     (std::ostream&) const=0;   // DEPRECATED (doc/GPWPlan1.md item 2): the free-form
    virtual void ShowConvergence(std::ostream&) const=0;   //   label/value blob, superseded by the compact
                                                           //   Tag()/Count() accel column; retire once it proves out.
    //! The WORST block's [F',D'] (\c WorstIrrep): the accelerators' own measure, which their engage gates (EngageBelowFD), the ladder's
    //! hand-offs and the adaptive mixer read.
    virtual double GetError() const=0;
    //! THE STOP MEASURE [F,D]_occ (\c OccupiedNorm, OpenWork row 386): every block's share of its last \c UseFD, folded.  0 exactly when
    //! \c GetError() is 0 (a seed row, a zero-density start, a fresh rung with no error yet: "not measured", as the worst block reads).
    double GetErrorPerOccupied() const {return GetOccupiedNorm().Value();}
    //! \brief This row's [F,D] in both measures, or nothing when no block was computed: a rung that has no error of its own yet (the fresh DIIS
    //! rung a Ladder retreats onto, a seed row, a zero-density start) reads exactly 0, a dead value that looks like a perfect one.  (An
    //! empty irrep's exact 0 is not this: WorstIrrep takes the occupied blocks' max, so the whole reading is 0 only when none was computed.)
    std::optional<FDReading> Reading() const
    {
        const double worst=GetError();
        return worst==0.0 ? std::nullopt : std::optional<FDReading>({GetErrorPerOccupied(), worst});
    }
    //! The block sum behind it (empty where \c GetError() is 0).
    virtual OccupiedNorm GetOccupiedNorm() const=0;
    //! Compact self-identifier for the per-iteration \c accel column (doc/GPWPlan1.md item 2): a short tag
    //! ("Null", "DIIS", "GDM", ...) plus a \c Count() (DIIS projection depth; 0 when not meaningful).  The
    //! ladder delegates both to its active rung.  Distinct from \c GetError() (the [F,D] the column also shows).
    virtual const char* Tag  () const=0;
    virtual int         Count() const {return 0;}
    //! \brief Did the latest fixed-point step diagonalise THIS accelerator's Fock -- an extrapolation -- rather than the plain F'?
    //!
    //! The client is the trace's accel cell, which names the method that PRODUCED the iterate: DIIS bails to the plain F' until
    //! [F,D] < EngageBelowFD and two history entries exist, and those iterates are not DIIS's (OpenWork §3, user 2026-11-03/04:
    //! the cell read `DIIS` on every pre-engage row).  A direct minimizer's step is the line search, which the iterator tracks
    //! itself, so the default -- no extrapolation -- is right for Null and GDM.  The ladder answers for its live rung.
    virtual bool        Extrapolated() const {return false;}
    //! \brief THIS step's extrapolation weights as (iterations ago, c), 0 = this step's own Fock, \f$\sum c = 1\f$: the
    //! extrapolated Fock is \f$\sum_k c_k F(D_{in,k})\f$ over the inputs that many fixed-point steps back.  Empty unless
    //! \c Extrapolated().  The client is a DAMPED D mixer: F is affine in D (exactly for HF, to first order for DFT), so
    //! \f$\sum_k c_k F(D_{in,k}) = F(\bar D)\f$ with \f$\bar D=\sum_k c_k D_{in,k}\f$ -- the extrapolation IS the Fock of
    //! the extrapolated INPUT, and a damped step must start from \f$\bar D\f$.  Starting it from this step's D_in pairs the output of
    //! one point with the input of another: water LDA at a stated ceiling 0.3 then hit the iteration cap (lane A, 2026-11-11).
    virtual std::vector<std::pair<size_t,double>> ExtrapolationWeights() const {return {};}
    //! \brief DIIS history CONDITIONING: the smallest singular value of the bordered B matrix, i.e. the
    //! quantity \c SVTol is compared against.  NaN for an accelerator that keeps no history.
    //!
    //! REPORTED because it was not: the pruning that drops Nproj 8→2→1 near convergence fires on an
    //! ABSOLUTE threshold applied to a matrix whose scale is |[F,D]|², so it is really detecting "the
    //! residual got small", not "the history became dependent".  A run whose [F,D] plateaus (MnO: 1.6e-3,
    //! so B ~ 3e-6) therefore never prunes and keeps solving a possibly ill-conditioned system in silence.
    //! Read this beside the [F,D] column: MinSV ≪ [F,D]² means a DEPENDENT history that the absolute
    //! tolerance failed to catch.  (User's observation, 2026-08-10: "Nproj never drops for MnO".)
    virtual std::optional<double> MinSV() const {return std::nullopt;}
    // Has this accelerator run out of steam (ladder hand-off signal)?  Default: never.
    virtual bool Exhausted() const {return false;}
    // The SCF iterator reports the current total energy each macro-iteration.  The ladder
    // uses the energy change to decide hand-offs (see SCFAcceleratorLadder); others ignore it.
    virtual void SetEnergy(double E) {}
    //! THE NEXT ROW IS A SEED ROW (lane A 2026-12-06, an exact resume's first row; lane B review): the errors the next
    //! \c CalculateProjections reads are roundoff BY CONSTRUCTION -- the orbitals were restored as the eigenvectors of the very Fock
    //! they are read against.  Take them as "no error yet", as a zero-density start's: no history entry (a DIIS entry at ~1e-14 would
    //! pin every later extrapolation onto it), no best error, no hand-off.  Holds for that one call only.  Default: nothing to do.
    virtual void SeedRow() {}
    // Should the SCF iterator run its direct-minimization loop (geodesic line search, no
    // density mixing)?  True for a GDM-style minimizer; the ladder reports its active rung's.
    virtual bool WantsLineSearch() const {return false;}
    //! \brief The direct-min loop's SECOND phase: every block's \c ComputeStep() has built its gradient; now choose the search
    //! direction(s) and hand each block its part, so the line search can call \c OrbitalsAt.  A direction may span blocks (GDM's
    //! Joint partition), which is why it is the manager's call, made once all the blocks' gradients exist.  Default: nothing (a
    //! non-minimizer never line-searches); the ladder forwards to its active rung.
    virtual void ComputeDirection() {}
    //! \brief THE GDM CURVATURE HISTORY this accelerator has learned (\c GDMHistory), for a state file: EMPTY when it holds none (not a
    //! GDM, a PR-CG model, no pair stored yet).  The ladder answers for its GDM rung.
    virtual std::optional<GDMHistory> MakeGDMHistory() const {return std::nullopt;}
    //! \brief START FROM a saved history: the GDM's first direction step carries \a h onto its own frame (the run starts at the density
    //! the history was saved beside).  FALSE when this accelerator has no L-BFGS model to take it (DIIS, Null, a PR-CG GDM); THROWS
    //! when \a h's blocks do not match this run's GDM blocks (the caller's restore already matched the state's blocks to the run's).
    virtual bool AdoptGDMHistory(const GDMHistory& /*h*/) {return false;}
    //! \brief The FIRST-ORDER energy change of the direct-min trial at line-search fraction \a t, after \c ComputeDirection: the slope
    //! dE/dt at t = 0 along the trial path times the fraction each block moves (its trust cap applied).  The line search holds the energy
    //! it measures against it (an F that is not dE/dD shows as an energy that does not follow its own slope, doc/Pins.md pin 32a).
    //! nullopt: this accelerator predicts nothing (a non-minimizer).  GDM's override derives the factor; the ladder asks its active rung.
    virtual std::optional<double> LinearΔE(double /*t*/) const {return std::nullopt;}
    //! MAY this accelerator ever run the direct-min loop in this run (any rung of a ladder, not only the active one)?  Asked once,
    //! when the iterator lays out its trace: a run that may line-search shows the line search's t column.  Default false.
    virtual bool MayLineSearch() const {return WantsLineSearch();}
    //! Does this accelerator EXTRAPOLATE the Fock matrix over a history (DIIS)?  Asked by the density-mixer policy
    //! (\c SCFParams::Mixing::Auto): a density history (Pulay) beside a Fock history fights -- measured 2026-10-22,
    //! free Si k222 stalls and Si Γ diverges -- so Auto mixes linearly beside one.  A ladder answers for ANY rung it
    //! may run, not only the active one (it can fall back to DIIS mid-run).  Default false.
    virtual bool ExtrapolatesFock() const {return false;}
    //! R1.3 (doc/SCFRobustnessPlan.md): a change of extrapolator INSIDE this accelerator since the last call (a ladder's rung
    //! advance or retreat), handed to the owner, which prints it and acts on what it owns (the mixer this library cannot see).
    //! Taking it clears it.  Default: none.
    virtual std::optional<HandOffRequest> TakeHandOff() {return std::nullopt;}
    // Is a geodesic step actually READY this iteration (seeded + residual under its engage threshold)?  The
    // iterator runs the direct-min driver only when WantsLineSearch() AND CanLineSearch(); otherwise it does a
    // MIXED fixed-point step -- so a not-yet-ready minimizer degrades to a stable mixed diagonalize, never an
    // UNMIXED one (which runs away on ill-conditioned systems).  Default false: non-minimizers never line-search.
    virtual bool CanLineSearch() const {return false;}
    //! Is this accelerator's STANDING precondition met by the run's current occupation structure?  Distinct
    //! from \c CanLineSearch() (readiness THIS iteration: seeding, thresholds): this answers whether the
    //! accelerator can engage AT ALL for as long as the occupation policy holds.  A direct minimizer rotates
    //! an INTEGER-occupation determinant manifold, so a Fermi-SMEARED density (fractional occupations --
    //! D' non-idempotent) is structurally outside it, and a MOM occupation (integer, but not the leading
    //! block it rotates) puts its gradient on a different manifold than the density.  The LADDER gates its
    //! hand-off on this (never advance onto a rung that cannot engage) and RETREATS off a rung whose
    //! precondition has failed -- otherwise the loop degrades to bare mixed fixed-point steps under the
    //! minimizer's tag, which on an ionic cell is the unstable iteration the previous rung was taming
    //! (measured, MnO run 31: DIIS at -61.414 handed to a smeared-declined GDM and Kerker-only steps
    //! un-converged the run to a -60.49 limit cycle).  Default true: fixed-point accelerators have no such
    //! precondition.
    virtual bool Engageable() const {return true;}
    //! Has this accelerator RETREATED off a direct minimiser whose standing precondition failed (a Ladder stepping down from GDM to DIIS
    //! because D' left the integer-occupation manifold: a shared partly filled degenerate level)?  LATCHED.  A read-only FACT for the
    //! facade, whose policy ends a restored stage on it (OpenWork 3A [G2][G7], RestoredOffDirectMinManifold).  Default false: an
    //! accelerator with no rungs never retreats.
    virtual bool RetreatedOffDirectMin() const {return false;}
    //! The [F,D] below which this accelerator's ACTIVE direct minimiser engages (its \c EngageBelowFD); +infinity when it has none (a
    //! fixed-point accelerator never waits).  A read-only FACT for the iterator, which caps a RESTORED stage's first linear step when the
    //! stage's first reading sits above it (CLAUDE.md restart rule: a waiting GDM runs linear steps at 0.2-0.3, never 1.0; lane S
    //! 2026-12-16, LiCoO2 PBE+U k222 TZV2P stepped 1.0 into [F,D] 122).
    virtual double DirectMinEngageGate() const {return std::numeric_limits<double>::infinity();}

    //! STEP REJECTION -- the BAIL-OUT callback.  An accelerator PROPOSES a step; only the CALLER can judge
    //! it, because only the caller can evaluate the energy (the accelerator sits BELOW the wavefunction /
    //! Hamiltonian in the library DAG, which is exactly why the step body lives in the iterator at all).
    //! So acceptance is the caller's decision, and this is how the decision is reported back: the iterator
    //! calls \c RejectStep() when the proposed step was NOT acceptable -- for a direct minimizer, a line
    //! search that found no descent at ANY backtrack.
    //!
    //! The accelerator responds by DEGRADING its model (a CG minimizer drops its conjugacy history and
    //! shrinks its trust radius) and answers ONE question: is a RETRY worth attempting?
    //!   true  -- a fresh, more conservative direction is ready; the caller may line-search again.
    //!   false -- EXHAUSTED.  The accelerator MUST then leave itself in a state where \c ComputeStep()
    //!            returns false AND \c CanLineSearch() is false, so the caller's fallback (diagonalize,
    //!            then density-mix) is SAFE.  That guarantee is the whole point of the contract: without
    //!            it the caller cannot fall back at all, because \c NextOrbitals() on a minimizer holding
    //!            a live step TAKES that step (GDM: \c OrbitalsAt(1.0,true)) -- the very step just
    //!            rejected, at full length.
    //!
    //! Default false = "I have no step to reject and no retry to offer".  That is correct for every
    //! non-minimizer: their \c ComputeStep() is false to begin with, so the caller's fallback was already
    //! safe and a rejection simply degrades to it.
    virtual bool RejectStep() {return false;}
};

//=== TUNING KNOBS AND POLICY -- PUBLIC (lifted out of the .Internal. modules 2026-08-09) ==========
// These are what a USER sets, so they belong on the public face: a caller choosing DIIS wants Nproj and
// the residual gates, and a caller building a ladder must be able to name its scheduling signal.  They
// lived beside their implementations only because the molecular path reached them through a json blob;
// the moment a FACADE had to name them (Step 4) that placement became the thing forcing an Internal
// import across a library boundary.  The concrete accelerators still own the ALGORITHMS -- only the
// vocabulary moved.

struct DIISParams
{
    size_t Nproj;  //Number of terms to keep for proections.
    double EngageBelowFD;  //DIIS STARTS extrapolating once the residual [F,D] < EngageBelowFD.  (Named for what it DOES with
                           //  the residual it gates on -- the DIIS error IS [F,D], NOT the energy; the old "EMax" name was a trap,
                           //  and "FDMax" read as a convergence bound, V1.24(i).)  The FDMin field beside it was never read and
                           //  is gone (D-DIIS-FDMIN): convergence is the SCF's gate, not the accelerator's.
    double SVTol;  //DIIS bails out when the minimum singular value of B matrix is < SVTol;
    //! RELATIVE conditioning prune: purge the oldest history entry while svMin(B) < SVTolRel * max_i B_ii.
    //! The ABSOLUTE SVTol above is applied to a matrix whose scale is |[F,D]|^2, so it really detects "the
    //! residual got small", not "the history became DEPENDENT" (user diagnosis 2026-08-10, the reason the
    //! svMin trace column exists).  MEASURED biting on MnO run 32 (2026-08-11): [F,D] plateaus at ~5e-3
    //! (B ~ 2.5e-5) while svMin sits pinned at 1.0-1.1e-9 -- NEAR-SINGULAR relative to its own scale
    //! (4e-5) yet just above the absolute 1e-9, so DIIS kept solving a degenerate depth-8 system until a
    //! wild extrapolation threw the run off a converged -61.414 into a -60.49 limit cycle.  0 = off (the
    //! historical behavior; the molecular json door leaves it off) -- the SOLID door defaults it on.
    double SVTolRel=0.0;
};

struct GDMParams
{
    double EngageBelowFD;         //Engage the geodesic step once the residual [F,D] < EngageBelowFD (below that, run a
                          //  diagonalizing step).  Named for what it gates on -- [F,D], NOT the energy.
    double Trust=0.1;     //Trust radius: cap the largest geodesic rotation angle (radians) per step.
    //! Step-REJECTION policy (the \c RejectStep bail-out above).  On a rejected step the minimizer drops its
    //! CG history and multiplies the LIVE trust radius by \c TrustBackoff; once that falls below
    //! \c TrustMin it declares itself EXHAUSTED and forces a diagonalizing step, which is what makes the
    //! caller's fallback safe.  The budget is log(TrustMin/Trust)/log(TrustBackoff) retries -- 6 at these
    //! defaults from the GPW factory's Trust -- and an ACCEPTED step restores the full radius, so the
    //! backoff is per-step recovery rather than a ratchet.  Retries are not free (a full backtrack each), but
    //! a failure that is SCALE-INVARIANT is short-circuited by the caller long before the budget runs out.
    double TrustBackoff=0.25;
    double TrustMin=1e-4;
    //! PRECONDITIONER FLOOR on the diagonal orbital-Hessian denominator (eps_a - eps_i).
    //! The preconditioner divides the o-v gradient by that gap, which assumes it is POSITIVE -- true only at
    //! an aufbau point.  Two things go wrong without a floor, and the second is a correctness bug rather than
    //! a conditioning one:
    //!   * NEAR-DEGENERATE (gap -> 0): the step blows up along exactly the soft modes, which is the measured
    //!     GDM wander on diffuse bases (V1.24).
    //!   * NON-AUFBAU (gap < 0, i.e. an empty level below an occupied one -- a HOLE): the quotient FLIPS
    //!     SIGN, so that component of "steepest descent" points UPHILL, and the Polak-Ribiere denominator
    //!     Re<g,PG> can go negative and blow up beta with it.  A minimizer holding a hole -- which is the
    //!     normal state of a MOM or symmetry-broken run -- was therefore building an ascent direction from a
    //!     preconditioner that is not positive-definite.
    //! Clamping the denominator from below restores positive-definiteness, which is all a preconditioner has
    //! to be: it is a METRIC, not the Hessian, so a floored gap changes the step LENGTH along stiff modes and
    //! never the descent property.  0.1 Ha is well below a real HOMO-LUMO gap and well above the ties.
    double PCFloor=0.1;
    //! AUFBAU RE-PICK (OpenWork §3 "GDM crawls at a near-degenerate frontier", 2026-10-24).  GDM rotates the
    //! occupied block it was handed and never re-chooses it, so once a virtual of the SAME block drops below
    //! an occupied level the minimizer descends inside a non-aufbau manifold -- linearly, to a state above
    //! the ground state (the Mn-O dimer: 90 crawling steps, 5.65 mHa high).  When the block's lowest
    //! pseudo-canonical virtual sits more than \c AufbauTol below its highest occupied level, the block is
    //! re-picked as the lowest-energy set of the same size (first-order energy change eps_a - eps_i < 0,
    //! Janak) and the CG history restarts.  Only WITHIN a block: a cross-spin "hole" at fixed multiplicity, or
    //! a crossing between irreps, is a constraint the run asked for, not a defect.  0 disables.
    //! DEFAULT OFF (user 2026-10-24) because it MEASURED WORSE on both gates it was built for: β-MnO₂ m0 (GDM
    //! stage 9 -> 18 iterations, same energy, still ends non-aufbau) and the Mn-O dimer (a different state,
    //! still crawling).  Both frontiers are a near-degenerate pair with NO integer aufbau solution -- the swap
    //! crosses back once the density relaxes -- so at kT = 0 the honest answers are the smeared state or the
    //! non-aufbau integer minimum GDM already finds.  Kept as an option (set e.g. 1e-5) for a frontier that
    //! does have one; OpenWork §3 "GDM crawls at a near-degenerate frontier" has the numbers.
    double AufbauTol=0.0;
    //! Re-picks allowed per block before GDM concludes the frontier has NO integer aufbau solution (a
    //! degenerate pair that crosses back after every swap -- the ground state is then fractional, i.e. needs
    //! smearing) and stops re-picking, loudly.
    int    AufbauMaxRepicks=8;
    //! THE SEARCH DIRECTION (lane A, 2026-11-13; qchem.SCFAccelerator.Internal.GDMDirection).  Two INDEPENDENT choices:
    //! the MODEL that turns gradients into a direction, and the PARTITION of the blocks into spaces (one model per space).
    //! PolakRibiereCG x PerBlock is GDM as it was; LBFGS x Joint learns the curvature across the spin/irrep blocks with ONE
    //! step length (the Mn-O dimer: per-block CG 2-cycled in the minority spin and pinned the shared t, OpenWork §3).
    enum class Direction { PolakRibiereCG, LBFGS };
    enum class Partition { PerBlock, Joint };
    Direction DirectionModel=Direction::PolakRibiereCG;
    Partition BlockPartition=Partition::PerBlock;
    size_t    LBFGSDepth=8;   //!< stored (s,y) pairs (LBFGS only)
};

//! Which convergence signal drives the TAIL hand-off (see the design notes above + doc/SCFStrategyPlan.md).
//! The scheduling signal is a LOOP-FACE policy, NOT a per-rung param -- the ladder already consumes both
//! signals (SetEnergy + GetError), so the choice lives here, once, rather than smeared across the rungs.
//!   Error       -- switch once the residual [F,D] < switchat.  Right for well-conditioned MOLECULES, where
//!                  [F,D] (the true orbital gradient) drives cleanly to 0.
//!   EnergyChange -- switch once |ΔE/E| < switchat.  Right for SOLIDS, where [F,D] is contaminated by
//!                  charge-transfer slosh / diffuse-mode ill-conditioning / giant-response spikes and may
//!                  never settle, while the total energy (a variational scalar) does.
enum class ScheduleSignal { Error, EnergyChange };

using SCFIrrepAccelerator  = tSCFIrrepAccelerator<double>;  using cSCFIrrepAccelerator = tSCFIrrepAccelerator<dcmplx>;
// (No r/c manager aliases: SCFAccelerator is ONE non-template type serving both scalar paths -- §6.)

} //namespace

