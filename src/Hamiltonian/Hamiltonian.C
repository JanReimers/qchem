// File: Hamiltonian.C  Interface a Hamiltonianian operator.
export module qchem.Hamiltonian;
import std.compat;
export import qchem.ChargeDensity;
import qchem.Streamable;
import qchem.Structure;   // the atoms a force is taken in (GeometryOptimizationPlan §13)
import qchem.UnitCell;    // the cell a stress is taken in (its volume; CellHalf_Design §5)
export import qchem.Energy;
export import qchem.Hamiltonian.Types;
export import qchem.Hamiltonian.TermRole;   // TermRole / TermRoles: what each term face's Role() answers (user rulings 2026-12-20)
export import qchem.Hamiltonian.Difference; // TermValues / ΔH, TermEnergyValues / ΔE: what tHamiltonianAt::MakeTermValues / MakeTermEnergyValues hand out, and their operator-
export import qchem.Hamiltonian.HubbardEstimator;   // HubbardUEstimator / HubbardEstimate / ACBN0Estimator (DFT+U increment 3, H5)
export import qchem.Hamiltonian.HubbardUTarget;      // what a U estimator does TO the +U term (LinearResponsePlan §3d Q6)
export import qchem.Hamiltonian.HubbardChannels;    // the +U projectors a linear response perturbs/measures (LinearResponsePlan R0)
export import qchem.ChargeDensity.TransitionDensity; // δD: what the response kernel consumes (LinearResponsePlan C1)
export import qchem.Hamiltonian.TransitionFock;      // δF: what it answers (C2)


export namespace qchem::Hamiltonian
{

using ChargeDensity::tStatic_CC;
using ChargeDensity::tDynamic_CC;
using ChargeDensity::ρ;
using ChargeDensity::tDM_CD;
using ChargeDensity::rDM_CD;
using ChargeDensity::cDM_CD;
using ChargeDensity::rDM_CD;
using ChargeDensity::TransitionDensity;
using ChargeDensity::DensityID;   // moved down beside tDynamic_CC (V1.35); Hamiltonian clients keep the old spelling

//! \brief A Hamiltonian is a sum of additive terms (a "HamiltonianTerm", HT) in three families, split by
//! what each needs to assemble its one-irrep matrix block:
//! - \ref tStatic_HT    "rStatic_HT"     -- density-INDEPENDENT (kinetic, nuclear attraction); built once.
//! - \ref tDynamic_HT   "rDynamic_HT"    -- depends on \f$\rho(\mathbf r)\f$ but only PER-IRREP (a fit, or
//!   \f$\rho\f$ on a mesh), no cross-irrep coupling: DFT \f$V_{xc}\f$, fitted Coulomb.
//! - \ref tDynamic_HF_HT "rDynamic_HF_HT" -- WHOLE-SYSTEM Hartree-Fock (exact 4-index Coulomb/exchange),
//!   coupling every irrep block through the ERI \f$(ab|cd)\f$.
//!
//! Templated on the matrix element type \c T (\c double for atoms/molecules; \c dcmplx for the plane-wave
//! lattice lineage).  \c hmat_t<double> IS \c rsmat_t and \c tobs_t<double> IS \c robs_t, so the \c <double>
//! aliases below leave all existing real code unchanged.

//! \brief THE CAPABILITY OF OWNING IRREP-KEYED PER-BLOCK CACHES -- and therefore of having BLOCKS to
//! build before the Fock loop (R1.0h; V1.41 stage 3).  \a TRun is the RUN's scalar: the composite basis a term is
//! handed, whatever the scalar of the individual blocks it serves.
//!
//! ★★ WHY THIS FACE EXISTS, AND WHY IT IS A DIAMOND ON PURPOSE (user, 2026-09-10: *"Diamonds are a very
//! useful design pattern IF they are done correctly"*).  Building blocks is a property of OWNING A BLOCK CACHE.  (It was
//! HT_SlotOwner while the Fock loop filled the cache lazily and the hook only pre-inserted map nodes for it; the blocks are built
//! here now, so the class is named for what it owns -- user, 2026-11-07, "let's keep name honest".)
//! It is not a property of being dynamic rather than static, and not a property of a block's scalar -- so it
//! belongs on neither of those hierarchies, and putting it on both is what produced two hooks
//! (`PrepareSlots` + `PrepareRealSlots`, now `BuildBlocks`) for one idea.  Hoisting it to a data-free abstract base that BOTH
//! hierarchies inherit VIRTUALLY is exactly the pattern CLAUDE.md describes as this project's design, and
//! it collapses the two hooks into one.
//!
//! ⇒ **A TERM SERVING BOTH CORNERS GETS ONE VIRTUAL AND MUST OVERRIDE IT ONCE.**  Its two caching mixins
//! each override the same function from the same virtual base, so the final overrider is AMBIGUOUS until the
//! term writes it -- a compile error that forces the term to state "I own two caches", which is true and
//! worth saying.  That is the diamond doing its job, not a hazard.
//!
//! ✅ **THE AXIS FUSION IS GONE (V1.35, 2026-11-07).**  `Dynamic`-vs-`Static` and the BLOCK scalar are orthogonal; the real-block
//! corner used to be separately NAMED types (`Dynamic_HT_RealBlock`, `Dynamic_CC_RealBlock`, `Static_HT_RealBlock`) with 31
//! `*R`-suffixed methods.  The corner was only ever the density argument: once the block query takes a \c DensityID, a complex
//! run's term serves a real block through its ordinary \c tStatic_CC<double> / \c tDynamic_CC<double> faces, and this hook is
//! what such a term's second cache shares.
template <class TRun> class HT_BlockOwner
{
public:
    virtual ~HT_BlockOwner() = default;
    //! \brief BUILD EVERY BLOCK THE RUN WILL ASK FOR, for the density \a cd, so the block query is a pure READ (user ruling
    //! 2026-11-07, "Approve, rename it"; it was PrepareSlots, which only created empty slots for a lazy fill).
    //!
    //! ★ WHY THE BLOCKS ARE BUILT HERE.  Density-dependent state is built at the refresh, never lazily (CLAUDE.md).  A block
    //! query that filled its own slot was a hidden write in the block path, and under threads over blocks a race on the cache
    //! map.  The refresh knows every irrep (\a bs) and the Fock loop reads every block anyway, so building them all here costs
    //! the same work, and \c GetMatrix then mutates nothing.
    //!
    //! ★ THE CONTRACT (doc/KAxisPlan.md P2).  The caller is \c tHamiltonian::RefreshForDensity(bs, cd), which runs each term's
    //! own \c RefreshForDensity(cd) first, so the blocks are built from state made for \a cd.  A dynamic term ALWAYS rebuilds
    //! (a parameter written under the same density is seen by the next refresh, so nothing is ever invalidated) and stamps
    //! \a cd's \c DensityID, against which \c GetMatrix checks and THROWS.  \a bs null (an energy evaluation): no blocks to
    //! build.  \a cd null (no density yet): static slots only.  A STATIC term's blocks never change, so it creates the slots and
    //! may fill each on first read.
    //!
    //! ⛔ PURE, never defaulted: a defaulted no-op is how a term silently skips a phase it needs, which is
    //! exactly what happened while \c RefreshForDensity had one (see there).
    virtual void BuildBlocks(const tbs_t<TRun>* bs, const ρ* cd) const=0;
};

//! \brief A density-INDEPENDENT Hamiltonian term (kinetic, nuclear attraction, ...): built once and reused
//! unchanged every SCF iteration.
template <class T> class tStatic_HT
    : public virtual Streamable
    , public virtual tStatic_CC<T>
    , public virtual HT_BlockOwner<T>      //!< it owns an Irrep-keyed block cache, which BuildBlocks fills (R1.0h; V1.41 stage 3)
{
public:
    //! One-irrep matrix block \f$\langle i|\hat h|j\rangle\f$ for basis \a bs and spin \a s.
    virtual ReadOnly<hmat_t<T>> GetMatrix(const tobs_t<T>*,const Spin&) const=0;
    // BuildBlocks comes from HT_BlockOwner<T>.  ⚠ A static term's cache is NEVER cleared (its blocks are
    // geometry-fixed): it creates each slot in the phase, so no block read ever inserts, and fills a slot on first read.
    //! Add this term's energy contribution (contracted against the density matrix \a cd) into the breakdown.
    virtual void             GetEnergy(EnergyBreakdown&,  const tDM_CD<T>*) const=0;
    virtual bool             IsRelativistic() const {return false;}   //!< relativistic (Dirac) term? (default no)
    //! \brief Does the VIRIAL THEOREM still hold with this term in the Hamiltonian?  (default yes)
    //!
    //! \f$2\langle T\rangle=-\langle V\rangle\f$ needs a potential that is HOMOGENEOUS OF DEGREE -1,
    //! i.e. genuinely Coulombic.  Pseudopotentials are not (an erf-screened local part plus KB projectors),
    //! so any PP term answers false -- and so should any future term with the same property (an external
    //! or model potential, a finite field, a cutoff Coulomb).  **Named for what the CLIENT consumes -- is
    //! the virial meaningful? -- not for the CAUSE (\c IsPseudopotential), because PPs are not the only
    //! thing in electronic structure that breaks it** (user, 2026-08-10; the same lesson as R1.7).
    //! NOTE the RELATIVISTIC case is different and is NOT this flag: the Dirac virial is still valid, it
    //! just has a different ideal ratio (1 rather than 2), which \c IsRelativistic already selects.
    virtual bool             IsVirialValid () const {return true; }   //!< virial theorem still meaningful?
    //! \brief Restricted to a REAL basis block, is this term's matrix real-symmetric?  The term half of
    //! doc/RealComplexPlan.md's rule (block real ⇔ irrep real ∧ every term preserves real).  Constant per
    //! term TYPE: kinetic / Coulomb / XC / local-PP / KB all yes (the default); a spin-orbit
    //! (\f$L=-i\,r\times\nabla\f$) or vector-potential (\f$p\to p+A/c\f$) term answers no.
    virtual bool             PreservesReal () const {return true; }   //!< real basis block ⇒ real matrix?
    //! \brief WHAT THIS TERM IS, in physics: the roles it plays over the closed \c TermRole list (user rulings 2026-12-20, "Yes to both:
    //! eight roles, and Outcome from operator-", and a ninth, "I think rest mass should be its own Role"; CleanCode D-TERMS-OMIT-HF step 3).  Constant per term (a composite answers the union of
    //! its parts).  What a client does with it: PAIR one Hamiltonian's terms with another's (the ΔH of two Hamiltonians at one D), and
    //! FILTER them (a climb leaving out the Hartree term asks \c Has(TermRole::Hartree)).  PURE: every term answers.
    virtual TermRoles        Role() const=0;
};

//! \brief A PER-IRREP density-dependent term (DFT/fitted Coulomb + \f$V_{xc}\f$): builds ONE irrep's block
//! from the density (a fit, or \f$\rho(\mathbf r)\f$ on a mesh), with no cross-irrep coupling.
//!
//! Energy is taken via \c DM_Contract (a per-irrep \c GetEMatrix round-trip) -- contrast \ref tDynamic_HF_HT,
//! whose exact exchange forbids that shortcut.
//!
//! The term therefore has TWO matrix faces, and the split is PHYSICS, not plumbing: \c GetMatrix is the
//! POTENTIAL block that goes into the Fock/KS assembly (V), \c GetEMatrix is the block whose D-contraction
//! is the term's ENERGY (E).  \f$E=D\cdot V\f$ for every term except the xc family, so \c GetEMatrix
//! defaults to \c GetMatrix here and only the xc terms override it.
template <class T> class tDynamic_HT
    : public virtual Streamable
    , public virtual tDynamic_CC<T>
    , public virtual HT_BlockOwner<T>      //!< it owns an Irrep-keyed block cache, which BuildBlocks fills (R1.0h; V1.41 stage 3)
{
public:
    // GetMatrix(bs, s, DensityID), the block query, comes from tDynamic_CC<T> (V1.35, user ruling 2026-11-07): the block is a
    // read of what RefreshForDensity built, so it names the density and never receives it.
    //! \brief PRE-WARM every density-dependent memo of this term for \a cd -- the EAGER REFRESH PHASE.
    //!
    //! WHAT PROBLEM THIS SOLVES (doc/OpenWork.md item **KP**, 2026-09-07).  A term's expensive
    //! density-derived state -- the Hartree \f$V_H\f$ field, \f$\rho\f$ on the XC quadrature's points --
    //! is **k-INDEPENDENT**: one object, correct for every Bloch block of the iteration.  But it is filled
    //! LAZILY, on whichever block asks first, which turns a read-only shared resource into a
    //! **write-on-first-touch**.  That is the single thing standing between the per-block loop in
    //! \c tBlocked_WF::DoSCFIteration and running its blocks concurrently -- the k-point / irrep parallel
    //! axis every other code has (CP2K's \c PARALLEL_GROUP_SIZE, QE's pools, VASP's \c KPAR).
    //!
    //! ⚠ **THIS DOES NOT REPLACE THE LAZY FILL, IT PRE-WARMS IT.**  Every memo keeps its own density-serial
    //! guard, and those guards remain the correctness mechanism: a term reached with an unrefreshed density
    //! still computes the right answer.  What the phase buys is that in the ORDINARY path nothing is
    //! written during the block loop.  Claiming more -- asserting the lazy path unreachable -- would be
    //! false: energy evaluation and the unit tests drive terms outside any prologue.
    //!
    //! ⛔ **PURE, NOT DEFAULTED (user, 2026-09-10).**  It used to default to a no-op "because a term with no
    //! density-dependent memo has nothing to warm".  That set turned out to be EMPTY, and the sentence was
    //! hiding real gaps -- anything deriving from \c tDynamic_HT is density-dependent BY DEFINITION, so the
    //! question always has a real answer.  A census of all eight concrete derivations found: four override
    //! it; \c FittedVee and \c FittedVxc have a k-independent fitted potential they were refitting LAZILY,
    //! from inside the block loop, which is exactly what this phase exists to hoist out; \c FittedVxcPol is
    //! a FORWARDING term whose two children were never reached by the fold at all.  A silent default let all
    //! three opt out of a phase they needed.
    //! ⇒ Every term ANSWERS, and a term with genuinely nothing to warm writes `{}` and says WHY -- which
    //! ISOLATES the one such term (\c FittedVcorrPol) instead of hiding it in a default.
    virtual void RefreshForDensity(const ρ*) const=0;
    // BuildBlocks comes from HT_BlockOwner<T> -- see it.  Hoisted there 2026-09-10 so that a term owning a
    // SECOND cache (the real-block one) overrides ONE function instead of two.
    //! \copybrief tDynamic_CC::GetEMatrix
    //! Default: \f$E=D\cdot V\f$, so the energy matrix IS the potential block.  Overridden ONLY where that
    //! identity fails -- the xc family, whose energy density \f$\epsilon_{xc}\f$ is not its potential
    //! \f$v_{xc}\f$ (see \c tDynamic_CC::GetEMatrix).
    virtual ReadOnly<hmat_t<T>> GetEMatrix(const tobs_t<T>* bs,const Spin& s,DensityID id) const override
    {return this->GetMatrix(bs,s,id);}
    //! Add this term's energy contribution (density matrix \a cd) into the breakdown.
    virtual void             GetEnergy(EnergyBreakdown&,  const tDM_CD<T>*) const=0;
    // No SiteMoments here since V-NONLINEAR-MESH (user ruling 2026-11-20 1(a)): the partition is the Hamiltonian's nonlinear mesh's,
    // so tHamiltonian::SiteMoments asks the mesh; no term owns or answers it.
    virtual bool             IsRelativistic() const {return false;}   //!< relativistic (Dirac) term? (default no)
    //! \brief Does the VIRIAL THEOREM still hold with this term in the Hamiltonian?  (default yes)
    //!
    //! \f$2\langle T\rangle=-\langle V\rangle\f$ needs a potential that is HOMOGENEOUS OF DEGREE -1,
    //! i.e. genuinely Coulombic.  Pseudopotentials are not (an erf-screened local part plus KB projectors),
    //! so any PP term answers false -- and so should any future term with the same property (an external
    //! or model potential, a finite field, a cutoff Coulomb).  **Named for what the CLIENT consumes -- is
    //! the virial meaningful? -- not for the CAUSE (\c IsPseudopotential), because PPs are not the only
    //! thing in electronic structure that breaks it** (user, 2026-08-10; the same lesson as R1.7).
    //! NOTE the RELATIVISTIC case is different and is NOT this flag: the Dirac virial is still valid, it
    //! just has a different ideal ratio (1 rather than 2), which \c IsRelativistic already selects.
    virtual bool             IsVirialValid () const {return true; }   //!< virial theorem still meaningful?
    //! \copydoc tStatic_HT::PreservesReal
    virtual bool             PreservesReal () const {return true; }   //!< real basis block ⇒ real matrix?
    //! \copydoc tStatic_HT::Role
    virtual TermRoles        Role() const=0;
};

//! \brief A WHOLE-SYSTEM Hartree-Fock term: exact 4-index Coulomb \f$J\f$ / exchange \f$K\f$.
//!
//! Unlike \ref tDynamic_HT (per-irrep, density-only) an HF term couples EVERY irrep block through the ERI
//! \f$(ab|cd)\f$, so it consumes the whole (composite) basis \a wholeBasis -- \c Iterate<tobs_t>() over it
//! yields the irrep blocks -- and builds them all together (cached, then sliced per irrep).  It is
//! deliberately NOT a \c tDynamic_CC: its energy comes from its OWN cached blocks (\c DM_ContractBlocks),
//! not a per-irrep \c GetMatrix round-trip -- which is why it needs only the 4-arg \c GetMatrix, no 3-arg.
//!
//! The call flow, from the SCF driver down into the ERI bra-ket-symmetry scatter (\c ScatterBoth that banks
//! \f$J(i,j)=J(j,i)^{\mathsf T}\f$ by scattering one canonical block into both Fock sub-blocks):
//! \image html scf_hf_call_flow.svg "SCF iteration + HF Fock-build: Blocked_WF::DoSCFIteration inward" width=520
//! (source: doc/diagrams/scf_hf_call_flow.svg; doc/diagrams is on the Doxyfile IMAGE_PATH.  Full rationale:
//! doc/ERI4Rework.md \S5.4.)
template <class T> class tDynamic_HF_HT
    : public virtual Streamable
{
public:
    //! Whole-system Fock block for irrep \a bs / spin \a s for the density \a id names (a READ of what the refresh built), using \a wholeBasis (the
    //! composite basis) as the cross-irrep view.  \a wholeBasis is REQUIRED -- a null basis throws (an HF
    //! term cannot be built one irrep at a time).
    virtual ReadOnly<hmat_t<T>> GetMatrix(const tobs_t<T>*,const Spin&,DensityID,
                                       const tbs_t<T>* wholeBasis) const=0;
    //! \brief THE EAGER REFRESH PHASE for a whole-system term (V1.41 stage 2, user ruling 2026-11-07 "Approve (a)"): build the J/K
    //! blocks of every spin channel \a cd resolves, so \c GetMatrix and \c GetEnergy only READ them.  \a wholeBasis is the composite
    //! basis the blocks are keyed against; it is latched on the first non-null call and a null one (an energy evaluation) reuses it.
    virtual void             RefreshForDensity(const tbs_t<T>* wholeBasis, const ρ* cd) const=0;
    //! \brief THE ROUNDOFF BOUND of this term's blocks at \a cd (OpenWork row 381; user ruling 2026-12-20, verbatim: "1(a) and 2(a), both
    //! faces."): per spatial irrep block of \a wholeBasis, an elementwise \f$E \ge |fl(F_{term}) - F_{term}|\f$ for spin \a s -- the
    //! accumulation's roundoff, which the [F,D] floor carries to its measure (\c SCFAccelerators::PropagatedFockBound).  A pure function of
    //! \a cd: it reads no refreshed state, so a READ view of the Hamiltonian can ask it.  Empty optional: this term cannot bound its
    //! blocks on this basis (reported, never taken as zero).  DEFAULT: an empty blocked matrix -- no bound beyond the transform's.
    virtual std::optional<tBlockedMatrix<double>> MakeRoundoffBound(const Spin& s, const ρ* cd, const tbs_t<T>* wholeBasis) const
        {return tBlockedMatrix<double>();}
    //! Add this term's energy (e.g. \f$E_{ee}=\tfrac12\,\mathrm{Tr}(D\,J)\f$) from \a cd into the breakdown.
    virtual void             GetEnergy(EnergyBreakdown&,  const tDM_CD<T>*) const=0;
    virtual bool             IsRelativistic() const {return false;}   //!< relativistic (Dirac) term? (default no)
    //! \brief Does the VIRIAL THEOREM still hold with this term in the Hamiltonian?  (default yes)
    //!
    //! \f$2\langle T\rangle=-\langle V\rangle\f$ needs a potential that is HOMOGENEOUS OF DEGREE -1,
    //! i.e. genuinely Coulombic.  Pseudopotentials are not (an erf-screened local part plus KB projectors),
    //! so any PP term answers false -- and so should any future term with the same property (an external
    //! or model potential, a finite field, a cutoff Coulomb).  **Named for what the CLIENT consumes -- is
    //! the virial meaningful? -- not for the CAUSE (\c IsPseudopotential), because PPs are not the only
    //! thing in electronic structure that breaks it** (user, 2026-08-10; the same lesson as R1.7).
    //! NOTE the RELATIVISTIC case is different and is NOT this flag: the Dirac virial is still valid, it
    //! just has a different ideal ratio (1 rather than 2), which \c IsRelativistic already selects.
    virtual bool             IsVirialValid () const {return true; }   //!< virial theorem still meaningful?
    //! \copydoc tStatic_HT::PreservesReal
    virtual bool             PreservesReal () const {return true; }   //!< real basis block ⇒ real matrix?
    //! \copydoc tStatic_HT::Role
    virtual TermRoles        Role() const=0;
};

//! ONE δ's first-order Fock change from ONE term: built by \c TermLinearisation::ForDelta, immutable afterwards.
template <class T> class TermResponse
{
public:
    virtual ~TermResponse() = default;
    //! This term's \f$\delta F=(\partial F_{\rm term}/\partial D)\,\delta D\f$ on ONE coupled block pair (\a bra <- \a ket) for spin \a s,
    //! AO basis: bra rows x ket columns.  A READ: the kernel calls it for different pairs CONCURRENTLY (doc/KAxisPlan.md P1).  A term
    //! whose answer needs per-block state built on first use guards that cache itself (\c qchem::LazyLock).
    virtual mat_t<T> GetMatrix(const tobs_t<T>* bra, const tobs_t<T>* ket, const Spin& s) const=0;
};

//! ONE term linearised at ONE density \f$D_0\f$: built by \c tResponse_HT::Linearise, immutable afterwards.  Refers to its term, so
//! keep the Hamiltonian alive while it is used (as \c ResponseKernel does).
template <class T> class TermLinearisation
{
public:
    virtual ~TermLinearisation() = default;
    //! THE RESPONSE PHASE (pin 11): build \a delta's block-independent state ONCE, before the kernel's block loop.
    virtual std::unique_ptr<const TermResponse<T>> ForDelta(const TransitionDensity<T>& delta) const=0;
};

//! \brief THE LINEARISED TERM: a dynamic term's first-order Fock change under a transition density
//! (doc/LinearResponsePlan.md §3 row H2, §3c).  A cross-cast CAPABILITY on the dynamic terms of both families
//! (the RealBlock idiom): the response kernel asks each dynamic term for it, and a dynamic term WITHOUT it
//! makes \c tHamiltonian::MakeResponseKernel throw -- never a silent zero.  Static terms are never asked:
//! they do not depend on D, so their first-order change is zero by definition.
//!
//! \par STATE OWNERSHIP (V-RESPONSE-STATE stage 2; user ruling 2026-12-12, "Approve stage 2 (Recommended)").  A term holds NO response
//! state.  Its linearisation at \f$D_0\f$ (\c TermLinearisation: \f$f_{xc}[\rho_0]\f$, the GGA kernel) is RETURNED, and lives as long
//! as the kernel that asked for it; each δ's response (\c TermResponse: \f$\delta V_H\f$, \f$\delta v\f$, the response J/K) is
//! RETURNED by the linearisation, built once and immutable afterwards.  So a block query is a read of an object that cannot be
//! asked before it exists, any number of δ may be in flight at once, and nothing is keyed on a serial.  It replaced
//! \c RefreshForDensity(wholeBasis, D0, δ) + \c GetMatrix(bra, ket, s, δ), whose state sat in one mutable slot on the term.
template <class T> class tResponse_HT
{
public:
    virtual ~tResponse_HT() = default;
    //! Linearise this term about \a D0 over the composite \a wholeBasis.  A linear term (J, K, Hartree) ignores \a D0; the XC kernel
    //! \f$f_{xc}[\rho_0]\f$ needs it (R2).  A term that cannot be linearised in its current state (an unfrozen +U) REFUSES here.
    virtual std::unique_ptr<const TermLinearisation<T>> Linearise(const tbs_t<T>* wholeBasis, const ρ* D0) const=0;
    //! \brief Why \c Linearise would refuse, in the term's own words; EMPTY = it builds (the twin of \c tGeometryGradient_HT::MissingdE_dR;
    //! user ruling 2026-12-20, "Yes, add MissingδF_δD()": the Hamiltonian's \c MissingδF_δD folds it).  PURE, so no term can answer
    //! "" by default and leave a refusal unseen.  CLIENT: \c tHamiltonian::MissingδF_δD, before a kernel is built.
    virtual std::string MissingδF_δD() const=0;
};

//! \brief THE HAMILTONIAN'S LINEARISATION at one density \f$D_0\f$: \f$\delta F=(\partial F/\partial D)\,\delta D\f$
//! (doc/LinearResponsePlan.md §3 row H1).  The ONE thing a Hamiltonian learns for perturbation theory, and it
//! is theory-neutral: CPHF (J - K), CPKS (J + f_xc), TDHF/TDDFT (Casida A±B), the MP2 Z-vector and DFPT all
//! use it.  Named for what the client consumes -- "what Fock change does this density change induce" -- not
//! after any one method.  Built by \c tHamiltonian::MakeResponseKernel; refers to that Hamiltonian's terms, so
//! keep the Hamiltonian alive while it is used.
template <class T> class ResponseKernel
{
public:
    virtual ~ResponseKernel() = default;
    //! δF on every block pair \a delta's selection rule couples, over the kernel's whole basis.
    virtual std::unique_ptr<TransitionFock<T>> InducedFock(const TransitionDensity<T>& delta) const=0;
};

//====================================================================================================
//  REAL-BLOCK TERMS (doc/RealComplexPlan.md Step 3c; V1.35 2026-11-07).  In a mixed-mesh run the terms are built ONCE,
//  typed by the RUN's working scalar (dcmplx) -- their block-independent state (V_H(G), the XC rho rasters, the models) is
//  shared across blocks -- but a TRIM block's basis is tobs_t<double> (Step 3a) and its H block is real.  Such a term answers
//  the real block through its ordinary REAL faces, ChargeDensity::tStatic_CC<double> / tDynamic_CC<double>, which the
//  assembly cross-casts to (abstract to abstract; a term without them fails LOUDLY).  The real faces were once separate
//  run-typed types (Static/Dynamic_HT_RealBlock): the corner was only ever the density argument, and a DensityID removed it.
//  Caching lives in the Internal mixins (Static/Dynamic_HT_RealBlock_Imp), mirroring tStatic/tDynamic_HT_Imp exactly.
//====================================================================================================

//! \brief The REAL-BLOCK ASSEMBLY face of a complex-run Hamiltonian (Step 3c-2): fold the term set's
//! real block faces (tStatic_CC<double> / tDynamic_CC<double>) into one real Fock/KS block for a real TRIM basis block.
//! Attached (conditionally) to \c tHamiltonian<dcmplx> only; a real-faced Hamiltonian's native
//! \c MakeMatrix already IS real.  The per-block WF child (\c tIrrepWF<double> inside a complex run)
//! drives its Fock build through this face.
class Ham_RealBlock
{
public:
    virtual ~Ham_RealBlock() {};
    virtual hmat_t<double> MakeMatrix(const tobs_t<double>*,const Spin&,const ρ*,
                                     const tbs_t<dcmplx>* wholeBasis) const=0;
    //! The REAL-TRIM-block twin of \c tHamiltonian::MakeTermMatrices (per term, the real-block \c MakeMatrix's terms).  It lives here,
    //! on the complex-run face, beside its \c MakeMatrix twin: on \c tHamiltonian<T> the two overloads differed only by the density's
    //! T, and once the density is the T-free \c ρ they would be the same signature for T = double (V-RHO-UNTEMPLATE).  A caller holding
    //! a \c tHamiltonian<dcmplx> reaches it by an upcast to this face (a base of that class).  Empty for a Hamiltonian with no term list.
    virtual std::vector<hmat_t<double>> MakeTermMatrices(const tobs_t<double>*, const Spin&, const ρ*) const {return {};}
};
struct NoHam_RealBlock {};
template <class T> using HamRealBlockBase =
    std::conditional_t<std::is_same_v<T,dcmplx>, Ham_RealBlock, NoHam_RealBlock>;


//! \brief ONE TERM's identity and OWN energy at a density -- the GRID AUDIT's row (\c SolidCalculation::GridAudit,
//! doc/GridEpsilonPlan.md §3): two rasters' SUMMED Fock can agree by cancellation while one term is off (which is what forces see), so
//! the audit compares term by term.  \c label = the term's own description (its Write's first line); \c entries = the
//! \c EnergyBreakdown names it reports (two terms may share one, e.g. the local-PP halves both report Een); \c E = its own sum.
struct TermEnergy { std::string label, entries; double E=0.0; };
//! One term's force at fixed D (GeometryOptimizationPlan §13.2), MakeTermEnergies' derivative twin, index for index (HF terms included): \c label as there;
//! \c missing = the term's MissingdE_dR (empty exactly when \c F holds its −∂E_term/∂R_A, one entry per atom).
struct TermForce { std::string label, missing; rvec3vec_t F; };
//! One term's virial at fixed D (MakeTermVirials, the strain twin of TermForce): EMPTY missing = V is its ∂E/∂ε, gradient sign, Ha.
struct TermVirial { std::string label, missing; rmat3d_t V; };

//! \brief ONE BLOCK's WEAKEST directions, the probe of the quotient range audit (\c tHamiltonian::MakeTermRangeAudit; user rulings
//! 2026-11-25, "Hamiltonian answers it" and "... by asking each term"): the lowest eigenpairs of the block's overlap,
//! \f$S v_j=\lambda_j v_j\f$, \f$v_j^\dagger v_j=1\f$, so \f$v_j^\dagger S v_j=\lambda_j\f$.  Columns of \c v, eigenvalues in \c lambda;
//! a real TRIM block of a complex run carries its (real) vectors in the run's scalar.  Empty = nothing to probe on this block.
template <class T> struct WeakDirections { mat_t<T> v; rvec_t lambda; };

//! \brief ONE STATIC TERM's answer to the quotient range audit: the RIGOROUS range of its OPERATOR and the worst Rayleigh quotient its
//! MATRIX gives along the basis's weakest directions.
//!
//! For an operator \f$a_{\min}\le\hat A\le a_{\max}\f$ and any \f$\phi=\sum_i v_i\chi_i\f$ the quotient
//! \f[ R_A(v)=\frac{v^\dagger A v}{v^\dagger S v}\in[a_{\min},a_{\max}] \f]
//! holds EXACTLY, whatever \f$\lambda_{\min}(S)\f$ is: a near-singular overlap cannot by itself push a bounded term out of its range.
//! What it does is amplify a matrix ERROR: along an S eigenvector \f$\delta R=v^\dagger\delta A\,v/\lambda\f$, so
//! \f$|\delta R|\le\|\delta A\|_2/\lambda\le\|\delta A\|_F/\lambda\f$.  The term reports that amplification per unit relative
//! error, \f$\mathrm{scale}=\|A\|_F/\lambda\f$ (the RIGOROUS part of the allowance); the policy multiplies it by its NAMED calibration
//! (the relative matrix error a healthy run carries) in ONE visible place (CLAUDE.md "rigorous vs empirical").
//!
//! \c hasRange false: the term has no density-independent range (Hartree, XC, +U) or none is derived yet (V_loc long, v2); \c why says
//! which.  Otherwise the fields describe the direction (over every block) whose \c Excess is largest.
//! \brief Which raster assembles a term's matrix, for the quotient range audit's setup ladder (user ruling 2026-11-27 "Role enum").
enum class RasterRole { None, Density, VlocLong, XC };

struct TermRangeAudit
{
    std::string label;                 //!< the term's own description (as TermEnergy's)
    bool        hasRange=false;        //!< does the term answer a rigorous operator range?
    std::string why;                   //!< when it does not: why not
    double      lower=0.0, upper=0.0;  //!< the operator's rigorous range, Ha (±infinity allowed: Kinetic is [0,∞))
    double      quotient=0.0;          //!< \f$R_A\f$ along the worst direction, Ha
    double      lambda=0.0;            //!< that direction's \f$\lambda_j\f$
    double      scale=0.0;             //!< \f$\|A\|_F/\lambda_j\f$: Ha per unit relative matrix error
    size_t      block=0, direction=0;  //!< where: the block index and the column of its WeakDirections
    std::string blockLabel;            //!< the block's symmetry label
    //! The ROLE of the raster that assembles this term's matrix (V_long's own top level, the density levels, the XC L0 raster), or
    //! \c RasterRole::None.  A policy that finds the term outside its range rebuilds on a finer raster only when there is one to raise
    //! (the v2 setup ladder, user ruling 2026-11-27 "Yes, at setup"); None is a refusal a finer raster cannot fix.  A ROLE, never a
    //! deck key (user ruling 2026-11-27 "Role enum"; V-JSON-AT-THE-EDGE): the policy layer maps it to the key it raises and names.
    RasterRole  raster=RasterRole::None;
    //! The RELATIVE matrix error that would explain the quotient's distance outside the range,
    //! \f$\max(a_{\min}-R,\,R-a_{\max})/\mathrm{scale}\f$: negative inside the range (how far inside, in the same units).
    double Excess() const
    {
        const double out=std::max(lower-quotient, quotient-upper);
        return scale>0.0 ? out/scale : (out>0.0 ? std::numeric_limits<double>::infinity() : -std::numeric_limits<double>::infinity());
    }
};

template <class T> class tHamiltonian;
//! \brief THE HAMILTONIAN AT ONE DENSITY (OOD V1.41 stage 1): what the SCF consumes -- the Fock/KS blocks and the energy
//! at that density -- as a VALUE, made by \c tHamiltonian::RefreshFor (which runs the refresh).  The block query is \c (bs, spin):
//! everything density-derived was built before the value existed, so every query is a READ and blocks may be assembled
//! concurrently (\c tBlocked_WF's Fock loop).
//!
//! ⚠ STAGE 1 IS AN ADAPTER over today's refreshed + stamped term caches: its identity IS the stamp, so making a value at
//! ANOTHER density invalidates this one (a block query then throws, the stamp contract of doc/KAxisPlan.md P2).  Stage 2
//! moves each term's density-derived state INTO the value (then two values coexist); stage 3 deletes the caches.  Holds
//! pointers: the Hamiltonian, the composite basis and the density must outlive it (lifetime = the density's).
template <class T> class tHamiltonianAt
{
public:
    //! One irrep's Fock/KS block, computed (uncached, by value: MakeMatrix, user ruling 2026-12-07 on the MakeXxx analogue).
    hmat_t<T>       MakeMatrix(const tobs_t<T>* bs, const Spin& s) const;
    //! One REAL TRIM block of a complex run (Step 3c-2's Ham_RealBlock face).
    hmat_t<double>  MakeMatrix(const tobs_t<double>* bs, const Spin& s) const requires std::is_same_v<T,dcmplx>;
    //! The energy at this density.  THROWS unless the density is a density-MATRIX one (a seed has no energy).
    EnergyBreakdown GetTotalEnergy() const;
    //! \brief −dE/dR_A for every atom of \a st, Ha/bohr, in its site order (doc/GeometryOptimizationPlan.md §13, approved 2026-11-07): Σ over
    //! the terms of their own derivative at this density, plus the orthonormality (Pulay) term +Tr(W ∂S/∂R_A).  \a W is the energy-weighted
    //! density MATRIX Σ f ε c c^† keyed by irrep (\c tWaveFunction::MakeEnergyWeightedDensity; a matrix, not a density, user ruling
    //! 2026-12-14: "yes that is fine"), in the same blocks, spin channels and weights as this value's density.  THROWS when MissingdE_dR()
    //! is not empty or a basis block gives no overlap pullback (\c CanPullbackOverlap): a caller that did not ask first is a defect, not an outcome (the Outcome was the session's, before the optimization).
    rvec3vec_t Forces(const BlockedMatrix& W, const Structure* st) const;
    //! \brief The STRESS beside the forces (doc/Records/CellHalf_Design.md §5; user ruling §6.2, 2026-11-10: "H just sums the term
    //! contributions"): σ = (1/Ω) ∂E/∂ε at this density and fractional k, Ha/bohr³, tensile positive, = (1/Ω)(Σ_terms V_term − V_S(W)), the
    //! last the overlap's virial at the energy-weighted density (the Pulay term, entering as in the forces).  UNSYMMETRISED: the
    //! antisymmetric part is a rotation and must vanish at a converged density (the client's gate).  Takes the CELL, so a molecule cannot
    //! ask (no cell, no stress, at compile time).  THROWS when MissingdE_dε() is not empty or a block gives no overlap virial, as Forces does.
    rmat3d_t   Stress(const BlockedMatrix& W, const UnitCell& cell) const;
    //! The terms' summed roundoff bound at this density, spin \a s (\c tHamiltonian::MakeRoundoffBound): a computation, not a block read.
    std::optional<tBlockedMatrix<double>> MakeRoundoffBound(const Spin& s) const;
    //! \brief THIS HAMILTONIAN'S TERMS FROZEN AT THIS DENSITY (CleanCode D-TERMS-OMIT-HF step 3b; user rulings 2026-12-20, "Yes to both:
    //! eight roles, and Outcome from operator-"): every term's roles, label, own energy and own block on every channel (the run's spin
    //! irreps outer, the composite basis's blocks inner), whole-system HF terms included.  OPAQUE: what a client does with it is subtract
    //! another (\c operator-, an \c Outcome<ΔH>), which pairs the terms by role.  THE ONE HUB FACE ΔH needs: the walk stays internal.
    //! THROWS unless this view has a composite basis and a density-MATRIX density (a sample holds every block and every energy).
    TermValues<T> MakeTermValues() const;
    //! \brief THIS HAMILTONIAN'S TERM ENERGIES AT THIS DENSITY, NO BLOCK (user ruling 2026-12-21, option C: "For lane B: I agree with you
    //! (C)"): every term's roles, label and own energy, whole-system HF terms included, as \c MakeTermValues has them, and no block built.
    //! For a client that compares energies only; its difference (\c ΔE) has no block face, so asking one for a block does not compile.
    //! THROWS unless this view has a density-MATRIX density (a seed has no energy).  Needs no composite basis.
    TermEnergyValues MakeTermEnergyValues() const;
    DensityID ID() const {return itsID;}   //!< by value: one serial, and RefreshFor() returns this view by value (user 2026-12-04, D-WARNINGS 2c)
private:
    friend class tHamiltonian<T>;
    tHamiltonianAt(const tHamiltonian<T>& h, const tbs_t<T>* wholeBasis, const ρ* cd)
        : itsH(&h), itsWholeBasis(wholeBasis), itsCD(cd), itsID(cd) {}
    const tHamiltonian<T>*   itsH;
    const tbs_t<T>*          itsWholeBasis;   //!< the cross-irrep view the HF terms consume (may be null)
    const ρ* itsCD;           //!< ⚠ stage 1 only: the adapter forwards it; the ID is the contract
    DensityID                itsID;
};

//! \brief THE HAMILTONIAN'S SCALAR-FREE FACE (V-CALC-IMP placement N; the user's ruling 2026-12-15 on lane B's hub proposal: "(b) All
//! six").  What a client asks of ANY run's Hamiltonian, real or complex: the run's spin group and the questions folded over its terms,
//! each answered without a basis, a block or a density matrix.  So the structure-neutral \c CalculationImp can own the run's
//! Hamiltonian (the iterator beside it, through \c SCFIterator::SCFIterator), and \c tHamiltonian<T> below keeps everything typed: the
//! refresh, the blocks, the energy, the derivatives.  Data-free.  The six were MOVED here from \c tHamiltonian<T>, unchanged.
//! The class shares its namespace's name, as \c SCFIterator::SCFIterator and \c Calculation do: clients name it
//! \c Hamiltonian::Hamiltonian (inside \c qchem) and the typed hub \c tHamiltonian<T>, \c rHamiltonian, \c cHamiltonian as before.
class Hamiltonian
{
public:
    virtual ~Hamiltonian() = default;
    //! \brief THE IMPOSED SPIN SUBGROUP this Hamiltonian was built for (V1.37 step 3).  A property of the
    //! RUN, fixed at construction like the point group -- not a fold over term types (no term declares a
    //! polarization any more; the XC terms are built FOR the group and ask the density for its channels).
    //! A Dirac Hamiltonian answers \c Polarized always: its (κ,m_j) blocks carry spin inside the double
    //! group, and the tree has no folded form for them yet (doc/BasisSetTaxonomyPlan.md §1.4, last row).
    virtual SpinGroup       GetSpinGroup  () const=0;
    virtual bool            IsRelativistic() const=0;
    //! \brief Is the virial theorem meaningful for THIS Hamiltonian?  CONJUNCTIVE over the terms: one
    //! non-Coulombic term invalidates it for the whole Hamiltonian, so \c tHamiltonianImp ANDs the terms'
    //! \c IsVirialValid() (unlike IsRelativistic, which is OR-ed -- one term is enough to make the
    //! Hamiltonian relativistic, but ALL terms must be Coulombic for the virial to hold).
    //! The SCF iterator consults it to drop both the virial convergence gate and the virial column.
    virtual bool            IsVirialValid () const=0;
    //! \brief Does EVERY term keep a real basis block real?  CONJUNCTIVE over the terms like
    //! \c IsVirialValid (one SOC / vector-potential term flips the whole Hamiltonian -- and with it every
    //! block -- complex).  The term half of doc/RealComplexPlan.md's working-type rule; the composition
    //! root ANDs it with \c IrrepBasisSet::IsReal() per block.
    virtual bool            PreservesReal () const=0;
    //! DFT/KS: the Fock is a functional of rho(r) alone -> false (can be seeded from a numeric ScalarFunction).
    //! HF/DHF need the density MATRIX D for exact exchange K, so the SCFIterator must bootstrap them (route rho
    //! through a DFT sibling to manufacture a D0).  tHamiltonianImp DERIVES this from the term lists (holds an
    //! HF term, or is relativistic) -- no concrete Hamiltonian declares it.  See project_numericcd_refactor.
    virtual bool            RequiresDensityMatrix() const {return false;}
    //! \brief What \c DeltaRho measures on this Hamiltonian, as a column title.
    virtual std::string     DeltaRhoLabel() const=0;
};

//! \brief The assembled Hamiltonian: owns its term lists and assembles the per-irrep Fock/KS matrix the SCF
//! diagonalizes.  Built by the \c Factory; driven by \c Blocked_WF / \c IrrepWF (see the \ref tDynamic_HF_HT
//! call-flow diagram).
template <class T> class tHamiltonian
    : public virtual Hamiltonian   // the scalar-free face (the six run-wide queries)
    , public virtual Streamable
    , public HamRealBlockBase<T>   // the real-block assembly face, dcmplx instantiation only (Step 3c-2)
{
public:
    virtual void            Add             (   tStatic_HT<T>*)=0;   //!< take ownership of a static term
    virtual void            Add             (  tDynamic_HT<T>*)=0;   //!< take ownership of a per-irrep dynamic term
    virtual void            Add             (tDynamic_HF_HT<T>*)=0;  //!< take ownership of a whole-system HF term
    //! Assemble the Fock/Hamiltonian for one irrep \a bs, given \a wholeBasis (the composite basis, threaded
    //! to the dynamic terms as the cross-irrep view).  This is the primary form the SCF (Blocked_WF/IrrepWF)
    //! drives.
    virtual hmat_t<T>       MakeMatrix(const tobs_t<T>*,const Spin&,const ρ*,const tbs_t<T>* wholeBasis) const=0;
    //! Convenience for callers with no cross-irrep view (e.g. stand-alone tests): null whole-basis, so every
    //! dynamic term takes its default (context-ignoring) path.
    virtual hmat_t<T>       MakeMatrix(const tobs_t<T>* bs,const Spin& s,const ρ* cd) const
    { return MakeMatrix(bs,s,cd,nullptr); }
    //! \brief THE TERMS' ROUNDOFF BOUND at \a cd, spin \a s (OpenWork row 381; user ruling 2026-12-20, "1(a) and 2(a), both faces."): the
    //! sum of every term's \c MakeRoundoffBound, keyed by spatial irrep.  Empty optional when any term cannot bound its blocks; an empty
    //! blocked matrix when no term reports one.  DEFAULT: an empty blocked matrix.
    virtual std::optional<tBlockedMatrix<double>> MakeRoundoffBound(const tbs_t<T>* wholeBasis, const Spin& s, const ρ* cd) const
    { return tBlockedMatrix<double>(); }
    virtual EnergyBreakdown GetTotalEnergy  (  const tDM_CD<T>*    ) const=0;
    //! \brief The INTEGRATED per-site spin moments of \a cd, \f$\mu_A=\int w_A(\rho_\uparrow-\rho_\downarrow)\f$, on the Hamiltonian's
    //! NONLINEAR INTEGRATION MESH (V-NONLINEAR-MESH): its site blocks, or (a uniform raster) the structure's site partition read at its
    //! points.  EMPTY when it holds no mesh, its quadrature answers no partition, or the run resolves no spin.
    //!
    //! WHY THE HAMILTONIAN ANSWERS IT.  The partition belongs to the mesh the Hamiltonian holds, which lives behind an
    //! \c .Internal. module a facade may not import (CLAUDE.md).  Folding it here keeps the capability
    //! reachable from above the SCF without opening the term list, and it is what lets
    //! \c SolidCalculation enforce the POSTCONDITION ON AN IMPOSITION: a run that imposes a magnetic
    //! (Shubnikov) group and then converges to zero moment has contradicted its own constraint.
    //! \note ONE caller since R1.0h: the facade's RAW-SEED probe.  Every SCF iterate's moments ride
    //! \c EnergyBreakdown::charge instead (the Hamiltonian's energy pass writes them there).
    virtual rvec_t          SiteMoments(const ρ*) const {return rvec_t();}
    //! \brief The SCF's density convergence measure: how far \a out is from \a in, PER ELECTRON, 0 exactly at the fixed point.
    //!
    //! The Hamiltonian answers because only it knows how: holding a nonlinear integration mesh, this is the L1 distance
    //! on that mesh; without one (HF, 1-electron, an auxiliary Vxc fit) it is the S-metric size of \f$\Delta D\f$,
    //! \f$\sqrt{\mathrm{Tr}(\Delta D\,S\,\Delta D\,S)}/N\f$, and no mesh exists for the sake of this number (user 2026-11-04).
    //! The two are not comparable, so a client that prints one prints \c DeltaRhoLabel (the base's) beside it.
    virtual double          DeltaRho(const ρ* in, const ρ* out) const=0;
    // The +U capabilities (projectors, writes, ACBN0) are NOT here: the factory returns them beside the Hamiltonian, in a
    // HubbardHandle (qchem.Hamiltonian.HubbardHandle; user ruling 2026-12-12).
    //! \brief The linearisation of this Hamiltonian about \a D0, over \a wholeBasis (the composite basis:
    //! the blocks δF is built on) -- doc/LinearResponsePlan.md H1.  Folded over the dynamic terms' \c tResponse_HT
    //! capabilities, so the caller never sees the term list.  THROWS, naming every dynamic term that lacks the
    //! capability (ruling Q2, 2026-09-28): at construction, never mid-solve.  Built once per linearisation point.
    //! A caller that can do without asks \c MissingδF_δD first.
    virtual std::unique_ptr<ResponseKernel<T>> MakeResponseKernel(const tbs_t<T>* wholeBasis,
                                                                  const ρ* D0) const=0;
    //! \name WHICH TERMS LACK A CAPABILITY (user rulings 2026-12-20: "Yes, add MissingδF_δD()", and the three answer \c TermGaps:
    //! "only if the Role enum can replace the std::string name", "we can still keep the name for reporting").  One \c TermGap per term
    //! without the face: its roles for the caller to decide on, its own words for the report.  EMPTY = the capability is available.
    //!
    //! ★ WHY THE PULAY SUM IS NOT A GAP HERE.  Tr(W ∂S/∂R) and Tr(W ∂S/∂ε) are not terms: they belong to the BASIS (the orbitals stay
    //! S-orthonormal as it moves), and no physics role names them.  The facade asks the basis itself (each block's \c CanPullbackOverlap /
    //! \c CanVirialOverlap), and \c MakeForces / \c MakeVirial still THROW naming a block that refuses.
    //!@{
    //! The DYNAMIC terms with no \c tResponse_HT capability, or whose \c MissingδF_δD names a refusal (an XC strategy that samples
    //! no transition density, an unfrozen +U, a fit with no response fit): EMPTY = \c MakeResponseKernel builds (a static term is never asked).
    //! CLIENT: the minimum check (doc/MinimumCheckPlan.md), which skips with a reason instead of catching the kernel's throw.
    virtual TermGaps MissingδF_δD() const=0;
    //! The terms that cannot give a geometry gradient on \a wholeBasis for \a st: EMPTY = every term's force is available
    //! (GeometryOptimizationPlan §13, §13.2).  A session asks it BEFORE the first SCF of an optimization and refuses with NoGradient.
    virtual TermGaps MissingdE_dR(const tbs_t<T>* wholeBasis, const Structure* st) const=0;
    //! The force sum behind tHamiltonianAt::Forces: every term's own derivative at the density matrix \a D, plus the Pulay term from \a W.
    virtual rvec3vec_t MakeForces(const tbs_t<T>* wholeBasis, const tDM_CD<T>* D, const BlockedMatrix& W, const Structure* st) const=0;
    //! The terms that cannot give their virial (tStrainGradient_HT): EMPTY = every term's virial is available (CellHalf_Design §5).
    //! Asked before a cell optimization, as MissingdE_dR.
    virtual TermGaps MissingdE_dε(const tbs_t<T>* wholeBasis, const Structure* st) const=0;
    //!@}
    //! The virial sum behind tHamiltonianAt::Stress: Σ_terms ∂E_term/∂ε at \a D minus the overlap's virial at \a W, gradient sign, Ha.
    virtual rmat3d_t MakeVirial(const tbs_t<T>* wholeBasis, const tDM_CD<T>* D, const BlockedMatrix& W, const Structure* st) const=0;
    //! \brief Run the EAGER REFRESH PHASE over every term: fill the k-independent density-dependent memos
    //! ONCE, before any Bloch block is assembled.
    //!
    //! Folded over the term lists exactly as \c IsVirialValid and \c SiteMoments are, so the caller never
    //! sees the term list.  The SCF drives it from \c tBlocked_WF::DoSCFIteration immediately before the
    //! per-block Fock loop.  See \c tDynamic_HT::RefreshForDensity for what it is for and -- importantly --
    //! for what it does not promise.
    //! ⚠ IT TAKES THE BASIS since 2026-09-09 (R1.0h): the second duty below -- pre-creating this
    //! iteration's per-irrep cache slots -- needs the BLOCK LIST, and the driver has it in hand (it passes
    //! the same object to the Fock loop on the very next line).  Two duties, ONE phase, because they are
    //! one thing: everything that must happen before the block loop so the loop can be read-only.
    virtual void            RefreshForDensity(const tbs_t<T>*, const ρ*) const {}
    //! \brief THE HAMILTONIAN AT \a cd (OOD V1.41): run the refresh over \a wholeBasis (null = no slots to pre-create,
    //! e.g. an energy evaluation) and hand back the value the SCF reads its Fock blocks and energy from.
    //! The preferred entry for every SCF caller; \c MakeMatrix / \c GetTotalEnergy above remain for the term-level tests.
    tHamiltonianAt<T>       RefreshFor(const tbs_t<T>* wholeBasis, const ρ* cd) const
    {
        RefreshForDensity(wholeBasis, cd);
        return tHamiltonianAt<T>(*this, wholeBasis, cd);
    }
    //! \brief THE HAMILTONIAN AT AN ALREADY-REFRESHED \a cd, WITHOUT a refresh (user ruling 2026-12-05: "I agree: Add a read-only view
    //! to tHamiltonian").  For a caller that reads, at the SAME density, what this step's \c RefreshFor(wholeBasis, cd) already built (the
    //! SCF's first-order energy E_T reads F[D_in] after the Fock pass): \c RefreshFor would rebuild every block (dynamic terms ALWAYS rebuild),
    //! a whole second GPW integrate-back per step.  A pure read, per the 2026-11-07 rule (density state is built at the refresh, the
    //! block query only reads it).  \a wholeBasis is the composite basis the HF terms read against, the one the refresh latched.
    //! A read for a density the terms were NOT refreshed for THROWS (\c std::logic_error from the terms' \c DensityID stamp check),
    //! never a silent stale block.
    tHamiltonianAt<T>       Read(const tbs_t<T>* wholeBasis, const ρ* cd) const
    {
        return tHamiltonianAt<T>(*this, wholeBasis, cd);
    }
    //! \brief The GRID AUDIT's two faces (doc/GridEpsilonPlan.md §3): every term's own energy at \a cd, and its own block -- the SAME
    //! assembly as \c MakeMatrix / \c GetTotalEnergy, NOT summed, in ONE term order (static, dynamic, then whole-system HF; V_loc long is
    //! static), shared with \c MakeTermForces / \c MakeTermVirials.  For the audit only (it compares each term across two rasters at one
    //! D); \a cd must have been refreshed for (\c RefreshFor / RefreshForDensity, with the whole basis: an HF term's block reads against
    //! it).  The whole-system HF terms are IN both lists since CleanCode D-TERMS-OMIT-HF step 2 (2026-12-20), so their sum is the Fock
    //! matrix.  Empty for a Hamiltonian with no term list.
    virtual std::vector<TermEnergy>     MakeTermEnergies(const tDM_CD<T>*) const {return {};}
    //! THE PER-TERM FORCE at \a cd (GeometryOptimizationPlan §13.2; the user's 2026-11-08 pre-approval of derivative versions beside an
    //! existing method): MakeTermEnergies' twin, in its term order (HF terms included), with no Pulay term (that is the basis's, not a
    //! term's).  For the gates that check each term's force against the finite difference of its
    //! own energy at fixed D; \a cd refreshed for, as there.
    virtual std::vector<TermForce>      MakeTermForces(const tbs_t<T>*, const tDM_CD<T>*, const Structure*) const {return {};}
    //! THE PER-TERM VIRIAL at \a cd, MakeTermForces' strain twin (CellHalf_Design §5): in its term order, with no Pulay term.  For the gates
    //! that check each term's virial against the strain finite difference of its own energy at fixed D.
    virtual std::vector<TermVirial>     MakeTermVirials(const tbs_t<T>*, const tDM_CD<T>*, const Structure*) const {return {};}
    virtual std::vector<hmat_t<T>>      MakeTermMatrices(const tobs_t<T>*, const Spin&, const ρ*) const {return {};}
    //! \brief THE QUOTIENT RANGE AUDIT (user rulings 2026-11-25: "Hamiltonian answers it", sharpened "Hamiltonian answers it by asking
    //! each term"): ask EACH static term, block by block over \a wholeBasis (its real TRIM blocks included), for its Rayleigh quotients
    //! along that block's weakest directions \a weak[i] and its own rigorous operator range; one \c TermRangeAudit per static term, in
    //! term order, the worst direction over every block.  The Hamiltonian holds no range and knows no operator: a term answers for
    //! itself, or answers "no static range".  Static blocks only, so it needs no density and may run before the seed.  The caller (the
    //! policy layer) decides what an excursion means: refuse before iteration 1, or report.  Empty for a Hamiltonian with no term list.
    virtual std::vector<TermRangeAudit> MakeTermRangeAudit(const tbs_t<T>* wholeBasis, const std::vector<WeakDirections<T>>& weak) const {return {};}
protected:
    friend class tHamiltonianAt<T>;
    //! The sample behind \c tHamiltonianAt::MakeTermValues, the only caller (PROTECTED: a client asks the refreshed view, so it never
    //! refreshes by hand).  \a cd refreshed for over \a wholeBasis.
    virtual TermValues<T> MakeTermValues(const tbs_t<T>* wholeBasis, const ρ* cd) const=0;
    //! The energy-only sample behind \c tHamiltonianAt::MakeTermEnergyValues, the only caller (PROTECTED, as \c MakeTermValues).
    virtual TermEnergyValues MakeTermEnergyValues(const tDM_CD<T>* cd) const=0;
};

template <class T> hmat_t<T> tHamiltonianAt<T>::MakeMatrix(const tobs_t<T>* bs, const Spin& s) const
{
    return itsH->MakeMatrix(bs, s, itsCD, itsWholeBasis);
}
template <class T> hmat_t<double> tHamiltonianAt<T>::MakeMatrix(const tobs_t<double>* bs, const Spin& s) const
    requires std::is_same_v<T,dcmplx>
{
    return static_cast<const Ham_RealBlock&>(*itsH).MakeMatrix(bs, s, itsCD, itsWholeBasis);
}
template <class T> std::optional<tBlockedMatrix<double>> tHamiltonianAt<T>::MakeRoundoffBound(const Spin& s) const
{
    return itsH->MakeRoundoffBound(itsWholeBasis, s, itsCD);
}
template <class T> rvec3vec_t tHamiltonianAt<T>::Forces(const BlockedMatrix& W, const Structure* st) const
{
    auto* dm=dynamic_cast<const tDM_CD<T>*>(itsCD);   // abstract -> abstract
    if (!dm) throw std::logic_error("tHamiltonianAt::Forces: a force needs a density-MATRIX density (this one is a seed or a fit)");
    return itsH->MakeForces(itsWholeBasis, dm, W, st);
}
template <class T> rmat3d_t tHamiltonianAt<T>::Stress(const BlockedMatrix& W, const UnitCell& cell) const
{
    auto* dm=dynamic_cast<const tDM_CD<T>*>(itsCD);   // abstract -> abstract
    if (!dm) throw std::logic_error("tHamiltonianAt::Stress: a stress needs a density-MATRIX density (this one is a seed or a fit)");
    const rmat3d_t V=itsH->MakeVirial(itsWholeBasis, dm, W, &cell);
    const double Ω=cell.GetCellVolume();
    rmat3d_t σ(0,0,0, 0,0,0, 0,0,0);
    for (size_t a=1;a<=3;a++) for (size_t b=1;b<=3;b++) σ(a,b)=V(a,b)/Ω;
    return σ;
}
template <class T> TermValues<T> tHamiltonianAt<T>::MakeTermValues() const
{
    return itsH->MakeTermValues(itsWholeBasis, itsCD);
}
template <class T> TermEnergyValues tHamiltonianAt<T>::MakeTermEnergyValues() const
{
    auto* dm=dynamic_cast<const tDM_CD<T>*>(itsCD);   // abstract -> abstract
    if (!dm) throw std::logic_error("tHamiltonianAt::MakeTermEnergyValues: an energy needs a density-MATRIX density (this one is a seed or a fit)");
    return itsH->MakeTermEnergyValues(dm);
}
template <class T> EnergyBreakdown tHamiltonianAt<T>::GetTotalEnergy() const
{
    auto* dm=dynamic_cast<const tDM_CD<T>*>(itsCD);   // abstract -> abstract
    if (!dm) throw std::logic_error("tHamiltonianAt::GetTotalEnergy: the energy needs a density-MATRIX density (this one is a seed or a fit)");
    return itsH->GetTotalEnergy(dm);
}

// r* = <double>, c* = <dcmplx> (mirrors rsmat_t/chmat_t).  No bare (prefix-less) alias: the bare name is the scalar-free face
// \c Hamiltonian above -- clients name the typed hub rHamiltonian / cHamiltonian / tHamiltonian<T>.
using rStatic_HT    = tStatic_HT<double>;    using cStatic_HT    = tStatic_HT<dcmplx>;
using rDynamic_HT   = tDynamic_HT<double>;   using cDynamic_HT   = tDynamic_HT<dcmplx>;
using rDynamic_HF_HT= tDynamic_HF_HT<double>;using cDynamic_HF_HT= tDynamic_HF_HT<dcmplx>;
using rHamiltonian = tHamiltonian<double>; using cHamiltonian = tHamiltonian<dcmplx>;
using rHamiltonianAt = tHamiltonianAt<double>; using cHamiltonianAt = tHamiltonianAt<dcmplx>;

} //namespace

