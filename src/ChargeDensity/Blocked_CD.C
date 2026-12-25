// File: Blocked_CD.C  Composite charge density: ONE set of irrep block densities over the FULL Irrep (spatial ⊗ Spin).
//! \file ChargeDensity/Blocked_CD.C
//! \brief Composite charge density: ONE set of irrep block densities over the FULL Irrep (spatial ⊗ Spin).
//! \ingroup qcChargeDensity
module;
#include "forward.H"   // BlockedDensityTests -- the run-policy leak test's friend
export module qchem.Blocked_CD;
import std.compat;
import qchem.Structure;   // DM_Pullback (GeometryOptimizationPlan §13.2)
export import qchem.ChargeDensity;
export import qchem.ChargeDensity.DensityMatrixDistance;
export import qchem.Symmetry.StarGroup;             // StarGroup -- the IBZ density star-average group
export import qchem.Symmetry.Irrep;                 // the block label (spatial ⊗ ms)
import qchem.BasisSet;                              // Real_BS / Complex_BS (MoveOnto)
import qchem.Outcome;
import qchem.StateSink;   // SaveBlock


export namespace qchem::ChargeDensity
{

//! \brief THE CHILD SLOT (doc/RealComplexPlan.md §4, Step 2): one block density, typed by ITS OWN scalar
//! rather than the composite's face -- so children of one composite may differ (a real TRIM block beside
//! general-k complex blocks on a mixed mesh).  The alternatives are the ABSTRACT per-block face, ownership
//! included.  Aggregation stays single-source: scalar-independent operations visit with ONE generic lambda;
//! the T-typed operations forward to the same-scalar alternative (the cross arm becomes reachable -- and
//! gets its narrowing implementation -- when Step 3 un-pins the basis type per block).
using cd_child_t = std::variant<std::unique_ptr<tDM_CD<double>>, std::unique_ptr<tDM_CD<dcmplx>>>;
//! Non-owning mirror of the child slot: what the walk order and the channel VIEWS hold (V1.37).
using cd_ref_t   = std::variant<tDM_CD<double>*, tDM_CD<dcmplx>*>;

//--------------------------------------------------------------------------
//
//  Full charge density represented Compositely as sum of density matricies.
//  Templated on the matrix element type T (rX/cX); the <double> alias preserves the existing
//  real callers, the <dcmplx> instantiation aggregates the plane-wave (Bloch-irrep) densities.
//
//! \brief The whole-system exact-exchange sweep for a COMPOSITE -- real path only (V1.6, completing it).
//! CRTP, for the same reason the LEAF's pair face is: inheriting the
//! \c tHF_System_CD face conditionally but DECLARING its two methods unconditionally left
//! \c tBlocked_CD<dcmplx> carrying exact-exchange members that override nothing and can only throw --
//! the very "denial the other half of the hierarchy must write" this item set out to remove, surviving
//! one level above the leaf.  Declared here, the complex composite grows nothing at all.
template <class Comp> class Blocked_HFSystem : public virtual tHF_System_CD<double>
{
public:
    virtual void AccumulateDirectAll  (tBlockedMatrixBuilder<double>& Jall) const;
    virtual void AccumulateExchangeAll(tBlockedMatrixBuilder<double>& Kall) const;
    virtual bool AccumulateDirectBoundAll  (tBlockedMatrixBuilder<double>& Jall) const;
    virtual bool AccumulateExchangeBoundAll(tBlockedMatrixBuilder<double>& Kall) const;
    virtual rvec3vec_t DirectPullback  (const Structure* st) const;
    virtual rvec3vec_t ExchangePullback(const Structure* st) const;
private:
    const Comp& self() const {return static_cast<const Comp&>(*this);}
    //! The pullbacks' one body: every ordered pair of blocks through the pair protocol.
    rvec3vec_t PairPullback(const Structure* st, bool exchange) const;
    //! The bound twins' one body: one spin group's canonical-pair loop with magnitudes; false when the group's basis cannot give it.
    bool SweepGroupBound(size_t begin, size_t end, tBlockedMatrixBuilder<double>& Fall, bool exchange) const;
    //! One spin group's sweep (blocks begin..end of the walk) into \a Fall -- Coulomb or exchange.
    void SweepGroup(size_t begin, size_t end, tBlockedMatrixBuilder<double>& Fall, bool exchange) const;
};

template <class T, class Comp> using BlockedHFBase =
    std::conditional_t<std::is_same_v<T,double>, Blocked_HFSystem<Comp>, NoHF_System>;

//! \brief ONE composite over FULL Irreps (spatial ⊗ Spin) -- the SCF density of every run, polarized or not
//! (doc/CleanupCandidates.md V1.37).
//!
//! THE RULING.  Pol/UnPol is the IMPOSED SPIN SUBGROUP (\c qchem::SpinGroup), the same kind of decision as
//! imposing a point group -- so it is a property of the LABELS, never of the container.  A polarized run
//! inserts blocks labelled \c Spin::Up and \c Spin::Down; an unpolarized run inserts \c Spin::None blocks,
//! each of which is the FOLDED DOUBLET and counts for two because its irrep says so
//! (\c Irrep::GetDegeneracy; the fold rides in the block's occupations, so this class applies no weight).
//! The two-level \c Polarized{Composite,Composite} tree this replaced hard-coded two collinear channels into
//! a type; a flat set over double-group irreps (spin INSIDE G) needs no new container.
//!
//! THE SPIN STRUCTURE IS A VIEW.  \c GetChannel(s) answers the \c SpinResolved_CD face with a composite over
//! the blocks whose irrep carries \a s -- non-owning, cached, alive as long as this density -- and carries
//! every face this one does (matrix, Fourier, HF sweep), so a spin-native consumer (XC, exchange, the
//! per-channel mixer) reads a channel exactly as a spin-agnostic one (Hartree, 1E) reads the total.  A
//! composite that resolves no such spin answers null (the R2.4 probe idiom).
//!
//! THE WALK ORDER IS THE BASIS ORDER.  Blocks are kept in insertion order -- the order \c tBlocked_WF
//! builds them, i.e. \c itsBS->Iterate per spin irrep -- so each SPIN GROUP is one contiguous run of blocks,
//! the whole-system HF sweep's unit (exchange is same-spin).  Inside a group the sweep scatters each block
//! into the Fock block of ITS SPATIAL IRREP, by key, never by position.  Every other aggregation is a plain
//! sum over all blocks, in this order.  (V1.37 first landed with the
//! sums grouped by spin to reproduce the old ↑-sum + ↓-sum tree bit for bit; user ruling 2026-09-14: clean
//! code over a 1e-16 reordering -- the flat sum stayed, totals unchanged at printed precision, 857/857.)
template <class T> class tBlocked_CD
    : public virtual tDM_CD<T>
    , public virtual tDensityMatrixDistance<T>
    , public virtual LineageTracked // Layer-2: this top-level density tracks its SCF lineage head
    , public virtual SpinResolved_CD // the channel VIEW face (V1.37)
    , public BlockedHFBase<T,tBlocked_CD<T>>        // whole-system exact exchange: real path only (V1.6)
{
public:
    //! \a group = the point group for IBZ density symmetrization (doc/GPWPlan1.md item 3), which I ASK to star-average
    //! (ρ̃ through the projector, the raster through its engine; V-SYM-SEQUESTER-OPS): the density accessors then return the
    //! STAR AVERAGE, which is what makes an IBZ-reduced density exact (the star weights alone give only the correct band
    //! sum).  Default null = trivial group {E} = exact no-op -- molecules / Γ / unreduced crystals pass through untouched
    //! (the general form; "no symmetry" = trivial).  It is a ctor argument, not a setter: the symmetry is a fixed property
    //! of the density, set once at build.
    explicit tBlocked_CD(std::shared_ptr<const Symmetry::StarGroup> group = nullptr);
    ~tBlocked_CD();
    //! TAKES OWNERSHIP of \a cd (V1.25), labelled by its FULL irrep \a qns (spatial ⊗ ms -- the spin is
    //! what the channel views filter on).  TWO overloads, one per child scalar (doc/RealComplexPlan.md
    //! Step 2): the child slot is typed by the BLOCK, not by this composite's face, so either alternative
    //! may be inserted regardless of T.  A molecular composite simply never receives the complex one.
    void Insert(std::unique_ptr<tDM_CD<double>> cd, const Irrep& qns);
    void Insert(std::unique_ptr<tDM_CD<dcmplx>> cd, const Irrep& qns);

    //! SpinResolved_CD: the \a s channel as a composite VIEW over this density's \a s blocks; null when no
    //! block carries \a s.  A single-spin composite (a view, or an unpolarized run's density asked for
    //! \c None's own channel) IS its channel and answers itself.
    virtual const ρ* GetChannel(const Spin& s) const override;

    // The whole-system J/K sweep is NOT declared here (V1.6 ISP): it lives in Blocked_HFSystem, which
    // only the REAL instantiation inherits -- so tBlocked_CD<dcmplx> declares nothing and defines nothing
    // for an operation the periodic path never has (Ham_PW_DFT adds Vee_Hartree, never exact exchange).
    virtual double DM_Contract(const tStatic_CC<T>*) const override;
    virtual double DM_Contract(const tDynamic_CC<T>*,const tDM_CD<T>*) const override;
    virtual double DM_ContractBlocks(const tBlockedMatrix<T>&) const override;   // sum over irrep blocks
    virtual rvec3vec_t DM_Pullback(const tStatic_PC<T>*, const Structure* st) const override;   // sum over irrep blocks (§13.2)
    virtual rmat3d_t   DM_Virial  (const tStatic_VC<T>*, const Structure* st) const override;   // sum over irrep blocks (CellHalf_Design §5)
    //! \brief The projection of the whole density onto a fit basis.
    //!
    //! ALL BLOCKS SUMMED -- for a polarized composite \f$\rho=\rho_\uparrow+\rho_\downarrow\f$, the total a
    //! spin-agnostic consumer wants.  The SPIN-RESOLVED consumer does not come here: it asks each CHANNEL.
    virtual Projections Project(const BasisSet::PairProjector<double>&) const override;   //!< sum of the blocks' projections
    virtual Projections Project(const BasisSet::PairProjector<dcmplx>&) const override;   //!< sum of the blocks' projections
    //! The old face, kept one commit (V-ONE-OF-N 3a): forwards to \c Project.

    virtual double GetTotalCharge      (                     ) const override;
    //! Forwards to my irreps (pin 28, user ruling 2026-11-15): every block must give the same answer, and a disagreement THROWS (a broken
    //! invariant).  An empty composite has no D: false.
    virtual bool   HasNoFitComponent   (                     ) const override;

    // The blocks are mutated together (MixIn/ReScale fan out to all), so any block's serial tracks the
    // composite's freshness; forward to the first.  Empty composite -> 0 (the "no density yet" sentinel).
    // NB the Up channel view shares its first block with the total, hence its serial: a cache keyed on
    // Version() must never be warmed with the total and then asked for a channel (FittedVxcPol's note).
    virtual size_t Version() const override
    {return itsBlocks.empty() ? 0 : std::visit([](const auto* c){return c->Version();}, itsBlocks.front().cd);}


    virtual void   ReScale      (double factor         ) override      ;  // No UT coverage//Ro *= factor
    virtual void   Axpy         (double c, const tMixableDensity<T>&) override   ;  //this += c*that.
    virtual double GetChangeFrom(const tMixableDensity<T>&       ) const override;  //Sum over blocks of Frobenius(delta density matrix)
    virtual double GetMaxChangeFrom(const tMixableDensity<T>&    ) const override;  //Max over blocks of MaxAbs(delta density matrix)
    virtual double SquaredDistanceTo(const tMixableDensity<T>&   ) const override;  //Sum over blocks of Tr(dD S dD S)
    virtual double Dot          (const tMixableDensity<T>&       ) const override;  //Sum over blocks of Re Tr(A^dagger B)
    //! A deep, untracked copy: same group, a copy of every block (a view copies into an OWNING composite).
    virtual std::unique_ptr<tMixableDensity<T>> MakeCopy() const override;
    //! \copydoc tDM_CD::MoveOnto
    //! THE COMPOSITE: ALL OR NOTHING -- every block's irrep is first looked up at its scalar in \a moved (\c MovedBlock, the leaf's own
    //! lookup), and a miss REFUSES before any block moves; then each block moves itself, and the star-average group is re-taken from
    //! \a moved's imposition (as a fresh build takes it: the basis carries the group it was built under).  The channel views share the
    //! blocks, so they follow; the projection memo, keyed by the blocks' serials, empties by itself.  A VIEW does not move (THROWS: it
    //! owns nothing -- move its total).  Ok = the blocks moved.
    virtual Outcome<size_t,MoveRefusal> MoveOnto(const BasisSet::Real_BS&    moved, CarryRule rule) override;
    virtual Outcome<size_t,MoveRefusal> MoveOnto(const BasisSet::Complex_BS& moved, CarryRule rule) override;
    //! \copydoc tDM_CD::SaveBlock
    //! THE COMPOSITE: the block of that label saves itself, whatever its scalar (a real TRIM block of a complex run writes a real D).
    virtual void SaveBlock(const Irrep& irrep, StateSink& block) const override;

    virtual double operator()(const rvec3_t&) const override;
    //! Batch: the pointwise op() at every point, threaded over the points (bit-identical to it).
    virtual rvec_t operator()(const rvec3vec_t&) const override;
    virtual rvec3_t  Gradient  (const rvec3_t&) const override;

private:
    friend class Blocked_HFSystem<tBlocked_CD<T>>;  // drives the canonical-pair sweep over the blocks
    friend class ::BlockedDensityTests;               // which ρ route built each block (src/forward.H; the run-policy leak test)
    tBlocked_CD(const tBlocked_CD&);

    //! One block: its full label and the (non-owning) block density.
    struct Block { Irrep qns; cd_ref_t cd; };
    //! A VIEW: non-owning, over \a blocks, sharing the parent's group.  Only GetChannel builds one.
    tBlocked_CD(std::vector<Block> blocks, std::shared_ptr<const Symmetry::StarGroup> group);
    //! One contiguous run of same-spin blocks in the walk (the HF sweep's unit; also what the views filter on).
    struct Group { Spin s; size_t begin, end; };
    std::vector<Group> Groups() const;
    //! Both \c MoveOnto overloads: \a U is the moved basis's scalar.
    template <class U> Outcome<size_t,MoveRefusal> MoveOntoBasis(const BasisSet::tBasisSet<U>& moved, CarryRule rule);
    //! Rebuild the channel views after an Insert (eager, so const readers never race on a lazy build).
    void RebuildChannels();

    std::vector<cd_child_t> itsOwned;    // ownership (EMPTY in a view); the §4 child slot, per-block scalar
    std::vector<Block>      itsBlocks;   // the walk order: insertion == the basis order, per spin irrep
    std::shared_ptr<const Symmetry::StarGroup> itsGroup;          //!< the IBZ star-average group (null = {E})
    std::map<Spin,std::unique_ptr<tBlocked_CD>> itsChannels;     //!< the channel views (empty in a view / single-spin set)

    //! \brief MY OWN PROJECTIONS, KEPT (lane G option A, user ruling 2026-12-05; the replay moved here from the GPW evaluator's memos).
    //! A projection is a pure function of this density's D's and the projector's content, so it may be cached for as long as the D's
    //! stand (CLAUDE.md "Lazy caching only for what never changes": D is fixed between mutations).  The census (2026-12-05) is why it
    //! pays: the residual, the mixer and the energy each ask the current iteration's density for the same rho (MnO AFM-II Γ: 178 of 236
    //! collocations were such re-asks), and a GPW collocation costs ~1.6 s there.  Keyed by the projector's \c ContentKey (a projector
    //! without one is never cached) and by EVERY block's \c Version(): a mutation (MixIn, ReScale) moves them and empties the memo,
    //! and a channel view, sharing blocks with its total, keeps a memo of its own.  A copy starts empty (it is a new density state).
    //! THREADS: \c Project is const and may be called concurrently (k-blocks, spin channels): one mutex guards the entries; the
    //! projection itself runs outside it, so two threads asking different keys do not serialize.
    struct ProjectionMemo
    {
        std::mutex mutex;
        std::vector<size_t> versions;   //!< every block's Version() the entries were computed at
        std::vector<std::pair<BasisSet::ProjectionKey,Projections>> entries;
        ProjectionMemo() = default;
        ProjectionMemo(const ProjectionMemo&) {}                          //!< a copy starts empty
        ProjectionMemo& operator=(const ProjectionMemo&) {return *this;}  //!< ... and so does an assigned-to one
    };
    mutable ProjectionMemo itsProjectionMemo;
    std::vector<size_t> BlockVersions() const;
    //! The projection itself (the k-fold, then the star-average): what \c Project caches.
    Projections ProjectNow(const BasisSet::PairProjector<dcmplx>&) const;
};

using rBlocked_CD = tBlocked_CD<double>;   using cBlocked_CD = tBlocked_CD<dcmplx>;

} //namespace
