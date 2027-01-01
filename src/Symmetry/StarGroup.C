// File: Symmetry/StarGroup.C  The group a run star-averages its density under, and the face a field offers it.
//
// ★ THE OPS STAY WITH THE GROUP (V-SYM-SEQUESTER-OPS, first piece; user 2026-11-08/09).  A k-composite density used to hold a
// vector of reciprocal ops and hand it to whoever averaged (the projector for ρ̃, the fit basis -- which stored its OWN copy --
// for the raster ρ).  Now the composite holds the GROUP and asks it: `group.StarAverage(field)`.  The group iterates its own
// ops; the FIELD knows how it transforms under one op (a G-map permutes its indices with the glide phase, a raster permutes its
// voxels after an exact FFT shift).  So what the basis KNOWS (how its functions transform) is split from what the run CHOOSES
// (which group is imposed), and no op list travels.
//
// ★ STRUCTURE-NEUTRAL (user 2026-11-09: "for the purpose of interface sanity we can think of molecules as k=0 systems").  The
// ops are \c Symmetry::SymOp \f$\{W|\tau\}\f$ in the acting space's own basis: fractional for a crystal, Cartesian with
// \f$\tau=0\f$ for a molecule's point group.  Only a crystal needs a star-average today (an IBZ k-sum builds a partial density;
// a molecule's SALC-blocked D is invariant by construction), but a molecule is the k=0 case of the same interface, not a
// different one.
//
// ★ THE STAR TABLE (lane B, 2026-11-29; controller scope 2026-11-28, user shape "a flat O(1) access list of stars").  A field whose
// values sit on a FIXED index space the ops permute (a ρ̃ map on its {G} ball, a raster on its voxels) names that space
// (\c StarField::IndexSpace), and the group averages it through the space's \c StarTable: each star's symmetric value gathered
// once and spread over its members, two flat passes, where the per-op protocol scattered every value through every op (a fresh
// tree per call on the G map: 28% of NaF's cycles, OpenWork §4 predictor row).  The table is a pure function of (space, ops), so
// the group builds it on first request and keeps it (CLAUDE.md lazy-caching rule); the T1 {G}-star fold (\c EvaluateOnGStars)
// and the star count read the same tables, so V_loc long no longer re-folds its {G} on every call.  ONE owner per (space,
// group): the group, keyed by the space's content, so every projector meeting the same ball under the same group shares one table.
//
// Not the tier-1 \c Representation<T> hub: that one acts on MATRICES (\f$M^\dagger OM\f$, \f$MXM^\dagger\f$); a star-average
// acts on a one-index FIELD, which can reach outside any basis's function list (a ρ̃ map keyed by G, a raster), so it is a face
// of its own (user ruling B, 2026-11-09).

//! \brief qchem.Symmetry.StarGroup: averages a field over a group, and evaluates a symmetric one at few points.
//! \ingroup qcSymmetry
//!
//! The points that the operations take into each other are a star.  A field with the group's symmetry has one value per star, up to a phase
//! \f$e^{2\pi i\,m\cdot\tau}\f$ in reciprocal space, so it is enough to compute that one.  A field without the symmetry gets it by an average over the star.
//!
//! \c StarGroup holds the operations and keeps the stars it has found (\c StarTable).  \c StarField is what a field must be able to do to be averaged.
//!
//! \anchor SymmetryStarGroup_usage
//! \par Usage
//! \include Symmetry/examples/StarGroup.C
export module qchem.Symmetry.StarGroup;
import std.compat;
export import qchem.Symmetry.SymOp;
import qchem.Types;   // ivec3_t, dcmplx

export namespace qchem::Symmetry
{

class StarTable;

//! \brief What a \c StarTable is a function of besides the group: two spaces with EQUAL keys index the same values the same way.
//! \c space names the kind (a G list, a raster) and \c index carries its content (the G list's Miller indices in order; the
//! raster's voxel counts).  Compared whole on every lookup: the cost is one pass over the key, against a table build of \f$|G|\f$.
struct StarSpaceKey
{
    std::string      space;
    std::vector<int> index;
    bool operator==(const StarSpaceKey&) const = default;
};

//! \brief A fixed index space a group's ops PERMUTE, with an optional phase: the field-side knowledge a \c StarTable is built from.
class StarIndexSpace
{
public:
    virtual ~StarIndexSpace() = default;
    virtual const StarSpaceKey& Key () const=0;
    virtual size_t              Size() const=0;
    //! \brief The image of every index under \a g, in the SCATTER convention: \f$(T_g f)(\mathrm{img}[i])=\mathrm{phase}[i]\,f(i)\f$.
    //! A phase-free space leaves \a phase untouched (1); it may also give the gather direction (\f$(T_gf)(i)=f(\mathrm{img}[i])\f$),
    //! since a closed group holds every op's inverse and the orbit mean does not see the difference.  An image outside the space is
    //! -1.  Returns FALSE when \a g does not act on this space as an index permutation (a glide that is not a whole number of voxels):
    //! the group then averages through the per-op protocol.
    virtual bool Images(const SymOp& g, std::span<int> img, std::span<dcmplx> phase) const=0;
};

//! \brief Where a plane wave goes under a direct op \f$g=\{W|\tau\}\f$: G-index \a m goes to \f$W^\top m\f$ with the phase
//! \f$e^{+2\pi i\,m\cdot\tau}\f$.  This is the one plane-wave transform rule: the star-average of \f$\tilde\rho\f$ reads it as a
//! scatter, \f$\tilde\rho_{sym}[W^\top m]\mathrel{+}=e^{+2\pi i m\cdot\tau}\tilde\rho(m)\f$, and a plane-wave basis's operator matrix as a
//! gather with the conjugate phase.  At \f$\tau=0\f$ the phase is exactly 1.
struct GIndexImage
{
    ivec3_t m;            //!< the image index \f$W^\top m\f$
    dcmplx  phase;        //!< \f$e^{+2\pi i\,m\cdot\tau}\f$ on the INPUT index
    double  offLattice;   //!< distance of \f$W^\top m\f$ from the integers it was rounded to: zero for an op of the lattice
};
GIndexImage ImageOfGIndex(const SymOp& g, const ivec3_t& m);

//! \brief A list of Miller indices as a star index space, under the G-index action of a direct op \f$\{W|\tau\}\f$:
//! \f$m\mapsto W^\top m\f$ with the input-index glide phase \f$e^{+2\pi i\,m\cdot\tau}\f$ (\c ImageOfGIndex).  Its key is the list itself, IN ORDER: a ρ̃ map gives its keys in the map's (sorted) order, a ladder level its own.
class GIndexSpace : public StarIndexSpace
{
public:
    explicit GIndexSpace(std::vector<ivec3_t> gs);
    const StarSpaceKey&         Key () const [[clang::lifetimebound]] override {return itsKey;}
    size_t                      Size() const override {return itsGs.size();}
    bool Images(const SymOp& g, std::span<int> img, std::span<dcmplx> phase) const override;
    const std::vector<ivec3_t>& Gs  () const [[clang::lifetimebound]] {return itsGs;}
private:
    std::vector<ivec3_t> itsGs;
    StarSpaceKey         itsKey;
    //! G -> its index, built on the first \c Images (only a table build asks, under the group's lock; a space object is one
    //! caller's temporary, never shared between threads).
    mutable std::unique_ptr<std::unordered_map<long long,int>> itsLookup;
};

//! \brief The points of a regular grid over a crystal's cell as a star index space.  Point \f$i\f$ lies at the fractions \f$i_a/N_a\f$ of the cell.
//!
//! Its number is \f$(xN_y+y)N_z+z\f$, the order of a Fourier transform's array.  It has no phases.
class GridIndexSpace : public StarIndexSpace
{
public:
    explicit GridIndexSpace(const ivec3_t& N);   //!< Throws \c std::invalid_argument for a division that is not positive.
    const StarSpaceKey& Key () const [[clang::lifetimebound]] override {return itsKey;}
    size_t              Size() const override {return size_t(itsN.x)*itsN.y*itsN.z;}
    //! \brief The point at \f$Wx+\tau\f$ for each point \f$x\f$ (the gather direction).
    //!
    //! False when \f$\tau\f$ is not a whole number of steps of the grid.  Throws \c std::logic_error when \f$W\f$ does not take the grid onto itself: a field on such a grid
    //! cannot have the symmetry.
    bool Images(const SymOp& g, std::span<int> img, std::span<dcmplx> phase) const override;
    //! \brief The point at \f$Wx\f$ for each point \f$x\f$, for a caller that applies the translation itself.
    std::vector<int> Rotated(const SymOp& g) const;
private:
    ivec3_t      itsN;
    StarSpaceKey itsKey;
};

//! \brief A field the group can star-average: it adds its own IMAGE under one op into an accumulator it keeps.
//!
//! The protocol is the group's (\c StarGroup::StarAverage): \c StartStar once, \c AddImage once per op (in the group's op
//! order), then \c FinishStar with the weight \f$1/|G|\f$, which replaces the field by the weighted image sum.  HOW the sum is
//! formed is the field's: the raster accumulates each image as it comes and scales once; the G-map DEFERS, collecting the
//! ops and sweeping its own entries once at \c FinishStar.
//!
//! THE TABLE ROUTE: a field that names its index space (\c IndexSpace) is averaged through that space's cached \c StarTable
//! (\c AverageOn) whenever the group has one for it; the per-op protocol stays the general route (an op set that is not a closed
//! group, a space the ops do not permute).  The two agree to roundoff: a star is summed as one gather instead of |G| scattered adds.
class StarField
{
public:
    virtual ~StarField() = default;
    virtual void StartStar ()=0;                      //!< zero the accumulator
    virtual void AddImage  (const SymOp& g)=0;        //!< the field's image under \a g joins the sum
    virtual void FinishStar(double weight)=0;         //!< field <- \a weight * accumulator
    //! The index space my values sit on, or null (the per-op protocol only).  Non-const: a G map gathers its keys here.
    virtual const StarIndexSpace* IndexSpace() {return nullptr;}
    //! Replace my values by their star-average through \a t, the table of \c IndexSpace() under the group.  THROWS unless I named a space.
    virtual void AverageOn(const StarTable& t);
};

//! \brief One index space's partition into STARS under a closed group, flat (CSR), with the coefficients of the exact average.
//!
//! For a G map, \f$(T_g f)(U_g m)=e^{+2\pi i\,m\cdot\tau_g}f(m)\f$ and the average \f$Pf=|G|^{-1}\sum_gT_gf\f$ is a projector of rank
//! at most one on each star.  So, with the star's representative \f$r\f$ (its lowest index):
//!   - \f$(Pf)(r)=\sum_j a_j f(m_j)\f$, \f$a_j=|G|^{-1}\sum_{g:\,U_gm_j=r}e^{+2\pi i\,m_j\cdot\tau_g}\f$ (an EXTINCT star, a systematic
//!     absence, has every \f$a_j=0\f$ exactly in arithmetic: its sums of phases cancel);
//!   - \f$(Pf)(m_k)=e_k\,(Pf)(r)\f$, \f$e_k=e^{+2\pi i\,r\cdot\tau_g}\f$ for the first op (in the group's order) with \f$U_gr=m_k\f$: \f$Pf\f$ is
//!     symmetric, so the glide identity holds on it.
//! A PHASE-FREE table (every phase met was exactly 1: a raster, or a G map under a symmorphic group) stores no coefficients: then
//! \f$a_j=1/|\mathrm{star}|\f$ and \f$e_k=1\f$, and the average is the star mean.
class StarTable
{
public:
    size_t Size  () const {return itsMember.size();}      //!< the index space's size
    size_t Stars () const {return itsBegin.size()-1;}     //!< how many stars it falls into
    bool   Phased() const {return !itsExpand.empty();}    //!< some op moves a value with a phase other than exactly 1
    //! The star-average of \a v in place (THROWS on a size mismatch).
    void Average(std::span<dcmplx> v) const;
    //! The star-average of a REAL field in place: the star mean.  THROWS on a phased table (a real field does not transform with a phase).
    void Average(std::span<double> v) const;
    //! The T1 EXPANSION of a field symmetric by construction: \a atRep runs once per star, at its representative's index, and every
    //! member gets \f$e_k\f$ times it.  An expansion, exact to roundoff, never an average.
    void Expand(const std::function<dcmplx(size_t)>& atRep, std::span<dcmplx> out) const;
private:
    friend class StarGroup;
    std::vector<int>    itsBegin;    //!< star s owns slots [itsBegin[s], itsBegin[s+1]); its first slot is the representative
    std::vector<int>    itsMember;   //!< slot -> index in the space
    std::vector<dcmplx> itsGather;   //!< slot -> a_j (empty: phase-free, the star mean)
    std::vector<dcmplx> itsExpand;   //!< slot -> e_j (empty: phase-free, 1)
};

//! \brief A finite group of \c SymOp s that star-averages fields: \f$f\leftarrow|G|^{-1}\sum_{g\in G}g\cdot f\f$.
//!
//! A PROJECTOR only over a closed group -- the imposition gate checks closure before one is built (ResolveImposition).  The
//! EMPTY group is the trivial \f$\{E\}\f$: its average is an exact no-op, so no caller asks whether symmetry was imposed.
class StarGroup
{
public:
    StarGroup() = default;                                            //!< the trivial group {E}
    explicit StarGroup(std::vector<SymOp> ops);

    bool   IsTrivial() const {return itsOps.empty();}
    size_t size     () const {return itsOps.size();}                  //!< |G| (0 for the trivial group, which stores no E)
    //! \brief My ops' CONTENT (each \f$W\f$, \f$\tau\f$ and spin action, in their order, exact to the last bit): a cache key that tells two
    //! groups of equal order apart.  Empty for the
    //! trivial group.
    std::string KeyFragment() const;

    //! Star-average \a f over my ops, in place (a no-op for the trivial group): through \a f's star table when it names an index
    //! space I have one for, else the per-op protocol.
    void StarAverage(StarField& f) const;

    //! \brief The star table of \a s under my ops: built on the first request for that space (content-keyed), then shared.  NULL
    //! when no table can serve: I am trivial or not a closed group, an op does not permute \a s, or \a s is not a union of whole stars.
    std::shared_ptr<const StarTable> StarsOf(const StarIndexSpace& s) const;

    // ---- G-space requests (the GPW client's T1 {G}-star fold; Star-average remainder (a), controller ruling 2026-11-18).
    // Named for what the client CONSUMES, and no op list goes back out: the group folds under its own reciprocal
    // face U = W^T (the G-index map of {W|tau}) and the client never sees an op.  Both are crystal requests: \a gs are
    // Miller indices of a set the group maps onto itself (a G ball).  Both read the cached star table of \a gs.

    //! How many stars \a gs falls into under my ops (\c gs.size() for the trivial group): the grids report's {G}-star column.
    size_t CountGStars(const std::vector<ivec3_t>& gs) const;
    //! \brief Evaluate a field that carries my FULL symmetry on \a gs: \a field runs only at the star representatives, and
    //! each member is filled through the glide identity \f$f(Um)=e^{+2\pi i\,m\cdot\tau}f(m)\f$ (a member no single op reaches
    //! is evaluated directly).  An EXPANSION, exact to roundoff, never an average -- so valid only for a field symmetric by
    //! construction (a structure-factor sum over the atoms the ops were detected from).  Returns values parallel to \a gs.
    //! \a nReps (optional out): how many times \a field ran -- the caller reports the achieved fold.
    std::vector<dcmplx> EvaluateOnGStars(const std::vector<ivec3_t>& gs, const std::function<dcmplx(const ivec3_t&)>& field,
                                         size_t* nReps=nullptr) const;

private:
    struct TableCache;
    //! The star table of \a s under the CLOSED group \a ops (null: an op does not permute \a s, or \a s is not a union of whole stars).
    static std::shared_ptr<const StarTable> BuildStarTable(const std::vector<SymOp>& ops, const StarIndexSpace& s);
    std::vector<SymOp>          itsOps;      //!< the group's ops, in the acting space's own basis (\c SymOp)
    //! \brief THE STAR TABLES BUILT SO FAR, keyed by space (shared by copies: they hold the same ops).  Mutable state behind a const
    //! face, justified: each table is a PURE function of (space, ops), fixed for this group's life, so
    //! a hit can never be stale; per-group, not per-process, so runs and tests never share one; guarded by its own mutex, so threads
    //! may average concurrently.  Bounded (the oldest leaves first): a pilot that raises a raster N leaves its old table behind.
    std::shared_ptr<TableCache> itsTables;
};

} // namespace qchem::Symmetry
