// File: BasisSet/PointImages.C  The k-INDEPENDENT lattice-image values of a Bloch basis on a point set, and the face that makes them.
//! \file BasisSet/PointImages.C
//! \brief The k-INDEPENDENT lattice-image values of a Bloch basis on a point set, and the face that makes them.
//! \ingroup qcBasisSet
//
// THE SHARED-Φ IDEA (lane S 2026-11-19, OpenWork "dense δ Φ table" row; design note lane-s-phi-memory-design.md).  A Bloch orbital
// on a point is \f$\chi^k_i(r_g)=\sum_R e^{ik\cdot R}\chi_i(r_g-R)\f$, and the image values \f$\chi_i(r_g-R)\f$ do not depend on k.
// The δ fit used to store \f$\Phi^k\f$ DENSE for every k-block (nk x npts x n x 16 B: 2.87 GB on the TiO₂ little-group deck, and
// GGA's ∇Φ would add three more).  The image values are few per (point, function) after the magnitude screen (2.47 at ε=1e-10 on
// TiO₂ rutile, measured), so storing them ONCE and forming a point batch of \f$\Phi^k\f$ when a contraction needs it costs ~25 B per
// (g,i) against 16 B x nk.  The phase sum is ~1/60 of the GEMM it feeds.
//
// EXACT, NOT APPROXIMATE: the record holds every NONZERO term the dense build (\c LatticeCollocation::BlochPointValues) sums, in the
// same point-outer, image-inner order, so \c Bloch reproduces the dense table bit for bit (skipping an exact zero cannot change an
// accumulator that starts at +0).  No new ε, no dropped mass: its gate is equality with the dense table.
//
// A TRANSFORMED basis (the spherical lattice view) keeps its images in the INNER (Cartesian) functions and its real sparse transform
// beside them, applied after the phase sum exactly as its \c BlochPointValues applies it -- the transform is linear, so once per point.
export module qchem.BasisSet.PointImages;
import std.compat;
export import qchem.Types;            // ivec3_t, rvec3vec_t, cvec_t, rvec_t, mat_t
export import qchem.InstanceToken;    // the image source's identity (shared by every k-block over one lattice basis)
export import qchem.Mesh;             // qcMesh::Mesh: the ONE point set a PhiTableStore is bound to

export namespace qchem::BasisSet
{

//! \brief The image values \f$\chi_c(r_g-R)\f$ of a lattice basis on a point set, sparse: per point, the images that reach it, each with
//! its nonzero functions.  Rows in point order, images in enumeration order, functions ascending -- the dense build's own summation order.
class PointImages
{
public:
    //! Per OUTPUT function \f$s\f$: the inner functions and real coefficients \f$t_{cs}\f$ with \f$\phi_s=\sum_c t_{cs}\chi_c\f$.  Empty = identity.
    using Transform = std::vector<std::vector<std::pair<size_t,double>>>;

    PointImages() = default;
    //! An empty record over \a nInner functions and the enumerated cell \a offsets (the image index of every entry addresses these).
    PointImages(size_t nInner, std::vector<ivec3_t> offsets);

    // ---- building (one point at a time, in point order) ----
    //! Image \a img's values at the current point; only the nonzero entries are kept.
    void AddImage(size_t img, const rvec_t& chi);
    //! The same from a SPARSE row: (inner function, value) pairs in ASCENDING function order (THROWS otherwise), zeros skipped exactly as
    //! \c AddImage skips them.  CLIENT: a builder that knows which functions reach the point (the ExponentSet point kernel, lane S L1c),
    //! so no dense row is formed and scanned per image.
    void AddImageSparse(size_t img, const std::pair<uint32_t,double>* e, size_t n);
    //! Close the current point.
    void EndPoint();
    //! Append \a tail's points after mine (a chunked, threaded build merges its chunks in order).  Same functions and offsets.
    void Append(const PointImages& tail);
    //! Put a transform on top of the inner functions (\c Transform; \a nOut output functions).
    void SetTransform(Transform t, size_t nOut);

    // ---- what a client asks ----
    size_t NumPoints   () const {return itsRow.size()-1;}
    size_t NumFunctions() const {return itsTransform.empty() ? itsNInner : itsNOut;}   //!< the OUTPUT functions
    size_t NumNonzero  () const {return itsVal.size();}
    //! The cell offsets the images stand at (the client turns them into one Bloch phase each: \c Phases).
    const std::vector<ivec3_t>& Offsets() const [[clang::lifetimebound]] {return itsOffsets;}
    //! The bytes this record holds (values, indices, row and segment offsets, transform): the policy's count, not an estimate.
    double Bytes() const;
    //! \brief Rows [\a lo, \a hi) of \f$\Phi^k_{gs}=\sum_c t_{cs}\sum_R\mathrm{phase}_R\,\chi_c(r_g-R)\f$, one phase per offset (\a phases).
    //! Bit-identical to the dense build at the same phases.
    mat_t<dcmplx> Bloch(const cvec_t& phases, size_t lo, size_t hi) const;

private:
    size_t               itsNInner=0;
    size_t               itsNOut=0;
    std::vector<ivec3_t> itsOffsets;
    std::vector<size_t>  itsRow{0};      //!< point g's segments are [itsRow[g], itsRow[g+1])
    std::vector<uint32_t> itsSegImg;     //!< a segment's image index
    std::vector<size_t>  itsSegBegin{0}; //!< segment j's entries are [itsSegBegin[j], itsSegBegin[j+1])
    std::vector<uint32_t> itsCol;        //!< an entry's inner function
    std::vector<double>  itsVal;         //!< an entry's value
    Transform            itsTransform;
};

//! \brief "My Bloch functions are phased sums of k-independent images, and I can hand you those images": the face the δ fit's factory
//! asks of an orbital block so that every k-block over one lattice basis shares ONE image table (\c PointImages).
class BlochImageSource
{
public:
    virtual ~BlochImageSource() = default;
    //! False for a block with no lattice images (the molecule-in-a-box mode): its values are the home orbital, and a dense table is the answer.
    virtual bool CanMakePointImages() const = 0;
    //! The identity of the k-INDEPENDENT basis behind this block: equal for every k-block built over it, so they share one image table.
    virtual const InstanceToken& ImageSource() const = 0;
    //! The image values of my functions on \a pts (computes: \c Make).  THROWS when \c CanMakePointImages is false.
    virtual PointImages MakePointImages(const rvec3vec_t& pts) const = 0;
    //! The image values of my functions' GRADIENT on \a pts, one record per Cartesian direction, on the same images and screens as
    //! \c MakePointImages (computes: \c Make; the GGA \f$\nabla\Phi\f$ shared across k, lane S 2026-12-01).  THROWS when
    //! \c CanMakePointImages is false.  \c ImagePhases of any one of them is my phases for all three.
    virtual std::array<PointImages,3> MakePointGradientImages(const rvec3vec_t& pts) const = 0;
    //! My Bloch phase at each of \a images' offsets (my k).
    virtual cvec_t ImagePhases(const PointImages& images) const = 0;
};

//! \brief WHICH REALIZATION a δ fit's per-block \f$\Phi^k\f$ takes: a dense table per k-block (fastest, nk x npts x n), or the shared
//! image record phased per point batch on use (\c PointImages: about 25-30 B per (g,i) once, whatever nk).  A memory-vs-speed trade-off,
//! decided by the POLICY layer (the solid facade's \c xcOrbitalTables knob and its \c auto rule), never inside the δ fit.
enum class PhiRealization { Dense, Images };
//! \brief What the policy is told before it picks (\c PhiRealizationChooser): every number a count or a declared estimate, for both realizations.
struct PhiFootprint
{
    size_t points=0;               //!< XC mesh points
    size_t complexBlocks=0;        //!< general-k (complex) orbital blocks
    size_t realBlocks=0;           //!< real TRIM blocks
    size_t imageSources=0;         //!< distinct lattice bases behind them (one image record each)
    size_t maxFunctions=0;         //!< the widest block
    bool   imagesAvailable=false;  //!< every block can give images (false: a home-cell-only block, dense is the only realization)
    double denseBytes=0.0;         //!< COUNT: every block's dense table, npts x n_b x sizeof(scalar)
    double imagesBytes=0.0;        //!< ESTIMATE: the image records, extrapolated from an exact count on a 1-in-\c sampleStride subsample
    size_t sampleStride=0;         //!< the subsample stride behind \c imagesBytes
    double imagesBuildBytes=0.0;   //!< COUNT: the image build's transient on top (its chunks are merged into one record: ~ imagesBytes)
    double imagesWorkBytes=0.0;    //!< COUNT: the images route's per-contraction working set (row batches, adjoint partial sums)
    //! \brief COUNT: what the run's \c PhiTableStore ALREADY HOLDS of these blocks' tables, per realization (the dense tables and, beside them,
    //! any gradient tables; the image and gradient image records of these sources).  A fit on a kept store REUSES them and builds nothing:
    //! CoO2 k444 re-converged after its ball rose 2 -> 10.5 on the kept quadrature, whose store held the same 18.48 GB, and the policy
    //! judged all 18.48 GB as NEW against a live figure that already counted them -- refused for tables it would never build (lane S
    //! 2026-12-12).  The policy admits only the bytes not held (\c qchem.PhiTablesPolicy).  Not scaled by a GGA's gradient factor: measured.
    double denseHeldBytes=0.0;
    double imagesHeldBytes=0.0;
};
//! The policy's realization door: it sees the footprint, reports its decision, and returns the realization.
using PhiRealizationChooser = std::function<PhiRealization(const PhiFootprint&)>;

//! \brief THE BUILT Φ MATERIAL OF ONE POINT SET, shared by every δ fit on it (hub option B stage 3 (2), lane A 2026-12-01; user ruling
//! 2026-12-01 (C): "Everything Phi related in struct/object").  A pilot round rebuilds the orbital BLOCKS (a GPW block owns its raster
//! ladder) and the fixed-D references build their own, but the values \f$\chi_i(r_g)\f$ and \f$\partial_a\chi_i(r_g)\f$ on the XC points are a
//! pure function of (the points, the molecular basis behind the block, its k and irrep, its scalar): the dense build and the image record
//! read only the house's FIXED pointwise floor (1e-10) and the cell, never a pilot tolerance.  So the run owns ONE store per XC quadrature
//! and every fit on that quadrature fills and reads it: LiCoO₂ PBE+U k222 built ∇Φ 72 times (9 fits x 8 k) where 8 were distinct.
//!
//! CACHE RULE (CLAUDE.md, "lazy caching only for what never changes"): every entry is a pure function of fixed inputs, so the store fills on
//! first use and keeps it; it never holds anything density-dependent.  Thread-safe once-fills, per entry (two k-blocks build concurrently).
//! LIFETIME = the quadrature's: \c SolidCalculation replaces the store exactly when it replaces the quadrature, so a pilot that climbs the
//! mesh FREES the old tables (gated: the retired store expires).  NO STALE BASIS: the key's source is the MOLECULAR basis, and a new one
//! comes only with a new geometry, which the quadrature match (\c QuadratureDifferences: "the geometry differs") never keeps -- so a kept
//! store holds only tables its next fit reuses, and needs no eviction (lane S 2026-12-12, checked on the CoO2 k444 refusal).  What a fit
//! on a kept store reuses is in its footprint (\c PhiFootprint::denseHeldBytes), so the tables policy never judges it as new.
class PhiTableStore
{
public:
    //! \brief ONE BLOCK's key.  \c source is the serial of the block's image source (\c BlochImageSource::ImageSource: the MOLECULAR basis
    //! behind the block, which a pilot round hands back unchanged, so the key survives the round's raster rebuild) -- an ID, NOT a pointer,
    //! so the map is not keyed off an address (CLAUDE.md); \c block is the block's symmetry ordering key and printed label (k and irrep),
    //! unique among the blocks over one source; \c real distinguishes a real TRIM block from a complex one.  A hit whose stored table is not
    //! (points x the block's functions) THROWS: a key collision is a broken invariant, never a silent wrong table.
    struct Key
    {
        uint64_t    source=0;
        std::string block;
        bool        real=false;
        auto operator<=>(const Key&) const = default;
    };
    template <class U> using GradRows=std::array<mat_t<U>,3>;
    using GradImageRecords=std::array<PointImages,3>;   //!< one image record per Cartesian direction of the gradient

    explicit PhiTableStore(std::shared_ptr<const qcMesh::Mesh> points) : itsPoints(std::move(points))
    {
        if (!itsPoints) throw std::invalid_argument("PhiTableStore: no point set to bind to");
    }
    //! THROWS unless \a points is the point set this store was built for (the SAME mesh object: a store is never moved to another quadrature).
    void RequireBoundTo(const std::shared_ptr<const qcMesh::Mesh>& points, const std::string& who) const
    {
        if (points!=itsPoints)
            throw std::logic_error(who+": a PhiTableStore is bound to ONE XC point set ("+std::to_string(itsPoints->size())+" points) and was handed "
                                   "to a fit on another ("+std::to_string(points ? points->size() : 0)+" points) -- hand a store only with its own quadrature");
    }

    //! The block's dense \f$\Phi\f$, built by \a build on the first ask.
    template <class U, class F> std::shared_ptr<const mat_t<U>> Dense(const Key& k, size_t cols, F&& build)
    {
        auto& slot=SlotFor<U>(k);
        std::call_once(slot->phiOnce, [&]{ slot->phi=std::make_shared<const mat_t<U>>(build()); itsPhiBuilds++; });
        Check(*slot->phi, k, cols, "Phi");
        return slot->phi;
    }
    //! The block's \f$\partial_a\Phi\f$, built by \a build on the first ask.
    template <class U, class F> std::shared_ptr<const GradRows<U>> Grad(const Key& k, size_t cols, F&& build)
    {
        auto& slot=SlotFor<U>(k);
        std::call_once(slot->gradOnce, [&]{ slot->grad=std::make_shared<const GradRows<U>>(build()); itsGradBuilds++; });
        for (const auto& g : *slot->grad) Check(g, k, cols, "grad-Phi");
        return slot->grad;
    }
    //! The image record of image source \a source (one per molecular basis, shared by its k-blocks), built by \a build on the first ask.
    template <class F> std::shared_ptr<const PointImages> Images(uint64_t source, F&& build)
    {
        std::shared_ptr<ImageSlot> slot;
        {
            std::lock_guard<std::mutex> lock(itsMutex);
            auto& s=itsImages[source];
            if (!s) s=std::make_shared<ImageSlot>();
            slot=s;
        }
        std::call_once(slot->once, [&]{ slot->images=build(); itsImageBuilds++; });
        return slot->images;
    }
    //! The gradient image records of image source \a source (the images realization's \f$\partial_a\Phi\f$), built by \a build on the first ask.
    template <class F> std::shared_ptr<const GradImageRecords> GradImages(uint64_t source, F&& build)
    {
        std::shared_ptr<GradImageSlot> slot;
        {
            std::lock_guard<std::mutex> lock(itsMutex);
            auto& s=itsGradImages[source];
            if (!s) s=std::make_shared<GradImageSlot>();
            slot=s;
        }
        std::call_once(slot->once, [&]{ slot->images=build(); itsGradImageBuilds++; });
        return slot->images;
    }

    //! \brief THE CHUNK-PHASED FILL's door (lane S 2026-12-02, OpenWork "the dense Φ / ∇Φ build re-enumerates every lattice image once
    //! per k"): run \a fill ONCE per (\a source, \a gradient).  The fill enumerates each point chunk's lattice images once and phases them
    //! into the dense table of EVERY k-block over \a source, handing each over with \c Deposit / \c DepositGrad; the per-block \c Dense /
    //! \c Grad asks then find their slots filled.  The per-k route enumerated the same k-independent images once per block (Li k444:
    //! 64 times).  Same tables bit for bit (\c PointImages::Bloch IS the dense build at one phase set), so this changes cost, never a number.
    template <class F> void FillAcrossK(uint64_t source, bool gradient, F&& fill)
    {
        std::shared_ptr<std::once_flag> once;
        {
            std::lock_guard<std::mutex> lock(itsMutex);
            auto& s=(gradient ? itsGradGroups : itsPhiGroups)[source];
            if (!s) s=std::make_shared<std::once_flag>();
            once=s;
        }
        std::call_once(*once, std::forward<F>(fill));
    }
    //! Hand block \a k its dense \f$\Phi\f$ (the chunk-phased fill's output); a slot already filled keeps its table.
    template <class U> void Deposit(const Key& k, mat_t<U> phi)
    {
        auto& slot=SlotFor<U>(k);
        std::call_once(slot->phiOnce, [&]{ slot->phi=std::make_shared<const mat_t<U>>(std::move(phi)); itsPhiBuilds++; });
    }
    //! Hand block \a k its dense \f$\partial_a\Phi\f$, as \c Deposit.
    template <class U> void DepositGrad(const Key& k, GradRows<U> g)
    {
        auto& slot=SlotFor<U>(k);
        std::call_once(slot->gradOnce, [&]{ slot->grad=std::make_shared<const GradRows<U>>(std::move(g)); itsGradBuilds++; });
    }

    //! How many tables this store BUILT (the rest of the asks were reuse): the report's and the gates' count.
    size_t PhiBuilds  () const {return itsPhiBuilds;}
    size_t GradBuilds () const {return itsGradBuilds;}
    size_t ImageBuilds() const {return itsImageBuilds;}
    size_t GradImageBuilds() const {return itsGradImageBuilds;}
    size_t NumPoints  () const {return itsPoints->size();}
    //! \brief The bytes this store already holds for the blocks \a keys (their dense tables and gradient tables) and the sources \a sources
    //! (their image and gradient image records): what a fit asking for them would REUSE, not build (\c PhiFootprint::denseHeldBytes).
    double HeldDenseBytes(const std::vector<Key>& keys) const
    {
        std::lock_guard<std::mutex> lock(itsMutex);
        double b=0.0;
        auto mat=[](const auto& m){return double(m.rows())*double(m.columns())*sizeof(typename std::remove_cvref_t<decltype(m)>::ElementType);};
        auto add=[&](const auto& map, const Key& k)
        {
            if (auto it=map.find(k); it!=map.end() && it->second)
            {
                if (it->second->phi) b+=mat(*it->second->phi);
                if (it->second->grad) for (const auto& g : *it->second->grad) b+=mat(g);
            }
        };
        for (const Key& k : keys) {if (k.real) add(itsReal, k); else add(itsComplex, k);}
        return b;
    }
    double HeldImageBytes(const std::vector<uint64_t>& sources) const
    {
        std::lock_guard<std::mutex> lock(itsMutex);
        double b=0.0;
        for (uint64_t s : sources)
        {
            if (auto it=itsImages.find(s); it!=itsImages.end() && it->second && it->second->images) b+=it->second->images->Bytes();
            if (auto it=itsGradImages.find(s); it!=itsGradImages.end() && it->second && it->second->images) for (const auto& r : *it->second->images) b+=r.Bytes();
        }
        return b;
    }
    //! The bytes this store HOLDS now (a count): every built table and image record, plus the point set's coordinates and weights.  What
    //! the retention policy weighs (\c policy::XCPointsRetentionPolicy).
    double HeldBytes() const
    {
        std::lock_guard<std::mutex> lock(itsMutex);
        double b=double(itsPoints->size())*4.0*sizeof(double);   // x, y, z, w per point
        auto mat=[](const auto& m){return double(m.rows())*double(m.columns())*sizeof(typename std::remove_cvref_t<decltype(m)>::ElementType);};
        for (const auto& [k,s] : itsReal)    { if (s->phi) b+=mat(*s->phi); if (s->grad) for (const auto& g : *s->grad) b+=mat(g); }
        for (const auto& [k,s] : itsComplex) { if (s->phi) b+=mat(*s->phi); if (s->grad) for (const auto& g : *s->grad) b+=mat(g); }
        for (const auto& [k,s] : itsImages)  if (s->images) b+=s->images->Bytes();
        for (const auto& [k,s] : itsGradImages) if (s->images) for (const auto& r : *s->images) b+=r.Bytes();
        return b;
    }

private:
    template <class U> struct Slot
    {
        std::once_flag phiOnce, gradOnce;
        std::shared_ptr<const mat_t<U>>    phi;
        std::shared_ptr<const GradRows<U>> grad;
    };
    struct ImageSlot { std::once_flag once; std::shared_ptr<const PointImages> images; };
    struct GradImageSlot { std::once_flag once; std::shared_ptr<const GradImageRecords> images; };
    template <class U> std::shared_ptr<Slot<U>>& SlotFor(const Key& k)
    {
        std::lock_guard<std::mutex> lock(itsMutex);
        std::shared_ptr<Slot<U>>* s=nullptr;
        if constexpr (std::is_same_v<U,double>) s=&itsReal[k]; else s=&itsComplex[k];
        if (!*s) *s=std::make_shared<Slot<U>>();
        return *s;
    }
    template <class U> void Check(const mat_t<U>& m, const Key& k, size_t cols, const char* what) const
    {
        if (m.rows()!=itsPoints->size() || m.columns()!=cols)
            throw std::logic_error(std::string("PhiTableStore: the stored ")+what+" for block '"+k.block+"' is "+std::to_string(m.rows())+" x "
                                   +std::to_string(m.columns())+", the asking block needs "+std::to_string(itsPoints->size())+" x "+std::to_string(cols)
                                   +" -- a key collision (two blocks with one key)");
    }

    std::shared_ptr<const qcMesh::Mesh>                    itsPoints;
    mutable std::mutex                                     itsMutex;   //!< guards the maps (an entry builds outside it, once)
    std::map<Key, std::shared_ptr<Slot<double>>>           itsReal;
    std::map<Key, std::shared_ptr<Slot<dcmplx>>>           itsComplex;
    std::map<uint64_t, std::shared_ptr<ImageSlot>>         itsImages;
    std::map<uint64_t, std::shared_ptr<GradImageSlot>>     itsGradImages;
    std::map<uint64_t, std::shared_ptr<std::once_flag>>    itsPhiGroups, itsGradGroups;   //!< FillAcrossK's once per source
    std::atomic<size_t>                                    itsPhiBuilds{0}, itsGradBuilds{0}, itsImageBuilds{0}, itsGradImageBuilds{0};
};

//! \brief EVERYTHING Φ A δ FIT IS HANDED (user ruling 2026-12-01 (C): "Everything Phi related in struct/object.  It would be like the 1_of_N
//! unions we already use."; it replaced the bare \c PhiChooser of 2026-11-19).  TWO ORTHOGONAL MEMBERS, deliberately -- do not look for a
//! third: \c choose is HOW the fit realizes its per-block tables (dense or the shared images; the policy layer's door, empty = dense), and
//! \c store is WHERE the built material lives (null = this fit's own caches, as before).  The ONE-OF-N is one level down: each block's
//! \f$\Phi\f$ in the fit is EITHER the dense table OR the image record plus its phases (\c DeltaFit_IBS::PhiRows), read by the fit's own
//! contraction bodies through typed accessors that THROW on the other realization; nothing above the δ fit sees which one it is.
struct PhiTableInputs
{
    PhiRealizationChooser          choose;   //!< the realization door (empty = dense)
    std::shared_ptr<PhiTableStore> store;    //!< the run's store for THIS quadrature (null = the fit keeps its own)
};

} // namespace qchem::BasisSet
